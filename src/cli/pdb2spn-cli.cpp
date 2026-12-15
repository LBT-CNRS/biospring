

#include "pdb2spn-cli.h"
#include "IO/ForceFieldReader.h"
#include "IO/ReduceRuleReader.h"
#include "IO/BondedForceFieldReader.h"
#include "IO/RigidBodyRuleReader.h"
#include "IO/io.h"
#include "logging.h"
#include "reduce/Reducer.h"
#include "rigidbodygroup/RigidBodyBuilder.h"
#include "staticbond/StaticBondBuilder.h"
#include "utils.hpp"

#include <optional>
#include <string>
#include <vector>

const std::string PROGRAM_VERSION = "0.1.0";
const biospring::argparse::description_t PROGRAM_DESCRIPTION = {
    "pdb2spn creates a spring network from a topology file.",
    "",
    "Input topology formats are selected from the -s/--topology filename extension:",
    "  .nc  : binary NetCDF spring-network file",
    "  .pdb : Protein Data Bank file",
    "  .pqr : PQR file",
    "",
    "Output formats are selected from the -o/--output filename extension:",
    "  .nc  : binary NetCDF spring-network file",
    "  .cdl : text NetCDF/CDL spring-network file",
    "  .pdb : Protein Data Bank file",
    "  .pqr : PQR file",
    "",
    "An input PDB's CONECT records are ALWAYS read, and each becomes a spring",
    "at -stiffness/--stiffness. There is no option to turn that off: a bond the",
    "file declares is an input, like a coordinate. -static-hbond/--static-hbond",
    "and -static-disulfide/--static-disulfide do not create any of those springs",
    "-- they only replace -stiffness with the force constant the declared bond's",
    "chemistry calls for.",
    "",
    "Every declared bond is then classified and listed: which are disulfide",
    "bridges, which are hydrogen bonds, and which are neither. A hydrogen bond",
    "or a bridge declared this way is a permanent spring -- it never breaks, its",
    "energy counts in the spring total, and its pair leaves the steric and",
    "Coulomb terms -- so the report names it rather than leaving it silent. The",
    "classification is a measurement, not a guess: the length decides, and the",
    "element comes from the mass, since a .grp has renamed the atom by then. At",
    "run time, hbond.releasesprings hands a declared hydrogen bond to the",
    "dynamic hydrogen-bond term instead of keeping it sprung.",
    "",
    "When the OUTPUT is a PDB file, -pdbconect/--pdbconect adds CONECT records",
    "at the end of it to visualize the springs of the network. It governs",
    "writing only, and never whether the input's own CONECT records are read.",
    "",
    "-rigidbody/--rigidbody creates springs from a .rbody rigid-body-group",
    "file instead of a distance cutoff: every pairwise spring within each",
    "matching group is created directly (see data/reducerules/*.rbody).",
    "Exclusive with -cutoff/--cutoff -- the two are incompatible strategies",
    "for building the spring network. Raises the default -stiffness/--stiffness",
    "to 650 kJ.mol-1.A-2, the measured working value for a rigid-body mesh (see",
    "doc/MSP_Options.md); an explicit -stiffness is always honoured as-is.",
    "If -grp/--grp is also given, it is reused to translate renamed atoms",
    "back to their original name (it must be an all-atom identity mapping,",
    "one atom per rule, like amber.grp -- not a real coarse-grain reduction).",
    "",
    "-bondedinteraction/--bondedinteraction reads a .bi.ff file: AMBER's",
    "torsion terms, tabulated over the dihedral angle. It applies none of",
    "it by itself -- -dihedralbackbone/--dihedralbackbone,",
    "-dihedralsidechain/--dihedralsidechain and",
    "-dihedralplanarity/--dihedralplanarity each opt one group of families",
    "in, and -dihedral/--dihedral is the shorthand for all three, which is",
    "every family. The rigid mesh keeps bonds and angles at the uniform",
    "-stiffness value; the torsion wells are what -bondedinteraction adds",
    "on top.",
    "",
    "A .bi.ff record may qualify its residue name :NTER or :CTER, and then",
    "applies only to a residue at a free chain end -- the first or last of",
    "its chain, read the same way a \"+\"/\"-\" atom name is. A terminus takes",
    "those records INSTEAD of the unqualified ones, because AMBER types it",
    "from its own residue template: the N-terminal nitrogen is an ammonium",
    "N3 and the C-terminal carbonyl oxygen a carboxylate O2, which leaves",
    "some interior torsions with no parameters at all and adds others. A",
    "file carrying no qualifier for a residue keeps its interior records at",
    "a terminus, as the DNA and RNA files still do; the run says how many",
    "chain ends that was.",
    "",};

namespace biospring
{
namespace pdb2spn
{

// The default -stiffness when -rigidbody is used, in kJ.mol-1.A-2.
static constexpr float RIGIDBODY_DEFAULT_STIFFNESS = 650.0f;

int main(int argc, char ** argv)
{
    CommandLineArguments args(std::string(argv[0]), PROGRAM_DESCRIPTION, PROGRAM_VERSION);
    args.parseCommandLine(argc, argv);
    args.printArgumentValues();

    // Reads topology and copies it to SpringNetwork.
    auto topology = biospring::io::readTopology(args.pathTopology);

    if (!args.pathGroup.empty())
    {
        std::string extension = utils::path::getExtension(args.pathTopology);
        if (extension == "nc")
        {
            logging::warning("topology initialized from nc file...ignoring group and force field arguments.");
        }
        else
        {
            reduceToCoarseGrain(topology, args);
        }
    }

    // If the PDB contains "CONECT" lines, some springs have already been parsed
    // in the readTopology function. We just set their stiffness here.
    if (topology.number_of_springs() > 0)
    {
        // Update all springs with stiffness
        for (size_t i=0; i<topology.number_of_springs(); i++)
        {
            auto & spring = topology.get_spring(i);
            spring.set_stiffness(args.stiffness);
        }
    }

    // Hydrogen bonds and disulfides, from the bonds the structure DECLARES.
    //
    // This has to run HERE, before -cutoff or -rigidbody adds anything: once a
    // mesh exists there is no way left to tell a CONECT record from a
    // structural spring, and retuning afterwards silently softens the mesh
    // instead (measured on gkinase: 186 mesh springs dropped from 8000 to 60,
    // against the single bond the file actually declares). It only changes
    // stiffness, so it adds no particle and invalidates no reference.
    if (!args.pathStaticHydrogenBond.empty())
    {
        logging::status("Retuning declared hydrogen bonds using %s.", args.pathStaticHydrogenBond.c_str());
        const auto table = biospring::staticbond::readDonorAcceptorTable(args.pathStaticHydrogenBond);
        biospring::staticbond::retuneHydrogenBondSprings(topology, table,
                                                         biospring::staticbond::HYDROGEN_BOND_STIFFNESS);
    }

    if (args.addStaticDisulfide)
    {
        logging::status("Retuning declared disulfide bridges.");
        biospring::staticbond::retuneDisulfideSprings(topology, biospring::staticbond::DISULFIDE_STIFFNESS);
    }

    // What the input DECLARED, named before anything else adds a spring.
    //
    // Unconditional: a hydrogen bond or a disulfide bridge declared by CONECT
    // becomes an ordinary permanent spring whether or not the retuning options
    // above were given, and the consequences -- it never breaks, its energy
    // joins the spring total, and its pair leaves the steric and Coulomb terms
    // -- were previously invisible. On 073's ubiquitin that silence was worth
    // 5257 kJ/mol of Coulomb and 107 kJ/mol of steric energy.
    //
    // After the retuning passes, so each bond is reported with the force
    // constant it actually ends up carrying, and before -cutoff or -rigidbody,
    // after which no test can tell a declared bond from a structural spring.
    //
    // ONLY FOR A PDB INPUT. A .nc carries its whole mesh, and `-s model.nc`
    // is a real pipeline step -- 071 writes its visualization PDB that way.
    // Surveying there reports the mesh as if the file had declared it: on 071,
    // 1058 rigid-body springs came out as 815 covalent, 29 hydrogen bonds and
    // 214 unclassified, none of which the input declared.
    if (utils::path::getExtension(args.pathTopology) != "nc")
        biospring::staticbond::reportDeclaredBonds(topology);

    // Parsed here rather than inside buildSprings so the file is read once,
    // before any spring exists.
    std::optional<biospring::rigidbodygroup::BondedForceFieldReader> bondedReader;
    if (!args.pathsBondedInteraction.empty())
    {
        // One reader, read() once per file: it shifts each file's table ids
        // past the previous file's, which is what the files cannot do for
        // themselves since each numbers its own from 0.
        bondedReader.emplace();
        for (const std::string & path : args.pathsBondedInteraction)
        {
            bondedReader->setFileName(path);
            bondedReader->read();
        }
    }

    if (args.cutoff > 0)
    {
        logging::status("Creating springs with distance cutoff %.2f and stiffness %.2f.", args.cutoff, args.stiffness);
        topology.add_springs_from_cutoff(args.cutoff, args.stiffness);
        logging::info("Created %d spring(s).", topology.number_of_springs());
    }

    if (!args.pathRigidBody.empty())
    {
        logging::status("Creating springs from rigid-body groups %s with stiffness %.2f.", args.pathRigidBody.c_str(),
                         args.stiffness);
        biospring::rigidbodygroup::RigidBodyRuleReader reader(args.pathRigidBody);
        reader.read();

        // If --grp renamed the particles (e.g. amber.grp: CA -> ACA for
        // ALA), re-read that same file as a naming-translation table so
        // atoms can still be found by their original name.
        biospring::reduce::ReduceRuleReader naming_reader;
        biospring::reduce::ReduceRuleReader * naming_reader_ptr = nullptr;
        if (!args.pathGroup.empty())
        {
            naming_reader.setFileName(args.pathGroup);
            naming_reader.read();
            naming_reader_ptr = &naming_reader;
        }

        biospring::rigidbodygroup::RigidBodyBuilder builder(topology, reader.rules(), args.stiffness,
                                                              naming_reader_ptr != nullptr ? &naming_reader_ptr->rules()
                                                                                            : nullptr);
        builder.build();
        logging::info("Created %d spring(s).", topology.number_of_springs());
    }

    if (!args.pathsBondedInteraction.empty())
    {
        logging::status("Applying bonded interaction parameters from %zu file(s) (dihedralbackbone=%s, "
                        "dihedralsidechain=%s, dihedralplanarity=%s, bondstiffness=%s).",
                         args.pathsBondedInteraction.size(), args.dihedralBackbone ? "on" : "off",
                         args.dihedralSidechain ? "on" : "off", args.dihedralPlanarity ? "on" : "off",
                         args.bondStiffness.empty() ? "off" : args.bondStiffness.c_str());
        // Already constructed and read() above (before any spring existed,
        // see that call site) -- reused here, not re-read.

        // Same naming-translation table as --rigidbody above (see there):
        // the .bi.ff file uses original atom names even if --grp renamed
        // the particles.
        biospring::reduce::ReduceRuleReader naming_reader;
        biospring::reduce::ReduceRuleReader * naming_reader_ptr = nullptr;
        if (!args.pathGroup.empty())
        {
            naming_reader.setFileName(args.pathGroup);
            naming_reader.read();
            naming_reader_ptr = &naming_reader;
        }

        using biospring::rigidbodygroup::BondStiffness;
        const BondStiffness mode = args.bondStiffness == "all"    ? BondStiffness::ALL
                                   : args.bondStiffness == "heavy" ? BondStiffness::HEAVY
                                                                   : BondStiffness::NONE;
        bondedReader->buildSprings(topology, naming_reader_ptr != nullptr ? &naming_reader_ptr->rules() : nullptr,
                                  args.dihedralBackbone, args.dihedralSidechain, args.dihedralPlanarity, mode);
    }

    // Sets the particle charge to user-defined value.
    if (args.useUserCharge())
    {
        logging::status("Setting particle charge to user defined value: %.f.", args.charge);
        topology.particles().set_charges(args.charge);
    }

    // Sets particle dynamic state to false is user said so.
    if (args.isStatic)
    {
        logging::status("Setting particle mode to static.");
        topology.particles().set_dynamic(false);
    }

    // Writes output files.
    biospring::io::writeTopology(args.pathOutputList, topology, args.writePdbConect);

    return EXIT_SUCCESS;
}

CommandLineArguments::CommandLineArguments(const std::string & name, const argparse::description_t & description,
                                           const std::string & version)
    : CommandLineArgumentsBase(name, description, version), pathTopology(""), pathForceField(""), pathGroup(""),
      pathRigidBody(""), pathsBondedInteraction(0), pathStaticHydrogenBond(""), pathOutputList(0), cutoff(-1.0),
      stiffness(1.0), charge(0.0), isStatic(false), addStaticDisulfide(false), ignoreDuplicates(false),
      ignoreMissing(false), writePdbConect(false), dihedral(false), dihedralBackbone(false),
      dihedralSidechain(false), dihedralPlanarity(false), bondStiffness()
{
    argparse::Argument topology = argparse::Argument()
                                      .name_short("-s")
                                      .name_long("--topology")
                                      .description("input topology file; format is selected by extension: .nc, .pdb or .pqr")
                                      .metavar("INPUT_FILE")
                                      .argument_type(argparse::ArgumentType::PATH_INPUT)
                                      .required(true);

    argparse::Argument output = argparse::Argument()
                                    .name_short("-o")
                                    .name_long("--output")
                                    .description("output file name(s); format is selected by extension: .nc, .cdl, .pdb or .pqr")
                                    .metavar("OUTPUT_FILE")
                                    .number_of_arguments("+")
                                    .argument_type(argparse::ArgumentType::PATH_OUTPUT)
                                    .default_value("system.nc");

    argparse::Argument forcefield = argparse::Argument()
                                        .name_short("-ff")
                                        .name_long("--ff")
                                        .description("non-bonded interaction parameter file: per-atom-type charge/"
                                                      "radius/epsilon/mass (steric, electrostatic, hydrophobicity, "
                                                      "IMP), a .ff or .nbi.ff file (synonym: -nonbondedinteraction/"
                                                      "--nonbondedinteraction)")
                                        .metavar("INPUT_FILE")
                                        .argument_type(argparse::ArgumentType::PATH_INPUT);

    // Synonym for --ff, spelled out for clarity against --bondedinteraction:
    // both write to pathForceField (see parseCommandLine), specifying both
    // at once is a conflict.
    argparse::Argument nonbondedinteraction =
        argparse::Argument()
            .name_short("-nonbondedinteraction")
            .name_long("--nonbondedinteraction")
            .description("synonym for -ff/--ff: a .ff or .nbi.ff file with non-bonded interaction parameters "
                          "(charge/radius/epsilon/mass -- steric, electrostatic, hydrophobicity, IMP)")
            .metavar("INPUT_FILE")
            .argument_type(argparse::ArgumentType::PATH_INPUT);

    argparse::Argument grp = argparse::Argument()
                                 .name_short("-grp")
                                 .name_long("--grp")
                                 .description("particles definition file")
                                 .metavar("INPUT_FILE")
                                 .argument_type(argparse::ArgumentType::PATH_INPUT);

    argparse::Argument cutoff = argparse::Argument()
                                    .name_short("-cutoff")
                                    .name_long("--cutoff")
                                    .description("cutoff in Angstroms for spring creation (< 0 means no spring)")
                                    .argument_type(argparse::ArgumentType::REAL)
                                    .default_value("-1.0");

    argparse::Argument rigidbody = argparse::Argument()
                                       .name_short("-rigidbody")
                                       .name_long("--rigidbody")
                                       .description("create springs from a .rbody rigid-body-group file instead of "
                                                     "a cutoff; exclusive with -cutoff/--cutoff")
                                       .metavar("INPUT_FILE")
                                       .argument_type(argparse::ArgumentType::PATH_INPUT);

    argparse::Argument bondedinteraction =
        argparse::Argument()
            .name_short("-bondedinteraction")
            .name_long("--bondedinteraction")
            .description("bonded interaction parameter file(s): AMBER's torsion terms, tabulated "
                          "translated from a real force field (e.g. AMBER), a .bi.ff file. "
                          "Takes SEVERAL files, because the generated ones are per polymer type -- a "
                          "protein+RNA system passes both, and they must not be concatenated by hand since "
                          "each numbers its tables from 0. "
                          "Applies none of it by itself -- see -dihedralbackbone/"
                          "-dihedralsidechain (or -dihedral, a shorthand for both dihedral flags), each an "
                          "independent opt-in; requires -rigidbody/--rigidbody")
            .metavar("INPUT_FILE")
            .number_of_arguments("+")
            .argument_type(argparse::ArgumentType::PATH_INPUT);

    argparse::Argument dihedral_ = argparse::StoreTrueArgument(
        "-dihedral", "--dihedral",
        "with -bondedinteraction, apply every torsion family on top of -rigidbody's mesh -- shorthand for "
        "-dihedralbackbone, -dihedralsidechain and -dihedralplanarity together. Bonds and angles stay at "
        "-rigidbody's uniform value; only the dihedral wells become real. Has no effect without "
        "-bondedinteraction");

    argparse::Argument dihedralbackbone_ = argparse::StoreTrueArgument(
        "-dihedralbackbone", "--dihedralbackbone",
        "with -bondedinteraction, apply the backbone families only (phi/psi/omega, and the nucleic "
        "backbone and sugar); has no effect without "
        "-bondedinteraction");

    argparse::Argument dihedralsidechain_ = argparse::StoreTrueArgument(
        "-dihedralsidechain", "--dihedralsidechain",
        "with -bondedinteraction, apply the side-chain families only (chi1-4, and the nucleic chi); "
        "has no effect without "
        "-bondedinteraction");

    argparse::Argument dihedralplanarity_ = argparse::StoreTrueArgument(
        "-dihedralplanarity", "--dihedralplanarity",
        "with -bondedinteraction, apply the PLANARITY impropers only; "
        "has no effect without -bondedinteraction");

    argparse::Argument bondstiffness_ =
        argparse::Argument()
            .name_short("-bondstiffness")
            .name_long("--bondstiffness")
            .description("with -bondedinteraction, give the springs AMBER's own bond force constants instead "
                         "of the uniform -stiffness. Creates NO spring: -rigidbody's mesh already carries "
                         "every bond and every valence angle, and this only replaces the stiffness of the "
                         "spring that is already there. 'heavy' retunes the bonds between heavy atoms only, "
                         "which leaves the timestep alone (the shortest period in the mesh is an amine's "
                         "H...H 1-3 pair, untouched); 'all' retunes every bond it names and needs a timestep "
                         "about 2.2x shorter. Default: off")
            .argument_type(argparse::ArgumentType::STRING)
            .default_value("");

    argparse::Argument stiffness = argparse::Argument()
                                       .name_short("-stiffness")
                                       .name_long("--stiffness")
                                       .description("spring stiffness, in kJ.mol-1.A-2 (default 1.0 for a "
                                                    "-cutoff network, 650 with -rigidbody)")
                                       .argument_type(argparse::ArgumentType::REAL)
                                       .default_value("1.0");

    argparse::Argument charge = argparse::Argument()
                                    .name_short("-charge")
                                    .name_long("--charge")
                                    .description("override force field values for particle charge, in elementary charge units (e)")
                                    .default_value("0.0")
                                    .argument_type(argparse::ArgumentType::REAL);

    argparse::Argument static_ =
        argparse::StoreTrueArgument("-static", "--static", "should the particles be freezed during the simulation");

    argparse::Argument ignore_duplicate = argparse::StoreTrueArgument(
        "-ignore-duplicate", "--ignore-duplicate", "ignore duplicate particles when reducing to coarse grain");

    argparse::Argument ignore_missing =
        argparse::StoreTrueArgument("-ignore-missing", "--ignore-missing", "ignore missing particles when reducing to coarse grain");

    argparse::Argument pdbconect = argparse::StoreTrueArgument(
        "-pdbconect", "--pdbconect",
        "when writing PDB output, add CONECT records for the springs at the end of the PDB file");

    _parser.add_argument(topology);
    _parser.add_argument(output);
    _parser.add_argument(forcefield);
    _parser.add_argument(nonbondedinteraction);
    _parser.add_argument(grp);
    _parser.add_argument(cutoff);
    _parser.add_argument(rigidbody);
    _parser.add_argument(bondedinteraction);
    _parser.add_argument(dihedral_);
    _parser.add_argument(dihedralbackbone_);
    _parser.add_argument(dihedralsidechain_);
    _parser.add_argument(dihedralplanarity_);
    _parser.add_argument(bondstiffness_);
    _parser.add_argument(stiffness);
    _parser.add_argument(charge);
    _parser.add_argument(static_);
    _parser.add_argument(ignore_duplicate);
    _parser.add_argument(ignore_missing);
    argparse::Argument static_hbond =
        argparse::Argument()
            .name_short("-static-hbond")
            .name_long("--static-hbond")
            .description("give every bond the structure DECLARES between a donor and an acceptor of the "
                         "given .hbond table the force constant of a hydrogen bond (60 kJ.mol-1.A-2) "
                         "instead of -stiffness; creates no spring and searches for nothing")
            .metavar("INPUT_FILE")
            .argument_type(argparse::ArgumentType::PATH_INPUT);

    argparse::Argument static_disulfide = argparse::StoreTrueArgument(
        "-static-disulfide", "--static-disulfide",
        "give every bond the structure DECLARES between two cysteine sulfurs the force constant of a "
        "disulfide bridge (1389.1 kJ.mol-1.A-2) instead of -stiffness; creates no spring and searches "
        "for nothing");

    _parser.add_argument(pdbconect);
    _parser.add_argument(static_hbond);
    _parser.add_argument(static_disulfide);
}

void CommandLineArguments::parseCommandLine(int argc, const char * const argv[])
{
    _parser.parse_arguments(argc, argv);
    pathTopology = _parser.get_option_value<std::string>("--topology");
    pathOutputList = _parser.get_option_value<std::vector<std::string>>("--output");
    pathForceField = _parser.get_option_value<std::string>("--ff");
    {
        // --nonbondedinteraction is a plain synonym for --ff (see argument
        // definitions above): merge it in, dying on a conflict rather than
        // silently picking one.
        const std::string synonym = _parser.get_option_value<std::string>("--nonbondedinteraction");
        if (!synonym.empty())
        {
            if (!pathForceField.empty())
            {
                _parser.print_help();
                _parser.die("-ff/--ff and -nonbondedinteraction/--nonbondedinteraction are synonyms -- specify "
                            "only one");
            }
            pathForceField = synonym;
        }
    }
    pathGroup = _parser.get_option_value<std::string>("--grp");
    pathRigidBody = _parser.get_option_value<std::string>("--rigidbody");
    // Gated on option_was_provided, and empties dropped: an unset multi-value
    // option does not come back as an empty vector, it comes back holding one
    // empty string, which every "did the user ask for this?" test below would
    // read as yes.
    if (_parser.option_was_provided("--bondedinteraction"))
        for (const std::string & path : _parser.get_option_values<std::string>("--bondedinteraction"))
            if (!path.empty())
                pathsBondedInteraction.push_back(path);

    try
    {
        cutoff = _parser.get_option_value<float>("--cutoff");
    }
    catch (const std::invalid_argument & e)
    {
        std::string message = "Invalid argument: --cutoff must be a float (got '" +
                              _parser.get_option_value<std::string>("--cutoff") + "')";
        _parser.die(message);
    }

    try
    {
        charge = _parser.get_option_value<float>("--charge");
    }
    catch (const std::exception & e)
    {
        std::string message = "Invalid argument: --charge must be a float (got '" +
                              _parser.get_option_value<std::string>("--charge") + "')";
        _parser.die(message);
    }

    try
    {
        stiffness = _parser.get_option_value<float>("--stiffness");
    }
    catch (const std::exception & e)
    {
        std::string message = "Invalid argument: --stiffness must be a float (got '" +
                              _parser.get_option_value<std::string>("--stiffness") + "')";
        _parser.die(message);
    }

    // A rigid-body mesh needs a stiffness of its own order. The generic
    // default of 1.0 kJ.mol-1.A-2 suits a soft elastic network built from a
    // distance cutoff and is meaningless here -- it does not hold a bond, let
    // alone a valence angle. 650 is the measured working value: it keeps each
    // system's best timestep (3 fs on a protein, 2 fs on a nucleic acid) and
    // is within 0.1 deg of the best achievable well fidelity on both. See
    // doc/MSP_Options.md for the measurement and for when to depart from it.
    //
    // Only the default moves. An explicit -stiffness is honoured whatever it
    // says, so nothing that already passes one changes behaviour.
    if (!pathRigidBody.empty() && !_parser.get_option("--stiffness").is_set())
    {
        stiffness = RIGIDBODY_DEFAULT_STIFFNESS;
    }

    isStatic = _parser.get_option("--static").is_set();

    ignoreDuplicates = _parser.get_option("--ignore-duplicate").is_set();
    ignoreMissing = _parser.get_option("--ignore-missing").is_set();
    writePdbConect = _parser.get_option("--pdbconect").is_set();
    pathStaticHydrogenBond = _parser.get_option_value<std::string>("--static-hbond");
    addStaticDisulfide = _parser.get_option("--static-disulfide").is_set();
    dihedral = _parser.get_option("--dihedral").is_set();
    dihedralBackbone = _parser.get_option("--dihedralbackbone").is_set();
    dihedralSidechain = _parser.get_option("--dihedralsidechain").is_set();
    dihedralPlanarity = _parser.get_option("--dihedralplanarity").is_set();
    bondStiffness = _parser.get_option_value<std::string>("--bondstiffness");

    // --rigidbody and --cutoff are two incompatible strategies for building
    // the spring network: dies if both are given.
    if (!pathRigidBody.empty() && useUserCutoff() && cutoff > 0)
    {
        _parser.print_help();
        _parser.die("-rigidbody/--rigidbody is exclusive with -cutoff/--cutoff");
    }

    // -bondedinteraction only retunes/extends -rigidbody's springs in place;
    // it does not build an independent spring network, so it cannot be used
    // without it.
    if (!pathsBondedInteraction.empty() && pathRigidBody.empty())
    {
        _parser.print_help();
        _parser.die("-bondedinteraction/--bondedinteraction requires -rigidbody/--rigidbody");
    }

    // -dihedral[backbone|sidechain|planarity] only mean something
    // alongside -bondedinteraction, and apply nothing unless at least one is
    // given. -dihedral is a pure convenience alias, resolved here rather
    // than passed down as its own concept: BondedForceFieldReader only ever
    // sees the two resolved per-family booleans.
    dihedralBackbone = dihedralBackbone || dihedral;
    dihedralSidechain = dihedralSidechain || dihedral;
    dihedralPlanarity = dihedralPlanarity || dihedral;

    if ((dihedralBackbone || dihedralSidechain || dihedralPlanarity) && pathsBondedInteraction.empty())
    {
        _parser.print_help();
        _parser.die("-dihedral/-dihedralbackbone/-dihedralsidechain/-dihedralplanarity require "
                    "-bondedinteraction/--bondedinteraction");
    }

    if (!bondStiffness.empty())
    {
        if (bondStiffness != "heavy" && bondStiffness != "all")
            _parser.die("-bondstiffness takes 'heavy' or 'all' (got '" + bondStiffness + "')");
        if (pathsBondedInteraction.empty())
            _parser.die("-bondstiffness/--bondstiffness requires -bondedinteraction/--bondedinteraction: the "
                        "bond force constants are STIFFNESS records of the .bi.ff file");
    }
    // -bondstiffness reads the file's STIFFNESS records, as the check just above
    // says itself, so it is a second way for the .bi.ff to be applied. Without
    // this clause the warning fired next to the reader's own report of 1375
    // springs retuned, and contradicted it three lines later.
    if (!pathsBondedInteraction.empty() && !dihedralBackbone && !dihedralSidechain && !dihedralPlanarity
        && bondStiffness.empty())
        logging::warning("-bondedinteraction/--bondedinteraction given without -dihedral* or "
                         "-bondstiffness -- nothing from the .bi.ff file will actually be applied.");

    // Reduce file and force field should be provided together.
    // Dies if not the case.
    if (!pathGroup.empty() && pathForceField.empty())
    {
        _parser.print_help();
        _parser.die("--ff <file> is mandatory when --grp is provided");
    }
    if (!pathForceField.empty() && pathGroup.empty())
    {
        _parser.print_help();
        _parser.die("--grp <file> is mandatory when --ff is provided");
    }

    if (writePdbConect)
    {
        bool hasPdbOutput = false;
        for (const auto & path : pathOutputList)
        {
            if (biospring::utils::path::getExtension(path) == "pdb")
            {
                hasPdbOutput = true;
                break;
            }
        }

        if (!hasPdbOutput)
        {
            _parser.print_help();
            _parser.die("--pdbconect requires at least one PDB output file in -o/--output");
        }
    }
}

void biospring::pdb2spn::CommandLineArguments::printArgumentValues() const
{
    logging::status("Running pdb2spn with arguments:");
    logging::info("    topology: %s", pathTopology.c_str());
    if (pathOutputList.size() > 1)
    {
        logging::info("    output files:");
        for (const auto & path : pathOutputList)
        {
            logging::info("        - %s", path.c_str());
        }
    }
    else
    {
        logging::info("    output file: %s", pathOutputList[0].c_str());
    }
    if (!pathRigidBody.empty())
    {
        logging::info("    rigid-body groups: %s", pathRigidBody.c_str());
        if (!pathsBondedInteraction.empty())
        {
            for (const std::string & path : pathsBondedInteraction)
                logging::info("    bonded interaction (tabulated torsions): %s", path.c_str());
            logging::info("        dihedral backbone: %s", dihedralBackbone ? "enabled" : "disabled");
            logging::info("        dihedral sidechain: %s", dihedralSidechain ? "enabled" : "disabled");
            logging::info("        dihedral planarity: %s", dihedralPlanarity ? "enabled" : "disabled");
        }
    }
    else if (cutoff < 0)
        logging::info("    cutoff: %.1f (no spring will be created)", cutoff);
    else
        logging::info("    cutoff: %.1f", cutoff);

    logging::info("    spring stiffness: %.2f", stiffness);
    logging::info("    particle charge: %.2f", charge);

    if (isStatic)
        logging::info("    static particles: yes");
    else
        logging::info("    static particles: no");

    if (writePdbConect)
        logging::info("    PDB CONECT records: enabled for PDB output file(s)");
    else
        logging::info("    PDB CONECT records: disabled");

    if (pathGroup.size())
    {
        logging::info("    coarse grain reduction: true");
        logging::info("        reduce file: %s", pathGroup.c_str());
        logging::info("        force field file: %s", pathForceField.c_str());
        if (ignoreDuplicates)
            logging::info("        ignore duplicate particles: yes");
        else
            logging::info("        ignore duplicate particles: no");
        if (ignoreMissing)
            logging::info("        ignore missing particles: yes");
        else
            logging::info("        ignore missing particles: no");
    }
    else
    {
        logging::info("    coarse grain reduction: false");
    }
}

} // namespace pdb2spn
} // namespace biospring

//
// All-atom to coarse grain reduction.
// Modifies the topology in place.
//
void biospring::pdb2spn::reduceToCoarseGrain(topology::Topology & top, const CommandLineArguments & args)
{
    biospring::reduce::ReductionParameters params;
    params.pathForceField = args.pathForceField;
    params.pathGroup = args.pathGroup;
    params.ignoreDuplicate = args.ignoreDuplicates;
    params.ignoreMissing = args.ignoreMissing;

    logging::status("Reducing input topology to coarse grain");
    biospring::reduce::Reducer reducer(top);
    reducer.reduce(params);
    // Springs the input file already carried (a coarse-grained PDB's CONECT
    // records) are re-drawn between grains by the reducer itself; this
    // assignment then transfers them by unique id, not by position. Reading
    // them back off `top` before this line would still see the pre-reduction
    // ones.
    top = reducer.target_topology();
    logging::info("Number of particles after reduction: %d", top.number_of_particles());
}
