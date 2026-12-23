#include <gtest/gtest.h>

#include <cmath>
#include <cstdio>
#include <fstream>
#include <string>
#include <utility>

#include "configuration/Configuration.hpp"
#include "forcefield/energy/hydrogenbond.hpp"
#include "spn/Reaction.h"
#include "spn/SpringNetwork.h"
// For the one test below that checks the device survives a bond forming with
// the 1-4 factor on. test-SpringNetworkOpenCL.cpp's hasOpenCLDevice() sits in
// its own anonymous namespace and the geometry builder this file needs is
// ninety lines long, so the ten-line device probe is duplicated below rather
// than the builder moved.
//
// Guarded, because this header and the cl:: types it brings in only exist when
// the backend is built: unguarded, it broke every build configured without
// OPENCL_SUPPORT, which is the default.
#ifdef OPENCL_SUPPORT
#include "SpringNetworkOpenCL.h"
#endif // OPENCL_SUPPORT

#include "TempPath.h"

using namespace biospring;

namespace
{

// A .react holding only what this is about: the peptide plane ahead of an
// alanine. Written to a temporary file rather than pointing at the shipped
// data/reducerules/ProteinPeptideBond.react, so the test says in one place what
// it expects the templates to be and does not fail the day that file gains an
// unrelated reaction.
//
// WRITTEN PER TEST, and rewritable. The criteria a test varies -- the dwell, the
// ramp, what leaves -- used to be .msp fields a case could override between
// build() and a second setup(). They are records of this file now, so a case
// that needs different ones rewrites the file and calls setup() again, which
// re-reads it.
class ReactionFile
{
  public:
    ReactionFile() : _path(biospring::tests::temp_path(".react")) { write(); }
    ~ReactionFile() { std::remove(_path.c_str()); }

    // `site` replaces the electrophile's SITE record wholesale, which is how the
    // one case that cares proves the FILE decides the attack geometry and not
    // whatever the particles were tagged with.
    void write(unsigned dwell = 1, unsigned ramp = 0, const std::string & sleep = "", float distance = 3.2f,
               float weight = 0.5f, const std::string & site = "SITE     E    EO    ^ECA:75",
               const std::string & stroke = "", double energy = 0.0, const std::string & bond = "",
               const std::string & breaks = "", double place = -1.0)
    {
        std::ofstream out(_path);
        out << "REACTION peptide_bond\n"
            << "PRE\n"
            // The same six atoms the retired 'A_PSI ALA CA C O +N +H +CA' named,
            // by their plain names: a label resolves against the name carried and
            // then the name carried before a .grp renamed it.
            << "ATOM     E    C\n"
            << "ATOM     EO   O     E\n"
            << "ATOM     ECA  CA    E\n"
            << "ATOM     N    N\n"
            << "ATOM     NH   H     N\n"
            << "ATOM     NCA  CA    N\n"
            // Declared and deliberately NOT in the MESH below: the mesh springs
            // every pair of its own labels, so a STROKE naming two of them always
            // finds a spring the mesh has just made.
            << "ATOM     OXT  OXT   E\n"
            << site << "\n"
            << "SITE     N    NCA\n"
            << "PAIR     E    N\n"
            << "DISTANCE " << distance << "\n"
            << "WEIGHT   " << weight << "\n"
            << "DWELL    " << dwell << "\n"
            << "FREE     N\n"
            << "REPEAT   0\n"
            << "POST\n"
            << "LENGTH   E    N     1.329\n"
            << "ANGLE    ECA  E     N     116.2\n"
            << "ANGLE    E    N     NCA   121.7\n"
            << "TORSION  ECA  E     N     NCA   180.0\n"
            << "MESH     E    EO    ECA   N     NH    NCA\n";
        if (!sleep.empty())
            out << "SLEEP    " << sleep << "\n";
        if (!breaks.empty())
            out << "BREAK    " << breaks << "\n";
        if (place >= 0.0)
            out << "PLACE    " << place << "\n";
        if (!stroke.empty())
            out << stroke << "\n";
        if (!bond.empty())
            out << bond << "\n";
        if (energy != 0.0)
            out << "ENERGY   " << energy << "\n";
        out << "RAMP     " << ramp << "\n";
        out.close();
    }

    const std::string & path() const { return _path; }

  private:
    std::string _path;
};

unsigned place(spn::SpringNetwork & network, const std::string & name, unsigned resid, const Vector3f & position,
               const std::string & resname = "ALA")
{
    spn::Particle p;
    p.setName(name);
    p.setResName(resname);
    p.setChainName("A");
    p.setResId(resid);
    p.setPosition(position);
    p.setMass(12.0f);
    p.setRadius(1.7f);
    p.setEpsilon(0.5f);
    network.addParticle(p);
    return network.getNumberOfParticles() - 1;
}

// Two alanines: one bringing a carbonyl, the other a free amine. The carbonyl
// sits in the xy plane, so its sp2 NORMAL is z, and the amine is placed on that
// normal -- which is the Burgi-Dunitz approach, and the only place an
// out-of-plane lobe site scores.
//
// `attack` is how far up the normal the nitrogen sits, in A. Large puts it out
// of range; `inPlane` instead puts it in the carbonyl's own plane at the same
// distance, where the angular factor must kill it however close it gets.
struct Pair
{
    unsigned ca1, c, o, oxt, n, h, ca2;
    // The tRNA stand-in, when `ester` is asked for: the 3' oxygen esterified to
    // the carbonyl carbon, and the ribose carbon it stays on.
    unsigned o3 = 0, c3 = 0;
};

Pair build(spn::SpringNetwork & network, configuration::Configuration & config, ReactionFile & rules,
           float attack, bool inPlane, unsigned dwell, unsigned ramp, unsigned steps, bool ester = false,
           const std::string & site = "SITE     E    EO    ^ECA:75", bool scale14 = false)
{
    Pair idx;
    // Residue 1: the carbonyl, in the xy plane. C at the origin, O along -x-ish
    // and CA on the other side, the ideal trans geometry this file also ramps
    // towards.
    idx.ca1 = place(network, "CA", 1, {-0.6725f, 1.3687f, 0.0f});
    idx.c = place(network, "C", 1, {0.0f, 0.0f, 0.0f});
    idx.o = place(network, "O", 1, {-0.6705f, -1.0324f, 0.0f});
    // The leaving group: a carboxyl's second oxygen, bound to the same carbon.
    // Not named by the _PSI rule, so it takes no part in the peptide plane --
    // it is there to be let go of.
    // An ESTERIFIED carboxyl has no free OXT: its second oxygen IS the ester
    // oxygen, and it belongs to the ribose. Giving the fixture both would be a
    // molecule that cannot exist, and would only be testing which of two
    // impossible candidates the rule happens to pick.
    idx.oxt = ester ? 0u : place(network, "OXT", 1, {-1.2800f, 0.7400f, 0.9000f});
    if (ester)
    {
        // Every particle has to exist before any spring does, so the tRNA
        // stand-in is placed here rather than bolted on afterwards.
        idx.o3 = place(network, "O3'", 90, {0.3000f, -1.2000f, 0.3500f}, "RIB");
        idx.c3 = place(network, "C3'", 90, {-0.8000f, -1.8000f, 0.9500f}, "RIB");
    }

    // Residue 2: the amine, on the carbonyl's normal (or in its plane). Its own
    // two atoms are placed RELATIVE to the approach axis, not in fixed
    // directions, so the nitrogen's lone pair points back at the carbon by the
    // same angle in both cases -- otherwise the in-plane test would be refused
    // by the nitrogen's angle and would say nothing about the carbon's.
    const Vector3f axis = inPlane ? Vector3f(1.0f, 0.0f, 0.0f) : Vector3f(0.0f, 0.0f, 1.0f);
    const Vector3f side = inPlane ? Vector3f(0.0f, 0.0f, 1.0f) : Vector3f(1.0f, 0.0f, 0.0f);
    const Vector3f other = Vector3f(0.0f, 1.0f, 0.0f);
    const Vector3f approach = axis * attack;
    idx.n = place(network, "N", 2, approach);
    idx.h = place(network, "H", 2, approach + other * 0.7f + axis * 0.5f);
    idx.ca2 = place(network, "CA", 2, approach + side * 0.8f + axis * 1.2f);

    // The carbonyl carbon's Burgi-Dunitz site: axis from its own oxygen, plane
    // fixed by CA, lobes OUT of that plane at 75 degrees -- 105 degrees of the
    // C=O axis, because e1 points away from O.
    network.getParticle(idx.c).setAntecedentIndex(static_cast<int>(idx.o));
    network.getParticle(idx.c).setAntecedentIndex2(static_cast<int>(idx.ca1));
    network.getParticle(idx.c).setLobes(spn::Particle::HBOND_LOBES_OUT_OF_PLANE, 75.0f);

    // The nitrogen's lone pair: one antecedent, so the direction is the CA->N
    // axis extended, and CA2 is placed so that it points back at the carbon.
    network.getParticle(idx.n).setAntecedentIndex(static_cast<int>(idx.ca2));

    // The two residues' own internal springs, so each is a body rather than
    // three free points. Nothing crosses between them: that is what the bond
    // has to create.
    const auto tie = [&](unsigned a, unsigned b)
    { network.addSpring(a, b, (network.getParticle(a).getPosition() - network.getParticle(b).getPosition()).norm(), 650.0f); };
    if (ester)
    {
        tie(idx.o3, idx.c3);   // the ribose's own bond, which must SURVIVE
        tie(idx.o3, idx.c);    // the ester, which must BREAK
        // And one more across, which does NOT involve the leaving atom: holding
        // an aminoacyl in place takes more than one spring, the ester alone
        // leaves it free to swivel. It must break too -- a peptide that
        // transfers takes leave of the whole tRNA, not of one oxygen.
        tie(idx.ca1, idx.c3);
    }
    else
    {
        tie(idx.c, idx.oxt);
        tie(idx.ca1, idx.oxt);
    }
    tie(idx.ca1, idx.c);
    tie(idx.c, idx.o);
    tie(idx.ca1, idx.o);
    tie(idx.n, idx.h);
    tie(idx.n, idx.ca2);
    tie(idx.h, idx.ca2);

    config = configuration::defaultConfiguration();
    // Set BEFORE setup(), which is where the 1-4 set is derived from the mesh:
    // a caller enabling it afterwards would get an empty set.
    config.scale14.enable = scale14;
    config.sim.nbsteps = steps;
    config.sim.timestep = 1.0;
    config.spring.enable = true;
    config.viscosity.enable = true;
    config.viscosity.value = 0.5;
    // The criteria are records of the .react now, so they are written into it
    // rather than set here: a .msp that carried them could disagree with the
    // templates they belong to.
    rules.write(dwell, ramp, "", 3.2f, 0.5f, site);
    config.reaction.enable = true;
    config.reaction.path = rules.path();
    config.reaction.group = "peptide_bond";
    config.reaction.stiffness = 650.0;
    network.setup(config);
    return idx;
}

#ifdef OPENCL_SUPPORT
// Duplicated from test-SpringNetworkOpenCL.cpp deliberately: see the include
// note at the top.
bool hasDevice()
{
    std::vector<cl::Platform> platforms;
    try
    {
        cl::Platform::get(&platforms);
    }
    catch (...)
    {
        return false;
    }
    for (auto & platform : platforms)
    {
        std::vector<cl::Device> devices;
        try
        {
            platform.getDevices(CL_DEVICE_TYPE_ALL, &devices);
        }
        catch (...)
        {
            continue;
        }
        if (!devices.empty())
            return true;
    }
    return false;
}
#endif // OPENCL_SUPPORT

} // namespace

// The whole point of stage two: the bond is made, and it is made of the SAME
// springs the model would have had all along.
TEST(PeptideBond, FormsTheFifteenSpringsOfItsOwnPsiRule)
{
    ReactionFile rules;
    spn::SpringNetwork network;
    configuration::Configuration config;
    const Pair idx = build(network, config, rules, 2.9f, false, 1, 0, 2);

    const unsigned before = network.getNumberOfSprings();
    network.run();

    ASSERT_EQ(network.getReaction().getNumberOfBonds(), 1u)
        << "no bond formed at 2.9 A on the normal, which IS the attack conformation; closest approach "
        << network.getReaction().getClosestApproach() << " A, best weight "
        << network.getReaction().getBestWeight();

    // Six atoms pairwise is fifteen springs, of which six already existed (the
    // two residues' own), so nine are new.
    EXPECT_EQ(network.getNumberOfSprings() - before, 9u)
        << "the _PSI group is six atoms sprung pairwise; six of the fifteen were already there";

    // And they are on the right atoms: every pair among the six, and nothing
    // reaching outside them.
    const unsigned six[6] = {idx.ca1, idx.c, idx.o, idx.n, idx.h, idx.ca2};
    for (unsigned a : six)
        for (unsigned b : six)
            if (a != b)
                EXPECT_TRUE(network.getParticle(a).isInSpringNeighbors(b))
                    << "particles " << a << " and " << b << " of the peptide plane are not sprung together";
}

// A bond that forms because two atoms happened to be close, whatever the angle,
// would be a distance criterion wearing a chemistry name.
TEST(PeptideBond, RefusesAnApproachInTheCarbonylPlane)
{
    ReactionFile rules;
    spn::SpringNetwork network;
    configuration::Configuration config;
    build(network, config, rules, 2.9f, true, 1, 0, 2);

    const unsigned before = network.getNumberOfSprings();
    network.run();

    EXPECT_EQ(network.getReaction().getNumberOfBonds(), 0u)
        << "bonded from inside the sp2 plane, where a nucleophile cannot reach the pi*";
    EXPECT_EQ(network.getNumberOfSprings(), before) << "springs were created for a bond that must not have formed";
    // The distance condition WAS met, so this test is about the angle and not
    // about the pair being out of range.
    EXPECT_LT(network.getReaction().getClosestApproach(), network.getReaction().getDistanceCriterion())
        << "the pair was out of range, so the angular condition was never the thing being tested";
    EXPECT_LT(network.getReaction().getBestWeight(), network.getReaction().getWeightCriterion());
}

// Too far is too far, however good the angle.
TEST(PeptideBond, RefusesAnApproachOutOfRange)
{
    ReactionFile rules;
    spn::SpringNetwork network;
    configuration::Configuration config;
    build(network, config, rules, 6.0f, false, 1, 0, 2);

    network.run();
    EXPECT_EQ(network.getReaction().getNumberOfBonds(), 0u);
    EXPECT_GT(network.getReaction().getClosestApproach(), network.getReaction().getDistanceCriterion());
}

// The dwell is what separates an approach from a fly-by, so it has to be a
// count of steps and not a formality.
TEST(PeptideBond, WaitsForTheDwellAndThenFormsExactlyOnce)
{
    ReactionFile rules;
    const unsigned DWELL = 40;

    {
        spn::SpringNetwork tooshort;
        configuration::Configuration config;
        build(tooshort, config, rules, 2.9f, false, DWELL, 0, DWELL - 1);
        tooshort.run();
        EXPECT_EQ(tooshort.getReaction().getNumberOfBonds(), 0u)
            << "formed after " << DWELL - 1 << " steps although the dwell is " << DWELL;
    }
    {
        spn::SpringNetwork longenough;
        configuration::Configuration config;
        build(longenough, config, rules, 2.9f, false, DWELL, 0, 4 * DWELL);
        longenough.run();
        // Exactly one: the pair must leave both candidate sets the moment it
        // bonds, or the next step makes the same bond again -- fifteen more
        // springs on the same six atoms, at whatever length they then have.
        EXPECT_EQ(longenough.getReaction().getNumberOfBonds(), 1u)
            << "a run four times the dwell made " << longenough.getReaction().getNumberOfBonds() << " bonds";
        ASSERT_FALSE(longenough.getReaction().getBonds().empty());
        EXPECT_GE(longenough.getReaction().getBonds().front().step, DWELL)
            << "formed before the dwell had elapsed";
    }
}

// Born where the atoms already are, so that making a bond does not create
// energy: at 650 kJ/mol/A2 the 1.6 A between an attack distance and a peptide
// bond would be 830 kJ/mol appearing inside one timestep.
TEST(PeptideBond, CostsNoEnergyAtTheInstantItForms)
{
    ReactionFile rules;
    spn::SpringNetwork network;
    configuration::Configuration config;
    const Pair idx = build(network, config, rules, 2.9f, false, 1, 0, 2);
    network.run();

    ASSERT_EQ(network.getReaction().getNumberOfBonds(), 1u);
    const auto & bond = network.getReaction().getBonds().front();
    for (size_t k = 0; k < bond.springs.size(); ++k)
    {
        const spn::Spring & s = network.getSpring(bond.springs[k]);
        EXPECT_NEAR(s.getEquilibrium(), bond.born[k], 1e-4f)
            << "spring " << k << " was not born at the length its two atoms already had";
    }
    // And the new C-N spring is the attack distance, not a peptide bond yet.
    EXPECT_NEAR((network.getParticle(idx.c).getPosition() - network.getParticle(idx.n).getPosition()).norm(), 2.9f,
                0.2f);
}

// The thermostatted path is a DIFFERENT function: computeStep() hands over to
// computeStepBAOAB() and returns, so anything called only at the end of the
// first never runs under a thermostat. It went unnoticed because every other
// test here runs without one -- and a thermostat is exactly how one asks for
// the case this whole term is about, two molecules warm enough to meet.
TEST(PeptideBond, FormsUnderAThermostatToo)
{
    ReactionFile rules;
    spn::SpringNetwork network;
    configuration::Configuration config;
    build(network, config, rules, 2.9f, false, 1, 0, 50);
    config.thermostat.enable = true;
    config.thermostat.temperature = 50.0;   // warm enough to move, cold enough
    network.setup(config);                  // to leave the attack geometry alone

    network.run();

    EXPECT_EQ(network.getReaction().getNumberOfBonds(), 1u)
        << "no bond under a thermostat, where the same fixture makes one without; "
        << "closest " << network.getReaction().getClosestApproach() << " A, weight "
        << network.getReaction().getBestWeight();
}

// PEPTIDYL TRANSFER. The leaving group of an aminoacyl-tRNA is not part of the
// amino acid at all: it is the 3' OXYGEN OF THE tRNA, and what breaks is the
// single ester bond between them. The oxygen stays on its own ribose -- the
// peptide transfers to the other tRNA and this one is left deacylated.
//
// So the rule cannot be "an atom of the electrophile's residue departs". It is
// "the atom BONDED to the electrophile leaves, and what breaks is its springs
// to the electrophile's residue" -- which for a free acid's OXT is all of them
// and for an ester's O3' is exactly one. Both cases below, from one rule.
TEST(PeptideBond, BreaksTheEsterAndLeavesTheOxygenOnItsRibose)
{
    ReactionFile rules;
    spn::SpringNetwork network;
    configuration::Configuration config;
    const unsigned RAMP = 40;
    const Pair idx = build(network, config, rules, 2.9f, false, 1, RAMP, RAMP + 10, true);
    rules.write(1, RAMP, "OXT O3'");
    network.setup(config);

    ASSERT_TRUE(network.getParticle(idx.o3).isInSpringNeighbors(idx.c));
    ASSERT_TRUE(network.getParticle(idx.o3).isInSpringNeighbors(idx.c3));

    network.run();

    ASSERT_EQ(network.getReaction().getNumberOfBonds(), 1u);
    EXPECT_FALSE(network.getParticle(idx.o3).isInSpringNeighbors(idx.c))
        << "the ester did not break, so the peptide is still held by the tRNA that gave it";
    EXPECT_TRUE(network.getParticle(idx.o3).isInSpringNeighbors(idx.c3))
        << "the 3' oxygen left its own ribose: an ester was broken as if it were a hydroxyl";
    EXPECT_FALSE(network.getParticle(idx.ca1).isInSpringNeighbors(idx.c3))
        << "a spring across to the carrier survived because it did not touch the leaving atom, so the "
           "peptide is still held by the tRNA that gave it";
    EXPECT_TRUE(network.getParticle(idx.c).isInSpringNeighbors(idx.o))
        << "the amino acid was dismembered instead of being detached";
    // And the ribose was not dragged along: only ONE spring broke.
    EXPECT_TRUE(network.getParticle(idx.ca1).isInSpringNeighbors(idx.c))
        << "the amino acid's own backbone was broken";
}

// THE MODEL'S FREE ENERGY OF FORMATION IS ZERO, and that is a property of its
// construction rather than a number anyone chose. Worth a test, because it is
// the single most important thing to know before reading any result about how
// often a bond forms or whether one would come undone.
//
// Why it cannot be anything else: the fifteen springs are BORN at the length
// their atoms already have, so they start at zero; the ramp then moves their
// rest lengths and the atoms relax INTO them; and a harmonic spring at its rest
// length holds no energy. Whatever the geometry, the final state has every
// spring at its rest length, so the potential comes back to where it started.
//
// Measured over a 2000-step ramp, with and without an ester to break:
//
//   step      0    500   1000   1500   2000   3000   5000
//   spring  0.00   0.85   1.40   0.75   0.14  0.003  0.0004   kJ/mol
//
// The 1.40 kJ/mol is the ramp's own transient -- the work it does pulling the
// bond in -- and it is returned in full. That is also why the ramp is
// integrable at all.
//
// Making it non-zero would take a term that is NOT harmonic at its minimum: a
// Morse well on the new bond, whose depth stays in the energy once the atoms
// have relaxed. See the memory note peptide-bond-has-no-free-energy.
// AND WITH AN ENERGY DECLARED IT DOES NOT COME BACK, which is the change of
// model the test above said would have to be deliberate.
//
// A declared ENERGY makes the new bond's spring be born AT the product's rest
// length, with the stiffness that puts exactly that much strain in it there:
//
//     k = ENERGY / sum( 0.5 * (born - target)^2 )
//
// so the potential rises by the declared number on the step the bond forms, and
// the spring spends it pulling the atoms together. That is the whole mechanism
// by which a reaction in this engine does mechanical work, and the one number
// it must get right is this one.
//
// Measured on 1QRA's hydrolysis against a reaction.enable = 0 control, sampled
// every step: +30.47 kJ/mol of spring energy at the step after firing, for
// ENERGY 30.5 declared.
TEST(PeptideBond, ADeclaredEnergyIsDeliveredAsStrainInTheNewBond)
{
    const double DECLARED = 30.5;
    ReactionFile rules;
    spn::SpringNetwork network;
    configuration::Configuration config;
    build(network, config, rules, 2.9f, false, 1, 200, 1, true);
    // The ENERGY needs somewhere to land that is not the mesh: a BOND does, and
    // OXT is declared for exactly this.
    rules.write(1, 200, "", 3.2f, 0.5f, "SITE     E    EO    ^ECA:75", "", DECLARED, "BOND     NH   OXT   0.96");
    config.sim.nbsteps = 1;
    network.setup(config);

    float before = 0.0f;
    float after = 0.0f;
    for (unsigned step = 0; step <= 3; ++step)
    {
        if (network.getReaction().getNumberOfBonds() == 0)
            before = network.getSpringEnergy();
        network.computeStep();
        if (network.getReaction().getNumberOfBonds() == 1 && after == 0.0f)
            after = network.getSpringEnergy();
    }
    ASSERT_EQ(network.getReaction().getNumberOfBonds(), 1u) << "the bond never formed, so there is nothing to weigh";
    EXPECT_NEAR(after - before, static_cast<float>(DECLARED), 0.5f)
        << "the declared energy is not what the new bond was born holding: " << (after - before)
        << " kJ/mol against " << DECLARED << " declared";
}

TEST(PeptideBond, FormingABondCostsAndReturnsTheSameEnergy)
{
    ReactionFile rules;
    const unsigned RAMP = 2000;
    for (int ester = 0; ester < 2; ++ester)
    {
        spn::SpringNetwork network;
        configuration::Configuration config;
        build(network, config, rules, 2.9f, false, 1, RAMP, 1, ester == 1);
        if (ester)
            rules.write(1, RAMP, "O3'");
        config.sim.nbsteps = 1;
        network.setup(config);

        float before = 0.0f, peak = 0.0f;
        for (unsigned step = 0; step <= RAMP + 3000; ++step)
        {
            network.computeStep();
            if (step == 0)
                before = network.getSpringEnergy();
            peak = std::max(peak, network.getSpringEnergy());
        }
        ASSERT_EQ(network.getReaction().getNumberOfBonds(), 1u);
        EXPECT_NEAR(network.getSpringEnergy(), before, 1.0e-2f)
            << (ester ? "with an ester" : "without a leaving group")
            << ": the potential did not come back, so something now carries a formation energy -- "
               "which would be a change of model, not a bug, but it must be deliberate";
        // And the transient must stay small, or the ramp is not integrable.
        EXPECT_LT(peak, 5.0f) << (ester ? "with an ester" : "without a leaving group")
                              << ": the ramp put " << peak << " kJ/mol into the springs on its way";
    }
}

// A real carboxyl does not gain a fourth partner: it loses its hydroxyl. What
// distinguishes a bonded atom from a free one here is its springs, so leaving
// means those springs break -- and break BOTH ways, because a spring is also
// what keeps a pair out of the steric and Coulomb terms. A leaving group still
// excluded from them would sit on top of the carbon for ever.
TEST(PeptideBond, LetsTheLeavingGroupGo)
{
    ReactionFile rules;
    spn::SpringNetwork network;
    configuration::Configuration config;
    const unsigned RAMP = 40;
    const Pair idx = build(network, config, rules, 2.9f, false, 1, RAMP, RAMP + 10);
    rules.write(1, RAMP, "OXT");
    network.setup(config);

    ASSERT_TRUE(network.getParticle(idx.oxt).isInSpringNeighbors(idx.c))
        << "the fixture did not bind the leaving group in the first place";
    const unsigned springs = network.getNumberOfSprings();

    network.run();

    ASSERT_EQ(network.getReaction().getNumberOfBonds(), 1u);
    EXPECT_FALSE(network.getParticle(idx.oxt).isInSpringNeighbors(idx.c))
        << "the leaving group is still bound to the carbon it left";
    // And it left from FAR ENOUGH OUT. Released in place it would sit 1.2 A
    // from the carbon with the exclusion gone and the full steric wall on: on a
    // concentrated soup that took the temperature to 3.8e+18 K in one step.
    EXPECT_GT((network.getParticle(idx.oxt).getPosition() - network.getParticle(idx.c).getPosition()).norm(), 2.5f)
        << "the leaving group was let go while still on top of its carbon";
    EXPECT_FALSE(network.getParticle(idx.oxt).isInSpringNeighbors(idx.ca1))
        << "the leaving group is still bound to the alpha carbon";
    // Broken, not erased: the slot stays so that nothing else has to be
    // renumbered, and it is the stiffness that says the bond is gone.
    EXPECT_GE(network.getNumberOfSprings(), springs);
    for (unsigned id = 0; id < network.getNumberOfSprings(); ++id)
    {
        const spn::Spring & s = network.getSpring(id);
        const unsigned a = s.getParticle1().getId(), b = s.getParticle2().getId();
        if (a == idx.oxt || b == idx.oxt)
            EXPECT_FLOAT_EQ(s.getStiffness(), 0.0f)
                << "spring " << id << " still pulls on the leaving group";
    }
}

// And nothing leaves unless it was named: the default is a carbon that simply
// gains a partner, which is what a tRNA-esterified one does.
TEST(PeptideBond, KeepsEverythingWhenNoLeavingGroupIsNamed)
{
    ReactionFile rules;
    spn::SpringNetwork network;
    configuration::Configuration config;
    const Pair idx = build(network, config, rules, 2.9f, false, 1, 0, 2);
    network.run();

    ASSERT_EQ(network.getReaction().getNumberOfBonds(), 1u);
    EXPECT_TRUE(network.getParticle(idx.oxt).isInSpringNeighbors(idx.c));
}

// A hydrogen bond held on the pair must be RELEASED when the pair becomes
// covalent, or the two terms fight over the same two atoms.
//
// The assignment refuses to propose a sprung pair, which was enough while
// nothing changed the springs during a run. It does not re-examine a bond it
// is already holding, so one made before the topology changed survives it --
// and at the peptide C-N length of 1.33 A the Morse well is deep into its
// repulsive wall. Measured on two alanines over MDDriver before the fix: a
// "hydrogen bond energy" of +4.31 kJ/mol, pushing apart exactly the pair the
// new springs hold together.
TEST(PeptideBond, ReleasesTheHydrogenBondItHasJustMadeCovalent)
{
    ReactionFile rules;
    spn::SpringNetwork network;
    configuration::Configuration config;
    const Pair idx = build(network, config, rules, 2.9f, false, 1, 20, 200);

    // The same two atoms the bond will be made between, as a donor/acceptor
    // couple: at 2.9 A with both sites aimed at each other this is exactly what
    // the term is for, and it holds the pair from the first step.
    network.getParticle(idx.n).setDonorCapacity(1);
    network.getParticle(idx.c).setAcceptorCapacity(1);
    config.hbond.enable = true;
    config.hbond.cutoff = 7.0;
    config.hbond.scale = 1.0;
    network.setup(config);

    network.run();

    ASSERT_EQ(network.getReaction().getNumberOfBonds(), 1u);
    EXPECT_TRUE(network.getParticle(idx.c).isInSpringNeighbors(idx.n));
    EXPECT_FALSE(network.areHydrogenBonded(idx.c, idx.n))
        << "the pair is covalently bonded and still holds a hydrogen bond slot on each other";
    EXPECT_GE(network.getHydrogenBondEnergy(), -1e-6f)
        << "a hydrogen bond is still being evaluated on a pair that is now a peptide bond";
}

// What makes the product a peptide rather than two residues held at arm's
// length: the rest lengths are drawn to an ideal trans peptide plane.
TEST(PeptideBond, TheRampPullsTheBondToItsIdealLength)
{
    ReactionFile rules;
    const unsigned RAMP = 50;
    spn::SpringNetwork network;
    configuration::Configuration config;
    const Pair idx = build(network, config, rules, 2.9f, false, 1, RAMP, RAMP + 20);
    network.run();

    ASSERT_EQ(network.getReaction().getNumberOfBonds(), 1u);
    const auto & bond = network.getReaction().getBonds().front();

    // The C-N spring specifically: 1.329 A is Engh & Huber's peptide bond, and
    // it is the one distance a reader will check.
    int cn = -1;
    for (size_t k = 0; k < bond.springs.size(); ++k)
    {
        const spn::Spring & s = network.getSpring(bond.springs[k]);
        const unsigned a = s.getParticle1().getId();
        const unsigned b = s.getParticle2().getId();
        if ((a == idx.c && b == idx.n) || (a == idx.n && b == idx.c))
            cn = static_cast<int>(k);
    }
    ASSERT_GE(cn, 0) << "the rule created no spring between the two atoms whose bond this is";
    EXPECT_NEAR(network.getSpring(bond.springs[cn]).getEquilibrium(), 1.329f, 1e-3f)
        << "the ramp finished somewhere other than a peptide bond";

    // And the atoms followed their springs, which is the only thing that makes
    // the rest length mean anything.
    EXPECT_LT((network.getParticle(idx.c).getPosition() - network.getParticle(idx.n).getPosition()).norm(), 2.0f)
        << "the rest length reached 1.329 A but the two atoms stayed apart";
}

// THE .react's SITE WINS over whatever tagged the particle, and that is the
// point of the reaction declaring its own attack geometry.
//
// The attack site used to be read from the particle's hydrogen-bond fields,
// which only DonorAcceptorRuleReader fills -- so a peptide-bond parameter had
// to be written into the .hbond table, and either file could silently overwrite
// the other's direction on an atom both named. Here the particle is tagged with
// the WRONG geometry on purpose (lobes in the sp2 plane, where there is no pi*
// to attack) while the .psite gives the right one, out of plane at 75 degrees.
//
// The two halves are what make it a measurement rather than an assertion: the
// same out-of-plane approach must FORM with the file and must NOT form without
// it. Either half alone would also pass if the file were ignored and the
// particle happened to agree.
TEST(PeptideBond, TakesItsAttackSiteFromItsOwnFileAndNotFromTheParticle)
{
    // The particle is tagged with the WRONG site in both halves, and the file
    // says the opposite of itself between them. If the file governs, the bond
    // follows the file and not the tag -- both ways round, which the old form of
    // this test could not show: it compared "with a .psite" against "without
    // one", and a .react always carries its sites.
    const auto tagWrongly = [](spn::SpringNetwork & network, const Pair & idx, int mode, float angle)
    { network.getParticle(idx.c).setLobes(mode, angle); };

    // The file declares the real Burgi-Dunitz site, out of the (C, O, CA) plane,
    // and the particle is tagged IN plane. The out-of-plane approach is the
    // right one, so the bond forms.
    {
        ReactionFile rules;
        spn::SpringNetwork network;
        configuration::Configuration config;
        const Pair idx = build(network, config, rules, 2.6f, false, 1, 1, 2, false, "SITE     E    EO    ^ECA:75");
        tagWrongly(network, idx, spn::Particle::HBOND_LOBES_IN_PLANE, 62.0f);
        network.run();
        EXPECT_EQ(network.getReaction().getNumberOfBonds(), 1u)
            << "the file declares an out-of-plane site, so this approach must be accepted";
    }

    // Now the file says IN plane and the particle is tagged out of plane. The
    // very same approach must be refused -- by the file, again.
    {
        ReactionFile rules;
        spn::SpringNetwork network;
        configuration::Configuration config;
        const Pair idx = build(network, config, rules, 2.6f, false, 1, 1, 2, false, "SITE     E    EO    ~ECA:62");
        tagWrongly(network, idx, spn::Particle::HBOND_LOBES_OUT_OF_PLANE, 75.0f);
        network.run();
        EXPECT_EQ(network.getReaction().getNumberOfBonds(), 0u)
            << "the file declares an in-plane site, so an out-of-plane approach must be refused even though the "
               "particle is tagged for one";
    }
}

// ============================================================================
// THE STROKE: the work the reaction delivers
// ============================================================================
//
// What the retired powerstroke did, armed by the reaction instead of by a step
// counter. The fixture's ECA-E spring is used throughout: ca1 sits at
// (-0.6725, 1.3687, 0) and C at the origin, so it is 1.5250 A long at
// k = 650 kJ.mol-1.A-2 -- the geometry the arithmetic below is checked against
// by hand.
namespace
{
const char * const SITE_FACE = "SITE     E    EO    ^ECA:75";
const char * const STROKE_ECA_E = "STROKE   ECA  E     2.00";
const float STROKE_LENGTH = 1.5250f;   // A
const float STROKE_STIFFNESS = 650.0f; // kJ.mol-1.A-2

// The spring the stroke moves, by id.
unsigned strokeSpring(spn::SpringNetwork & network, const Pair & idx)
{
    const auto neighbours = network.getParticle(idx.ca1).getSpringNeighbors();
    const auto held = neighbours.find(idx.c);
    return (held == neighbours.end() || held->second == nullptr) ? 0u : held->second->getId();
}
} // namespace

// THE WHOLE POINT OF THE CHANGE. The stroke fires because the reaction did, not
// at a step number. Out of range, no bond forms and nothing is armed -- where
// powerstroke.step fired regardless, into a network whose chemistry had not
// happened.
TEST(PeptideBond, ArmsNoStrokeWhenTheReactionDoesNotFire)
{
    ReactionFile rules;
    spn::SpringNetwork network;
    configuration::Configuration config;
    build(network, config, rules, 6.0f, false, 1, 0, 5, false, SITE_FACE);
    rules.write(1, 0, "", 3.2f, 0.5f, SITE_FACE, STROKE_ECA_E, 10.0);
    network.setup(config);
    network.run();

    ASSERT_EQ(network.getReaction().getNumberOfBonds(), 0u) << "the fixture was meant to put it out of range";
    EXPECT_EQ(network.getReaction().getArmedEnergy(), 0.0) << "a stroke fired without its reaction";
}

// And when it does fire, the declared energy is what lands -- computed from
// where the atoms are, not asserted.
TEST(PeptideBond, ScalesTheStrokeToTheDeclaredEnergy)
{
    ReactionFile rules;
    spn::SpringNetwork network;
    configuration::Configuration config;
    const double ENERGY = 10.0; // kJ/mol
    build(network, config, rules, 2.9f, false, 1, 0, 2);
    rules.write(1, 0, "", 3.2f, 0.5f, SITE_FACE, STROKE_ECA_E, ENERGY);
    network.setup(config);
    network.run();

    ASSERT_EQ(network.getReaction().getNumberOfBonds(), 1u);
    EXPECT_NEAR(network.getReaction().getArmedEnergy(), ENERGY, 0.05)
        << "declaring one ATP has to make the arithmetic LAND on it";
}

// THE ARITHMETIC, BY HAND. One spring of known stiffness displaced to carry E
// moves by sqrt(2E/k): 2 x 10 / 650 = 0.03077 A^2, so 0.1754 A. Checked against
// the equilibrium the arming actually set, so a sign error or a factor of two in
// the scaling cannot hide behind a plausible-looking energy.
TEST(PeptideBond, TheStrokeDisplacementIsTheSquareRootOfTwoEOverK)
{
    ReactionFile rules;
    spn::SpringNetwork network;
    configuration::Configuration config;
    const double ENERGY = 10.0;
    const Pair idx = build(network, config, rules, 2.9f, false, 1, 0, 2);
    rules.write(1, 0, "", 3.2f, 0.5f, SITE_FACE, STROKE_ECA_E, ENERGY);
    network.setup(config);

    const unsigned id = strokeSpring(network, idx);
    const float before = network.getSpring(id).getEquilibrium();
    EXPECT_NEAR(before, STROKE_LENGTH, 1e-3f) << "the fixture's geometry moved; the arithmetic assumes it";

    network.run();
    ASSERT_EQ(network.getReaction().getNumberOfBonds(), 1u);

    const float after = network.getSpring(id).getEquilibrium();
    const float expected = std::sqrt(2.0f * static_cast<float>(ENERGY) / STROKE_STIFFNESS);
    EXPECT_NEAR(std::fabs(after - before), expected, 3e-3f)
        << "armed " << network.getReaction().getArmedEnergy() << " kJ/mol, equilibrium " << before << " -> " << after;
}

// With no declared energy the file is taken as it is: the target IS the declared
// rest length, and the energy that implies is REPORTED rather than chosen.
TEST(PeptideBond, ArmsTheEnergyTheGeometryGivesWhenNoneIsDeclared)
{
    ReactionFile rules;
    spn::SpringNetwork network;
    configuration::Configuration config;
    const Pair idx = build(network, config, rules, 2.9f, false, 1, 0, 2);
    rules.write(1, 0, "", 3.2f, 0.5f, SITE_FACE, STROKE_ECA_E);
    network.setup(config);
    network.run();

    ASSERT_EQ(network.getReaction().getNumberOfBonds(), 1u);
    EXPECT_NEAR(network.getSpring(strokeSpring(network, idx)).getEquilibrium(), 2.00f, 1e-3f)
        << "the target is the declared rest length when nothing scales it";
    // 1/2 k (1.5250 - 2.00)^2 = 0.5 x 650 x 0.22563 = 73.3 kJ/mol.
    EXPECT_NEAR(network.getReaction().getArmedEnergy(), 73.3, 0.5);
}

// The ramp walks the stroke as it walks the bond's own springs: a step change on
// the force shakes the network, which is why RAMP exists.
TEST(PeptideBond, TheRampWalksTheStrokesRestLength)
{
    ReactionFile rules;
    spn::SpringNetwork network;
    configuration::Configuration config;
    const unsigned RAMP = 40;
    const Pair idx = build(network, config, rules, 2.9f, false, 1, RAMP, RAMP / 2);
    rules.write(1, RAMP, "", 3.2f, 0.5f, SITE_FACE, STROKE_ECA_E);
    network.setup(config);
    network.run();

    ASSERT_EQ(network.getReaction().getNumberOfBonds(), 1u);
    const float midway = network.getSpring(strokeSpring(network, idx)).getEquilibrium();
    EXPECT_GT(midway, STROKE_LENGTH) << "halfway through the ramp the equilibrium had not moved at all";
    EXPECT_LT(midway, 2.00f) << "halfway through the ramp it was already at its target";
}

// A stroke MOVES a spring; it does not make one. A file written against another
// network has to say so rather than arm nothing and report success.
TEST(PeptideBond, SaysSoWhenAStrokeNamesAPairThatCarriesNoSpring)
{
    ReactionFile rules;
    spn::SpringNetwork network;
    configuration::Configuration config;
    build(network, config, rules, 2.9f, false, 1, 0, 2);
    // OXT is declared but not meshed, and sits in the electrophile's residue
    // while NCA sits in the nucleophile's -- the fixture ties nothing across, and
    // the mesh does not reach OXT.
    rules.write(1, 0, "", 3.2f, 0.5f, SITE_FACE, "STROKE   OXT  NCA   3.00");
    network.setup(config);
    network.run();

    ASSERT_EQ(network.getReaction().getNumberOfBonds(), 1u) << "the bond itself must still form";
    EXPECT_EQ(network.getReaction().getArmedEnergy(), 0.0) << "nothing should have been armed";
}

// ============================================================================
// A TWO-ATOM PRODUCT: the declared LENGTH is the target
// ============================================================================
//
// referenceGeometry builds a peptide plane and nothing else -- it demands CA,
// the electrophile, O, +nucleophile and +CA by name -- so every other product
// used to fall through to "keep the length you were born at" and the POST
// block's LENGTH did nothing at all. With two atoms there is nothing to orient.
//
// Measured on guanylate kinase 1S4Q, whose SSBOND the structure declares and
// this term re-forms from geometry alone: with the record, the bridge goes
// 2.022 -> 2.033 -> 2.046 -> 2.049 A over its ramp; without it, 2.022 four
// times. The declared 2.05 A is AMBER's S-S, and the structure measures 2.02.
namespace
{
// Two sulfurs in different residues, far enough apart that no mesh ties them
// and close enough that the gate fires on distance alone.
class BridgeFile
{
  public:
    explicit BridgeFile(bool withLength) : _path(biospring::tests::temp_path(".react"))
    {
        std::ofstream out(_path);
        out << "REACTION bridge\n"
            << "PRE\n"
            << "ATOM     S1   SG\n"
            << "ATOM     S2   SG\n"
            << "PAIR     S1   S2\n"
            << "DISTANCE 2.50\n"
            << "WEIGHT   0\n"
            << "DWELL    1\n"
            << "POST\n";
        if (withLength)
            out << "LENGTH   S1   S2   2.05\n";
        out << "MESH     S1   S2\n"
            << "RAMP     20\n";
    }
    ~BridgeFile() { std::remove(_path.c_str()); }
    const std::string & path() const { return _path; }

  private:
    std::string _path;
};

// Returns the equilibrium of the one spring the reaction made, or -1.
float bridgeEquilibrium(spn::SpringNetwork & network, unsigned a, unsigned b)
{
    const auto neighbours = network.getParticle(a).getSpringNeighbors();
    const auto held = neighbours.find(b);
    if (held == neighbours.end() || held->second == nullptr)
        return -1.0f;
    return network.getSpring(held->second->getId()).getEquilibrium();
}

std::pair<float, unsigned> runBridge(spn::SpringNetwork & network, const std::string & path, unsigned steps)
{
    const unsigned s1 = place(network, "SG", 1, Vector3f(0.0f, 0.0f, 0.0f), "CYS");
    const unsigned s2 = place(network, "SG", 2, Vector3f(2.20f, 0.0f, 0.0f), "CYS");
    // One anchor each, so the sulfurs are not free points -- and NOTHING across,
    // which is the bond the reaction has to make.
    const unsigned c1 = place(network, "CB", 1, Vector3f(-1.8f, 0.0f, 0.0f), "CYS");
    const unsigned c2 = place(network, "CB", 2, Vector3f(4.0f, 0.0f, 0.0f), "CYS");
    network.addSpring(s1, c1, 1.8f, 650.0f);
    network.addSpring(s2, c2, 1.8f, 650.0f);

    configuration::Configuration config = configuration::defaultConfiguration();
    config.sim.nbsteps = steps;
    config.sim.timestep = 1.0;
    config.spring.enable = true;
    config.viscosity.enable = true;
    config.viscosity.value = 0.5;
    config.reaction.enable = true;
    config.reaction.path = path;
    config.reaction.group = "bridge";
    config.reaction.stiffness = 1389.1;
    network.setup(config);
    network.run();
    return {bridgeEquilibrium(network, s1, s2), network.getReaction().getNumberOfBonds()};
}
} // namespace

TEST(PeptideBond, DrawsATwoAtomProductToItsDeclaredLength)
{
    BridgeFile rules(true);
    spn::SpringNetwork network;
    const auto [equilibrium, bonds] = runBridge(network, rules.path(), 60);

    ASSERT_EQ(bonds, 1u) << "the bridge did not form at all";
    EXPECT_NEAR(equilibrium, 2.05f, 1e-3f) << "the POST block's LENGTH was not used as the target";
}

// Without the record there is nothing to aim at, and the spring keeps the length
// it was born at -- which is what every non-peptide product used to do whatever
// its file declared.
TEST(PeptideBond, KeepsItsBornLengthWhenNoLengthIsDeclared)
{
    BridgeFile rules(false);
    spn::SpringNetwork network;
    const auto [equilibrium, bonds] = runBridge(network, rules.path(), 60);

    ASSERT_EQ(bonds, 1u);
    EXPECT_NEAR(equilibrium, 2.20f, 1e-3f) << "it was born at 2.20 A and nothing should have moved it";
}

#ifdef OPENCL_SUPPORT
// THE DEVICE'S 1-4 LISTS MUST SURVIVE THE BOND, and nothing checked it.
//
// Forming a bond rewrites the bonded graph, so _reuploadSprings calls
// computeOneFourCSR -- which delete[]s _onefourids, _onefouroffsets and
// _onefourspan and allocates new ones. The three cl::Buffers over them were
// created CL_MEM_USE_HOST_PTR, so not recreating them leaves the kernels
// reading memory already returned to the allocator. On the all-atom 70S that
// killed the server one step after "Peptide bond formed at step 31774"; on a
// network this small a freed array is usually still readable, so the symptom
// here is not a crash but a WRONG non-bonded energy, which is what this
// asserts.
//
// It needs all three of OpenCL, scale14 and a rewrite at runtime, which is why
// every other test and every example passed.
TEST(PeptideBond, TheDeviceKeepsItsOneFourListsAcrossTheBond)
{
    if (!hasDevice())
        GTEST_SKIP() << "no OpenCL device available on this machine";

    const unsigned DWELL = 2, RAMP = 200, STEPS = 400;

    spn::SpringNetwork cpu;
    configuration::Configuration ccpu;
    ReactionFile rulescpu;
    build(cpu, ccpu, rulescpu, 2.8f, false, DWELL, RAMP, STEPS, true,
          "SITE     E    EO    ^ECA:75", true);
    cpu.run();
    ASSERT_EQ(cpu.getReaction().getNumberOfBonds(), 1u)
        << "the CPU did not form the bond, so there is no rewrite to test";

    SpringNetworkOpenCL gpu;
    configuration::Configuration cgpu;
    ReactionFile rulesgpu;
    build(gpu, cgpu, rulesgpu, 2.8f, false, DWELL, RAMP, STEPS, true,
          "SITE     E    EO    ^ECA:75", true);
    // Only worth comparing if there ARE 1-4 pairs to get wrong. Counted on the
    // CPU network, which is built from the same call: SpringNetworkOpenCL keeps
    // getNumberOfParticles() private, it holds _nbparticlesocl instead.
    size_t pairs = 0;
    for (unsigned i = 0; i < cpu.getNumberOfParticles(); ++i)
        pairs += cpu.getParticle(i).getNumberOfOneFourPairs();
    ASSERT_GT(pairs, 0u) << "no 1-4 pair in this mesh: the comparison would be vacuous";
    gpu.run();

    EXPECT_EQ(gpu.getReaction().getNumberOfBonds(), 1u) << "the device did not form the bond";
    const float ss = std::max(std::abs(cpu.getStericEnergy()), 1.0f);
    const float sc = std::max(std::abs(cpu.getElectrostaticEnergy()), 1.0f);
    EXPECT_NEAR(gpu.getStericEnergy(), cpu.getStericEnergy(), 0.02f * ss)
        << "steric after the rewrite: CPU " << cpu.getStericEnergy() << ", device "
        << gpu.getStericEnergy();
    EXPECT_NEAR(gpu.getElectrostaticEnergy(), cpu.getElectrostaticEnergy(), 0.02f * sc)
        << "coulomb after the rewrite: CPU " << cpu.getElectrostaticEnergy() << ", device "
        << gpu.getElectrostaticEnergy();
}
#endif // OPENCL_SUPPORT

// A BREAK WITH A DISSOCIATION ENERGY DOES NOT REMOVE THE SPRING. It gives it a
// Morse well instead: the same law at the bottom, flattening to De when
// stretched, so the bond breaks by being PULLED. That matters because removing
// a spring is what leaks -- the rest length has to be dragged out to steric
// contact first, which pumps work into a structure that resists it, and the
// deletion then throws away whatever is still stored. Measured on 1QRA's
// hydrolysis: +1906 kJ/mol of strain in, 256.74 kJ/mol thrown away.
//
// The pair is checked rather than the energy, because "was it deleted" is the
// whole difference between the two paths and it is a yes or a no.
TEST(PeptideBond, ABreakWithADissociationEnergyBecomesAMorseWellInstead)
{
    ReactionFile rules;
    spn::SpringNetwork network;
    configuration::Configuration config;
    const unsigned RAMP = 40;
    const Pair idx = build(network, config, rules, 2.9f, false, 1, RAMP, RAMP + 10, true);
    rules.write(1, RAMP, "", 3.2f, 0.5f, "SITE     E    EO    ^ECA:75", "", 0.0, "", "E    EO   73.7");
    network.setup(config);

    ASSERT_TRUE(network.getParticle(idx.c).isInSpringNeighbors(idx.o));
    network.run();
    ASSERT_EQ(network.getReaction().getNumberOfBonds(), 1u) << "the reaction never fired";

    EXPECT_TRUE(network.getParticle(idx.c).isInSpringNeighbors(idx.o))
        << "the spring was deleted, which is the one thing a dissociation energy is there to avoid";
    const auto & neighbours = network.getParticle(idx.c).getSpringNeighbors();
    const auto held = neighbours.find(idx.o);
    ASSERT_NE(held, neighbours.end());
    ASSERT_NE(held->second, nullptr);
    EXPECT_TRUE(held->second->isMorse()) << "the spring survived but was never converted";
    EXPECT_NEAR(held->second->getDissociation(), 73.7f, 1e-3f);
    // alpha = sqrt(k / (2.De)) is what makes the converted spring carry the same
    // curvature it had as a harmonic one, so it does not change strength at the
    // moment of conversion.
    EXPECT_NEAR(held->second->getMorseAlpha(),
                std::sqrt(held->second->getStiffness() / (2.0f * 73.7f)), 1e-3f);
}

// The same rule without the third token, which is what every template written
// before this field says: the old mechanism, and the spring goes.
TEST(PeptideBond, ABreakWithoutADissociationEnergyStillDeletesTheSpring)
{
    ReactionFile rules;
    spn::SpringNetwork network;
    configuration::Configuration config;
    const unsigned RAMP = 40;
    const Pair idx = build(network, config, rules, 2.9f, false, 1, RAMP, RAMP + 10, true);
    rules.write(1, RAMP, "", 3.2f, 0.5f, "SITE     E    EO    ^ECA:75", "", 0.0, "", "E    EO");
    network.setup(config);

    ASSERT_TRUE(network.getParticle(idx.c).isInSpringNeighbors(idx.o));
    network.run();
    ASSERT_EQ(network.getReaction().getNumberOfBonds(), 1u) << "the reaction never fired";
    EXPECT_FALSE(network.getParticle(idx.c).isInSpringNeighbors(idx.o))
        << "the old path no longer breaks the bond it was asked to break";
}

// PLACE MOVES THE GROUP, AND THAT IS THE WHOLE POINT. Measured on 1QRA, moving
// the attacking atom alone to the product's bond length costs 2544 kJ/mol of
// 12-6 -- the destination is occupied by the electrophile's own substituents --
// while moving the group together costs less than the reactant did. This checks
// the mechanism does what it says: the centre moves, the broken bond opens by
// the declared departure, and the group's own springs are re-rested so the mesh
// does not pull it all back (which, measured without the re-rest, it did: the
// bond reached 1.75 A and sprang out to 3.83).
TEST(PeptideBond, PlaceMovesTheGroupAndOpensTheBrokenBond)
{
    const double DEPARTURE = 0.60;
    ReactionFile rules;
    spn::SpringNetwork network;
    configuration::Configuration config;
    const Pair idx = build(network, config, rules, 2.9f, false, 1, 40, 50, true);
    rules.write(1, 40, "", 3.2f, 0.5f, "SITE     E    EO    ^ECA:75", "", 0.0, "", "E    EO   73.7", DEPARTURE);
    config.sim.nbsteps = 1;
    network.setup(config);

    const Vector3f before = network.getParticle(idx.c).getPosition();
    const float broken_before = (network.getParticle(idx.c).getPosition() -
                                 network.getParticle(idx.o).getPosition()).norm();
    for (unsigned step = 0; step <= 3; ++step)
        network.computeStep();
    ASSERT_EQ(network.getReaction().getNumberOfBonds(), 1u) << "the reaction never fired";

    const Vector3f after = network.getParticle(idx.c).getPosition();
    EXPECT_GT((after - before).norm(), 0.1f) << "the electrophile did not move, so nothing was placed";
    const float broken_after = (network.getParticle(idx.c).getPosition() -
                                network.getParticle(idx.o).getPosition()).norm();
    EXPECT_GT(broken_after, broken_before + 0.3f)
        << "the bond PLACE was told to open stayed shut: " << broken_before << " A to " << broken_after;
}

TEST(PeptideBond, NoPlacementWithoutTheRecord)
{
    ReactionFile rules;
    spn::SpringNetwork network;
    configuration::Configuration config;
    const Pair idx = build(network, config, rules, 2.9f, false, 1, 40, 50, true);
    rules.write(1, 40, "", 3.2f, 0.5f, "SITE     E    EO    ^ECA:75", "", 0.0, "", "E    EO   73.7");
    config.sim.nbsteps = 1;
    network.setup(config);

    const Vector3f before = network.getParticle(idx.c).getPosition();
    for (unsigned step = 0; step <= 3; ++step)
        network.computeStep();
    ASSERT_EQ(network.getReaction().getNumberOfBonds(), 1u);
    // It still moves -- it is being integrated -- but not by a placement's leap.
    EXPECT_LT((network.getParticle(idx.c).getPosition() - before).norm(), 0.1f)
        << "something placed the group without being asked to";
}

// A MORSE'D BREAK FREES NOTHING ON ITS OWN, and this is the test that says so.
// The well lets the bond's OWN spring go slack and says nothing about the 1-3
// pairs of the valence angles that used that bond as a leg: X-a-b gives X to b,
// a-b-Y gives a to Y, which is (degree of a - 1) + (degree of b - 1) springs
// still tying the two sides together. Measured on a soup whose made bond carried
// a well of 2.00 kJ/mol -- 0.8 kT, which should open on contact -- all four
// bonds held at 1.36 +/- 0.05 A and never passed 1.76; with the junction fading,
// the same well let them go to 4.3-16.6 A.
TEST(PeptideBond, TheBrokenBondsJunctionFadesWithItsOrder)
{
    ReactionFile rules;
    spn::SpringNetwork network;
    configuration::Configuration config;
    const unsigned RAMP = 4;
    const Pair idx = build(network, config, rules, 2.9f, false, 1, RAMP, 50, true);
    rules.write(1, RAMP, "", 3.2f, 0.5f, "SITE     E    EO    ^ECA:75", "", 0.0, "", "E    EO   73.7");
    config.sim.nbsteps = 1;
    network.setup(config);

    for (unsigned step = 0; step <= RAMP + 2; ++step)
        network.computeStep();
    ASSERT_EQ(network.getReaction().getNumberOfBonds(), 1u) << "the reaction never fired";

    // CA-O is the 1-3 pair of the angle CA-C-O, so it is one of the springs the
    // broken C=O was holding up.
    const auto before = network.getParticle(idx.ca1).getSpringNeighbors();
    const auto pair = before.find(idx.o);
    ASSERT_NE(pair, before.end()) << "the fixture should tie CA to O";
    const float was = pair->second->getStiffness();

    // Pulled open by hand: this fixture has no thermostat, so left alone the
    // bond sits AT its minimum, its order is exactly 1, and nothing fades --
    // which is correct, not a defect.
    network.getParticle(idx.o).setPosition(network.getParticle(idx.o).getPosition() +
                                           Vector3f(2.5f, 0.0f, 0.0f));
    network.computeStep();

    const auto after = network.getParticle(idx.ca1).getSpringNeighbors();
    const auto now = after.find(idx.o);
    ASSERT_NE(now, after.end()) << "nothing should delete it -- it fades, it does not go";
    EXPECT_LT(now->second->getStiffness(), was)
        << "the angle's 1-3 pair kept all " << was << " kJ/mol/A2 although its bond is gone";
}

TEST(PeptideBond, NothingFadesWithoutADissociationEnergy)
{
    ReactionFile rules;
    spn::SpringNetwork network;
    configuration::Configuration config;
    const unsigned RAMP = 4;
    const Pair idx = build(network, config, rules, 2.9f, false, 1, RAMP, 50, true);
    // No third token: the old path, which drags the rest length out and deletes.
    rules.write(1, RAMP, "", 3.2f, 0.5f, "SITE     E    EO    ^ECA:75", "", 0.0, "", "E    EO");
    config.sim.nbsteps = 1;
    network.setup(config);

    for (unsigned step = 0; step <= RAMP + 2; ++step)
        network.computeStep();
    ASSERT_EQ(network.getReaction().getNumberOfBonds(), 1u);
    const auto before = network.getParticle(idx.ca1).getSpringNeighbors();
    const auto pair = before.find(idx.o);
    if (pair == before.end())
        GTEST_SKIP() << "the delete path already took it, which is its own business";
    const float was = pair->second->getStiffness();

    network.getParticle(idx.o).setPosition(network.getParticle(idx.o).getPosition() +
                                           Vector3f(2.5f, 0.0f, 0.0f));
    network.computeStep();
    const auto after = network.getParticle(idx.ca1).getSpringNeighbors();
    const auto now = after.find(idx.o);
    if (now != after.end())
        EXPECT_FLOAT_EQ(now->second->getStiffness(), was) << "it faded without a dissociation energy";
}

// THE AMINE'S DIRECTION, which decides whether the gate's own threshold can be
// met at all. A nitrogen is placed at the origin with three bonds on three of
// the four tetrahedral directions, and the carbonyl carbon exactly on the
// fourth -- the lone pair, the chemically correct Burgi-Dunitz approach. The
// factor is max(cos, 0)^2 of the angle between the site's direction and the
// partner, so the three declarations have exact ceilings:
//
//   one antecedent    away from CA alone, 70.53 deg off the doublet   -> 1/9
//   two antecedents    their bisector,     54.74 deg off              -> 1/3
//   three antecedents  the doublet itself, 0 deg off                  -> 1
//
// 1/9 = 0.1111 is BELOW the 0.500 that 077, 079, 080, 093, 094 and 096 all
// ask of the product of two ends, so the one-antecedent form made its own
// threshold unreachable. Measured on 077's pre-attack pair, which is 1VY4's:
// we 0.8211 at the carbonyl, wn 0.2012 at the amine, product 0.1652.
//
// Note which way the error runs: the carbon of that real pair sits 63.35 deg
// off the CA->N axis where the doublet points at 70.53, so under one antecedent
// the score RISES as the attack leaves the lone pair. The form is not merely
// strict, it rewards the wrong geometry -- which is why this test asserts the
// IDEAL attack, not a near one.
TEST(Reaction, AThirdAntecedentIsTheLonePairAndTheOtherFormsCapTheFactor)
{
    spn::SpringNetwork network;
    const Vector3f tetra[4] = {Vector3f(1.0f, 1.0f, 1.0f), Vector3f(1.0f, -1.0f, -1.0f),
                               Vector3f(-1.0f, 1.0f, -1.0f), Vector3f(-1.0f, -1.0f, 1.0f)};
    const auto unit = [](const Vector3f & v) { return v / v.norm(); };

    const unsigned n = place(network, "N", 1, Vector3f(0.0f, 0.0f, 0.0f));
    const unsigned ca = place(network, "CA", 1, unit(tetra[0]) * 1.47f);
    const unsigned h1 = place(network, "H", 1, unit(tetra[1]) * 1.01f);
    const unsigned h2 = place(network, "H2", 1, unit(tetra[2]) * 1.01f);
    // The electrophile ON the lone pair: the attack this model should score 1.
    const unsigned c = place(network, "C", 2, unit(tetra[3]) * 3.00f);

    const Vector3f towards = unit(network.getParticle(c).getPosition() - network.getParticle(n).getPosition());
    const spn::Particle & self = network.getParticle(n);
    const auto score = [&](int a2, int a3)
    {
        const auto s = network.hydrogenBondSite(self, static_cast<int>(ca), a2, spn::Particle::HBOND_LOBES_NONE,
                                                1.0f, 0.0f, towards, a3);
        EXPECT_TRUE(s.valid);
        return forcefield::hydrogen_bond_angular_factor(s.hhat.dot(towards));
    };

    EXPECT_NEAR(score(-1, -1), 1.0f / 9.0f, 1e-5f) << "away from CA alone is 70.53 deg off the doublet";
    EXPECT_NEAR(score(static_cast<int>(h1), -1), 1.0f / 3.0f, 1e-5f) << "the bisector is 54.74 deg off";
    EXPECT_NEAR(score(static_cast<int>(h1), static_cast<int>(h2)), 1.0f, 1e-5f)
        << "all three bonds place the fourth: the four unit vectors of a tetrahedron sum to zero";

    // AND THE DIRECTION ITSELF, not just its score, because a factor of 1 would
    // also follow from a direction that happened to be symmetric about the
    // partner. The three-bond form must BE the lone pair.
    const auto lone = network.hydrogenBondSite(self, static_cast<int>(ca), static_cast<int>(h1),
                                               spn::Particle::HBOND_LOBES_NONE, 1.0f, 0.0f, towards,
                                               static_cast<int>(h2));
    EXPECT_NEAR(lone.hhat.dot(unit(tetra[3])), 1.0f, 1e-5f);
    EXPECT_NEAR(lone.l3, 1.01f, 1e-4f) << "the third bond's length is recorded like the other two";
}
