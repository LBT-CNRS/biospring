#include <gtest/gtest.h>

#include "staticbond/StaticBondBuilder.h"
#include "topology/Topology.hpp"

using namespace biospring;

namespace
{

// Adds one particle and returns its INDEX, never a reference: the particle
// vector reallocates as it grows, so a reference taken before the next
// add_particle dangles. Fetch the reference at the point of use instead.
size_t place(topology::Topology & top, const std::string & name, const std::string & resname,
             const std::string & chain, int resid, float x, float y, float z, float mass = 1.0f)
{
    topology::ParticleProperties properties;
    properties.set_name(name);
    properties.set_residue_name(resname);
    properties.set_chain_name(chain);
    properties.set_residue_id(resid);
    properties.set_position({x, y, z});
    // The force field's own mass, because surveyDeclaredBonds reads it to tell
    // an element: a .grp has renamed the atom by then and the reduction has
    // dropped the element column. The default stands in for "whatever, not one
    // of N/O/S/F", which is what the retuning tests below want.
    properties.set_mass(mass);
    top.add_particle(topology::Particle(properties));
    return top.number_of_particles() - 1;
}

// The elements the survey can recognise, as AMBER masses them.
constexpr float MASS_C = 12.011f;
constexpr float MASS_N = 14.007f;
constexpr float MASS_O = 15.999f;
constexpr float MASS_S = 32.06f;
constexpr float MASS_ZN = 65.38f;

// Stands in for a CONECT record: pdb2spn turns each one into a spring carrying
// the global -stiffness, and that is what these functions retune.
void declare(topology::Topology & top, size_t a, size_t b, double stiffness = 8000.0)
{
    top.add_spring(top.get_particle(a), top.get_particle(b), -1.0, stiffness);
}

staticbond::DonorAcceptorTable backboneTable()
{
    staticbond::DonorAcceptorTable t;
    t[{"ALA", "N"}] = {1, 0};
    t[{"ALA", "O"}] = {0, 2};
    t[{"ALA", "CB"}] = {0, 0};
    // A thiol really is both a donor and an acceptor, and amber.hbond says so.
    // The table must carry that, or the test cannot see the disulfide being
    // mistaken for a hydrogen bond.
    t[{"CYS", "SG"}] = {1, 2};
    t[{"CYS", "CSG"}] = {1, 2};
    return t;
}

} // namespace

// The calibration: a hydrogen-bond spring must carry the curvature of a Morse
// well at its minimum. If someone retunes De or a without retuning the spring,
// this catches it -- nothing else would, because the energy at equilibrium is
// zero either way. Away from equilibrium a harmonic has no claim to be right
// and none is made; the constant is a stiffness AROUND the equilibrium length.
TEST(StaticBondBuilder, hydrogen_bond_stiffness_matches_the_morse_curvature)
{
    const float de = 16.7f; // kJ.mol-1
    const float a = 1.34f;  // A-1
    EXPECT_NEAR(staticbond::HYDROGEN_BOND_STIFFNESS, 2.0f * de * a * a, 0.05f);
}

// AMBER ff14SB's S-S force constant, in BioSpring's own 0.5.k.dr^2 convention.
TEST(StaticBondBuilder, disulfide_stiffness_is_the_amber_value)
{
    EXPECT_NEAR(staticbond::DISULFIDE_STIFFNESS, 1389.1f, 0.1f);
}

TEST(StaticBondBuilder, retunes_a_declared_donor_acceptor_bond)
{
    topology::Topology top;
    const size_t n = place(top, "N", "ALA", "A", 1, 0.0f, 0.0f, 0.0f);
    const size_t o = place(top, "O", "ALA", "A", 10, 2.9f, 0.0f, 0.0f);
    declare(top, n, o);

    EXPECT_EQ(staticbond::retuneHydrogenBondSprings(top, backboneTable(),
                                                    staticbond::HYDROGEN_BOND_STIFFNESS),
              1u);
    ASSERT_EQ(top.number_of_springs(), 1u);
    EXPECT_NEAR(top.get_spring(0).stiffness(), staticbond::HYDROGEN_BOND_STIFFNESS, 1e-3);
    // Equilibrium is the declared bond's own length: retuning a force constant
    // must not move the structure it was given.
    EXPECT_NEAR(top.get_spring(0).equilibrium(), 2.9, 1e-4);
}

// The orientation of a CONECT record carries no meaning -- it does not say
// which end donates -- so both must be recognised.
TEST(StaticBondBuilder, recognises_a_declared_bond_in_either_orientation)
{
    topology::Topology top;
    const size_t o = place(top, "O", "ALA", "A", 1, 0.0f, 0.0f, 0.0f);
    const size_t n = place(top, "N", "ALA", "A", 10, 2.9f, 0.0f, 0.0f);
    declare(top, o, n);

    EXPECT_EQ(staticbond::retuneHydrogenBondSprings(top, backboneTable(), 60.0f), 1u);
}

// THE POINT OF THE WHOLE DESIGN: nothing is searched for. Two atoms at a
// perfect hydrogen-bond distance that the structure does not declare bonded
// stay unbonded.
TEST(StaticBondBuilder, invents_no_bond_the_structure_did_not_declare)
{
    topology::Topology top;
    place(top, "N", "ALA", "A", 1, 0.0f, 0.0f, 0.0f);
    place(top, "O", "ALA", "A", 10, 2.9f, 0.0f, 0.0f);

    EXPECT_EQ(staticbond::retuneHydrogenBondSprings(top, backboneTable(), 60.0f), 0u);
    EXPECT_EQ(top.number_of_springs(), 0u);
}

// A CONECT record also carries ordinary covalent bonds. Only a donor/acceptor
// pair is a hydrogen bond; everything else keeps the stiffness it had.
TEST(StaticBondBuilder, leaves_a_declared_bond_that_is_not_a_hydrogen_bond_alone)
{
    topology::Topology top;
    const size_t cb = place(top, "CB", "ALA", "A", 1, 0.0f, 0.0f, 0.0f);
    const size_t o = place(top, "O", "ALA", "A", 10, 2.9f, 0.0f, 0.0f);
    declare(top, cb, o);

    EXPECT_EQ(staticbond::retuneHydrogenBondSprings(top, backboneTable(), 60.0f), 0u);
    EXPECT_NEAR(top.get_spring(0).stiffness(), 8000.0, 1e-3);
}

TEST(StaticBondBuilder, retunes_a_declared_disulfide)
{
    topology::Topology top;
    const size_t a = place(top, "SG", "CYS", "A", 22, 0.0f, 0.0f, 0.0f);
    const size_t b = place(top, "SG", "CYS", "A", 157, 2.04f, 0.0f, 0.0f);
    declare(top, a, b);

    EXPECT_EQ(staticbond::retuneDisulfideSprings(top, staticbond::DISULFIDE_STIFFNESS), 1u);
    EXPECT_NEAR(top.get_spring(0).stiffness(), staticbond::DISULFIDE_STIFFNESS, 1e-2);
    EXPECT_NEAR(top.get_spring(0).equilibrium(), 2.04, 1e-4);
}

// amber.grp renames CYS's sulfur to CSG. A test on the raw PDB name alone
// would pass while the option silently found nothing on every reduced system.
TEST(StaticBondBuilder, finds_the_sulfur_under_its_reduced_name)
{
    topology::Topology top;
    const size_t a = place(top, "CSG", "CYS", "A", 22, 0.0f, 0.0f, 0.0f);
    const size_t b = place(top, "CSG", "CYS", "A", 157, 2.04f, 0.0f, 0.0f);
    declare(top, a, b);

    EXPECT_EQ(staticbond::retuneDisulfideSprings(top, staticbond::DISULFIDE_STIFFNESS), 1u);
}

// Two cysteine sulfurs the structure does not declare bonded are two free
// thiols, however close they sit.
TEST(StaticBondBuilder, invents_no_disulfide_the_structure_did_not_declare)
{
    topology::Topology top;
    place(top, "SG", "CYS", "A", 22, 0.0f, 0.0f, 0.0f);
    place(top, "SG", "CYS", "A", 157, 2.04f, 0.0f, 0.0f);

    EXPECT_EQ(staticbond::retuneDisulfideSprings(top, staticbond::DISULFIDE_STIFFNESS), 0u);
    EXPECT_EQ(top.number_of_springs(), 0u);
}

// Both options read the same declared bonds, so a structure that declares one
// of each must come out with one spring of each stiffness -- neither pass may
// claim the other's bond.
TEST(StaticBondBuilder, the_two_passes_do_not_claim_each_others_bonds)
{
    topology::Topology top;
    const size_t n = place(top, "N", "ALA", "A", 1, 0.0f, 0.0f, 0.0f);
    const size_t o = place(top, "O", "ALA", "A", 10, 2.9f, 0.0f, 0.0f);
    const size_t s1 = place(top, "SG", "CYS", "A", 22, 10.0f, 0.0f, 0.0f);
    const size_t s2 = place(top, "SG", "CYS", "A", 157, 12.04f, 0.0f, 0.0f);
    declare(top, n, o);
    declare(top, s1, s2);

    // The hydrogen-bond pass must claim ONE bond, not two: a thiol is a
    // declared donor and acceptor, so the bridge would otherwise be counted as
    // a hydrogen bond and only corrected by the disulfide pass running second.
    EXPECT_EQ(staticbond::retuneHydrogenBondSprings(top, backboneTable(),
                                                    staticbond::HYDROGEN_BOND_STIFFNESS),
              1u);
    EXPECT_EQ(staticbond::retuneDisulfideSprings(top, staticbond::DISULFIDE_STIFFNESS), 1u);
    EXPECT_NEAR(top.get_spring(0).stiffness(), staticbond::HYDROGEN_BOND_STIFFNESS, 1e-2);
    EXPECT_NEAR(top.get_spring(1).stiffness(), staticbond::DISULFIDE_STIFFNESS, 1e-2);
}

// ================================================================================
// surveyDeclaredBonds: naming what the input declared
// ================================================================================

namespace
{

// The one bond a one-spring topology holds.
staticbond::DeclaredBond only(const topology::Topology & top)
{
    const auto survey = staticbond::surveyDeclaredBonds(top);
    EXPECT_EQ(survey.bonds.size(), 1u);
    return survey.bonds.at(0);
}

} // namespace

// The case 073's ubiquitin is made of: 47 CONECT records declaring backbone
// N...O hydrogen bonds, which pdb2spn turns into springs at the global
// -stiffness and nothing used to name.
TEST(StaticBondBuilder, survey_names_a_declared_backbone_hydrogen_bond)
{
    topology::Topology top;
    const size_t n = place(top, "IN", "ILE", "A", 3, 0.0f, 0.0f, 0.0f, MASS_N);
    const size_t o = place(top, "LO", "LEU", "A", 15, 2.95f, 0.0f, 0.0f, MASS_O);
    declare(top, n, o, 500.0);

    const auto bond = only(top);
    EXPECT_EQ(bond.kind, staticbond::DeclaredBondKind::HydrogenBond);
    EXPECT_NEAR(bond.length, 2.95, 1e-4);
    EXPECT_NEAR(bond.stiffness, 500.0, 1e-4);
    EXPECT_EQ(bond.description, "A/ILE3:IN -- A/LEU15:LO");
}

// A bridge is covalent and 2.04 A long, so the length test alone would call it
// covalent. Disulfide is the more informative answer, and it names exactly the
// springs -static-disulfide retunes.
TEST(StaticBondBuilder, survey_calls_a_declared_bridge_a_disulfide_not_a_covalent_bond)
{
    topology::Topology top;
    const size_t a = place(top, "SG", "CYS", "A", 6, 0.0f, 0.0f, 0.0f, MASS_S);
    const size_t b = place(top, "SG", "CYS", "A", 127, 2.038f, 0.0f, 0.0f, MASS_S);
    declare(top, a, b);

    EXPECT_EQ(only(top).kind, staticbond::DeclaredBondKind::Disulfide);
}

// An ordinary covalent CONECT -- a ligand's own bonds, say -- must not be
// reported as anything else, or the alert drowns in its own noise.
TEST(StaticBondBuilder, survey_calls_a_short_bond_covalent)
{
    topology::Topology top;
    const size_t c = place(top, "C", "ALA", "A", 1, 0.0f, 0.0f, 0.0f, MASS_C);
    const size_t n = place(top, "N", "ALA", "A", 2, 1.33f, 0.0f, 0.0f, MASS_N);
    declare(top, c, n);

    EXPECT_EQ(only(top).kind, staticbond::DeclaredBondKind::Covalent);
}

// Past a hydrogen bond's reach the geometry no longer says what the record
// meant, and the survey says so rather than guessing. An 85 A "peptide bond"
// from a mis-paired residue order is the case this catches.
TEST(StaticBondBuilder, survey_declines_to_classify_a_bond_too_long_for_either)
{
    topology::Topology top;
    const size_t n = place(top, "N", "ALA", "A", 1, 0.0f, 0.0f, 0.0f, MASS_N);
    const size_t o = place(top, "O", "ALA", "A", 60, 4.5f, 0.0f, 0.0f, MASS_O);
    declare(top, n, o);

    EXPECT_EQ(only(top).kind, staticbond::DeclaredBondKind::Unclassified);
}

// A Zn-SG coordination bond is declared by CONECT like any other, measures
// 2.3 A, and joins a sulfur -- every length test a hydrogen bond passes. The
// element is what separates them: zinc donates and accepts nothing.
TEST(StaticBondBuilder, survey_does_not_call_a_zinc_contact_a_hydrogen_bond)
{
    topology::Topology top;
    const size_t zn = place(top, "ZN", "ZN", "A", 300, 0.0f, 0.0f, 0.0f, MASS_ZN);
    const size_t sg = place(top, "SG", "CYS", "A", 97, 2.3f, 0.0f, 0.0f, MASS_S);
    declare(top, zn, sg);

    EXPECT_EQ(only(top).kind, staticbond::DeclaredBondKind::Unclassified);
}

// The report must show the constant a spring ENDS UP with, so a retuning that
// already ran shows in the numbers instead of being advised again.
TEST(StaticBondBuilder, survey_reports_the_retuned_stiffness)
{
    topology::Topology top;
    const size_t a = place(top, "SG", "CYS", "A", 6, 0.0f, 0.0f, 0.0f, MASS_S);
    const size_t b = place(top, "SG", "CYS", "A", 127, 2.038f, 0.0f, 0.0f, MASS_S);
    declare(top, a, b, 8000.0);

    staticbond::retuneDisulfideSprings(top, staticbond::DISULFIDE_STIFFNESS);
    EXPECT_NEAR(only(top).stiffness, staticbond::DISULFIDE_STIFFNESS, 0.1);
}

// Counting is what the summary line prints, so it is worth one test of its own.
TEST(StaticBondBuilder, survey_counts_each_class)
{
    topology::Topology top;
    const size_t c = place(top, "C", "ALA", "A", 1, 0.0f, 0.0f, 0.0f, MASS_C);
    const size_t n1 = place(top, "N", "ALA", "A", 2, 1.33f, 0.0f, 0.0f, MASS_N);
    const size_t n2 = place(top, "N", "ILE", "A", 3, 10.0f, 0.0f, 0.0f, MASS_N);
    const size_t o = place(top, "O", "LEU", "A", 15, 12.95f, 0.0f, 0.0f, MASS_O);
    declare(top, c, n1);
    declare(top, n2, o);

    const auto survey = staticbond::surveyDeclaredBonds(top);
    EXPECT_EQ(survey.bonds.size(), 2u);
    EXPECT_EQ(survey.count(staticbond::DeclaredBondKind::Covalent), 1u);
    EXPECT_EQ(survey.count(staticbond::DeclaredBondKind::HydrogenBond), 1u);
    EXPECT_EQ(survey.count(staticbond::DeclaredBondKind::Disulfide), 0u);
    EXPECT_EQ(survey.count(staticbond::DeclaredBondKind::Unclassified), 0u);
}

// A topology with no declared bond must survey to nothing, so reportDeclaredBonds
// stays silent on the common case of a PDB without CONECT records.
TEST(StaticBondBuilder, survey_of_a_topology_without_springs_is_empty)
{
    topology::Topology top;
    place(top, "N", "ALA", "A", 1, 0.0f, 0.0f, 0.0f);
    EXPECT_TRUE(staticbond::surveyDeclaredBonds(top).bonds.empty());
}

// The ceiling has to clear AMBER's S-S, the longest covalent bond these
// structures carry, and stay below the shortest heavy-atom hydrogen bond.
TEST(StaticBondBuilder, the_covalent_ceiling_sits_between_the_two)
{
    EXPECT_GT(staticbond::COVALENT_BOND_CEILING, 2.038f); // AMBER's S-S
    EXPECT_LT(staticbond::COVALENT_BOND_CEILING, 2.6f);   // shortest O...N
    EXPECT_GT(staticbond::HYDROGEN_BOND_CEILING, 2.9f);   // the Morse minimum
}

// THE REGRESSION. The first version of the survey read the element off the
// atom's name, and a .grp had already replaced that name with a force-field
// type carrying the residue: PHE's backbone nitrogen is FN, which reads as
// fluorine, and ILE's is IN, which reads as iodine or nothing. On 073's
// ubiquitin that misclassified 45 of 47 declared hydrogen bonds and got the
// remaining 2 right by coincidence.
TEST(StaticBondBuilder, survey_reads_the_element_from_the_mass_not_the_renamed_atom)
{
    topology::Topology top;
    // Exactly the pair the example declares, with the names the .grp gives and
    // no element column -- the reduction drops it.
    const size_t n = place(top, "FN", "PHE", "A", 4, 0.0f, 0.0f, 0.0f, MASS_N);
    const size_t o = place(top, "SO", "SER", "A", 65, 2.88f, 0.0f, 0.0f, MASS_O);
    declare(top, n, o, 60.0);

    const auto bond = only(top);
    EXPECT_EQ(bond.kind, staticbond::DeclaredBondKind::HydrogenBond);
    EXPECT_EQ(bond.description, "A/PHE4:FN -- A/SER65:SO");
}

// And the other way: a name whose first letter IS an electronegative element,
// on an atom that is nothing of the kind. A carbon named "ND" would have passed
// the name test; its mass gives it away.
TEST(StaticBondBuilder, survey_is_not_fooled_by_a_name_starting_with_an_element)
{
    topology::Topology top;
    const size_t a = place(top, "NC", "XXX", "A", 1, 0.0f, 0.0f, 0.0f, MASS_C);
    const size_t b = place(top, "OC", "XXX", "A", 2, 2.9f, 0.0f, 0.0f, MASS_C);
    declare(top, a, b);

    EXPECT_EQ(only(top).kind, staticbond::DeclaredBondKind::Unclassified);
}
