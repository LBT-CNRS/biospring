#include <gtest/gtest.h>

#include <cmath>
#include <cstdio>
#include <fstream>
#include <string>

#include "configuration/Configuration.hpp"
#include "spn/PeptideBond.h"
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

// A .rbody holding only what this is about: the peptide plane ahead of an
// alanine. Written to a temporary file rather than pointing at the shipped
// data/reducerules/ProteinAtomRigidGroups.rbody, so the test says in one place
// what it expects the rule to be and does not fail the day that file gains an
// unrelated group.
class RulesFile
{
  public:
    RulesFile()
    {
        _path = biospring::tests::temp_path(".rbody");
        std::ofstream out(_path);
        out << "# name resname atoms...\n";
        out << "A_CA ALA N CA C CB\n";
        out << "A_PSI ALA CA C O +N +H +CA\n";
        out.close();
    }
    ~RulesFile() { std::remove(_path.c_str()); }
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

Pair build(spn::SpringNetwork & network, configuration::Configuration & config, const std::string & rules,
           float attack, bool inPlane, unsigned dwell, unsigned ramp, unsigned steps, bool ester = false,
           const std::string & sites = "", bool scale14 = false)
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
    config.peptidebond.enable = true;
    config.peptidebond.path = rules;
    config.peptidebond.group = "PSI";
    config.peptidebond.bond = "C:N";
    config.peptidebond.stiffness = 650.0;
    config.peptidebond.distance = 3.2;
    config.peptidebond.weight = 0.5;
    config.peptidebond.dwell = dwell;
    config.peptidebond.ramp = ramp;
    config.peptidebond.sites = sites;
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
    RulesFile rules;
    spn::SpringNetwork network;
    configuration::Configuration config;
    const Pair idx = build(network, config, rules.path(), 2.9f, false, 1, 0, 2);

    const unsigned before = network.getNumberOfSprings();
    network.run();

    ASSERT_EQ(network.getPeptideBonds().getNumberOfBonds(), 1u)
        << "no bond formed at 2.9 A on the normal, which IS the attack conformation; closest approach "
        << network.getPeptideBonds().getClosestApproach() << " A, best weight "
        << network.getPeptideBonds().getBestWeight();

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
    RulesFile rules;
    spn::SpringNetwork network;
    configuration::Configuration config;
    build(network, config, rules.path(), 2.9f, true, 1, 0, 2);

    const unsigned before = network.getNumberOfSprings();
    network.run();

    EXPECT_EQ(network.getPeptideBonds().getNumberOfBonds(), 0u)
        << "bonded from inside the sp2 plane, where a nucleophile cannot reach the pi*";
    EXPECT_EQ(network.getNumberOfSprings(), before) << "springs were created for a bond that must not have formed";
    // The distance condition WAS met, so this test is about the angle and not
    // about the pair being out of range.
    EXPECT_LT(network.getPeptideBonds().getClosestApproach(), config.peptidebond.distance)
        << "the pair was out of range, so the angular condition was never the thing being tested";
    EXPECT_LT(network.getPeptideBonds().getBestWeight(), config.peptidebond.weight);
}

// Too far is too far, however good the angle.
TEST(PeptideBond, RefusesAnApproachOutOfRange)
{
    RulesFile rules;
    spn::SpringNetwork network;
    configuration::Configuration config;
    build(network, config, rules.path(), 6.0f, false, 1, 0, 2);

    network.run();
    EXPECT_EQ(network.getPeptideBonds().getNumberOfBonds(), 0u);
    EXPECT_GT(network.getPeptideBonds().getClosestApproach(), config.peptidebond.distance);
}

// The dwell is what separates an approach from a fly-by, so it has to be a
// count of steps and not a formality.
TEST(PeptideBond, WaitsForTheDwellAndThenFormsExactlyOnce)
{
    RulesFile rules;
    const unsigned DWELL = 40;

    {
        spn::SpringNetwork tooshort;
        configuration::Configuration config;
        build(tooshort, config, rules.path(), 2.9f, false, DWELL, 0, DWELL - 1);
        tooshort.run();
        EXPECT_EQ(tooshort.getPeptideBonds().getNumberOfBonds(), 0u)
            << "formed after " << DWELL - 1 << " steps although the dwell is " << DWELL;
    }
    {
        spn::SpringNetwork longenough;
        configuration::Configuration config;
        build(longenough, config, rules.path(), 2.9f, false, DWELL, 0, 4 * DWELL);
        longenough.run();
        // Exactly one: the pair must leave both candidate sets the moment it
        // bonds, or the next step makes the same bond again -- fifteen more
        // springs on the same six atoms, at whatever length they then have.
        EXPECT_EQ(longenough.getPeptideBonds().getNumberOfBonds(), 1u)
            << "a run four times the dwell made " << longenough.getPeptideBonds().getNumberOfBonds() << " bonds";
        ASSERT_FALSE(longenough.getPeptideBonds().getBonds().empty());
        EXPECT_GE(longenough.getPeptideBonds().getBonds().front().step, DWELL)
            << "formed before the dwell had elapsed";
    }
}

// Born where the atoms already are, so that making a bond does not create
// energy: at 650 kJ/mol/A2 the 1.6 A between an attack distance and a peptide
// bond would be 830 kJ/mol appearing inside one timestep.
TEST(PeptideBond, CostsNoEnergyAtTheInstantItForms)
{
    RulesFile rules;
    spn::SpringNetwork network;
    configuration::Configuration config;
    const Pair idx = build(network, config, rules.path(), 2.9f, false, 1, 0, 2);
    network.run();

    ASSERT_EQ(network.getPeptideBonds().getNumberOfBonds(), 1u);
    const auto & bond = network.getPeptideBonds().getBonds().front();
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
    RulesFile rules;
    spn::SpringNetwork network;
    configuration::Configuration config;
    build(network, config, rules.path(), 2.9f, false, 1, 0, 50);
    config.thermostat.enable = true;
    config.thermostat.temperature = 50.0;   // warm enough to move, cold enough
    network.setup(config);                  // to leave the attack geometry alone

    network.run();

    EXPECT_EQ(network.getPeptideBonds().getNumberOfBonds(), 1u)
        << "no bond under a thermostat, where the same fixture makes one without; "
        << "closest " << network.getPeptideBonds().getClosestApproach() << " A, weight "
        << network.getPeptideBonds().getBestWeight();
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
    RulesFile rules;
    spn::SpringNetwork network;
    configuration::Configuration config;
    const unsigned RAMP = 40;
    const Pair idx = build(network, config, rules.path(), 2.9f, false, 1, RAMP, RAMP + 10, true);
    config.peptidebond.leaving = "OXT O3'";
    network.setup(config);

    ASSERT_TRUE(network.getParticle(idx.o3).isInSpringNeighbors(idx.c));
    ASSERT_TRUE(network.getParticle(idx.o3).isInSpringNeighbors(idx.c3));

    network.run();

    ASSERT_EQ(network.getPeptideBonds().getNumberOfBonds(), 1u);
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
TEST(PeptideBond, FormingABondCostsAndReturnsTheSameEnergy)
{
    RulesFile rules;
    const unsigned RAMP = 2000;
    for (int ester = 0; ester < 2; ++ester)
    {
        spn::SpringNetwork network;
        configuration::Configuration config;
        build(network, config, rules.path(), 2.9f, false, 1, RAMP, 1, ester == 1);
        if (ester)
            config.peptidebond.leaving = "O3'";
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
        ASSERT_EQ(network.getPeptideBonds().getNumberOfBonds(), 1u);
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
    RulesFile rules;
    spn::SpringNetwork network;
    configuration::Configuration config;
    const unsigned RAMP = 40;
    const Pair idx = build(network, config, rules.path(), 2.9f, false, 1, RAMP, RAMP + 10);
    config.peptidebond.leaving = "OXT";
    network.setup(config);

    ASSERT_TRUE(network.getParticle(idx.oxt).isInSpringNeighbors(idx.c))
        << "the fixture did not bind the leaving group in the first place";
    const unsigned springs = network.getNumberOfSprings();

    network.run();

    ASSERT_EQ(network.getPeptideBonds().getNumberOfBonds(), 1u);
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
    RulesFile rules;
    spn::SpringNetwork network;
    configuration::Configuration config;
    const Pair idx = build(network, config, rules.path(), 2.9f, false, 1, 0, 2);
    network.run();

    ASSERT_EQ(network.getPeptideBonds().getNumberOfBonds(), 1u);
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
    RulesFile rules;
    spn::SpringNetwork network;
    configuration::Configuration config;
    const Pair idx = build(network, config, rules.path(), 2.9f, false, 1, 20, 200);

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

    ASSERT_EQ(network.getPeptideBonds().getNumberOfBonds(), 1u);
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
    RulesFile rules;
    const unsigned RAMP = 50;
    spn::SpringNetwork network;
    configuration::Configuration config;
    const Pair idx = build(network, config, rules.path(), 2.9f, false, 1, RAMP, RAMP + 20);
    network.run();

    ASSERT_EQ(network.getPeptideBonds().getNumberOfBonds(), 1u);
    const auto & bond = network.getPeptideBonds().getBonds().front();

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

// peptidebond.sites WINS over whatever tagged the particle, and that is the
// point of giving this term its own file.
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
TEST(PeptideBond, TakesItsAttackSiteFromItsOwnFileRatherThanTheHydrogenBondTable)
{
    RulesFile rules;

    const std::string sitepath = biospring::tests::temp_path(".psite");
    std::ofstream(sitepath) << "# the real Burgi-Dunitz site: out of the (C, O, CA) plane\n"
                               "ALA  C  O  ^CA:75\n";

    const auto tagWrongly = [](spn::SpringNetwork & network, const Pair & idx)
    { network.getParticle(idx.c).setLobes(spn::Particle::HBOND_LOBES_IN_PLANE, 62.0f); };

    // With the file: the site is the file's, so an out-of-plane approach is the
    // right one and the bond forms.
    {
        spn::SpringNetwork network;
        configuration::Configuration config;
        const Pair idx = build(network, config, rules.path(), 2.6f, false, 1, 1, 2, false, sitepath);
        tagWrongly(network, idx);
        network.run();
        EXPECT_EQ(network.getPeptideBonds().getNumberOfBonds(), 1u)
            << "the .psite declares an out-of-plane site, so this approach must be accepted";
    }

    // Without it: the term falls back to the particle, which says the lobes are
    // IN the plane, and the very same approach is refused.
    {
        spn::SpringNetwork network;
        configuration::Configuration config;
        const Pair idx = build(network, config, rules.path(), 2.6f, false, 1, 1, 2);
        tagWrongly(network, idx);
        network.run();
        EXPECT_EQ(network.getPeptideBonds().getNumberOfBonds(), 0u)
            << "with no .psite the particle's own (wrong) site is used, and it refuses this approach";
    }

    std::remove(sitepath.c_str());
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
    RulesFile rulescpu;
    build(cpu, ccpu, rulescpu.path(), 2.8f, false, DWELL, RAMP, STEPS, true, "", true);
    cpu.run();
    ASSERT_EQ(cpu.getPeptideBonds().getNumberOfBonds(), 1u)
        << "the CPU did not form the bond, so there is no rewrite to test";

    SpringNetworkOpenCL gpu;
    configuration::Configuration cgpu;
    RulesFile rulesgpu;
    build(gpu, cgpu, rulesgpu.path(), 2.8f, false, DWELL, RAMP, STEPS, true, "", true);
    // Only worth comparing if there ARE 1-4 pairs to get wrong. Counted on the
    // CPU network, which is built from the same call: SpringNetworkOpenCL keeps
    // getNumberOfParticles() private, it holds _nbparticlesocl instead.
    size_t pairs = 0;
    for (unsigned i = 0; i < cpu.getNumberOfParticles(); ++i)
        pairs += cpu.getParticle(i).getNumberOfOneFourPairs();
    ASSERT_GT(pairs, 0u) << "no 1-4 pair in this mesh: the comparison would be vacuous";
    gpu.run();

    EXPECT_EQ(gpu.getPeptideBonds().getNumberOfBonds(), 1u) << "the device did not form the bond";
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
