#include <gtest/gtest.h>

#include <array>
#include <string>

#include "configuration/Configuration.hpp"
#include "forcefield/energy/hydrogenbond.hpp"
#include "spn/SpringNetwork.h"
#include "topology/Topology.hpp"

using namespace biospring;

// WHAT THIS COVERS AND WHY IT WAS MISSING.
//
// Every other hydrogen bond test in this suite gives the network exactly ONE
// donor and ONE acceptor. With one candidate on each side the assignment's rule
// -- a pair forms when i's best candidate is j and j's best is i -- is
// trivially satisfied and cannot fail. The force field is therefore tested
// exhaustively (the Morse well, the angular weight, every gradient by finite
// differences) while the MATCHING is not tested at all.
//
// That gap hid a measured defect: on 8PKL's all-atom region the term holds 16 of
// the 49 base pairs the crystal has, and the 33 it misses score BETTER than the
// ones it forms (-15.7 kJ/mol at the median against -10.8). The system-level
// tests could not catch it either, because a duplex, a hairpin and a codon all
// start in their native geometry, where each base's best candidate IS its
// Watson-Crick partner, reciprocally -- the one arrangement in which the rule is
// correct.
//
// These tests therefore do the one thing none of the others do: give a site
// SEVERAL candidates and check which one it takes.

namespace
{

unsigned place(spn::SpringNetwork & net, const std::string & name, unsigned resid, const Vector3f & p)
{
    spn::Particle q;
    q.setName(name);
    q.setResName("X");
    q.setChainName("A");
    q.setResId(resid);
    q.setPosition(p);
    q.setMass(14.0f);
    q.setRadius(1.8f);
    q.setEpsilon(0.5f);
    net.addParticle(q);
    return net.getNumberOfParticles() - 1;
}

configuration::Configuration hbondOnly()
{
    configuration::Configuration conf = configuration::defaultConfiguration();
    conf.hbond.enable = true;
    conf.hbond.cutoff = 7.0;
    return conf;
}

} // namespace

// One acceptor, two donors, different distances: the NEARER donor should take
// it, and the other should get nothing. The baseline competition case.
TEST(HydrogenBondAssignment, the_better_of_two_competing_donors_wins)
{
    spn::SpringNetwork spn;
    place(spn, "C", 1, Vector3f(0.0f, 0.0f, 0.0f));          // 0 antecedent of the near donor
    place(spn, "N", 1, Vector3f(1.35f, 0.0f, 0.0f));         // 1 near donor
    place(spn, "C", 2, Vector3f(0.0f, 8.0f, 0.0f));          // 2 antecedent of the far donor
    place(spn, "N", 2, Vector3f(1.35f, 8.0f, 0.0f));         // 3 far donor
    place(spn, "O", 3, Vector3f(4.25f, 0.0f, 0.0f));         // 4 the contested acceptor

    spn.getParticle(1).setDonorCapacity(1);
    spn.getParticle(1).setAntecedentIndex(0);
    spn.getParticle(3).setDonorCapacity(1);
    spn.getParticle(3).setAntecedentIndex(2);
    spn.getParticle(4).setAcceptorCapacity(1);
    spn.setup(hbondOnly());
    spn.computeForces();

    EXPECT_TRUE(spn.areHydrogenBonded(1, 4)) << "the near donor did not get the acceptor";
    EXPECT_FALSE(spn.areHydrogenBonded(3, 4));
    EXPECT_EQ(spn.getHydrogenBondCount(), 1u);
}

// THE CASE THE SUITE HAD NO COVER FOR. Two acceptors and two donors, arranged so
// that each donor's FAVOURITE is the same acceptor. Only one of them can have
// it; the other has a perfectly good second choice, free, and well scored.
//
// A reciprocal-best-hit rule with no fallback forms ONE bond here and strands
// the other pair. Both bonds are what the geometry asks for.
TEST(HydrogenBondAssignment, a_donor_whose_favourite_is_taken_takes_its_second_choice)
{
    spn::SpringNetwork spn;
    // Two donors side by side, and two acceptors: donor 1 is nearest to
    // acceptor 4, donor 3 is ALSO nearest to acceptor 4, and acceptor 5 sits a
    // little further from donor 3 but well within range.
    place(spn, "C", 1, Vector3f(0.00f, 0.00f, 0.0f));   // 0
    place(spn, "N", 1, Vector3f(1.35f, 0.00f, 0.0f));   // 1 donor A
    place(spn, "C", 2, Vector3f(0.00f, 3.40f, 0.0f));   // 2
    place(spn, "N", 2, Vector3f(1.35f, 3.40f, 0.0f));   // 3 donor B
    place(spn, "O", 3, Vector3f(4.20f, 1.70f, 0.0f));   // 4 the acceptor both prefer
    place(spn, "O", 4, Vector3f(4.35f, 5.40f, 0.0f));   // 5 donor B's second choice

    spn.getParticle(1).setDonorCapacity(1);
    spn.getParticle(1).setAntecedentIndex(0);
    spn.getParticle(3).setDonorCapacity(1);
    spn.getParticle(3).setAntecedentIndex(2);
    spn.getParticle(4).setAcceptorCapacity(1);
    spn.getParticle(5).setAcceptorCapacity(1);
    spn.setup(hbondOnly());
    spn.computeForces();

    // Both donors should end up bonded: one to the contested acceptor, the
    // other to the free one. Which donor wins the contest is the ranking's
    // business and not asserted here -- what is asserted is that NEITHER is
    // left empty-handed while a free, well-scored acceptor sits in reach.
    const bool a_bonded = spn.areHydrogenBonded(1, 4) || spn.areHydrogenBonded(1, 5);
    const bool b_bonded = spn.areHydrogenBonded(3, 4) || spn.areHydrogenBonded(3, 5);
    EXPECT_TRUE(a_bonded) << "donor A got nothing";
    EXPECT_TRUE(b_bonded) << "donor B got nothing";
    EXPECT_EQ(spn.getHydrogenBondCount(), 2u)
        << "a donor was left unbonded while a free acceptor was in range and well scored";
}

// ================================================================================
// A SPRING ON A PAIR THE TERM WOULD BOND
// ================================================================================
//
// The assignment declines any pair its two atoms are sprung by, because a
// spring and a bond on one pair would count one interaction twice. That left
// the spring holding a pair the term exists to form and break -- and a spring
// never breaks. A PDB whose CONECT records declare its hydrogen bonds produces
// exactly that: 47 of them on 073's ubiquitin, every one welded shut.
//
// hbond.releasesprings decides which of the two owns the pair. These tests pin
// both answers.

namespace
{

configuration::Configuration hbondAndSprings(bool releasesprings)
{
    configuration::Configuration conf = configuration::defaultConfiguration();
    conf.hbond.enable = true;
    conf.hbond.cutoff = 7.0;
    conf.hbond.releasesprings = releasesprings;
    conf.spring.enable = true;
    return conf;
}

// One donor with its antecedent, one acceptor, 2.9 A apart in different
// residues: the Morse minimum, so the term wants this bond. Returns the id of
// the spring declared across it.
unsigned sprungDonorAcceptorPair(spn::SpringNetwork & net)
{
    place(net, "C", 1, Vector3f(-1.35f, 0.0f, 0.0f)); // 0 antecedent
    place(net, "N", 1, Vector3f(0.0f, 0.0f, 0.0f));   // 1 donor
    place(net, "O", 2, Vector3f(2.90f, 0.0f, 0.0f));  // 2 acceptor

    net.getParticle(1).setDonorCapacity(1);
    net.getParticle(1).setAntecedentIndex(0);
    net.getParticle(2).setAcceptorCapacity(1);

    net.addSpring(1, 2, 2.90f, 500.0f);
    return net.getSpring(net.getNumberOfSprings() - 1).getId();
}

} // namespace

// The default. The spring is released, so the term takes the pair and can later
// let it go.
TEST(HydrogenBondAssignment, a_spring_that_preempts_a_bond_is_released_to_the_term)
{
    spn::SpringNetwork spn;
    const unsigned id = sprungDonorAcceptorPair(spn);
    spn.setup(hbondAndSprings(true));
    spn.computeForces();

    EXPECT_TRUE(spn.isSpringReleased(id)) << "the spring still holds the pair";
    EXPECT_TRUE(spn.areHydrogenBonded(1, 2)) << "the term did not take the released pair";
    EXPECT_EQ(spn.getHydrogenBondCount(), 1u);
}

// A released spring contributes no force and no energy: that is what makes the
// hand-over a hand-over and not a double count under another name.
TEST(HydrogenBondAssignment, a_released_spring_contributes_no_spring_energy)
{
    spn::SpringNetwork spn;
    sprungDonorAcceptorPair(spn);
    // Away from its equilibrium, so a spring that still pulled would show.
    spn.getParticle(2).setPosition(Vector3f(3.40f, 0.0f, 0.0f));
    spn.setup(hbondAndSprings(true));
    spn.computeForces();

    EXPECT_NEAR(spn.getSpringEnergy(), 0.0f, 1e-6f);
    EXPECT_LT(spn.getHydrogenBondEnergy(), 0.0f) << "the term should hold it instead";
}

// releasesprings = 0 restores what every run before this option did: the spring
// keeps the pair and the term declines it.
TEST(HydrogenBondAssignment, releasesprings_zero_leaves_the_pair_sprung)
{
    spn::SpringNetwork spn;
    const unsigned id = sprungDonorAcceptorPair(spn);
    spn.setup(hbondAndSprings(false));
    spn.computeForces();

    EXPECT_FALSE(spn.isSpringReleased(id));
    EXPECT_FALSE(spn.areHydrogenBonded(1, 2)) << "the term took a pair a spring holds";
    EXPECT_EQ(spn.getHydrogenBondCount(), 0u);
}

// The release must not reach a sprung pair the term would NOT have bonded. The
// case measured on a 70S: a backbone N(i) with the carbonyl O(i-1), two bonds
// apart across the carbonyl carbon and held at 2.25 A, where the Morse is
// REPULSIVE (+15.5 kJ/mol against -16.7 at its 2.9 A minimum). Releasing that
// spring would break the mesh to no purpose.
TEST(HydrogenBondAssignment, a_spring_shorter_than_the_morse_well_is_not_released)
{
    spn::SpringNetwork spn;
    place(spn, "C", 1, Vector3f(-1.35f, 0.0f, 0.0f));
    place(spn, "N", 1, Vector3f(0.0f, 0.0f, 0.0f));
    place(spn, "O", 2, Vector3f(2.25f, 0.0f, 0.0f));

    spn.getParticle(1).setDonorCapacity(1);
    spn.getParticle(1).setAntecedentIndex(0);
    spn.getParticle(2).setAcceptorCapacity(1);
    spn.addSpring(1, 2, 2.25f, 500.0f);
    const unsigned id = spn.getSpring(spn.getNumberOfSprings() - 1).getId();

    spn.setup(hbondAndSprings(true));
    spn.computeForces();

    EXPECT_FALSE(spn.isSpringReleased(id)) << "a spring the term would not have bonded was released";
}

// With the spring term off, nothing is pre-empted: the assignment's refusal is
// gated on it. Releasing anyway would return the pair to the steric and Coulomb
// terms for no reason at all.
TEST(HydrogenBondAssignment, nothing_is_released_when_the_spring_term_is_off)
{
    spn::SpringNetwork spn;
    const unsigned id = sprungDonorAcceptorPair(spn);
    configuration::Configuration conf = hbondAndSprings(true);
    conf.spring.enable = false;
    spn.setup(conf);
    spn.computeForces();

    EXPECT_FALSE(spn.isSpringReleased(id));
}

// THE CORE REPULSION'S ENERGY IS A REPULSION'S, i.e. positive, and it is the
// potential of the force the term actually applies.
//
// The core repulsion applies the Morse force only BELOW the equilibrium
// distance. Its potential therefore has to vanish at that cut, not at infinity,
// and it used to be booked as the full Morse energy -- between -De and 0 per
// pair, an attraction for which no force is exerted. On 072's crystal structure
// that was -832.10 kJ.mol-1 of a reported -1378.99, where the bonds the term
// actually held summed to -546.89; it now reports +53.00 there.
//
// One donor and one acceptor at 2.0 A, which is INSIDE the equilibrium, so the
// assignment leaves them unengaged -- the whole reported energy is then this one
// pair's core repulsion and nothing else. No antecedent, so no angular weight is
// in the way.
TEST(HydrogenBond, theCoreRepulsionEnergyIsMeasuredFromItsCutoff)
{
    const float d = 2.0f;
    spn::SpringNetwork spn;
    {
        topology::Topology top;
        const std::array<std::array<float, 3>, 2> pos = {{{0.0f, 0.0f, 0.0f}, {d, 0.0f, 0.0f}}};
        for (size_t i = 0; i < pos.size(); ++i)
        {
            topology::ParticleProperties p;
            p.set_position(Vector3f(pos[i][0], pos[i][1], pos[i][2]));
            p.set_mass(12.0f);
            p.set_residue_id(static_cast<int>(i) + 1);
            top.add_particle(topology::Particle(p));
        }
        top.to_spring_network(spn);
    }
    spn.getParticle(0).setDonorCapacity(1);
    spn.getParticle(1).setAcceptorCapacity(1);

    configuration::Configuration conf = configuration::defaultConfiguration();
    conf.hbond.enable = true;
    conf.hbond.cutoff = 7.0;
    spn.setup(conf);
    for (size_t i = 0; i < spn.getNumberOfParticles(); ++i)
        spn.getParticle(i).resetForce();
    spn.computeForces();

    const forcefield::ForceField * ff = spn.getForceField();
    const float De = ff->getHydrogenBondWellDepth();
    const float re = ff->getHydrogenBondEquilibrium();
    const float a = ff->getHydrogenBondWidth();
    const float morse = forcefield::hydrogen_bond_energy(d, De, re, a);
    const float core = forcefield::hydrogen_bond_core_repulsion_energy(d, De, re, a);

    EXPECT_NEAR(core, morse + De, 1e-3f) << "the shift is not the well depth";
    EXPECT_GT(core, 0.0f) << "a repulsion's energy is positive below its cutoff";
    EXPECT_NEAR(forcefield::hydrogen_bond_core_repulsion_energy(re, De, re, a), 0.0f, 1e-3f)
        << "it must vanish exactly where the force is cut off";
    EXPECT_EQ(spn.getHydrogenBondCount(), 0u)
        << "a pair inside the equilibrium is left to the core repulsion, not engaged";
    EXPECT_NEAR(spn.getHydrogenBondEnergy(), core, 1e-2f)
        << "the reported energy is the SHIFTED well; unshifted it would be " << morse;
}
