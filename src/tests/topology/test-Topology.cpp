#include <gtest/gtest.h>

#include <array>
#include <vector>

#include "IO/io.h"
#include "SpringNetwork.h"
#include "configuration/Configuration.hpp"
#include "forcefield/constants.hpp"
#include "measure.hpp"
#include "topology/Spring.hpp"
#include "topology/Topology.hpp"

using namespace biospring;

// ====================================================================================
//
// Helper functions.
//
// ====================================================================================

static auto generate_random_particles(size_t n);
// Returns a random 3D-position.
// Each coordinate is drawn from a uniform distribution on the interval [-100, 100].
static std::array<double, 3> random_position()
{
    std::array<double, 3> pos;
    for (double & x : pos)
        x = 200.0 * (double)rand() / RAND_MAX - 100.0;
    return pos;
}

// Generates a collection of particles with random positions.
static auto generate_random_particles(size_t n)
{
    std::vector<topology::Particle> particles(n);
    for (topology::Particle & p : particles)
        p.set_position(random_position());
    return particles;
}

// ====================================================================================
//
// Test for I/O functions.
//
// ====================================================================================
TEST(Topology, readTopology)
{
    std::string path = "../data/model.pdb";
    topology::Topology top = io::readTopology(path);
    EXPECT_EQ(top.number_of_particles(), 2814);
    EXPECT_EQ(top.number_of_springs(), 0);
    EXPECT_EQ(top.particles().size(), top.springs().particles().size());
}

// ====================================================================================
//
// Merge topologies.
//
// ====================================================================================

TEST(Topology, merge_static)
{
    topology::Topology top1, top2;
    top1.add_particles(generate_random_particles(100));
    top2.add_particles(generate_random_particles(100));

    top1.add_springs_from_cutoff(10.0);
    top2.add_springs_from_cutoff(10.0);

    ASSERT_GE(top1.number_of_springs(), 1);
    ASSERT_GE(top2.number_of_springs(), 1);

    size_t expected_number_of_particles = top1.number_of_particles() + top2.number_of_particles();
    size_t expected_number_of_springs = top1.number_of_springs() + top2.number_of_springs();

    topology::Topology merged = topology::Topology::merge(top1, top2);
    EXPECT_EQ(merged.number_of_particles(), expected_number_of_particles);
    EXPECT_EQ(merged.number_of_springs(), expected_number_of_springs);
}

TEST(Topology, merge)
{
    topology::Topology top1, top2;
    top1.add_particles(generate_random_particles(100));
    top2.add_particles(generate_random_particles(100));

    top1.add_springs_from_cutoff(10.0);
    top2.add_springs_from_cutoff(10.0);

    ASSERT_GE(top1.number_of_springs(), 1);
    ASSERT_GE(top2.number_of_springs(), 1);

    size_t expected_number_of_particles = top1.number_of_particles() + top2.number_of_particles();
    size_t expected_number_of_springs = top1.number_of_springs() + top2.number_of_springs();

    topology::Topology merged = top1.merge(top2);
    EXPECT_EQ(merged.number_of_particles(), expected_number_of_particles);
    EXPECT_EQ(merged.number_of_springs(), expected_number_of_springs);
}

// Merging used to drop every torsion, silently: Topology's copy constructor,
// its assignment operator and merge() all copied particles and springs and left
// the torsions behind. A merged network then had no dihedral at all whatever
// its inputs carried -- every family reported 0.00 kJ/mol -- and the peptide
// bond term, which learns what a C-N bond looks like from the network's own
// torsions, warned that a new bond's omega would be free.
//
// THE COUNTS ARE NOT ENOUGH TO TEST IT. A torsion names its four atoms by
// UNIQUE ID, and copying a particle assigns it a new one, so simply appending
// the vectors gives the right number of torsions pointing at ids that no longer
// exist -- and to_spring_network drops those without a word. The positions are
// therefore checked here, not just the totals.
// Checks that torsion `which` of `top` names the particles at `positions`, after
// resolving its unique ids the way to_spring_network does.
static void expect_torsion_on_positions(const topology::Topology & top, size_t which,
                                        const std::array<size_t, 4> & positions)
{
    const auto & by_uid = top.particles().by_uid();
    ASSERT_GT(top.torsions().size(), which);
    for (size_t k = 0; k < 4; ++k)
    {
        const auto it = by_uid.find(top.torsions()[which].atoms[k]);
        ASSERT_NE(it, by_uid.end()) << "torsion " << which << " atom " << k << " names a dead unique id";
        EXPECT_EQ(it->second, positions[k]);
    }
}

static topology::Topology::TorsionTable sample_table(float scale)
{
    topology::Topology::TorsionTable t;
    t.bins = 4;
    for (unsigned i = 0; i <= t.bins; ++i)
    {
        t.energy.push_back(scale * static_cast<float>(i));
        t.torque.push_back(-scale * static_cast<float>(i));
    }
    return t;
}

TEST(Topology, merge_keeps_torsions_and_points_them_at_the_right_atoms)
{
    topology::Topology top1, top2;
    top1.add_particles(generate_random_particles(10));
    top2.add_particles(generate_random_particles(8));

    top1.set_torsion_tables({sample_table(1.0f), sample_table(2.0f)});
    top2.set_torsion_tables({sample_table(3.0f)});

    // One torsion each, on known positions and known tables.
    top1.add_torsion(7, top1.get_particle(0), top1.get_particle(1), top1.get_particle(2),
                     top1.get_particle(3), 1);
    top2.add_torsion(9, top2.get_particle(4), top2.get_particle(5), top2.get_particle(6),
                     top2.get_particle(7), 0);

    const topology::Topology merged = top1.merge(top2);

    ASSERT_EQ(merged.torsions().size(), 2u);
    ASSERT_EQ(merged.torsion_tables().size(), 3u);

    // top2's table index shifts by the number of tables top1 contributed.
    EXPECT_EQ(merged.torsions()[0].family, 7u);
    EXPECT_EQ(merged.torsions()[0].table, 1u);
    EXPECT_EQ(merged.torsions()[1].family, 9u);
    EXPECT_EQ(merged.torsions()[1].table, 2u);

    // And the atoms: top1's torsion on positions 0-3, top2's on 10+4 .. 10+7.
    expect_torsion_on_positions(merged, 0, {0, 1, 2, 3});
    expect_torsion_on_positions(merged, 1, {10 + 4, 10 + 5, 10 + 6, 10 + 7});

    // The curves travel with them, in order.
    EXPECT_FLOAT_EQ(merged.torsion_tables()[0].energy[1], 1.0f);
    EXPECT_FLOAT_EQ(merged.torsion_tables()[1].energy[1], 2.0f);
    EXPECT_FLOAT_EQ(merged.torsion_tables()[2].energy[1], 3.0f);
}

// A merge used to append every input's whole table array unseen, so the count
// grew with the number of FRAGMENTS and not with the number of distinct curves.
// On the 70S of 079, merged from 135 of them, that was 4615 tables for 66
// curves -- 18.9 MB of one curve written seventy times over.
//
// And the peptide bond term tells two candidate patterns apart by their table
// INDEX, so 55 indices holding one curve read as 55 patterns and every one
// fired: 220 omega torsions on 4 quadruplets, 5108.6 kJ/mol of barrier where
// AMBER puts 40 to 120.
TEST(Topology, merge_interns_identical_torsion_tables)
{
    topology::Topology top1, top2;
    top1.add_particles(generate_random_particles(10));
    top2.add_particles(generate_random_particles(8));

    // top2's first table is top1's second, to the bit.
    top1.set_torsion_tables({sample_table(1.0f), sample_table(2.0f)});
    top2.set_torsion_tables({sample_table(2.0f), sample_table(3.0f)});

    top1.add_torsion(7, top1.get_particle(0), top1.get_particle(1), top1.get_particle(2),
                     top1.get_particle(3), 1);
    top2.add_torsion(9, top2.get_particle(4), top2.get_particle(5), top2.get_particle(6),
                     top2.get_particle(7), 0);
    top2.add_torsion(9, top2.get_particle(0), top2.get_particle(1), top2.get_particle(2),
                     top2.get_particle(3), 1);

    const topology::Topology merged = top1.merge(top2);

    // Three curves among the four tables given, so three tables.
    ASSERT_EQ(merged.torsion_tables().size(), 3u);
    EXPECT_FLOAT_EQ(merged.torsion_tables()[0].energy[1], 1.0f);
    EXPECT_FLOAT_EQ(merged.torsion_tables()[1].energy[1], 2.0f);
    EXPECT_FLOAT_EQ(merged.torsion_tables()[2].energy[1], 3.0f);

    // The shared curve is ONE index, and both torsions name it.
    ASSERT_EQ(merged.torsions().size(), 3u);
    EXPECT_EQ(merged.torsions()[0].table, 1u);
    EXPECT_EQ(merged.torsions()[1].table, 1u);
    // top2's own second table was new, so it lands after what was already here.
    EXPECT_EQ(merged.torsions()[2].table, 2u);

    // Interning must not disturb the atoms.
    expect_torsion_on_positions(merged, 0, {0, 1, 2, 3});
    expect_torsion_on_positions(merged, 1, {10 + 4, 10 + 5, 10 + 6, 10 + 7});
}

// The duplicates are not only across fragments: a single protein fragment of
// that 70S carries 71 tables for 66 curves, because the .bi.ff declares the
// same parameters under more than one torsion type. Interning on the way in
// collapses those too.
TEST(Topology, copy_interns_duplicate_torsion_tables_within_one_topology)
{
    topology::Topology top;
    top.add_particles(generate_random_particles(6));
    top.set_torsion_tables({sample_table(5.0f), sample_table(5.0f), sample_table(6.0f)});
    top.add_torsion(3, top.get_particle(1), top.get_particle(2), top.get_particle(3),
                    top.get_particle(4), 1);
    top.add_torsion(3, top.get_particle(0), top.get_particle(1), top.get_particle(2),
                    top.get_particle(3), 2);

    const topology::Topology copied(top);
    ASSERT_EQ(copied.torsion_tables().size(), 2u);
    EXPECT_FLOAT_EQ(copied.torsion_tables()[0].energy[1], 5.0f);
    EXPECT_FLOAT_EQ(copied.torsion_tables()[1].energy[1], 6.0f);
    ASSERT_EQ(copied.torsions().size(), 2u);
    EXPECT_EQ(copied.torsions()[0].table, 0u);
    EXPECT_EQ(copied.torsions()[1].table, 1u);
    expect_torsion_on_positions(copied, 0, {1, 2, 3, 4});
}

// Two curves that differ, however slightly, are two curves. Interning is a
// bitwise question on purpose: fusing them would quietly give one bond the
// other's barrier.
TEST(Topology, merge_keeps_torsion_tables_that_differ)
{
    topology::Topology top1, top2;
    top1.add_particles(generate_random_particles(4));
    top2.add_particles(generate_random_particles(4));

    topology::Topology::TorsionTable nudged = sample_table(1.0f);
    nudged.energy.back() += 1e-6f;

    top1.set_torsion_tables({sample_table(1.0f)});
    top2.set_torsion_tables({nudged});
    top1.add_torsion(2, top1.get_particle(0), top1.get_particle(1), top1.get_particle(2),
                     top1.get_particle(3), 0);
    top2.add_torsion(2, top2.get_particle(0), top2.get_particle(1), top2.get_particle(2),
                     top2.get_particle(3), 0);

    const topology::Topology merged = top1.merge(top2);
    EXPECT_EQ(merged.torsion_tables().size(), 2u);
    ASSERT_EQ(merged.torsions().size(), 2u);
    EXPECT_EQ(merged.torsions()[0].table, 0u);
    EXPECT_EQ(merged.torsions()[1].table, 1u);
}

// readTopology returns by value, so the torsions were already gone before
// merge() ever ran: a single-file round trip lost them too.
TEST(Topology, copy_and_assignment_keep_torsions)
{
    topology::Topology top;
    top.add_particles(generate_random_particles(6));
    top.set_torsion_tables({sample_table(5.0f)});
    top.add_torsion(3, top.get_particle(1), top.get_particle(2), top.get_particle(3),
                    top.get_particle(4), 0);

    const topology::Topology copied(top);
    ASSERT_EQ(copied.torsions().size(), 1u);
    ASSERT_EQ(copied.torsion_tables().size(), 1u);
    EXPECT_EQ(copied.torsions()[0].family, 3u);

    topology::Topology assigned;
    assigned = top;
    ASSERT_EQ(assigned.torsions().size(), 1u);
    ASSERT_EQ(assigned.torsion_tables().size(), 1u);

    // Assignment replaces rather than accumulates.
    assigned = top;
    EXPECT_EQ(assigned.torsions().size(), 1u);
    EXPECT_EQ(assigned.torsion_tables().size(), 1u);

    expect_torsion_on_positions(copied, 0, {1, 2, 3, 4});
    expect_torsion_on_positions(assigned, 0, {1, 2, 3, 4});
}

// ====================================================================================
//
// Add particles
//
// ====================================================================================

TEST(Topology, add_particle_one_by_one)
{
    topology::Topology top;
    topology::Particle p1, p2;

    top.particles().push_back(p1);
    EXPECT_EQ(top.number_of_particles(), 1);

    top.add_particle(p2);
    EXPECT_EQ(top.number_of_particles(), 2);
}

TEST(Topology, add_particle_container)
{
    topology::Topology top;
    std::vector<topology::Particle> particles(2);

    top.add_particles(particles);
    EXPECT_EQ(top.number_of_particles(), 2);
}

TEST(Topology, add_particle_initializer_list)
{
    topology::Topology top;
    topology::Particle p1, p2;

    top.add_particles({p1, p2});
    EXPECT_EQ(top.number_of_particles(), 2);
}

TEST(Topology, add_spring)
{
    topology::Topology top;
    topology::Particle p1, p2;
    top.add_particles({p1, p2});

    top.add_spring(top.get_particle(0), top.get_particle(1), 1.0, 1.0);

    EXPECT_EQ(top.number_of_springs(), 1);
    EXPECT_FLOAT_EQ(top.get_spring(0).equilibrium(), 1.0);
    EXPECT_FLOAT_EQ(top.get_spring(0).stiffness(), 1.0);
}

// Checks that springs are added between all particles within a cutoff distance.
TEST(Topology, add_springs_from_cutoff)
{
    topology::Topology top;
    top.add_particles(generate_random_particles(1000));
    top.add_springs_from_cutoff(10.0);
    ASSERT_GE(top.number_of_springs(), 1);

    for (size_t i = 0; i < top.number_of_particles(); ++i)
    {
        for (size_t j = i + 1; j < top.number_of_particles(); ++j)
        {
            const topology::Particle & p1 = top.get_particle(i);
            const topology::Particle & p2 = top.get_particle(j);
            double distance = measure::distance(p1, p2);

            if (distance < 10.0)
                EXPECT_TRUE(top.has_spring_between(p1, p2));

            // else
            //     EXPECT_FALSE(top.has_spring_between(p1, p2));
        }
    }
}

// Four particles on a line, two per topology, every neighbour within the
// cutoff. The join must cross the topology boundary and must NOT act inside one
// -- the whole point of the "between" variant, and something nothing covered
// although a 70S assembled with it lost two thirds of its base pairs to springs
// this function created.
static topology::Topology two_strands()
{
    topology::Topology top;
    for (size_t t = 0; t < 2; ++t)
        for (size_t k = 0; k < 2; ++k)
        {
            topology::Particle p;
            const std::array<double, 3> pos = {static_cast<double>(k) * 2.0, static_cast<double>(t) * 2.0, 0.0};
            p.set_position(pos);
            p.properties().set_topology_id(t);
            p.properties().set_name(k == 0 ? "N" : "O");
            p.properties().set_residue_name("ALA");
            top.add_particle(p);
        }
    return top;
}

TEST(Topology, add_springs_between_topologies_joins_across_and_not_within)
{
    topology::Topology top = two_strands();
    top.add_springs_between_topologies_from_cutoff(10.0);

    // 0,1 are topology 0 and 2,3 topology 1: the four crossing pairs, none of
    // the two internal ones.
    EXPECT_EQ(top.number_of_springs(), 4u);
    EXPECT_FALSE(top.has_spring_between(top.get_particle(0), top.get_particle(1)));
    EXPECT_FALSE(top.has_spring_between(top.get_particle(2), top.get_particle(3)));
    for (size_t a = 0; a < 2; ++a)
        for (size_t b = 2; b < 4; ++b)
            EXPECT_TRUE(top.has_spring_between(top.get_particle(a), top.get_particle(b)))
                << a << "-" << b;
}

// The veto mergespn uses to keep a join from welding a pair the hydrogen bond
// term is meant to form. Here it refuses any pair of atoms both named "O", so
// the expected outcome is exact rather than approximate.
TEST(Topology, add_springs_between_topologies_honours_the_veto)
{
    topology::Topology top = two_strands();
    size_t asked = 0;
    top.add_springs_between_topologies_from_cutoff(
        10.0, 1.0, [&asked](const topology::Particle & a, const topology::Particle & b) {
            ++asked;
            return a.properties().name() == "O" && b.properties().name() == "O";
        });

    // Particles 1 and 3 are the two "O": that one crossing pair is refused and
    // the other three are kept.
    EXPECT_EQ(top.number_of_springs(), 3u);
    EXPECT_FALSE(top.has_spring_between(top.get_particle(1), top.get_particle(3)));
    EXPECT_TRUE(top.has_spring_between(top.get_particle(0), top.get_particle(2)));
    EXPECT_TRUE(top.has_spring_between(top.get_particle(0), top.get_particle(3)));
    EXPECT_TRUE(top.has_spring_between(top.get_particle(1), top.get_particle(2)));
    // And it was consulted, so a veto that is never called cannot pass by
    // looking like one that refuses nothing.
    EXPECT_GT(asked, 0u);
}

// A null veto must behave exactly as no veto at all, since every caller that
// does not ask for one passes nullptr.
TEST(Topology, add_springs_between_topologies_with_a_null_veto_is_unchanged)
{
    topology::Topology with = two_strands(), without = two_strands();
    with.add_springs_between_topologies_from_cutoff(10.0, 1.0, nullptr);
    without.add_springs_between_topologies_from_cutoff(10.0);
    EXPECT_EQ(with.number_of_springs(), without.number_of_springs());
}

TEST(Topology, to_spring_network)
{
    topology::Topology top;
    top.add_particles(generate_random_particles(1000));
    top.add_springs_from_cutoff(10.0);
    ASSERT_GE(top.number_of_springs(), 1);

    spn::SpringNetwork spn;
    top.to_spring_network(spn);

    EXPECT_EQ(spn.getNumberOfParticles(), top.number_of_particles());
    EXPECT_EQ(spn.getNumberOfSprings(), top.number_of_springs());
}


// -- Main function  ----------------------------------------------------------
// The hydrogen bond's angular weight makes the antecedent a third body, and
// its gradient is easy to transcribe with a sign flipped -- which is exactly
// what happened once and what nothing but this check caught (the energy is
// unaffected by it, and so is every pairing count).
// The LOBE form of a site's direction, against finite differences.
//
// A planar sp2 site with one heavy neighbour and two hydrogens -- an exocyclic
// amine, a carbonyl oxygen -- has TWO directions, at +/- 62 degrees of its axis
// and in its plane, and the bond takes whichever fits. The plane comes from a
// third atom of the same group, marked '~' in the .hbond table, and that atom
// enters the gradient like an antecedent does. Four bodies carry force here, not
// three, and the derivation goes through a Gram-Schmidt projection, so it is
// exactly the kind of expression a sign error hides in.
// FOUR cases: both lobe geometries, each with the partner on either side of the
// axis so sigma comes out +1 in one and -1 in the other. One sign convention has to
// satisfy all four, which is what stops this being fitted to a single case -- the
// algebra's B term came out inverted on the first attempt, and only a case of the
// opposite sigma distinguishes that from a correct one.
//
// The angle is measured from e1 = self - antecedent1. For a carbonyl carbon whose
// antecedent is its own oxygen, e1 points AWAY from the oxygen, so Burgi-Dunitz's
// 105 degrees of the C=O axis is written as 75 here: a lobe at 75 degrees of e1 puts
// the partner at exactly 105.0 of C->O, which is checked below.
struct LobeCase
{
    std::array<std::array<double, 3>, 4> pos; // antecedent1, plane atom, site, partner
    int mode;
    float angle;
};

class HydrogenBondLobeForces : public ::testing::TestWithParam<LobeCase>
{
};

INSTANTIATE_TEST_SUITE_P(
    BothGeometriesBothLobes, HydrogenBondLobeForces,
    ::testing::Values(
        // IN PLANE, 62 degrees: an exocyclic amine's two hydrogens. The partner is
        // off-axis to one side, then to the other.
        LobeCase{{{{0.0, 0.0, 0.0}, {-0.7, 1.2, 0.05}, {1.35, 0.22, -0.11}, {2.6, 2.3, 0.4}}},
                 spn::Particle::HBOND_LOBES_IN_PLANE, 62.0f},
        LobeCase{{{{0.0, 0.0, 0.0}, {-0.7, 1.2, 0.05}, {1.35, 0.22, -0.11}, {3.09, -1.91, 1.32}}},
                 spn::Particle::HBOND_LOBES_IN_PLANE, 62.0f},
        // OUT OF PLANE, 75 degrees: the Burgi-Dunitz approach to a carbonyl carbon.
        // Antecedent1 is the oxygen at the origin, the site is the carbon 1.23 A
        // along x, and the plane atom puts the sp2 plane at z = 0 -- so the lobes run
        // along +/- z and the Burgi-Dunitz angle comes out at 103.4 degrees of C->O.
        //
        // The partner is tilted off the lobe TOWARD THE IN-PLANE PERPENDICULAR, not
        // within the (axis, normal) plane, and that is not cosmetic: tilt it inside
        // that plane and everything lies in one plane, ts comes out parallel to the
        // axis, B is EXACTLY zero and the plane atom carries no force at all. The
        // test would then pass while never exercising the term it exists for. Here
        // the weight is 0.800 and |B| is 0.332.
        LobeCase{{{{0.0, 0.0, 0.0}, {1.93, 1.30, 0.0}, {1.23, 0.0, 0.0}, {1.924, 1.342, 2.592}}},
                 spn::Particle::HBOND_LOBES_OUT_OF_PLANE, 75.0f},
        LobeCase{{{{0.0, 0.0, 0.0}, {1.93, 1.30, 0.0}, {1.23, 0.0, 0.0}, {1.924, 1.342, -2.592}}},
                 spn::Particle::HBOND_LOBES_OUT_OF_PLANE, 75.0f}));

TEST_P(HydrogenBondLobeForces, match_energy_gradient_by_finite_differences)
{
    topology::Topology top;
    const LobeCase param = GetParam();
    const std::array<std::array<double, 3>, 4> pos = param.pos;
    for (size_t i = 0; i < pos.size(); ++i)
    {
        topology::ParticleProperties p;
        p.set_position(Vector3f(static_cast<float>(pos[i][0]), static_cast<float>(pos[i][1]),
                                static_cast<float>(pos[i][2])));
        p.set_mass(12.0f);
        p.set_residue_id(static_cast<int>(i) + 1);
        top.add_particle(topology::Particle(p));
    }

    spn::SpringNetwork spn;
    top.to_spring_network(spn);
    spn.getParticle(2).setDonorCapacity(2);
    spn.getParticle(2).setAntecedentIndex(0);
    spn.getParticle(2).setAntecedentIndex2(1);
    spn.getParticle(2).setLobes(param.mode, param.angle);
    spn.getParticle(3).setAcceptorCapacity(1);

    configuration::Configuration conf = configuration::defaultConfiguration();
    conf.hbond.enable = true;
    conf.hbond.cutoff = 7.0;
    spn.setup(conf);

    auto energy = [&]() {
        for (size_t i = 0; i < spn.getNumberOfParticles(); ++i)
            spn.getParticle(i).resetForce();
        spn.computeForces();
        return spn.getHydrogenBondEnergy();
    };

    const float e0 = energy();
    std::array<Vector3f, 4> analytic;
    for (size_t i = 0; i < 4; ++i)
        analytic[i] = spn.getParticle(i).getForce();

    ASSERT_LT(e0, -1.0f) << "no bond formed, so this measures nothing";
    // Both the heavy neighbour AND the plane atom must carry force: if either is
    // inert the lobe direction is not being differentiated through.
    ASSERT_GT(analytic[0].norm(), 1e-6f) << "the heavy neighbour carries no force";
    ASSERT_GT(analytic[1].norm(), 1e-6f) << "the PLANE atom carries no force: the lobe is not differentiated";

    // And the weight must be strictly inside (0, 1), otherwise the angular
    // derivative is zero or saturated and the test passes on a radial force.
    {
        const Vector3f v = spn.getParticle(3).getPosition() - spn.getParticle(2).getPosition();
        const Vector3f hd = spn.donorDirection(spn.getParticle(2), v / v.norm(), true);
        const float w = biospring::forcefield::hydrogen_bond_angular_factor(hd.dot(v / v.norm()));
        ASSERT_GT(w, 0.1f) << "angular weight " << w << " is too close to zero";
        ASSERT_LT(w, 0.95f) << "angular weight " << w << " is saturated";
        // And the direction must BE a lobe, not the axis: the site's own angle apart
        // from it, whichever geometry this case uses.
        const Vector3f axis = (spn.getParticle(2).getPosition() - spn.getParticle(0).getPosition());
        EXPECT_NEAR(hd.dot(axis / axis.norm()),
                    std::cos(param.angle * static_cast<float>(M_PI) / 180.0f), 1e-3f);
        // An out-of-plane lobe must actually leave the plane; an in-plane one must
        // stay in it. Otherwise the two modes could be silently the same code path.
        const Vector3f pl = spn.getParticle(1).getPosition() - spn.getParticle(0).getPosition();
        const Vector3f nrm = (axis ^ pl);
        const float outofplane = std::abs(hd.dot(nrm / nrm.norm()));
        if (param.mode == spn::Particle::HBOND_LOBES_OUT_OF_PLANE)
            EXPECT_GT(outofplane, 0.9f) << "an out-of-plane lobe is lying in the plane";
        else
            EXPECT_LT(outofplane, 1e-3f) << "an in-plane lobe is leaving the plane";
    }

    const float h = 1e-2f;
    for (size_t i = 0; i < 4; ++i)
    {
        for (int dim = 0; dim < 3; ++dim)
        {
            const Vector3f saved = spn.getParticle(i).getPosition();
            Vector3f displaced = saved;
            auto set_dim = [&](Vector3f & v, float value) {
                if (dim == 0) v.setX(value);
                else if (dim == 1) v.setY(value);
                else v.setZ(value);
            };
            auto get_dim = [&](const Vector3f & v) { return dim == 0 ? v.getX() : (dim == 1 ? v.getY() : v.getZ()); };

            set_dim(displaced, get_dim(saved) + h);
            spn.getParticle(i).setPosition(displaced);
            const float e_plus = energy();

            set_dim(displaced, get_dim(saved) - h);
            spn.getParticle(i).setPosition(displaced);
            const float e_minus = energy();

            spn.getParticle(i).setPosition(saved);

            const float fd = -(e_plus - e_minus) / (2.0f * h);
            const float an = get_dim(analytic[i]) /
                             static_cast<float>(biospring::forcefield::GLOBAL_SPRING_FORCE_CONVERT);
            EXPECT_NEAR(fd, an, 3e-2f * std::max(1.0f, std::abs(an)))
                << "particle " << i << " dim " << dim;
        }
    }
}

// With sin(62) taken out of the lobe form it collapses to the single-antecedent
// direction, so the two forms must agree in that limit. This checks the SITE
// rather than the force: a lobe site whose acceptor sits exactly on the axis is
// weaker than a plain axis site by cos^2(62), and by nothing else.
TEST(Topology, a_lobe_site_reduces_to_the_axis_when_the_partner_is_on_it)
{
    topology::Topology top;
    const std::array<std::array<double, 3>, 4> pos = {{{0.0, 0.0, 0.0},
                                                       {-0.7, 1.2, 0.05},
                                                       {1.35, 0.0, 0.0},
                                                       {4.25, 0.0, 0.0}}};
    for (size_t i = 0; i < pos.size(); ++i)
    {
        topology::ParticleProperties p;
        p.set_position(Vector3f(static_cast<float>(pos[i][0]), static_cast<float>(pos[i][1]),
                                static_cast<float>(pos[i][2])));
        p.set_mass(12.0f);
        p.set_residue_id(static_cast<int>(i) + 1);
        top.add_particle(topology::Particle(p));
    }
    spn::SpringNetwork spn;
    top.to_spring_network(spn);
    spn.getParticle(2).setDonorCapacity(2);
    spn.getParticle(2).setAntecedentIndex(0);
    spn.getParticle(2).setAntecedentIndex2(1);
    spn.getParticle(3).setAcceptorCapacity(1);
    configuration::Configuration conf = configuration::defaultConfiguration();
    conf.hbond.enable = true;
    conf.hbond.cutoff = 7.0;
    spn.setup(conf);

    const Vector3f towards(1.0f, 0.0f, 0.0f);
    // The axis form: antecedent 0 only, so the direction is +x exactly.
    spn.getParticle(2).setLobes(spn::Particle::HBOND_LOBES_NONE, 62.0f);
    spn.getParticle(2).setAntecedentIndex2(-1);
    const Vector3f axis = spn.donorDirection(spn.getParticle(2), towards, true);
    EXPECT_NEAR(axis.dot(towards), 1.0f, 1e-5f);

    // Either lobe form: the same axis, tilted by the site's own angle. Both must be
    // unit and both must sit exactly that angle off the axis -- what separates them
    // is the PLANE they tilt into, which the finite-difference cases above check.
    spn.getParticle(2).setAntecedentIndex2(1);
    for (int mode : {spn::Particle::HBOND_LOBES_IN_PLANE, spn::Particle::HBOND_LOBES_OUT_OF_PLANE})
    {
        for (float angle : {62.0f, 75.0f, 105.0f})
        {
            spn.getParticle(2).setLobes(mode, angle);
            const Vector3f lobe = spn.donorDirection(spn.getParticle(2), towards, true);
            EXPECT_NEAR(lobe.dot(towards), std::cos(angle * static_cast<float>(M_PI) / 180.0f), 1e-4f)
                << "mode " << mode << " angle " << angle;
            EXPECT_NEAR(lobe.norm(), 1.0f, 1e-5f) << "mode " << mode << " angle " << angle;
        }
    }
}

TEST(Topology, hydrogen_bond_forces_match_energy_gradient_by_finite_differences)
{
    topology::Topology top;

    // Antecedent, donor, acceptor. Deliberately off-axis and off-equilibrium
    // so the radial and the angular term are both doing real work, and the
    // angle is nowhere near 0 or 90 degrees where one of them vanishes.
    const std::array<std::array<double, 3>, 3> pos = {{{0.0, 0.0, 0.0},
                                                       {1.35, 0.22, -0.11},
                                                       {3.4, 1.9, 0.35}}};
    for (size_t i = 0; i < pos.size(); ++i)
    {
        topology::ParticleProperties p;
        p.set_position(Vector3f(static_cast<float>(pos[i][0]), static_cast<float>(pos[i][1]),
                                static_cast<float>(pos[i][2])));
        p.set_mass(12.0f);
        // Distinct residues: the pairing rule skips a candidate inside the
        // donor's own residue (a backbone N and O sit at covalent distance
        // and would otherwise always win).
        p.set_residue_id(static_cast<int>(i) + 1);
        top.add_particle(topology::Particle(p));
    }

    spn::SpringNetwork spn;
    top.to_spring_network(spn);
    spn.getParticle(1).setDonorCapacity(1);
    spn.getParticle(1).setAntecedentIndex(0);
    spn.getParticle(2).setAcceptorCapacity(1);

    configuration::Configuration conf = configuration::defaultConfiguration();
    conf.hbond.enable = true;
    conf.hbond.cutoff = 7.0;
    spn.setup(conf);

    auto energy = [&]() {
        for (size_t i = 0; i < spn.getNumberOfParticles(); ++i)
            spn.getParticle(i).resetForce();
        spn.computeForces();
        return spn.getHydrogenBondEnergy();
    };

    const float e0 = energy();
    std::array<Vector3f, 3> analytic;
    for (size_t i = 0; i < 3; ++i)
        analytic[i] = spn.getParticle(i).getForce();

    // The bond must actually exist, and the angular weight must be strictly
    // between 0 and 1 -- otherwise this test would pass on a two-body force.
    ASSERT_LT(e0, -1.0f);
    ASSERT_GT(analytic[0].norm(), 1e-6f) << "the antecedent carries no force: the angular term is inert";

    const float h = 1e-2f;
    for (size_t i = 0; i < 3; ++i)
    {
        for (int dim = 0; dim < 3; ++dim)
        {
            const Vector3f saved = spn.getParticle(i).getPosition();
            Vector3f displaced = saved;
            auto set_dim = [&](Vector3f & v, float value) {
                if (dim == 0) v.setX(value);
                else if (dim == 1) v.setY(value);
                else v.setZ(value);
            };
            auto get_dim = [&](const Vector3f & v) { return dim == 0 ? v.getX() : (dim == 1 ? v.getY() : v.getZ()); };

            set_dim(displaced, get_dim(saved) + h);
            spn.getParticle(i).setPosition(displaced);
            const float e_plus = energy();

            set_dim(displaced, get_dim(saved) - h);
            spn.getParticle(i).setPosition(displaced);
            const float e_minus = energy();

            spn.getParticle(i).setPosition(saved);

            const float fd = -(e_plus - e_minus) / (2.0f * h);
            const float an = get_dim(analytic[i]) /
                             static_cast<float>(biospring::forcefield::GLOBAL_SPRING_FORCE_CONVERT);
            EXPECT_NEAR(fd, an, 3e-2f * std::max(1.0f, std::abs(an)))
                << "particle " << i << " dim " << dim;
        }
    }
}

TEST(Topology, hydrogen_bond_bisector_forces_match_energy_gradient)
{
    topology::Topology top;

    // TWO antecedents, donor, acceptor. With two, the hydrogen's direction is
    // the sum of the two away-from-antecedent unit vectors, so the angular
    // term's gradient reaches four atoms instead of three, and each new term
    // carries a projector that is easy to transcribe with a sign or a
    // normalisation wrong. Nothing but a finite-difference check would see
    // it: the energy, the pairing and the bond count are all unaffected.
    //
    // Placed so neither antecedent lies along the donor-acceptor line and the
    // two are not symmetric about it, which would let a wrong split cancel.
    const std::array<std::array<double, 3>, 4> pos = {{{0.0, 0.0, 0.0},
                                                       {0.7, -1.15, 0.31},
                                                       {1.35, 0.22, -0.11},
                                                       {3.4, 1.9, 0.35}}};
    for (size_t i = 0; i < pos.size(); ++i)
    {
        topology::ParticleProperties p;
        p.set_position(Vector3f(static_cast<float>(pos[i][0]), static_cast<float>(pos[i][1]),
                                static_cast<float>(pos[i][2])));
        p.set_mass(12.0f);
        // Distinct residues: the pairing rule skips a candidate inside the
        // donor's own residue (a backbone N and O sit at covalent distance
        // and would otherwise always win).
        p.set_residue_id(static_cast<int>(i) + 1);
        top.add_particle(topology::Particle(p));
    }

    spn::SpringNetwork spn;
    top.to_spring_network(spn);
    spn.getParticle(2).setDonorCapacity(1);
    spn.getParticle(2).setAntecedentIndex(0);
    spn.getParticle(2).setAntecedentIndex2(1);
    spn.getParticle(3).setAcceptorCapacity(1);

    configuration::Configuration conf = configuration::defaultConfiguration();
    conf.hbond.enable = true;
    conf.hbond.cutoff = 7.0;
    spn.setup(conf);

    auto energy = [&]() {
        for (size_t i = 0; i < spn.getNumberOfParticles(); ++i)
            spn.getParticle(i).resetForce();
        spn.computeForces();
        return spn.getHydrogenBondEnergy();
    };

    const float e0 = energy();
    std::array<Vector3f, 4> analytic;
    for (size_t i = 0; i < 4; ++i)
        analytic[i] = spn.getParticle(i).getForce();

    // The bond must actually exist, and the angular weight must be strictly
    // between 0 and 1 -- otherwise this test would pass on a two-body force.
    ASSERT_LT(e0, -1.0f);
    ASSERT_GT(analytic[0].norm(), 1e-6f) << "the first antecedent carries no force";
    ASSERT_GT(analytic[1].norm(), 1e-6f) << "the second carries none: the bisector is not in play";

    const float h = 1e-2f;
    for (size_t i = 0; i < 4; ++i)
    {
        for (int dim = 0; dim < 3; ++dim)
        {
            const Vector3f saved = spn.getParticle(i).getPosition();
            Vector3f displaced = saved;
            auto set_dim = [&](Vector3f & v, float value) {
                if (dim == 0) v.setX(value);
                else if (dim == 1) v.setY(value);
                else v.setZ(value);
            };
            auto get_dim = [&](const Vector3f & v) { return dim == 0 ? v.getX() : (dim == 1 ? v.getY() : v.getZ()); };

            set_dim(displaced, get_dim(saved) + h);
            spn.getParticle(i).setPosition(displaced);
            const float e_plus = energy();

            set_dim(displaced, get_dim(saved) - h);
            spn.getParticle(i).setPosition(displaced);
            const float e_minus = energy();

            spn.getParticle(i).setPosition(saved);

            const float fd = -(e_plus - e_minus) / (2.0f * h);
            const float an = get_dim(analytic[i]) /
                             static_cast<float>(biospring::forcefield::GLOBAL_SPRING_FORCE_CONVERT);
            EXPECT_NEAR(fd, an, 3e-2f * std::max(1.0f, std::abs(an)))
                << "particle " << i << " dim " << dim;
        }
    }
}

// THE CONE FORM, which is the one whose direction depends on the BOND and not
// only on the site: a rotating group (hydroxyl, thiol, ammonium) aims its
// hydrogen at the partner, so the weight is cos^2(theta - ANGLE) where theta is
// the angle to the single bond axis. Two things need checking and they are
// different: that the energy is the right function of the geometry, and that the
// force is that energy's gradient. This test does the first.
// THE EXPLICIT HYDROGEN FORM, whose whole difference from the single-antecedent
// one is a SIGN: every other form builds its direction as (self - antecedent), so
// the chain rule carries a minus onto that atom, while this one is (H - self) and
// does not. Nothing but a finite-difference check sees a sign: the energy, the
// weight, the bond count and the direction are all identical under it, and only
// the force on the hydrogen comes out backwards.
TEST(Topology, hydrogen_bond_explicit_hydrogen_forces_match_energy_gradient)
{
    topology::Topology top;

    // antecedent, donor, its hydrogen, acceptor -- four, so the antecedent is a
    // real heavy neighbour and not the hydrogen itself. It sits on -x, so the
    // axis form would aim at +x, 38 degrees off where the hydrogen actually
    // points: a direction that fell back to it would be unmissable. The hydrogen
    // is off the donor-acceptor line, so the weight is strictly inside (0, 1)
    // and its derivative neither zero nor saturated, and the acceptor is off the
    // xy plane so a gradient that collapsed onto a plane would show.
    const std::array<std::array<double, 3>, 4> pos = {
        {{-1.40, 0.0, 0.0}, {0.0, 0.0, 0.0}, {0.60, 0.76, 0.0}, {2.60, 1.20, 0.50}}};
    for (size_t i = 0; i < pos.size(); ++i)
    {
        topology::ParticleProperties p;
        p.set_position(Vector3f(static_cast<float>(pos[i][0]), static_cast<float>(pos[i][1]),
                                static_cast<float>(pos[i][2])));
        p.set_mass(i == 2 ? 1.008f : 12.0f);
        // The antecedent, the donor and its hydrogen are one residue; the
        // acceptor is another, since the pairing rule skips a candidate inside
        // the donor's own residue.
        p.set_residue_id(i == 3 ? 2 : 1);
        top.add_particle(topology::Particle(p));
    }

    spn::SpringNetwork spn;
    top.to_spring_network(spn);
    spn.getParticle(1).setDonorCapacity(1);
    spn.getParticle(1).setAntecedentIndex(0);        // a real antecedent, which...
    spn.getParticle(1).setDonorHydrogenIndex(2);     // ...the named hydrogen beats
    spn.getParticle(3).setAcceptorCapacity(1);

    configuration::Configuration conf = configuration::defaultConfiguration();
    conf.hbond.enable = true;
    conf.hbond.cutoff = 7.0;
    conf.hbond.namedhydrogen = true;
    spn.setup(conf);

    auto energy = [&]() {
        for (size_t i = 0; i < spn.getNumberOfParticles(); ++i)
            spn.getParticle(i).resetForce();
        spn.computeForces();
        return spn.getHydrogenBondEnergy();
    };

    // The direction must BE the hydrogen's, to the bit, and not the axis -- which
    // here is its exact opposite, so a form that fell back would be unmissable.
    const Vector3f v = spn.getParticle(3).getPosition() - spn.getParticle(1).getPosition();
    const Vector3f h = spn.donorDirection(spn.getParticle(1), v / v.norm(), true);
    const Vector3f real = (spn.getParticle(2).getPosition() - spn.getParticle(1).getPosition());
    EXPECT_NEAR(h.dot(real / real.norm()), 1.0f, 1e-5f) << "the direction is not the hydrogen's";
    // And the ACCEPTING role of the same site still reconstructs: away from the
    // antecedent, which here is the opposite of the hydrogen's own side.
    const Vector3f asite = spn.donorDirection(spn.getParticle(1), v / v.norm(), false);
    EXPECT_NEAR(asite.dot(Vector3f(1.0f, 0.0f, 0.0f)), 1.0f, 1e-5f)
        << "the accepting role took the hydrogen, which is the donor's";
    const float w = biospring::forcefield::hydrogen_bond_angular_factor(h.dot(v / v.norm()));
    ASSERT_GT(w, 0.1f) << "angular weight " << w << " too close to zero to test a gradient";
    ASSERT_LT(w, 0.95f) << "angular weight " << w << " saturated";

    const float e0 = energy();
    std::array<Vector3f, 4> analytic;
    for (size_t i = 0; i < 4; ++i)
        analytic[i] = spn.getParticle(i).getForce();

    ASSERT_LT(e0, -1.0f);
    ASSERT_GT(analytic[2].norm(), 1e-6f) << "the hydrogen carries no force: the form is not in play";

    const float step = 1e-2f;
    for (size_t i = 0; i < 4; ++i)
    {
        for (int dim = 0; dim < 3; ++dim)
        {
            const Vector3f saved = spn.getParticle(i).getPosition();
            Vector3f displaced = saved;
            auto set_dim = [&](Vector3f & u, float value) {
                if (dim == 0) u.setX(value);
                else if (dim == 1) u.setY(value);
                else u.setZ(value);
            };
            auto get_dim = [&](const Vector3f & u) { return dim == 0 ? u.getX() : (dim == 1 ? u.getY() : u.getZ()); };

            set_dim(displaced, get_dim(saved) + step);
            spn.getParticle(i).setPosition(displaced);
            const float e_plus = energy();

            set_dim(displaced, get_dim(saved) - step);
            spn.getParticle(i).setPosition(displaced);
            const float e_minus = energy();

            spn.getParticle(i).setPosition(saved);

            const float fd = -(e_plus - e_minus) / (2.0f * step);
            const float an = get_dim(analytic[i]) /
                             static_cast<float>(biospring::forcefield::GLOBAL_SPRING_FORCE_CONVERT);
            EXPECT_NEAR(fd, an, 3e-2f * std::max(1.0f, std::abs(an)))
                << "particle " << i << " dim " << dim;
        }
    }
}

TEST(Topology, hydrogen_bond_cone_weight_is_the_offset_cosine)
{
    // antecedent -> donor along +x, so e1 is +x and theta is read directly.
    // The acceptor is placed at a chosen theta, at the Morse minimum so the
    // radial factor is exactly the well depth.
    const float alpha = 71.5f;
    const auto weight_at = [&](float theta_deg) {
        topology::Topology top;
        const float t = theta_deg * static_cast<float>(M_PI) / 180.0f;
        const float re = 2.9f; // the shipped equilibrium
        const std::array<std::array<float, 3>, 3> pos = {
            {{0.0f, 0.0f, 0.0f}, {1.4f, 0.0f, 0.0f}, {1.4f + re * std::cos(t), re * std::sin(t), 0.0f}}};
        for (size_t i = 0; i < pos.size(); ++i)
        {
            topology::ParticleProperties pp;
            pp.set_position(Vector3f(pos[i][0], pos[i][1], pos[i][2]));
            pp.set_mass(12.0f);
            pp.set_residue_id(static_cast<int>(i) + 1);
            top.add_particle(topology::Particle(pp));
        }
        spn::SpringNetwork spn;
        top.to_spring_network(spn);
        spn.getParticle(1).setDonorCapacity(1);
        spn.getParticle(1).setAntecedentIndex(0);
        spn.getParticle(1).setLobes(spn::Particle::HBOND_LOBES_CONE, alpha);
        spn.getParticle(2).setAcceptorCapacity(1);
        configuration::Configuration conf = configuration::defaultConfiguration();
        conf.hbond.enable = true;
        conf.hbond.cutoff = 7.0;
        spn.setup(conf);
        for (size_t i = 0; i < spn.getNumberOfParticles(); ++i)
            spn.getParticle(i).resetForce();
        spn.computeForces();
        // At the Morse minimum the energy IS -De times the angular weight, and
        // the acceptor has no antecedent so only the donor's factor applies.
        return spn.getHydrogenBondEnergy() / -16.7f;
    };

    const auto expected = [&](float theta_deg) {
        const float c = std::cos((theta_deg - alpha) * static_cast<float>(M_PI) / 180.0f);
        return c > 0.0f ? c * c : 0.0f;
    };

    // ON the cone: a perfectly aimed hydroxyl scores 1, where the on-axis form
    // it replaces could never score above cos^2(71.5) = 0.100.
    EXPECT_NEAR(weight_at(alpha), 1.0f, 2e-3f);
    // ON THE AXIS: every azimuth is equivalent and the weight is cos^2(ANGLE)
    // exactly -- the value that used to be the ceiling is now the floor of the
    // forward hemisphere.
    EXPECT_NEAR(weight_at(0.0f), expected(0.0f), 2e-3f);
    EXPECT_NEAR(weight_at(0.0f), 0.1004f, 2e-3f);
    // And in between, on both sides of the cone.
    for (const float theta : {20.0f, 40.0f, 60.0f, 85.0f, 110.0f, 140.0f})
        EXPECT_NEAR(weight_at(theta), expected(theta), 3e-3f) << "theta " << theta;
}

// And the second: the force is that energy's gradient. The cone's chain rule is
// the single-antecedent one scaled by d(cos t)/d(cos theta), which is a scalar
// that is zero at perfect aim and negative past it -- a sign this test would
// catch and no energy would.
TEST(Topology, hydrogen_bond_cone_forces_match_energy_gradient)
{
    topology::Topology top;

    // theta about 40 degrees, so the weight is strictly inside (0, 1) and the
    // cone scalar is strictly negative; the acceptor is off the xy plane so a
    // gradient that collapsed onto a plane would show.
    const std::array<std::array<double, 3>, 3> pos = {
        {{0.0, 0.0, 0.0}, {1.4, 0.0, 0.0}, {3.6, 1.75, 0.63}}};
    for (size_t i = 0; i < pos.size(); ++i)
    {
        topology::ParticleProperties p;
        p.set_position(Vector3f(static_cast<float>(pos[i][0]), static_cast<float>(pos[i][1]),
                                static_cast<float>(pos[i][2])));
        p.set_mass(12.0f);
        p.set_residue_id(static_cast<int>(i) + 1);
        top.add_particle(topology::Particle(p));
    }

    spn::SpringNetwork spn;
    top.to_spring_network(spn);
    spn.getParticle(1).setDonorCapacity(1);
    spn.getParticle(1).setAntecedentIndex(0);
    spn.getParticle(1).setLobes(spn::Particle::HBOND_LOBES_CONE, 71.5f);
    spn.getParticle(2).setAcceptorCapacity(1);

    configuration::Configuration conf = configuration::defaultConfiguration();
    conf.hbond.enable = true;
    conf.hbond.cutoff = 7.0;
    spn.setup(conf);

    auto energy = [&]() {
        for (size_t i = 0; i < spn.getNumberOfParticles(); ++i)
            spn.getParticle(i).resetForce();
        spn.computeForces();
        return spn.getHydrogenBondEnergy();
    };

    const float e0 = energy();
    std::array<Vector3f, 3> analytic;
    for (size_t i = 0; i < 3; ++i)
        analytic[i] = spn.getParticle(i).getForce();

    ASSERT_LT(e0, -1.0f);
    ASSERT_GT(analytic[0].norm(), 1e-6f) << "the antecedent carries no force: the cone is not in play";

    const float h = 1e-2f;
    for (size_t i = 0; i < 3; ++i)
    {
        for (int dim = 0; dim < 3; ++dim)
        {
            const Vector3f saved = spn.getParticle(i).getPosition();
            Vector3f displaced = saved;
            auto set_dim = [&](Vector3f & v, float value) {
                if (dim == 0) v.setX(value);
                else if (dim == 1) v.setY(value);
                else v.setZ(value);
            };
            auto get_dim = [&](const Vector3f & v) { return dim == 0 ? v.getX() : (dim == 1 ? v.getY() : v.getZ()); };

            set_dim(displaced, get_dim(saved) + h);
            spn.getParticle(i).setPosition(displaced);
            const float e_plus = energy();

            set_dim(displaced, get_dim(saved) - h);
            spn.getParticle(i).setPosition(displaced);
            const float e_minus = energy();

            spn.getParticle(i).setPosition(saved);

            const float fd = -(e_plus - e_minus) / (2.0f * h);
            const float an = get_dim(analytic[i]) /
                             static_cast<float>(biospring::forcefield::GLOBAL_SPRING_FORCE_CONVERT);
            EXPECT_NEAR(fd, an, 3e-2f * std::max(1.0f, std::abs(an)))
                << "particle " << i << " dim " << dim;
        }
    }
}

TEST(Topology, hydrogen_bond_acceptor_angle_forces_match_energy_gradient)
{
    topology::Topology top;

    // FIVE atoms: two antecedents on the donor, the donor, the acceptor, and
    // the acceptor's own antecedent. The angular weight is now a PRODUCT of
    // two factors, one per side, so each side's gradient carries the other
    // side's weight as a scale -- drop that and the forces are wrong by a
    // factor that varies bond by bond while every energy stays right.
    //
    // Original note, still true of the donor side: with two antecedents the
    // hydrogen's direction is
    // the sum of the two away-from-antecedent unit vectors, so the angular
    // term's gradient reaches four atoms instead of three, and each new term
    // carries a projector that is easy to transcribe with a sign or a
    // normalisation wrong. Nothing but a finite-difference check would see
    // it: the energy, the pairing and the bond count are all unaffected.
    //
    // Placed so neither antecedent lies along the donor-acceptor line and the
    // two are not symmetric about it, which would let a wrong split cancel.
    const std::array<std::array<double, 3>, 5> pos = {{{0.0, 0.0, 0.0},
                                                       {0.7, -1.15, 0.31},
                                                       {1.35, 0.22, -0.11},
                                                       {3.4, 1.9, 0.35},
                                                       {4.55, 2.7, -0.4}}};
    for (size_t i = 0; i < pos.size(); ++i)
    {
        topology::ParticleProperties p;
        p.set_position(Vector3f(static_cast<float>(pos[i][0]), static_cast<float>(pos[i][1]),
                                static_cast<float>(pos[i][2])));
        p.set_mass(12.0f);
        // Distinct residues: the pairing rule skips a candidate inside the
        // donor's own residue (a backbone N and O sit at covalent distance
        // and would otherwise always win).
        p.set_residue_id(static_cast<int>(i) + 1);
        top.add_particle(topology::Particle(p));
    }

    spn::SpringNetwork spn;
    top.to_spring_network(spn);
    spn.getParticle(2).setDonorCapacity(1);
    spn.getParticle(2).setAntecedentIndex(0);
    spn.getParticle(2).setAntecedentIndex2(1);
    spn.getParticle(3).setAcceptorCapacity(1);
    spn.getParticle(3).setAntecedentIndex(4);

    configuration::Configuration conf = configuration::defaultConfiguration();
    conf.hbond.enable = true;
    conf.hbond.cutoff = 7.0;
    spn.setup(conf);

    auto energy = [&]() {
        for (size_t i = 0; i < spn.getNumberOfParticles(); ++i)
            spn.getParticle(i).resetForce();
        spn.computeForces();
        return spn.getHydrogenBondEnergy();
    };

    const float e0 = energy();
    std::array<Vector3f, 5> analytic;
    for (size_t i = 0; i < 5; ++i)
        analytic[i] = spn.getParticle(i).getForce();

    // The bond must actually exist, and the angular weight must be strictly
    // between 0 and 1 -- otherwise this test would pass on a two-body force.
    ASSERT_LT(e0, -1.0f);
    ASSERT_GT(analytic[0].norm(), 1e-6f) << "the first antecedent carries no force";
    ASSERT_GT(analytic[1].norm(), 1e-6f) << "the second carries none: the bisector is not in play";
    ASSERT_GT(analytic[4].norm(), 1e-6f) << "the acceptor's antecedent carries none: its angular term is inert";

    const float h = 1e-2f;
    for (size_t i = 0; i < 5; ++i)
    {
        for (int dim = 0; dim < 3; ++dim)
        {
            const Vector3f saved = spn.getParticle(i).getPosition();
            Vector3f displaced = saved;
            auto set_dim = [&](Vector3f & v, float value) {
                if (dim == 0) v.setX(value);
                else if (dim == 1) v.setY(value);
                else v.setZ(value);
            };
            auto get_dim = [&](const Vector3f & v) { return dim == 0 ? v.getX() : (dim == 1 ? v.getY() : v.getZ()); };

            set_dim(displaced, get_dim(saved) + h);
            spn.getParticle(i).setPosition(displaced);
            const float e_plus = energy();

            set_dim(displaced, get_dim(saved) - h);
            spn.getParticle(i).setPosition(displaced);
            const float e_minus = energy();

            spn.getParticle(i).setPosition(saved);

            const float fd = -(e_plus - e_minus) / (2.0f * h);
            const float an = get_dim(analytic[i]) /
                             static_cast<float>(biospring::forcefield::GLOBAL_SPRING_FORCE_CONVERT);
            EXPECT_NEAR(fd, an, 3e-2f * std::max(1.0f, std::abs(an)))
                << "particle " << i << " dim " << dim;
        }
    }
}

int main(int argc, char * argv[])
{
    ::testing::InitGoogleTest(&argc, argv);
    return RUN_ALL_TESTS();
}
