#include <gtest/gtest.h>

#include <algorithm>
#include <vector>

#include "Particle.h"
#include "SpringNetwork.h"
#include "SpringNetworkOpenCL.h"
#include "interactor/Interactor.h"
#include "Vector3f.h"
#include "configuration/Configuration.hpp"

using namespace biospring;

namespace
{

// The smallest system that exercises everything the two backends have to agree
// on: one spring, two particles of DIFFERENT mass, released away from
// equilibrium, with a spring scale that is not 1.
//
// Every one of those details is load-bearing, because each caught a real defect
// when this comparison was first done by hand:
//
//   - a scale of 25 rather than 1: the kernel used to be passed only the unit
//     conversion, never the force field's spring scale, so it pulled 25 times
//     too weakly. With scale = 1 the two paths agree and the bug is invisible.
//   - masses of 12 and 14 rather than 1: the integration kernel used to do
//     velocities += forces*timestep with no mass at all, which is the CPU's
//     answer only when everything weighs 1 Da.
//   - released at 3.5 A from an equilibrium of 2.0 A: a system at equilibrium
//     does not move, and two backends that both do nothing agree perfectly.
//
// It also covers the two structural fixes: the CSR spring offsets (the old
// -1 sentinel made a particle whose successor had no spring contribute
// nothing), and the copy of the device's results back into the Particle
// objects, without which the GPU computed correctly and reported the structure
// it started from.
void buildReleasedSpring(spn::SpringNetwork & network, configuration::Configuration & config)
{
    spn::Particle first;
    first.setPosition(Vector3f(0.0f, 0.0f, 0.0f));
    first.setMass(12.0f);
    network.addParticle(first);

    spn::Particle second;
    second.setPosition(Vector3f(3.5f, 0.0f, 0.0f));
    second.setMass(14.0f);
    network.addParticle(second);

    network.addSpring(0, 1, /*equilibrium=*/2.0f, /*stiffness=*/1.0f);

    config = configuration::defaultConfiguration();
    config.sim.nbsteps = 1000;
    config.sim.timestep = 0.1;
    config.spring.enable = true;
    config.spring.scale = 25.0;
    config.viscosity.enable = true;
    config.viscosity.value = 1.0;

    network.setup(config);
}

// The SAME two particles and the same spring, turned into a Morse well before
// setup so that the device's first upload carries it. De is small against this
// spring's stiffness on purpose: alpha = sqrt(k/(2.De)) = 1.0 A-1 makes a well
// the pair is well outside, so the Morse pulls far more weakly than the
// harmonic law would -- which is what gives the comparison below its teeth.
void buildMorseSpring(spn::SpringNetwork & network, configuration::Configuration & config)
{
    spn::Particle first;
    first.setPosition(Vector3f(0.0f, 0.0f, 0.0f));
    first.setMass(12.0f);
    network.addParticle(first);

    spn::Particle second;
    second.setPosition(Vector3f(3.5f, 0.0f, 0.0f));
    second.setMass(14.0f);
    network.addParticle(second);

    network.addSpring(0, 1, /*equilibrium=*/2.0f, /*stiffness=*/1.0f);
    network.getSpring(0).setDissociation(0.5f);

    config = configuration::defaultConfiguration();
    config.sim.nbsteps = 1000;
    config.sim.timestep = 0.1;
    config.spring.enable = true;
    config.spring.scale = 25.0;
    config.viscosity.enable = true;
    config.viscosity.value = 1.0;

    network.setup(config);
}

float separation(const spn::SpringNetwork & network)
{
    return (network.getParticle(1).getPosition() - network.getParticle(0).getPosition()).norm();
}

// Constructing SpringNetworkOpenCL calls exit() when no platform answers, so
// the availability check has to happen before that, not inside it.
bool hasOpenCLDevice()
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

} // namespace

// The regression this exists to prevent is not a crash: it is the two backends
// quietly computing different physics. They are two implementations of one
// model -- the force law is shared source (forcefield/shared/spring_shared.h,
// compiled as C++ here and as OpenCL C into the kernel), but the memory layout,
// the traversal and the integration are written twice. Nothing else in the
// build fails when they drift.
TEST(SpringNetworkOpenCL, MatchesTheCPUOnAReleasedSpring)
{
    if (!hasOpenCLDevice())
        GTEST_SKIP() << "no OpenCL device available on this machine";

    spn::SpringNetwork cpu;
    configuration::Configuration cpuconfig;
    buildReleasedSpring(cpu, cpuconfig);
    cpu.run();

    SpringNetworkOpenCL gpu;
    configuration::Configuration gpuconfig;
    buildReleasedSpring(gpu, gpuconfig);
    gpu.run();

    const float cpuseparation = separation(cpu);
    const float gpuseparation = separation(gpu);

    // Guard against the test passing because nothing happened on either side:
    // two backends that both do nothing agree perfectly. Over 1000 steps the
    // spring pulls the pair from 3.5 A well past 3.1 A, so anything above that
    // means the run did not take. The long integration is also what makes the
    // agreement below worth asserting -- it gives any real difference a
    // thousand steps to show itself.
    EXPECT_LT(cpuseparation, 3.1f) << "the CPU run did not move the particles";
    EXPECT_LT(gpuseparation, 3.1f) << "the GPU run did not move the particles";

    // Both paths are float, and they sum in different orders, so they are not
    // expected to be bit-identical -- only to be the same physics. Measured
    // agreement on this case is within a thousandth of an Angstrom; the bar is
    // set a little wider, and still far below the 25x, mass-free and
    // never-copied-back failures it is there to catch.
    EXPECT_NEAR(cpuseparation, gpuseparation, 5.0e-3f)
        << "CPU and OpenCL disagree on the separation after " << cpuconfig.sim.nbsteps << " steps";

    // SpringNetworkOpenCL makes its getNumberOfParticles() override private, so
    // the count comes from the CPU side; both networks were built by the same
    // function, so they hold the same two particles.
    for (unsigned i = 0; i < cpu.getNumberOfParticles(); ++i)
    {
        const Vector3f delta = cpu.getParticle(i).getPosition() - gpu.getParticle(i).getPosition();
        EXPECT_LT(delta.norm(), 5.0e-3f) << "particle " << i << " ended up elsewhere on the GPU";
    }
}

namespace
{

// Same released spring, plus a third particle that is STATIC and carries a real
// mass, held to the first by a spring of its own.
//
// That combination is the one the mass-based filter got wrong. The CPU freezes
// a particle because it is absent from its dynamic list; its mass never enters
// into it. The kernel had no notion of the dynamic state and filtered on the
// mass alone, which agrees with the CPU only while every static particle is a
// massless ghost -- true of every example shipped today, and untrue the moment
// anyone builds a network with pdb2spn --static, which freezes particles
// without touching their masses.
void buildWithAnchoredStaticParticle(spn::SpringNetwork & network, configuration::Configuration & config)
{
    spn::Particle first;
    first.setPosition(Vector3f(0.0f, 0.0f, 0.0f));
    first.setMass(12.0f);
    network.addParticle(first);

    spn::Particle second;
    second.setPosition(Vector3f(3.5f, 0.0f, 0.0f));
    second.setMass(14.0f);
    network.addParticle(second);

    spn::Particle anchor;
    anchor.setPosition(Vector3f(0.0f, 3.5f, 0.0f));
    anchor.setMass(12.0f);
    anchor.setDynamic(false);
    network.addParticle(anchor);

    network.addSpring(0, 1, /*equilibrium=*/2.0f, /*stiffness=*/1.0f);
    network.addSpring(0, 2, /*equilibrium=*/2.0f, /*stiffness=*/1.0f);

    config = configuration::defaultConfiguration();
    config.sim.nbsteps = 1000;
    config.sim.timestep = 0.1;
    config.spring.enable = true;
    config.spring.scale = 25.0;
    config.viscosity.enable = true;
    config.viscosity.value = 1.0;

    network.setup(config);
}

} // namespace

TEST(SpringNetworkOpenCL, HoldsStaticParticlesTheWayTheCPUDoes)
{
    if (!hasOpenCLDevice())
        GTEST_SKIP() << "no OpenCL device available on this machine";

    const Vector3f anchorstart(0.0f, 3.5f, 0.0f);

    spn::SpringNetwork cpu;
    configuration::Configuration cpuconfig;
    buildWithAnchoredStaticParticle(cpu, cpuconfig);
    cpu.run();

    SpringNetworkOpenCL gpu;
    configuration::Configuration gpuconfig;
    buildWithAnchoredStaticParticle(gpu, gpuconfig);
    gpu.run();

    // The spring pulls hard on the anchor -- it starts 1.5 A from equilibrium --
    // so it staying put is a statement about the dynamic state being honoured,
    // not about there being nothing to move it.
    EXPECT_LT((cpu.getParticle(2).getPosition() - anchorstart).norm(), 1.0e-5f)
        << "the CPU moved a static particle";
    EXPECT_LT((gpu.getParticle(2).getPosition() - anchorstart).norm(), 1.0e-5f)
        << "the GPU moved a static particle; it is filtering on the mass instead of the dynamic state";

    // And the two dynamic particles, pulled by a spring whose other end is
    // pinned, must still end up in the same place on both paths.
    for (unsigned i = 0; i < 2; ++i)
    {
        const Vector3f delta = cpu.getParticle(i).getPosition() - gpu.getParticle(i).getPosition();
        EXPECT_LT(delta.norm(), 5.0e-3f) << "particle " << i << " ended up elsewhere on the GPU";
    }
}

// ---------------------------------------------------------------------------
// The cell list
// ---------------------------------------------------------------------------
//
// A neighbour structure that quietly misses pairs does not crash and does not
// look wrong. It makes every term built on it too weak, by an amount nothing
// reports -- so the only honest test is against the O(N^2) answer, which is
// what "near" means.
//
// What this exercises that a regular lattice would not: a cloud whose extent is
// not a whole number of cells, particles in the corner cells (whose stencil
// falls outside the grid and must be clipped rather than wrapped, since nothing
// here is periodic), and cells holding several particles at once -- which is
// where the atomic exchange in binParticles earns its keep.
namespace
{
// A meshed chain: a spring on every bond and on every valence angle, which is
// the spring set a --rigidbody mesh produces and the only one the 1-4
// derivation can read. Zig-zagged at 120 degrees so the 1-3 pairs sit at
// 2.60 A and the 1-4 pairs at 3.90, well apart in the only way that matters.
// Alternating charges so Coulomb has something to scale too.
void buildMeshedChain(spn::SpringNetwork & network, configuration::Configuration & config,
                      unsigned n, bool scale14)
{
    for (unsigned i = 0; i < n; ++i)
    {
        spn::Particle p;
        // 1.5 A bonds zig-zagging at 120 degrees: this puts the 1-3 pairs at
        // 2.598 A and the 1-4 pairs at 3.97, which is what the springs below
        // are given as their REST lengths. Getting that wrong leaves every
        // angle spring compressed by a whole angstrom, and one step of a chain
        // under that is enough to send the coordinates to infinity and the
        // cell grid with them.
        //
        // The zig-zag plane is TILTED out of z, which changes no distance and
        // keeps the bounding box three-dimensional: a system flat in one axis
        // gives the cell grid a zero extent there, and the stencil walk does
        // not come back from that.
        const float y = (i % 2) ? 0.75f : 0.0f;
        p.setPosition(Vector3f(1.299f * static_cast<float>(i), 0.866f * y, 0.5f * y));
        p.setMass(12.011f);
        p.setRadius(1.9f);
        p.setEpsilon(0.1f);
        p.setCharge((i % 2) ? 0.4f : -0.4f);
        network.addParticle(p);
    }
    for (unsigned i = 0; i + 1 < n; ++i)
        network.addSpring(i, i + 1, 1.5f, 100.0f); // the bonds
    for (unsigned i = 0; i + 2 < n; ++i)
        network.addSpring(i, i + 2, 2.598f, 100.0f); // the valence angles

    config = configuration::defaultConfiguration();
    config.sim.nbsteps = 1;
    config.sim.timestep = 0.1;
    config.spring.enable = true;
    config.scale14.enable = scale14;
    config.steric.enable = true;
    config.steric.mode = "lennard-jones-12-6Amber";
    config.steric.cutoff = 8.0;
    config.electrostatic.enable = true;
    config.electrostatic.cutoff = 14.0;
    config.viscosity.enable = true;
    config.viscosity.value = 1.0;

    network.setup(config);
}

void buildParticleCloud(spn::SpringNetwork & network, configuration::Configuration & config,
                        unsigned n, float extent)
{
    // A fixed sequence rather than a random one: a test that fails only on
    // some seeds is a test nobody can act on.
    unsigned state = 12345u;
    const auto next = [&state]() {
        state = state * 1103515245u + 12345u;
        return static_cast<float>((state >> 16) & 0x7fffu) / static_cast<float>(0x7fff);
    };

    for (unsigned i = 0; i < n; ++i)
    {
        spn::Particle p;
        // Deliberately off-origin and partly negative: cells are indexed from a
        // measured origin, and a version that assumed positive coordinates
        // would pass on a structure that happens to sit in the first octant.
        p.setPosition(Vector3f(next() * extent - 0.35f * extent,
                               next() * extent - 0.35f * extent,
                               next() * extent - 0.35f * extent));
        p.setMass(12.0f);
        p.setRadius(1.9f);
        // Half carry a charge and a third a hydrophobicity, so the Coulomb and
        // hydrophobic grids hold genuine SUBSETS rather than everyone. With
        // every particle in all three, a grid that ignored its mask would pass.
        if (i % 2 == 0)
            p.setCharge(0.4f);
        if (i % 3 == 0)
            p.setHydrophobicity(1.0f);
        network.addParticle(p);
    }

    config = configuration::defaultConfiguration();
    config.sim.nbsteps = 1;
    config.sim.timestep = 0.1;
    config.spring.enable = false;

    // Three terms, three DIFFERENT cutoffs, which is what makes the per-term
    // grids worth testing: three sets of bins, three cell widths, three
    // populations.
    config.steric.enable = true;
    config.steric.cutoff = 6.0;
    config.electrostatic.enable = true;
    config.electrostatic.cutoff = 14.0;
    config.hydrophobicity.enable = true;
    config.hydrophobicity.cutoff = 10.0;

    network.setup(config);
}

// The O(N^2) answer, which is what "near" means.
std::vector<unsigned> neighborsByBruteForce(const spn::SpringNetwork & network, unsigned i, float cutoff)
{
    std::vector<unsigned> expected;
    for (unsigned j = 0; j < network.getNumberOfParticles(); ++j)
    {
        if (j == i)
            continue;
        if ((network.getParticle(i).getPosition() - network.getParticle(j).getPosition()).norm() <= cutoff)
            expected.push_back(j);
    }
    return expected;
}
} // namespace

TEST(SpringNetworkOpenCL, EachTermGetsItsOwnGridAtItsOwnWidth)
{
    if (!hasOpenCLDevice())
        GTEST_SKIP() << "no OpenCL device available on this machine";

    const unsigned N = 900;
    const float EXTENT = 40.0f;

    SpringNetworkOpenCL gpu;
    configuration::Configuration config;
    buildParticleCloud(gpu, config, N, EXTENT);
    gpu.run();

    struct Term
    {
        const char * name;
        const SpringNetworkOpenCL::CellGrid * grid;
        float cutoff;
        bool (*belongs)(const spn::Particle &);
    };
    const Term terms[] = {
        {"steric", &gpu.cells(), 6.0f,
         [](const spn::Particle &) { return true; }},
        {"electrostatic", &gpu.chargedCells(), 14.0f,
         [](const spn::Particle & p) { return p.isCharged(); }},
        {"hydrophobic", &gpu.hydrophobicCells(), 10.0f,
         [](const spn::Particle & p) { return p.isHydrophobic(); }},
    };

    // Three widths, all different, because each is its term's own search
    // radius. Under the single shared grid these were equal by construction,
    // so this is the assertion that tells the two designs apart.
    EXPECT_NE(gpu.cells().width, gpu.chargedCells().width);
    EXPECT_NE(gpu.cells().width, gpu.hydrophobicCells().width);
    EXPECT_NE(gpu.chargedCells().width, gpu.hydrophobicCells().width);

    for (const Term & term : terms)
    {
        const SpringNetworkOpenCL::CellGrid & grid = *term.grid;
        ASSERT_GT(grid.ncellstotal, 0u) << term.name << " built no cell list at all";

        // A 40 A cloud is nowhere near the cell limit, so the cells built are
        // the cells asked for. Widening is the divergence path, not this one.
        EXPECT_FLOAT_EQ(grid.width, grid.requestedwidth) << term.name;

        // Cells the size of the search radius, so the walk is the 27 cells
        // around the particle's own and no more.
        EXPECT_EQ(biospring_stencil_radius(term.cutoff, grid.width), 1)
            << term.name << " is not walking its own cutoff in one step of cells";

        size_t pairs = 0;
        for (unsigned i = 0; i < N; ++i)
        {
            if (!term.belongs(gpu.getParticle(i)))
                continue;

            std::vector<unsigned> found = gpu.neighborsFromCellList(grid, i, term.cutoff);

            // Brute force over THIS term's population, not over everyone: a
            // grid that ignored its mask would find the uncharged particles
            // too, and this is what catches it.
            std::vector<unsigned> expected;
            for (unsigned j = 0; j < N; ++j)
            {
                if (j == i || !term.belongs(gpu.getParticle(j)))
                    continue;
                if ((gpu.getParticle(i).getPosition() - gpu.getParticle(j).getPosition()).norm()
                    <= term.cutoff)
                    expected.push_back(j);
            }

            std::sort(found.begin(), found.end());
            std::sort(expected.begin(), expected.end());

            // Duplicates matter as much as omissions: a particle counted twice
            // is a force applied twice, and the linked list makes that possible
            // if a stencil ever visits the same cell more than once.
            ASSERT_EQ(found, expected)
                << term.name << "'s walk over its own grid disagrees with the O(N^2) answer"
                << " for particle " << i;
            pairs += expected.size();
        }

        // Guards against passing because nothing is near anything.
        EXPECT_GT(pairs, 500u) << "the cloud is too sparse for " << term.name << " to mean anything";
    }
}

// What happens when the structure no longer fits the grid.
//
// Both backends face it the same way now -- an array over a measured box, which
// a structure can outgrow -- so both answer it the same way.
//
// Cells WIDER than asked for are still exact: every walk derives its stencil
// radius from the width it is handed, so it takes fewer and bigger steps and the
// distance test drops the surplus. The answer to a box too big is therefore
// wider cells, not no grid. This drives it with a cutoff of 1 A and one particle
// 5000 A away, which asks for more cells than the build will allocate and gets
// them widened instead. The neighbour sets must still be exactly the O(N^2) ones:
// degrading towards brute force has to stay correct, or it is not a degradation
// but a bug with a warning attached.
TEST(SpringNetworkOpenCL, TooBigABoxWidensTheCellsAndStaysExact)
{
    if (!hasOpenCLDevice())
        GTEST_SKIP() << "no OpenCL device available on this machine";

    const unsigned N = 200;
    const float CUTOFF = 1.0f;

    SpringNetworkOpenCL gpu;
    configuration::Configuration config;

    unsigned state = 7u;
    const auto next = [&state]() {
        state = state * 1103515245u + 12345u;
        return static_cast<float>((state >> 16) & 0x7fffu) / static_cast<float>(0x7fff);
    };
    for (unsigned i = 0; i < N; ++i)
    {
        spn::Particle p;
        p.setPosition(Vector3f(next() * 6.0f, next() * 6.0f, next() * 6.0f));
        p.setMass(12.0f);
        gpu.addParticle(p);
    }
    // The one that blows the box out.
    spn::Particle far;
    far.setPosition(Vector3f(5000.0f, 5000.0f, 5000.0f));
    far.setMass(12.0f);
    gpu.addParticle(far);

    config = configuration::defaultConfiguration();
    config.sim.nbsteps = 1;
    config.sim.timestep = 0.1;
    config.spring.enable = false;
    config.steric.enable = true;
    config.steric.cutoff = CUTOFF;
    config.electrostatic.enable = false;
    config.hydrophobicity.enable = false;
    gpu.setup(config);
    gpu.run();

    const SpringNetworkOpenCL::CellGrid & grid = gpu.cells();
    ASSERT_GT(grid.ncellstotal, 0u) << "the grid was refused outright instead of widening";
    EXPECT_GT(grid.width, grid.requestedwidth) << "the cells were not widened, so the box cannot have fitted";

    // And it is still the right answer.
    for (unsigned i = 0; i < N + 1; ++i)
    {
        std::vector<unsigned> found = gpu.neighborsFromCellList(grid, i, CUTOFF);
        std::vector<unsigned> expected = neighborsByBruteForce(gpu, i, CUTOFF);
        std::sort(found.begin(), found.end());
        std::sort(expected.begin(), expected.end());
        ASSERT_EQ(found, expected) << "widened cells gave the wrong neighbours for particle " << i;
    }
}

// Coulomb, on the device, against the same run on the CPU.
//
// The two reach it by different routes -- the CPU walks its unordered_map grid
// and evaluates each pair once, handing the other half over; the device walks
// its cell list and evaluates each pair from both ends -- so agreeing is a
// statement about the law and about the neighbour sets, not about shared code
// paths. The force module itself IS shared source
// (forcefield/shared/electrostatic_shared.h), which is what makes the residual
// difference float32 rounding rather than a second transcription.
//
// ALL CHARGES THE SAME SIGN, which is not a detail. The first version of this
// gave them both signs and no steric term, and two opposite charges fell into
// each other: 0.274 A apart after 200 steps, where the 1/r^2 force is some 1900
// times its value at the cutoff. From there the last bit of a float decides
// which way the pair flies, and the two backends ended up 15 A apart on a law
// they both computed correctly. Pure repulsion has no such singularity, so what
// is left to disagree about is the arithmetic. The guard below keeps it that
// way -- a test that quietly starts measuring a collapse again would go on
// passing for a while and then fail for the wrong reason.
namespace
{
void buildChargedCloud(spn::SpringNetwork & network, configuration::Configuration & config, unsigned n,
                       double skin = 0.0, float charge = 0.4f, bool distancedependent = false);

void buildChargedCloud(spn::SpringNetwork & network, configuration::Configuration & config, unsigned n, double skin,
                       float charge, bool distancedependent)
{
    unsigned state = 99u;
    const auto next = [&state]() {
        state = state * 1103515245u + 12345u;
        return static_cast<float>((state >> 16) & 0x7fffu) / static_cast<float>(0x7fff);
    };

    for (unsigned i = 0; i < n; ++i)
    {
        spn::Particle p;
        p.setPosition(Vector3f(next() * 25.0f - 9.0f, next() * 25.0f - 9.0f, next() * 25.0f - 9.0f));
        p.setMass(12.0f);
        p.setCharge(charge);
        network.addParticle(p);
    }
    // One sprung pair, placed AT its rest length and off to the side. Coulomb
    // would throw two like charges 1.4 A apart away from each other at once, so
    // the pair staying there is what says the exclusion ran -- on both backends,
    // by the same measurement.
    //
    // AT its rest length, and that is not a detail. Particles 0 and 1 used to be
    // left wherever the cloud put them, up to 25 A apart, and the spring had to
    // reel them in over 200 steps: the approach reaches a speed at which the pair
    // overshoots through its own rest length, and whether it settles at 1.4 A or
    // at 0.5 turns out to be BISTABLE -- adding unrelated code to this file was
    // enough to flip it, because the choice rides on the last bits. That measured
    // the spring's transient, not the exclusion. buildLattice, the steric test's
    // fixture, had already learned this; this one had not.
    {
        const float away = 60.0f;
        network.getParticle(0).setPosition(Vector3f(away, away, away));
        network.getParticle(1).setPosition(Vector3f(away + 1.4f, away, away));
    }
    network.addSpring(0, 1, /*equilibrium=*/1.4f, /*stiffness=*/500.0f);

    config = configuration::defaultConfiguration();
    config.sim.nbsteps = 200;
    config.sim.timestep = 2.0;
    config.spring.enable = true;
    config.spring.scale = 1.0;
    config.viscosity.enable = true;
    config.viscosity.value = 1.0;
    config.steric.enable = false;
    config.hydrophobicity.enable = false;
    config.electrostatic.enable = true;
    config.electrostatic.scale = 1.0;
    config.electrostatic.cutoff = 12.0;
    config.electrostatic.distancedependent = distancedependent;
    config.sim.neighborskin = skin;

    network.setup(config);
}

// =====================================================================================
//
// The asymmetry of a pair: who is seen, and who looks.
//
// =====================================================================================

// A network of four particles, 3 A apart along x and 2 A in radius -- so every
// pair overlaps and the steric term actually pushes -- one of each kind:
//   0  dynamic, charged      -- looks, and is seen
//   1  STATIC,  charged      -- is seen by 0, does not look
//   2  dynamic, uncharged    -- looks and is seen for steric, neither for Coulomb
//   3  STATIC,  uncharged    -- seen for steric only, never looks
void buildFourKinds(spn::SpringNetwork & network, configuration::Configuration & config,
                    bool steric, bool coulomb, int nbsteps)
{
    const struct { float x; bool dynamic; float charge; } kinds[4] = {
        {0.0f, true, 0.5f}, {3.0f, false, 0.5f}, {6.0f, true, 0.0f}, {9.0f, false, 0.0f}};

    for (const auto & k : kinds)
    {
        spn::Particle p;
        p.setPosition(Vector3f(k.x, 0.0f, 0.0f));
        p.setMass(12.0f);
        p.setCharge(k.charge);
        p.setRadius(2.0f);
        p.setEpsilon(0.5f);
        p.setDynamic(k.dynamic);
        network.addParticle(p);
    }

    config = configuration::defaultConfiguration();
    // The step count is the caller's: looking at the lists wants one step, so
    // that they still describe the geometry they were built for, and comparing
    // the forces wants many, because one step moves the dynamic particles less
    // than the tolerance and a backend that never saw the static ones would
    // still agree.
    config.sim.nbsteps = nbsteps;
    config.sim.timestep = 2.0;
    config.spring.enable = false;
    config.steric.enable = steric;
    config.steric.cutoff = 20.0;
    config.electrostatic.enable = coulomb;
    config.electrostatic.cutoff = 20.0;
    config.hydrophobicity.enable = false;
    network.setup(config);
}
} // namespace

// The rule, stated once and checked on the device's own structure: a STATIC
// particle applies a force to its dynamic neighbours and must therefore be
// visible to them, but has no neighbours of its own, because no force will ever
// be computed on it. That asymmetry is the whole point of having two masks
// rather than one, and it holds for the steric term exactly as for Coulomb --
// the ONLY difference between them is that Coulomb additionally drops the
// particles that carry no charge, at both ends.
TEST(SpringNetworkOpenCL, StaticParticlesAreSeenButDoNotLook)
{
    if (!hasOpenCLDevice())
        GTEST_SKIP() << "no OpenCL device available on this machine";

    SpringNetworkOpenCL gpu;
    configuration::Configuration config;
    buildFourKinds(gpu, config, /*steric=*/true, /*coulomb=*/true, /*nbsteps=*/1);
    gpu.run();

    const SpringNetworkOpenCL::NeighbourList & st = gpu.stericList();
    const SpringNetworkOpenCL::NeighbourList & el = gpu.electrostaticList();
    ASSERT_TRUE(st.valid) << "no steric list was built";
    ASSERT_TRUE(el.valid) << "no electrostatic list was built";

    const auto list = [&](const SpringNetworkOpenCL::NeighbourList & l, unsigned i) {
        std::vector<unsigned> v = gpu.neighboursFromList(l, i);
        std::sort(v.begin(), v.end());
        return v;
    };

    // STERIC. Everything is a candidate, so a dynamic particle sees all three
    // others -- including both static ones, which is how they push it.
    EXPECT_EQ(list(st, 0), (std::vector<unsigned>{1, 2, 3})) << "the dynamic charged particle cannot see everyone";
    EXPECT_EQ(list(st, 2), (std::vector<unsigned>{0, 1, 3})) << "the dynamic uncharged particle cannot see everyone";
    // And neither static one looks back.
    EXPECT_TRUE(list(st, 1).empty()) << "a static particle was given a steric list it will never read";
    EXPECT_TRUE(list(st, 3).empty()) << "a static particle was given a steric list it will never read";

    // COULOMB. Same asymmetry, plus the charge filter at BOTH ends: 2 and 3
    // carry no charge, so they neither look nor are looked at.
    EXPECT_EQ(list(el, 0), (std::vector<unsigned>{1})) << "Coulomb should see only the other charged particle";
    EXPECT_TRUE(list(el, 1).empty()) << "a static particle was given a Coulomb list";
    EXPECT_TRUE(list(el, 2).empty()) << "an uncharged particle was given a Coulomb list";
    EXPECT_TRUE(list(el, 3).empty()) << "an uncharged static particle was given a Coulomb list";
}

// And the forces that come out of that have to be the CPU's, which reaches the
// same place by another route: it never asks a static particle for neighbours,
// because computeParticleForces only walks the dynamic ones.
//
// Run term by term, so that a mistake in one cannot be hidden by the other.
TEST(SpringNetworkOpenCL, TheAsymmetryGivesTheCPUsForces)
{
    if (!hasOpenCLDevice())
        GTEST_SKIP() << "no OpenCL device available on this machine";

    struct Case { const char * name; bool steric; bool coulomb; };
    for (const Case & c : {Case{"steric alone", true, false},
                           Case{"coulomb alone", false, true},
                           Case{"both", true, true}})
    {
        spn::SpringNetwork cpu;
        SpringNetworkOpenCL gpu;
        configuration::Configuration c1, c2;
        buildFourKinds(cpu, c1, c.steric, c.coulomb, /*nbsteps=*/200);
        buildFourKinds(gpu, c2, c.steric, c.coulomb, /*nbsteps=*/200);
        cpu.run();
        gpu.run();

        for (unsigned i = 0; i < 4; ++i)
        {
            const Vector3f a = cpu.getParticle(i).getPosition();
            const Vector3f b = gpu.getParticle(i).getPosition();
            EXPECT_LT((a - b).norm(), 1.0e-4f)
                << c.name << ": particle " << i << " ended " << (a - b).norm() << " A apart";
        }

        // The static ones must not have moved at all, on either backend.
        for (unsigned i : {1u, 3u})
        {
            EXPECT_FLOAT_EQ(cpu.getParticle(i).getPosition().getX(), i == 1 ? 3.0f : 9.0f)
                << c.name << ": the CPU moved static particle " << i;
            EXPECT_FLOAT_EQ(gpu.getParticle(i).getPosition().getX(), i == 1 ? 3.0f : 9.0f)
                << c.name << ": the device moved static particle " << i;
        }

        // And the dynamic ones must have moved, or none of the above means
        // anything: a run where nothing happens agrees perfectly.
        // The dynamic ones have to have moved FAR ENOUGH that a dropped pair
        // could not hide under the tolerance above.
        const float moved = std::max((cpu.getParticle(0).getPosition() - Vector3f(0, 0, 0)).norm(),
                                     (cpu.getParticle(2).getPosition() - Vector3f(6, 0, 0)).norm());
        EXPECT_GT(moved, 0.1f) << c.name << ": moved only " << moved << " A, which proves nothing";
    }
}

namespace
{
float closestPair(const spn::SpringNetwork & network)
{
    float closest = 1.0e9f;
    for (unsigned i = 0; i < network.getNumberOfParticles(); ++i)
        for (unsigned j = i + 1; j < network.getNumberOfParticles(); ++j)
            closest = std::min(closest,
                (network.getParticle(i).getPosition() - network.getParticle(j).getPosition()).norm());
    return closest;
}
} // namespace

TEST(SpringNetworkOpenCL, CoulombMatchesTheCPU)
{
    if (!hasOpenCLDevice())
        GTEST_SKIP() << "no OpenCL device available on this machine";

    const unsigned N = 300;

    spn::SpringNetwork cpu;
    configuration::Configuration cpuconfig;
    buildChargedCloud(cpu, cpuconfig, N);
    cpu.run();

    SpringNetworkOpenCL gpu;
    configuration::Configuration gpuconfig;
    buildChargedCloud(gpu, gpuconfig, N);
    gpu.run();

    // Two backends that both did nothing would agree perfectly and mean
    // nothing, so check the cloud actually blew apart.
    spn::SpringNetwork start;
    configuration::Configuration startconfig;
    buildChargedCloud(start, startconfig, N);
    float moved = 0.0f;
    for (unsigned i = 0; i < N; ++i)
        moved = std::max(moved, (cpu.getParticle(i).getPosition() - start.getParticle(i).getPosition()).norm());
    ASSERT_GT(moved, 1.0f) << "the cloud barely moved, so this comparison proves nothing";

    // The sprung pair is the exclusion's witness: at 1.4 A, two 0.4 e charges
    // repel far harder than a 500 kJ.mol-1.A-2 spring holds, so this pair
    // stays put only if Coulomb never saw it.
    for (const spn::SpringNetwork * net : {static_cast<const spn::SpringNetwork *>(&cpu),
                                           static_cast<const spn::SpringNetwork *>(&gpu)})
    {
        const float held = (net->getParticle(0).getPosition() - net->getParticle(1).getPosition()).norm();
        EXPECT_NEAR(held, 1.4f, 0.2f) << "the sprung pair was blown apart: Coulomb is not excluding it";
    }

    // And no OTHER pair may have collapsed, or the comparison below is
    // measuring a singularity rather than a force law.
    EXPECT_GT(closestPair(cpu), 1.0f) << "a pair collapsed on the CPU; this test is no longer about the law";
    EXPECT_GT(closestPair(gpu), 1.0f) << "a pair collapsed on the GPU; this test is no longer about the law";

    float worst = 0.0f;
    for (unsigned i = 0; i < N; ++i)
        worst = std::max(worst, (cpu.getParticle(i).getPosition() - gpu.getParticle(i).getPosition()).norm());

    // Loose enough for float32 against float64 and a different summation order
    // over 200 steps, tight enough that a missing exclusion or a sign error
    // cannot hide.
    EXPECT_LT(worst, 0.05f) << "the GPU's Coulomb ended up " << worst << " A from the CPU's";
}


// The same cloud under a DISTANCE-DEPENDENT dielectric, epsilon(r) = e0 * r.
//
// This is the regression that the per-term energy comparison of 2026-12-24
// found: coulomb.distancedependent appeared nowhere in src/opencl/, so the
// device read the key, set its dielectric from the same .msp, and applied it as
// a constant. On 080/run_screened -- the one shipped file that sets it, and the
// one that most wants the device -- that was 143 700 kJ/mol of electrostatic
// energy out of 376 672 at the first step, 38%, with nothing said: the key was
// not in _warnAboutTermsTheDeviceIgnores either. And it is the worst case
// possible, because a dielectric meant as a SLOPE (4.0) only makes sense
// multiplied by r.
//
// Agreeing with the CPU is half the claim. The other half is the third run
// below, under a constant dielectric: a device that ignores the key answers
// THAT, and would still match a CPU asked for a constant. Without it this test
// would have passed against the broken kernel.
TEST(SpringNetworkOpenCL, ADistanceDependentDielectricReachesTheDevice)
{
    if (!hasOpenCLDevice())
        GTEST_SKIP() << "no OpenCL device available on this machine";

    const unsigned N = 300;

    spn::SpringNetwork cpu;
    configuration::Configuration cpuconfig;
    buildChargedCloud(cpu, cpuconfig, N, 0.0, 0.4f, /*distancedependent=*/true);
    cpu.run();

    SpringNetworkOpenCL gpu;
    configuration::Configuration gpuconfig;
    buildChargedCloud(gpu, gpuconfig, N, 0.0, 0.4f, /*distancedependent=*/true);
    gpu.run();

    SpringNetworkOpenCL constant;
    configuration::Configuration constantconfig;
    buildChargedCloud(constant, constantconfig, N, 0.0, 0.4f, /*distancedependent=*/false);
    constant.run();

    // No pair may have collapsed, or what follows measures a singularity rather
    // than a force law.
    EXPECT_GT(closestPair(cpu), 1.0f) << "a pair collapsed on the CPU; this test is no longer about the law";
    EXPECT_GT(closestPair(gpu), 1.0f) << "a pair collapsed on the GPU; this test is no longer about the law";

    float worst = 0.0f;
    float apart = 0.0f;
    for (unsigned i = 0; i < N; ++i)
    {
        worst = std::max(worst, (cpu.getParticle(i).getPosition() - gpu.getParticle(i).getPosition()).norm());
        apart = std::max(apart, (constant.getParticle(i).getPosition() - gpu.getParticle(i).getPosition()).norm());
    }

    EXPECT_GT(apart, 1.0f) << "the device's two dielectrics gave the same cloud to within " << apart
                           << " A: it is ignoring coulomb.distancedependent";
    EXPECT_LT(worst, 0.05f) << "the GPU's screened Coulomb ended up " << worst << " A from the CPU's";
}


// A skin must not change the answer, on either backend.
//
// That is the whole claim of a stored neighbour list: it is an optimisation and
// not an approximation, because what it holds beyond the cutoff is exactly what
// lets it stay right until the next rebuild. A list that were rebuilt too late
// would drop pairs, and on a cloud of like charges a dropped pair is a particle
// that quietly stops being pushed.
//
// Held against the SAME configuration without a skin, which is the reference
// this whole port has to reproduce -- separately for the CPU, whose list lives
// in nsearch.hpp, and for the device, whose list is two kernels and a packing
// pass, so that neither can be right by accident while the other is wrong.
// A list too small for what it has to hold, and the forces still right.
//
// The host no longer learns how big the items array must be before the list is
// filled -- that read cost a stop per list per rebuild. It sizes the array from
// the PREVIOUS rebuild's total instead, so a structure that suddenly packs
// tighter can need more room than it was given. The device is what notices, in
// markListUsable, and every kernel that would walk the list reads its answer
// and walks the cells instead.
//
// If that fallback did not work the failure would be silent: a truncated list
// is not an error, it is a handful of pairs quietly missing from a force. So
// the assertion is against the CPU, which walks its own cells and knows nothing
// of any of this.
TEST(SpringNetworkOpenCL, AnOverflowingListFallsBackToTheCells)
{
    if (!hasOpenCLDevice())
        GTEST_SKIP() << "no OpenCL device available on this machine";

    const unsigned N = 300;
    const float CREEP = 0.04f;

    spn::SpringNetwork cpu;
    SpringNetworkOpenCL gpu;
    configuration::Configuration c1, c2;
    buildChargedCloud(cpu, c1, N, /*skin=*/4.0, CREEP);
    buildChargedCloud(gpu, c2, N, /*skin=*/4.0, CREEP);

    // Starved before the run, so every rebuild of it overflows.
    gpu.starveListsForTesting();
    cpu.run();
    gpu.run();

    ASSERT_GT(gpu.neighbourListRebuilds(), 0u) << "no list was ever built";
    ASSERT_GT(gpu.listOverflows(), 0u)
        << "precondition: no rebuild ever overflowed, so nothing was tested";

    float worst = 0.0f;
    for (unsigned i = 0; i < N; ++i)
        worst = std::max(worst,
            (cpu.getParticle(i).getPosition() - gpu.getParticle(i).getPosition()).norm());
    EXPECT_LT(worst, 1.0e-2f)
        << "the device kept computing from a list it could not fit: worst particle "
        << worst << " A from where the CPU put it";
}


// The three pairwise energies, which the device did not report at all.
//
// Its kernels wrote no energy: only the spring, torsion and hydrogen bond
// kernels did, so a --opencl run logged no steric, no Coulomb and no
// hydrophobic line. Nothing said so -- the lines were simply absent, which is
// the worst way for a number to be missing, because a reader sees a shorter
// list and not a zero.
//
// One step on each backend from the same input, so the two compare energies at
// the same positions rather than after trajectories that have had time to part.
TEST(SpringNetworkOpenCL, ThePairwiseEnergiesMatchTheCPU)
{
    if (!hasOpenCLDevice())
        GTEST_SKIP() << "no OpenCL device available on this machine";

    const unsigned N = 900;
    spn::SpringNetwork cpu;
    SpringNetworkOpenCL gpu;
    configuration::Configuration c1, c2;
    buildParticleCloud(cpu, c1, N, /*extent=*/40.0f);
    buildParticleCloud(gpu, c2, N, /*extent=*/40.0f);
    cpu.run();
    gpu.run();

    struct Term { const char * name; float cpuvalue; float gpuvalue; };
    const Term terms[] = {
        {"steric", cpu.getStericEnergy(), gpu.getStericEnergy()},
        {"electrostatic", cpu.getElectrostaticEnergy(), gpu.getElectrostaticEnergy()},
        {"hydrophobic", cpu.getHydrophobicEnergy(), gpu.getHydrophobicEnergy()}};

    for (const Term & t : terms)
    {
        // Not just equal: NON-ZERO. A device that reports nothing at all agrees
        // with a CPU that reports nothing at all, and that is the state this
        // test exists to rule out.
        EXPECT_NE(t.cpuvalue, 0.0f) << t.name << " is zero on the CPU, so this proves nothing";
        EXPECT_NE(t.gpuvalue, 0.0f) << t.name << " energy is still missing from the device";
        const float scale = std::max(std::abs(t.cpuvalue), 1.0f);
        EXPECT_NEAR(t.gpuvalue, t.cpuvalue, 0.02f * scale)
            << t.name << ": CPU " << t.cpuvalue << ", device " << t.gpuvalue;
    }
}


TEST(SpringNetworkOpenCL, ASkinChangesNothingOnEitherBackend)
{
    if (!hasOpenCLDevice())
        GTEST_SKIP() << "no OpenCL device available on this machine";

    const unsigned N = 300;
    const double SKIN = 4.0;

    spn::SpringNetwork cpubare, cpuskinned;
    SpringNetworkOpenCL gpubare, gpuskinned;
    configuration::Configuration c1, c2, c3, c4;
    // A tenth of the usual charge, so the cloud creeps rather than explodes and
    // the list survives tens of steps: a list rebuilt every step would be right
    // whatever radius it was built at, and would prove nothing.
    const float CREEP = 0.04f;
    buildChargedCloud(cpubare, c1, N, 0.0, CREEP);
    buildChargedCloud(cpuskinned, c2, N, SKIN, CREEP);
    buildChargedCloud(gpubare, c3, N, 0.0, CREEP);
    buildChargedCloud(gpuskinned, c4, N, SKIN, CREEP);
    cpubare.run();
    cpuskinned.run();
    gpubare.run();
    gpuskinned.run();

    // The cloud has to have actually moved, or agreeing proves nothing.
    spn::SpringNetwork start;
    configuration::Configuration c0;
    buildChargedCloud(start, c0, N, 0.0, CREEP);
    float moved = 0.0f;
    for (unsigned i = 0; i < N; ++i)
        moved = std::max(moved, (cpubare.getParticle(i).getPosition() - start.getParticle(i).getPosition()).norm());
    // 0.02 A, calibrated on the 0.0243 A the cloud actually creeps in 200 steps at a
    // tenth of the charge. It was 1.0 A, and that was met not by the cloud but by the
    // sprung pair being reeled in over 25 A: the fixture used to leave particles 0
    // and 1 wherever the cloud put them. buildChargedCloud now starts them at their
    // rest length, so what this guard sees is the Coulomb creep the test is about.
    ASSERT_GT(moved, 0.02f) << "the cloud barely moved, so this comparison proves nothing";

    // And the list has to have been REUSED, or the comparison is vacuous: a
    // list rebuilt at every step holds this step's neighbours whatever radius
    // it was built at, so it could be built at the bare cutoff and still agree.
    ASSERT_GT(gpuskinned.neighbourListRebuilds(), 0u) << "no list was ever built";
    ASSERT_LT(gpuskinned.neighbourListRebuilds(), 100u)
        << "the device rebuilt its list " << gpuskinned.neighbourListRebuilds()
        << " times in 200 steps, so nothing was ever reused";

    float worstcpu = 0.0f, worstgpu = 0.0f;
    for (unsigned i = 0; i < N; ++i)
    {
        worstcpu = std::max(worstcpu,
            (cpubare.getParticle(i).getPosition() - cpuskinned.getParticle(i).getPosition()).norm());
        worstgpu = std::max(worstgpu,
            (gpubare.getParticle(i).getPosition() - gpuskinned.getParticle(i).getPosition()).norm());
    }

    // The pairs are the same set either way, so only the summation order can
    // differ. Measured: the CPU agrees EXACTLY (0 A) and the device to 1.2e-07 A over
    // 200 steps. 1e-5 A is eighty times that and a thousandth of the 0.024 A the
    // cloud moved, so a dropped pair cannot hide in it. The bound was 0.05 A, twice
    // the cloud's whole motion and therefore vacuous -- it had been set for a
    // fixture whose motion came from a spring transient.

    EXPECT_LT(worstcpu, 1.0e-5f) << "the CPU's list moved a particle " << worstcpu << " A from the cell walk";
    EXPECT_LT(worstgpu, 1.0e-5f) << "the device's list moved a particle " << worstgpu << " A from the cell walk";

    // And the structure itself, against the O(N^2) answer. Comparing positions
    // is far too blunt on its own: a pair dropped near the cutoff carries
    // almost no force, so a list built at the wrong radius passes the check
    // above and fails here.
    const SpringNetworkOpenCL::NeighbourList & list = gpuskinned.electrostaticList();
    ASSERT_TRUE(list.valid) << "the device built no list";
    EXPECT_NEAR(list.radius, 12.0f + static_cast<float>(SKIN), 1.0e-4f)
        << "the list was not built at cutoff + skin";

    // The list dates from its last rebuild, not from the positions it is being
    // read at, so it is not the neighbour set of this instant -- it is a
    // SUPERSET of it, and that is precisely the property that makes it correct:
    // every pair within the cutoff now has to be in it, whatever has moved
    // since, or the force on that pair was silently dropped.
    size_t held = 0, inside = 0;
    for (unsigned i = 0; i < N; ++i)
    {
        std::vector<unsigned> found = gpuskinned.neighboursFromList(list, i);
        std::vector<unsigned> within = neighborsByBruteForce(gpuskinned, i, 12.0f);
        std::sort(found.begin(), found.end());
        std::sort(within.begin(), within.end());
        ASSERT_TRUE(std::includes(found.begin(), found.end(), within.begin(), within.end()))
            << "particle " << i << " has neighbours inside the cutoff that its list never held";
        held += found.size();
        inside += within.size();
    }
    EXPECT_GT(inside, 1000u) << "the lists are too empty for the comparison to mean anything";
    EXPECT_GT(held, inside) << "the list holds nothing beyond the cutoff, so it has no margin to live on";
}

// Steric, on the device, against the CPU -- once per law.
//
// The four laws are the reason this term is not Coulomb with another formula:
// a .msp picks one by name, the host resolves it to an integer, and one kernel
// serves all four. Testing only the default would leave three untested, and one
// of those is what the rigid-body examples actually use.
//
// The particles sit on a LATTICE, with a small jitter so the arrangement is not
// symmetric, and its spacing is 0.75 times the PAIR MINIMUM OF THE LAW UNDER
// TEST -- that is, every law starts equally compressed, so every law pushes.
// One fixed spacing cannot serve all four: their minima for two 2 A radii are
//
//   law                        radii combine by   pair minimum   spacing
//   linear                     sum                   4.00 A       3.00 A
//   lennard-jones-12-6Amber    sum                   4.00 A       3.00 A
//   lennard-jones-8-6Lewitt    geometric mean        2.00 A       1.50 A
//   lennard-jones-8-6Zacharias product, min at
//                              (8/6)^(1/2) r          4.62 A       3.46 A
//
// and that spread is the point of steric.radiusrule: the rule belongs to the
// force-field file, not to the law, so the same two radii mean different
// distances under different laws. The spacing was a flat 2.6 A while every
// Lennard-Jones law took the geometric mean and all three minima were 2 A.
//
// What each law then does over the 400 steps, and how far apart the two backends
// end up:
//
//   law                          lattice moves   CPU vs GPU
//   linear                            0.546 A     5.7e-06 A
//   lennard-jones-12-6Amber           3.776 A     5.1e-06 A
//   lennard-jones-8-6Lewitt           1.418 A     2.3e-06 A
//   lennard-jones-8-6Zacharias        0.628 A     2.1e-06 A
//
// Every law moves at least half an Angstrom and the two backends agree to six
// microangstroms, a hundred and fifty times inside the bound below.
//
// Neutral particles, so nothing but the steric law moves the cloud.
namespace
{
void buildLattice(spn::SpringNetwork & network, configuration::Configuration & config,
                  const std::string & mode)
{
    const int SIDE = 6;             // 216 particles

    // 0.90 of this law's own minimum for two 2 A radii; see the header above.
    //
    // 0.90, not 0.75. At 0.75 the 12-6 carries (1/0.75)^12 = 31.6 epsilon per pair
    // and the lattice leaves the box: `moved` reaches 6.96e+08 A, and it reaches
    // EXACTLY that at every timestep from 0.2 fs down to 0.02, so it is not an
    // integration limit but an immediate divergence that saturates. It sat just
    // inside the guard at 8.45 A, and adding unrelated code to this file was enough
    // to tip it over -- the same fragility CoulombMatchesTheCPU had. At 0.90 all four
    // laws move between 0.5 and 3.8 A and the two backends agree to 2-6e-06 A.
    float minimum = 4.0f;                                   // sum of the radii
    if (mode == "lennard-jones-8-6Lewitt")
        minimum = 2.0f;                                     // their geometric mean
    else if (mode == "lennard-jones-8-6Zacharias")
        minimum = sqrt(8.0f / 6.0f) * 4.0f;                 // product, shifted out
    const float SPACING = 0.90f * minimum;

    unsigned state = 4242u;
    const auto jitter = [&state, SPACING]() {
        state = state * 1103515245u + 12345u;
        return (static_cast<float>((state >> 16) & 0x7fffu) / static_cast<float>(0x7fff) - 0.5f)
               * 0.4f * SPACING;
    };

    for (int x = 0; x < SIDE; ++x)
        for (int y = 0; y < SIDE; ++y)
            for (int z = 0; z < SIDE; ++z)
            {
                spn::Particle p;
                p.setPosition(Vector3f(x * SPACING + jitter(), y * SPACING + jitter(),
                                       z * SPACING + jitter()));
                p.setMass(12.0f);
                p.setCharge(0.0f);
                p.setRadius(2.0f);
                p.setEpsilon(0.5f);
                network.addParticle(p);
            }

    // A sprung pair off to the side, placed AT its rest length: every one of
    // these laws would throw two particles 1.4 A apart violently apart, so the
    // pair staying there is what says the exclusion ran. Placing them at random
    // and trusting the spring to pull them together, as the first version did,
    // measures the spring rather than the exclusion.
    const float away = SIDE * SPACING + 20.0f;
    for (int i = 0; i < 2; ++i)
    {
        spn::Particle p;
        p.setPosition(Vector3f(away + i * 1.4f, away, away));
        p.setMass(12.0f);
        p.setCharge(0.0f);
        p.setRadius(2.0f);
        p.setEpsilon(0.5f);
        network.addParticle(p);
    }
    const unsigned first = SIDE * SIDE * SIDE;
    network.addSpring(first, first + 1, /*equilibrium=*/1.4f, /*stiffness=*/500.0f);

    config = configuration::defaultConfiguration();
    config.sim.nbsteps = 400;
    config.sim.timestep = 2.0;
    config.spring.enable = true;
    config.spring.scale = 1.0;
    config.viscosity.enable = true;
    config.viscosity.value = 0.2;
    config.electrostatic.enable = false;
    config.hydrophobicity.enable = false;
    config.steric.enable = true;
    config.steric.mode = mode;
    config.steric.gridscale = 1.0;
    config.steric.cutoff = 8.0;

    network.setup(config);
}
} // namespace

TEST(SpringNetworkOpenCL, StericMatchesTheCPUInEveryMode)
{
    if (!hasOpenCLDevice())
        GTEST_SKIP() << "no OpenCL device available on this machine";

    const char * modes[] = {"linear", "lennard-jones-12-6Amber", "lennard-jones-8-6Lewitt",
                            "lennard-jones-8-6Zacharias"};

    for (const char * mode : modes)
    {
        spn::SpringNetwork cpu;
        configuration::Configuration cpuconfig;
        buildLattice(cpu, cpuconfig, mode);
        cpu.run();

        SpringNetworkOpenCL gpu;
        configuration::Configuration gpuconfig;
        buildLattice(gpu, gpuconfig, mode);
        gpu.run();

        spn::SpringNetwork start;
        configuration::Configuration startconfig;
        buildLattice(start, startconfig, mode);

        const unsigned n = cpu.getNumberOfParticles();
        float moved = 0.0f, worst = 0.0f;
        for (unsigned i = 0; i < n; ++i)
        {
            moved = std::max(moved,
                (cpu.getParticle(i).getPosition() - start.getParticle(i).getPosition()).norm());
            worst = std::max(worst,
                (cpu.getParticle(i).getPosition() - gpu.getParticle(i).getPosition()).norm());
        }

        EXPECT_GT(moved, 0.05f) << mode << ": the lattice barely moved, so this comparison proves nothing";
        // And it must not have gone off: comparing two backends on an explosion
        // measures which one rounded first, not whether they agree on the law.
        EXPECT_LT(moved, 20.0f) << mode << ": the lattice blew up (" << moved
                                << " A); this is no longer a comparison of force laws";
        // 1e-4 A is 17 times the worst difference measured across the four
        // laws, which is 5.7e-06 A -- the two backends run the same text here,
        // so what is left is the order of a summation. Tight enough that a
        // wrong combination rule or a missing exclusion cannot hide in it.
        EXPECT_LT(worst, 1.0e-4f) << mode << ": the GPU ended up " << worst << " A from the CPU";

        const unsigned first = n - 2;
        const float held = (gpu.getParticle(first).getPosition()
                            - gpu.getParticle(first + 1).getPosition()).norm();
        EXPECT_NEAR(held, 1.4f, 0.2f) << mode << ": the sprung pair was blown apart; steric is not excluding it";
    }
}

// Hydrophobicity, on the device, against the CPU.
//
// The third pairwise term, and the simplest law of the three: -h1*h2*exp(-r),
// an attraction with no repulsive core at all. That is what makes its test
// setup delicate rather than its arithmetic -- two hydrophobic particles with
// nothing to hold them apart approach without limit, and comparing two
// backends on a collapse measures which one rounded first, as the Coulomb test
// found the hard way.
//
// So the cloud is held by a spring network: every particle is sprung to the
// next, at a rest length the attraction cannot pull them far below. Half the
// particles are hydrophobic and half are not, so the term has something to
// distinguish and the sum is not a single uniform contraction.
namespace
{
void buildHydrophobicChain(spn::SpringNetwork & network, configuration::Configuration & config,
                           unsigned n)
{
    unsigned state = 31337u;
    const auto next = [&state]() {
        state = state * 1103515245u + 12345u;
        return static_cast<float>((state >> 16) & 0x7fffu) / static_cast<float>(0x7fff);
    };

    // A self-avoiding-ish walk with a FIXED 3.8 A step, so the chain starts at
    // its springs' rest length. Dropping the particles at random instead, as
    // the first version did, makes the springs contract a tangle: the chain
    // then moved 10.4 A whatever the hydrophobicity was -- including at 0.3 --
    // which is the tell that the test was measuring the springs.
    const float STEP = 3.8f;
    Vector3f at(0.0f, 0.0f, 0.0f);
    for (unsigned i = 0; i < n; ++i)
    {
        spn::Particle p;
        p.setPosition(at);
        p.setMass(12.0f);
        p.setCharge(0.0f);
        // In blocks of two, not alternating. Alternating looks like the
        // better test -- neighbours differ, the sum is not uniform -- and
        // quietly makes the exclusion untestable: the law is a product, so
        // every sprung pair would have one hydrophobic end and one not, and
        // contribute nothing whether it is excluded or not. In blocks, half
        // the sprung pairs are hydrophobic at both ends.
        p.setHydrophobicity(((i / 2) % 2 == 0) ? 1.0f : 0.0f);
        network.addParticle(p);

        // Self-avoiding: a plain walk folds back on itself, and two
        // non-adjacent particles starting 0.3 A apart is a bad initial
        // structure rather than anything the law did.
        Vector3f candidate = at;
        for (int attempt = 0; attempt < 200; ++attempt)
        {
            Vector3f dir(next() - 0.5f, next() - 0.5f, next() - 0.5f);
            dir.normalize();
            candidate = at + dir * STEP;
            float closest = 1.0e9f;
            for (unsigned j = 0; j < network.getNumberOfParticles(); ++j)
                closest = std::min(closest, (candidate - network.getParticle(j).getPosition()).norm());
            if (closest > 3.0f)
                break;
        }
        at = candidate;
    }
    for (unsigned i = 0; i + 1 < n; ++i)
        network.addSpring(i, i + 1, /*equilibrium=*/STEP, /*stiffness=*/200.0f);

    config = configuration::defaultConfiguration();
    config.sim.nbsteps = 200;
    config.sim.timestep = 2.0;
    config.spring.enable = true;
    config.spring.scale = 1.0;
    config.viscosity.enable = true;
    config.viscosity.value = 1.0;
    config.steric.enable = false;
    config.electrostatic.enable = false;
    config.hydrophobicity.enable = true;
    // 1000 was the value while the law decayed over 1 A instead of 10, which
    // made it exp(3.8 - 0.38) = 30 times weaker at this chain's step. Left
    // there, the corrected law piles the chain onto itself (closest pair
    // 0.0045 A) and stops being a comparison of force laws.
    config.hydrophobicity.scale = 30.0;
    config.hydrophobicity.cutoff = 12.0;
    // decaylength is left at its default (10 A) on purpose, so that a change
    // to that default shows up here.

    network.setup(config);
}
} // namespace

TEST(SpringNetworkOpenCL, HydrophobicityMatchesTheCPU)
{
    if (!hasOpenCLDevice())
        GTEST_SKIP() << "no OpenCL device available on this machine";

    const unsigned N = 200;

    spn::SpringNetwork cpu;
    configuration::Configuration cpuconfig;
    buildHydrophobicChain(cpu, cpuconfig, N);
    cpu.run();

    SpringNetworkOpenCL gpu;
    configuration::Configuration gpuconfig;
    buildHydrophobicChain(gpu, gpuconfig, N);
    gpu.run();

    spn::SpringNetwork start;
    configuration::Configuration startconfig;
    buildHydrophobicChain(start, startconfig, N);

    float moved = 0.0f, worst = 0.0f;
    for (unsigned i = 0; i < N; ++i)
    {
        moved = std::max(moved,
            (cpu.getParticle(i).getPosition() - start.getParticle(i).getPosition()).norm());
        worst = std::max(worst,
            (cpu.getParticle(i).getPosition() - gpu.getParticle(i).getPosition()).norm());
    }

    // The chain contracts by about 0.58 A under the attraction, and the closest
    // any two particles come is 2.78 A, having started no closer than 3.0.
    EXPECT_GT(moved, 0.1f) << "the chain barely moved, so this comparison proves nothing";
    EXPECT_LT(moved, 20.0f) << "the chain ran away (" << moved
                            << " A); this is no longer a comparison of force laws";

    // This law is an ATTRACTION with no repulsive core at all, so it will pile
    // particles up given enough strength -- at scale 300 the closest pair
    // reaches 0.034 A. Unlike Coulomb's 1/r^2 the force stays bounded
    // (exp(-r/L) -> 1), so the collapse is slow rather than singular, which
    // makes it easy to miss: hence the guard, at a distance two atoms could
    // actually be. The usable window for this fixture is scale 10 to 100:
    // below it the chain barely moves, above it it piles up.
    EXPECT_GT(closestPair(cpu), 1.5f) << "the chain piled up; this is no longer a physical configuration";

    // Measured agreement is 5.4e-06 A. The bar is over two orders above it, and
    // still far below anything a wrong law or a missing exclusion would cause.
    EXPECT_LT(worst, 1.0e-3f) << "the GPU's hydrophobicity ended up " << worst << " A from the CPU's";
}

// An interactor is the only way a force from outside the model reaches a
// particle: MDDriver's pull arrives through Interactor::syncSystemStateData(),
// which calls SpringNetwork::setForce(), which adds to the particle's force for
// the step about to be computed. This is the same entry point, with the same
// call, so whatever it exercises is what an interactive pull exercises.
namespace
{

class ConstantPull : public Interactor
{
  public:
    explicit ConstantPull(float fx) : _fx(fx) {}
    bool continueInteractionThread() override { return false; }
    void stopInteractionThread() override {}
    void startInteractionThread() override {}   // no thread: this pulls in-line
    void syncParticleStateData(unsigned) override {}
    void setupInteraction() override {}
    void processInteractions() override {}

    void syncSystemStateData() override
    {
        float force[3] = {_fx, 0.0f, 0.0f};
        _springnetwork->setForce(0, force);
    }

  private:
    float _fx;
};

void buildFreeParticlePair(spn::SpringNetwork & network, configuration::Configuration & config)
{
    // Nothing but the integrator: no spring, no pairwise term, no viscosity.
    // Whatever the particle does is then entirely the external force's doing,
    // which is what this test is about.
    spn::Particle first;
    first.setPosition(Vector3f(0.0f, 0.0f, 0.0f));
    first.setMass(1.0f);
    first.setDynamic(true);
    network.addParticle(first);

    spn::Particle second;
    second.setPosition(Vector3f(50.0f, 0.0f, 0.0f));
    second.setMass(1.0f);
    second.setDynamic(true);
    network.addParticle(second);

    config = configuration::defaultConfiguration();
    config.sim.nbsteps = 100;
    config.sim.timestep = 1.0;
    config.spring.enable = false;
    config.steric.enable = false;
    config.electrostatic.enable = false;
    config.viscosity.enable = false;

    network.setup(config);
}

} // namespace

// A pull applied through an interactor has to move the particle on the device
// exactly as it does on the CPU.
//
// It did not. SpringNetworkOpenCL::setForce() wrote _particleforces, a host
// array that the end of every step overwrites with what the device just
// returned, and that nothing ever uploads. The buffer that WOULD have carried
// it, _inExternalForceBuffer, was fed from an array nobody wrote, so the device
// added zeros to its forces at every step and an interactive pull did nothing
// unless it went through the probe kernel.
// The hydrogen bond term, on the device, against the CPU -- in both of its
// directional forms. This term had no cross-backend test at all before the lobes
// existed, and it is the most delicate one to share.
//
// It is DYNAMIC: the device assigns donor to acceptor by reciprocal best hit every
// step, so the two engines must agree about which pairs exist and not only about a
// force. Its angular weight is a product of two directions, each built from up to
// three atoms, so four bodies carry force per bond. And the lobe form adds a
// Gram-Schmidt projection whose sign came out inverted on the first attempt at the
// algebra -- finite differences caught that on the CPU, and nothing would have
// caught the same slip in the kernel.
namespace
{
// A ladder of donor/acceptor pairs: two rows facing each other across 3.4 A, each
// site with a heavy neighbour and a plane atom behind it so it has a real
// direction, sprung to them so the rows keep their shape.
void buildHydrogenBondLadder(spn::SpringNetwork & network, configuration::Configuration & config,
                             unsigned rungs, int lobemode, float lobeangle, unsigned steps)
{
    // 9 A between rungs, not 5: at 5 the NEXT rung's acceptor sits 6.05 A away,
    // inside the 7 A cutoff, so every donor would have two near-equivalent
    // candidates and the reciprocal best hit could settle them differently on the
    // two backends over a float's last bits. At 9 the diagonal is 9.6 A and each
    // donor has exactly one partner, which is what makes this a comparison of the
    // FORCE. Whether two assignments break a tie the same way is a separate
    // question, and not one this fixture answers.
    const float RISE = 9.0f;
    const float GAP = 3.4f;    // across the ladder, a hydrogen bond's own distance

    const auto place = [&](unsigned r) {
        const float z = r * RISE;
        // Deterministic jitter: an exactly periodic ladder makes every rung the
        // same comparison and hides anything that depends on the geometry.
        const float j = 0.12f * static_cast<float>((r * 2654435761u) % 7) - 0.36f;
        return std::array<Vector3f, 6>{{
            Vector3f(-1.4f, j, z),                     // 0 heavy neighbour, row A
            Vector3f(-1.9f, 1.3f + j, z + 0.1f),       // 1 plane atom, row A
            Vector3f(0.0f, j, z),                      // 2 the donor
            Vector3f(GAP + 1.4f, 0.3f - j, z),         // 3 heavy neighbour, row B
            Vector3f(GAP + 1.9f, -1.3f - j, z - 0.1f), // 4 plane atom, row B
            Vector3f(GAP, 0.3f - j, z),                // 5 the acceptor
        }};
    };
    // Every particle first, then every spring: the network refuses a spring
    // before the particles it joins.
    for (unsigned r = 0; r < rungs; ++r)
    {
        const std::array<Vector3f, 6> where = place(r);
        for (unsigned k = 0; k < 6; ++k)
        {
            spn::Particle p;
            p.setPosition(where[k]);
            // 1 Da, not 14, and the timestep below is 2 fs rather than 0.2: ONE step
            // then displaces a particle by dt^2/m times as much, 400-fold, which is
            // what lifts the comparison above a float's noise. At 14 Da and 0.2 fs
            // one step moved 3.7e-06 A and no force error could be seen at all --
            // three deliberate sign errors in the kernel's lobe gradient went
            // undetected. It is a single step, so the fixture does not have to be
            // integrable at that timestep; it only has to answer the force.
            p.setMass(1.0f);
            p.setCharge(0.0f);
            p.setRadius(1.8f);
            p.setEpsilon(0.5f);
            // Distinct residues throughout: the pairing rule skips a candidate
            // inside the site's own residue.
            p.setResId(static_cast<int>(6 * r + k));
            network.addParticle(p);
        }
    }
    for (unsigned r = 0; r < rungs; ++r)
    {
        const std::array<Vector3f, 6> where = place(r);
        const unsigned b = 6 * r;
        const bool lobes = lobemode != spn::Particle::HBOND_LOBES_NONE;
        network.getParticle(b + 2).setDonorCapacity(lobes ? 2 : 1);
        network.getParticle(b + 2).setAntecedentIndex(static_cast<int>(b + 0));
        network.getParticle(b + 2).setAntecedentIndex2(static_cast<int>(b + 1));
        network.getParticle(b + 2).setLobes(lobemode, lobeangle);
        network.getParticle(b + 5).setAcceptorCapacity(lobes ? 2 : 1);
        network.getParticle(b + 5).setAntecedentIndex(static_cast<int>(b + 3));
        network.getParticle(b + 5).setAntecedentIndex2(static_cast<int>(b + 4));
        network.getParticle(b + 5).setLobes(lobemode, lobeangle);
            // k = 100 with mass 14: a period of 2.35 fs, so dt = 0.2 fs is twelve
        // steps per oscillation. At 2000 the period is 0.53 fs and dt = 0.5 sat
        // right on it -- the springs then rang at the edge of stability and the two
        // backends diverged eight times faster than the ladder moved, which made
        // any comparison past the first step meaningless.
    network.addSpring(b + 2, b + 0, (where[2] - where[0]).norm(), 100.0f);
        network.addSpring(b + 2, b + 1, (where[2] - where[1]).norm(), 100.0f);
        network.addSpring(b + 5, b + 3, (where[5] - where[3]).norm(), 100.0f);
        network.addSpring(b + 5, b + 4, (where[5] - where[4]).norm(), 100.0f);
    }

    config = configuration::defaultConfiguration();
    config.sim.nbsteps = steps;
    config.sim.timestep = 2.0;
    config.spring.enable = true;
    config.spring.scale = 1.0;
    config.viscosity.enable = true;
    config.viscosity.value = 0.3;
    config.hbond.enable = true;
    config.hbond.cutoff = 7.0;
    config.hbond.scale = 1.0;
    network.setup(config);
}
} // namespace

TEST(SpringNetworkOpenCL, HydrogenBondsMatchTheCPUInEveryDirectionalForm)
{
    if (!hasOpenCLDevice())
        GTEST_SKIP() << "no OpenCL device available on this machine";

    const unsigned RUNGS = 24;   // 144 particles, 24 bonds

    // 200 steps rather than one, which is what makes this a test of the FORCE and
    // of the per-step re-ASSIGNMENT rather than of the energy alone.
    //
    // A single step only ever tested the DIRECTION: the energy is then computed
    // from the starting positions, so it is M(d) times both angular weights, and
    // the two backends agreeing on it says the lobe geometry reached the device --
    // nothing about how the gradient is shared out among the six atoms a bond
    // touches. Two hundred steps let that share accumulate into the positions.
    //
    // This fixture used to be pinned at one step because a longer run put the two
    // backends 0.43 A apart with the bisector and 0.11 A with the lobes, four to
    // eight times the ladder's own motion, and the assignment was the suspect. It
    // was not the assignment: hbondForce and hbondScore declared their antecedent
    // parameter `int2` while the host uploads `int4`, so the indices deciding WHICH
    // atoms the two angular gradients land on were read at half the stride and
    // named the wrong particles -- while biospring_hb_site, taking the same pointer
    // as `int4`, read the geometry correctly. That is exactly why the energies
    // always matched to six digits: the energy never touches those indices. The
    // site now carries them (BiospringHBSite::ant1/ant2) so they cannot be read
    // twice at two strides again.
    const unsigned STEPS = 200;

    // Three directional forms, so the device is compared on every code path the
    // .hbond table can ask for. The out-of-plane angle is 30 degrees rather than the
    // 75 a real Burgi-Dunitz site wants, because this ladder puts its partner nearly
    // ON the axis: at 75 the weight would be cos^2(75) = 0.067 and the comparison
    // would sit where the term does almost nothing.
    struct Form { int mode; float angle; const char * name; };
    const Form forms[3] = {{spn::Particle::HBOND_LOBES_NONE, 62.0f, "bisector"},
                           {spn::Particle::HBOND_LOBES_IN_PLANE, 62.0f, "lobes in plane"},
                           {spn::Particle::HBOND_LOBES_OUT_OF_PLANE, 30.0f, "lobes out of plane"}};
    float energy[3] = {0.0f, 0.0f, 0.0f};
    for (int pass = 0; pass < 3; ++pass)
    {
        const Form form = forms[pass];
        const char * what = form.name;

        spn::SpringNetwork cpu;
        configuration::Configuration cpuconfig;
        buildHydrogenBondLadder(cpu, cpuconfig, RUNGS, form.mode, form.angle, STEPS);
        std::vector<Vector3f> before(cpu.getNumberOfParticles());
        for (unsigned i = 0; i < cpu.getNumberOfParticles(); ++i)
            before[i] = cpu.getParticle(i).getPosition();
        cpu.run();

        SpringNetworkOpenCL gpu;
        configuration::Configuration gpuconfig;
        buildHydrogenBondLadder(gpu, gpuconfig, RUNGS, form.mode, form.angle, STEPS);
        gpu.run();

        energy[pass] = cpu.getHydrogenBondEnergy();

        EXPECT_GT(cpu.getHydrogenBondCount(), RUNGS / 2)
            << what << ": the CPU holds almost no bond, so this comparison proves nothing";
        EXPECT_LT(cpu.getHydrogenBondEnergy(), -1.0f) << what << ": no energy at all";
        // That the term is doing DIRECTIONAL work, and not a distance-only Morse, is
        // asserted at the END of this test by the three forms disagreeing with each
        // other -- which a distance Morse could not do. It used to be asserted here
        // instead, as "the total must stay above -340 kJ/mol", and that argument only
        // held for a SINGLE step: it compared against an unweighted Morse at the
        // STARTING distance of 3.4 A. Over 200 steps the ladder relaxes into its
        // wells, so every weight legitimately approaches 1 and the bisector form
        // lands at -400.7 kJ/mol -- 24 bonds times the full well depth. The bound
        // would now fail on correct code, which is the one thing a guard must not do.

        // NOT the bond COUNT across backends: getHydrogenBondCount reads the host's
        // own slot arrays, which the device never writes back, so it reports 0 on
        // the GPU even while its energy is right. A reporting gap, not a physics
        // one, and the reason this compares the energy instead.
        EXPECT_NEAR(gpu.getHydrogenBondEnergy(), cpu.getHydrogenBondEnergy(),
                    1e-4f * std::abs(cpu.getHydrogenBondEnergy()))
            << what << ": CPU " << cpu.getHydrogenBondEnergy() << " vs GPU "
            << gpu.getHydrogenBondEnergy() << " kJ/mol";

        // The positions, which at 1 Da and 2 fs answer the FORCE and not just the
        // energy. Measured against the ladder's own motion, because a parity bound
        // met by a structure that did not move is met by any code at all -- hence
        // the EXPECT_GT below, which the 0.05 A guard would fail if the term ever
        // went inert.
        //
        // 1e-3 A is 65 times the worst of the three forms (6.7e-07 bisector,
        // 1.5e-05 both lobe forms) and about 0.2% of the motion. What is left is
        // float summation order: hbondForce reaches the six atoms of a bond through
        // a compare-and-swap add, so two runs on the SAME device already differ in
        // the last bits, and 200 steps compound that.
        float moved = 0.0f, worst = 0.0f;
        for (unsigned i = 0; i < cpu.getNumberOfParticles(); ++i)
        {
            moved = std::max(moved, (cpu.getParticle(i).getPosition() - before[i]).norm());
            worst = std::max(worst,
                (cpu.getParticle(i).getPosition() - gpu.getParticle(i).getPosition()).norm());
        }
        EXPECT_GT(moved, 0.05f)
            << what << ": the ladder barely moved, so this comparison proves nothing";
        // And it must RELAX, not fly apart: a ladder that has blown up also agrees
        // with itself across backends for a while, and its rungs are 3.4 A long.
        EXPECT_LT(moved, 3.0f) << what << ": the ladder came apart (" << moved << " A)";
        EXPECT_LT(worst, 1.0e-3f) << what << ": the GPU is " << worst << " A from the CPU after "
                                 << STEPS << " steps, while the ladder moved " << moved << " A";
    }

    // And the three forms must give DIFFERENT answers, or the mode and the angle
    // never reached the device and every pass measured the same code path.
    EXPECT_GT(std::abs(energy[0] - energy[1]), 1.0f)
        << "bisector " << energy[0] << " and in-plane lobes " << energy[1]
        << " kJ/mol agree, so the lobe mode is not in play";
    EXPECT_GT(std::abs(energy[1] - energy[2]), 1.0f)
        << "in-plane " << energy[1] << " and out-of-plane " << energy[2]
        << " kJ/mol agree, so the two lobe geometries are the same code path";
}

// The ISOSTERICITY REDUCTION on the device, against the CPU.
//
// The factor multiplies a hydrogen bond by a Gaussian in the C1'-C1' distance
// and in the glycosidic angle at each end, so its gradient lands on FOUR atoms
// that are not in the bond -- the same shape as the angular factors' antecedent
// forces, and the same hazard: this project has already paid for one silent
// CPU/GPU divergence on exactly that path, where hbondForce read the antecedent
// buffer at half the stride the host uploads it at and every energy stayed
// correct while the angular gradients landed on the wrong particles.
//
// The division of labour between this test and the CPU's own:
// test-HydrogenBondIsostericity.cpp checks the factor and its gradient against
// finite differences, so the shape is established there; what is established
// HERE is that the device computes the same thing and deposits it on the same
// atoms. Parity catches a misdeposited index, a dropped frame force and a
// parameter that never reached the kernel; it cannot catch an error both
// backends make, which is what the finite differences are for.
namespace
{
// The ladder above with a glycosidic frame hung off each row: four more atoms
// per rung, C1' and the glycosidic N on each side, pendant so the factor's
// couple has something to turn. They carry no donor or acceptor capacity, so
// they cannot enter the pairing themselves.
//
// `separation` is the C1'-C1' distance the frame is built at, which is what
// selects the distance branch: under 10.46 A the Gaussian applies, over it the
// one-sided form holds the factor at 1 and the two-sided form does not.
void buildIsostericLadder(spn::SpringNetwork & network, configuration::Configuration & config,
                          unsigned rungs, unsigned steps, float separation, float lambda,
                          bool isostericity, bool twosided)
{
    const float RISE = 9.0f;
    const float GAP = 3.4f;
    const float BOND = 1.4f;   // C1'-N, a glycosidic bond
    const float AWAY = 8.0f;   // how far below the rung the frame hangs, in y
    const float c = std::cos(lambda * static_cast<float>(M_PI) / 180.0f);
    const float s = std::sin(lambda * static_cast<float>(M_PI) / 180.0f);

    const auto place = [&](unsigned r) {
        const float z = r * RISE;
        const float j = 0.12f * static_cast<float>((r * 2654435761u) % 7) - 0.36f;
        const Vector3f ca(-1.4f, j - AWAY, z);
        const Vector3f cb(-1.4f + separation, 0.3f - j - AWAY, z);
        return std::array<Vector3f, 10>{{
            Vector3f(-1.4f, j, z),                        // 0 heavy neighbour, row A
            Vector3f(-1.9f, 1.3f + j, z + 0.1f),          // 1 plane atom, row A
            Vector3f(0.0f, j, z),                         // 2 the donor
            Vector3f(GAP + 1.4f, 0.3f - j, z),            // 3 heavy neighbour, row B
            Vector3f(GAP + 1.9f, -1.3f - j, z - 0.1f),    // 4 plane atom, row B
            Vector3f(GAP, 0.3f - j, z),                   // 5 the acceptor
            ca,                                            // 6 C1' of row A
            ca + Vector3f(BOND * c, BOND * s, 0.0f),      // 7 glycosidic N of row A
            cb,                                            // 8 C1' of row B
            cb - Vector3f(BOND * c, BOND * s, 0.0f),      // 9 glycosidic N of row B
        }};
    };
    for (unsigned r = 0; r < rungs; ++r)
    {
        const std::array<Vector3f, 10> where = place(r);
        for (unsigned k = 0; k < 10; ++k)
        {
            spn::Particle p;
            p.setPosition(where[k]);
            p.setMass(1.0f);
            p.setCharge(0.0f);
            p.setRadius(1.8f);
            p.setEpsilon(0.5f);
            p.setResId(static_cast<int>(10 * r + k));
            // The bonded pair must pass the base-atom test, which is told from
            // the NAME: no prime and no P. The frame atoms are named as what
            // they are, primes included, and are never tested for it.
            const char * names[10] = {"N9", "C4", "N1", "N9", "C4", "N3", "C1'", "N9", "C1'", "N9"};
            p.setName(names[k]);
            network.addParticle(p);
        }
    }
    for (unsigned r = 0; r < rungs; ++r)
    {
        const std::array<Vector3f, 10> where = place(r);
        const unsigned b = 10 * r;
        network.getParticle(b + 2).setDonorCapacity(1);
        network.getParticle(b + 2).setAntecedentIndex(static_cast<int>(b + 0));
        network.getParticle(b + 2).setAntecedentIndex2(static_cast<int>(b + 1));
        network.getParticle(b + 5).setAcceptorCapacity(1);
        network.getParticle(b + 5).setAntecedentIndex(static_cast<int>(b + 3));
        network.getParticle(b + 5).setAntecedentIndex2(static_cast<int>(b + 4));
        // The frame, on the two bonded atoms. Distinct C1' indices, which is
        // what the factor requires of a pair.
        network.getParticle(b + 2).setGlycosidicFrame(static_cast<int>(b + 6), static_cast<int>(b + 7));
        network.getParticle(b + 5).setGlycosidicFrame(static_cast<int>(b + 8), static_cast<int>(b + 9));

        network.addSpring(b + 2, b + 0, (where[2] - where[0]).norm(), 100.0f);
        network.addSpring(b + 2, b + 1, (where[2] - where[1]).norm(), 100.0f);
        network.addSpring(b + 5, b + 3, (where[5] - where[3]).norm(), 100.0f);
        network.addSpring(b + 5, b + 4, (where[5] - where[4]).norm(), 100.0f);
        // The frame hangs off its own row and is free to turn, which is the
        // degree of freedom the factor's couple acts on.
        network.addSpring(b + 6, b + 0, (where[6] - where[0]).norm(), 100.0f);
        network.addSpring(b + 7, b + 6, (where[7] - where[6]).norm(), 100.0f);
        network.addSpring(b + 8, b + 3, (where[8] - where[3]).norm(), 100.0f);
        network.addSpring(b + 9, b + 8, (where[9] - where[8]).norm(), 100.0f);
    }

    config = configuration::defaultConfiguration();
    config.sim.nbsteps = steps;
    config.sim.timestep = 2.0;
    config.spring.enable = true;
    config.spring.scale = 1.0;
    config.viscosity.enable = true;
    config.viscosity.value = 0.3;
    config.hbond.enable = true;
    config.hbond.cutoff = 7.0;
    config.hbond.scale = 1.0;
    // The SHIPPED parameters, not ones chosen to suit the fixture: the frame
    // separation and the glycosidic angle were picked so that the factor lands
    // between 0.2 and 0.7 under this calibration, which is where it both does
    // real work and has a real gradient in all three of its Gaussians.
    config.hbond.isostericity = isostericity;
    config.hbond.isostericitytwosided = twosided;
    network.setup(config);
}
} // namespace

TEST(SpringNetworkOpenCL, TheIsostericityReductionMatchesTheCPU)
{
    if (!hasOpenCLDevice())
        GTEST_SKIP() << "no OpenCL device available on this machine";

    const unsigned RUNGS = 24;
    const unsigned STEPS = 200;

    // Four passes. The first two share a geometry and differ only in the term,
    // so their difference IS the term; the last two share a geometry beyond the
    // distance centre and differ only in the one-sided floor, so their
    // difference is that branch alone.
    struct Pass { float separation; float lambda; bool iso; bool twosided; const char * name; };
    const Pass passes[4] = {
        {9.0f,  62.0f, false, false, "term off"},
        {9.0f,  62.0f, true,  false, "on, inside the distance centre"},
        {11.5f, 68.0f, true,  false, "on, beyond it: the one-sided floor"},
        {11.5f, 68.0f, true,  true,  "on, beyond it: the two-sided Gaussian"},
    };
    float energy[4] = {0.0f, 0.0f, 0.0f, 0.0f};
    std::vector<std::vector<Vector3f>> after(4);

    for (int pass = 0; pass < 4; ++pass)
    {
        const Pass p = passes[pass];
        const char * what = p.name;

        spn::SpringNetwork cpu;
        configuration::Configuration cpuconfig;
        buildIsostericLadder(cpu, cpuconfig, RUNGS, STEPS, p.separation, p.lambda, p.iso, p.twosided);
        std::vector<Vector3f> before(cpu.getNumberOfParticles());
        for (unsigned i = 0; i < cpu.getNumberOfParticles(); ++i)
            before[i] = cpu.getParticle(i).getPosition();
        cpu.run();

        SpringNetworkOpenCL gpu;
        configuration::Configuration gpuconfig;
        buildIsostericLadder(gpu, gpuconfig, RUNGS, STEPS, p.separation, p.lambda, p.iso, p.twosided);
        gpu.run();

        energy[pass] = cpu.getHydrogenBondEnergy();
        after[pass].resize(cpu.getNumberOfParticles());
        for (unsigned i = 0; i < cpu.getNumberOfParticles(); ++i)
            after[pass][i] = cpu.getParticle(i).getPosition();

        EXPECT_GT(cpu.getHydrogenBondCount(), RUNGS / 2)
            << what << ": the CPU holds almost no bond, so this comparison proves nothing";
        EXPECT_LT(cpu.getHydrogenBondEnergy(), -1.0f) << what << ": no energy at all";

        EXPECT_NEAR(gpu.getHydrogenBondEnergy(), cpu.getHydrogenBondEnergy(),
                    1e-4f * std::abs(cpu.getHydrogenBondEnergy()))
            << what << ": CPU " << cpu.getHydrogenBondEnergy() << " vs GPU "
            << gpu.getHydrogenBondEnergy() << " kJ/mol";

        // The positions, which answer the FORCE. The frame atoms are in this
        // sweep, so a frame gradient deposited on the wrong index moves the
        // wrong particle on one backend and shows up here. Which atom the
        // couple belongs on is isolated by the one-step test below; this one
        // asks whether 200 steps of the whole term stay together.
        float moved = 0.0f, worst = 0.0f;
        for (unsigned i = 0; i < cpu.getNumberOfParticles(); ++i)
        {
            moved = std::max(moved, (cpu.getParticle(i).getPosition() - before[i]).norm());
            worst = std::max(worst,
                (cpu.getParticle(i).getPosition() - gpu.getParticle(i).getPosition()).norm());
        }
        EXPECT_GT(moved, 0.05f) << what << ": the ladder barely moved, so this proves nothing";
        EXPECT_LT(moved, 3.0f) << what << ": the ladder came apart (" << moved << " A)";
        EXPECT_LT(worst, 1.0e-3f) << what << ": the GPU is " << worst << " A from the CPU after "
                                  << STEPS << " steps, while the ladder moved " << moved << " A";
    }

    // The term must REDUCE, and by more than a rounding: same geometry, one
    // flag apart.
    //
    // The margin is small ON PURPOSE, and the reason is the term's own
    // mechanics. The factor starts at 0.22-0.42 on this geometry, so at the
    // FIRST step it cuts the well to a third -- which is what the one-step test
    // below asserts. But it is a gradient, and the frame here is pendant and
    // free to turn: over 200 steps its own couple rotates C1'-N into the
    // Gaussian's peak and the factor climbs back towards 1. Measured: -400.6
    // kJ/mol off against -366.5 on, a mean factor of 0.915 at the end of the
    // run against 0.3 at its start. A reduction that LASTS is not what a
    // multiplicative factor does to a degree of freedom it can move; what it
    // does is move it. Asserting 20% here would be asserting that the term
    // fails to relax its own frame.
    EXPECT_LT(std::abs(energy[1]), 0.95f * std::abs(energy[0]))
        << "off " << energy[0] << " and on " << energy[1]
        << " kJ/mol are within 5% of each other, so the factor is not biting at all";

    // And the one-sided floor must be the kernel's and not the host's: same
    // geometry, beyond the centre, the flag alone.
    EXPECT_GT(std::abs(energy[2] - energy[3]), 1.0f)
        << "one-sided " << energy[2] << " and two-sided " << energy[3]
        << " kJ/mol agree, so the twosided flag never reached the device";
    EXPECT_LT(std::abs(energy[3]), std::abs(energy[2]))
        << "the two-sided form must cost MORE than the floor beyond the centre: one-sided "
        << energy[2] << ", two-sided " << energy[3] << " kJ/mol";

    // The frame atoms must be in motion that the term influences, or the parity
    // bound above is being met on four atoms nothing moved. This does NOT
    // isolate the factor's own couple: the frame hangs off an antecedent, and
    // the reduction also scales the bond force the antecedent feels, so part of
    // this difference arrives through the anchor. The one-step test below is
    // what isolates the couple.
    float framediff = 0.0f;
    for (unsigned r = 0; r < RUNGS; ++r)
        for (unsigned k = 6; k < 10; ++k)
            framediff = std::max(framediff, (after[0][10 * r + k] - after[1][10 * r + k]).norm());
    EXPECT_GT(framediff, 1.0e-2f)
        << "the frame atoms moved only " << framediff << " A differently with the term than "
        << "without it, which is too little for the parity bound to mean anything";
}

// WHICH ATOMS the factor's couple lands on, isolated.
//
// One step, from a geometry whose springs are all at their rest length. The
// frame atoms then feel exactly nothing with the term off -- no spring force,
// no hydrogen bond force, they are pendant and no hydrogen bond touches them --
// so they do not move at all. Turn the term on and the only force they can
// possibly feel is the factor's own gradient. Their displacement after that one
// step IS that gradient, atom by atom, and a kernel depositing it on the wrong
// index moves a different particle than the CPU does.
//
// This is the test the antecedent stride bug would have failed: it moved the
// angular gradients onto the wrong particles while leaving every energy exact,
// and only a per-atom comparison of a force with a KNOWN support can see that.
TEST(SpringNetworkOpenCL, TheIsostericityCoupleLandsOnTheSameFourAtomsAsOnTheCPU)
{
    if (!hasOpenCLDevice())
        GTEST_SKIP() << "no OpenCL device available on this machine";

    const unsigned RUNGS = 8;
    const unsigned STEPS = 1;

    // The control: term off, so nothing at all reaches the frame.
    spn::SpringNetwork off;
    configuration::Configuration offconfig;
    buildIsostericLadder(off, offconfig, RUNGS, STEPS, 9.0f, 62.0f, false, false);
    std::vector<Vector3f> start(off.getNumberOfParticles());
    for (unsigned i = 0; i < off.getNumberOfParticles(); ++i)
        start[i] = off.getParticle(i).getPosition();
    off.run();

    float idle = 0.0f;
    for (unsigned r = 0; r < RUNGS; ++r)
        for (unsigned k = 6; k < 10; ++k)
            idle = std::max(idle, (off.getParticle(10 * r + k).getPosition() - start[10 * r + k]).norm());
    ASSERT_LT(idle, 1.0e-9f)
        << "a frame atom moved " << idle << " A in one step with the term OFF, so this fixture "
        << "does not isolate the factor's couple and the comparison below means nothing";

    spn::SpringNetwork cpu;
    configuration::Configuration cpuconfig;
    buildIsostericLadder(cpu, cpuconfig, RUNGS, STEPS, 9.0f, 62.0f, true, false);
    cpu.run();

    // The reduction's SIZE, measured here rather than after a long run: the
    // factor is 0.22-0.42 on this geometry and nothing has yet moved, so this
    // is the factor itself and not what the frame relaxed into.
    EXPECT_LT(std::abs(cpu.getHydrogenBondEnergy()), 0.5f * std::abs(off.getHydrogenBondEnergy()))
        << "one step, same geometry: off " << off.getHydrogenBondEnergy() << " and on "
        << cpu.getHydrogenBondEnergy() << " kJ/mol -- the factor should be cutting the well to "
        << "about a third here";

    SpringNetworkOpenCL gpu;
    configuration::Configuration gpuconfig;
    buildIsostericLadder(gpu, gpuconfig, RUNGS, STEPS, 9.0f, 62.0f, true, false);
    gpu.run();

    // Every one of the four frame atoms of every rung: it must have moved, and
    // the device must have moved it to the same place. A relative bound, since
    // the four displacements are not the same size -- the C1' carries three
    // contributions and the N one.
    float smallest = 1.0e30f, worst = 0.0f;
    for (unsigned r = 0; r < RUNGS; ++r)
        for (unsigned k = 6; k < 10; ++k)
        {
            const unsigned i = 10 * r + k;
            const float d = (cpu.getParticle(i).getPosition() - start[i]).norm();
            smallest = std::min(smallest, d);
            worst = std::max(worst, (cpu.getParticle(i).getPosition() - gpu.getParticle(i).getPosition()).norm());
        }
    EXPECT_GT(smallest, 1.0e-6f)
        << "a frame atom did not move at all with the term on (" << smallest << " A), so the "
        << "couple is not reaching all four";
    EXPECT_LT(worst, 1.0e-4f * smallest)
        << "the device put a frame atom " << worst << " A from where the CPU put it, against a "
        << "smallest displacement of " << smallest << " A -- the couple is landing on different atoms";
}

// THE TABULATED TORSION on the device, against the CPU.
//
// This term had no cross-backend test at all, which is how a one-step lag in it
// went unseen: the kernel runs on the bonded queue while everything that reads
// what it writes runs on the main queue, and the only thing ordering the two
// was a cross-queue wait. A term nobody compares is a term nobody can tell is
// late.
//
// Two things are asserted, and they fail for different reasons:
//   * the ENERGY after a single step, which catches a read that overtakes the
//     kernel producing what it reads;
//   * the POSITIONS after several, which catch a FORCE that arrives a step late
//     -- a far more serious fault than a misreported number, and one the energy
//     alone cannot see, because a smooth force applied one step late still
//     produces a plausible trajectory.
namespace
{
// A chain of six particles with two torsions on it, and a table that is a plain
// 1 - cos well so the geometry below sits well off the minimum and the term has
// real work to do. The table's SIGN convention does not matter here: both
// backends read the same table, and what is compared is whether they agree.
void buildTorsionChain(spn::SpringNetwork & network, configuration::Configuration & config,
                       unsigned steps)
{
    const unsigned N = 6;
    const float BOND = 1.5f;
    // Built in INTERNAL COORDINATES, not laid out by hand. A chain placed by
    // eye lands on a stationary point of the table without announcing it: the
    // first attempt here was a zig-zag whose every dihedral came out at 180
    // degrees, where A(1 - cos phi) is at its maximum and the torque A sin phi
    // is exactly zero -- so the energy was large, the force was nil, and the
    // chain did not move at all. Here each atom is placed at a bond length, a
    // valence angle and a TORSION of 90 degrees from the three before it, which
    // puts every dihedral where the table's gradient is largest.
    const float ANGLE = 109.5f * static_cast<float>(M_PI) / 180.0f;
    const float TORSION = 90.0f * static_cast<float>(M_PI) / 180.0f;
    std::vector<Vector3f> at;
    at.push_back(Vector3f(0.0f, 0.0f, 0.0f));
    at.push_back(Vector3f(BOND, 0.0f, 0.0f));
    at.push_back(at[1] + Vector3f(BOND * std::cos(static_cast<float>(M_PI) - ANGLE),
                                  BOND * std::sin(static_cast<float>(M_PI) - ANGLE), 0.0f));
    while (at.size() < N)
    {
        // Natural extension reference frame: the new atom in the frame of the
        // last three, then rotated into place.
        const Vector3f & A = at[at.size() - 3];
        const Vector3f & B = at[at.size() - 2];
        const Vector3f & C = at[at.size() - 1];
        const Vector3f bc = (C - B) / (C - B).norm();
        Vector3f n = (B - A) ^ bc;
        n = n / n.norm();
        const Vector3f m = bc ^ n;
        const Vector3f local(-BOND * std::cos(ANGLE), BOND * std::sin(ANGLE) * std::cos(TORSION),
                             BOND * std::sin(ANGLE) * std::sin(TORSION));
        at.push_back(C + bc * local.getX() + m * local.getY() + n * local.getZ());
    }
    const auto place = [&](unsigned i) { return at[i]; };
    for (unsigned i = 0; i < N; ++i)
    {
        spn::Particle p;
        p.setPosition(place(i));
        p.setMass(1.0f);          // 1 Da, so one step displaces enough to measure
        p.setCharge(0.0f);
        p.setRadius(1.8f);
        p.setEpsilon(0.5f);
        p.setResId(static_cast<int>(i));
        network.addParticle(p);
    }
    for (unsigned i = 0; i + 1 < N; ++i)
        network.addSpring(i, i + 1, (place(i + 1) - place(i)).norm(), 100.0f);

    // One table, 360 bins over -pi..pi, V = A (1 - cos phi).
    const unsigned BINS = 360;
    std::vector<float> energy(BINS + 1), torque(BINS + 1);
    const float A = 25.0f;   // kJ/mol, enough that 60 steps move the chain measurably
    for (unsigned b = 0; b <= BINS; ++b)
    {
        const double phi = -M_PI + 2.0 * M_PI * b / BINS;
        energy[b] = static_cast<float>(A * (1.0 - std::cos(phi)));
        torque[b] = static_cast<float>(A * std::sin(phi));
    }
    network.setTorsionTables({{energy, torque}});
    network.addTorsion(spn::SpringNetwork::DIHEDRAL_PHI, 0, 1, 2, 3, 0);
    network.addTorsion(spn::SpringNetwork::DIHEDRAL_PHI, 2, 3, 4, 5, 0);

    config = configuration::defaultConfiguration();
    config.sim.nbsteps = steps;
    config.sim.samplerate = steps;   // report at the last step
    config.sim.timestep = 0.5;
    config.spring.enable = true;     // the torsion term is gated on this
    config.spring.scale = 1.0;
    config.dihedralphi.enable = true;
    config.dihedralpsi.enable = false;
    config.dihedralomega.enable = false;
    config.dihedralchi.enable = false;
    config.dihedralplanarity.enable = false;
    config.steric.enable = false;
    config.electrostatic.enable = false;
    config.viscosity.enable = true;
    config.viscosity.value = 0.05;
    network.setup(config);
}
} // namespace

TEST(SpringNetworkOpenCL, TheTorsionEnergyIsThisStepsOnTheDeviceToo)
{
    if (!hasOpenCLDevice())
        GTEST_SKIP() << "no OpenCL device available on this machine";

    // Several step counts, because the fault had two faces. At ONE step the
    // device reported whatever the energy buffer happened to hold, which is
    // the zeros it was created with -- and it did so at RANDOM, 6 or 7 times
    // out of 10, since it was a read racing the kernel that fills it. Past the
    // first step the same race read the PREVIOUS step's value every time,
    // which is a plausible number and therefore the more dangerous of the two:
    // measured on 074.DNADuplex, the device reported 5539.31 kJ/mol where the
    // step it had just taken was worth 5522.66.
    //
    // Ten attempts at one step, because a single pass had a one in three
    // chance of passing on broken code.
    for (unsigned steps : {1u, 2u, 3u, 6u})
    {
        spn::SpringNetwork cpu;
        configuration::Configuration cpuconfig;
        buildTorsionChain(cpu, cpuconfig, steps);
        cpu.run();
        ASSERT_GT(std::abs(cpu.getDihedralEnergy()), 1.0f)
            << steps << " steps: the chain's torsions carry no energy, so this proves nothing";

        const int attempts = steps == 1 ? 10 : 3;
        for (int attempt = 0; attempt < attempts; ++attempt)
        {
            SpringNetworkOpenCL gpu;
            configuration::Configuration gpuconfig;
            buildTorsionChain(gpu, gpuconfig, steps);
            gpu.run();
            EXPECT_NEAR(gpu.getDihedralEnergy(), cpu.getDihedralEnergy(),
                        1e-4f * std::abs(cpu.getDihedralEnergy()))
                << steps << " steps, attempt " << attempt << ": CPU " << cpu.getDihedralEnergy()
                << " vs GPU " << gpu.getDihedralEnergy() << " kJ/mol";
        }
    }
}

TEST(SpringNetworkOpenCL, TheTorsionFORCEReachesTheDeviceOnTheStepThatComputesIt)
{
    if (!hasOpenCLDevice())
        GTEST_SKIP() << "no OpenCL device available on this machine";

    // The positions, which answer the FORCE. A torsion force applied one step
    // late still moves the chain somewhere plausible, so only a comparison
    // against the CPU can tell -- and it has to be made against the chain's
    // OWN motion, or a bound met by a structure that did not move is met by
    // any code at all.
    const unsigned STEPS = 60;

    spn::SpringNetwork cpu;
    configuration::Configuration cpuconfig;
    buildTorsionChain(cpu, cpuconfig, STEPS);
    std::vector<Vector3f> before(cpu.getNumberOfParticles());
    for (unsigned i = 0; i < cpu.getNumberOfParticles(); ++i)
        before[i] = cpu.getParticle(i).getPosition();
    cpu.run();

    SpringNetworkOpenCL gpu;
    configuration::Configuration gpuconfig;
    buildTorsionChain(gpu, gpuconfig, STEPS);
    gpu.run();

    float moved = 0.0f, worst = 0.0f;
    for (unsigned i = 0; i < cpu.getNumberOfParticles(); ++i)
    {
        moved = std::max(moved, (cpu.getParticle(i).getPosition() - before[i]).norm());
        worst = std::max(worst,
            (cpu.getParticle(i).getPosition() - gpu.getParticle(i).getPosition()).norm());
    }
    EXPECT_GT(moved, 0.05f) << "the chain barely moved, so this comparison proves nothing";
    EXPECT_LT(moved, 5.0f) << "the chain came apart (" << moved << " A)";
    EXPECT_LT(worst, 1.0e-3f) << "the GPU is " << worst << " A from the CPU after " << STEPS
                              << " steps, while the chain moved " << moved << " A";
    EXPECT_NEAR(gpu.getDihedralEnergy(), cpu.getDihedralEnergy(),
                1e-3f * std::abs(cpu.getDihedralEnergy()))
        << "CPU " << cpu.getDihedralEnergy() << " vs GPU " << gpu.getDihedralEnergy()
        << " kJ/mol after " << STEPS << " steps";
}

TEST(SpringNetworkOpenCL, AnInteractorsPullReachesTheDevice)
{
    if (!hasOpenCLDevice())
        GTEST_SKIP() << "no OpenCL device available on this machine";

    const float PULL = 1.0f;

    spn::SpringNetwork cpu;
    configuration::Configuration cpuconfig;
    buildFreeParticlePair(cpu, cpuconfig);
    ConstantPull cpupull(PULL);
    cpupull.setSpringNetwork(&cpu);
    cpu.addInteractor(&cpupull);
    cpu.run();

    SpringNetworkOpenCL gpu;
    configuration::Configuration gpuconfig;
    buildFreeParticlePair(gpu, gpuconfig);
    ConstantPull gpupull(PULL);
    gpupull.setSpringNetwork(&gpu);
    gpu.addInteractor(&gpupull);
    gpu.run();

    const float cpux = cpu.getParticle(0).getPosition().getX();
    const float gpux = gpu.getParticle(0).getPosition().getX();

    // Guard against agreeing because neither moved, which is exactly how this
    // defect hid: a pull that does nothing on both sides compares perfectly.
    EXPECT_GT(cpux, 1.0f) << "the CPU did not apply the interactor's force at all";
    EXPECT_GT(gpux, 1.0f) << "the device never received the interactor's force";

    EXPECT_NEAR(cpux, gpux, 1.0e-3f)
        << "CPU and OpenCL disagree on where an external pull takes the particle";

    // The particle that was not pulled must not have moved on either side.
    EXPECT_NEAR(cpu.getParticle(1).getPosition().getX(), 50.0f, 1.0e-4f);
    EXPECT_NEAR(gpu.getParticle(1).getPosition().getX(), 50.0f, 1.0e-4f);
}

// The bounding box the cell grids are measured against, computed on the device
// instead of by a host loop over the positions.
//
// That host loop is one of the three reasons the positions have to come down
// at every step -- the others being the frame check and the list rebuild
// criterion -- so it is the first brick of getting them to follow the sample
// rate like everything else already does. It has to give the SAME box: a
// reduction that disagrees by a hair sizes every grid differently, which
// changes which pairs each walk finds, and nothing about that looks wrong from
// outside.
TEST(SpringNetworkOpenCL, TheDeviceMeasuresTheSameBoxAsTheHost)
{
    if (!hasOpenCLDevice())
        GTEST_SKIP() << "no OpenCL device available on this machine";

    SpringNetworkOpenCL gpu;
    configuration::Configuration config;
    // 2000 particles is eight blocks of 256 with a partial one at the end,
    // which is where a tree reduction goes wrong if it goes wrong at all.
    const unsigned N = 2000;
    buildParticleCloud(gpu, config, N, /*extent=*/60.0f);

    // The extremes are PLACED, and placed in the LAST block. A cloud alone
    // leaves them wherever chance puts them: a first version of this test
    // passed happily with the final block dropped from the reduction, because
    // the six extremes happened to sit earlier. Pinning them here is what
    // makes the test able to fail.
    gpu.getParticle(N - 1).setPosition(Vector3f(-999.0f, -888.0f, -777.0f));
    gpu.getParticle(N - 2).setPosition(Vector3f(555.0f, 666.0f, 777.0f));

    // Measured on the structure as given, before any step moves it, so the
    // expected answer is exactly the two corners above.
    gpu.initRun();

    float lo[3], hi[3];
    ASSERT_TRUE(gpu._measureBoundsOnDevice(lo, hi)) << "the device reported a non-finite coordinate";

    const float expectedlo[3] = {-999.0f, -888.0f, -777.0f};
    const float expectedhi[3] = {555.0f, 666.0f, 777.0f};

    // Exactly equal, not nearly: a minimum and a maximum are selections, not
    // sums, so no reordering can change them and there is no tolerance to
    // grant.
    for (int d = 0; d < 3; ++d)
    {
        EXPECT_FLOAT_EQ(lo[d], expectedlo[d]) << "lower bound on axis " << d;
        EXPECT_FLOAT_EQ(hi[d], expectedhi[d]) << "upper bound on axis " << d;
    }
}

// The frame check, asked of the device instead of walked on the host.
//
// A particle outside the grid's frame is binned nowhere and is invisible to
// every neighbour walk, so getting this wrong is silent: no crash, no warning,
// just a term quietly missing its pairs. The two answers have to agree.
TEST(SpringNetworkOpenCL, TheDeviceChecksTheFrameLikeTheHost)
{
    if (!hasOpenCLDevice())
        GTEST_SKIP() << "no OpenCL device available on this machine";

    const unsigned N = 2000;

    {   // Everyone inside: both must say so.
        SpringNetworkOpenCL gpu;
        configuration::Configuration config;
        buildParticleCloud(gpu, config, N, /*extent=*/60.0f);
        gpu.run();
        EXPECT_TRUE(gpu._frameStillHoldsOnDevice(gpu.stericCells()))
            << "a settled cloud should sit inside the frame measured around it";
    }

    {   // One particle far outside, and in the LAST block, where a tree
        // reduction drops it if it drops anything. Placed after the run so
        // nothing re-measures the frame around it.
        SpringNetworkOpenCL gpu;
        configuration::Configuration config;
        buildParticleCloud(gpu, config, N, /*extent=*/60.0f);
        gpu.run();
        ASSERT_TRUE(gpu._frameStillHoldsOnDevice(gpu.stericCells())) << "precondition";

        gpu.getParticle(N - 1).setPosition(Vector3f(1.0e6f, 0.0f, 0.0f));
        gpu.uploadPositionsForTesting();
        EXPECT_FALSE(gpu._frameStillHoldsOnDevice(gpu.stericCells()))
            << "a particle a million angstroms away is not inside anything";
    }
}

// The cached answer is the one production reads, and it has to be the answer a
// host pass would have given.
//
// The two tests above drive the kernels directly. Production does not: it reads
// what the previous step left in _deviceflags and never asks again. So what can
// break here is not the kernel -- it is the wiring around it: a bit mapped to
// the wrong grid, a frame uploaded stale after a re-measure, a cache read on a
// step that never filled it. Every one of those is silent. A particle outside
// the frame is binned nowhere and stops interacting, and both backends would
// agree on a structure that is quietly wrong.
//
// So the assertion is an equality, not a value: whatever the device says, a
// walk over the same positions on the host must say the same. Both answers are
// exercised -- a settled cloud, then one particle a million angstroms out.
TEST(SpringNetworkOpenCL, TheCachedFrameAnswerIsTheHostsAnswer)
{
    if (!hasOpenCLDevice())
        GTEST_SKIP() << "no OpenCL device available on this machine";

    const unsigned N = 2000;
    SpringNetworkOpenCL gpu;
    configuration::Configuration config;
    buildParticleCloud(gpu, config, N, /*extent=*/60.0f);
    gpu.run();

    // The host pass this cache replaced, written out here rather than called,
    // so that a change to the production one cannot quietly change the test's
    // idea of the right answer too.
    const auto hostSays = [&gpu, N](const SpringNetworkOpenCL::CellGrid & grid) {
        for (unsigned i = 0; i < N; ++i)
        {
            const Vector3f p = gpu.getParticle(i).getPosition();
            const float local[3] = {(p.getX() - grid.origin.s[0]) / grid.width,
                                    (p.getY() - grid.origin.s[1]) / grid.width,
                                    (p.getZ() - grid.origin.s[2]) / grid.width};
            for (int d = 0; d < 3; ++d)
                if (!(local[d] >= 0.0f) || local[d] >= static_cast<float>(grid.ncells.s[d]))
                    return false;
        }
        return true;
    };

    const SpringNetworkOpenCL::CellGrid * grids[3] = {
        &gpu.stericCells(), &gpu.chargedCells(), &gpu.hydrophobicCells()};
    const char * names[3] = {"steric", "charged", "hydrophobic"};

    for (int g = 0; g < 3; ++g)
    {
        ASSERT_GT(grids[g]->ncellstotal, 0u) << names[g] << " should have a grid at all";
        EXPECT_TRUE(hostSays(*grids[g])) << "precondition: " << names[g]
            << " grid should hold a settled cloud";
        EXPECT_EQ(gpu._frameStillHolds(*grids[g]), hostSays(*grids[g]))
            << "cached answer disagrees with the host pass on the " << names[g] << " grid";
    }

    // Now the other answer, without a second run(): asking the device directly
    // refills the cache, so what is tested afterwards is the cached READ --
    // the bit mapped to each grid, and _deviceFlagSaid's handling of a
    // question that was asked. run() cannot be called twice on one network, so
    // an escape cannot be provoked mid-run here; the kernel's own answer to
    // one is covered by TheDeviceChecksTheFrameLikeTheHost above.
    //
    // Placed JUST outside the steric frame rather than a million angstroms out,
    // because the three grids have three different widths and extents and this
    // is the one placement that separates them: the particle leaves one frame
    // and stays inside the others. Moved far enough to leave all three, every
    // bit would be clear and a mapping that returned the same bit for every
    // grid would pass -- which it did, until this placement.
    const auto & steric = *grids[0];
    const float justoutside = steric.origin.s[0]
                            + static_cast<float>(steric.ncells.s[0]) * steric.width + 0.5f;
    gpu.getParticle(N - 1).setPosition(Vector3f(justoutside, 0.0f, 0.0f));
    gpu.uploadPositionsForTesting();

    ASSERT_FALSE(hostSays(*grids[0])) << "precondition: it should have left the steric frame";
    ASSERT_TRUE(hostSays(*grids[1]) || hostSays(*grids[2]))
        << "precondition: it should still be inside at least one other frame, "
        << "or this placement separates nothing";

    for (int g = 0; g < 3; ++g)
    {
        ASSERT_FALSE(gpu._frameStillHoldsOnDevice(*grids[0]))
            << "precondition: the device itself should see it leave the steric grid";
        EXPECT_EQ(gpu._frameStillHolds(*grids[g]), hostSays(*grids[g]))
            << "the cached read lost the device's answer on the " << names[g] << " grid";
    }
}


// The drift criterion, asked of the device instead of walked on the host.
//
// This is the one whose two failure modes are asymmetric. Too eager, and the
// lists are rebuilt for nothing, which only costs time. Too lazy, and a pair
// that has come within the cutoff is missing from a list nobody rebuilt, which
// costs correctness and says nothing.
TEST(SpringNetworkOpenCL, TheDeviceKnowsWhenTheListsHaveDrifted)
{
    if (!hasOpenCLDevice())
        GTEST_SKIP() << "no OpenCL device available on this machine";

    const unsigned N = 2000;
    SpringNetworkOpenCL gpu;
    configuration::Configuration config;
    buildParticleCloud(gpu, config, N, /*extent=*/60.0f);
    gpu.run();

    // With the reference taken from where the particles stand, nothing has
    // drifted by definition.
    gpu._snapshotListReferenceOnDevice();
    EXPECT_FALSE(gpu._listsNeedRebuildingOnDevice())
        << "a reference just taken cannot already be stale";

    // Half the skin is the threshold. Just under it is not a drift...
    const float half = 0.5f * gpu.getNeighborSkin();
    ASSERT_GT(half, 0.0f) << "this test needs a skin to measure against";
    Vector3f home = gpu.getParticle(N - 1).getPosition();
    gpu.getParticle(N - 1).setPosition(home + Vector3f(0.9f * half, 0.0f, 0.0f));
    gpu.uploadPositionsForTesting();
    EXPECT_FALSE(gpu._listsNeedRebuildingOnDevice())
        << "nine tenths of half a skin is still inside the margin";

    // ... and just over it is. The particle is the last one, so it lands in
    // the final block: a reduction that drops that block passes the case above
    // and fails here, which is the point of moving this one rather than any.
    gpu.getParticle(N - 1).setPosition(home + Vector3f(1.1f * half, 0.0f, 0.0f));
    gpu.uploadPositionsForTesting();
    EXPECT_TRUE(gpu._listsNeedRebuildingOnDevice())
        << "past half a skin the stored lists can be missing a pair";
}

// AMBER's 1-4 factor, on both backends.
//
// A factor the CPU applies and the device does not is a CPU/GPU disagreement
// of exactly the kind this file exists to catch, and it would be invisible in
// a total: the pairs are a few percent of the candidates and the error hides
// in the sum. So the device's answer is compared against the CPU's WITH the
// factor, and against the CPU's WITHOUT it -- it has to match the first and
// differ from the second. A device that silently ignored the new buffers
// would match the second.
//
// ONE device network, three in all: constructing two SpringNetworkOpenCL in
// one process is not what this test is about, and the CPU runs are free.
TEST(SpringNetworkOpenCL, TheOneFourFactorMatchesTheCPU)
{
    if (!hasOpenCLDevice())
        GTEST_SKIP() << "no OpenCL device available on this machine";

    const unsigned N = 40;
    float offsteric = 0.0f, offcoulomb = 0.0f;
    {
        spn::SpringNetwork cpu;
        configuration::Configuration c;
        buildMeshedChain(cpu, c, N, /*scale14=*/false);
        cpu.run();
        offsteric = cpu.getStericEnergy();
        offcoulomb = cpu.getElectrostaticEnergy();
    }
    float onsteric = 0.0f, oncoulomb = 0.0f;
    {
        spn::SpringNetwork cpu;
        configuration::Configuration c;
        buildMeshedChain(cpu, c, N, /*scale14=*/true);
        cpu.run();
        onsteric = cpu.getStericEnergy();
        oncoulomb = cpu.getElectrostaticEnergy();
    }
    // The factor has to CHANGE something, or the comparison below is vacuous.
    ASSERT_NE(offsteric, onsteric) << "the 1-4 factor changed no steric energy at all";
    ASSERT_NE(offcoulomb, oncoulomb) << "the 1-4 factor changed no Coulomb energy at all";

    SpringNetworkOpenCL gpu;
    configuration::Configuration cg;
    buildMeshedChain(gpu, cg, N, /*scale14=*/true);
    gpu.run();

    const float ssteric = std::max(std::abs(onsteric), 1.0f);
    const float scoulomb = std::max(std::abs(oncoulomb), 1.0f);
    EXPECT_NEAR(gpu.getStericEnergy(), onsteric, 0.01f * ssteric)
        << "steric: CPU " << onsteric << ", device " << gpu.getStericEnergy()
        << " (unscaled would be " << offsteric << ")";
    EXPECT_NEAR(gpu.getElectrostaticEnergy(), oncoulomb, 0.01f * scoulomb)
        << "coulomb: CPU " << oncoulomb << ", device " << gpu.getElectrostaticEnergy()
        << " (unscaled would be " << offcoulomb << ")";
}

// THE DEVICE MUST COMPUTE A MORSE WELL FOR WHOEVER THE HOST DOES. A converted
// spring is the one case where the two backends could run different LAWS rather
// than the same law with different rounding: the device reads a Springocl, and
// if that struct did not carry the dissociation energy the kernel would go on
// computing a harmonic force for a bond the host has turned into a Morse well,
// silently and for ever. This is the same failure the released-spring test above
// exists for, one law further down.
TEST(SpringNetworkOpenCL, MatchesTheCPUOnAMorseSpring)
{
    if (!hasOpenCLDevice())
        GTEST_SKIP() << "no OpenCL device available on this machine";

    spn::SpringNetwork cpu;
    configuration::Configuration cpuconfig;
    buildMorseSpring(cpu, cpuconfig);
    cpu.run();

    SpringNetworkOpenCL gpu;
    configuration::Configuration gpuconfig;
    buildMorseSpring(gpu, gpuconfig);
    gpu.run();

    const float cpuseparation = separation(cpu);
    const float gpuseparation = separation(gpu);

    // THE TEETH: a harmonic spring of this stiffness closes the pair past 3.1 A
    // in these 1000 steps -- the released-spring test asserts exactly that. A
    // Morse well of De = 0.5 kJ/mol is already flattening at this separation and
    // pulls several times more weakly, so a backend that quietly fell back to
    // the harmonic law would land below 3.1 A and fail here. Without this the
    // agreement below could be two backends making the same mistake.
    spn::SpringNetwork harmonic;
    configuration::Configuration harmonicconfig;
    buildReleasedSpring(harmonic, harmonicconfig);
    harmonic.run();
    EXPECT_LT(separation(harmonic), 3.1f) << "the harmonic reference did not move";
    EXPECT_GT(cpuseparation, separation(harmonic) + 0.1f)
        << "the CPU closed the pair as a harmonic spring would, so the Morse branch was not taken";
    EXPECT_GT(gpuseparation, separation(harmonic) + 0.1f)
        << "the GPU closed the pair as a harmonic spring would: the device is still computing a harmonic "
           "law for a bond the host turned into a Morse well";

    // Both paths are float and sum in different orders, so the bar is the same
    // as the released-spring case: the same physics, not the same bits.
    EXPECT_NEAR(cpuseparation, gpuseparation, 5.0e-3f)
        << "CPU and OpenCL disagree on the separation after " << cpuconfig.sim.nbsteps << " steps";
    for (unsigned i = 0; i < cpu.getNumberOfParticles(); ++i)
    {
        const Vector3f delta = cpu.getParticle(i).getPosition() - gpu.getParticle(i).getPosition();
        EXPECT_LT(delta.norm(), 5.0e-3f) << "particle " << i << " ended up elsewhere on the GPU";
    }
}
