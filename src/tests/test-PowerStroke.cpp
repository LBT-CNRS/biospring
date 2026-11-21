#include <gtest/gtest.h>

#include <cmath>
#include <fstream>

#include "configuration/Configuration.hpp"
#include "spn/PowerStroke.h"
#include "spn/SpringNetwork.h"

#include "TempPath.h"

using namespace biospring;

namespace
{

// Three particles on a line, two springs, each built AT its rest length -- the
// state pdb2spn leaves a network in, and the reason breaking a spring releases
// nothing.
void build(spn::SpringNetwork & network, float d = 3.0f)
{
    for (unsigned k = 0; k < 3; ++k)
    {
        spn::Particle p;
        p.setName("CA");
        p.setResName("ALA");
        p.setChainName("A");
        p.setResId(static_cast<int>(k) + 1);
        p.setPosition(Vector3f(d * static_cast<float>(k), 0.0f, 0.0f));
        p.setMass(12.0f);
        p.setRadius(1.7f);
        p.setEpsilon(0.5f);
        network.addParticle(p);
    }
    network.addSpring(0, 1, d, 650.0f);
    network.addSpring(1, 2, d, 650.0f);
}

std::string strokeFile(const std::string & body)
{
    const std::string path = biospring::tests::temp_path(".pstroke");
    std::ofstream out(path);
    out << body;
    out.close();
    return path;
}

configuration::PowerStrokeSetting settings(const std::string & path)
{
    configuration::PowerStrokeSetting s("powerstroke");
    s.enable = true;
    s.path = path;
    s.step = 1;
    s.period = 0;
    s.ramp = 0;
    s.energy = 0.0;
    return s;
}

// The energy the arming puts in is 1/2 k (r - r0)^2 and nothing else: two
// springs pulled 0.1 A in make 2 * 0.5 * 650 * 0.01 = 6.5 kJ/mol.
TEST(PowerStroke, ArmsTheEnergyTheGeometryGives)
{
    spn::SpringNetwork network;
    build(network);
    const std::string f = strokeFile("0 1 2.9\n1 2 2.9\n");
    spn::PowerStroke stroke;
    stroke.setup(network, settings(f));
    ASSERT_TRUE(stroke.isEnabled());
    EXPECT_TRUE(stroke.update(network, 1));
    EXPECT_NEAR(stroke.getArmedEnergy(), 6.5, 1e-3);
    // ramp 0 moves the rest lengths at once
    EXPECT_NEAR(network.getSpring(0).getEquilibrium(), 2.9f, 1e-4);
}

// Declaring an energy makes the arithmetic land on it exactly: the targets are
// scaled toward the current lengths, and the energy goes as the SQUARE of that
// scaling, so the factor is a square root.
TEST(PowerStroke, ScalesTheTargetsToTheDeclaredEnergy)
{
    spn::SpringNetwork network;
    build(network);
    const std::string f = strokeFile("0 1 2.9\n1 2 2.9\n");
    configuration::PowerStrokeSetting s = settings(f);
    s.energy = 50.0;
    spn::PowerStroke stroke;
    stroke.setup(network, s);
    EXPECT_TRUE(stroke.update(network, 1));
    EXPECT_NEAR(stroke.getArmedEnergy(), 50.0, 1e-6);
    // 50 = 2 * 0.5 * 650 * delta^2  ->  delta = sqrt(50/650) = 0.2774 A
    EXPECT_NEAR(network.getSpring(0).getEquilibrium(), 3.0f - 0.27735f, 1e-4);
}

// A motor does not fire once: with a period it alternates between the two
// conformations, and the second transition goes BACK to where it started.
TEST(PowerStroke, CyclesBetweenTheTwoConformations)
{
    spn::SpringNetwork network;
    build(network);
    const std::string f = strokeFile("0 1 2.5\n");
    configuration::PowerStrokeSetting s = settings(f);
    s.period = 10;
    spn::PowerStroke stroke;
    stroke.setup(network, s);
    EXPECT_TRUE(stroke.update(network, 1));
    EXPECT_NEAR(network.getSpring(0).getEquilibrium(), 2.5f, 1e-4);
    for (unsigned it = 2; it < 11; ++it)
        EXPECT_FALSE(stroke.update(network, it));
    EXPECT_TRUE(stroke.update(network, 11));
    EXPECT_EQ(stroke.getNumberOfStrokes(), 2u);
    // back toward the rest length the spring was built with
    EXPECT_NEAR(network.getSpring(0).getEquilibrium(), 3.0f, 1e-4);
}

// The ramp walks the rest length and does not jump it.
TEST(PowerStroke, RampWalksTheRestLength)
{
    spn::SpringNetwork network;
    build(network);
    const std::string f = strokeFile("0 1 2.0\n");
    configuration::PowerStrokeSetting s = settings(f);
    s.ramp = 10;
    spn::PowerStroke stroke;
    stroke.setup(network, s);
    stroke.update(network, 1);
    EXPECT_NEAR(network.getSpring(0).getEquilibrium(), 3.0f, 1e-4);
    stroke.update(network, 6);
    EXPECT_NEAR(network.getSpring(0).getEquilibrium(), 2.5f, 1e-3);
    stroke.update(network, 11);
    EXPECT_NEAR(network.getSpring(0).getEquilibrium(), 2.0f, 1e-3);
    EXPECT_FALSE(stroke.isRamping(12));
}

// A file written against another network must fail loudly: moving the rest
// length of whichever spring happens to sit at that index is the one failure
// nobody would see.
TEST(PowerStroke, RefusesAPairThatCarriesNoSpring)
{
    spn::SpringNetwork network;
    build(network);
    spn::PowerStroke stroke;
    stroke.setup(network, settings(strokeFile("0 2 2.9\n")));
    EXPECT_FALSE(stroke.isEnabled());
}

TEST(PowerStroke, RefusesAParticleOutsideTheNetwork)
{
    spn::SpringNetwork network;
    build(network);
    spn::PowerStroke stroke;
    stroke.setup(network, settings(strokeFile("0 99 2.9\n")));
    EXPECT_FALSE(stroke.isEnabled());
}

} // namespace
