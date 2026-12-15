#include <gtest/gtest.h>

#include <cmath>

#include "forcefield/constants.hpp"
#include "forcefield/shared/spring_shared.h"
#include "forcefield/shared/hbond_shared.h"

// THE ONE PROPERTY THAT MAKES A MORSE WELL SAFE TO SUBSTITUTE: fitted with
// alpha = sqrt(k/(2.De)), it has the SAME curvature at the minimum as the
// harmonic spring it replaces, so a converted spring does not change strength
// at the moment of conversion. Everything else about the law follows from that
// and from the ceiling at De.

namespace
{
// AMBER's own constant for a heavy-heavy bond, and the depth it implies at
// IFF-R's alpha of 2.1 A-1: k / (2.alpha^2) = 3464 / 8.82.
const float STIFFNESS = 3464.0f;   // kJ.mol-1.A-2
const float DE = 392.7f;           // kJ.mol-1
const float R0 = 1.645f;           // A, the Pgamma-O3B bond in 1QRA
} // namespace

TEST(Morse, AlphaCarriesTheHarmonicCurvature)
{
    const float alpha = biospring_morse_alpha(STIFFNESS, DE);
    // k = 2.De.alpha^2 is the definition; this checks the inverse is returned.
    EXPECT_NEAR(2.0f * DE * alpha * alpha, STIFFNESS, 1e-2f * STIFFNESS);
    // And IFF-R's reported band for many chemical bonds, which is why these two
    // numbers were chosen to go together.
    EXPECT_NEAR(alpha, 2.1f, 0.2f);
}

TEST(Morse, ZeroDissociationMeansNoMorse)
{
    // The caller reads a zero alpha as "stay harmonic", so this must not divide
    // by the zero it was handed.
    EXPECT_FLOAT_EQ(biospring_morse_alpha(STIFFNESS, 0.0f), 0.0f);
}

TEST(Morse, MatchesHarmonicNearEquilibrium)
{
    const float alpha = biospring_morse_alpha(STIFFNESS, DE);
    // 0.01 A is about a sixth of the RMS a bond of this stiffness explores at
    // 300 K (sqrt(kT/k) = 0.027 A), so this is the range the spring actually
    // lives in, not an academic limit.
    for (float dr : {-0.01f, -0.005f, 0.005f, 0.01f})
    {
        const float r = R0 + dr;
        EXPECT_NEAR(biospring_morse_energy(r, DE, alpha, R0), biospring_spring_energy(r, STIFFNESS, R0),
                    0.05f * std::fabs(biospring_spring_energy(r, STIFFNESS, R0)) + 1e-4f)
            << "energy at dr = " << dr;
        EXPECT_NEAR(biospring_morse_force_module(r, DE, alpha, R0, 1.0f),
                    biospring_spring_force_module(r, STIFFNESS, R0, 1.0f),
                    0.05f * std::fabs(biospring_spring_force_module(r, STIFFNESS, R0, 1.0f)) + 1e-4f)
            << "force at dr = " << dr;
    }
}

TEST(Morse, IsZeroAtEquilibriumAndRisesToDe)
{
    const float alpha = biospring_morse_alpha(STIFFNESS, DE);
    EXPECT_NEAR(biospring_morse_energy(R0, DE, alpha, R0), 0.0f, 1e-5f);
    EXPECT_NEAR(biospring_morse_force_module(R0, DE, alpha, R0, 1.0f), 0.0f, 1e-5f);
    // Far out the well is flat at De -- which is the whole difference from a
    // harmonic spring, and the reason a bond can break by being pulled.
    EXPECT_NEAR(biospring_morse_energy(R0 + 10.0f, DE, alpha, R0), DE, 1e-2f * DE);
    EXPECT_NEAR(biospring_morse_force_module(R0 + 10.0f, DE, alpha, R0, 1.0f), 0.0f, 1e-3f);
}

TEST(Morse, NeverExceedsItsCeiling)
{
    const float alpha = biospring_morse_alpha(STIFFNESS, DE);
    // Stretched: bounded by De, where a harmonic spring would be unbounded. At
    // 2 A of stretch the harmonic law alone would hold 0.5*3464*4 = 6928
    // kJ.mol-1, which is what used to be deleted at release.
    for (float dr = 0.0f; dr < 6.0f; dr += 0.25f)
        EXPECT_LE(biospring_morse_energy(R0 + dr, DE, alpha, R0), DE * 1.0001f) << "at dr = " << dr;
    EXPECT_GT(biospring_spring_energy(R0 + 2.0f, STIFFNESS, R0), 10.0f * DE);
}

TEST(Morse, PullsTogetherWhenStretchedAndApartWhenCompressed)
{
    const float alpha = biospring_morse_alpha(STIFFNESS, DE);
    // Same sign convention as the harmonic law, which Spring::computeForce
    // relies on: positive module when stretched.
    EXPECT_GT(biospring_morse_force_module(R0 + 0.1f, DE, alpha, R0, 1.0f), 0.0f);
    EXPECT_LT(biospring_morse_force_module(R0 - 0.1f, DE, alpha, R0, 1.0f), 0.0f);
}

// THE LOCK ON THE DUPLICATE. The hydrogen-bond term is a Morse well too, and
// hbond_shared.h writes this same expression for its core repulsion. They are
// kept as two functions on purpose -- they differ in where their zero is, and
// the hbond one reaches De(1-u)^2 by a floating-point route that validated
// energies are booked against -- so this test is what keeps them from drifting
// into two different laws. If either is edited, it fails.
TEST(Morse, AgreesWithTheHydrogenBondWell)
{
    const float alpha = biospring_morse_alpha(STIFFNESS, DE);
    for (float dr = -0.3f; dr < 3.0f; dr += 0.1f)
    {
        const float r = R0 + dr;
        EXPECT_NEAR(biospring_morse_energy(r, DE, alpha, R0),
                    biospring_hbond_core_repulsion_energy(r, DE, R0, alpha), 1e-2f)
            << "energy at dr = " << dr;
        // The force is the same function on both sides, with no offset at all,
        // so this one must agree to the bit of a float multiply.
        EXPECT_NEAR(biospring_morse_force_module(r, DE, alpha, R0, 1.0f),
                    biospring_hbond_force_module(r, DE, R0, alpha, 1.0f), 1e-3f)
            << "force at dr = " << dr;
    }
}
