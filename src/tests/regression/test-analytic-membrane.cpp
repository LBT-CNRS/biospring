#include <gtest/gtest.h>

#include <cmath>
#include <iostream>
#include <string>

#include "Vector3f.h"
#include "forcefield/constants.hpp"
#include "forcefield/energy/imp.hpp"
#include "forcefield/membrane/Expression.h"
#include "forcefield/membrane/MembraneSet.h"

using namespace biospring::forcefield;
using biospring::membrane::Expression;
using biospring::membrane::Membrane;
using biospring::membrane::MembraneSet;
using biospring::membrane::Sample;

namespace
{

Membrane make(const std::string & name, const std::string & surface, float z0 = Z0, float alpha = ALPHA,
              float alip = ALIP, unsigned newton = 1)
{
    Membrane m;
    m.name = name;
    m.surface = Expression::parse(surface, "test, " + name);
    m.halfthickness = Expression::constant(z0);
    m.alpha = Expression::constant(alpha);
    m.alip = Expression::constant(alip);
    m.newton = newton;
    return m;
}

} // namespace

// THE REDUCTION TEST, and the reason the rest of this file is allowed to exist.
//
// A .memb holding nothing but `F = z` must be the membrane BioSpring has always
// had -- the flat single one at z = 0 that energy/imp.hpp returns when its four
// geometry parameters are zero, which is every batch run ever made with this
// term. If this drifts, every published IMPALA result in the examples silently
// changes meaning.
TEST(AnalyticMembrane, SingleZPlaneReproducesTheFlatMembrane)
{
    MembraneSet set;
    set.add(make("flat", "z"));

    double worstenergy = 0.0, worstforce = 0.0;
    unsigned points = 0;

    // Out to 400 A for the same reason the shared-header test goes there: that
    // is where exp(alpha*(|z| - z0)) overflows a float, and example 051 really
    // does reach |z| = 76 A.
    for (float z = -400.0f; z <= 400.0f; z += 0.37f)
        for (float surface : {0.0f, 12.5f, 91.2f, 200.0f})
            for (float transfer : {-0.451872f, -0.166105f, 0.0f, 0.168615f, 0.468608f})
            {
                // x and y deliberately non-zero: a plane F = z has no lateral
                // gradient and the force must not acquire one.
                const float x = 17.3f, y = -42.1f;

                const float reference_energy = imp_energy(x, y, z, surface, transfer);
                const float mine_energy = set.energy(x, y, z, surface, transfer);

                // ForceField::computeIMPForceVector returns the NEGATIVE of
                // imp_force_vector; MembraneSet::forceVector already carries
                // that sign, so the reference has to be negated here.
                const Vector3f reference_force = -imp_force_vector(x, y, z, surface, transfer);
                const Vector3f mine_force = set.forceVector(x, y, z, surface, transfer);

                worstenergy = std::max(worstenergy, std::fabs(double(reference_energy) - mine_energy));
                worstforce = std::max(worstforce, std::fabs(double(reference_force.getX()) - mine_force.getX()));
                worstforce = std::max(worstforce, std::fabs(double(reference_force.getY()) - mine_force.getY()));
                worstforce = std::max(worstforce, std::fabs(double(reference_force.getZ()) - mine_force.getZ()));
                points++;
            }

    // The two differ only in that imp_energy accumulates in double and the
    // shared profile in float. The existing shared-header test measures 7.6e-06
    // on the same comparison; these bars are two orders above that and still
    // far below anything a wrong sign, a missing factor or a different profile
    // would produce.
    EXPECT_LT(worstenergy, 1.0e-3) << "energy, over " << points << " points, in kJ.mol-1";
    EXPECT_LT(worstforce, 1.0e-8) << "force, over " << points << " points, in Da.A.fs-2";
    EXPECT_GT(points, 40000u);
}

// d = F/|grad F| has to be the real signed distance for the shapes whose
// distance is known in closed form. This is what the |grad F| normalisation
// buys, and getting it wrong is a membrane in the wrong place rather than a
// crash.
TEST(AnalyticMembrane, DistanceMatchesClosedFormsOnDistanceLikeFormulas)
{
    MembraneSet plane, sphere, cylinder;
    plane.add(make("tilted", "0.6*x + 0.0*y + 0.8*z - 50.0")); // |grad| = 1 exactly
    sphere.add(make("vesicle", "sqrt(x*x + y*y + z*z) - 200.0"));
    cylinder.add(make("tube", "sqrt(x*x + (z - 300.0)*(z - 300.0)) - 100.0"));

    double worst_plane = 0.0, worst_sphere = 0.0, worst_cylinder = 0.0, worst_unit = 0.0;

    for (float x = -250.0f; x <= 250.0f; x += 23.0f)
        for (float y = -250.0f; y <= 250.0f; y += 29.0f)
            for (float z = -250.0f; z <= 450.0f; z += 31.0f)
            {
                Sample s;

                ASSERT_TRUE(plane.sample(x, y, z, s));
                worst_plane = std::max(worst_plane, std::fabs(double(0.6 * x + 0.8 * z - 50.0) - s.distance));
                worst_unit = std::max(worst_unit, std::fabs(double(s.normal.norm()) - 1.0));

                ASSERT_TRUE(sphere.sample(x, y, z, s));
                const double r = std::sqrt(double(x) * x + double(y) * y + double(z) * z);
                if (r > 1.0)
                {
                    worst_sphere = std::max(worst_sphere, std::fabs(r - 200.0 - s.distance));
                    worst_unit = std::max(worst_unit, std::fabs(double(s.normal.norm()) - 1.0));
                }

                ASSERT_TRUE(cylinder.sample(x, y, z, s));
                const double rc = std::sqrt(double(x) * x + (double(z) - 300.0) * (double(z) - 300.0));
                if (rc > 1.0)
                {
                    worst_cylinder = std::max(worst_cylinder, std::fabs(rc - 100.0 - s.distance));
                    // A cylinder about y has NO y component in its normal.
                    EXPECT_NEAR(s.normal.getY(), 0.0f, 1.0e-6f);
                }
            }

    EXPECT_LT(worst_plane, 1.0e-3) << "tilted plane, in A";
    EXPECT_LT(worst_sphere, 1.0e-2) << "sphere, in A";
    EXPECT_LT(worst_cylinder, 1.0e-2) << "cylinder about y, in A";
    EXPECT_LT(worst_unit, 1.0e-5) << "|n| - 1, dimensionless";
}

// The measured R388 T4SS inner membrane, against the closed form a hand-written
// implementation would use. The point is the slope correction: the naive
// vertical distance z - h(r) is wrong by the factor sqrt(1 + h'^2), which
// reaches 1.134 at r = 52.1 A -- 2.1 A on where the headgroups are. The
// formula must get that for free, from |grad F| and nothing else.
TEST(AnalyticMembrane, FunnelMatchesTheHandWrittenSlopeCorrection)
{
    const double h0 = 2.4, A = 46.0, w = 73.7;
    const std::string F = "z - 2.4 + 46.0*exp(-(x*x + y*y)/5431.69)";

    // At ZERO refinement passes the formula must reproduce, to rounding, what a
    // hand-written implementation computes: (z - h)/sqrt(1 + h'^2). That factor
    // is the whole point -- it reaches 1.134 at r = 52.1 A, 2.1 A on where the
    // headgroups are -- and the formula gets it from |grad F| and nothing else.
    MembraneSet raw;
    raw.add(make("inner", F, 12.0f, ALPHA, ALIP, 0));

    double worst_d = 0.0, worst_n = 0.0, worst_naive = 0.0;
    for (float x = -150.0f; x <= 150.0f; x += 7.0f)
        for (float y = -150.0f; y <= 150.0f; y += 11.0f)
            for (float z = -60.0f; z <= 60.0f; z += 3.0f)
            {
                const double r = std::sqrt(double(x) * x + double(y) * y);
                const double e = std::exp(-(r / w) * (r / w));
                const double h = h0 - A * e;
                const double hp = A * 2.0 * r / (w * w) * e;
                const double g = 1.0 / std::sqrt(1.0 + hp * hp);
                const double d_ref = (double(z) - h) * g;

                Sample s;
                ASSERT_TRUE(raw.sample(x, y, z, s));
                worst_d = std::max(worst_d, std::fabs(d_ref - s.distance));
                worst_naive = std::max(worst_naive, std::fabs((double(z) - h) - d_ref));

                const double invr = r > 1.0e-6 ? 1.0 / r : 0.0;
                worst_n = std::max(worst_n, std::fabs(-hp * double(x) * invr * g - s.normal.getX()));
                worst_n = std::max(worst_n, std::fabs(-hp * double(y) * invr * g - s.normal.getY()));
                worst_n = std::max(worst_n, std::fabs(g - s.normal.getZ()));

                EXPECT_FLOAT_EQ(s.halfthickness, 12.0f);
            }

    EXPECT_LT(worst_d, 2.0e-3) << "signed distance against the closed form, in A";
    EXPECT_LT(worst_n, 2.0e-5) << "normal against the closed form, dimensionless";
    // And the correction is not cosmetic: it moves the distance by several
    // angstrom on this surface, so a test passing without it proves nothing.
    EXPECT_GT(worst_naive, 3.0) << "the uncorrected vertical distance, in A";
}

// How good a DISTANCE d actually is, measured without any closed form: the foot
// point p - d*n must lie ON the surface, so F there must be zero. This is the
// assumption-free version of the test above, and it shows what the refinement
// passes buy.
//
// MEASURED IN THE BAND WHERE THE FORCE EXISTS, |d| <= z0 + 5 A, and not over
// the whole box. Far outside, Newton can and does OVERSHOOT on a surface that
// bends -- the worst residual over the full sampled volume goes 3.53, 3.60,
// 1.59 A for 0, 1 and 2 passes, so one pass is briefly worse out there. It
// makes no difference to the physics: at |d| = 100 A the profile is saturated
// at +0.5 and C' is four orders below its peak, so an error of 3.6 A in a
// distance nobody feels changes neither the energy nor the force. The band is
// where the accuracy has to be, and that is what this measures.
TEST(AnalyticMembrane, RefinementPassesPutTheFootPointOnTheSurface)
{
    const std::string F = "z - 2.4 + 46.0*exp(-(x*x + y*y)/5431.69)";
    const float z0 = 12.0f, band = z0 + 5.0f;
    double inband[3] = {0.0, 0.0, 0.0};
    double anywhere[3] = {0.0, 0.0, 0.0};
    unsigned counted[3] = {0, 0, 0};

    for (unsigned passes = 0; passes <= 2; passes++)
    {
        MembraneSet set;
        set.add(make("inner", F, z0, ALPHA, ALIP, passes));
        const Expression probe = Expression::parse(F, "test, probe");

        for (float x = 0.0f; x <= 150.0f; x += 7.0f)
            for (float y = -100.0f; y <= 100.0f; y += 11.0f)
                for (float z = -60.0f; z <= 60.0f; z += 3.0f)
                {
                    Sample s;
                    ASSERT_TRUE(set.sample(x, y, z, s));
                    const float px = x - s.distance * s.normal.getX();
                    const float py = y - s.distance * s.normal.getY();
                    const float pz = z - s.distance * s.normal.getZ();
                    float v = 0.0f, gx = 0.0f, gy = 0.0f, gz = 0.0f;
                    ASSERT_TRUE(probe.valueAndGradient(px, py, pz, v, gx, gy, gz));
                    const double norm = std::sqrt(double(gx) * gx + double(gy) * gy + double(gz) * gz);
                    // F/|grad F| at the foot: in A, so the passes compare.
                    const double miss = std::fabs(double(v) / norm);
                    anywhere[passes] = std::max(anywhere[passes], miss);
                    if (std::fabs(s.distance) <= band)
                    {
                        inband[passes] = std::max(inband[passes], miss);
                        counted[passes]++;
                    }
                }
        std::cout << "  newton = " << passes << ": the foot point misses the surface by up to " << inband[passes]
                  << " A in the band (" << counted[passes] << " points), " << anywhere[passes] << " A anywhere"
                  << std::endl;
    }

    ASSERT_GT(counted[0], 1000u) << "the band was barely sampled; the bars below would mean nothing";
    // Measured, in A, worst inside the band: 0.217 at 0 passes, 0.0310 at 1,
    // 0.0012 at 2 -- factors of 7 and 26. The bars come from those numbers and
    // not from a guess, which is how the first version of this test came to
    // fail against correct code.
    EXPECT_GT(inband[0], 0.15) << "in A -- without this the refinement has nothing to fix";
    EXPECT_LT(inband[1], inband[0] / 3.0) << "one pass must help by a lot inside the band";
    EXPECT_LT(inband[2], inband[1] / 3.0) << "and a second pass again";
}

TEST(AnalyticMembrane, ForceIsMinusTheGradientOfTheEnergy)
{
    const std::string F = "z - 2.4 + 46.0*exp(-(x*x + y*y)/5431.69)";
    const float surface = 20.0f, transfer = -0.439320f;
    const float convert = float(GLOBAL_IMP_FORCE_CONVERT);
    const float h = 1.0e-2f;
    double relative[3] = {0.0, 0.0, 0.0};

    // THE CHECK THAT MATTERS MOST. This project has caught two terms whose
    // energy and force were different functions -- the pairwise hydrophobic one
    // by a factor 6e20 -- so a force is not believed until a central difference
    // of the energy from the SAME code agrees with it.
    //
    // The series over refinement passes is the measurement that sets the
    // default: at 0 passes d is a first-order distance and n is its gradient
    // only to first order, so the force is systematically off.
    for (unsigned passes = 0; passes <= 2; passes++)
    {
        MembraneSet set;
        set.add(make("inner", F, 12.0f, ALPHA, ALIP, passes));
        double worst = 0.0, largest = 0.0;

        // Sampled across the interfacial band, where the force actually lives:
        // |d| within a few A of z0 = 12. Outside it C' is four orders down and
        // a central difference would be comparing two zeros.
        for (float x = 0.0f; x <= 120.0f; x += 6.0f)
            for (float y = -60.0f; y <= 60.0f; y += 9.0f)
                for (float z = -70.0f; z <= 40.0f; z += 1.3f)
                {
                    const Vector3f f = set.forceVector(x, y, z, surface, transfer);
                    const float gx = (set.energy(x + h, y, z, surface, transfer) -
                                      set.energy(x - h, y, z, surface, transfer)) / (2.0f * h);
                    const float gy = (set.energy(x, y + h, z, surface, transfer) -
                                      set.energy(x, y - h, z, surface, transfer)) / (2.0f * h);
                    const float gz = (set.energy(x, y, z + h, surface, transfer) -
                                      set.energy(x, y, z - h, surface, transfer)) / (2.0f * h);

                    worst = std::max(worst, std::fabs(double(f.getX()) - (-gx * convert)));
                    worst = std::max(worst, std::fabs(double(f.getY()) - (-gy * convert)));
                    worst = std::max(worst, std::fabs(double(f.getZ()) - (-gz * convert)));
                    largest = std::max(largest, double(f.norm()));
                }

        ASSERT_GT(largest, 0.0) << "no force anywhere: the sampling missed the band entirely";
        relative[passes] = worst / largest;
        std::cout << "  newton = " << passes << ": worst force mismatch " << 100.0 * relative[passes]
                  << " % of the peak" << std::endl;
    }

    // 0 passes is NOT good enough, and that is why 1 is the default.
    EXPECT_GT(relative[0], 2.0e-2) << "at 0 passes the force should be visibly off";
    EXPECT_LT(relative[1], 1.0e-2) << "one pass: measured 0.66 % of the peak";
    EXPECT_LE(relative[2], relative[1] * 1.05) << "a second pass must not make it worse";
}

// Two membranes compose by the NEAREST mid-surface, and in particular the water
// between them is water ONCE. Summing the two profiles -- which is what
// energy/imp.hpp's double membrane does -- gives C = +1.0 there instead of
// +0.5, i.e. twice the energy baseline.
TEST(AnalyticMembrane, TwoMembranesComposeByTheNearestAndDoNotDoubleTheBaseline)
{
    MembraneSet envelope;
    envelope.add(make("inner", "z", 12.0f));
    envelope.add(make("outer", "z - 211.2", 15.75f));

    const float surface = 50.0f, transfer = -0.2f;

    // Each membrane owns the half-space nearest it, and hands over at the
    // midpoint.
    Sample s;
    ASSERT_TRUE(envelope.sample(0.0f, 0.0f, 5.0f, s));
    EXPECT_EQ(s.index, 0);
    EXPECT_FLOAT_EQ(s.halfthickness, 12.0f);

    ASSERT_TRUE(envelope.sample(0.0f, 0.0f, 200.0f, s));
    EXPECT_EQ(s.index, 1);
    EXPECT_FLOAT_EQ(s.halfthickness, 15.75f);

    // In the middle of the periplasm, 105.6 A from both, the profile is bulk
    // water: C = +0.5 exactly, so E = 0.5 * surface * (alip - transfer) -- ONE
    // membrane's worth, not two.
    const float middle = envelope.energy(0.0f, 0.0f, 105.6f, surface, transfer);
    const float expected = 0.5f * surface * (ALIP - transfer);
    EXPECT_NEAR(middle, expected, 1.0e-4f) << "the periplasm is being counted against both membranes";

    // And nothing pulls there: 105.6 A is 90 A outside either interfacial band.
    const Vector3f f = envelope.forceVector(0.0f, 0.0f, 105.6f, surface, transfer);
    EXPECT_LT(f.norm(), 1.0e-12f);

    // The two really are both present, though: each one's own core is reached.
    EXPECT_LT(envelope.energy(0.0f, 0.0f, 0.0f, surface, transfer), 0.0f);
    EXPECT_LT(envelope.energy(0.0f, 0.0f, 211.2f, surface, transfer), 0.0f);
}

// Thickness is the reason this exists, so it has to be worth something. At 13 A
// from the mid-plane, IMPALA's 15.75 A puts an atom in the core and the T4SS's
// measured 12.0 A puts it almost in water.
TEST(AnalyticMembrane, HalfThicknessChangesTheTermByKilojoules)
{
    MembraneSet published, measured;
    published.add(make("imp", "z", Z0));
    measured.add(make("t4ss", "z", 12.0f));

    const float surface = 20.0f;       // A2, one exposed heavy atom
    const float transfer = -0.439320f; // kJ.mol-1.A-2, amber's sp3 carbon

    const float a = published.energy(0.0f, 0.0f, 13.0f, surface, transfer);
    const float b = measured.energy(0.0f, 0.0f, 13.0f, surface, transfer);

    // Measured: -4.17 and +3.20 kJ.mol-1, a gap of 7.37 -- about 3 RT, and a
    // CHANGE OF SIGN. That is the whole argument for making z0 a parameter.
    EXPECT_LT(a, -3.5f);
    EXPECT_GT(b, 2.5f);
    EXPECT_NEAR(b - a, 7.37f, 0.2f) << "in kJ.mol-1";
}

// A formula can be asked something undefined -- a division by zero, a sqrt of a
// negative -- at a position no one anticipated. That must cost the particle its
// membrane force for the step and nothing else: a NaN in a force kills the whole
// trajectory, and a check must not kill a run.
TEST(AnalyticMembrane, AnUndefinedFormulaDegradesToNoForceAndNeverToANaN)
{
    MembraneSet set;
    set.add(make("singular", "1.0/z"));

    Sample s;
    EXPECT_FALSE(set.sample(0.0f, 0.0f, 0.0f, s));
    EXPECT_EQ(set.energy(0.0f, 0.0f, 0.0f, 50.0f, -0.2f), 0.0f);
    EXPECT_EQ(set.forceVector(0.0f, 0.0f, 0.0f, 50.0f, -0.2f).norm(), 0.0f);

    // Away from the singularity it is an ordinary surface again.
    EXPECT_TRUE(set.sample(0.0f, 0.0f, 3.0f, s));
    EXPECT_TRUE(std::isfinite(s.distance));

    // And a sqrt of a negative, likewise.
    MembraneSet rooted;
    rooted.add(make("rooted", "sqrt(z - 10.0)"));
    EXPECT_FALSE(rooted.sample(0.0f, 0.0f, 0.0f, s));
    EXPECT_TRUE(std::isfinite(rooted.energy(0.0f, 0.0f, 0.0f, 50.0f, -0.2f)));
}

// One Newton pass is what makes a formula that is NOT written distance-like
// usable. x*x+y*y+z*z - R*R has |grad F| = 2r, so F/|grad F| is short by
// delta/(2R); at the headgroups of a 100 A vesicle that is 1.24 A.
TEST(AnalyticMembrane, NewtonFixesAFormulaThatIsNotWrittenDistanceLike)
{
    MembraneSet raw, refined;
    raw.add(make("implicit", "x*x + y*y + z*z - 10000.0", Z0, ALPHA, ALIP, false));
    refined.add(make("implicit", "x*x + y*y + z*z - 10000.0", Z0, ALPHA, ALIP, true));

    double worst_raw = 0.0, worst_refined = 0.0;
    for (float z = 60.0f; z <= 140.0f; z += 2.0f)
    {
        const double truth = double(z) - 100.0;
        Sample a, b;
        ASSERT_TRUE(raw.sample(0.0f, 0.0f, z, a));
        ASSERT_TRUE(refined.sample(0.0f, 0.0f, z, b));
        worst_raw = std::max(worst_raw, std::fabs(truth - a.distance));
        worst_refined = std::max(worst_refined, std::fabs(truth - b.distance));
    }

    // The uncorrected error is real and the refinement removes most of it.
    EXPECT_GT(worst_raw, 1.0) << "in A -- without this the test proves nothing";
    EXPECT_LT(worst_refined, worst_raw / 4.0) << "raw " << worst_raw << " A, refined " << worst_refined << " A";
}

// -- Main function  ----------------------------------------------------------
int main(int argc, char * argv[])
{
    ::testing::InitGoogleTest(&argc, argv);
    return RUN_ALL_TESTS();
}
