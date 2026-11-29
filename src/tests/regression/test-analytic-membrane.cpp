#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <string>
#include <utility>
#include <vector>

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


// ---------------------------------------------------------------------------
// The same formulas on the GPU
// ---------------------------------------------------------------------------
//
// A .memb file's formulas are not interpreted on the device: they are COMPILED
// into the OpenCL program at startup by Expression::emitOpenCL, which walks the
// same bytecode the evaluator above runs. Two walks of one bytecode is one
// transcription more than this project likes, and the build cannot tell whether
// they agree -- only a measurement can.
//
// So these two tests take the REAL program: the generated membrane source and
// the whole of biospring.cl, with a probe kernel appended, built exactly as
// SpringNetworkOpenCL::createBuffer builds it. They are therefore also a check
// that the kernel still compiles with membranes in it, which no other test is.
//
// They skip, rather than fail, when the build has no OpenCL or the machine has
// no device: a CPU-only build is a supported build.

#ifdef OPENCL_SUPPORT

#ifndef CL_TARGET_OPENCL_VERSION
#define CL_TARGET_OPENCL_VERSION 120
#endif
#define CL_USE_DEPRECATED_OPENCL_1_2_APIS
#define CL_SILENCE_DEPRECATION

#if defined(__clang__)
#pragma clang diagnostic push
#pragma clang diagnostic ignored "-Wdeprecated-declarations"
#endif

#if (defined(__APPLE__) || defined(__MACOSX)) && !defined(BIOSPRING_OPENCL_ICD)
#include <OpenCL/opencl.h>
#else
#include <CL/cl.h>
#endif

#include "KernelSource.h"

#include <vector>

namespace
{

// The probe kernels, appended to the program. They do nothing but call what is
// under test and write the answer out, one work item per point.
const char * const PROBE_SOURCE = R"CL(
#if BIOSPRING_MEMBRANE_COUNT > 0
__kernel void probeMembraneF(const __global float4 * pts, const int which, __global float4 * out, const uint N)
	{
	const uint tid = get_global_id(0);
	if (tid >= N) return;
	out[tid] = biospring_membrane_F(which, pts[tid].x, pts[tid].y, pts[tid].z);
	}

__kernel void probeMembraneSample(const __global float4 * pts, __global float8 * out, const uint N)
	{
	const uint tid = get_global_id(0);
	if (tid >= N) return;
	float d = 0.0f, mz0 = 0.0f, malpha = 0.0f, malip = 0.0f;
	float4 n = (float4)(0.0f, 0.0f, 0.0f, 0.0f);
	const int ok = biospring_membrane_sample(pts[tid].x, pts[tid].y, pts[tid].z,
	                                         &d, &n, &mz0, &malpha, &malip);
	float8 r;
	r.s0 = (float)ok;  r.s1 = d;      r.s2 = n.x;      r.s3 = n.y;
	r.s4 = n.z;        r.s5 = mz0;    r.s6 = malpha;   r.s7 = malip;
	out[tid] = r;
	}
#endif
)CL";

// A device, a program and a queue, or nothing.
//
// Built from the same three pieces and in the same order as
// SpringNetworkOpenCL::createBuffer: the generated membrane source first, so
// its #define reaches biospring.cl's #if, then the kernel, then the probes.
class Device
{
  public:
    bool open(const MembraneSet & set, std::string & why)
    {
        cl_uint nplatforms = 0;
        if (clGetPlatformIDs(0, nullptr, &nplatforms) != CL_SUCCESS || nplatforms == 0)
        {
            why = "no OpenCL platform";
            return false;
        }
        std::vector<cl_platform_id> platforms(nplatforms);
        clGetPlatformIDs(nplatforms, platforms.data(), nullptr);

        for (cl_platform_id p : platforms)
        {
            cl_uint ndevices = 0;
            if (clGetDeviceIDs(p, CL_DEVICE_TYPE_GPU, 0, nullptr, &ndevices) == CL_SUCCESS && ndevices > 0)
            {
                std::vector<cl_device_id> devices(ndevices);
                clGetDeviceIDs(p, CL_DEVICE_TYPE_GPU, ndevices, devices.data(), nullptr);
                _device = devices[0];
                break;
            }
        }
        if (_device == nullptr)
        {
            why = "no OpenCL GPU device";
            return false;
        }

        cl_int err = CL_SUCCESS;
        _context = clCreateContext(nullptr, 1, &_device, nullptr, nullptr, &err);
        if (err != CL_SUCCESS)
        {
            why = "clCreateContext failed";
            return false;
        }
        _queue = clCreateCommandQueue(_context, _device, 0, &err);
        if (err != CL_SUCCESS)
        {
            why = "clCreateCommandQueue failed";
            return false;
        }

        const std::string source = set.openclSource() + biospring::opencl::KERNEL_SOURCE + PROBE_SOURCE;
        const char * text = source.c_str();
        const std::size_t length = source.size();
        _program = clCreateProgramWithSource(_context, 1, &text, &length, &err);
        if (err != CL_SUCCESS)
        {
            why = "clCreateProgramWithSource failed";
            return false;
        }
        if (clBuildProgram(_program, 1, &_device, "", nullptr, nullptr) != CL_SUCCESS)
        {
            std::size_t logsize = 0;
            clGetProgramBuildInfo(_program, _device, CL_PROGRAM_BUILD_LOG, 0, nullptr, &logsize);
            std::string log(logsize, '\0');
            clGetProgramBuildInfo(_program, _device, CL_PROGRAM_BUILD_LOG, logsize, &log[0], nullptr);
            // The generated source is the part that exists nowhere on disk, so
            // a line number in the build log is unreadable without it.
            why = "the program did not build:\n" + log + "\n--- membrane source ---\n" + set.openclSource();
            return false;
        }
        return true;
    }

    ~Device()
    {
        if (_program)
            clReleaseProgram(_program);
        if (_queue)
            clReleaseCommandQueue(_queue);
        if (_context)
            clReleaseContext(_context);
    }

    // Runs one probe kernel over `points` and returns `stride` floats per point.
    std::vector<float> run(const char * kernelname, const std::vector<float> & points, std::size_t stride,
                           int which = -1)
    {
        const std::size_t n = points.size() / 4;
        cl_int err = CL_SUCCESS;
        cl_kernel kernel = clCreateKernel(_program, kernelname, &err);
        EXPECT_EQ(err, CL_SUCCESS) << "clCreateKernel(" << kernelname << ")";

        cl_mem in = clCreateBuffer(_context, CL_MEM_READ_ONLY | CL_MEM_COPY_HOST_PTR,
                                   points.size() * sizeof(float), const_cast<float *>(points.data()), &err);
        EXPECT_EQ(err, CL_SUCCESS);
        std::vector<float> out(n * stride, 0.0f);
        cl_mem buffer = clCreateBuffer(_context, CL_MEM_WRITE_ONLY, out.size() * sizeof(float), nullptr, &err);
        EXPECT_EQ(err, CL_SUCCESS);

        unsigned a = 0;
        clSetKernelArg(kernel, a++, sizeof(cl_mem), &in);
        if (which >= 0)
            clSetKernelArg(kernel, a++, sizeof(cl_int), &which);
        clSetKernelArg(kernel, a++, sizeof(cl_mem), &buffer);
        const cl_uint count = static_cast<cl_uint>(n);
        clSetKernelArg(kernel, a++, sizeof(cl_uint), &count);

        const std::size_t local = 64;
        const std::size_t global = ((n + local - 1) / local) * local;
        EXPECT_EQ(clEnqueueNDRangeKernel(_queue, kernel, 1, nullptr, &global, &local, 0, nullptr, nullptr),
                  CL_SUCCESS);
        EXPECT_EQ(clEnqueueReadBuffer(_queue, buffer, CL_TRUE, 0, out.size() * sizeof(float), out.data(), 0, nullptr,
                                      nullptr),
                  CL_SUCCESS);
        clFinish(_queue);
        clReleaseMemObject(in);
        clReleaseMemObject(buffer);
        clReleaseKernel(kernel);
        return out;
    }

  private:
    cl_device_id _device = nullptr;
    cl_context _context = nullptr;
    cl_command_queue _queue = nullptr;
    cl_program _program = nullptr;
};

// A spread of points that is not a lattice aligned with any of the formulas
// below: prime-ish steps, both signs, and the membrane band crossed many times.
std::vector<float> probePoints()
{
    std::vector<float> pts;
    for (float x = -70.0f; x <= 70.0f; x += 11.3f)
        for (float y = -70.0f; y <= 70.0f; y += 13.7f)
            for (float z = -60.0f; z <= 60.0f; z += 3.1f)
            {
                pts.push_back(x);
                pts.push_back(y);
                pts.push_back(z);
                pts.push_back(0.0f);
            }
    return pts;
}

} // namespace

// Every operator the parser knows, each in its own membrane, compared one
// formula at a time: F and its three partials, host against device.
//
// Per operator rather than in one big formula, so a failure names the operator
// instead of the sum. One program carries them all -- the probe takes the
// membrane index, which is what the generated dispatcher switches on.
TEST(AnalyticMembrane, HostAndDeviceAgreeOnEveryOperator)
{
    // Chosen so each one actually exercises its operator somewhere in the
    // volume probed below, and so none is undefined anywhere in it: log and
    // sqrt take an argument that cannot reach zero, and the division's
    // denominator cannot either.
    //
    // `exact` says whether the operator is pure IEEE arithmetic. Where it is,
    // the two sides must agree TO THE BIT: they perform the same operations on
    // the same floats in the same order, and IEEE 754 makes that reproducible
    // -- so a difference of one ulp means the emitter reordered something, and
    // a tolerance would hide it. Where a library function is involved, OpenCL
    // specifies the device's accuracy in ulps rather than in bits (4 for exp
    // and log, 3 for sin and cos, 5 for tanh, 16 for pow) and there is nothing
    // to be exact about.
    struct Case
    {
        const char * name;
        const char * formula;
        bool exact;
    };
    const std::vector<Case> formulas = {
        {"add", "z + 3.5", true},
        {"sub", "z - x", true},
        {"mul", "0.01*x*y + z", true},
        {"div", "z + 100.0/(x*x + 50.0)", true},
        {"neg", "-z + 2.0", true},
        {"abs", "abs(z) - 20.0", true},
        {"min", "min(z + 10.0, 0.5*z)", true},
        {"max", "max(z - 10.0, -0.5*z)", true},
        {"pi", "z + pi*0.5", true},
        {"pow", "z + 0.001*(x^2) - 1e-6*(y^3)", false},
        {"exp", "z - 2.4 + 46.0*exp(-(x*x + y*y)/5431.69)", false},
        {"log", "z + 2.0*log(x*x + y*y + 10.0)", false},
        {"sqrt", "sqrt(x*x + y*y + z*z + 1.0) - 40.0", false},
        {"sin", "z + 4.0*sin(x/20.0)", false},
        {"cos", "z + 4.0*cos(y/20.0)", false},
        {"tanh", "z + 6.0*tanh(x/30.0)", false},
    };

    MembraneSet set;
    for (const Case & f : formulas)
        set.add(make(f.name, f.formula));

    Device device;
    std::string why;
    if (!device.open(set, why))
    {
        if (why.find("did not build") != std::string::npos)
            FAIL() << why;
        GTEST_SKIP() << why;
    }

    const std::vector<float> pts = probePoints();
    const std::size_t n = pts.size() / 4;

    double worstvalue = 0.0, worstgradient = 0.0;
    std::string worstat;
    unsigned exactoperators = 0;

    for (std::size_t i = 0; i < formulas.size(); i++)
    {
        const std::vector<float> got = device.run("probeMembraneF", pts, 4, static_cast<int>(i));
        double wv = 0.0, wg = 0.0;
        for (std::size_t p = 0; p < n; p++)
        {
            const float x = pts[4 * p], y = pts[4 * p + 1], z = pts[4 * p + 2];
            float v = 0.0f, dx = 0.0f, dy = 0.0f, dz = 0.0f;
            ASSERT_TRUE(set.at(i).surface.valueAndGradient(x, y, z, v, dx, dy, dz))
                << formulas[i].name << " is undefined on the host at " << x << " " << y << " " << z;
            // Relative on the value, because |F| runs to 100 A on some of these
            // and an absolute bar would mean something different on each;
            // absolute on the partials, which are all of order 1.
            const double scale = std::max(1.0, std::fabs(static_cast<double>(v)));
            wv = std::max(wv, std::fabs(static_cast<double>(got[4 * p]) - v) / scale);
            wg = std::max(wg, std::fabs(static_cast<double>(got[4 * p + 1]) - dx));
            wg = std::max(wg, std::fabs(static_cast<double>(got[4 * p + 2]) - dy));
            wg = std::max(wg, std::fabs(static_cast<double>(got[4 * p + 3]) - dz));
        }
        std::cout << "  " << formulas[i].name << (formulas[i].exact ? " (exact)" : " (library)") << ": value " << wv
                  << " relative, gradient " << wg << std::endl;

        if (formulas[i].exact)
        {
            // Not a tolerance. Bit equality, which is what IEEE 754 owes two
            // engines running the same arithmetic in the same order.
            EXPECT_EQ(wv, 0.0) << formulas[i].name << ": the emitted arithmetic is not the evaluator's arithmetic";
            EXPECT_EQ(wg, 0.0) << formulas[i].name << ": the emitted gradient is not the evaluator's gradient";
            exactoperators++;
            continue;
        }
        if (wv > worstvalue)
        {
            worstvalue = wv;
            worstat = formulas[i].name;
        }
        worstgradient = std::max(worstgradient, wg);
    }

    std::cout << exactoperators << " operators bit-identical over " << n << " points; worst over the library ones: "
              << "value " << worstvalue << " relative (" << worstat << "), gradient " << worstgradient << std::endl;

    // Measured on an Apple M4 Max: 3.81e-06 on exp, 1.91e-06 on log, 4.77e-07
    // on tanh, 2.38e-07 on sin and cos, 0 on sqrt and pow, and 5.96e-08 on the
    // worst partial. The bar is 10x the worst of those, because another
    // device's library is allowed to be a few ulps away from this one's and
    // still be a conforming device -- what is NOT allowed is a different
    // function, which is three orders above this.
    //
    // Note where the relative figure comes from: `z - 2.4 + 46*exp(...)` has a
    // 46 A term cancelling against z, so one ulp of the intermediate is a
    // larger relative error on the result than on the exponential itself.
    EXPECT_LT(worstvalue, 4.0e-5) << "the emitted code is not computing the same function";
    EXPECT_LT(worstgradient, 1.0e-6) << "the emitted gradient is not the same gradient";
}

// The composed sampler: nearest mid-surface, the Newton passes, and the three
// profile parameters as formulas. MembraneSet::sample against biospring.cl's
// biospring_membrane_sample, which is the code the impala kernel actually runs.
TEST(AnalyticMembrane, HostAndDeviceAgreeOnTheComposedSample)
{
    MembraneSet set;
    // The measured T4SS inner-membrane funnel, with a half thickness that
    // VARIES along it -- the case no compiled constant can express.
    Membrane funnel = make("funnel", "z - 2.4 + 46.0*exp(-(x*x + y*y)/5431.69)");
    funnel.halfthickness = Expression::parse("12.0 + 3.75*exp(-(x*x + y*y)/1600.0)", "test, funnel z0");
    set.add(funnel);
    // A second membrane, so the nearest-of-two composition is exercised, and a
    // third written NOT distance-like, so two refinement passes run.
    set.add(make("plane", "z - 55.0"));
    Membrane quadric = make("quadric", "x*x + y*y + (z + 90.0)*(z + 90.0) - 2500.0");
    quadric.newton = 2;
    set.add(quadric);

    Device device;
    std::string why;
    if (!device.open(set, why))
    {
        if (why.find("did not build") != std::string::npos)
            FAIL() << why;
        GTEST_SKIP() << why;
    }

    const std::vector<float> pts = probePoints();
    const std::size_t n = pts.size() / 4;
    const std::vector<float> got = device.run("probeMembraneSample", pts, 8);

    double worstd = 0.0, worstn = 0.0, worstz0 = 0.0;
    unsigned disagreements = 0, sampled = 0;

    for (std::size_t p = 0; p < n; p++)
    {
        const float x = pts[4 * p], y = pts[4 * p + 1], z = pts[4 * p + 2];
        Sample s;
        const bool hostok = set.sample(x, y, z, s);
        const bool deviceok = got[8 * p] != 0.0f;
        if (hostok != deviceok)
        {
            disagreements++;
            continue;
        }
        if (!hostok)
            continue;
        sampled++;
        worstd = std::max(worstd, std::fabs(static_cast<double>(got[8 * p + 1]) - s.distance));
        worstn = std::max(worstn, std::fabs(static_cast<double>(got[8 * p + 2]) - s.normal.getX()));
        worstn = std::max(worstn, std::fabs(static_cast<double>(got[8 * p + 3]) - s.normal.getY()));
        worstn = std::max(worstn, std::fabs(static_cast<double>(got[8 * p + 4]) - s.normal.getZ()));
        worstz0 = std::max(worstz0, std::fabs(static_cast<double>(got[8 * p + 5]) - s.halfthickness));
        EXPECT_FLOAT_EQ(got[8 * p + 6], s.alpha);
        EXPECT_FLOAT_EQ(got[8 * p + 7], s.alip);
    }

    std::cout << sampled << " points sampled, worst |dd| = " << worstd << " A, worst normal component " << worstn
              << ", worst dz0 = " << worstz0 << " A, " << disagreements << " accept/reject disagreements"
              << std::endl;

    // The accept/reject decision must be the same on both sides: a point the
    // host gives no force must get none on the device either, or the two
    // engines are running different systems rather than the same one at
    // different precision.
    EXPECT_EQ(disagreements, 0u);
    EXPECT_GT(sampled, n / 2) << "the probe volume barely reaches these membranes";
    // Bars at 10x the measurement, for the same reason as above. Measured on an
    // Apple M4 Max over 5577 points: 7.63e-06 A on the distance, 1.19e-07 on a
    // normal component, 9.54e-07 A on the half thickness, and alpha and alip
    // bit-identical.
    //
    // The distance is the one quantity the Newton pass amplifies -- it adds
    // F/|grad F| taken at a foot point the two sides place a few ulps apart --
    // and 7.63e-06 A is still four orders inside the 0.0310 A that the pass
    // itself leaves between the foot point and the surface. The geometry's own
    // error dwarfs the engines' disagreement about it.
    EXPECT_LT(worstd, 1.0e-4);
    EXPECT_LT(worstn, 1.0e-6);
    EXPECT_LT(worstz0, 1.0e-5);
}

// WHERE A FORMULA BREAKS DOWN, both engines must break down at the same points.
//
// This is the half of parity that an agreement test on well-behaved formulas
// cannot reach. A division by zero, a sqrt of a negative, a stationary point of
// F, a half thickness that goes negative: each is a point where the term
// degrades to no force, and if the two engines disagree about WHICH points
// those are, then a run that is stable on one backend is a run that pushes a
// particle on the other. The host says so once, by name, and then degrades;
// the device has nowhere to say it and degrades silently -- but it must degrade
// in the same places.
TEST(AnalyticMembrane, HostAndDeviceRefuseTheSamePoints)
{
    // ONE MEMBRANE PER PROGRAM, deliberately. Put these in one set and the
    // nearest-of-N composition rescues almost every point from whichever
    // membrane failed there -- measured, 995 of 1000 -- and the test then
    // checks the composition rather than the refusal. Alone, each formula's
    // own degenerate region is the only answer available.
    struct Case
    {
        const char * name;
        const char * surface;
        const char * z0;
    };
    const std::vector<Case> cases = {
        {"divzero", "1.0/z", "15.75"},
        {"sqrtneg", "sqrt(z - 10.0)", "15.75"},
        {"logneg", "log(z)", "15.75"},
        // A stationary point of F: grad F = 0 at the origin, so there is no
        // surface direction there and no force to apply.
        {"stationary", "x*x + y*y + z*z", "15.75"},
        // F is perfectly good here; it is the HALF THICKNESS that disqualifies
        // the membrane, wherever z <= 0.
        {"negativez0", "z - 30.0", "z"},
    };

    // Built to LAND on the pathologies: exact zeros on each axis, the origin
    // itself, and the sqrt and log thresholds.
    std::vector<float> pts;
    const std::vector<float> axis = {-30.0f, -10.0f, -1.0f, -0.5f, 0.0f, 0.5f, 1.0f, 10.0f, 10.5f, 30.0f};
    for (float x : axis)
        for (float y : axis)
            for (float z : axis)
            {
                pts.push_back(x);
                pts.push_back(y);
                pts.push_back(z);
                pts.push_back(0.0f);
            }
    const std::size_t n = pts.size() / 4;

    unsigned totaldisagreements = 0;
    bool ran = false;

    for (const Case & c : cases)
    {
        MembraneSet set;
        Membrane m = make(c.name, c.surface);
        m.halfthickness = Expression::parse(c.z0, std::string("test, ") + c.name + " z0");
        set.add(m);

        Device device;
        std::string why;
        if (!device.open(set, why))
        {
            if (why.find("did not build") != std::string::npos)
                FAIL() << c.name << ": " << why;
            GTEST_SKIP() << why;
        }
        ran = true;

        const std::vector<float> got = device.run("probeMembraneSample", pts, 8);
        unsigned disagreements = 0, refused = 0, accepted = 0;
        double worstd = 0.0;
        for (std::size_t p = 0; p < n; p++)
        {
            const float x = pts[4 * p], y = pts[4 * p + 1], z = pts[4 * p + 2];
            Sample s;
            const bool hostok = set.sample(x, y, z, s);
            const bool deviceok = got[8 * p] != 0.0f;
            if (hostok != deviceok)
            {
                if (disagreements < 3)
                    std::cout << "    " << c.name << " disagrees at (" << x << ", " << y << ", " << z << "): host "
                              << (hostok ? "accepts" : "refuses") << ", device "
                              << (deviceok ? "accepts" : "refuses") << std::endl;
                disagreements++;
                continue;
            }
            if (!hostok)
            {
                refused++;
                continue;
            }
            accepted++;
            worstd = std::max(worstd, std::fabs(static_cast<double>(got[8 * p + 1]) - s.distance));
            // And never a NaN on either side, which is what a degraded point
            // exists to avoid: a NaN does not stay in one particle, it spreads
            // through the next integration step into the whole network.
            EXPECT_TRUE(std::isfinite(got[8 * p + 1])) << c.name << " device distance at " << x << " " << y << " " << z;
            EXPECT_TRUE(std::isfinite(s.distance)) << c.name << " host distance at " << x << " " << y << " " << z;
        }

        std::cout << "  " << c.name << ": " << refused << " refused by both, " << accepted << " accepted by both, "
                  << disagreements << " disagreements, worst |dd| = " << worstd << " A" << std::endl;

        EXPECT_EQ(disagreements, 0u) << c.name;
        // Each formula must actually break down somewhere in this volume, and
        // must also work somewhere: a membrane that is refused everywhere would
        // pass a parity test while testing nothing.
        EXPECT_GT(refused, 0u) << c.name << " is not degenerate anywhere here";
        EXPECT_GT(accepted, 0u) << c.name << " is refused everywhere here";
        EXPECT_LT(worstd, 1.0e-4) << c.name;
        totaldisagreements += disagreements;
    }

    if (ran)
        std::cout << cases.size() << " degenerate formulas x " << n << " points: " << totaldisagreements
                  << " accept/reject disagreements" << std::endl;
}

// A formula as deep as the machine allows, compiled.
//
// The parser caps the evaluation stack at Expression::MAX_STACK and refuses
// anything deeper AT PARSE TIME. The emitter turns each of those slots into a
// float4 local, so a formula the host accepts must also be a program the device
// builds -- otherwise the two engines accept different FILES, and the run fails
// at startup on one backend only.
TEST(AnalyticMembrane, TheDeepestFormulaTheHostAcceptsAlsoCompiles)
{
    // x + (x + (x + ... )) -- the left operand of every + stays on the stack
    // while its right side is parsed, so the depth grows with the nesting.
    std::string formula = "z";
    for (int i = 0; i < 13; i++)
        formula = "x + (" + formula + ")";

    MembraneSet set;
    set.add(make("deep", formula));
    const std::size_t depth = set.at(0).surface.depth();
    std::cout << "  depth " << depth << " of " << Expression::MAX_STACK << ", " << set.at(0).surface.size()
              << " instructions" << std::endl;
    EXPECT_GE(depth, 13u) << "the formula is not deep enough for this test to mean anything";
    EXPECT_LE(depth, Expression::MAX_STACK);

    Device device;
    std::string why;
    if (!device.open(set, why))
    {
        if (why.find("did not build") != std::string::npos)
            FAIL() << why;
        GTEST_SKIP() << why;
    }

    // 13 x's and one z, so F = 13x + z and the gradient is exactly (13, 0, 1).
    // Pure additions: bit-identical, and anything else is the emitter losing a
    // stack slot.
    const std::vector<float> pts = probePoints();
    const std::size_t n = pts.size() / 4;
    const std::vector<float> got = device.run("probeMembraneF", pts, 4, 0);
    for (std::size_t p = 0; p < n; p++)
    {
        const float x = pts[4 * p], y = pts[4 * p + 1], z = pts[4 * p + 2];
        float v = 0.0f, dx = 0.0f, dy = 0.0f, dz = 0.0f;
        ASSERT_TRUE(set.at(0).surface.valueAndGradient(x, y, z, v, dx, dy, dz));
        ASSERT_FLOAT_EQ(dx, 13.0f);
        ASSERT_EQ(got[4 * p], v);
        ASSERT_EQ(got[4 * p + 1], dx);
        ASSERT_EQ(got[4 * p + 2], dy);
        ASSERT_EQ(got[4 * p + 3], dz);
    }
}

#if defined(__clang__)
#pragma clang diagnostic pop
#endif

#endif // OPENCL_SUPPORT

// The generated source is the only thing the device ever sees of a .memb file,
// and it is generated whether or not there are membranes: with none it is a
// single #define that selects the flat kernel, which is what keeps biospring.cl
// compiling for every run that has no impala.path.
TEST(AnalyticMembrane, GeneratedSourceAlwaysDeclaresTheCount)
{
    MembraneSet empty;
    const std::string none = empty.openclSource();
    EXPECT_NE(none.find("#define BIOSPRING_MEMBRANE_COUNT 0"), std::string::npos);
    // Nothing else: every dispatcher in biospring.cl is behind the count.
    EXPECT_EQ(none.find("biospring_membrane_F("), std::string::npos);

    MembraneSet set;
    set.add(make("inner", "z + 20.0"));
    set.add(make("outer", "z - 20.0", 12.0f, ALPHA, ALIP, 3));
    const std::string two = set.openclSource();
    EXPECT_NE(two.find("#define BIOSPRING_MEMBRANE_COUNT 2"), std::string::npos);
    // The five dispatchers biospring_membrane_sample calls, by name. A missing
    // one is a link error on the device, inside a program built at run time:
    // that failure arrives as a build log, not as a test.
    for (const char * name : {"biospring_membrane_F(", "biospring_membrane_z0(", "biospring_membrane_alpha(",
                              "biospring_membrane_alip(", "biospring_membrane_newton("})
        EXPECT_NE(two.find(name), std::string::npos) << name;
    // newton is a count, and it is the second membrane's 3 that has to survive
    // the trip: a pass count silently reset to 1 is a force that is not a
    // gradient, which is exactly what the pass is there to fix.
    EXPECT_NE(two.find("case 1: return 3;"), std::string::npos);
    // Every float literal carries the f suffix, or a device without doubles
    // refuses the program.
    EXPECT_EQ(two.find("20.0,"), std::string::npos);
}

// -- Main function  ----------------------------------------------------------
int main(int argc, char * argv[])
{
    ::testing::InitGoogleTest(&argc, argv);
    return RUN_ALL_TESTS();
}
