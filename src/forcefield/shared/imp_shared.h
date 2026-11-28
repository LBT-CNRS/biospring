#ifndef __BIOSPRING_IMP_SHARED_H__
#define __BIOSPRING_IMP_SHARED_H__

// SHARED BETWEEN THE CPU AND THE GPU, on the same terms as spring_shared.h:
// compiled twice, once as C++ into biospring-core and once as OpenCL C
// prepended to biospring.cl. The rules that keep it compilable by both
// toolchains are spelled out there.
//
// ONLY THE FLAT SINGLE MEMBRANE. IMPALA's general form allows a second
// membrane and a tube curvature for each (see ../energy/imp.hpp), and those
// need vectors -- the force is no longer along z, it points away from the tube
// axis. What is here is the case every batch run takes: the four geometry
// parameters default to 0.0 and no .msp key can change them, only MDDriver can,
// interactively, mid-run. imp.hpp tests for exactly that case and returns early,
// and this is the arithmetic of that early return.
//
// The model is a sigmoid in z alone. cz goes from -0.5 in the membrane core to
// +0.5 in bulk water, and each particle's contribution is its ACCESSIBLE
// SURFACE times an energy per unit of that surface -- which is why IMPALA
// implies --sasa and why the pairwise hydrophobic term, which has no surface in
// it, is a different model with a different column in the .ff.

/// The membrane profile at height z. -0.5 in the core, +0.5 in bulk water.
/// @param alpha 1.99 A-1, @param z0 15.75 A -- passed rather than written so
///     there is one definition, in ../energy/imp.hpp.
inline float biospring_imp_cz(float z, float alpha, float z0)
{
    return 0.5f - 1.0f / (1.0f + exp(alpha * (fabs(z) - z0)));
}

/// Its derivative, which is what the force is built from.
///
/// ONE exponential, not two, and exactly the same function. Writing
///
///     s = 1 / (1 + exp(u)),   u = alpha * (|z| - z0)
///
/// the profile above is C = 0.5 - s, and its derivative is
///
///     C' = alpha * sign(z) * s * (1 - s)
///
/// because d/dz[-1/(1+e^u)] = alpha * e^u / (1+e^u)^2 = alpha * s * (1-s).
/// Measured against the two-exponential form this replaces, over 800001
/// points from -400 to +400 A: 0 on C, and 1.766e-07 A-1 on C' -- 3.6e-07 of
/// the peak alpha/4, i.e. single-precision rounding. The pair C and C'
/// together went from 5.144 to 3.409 ns per particle, 1.51x.
///
/// It is also MORE robust than what it replaces, not less, which is the whole
/// reason the old form was written the way it was. Where exp(u) overflows to
/// infinity -- u passes 88 at |z| = 60 A, and example 051 is long enough in z
/// to get there -- s is 0 and s*(1-s) is 0, which is the right answer far
/// outside the membrane. No quotient of two infinities, so no NaN to catch
/// and nothing to spread to the trajectory. Where exp(u) underflows to 0, s
/// is 1 and s*(1-s) is 0 again. And 1 + exp(u) is never below 1, so the one
/// division here cannot divide by zero.
///
/// ONE exponential would serve BOTH C and C' -- s is the only thing either
/// needs -- but returning two numbers means a pointer parameter, and the
/// rules at the top of this file forbid one. So the pair costs two
/// exponentials rather than three; a caller that wants the last one can
/// compute s itself.
///
/// z = 0 is the one point where the sign is not defined: the profile is even,
/// so the force there is zero.
inline float biospring_imp_dcz(float z, float alpha, float z0)
{
    if (z == 0.0f)
        return 0.0f;
    float s = 1.0f / (1.0f + exp(alpha * (fabs(z) - z0)));
    return (z > 0.0f ? alpha : -alpha) * s * (1.0f - s);
}

/// IMPALA energy of one particle, in kJ.mol-1, before the force field's scale.
///
/// @param surface  Solvent-accessible surface of the particle, in A2.
/// @param transfer Its transfer energy PER UNIT of that surface, in
///     kJ.mol-1.A-2 -- the .ff's sixth column. Not to be confused with the
///     seventh, which feeds the pairwise hydrophobic term.
/// @param alip     The lipid term's own energy per unit surface,
///     -0.018 kJ.mol-1.A-2.
inline float biospring_imp_energy(float z, float surface, float transfer, float alip, float alpha, float z0)
{
    return surface * biospring_imp_cz(z, alpha, z0) * (alip - transfer);
}

/// The z component of the force, in Da.A.fs-2 once `convert` carries
/// GLOBAL_IMP_FORCE_CONVERT. The other two components are zero: a flat membrane
/// has no lateral gradient.
///
/// Note the sign. ForceField::computeIMPForceVector returns the NEGATIVE of
/// imp_force_vector, so the minus belongs to the force and not to the caller.
inline float biospring_imp_force_z(float z, float surface, float transfer, float alip, float alpha, float z0,
                                   float convert)
{
    return -surface * biospring_imp_dcz(z, alpha, z0) * (alip - transfer) * convert;
}

#endif // __BIOSPRING_IMP_SHARED_H__
