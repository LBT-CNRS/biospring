#ifndef __BIOSPRING_ELECTROSTATIC_SHARED_H__
#define __BIOSPRING_ELECTROSTATIC_SHARED_H__

// SHARED BETWEEN THE CPU AND THE GPU, on the same terms as spring_shared.h:
// this file is compiled twice, once as C++ into biospring-core and once as
// OpenCL C, prepended to biospring.cl. Both sides run the same text rather than
// two transcriptions of the same paper formula. The rules that keep it
// compilable by both toolchains are spelled out in spring_shared.h.
//
// The force AND the energy live here. The energy used to stay in
// ../energy/electrostatic.hpp, in double precision, on the argument that the
// host would recompute it from the state the device returns "exactly as it does
// for the springs". It never did: _computeEnergiesFromDeviceState reads a
// per-particle buffer that the spring, torsion and hydrogen bond kernels fill,
// and no pairwise kernel filled one -- so the GPU path reported no steric, no
// Coulomb and no hydrophobic energy at all.
//
// It is written below so that single precision is enough: the charges stay in e
// and the distance in A, and one constant carries every unit at once, exactly as
// the force module does. Nothing in it goes near a float's limits -- the old
// double-precision version multiplied 1e-28 by Avogadro's number to get back to
// a number of order 1, which is what needed the double.

/// Coulomb force module between two point charges.
///
/// @param charge1, charge2 Particle charges, in elementary charge units (e).
/// @param distance         Distance between them, in A.
/// @param dielectric       Relative dielectric constant (dimensionless).
/// @param distancedependent Non-zero makes the dielectric GROW with the
///     distance, epsilon(r) = dielectric * r with r in A (Warshel & Levitt
///     1976), instead of holding it constant. The dielectric is then a slope
///     rather than a constant, and the force picks up a factor of two: see the
///     body. ForceField::isDistanceDependentDielectric says why the model
///     wants it, with the measured effect on a hydrogen bond.
/// @param mindistance      Below this, the pair contributes nothing. It is not
///     a physical cutoff but a guard against 1/r^2 at r = 0, which two
///     particles that have landed on each other would otherwise turn into an
///     infinity that propagates through the whole step.
/// @param fourpi           4*PI, passed rather than written, so that there is
///     one definition of PI (constants.hpp) and no way for the two sides to
///     round it differently.
/// @param convert          The kJ.mol-1.A-1 -> Da.A.fs-2 conversion.
/// @return Force module along the axis between the two, in Da.A.fs-2 once
///     `convert` carries the conversion. NEGATIVE for like charges, which with
///     the caller's axis convention (neighbour minus self) makes them push
///     apart.
///
/// The caller applies the force field's coulomb scale afterwards rather than
/// folding it in here, because that is the order ForceField::compute-
/// ElectrostaticForceModule has always used and floating point is not
/// associative.
inline float biospring_electrostatic_force_module(float charge1, float charge2, float distance,
                                                  float dielectric, int distancedependent,
                                                  float mindistance,
                                                  float fourpi, float convert)
{
    if (distance < mindistance)
        return 0.0f;

    // THE FORCE IS NOT THE SAME SUBSTITUTION. With epsilon(r) = dielectric * r
    // the energy goes as 1/r^2, so -dE/dr goes as 2/r^3: putting the growing
    // dielectric into the expression below and stopping there gives HALF the
    // right answer, with every reported energy still correct. Nothing but a
    // gradient check would notice, which is what
    // test-electrostatic-energy.cpp's distance_dependent_dielectric_force_-
    // matches_its_own_gradient exists for.
    //
    // The factor applies here rather than at the call site, where the CPU used
    // to keep it, because the device has no call site of its own -- it reaches
    // this function straight from the kernel. Multiplying by two is exact in
    // binary floating point (it only moves the exponent), so moving it across
    // the coulomb scale cannot change a bit of what the CPU returned before.
    const float eps = distancedependent ? dielectric * distance : dielectric;
    const float gradient = distancedependent ? 2.0f : 1.0f;

    float force_module = -(charge1 * charge2) / (fourpi * eps * distance * distance);
    return gradient * force_module * convert;
}

/// Coulomb energy between two point charges.
///
/// @param charge1, charge2 Particle charges, in elementary charge units (e).
/// @param distance         Distance between them, in A.
/// @param dielectric       Relative dielectric constant (dimensionless).
/// @param distancedependent Non-zero makes the dielectric grow with the
///     distance, epsilon(r) = dielectric * r, so the energy goes as 1/r^2
///     rather than 1/r. Same switch as the force module above, which carries
///     the whole explanation.
/// @param mindistance      Below this the pair contributes nothing, the same
///     guard the force module applies, so the two agree about which pairs
///     exist.
/// @param convert          (q1 q2)/(4.pi.eps0.dielectric.d) -> kJ.mol-1, i.e.
///     GLOBAL_ELECTROSTATIC_ENERGY_CONVERT, the familiar 1389.35.
/// @return Energy in kJ.mol-1, POSITIVE for like charges.
inline float biospring_electrostatic_energy(float charge1, float charge2, float distance, float dielectric,
                                           int distancedependent, float mindistance, float convert)
{
    if (distance < mindistance)
        return 0.0f;
    const float eps = distancedependent ? dielectric * distance : dielectric;
    return convert * (charge1 * charge2) / (eps * distance);
}

#endif // __BIOSPRING_ELECTROSTATIC_SHARED_H__
