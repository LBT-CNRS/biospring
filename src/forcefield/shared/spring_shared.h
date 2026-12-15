#ifndef __BIOSPRING_SPRING_SHARED_H__
#define __BIOSPRING_SPRING_SHARED_H__

// SHARED BETWEEN THE CPU AND THE GPU. This file is compiled twice: once as C++
// as part of biospring-core, and once as OpenCL C, prepended to biospring.cl
// when the kernel source is embedded. Both sides therefore run the same text,
// not two transcriptions of the same paper formula.
//
// That distinction is not academic. The OpenCL spring kernel used to carry its
// own copy of this expression and was passed only the unit conversion, never
// the force field's spring scale; with spring.scale = 25 the GPU pulled 25
// times too weakly, and nothing in the build could notice.
//
// The rules that keep this file compilable by both toolchains:
//   - no namespaces, no classes, no templates, no references;
//   - no #include, and nothing from the C or C++ standard library;
//   - scalars in, scalar out -- vector types and memory layout differ between
//     the two sides and stay on their own side of the line;
//   - float literals carry the f suffix, so nothing is silently promoted to
//     double (which an OpenCL device is not required to support at all);
//   - names carry a biospring_ prefix, since there is no namespace to put
//     them in.
//
// Anything that needs a physical constant takes it as a PARAMETER rather than
// reading a global. The host owns the constants and passes them down, so there
// is exactly one definition of each and no way for the two sides to disagree.

/// Spring energy, unscaled, for E = 0.5.k.dr^2.
/// @param distance    Distance between the two particles, in A.
/// @param stiffness   Spring constant, in kJ.mol-1.A-2.
/// @param equilibrium Rest length, in A.
/// @return Energy in kJ.mol-1, before the force field's spring scale.
inline float biospring_spring_energy(float distance, float stiffness, float equilibrium)
{
    float displacement = distance - equilibrium;
    return 0.5f * stiffness * displacement * displacement;
}

/// Spring force module, the derivative of the above.
/// @param scale Everything the caller wants folded in: the force field's
///     spring scale times the kJ.mol-1.A-1 -> Da.A.fs-2 conversion. Passing it
///     rather than reading a constant is what keeps the CPU and the GPU from
///     drifting apart.
/// @return Force module along the axis, in Da.A.fs-2 once scale carries the
///     conversion.
inline float biospring_spring_force_module(float distance, float stiffness, float equilibrium, float scale)
{
    // Kept in this order -- the raw module first, the scale last -- because
    // that is the order the CPU used before this file existed, and floating
    // point is not associative.
    float force_module = stiffness * (distance - equilibrium);
    return force_module * scale;
}

/// Morse energy, unscaled, for E = De.(1 - exp(-alpha.dr))^2.
///
/// WHY A SECOND LAW AT ALL. A harmonic spring cannot break: the further it is
/// stretched the harder it pulls, for ever. That is why a reaction has to
/// REMOVE one to break a bond, and removing it is what costs. Today the rest
/// length is first dragged outward until the pair clears its own steric
/// contact -- the protection that keeps a released pair from meeting the full
/// wall of its own neighbour in one step -- and the spring is then deleted.
/// Both halves leak, and both were measured against a reaction.enable = 0
/// control on 1QRA's hydrolysis: the drag pumps +1906 kJ.mol-1 of strain and
/// +1446 of heat into a structure that resists it, and the deletion throws
/// away the 256.74 kJ.mol-1 still stored at release.
///
/// A Morse well leaks neither. It IS the harmonic law at the bottom and
/// flattens to De when stretched, so the bond breaks by being PULLED: no drag,
/// no deletion, and -- because the term stays in the list -- the pair stays
/// excluded from the non-bonded, so no wall is met either. The cost of
/// breaking is bounded by De and declared.
///
/// This is the route IFF-R takes (Nat. Commun. 2024): the harmonic bond term is
/// replaced by a Morse fitted to the harmonic near equilibrium and to the
/// dissociation energy, with nothing else in the force field touched.
///
/// THE SECOND MORSE IN THIS TREE, AND WHY IT IS NOT SHARED WITH THE FIRST. The
/// hydrogen-bond term is a Morse well too, and hbond_shared.h already writes
/// this very expression -- biospring_hbond_core_repulsion_energy is De(1-u)^2
/// to the character. They are kept apart for two reasons, and a test ties them
/// together so the pair cannot drift.
///   - They differ in WHERE THEIR ZERO IS, and each needs its own. A bond term
///     must read zero at rest, because a spring that a reaction converts must
///     not jump in energy at the moment of conversion; a hydrogen bond must
///     read zero at infinity, because a bond that has not formed costs nothing.
///     The two differ by the constant De.
///   - The hbond version reaches De(1-u)^2 as (De(1-u)^2 - De) + De, which in
///     floating point is NOT the same number, and energies validated to the
///     second decimal are booked against it.
/// MorseAgreesWithTheHydrogenBondWell is the lock: if either expression is ever
/// edited, that test fails.
///
/// @param distance     Distance between the two particles, in A.
/// @param dissociation Well depth De, in kJ.mol-1: what it costs to pull the
///     pair from the bottom of the well to infinity.
/// @param alpha        Well width, in A-1. The harmonic stiffness it replaces
///     is k = 2.De.alpha^2, so alpha = sqrt(k/(2.De)) reproduces the SAME
///     curvature at the minimum and the two laws are indistinguishable for
///     small displacements. Passed rather than derived here, because the host
///     computes it once per spring and both sides must use the same number.
/// @param equilibrium  Rest length, in A.
/// @return Energy in kJ.mol-1, before the force field's spring scale. Zero at
///     equilibrium, De at infinite separation.
inline float biospring_morse_energy(float distance, float dissociation, float alpha, float equilibrium)
{
    float well = 1.0f - exp(-alpha * (distance - equilibrium));
    return dissociation * well * well;
}

/// Morse force module, the derivative of the above, in the SAME sign convention
/// as biospring_spring_force_module: positive when stretched, so a stretched
/// bond pulls its two atoms together.
///
/// For a small displacement this reduces to k.dr exactly, with k = 2.De.alpha^2
/// -- which is the point of fitting alpha that way, and is what
/// MorseMatchesHarmonicNearEquilibrium checks.
///
/// @param scale Everything the caller wants folded in, as above: the force
///     field's spring scale times the kJ.mol-1.A-1 -> Da.A.fs-2 conversion.
inline float biospring_morse_force_module(float distance, float dissociation, float alpha, float equilibrium,
                                          float scale)
{
    float decay = exp(-alpha * (distance - equilibrium));
    float force_module = 2.0f * dissociation * alpha * decay * (1.0f - decay);
    return force_module * scale;
}

/// The alpha that makes a Morse well of depth De carry the curvature of a
/// harmonic spring of stiffness k: from k = 2.De.alpha^2.
///
/// A De of zero means "no Morse", and returns zero rather than dividing by it:
/// the caller treats a zero alpha as "stay harmonic".
inline float biospring_morse_alpha(float stiffness, float dissociation)
{
    return dissociation > 0.0f ? sqrt(stiffness / (2.0f * dissociation)) : 0.0f;
}

#endif // __BIOSPRING_SPRING_SHARED_H__
