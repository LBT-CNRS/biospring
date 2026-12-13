#ifndef __HYDROGENBOND_ENERGY_HPP__
#define __HYDROGENBOND_ENERGY_HPP__

#include <cmath>

#include "../constants.hpp"
#include "../shared/hbond_shared.h"

namespace biospring
{
namespace forcefield
{

// Morse potential between a donor and an acceptor heavy atom (no explicit
// hydrogen: distance only, no donor-H...acceptor angle). Parameters derived
// from the hydrogen-bond stretching mode reported in vibrational
// spectroscopy literature (~100-200 cm-1 for a moderate N-H...O=C bond,
// reduced mass of a N...O pair), not fit ad hoc:
//   De ~ 16.7 kJ.mol-1 (4 kcal.mol-1, typical backbone H-bond well depth)
//   re ~ 2.9 A (standard N...O distance for a backbone H-bond)
//   a  ~ 1.34 A-1 (from k = 2*De*a^2 with k ~ 60 kJ.mol-1.A-2, itself from
//        the ~150 cm-1 stretching frequency above)
// giving a practical range (<1% of De left) of ~7 A -- this sets the
// --hbond grid's cell size, not the long-range cutoff used for Coulomb.

/// @param distance Donor-acceptor heavy-atom distance, in Angstrom (A).
/// @param wellDepth Morse well depth De, in kJ.mol-1 (already molar).
/// @param equilibrium Equilibrium distance re, in Angstrom (A).
/// @param width Morse width parameter a, in A-1.
/// @return Hydrogen-bond energy, in kJ.mol-1 (0 at distance -> infinity, -De
///     at distance == equilibrium).
inline float hydrogen_bond_energy(float distance, float wellDepth, float equilibrium, float width)
{
    return biospring_hbond_energy(distance, wellDepth, equilibrium, width);
}

/// The core repulsion's energy, measured from its cutoff rather than from
/// infinity. See biospring_hbond_core_repulsion_energy for why.
/// @return Energy in kJ.mol-1, zero at equilibrium and positive below it.
inline float hydrogen_bond_core_repulsion_energy(float distance, float wellDepth, float equilibrium,
                                                 float width)
{
    return biospring_hbond_core_repulsion_energy(distance, wellDepth, equilibrium, width);
}

/// @return dV/dr, i.e. the force module in the "self -> neighbor" convention
///     used throughout (positive = attractive), in kJ.mol-1.A-1. Multiply by
///     GLOBAL_SPRING_FORCE_CONVERT to use as a mechanical force module: the
///     well depth is already molar (kJ.mol-1), same convention as spring
///     stiffness and steric epsilon.
inline float hydrogen_bond_force_module(float distance, float wellDepth, float equilibrium, float width)
{
    return biospring_hbond_force_module(distance, wellDepth, equilibrium, width,
                                        static_cast<float>(GLOBAL_SPRING_FORCE_CONVERT));
}

// ---- Angular weight -----------------------------------------------------
//
// A hydrogen bond is directional, and a distance-only Morse is not: on a
// B-DNA duplex it happily pairs two stacked same-strand groups sitting 2.75 A
// apart, closer to each other than to their real Watson-Crick partners at
// 2.90 and 2.94 A. Without an explicit hydrogen the direction still exists,
// carried by the donor's ANTECEDENT: the heavy atom it hangs off. The
// antecedent->donor vector stands in for where the H (or the lone pair)
// points, and how far the acceptor sits off that direction is what weights
// the well.
//
// w = max(cos(theta), 0)^2, theta the angle at the donor between
// (donor - antecedent) and (acceptor - donor). Measured over 48 real
// Watson-Crick bonds it runs 0.036 to 0.48, median 0.25; the stacked pair
// above gets 0.003. It does not need to separate them on its own -- donor
// and acceptor capacities let the parasitic pair form alongside the real one
// instead of starving it -- it only has to make it weigh nothing, and 0.003
// against 0.25 does.
//
// Clamped at zero rather than squared through: an acceptor BEHIND the donor
// (theta > 90 deg) is not a weak hydrogen bond, it is not one at all, and
// cos^2 alone would revive it.

/// @param cos_theta Cosine of the angle at the donor.
/// @return Dimensionless weight in [0, 1].
inline float hydrogen_bond_angular_factor(float cos_theta)
{
    return biospring_hbond_angular_factor(cos_theta);
}

/// d(weight)/d(cos theta), for the force.
inline float hydrogen_bond_angular_derivative(float cos_theta)
{
    return biospring_hbond_angular_derivative(cos_theta);
}

// The isostericity reduction's three scalars. The shape, the measurement behind
// the centres and the width scan are all in forcefield/shared/hbond_shared.h;
// the geometry that feeds them is in SpringNetwork::isostericityFactor, because
// it needs four third-party positions and a vector type this header is shared
// with OpenCL C to avoid.

/// One Gaussian acceptance. @param width in the same unit as value and centre.
inline float isostericity_gaussian(float value, float centre, float width)
{
    return biospring_isostericity_gaussian(value, centre, width);
}

/// d(acceptance)/d(value), per unit of that value.
inline float isostericity_gaussian_derivative(float value, float centre, float width)
{
    return biospring_isostericity_gaussian_derivative(value, centre, width);
}

/// The product of the three, for a caller that already has the geometry.
/// @param lambda_i,lambda_j in DEGREES.
inline float isostericity_factor(float distance, float lambda_i, float lambda_j, float distance_centre,
                                 float lambda_centre, float distance_width, float lambda_width)
{
    return biospring_hbond_isostericity_factor(distance, lambda_i, lambda_j, distance_centre, lambda_centre,
                                               distance_width, lambda_width);
}

} // namespace forcefield
} // namespace biospring

#endif // __HYDROGENBOND_ENERGY_HPP__
