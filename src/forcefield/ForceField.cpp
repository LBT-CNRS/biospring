#include "ForceField.h"
#include "forcefield/membrane/MembraneSet.h"
#include "constants.hpp"
#include "energy.hpp"

#include <iostream>
#include <math.h>

namespace biospring
{
namespace forcefield
{

// ======================================================================================
// Steric energy and force.
float ForceField::computeStericEnergy(float, float, float, float, float) const
{
    return 0.0;
}

float ForceField::computeStericForceModule(float, float, float, float, float) const
{
    return 0.0;
}

// ======================================================================================
// Electrostatic energy and force.


// ======================================================================================
// Spring energy and force.
// ======================================================================================
// IMP energy and force.

/// True when a .memb file gave this force field analytic membranes. The flat
/// single membrane is what an empty impala.path means, so this is also the
/// test for "the geometry came from a file rather than from the defaults".
bool ForceField::hasAnalyticMembranes() const { return _membranes != nullptr && !_membranes->empty(); }

/// @brief Compute IMPALA energy (double membrane version).
/// @link https://doi.org/10.3390/membranes13030362
/// @details See @ref imp_energy function for more informations.
/// @callergraph @callgraph
/// @param x x coordinate
/// @param y y coordinate
/// @param z z coordinate
/// @param surface Solvent accessible surface of the particle
/// @param transfer Transfer energy of the particle
/// @return Return IMPALA energy of the particle in kJ.mol-1
float ForceField::computeIMPEnergy(float x, float y, float z, float surface, float transfer) const
{
    // The analytic membranes a .memb file declared, when it declared any.
    // They compose by the NEAREST mid-surface and each carries its own z0,
    // alpha and alip, so the four offset/curvature parameters below play no
    // part at all -- see ForceField::getMembranes.
    if (hasAnalyticMembranes())
        return _impscale * _membranes->energy(x, y, z, surface, transfer);

    return _impscale * imp_energy(x, y, z, 
                                  surface, transfer, 
                                  _impuppermebraneoffset, _implowermembraneoffset, 
                                  _uppermembtubecurv, _lowermembtubecurv);
}

/// @brief Compute IMPALA force module (double membrane version)
/// @link https://doi.org/10.3390/ membranes13030362
/// @details See @ref imp_force_vector function for more informations.
/// @callergraph @callgraph
/// @param x x coordinate
/// @param y y coordinate
/// @param z z coordinate
/// @param surface Solvent accessible surface of the particle
/// @param transfer Transfer energy of the particle
/// @return IMPALA force vector of the particle in Da.A.fs-2
Vector3f ForceField::computeIMPForceVector(float x, float y, float z, float surface, float transfer) const
{
    // MembraneSet::forceVector ALREADY carries the minus of -dE/dd and the
    // kJ.mol-1.A-1 -> Da.A.fs-2 conversion, which is why this branch does not
    // negate what it gets and the one below does. Said out loud because a sign
    // lost here is a membrane that EXPELS what it should hold, and the run
    // still looks perfectly healthy.
    if (hasAnalyticMembranes())
        return _membranes->forceVector(x, y, z, surface, transfer) * _impscale;

    return -imp_force_vector(x, y, z,
                             surface, transfer,
                             _impuppermebraneoffset, _implowermembraneoffset, 
                             _uppermembtubecurv, _lowermembtubecurv) * _impscale;
}

// ======================================================================================
// Hydrophobicity energy and force.


// ======================================================================================
// Hydrogen-bond energy and force (Morse potential, donor-acceptor heavy atoms only).


// ======================================================================================
// Electrostatic field energy.

float ForceField::computeElectrostaticFieldEnergy(float potential, float charge) const
{
    return _forcefieldscale * electrostatic_field_energy(potential, charge);
}

// ======================================================================================
// Other methods.
void ForceField::addPropertiesFromName(const std::string name, const biospring::spn::ParticleProperty & pp)
{
    _propertiesfromname.insert(propertiesmap::value_type(name, pp));
}

biospring::spn::ParticleProperty ForceField::getPropertiesFromName(const std::string & name) const
{
    const auto it = _propertiesfromname.find(name);
    if (it != _propertiesfromname.end())
        return biospring::spn::ParticleProperty(it->second);
    return biospring::spn::ParticleProperty();
}

void ForceField::print()
{
    for (propertiesmap::const_iterator it = _propertiesfromname.begin(); it != _propertiesfromname.end(); ++it)
    {
        std::cout << it->first << " " << it->second.getCharge() << " " << it->second.getRadius() << " "
                  << it->second.getEpsilon() << " " << it->second.getMass() << " "
                  << it->second.getTransferEnergyByAccessibleSurface() << " " << std::endl;
    }
    std::cout << std::endl;
}

} // namespace forcefield
} // namespace biospring