#include "Spring.h"

#include "Vector3f.h"

namespace biospring
{
namespace spn
{

const float Spring::DEFAULT_EQUILIBRIUM = 1.0;
const float Spring::DEFAULT_STIFFNESS = 1.0;

void Spring::applyForceToParticle(const biospring::forcefield::ForceField & ff)
{
    const Vector3f force = computeForce(ff);
    _p1.addForce(force);
    _p2.addForce(-force);
}

Vector3f Spring::computeForce(const biospring::forcefield::ForceField & ff, bool ignoreDynamicState)
{
    _energy = 0.0f;

    if ((_p1.isRigid() && _p2.isRigid()) || (!ignoreDynamicState && !_p1.isDynamic() && !_p2.isDynamic()))
        return {};

    const Vector3f displacement = _p2.getPosition() - _p1.getPosition();
    _length = displacement.norm();
    computeEnergy(ff);

    Vector3f direction = displacement;
    direction.normalize();
    // A BRANCH PER SPRING, AND DELIBERATELY NOT A VIRTUAL LAW. ForceField's own
    // comment prices the virtual spring law this tree used to have at about 4 %
    // of the process's work, paid by every spring in every step for a multiply
    // and a subtraction. A reaction converts a handful of springs -- two on
    // 1QRA's hydrolysis, out of 8839 -- so the harmonic path keeps its direct
    // call and the Morse path costs one predictable branch.
    if (isMorse())
        return direction * ff.computeMorseForceModule(_length, _dissociation, _morsealpha, _equilibrium);
    return direction * ff.computeSpringForceModule(_length, _stiffness, _equilibrium);
}

void Spring::computeEnergy(const biospring::forcefield::ForceField & ff)
{
    if (isMorse())
    {
        _energy = ff.computeMorseEnergy(_length, _dissociation, _morsealpha, _equilibrium);
        return;
    }
    _energy = ff.computeSpringEnergy(_length, _stiffness, _equilibrium);
}
void Spring::computeLength() { _length = Particle::distance(_p1, _p2); }

} // namespace spn
} // namespace biospring
