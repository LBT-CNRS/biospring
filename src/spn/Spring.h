#ifndef __SPRING_H__
#define __SPRING_H__

#include "Particle.h"
#include "forcefield/ForceField.h"
#include "forcefield/shared/spring_shared.h"

namespace biospring
{
namespace spn
{

class Spring
{
  public:
    static const float DEFAULT_EQUILIBRIUM;
    static const float DEFAULT_STIFFNESS;

    Spring(Particle & p1, Particle & p2, float equilibrium, float stiffness)
        : _p1(p1), _p2(p2), _equilibrium(equilibrium), _stiffness(stiffness), _length(0.0), _energy(0.0),
          _dissociation(0.0), _morsealpha(0.0)
    {
        computeLength();
    }

    Spring(Particle & p1, Particle & p2) : Spring(p1, p2, DEFAULT_EQUILIBRIUM, DEFAULT_STIFFNESS) {}

    Spring(Particle & p1, Particle & p2, float equilibrium) : Spring(p1, p2, equilibrium, DEFAULT_STIFFNESS) {}

    void setId(unsigned id) { _id = id; }
    unsigned getId() const { return _id; }

    const Particle & getParticle1() const { return _p1; }
    const Particle & getParticle2() const { return _p2; }
    Particle & getParticle1() { return _p1; }
    Particle & getParticle2() { return _p2; }

    void setStiffness(float stiffness) { _stiffness = stiffness; }
    float getStiffness() const { return _stiffness; }

    void setEquilibrium(float equilibrium) { _equilibrium = equilibrium; }
    float getEquilibrium() const { return _equilibrium; }

    // A HARMONIC SPRING CANNOT BREAK: the further it is stretched the harder it
    // pulls, for ever. Giving one a dissociation energy turns it into a Morse
    // well -- the same law at the bottom, flattening to De when stretched -- so
    // the bond breaks by being PULLED, with nothing deleted and nothing dragged
    // out. See spring_shared.h for what the two leaks cost when it is done the
    // other way, and Reaction::_form for who sets this.
    //
    // De = 0 means "stay harmonic", which is every spring unless a reaction
    // says otherwise. alpha is derived from the stiffness the spring has WHEN
    // the dissociation energy is set, so the two laws share a curvature at the
    // minimum; changing the stiffness afterwards does not re-derive it, because
    // a Morse spring's stiffness is no longer the thing that acts.
    void setDissociation(float dissociation)
    {
        _dissociation = dissociation;
        _morsealpha = biospring_morse_alpha(_stiffness, dissociation);
    }
    float getDissociation() const { return _dissociation; }
    float getMorseAlpha() const { return _morsealpha; }
    bool isMorse() const { return _dissociation > 0.0f; }

    float getLength() const { return _length; }

    float getEnergy() const { return _energy; }

    void computeEnergy(const biospring::forcefield::ForceField & ff);
    void computeLength();

    // Computes and returns the force applied to particle 1. The opposite force
    // must be applied to particle 2. This split makes parallel force evaluation
    // possible without concurrently modifying particles.
    //
    // `ignoreDynamicState`: bypasses the "skip if both endpoints are
    // non-dynamic" early exit (see the .cpp).
    Vector3f computeForce(const biospring::forcefield::ForceField & ff, bool ignoreDynamicState = false);

    void applyForceToParticle(const biospring::forcefield::ForceField & ff);

  private:
    Particle & _p1;
    Particle & _p2;
    float _equilibrium;
    float _stiffness;
    float _length;
    float _energy;
    float _dissociation;
    float _morsealpha;
    unsigned _id;
};

} // namespace spn
} // namespace biospring

#endif // __SPRING_H__
