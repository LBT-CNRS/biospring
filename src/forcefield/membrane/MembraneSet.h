#ifndef __BIOSPRING_MEMBRANE_MEMBRANESET_H__
#define __BIOSPRING_MEMBRANE_MEMBRANESET_H__

#include "Vector3f.h"
#include "forcefield/membrane/Expression.h"

#include <string>
#include <vector>

namespace biospring
{
namespace membrane
{

// One implicit membrane: a surface formula and the profile parameters that
// apply to it.
//
// Every geometric quantity is an Expression of x, y and z in A, so a thickness
// may VARY along one membrane -- which is the whole reason this exists.
// IMPALA's z0 is a single compiled constant, 15.75 A, i.e. a 31.5 A slab
// everywhere; the R388 T4SS's inner membrane was measured at 24 A median, so
// z0 = 12.0 A there, and at 13 A from the mid-plane that difference is worth
// 7.4 kJ.mol-1 on one exposed carbon -- enough to flip the sign of the term.
struct Membrane
{
    std::string name;
    Expression surface;       // F; its zero set is the mid-surface
    Expression halfthickness; // z0, in A: where the profile crosses zero
    Expression alpha;         // A-1, interface steepness
    Expression alip;          // kJ.mol-1.A-2, the lipid perturbation term
    // How many Newton passes to run on the distance, each taking the normal at
    // the new foot point. 1 by default, because at 0 the force is NOT the
    // gradient of the energy -- measured on the T4SS funnel, 4.6 % of the peak
    // force at 0 passes and 0.66 % at 1. Each pass costs one more evaluation
    // of F. See MembraneSet::_distanceTo for the derivation and the numbers.
    unsigned newton = 1;
};

// What the membrane nearest a point says there.
struct Sample
{
    float distance = 0.0f; // d, signed, in A
    Vector3f normal;       // unit, pointing the way d increases
    float halfthickness = 0.0f;
    float alpha = 0.0f;
    float alip = 0.0f;
    int index = -1; // which membrane; -1 when none could be evaluated
};

// Several membranes on one system, composed by the NEAREST mid-surface.
//
// NEVER BY SUMMING THEIR PROFILES, which is what the two-membrane code in
// energy/imp.hpp does. A sum gives C = +1.0 in bulk water instead of +0.5,
// and it is a correct FORCE field only where the mid-surfaces are more than
// 39.8 A apart -- that is where the two interfacial bands, |d| in
// [z0-4.2, z0+4.2] A, stop overlapping. For the T4SS envelope the two are
// 211 A apart and a sum would have been fine; for any attempt to build one
// curved membrane out of patches it is not. Taking the nearest is right in
// both cases, so it is not offered as an option.
//
// The seam of a nearest-of-two composition is the surface midway between two
// membranes, where the gradient has a kink. That is harmless here and
// measurably so: a seam lies in bulk water, where C' is 4e-4 A-1 against a
// peak of 0.4975, so the force there is already four orders down. It is NOT
// harmless inside a formula -- min() and max() in an F put a kink wherever
// the user likes, including through a headgroup region. Expression allows
// them and this comment is the warning.
class MembraneSet
{
  public:
    bool empty() const { return _membranes.empty(); }
    std::size_t size() const { return _membranes.size(); }
    const Membrane & at(std::size_t i) const { return _membranes[i]; }
    void add(const Membrane & m) { _membranes.push_back(m); }
    void clear() { _membranes.clear(); }

    // The nearest membrane's signed distance, unit normal and profile
    // parameters at (x, y, z). False when no membrane could be evaluated
    // there -- a division by zero or a sqrt of a negative in the formula --
    // in which case the caller contributes no energy and no force. That is a
    // degraded state, not a failure: a check must not kill the run, and a
    // trajectory is killed by a NaN, not by a missing term.
    bool sample(float x, float y, float z, Sample & out) const;

    // IMPALA energy of one particle, in kJ.mol-1, before the force field's
    // scale. Same law as shared/imp_shared.h, which is the single definition
    // of the profile; only d comes from somewhere else.
    float energy(float x, float y, float z, float surface, float transfer) const;

    // The force on one particle, in Da.A.fs-2, before the force field's
    // scale. ALREADY carries the minus sign of -dE/dd and the unit
    // conversion, so a caller multiplies by the scale and nothing else --
    // unlike ForceField::computeIMPForceVector, which negates what
    // imp_force_vector hands it.
    Vector3f forceVector(float x, float y, float z, float surface, float transfer) const;

    // Logs one line per membrane at startup: its name, its formula, and its
    // parameters where they are constant. A membrane read from a file and
    // never mentioned again is a membrane nobody can check.
    void describe() const;

    // These membranes as OpenCL C, for the host to prepend to the kernel
    // source before it builds the program.
    //
    // It defines BIOSPRING_MEMBRANE_COUNT and, above zero, one function per
    // formula plus the five dispatchers biospring.cl's sampler calls:
    // biospring_membrane_F, _z0, _alpha, _alip and _newton. At zero it defines
    // the count alone, and every use of the rest in biospring.cl sits behind
    // `#if BIOSPRING_MEMBRANE_COUNT > 0`, so the kernel still compiles when
    // there is no .memb file -- and so does biospring.cl on its own.
    //
    // WHY THE DEVICE GETS SOURCE AND NOT A BUFFER. The alternative was to
    // upload the bytecode and interpret it per particle, which needs a
    // dynamically indexed 16-slot stack of four floats in private memory and
    // a switch in the inner loop. The formula is known at startup, before any
    // particle has moved, so the device's own compiler can have it instead:
    // straight-line arithmetic in registers, and the slots a formula does not
    // use cost nothing. See Expression::emitOpenCL.
    std::string openclSource() const;

  private:
    std::vector<Membrane> _membranes;

    // d and n for ONE membrane. Separated out because sample() runs it over
    // every membrane and the Newton pass runs it twice.
    bool _distanceTo(const Membrane & m, float x, float y, float z, float & d, Vector3f & n) const;
};

} // namespace membrane
} // namespace biospring

#endif // __BIOSPRING_MEMBRANE_MEMBRANESET_H__
