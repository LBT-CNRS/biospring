#ifndef __SPN_POWERSTROKE_H__
#define __SPN_POWERSTROKE_H__

#include <string>
#include <vector>

#include "configuration/Configuration.hpp"

namespace biospring
{
namespace spn
{

class SpringNetwork;

// A motor's power stroke: the equilibrium CONFORMATION moves, and the network
// falls into the new one.
//
// WHY IT CANNOT BE A BOND THAT BREAKS. In a spring network the only place
// energy can live is a spring's extension, E = 1/2 k (r - r0)^2, and every
// spring is built at its rest length -- measured, 3.07e-06 kJ/mol over
// 1203388 springs at step 0. So BREAKING a spring releases exactly nothing,
// and an ATPase modelled as "the gamma-phosphate bond is cut" delivers no
// work at all. What a real motor does is different in kind: hydrolysis moves
// the protein's equilibrium conformation, and the protein then falls into it.
//
// SO THE STROKE IS A CHANGE OF REST LENGTHS, over the whole set of springs
// that spans the moving part -- not one bond. Put 50 kJ/mol on a single pair
// and the Langevin bath takes it before it reaches anything: at
// viscosity.value = 500 the velocity is annihilated every step (exp(-50)),
// and even at 0.01 the decay time is 100 fs. Spread the same 50 kJ/mol over
// the hundreds of springs of a domain and it is a displaced equilibrium, which
// is what pushes for as long as the domain takes to get there.
//
// WHAT IS DECLARED, AND WHAT IS MEASURED. The file names the springs and the
// rest length each one is to take. The energy that arming puts into the
// network, sum 1/2 k (r_now - r0_target)^2, is COMPUTED and printed; when
// powerstroke.energy is set, every target is scaled toward the current length
// so that the sum equals it exactly. That is the only honest way to say "this
// stroke is worth one ATP": not by asserting it, but by making the arithmetic
// land on 50 kJ/mol.
//
// AND IT CYCLES. A motor does not fire once. With powerstroke.period > 0 the
// term alternates between the two conformations for ever, re-arming from the
// geometry it actually finds each time -- which is what an ATPase does, one
// chemical step per transition.
class PowerStroke
{
  public:
    void setup(SpringNetwork & network, const configuration::PowerStrokeSetting & settings);

    bool isEnabled() const { return _enabled; }

    // One step: fires the stroke when the iteration calls for it, then advances
    // the ramp. Returns true if it fired on this step.
    bool update(SpringNetwork & network, unsigned iteration);

    // Whether rest lengths are moving on this step, so a backend holding its
    // own copy of the springs knows to re-upload them.
    bool isRamping(unsigned iteration) const;

    unsigned getNumberOfStrokes() const { return _fired; }
    // The energy the last arming put into the network, in kJ/mol: it is the
    // work the stroke has to give, before anything dissipates it.
    double getArmedEnergy() const { return _armed; }
    // The same sum recomputed now: what is LEFT to deliver. The difference is
    // what the stroke has already done.
    double getRemainingEnergy(const SpringNetwork & network) const;

  protected:
    // Reads "<i> <j> <r0>" lines and checks that each pair really carries a
    // spring -- a file written against another network must fail loudly, not
    // move the rest length of whatever spring happens to sit at that index.
    bool _read(const SpringNetwork & network, const std::string & path);
    void _arm(SpringNetwork & network, unsigned iteration, bool forward);

    bool _enabled = false;
    configuration::PowerStrokeSetting _settings{"powerstroke"};

    // One entry per spring the stroke moves.
    std::vector<unsigned> _spring;  // index in the network
    std::vector<float> _rest;       // the rest length it had before any stroke
    std::vector<float> _target;     // the rest length the stroke gives it
    std::vector<float> _born;       // where the current ramp started
    std::vector<float> _aim;        // where the current ramp is going

    unsigned _fired = 0;
    unsigned _laststep = 0;
    bool _forward = true;   // next transition goes toward _target
    double _armed = 0.0;
};

} // namespace spn
} // namespace biospring

#endif
