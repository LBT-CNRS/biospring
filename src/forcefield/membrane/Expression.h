#ifndef __BIOSPRING_MEMBRANE_EXPRESSION_H__
#define __BIOSPRING_MEMBRANE_EXPRESSION_H__

#include <cstddef>
#include <string>
#include <vector>

namespace biospring
{
namespace membrane
{

// A scalar expression of x, y and z, parsed once and evaluated per particle.
//
// WHY A FORMULA RATHER THAN A LIST OF SHAPES. The IMPALA term needs exactly
// two things from a membrane's geometry: the signed distance to its
// mid-surface and the unit normal there. Both come from ONE user-supplied
// function F whose zero set IS the mid-surface:
//
//     d = F / |grad F|           n = grad F / |grad F|
//
// so |grad F| carries the slope correction for ANY surface, and F and 2F
// describe the same membrane -- only the zero set matters. A plane is
// `z - 211.2`, a sphere `sqrt(x*x+y*y+z*z) - 200`, a cylinder about y
// `sqrt(x*x + (z-300)*(z-300)) - 100`, and the measured T4SS inner-membrane
// funnel `z - 2.4 + 46.0*exp(-(x*x + y*y)/5431.69)`. None of those is a case
// in the code.
//
// WRITE F DISTANCE-LIKE. d = F/|grad F| is exact where |grad F| = 1 on the
// surface and first order otherwise. `sqrt(x*x+y*y+z*z) - 100` has
// |grad F| = 1 exactly; `x*x+y*y+z*z - 10000` has |grad F| = 2r, and the
// first-order estimate is then short by delta/(2R) -- 1.24 A at the
// headgroups of a 100 A vesicle. Membrane::newton asks for one refinement
// pass, which removes that term at the cost of a second evaluation.
//
// THE GRADIENT COSTS ONE PASS, NOT FOUR. Every stack slot carries
// (value, d/dx, d/dy, d/dz) and each node propagates all four: a
// transcendental is evaluated ONCE however many partials come out of it, so
// `exp` yields (e, e*dx, e*dy, e*dz) for a single call to expf. Measured
// against a hand-written closed form of the funnel over 20000 positions:
// 9.2e-05 A on d and 1.8e-07 on the normal. No finite differences and no
// epsilon to choose -- four full evaluations of F would cost 80% more and
// need one.
//
// NOT IN shared/. The rules at the top of shared/imp_shared.h forbid pointer
// parameters, because an OpenCL pointer needs an address-space qualifier that
// C++ does not have, and a bytecode machine cannot run without an array and a
// stack. So the geometry is host-side and the LAW stays shared: the profile
// in imp_shared.h is still the single definition both engines read. The
// OpenCL backend therefore does not evaluate analytic membranes and says so
// in its ignored-terms list, exactly as it already does for a curved one.
class Expression
{
  public:
    // One bytecode step. `constant` carries the literal for PushConst and the
    // exponent for PowConst; it is unused by every other op.
    enum class Op : unsigned char
    {
        PushX,
        PushY,
        PushZ,
        PushConst,
        Add,
        Sub,
        Mul,
        Div,
        Neg,
        PowConst,
        Exp,
        Log,
        Sqrt,
        Abs,
        Sin,
        Cos,
        Tanh,
        Min,
        Max
    };

    struct Instruction
    {
        Op op;
        float constant = 0.0f;
    };

    // The evaluation stack is fixed and small: 16 slots of four floats. A
    // deeper expression is refused AT PARSE TIME rather than overrunning at
    // the first particle, and nothing here allocates once parsed.
    static const std::size_t MAX_STACK = 16;

    Expression() {}

    // Parses `text`. `where` names the file and record for the error message,
    // e.g. "ecoli.memb line 7, membrane 'inner', F". A syntax error, an
    // unknown name and an expression too deep for the stack all call
    // logging::die: a membrane the user asked for and that cannot be built is
    // not something to degrade silently into no membrane at all.
    static Expression parse(const std::string & text, const std::string & where);

    // A constant expression, for a thickness or an alpha given as a number.
    static Expression constant(float value);

    bool empty() const { return _program.empty(); }
    std::size_t size() const { return _program.size(); }
    std::size_t depth() const { return _depth; }
    const std::string & source() const { return _source; }

    // The value alone, when no gradient is wanted (a thickness, an alpha).
    float value(float x, float y, float z) const;

    // The value and its three partials, in one pass. Returns false when the
    // arithmetic produced something non-finite -- a division by zero, a
    // sqrt of a negative, a log of zero -- in which case the outputs are left
    // untouched and the caller treats the point as outside every membrane.
    // Reported once by the caller, never fatal: a check must not kill a run.
    bool valueAndGradient(float x, float y, float z, float & v, float & dx, float & dy, float & dz) const;

  private:
    std::vector<Instruction> _program;
    std::string _source;
    std::size_t _depth = 0;
};

} // namespace membrane
} // namespace biospring

#endif // __BIOSPRING_MEMBRANE_EXPRESSION_H__
