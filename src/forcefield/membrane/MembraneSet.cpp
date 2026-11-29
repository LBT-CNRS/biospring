#include "forcefield/membrane/MembraneSet.h"

#include "forcefield/constants.hpp"
#include "forcefield/shared/imp_shared.h"
#include "logging.h"

#include <cmath>
#include <sstream>

namespace biospring
{
namespace membrane
{

bool MembraneSet::_distanceTo(const Membrane & m, float x, float y, float z, float & d, Vector3f & n) const
{
    float f = 0.0f, gx = 0.0f, gy = 0.0f, gz = 0.0f;
    if (!m.surface.valueAndGradient(x, y, z, f, gx, gy, gz))
        return false;

    float norm = std::sqrt(gx * gx + gy * gy + gz * gz);
    if (!(norm > 0.0f))
        // A stationary point of F. There is no surface direction here, so
        // there is no force to apply; the particle simply feels nothing from
        // this membrane this step.
        return false;

    const float inv = 1.0f / norm;
    // d = F / |grad F| and n = grad F / |grad F|. The normalisation is what
    // carries the slope correction: for a height field F = z - h(r) it is
    // exactly the 1/sqrt(1 + h'^2) that a hand-written funnel needs, and the
    // user never writes it.
    d = f * inv;
    n = Vector3f(gx * inv, gy * inv, gz * inv);

    for (unsigned pass = 0; pass < m.newton; pass++)
    {
        // THE REFINEMENT PASSES, AND THEY ARE WHAT MAKE THE FORCE A GRADIENT.
        //
        // d = F/|grad F| is a first-order distance, and n = grad F/|grad F| is
        // its gradient only to first order:
        //
        //     grad d = grad(F/|grad F|) = n + F * grad(1/|grad F|)
        //
        // so the force -S C'(d) (alip - t) n is short of -grad E by the second
        // term, which is d times how fast the slope changes. On the measured
        // T4SS funnel |grad F| runs from 1.000 to 1.134 over 50 A, giving
        // 16 A * 0.13/50 A = 4.2 % -- and 4.6 % is what a central difference of
        // this code's own energy measures at 0 passes. A force that is not the
        // gradient of the reported energy is not conservative.
        //
        // Worst mismatch on that funnel, as a fraction of the peak force:
        // 4.6 % at 0 passes, 0.66 % at 1. Each pass costs one more evaluation
        // of F, so 1 is the default and more is a knob for a surface that
        // bends harder than this one. The test prints the whole series.
        //
        // Stepping to the foot point fixes both halves at once. For a true
        // signed distance, grad d at p IS the unit normal at the foot of p, so
        // the normal is re-taken THERE rather than kept from the previous
        // evaluation -- that is the whole point, and keeping the first one left
        // the 4.6 % exactly where it was, to the last digit.
        const float px = x - d * n.getX();
        const float py = y - d * n.getY();
        const float pz = z - d * n.getZ();
        float f2 = 0.0f, g2x = 0.0f, g2y = 0.0f, g2z = 0.0f;
        if (m.surface.valueAndGradient(px, py, pz, f2, g2x, g2y, g2z))
        {
            const float n2 = std::sqrt(g2x * g2x + g2y * g2y + g2z * g2z);
            if (n2 > 0.0f)
            {
                const float inv2 = 1.0f / n2;
                d += f2 * inv2;
                n = Vector3f(g2x * inv2, g2y * inv2, g2z * inv2);
            }
        }
    }
    return std::isfinite(d);
}

bool MembraneSet::sample(float x, float y, float z, Sample & out) const
{
    out.index = -1;
    float best = 0.0f;

    for (std::size_t i = 0; i < _membranes.size(); i++)
    {
        const Membrane & m = _membranes[i];
        float d = 0.0f;
        Vector3f n;
        if (!_distanceTo(m, x, y, z, d, n))
            continue;

        // The nearest mid-surface wins. Strictly less, so that with two
        // membranes exactly equidistant the first declared one is taken --
        // an arbitrary but STABLE choice, which matters because the
        // alternative is a force that flips between two steps on a tie.
        if (out.index >= 0 && !(std::fabs(d) < best))
            continue;

        best = std::fabs(d);
        out.index = static_cast<int>(i);
        out.distance = d;
        out.normal = n;
        out.halfthickness = m.halfthickness.value(x, y, z);
        out.alpha = m.alpha.value(x, y, z);
        out.alip = m.alip.value(x, y, z);
    }

    if (out.index < 0)
        return false;

    if (!std::isfinite(out.halfthickness) || !std::isfinite(out.alpha) || !std::isfinite(out.alip))
    {
        BIOSPRING_WARN_ONCE("membrane '%s': z0, alpha or alip is not a finite number at (%.3f, %.3f, %.3f); the "
                            "particle gets no membrane force this step",
                            _membranes[static_cast<std::size_t>(out.index)].name.c_str(), static_cast<double>(x),
                            static_cast<double>(y), static_cast<double>(z));
        out.index = -1;
        return false;
    }
    if (!(out.halfthickness > 0.0f))
    {
        BIOSPRING_WARN_ONCE("membrane '%s': z0 = %.4f A at (%.3f, %.3f, %.3f); a half thickness must be positive, so "
                            "the particle gets no membrane force this step",
                            _membranes[static_cast<std::size_t>(out.index)].name.c_str(),
                            static_cast<double>(out.halfthickness), static_cast<double>(x), static_cast<double>(y),
                            static_cast<double>(z));
        out.index = -1;
        return false;
    }
    return true;
}

float MembraneSet::energy(float x, float y, float z, float surface, float transfer) const
{
    Sample s;
    if (!sample(x, y, z, s))
        return 0.0f;
    // The profile comes from the shared header, not from a second copy here:
    // that file is what keeps the CPU and the GPU running the same text, and
    // a membrane's energy has no business being a different function from a
    // flat one's.
    return biospring_imp_energy(s.distance, surface, transfer, s.alip, s.alpha, s.halfthickness);
}

Vector3f MembraneSet::forceVector(float x, float y, float z, float surface, float transfer) const
{
    Sample s;
    if (!sample(x, y, z, s))
        return Vector3f(0.0f, 0.0f, 0.0f);

    // biospring_imp_force_z is this same expression with n = (0,0,1): it
    // already carries the minus of -dE/dd and the kJ.mol-1.A-1 -> Da.A.fs-2
    // conversion. Reusing its sign convention rather than restating it is the
    // point -- getting that minus wrong is a membrane that EXPELS what it
    // should hold.
    const float module = -surface * biospring_imp_dcz(s.distance, s.alpha, s.halfthickness) * (s.alip - transfer) *
                         static_cast<float>(biospring::forcefield::GLOBAL_IMP_FORCE_CONVERT);
    return s.normal * module;
}

void MembraneSet::describe() const
{
    logging::info("Implicit membranes: %d analytic surface(s)", static_cast<int>(_membranes.size()));
    for (std::size_t i = 0; i < _membranes.size(); i++)
    {
        const Membrane & m = _membranes[i];
        logging::info("  [%d] '%s': F = %s", static_cast<int>(i), m.name.c_str(), m.surface.source().c_str());
        logging::info("      z0 = %s A, alpha = %s A-1, alip = %s kJ.mol-1.A-2%s", m.halfthickness.source().c_str(),
                      m.alpha.source().c_str(), m.alip.source().c_str(),
                      m.newton == 1 ? ", newton 1" : (m.newton == 0 ? ", newton 0 (force is NOT a gradient)" : ", newton >1"));
    }
}


std::string MembraneSet::openclSource() const
{
    std::ostringstream o;
    o << "// ---- generated from the .memb file: these membranes as device code ----\n";
    o << "#define BIOSPRING_MEMBRANE_COUNT " << _membranes.size() << "\n\n";

    if (_membranes.empty())
        // Nothing else: biospring.cl guards every use of the dispatchers with
        // the count, so a run without a .memb file compiles the flat kernel
        // and this file adds one #define to it.
        return o.str();

    for (std::size_t i = 0; i < _membranes.size(); i++)
    {
        const Membrane & m = _membranes[i];
        const std::string n = std::to_string(i);
        o << "// [" << i << "] membrane '" << m.name << "'\n";
        o << m.surface.emitOpenCL("biospring_membrane_F_" + n) << "\n";
        o << m.halfthickness.emitOpenCL("biospring_membrane_z0_" + n) << "\n";
        o << m.alpha.emitOpenCL("biospring_membrane_alpha_" + n) << "\n";
        o << m.alip.emitOpenCL("biospring_membrane_alip_" + n) << "\n";
    }

    // The dispatchers. A switch on the membrane index, which is the loop
    // variable of biospring.cl's sampler and therefore the SAME for every work
    // item in the group -- so this switch costs a jump, not a divergence.
    o << "inline float4 biospring_membrane_F(int i, float x, float y, float z)\n{\n\tswitch (i)\n\t\t{\n";
    for (std::size_t i = 0; i < _membranes.size(); i++)
        o << "\t\tcase " << i << ": return biospring_membrane_F_" << i << "(x, y, z);\n";
    o << "\t\t}\n\treturn (float4)(NAN, NAN, NAN, NAN);\n}\n\n";

    // z0, alpha and alip are wanted as values, and Expression::value is
    // valueAndGradient with the partials dropped AFTER the finiteness test --
    // so a formula whose gradient blows up yields a NaN here too, and the
    // sampler refuses the membrane on both engines for the same reason.
    static const char * const scalars[] = {"z0", "alpha", "alip"};
    for (const char * const which : scalars)
    {
        o << "inline float biospring_membrane_" << which << "(int i, float x, float y, float z)\n{\n"
          << "\tfloat4 r = (float4)(NAN, NAN, NAN, NAN);\n\tswitch (i)\n\t\t{\n";
        for (std::size_t i = 0; i < _membranes.size(); i++)
            o << "\t\tcase " << i << ": r = biospring_membrane_" << which << "_" << i << "(x, y, z); break;\n";
        o << "\t\t}\n\treturn all(isfinite(r)) ? r.x : NAN;\n}\n\n";
    }

    o << "inline int biospring_membrane_newton(int i)\n{\n\tswitch (i)\n\t\t{\n";
    for (std::size_t i = 0; i < _membranes.size(); i++)
        o << "\t\tcase " << i << ": return " << _membranes[i].newton << ";\n";
    o << "\t\t}\n\treturn 0;\n}\n\n";

    return o.str();
}

} // namespace membrane
} // namespace biospring
