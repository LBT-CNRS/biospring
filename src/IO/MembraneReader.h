#ifndef __IO_MEMBRANEREADER_H__
#define __IO_MEMBRANEREADER_H__

#include "IO/ReaderBase.h"
#include "forcefield/membrane/MembraneSet.h"

#include <string>

namespace biospring
{
namespace io
{

// Reads a .memb file: the analytic implicit membranes of a system, declared by
// impala.path in the .msp.
//
// ONE RECORD PER MEMBRANE, opened by a MEMBRANE line and filled by key = value
// lines until the next MEMBRANE or the end of the file:
//
//     MEMBRANE inner
//       F  = z - 2.4 + 46.0*exp(-(x*x + y*y)/5431.69)
//       z0 = 12.0
//
//     MEMBRANE outer
//       F  = z - 211.2
//       z0 = 15.75
//
// F is the only required key: its zero set IS the bilayer mid-surface, and
// everything geometric the term needs comes from it, as d = F/|grad F| and
// n = grad F/|grad F|. There is no shape keyword because the term knows no
// shapes -- a plane, a sphere, a cylinder and the measured T4SS funnel are
// four formulas, not four cases in the code.
//
// KEYS, with their units and defaults:
//
//   F       required   an expression of x, y, z in A
//   z0      15.75 A    half thickness: where the profile crosses zero
//   alpha   1.99 A-1   interface steepness
//   alip    -0.018     kJ.mol-1.A-2, the lipid perturbation term
//   newton  1          one refinement pass on the distance, taking the normal
//                      at the foot point. Keep it on: without it the force is
//                      not the gradient of the energy wherever |grad F| varies
//                      -- 4.6 % of the peak force, measured on the funnel
//                      below. 0 saves one evaluation of F and is only safe on
//                      a surface whose |grad F| is constant, such as a plane.
//
// The three numeric defaults are IMPALA's published values (Ducarme, Rahman &
// Brasseur, Proteins 30:357, 1998) and are the SAME constants the flat
// membrane uses -- forcefield::ALPHA, Z0 and ALIP, not a second copy. So
//
//     MEMBRANE flat
//       F = z
//
// is exactly the membrane BioSpring has always had, and that equality is
// pinned by a test rather than asserted here.
//
// A note worth carrying into a paper: a 2025 re-implementation of IMPALA
// reports that the equations in its early publications differ between papers
// without justification. If these numbers are moved off their defaults, say
// in the file which paper they came from.
class MembraneReader : public ReaderBase
{
  public:
    MembraneReader() : ReaderBase() {}
    MembraneReader(const std::string & path) : ReaderBase(path) {}
    MembraneReader(const char * const path) : ReaderBase(path) {}

    void read();

    const membrane::MembraneSet & membranes() const { return _membranes; }

  protected:
    membrane::MembraneSet _membranes;

    // The record being filled, and which of its keys the file has already
    // given. A key written twice in one record is fatal: one of the two is
    // dead text, and silently keeping the last is how a file comes to say
    // something other than what its author reads in it.
    membrane::Membrane _current;
    bool _open = false;
    bool _has_surface = false;
    bool _seen[5] = {false, false, false, false, false};

    void _parse_line(const std::string & line, std::size_t line_id);
    void _close_record(std::size_t line_id);
};

} // namespace io
} // namespace biospring

#endif // __IO_MEMBRANEREADER_H__
