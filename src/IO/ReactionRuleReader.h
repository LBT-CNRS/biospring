#ifndef __IO_REACTIONRULEREADER_H__
#define __IO_REACTIONRULEREADER_H__

#include <string>
#include <vector>

#include "IO/ReaderBase.h"

namespace biospring
{
namespace io
{

// One atom the reaction needs, under a label the rest of the file uses.
//
// `name` is matched against the name the topology carries, then against the
// name it carried before a .grp renamed it -- which is what lets this file say
// "C" once where a table in group names needs AC, RC, NC and seventeen more.
// `pivot` binds the label to another label's residue: without it "CA" names two
// different atoms in a peptide bond, and the group names used to carry that
// distinction in the string itself.
struct ReactionAtom
{
    std::string label;
    std::string name;
    std::string pivot; // empty when the atom is its own pivot
};

// Where an attack counts, for one end. Same two columns and the same lobe
// parser as a .psite line and a .hbond line, so the three cannot drift apart on
// the one thing they share.
struct ReactionSite
{
    std::string label;
    std::string antecedent;
    std::string antecedent2;
    int lobeMode = 0;        // ParticleProperties::HBOND_LOBES_*
    float lobeAngle = 62.0f; // deg
};

// One internal coordinate of the bond being made: LENGTH over two labels in A,
// ANGLE over three in degrees, TORSION over four in degrees. The product's
// geometry is BUILT from these with each residue keeping its own, and never
// from a table of pairwise distances -- see the file's own POST comment for the
// measurement that refutes the table.
struct ReactionInternal
{
    std::vector<std::string> label; // 2, 3 or 4 of them
    float value = 0.0f;             // A for two labels, deg otherwise
};

// One spring of the stroke: the set that spans a soft mode and carries the work
// the reaction delivers. Separate from the mesh because ENERGY may scale these
// and must never scale a mesh.
struct ReactionStroke
{
    std::string first;
    std::string second;
    float rest = 0.0f; // A
};

struct ReactionRule
{
    std::string name;

    // ---- PRE: conditions. Creates nothing. ----
    std::vector<ReactionAtom> atoms;
    std::vector<ReactionSite> sites;
    std::string pairFirst;  // the approach that is measured
    std::string pairSecond;
    float distance = 0.0f; // A
    float weight = 0.0f;   // 0..1, required at BOTH ends
    unsigned dwell = 0;    // consecutive steps
    std::vector<std::string> freeLabels;

    // ---- POST: consequences. ----
    std::vector<ReactionInternal> internals;
    std::vector<std::string> mesh; // sprung pairwise
    std::vector<ReactionStroke> stroke;
    double energy = 0.0; // kJ/mol the stroke must be worth; 0 takes it as written
    std::vector<std::string> sleep;
    unsigned ramp = 0; // steps the targets travel over

    // Whether `label` is declared by an ATOM record.
    bool declares(const std::string & label) const;
};

// Parses a .react file: flat records, one keyword per line, as a .bi.ff has
// them. PRE and POST switch which template the records that follow belong to.
//
// WHY THE SECTIONS ARE ENFORCED. A record offered to the wrong template is a
// read error, not a silent no-op. The .psite this replaces skipped its angular
// factor when a site was absent, so a half-filled table made a bond form MORE
// readily than a full one -- an omission that loosened the criterion instead of
// failing. Every label a record names must be declared, every PAIR end must
// have a SITE, and ENERGY without a STROKE to scale is refused.
class ReactionRuleReader : public ReaderBase
{
  public:
    ReactionRuleReader() : ReaderBase() {}
    ReactionRuleReader(const std::string & path) : ReaderBase(path) {}
    ReactionRuleReader(const char * const path) : ReaderBase(path) {}

    void read();

    const std::vector<ReactionRule> & rules() const { return _rules; }
    // The one reaction of that name, or nullptr. reaction.group names it, so a
    // file may carry several and a run picks one.
    const ReactionRule * rule(const std::string & name) const;

  protected:
    std::vector<ReactionRule> _rules;

    enum class Section
    {
        None,
        Pre,
        Post,
    };
    Section _section = Section::None;

    void _parse_line(const std::string & line, size_t line_id);
    // Everything that can only be checked once a reaction is complete.
    void _validate(const ReactionRule & rule, size_t line_id) const;
};

} // namespace io
} // namespace biospring

#endif // __IO_REACTIONRULEREADER_H__
