#ifndef __IO_REACTIONRULEREADER_H__
#define __IO_REACTIONRULEREADER_H__

#include <string>
#include <vector>

#include "IO/ReaderBase.h"
#include "IO/ReactionRule.h"

namespace biospring
{
namespace io
{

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
