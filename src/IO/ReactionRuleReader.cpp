#include "IO/ReactionRuleReader.h"
#include "IO/LobeSpec.h"

#include "logging.h"
#include "utils/string.hpp"

#include <algorithm>
#include <cctype>
#include <stdexcept>
#include <string>

namespace biospring
{
namespace io
{

namespace
{

// Upper-cased, so a file may be written in either case and the diagnostics
// always quote the keyword the grammar uses.
std::string keywordOf(const std::string & token)
{
    std::string k;
    for (const char c : token)
        k.push_back(static_cast<char>(std::toupper(static_cast<unsigned char>(c))));
    return k;
}

float asFloat(const std::string & token, const char * what, size_t line_id)
{
    try
    {
        return std::stof(token);
    }
    catch (const std::exception &)
    {
        logging::die("ReactionRuleReader: line %d: %s is not a number: '%s'", static_cast<int>(line_id), what,
                     token.c_str());
    }
    return 0.0f;
}

unsigned asUnsigned(const std::string & token, const char * what, size_t line_id)
{
    const float v = asFloat(token, what, line_id);
    if (v < 0.0f)
        logging::die("ReactionRuleReader: line %d: %s cannot be negative: '%s'", static_cast<int>(line_id), what,
                     token.c_str());
    return static_cast<unsigned>(v);
}

void expect(const std::vector<std::string> & tokens, size_t n, const char * grammar, size_t line_id)
{
    if (tokens.size() != n)
        logging::die("ReactionRuleReader: line %d: %s expects %d token(s), found %d -- '%s'",
                     static_cast<int>(line_id), tokens[0].c_str(), static_cast<int>(n),
                     static_cast<int>(tokens.size()), grammar);
}

} // namespace

bool ReactionRule::declares(const std::string & label) const
{
    return std::any_of(atoms.begin(), atoms.end(), [&](const ReactionAtom & a) { return a.label == label; });
}

const ReactionRule * ReactionRuleReader::rule(const std::string & name) const
{
    for (const ReactionRule & r : _rules)
        if (r.name == name)
            return &r;
    return nullptr;
}

void ReactionRuleReader::_parse_line(const std::string & line, size_t line_id)
{
    const auto tokens = utils::string::split(line);
    const std::string keyword = keywordOf(tokens[0]);

    if (keyword == "REACTION")
    {
        expect(tokens, 2, "REACTION <name>", line_id);
        if (!_rules.empty())
            _validate(_rules.back(), line_id);
        if (rule(tokens[1]) != nullptr)
            logging::die("ReactionRuleReader: line %d: reaction '%s' is declared twice", static_cast<int>(line_id),
                         tokens[1].c_str());
        _rules.push_back(ReactionRule());
        _rules.back().name = tokens[1];
        _section = Section::None;
        return;
    }

    if (_rules.empty())
        logging::die("ReactionRuleReader: line %d: '%s' before any REACTION record", static_cast<int>(line_id),
                     tokens[0].c_str());
    ReactionRule & rule = _rules.back();

    if (keyword == "PRE")
    {
        expect(tokens, 1, "PRE", line_id);
        _section = Section::Pre;
        return;
    }
    if (keyword == "POST")
    {
        expect(tokens, 1, "POST", line_id);
        _section = Section::Post;
        return;
    }

    // Which template a record belongs to is part of the grammar, so a record in
    // the wrong one is refused rather than quietly applied: a consequence read
    // as a condition would loosen the criterion, which is the failure this
    // format exists to make impossible.
    const bool isPre = (keyword == "ATOM" || keyword == "SITE" || keyword == "PAIR" || keyword == "DISTANCE" ||
                        keyword == "WEIGHT" || keyword == "DWELL" || keyword == "FREE" ||
                        keyword == "REPEAT" || keyword == "RESIDUE" ||
                        keyword == "FREEROTOR");
    const bool isPost = (keyword == "LENGTH" || keyword == "ANGLE" || keyword == "TORSION" || keyword == "MESH" || keyword == "CHARGE" || keyword == "BOND" ||
                         keyword == "STROKE" || keyword == "ENERGY" || keyword == "SLEEP" ||
                         keyword == "BREAK" || keyword == "RAMP" || keyword == "COUPLE" || keyword == "PLACE");
    if (!isPre && !isPost)
        logging::die("ReactionRuleReader: line %d: unknown record '%s'", static_cast<int>(line_id), tokens[0].c_str());
    if (_section == Section::None)
        logging::die("ReactionRuleReader: line %d: '%s' before any PRE or POST record", static_cast<int>(line_id),
                     tokens[0].c_str());
    if (isPre && _section != Section::Pre)
        logging::die("ReactionRuleReader: line %d: '%s' is a condition and belongs in PRE, not POST",
                     static_cast<int>(line_id), tokens[0].c_str());
    if (isPost && _section != Section::Post)
        logging::die("ReactionRuleReader: line %d: '%s' is a consequence and belongs in POST, not PRE",
                     static_cast<int>(line_id), tokens[0].c_str());

    if (keyword == "ATOM")
    {
        if (tokens.size() < 3 || tokens.size() > 4)
            logging::die("ReactionRuleReader: line %d: ATOM expects 2 or 3 tokens, found %d -- "
                         "'ATOM <label> <name> [<pivot>]'",
                         static_cast<int>(line_id), static_cast<int>(tokens.size() - 1));
        if (rule.declares(tokens[1]))
            logging::die("ReactionRuleReader: line %d: label '%s' is declared twice", static_cast<int>(line_id),
                         tokens[1].c_str());
        ReactionAtom atom;
        atom.label = tokens[1];
        atom.name = tokens[2];
        if (tokens.size() == 4)
        {
            // Checked here and not in _validate: a pivot can only refer to a
            // label already declared, so the order is part of the grammar.
            if (!rule.declares(tokens[3]))
                logging::die("ReactionRuleReader: line %d: ATOM %s names pivot '%s', which no earlier ATOM declares",
                             static_cast<int>(line_id), tokens[1].c_str(), tokens[3].c_str());
            atom.pivot = tokens[3];
        }
        rule.atoms.push_back(atom);
    }
    else if (keyword == "SITE")
    {
        if (tokens.size() < 3 || tokens.size() > 5)
            logging::die("ReactionRuleReader: line %d: SITE expects 2, 3 or 4 tokens, found %d -- "
                         "'SITE <label> <antecedent> [[~|^]<plane>[:angle] | <antecedent2> [<antecedent3>]]'",
                         static_cast<int>(line_id), static_cast<int>(tokens.size() - 1));
        ReactionSite site;
        site.label = tokens[1];
        site.antecedent = tokens[2];
        if (tokens.size() >= 4)
            site.antecedent2 =
                parse_lobe_spec(tokens[3], site.lobeMode, site.lobeAngle, "ReactionRuleReader", line_id);
        if (tokens.size() == 5)
        {
            // Compared against 0 rather than Particle::HBOND_LOBES_NONE, which
            // is how ReactionRule.h declares the field, so this reader keeps
            // needing nothing from spn.
            if (site.lobeMode != 0)
                logging::die("ReactionRuleReader: line %d: SITE %s names the lobe plane '%s' AND a third "
                             "antecedent '%s'. Those are different constructions: a lobe pair is an axis "
                             "plus a plane its two lobes sit off, a lone pair is the bond that is NOT "
                             "there. Name '%s' alone, or all three bonded neighbours without a marker.",
                             static_cast<int>(line_id), site.label.c_str(), tokens[3].c_str(),
                             tokens[4].c_str(), tokens[3].c_str());
            site.antecedent3 = tokens[4];
        }
        rule.sites.push_back(site);
    }
    else if (keyword == "PAIR")
    {
        expect(tokens, 3, "PAIR <label> <label>", line_id);
        if (!rule.pairFirst.empty())
            logging::die("ReactionRuleReader: line %d: reaction '%s' already names a PAIR", static_cast<int>(line_id),
                         rule.name.c_str());
        rule.pairFirst = tokens[1];
        rule.pairSecond = tokens[2];
    }
    else if (keyword == "DISTANCE")
    {
        expect(tokens, 2, "DISTANCE <A>", line_id);
        rule.distance = asFloat(tokens[1], "DISTANCE", line_id);
    }
    else if (keyword == "WEIGHT")
    {
        expect(tokens, 2, "WEIGHT <0..1>", line_id);
        rule.weight = asFloat(tokens[1], "WEIGHT", line_id);
        if (rule.weight < 0.0f || rule.weight > 1.0f)
            logging::die("ReactionRuleReader: line %d: WEIGHT is a factor in [0, 1], found %s",
                         static_cast<int>(line_id), tokens[1].c_str());
    }
    else if (keyword == "DWELL")
    {
        expect(tokens, 2, "DWELL <steps>", line_id);
        rule.dwell = asUnsigned(tokens[1], "DWELL", line_id);
    }
    else if (keyword == "FREE")
    {
        expect(tokens, 2, "FREE <label>", line_id);
        rule.freeLabels.push_back(tokens[1]);
    }
    else if (keyword == "BOND")
    {
        expect(tokens, 4, "BOND <label> <label> <length in A>", line_id);
        ReactionBond bond;
        bond.first = tokens[1];
        bond.second = tokens[2];
        bond.length = asFloat(tokens[3], "BOND", line_id);
        if (bond.length <= 0.0f)
            logging::die("ReactionRuleReader: reaction '%s': BOND %s %s has length %.3f A, which is not a length "
                         "(before line %d)",
                         rule.name.c_str(), bond.first.c_str(), bond.second.c_str(), bond.length, static_cast<int>(line_id));
        rule.bonds.push_back(bond);
    }
    else if (keyword == "CHARGE")
    {
        expect(tokens, 3, "CHARGE <label> <charge in e>", line_id);
        ReactionCharge charge;
        charge.label = tokens[1];
        charge.value = asFloat(tokens[2], "CHARGE", line_id);
        rule.charges.push_back(charge);
    }
    else if (keyword == "FREEROTOR")
    {
        expect(tokens, 2, "FREEROTOR <label>", line_id);
        rule.freeRotors.push_back(tokens[1]);
    }
    else if (keyword == "REPEAT")
    {
        expect(tokens, 2, "REPEAT <steps>", line_id);
        rule.repeat = asUnsigned(tokens[1], "REPEAT", line_id);
    }
    else if (keyword == "RESIDUE")
    {
        expect(tokens, 3, "RESIDUE <label> <resname>", line_id);
        bool found = false;
        for (ReactionAtom & atom : rule.atoms)
            if (atom.label == tokens[1])
            {
                if (!atom.residue.empty())
                    logging::die("ReactionRuleReader: line %d: label '%s' already has a RESIDUE",
                                 static_cast<int>(line_id), tokens[1].c_str());
                atom.residue = tokens[2];
                found = true;
                break;
            }
        if (!found)
            logging::die("ReactionRuleReader: line %d: RESIDUE names label '%s', which no ATOM declares",
                         static_cast<int>(line_id), tokens[1].c_str());
    }
    else if (keyword == "LENGTH" || keyword == "ANGLE" || keyword == "TORSION")
    {
        const size_t n = (keyword == "LENGTH") ? 2 : (keyword == "ANGLE" ? 3 : 4);
        if (tokens.size() != n + 2)
            logging::die("ReactionRuleReader: line %d: %s expects %d label(s) then a value, found %d token(s)",
                         static_cast<int>(line_id), tokens[0].c_str(), static_cast<int>(n),
                         static_cast<int>(tokens.size() - 1));
        ReactionInternal internal;
        for (size_t i = 1; i <= n; ++i)
            internal.label.push_back(tokens[i]);
        internal.value = asFloat(tokens[n + 1], tokens[0].c_str(), line_id);
        rule.internals.push_back(internal);
    }
    else if (keyword == "MESH")
    {
        if (tokens.size() < 3)
            logging::die("ReactionRuleReader: line %d: MESH needs at least two labels to spring pairwise, found %d",
                         static_cast<int>(line_id), static_cast<int>(tokens.size() - 1));
        if (!rule.mesh.empty())
            logging::die("ReactionRuleReader: line %d: reaction '%s' already names a MESH", static_cast<int>(line_id),
                         rule.name.c_str());
        for (size_t i = 1; i < tokens.size(); ++i)
            rule.mesh.push_back(tokens[i]);
    }
    else if (keyword == "STROKE")
    {
        expect(tokens, 4, "STROKE <label> <label> <A>", line_id);
        ReactionStroke s;
        s.first = tokens[1];
        s.second = tokens[2];
        s.rest = asFloat(tokens[3], "STROKE", line_id);
        rule.stroke.push_back(s);
    }
    else if (keyword == "ENERGY")
    {
        expect(tokens, 2, "ENERGY <kJ/mol>", line_id);
        rule.energy = static_cast<double>(asFloat(tokens[1], "ENERGY", line_id));
    }
    else if (keyword == "BREAK")
    {
        if (tokens.size() < 3 || tokens.size() > 4)
            logging::die("ReactionRuleReader: line %d: BREAK expects 2 or 3 tokens, found %d -- "
                         "BREAK <label> <label> [<dissociation energy, kJ.mol-1>]. With the third, that "
                         "bond becomes a Morse well and breaks by being pulled; without it, the old "
                         "mechanism draws the spring out and deletes it.",
                         static_cast<int>(line_id), static_cast<int>(tokens.size()));
        ReactionBreak b;
        b.first = tokens[1];
        b.second = tokens[2];
        if (tokens.size() == 4)
        {
            b.dissociation = static_cast<double>(asFloat(tokens[3], "BREAK", line_id));
            if (b.dissociation <= 0.0)
                logging::die("ReactionRuleReader: line %d: BREAK %s %s %s -- a dissociation energy is the "
                             "depth of a well and must be positive. Leave it out to keep the old mechanism.",
                             static_cast<int>(line_id), tokens[1].c_str(), tokens[2].c_str(), tokens[3].c_str());
        }
        rule.breaks.push_back(b);
    }
    else if (keyword == "PLACE")
    {
        expect(tokens, 2, "PLACE <departure, A>", line_id);
        rule.place = static_cast<double>(asFloat(tokens[1], "PLACE", line_id));
        if (rule.place < 0.0)
            logging::die("ReactionRuleReader: line %d: PLACE takes how far the leaving fragment's bond is "
                         "OPENED, in A, which cannot be negative.", static_cast<int>(line_id));
    }
    else if (keyword == "COUPLE")
    {
        expect(tokens, 1, "COUPLE", line_id);
        rule.couple = true;
    }
    else if (keyword == "SLEEP")
    {
        if (tokens.size() < 2)
            logging::die("ReactionRuleReader: line %d: SLEEP needs at least one atom name", static_cast<int>(line_id));
        for (size_t i = 1; i < tokens.size(); ++i)
            rule.sleep.push_back(tokens[i]);
    }
    else if (keyword == "RAMP")
    {
        expect(tokens, 2, "RAMP <steps>", line_id);
        rule.ramp = asUnsigned(tokens[1], "RAMP", line_id);
    }
}

void ReactionRuleReader::_validate(const ReactionRule & rule, size_t line_id) const
{
    const int id = static_cast<int>(line_id);

    if (rule.atoms.empty())
        logging::die("ReactionRuleReader: reaction '%s' declares no ATOM (before line %d)", rule.name.c_str(), id);
    if (rule.pairFirst.empty())
        logging::die("ReactionRuleReader: reaction '%s' names no PAIR, so no approach is measured (before line %d)",
                     rule.name.c_str(), id);

    // Every label any record names has to be declared, or it resolves to
    // nothing and the record is a spring to nowhere.
    auto require = [&](const std::string & label, const char * where)
    {
        if (!rule.declares(label))
            logging::die("ReactionRuleReader: reaction '%s': %s names label '%s', which no ATOM declares (before "
                         "line %d)",
                         rule.name.c_str(), where, label.c_str(), id);
    };
    require(rule.pairFirst, "PAIR");
    require(rule.pairSecond, "PAIR");
    for (const ReactionSite & s : rule.sites)
    {
        require(s.label, "SITE");
        require(s.antecedent, "SITE's antecedent");
        if (!s.antecedent2.empty())
            require(s.antecedent2, "SITE's plane");
        if (!s.antecedent3.empty())
            require(s.antecedent3, "SITE's third antecedent");
    }
    for (const std::string & f : rule.freeLabels)
        require(f, "FREE");
    for (const ReactionInternal & i : rule.internals)
        for (const std::string & l : i.label)
            require(l, "an internal coordinate");
    for (const std::string & m : rule.mesh)
        require(m, "MESH");
    for (const ReactionStroke & s : rule.stroke)
    {
        require(s.first, "STROKE");
        require(s.second, "STROKE");
    }
    for (const ReactionBreak & b : rule.breaks)
    {
        require(b.first, "BREAK");
        require(b.second, "BREAK");
    }

    // COUPLE scales the depth of a well by the bond order of the bond being
    // made, so it needs BOTH: a BREAK carrying a dissociation energy to scale,
    // and something being made to scale it by. Without either it would be a
    // silent no-op, which is the kind of record this format refuses to have.
    if (rule.couple)
    {
        const bool hasmorse = std::any_of(rule.breaks.begin(), rule.breaks.end(),
                                         [](const ReactionBreak & b) { return b.dissociation > 0.0; });
        if (!hasmorse)
            logging::die("ReactionRuleReader: COUPLE scales the depth of a Morse well by how far the bond "
                         "being made still is, and this rule declares no BREAK with a dissociation energy, "
                         "so there is no depth to scale.");
        if (rule.mesh.empty() && rule.bonds.empty())
            logging::die("ReactionRuleReader: COUPLE needs a bond being MADE to scale by, and this rule "
                         "declares neither a MESH nor a BOND.");
    }

    // THE .psite's TRAP, REFUSED HERE. Its angular factor was skipped when a
    // site was absent, and a factor that can only reduce a score, skipped,
    // passes the end automatically: a table missing one line made that
    // residue's bonds form MORE readily than a declared one, and said nothing.
    // A PAIR end with no SITE cannot be weighed, so the file is refused.
    auto hasSite = [&](const std::string & label)
    { return std::any_of(rule.sites.begin(), rule.sites.end(),
                         [&](const ReactionSite & s) { return s.label == label; }); };
    auto isFreeRotor = [&](const std::string & label)
    { return std::find(rule.freeRotors.begin(), rule.freeRotors.end(), label) != rule.freeRotors.end(); };
    for (const ReactionBond & bond : rule.bonds)
    {
        require(bond.first, "BOND");
        require(bond.second, "BOND");
        if (bond.first == bond.second)
            logging::die("ReactionRuleReader: reaction '%s': BOND %s %s bonds an atom to itself (before line %d)",
                         rule.name.c_str(), bond.first.c_str(), bond.second.c_str(), id);
    }

    for (const ReactionCharge & charge : rule.charges)
        require(charge.label, "CHARGE");

    for (const std::string & label : rule.freeRotors)
    {
        require(label, "FREEROTOR");
        // Declaring it free AND giving it a direction is a contradiction, and
        // the point of the record is that an omission can be told from a
        // decision. Both at once is neither.
        if (hasSite(label))
            logging::die("ReactionRuleReader: reaction '%s': '%s' is declared a FREEROTOR and also given a SITE. "
                         "A free rotor's orientation is deliberately not a criterion; a SITE makes it one (before "
                         "line %d)",
                         rule.name.c_str(), label.c_str(), id);
    }

    if (rule.weight > 0.0f)
    {
        if (!hasSite(rule.pairFirst) && !isFreeRotor(rule.pairFirst))
            logging::die("ReactionRuleReader: reaction '%s' asks for WEIGHT %.2f but gives '%s' no SITE, so that end "
                         "cannot be weighed. A skipped factor passes, which is how a half-filled table loosens the "
                         "criterion (before line %d)",
                         rule.name.c_str(), static_cast<double>(rule.weight), rule.pairFirst.c_str(), id);
        if (!hasSite(rule.pairSecond) && !isFreeRotor(rule.pairSecond))
            logging::die("ReactionRuleReader: reaction '%s' asks for WEIGHT %.2f but gives '%s' no SITE, so that end "
                         "cannot be weighed (before line %d)",
                         rule.name.c_str(), static_cast<double>(rule.weight), rule.pairSecond.c_str(), id);
    }

    // AN ENERGY WITH NOTHING TO PUT IT IN. There are two places a reaction can
    // spend it and they are mutually exclusive: a STROKE, where it scales the
    // targets of springs that already exist, or the bonds the reaction MAKES,
    // where it sets the stiffness a new spring is born with at the product's own
    // rest length. The second is the one a bond-forming reaction wants -- it
    // delivers the declared number as mechanical work and nothing external pays
    // for it -- so a LENGTH over a two-atom MESH, or any BOND record, is enough
    // to receive it. ENERGY still never SCALES a mesh's rest lengths: scaling
    // them makes its pairwise distances unrealisable by any arrangement of its
    // atoms.
    bool receives = !rule.stroke.empty() || !rule.bonds.empty();
    if (!receives && rule.mesh.size() == 2)
        for (const ReactionInternal & internal : rule.internals)
            if (internal.label.size() == 2)
                receives = true;
    // AN ENDERGONIC REACTION CANNOT BE DRIVEN BY THIS MECHANISM, and saying so
    // is better than treating the sign as "no energy declared". The energy is
    // delivered as the STRAIN a spring is born holding, and strain has no sign:
    // a condensation of two free amino acids is +8 to +16 kJ/mol uphill and has
    // nothing to release. Such a reaction belongs in a template with no ENERGY
    // at all, whose bond is closed by the geometric ramp and whose cost the
    // engine then reports.
    if (rule.energy < 0.0)
        logging::die("ReactionRuleReader: reaction '%s' declares ENERGY %.2f kJ/mol. ENERGY is the energy the "
                     "reaction RELEASES and is delivered as strain, so it cannot be negative: an uphill reaction "
                     "has nothing to give and should declare no ENERGY (before line %d)",
                     rule.name.c_str(), rule.energy, id);

    if (rule.energy != 0.0 && !receives)
        logging::die("ReactionRuleReader: reaction '%s' declares ENERGY %.2f kJ/mol but nothing to put it in. It "
                     "needs a STROKE, a BOND, or a LENGTH over a two-atom MESH -- something whose rest length "
                     "differs from where the atoms start, since that difference is what carries the energy "
                     "(before line %d)",
                     rule.name.c_str(), rule.energy, id);

    if (rule.mesh.empty() && rule.stroke.empty())
        logging::die("ReactionRuleReader: reaction '%s' has no MESH and no STROKE, so nothing becomes true when it "
                     "fires (before line %d)",
                     rule.name.c_str(), id);
}

void ReactionRuleReader::read()
{
    safeOpen();

    std::string buffer;
    size_t line_id = 0;
    while (_instream)
    {
        line_id++;
        std::getline(_instream, buffer);
        buffer = biospring::utils::string::trim(buffer);
        if (!buffer.empty() && buffer[0] != '#')
            _parse_line(buffer, line_id);
    }
    close();

    if (_rules.empty())
        logging::die("ReactionRuleReader: %s declares no reaction", _filename.c_str());
    _validate(_rules.back(), line_id);

    logging::info("ReactionRuleReader: read %d reaction(s) from %s.", static_cast<int>(_rules.size()),
                  _filename.c_str());
}

} // namespace io
} // namespace biospring
