#include "IO/DonorAcceptorRuleReader.h"
#include "IO/LobeSpec.h"

#include "logging.h"
#include "utils/string.hpp"

namespace biospring
{
namespace io
{

void DonorAcceptorRuleReader::_parse_line(const std::string & line, size_t line_id)
{
    auto tokens = utils::string::split(line);

    // GROUP <name> <welldepth> <equilibrium> <width>: a named set of Morse
    // parameters. See HydrogenBondGroup for why a PAIR has to opt into it at
    // both ends.
    if (!tokens.empty() && tokens[0] == "GROUP")
    {
        if (tokens.size() != 5)
            logging::die("DonorAcceptorRuleReader: line %d: GROUP takes a name and three numbers "
                         "(welldepth kJ.mol-1, equilibrium A, width A-1), found %d tokens",
                         static_cast<int>(line_id), static_cast<int>(tokens.size()));
        HydrogenBondGroup group;
        group.name = tokens[1];
        if (!utils::string::from_string(group.welldepth, tokens[2]) ||
            !utils::string::from_string(group.equilibrium, tokens[3]) ||
            !utils::string::from_string(group.width, tokens[4]))
            logging::die("DonorAcceptorRuleReader: line %d: GROUP '%s' has a parameter that is not a number",
                         static_cast<int>(line_id), group.name.c_str());
        if (group.welldepth <= 0.0f || group.equilibrium <= 0.0f || group.width <= 0.0f)
            logging::die("DonorAcceptorRuleReader: line %d: GROUP '%s' needs all three parameters > 0",
                         static_cast<int>(line_id), group.name.c_str());
        for (const auto & known : _groups)
            if (known.name == group.name)
                logging::die("DonorAcceptorRuleReader: line %d: GROUP '%s' is declared twice",
                             static_cast<int>(line_id), group.name.c_str());
        _groups.push_back(group);
        return;
    }

    // A '@name' token says which GROUP this site belongs to. Taken out before
    // anything else, so the columns that follow keep their positions and a
    // table written before groups existed reads exactly the same.
    std::string group;
    for (size_t k = tokens.size(); k-- > 0;)
        if (!tokens[k].empty() && tokens[k][0] == '@')
        {
            if (!group.empty())
                logging::die("DonorAcceptorRuleReader: line %d: a site may name only one group",
                             static_cast<int>(line_id));
            group = tokens[k].substr(1);
            if (group.empty())
                logging::die("DonorAcceptorRuleReader: line %d: '@' names no group", static_cast<int>(line_id));
            tokens.erase(tokens.begin() + static_cast<long>(k));
        }

    if (tokens.size() < 4 || tokens.size() > 6)
    {
        logging::die("DonorAcceptorRuleReader: line %d: invalid number of tokens (expected 4 to 6, found %d)",
                     static_cast<int>(line_id), static_cast<int>(tokens.size()));
    }

    const std::string & resname = tokens[0];
    const std::string & atomname = tokens[1];

    DonorAcceptorRole entry;
    if (!utils::string::from_string(entry.donorCapacity, tokens[2]))
        logging::die("DonorAcceptorRuleReader: line %d: invalid donor capacity '%s' (expected a count)",
                     static_cast<int>(line_id), tokens[2].c_str());
    if (!utils::string::from_string(entry.acceptorCapacity, tokens[3]))
        logging::die("DonorAcceptorRuleReader: line %d: invalid acceptor capacity '%s' (expected a count)",
                     static_cast<int>(line_id), tokens[3].c_str());
    if (tokens.size() >= 5)
        entry.antecedent = tokens[4];
    // A second antecedent turns the direction into the bisector's opposite,
    // which is exact for a planar sp2 site with two heavy neighbours -- see
    // DonorAcceptorRole. A '~' prefix says the atom is a PLANE reference
    // instead, for a site with one heavy neighbour and two hydrogens or two
    // lone pairs, whose directions are the two lobes at +/- 62 degrees.
    if (tokens.size() == 6)
        entry.antecedent2 =
            parse_lobe_spec(tokens[5], entry.lobeMode, entry.lobeAngle, "DonorAcceptorRuleReader", line_id);

    entry.group = group;
    _roles[{resname, atomname}] = entry;
}

void DonorAcceptorRuleReader::read()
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
}

std::string DonorAcceptorRuleReader::_plainName(const spn::Particle & p) const
{
    // What the reduction recorded, and nothing else. It was resolved at BUILD
    // time by the code that had the .grp in front of it, so there is nothing
    // left to translate and nothing to guess. Empty means nothing renamed this
    // particle, in which case its own name IS the one a table names.
    return p.getOriginalName().empty() ? p.getName() : p.getOriginalName();
}

const DonorAcceptorRole * DonorAcceptorRuleReader::roleFor(const std::string & resname, const std::string & name,
                                                           const std::string & originalname) const
{
    // The name the topology carries first, then the name it carried before a
    // .grp renamed it. The second is what lets a table in plain atom names
    // apply to a reduced topology; the shipped tables name groups, so it is the
    // first that hits.
    for (const std::string & atom : {name, originalname.empty() ? name : originalname})
    {
        const auto it = _roles.find({resname, atom});
        if (it != _roles.end())
            return &it->second;
    }
    return nullptr;
}

const DonorAcceptorRole * DonorAcceptorRuleReader::_roleFor(const spn::Particle & p) const
{
    // Delegates, so the network path and mergespn cannot drift apart on which
    // atoms a table covers.
    return roleFor(p.getResName(), p.getName(), p.getOriginalName());
}

void DonorAcceptorRuleReader::tagParticles(spn::SpringNetwork & spn) const
{
    // The named Morse parameters, in the order they were declared: a site's
    // group index is 1-based into this, and 0 means the force field's own.
    std::vector<spn::SpringNetwork::HydrogenBondParameters> groups;
    for (const HydrogenBondGroup & g : _groups)
        groups.push_back({g.welldepth, g.equilibrium, g.width});
    spn.setHydrogenBondGroups(groups);

    // Said once, and only when it matters: a topology reduced by a .grp before
    // the reduction recorded what it renamed cannot be matched against a table
    // that names atoms, and nothing at run time can repair that -- the .grp is
    // not here and guessing is what this replaced. Rebuilding with pdb2spn is
    // the fix, and it is the whole fix.
    {
        bool renamed = false, recorded = false;
        for (unsigned i = 0; i < spn.getNumberOfParticles(); ++i)
            if (!spn.getParticle(i).getOriginalName().empty())
            {
                recorded = true;
                break;
            }
        // A plain '-'/'+' antecedent is the one thing that cannot work without
        // it, so its presence in the table is what makes this worth saying.
        for (const auto & entry : _roles)
            if ((!entry.second.antecedent.empty() && (entry.second.antecedent[0] == '-' ||
                                                      entry.second.antecedent[0] == '+')) ||
                (!entry.second.antecedent2.empty() && (entry.second.antecedent2[0] == '-' ||
                                                       entry.second.antecedent2[0] == '+')))
            {
                renamed = true;
                break;
            }
        if (renamed && !recorded)
            logging::warning("DonorAcceptorRuleReader: this topology records no pre-reduction atom names, so a "
                             "'-'/'+' antecedent cannot be resolved and those sites stay undirected. Rebuild it "
                             "with pdb2spn, which records them.");
    }

    unsigned nb_donors = 0;
    unsigned nb_acceptors = 0;
    unsigned nb_directed = 0;
    unsigned nb_missing_antecedent = 0;
    unsigned nb_bisector = 0;
    unsigned nb_cone = 0;
    unsigned nb_lobes = 0;

    // (chain, residue id, atom name) -> particle index, so a rule's
    // antecedent column can be resolved inside its own residue. Built once:
    // the alternative is a rescan of every particle per antecedent.
    std::map<std::tuple<std::string, int, std::string>, unsigned> by_atom;
    // Second index, keyed on the atom name with its residue-code prefix
    // stripped: amber.grp names ALA's carbonyl AC and Arg's RC, so "the
    // previous residue's C" cannot be written as one fixed type. Dropping the
    // first character recovers the plain PDB name (AC -> C, ACA -> CA), which
    // is what a cross-residue antecedent names.
    std::map<std::tuple<std::string, int, std::string>, unsigned> by_plain;
    for (unsigned i = 0; i < spn.getNumberOfParticles(); ++i)
    {
        const spn::Particle & p = spn.getParticle(i);
        by_atom.emplace(std::make_tuple(p.getChainName(), p.getResId(), p.getName()), i);
        by_plain.emplace(std::make_tuple(p.getChainName(), p.getResId(), _plainName(p)), i);
    }

    // Resolves one antecedent name, which may carry a CHARMM-style "-"/"+"
    // prefix for the previous/next residue -- the same convention .rbody and
    // .bi.ff use. A prefixed name is matched on the plain atom name, since
    // the type of an atom in another residue depends on that residue.
    auto resolve = [&](const spn::Particle & self, const std::string & name) -> int {
        if (name.empty())
            return -1;
        const char prefix = name[0];
        if (prefix == '-' || prefix == '+')
        {
            const int rid = self.getResId() + (prefix == '+' ? 1 : -1);
            const auto f = by_plain.find(std::make_tuple(self.getChainName(), rid, name.substr(1)));
            return f == by_plain.end() ? -1 : static_cast<int>(f->second);
        }
        // The carried name first, then the plain one. BOTH are needed: a table
        // keyed by amber.grp's types writes this antecedent 'ACA', a table in
        // plain names writes it 'CA', and the same table has to work on a
        // reduced topology and an unreduced one. Trying only the carried name
        // silently left every unprefixed antecedent of a plain table
        // unresolved -- measured on the three-resolution ribosome: 1459
        // directional sites instead of 1548, with no error of any kind.
        const auto key = std::make_tuple(self.getChainName(), self.getResId(), name);
        const auto own = by_atom.find(key);
        if (own != by_atom.end())
            return static_cast<int>(own->second);
        const auto plain = by_plain.find(key);
        return plain == by_plain.end() ? -1 : static_cast<int>(plain->second);
    };

    for (unsigned i = 0; i < spn.getNumberOfParticles(); ++i)
    {
        spn::Particle & p = spn.getParticle(i);
        const DonorAcceptorRole * role = _roleFor(p);
        if (role == nullptr)
            continue;
        const DonorAcceptorRole & entry = *role;

        p.setDonorCapacity(entry.donorCapacity);
        p.setAcceptorCapacity(entry.acceptorCapacity);
        if (!entry.group.empty())
        {
            int index = 0;
            for (size_t g = 0; g < _groups.size(); ++g)
                if (_groups[g].name == entry.group)
                    index = static_cast<int>(g) + 1;
            if (index == 0)
                logging::die("DonorAcceptorRuleReader: %s:%s names group '%s', which no GROUP line declares",
                             p.getResName().c_str(), p.getName().c_str(), entry.group.c_str());
            p.setHydrogenBondGroup(index);
        }
        if (entry.donorCapacity > 0)
            ++nb_donors;
        if (entry.acceptorCapacity > 0)
            ++nb_acceptors;

        if (entry.antecedent.empty())
            continue;
        const int anc = resolve(p, entry.antecedent);
        if (anc < 0)
        {
            ++nb_missing_antecedent;
            continue;
        }
        p.setAntecedentIndex(anc);
        ++nb_directed;

        // The CONE form names no second atom at all -- its azimuth is free, so
        // the direction is read off the bond -- which is why it is set before
        // the resolution below and not by it.
        if (entry.lobeMode == spn::Particle::HBOND_LOBES_CONE)
        {
            p.setLobes(entry.lobeMode, entry.lobeAngle);
            ++nb_cone;
            continue;
        }

        // The second antecedent is optional and its absence is not an error:
        // a chain's first residue has no previous one, and the site simply
        // falls back to the single-antecedent direction.
        const int anc2 = resolve(p, entry.antecedent2);
        if (anc2 >= 0)
        {
            p.setAntecedentIndex2(anc2);
            p.setLobes(entry.lobeMode, entry.lobeAngle);
            if (entry.lobeMode != spn::Particle::HBOND_LOBES_NONE)
                ++nb_lobes;
            else
                ++nb_bisector;
        }
    }

    // THE DONOR'S OWN HYDROGEN, resolved from the topology and from no table, for
    // the same reason the glycosidic frame is: which hydrogen hangs off a donor is
    // a fact about the structure, not a parameter anyone could tune. A neighbour
    // of mass under 2 Da within 1.5 A, inside the same residue -- the only mass
    // under 4 Da in any of these topologies is 1.008, and the next hydrogen along
    // sits about 2 A away, so neither test is close to its margin.
    //
    // ONLY when the site carries EXACTLY ONE. Two or three equivalent hydrogens
    // are what the lobe and cone forms were built for; see
    // ParticleProperties::HBOND_LOBES_HYDROGEN for what that costs and why
    // lifting it needs an array rather than an index.
    {
        std::map<std::tuple<std::string, int>, std::vector<unsigned>> inresidue;
        for (unsigned i = 0; i < spn.getNumberOfParticles(); ++i)
        {
            const spn::Particle & p = spn.getParticle(i);
            inresidue[std::make_tuple(p.getChainName(), static_cast<int>(p.getResId()))].push_back(i);
        }
        unsigned nb_named = 0, nb_several = 0, nb_none = 0;
        for (unsigned i = 0; i < spn.getNumberOfParticles(); ++i)
        {
            spn::Particle & p = spn.getParticle(i);
            if (p.donorCapacity() <= 0)
                continue;
            int found = -1;
            unsigned count = 0;
            for (const unsigned j : inresidue[std::make_tuple(p.getChainName(), static_cast<int>(p.getResId()))])
            {
                if (j == i)
                    continue;
                const spn::Particle & q = spn.getParticle(j);
                if (q.getMass() >= 2.0f)
                    continue;
                if ((q.getPosition() - p.getPosition()).norm() >= 1.5f)
                    continue;
                ++count;
                found = static_cast<int>(j);
            }
            if (count == 1)
            {
                p.setDonorHydrogenIndex(found);
                ++nb_named;
            }
            else if (count > 1)
                ++nb_several;
            else
                ++nb_none;
        }
        if (nb_named + nb_several > 0)
            logging::info("Donor hydrogens: %d donor(s) name their own hydrogen and will use it instead of a "
                          "reconstruction, %d carry several and keep their lobe or cone form, %d carry none "
                          "(a coarse bead, or a topology without hydrogens).",
                          nb_named, nb_several, nb_none);
    }

    // THE GLYCOSIDIC FRAME, resolved from the topology itself and from no table
    // at all: the glycosidic bond is C1'-N9 in a purine and C1'-N1 in a
    // pyrimidine, which is the definition of the bond and not a parameter
    // anyone could tune. A residue carrying a C1' and an N9 is a purine; one
    // carrying a C1' and an N1 but no N9 is a pyrimidine. Everything else --
    // every amino acid, every coarse bead standing for a whole residue, every
    // ion -- has neither and gets no frame, which is what makes the
    // isostericity factor leave protein bonds untouched to the bit.
    //
    // Resolved once per RESIDUE and written onto all of its particles, because
    // the factor is asked for it from the bonded atom, which is a base nitrogen
    // or oxygen and never the sugar carbon itself.
    //
    // Keyed on (chain, residue id) like `resolve` above, and inheriting its
    // assumption that the pair is unique in the network -- true of every
    // topology pdb2spn and mergespn produce, since a merge renames colliding
    // chains.
    {
        std::map<std::tuple<std::string, int>, std::pair<int, int>> frame;
        unsigned nb_purine = 0, nb_pyrimidine = 0, nb_cglycoside = 0, nb_unbonded = 0;
        for (unsigned i = 0; i < spn.getNumberOfParticles(); ++i)
        {
            const spn::Particle & p = spn.getParticle(i);
            const auto key = std::make_tuple(p.getChainName(), static_cast<int>(p.getResId()));
            if (frame.count(key))
                continue;
            const auto c1 = by_plain.find(std::make_tuple(p.getChainName(), p.getResId(), std::string("C1'")));
            if (c1 == by_plain.end())
            {
                frame.emplace(key, std::make_pair(-1, -1));
                continue;
            }
            // WHICH atom the base hangs from is decided by the BOND LENGTH, not
            // by the residue's name or by the order the candidates are tried.
            // N9 for a purine, N1 for a pyrimidine -- and C5 for a
            // C-glycoside, which is what pseudouridine is. Measured on 8PKL's
            // A-site tRNA, residue 55 PSU: C5 at 1.56 A and N1 at 3.98 A. A
            // rule that tried N9 then N1 gave it N1, so lambda was built on an
            // atom the sugar is not bonded to at all -- and a tRNA carries
            // several pseudouridines. H2U, G7M and 5MU in the same chain are
            // correct either way (1.48, 1.46, 1.48 A), which is exactly why
            // the defect would not have shown up on them.
            //
            // So: the closest candidate, and only if it is within 1.8 A. That
            // also refuses a residue whose sugar or base is incomplete rather
            // than measuring an angle to whatever atom happened to be named.
            const char * candidates[] = {"N9", "N1", "C5"};
            const Vector3f & c1pos = spn.getParticle(c1->second).getPosition();
            int chosen = -1;
            float chosen_d = 1.8f;
            const char * chosen_name = nullptr;
            for (const char * cand : candidates)
            {
                const auto it = by_plain.find(std::make_tuple(p.getChainName(), p.getResId(), std::string(cand)));
                if (it == by_plain.end())
                    continue;
                const float d = (spn.getParticle(it->second).getPosition() - c1pos).norm();
                if (d < chosen_d)
                {
                    chosen_d = d;
                    chosen = static_cast<int>(it->second);
                    chosen_name = cand;
                }
            }
            if (chosen < 0)
            {
                ++nb_unbonded;
                frame.emplace(key, std::make_pair(-1, -1));
                continue;
            }
            frame.emplace(key, std::make_pair(static_cast<int>(c1->second), chosen));
            if (std::string(chosen_name) == "N9")
                ++nb_purine;
            else if (std::string(chosen_name) == "N1")
                ++nb_pyrimidine;
            else
                ++nb_cglycoside;
        }
        unsigned nb_framed = 0;
        for (unsigned i = 0; i < spn.getNumberOfParticles(); ++i)
        {
            spn::Particle & p = spn.getParticle(i);
            const auto f = frame.find(std::make_tuple(p.getChainName(), static_cast<int>(p.getResId())));
            if (f == frame.end() || f->second.first < 0)
                continue;
            p.setGlycosidicFrame(f->second.first, f->second.second);
            ++nb_framed;
        }
        if (nb_purine + nb_pyrimidine + nb_cglycoside > 0)
            logging::info("Glycosidic frames: %d purine(s) (C1'-N9), %d pyrimidine(s) (C1'-N1) and %d "
                          "C-glycoside(s) (C1'-C5, pseudouridine), covering %d particle(s). A site without one is "
                          "left untouched by the isostericity factor.",
                          nb_purine, nb_pyrimidine, nb_cglycoside, nb_framed);
        if (nb_unbonded > 0)
            logging::warning("DonorAcceptorRuleReader: %d residue(s) carry a C1' but no N9, N1 or C5 within 1.8 A of "
                             "it, so they get no glycosidic frame and the isostericity factor leaves their bonds "
                             "alone. An incomplete base or a naming the tables do not cover.",
                             nb_unbonded);
    }

    logging::info("Hydrogen bond tagging: %d donor(s), %d acceptor(s) among %d particles, %d with a resolved "
                  "antecedent (directional), %d of them with a bisector (two heavy neighbours, one direction), "
                  "%d with two lobes (one heavy neighbour, two directions), %d with a cone (one heavy "
                  "neighbour, a rotating group, every azimuth).",
                  nb_donors, nb_acceptors, spn.getNumberOfParticles(), nb_directed, nb_bisector, nb_lobes,
                  nb_cone);
    if (nb_missing_antecedent > 0)
        logging::warning("DonorAcceptorRuleReader: %d particle(s) name an antecedent absent from their residue -- "
                         "left undirected (distance-only), not an error.",
                         nb_missing_antecedent);
}

} // namespace io
} // namespace biospring
