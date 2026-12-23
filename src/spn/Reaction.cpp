#include "spn/Reaction.h"


#include <array>
#include <map>
#include <vector>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <set>
#include <string>

#include "IO/ReduceRuleReader.h"
#include "IO/ReactionRuleReader.h"
#include "forcefield/energy/hydrogenbond.hpp"
#include "logging.h"
#include "spn/SpringNetwork.h"
#include "utils.hpp"

namespace biospring
{

// A BOND AND A 1-3 PAIR ARE THE SAME THING TO THE MESH, and the length is what
// tells them apart. --rigidbody springs every valence angle as well as every
// bond, so "is there a spring between these two" answers yes for an atom two
// bonds away: a free amino acid's N is a spring neighbour of its own C through
// the angle N-CA-C, and a peptide hydrolysis asking for "the N bonded to this
// carbonyl" found THAT one and fired on a free leucine.
//
// A real bond measures 1.2 to 1.9 A -- methionine's C-S, the longest in these
// force fields, is 1.820 -- while a 1-3 pair between heavy atoms starts around
// 2.2. So 2.0 A separates them, and this tree already cuts at a length
// elsewhere for the same reason: 081's cleanup drops any spring whose
// equilibrium passes 4.5 A, on the stated grounds that "a bond is 1.2-1.6 A and
// a 1-3 pair at most 3.2".
static bool isRealBond(const spn::SpringNetwork & network, unsigned a, unsigned b)
{
    const float BOND_MAX = 2.0f;   // A
    const auto neighbours = network.getParticle(a).getSpringNeighbors();
    const auto entry = neighbours.find(b);
    if (entry == neighbours.end() || entry->second == nullptr)
        return false;
    return entry->second->getEquilibrium() <= BOND_MAX;
}

namespace spn
{

namespace
{

// The peptide bond's OWN internal coordinates, Engh & Huber (1991). Only the
// three that describe the BOND: everything else about the two residues is
// already in the structure, and taking it from a table instead is exactly what
// made the product strained -- see referenceGeometry below.
const float PEPTIDE_CN = 1.329f;         // A
const float PEPTIDE_CA_C_N = 116.2f;     // deg, at the carbonyl carbon
const float PEPTIDE_C_N_CA = 121.7f;     // deg, at the amine nitrogen
// omega (CA-C-N-CA) is 180 by construction below, and the unit is trans.

// Where the fifteen springs of a new peptide plane should END UP, as POSITIONS
// for the group's atoms.
//
// WHY NOT A TABLE OF FIFTEEN DISTANCES. Six points in space have fifteen
// pairwise distances, which is exactly enough to fix them up to a reflection --
// so a table determines omega completely, and the first version of this used
// one, taken from a fully idealised trans plane. It came out 17.3 degrees from
// trans, with the six atoms 0.195 A off coplanar.
//
// The reason is that six of those fifteen pairs are INTERNAL to one residue or
// the other, are already sprung by the _CA group, and therefore keep the rest
// length the structure gave them -- they are never ramped. The idealised table
// set the other nine from a geometry those six do not have. Measured on two
// alanines: the residue's own amide hydrogen sits at 108.6 degrees of N-CA
// where the table assumed 119.1, so H...CA was 2.023 A against a table that had
// built its cross terms around 2.104. The fifteen distances were then not
// realisable by any arrangement of six points, and the mesh settled in the
// least-bad strained one, which is what twisted omega. Making that ONE distance
// consistent took omega from 162.7 to -174.2 degrees and the out-of-plane error
// from 0.195 to 0.049 A.
//
// So the reference is BUILT, from what is actually there: each residue keeps
// its own geometry exactly, and only their relative placement comes from the
// table. The fifteen distances are then realisable by construction.
//
// Returns false when the group does not name the four atoms the construction
// needs, which is how a rule that is not a peptide plane opts out of the ramp
// rather than being drawn towards a geometry that means nothing for it.
// normalize() is in place and returns void, so this keeps each direction one
// expression instead of three statements.
Vector3f unitOf(const Vector3f & v)
{
    Vector3f u = v;
    u.normalize();
    return u;
}

bool referenceGeometry(const std::vector<Vector3f> & position, const std::vector<std::string> & refname,
                       const std::string & electrophile, const std::string & nucleophile,
                       std::vector<Vector3f> & reference)
{
    const auto find = [&](const std::string & want) {
        for (size_t k = 0; k < refname.size(); ++k)
            if (refname[k] == want)
                return static_cast<int>(k);
        return -1;
    };
    const int iCA1 = find("CA"), iC = find(electrophile), iO = find("O");
    const int iN = find("+" + nucleophile), iCA2 = find("+CA");
    if (iCA1 < 0 || iC < 0 || iN < 0 || iCA2 < 0)
        return false;

    const Vector3f C = position[iC];
    const Vector3f uCA = unitOf(position[iCA1] - C);
    // The carbonyl's own sp2 plane, which the new bond lies in. Without an
    // oxygen in the group there is no plane to inherit, so any perpendicular
    // will do: the result is still planar, just not tied to the carbonyl.
    Vector3f normal = iO >= 0 ? (uCA ^ (position[iO] - C)) : Vector3f(0.0f, 0.0f, 0.0f);
    if (normal.norm() < 1e-4f)
    {
        const Vector3f trial = std::abs(uCA.getX()) < 0.9f ? Vector3f(1.0f, 0.0f, 0.0f) : Vector3f(0.0f, 1.0f, 0.0f);
        normal = uCA ^ trial;
    }
    normal = unitOf(normal);
    const Vector3f inplane = unitOf(normal ^ uCA);

    const float a1 = PEPTIDE_CA_C_N * static_cast<float>(M_PI) / 180.0f;
    // Two directions make that angle with C->CA; the nitrogen takes the one
    // AWAY from the oxygen, which is the only thing that distinguishes them.
    Vector3f dirN = uCA * std::cos(a1) + inplane * std::sin(a1);
    if (iO >= 0 && dirN.dot(unitOf(position[iO] - C)) > 0.0f)
        dirN = uCA * std::cos(a1) - inplane * std::sin(a1);
    const Vector3f N = C + dirN * PEPTIDE_CN;

    // The second alpha carbon, at the residue's OWN N-CA length, trans across
    // the new bond: of the two in-plane choices, the one that puts it on the
    // far side from the first alpha carbon.
    const Vector3f uNC = unitOf(C - N);
    const Vector3f inplane2 = unitOf(normal ^ uNC);
    const float a2 = PEPTIDE_C_N_CA * static_cast<float>(M_PI) / 180.0f;
    const float lNCA = (position[iCA2] - position[iN]).norm();
    const Vector3f plus = N + (uNC * std::cos(a2) + inplane2 * std::sin(a2)) * lNCA;
    const Vector3f minus = N + (uNC * std::cos(a2) - inplane2 * std::sin(a2)) * lNCA;
    const Vector3f CA2 = (plus - position[iCA1]).norm() > (minus - position[iCA1]).norm() ? plus : minus;

    // Everything else on the amine side rides along: that residue is a rigid
    // body here, so its remaining atoms are placed by the same rotation that
    // takes its own (N, CA) onto the two positions just built. The spin about
    // that axis is fixed by putting the amide hydrogen IN the peptide plane,
    // on the side away from the second alpha carbon -- which is the trans amide.
    const Vector3f e1 = unitOf(position[iCA2] - position[iN]);
    const Vector3f E1 = unitOf(CA2 - N);
    Vector3f e2, E2;
    int spin = -1;
    for (size_t k = 0; k < refname.size(); ++k)
        if (refname[k].size() > 1 && refname[k][0] == '+' && static_cast<int>(k) != iN &&
            static_cast<int>(k) != iCA2)
        {
            spin = static_cast<int>(k);
            break;
        }
    if (spin >= 0)
    {
        const Vector3f v = position[spin] - position[iN];
        e2 = v - e1 * e1.dot(v);
        if (e2.norm() < 1e-4f)
            spin = -1;
        else
            e2 = unitOf(e2);
    }
    if (spin < 0)
    {
        // Nothing to orient by: any perpendicular keeps the construction valid.
        const Vector3f trial = std::abs(e1.getX()) < 0.9f ? Vector3f(1.0f, 0.0f, 0.0f) : Vector3f(0.0f, 1.0f, 0.0f);
        e2 = unitOf(e1 ^ trial);
        E2 = unitOf(E1 ^ trial);
    }
    else
    {
        // Which of the two in-plane perpendiculars, and the answer is NOT
        // "the one pointing at the first alpha carbon". E2 is perpendicular to
        // N->CA, while the side an amide hydrogen sits on is a rotation about
        // C->N -- a different axis. Testing against the wrong one put the
        // hydrogen trans to the first alpha carbon instead of cis, i.e. on top
        // of the second one, and the mesh then had to compromise between that
        // and omega: it settled 15 degrees off trans.
        //
        // So both signs are built and the one that makes the spin atom CIS to
        // the first alpha carbon across the new bond wins -- omega(CA, C, N, H)
        // near 0, which is what a trans amide is.
        const Vector3f perp = unitOf(normal ^ E1);
        float best = 0.0f;
        for (int sign = 0; sign < 2; ++sign)
        {
            const Vector3f candidate = sign == 0 ? perp : perp * -1.0f;
            const Vector3f third = E1 ^ candidate;
            const Vector3f v = position[spin] - position[iN];
            const Vector3f placed =
                N + E1 * v.dot(e1) + candidate * v.dot(e2) + third * v.dot(e1 ^ e2);
            // cos of the CA-C-N-spin dihedral, which is all the sign needs.
            const Vector3f axis = unitOf(N - C);
            const Vector3f a = position[iCA1] - C;
            const Vector3f b = placed - N;
            const Vector3f pa = a - axis * a.dot(axis);
            const Vector3f pb = b - axis * b.dot(axis);
            const float cosine = pa.norm() > 1e-6f && pb.norm() > 1e-6f ? pa.dot(pb) / (pa.norm() * pb.norm()) : 0.0f;
            if (sign == 0 || cosine > best)
            {
                best = cosine;
                E2 = candidate;
            }
        }
    }
    const Vector3f e3 = e1 ^ e2;
    const Vector3f E3 = E1 ^ E2;

    reference.assign(position.begin(), position.end());
    reference[iN] = N;
    reference[iCA2] = CA2;
    for (size_t k = 0; k < refname.size(); ++k)
    {
        if (refname[k].empty() || refname[k][0] != '+' || static_cast<int>(k) == iN || static_cast<int>(k) == iCA2)
            continue;
        const Vector3f v = position[k] - position[iN];
        reference[k] = N + E1 * v.dot(e1) + E2 * v.dot(e2) + E3 * v.dot(e3);
    }
    return true;
}

unsigned long long pairKey(unsigned a, unsigned b)
{
    return (static_cast<unsigned long long>(a) << 32) | static_cast<unsigned long long>(b);
}

// Whether two table indices name the same curve. A merged network may hold the
// same curve under many indices -- Topology interns them now, but a .nc
// assembled by hand or written before that still can -- so the pattern this
// term learns has to be told apart by what a table CONTAINS, never by where it
// sits.
bool sameCurve(const std::vector<SpringNetwork::TorsionTable> & tables, unsigned i, unsigned j)
{
    if (i == j)
        return true;
    if (i >= tables.size() || j >= tables.size())
        return false;
    const SpringNetwork::TorsionTable & a = tables[i];
    const SpringNetwork::TorsionTable & b = tables[j];
    return a.bins == b.bins && a.energy == b.energy && a.torque == b.torque;
}

// The deepest well a curve describes, for saying how far apart two that
// disagree actually are.
float curveSpan(const std::vector<SpringNetwork::TorsionTable> & tables, unsigned i)
{
    if (i >= tables.size() || tables[i].energy.empty())
        return 0.0f;
    const auto bounds = std::minmax_element(tables[i].energy.begin(), tables[i].energy.end());
    return *bounds.second - *bounds.first;
}

} // namespace

void Reaction::setup(SpringNetwork & network, const configuration::ReactionSetting & settings)
{
    _enabled = false;
    if (!settings.enable)
        return;

    _settings = settings;

    if (settings.path.empty())
        logging::die("reaction.enable is on but reaction.path names no .react file: a reaction is its two templates, "
                     "so there is nothing to fire.");
    if (settings.group.empty())
        logging::die("reaction.enable is on but reaction.group names no reaction: a .react may carry several, and a "
                     "run fires one.");

    io::ReactionRuleReader reader(settings.path);
    reader.read();
    const io::ReactionRule * found = reader.rule(settings.group);
    if (found == nullptr)
        logging::die("reaction.group = '%s': %s declares no reaction of that name.", settings.group.c_str(),
                     settings.path.c_str());
    _rule = *found;

    // The PAIR's two ends, by the name their ATOM records give. The reader has
    // already refused a PAIR whose ends are not declared, so these resolve.
    for (const io::ReactionAtom & atom : _rule.atoms)
    {
        if (atom.label == _rule.pairFirst)
        {
            _electrophilename = atom.name;
            _electrophileresidue = atom.residue;
        }
        if (atom.label == _rule.pairSecond)
        {
            _nucleophilename = atom.name;
            _nucleophileresidue = atom.residue;
        }
    }

    // The criteria come from the file now. They describe the chemistry, and a
    // .msp that set them could disagree with the templates they belong to.
    _distance = _rule.distance;
    _weight = _rule.weight;
    _dwellsteps = _rule.dwell;
    _ramp = _rule.ramp;
    _repeat = _rule.repeat;

    _hastranslation = false;
    // reaction.naming is now only for a topology built before the reduction
    // recorded what it renamed. A current one needs nothing: the name before
    // the renaming is in the .nc, put there by the only code that had the .grp.
    if (!settings.naming.empty())
    {
        reduce::ReduceRuleReader naming(settings.naming);
        naming.read();
        _translation = naming.rules();
        _hastranslation = true;
    }

    // Group the particles by residue, in topology order. The same grouping
    // RigidBodyBuilder makes at build time, and for the same reason: a rule
    // names atoms within a residue, so a residue has to be a set of indices
    // before any name can be resolved.
    _residues.clear();
    _residueof.assign(network.getNumberOfParticles(), 0);
    for (unsigned i = 0; i < network.getNumberOfParticles(); ++i)
    {
        const Particle & p = network.getParticle(i);
        const bool same = !_residues.empty() &&
                          network.getParticle(_residues.back().back()).getResId() == p.getResId() &&
                          network.getParticle(_residues.back().back()).getChainName() == p.getChainName();
        if (!same)
            _residues.emplace_back();
        _residues.back().push_back(i);
        _residueof[i] = static_cast<unsigned>(_residues.size() - 1);
    }

    // After the residues and before anything that asks about a site: the
    // resolution needs _residueof, and the candidate report below needs the
    // result.
    _sites.clear();
    _hassites = false;
    if (!_rule.sites.empty())
        _resolveSites(network);

    // The candidates: an atom of the right name, in a residue the rules cover,
    // whose terminus is not already used.
    _electrophiles.clear();
    _nucleophiles.clear();
    // A NAME IS NOT ALWAYS ENOUGH. 1QRA's Ras carries 389 atoms called "O" --
    // 223 waters and 166 backbone carbonyls -- and exactly one water attacks its
    // gamma phosphorus. A RESIDUE record on a PAIR end narrows it; with none,
    // every residue is accepted, which is what a cysteine sulfur wants.
    const auto inResidue = [&](unsigned i, const std::string & want)
    { return want.empty() || network.getParticle(i).getResName() == want; };

    for (unsigned i = 0; i < network.getNumberOfParticles(); ++i)
    {
        if (_isNamed(network, i, _electrophilename) && inResidue(i, _electrophileresidue) &&
            _isFree(network, i, _nucleophilename))
            _electrophiles.push_back(i);
        if (_isNamed(network, i, _nucleophilename) && inResidue(i, _nucleophileresidue) &&
            _isFree(network, i, _electrophilename))
            _nucleophiles.push_back(i);
    }

    logging::info("Reaction: %zu free %s and %zu free %s, rules '%s' group '%s'.", _electrophiles.size(),
                  _electrophilename.c_str(), _nucleophiles.size(), _nucleophilename.c_str(), settings.path.c_str(),
                  settings.group.c_str());
    if (_electrophiles.empty() || _nucleophiles.empty())
        logging::warning("Reaction '%s': one of the two candidate sets is empty, so nothing can ever react. Check "
                         "the PAIR record's two ATOM names against the names this network actually carries -- a "
                         "name resolves against the name carried and then the name carried before a .grp renamed "
                         "it, and ONLY A NETWORK WRITTEN STRAIGHT TO .nc HAS THE SECOND. A topology built through "
                         "an ASCII .cdl and ncgen has no 'originalnames' variable, so a template in plain PDB "
                         "names matches nothing there.",
                         _rule.name.c_str());

    // ONLY WHEN A WEIGHT IS ASKED FOR. The warning exists because a missing site
    // makes the angular factor be SKIPPED, and a factor that can only reduce a
    // score, skipped, passes the end -- so an omission loosens the criterion
    // instead of failing. With WEIGHT 0 there is no criterion to loosen: a
    // disulfide bridge is gated on its distance alone and wants no site at all,
    // and warning about it would be noise that teaches a reader to ignore the
    // warning that matters.
    //
    // BOTH ends are reported, because the factor is applied per end. The
    // electrophile additionally needs its two FACES where it is attacked on one
    // -- a nucleophile arriving edge-on through an sp2 plane cannot reach the
    // pi* at all -- so only that end is asked for lobes.
    if (_weight > 0.0f)
    {
        // WHAT MAKES A FACTOR COUNT IS AN ANTECEDENT, NOT A LOBE. The weight
        // below multiplies in each end whose site is VALID, and
        // hydrogenBondSite returns a valid site from a single antecedent -- its
        // direction is then the axis away from that antecedent, which is
        // exactly right for an apical attack at a phosphorus. Counting lobes
        // here instead told the nucleotide template that its WEIGHT was inert
        // and the factor SKIPPED when neither was true, which is the worst kind
        // of warning: it invites someone to distrust a correct result.
        unsigned sited = 0, lobed = 0, pointed = 0;
        for (unsigned i : _electrophiles)
        {
            const Site s = _siteInputs(network, i);
            if (s.antecedent < 0)
                continue;
            ++sited;
            if (s.mode != Particle::HBOND_LOBES_NONE)
                ++lobed;
        }
        // An end declared FREEROTOR has no direction ON PURPOSE, so saying so
        // is not news. The reader already refuses a label that is both free and
        // given a SITE, which is what keeps this from hiding an omission.
        const bool freenucleophile =
            std::find(_rule.freeRotors.begin(), _rule.freeRotors.end(), _rule.pairSecond) != _rule.freeRotors.end();
        for (unsigned i : _nucleophiles)
            if (_siteInputs(network, i).antecedent >= 0)
                ++pointed;
        if (lobed < _electrophiles.size() && sited == _electrophiles.size())
            logging::info("Reaction '%s': %s is aimed along its antecedent rather than out of a plane. That is the "
                          "apical approach a phosphorus takes; a carbonyl carbon needs the '^' form, since a "
                          "nucleophile arriving edge-on through an sp2 plane cannot reach the pi* at all.",
                          _rule.name.c_str(), _electrophilename.c_str());
        if (sited < _electrophiles.size())
            logging::warning("Reaction '%s': %zu of %zu %s atoms have no site at all, so for those the approach angle "
                             "cannot be evaluated and WEIGHT %.2f is inert -- the factor is SKIPPED, which makes the "
                             "reaction fire MORE readily, not less. Give that end a SITE, as "
                             "'SITE <label> <antecedent> [^<plane>:<angle>]'.",
                             _rule.name.c_str(), _electrophiles.size() - sited, _electrophiles.size(),
                             _electrophilename.c_str(), static_cast<double>(_weight));
        if (pointed < _nucleophiles.size() && !freenucleophile)
            logging::warning("Reaction '%s': %zu of %zu %s atoms have no direction, so for those the approach angle "
                             "at that end is not judged either. Give it a SITE, as 'SITE <label> <antecedent>' -- "
                             "and on an amine name all three bonded neighbours, 'SITE <label> <CA> <H> <H2>', "
                             "since one antecedent aims 70.53 deg off the lone pair and caps the factor at 1/9.",
                             _rule.name.c_str(), _nucleophiles.size() - pointed, _nucleophiles.size(),
                             _nucleophilename.c_str());
    }

    _leaving = _rule.sleep;

    _learnTorsionPattern(network);

    _enabled = true;
}

// WHY OMEGA NEEDS ITS OWN TERM AT ALL, since the fifteen springs already fix
// the plane: they do not fix omega, and the arithmetic says so rather than the
// measurement. Rotating the amine side about the new bond changes the fifteen
// distances only at SECOND order -- CA...CA, the most sensitive of them, moves
// 0.016 A over fifteen degrees -- so the whole mesh resists a fifteen-degree
// twist with 0.237 kJ/mol, while one residue deforming by the 0.015 A measured
// under an interactive pull costs 0.073 kJ/mol on its own. Omega is free, and
// the product settled 14 degrees off trans however good the rest lengths were.
// Same evenness as a ring's out-of-plane coordinate; see the ring planarity
// note. A torsion is the only term with any stiffness there.
//
// AMBER puts FOUR torsions on a peptide bond, not one -- {CA, O} x {+CA, +H} --
// with two different tables, and the table INDEX is this network's own. So the
// pattern is LEARNED from a peptide bond the structure already has rather than
// written down here: whatever pdb2spn built, this builds the same.
// Resolves the PAIR's two sites onto every particle that can be one of its
// ends.
//
// A .psite needed one line per residue -- AC, RC, NC and seventeen more --
// because a group name is per residue. A .react needs two, because a name is
// matched through _isNamed, which tries the name the topology carries and then
// the name it carried before a .grp renamed it: every carbonyl carbon was "C".
// The antecedents are LABELS, looked up to names the same way, and sought in
// the particle's own residue.
void Reaction::_resolveSites(const SpringNetwork & network)
{
    std::map<std::string, std::string> nameof, residueof;
    for (const io::ReactionAtom & atom : _rule.atoms)
    {
        nameof[atom.label] = atom.name;
        residueof[atom.label] = atom.residue;
    }

    _sites.assign(network.getNumberOfParticles(), Site());
    unsigned resolved = 0, missing = 0, unbreakable = 0;
    for (const io::ReactionSite & declared : _rule.sites)
    {
        const auto own = nameof.find(declared.label);
        if (own == nameof.end())
            continue; // the reader refuses this; belt and braces
        const auto ante = nameof.find(declared.antecedent);
        if (ante == nameof.end())
            continue;
        // THE RESIDUE QUALIFIER APPLIES HERE TOO, and it did not. The candidate
        // enumeration honoured it while this walk did not, so on Ras in 1QRA a
        // SITE declared for a water's oxygen was offered to all 389 atoms called
        // "O" -- the 223 waters AND the 166 backbone carbonyls -- and the 166
        // that have no water's hydrogen to point at were reported as sites
        // "naming an atom absent from their residue". A warning about 166 atoms
        // the template never meant teaches a reader to ignore the warning.
        const std::string & wantresidue = residueof[declared.label];

        for (unsigned i = 0; i < network.getNumberOfParticles(); ++i)
        {
            if (!_isNamed(network, i, own->second))
                continue;
            if (!wantresidue.empty() && network.getParticle(i).getResName() != wantresidue)
                continue;
            const int a1 = _atomInResidue(network, _residueof[i], ante->second);
            if (a1 < 0)
            {
                ++missing;
                continue;
            }
            Site site;
            site.antecedent = a1;
            if (!declared.antecedent2.empty())
            {
                const auto plane = nameof.find(declared.antecedent2);
                const int a2 =
                    (plane == nameof.end()) ? -1 : _atomInResidue(network, _residueof[i], plane->second);
                // A second reference that is not there is not an error: the site
                // keeps the single-antecedent direction, which is degraded but
                // valid. Lobes without their plane would not be.
                if (a2 >= 0)
                {
                    site.antecedent2 = a2;
                    site.mode = declared.lobeMode;
                    const float r = declared.lobeAngle * static_cast<float>(M_PI) / 180.0f;
                    site.cosangle = std::cos(r);
                    site.sinangle = std::sin(r);
                }
                else
                    ++missing;
            }
            // THE THIRD BOND, read the same way and judged by the same rule: one
            // that is not there degrades the direction without invalidating the
            // site, so an amine the reaction has already taken a proton from
            // falls back to the bisector rather than vanishing from the scan.
            if (!declared.antecedent3.empty())
            {
                const auto third = nameof.find(declared.antecedent3);
                const int a3 =
                    (third == nameof.end()) ? -1 : _atomInResidue(network, _residueof[i], third->second);
                if (a3 >= 0)
                    site.antecedent3 = a3;
                else
                    ++missing;
            }
            // A SITE WHOSE BOND TO BREAK IS NOT THERE IS NOT A SITE. The rule
            // declares that bond by naming the electrophile's own label and
            // another one in a BREAK, and the other atom has to be BONDED to
            // this one. Without the check, a peptide hydrolysis armed on all 25
            // carbonyls of a soup of free amino acids, where exactly ONE amide
            // bond exists: the other 24 would have fired, added a water to a
            // free carboxylate and broken nothing. An amide and a free acid
            // differ by precisely this.
            // ONLY FOR THE ELECTROPHILE'S OWN ROLE. A rule declares a site for
            // each end of the approach, and the bond a BREAK names hangs off the
            // first end: asking the NUCLEOPHILE's candidates for it excluded
            // them all and six tests stopped firing.
            bool breakable = true;
            for (const io::ReactionBreak & b : (declared.label == _rule.pairFirst
                                                    ? _rule.breaks
                                                    : std::vector<io::ReactionBreak>()))
            {
                const std::string other = (b.first == _rule.pairFirst)    ? b.second
                                          : (b.second == _rule.pairFirst) ? b.first
                                                                          : std::string();
                if (other.empty())
                    continue;
                const auto wanted = nameof.find(other);
                if (wanted == nameof.end())
                    continue;
                bool found = false;
                for (const auto & neighbour : network.getParticle(i).getSpringNeighbors())
                    if (_isNamed(network, neighbour.first, wanted->second) &&
                        isRealBond(network, i, neighbour.first))
                        found = true;
                if (!found)
                    breakable = false;
            }
            if (!breakable)
            {
                ++unbreakable;
                continue;
            }

            _sites[i] = site;
            ++resolved;
        }
    }
    _hassites = true;
    for (const io::ReactionSite & declared : _rule.sites)
    {
        if (declared.label == _rule.pairFirst)
            _siteforfirst = true;
        if (declared.label == _rule.pairSecond)
            _siteforsecond = true;
    }
    if (unbreakable)
        logging::info("Reaction '%s': %u candidate site(s) left out because the bond its BREAK names is not there "
                      "-- a free acid's carbonyl carries no amide nitrogen, so it is no site for a hydrolysis "
                      "however good its geometry looks.",
                      _rule.name.c_str(), unbreakable);
    logging::info("Reaction '%s': %u reactive site(s) resolved from %zu declaration(s).", _rule.name.c_str(), resolved,
                  _rule.sites.size());
    if (missing > 0)
        logging::warning("Reaction '%s': %u site(s) name an atom absent from their residue, so they are undirected "
                         "or have no plane.",
                         _rule.name.c_str(), missing);
}

Reaction::Site Reaction::_siteInputs(const SpringNetwork & network, unsigned index) const
{
    if (_hassites)
        return _sites[index];
    const Particle & p = network.getParticle(index);
    Site s;
    s.antecedent = p.antecedentIndex();
    s.antecedent2 = p.antecedentIndex2();
    s.mode = p.lobeMode();
    s.cosangle = p.lobeCos();
    s.sinangle = p.lobeSin();
    return s;
}

void Reaction::_learnTorsionPattern(const SpringNetwork & network)
{
    _torsionpattern.clear();
    const std::vector<SpringNetwork::TorsionTable> & tables = network.getTorsionTables();
    // Parallel to _torsionpattern: whether this pattern has already been
    // reported as described by two disagreeing curves, so a network holding
    // fifty-five copies of the disagreement says it once.
    std::vector<bool> conflicting;
    for (const SpringNetwork::Torsion & t : network.getTorsions())
    {
        // The bond is the middle pair, by the .bi.ff's own convention
        // (X - C - +N - Y). Only a torsion straddling a real electrophile /
        // nucleophile couple describes the bond being made.
        if (!_isNamed(network, t.atoms[1], _electrophilename) ||
            !_isNamed(network, t.atoms[2], _nucleophilename))
            continue;
        if (_residueof[t.atoms[1]] == _residueof[t.atoms[2]])
            continue;
        TorsionPattern p;
        // Stored as the reduction renamed them is wrong: the next bond may be
        // between two other residue types, whose names differ. Recovered to the
        // ORIGINAL name, which _isNamed then translates again per residue.
        p.before = _original(network, t.atoms[0]);
        p.after = _original(network, t.atoms[3]);
        p.family = t.family;
        p.table = t.table;
        // A PATTERN IS A FAMILY AND A PAIR OF OUTER ATOM NAMES, not a table
        // index: those three are what _addTorsions resolves against the two
        // residues, so two candidates agreeing on them would place the very
        // same quadruplet twice.
        //
        // Keyed on the index instead, as it was, a network carrying one curve
        // under many indices read as many patterns and _addTorsions fired all
        // of them -- 55 copies of each omega on a 70S merged from 135
        // fragments, 220 torsions on 4 quadruplets for 5108.6 kJ/mol of
        // barrier against AMBER's 40 to 120. Topology now interns identical
        // curves as it merges, which is where that came from; this is the
        // guard that holds whatever a .nc turns out to carry.
        const auto known = std::find_if(_torsionpattern.begin(), _torsionpattern.end(),
                                        [&](const TorsionPattern & q) {
                                            return q.family == p.family && q.before == p.before &&
                                                   q.after == p.after;
                                        });
        if (known == _torsionpattern.end())
        {
            _torsionpattern.push_back(p);
            conflicting.push_back(false);
            continue;
        }
        // Same pattern, same curve: the duplicate is dropped, which is the
        // whole point. Same pattern, DIFFERENT curve, and the network is
        // telling us two incompatible things about one bond -- one of them
        // will be silently preferred, so say so rather than pick in the dark.
        if (sameCurve(tables, known->table, p.table))
            continue;
        const size_t which = static_cast<size_t>(known - _torsionpattern.begin());
        if (!conflicting[which])
        {
            conflicting[which] = true;
            logging::warning("Reaction: this network describes the %s-%s torsion %s-%s-%s-%s with "
                             "two different curves (tables %u and %u, spanning %.3f and %.3f kJ/mol). The first "
                             "is the one a new bond will get. Two residue types whose parameters genuinely "
                             "differ -- proline's omega against anyone else's -- cannot both be honoured by a "
                             "pattern learned once for the whole network.",
                             _electrophilename.c_str(), _nucleophilename.c_str(), p.before.c_str(),
                             _electrophilename.c_str(), _nucleophilename.c_str(), p.after.c_str(), known->table,
                             p.table, curveSpan(tables, known->table), curveSpan(tables, p.table));
        }
    }
    if (_torsionpattern.empty())
        logging::warning("Reaction '%s': this network carries no torsion across an existing %s-%s bond, so there "
                         "is no pattern to copy and a new bond's TORSION will be free. It matters only where the "
                         "product's MESH is meant to hold a dihedral: a peptide plane's fifteen springs resist a 15 "
                         "degree twist with 0.24 kJ/mol, so its omega needs the torsion term, while a two-atom "
                         "product has no dihedral to hold and nothing here applies. Where it does matter, build the "
                         "network with -bondedinteraction and -dihedralbackbone, on a structure that already "
                         "contains one such bond.",
                         _rule.name.c_str(), _electrophilename.c_str(), _nucleophilename.c_str());
    else
        logging::info("Reaction: %zu torsion pattern(s) learned from this network's own %s-%s "
                      "torsions. A new bond gets those whose two outer atoms both exist in the pair of residues "
                      "at hand, so a proline's and anyone else's are both carried and only one set fires.",
                      _torsionpattern.size(), _electrophilename.c_str(), _nucleophilename.c_str());
}

void Reaction::_addTorsions(SpringNetwork & network, unsigned electrophile, unsigned nucleophile)
{
    const unsigned own = _residueof[electrophile];
    const unsigned next = _residueof[nucleophile];
    // Belt and braces over the pattern list's own dedupe: what must not happen
    // twice is a QUADRUPLET, and two patterns can still land on one -- a
    // family apart, or two names the translation sends to the same atom. Four
    // entries at most, so a linear scan is the whole cost.
    std::vector<std::array<unsigned, 4>> placed;
    for (const TorsionPattern & p : _torsionpattern)
    {
        const int a = _atomInResidue(network, own, p.before);
        const int d = _atomInResidue(network, next, p.after);
        if (a < 0 || d < 0)
            continue;
        const std::array<unsigned, 4> quad = {static_cast<unsigned>(a), electrophile, nucleophile,
                                              static_cast<unsigned>(d)};
        if (std::find(placed.begin(), placed.end(), quad) != placed.end())
            continue;
        placed.push_back(quad);
        network.addTorsion(p.family, quad[0], quad[1], quad[2], quad[3], p.table);
    }
    logging::info("    omega: %zu torsion(s) placed across the new bond.", placed.size());
}

std::string Reaction::_translate(const std::string & resname, const std::string & name) const
{
    if (!_hastranslation)
        return "";
    for (const auto & rule : _translation.get_rules_for_residue(resname))
        if (rule.hasAtomNamed(name))
            return rule.getName();
    return "";
}

std::string Reaction::_original(const SpringNetwork & network, unsigned particle) const
{
    const Particle & p = network.getParticle(particle);
    if (!p.getOriginalName().empty())
        return p.getOriginalName();
    if (!_hastranslation)
        return p.getName();
    for (const auto & rule : _translation.get_rules_for_residue(p.getResName()))
        if (rule.getName() == p.getName() && rule.getNumberOfAtoms() == 1)
            return *rule.getAtomNames().begin();
    return p.getName();
}

bool Reaction::_isNamed(const SpringNetwork & network, unsigned particle, const std::string & name) const
{
    const Particle & p = network.getParticle(particle);
    if (p.getName() == name)
        return true;
    // What the reduction recorded, which needs no .grp at run time.
    if (p.getOriginalName() == name)
        return true;
    const std::string renamed = _translate(p.getResName(), name);
    return !renamed.empty() && p.getName() == renamed;
}

bool Reaction::_isFree(const SpringNetwork & network, unsigned particle, const std::string & other) const
{
    const Particle & p = network.getParticle(particle);
    for (const auto & entry : p.getSpringNeighbors())
    {
        const Particle & q = network.getParticle(entry.first);
        if (!_isNamed(network, entry.first, other))
            continue;
        if (q.getResId() == p.getResId() && q.getChainName() == p.getChainName())
            continue;
        return false;
    }
    return true;
}

int Reaction::_atomInResidue(const SpringNetwork & network, unsigned residue,
                                         const std::string & name) const
{
    for (unsigned i : _residues[residue])
        if (_isNamed(network, i, name))
            return static_cast<int>(i);
    return -1;
}

unsigned Reaction::update(SpringNetwork & network, unsigned iteration)
{
    if (!_enabled)
        return 0;

    _advanceRamps(network, iteration);

    _closest = -1.0f;
    _bestweight = 0.0f;
    unsigned made = 0;

    // Pairs that reach the threshold on this step, collected before any of them
    // is acted on: forming a bond invalidates both candidate lists, and a loop
    // that mutates what it is walking is the kind of thing that works until two
    // bonds happen to form on the same step.
    std::vector<std::pair<unsigned, unsigned>> ready;

    for (unsigned e : _electrophiles)
    {
        const Particle & pe = network.getParticle(e);
        for (unsigned n : _nucleophiles)
        {
            if (_residueof[e] == _residueof[n] || _bonded.count(pairKey(e, n)))
                continue;
            const Particle & pn = network.getParticle(n);

            const Vector3f axis = pn.getPosition() - pe.getPosition();
            const float distance = axis.norm();
            if (_closest < 0.0f || distance < _closest)
                _closest = distance;
            if (distance < 1e-6f)
            {
                _dwell.erase(pairKey(e, n));
                continue;
            }
            const Vector3f vhat = axis / distance;

            // The SAME angular factor the hydrogen bond term scores with, from
            // the same site builder, at both ends. "The configuration is right"
            // therefore means exactly "the term that brought them here likes
            // this pair", rather than a second opinion that could disagree with
            // the first.
            //
            // Computed BEFORE the distance is judged, and for every pair, so
            // that the two reported numbers answer different questions. Gated
            // on the distance first, they both collapsed together: an approach
            // still six A out reported an angular weight of 0, which reads as
            // "the angle is wrong" when it means "no pair was close enough for
            // anyone to have looked at its angle".
            const Site ie = _siteInputs(network, e);
            const Site in = _siteInputs(network, n);
            // AN ATOM WITH NO SITE IS NOT A CANDIDATE, where the rule declares a
            // site for its role -- and the default is the opposite, which is the
            // trap. The angular weight starts at 1.0 and is only multiplied when
            // the site is valid, so an atom WITHOUT one passes every threshold
            // instead of failing it: a peptide hydrolysis kept firing on free
            // amino acids reporting "best angular weight 1.000", precisely
            // because their carbonyls had been left out of the site list for
            // carrying no amide nitrogen. Declaring a site and then ignoring an
            // atom that has none would make the declaration meaningless.
            if (_hassites && ((_siteforfirst && ie.antecedent < 0) || (_siteforsecond && in.antecedent < 0)))
            {
                _dwell.erase(pairKey(e, n));
                continue;
            }
            const SpringNetwork::HydrogenBondSite se = network.hydrogenBondSite(
                pe, ie.antecedent, ie.antecedent2, ie.mode, ie.cosangle, ie.sinangle, vhat, ie.antecedent3);
            const SpringNetwork::HydrogenBondSite sn = network.hydrogenBondSite(
                pn, in.antecedent, in.antecedent2, in.mode, in.cosangle, in.sinangle, -vhat, in.antecedent3);
            float weight = 1.0f;
            if (se.valid)
                weight *= forcefield::hydrogen_bond_angular_factor(se.hhat.dot(vhat));
            if (sn.valid)
                weight *= forcefield::hydrogen_bond_angular_factor(sn.hhat.dot(-vhat));
            _bestweight = std::max(_bestweight, weight);

            if (distance > _distance || weight < _weight)
            {
                _dwell.erase(pairKey(e, n));
                continue;
            }

            const unsigned held = ++_dwell[pairKey(e, n)];
            if (held >= _dwellsteps)
                ready.emplace_back(e, n);
        }
    }

    for (const auto & pair : ready)
    {
        if (_bonded.count(pairKey(pair.first, pair.second)))
            continue;
        // A second bond on the same terminus would be a pentavalent nitrogen.
        // Both ends are re-checked here because `ready` was collected before
        // any of it was acted on.
        if (!_isFree(network, pair.first, _nucleophilename) || !_isFree(network, pair.second, _electrophilename))
            continue;
        _form(network, pair.first, pair.second, iteration);
        ++made;
    }

    if (made > 0)
    {
        const auto used = [&](unsigned i, const std::string & other)
        { return !_isFree(network, i, other); };
        _electrophiles.erase(std::remove_if(_electrophiles.begin(), _electrophiles.end(),
                                            [&](unsigned i) { return used(i, _nucleophilename); }),
                             _electrophiles.end());
        _nucleophiles.erase(std::remove_if(_nucleophiles.begin(), _nucleophiles.end(),
                                           [&](unsigned i) { return used(i, _electrophilename); }),
                            _nucleophiles.end());
        _dwell.clear();
    }

    return made;
}

void Reaction::_form(SpringNetwork & network, unsigned electrophile, unsigned nucleophile,
                                 unsigned iteration)
{
    // THE PRODUCT'S ATOMS COME FROM THE MESH, not from a reduction rule that
    // happened to group them. reaction.group used to name an .rbody suffix, so
    // the springs a bond made were whatever a COARSE-GRAIN rule listed.
    //
    // Which reference atom each resolved particle is, so the ramp knows where to
    // draw it to. referenceGeometry keys on these names and tells the two CA
    // apart by a "+" prefix meaning "the residue the nucleophile is in" -- which
    // is exactly what a MESH label's pivot says, so the prefix is rebuilt from
    // it and that construction is left untouched.
    const unsigned own = _residueof[electrophile];
    const unsigned next = _residueof[nucleophile];
    std::map<std::string, const io::ReactionAtom *> atomof;
    for (const io::ReactionAtom & atom : _rule.atoms)
        atomof[atom.label] = &atom;

    std::vector<unsigned> resolved;
    std::vector<std::string> meshlabel;
    std::vector<std::string> refname;
    for (const std::string & label : _rule.mesh)
    {
        const auto entry = atomof.find(label);
        if (entry == atomof.end())
            continue; // the reader refuses this; belt and braces
        const io::ReactionAtom & atom = *entry->second;
        // On the nucleophile's side when the label IS that end, or is pivoted on
        // it. Everything else is the electrophile's residue.
        const bool plus = (label == _rule.pairSecond) || (atom.pivot == _rule.pairSecond);
        const int found = _atomInResidue(network, plus ? next : own, atom.name);
        if (found < 0)
            continue;
        resolved.push_back(static_cast<unsigned>(found));
        meshlabel.push_back(label);
        refname.push_back(plus ? "+" + atom.name : atom.name);
    }

    Bond bond;
    bond.electrophile = electrophile;
    bond.nucleophile = nucleophile;
    bond.step = iteration;

    // Where the group should END UP, built from these very residues rather
    // than read off an idealised plane -- see referenceGeometry for why that
    // distinction is the difference between a trans peptide and a strained one.
    std::vector<Vector3f> here;
    here.reserve(resolved.size());
    for (unsigned index : resolved)
        here.push_back(network.getParticle(index).getPosition());
    std::vector<Vector3f> reference;
    const bool ramped = referenceGeometry(here, refname, _electrophilename, _nucleophilename, reference);

    // A TWO-ATOM MESH IS A BOND, AND A BOND IS ONE NUMBER. referenceGeometry
    // builds a peptide plane and nothing else -- it demands CA, the
    // electrophile, O, +nucleophile and +CA by name -- so every other product
    // fell through to "keep the length you were born at", and the POST block's
    // declared LENGTH did nothing at all. With two atoms there is nothing to
    // orient: the declared length IS the target, and it needs no construction.
    //
    // Deliberately NOT extended to three atoms or more here. Six points have
    // fifteen pairwise distances, enough to fix them up to a reflection, and a
    // table of them put omega 17.3 degrees off trans with the six atoms 0.195 A
    // off coplanar -- because some of those pairs are internal to one residue,
    // already sprung, and keep whatever length the structure gave them. Placing
    // more than two atoms from declared coordinates has to BUILD from what is
    // actually there, which is referenceGeometry's job to generalise.
    float declaredlength = -1.0f;
    if (_rule.mesh.size() == 2)
    {
        for (const io::ReactionInternal & internal : _rule.internals)
        {
            if (internal.label.size() != 2)
                continue;
            const bool same = (internal.label[0] == _rule.mesh[0] && internal.label[1] == _rule.mesh[1]) ||
                              (internal.label[0] == _rule.mesh[1] && internal.label[1] == _rule.mesh[0]);
            if (same)
            {
                declaredlength = internal.value;
                break;
            }
        }
    }

    if (!ramped && declaredlength < 0.0f)
        logging::warning("Reaction '%s': its MESH does not name the atoms a peptide plane is built from "
                         "(CA, %s, +%s, +CA), and declares no LENGTH this term can use on its own, so its springs "
                         "keep the length they were born at. A two-atom MESH with a LENGTH over that same pair is "
                         "drawn to it; anything larger needs the construction referenceGeometry does for a peptide "
                         "plane and for nothing else yet.",
                         _rule.name.c_str(), _electrophilename.c_str(), _nucleophilename.c_str());

    for (size_t i = 0; i < resolved.size(); ++i)
    {
        for (size_t j = i + 1; j < resolved.size(); ++j)
        {
            if (network.getParticle(resolved[i]).isInSpringNeighbors(resolved[j]))
                continue;
            // Born at the length it already has, so the bond costs nothing at
            // the instant it is made. The chemistry is in where it is then
            // DRAWN to, not in a step change of the energy -- which at 650
            // kJ/mol/A^2 over the 1.6 A this has to travel would be 830 kJ/mol
            // appearing inside one timestep.
            const float length =
                (network.getParticle(resolved[i]).getPosition() - network.getParticle(resolved[j]).getPosition())
                    .norm();
            const unsigned before = network.getNumberOfSprings();
            network.addSpring(resolved[i], resolved[j], length, static_cast<float>(_settings.stiffness));
            if (network.getNumberOfSprings() == before)
                continue; // addSpring declined it
            bond.springs.push_back(network.getNumberOfSprings() - 1);
            bond.born.push_back(length);
            bond.target.push_back(ramped                      ? (reference[i] - reference[j]).norm()
                                  : declaredlength >= 0.0f ? declaredlength
                                                           : length);
        }
    }

    logging::info("Reaction '%s' fired at step %u between %s %u%s and %s %u%s: %zu spring(s).", _rule.name.c_str(),
                  iteration,
                  network.getParticle(electrophile).getResName().c_str(),
                  network.getParticle(electrophile).getResId(),
                  network.getParticle(electrophile).getChainName().c_str(),
                  network.getParticle(nucleophile).getResName().c_str(),
                  network.getParticle(nucleophile).getResId(),
                  network.getParticle(nucleophile).getChainName().c_str(), bond.springs.size());

    if (bond.springs.empty())
        logging::warning("Reaction '%s': its MESH created no spring for this pair -- every atom it names was "
                         "already sprung, or none of them was found. The reaction is recorded and will not be "
                         "attempted again, but nothing holds its product.",
                         _rule.name.c_str());

    // Read before a single parameter changes, so what follows is measured
    // against the potential the reactants were living in.
    bond.before = _budget(network);

    _breakBonds(network, bond, electrophile, nucleophile, atomof);
    _makeBonds(network, bond, electrophile, nucleophile, atomof);
    _applyCharges(network, electrophile, nucleophile, atomof);
    _armStroke(network, bond, electrophile, nucleophile, atomof);
    _armFormation(network, bond);

    // PLACED BEFORE THE TORSIONS AND THE 1-4 SET, which are both derived from
    // the geometry: moving the group first means they are built on the product.
    if (_rule.place >= 0.0 && bond.leavingatom >= 0)
        _placeProduct(network, bond, electrophile, nucleophile, static_cast<unsigned>(bond.leavingatom));
    else if (_rule.place >= 0.0)
        logging::warning("Reaction '%s': PLACE needs a BREAK to know which way the fragment departs, and none "
                         "resolved on this pair.", _rule.name.c_str());

    // WHICH BOND DRIVES THE COUPLING: the one being MADE between the two atoms
    // the rule paired. Chosen here rather than declared, because it is the same
    // pair the gate measured and there is no second candidate.
    if (_rule.couple && !bond.morsed.empty())
    {
        for (unsigned id : bond.springs)
        {
            const Spring & spring = network.getSpring(id);
            const unsigned a = static_cast<unsigned>(spring.getParticle1().getId());
            const unsigned b = static_cast<unsigned>(spring.getParticle2().getId());
            if ((a == electrophile && b == nucleophile) || (a == nucleophile && b == electrophile))
            {
                bond.driver = static_cast<int>(id);
                break;
            }
        }
        if (bond.driver < 0)
            logging::warning("Reaction '%s': COUPLE found no spring between the two atoms the gate paired, so "
                             "the wells it breaks keep their full depth. A MESH over exactly those two is what "
                             "makes one.",
                             _rule.name.c_str());
        else
            logging::info("Reaction '%s': %zu well(s) coupled to the bond being made -- their depth is scaled by "
                          "its bond order, so they come undone AS it forms.",
                          _rule.name.c_str(), bond.morsed.size());
    }

    _addTorsions(network, electrophile, nucleophile);
    // The bonded topology just changed, so the 1-4 set derived from it is stale.
    // A no-op unless scale14.enable is set.
    network.rebuildOneFourPairs();
    const unsigned going = _markLeavingGroup(network, electrophile, bond);
    if (going > 0)
        logging::info("Reaction: %u spring(s) of the leaving group will be drawn out and broken.",
                      going);

    _bonded.insert(pairKey(electrophile, nucleophile));
    _bonds.push_back(bond);
}

// A real carboxyl does not simply gain a fourth partner: it loses its hydroxyl,
// and a tRNA-esterified carbon loses the ester oxygen. Modelled as the only
// thing that distinguishes a bonded atom from a free one here -- its springs.
// Every spring between the leaving atom and its OWN residue is broken, which
// both stops it being held and stops it being excluded from the non-bonded
// terms, so what pushes it away afterwards is ordinary sterics.
//
// It does not become water: that would need a hydrogen this model has no
// mechanism to add. It leaves as the atom it was, with its own mass and radius.
unsigned Reaction::_markLeavingGroup(SpringNetwork & network, unsigned electrophile, Bond & bond)
{
    if (_leaving.empty())
        return 0;

    // THE LEAVING GROUP IS DEFINED CHEMICALLY, not by where it lives: it is the
    // atom BONDED to the electrophile whose name is listed. Searching the
    // electrophile's own residue instead -- which is what this did -- can only
    // ever express a free acid losing its hydroxyl, and makes an ester
    // impossible: an aminoacyl-tRNA's leaving group is the 3' oxygen of the
    // tRNA, which belongs to the tRNA and not to the amino acid at all.
    // In the ORDER the names were listed, and within a name by lowest index.
    // Both matter: the list is how a caller says "the hydroxyl if there is one,
    // otherwise the ester oxygen", and the index breaks a genuine tie the same
    // way every run -- the neighbours live in an unordered_map, so "the first
    // one found" is not the same thing twice.
    int going = -1;
    unsigned matches = 0;
    for (const std::string & name : _leaving)
    {
        for (const auto & entry : network.getParticle(electrophile).getSpringNeighbors())
            if (_isNamed(network, entry.first, name))
            {
                ++matches;
                if (going < 0 || static_cast<int>(entry.first) < going)
                    going = static_cast<int>(entry.first);
            }
        if (going >= 0)
            break;
    }
    if (going < 0)
        return 0;
    if (matches > 1)
        logging::warning("Reaction: %u atoms bonded to this %s carry the same leaving-group name. "
                         "Taking the lowest index; name the leaving group more narrowly.",
                         matches, _electrophilename.c_str());

    // AND WHAT BREAKS depends on WHERE the leaving atom lives, which is the
    // only thing that distinguishes the two chemistries:
    //
    //   a free acid's OXT is IN the electrophile's residue, so every spring IT
    //   has goes and it departs alone -- it is the water that leaves;
    //
    //   an ester's O3' belongs to the carrier, so the two RESIDUES separate:
    //   every spring between them goes. Not only the C-O bond, because holding
    //   an aminoacyl in place takes more than one spring -- the ester alone
    //   leaves it free to swivel -- and a peptide that transfers has to take
    //   leave of the whole tRNA, not of one oxygen.
    const unsigned residue = _residueof[electrophile];
    const unsigned carrier = _residueof[static_cast<unsigned>(going)];
    const auto mark = [&](unsigned id, unsigned i, unsigned j) {
        const Particle & a = network.getParticle(i);
        const Particle & b = network.getParticle(j);
        const float now = (a.getPosition() - b.getPosition()).norm();
        // Far enough out that the pair is no longer in each other's way: the
        // steric contact distance, which for AMBER is the sum of the two R*.
        // Breaking a spring already at that length costs nothing.
        const float apart = a.getRadius() + b.getRadius();
        bond.leaving.push_back(id);
        bond.leavingborn.push_back(now);
        bond.leavingtarget.push_back(std::max(apart, now * 1.1f));
    };
    if (carrier == residue)
    {
        for (const auto & entry : network.getParticle(static_cast<unsigned>(going)).getSpringNeighbors())
            if (entry.second != nullptr && _residueof[entry.first] == residue)
                mark(entry.second->getId(), static_cast<unsigned>(going), entry.first);
    }
    else
    {
        for (unsigned i : _residues[residue])
            for (const auto & entry : network.getParticle(i).getSpringNeighbors())
                if (entry.second != nullptr && _residueof[entry.first] == carrier)
                    mark(entry.second->getId(), i, entry.first);
    }
    return static_cast<unsigned>(bond.leaving.size());
}

// A LEAVING GROUP CANNOT TELEPORT, and that is what broke the first version.
// Released the instant the bond formed, it sat 1.23 A from the carbon it had
// just left with nothing holding it -- and a broken spring is also a dropped
// exclusion, so it met the full steric wall of its own carbon in one step. On a
// concentrated soup the temperature went from 325 K to 3.8e+18 K on the step a
// bond formed.
//
// So it is drawn OUT over the same ramp that draws the new bond in, to the
// steric contact distance where the two no longer overlap, and only then let
// go. Bond made and bond broken take the same 2000 steps, which is what makes
// either of them integrable.
// ONE BOND BROKEN, NAMED, and nothing else with it.
//
// SLEEP releases its atom from EVERY spring it carries. That is right for a
// group that departs and wrong for a bridge: declaring SLEEP O3B on an NTP
// hydrolysis released the bridging oxygen from all eight of its neighbours, the
// beta phosphorus included, and left a correct inorganic phosphate beside a GDP
// missing its terminal oxygen. What breaks in a hydrolysis is PG-O3B and only
// that; the oxygen stays where it was.
//
// The springs go on the SAME ramp the leaving group's use -- drawn out to the
// steric contact distance first, so breaking one costs nothing -- because that
// is what they are: a bond let go of, just not a whole group.
// ONE BOND, NAMED. The MESH builds every pair among its labels because it is a
// bond+angle mesh and a valence angle needs its 1-3 pair -- right for the group
// a reaction assembles, wrong for a transfer. Hydrolysis moves one proton from
// the attacking water to the leaving group: that is BREAK W WH2 and BOND WH2
// O3B, and putting either atom in the MESH instead would spring it to the whole
// phosphate.
// A LABEL RESOLVES IN THE PAIR'S TWO RESIDUES, AND FAILING THAT CHEMICALLY: the
// atom of that name BONDED to the electrophile, wherever it lives. Without the
// second half a peptide hydrolysis cannot be written at all -- its scissile bond
// spans the carbonyl's residue and the amine's, while the nucleophile is the
// WATER, so the amide nitrogen is in neither residue the first half can reach.
// The nucleotide hydrolysis this tree ships escapes the problem only because its
// own scissile bond, PG-O3B, sits INSIDE the nucleotide.
//
// The rule is not invented here. SLEEP already resolves its leaving group this
// way and says why: "the leaving group is defined CHEMICALLY, not by where it
// lives -- it is the atom BONDED to the electrophile whose name is listed". This
// applies the same rule to BREAK and to BOND, and only as a FALLBACK, so nothing
// that resolved before resolves differently now. STROKE is left alone: a power
// stroke acts on the pair that reacted, and reaching outside it is not something
// any rule has asked for.
int Reaction::_resolveLabel(const SpringNetwork & network, unsigned electrophile, unsigned nucleophile,
                            const std::map<std::string, const io::ReactionAtom *> & atomof,
                            const std::string & label, bool & said, bool chemicalfirst) const
{
    const auto entry = atomof.find(label);
    if (entry == atomof.end())
        return -1;
    const io::ReactionAtom & atom = *entry->second;
    const unsigned own = _residueof[electrophile];
    const unsigned next = _residueof[nucleophile];
    const bool plus = (label == _rule.pairSecond) || (atom.pivot == _rule.pairSecond);
    // THE RULE ITSELF SAYS WHICH LABELS ARE BONDED TO THE ELECTROPHILE: a
    // BREAK naming the electrophile's own label and this one declares exactly
    // that. So such a label is resolved chemically FIRST, everywhere in the
    // rule and not only inside the BREAK -- a peptide hydrolysis has to put the
    // water's proton on that same nitrogen with a BOND, and the residue lookup
    // would hand it the carbonyl's OWN backbone nitrogen, two bonds away and in
    // the wrong residue. Nothing heuristic is used: the rule declared the bond.
    bool declaredbonded = false;
    for (const io::ReactionBreak & b : _rule.breaks)
        if ((b.first == _rule.pairFirst && b.second == label) ||
            (b.second == _rule.pairFirst && b.first == label))
            declaredbonded = true;

    if (!chemicalfirst && !declaredbonded)
    {
        const int here = _atomInResidue(network, plus ? next : own, atom.name);
        if (here >= 0)
            return here;
    }

    for (const auto & neighbour : network.getParticle(electrophile).getSpringNeighbors())
        if (_isNamed(network, neighbour.first, atom.name) && isRealBond(network, electrophile, neighbour.first))
        {
            if (!said)
            {
                said = true;
                logging::info("Reaction '%s': '%s' resolved chemically -- the %s bonded to this %s, in residue %u, "
                              "where the reacting pair holds %u and %u. A bond that spans two residues cannot be "
                              "named any other way.",
                              _rule.name.c_str(), label.c_str(), atom.name.c_str(), _electrophilename.c_str(),
                              _residueof[neighbour.first], own, next);
            }
            return static_cast<int>(neighbour.first);
        }
    return (chemicalfirst || declaredbonded) ? _atomInResidue(network, plus ? next : own, atom.name) : -1;
}

void Reaction::_makeBonds(SpringNetwork & network, Bond & bond, unsigned electrophile, unsigned nucleophile,
                          const std::map<std::string, const io::ReactionAtom *> & atomof)
{
    if (_rule.bonds.empty())
        return;

    bool said = false;
    const auto resolve = [&](const std::string & label) -> int
    { return _resolveLabel(network, electrophile, nucleophile, atomof, label, said); };

    for (const io::ReactionBond & declared : _rule.bonds)
    {
        const int a = resolve(declared.first);
        const int b = resolve(declared.second);
        if (a < 0 || b < 0)
        {
            logging::warning("Reaction '%s': BOND %s %s -- one of the two is absent from this pair's residues, so "
                             "that bond is not made.",
                             _rule.name.c_str(), declared.first.c_str(), declared.second.c_str());
            continue;
        }
        // Born where the two atoms actually are and ramped to the declared
        // length, exactly as the MESH's own springs are: a proton dropped
        // straight onto its target length would put the stiffness times that
        // whole gap into one timestep. addSpring returns nothing, so the count
        // is how the rest of this file tells a declined spring -- and
        // bond.springs/born/target are parallel, so all three get a push or
        // the ramp walks off the end.
        const float now = (network.getParticle(static_cast<unsigned>(a)).getPosition()
                           - network.getParticle(static_cast<unsigned>(b)).getPosition())
                              .norm();
        const unsigned before = network.getNumberOfSprings();
        network.addSpring(static_cast<unsigned>(a), static_cast<unsigned>(b), now,
                          static_cast<float>(_settings.stiffness));
        if (network.getNumberOfSprings() == before)
        {
            logging::warning("Reaction '%s': BOND %s %s was declined -- those two are already sprung together.",
                             _rule.name.c_str(), declared.first.c_str(), declared.second.c_str());
            continue;
        }
        bond.springs.push_back(network.getNumberOfSprings() - 1);
        bond.born.push_back(now);
        bond.target.push_back(declared.length);
        logging::info("Reaction '%s': BOND %s %s made at %.3f A, drawn to %.3f A", _rule.name.c_str(),
                      declared.first.c_str(), declared.second.c_str(), now, declared.length);
    }
}

// THE PRODUCT IS A DIFFERENT SPECIES, AND ITS CHARGES SAY SO. Measured on the
// nucleotide template before this existed: the new phosphate came out +0.4170 e
// heavy, carrying the attacking water's second proton, so the product was an
// aqua-phosphate and not the phosphate the hydrolysis makes. The peptide
// template had the matching defect on the other side, an amide nitrogen that
// never lost its extra proton.
//
// It is also the only channel this engine HAS for turning a reaction into
// motion. Mechanical energy here lives in the potential's own terms and nowhere
// else, so a reaction converts energy only by CHANGING that potential; the work
// then comes from the gap between the old equilibrium and the new one, which is
// strain the structure already held. An injected number of kJ/mol is not that.
void Reaction::_applyCharges(SpringNetwork & network, unsigned electrophile, unsigned nucleophile,
                             const std::map<std::string, const io::ReactionAtom *> & atomof)
{
    if (_rule.charges.empty())
        return;

    const unsigned own = _residueof[electrophile];
    const unsigned next = _residueof[nucleophile];
    unsigned applied = 0;
    float before = 0.0f;
    float after = 0.0f;
    for (const io::ReactionCharge & declared : _rule.charges)
    {
        const auto entry = atomof.find(declared.label);
        if (entry == atomof.end())
            continue;
        const io::ReactionAtom & atom = *entry->second;
        const bool plus = (declared.label == _rule.pairSecond) || (atom.pivot == _rule.pairSecond);
        const int index = _atomInResidue(network, plus ? next : own, atom.name);
        if (index < 0)
        {
            logging::warning("Reaction '%s': CHARGE %s -- absent from this pair's residues, so its charge is left "
                             "as the reactant's.",
                             _rule.name.c_str(), declared.label.c_str());
            continue;
        }
        const float was = network.getParticle(static_cast<unsigned>(index)).getCharge();
        network.getParticle(static_cast<unsigned>(index)).setCharge(declared.value);
        before += was;
        after += declared.value;
        logging::info("Reaction '%s': %s charge %+.4f -> %+.4f e", _rule.name.c_str(), atom.name.c_str(), was,
                      declared.value);
        applied++;
    }
    // A REACTION CONSERVES CHARGE. It rearranges atoms; it does not create or
    // destroy electrons. GTP(4-) + H2O -> GDP(3-) + H2PO4(-) is -4 on both
    // sides, and a template whose CHARGE records do not add up has changed the
    // species into something that is not the product. The engine cannot pick
    // the right per-atom values -- only a parameterisation can -- but it CAN
    // check the one thing that must hold, and say so with a number instead of
    // letting the error sit in the electrostatics for the rest of the run.
    if (applied > 0)
    {
        const float drift = after - before;
        if (std::fabs(drift) > 1e-3f)
            logging::warning("Reaction '%s': its CHARGE records move the total by %+.4f e (%+.4f -> %+.4f over %u "
                             "atoms). A reaction conserves charge, so the declared product is not the species the "
                             "chemistry makes.",
                             _rule.name.c_str(), drift, before, after, applied);
        else
            logging::info("Reaction '%s': %u charge(s) applied, total conserved to %+.1e e", _rule.name.c_str(),
                          applied, drift);
    }
}

// WHAT STILL HOLDS THE TWO ATOMS AFTER THE BOND BECOMES A MORSE WELL.
//
// A Morse well lets ITS OWN bond break. It says nothing about the other springs
// on the same two atoms, and -rigidbody puts one across every valence angle as
// well as on every bond -- so after the conversion the two sides may still be
// tied together by the 1-3 pairs of the angles that used this bond as a leg.
//
// This reports what those springs hold, and does NOT claim to identify them:
// the mesh records no difference between a bond and a valence angle's 1-3 pair,
// so no rule over the spring graph can recover the bond graph. What is measured
// off line, on 1QRA with a 1.9 A bond cut-off, is that FOUR of them span this
// particular rupture -- the three angles at PG and the one at O3B, which is
// (degree of PG - 1) + (degree of O3B - 1) -- and that they hold up to
// 210 kJ/mol against 4 to 16 for a reaction.enable = 0 control. They are not a
// leak: nothing deletes them and their energy stays in the potential. They are
// a RESTRAINT, and they are why a leaving group does not actually leave.
void Reaction::_reportSpanning(const SpringNetwork & network, unsigned a, unsigned b, unsigned named) const
{
    unsigned count = 0;
    double held = 0.0;
    const unsigned ends[2] = {a, b};
    for (unsigned i = 0; i < 2; ++i)
    {
        for (const auto & entry : network.getParticle(ends[i]).getSpringNeighbors())
        {
            const Spring * spring = entry.second;
            if (spring == nullptr || spring->getId() == named)
                continue;
            // No other spring holds the pair (a, b) -- releaseSpring's own
            // duplicate check is what establishes that -- so nothing here is
            // counted twice by being seen from both ends.
            ++count;
            // Computed from the geometry rather than read from getEnergy():
            // _reaction.update() runs AFTER computeForces() in the step, but
            // idleRun() has already cleared the cached energies for the step
            // that is starting, so reading them here reported 0.00 every time.
            const Particle & p1 = spring->getParticle1();
            const Particle & p2 = spring->getParticle2();
            const double stretch = static_cast<double>((p1.getPosition() - p2.getPosition()).norm()) -
                                   static_cast<double>(spring->getEquilibrium());
            held += 0.5 * static_cast<double>(spring->getStiffness()) * stretch * stretch;
        }
    }
    logging::info("Reaction '%s': %u other spring(s) still hold these two atoms, carrying %.2f kJ.mol-1. The mesh "
                  "records no difference between a bond and a valence angle's 1-3 pair, so which of them span the "
                  "bond cannot be told from here; measured off line on this reaction, four do and they hold up to "
                  "210 kJ.mol-1. They are a restraint, not a leak -- nothing deletes them.",
                  _rule.name.c_str(), count, held);
}

// PLACING THE PRODUCT, which is the only thing measured to work.
//
// The group moved is the electrophile and the atoms bonded to it EXCEPT the one
// the BREAK names, plus the nucleophile that becomes its new substituent. They
// are put where a free tetrahedral centre has them -- the nucleophile apical and
// the others at 109.47 degrees and 1.53 A -- and the whole group is displaced
// along that axis by the declared departure, which opens the bond being broken.
//
// Hardcoded for a tetrahedral centre, exactly as referenceGeometry is hardcoded
// for a peptide plane, and for the same reason: the internal coordinates of a
// product are not in the .bi.ff files, which carry force constants and torsions
// and no equilibrium lengths at all. A rule whose electrophile is not such a
// centre opts out by not writing the record.
//
// VELOCITIES OF THE MOVED ATOMS ARE ZEROED, as SF2MD does for the same reason:
// a jump the integrator did not make leaves the old momenta pointing at the old
// geometry, and keeping them is an anomalous kinetic energy.
void Reaction::_placeProduct(SpringNetwork & network, Bond & bond, unsigned electrophile, unsigned nucleophile,
                             unsigned leaving) const
{
    const float TETRAHEDRAL = 109.47f;      // deg
    const float CENTRE_BOND = 1.53f;        // A, a free phosphate's P-O
    const float BOND_MAX = 1.9f;            // A, what counts as a bond here

    const Vector3f centre = network.getParticle(electrophile).getPosition();
    Vector3f axis = centre - network.getParticle(leaving).getPosition();
    axis.normalize();

    // The substituents that stay with the centre: bonded to it, not the leaver.
    std::vector<unsigned> kept;
    for (const auto & entry : network.getParticle(electrophile).getSpringNeighbors())
    {
        const Spring * spring = entry.second;
        if (spring == nullptr || spring->getEquilibrium() > BOND_MAX)
            continue;
        const unsigned other = entry.first;
        if (other == leaving || other == nucleophile)
            continue;
        kept.push_back(other);
    }
    if (kept.empty())
    {
        logging::warning("Reaction '%s': PLACE found nothing bonded to the electrophile besides the leaving atom, "
                         "so there is no group to place.", _rule.name.c_str());
        return;
    }

    // A frame on the axis. The first perpendicular is taken from the atom that
    // is already there, so the group turns as little as it has to.
    Vector3f ref = network.getParticle(kept[0]).getPosition() - centre;
    ref = ref - axis * ref.dot(axis);
    if (ref.norm() < 1e-4f)
        ref = Vector3f(axis.getY(), -axis.getX(), axis.getZ());
    ref.normalize();
    Vector3f other = axis ^ ref;   // operator^ is the cross product here

    const float shift = static_cast<float>(_rule.place);
    const Vector3f moved = centre + axis * shift;
    const float theta = TETRAHEDRAL * static_cast<float>(M_PI) / 180.0f;

    network.getParticle(electrophile).setPosition(moved);
    network.getParticle(electrophile).setVelocity(Vector3f(0.0f, 0.0f, 0.0f));
    const float apical = (network.getParticle(nucleophile).getPosition() - centre).norm();
    network.getParticle(nucleophile).setPosition(moved + axis * (apical > 0.0f ? 1.61f : 1.61f));
    network.getParticle(nucleophile).setVelocity(Vector3f(0.0f, 0.0f, 0.0f));
    for (size_t k = 0; k < kept.size(); ++k)
    {
        const float phi = 2.0f * static_cast<float>(M_PI) * static_cast<float>(k) / static_cast<float>(kept.size());
        const Vector3f dir = axis * std::cos(theta) +
                             (ref * std::cos(phi) + other * std::sin(phi)) * std::sin(theta);
        network.getParticle(kept[k]).setPosition(moved + dir * CENTRE_BOND);
        network.getParticle(kept[k]).setVelocity(Vector3f(0.0f, 0.0f, 0.0f));
    }
    // AND THE GROUP'S OWN SPRINGS ARE RE-RESTED TO WHERE THEY NOW ARE. Without
    // this the mesh still holds the REACTANT's internal geometry and fights the
    // placement: measured on 1QRA, the steric fell by 807 kJ/mol as predicted
    // and the spring term rose by 1099, for +295 net. A spring whose two ends
    // both moved is part of the group being placed, so its rest length is the
    // product's; one with a single end moved spans the boundary and is left
    // alone, because the other end did not consent to anything.
    std::set<unsigned> movedset(kept.begin(), kept.end());
    movedset.insert(electrophile);
    movedset.insert(nucleophile);
    unsigned rerested = 0;
    double released = 0.0;
    std::set<unsigned> seen;
    for (unsigned atom : movedset)
    {
        for (const auto & entry : network.getParticle(atom).getSpringNeighbors())
        {
            if (entry.second == nullptr)
                continue;
            // SPRINGS THAT SPAN THE CUT ARE RE-RESTED TOO, and that is where the
            // recoil lives. Leaving them was tried and measured: re-resting only
            // the group's own seven springs released 5.87 kJ/mol while the spring
            // term still rose by 1093, and the placement was ejected in 40 fs --
            // the bond reached 1.75 A and sprang to 5.20 while the broken one
            // closed to 1.36, tighter than its rest length. Those spanning
            // springs are the 1-3 pairs of angles that CEASE TO EXIST when the
            // bond goes, which is the Class II warning in Nat. Comput. Mater.
            // 2025: removing a dissociated bond releases the energy of the 3-
            // and 4-body terms built on it. An angle whose bond is gone is not
            // an angle.
            const unsigned id = entry.second->getId();
            if (!seen.insert(id).second)
                continue;   // the CSR holds each spring from both of its ends
            Spring & spring = network.getSpring(id);
            spring.computeLength();
            const float d = spring.getLength() - spring.getEquilibrium();
            released += 0.5 * static_cast<double>(spring.getStiffness()) *
                        static_cast<double>(d) * static_cast<double>(d);
            spring.setEquilibrium(spring.getLength());
            ++rerested;
        }
    }
    if (rerested)
        logging::info("Reaction '%s': %u spring(s) inside the placed group re-rested to the product's own "
                      "lengths, releasing %.2f kJ.mol-1 of strain the mesh would otherwise have held against "
                      "the placement.",
                      _rule.name.c_str(), rerested, released);

    // A PLACED BOND HAS NO RAMP, because a placement IS the arrival. The ramp
    // rewrites every equilibrium each step from bond.born -- recorded at firing,
    // BEFORE the placement -- so it undoes the re-resting on the very next step
    // and then drags a spring that has just been stiffened towards a geometry
    // 0.6 A away. Measured: the run diverged at step 640 with 3.9e25 kJ/mol of
    // spring energy. Collapsing born onto target makes the interpolation a
    // no-op at every t, which leaves the rest of the ramp's work -- releasing
    // the leaving group, the reports -- exactly as it was.
    bond.placed = true;
    for (size_t k = 0; k < bond.born.size(); ++k)
        bond.born[k] = bond.target[k];
    for (size_t k = 0; k < bond.leavingborn.size(); ++k)
        bond.leavingborn[k] = bond.leavingtarget[k];
    for (size_t k = 0; k < bond.strokeborn.size(); ++k)
        bond.strokeborn[k] = bond.stroketarget[k];
    for (size_t k = 0; k < bond.springs.size(); ++k)
        network.getSpring(bond.springs[k]).setEquilibrium(bond.target[k]);

    logging::info("Reaction '%s': product placed -- the centre and its %zu substituent(s) moved %.2f A along the "
                  "apical axis, the new bond set to 1.61 A and the broken one opened to %.2f A. Their velocities "
                  "are zeroed, as a jump the integrator did not make leaves momenta pointing at the old geometry.",
                  _rule.name.c_str(), kept.size() + 1, shift,
                  (network.getParticle(electrophile).getPosition() -
                   network.getParticle(leaving).getPosition()).norm());
}

void Reaction::_breakBonds(SpringNetwork & network, Bond & bond, unsigned electrophile, unsigned nucleophile,
                           const std::map<std::string, const io::ReactionAtom *> & atomof)
{
    if (_rule.breaks.empty())
        return;

    bool said = false;
    const auto resolve = [&](const std::string & label) -> int
    { return _resolveLabel(network, electrophile, nucleophile, atomof, label, said); };

    unsigned broken = 0;
    unsigned morsed = 0;
    for (const io::ReactionBreak & declared : _rule.breaks)
    {
        int a = resolve(declared.first);
        int b = resolve(declared.second);
        // A BREAK NAMES A BOND, so its two atoms are bonded to each other by
        // definition -- and that is what lifts an ambiguity the residue lookup
        // cannot. A peptide hydrolysis has to name the amide nitrogen of the
        // NEXT residue, but the carbonyl's own residue has an N too, two bonds
        // away, and the residue lookup finds THAT one. So when the pair that
        // comes back is not bonded, both labels are resolved again by the
        // chemical rule, and the result is kept only if that pair IS bonded.
        // Nothing which already found a bonded pair can change.
        if (a >= 0 && b >= 0 && !network.getParticle(static_cast<unsigned>(a))
                                     .isInSpringNeighbors(static_cast<unsigned>(b)))
        {
            bool again = said;
            const int a2 = _resolveLabel(network, electrophile, nucleophile, atomof, declared.first, again, true);
            const int b2 = _resolveLabel(network, electrophile, nucleophile, atomof, declared.second, again, true);
            if (a2 >= 0 && b2 >= 0 &&
                network.getParticle(static_cast<unsigned>(a2)).isInSpringNeighbors(static_cast<unsigned>(b2)))
            {
                logging::info("Reaction '%s': BREAK %s %s resolved to a pair that is NOT bonded, so both were "
                              "resolved chemically instead -- a BREAK names a bond, and these two are bonded.",
                              _rule.name.c_str(), declared.first.c_str(), declared.second.c_str());
                a = a2;
                b = b2;
                said = again;
            }
        }
        if (a < 0 || b < 0)
        {
            logging::warning("Reaction '%s': BREAK %s %s -- one of the two is absent from this pair's residues, so "
                             "that bond is not broken.",
                             _rule.name.c_str(), declared.first.c_str(), declared.second.c_str());
            continue;
        }
        const Particle & pa = network.getParticle(static_cast<unsigned>(a));
        const Particle & pb = network.getParticle(static_cast<unsigned>(b));
        const auto neighbours = pa.getSpringNeighbors();
        const auto held = neighbours.find(static_cast<unsigned>(b));
        if (held == neighbours.end() || held->second == nullptr)
        {
            logging::warning("Reaction '%s': BREAK %s %s names a pair that carries no spring, so there is no bond to "
                             "break.",
                             _rule.name.c_str(), declared.first.c_str(), declared.second.c_str());
            continue;
        }
        const unsigned id = held->second->getId();
        // Which of the two is the one that LEAVES: the one that is not the
        // electrophile, since a BREAK names the bond from it outward.
        if (bond.leavingatom < 0)
            bond.leavingatom = (static_cast<unsigned>(a) == electrophile) ? b : a;

        // WITH A DISSOCIATION ENERGY, THE BOND IS NOT REMOVED AT ALL. It becomes
        // a Morse well: the same law at the bottom of the well, flattening to De
        // when stretched, so it breaks by being PULLED. Nothing is dragged out
        // against the structure's resistance and nothing is deleted, which are
        // the two channels the old path leaks through -- +1906 kJ.mol-1 of
        // strain pumped in and 256.74 kJ.mol-1 thrown away, both measured on
        // this very reaction against a reaction.enable = 0 control.
        if (declared.dissociation > 0.0)
        {
            Spring & spring = network.getSpring(id);
            spring.setDissociation(static_cast<float>(declared.dissociation));
            bond.morsed.push_back(id);
            bond.morsedepth.push_back(static_cast<float>(declared.dissociation));
            logging::info("Reaction '%s': BREAK %s %s is now a Morse well, De = %.2f kJ.mol-1, alpha = %.2f A-1 "
                          "from k = %.1f kJ.mol-1.A-2 -- it breaks by being pulled, and nothing is deleted or "
                          "drawn out.",
                          _rule.name.c_str(), declared.first.c_str(), declared.second.c_str(),
                          declared.dissociation, static_cast<double>(spring.getMorseAlpha()),
                          static_cast<double>(spring.getStiffness()));
            _reportSpanning(network, static_cast<unsigned>(a), static_cast<unsigned>(b), id);
            ++morsed;
            continue;
        }

        const float now = (pa.getPosition() - pb.getPosition()).norm();
        const float apart = pa.getRadius() + pb.getRadius();
        bond.leaving.push_back(id);
        bond.leavingborn.push_back(now);
        bond.leavingtarget.push_back(std::max(apart, now * 1.1f));
        ++broken;
    }
    if (broken)
        logging::info("Reaction '%s': %u declared bond(s) will be drawn out and broken, their atoms staying where "
                      "they are.",
                      _rule.name.c_str(), broken);
    if (morsed)
        logging::info("Reaction '%s': %u declared bond(s) became Morse wells.", _rule.name.c_str(), morsed);
}

// THE WORK THE REACTION DELIVERS, armed by the reaction itself.
//
// A STROKE names springs that ALREADY EXIST and moves their equilibrium; it
// creates none. That is the whole mechanism: in a spring network the only place
// energy can live is a spring's extension, and pdb2spn builds every spring AT
// its rest length -- measured, 3.07e-06 kJ/mol over 1203388 springs at step 0 --
// so BREAKING one releases exactly nothing. What a motor does is move the
// equilibrium conformation, and the network falls into it.
//
// ENERGY MAY SCALE THESE AND NEVER A MESH. Scaling the targets toward the
// lengths the springs actually have scales the energy as the SQUARE, so the
// factor is a square root; on a mesh that same operation makes its pairwise
// distances unrealisable by any arrangement of its atoms -- measured once at
// 17.3 degrees off trans, the six atoms 0.195 A off coplanar. A stroke's springs
// carry no such condition.
//
// AND IT IS ARITHMETIC, NOT AN ASSERTION. The sum is computed from where the
// atoms are and printed. Declaring one ATP is declaring 50 kJ/mol and seeing the
// engine print 50.00.
void Reaction::_armStroke(SpringNetwork & network, Bond & bond, unsigned electrophile, unsigned nucleophile,
                          const std::map<std::string, const io::ReactionAtom *> & atomof)
{
    _armed = 0.0;
    if (_rule.stroke.empty())
        return;

    const unsigned own = _residueof[electrophile];
    const unsigned next = _residueof[nucleophile];
    const auto resolve = [&](const std::string & label) -> int
    {
        const auto entry = atomof.find(label);
        if (entry == atomof.end())
            return -1;
        const io::ReactionAtom & atom = *entry->second;
        const bool plus = (label == _rule.pairSecond) || (atom.pivot == _rule.pairSecond);
        return _atomInResidue(network, plus ? next : own, atom.name);
    };

    // Collected before anything moves, so the energy is measured against ONE
    // geometry and not against a conformation the first targets already changed.
    std::vector<unsigned> id;
    std::vector<float> aim;
    double raw = 0.0;
    for (const io::ReactionStroke & declared : _rule.stroke)
    {
        const int a = resolve(declared.first);
        const int b = resolve(declared.second);
        if (a < 0 || b < 0)
        {
            logging::warning("Reaction '%s': STROKE %s %s -- one of the two is absent from this pair's residues, so "
                             "that spring is not armed.",
                             _rule.name.c_str(), declared.first.c_str(), declared.second.c_str());
            continue;
        }
        const auto neighbours = network.getParticle(static_cast<unsigned>(a)).getSpringNeighbors();
        const auto held = neighbours.find(static_cast<unsigned>(b));
        if (held == neighbours.end() || held->second == nullptr)
        {
            // A stroke MOVES a spring; it does not make one. Said rather than
            // silently skipped, because a file written against another network
            // would otherwise arm nothing and report success.
            logging::warning("Reaction '%s': STROKE %s %s names a pair that carries no spring, so there is no "
                             "equilibrium to move.",
                             _rule.name.c_str(), declared.first.c_str(), declared.second.c_str());
            continue;
        }
        const Spring & spring = *held->second;
        id.push_back(spring.getId());
        aim.push_back(declared.rest);
        const double d = static_cast<double>(spring.getLength()) - static_cast<double>(declared.rest);
        raw += 0.5 * static_cast<double>(spring.getStiffness()) * d * d;
    }
    if (id.empty())
        return;

    double lambda = 1.0;
    if (_rule.energy > 0.0 && raw > 1e-12)
        lambda = std::sqrt(_rule.energy / raw);

    for (size_t k = 0; k < id.size(); ++k)
    {
        Spring & spring = network.getSpring(id[k]);
        const double now = static_cast<double>(spring.getLength());
        const double target = now + lambda * (static_cast<double>(aim[k]) - now);
        bond.stroke.push_back(id[k]);
        bond.strokeborn.push_back(spring.getEquilibrium());
        bond.stroketarget.push_back(static_cast<float>(target));
        bond.strokestart.push_back(static_cast<float>(now));
        const double d = now - target;
        _armed += 0.5 * static_cast<double>(spring.getStiffness()) * d * d;
        // Nothing moves until the ramp does, unless there is no ramp.
        if (_ramp == 0)
            spring.setEquilibrium(static_cast<float>(target));
    }

    double asked = 0.0;
    for (size_t k = 0; k < bond.stroke.size(); ++k)
        asked += std::fabs(static_cast<double>(bond.stroketarget[k]) - static_cast<double>(bond.strokestart[k]));
    logging::info("Reaction '%s': stroke armed on %zu spring(s), %.2f kJ.mol-1%s, asking for %.3f A of travel in all.",
                  _rule.name.c_str(), bond.stroke.size(), _armed,
                  _rule.energy > 0.0 ? ", scaled to the declared energy" : "", asked);
}

// WHERE A REACTION'S ENERGY ACTUALLY COMES FROM, and the measurement that
// forced this.
//
// Drawing a new bond's REST LENGTH from where the atoms are to where the product
// wants them makes the ramp an external agent with no budget: measured against a
// reaction.enable = 0 control on 1QRA, sampled every step, pulling the attacking
// oxygen from 3.98 A to 1.61 A at 650 kJ.mol-1.A-2 put +1906 kJ/mol of strain
// and +1446 kJ/mol of heat into the protein by step 200. The reaction CONSUMED
// energy. Its chemistry, over the same control, was worth -2.43 kJ/mol -- the
// Coulomb term alone, screened by a dielectric of 40, against a real dG of
// -30.5 kJ/mol for GTP hydrolysis.
//
// So the bond is born AT the product's length instead, with the stiffness that
// makes the strain it holds there equal the declared ENERGY:
//
//     k = ENERGY / sum( 0.5 * (born - target)^2 )
//
// and nothing touches it again while it does its work. The spring then releases
// exactly the declared number as it pulls the atoms together -- mechanical work,
// by construction, from one parameter set fixed at the firing step. For 092 that
// is k = 10.9 kJ.mol-1.A-2 over 2.37 A: a 43 pN tug, not a hammer.
//
// IT IS SOFT ON PURPOSE AND IT DOES NOT STAY SOFT. A bond that holds its own
// formation energy as harmonic strain over two angstroms cannot also have the
// force field's stiffness -- 650 over 2.37 A is 1826 kJ/mol, sixty times the
// chemistry. So it carries the energy first and is stiffened at the end of the
// ramp, by which time the atoms have travelled and the change costs what the
// remaining extension costs, which is the honest price of a product that does
// not fit the reactant's pocket.
void Reaction::_armFormation(SpringNetwork & network, Bond & bond)
{
    if (_rule.energy <= 0.0)
    {
        logging::warning("Reaction '%s': no ENERGY declared, so its new bonds are drawn by rest length with nothing "
                         "accounting for the work -- measured at +1906 kJ/mol of strain on 1QRA. Whatever moves "
                         "afterwards is the ramp's doing and not the chemistry's.",
                         _rule.name.c_str());
        return;
    }
    // A reaction spends its energy once. Where a STROKE is declared it has
    // already taken it, and doubling it here would deliver twice the dG.
    if (!bond.stroke.empty())
        return;

    double raw = 0.0;
    for (size_t k = 0; k < bond.springs.size(); ++k)
    {
        const double d = static_cast<double>(bond.born[k]) - static_cast<double>(bond.target[k]);
        if (std::fabs(d) < 1e-4)
            continue;
        bond.softened.push_back(k);
        raw += 0.5 * d * d;
    }
    if (bond.softened.empty())
    {
        logging::warning("Reaction '%s': ENERGY %.2f kJ.mol-1 is declared but no bond it makes has anywhere to "
                         "travel -- every new spring was born at its target -- so the energy is not delivered.",
                         _rule.name.c_str(), _rule.energy);
        return;
    }

    const double stiffness = _rule.energy / raw;
    double travel = 0.0;
    for (size_t k : bond.softened)
    {
        Spring & spring = network.getSpring(bond.springs[k]);
        spring.setEquilibrium(bond.target[k]);
        spring.setStiffness(static_cast<float>(stiffness));
        travel += std::fabs(static_cast<double>(bond.born[k]) - static_cast<double>(bond.target[k]));
        // Nothing left for the ramp to move: the rest length is already the
        // product's, and it is the ATOMS that have to travel now.
        bond.born[k] = bond.target[k];
    }
    logging::info("Reaction '%s': %zu bond(s) born at the product's length holding the declared %.2f kJ.mol-1, "
                  "k = %.2f kJ.mol-1.A-2 over %.3f A of travel. They release it as they pull.",
                  _rule.name.c_str(), bond.softened.size(), _rule.energy, stiffness, travel);
}

// A BOND IS STIFFENED WHEN IT HAS ARRIVED, NOT WHEN THE CLOCK SAYS SO.
//
// The spring that carries the reaction's energy is soft by construction -- 2.06
// kJ.mol-1.A-2 on 092 -- and the force field's value is 650. Applying that in
// one step to a spring still 4.9 A from its rest length is 7800 kJ/mol per bond
// appearing inside one timestep: measured, 15694 kJ/mol over two bonds at step
// 211, and the run reached 2.3e12 kJ/mol by step 300.
//
// So the change is made when it is free -- when the atoms have travelled to
// within ARRIVED of the product's length, where it costs at most
// 0.5 * 650 * ARRIVED^2 -- and a bond that never gets there stays soft and says
// so. Which is the honest outcome: a declared dG that cannot close the bond has
// told you something about the reaction, and forcing it would be the ramp all
// over again.
void Reaction::_stiffenArrived(SpringNetwork & network, Bond & bond, unsigned iteration)
{
    if (bond.softened.empty())
        return;
    const float ARRIVED = 0.10f; // A
    std::vector<size_t> waiting;
    for (size_t k : bond.softened)
    {
        Spring & spring = network.getSpring(bond.springs[k]);
        const float gap = std::fabs(spring.getLength() - spring.getEquilibrium());
        if (gap > ARRIVED)
        {
            waiting.push_back(k);
            continue;
        }
        spring.setStiffness(static_cast<float>(_settings.stiffness));
        logging::info("Reaction: a bond closed to within %.3f A of its product length at step %u and was stiffened "
                      "to %.1f kJ.mol-1.A-2 for %.2f kJ.mol-1.",
                      gap, iteration, _settings.stiffness,
                      0.5 * _settings.stiffness * static_cast<double>(gap) * static_cast<double>(gap));
    }
    const bool shrank = waiting.size() < bond.softened.size();
    bond.softened = waiting;
    // Said once, when the ramp's own window has passed and the bonds are still
    // open: the reaction's energy was not enough to make them.
    if (!bond.softened.empty() && !shrank && iteration == bond.step + _ramp + 1)
    {
        for (size_t k : bond.softened)
        {
            const Spring & spring = network.getSpring(bond.springs[k]);
            logging::warning("Reaction '%s': a bond is still %.3f A from the %.3f A its product declares, %u steps "
                             "after firing. The declared ENERGY did not close it, and it stays at the stiffness "
                             "that energy bought rather than being forced.",
                             _rule.name.c_str(), std::fabs(spring.getLength() - spring.getEquilibrium()),
                             spring.getEquilibrium(), _ramp);
        }
    }
}

Reaction::Budget Reaction::_budget(const SpringNetwork & network)
{
    Budget b;
    b.spring = network.getSpringEnergy();
    b.coulomb = network.getElectrostaticEnergy();
    b.steric = network.getStericEnergy();
    b.hbond = network.getHydrogenBondEnergy();
    b.dihedral = network.getDihedralEnergy();
    b.kinetic = network.getKineticEnergy();
    return b;
}

// WHERE THE CHEMICAL ENERGY WENT, as arithmetic rather than as a claim.
//
// A reaction here converts energy by changing the potential's parameters -- a
// charge, a rest length, a spring that is no longer there -- and by nothing
// else. So the energy it released is the drop in the potential between the step
// before it fired and the step the ramp finished on, term by term, and the
// mechanical part of that is whatever the structure is still holding once the
// heat has been taken out.
//
// THE KINETIC TERM UNDER-REPORTS THE HEAT, and says so. A thermostat removes
// energy every step, so the kinetic difference across a ramp of a few hundred
// steps is what is left AFTER the bath has had its share, not what the reaction
// made. The potential difference is the honest half of this measurement; the
// kinetic one is a floor.
void Reaction::_reportBudget(const SpringNetwork & network, const Bond & bond, unsigned iteration) const
{
    const Budget after = _budget(network);
    const Budget & was = bond.before;

    const struct
    {
        const char * name;
        float before;
        float now;
    } terms[] = {
        {"spring", was.spring, after.spring},         {"coulomb", was.coulomb, after.coulomb},
        {"steric", was.steric, after.steric},         {"hbond", was.hbond, after.hbond},
        {"dihedral", was.dihedral, after.dihedral},
    };

    std::string detail;
    for (const auto & t : terms)
    {
        const float d = t.now - t.before;
        if (std::fabs(d) < 0.01f)
            continue;
        char buffer[96];
        std::snprintf(buffer, sizeof(buffer), "%s%s %+.2f", detail.empty() ? "" : ", ", t.name, d);
        detail += buffer;
    }
    if (detail.empty())
        detail = "no term moved by as much as 0.01";

    const float dpot = after.potential() - was.potential();
    const float dkin = after.kinetic - was.kinetic;
    logging::info("Reaction '%s': energy budget over steps %u-%u -- %s kJ.mol-1.", _rule.name.c_str(), bond.step,
                  iteration, detail.c_str());
    logging::info("Reaction '%s': potential %+.2f kJ.mol-1, kinetic %+.2f kJ.mol-1 (a floor: the thermostat takes "
                  "its share every step). The reaction released %.2f kJ.mol-1 into the network.",
                  _rule.name.c_str(), dpot, dkin, -dpot);
}

// THE GAP BETWEEN THE TWO SURFACES, at the geometry the reaction fired in.
//
// This is the number the budget over a ramp cannot give. A reaction switches
// the potential's parameters; the energy that switch makes available is the
// difference between the two potentials AT THE SAME POSITIONS, which is what a
// single step after the firing measures -- 0.25 fs of motion, against the two
// hundred steps a ramp takes. Over a ramp the figure is swamped: measured on
// 1QRA's hydrolysis, the spring term alone drifted +10498 kJ/mol while the
// network equilibrated out of its built geometry, which is forty times anything
// the chemistry did.
//
// EVB calls this the vertical energy gap and calibrates it against experiment,
// because a classical force field cannot predict it. Neither can this one. What
// it CAN do is print it, so a template whose product parameters are worth
// nothing says so on the step it fires.
//
// IT IS NOT A CLEAN VERTICAL GAP, and the number says so. The integrator moves
// the positions once between the two readings, so one step of the network's own
// drift is inside it -- on a structure that has not equilibrated that is tens of
// kJ/mol in the spring term alone. Separating the two takes a CONTROL: the same
// run with reaction.enable = 0, sampled every step, subtracted term by term.
// The examples carry one, and the engine does not pretend to replace it.
void Reaction::_reportGap(const SpringNetwork & network, const Bond & bond, unsigned iteration) const
{
    const Budget after = _budget(network);
    const Budget & was = bond.before;
    const float dpot = after.potential() - was.potential();
    logging::info("Reaction '%s': surface gap one step after firing (step %u, one step of the network's own drift "
                  "included -- subtract a reaction.enable = 0 control to separate them) -- spring %+.2f, "
                  "coulomb %+.2f, steric %+.2f, hbond %+.2f, dihedral %+.2f, total %+.2f kJ.mol-1.",
                  _rule.name.c_str(), iteration, after.spring - was.spring, after.coulomb - was.coulomb,
                  after.steric - was.steric, after.hbond - was.hbond, after.dihedral - was.dihedral, dpot);
}

// HOW MUCH OF THE MOTION HAPPENED. An energy declared on a stiff mode is heat,
// and the only way to tell the two apart is to measure the travel: 50 kJ/mol
// armed across a VirB2 hinge closed it by 0.0007 A of the 2.65 A it asked for,
// the mode's effective stiffness being 1.4e6 kJ.mol-1.A-2. The declared number
// was delivered in full and did no mechanical work whatever.
void Reaction::_reportStroke(const SpringNetwork & network, const Bond & bond) const
{
    if (bond.stroke.empty())
        return;
    double asked = 0.0;
    double got = 0.0;
    for (size_t k = 0; k < bond.stroke.size(); ++k)
    {
        const double start = static_cast<double>(bond.strokestart[k]);
        asked += std::fabs(static_cast<double>(bond.stroketarget[k]) - start);
        got += std::fabs(static_cast<double>(network.getSpring(bond.stroke[k]).getLength()) - start);
    }
    logging::info("Reaction '%s': the stroke moved %.3f A of the %.3f A it asked for (%.1f%%). What it did not move "
                  "is heat.",
                  _rule.name.c_str(), got, asked, asked > 1e-9 ? 100.0 * got / asked : 0.0);
}

// THE COUPLING, EVERY STEP: a well comes undone AS another bond forms.
//
// WHY THIS AND NOT A DEEPER WELL OR A STIFFER SPRING. Measured on 1QRA with the
// same control, the two mechanisms that exist each fail in their own way: the
// declared-energy path breaks the bond (2.84 A from 1.645 at rest) and cannot
// account for the 256.74 kJ/mol it deletes, while a lone Morse well accounts for
// everything and does not break it at all (1.68 A) -- 73.7 kJ/mol is 29.6 kT, so
// nothing thermal opens it and nothing else is pushing. Swapping one failure for
// the other is not progress. What a transition state actually is, is one bond
// coming undone BECAUSE another forms, and that is a coupling between two
// lengths rather than a property of either.
//
// The factor is the forming bond's own BOND ORDER, u = exp(-alpha.dr), which is
// ReaxFF's quantity and what EVB puts off the diagonal: 1 at the product length,
// falling to 0 as the bond is still far. The breaking well's depth becomes
// De.(1 - u), so it is at full depth while nothing has formed and flat once the
// new bond is made.
//
// IT IS NOT CONSERVATIVE AND THE ENGINE SAYS SO. Scaling a depth moves energy
// that no force did work for, exactly as EVB's coupling is fitted rather than
// derived. The amount is accumulated in bond.coupled and reported at the end of
// the ramp, so it is a number on the page and not a silence. Making it
// conservative means a genuine two-length potential V(r_break, r_form) whose
// derivative with respect to r_form is a real force -- the next step if this
// one earns it.
// THE JUNCTION FADES WITH THE BROKEN BOND'S OWN ORDER, and without this a
// Morse'd BREAK frees nothing. The mesh springs every pair across the bond, so
// the 1-3 pairs of the valence angles that used it as a leg still tie the two
// sides together -- (degree of a - 1) + (degree of b - 1) of them. The engine
// used to only REPORT them ("N other spring(s) still hold these two atoms"):
// measured on a soup where the made bond carried a well of 2.00 kJ/mol, which is
// 0.8 kT and should open on contact, all four bonds held at 1.36 +/- 0.05 A and
// never passed 1.76. Once the junction fades the same well let them go to
// 4.3-16.6 A.
//
// WHAT FADES IS THE STIFFNESS AND NOT THE DEPTH, and that is forced. A shallow
// well is a NARROW one, alpha = sqrt(k/2De): at 2 kJ/mol it is 12.75 A-1 and flat
// within 0.08 A, so for a 1-3 pair to let go over an angstrom it would need alpha
// near 1.5 and hence De near 145 kJ/mol -- DEEPER than the bond it is meant to
// release. So the spanning springs keep their rest lengths and have their
// stiffness scaled by u = exp(-alpha.dr) of the broken bond: 1 while it sits at
// its minimum, 0 once it is gone. An angle whose bond has gone is not an angle.
//
// The energy this moves is NOT conservative -- scaling a stiffness is not work --
// so it is accumulated and reported rather than hidden, the same concession
// COUPLE makes for a coupling it fits rather than derives.
void Reaction::_fadeJunction(SpringNetwork & network, Bond & bond)
{
    if (bond.morsed.empty())
        return;

    Spring & broken = network.getSpring(bond.morsed.front());
    broken.computeLength();
    const float dr = broken.getLength() - broken.getEquilibrium();
    const float order = dr <= 0.0f ? 1.0f : exp(-broken.getMorseAlpha() * dr);

    if (bond.spanning.empty())
    {
        // THE JUNCTION IS THE ANGLES BUILT ON THIS BOND, and residues are the
        // wrong way to find them: 092's rupture, BREAK PG O3B, is INSIDE the
        // nucleotide, so a residue test would never fire on the one reaction
        // that needs it most. An angle that used the bond as a leg is X-a-b or
        // a-b-Y, and the mesh gives each of those a 1-3 pair -- X to b, and a to
        // Y. That is (degree of a - 1) + (degree of b - 1) springs, which is
        // exactly the count this tree measured off line.
        const unsigned a = static_cast<unsigned>(broken.getParticle1().getId());
        const unsigned b = static_cast<unsigned>(broken.getParticle2().getId());
        const unsigned ends[2] = {a, b};
        const unsigned far[2] = {b, a};
        std::set<unsigned> seen;
        for (unsigned i = 0; i < 2; ++i)
            for (const auto & entry : network.getParticle(ends[i]).getSpringNeighbors())
            {
                if (entry.first == far[i] || entry.second == nullptr)
                    continue;   // that is the broken bond itself
                // X HAS TO BE BONDED TO THIS END, and not merely sprung to it.
                // An angle X-a-b needs X-a to be a BOND; the mesh records no
                // difference between a bond and a 1-3 pair, so without this test
                // X can already be a's 1-3 partner and the "1-3 pair across"
                // taken below is then a 1-4 relationship that no angle built.
                // Measured on 1QRA's rupture, BREAK PG O3B: the untested loop
                // collects 8 springs where the covalent graph gives
                // (degree PG - 1) + (degree O3B - 1) = 3 + 1 = 4.
                //
                // WHAT THAT COSTS, measured with one ras.nc copied into both
                // arms so nothing but this test differs: the fading moves
                // 141.06 kJ/mol without it and 32.91 with it. The excess is not
                // conservative and no force does work for it, so without the
                // test this channel outweighs the 73.7 kJ/mol Morse well it
                // belongs to and is 4.6 times the 30.5 kJ/mol of declared
                // reaction free energy -- the dominant term in the budget was a
                // counting artefact. It is network-dependent (12.99 kJ/mol on
                // actin, the only network the fading was first measured on), so
                // it has to be re-measured per network, never extrapolated.
                //
                // The PRODUCT GEOMETRY is NOT the argument for this test, and an
                // earlier note claiming the 8-spring path destroyed it was
                // confounded: those two numbers came from ras.nc files built at
                // different times, and 092's protonation step places 1742 of
                // its 3321 atoms differently on every make prep, up to 2.36 A.
                // At equal network both paths reach a product bonded to the
                // phosphorus with one proton left (PG-O 1.72 A against 1.77).
                if (!isRealBond(network, entry.first, ends[i]))
                    continue;
                // entry.first is X, a neighbour of ends[i]; the 1-3 pair the
                // angle X-ends[i]-far[i] produces is the spring X to far[i].
                // KEPT IN A LOCAL, because getSpringNeighbors() returns the map
                // BY VALUE: searching the temporary directly left the iterator
                // dangling the moment the expression ended, and three tests
                // segfaulted on the step the reaction fired.
                const auto neighbours = network.getParticle(entry.first).getSpringNeighbors();
                const auto across = neighbours.find(far[i]);
                if (across == neighbours.end() || across->second == nullptr)
                    continue;
                if (seen.insert(static_cast<unsigned>(across->second->getId())).second)
                {
                    bond.spanning.push_back(static_cast<unsigned>(across->second->getId()));
                    bond.spanningstiffness.push_back(across->second->getStiffness());
                }
            }
        if (bond.spanning.empty())
            return;
        logging::info("Reaction '%s': %zu spring(s) are the 1-3 pairs of the valence angles built on this bond, and "
                      "they will fade with its order. Without this the bond goes slack and they hold the two sides "
                      "together anyway -- which is why a leaving group did not actually leave. Each end contributes "
                      "(its degree - 1) of them and the degree counts BONDED neighbours only: the mesh records no "
                      "difference between a bond and a 1-3 pair, so a neighbour that is merely sprung to this end is "
                      "already its 1-3 partner and the pair across from it belongs to no angle. 1QRA's rupture gives "
                      "4 with that test and gave 8 without it.",
                      _rule.name.c_str(), bond.spanning.size());
    }

    for (size_t k = 0; k < bond.spanning.size(); ++k)
    {
        Spring & spring = network.getSpring(bond.spanning[k]);
        const float was = spring.getStiffness();
        const float now = bond.spanningstiffness[k] * order;
        if (was == now)
            continue;
        spring.computeLength();
        const float d = spring.getLength() - spring.getEquilibrium();
        bond.faded += 0.5 * static_cast<double>(was - now) * static_cast<double>(d) * static_cast<double>(d);
        spring.setStiffness(now);
    }

    // AND IT IS SAID WHEN THE JUNCTION HAS LET GO, once. Nothing else reports it:
    // getNumberOfBonds() is _bonds.size() and no entry is ever removed, so the
    // "bonds formed" line counts formations and cannot fall.
    if (!bond.undone && order < 0.1f)
    {
        bond.undone = true;
        logging::info("Reaction '%s': the broken bond's junction has LET GO -- its order is down to %.3f, so the "
                      "%zu spring(s) across it are down to %.1f %% of their stiffness. The fading has moved %.2f "
                      "kJ.mol-1, which no force did work for.",
                      _rule.name.c_str(), static_cast<double>(order), bond.spanning.size(),
                      100.0 * static_cast<double>(order), bond.faded);
    }
}

void Reaction::_advanceCoupling(SpringNetwork & network, Bond & bond) const
{
    if (bond.driver < 0 || bond.morsed.empty())
        return;
    const Spring & driver = network.getSpring(static_cast<unsigned>(bond.driver));
    const float alpha = driver.getMorseAlpha() > 0.0f ? driver.getMorseAlpha() : 2.1f;
    const float dr = driver.getLength() - driver.getEquilibrium();
    // Clamped: past the minimum the bond is MORE than made, and a factor above
    // one would deepen a well the chemistry is undoing.
    float order = std::exp(-alpha * (dr > 0.0f ? dr : 0.0f));
    if (order > 1.0f)
        order = 1.0f;

    for (size_t k = 0; k < bond.morsed.size(); ++k)
    {
        Spring & well = network.getSpring(bond.morsed[k]);
        const double was = static_cast<double>(well.getEnergy());
        well.setDissociation(bond.morsedepth[k] * (1.0f - order));
        // What the rescaling moved, at this geometry: the well's energy before
        // and after, with nothing having happened in between.
        const float d = well.getLength() - well.getEquilibrium();
        const float u = std::exp(-well.getMorseAlpha() * d);
        const double now = static_cast<double>(well.getDissociation()) *
                           static_cast<double>((1.0f - u) * (1.0f - u));
        bond.coupled += now - was;
    }
}

void Reaction::_advanceRamps(SpringNetwork & network, unsigned iteration)
{
    for (Bond & bond : _bonds)
    {
        if (iteration <= bond.step)
            continue;
        if (!bond.gapped)
        {
            _reportGap(network, bond, iteration);
            bond.gapped = true;
        }
        _advanceCoupling(network, bond);
        // A PLACED BOND IS CHECKED FOR ARRIVAL EVERY STEP, where one drawn in
        // slowly is checked only once its ramp is over. A placement puts the
        // atoms 0.03 A from the target at the firing step, and waiting until the
        // ramp ended left the new bond held by nothing but a Morse well -- flat
        // past half an angstrom, which is what makes it break and what makes it
        // a poor latch. Measured: the bond reached 1.64 A and drifted out to
        // 3.19 +/- 0.61 A while the broken one stayed put at 2.21 +/- 0.07.
        // ONLY for a placed bond, though. Mid-ramp, a bond being drawn in can
        // sit within the arrival window of an equilibrium that is still moving,
        // and stiffening there would hand the ramp a stiff spring to drag the
        // rest of the way -- which is forcing, the thing this design refuses.
        if (bond.placed)
            _stiffenArrived(network, bond, iteration);
        _fadeJunction(network, bond);
        if (iteration > bond.step + _ramp)
        {
            _stiffenArrived(network, bond, iteration);
            if (!bond.released)
            {
                // WHAT BREAKING A BOND COSTS, which is the channel the declared
                // ENERGY does not cover. A leaving spring's rest length is drawn
                // OUTWARD to steric contact before its exclusion is dropped --
                // the protection that keeps a released pair from meeting the
                // full steric wall of its own neighbour in one step -- and the
                // structure resists, so the draw pumps strain in. Measured on
                // 1QRA's hydrolysis: about 400 kJ/mol, thirteen times the
                // chemistry. Reported rather than hidden, because it is not
                // returned: releaseSpring sets the stiffness to zero and the
                // stored energy leaves the potential, while the force it exerted
                // on the way has already gone into the atoms.
                double held = 0.0;
                for (unsigned id : bond.leaving)
                {
                    const Spring & spring = network.getSpring(id);
                    const double d = static_cast<double>(spring.getLength()) -
                                     static_cast<double>(spring.getEquilibrium());
                    held += 0.5 * static_cast<double>(spring.getStiffness()) * d * d;
                }
                if (!bond.leaving.empty())
                    logging::info("Reaction '%s': the leaving group's %zu spring(s) were holding %.2f kJ.mol-1 of "
                                  "strain when released -- the price of drawing them out, which no declared ENERGY "
                                  "pays for.",
                                  _rule.name.c_str(), bond.leaving.size(), held);
                for (unsigned id : bond.leaving)
                    network.releaseSpring(id);
                bond.released = true;
                if (!bond.leaving.empty())
                    logging::info("Reaction: leaving group let go at step %u, %zu spring(s) broken.",
                                  iteration, bond.leaving.size());
                _reportBudget(network, bond, iteration);
                _reportStroke(network, bond);
                if (bond.driver >= 0)
                    logging::info("Reaction '%s': the coupling moved %.2f kJ.mol-1 while undoing %zu well(s) as the "
                                  "new bond formed. No force did work for it -- it is the price of scaling a depth, "
                                  "the same concession EVB makes for a coupling it fits rather than derives.",
                                  _rule.name.c_str(), bond.coupled, bond.morsed.size());
            }
            continue;
        }
        if (_ramp == 0)
            continue;
        const float t = static_cast<float>(iteration - bond.step) / static_cast<float>(_ramp);
        for (size_t k = 0; k < bond.springs.size(); ++k)
            network.getSpring(bond.springs[k]).setEquilibrium(bond.born[k] + t * (bond.target[k] - bond.born[k]));
        for (size_t k = 0; k < bond.leaving.size(); ++k)
            network.getSpring(bond.leaving[k])
                .setEquilibrium(bond.leavingborn[k] + t * (bond.leavingtarget[k] - bond.leavingborn[k]));
        for (size_t k = 0; k < bond.stroke.size(); ++k)
            network.getSpring(bond.stroke[k])
                .setEquilibrium(bond.strokeborn[k] + t * (bond.stroketarget[k] - bond.strokeborn[k]));
    }
}

} // namespace spn
} // namespace biospring
