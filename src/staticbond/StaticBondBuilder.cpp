#include "staticbond/StaticBondBuilder.h"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <string>

#include "logging.h"

namespace logging = biospring::logging;

namespace biospring
{
namespace staticbond
{

// See the header for where each of these numbers comes from.
const float HYDROGEN_BOND_STIFFNESS = 60.0f;
const float DISULFIDE_STIFFNESS = 1389.1f;
const float COVALENT_BOND_CEILING = 2.2f;
const float HYDROGEN_BOND_CEILING = 3.5f;
const size_t DECLARED_BOND_REPORT_CAP = 20;

namespace
{

bool isCysteineSulfur(const topology::Particle & particle)
{
    const auto & properties = particle.properties();
    const std::string & resname = properties.residue_name();
    const std::string & name = properties.name();
    return resname.rfind("CY", 0) == 0 && name.size() >= 2 && name.compare(name.size() - 2, 2, "SG") == 0;
}

const DonorAcceptorRole * roleOf(const DonorAcceptorTable & table, const topology::Particle & particle)
{
    const auto found = table.find({particle.properties().residue_name(), particle.properties().name()});
    return found == table.end() ? nullptr : &found->second;
}


// Whether a particle can carry a hydrogen bond at all: is it one of N, O, S, F?
//
// NOT BY NAME. A .grp renames every atom to its force-field type, and the type
// carries the residue, not the element: on 073's ubiquitin the backbone N of
// ILE3 is named IN and the O of LEU15 is LO. Reading the first letter gives I
// and L -- and, worse, PHE's FN reads as fluorine and ASN's NN as nitrogen, so
// the test does not fail cleanly, it passes on the wrong atoms. Measured: 45 of
// 47 declared bonds misclassified, and the 2 that came out right came out right
// by coincidence.
//
// NOT BY THE ELEMENT COLUMN EITHER, alone. ubiquitin.pdb fills columns 77-78 on
// all 1231 atoms, and the reduction does not carry them through: every reduced
// particle has an empty element. A real file often leaves those columns blank
// anyway -- helix_loop_sheet.pdb, in this repository, carries 374 atoms and not
// one element.
//
// THE MASS SURVIVES BOTH. The force field assigns it per type, so it is there
// whenever an .nbi.ff was given, and it is the element's own mass to three
// decimals. The element column is still preferred when the file filled it and
// nothing reduced it away, because it says so directly.
//
// A coarse-grained bead whose lumped mass happens to land on 14 or 16 would be
// read as a nitrogen or an oxygen. That is why the report prints the length and
// the force constant beside each bond: the classification is a prompt to check
// the record, not a verdict on it.
struct ElementMass
{
    const char * symbol;
    float mass;
};

// Only the four that matter here. Tolerance 0.5 Da: the nearest neighbours are
// carbon at 12.011 and sodium at 22.99, so nothing else can land inside.
const ElementMass HYDROGEN_BOND_ELEMENTS[] = {
    {"N", 14.007f},
    {"O", 15.999f},
    {"F", 18.998f},
    {"S", 32.06f},
};

bool isHydrogenBondCapable(const topology::Particle & particle)
{
    const auto & properties = particle.properties();

    std::string declared;
    for (const char c : properties.element_name())
        if (std::isalpha(static_cast<unsigned char>(c)))
            declared.push_back(static_cast<char>(std::toupper(static_cast<unsigned char>(c))));

    if (!declared.empty())
    {
        for (const ElementMass & element : HYDROGEN_BOND_ELEMENTS)
            if (declared == element.symbol)
                return true;
        return false;
    }

    const float mass = properties.mass();
    for (const ElementMass & element : HYDROGEN_BOND_ELEMENTS)
        if (std::fabs(mass - element.mass) < 0.5f)
            return true;
    return false;
}

std::string describe(const topology::Particle & particle)
{
    const auto & properties = particle.properties();
    char buffer[128];
    std::snprintf(buffer, sizeof(buffer), "%s/%s%d:%s", properties.chain_name().c_str(),
                  properties.residue_name().c_str(), properties.residue_id(), properties.name().c_str());
    return std::string(buffer);
}

} // namespace

const char * name_of(DeclaredBondKind kind)
{
    switch (kind)
    {
    case DeclaredBondKind::Covalent:
        return "covalent";
    case DeclaredBondKind::Disulfide:
        return "disulfide bridge";
    case DeclaredBondKind::HydrogenBond:
        return "hydrogen bond";
    case DeclaredBondKind::Unclassified:
        return "unclassified";
    }
    return "unclassified";
}

size_t DeclaredBondSurvey::count(DeclaredBondKind kind) const
{
    return static_cast<size_t>(std::count_if(bonds.begin(), bonds.end(),
                                             [kind](const DeclaredBond & bond) { return bond.kind == kind; }));
}

DeclaredBondSurvey surveyDeclaredBonds(const topology::Topology & topology)
{
    DeclaredBondSurvey survey;
    survey.bonds.reserve(topology.number_of_springs());

    for (size_t i = 0; i < topology.number_of_springs(); ++i)
    {
        const auto & spring = topology.get_spring(i);
        const auto & first = spring.first();
        const auto & second = spring.second();

        DeclaredBond bond;
        bond.index = i;
        // The CURRENT separation, not the equilibrium: pdb2spn sets a declared
        // bond's equilibrium to that same distance, but editspn can retune it,
        // and what classifies a bond is the geometry the file holds.
        bond.length = spring.length();
        bond.stiffness = spring.stiffness();
        bond.description = describe(first) + " -- " + describe(second);

        if (isCysteineSulfur(first) && isCysteineSulfur(second))
            bond.kind = DeclaredBondKind::Disulfide;
        else if (bond.length <= COVALENT_BOND_CEILING)
            bond.kind = DeclaredBondKind::Covalent;
        else if (bond.length <= HYDROGEN_BOND_CEILING && isHydrogenBondCapable(first) &&
                 isHydrogenBondCapable(second))
            bond.kind = DeclaredBondKind::HydrogenBond;
        else
            bond.kind = DeclaredBondKind::Unclassified;

        survey.bonds.push_back(bond);
    }

    return survey;
}

namespace
{

void reportOneClass(const DeclaredBondSurvey & survey, DeclaredBondKind kind, const char * consequence)
{
    const size_t total = survey.count(kind);
    if (total == 0)
        return;

    logging::warning("Declared bonds: %zu %s(s) among the input's CONECT records. Each is an ordinary, "
                     "permanent spring -- %s",
                     total, name_of(kind), consequence);

    size_t named = 0;
    for (const DeclaredBond & bond : survey.bonds)
    {
        if (bond.kind != kind)
            continue;
        if (named == DECLARED_BOND_REPORT_CAP)
        {
            logging::info("    ... and %zu more %s(s).", total - named, name_of(kind));
            break;
        }
        logging::info("    %s  %.2f A  k = %.1f kJ.mol-1.A-2", bond.description.c_str(), bond.length,
                      bond.stiffness);
        ++named;
    }
}

} // namespace

void reportDeclaredBonds(const topology::Topology & topology)
{
    const DeclaredBondSurvey survey = surveyDeclaredBonds(topology);
    if (survey.bonds.empty())
        return;

    logging::info("Declared bonds: %zu spring(s) from the input, %zu covalent, %zu disulfide bridge(s), "
                  "%zu hydrogen bond(s), %zu unclassified.",
                  survey.bonds.size(), survey.count(DeclaredBondKind::Covalent),
                  survey.count(DeclaredBondKind::Disulfide), survey.count(DeclaredBondKind::HydrogenBond),
                  survey.count(DeclaredBondKind::Unclassified));

    reportOneClass(survey, DeclaredBondKind::Disulfide,
                   "it holds the bridge shut, its energy counts in the spring total, and its pair leaves the "
                   "steric and Coulomb terms. -static-disulfide gives it AMBER's S-S constant "
                   "(1389.1 kJ.mol-1.A-2); the k below is what it carries now.");

    reportOneClass(survey, DeclaredBondKind::HydrogenBond,
                   "it holds the bond shut and can neither break nor form, its energy counts in the spring "
                   "total, and its pair leaves the steric and Coulomb terms. -static-hbond gives it a hydrogen "
                   "bond's constant (60.0 kJ.mol-1.A-2) and the dynamic hydrogen-bond term is what lets such a "
                   "bond break; the k below is what it carries now.");

    reportOneClass(survey, DeclaredBondKind::Unclassified,
                   "it is longer than a hydrogen bond and too long to be covalent, so what the record meant "
                   "cannot be told from the geometry. Check the CONECT serials against the atoms they name.");
}

DonorAcceptorTable readDonorAcceptorTable(const std::string & path)
{
    std::ifstream input(path);
    if (!input)
        throw std::runtime_error("cannot open donor/acceptor table '" + path + "'");

    DonorAcceptorTable table;
    std::string line;
    while (std::getline(input, line))
    {
        const size_t comment = line.find('#');
        if (comment != std::string::npos)
            line.erase(comment);

        std::istringstream fields(line);
        std::string resname, name;
        DonorAcceptorRole role;
        if (!(fields >> resname >> name >> role.donorCapacity >> role.acceptorCapacity))
            continue; // blank, comment-only, or too short to be a rule

        table[{resname, name}] = role;
    }

    if (table.empty())
        logging::warning("StaticBondBuilder: '%s' declares no donor or acceptor -- no hydrogen-bond spring "
                         "can be retuned from it.",
                         path.c_str());
    return table;
}

size_t retuneHydrogenBondSprings(topology::Topology & topology, const DonorAcceptorTable & table, float stiffness)
{
    size_t retuned = 0;
    for (size_t i = 0; i < topology.number_of_springs(); ++i)
    {
        auto & spring = topology.get_spring(i);
        // Two bonded cysteine sulfurs are a bridge, never a hydrogen bond --
        // and a thiol IS listed as both donor and acceptor, so without this
        // the hydrogen-bond pass claims every declared disulfide. It came out
        // right only because the disulfide pass runs second and retunes it
        // back, which is luck, not design.
        if (isCysteineSulfur(spring.first()) && isCysteineSulfur(spring.second()))
            continue;

        const DonorAcceptorRole * first = roleOf(table, spring.first());
        const DonorAcceptorRole * second = roleOf(table, spring.second());
        if (first == nullptr || second == nullptr)
            continue;

        // Either orientation counts: a CONECT record does not say which end
        // donates, and the spring does not care.
        const bool donorAcceptor = (first->donorCapacity > 0 && second->acceptorCapacity > 0) ||
                                   (second->donorCapacity > 0 && first->acceptorCapacity > 0);
        if (!donorAcceptor)
            continue;

        spring.set_stiffness(stiffness);
        ++retuned;
    }

    if (retuned == 0)
        logging::warning("StaticBondBuilder: not one declared bond joins a donor to an acceptor -- no "
                         "hydrogen-bond spring retuned. A structure whose CONECT records do not describe "
                         "its hydrogen bonds, or a table keyed on names the particles do not carry (a .grp "
                         "renames them), both look exactly like this.");
    else
        logging::info("Hydrogen-bond springs: %zu declared bond(s) retuned to %.1f kJ.mol-1.A-2, equilibrium "
                      "left at the declared length.",
                      retuned, stiffness);
    return retuned;
}

size_t retuneDisulfideSprings(topology::Topology & topology, float stiffness)
{
    size_t retuned = 0, cysteines = 0;
    for (size_t i = 0; i < topology.number_of_particles(); ++i)
        if (topology.get_particle(i).properties().residue_name().rfind("CY", 0) == 0)
            ++cysteines;

    for (size_t i = 0; i < topology.number_of_springs(); ++i)
    {
        auto & spring = topology.get_spring(i);
        if (!isCysteineSulfur(spring.first()) || !isCysteineSulfur(spring.second()))
            continue;
        spring.set_stiffness(stiffness);
        ++retuned;
    }

    // A structure with cysteines and no declared bridge is perfectly normal --
    // free thiols exist, and so do PDB files without CONECT records. Saying so
    // is the difference between a model without disulfides and a model that
    // silently lost them.
    if (retuned == 0 && cysteines > 0)
        logging::warning("StaticBondBuilder: %zu cysteine particle(s) but not one declared S-S bond -- no "
                         "disulfide spring retuned. Check that the structure carries CONECT records for its "
                         "bridges, and that the .grp kept the sulfur named SG.",
                         cysteines);
    else
        logging::info("Disulfide springs: %zu declared bridge(s) retuned to %.1f kJ.mol-1.A-2, equilibrium "
                      "left at the declared length.",
                      retuned, stiffness);
    return retuned;
}

} // namespace staticbond
} // namespace biospring
