#ifndef __STATIC_BOND_BUILDER_H__
#define __STATIC_BOND_BUILDER_H__

#include <map>
#include <string>
#include <utility>
#include <vector>

#include "topology/Topology.hpp"

namespace biospring
{
namespace staticbond
{

// Hydrogen bonds and disulfide bridges as ORDINARY SPRINGS, taking their force
// constant from chemistry.
//
// WHICH BONDS EXIST IS THE USER'S INPUT, NOT THIS CODE'S GUESS. The bonds come
// from the topology -- a PDB's CONECT records, anything pdb2spn already turned
// into a spring -- and all this does is give each declared bond the force
// constant its chemistry calls for, instead of the uniform -stiffness that
// pdb2spn applies to every CONECT alike. Nothing is searched for, nothing is
// invented, and a structure that declares no bond gets no spring.
//
// An earlier version scanned every donor/acceptor pair within 3.5 A instead.
// It found bonds nobody asked for: on 072's kinase, 122 of 263 sprung pairs
// sat between 3.2 and 3.5 A with a median angular weight of 0.01 -- distance
// coincidences, not hydrogen bonds -- and they dragged the median equilibrium
// length to 3.15 A against a real bond's 2.90. No cutoff or angular filter
// fixes that honestly, because "is this a bond" is the user's question to
// answer, not a threshold's.
//
// What a spring cannot do, and it should be said plainly: it never breaks, and
// it never forms. These options hold a declared structure together; they are
// not for studying association or dissociation.

// Force constant of a hydrogen-bond spring, in kJ.mol-1.A-2.
//
// Matched to the curvature of a Morse well at its minimum:
// V = De[1 - exp(-a(r-re))]^2 has V''(re) = 2.De.a^2, and BioSpring's spring
// energy is 0.5.k.dr^2, so k = 2.De.a^2 with De = 16.7 kJ.mol-1 and
// a = 1.34 A-1. The well DEPTH has no harmonic equivalent -- a spring is
// infinitely deep -- so the curvature is what can be matched, and it is what
// sets the restoring force for the small displacements a held structure makes.
// Measured against the Morse: +11 % at 0.05 A, +22 % at 0.1 A, +49 % at 0.2 A.
// Stiffer rather than softer, which is the right direction for something whose
// job is to hold.
extern const float HYDROGEN_BOND_STIFFNESS;

// Force constant of a disulfide spring, in kJ.mol-1.A-2. AMBER ff14SB's S-S
// bond is r0 = 2.038 A with k = 1389.1 in the 0.5.k.dr^2 convention, which is
// BioSpring's own, so the value transfers with no conversion.
extern const float DISULFIDE_STIFFNESS;

// ------------------------------------------------------------------------
// Recensement des liaisons declarees
// ------------------------------------------------------------------------
//
// Every CONECT record becomes an ordinary, permanent spring: it pulls, its
// energy joins the spring total, and -- because every sprung pair is excluded
// from the non-bonded terms -- its steric and Coulomb contribution leaves the
// model. That is the intended behaviour, and it is also invisible: a file whose
// CONECT records declare hydrogen bonds or disulfide bridges looks exactly like
// a file declaring covalent bonds, and the resulting springs all carry the
// uniform -stiffness. On 073's ubiquitin that silence cost 5257 kJ/mol of
// Coulomb and 107 kJ/mol of steric energy, 58 % and 34 % of those terms.
//
// So the declared bonds are classified and reported. Nothing is changed by the
// report; it only names what the input declared, and every classification is a
// MEASUREMENT the message states, so the user can check it against the file.

// The longest bond a covalent link makes, in A. AMBER's S-S is the longest at
// 2.038 A, so this ceiling clears every covalent bond by 0.16 A while sitting
// 0.4 A below the shortest heavy-atom hydrogen bond, which is near 2.6 A.
extern const float COVALENT_BOND_CEILING;

// The longest heavy-atom separation still called a hydrogen bond, in A. The
// usual N/O...N/O ceiling; past it a declared bond is reported as unclassified
// rather than guessed at.
extern const float HYDROGEN_BOND_CEILING;

// What one declared bond turned out to be.
//
// Disulfide wins over Covalent even though a bridge is covalent and 2.04 A long:
// it is the more informative of the two, and it names exactly the springs
// -static-disulfide would retune.
enum class DeclaredBondKind
{
    Covalent,      // short enough to be a covalent link
    Disulfide,     // both ends a cysteine sulfur
    HydrogenBond,  // two of N/O/S/F, too far apart to be covalent
    Unclassified,  // longer than a hydrogen bond: neither of the above fits
};

const char * name_of(DeclaredBondKind kind);

struct DeclaredBond
{
    size_t index = 0;            // its position in the topology's spring collection
    DeclaredBondKind kind = DeclaredBondKind::Unclassified;
    double length = 0.0;         // A
    double stiffness = 0.0;      // kJ.mol-1.A-2, as the spring carries it
    std::string description;     // "A/ILE3:N -- A/LEU15:O"
};

struct DeclaredBondSurvey
{
    std::vector<DeclaredBond> bonds;
    size_t count(DeclaredBondKind kind) const;
};

// Classifies every spring the topology currently holds. Call it while those
// springs are still ONLY the declared ones -- before -cutoff or -rigidbody adds
// a mesh, after which no test can tell a CONECT record from a structural
// spring.
DeclaredBondSurvey surveyDeclaredBonds(const topology::Topology & topology);

// Surveys, then says what it found: one warning per non-covalent class, naming
// the consequence, and the bonds themselves at info level (capped, so a
// structure declaring thousands does not flood the log). Each bond is reported
// with the force constant it actually carries, so a retuning that has already
// run shows in the numbers instead of being guessed at.
//
// Call it AFTER retuneHydrogenBondSprings and retuneDisulfideSprings, and
// before any mesh is added.
void reportDeclaredBonds(const topology::Topology & topology);

// How many bonds reportDeclaredBonds names one by one before summarizing the
// rest.
extern const size_t DECLARED_BOND_REPORT_CAP;

// What a .hbond rule says about one particle: how many hydrogens it can donate
// and how many lone pairs it can accept. That is all a declared bond needs --
// enough to tell a hydrogen bond from the covalent links a CONECT also carries.
struct DonorAcceptorRole
{
    int donorCapacity = 0;
    int acceptorCapacity = 0;
};

// (residue name, particle name) -> role.
using DonorAcceptorTable = std::map<std::pair<std::string, std::string>, DonorAcceptorRole>;

// Reads a .hbond table, keeping only the two capacities. The antecedent
// columns orient a dynamic bond and mean nothing to a spring, which pulls
// along the line between two atoms; they are parsed past so one table serves
// both mechanisms.
//
// Throws std::runtime_error if the file cannot be opened.
DonorAcceptorTable readDonorAcceptorTable(const std::string & path);

// Retunes every DECLARED bond whose two ends are a donor and an acceptor to
// the hydrogen-bond force constant. Equilibrium is left untouched: it is the
// declared bond's own length, so retuning cannot deform the input structure.
//
// Returns the number of springs retuned.
size_t retuneHydrogenBondSprings(topology::Topology & topology, const DonorAcceptorTable & table, float stiffness);

// Retunes every DECLARED bond between two cysteine sulfurs to the disulfide
// force constant. Without this a bridge declared by CONECT carries the global
// -stiffness -- 8000 in the rigid-body examples, 5.8x too rigid -- silently.
//
// The sulfur is found by name: a particle whose name ends in "SG" in a residue
// whose name starts with "CY", which covers both the raw PDB name and the type
// a .grp gives it (amber.grp names it CSG).
//
// The element would be the honest test, and PDBReader does read columns 77-78
// when they are there -- but a real file often leaves them blank, and one of
// this repository's own examples does: helix_loop_sheet.pdb carries 374 atoms
// and not one element. Keying on the element would make the option work on
// some structures and silently not on others.
//
// Returns the number of springs retuned.
size_t retuneDisulfideSprings(topology::Topology & topology, float stiffness);

} // namespace staticbond
} // namespace biospring

#endif // __STATIC_BOND_BUILDER_H__
