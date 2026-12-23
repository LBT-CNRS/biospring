#ifndef __IO_REACTIONRULE_H__
#define __IO_REACTIONRULE_H__

#include <string>
#include <vector>

// The data a .react declares, with NO reader and no ReaderBase: spn/Reaction.h
// needs these structs, and IO/ReaderBase.h carries SpnReaderBase, which holds a
// SpringNetwork* -- so pulling the reader in from the network's own header
// closed an include cycle.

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
    // Which residue the atom has to belong to, empty for any. A name alone is
    // not always enough: 1QRA's Ras carries 389 atoms called "O" -- 223 waters
    // and 166 backbone carbonyls -- and exactly one water attacks the gamma
    // phosphorus. Set by a RESIDUE record.
    std::string residue;
};

// Where an attack counts, for one end. Same two columns and the same lobe
// parser as a .psite line and a .hbond line, so the three cannot drift apart on
// the one thing they share.
struct ReactionSite
{
    std::string label;
    std::string antecedent;
    std::string antecedent2;
    // A THIRD BOND, which is what turns a lone pair from a guess into a
    // direction. One antecedent aims the site AWAY from that single neighbour:
    // right for an apical approach at a phosphorus, wrong for an amine. On a
    // tetrahedral nitrogen the lone pair lies 70.53 deg off the away-from-CA
    // axis, so max(cos, 0)^2 caps a chemically perfect Burgi-Dunitz attack at
    // 1/9 = 0.1111 -- below the 0.500 that 077, 079 and 080 all ask for. The
    // declaration therefore made its own threshold unreachable.
    //
    // Measured on 077's own pre-attack pair, which IS 1VY4's (MET Q1076 ->
    // PHE P1076 at 3.204 A): we 0.8211 at the carbonyl, whose '^' lobes sit at
    // 105 deg of the C=O axis and are right, wn 0.2012 at the amine, product
    // 0.1652 against a threshold of 0.500. Worse than a cap: the carbon sits
    // 63.35 deg off the CA->N axis where an sp3 lone pair points at 70.53, so
    // the score RISES as the attack leaves the lone pair.
    //
    // Name all three bonded neighbours and the direction is the lone pair
    // exactly, because the four unit vectors of a tetrahedral centre sum to
    // zero: -(e_CA + e_H1 + e_H2) = e_lp. The same pair's ceiling becomes
    // 1.0000. An NH3+ has no lone pair at all and three hydrogens will place a
    // fourth bond, not a direction -- see the amine's own protonation.
    //
    // Mutually exclusive with the lobe forms, and the reader refuses both: a
    // lobe pair is an axis plus a plane the two lobes sit off, a lone pair is
    // the bond that is NOT there, which only the bonds that are can place.
    std::string antecedent3;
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

// ONE BOND THE REACTION BREAKS, named by the two labels it joins.
//
// NOT THE SAME THING AS A LEAVING GROUP, and conflating them produces the wrong
// molecule. SLEEP releases the named atom from EVERYTHING, which is right for a
// group that departs -- a free acid's OXT, an aminoacyl-tRNA's O3' -- and wrong
// for a BRIDGE. In an NTP hydrolysis the bond that breaks is PG-O3B and the
// bridging oxygen STAYS on the beta phosphorus, where it becomes GDP's terminal
// oxygen. Declared as SLEEP O3B instead, it was released from all eight of its
// neighbours, PB included, and the product was an inorganic phosphate beside a
// GDP missing its terminal oxygen.
struct ReactionBreak
{
    std::string first;
    std::string second;
    // THE DISSOCIATION ENERGY, OPTIONAL, in kJ.mol-1. Zero -- the default, and
    // what every template written before this field says -- keeps the old
    // mechanism: the spring's rest length is dragged outward to steric contact
    // and the spring is then deleted. That drags work in and throws stored
    // energy away, both measured (see spring_shared.h).
    //
    // A positive value turns that spring into a Morse well instead, so the bond
    // breaks by being pulled and neither leak happens. It is an EFFECTIVE depth,
    // not a handbook bond energy: a real P-O is 500-600 kJ.mol-1, which at 300 K
    // is 240 kT and would never break, while a hydrolysis is exergonic because
    // the products are stabilised by solvation and resonance that an implicit
    // solvent does not contain. Calibrating it is the same concession EVB makes
    // for its off-diagonal coupling.
    double dissociation = 0.0;
};

// ONE bond the product has that the reactants did not, by label. The MESH makes
// every pair among its labels, because it IS a bond+angle mesh and a valence
// angle needs its 1-3 pair; that is right for the group a reaction builds and
// wrong for a single transfer. A proton leaving one oxygen for another is
// BREAK plus one BOND, and nothing else.
struct ReactionBond
{
    std::string first;
    std::string second;
    float length = 0.0f;
};

// A charge the product carries, by label.
struct ReactionCharge
{
    std::string label;
    float value = 0.0f;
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
    // COUPLE: the depth of every well this rule BREAKS is scaled by how far the
    // bond it MAKES still is. A bond that comes undone because another one forms
    // is what a transition state is, and it is what neither mechanism does on
    // its own -- measured on 1QRA, the old path breaks the bond and cannot
    // account for it, a lone Morse accounts for it and does not break it.
    //
    // The scaling factor is the bond order of the forming bond, exp(-alpha.dr),
    // which is ReaxFF's own quantity and the thing EVB puts off the diagonal.
    bool couple = false;

    // PLACE <shift>: move the electrophile's own group to the PRODUCT geometry
    // at the firing step, the leaving fragment's bond opened by `shift` angstrom.
    //
    // WHY IT EXISTS. Measured on 1QRA, moving the attacking oxygen ALONE to the
    // product's bond length costs 2544 kJ/mol of 12-6 -- its worst neighbour
    // being an oxygen of the phosphate ITSELF at 1.86 A, where a real phosphate
    // has 2.5 A. The destination is OCCUPIED until the group rearranges. Moving
    // the group together costs -4.9 kJ/mol at a 0.60 A departure against +481
    // for the reactant: 486 kJ/mol BETTER. Completion is therefore not an energy
    // problem, and declared energy, a softened mesh and bond-order coupling were
    // each measured and each fails.
    double place = -1.0;   // A, negative = off
    // Ends whose ORIENTATION is deliberately not a criterion. A water
    // rotates on a picosecond timescale -- measured here, its lone-pair
    // axis sweeping 25 to 165 degrees within a few hundred steps once
    // nothing holds it -- so its instantaneous orientation is a thermal
    // variable and not a property of the site. Conditioning a reaction on
    // it makes the rate depend on where a hydrogen-placing tool happened
    // to put two protons that no crystal structure resolves.
    std::vector<std::string> freeRotors;
    // 0: a pair that has reacted is never considered again, which a bond
    // needs. >0: it may react again after that many steps, which is how a
    // motor cycles -- one chemical step per transition, where the retired
    // powerstroke.period counted iterations.
    unsigned repeat = 0;

    // ---- POST: consequences. ----
    std::vector<ReactionInternal> internals;
    std::vector<std::string> mesh; // sprung pairwise
    std::vector<ReactionStroke> stroke;
    double energy = 0.0; // kJ/mol the stroke must be worth; 0 takes it as written
    std::vector<ReactionBreak> breaks;
    // Charges the PRODUCT carries, where they differ from the reactants'.
    // Without this a condensation or a hydrolysis keeps every charge it
    // started with, and the product is a different species from the one
    // the chemistry makes: measured on the nucleotide template, the new
    // phosphate came out +0.4170 e heavy -- the attacking water's second
    // proton, which the reaction never removes. It is also the only
    // channel this engine HAS for turning a reaction into motion, since
    // mechanical energy here lives in the potential's own terms and
    // nowhere else: change a charge and the Coulomb term does work.
    std::vector<ReactionBond> bonds;
    std::vector<ReactionCharge> charges;
    std::vector<std::string> sleep;
    unsigned ramp = 0; // steps the targets travel over

    // Whether `label` is declared by an ATOM record.
    bool declares(const std::string & label) const;
};

} // namespace io
} // namespace biospring

#endif // __IO_REACTIONRULE_H__
