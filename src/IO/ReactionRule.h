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
    std::vector<std::string> sleep;
    unsigned ramp = 0; // steps the targets travel over

    // Whether `label` is declared by an ATOM record.
    bool declares(const std::string & label) const;
};

} // namespace io
} // namespace biospring

#endif // __IO_REACTIONRULE_H__
