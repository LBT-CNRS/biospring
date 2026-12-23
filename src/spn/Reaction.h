#ifndef __SPN_PEPTIDEBOND_H__
#define __SPN_PEPTIDEBOND_H__

#include <map>
#include <set>
#include <string>
#include <unordered_map>
#include <vector>

#include "configuration/Configuration.hpp"
#include "reduce/ReduceRuleContainer.hpp"
#include "IO/ReactionRule.h"

namespace biospring
{
namespace spn
{

class SpringNetwork;

// Makes a covalent bond during a run, by rewriting the spring topology.
//
// WHY THIS IS NOT A POTENTIAL. The hydrogen bond term can already bring a
// nucleophile onto a carbonyl carbon at the Burgi-Dunitz angle -- that is what
// an out-of-plane lobe site is for, and it is the whole of stage one. What no
// well can express is the rest: after the bond is made the two residues are ONE
// molecule, with a peptide plane that resists rotation, and they do not come
// apart when the well is climbed. A deeper well is still a well. So stage two
// does the only thing that actually changes the molecule -- it changes the
// springs -- and does it once, for good.
//
// WHERE THE NEW SPRINGS COME FROM. Not from this file. They come from the same
// .rbody rule that would have created them had the bond been there from the
// start: X_PSI is {CA, C, O, +N, +H, +CA}, sprung pairwise, which IS the peptide
// plane in this model. The product is therefore the model's own peptide and not
// a special case that has to be maintained beside it.
//
// The one thing the rule cannot supply is WHICH residue is the "+" one.
// RigidBodyBuilder answers that from the order residues appear in the file,
// which is exactly right at build time and useless here: two amino acids that
// meet in solution are not neighbours in anybody's file. So the pair is chosen
// geometrically and the rule is resolved against it -- unprefixed names in the
// residue that brings the carbonyl, "+" names in the one that brings the amine.
class Reaction
{
  public:
    // THE POTENTIAL'S TERMS, read off the network. A reaction converts energy
    // only by changing the potential, so the conversion IS the difference
    // between two of these -- taken once before the parameters change and once
    // after the ramp has finished moving them. Nothing else in this engine
    // measures it, and without the measurement "the reaction delivers work" is
    // an assertion.
    struct Budget
    {
        float spring = 0.0f;
        float coulomb = 0.0f;
        float steric = 0.0f;
        float hbond = 0.0f;
        float dihedral = 0.0f;
        float kinetic = 0.0f;
        float potential() const { return spring + coulomb + steric + hbond + dihedral; }
    };

    // One bond that has been made. Kept for the ramp, for the log, and because
    // the pair must never be considered again.
    struct Bond
    {
        unsigned electrophile = 0; // particle index, the carbonyl carbon
        unsigned nucleophile = 0;  // particle index, the attacking nitrogen
        unsigned step = 0;         // the iteration it formed on
        // The springs this bond created, with where each one was born and where
        // it is being drawn to. Springs that already existed are not listed:
        // they belong to whatever made them.
        std::vector<unsigned> springs;
        std::vector<float> born;   // A
        std::vector<float> target; // A
        // The leaving group's own springs, drawn OUTWARD over the same ramp and
        // then broken. They are separate because they end differently: the
        // fifteen above are kept, these are let go of.
        std::vector<unsigned> leaving;
        std::vector<float> leavingborn;
        std::vector<float> leavingtarget;
        // The STROKE: springs that already existed, whose equilibrium this
        // firing moves. Where the work the reaction delivers is put. Separate
        // from `springs` because ENERGY may scale these and must never scale a
        // mesh, whose rest lengths are built from the internal coordinates.
        std::vector<unsigned> stroke;
        std::vector<float> strokeborn;
        std::vector<float> stroketarget;
        // The length each stroke spring HAD when it was armed, so the motion it
        // asked for and the motion it got can be compared in angstroms.
        std::vector<float> strokestart;
        // The springs born carrying the reaction's declared energy: soft, at the
        // product's rest length, and stiffened to the force field's value once
        // they have spent it. Indices into `springs`.
        std::vector<size_t> softened;
        // THE BONDS THIS FIRING TURNED INTO MORSE WELLS, with the depth each was
        // given. Kept because COUPLE scales that depth by how far the bond being
        // MADE still is: a bond that breaks because another one forms is what a
        // transition state IS, and it is the one thing neither the old path nor
        // a lone Morse well does. Measured on 1QRA: the old path breaks the bond
        // (2.84 A) and cannot account for it, a lone Morse accounts for it and
        // does not break it (1.68 A against 1.645 at rest).
        std::vector<unsigned> morsed;
        std::vector<float> morsedepth;   // kJ.mol-1, the full depth
        // The spring whose length drives that scaling -- the bond being made --
        // and the running total of the energy the scaling has moved, which is
        // reported rather than hidden: scaling a well's depth is not by itself
        // conservative, exactly as EVB's off-diagonal coupling is not derived
        // but fitted.
        // The atom the BREAK names on the leaving side, so PLACE knows which
        // way the fragment departs. -1 when no BREAK resolved.
        int leavingatom = -1;
        bool placed = false;   // PLACE moved this bond's group into the product
        // THE JUNCTION A BROKEN BOND WAS HOLDING UP. BREAK with a dissociation
        // energy lets its OWN spring go slack, and says nothing about the 1-3
        // pairs of the valence angles that used that bond as a leg: they still
        // tie the two sides together, which is why a leaving group does not
        // actually leave. These are the springs whose two ends sit in the two
        // residues the broken bond joined.
        std::vector<unsigned> spanning;
        std::vector<float> spanningstiffness;
        double faded = 0.0;    // kJ/mol the fading moved; not conserved, so reported
        bool undone = false;   // said once, when the junction has let go
        int driver = -1;
        double coupled = 0.0;            // kJ.mol-1, cumulative
        bool released = false;
        bool gapped = false;
        // What the potential held just before this firing rewrote it, so the
        // same terms can be read again when the ramp ends.
        Budget before;
    };

    // Reads the rules and resolves the two atom names. Does nothing, and stays
    // disabled, when the setting is off.
    void setup(SpringNetwork & network, const configuration::ReactionSetting & settings);

    bool isEnabled() const { return _enabled; }

    // One step: advances any ramp in progress, then looks for a pair that has
    // been in the attack conformation long enough and bonds it. Returns how
    // many bonds were made on this step.
    unsigned update(SpringNetwork & network, unsigned iteration);

    // Whether a ramp is still moving rest lengths on this step. The CPU reads
    // the Spring objects directly and needs no warning; a backend holding its
    // own COPY of them does, or the bond forms and then never contracts.
    bool isRamping(unsigned iteration) const
    {
        if (_ramp == 0)
            return false;
        for (const Bond & bond : _bonds)
            if (iteration > bond.step && iteration <= bond.step + _ramp)
                return true;
        return false;
    }

    unsigned getNumberOfBonds() const { return static_cast<unsigned>(_bonds.size()); }
    const std::vector<Bond> & getBonds() const { return _bonds; }

    // How close the closest candidate pair currently is, in A, and the angular
    // factor it carries. Both are what the .msp thresholds are compared against,
    // so a run that never bonds can be asked which of the two conditions it is
    // failing rather than only that it failed.
    float getClosestApproach() const { return _closest; }
    // The criteria themselves, which used to be read off the .msp and now
    // come from the .react, so the report quotes what actually gated.
    float getDistanceCriterion() const { return _distance; } // A
    float getWeightCriterion() const { return _weight; }     // 0..1
    // kJ/mol the last firing armed into the STROKE springs; 0 when the
    // reaction declares none and delivers only what its product stores.
    double getArmedEnergy() const { return _armed; }
    float getBestWeight() const { return _bestweight; }

  protected:
    /// Whether `particle` is the atom originally called `name` -- directly, or
    /// through the reduction's renaming. A reduced network calls alanine's
    /// carbonyl carbon AC, and nothing here would ever find a "C".
    bool _isNamed(const SpringNetwork & network, unsigned particle, const std::string & name) const;
    /// `name` as the reduction renamed it inside `resname`, or empty.
    std::string _translate(const std::string & resname, const std::string & name) const;
    /// The name this particle had BEFORE the reduction renamed it, or the name
    /// it carries when nothing renamed it.
    std::string _original(const SpringNetwork & network, unsigned particle) const;

    // The particle of `residue` named `name`, or -1.
    int _atomInResidue(const SpringNetwork & network, unsigned residue, const std::string & name) const;

    // Whether `particle` is already covalently bound to an atom named `other`
    // in a DIFFERENT residue -- which is what "this terminus is already used"
    // means, and what makes the formation irreversible without a flag to keep.
    bool _isFree(const SpringNetwork & network, unsigned particle, const std::string & other) const;

    // The torsions AMBER puts on a peptide bond, learned from one the network
    // already has rather than written down here -- see _learnTorsionPattern.
    struct TorsionPattern
    {
        std::string before; // the atom name on the carbonyl side
        std::string after;  // the atom name on the amine side
        unsigned family = 0;
        unsigned table = 0;
    };
    void _learnTorsionPattern(const SpringNetwork & network);
    void _addTorsions(SpringNetwork & network, unsigned electrophile, unsigned nucleophile);
    // Finds the leaving group's springs and gives each one a target far enough
    // out that breaking it costs nothing. Returns how many it found.
    unsigned _markLeavingGroup(SpringNetwork & network, unsigned electrophile, Bond & bond);

    void _form(SpringNetwork & network, unsigned electrophile, unsigned nucleophile, unsigned iteration);
    // Makes the single bonds the product has and the reactants did not: a
    // proton that left one oxygen for another, and nothing a MESH could say.
    void _makeBonds(SpringNetwork & network, Bond & bond, unsigned electrophile, unsigned nucleophile,
                    const std::map<std::string, const io::ReactionAtom *> & atomof);
    // Gives the PRODUCT the charges its own species carries. Without it a
    // condensation or a hydrolysis keeps every reactant charge, so the thing
    // left behind is not the molecule the chemistry makes.
    void _applyCharges(SpringNetwork & network, unsigned electrophile, unsigned nucleophile,
                       const std::map<std::string, const io::ReactionAtom *> & atomof);
    void _breakBonds(SpringNetwork & network, Bond & bond, unsigned electrophile, unsigned nucleophile,
                     const std::map<std::string, const io::ReactionAtom *> & atomof);
    void _armStroke(SpringNetwork & network, Bond & bond, unsigned electrophile, unsigned nucleophile,
                    const std::map<std::string, const io::ReactionAtom *> & atomof);
    void _advanceRamps(SpringNetwork & network, unsigned iteration);
    // Scales the depth of every well this firing broke by the bond order of the
    // bond it made, so one comes undone as the other forms. See the definition.
    int _resolveLabel(const SpringNetwork & network, unsigned electrophile, unsigned nucleophile,
                      const std::map<std::string, const io::ReactionAtom *> & atomof,
                      const std::string & label, bool & said, bool chemicalfirst = false) const;
    void _fadeJunction(SpringNetwork & network, Bond & bond);
    void _advanceCoupling(SpringNetwork & network, Bond & bond) const;
    // Moves the electrophile's own group to the product geometry at the firing
    // step. The only mechanism measured to let a reaction complete.
    void _placeProduct(SpringNetwork & network, Bond & bond, unsigned electrophile, unsigned nucleophile,
                       unsigned leaving) const;

    // Reads every term the network computes. Static because it asks the network
    // nothing about the reaction.
    static Budget _budget(const SpringNetwork & network);
    // What still holds the two atoms once a BREAK has become a Morse well; see
    // the definition for why it reports rather than identifies.
    void _reportSpanning(const SpringNetwork & network, unsigned a, unsigned b, unsigned named) const;
    // Prints what the firing cost and released, term by term.
    void _reportBudget(const SpringNetwork & network, const Bond & bond, unsigned iteration) const;
    // Prints the gap between the two surfaces at the geometry the reaction
    // fired in: the chemical energy the switch made available, before the
    // structure has had time to spend any of it.
    void _reportGap(const SpringNetwork & network, const Bond & bond, unsigned iteration) const;
    // Prints how much of the motion the stroke asked for actually happened.
    void _reportStroke(const SpringNetwork & network, const Bond & bond) const;
    // Puts the declared energy INTO the bonds the reaction just made, as the
    // strain of a soft spring already resting at the product's length.
    void _armFormation(SpringNetwork & network, Bond & bond);
    // Gives a formed bond the force field's stiffness, once doing so is free.
    void _stiffenArrived(SpringNetwork & network, Bond & bond, unsigned iteration);

    // The reactive sites this term reads for itself, from peptidebond.sites.
    //
    // NOT the particle's hydrogen-bond fields, which is where they used to come
    // from. Those fields are filled only by DonorAcceptorRuleReader, so an
    // attack site had to be written into the .hbond table -- a peptide-bond
    // parameter filed under the hydrogen bond's name, and worse, either file
    // could silently overwrite the other's direction on an atom both named. One
    // term, one file, one storage.
    //
    // Indexed by particle and empty when no .psite was given, in which case the
    // particle's own fields are used after all: every configuration written
    // before this setting existed depends on that.
    struct Site
    {
        int antecedent = -1;
        int antecedent2 = -1;
        // The third bond, which completes a lone pair instead of approximating
        // it. -1 everywhere a .psite or a Particle supplies the site, since
        // neither carries the column.
        int antecedent3 = -1;
        int mode = 0;       // ParticleProperties::HBOND_LOBES_*
        float cosangle = 1.0f;
        float sinangle = 0.0f;
    };
    std::vector<Site> _sites;
    bool _hassites = false;
    bool _siteforfirst = false;    // the rule declares a site for the approach's first end
    bool _siteforsecond = false;   // and for its second

    // Which numbers one end's site is built from: this term's own table when it
    // has one, the particle's own fields otherwise. The single place that choice
    // is made. Returns the INPUTS rather than the built site, so SpringNetwork
    // stays forward-declared in this header -- naming its nested
    // HydrogenBondSite here would force the whole definition in.
    Site _siteInputs(const SpringNetwork & network, unsigned index) const;

    // Resolves peptidebond.sites against the network. Residue names are matched
    // as they are; ATOM names go through the same _isNamed as everything else,
    // so one file in plain PDB names serves a reduced network and an unreduced
    // one alike -- unlike the .hbond table, which needs one file per naming
    // convention because its reader has no translation.
    void _resolveSites(const SpringNetwork & network);

    bool _enabled = false;
    configuration::ReactionSetting _settings{"reaction"};
    // The one reaction of the .react that reaction.group names. Everything
    // below that used to come from three files and a colon-separated setting
    // now comes from here.
    io::ReactionRule _rule;
    std::string _electrophilename; // "C"
    std::string _nucleophilename;  // "N"
    // Read from the .react rather than the .msp: they describe the chemistry.
    float _distance = 0.0f; // A
    float _weight = 0.0f;   // 0..1, required at BOTH ends
    unsigned _dwellsteps = 0; // consecutive steps the two conditions must hold
    unsigned _ramp = 0;     // steps the targets travel over
    unsigned _repeat = 0;   // 0 = once per pair; >0 = a motor
    // The residue each PAIR end has to belong to, empty for any. Only the two
    // ends need it: every other label is resolved inside a pivot's residue,
    // which already settles the question.
    std::string _electrophileresidue;
    std::string _nucleophileresidue;

    // THE WORK THE REACTION DELIVERS, armed by the reaction and not by a
    // step counter. The retired powerstroke fired on
    // "iteration == powerstroke.step" while the bond it was meant to serve
    // fired on geometry, and the two never spoke.
    double _armed = 0.0; // kJ/mol the last arming put in

    // Particles grouped by residue, in topology order, and the residue each
    // particle belongs to. Both are fixed for the run.
    std::vector<std::vector<unsigned>> _residues;
    std::vector<unsigned> _residueof;

    // The two candidate sets, pruned as bonds form.
    std::vector<unsigned> _electrophiles;
    std::vector<unsigned> _nucleophiles;

    // How many consecutive steps each candidate pair has satisfied both
    // conditions. A pair that fails either one is erased rather than decremented:
    // an approach that is interrupted is not a slower approach.
    std::unordered_map<unsigned long long, unsigned> _dwell;

    // Every pair that has bonded, whatever came of it. The candidate lists are
    // pruned by _isFree, which reads the springs -- so a formation that created
    // none would be retried for ever. Irreversibility is recorded, not inferred.
    std::set<unsigned long long> _bonded;

    std::vector<TorsionPattern> _torsionpattern;
    std::vector<std::string> _leaving;
    reduce::ReduceRuleContainer _translation;
    bool _hastranslation = false;

    std::vector<Bond> _bonds;
    float _closest = 0.0f;
    float _bestweight = 0.0f;
};

} // namespace spn
} // namespace biospring

#endif
