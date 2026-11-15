#ifndef __PARTICLEPROPERTY_H__
#define __PARTICLEPROPERTY_H__

#include <cmath>

namespace biospring
{
namespace spn
{

// Per-particle physical properties read from the .ff force field file.
// Units (matching the simulation's internal unit system, see
// forcefield/constants.hpp): mass in Dalton (Da), charge in elementary
// charge (e), radius in Angstrom (A), epsilon in kJ.mol-1 (Lennard-Jones
// well depth), solvent accessibility surface in A^2, and two quantities
// that are NOT the same and whose names invite confusing them:
//   - hydrophobicity, the PAIRWISE term's per-particle amplitude, in
//     sqrt(kJ.mol-1.A-1): the law multiplies two of them together and the
//     product is a force amplitude (forcefield/shared/hydrophobic_shared.h).
//     It is written to the .nc as "hydrophobicity".
//   - transfer energy by accessible surface, IMPALA's, in kJ.mol-1.A-2 --
//     per unit of surface, since imp.hpp multiplies it by one
//     (forcefield/energy/imp.hpp). It is written to the .nc as
//     "hydrophobicityscale", which is the trap: the name with "scale" in it
//     is IMPALA's, not the pairwise term's.
class ParticleProperty
{
  public:
    ParticleProperty()
        : _mass(1.0), _charge(0.0), _electroncharge(0), _radius(1.0), _epsilon(0.0), _tempfactor(0.0), _occupancy(0.0),
          _hydrophobicity(0.0), _solventaccessibilitysurface(0.0), _transferenergybyaccessiblesurface(0.0),
          _ischarged(false), _ishydrophobic(false), _burying(1.0), _donorcapacity(0), _acceptorcapacity(0), _antecedentindex(-1), _antecedentindex2(-1), _hblobemode(0), _hblobecos(1.0f), _hblobesin(0.0f), _glycosidicc1(-1), _glycosidicn(-1)
    {
    }

    void setCharge(float charge);
    float getCharge() const { return _charge; }

    void setElectronCharge(int charge);
    int getElectronCharge() const { return _electroncharge; }

    bool isCharged() const { return _ischarged; }

    void setRadius(float radius) { _radius = radius; }
    float getRadius() const { return _radius; }

    void setMass(float mass) { _mass = mass; }
    float getMass() const { return _mass; }

    float getTempFactor() const { return _tempfactor; }
    void setTempFactor(float temp) { _tempfactor = temp; }

    float getOccupancy() const { return _occupancy; }
    void setOccupancy(float occupancy) { _occupancy = occupancy; }

    float getEpsilon() const { return _epsilon; }
    void setEpsilon(float epsilon) { _epsilon = epsilon; }

    float getHydrophobicity() const { return _hydrophobicity; }
    void setHydrophobicity(float hydrophobicity);
    bool isHydrophobic() const { return _ishydrophobic; }

    float getSolventAccessibilitySurface() const { return _solventaccessibilitysurface; }
    void setSolventAccessibilitySurface(float sas) { _solventaccessibilitysurface = sas; }

    float getTransferEnergyByAccessibleSurface() const { return _transferenergybyaccessiblesurface; }
    void setTransferEnergyByAccessibleSurface(float ener) {_transferenergybyaccessiblesurface = ener;};

    float getBurying() const { return _burying; }
    void setBurying(float burying) { _burying = burying; }

    // Hydrogen-bond donor/acceptor CAPACITY: how many bonds this atom can
    // hold at once in each role, not a yes/no. Chemistry sets it -- a
    // donatable hydrogen each for a donor (an amino nitrogen has two), a
    // lone pair each for an acceptor (a carbonyl oxygen has two) -- and it
    // is read from the .hbond table, whose columns are counts. 0/1 remains
    // valid and means exactly what it always did, so a table written before
    // capacities existed keeps its behaviour. A particle can be both (a
    // Ser/Thr/Tyr hydroxyl donates one and accepts two).
    unsigned donorCapacity() const { return _donorcapacity; }
    void setDonorCapacity(unsigned n) { _donorcapacity = n; }

    unsigned acceptorCapacity() const { return _acceptorcapacity; }
    void setAcceptorCapacity(unsigned n) { _acceptorcapacity = n; }

    bool isDonor() const { return _donorcapacity > 0; }
    bool isAcceptor() const { return _acceptorcapacity > 0; }

    // Index of the heavy atom this donor/acceptor hangs off, or -1 when the
    // .hbond table names none. It is what gives a hydrogen bond a direction
    // without an explicit hydrogen: the antecedent->self vector stands in
    // for where the H (or the lone pair) points, and the angle between it
    // and self->partner weights the Morse well (see
    // forcefield::hydrogen_bond_angular_factor). Measured on a B-DNA duplex,
    // that weight is ~0.25 on a real Watson-Crick bond and 0.003 on a
    // stacked same-strand pair that the distance criterion alone accepts.
    int antecedentIndex() const { return _antecedentindex; }
    void setAntecedentIndex(int index) { _antecedentindex = index; }

    // A SECOND antecedent, or -1. One is not enough for the commonest donor
    // there is. A backbone amide nitrogen is planar with two heavy
    // neighbours, CA and the previous residue's C, and its hydrogen points
    // opposite their bisector -- 58 degrees away from the CA->N direction a
    // single antecedent gives. Measured on ubiquitin's alpha helix, that
    // costs a factor 3.2 on cos^2(theta): weight 0.28 where the real N-H
    // direction gives 0.91, on bonds whose geometry is ideal.
    //
    // With both set, the direction is -(u1 + u2) normalised, which is exact
    // for any planar sp2 centre -- the protein amide, and equally a guanine
    // N1 or a thymine N3 sitting between two ring carbons. It reproduces the
    // true N-H direction to 0.7 degrees on ubiquitin (18.1 against 17.4),
    // recovering 99 % of the correct weight. This is the geometric form of
    // the rule DSSP has used since Kabsch & Sander 1983.
    int antecedentIndex2() const { return _antecedentindex2; }
    void setAntecedentIndex2(int index) { _antecedentindex2 = index; }

    // Does the second antecedent define the PLANE rather than a second bond?
    //
    // The bisector above is exact for a site with TWO heavy neighbours and ONE
    // hydrogen or lone pair. A site with ONE heavy neighbour and TWO of them is
    // the other common case, and there the bisector is the worst possible
    // answer: an exocyclic amine (guanine N2, adenine N6, cytosine N4) or a
    // carbonyl oxygen (guanine O6, cytosine O2, thymine O4) is planar sp2, so
    // its two hydrogens -- or its two lone pairs -- sit in the base plane at
    // +/- 62 degrees of the C->self axis, and "away from the antecedent" aims
    // exactly BETWEEN them. Measured over 56 amine hydrogens of a B-DNA duplex
    // the angle is 62.0, 62.1 and 62.9 degrees for DG, DA and DC, so the best
    // weight such a site can reach is cos^2(62) = 0.22, and 0.05 is what the
    // running duplex reports.
    //
    // Three of the five Watson-Crick bond types have such a site at BOTH ends,
    // so every base pair kept one bond and lost the rest: 13 of 24 complementary
    // pairs had two bonds at the right distance, 0 of 24 had two at a usable
    // angle. With the two lobes the three broken types go from 0.06-0.08 to
    // 0.89-0.94, which is what the two working types already had.
    //
    // When this is set, antecedentIndex2 is not a bonded neighbour: it is any
    // other atom of the same planar group, and it serves only to fix which
    // plane the lobes lie in. The .hbond table marks it with a '~' prefix.
    // How the second antecedent is read, and at what angle the lobes sit.
    //
    //   0  NONE       antecedent2 is a second bond; the direction is the bisector
    //   1  IN PLANE   the two lobes lie in the plane of the three atoms, which is
    //                 where an sp2 centre's two hydrogens or two lone pairs are:
    //                 an exocyclic amine (62 deg), a carbonyl oxygen
    //   2  OUT OF PLANE  the lobes leave that plane, along its normal. This is the
    //                 Burgi-Dunitz approach to a carbonyl CARBON, at 105 deg of the
    //                 C=O axis and perpendicular to the sp2 plane -- a nucleophile
    //                 attacks a carbonyl from one of its two FACES, and there are
    //                 exactly two such trajectories, so it is the same two-lobe
    //                 problem with a different angle and a different plane.
    //   3  CONE       no plane at all: the direction sweeps the whole cone at ANGLE
    //                 about the single bond, because the group ROTATES. A hydroxyl,
    //                 a thiol, a lysine ammonium. Needs no second atom, and the
    //                 .hbond table writes it '*:ANGLE'.
    //
    // WHY THE CONE IS NOT A REFINEMENT BUT A FIX. The two forms above place the
    // direction OFF the bond axis; mode 0 places it ON it. For a rotating group
    // that is not an approximation to the right answer, it is the one direction
    // the hydrogen can never have: AMBER's CT-OH-HO angle is 108.5 deg
    // (k = 460 kJ.mol-1.rad-2), so an O-H sits 71.5 deg off the C->O axis, and
    // the best weight a PERFECTLY aimed hydroxyl donation could score was
    //
    //     cos^2(71.5 deg) = 0.100
    //
    // Measured on 075's GNRA tetraloop, whose G 2'-OH -> A N7 bond is reported in
    // 86 % of GNRA structures: that bond scored 0.060 -- its ceiling, times the
    // acceptor's own weight -- and so carried -0.90 kJ.mol-1 of a 16.7 kJ.mol-1
    // well, while the SAME two residues bonded the other way round, A N6 -> G 2'-OH,
    // scored 0.655 and -8.27 kJ.mol-1 because that geometry happens to run along
    // the axis. Donor and acceptor came out swapped, held 100 % of 50 samples.
    //
    // The angles are AMBER's own, each from the X-O-H or X-N-H it belongs to:
    // 71.5 deg for an sp3 hydroxyl (CT-OH-HO 108.5), 67.0 for a phenol
    // (CA-OH-HO 113.0), 70.5 for an ammonium (CT-N3-H 109.5), 84.0 for a thiol
    // (CT-SH-HS 96.0).
    //
    // WHAT 'THE CONE' MEANS FOR THE WEIGHT. The azimuth is free, so the direction
    // taken is the point of the cone nearest the partner, and the angle to the
    // partner is then |theta - ANGLE| where theta is the angle to the axis:
    //
    //     cos t = cos(ANGLE) cos(theta) + sin(ANGLE) sin(theta)
    //
    // This is a zero-temperature rule -- the rotor is assumed to have already
    // turned to its best position. It is exact in the energy wherever the
    // azimuth is DEFINED, and where it is not (the partner on the axis, theta = 0)
    // the energy is still exactly cos^2(ANGLE) while the force direction is not,
    // which is the one place this form and a thermal average over the rotor
    // disagree. See SpringNetwork::hydrogenBondSite for what that costs, measured.
    //   4  HYDROGEN   not a reconstruction at all: the direction is the site's own
    //                 explicit HYDROGEN, donor -> H. Resolved from the topology
    //                 and from no table, the way the glycosidic frame is, and
    //                 used only where the site DONATES -- an acceptor's lone
    //                 pairs are not in the file and still have to be
    //                 reconstructed.
    //
    // WHY IT IS WORTH A FIFTH MODE. Every form above answers the same question --
    // where does the hydrogen point -- without the hydrogen. Measured on 072's
    // own hydrogens, over the held bonds where a cone site donates, the error
    // against the real O-H or N-H direction is 72.5 degrees median on the axis
    // and 21.9 with the cone, but its ninth decile is 121.3 and its worst 138.7:
    // the cone assumes the rotor is already turned towards the partner, and when
    // it is not, aiming at the partner lands up to 2 x ANGLE away. In kJ.mol-1
    // against the weight the real hydrogen gives, over 30 bonds, the axis form is
    // +187.00 too weak and the cone -66.44 too strong, of which -22.72 sits on
    // the six bonds past 90 degrees.
    //
    // Naming the hydrogen makes that error EXACTLY ZERO, by construction, on any
    // all-atom input -- and 133 of 075's 389 particles and 1424 of 072's 2814 are
    // hydrogens, so the information was there all along.
    //
    // ONLY WHERE THE SITE CARRIES EXACTLY ONE. A site with two or three
    // equivalent hydrogens -- an exocyclic amine, a lysine ammonium -- is what
    // the lobe and cone forms were built for, and they are measured at 8 to 15
    // degrees there, which costs at most 7 % of a weight. Keeping those on their
    // own form is a scope decision and not a physical one: extending this to
    // them needs a per-particle ARRAY of hydrogens, since the bond must take the
    // best-aimed of several, and that is the only thing in the way.
    static const int HBOND_LOBES_NONE = 0;
    static const int HBOND_LOBES_IN_PLANE = 1;
    static const int HBOND_LOBES_OUT_OF_PLANE = 2;
    static const int HBOND_LOBES_CONE = 3;
    static const int HBOND_LOBES_HYDROGEN = 4;

    // Which named set of Morse parameters this site belongs to, 1-based; 0 is
    // the force field's own. A PAIR uses the group's parameters only when both
    // ends are in the SAME one -- see io::HydrogenBondGroup.
    int hydrogenBondGroup() const { return _hbgroup; }
    void setHydrogenBondGroup(int group) { _hbgroup = group; }

    int lobeMode() const { return _hblobemode; }
    float lobeCos() const { return _hblobecos; }
    float lobeSin() const { return _hblobesin; }
    bool hasLobes() const { return _hblobemode != HBOND_LOBES_NONE; }

    // THE GLYCOSIDIC FRAME of this particle's own residue: the index of its
    // C1' and of the nitrogen its base hangs from, N9 for a purine and N1 for
    // a pyrimidine. Both -1 on anything that is not a nucleotide, and on a
    // nucleotide whose topology does not carry those two atoms -- a coarse
    // bead standing for a whole residue, for instance.
    //
    // It is not an antecedent and not part of the bond: it is the reference
    // the isostericity factor measures the pair against, which is why it
    // names the SUGAR and not the base. The pair of indices is set together or
    // not at all, so hasGlycosidicFrame is a single test (see
    // forcefield/shared/hbond_shared.h for what it is measured for).
    // THE SITE'S OWN HYDROGEN, when it donates and carries exactly one: the index
    // of the hydrogen bonded to it, -1 otherwise. Resolved from the topology by
    // DonorAcceptorRuleReader -- mass under 2 Da within 1.5 A inside the same
    // residue -- and never from a table, because which hydrogen hangs off a
    // donor is a fact about the structure and not a parameter.
    //
    // It does NOT replace the antecedent: the antecedent still carries the
    // ACCEPTOR role of the same site, whose lone pairs no file holds.
    int donorHydrogenIndex() const { return _donorhydrogen; }
    void setDonorHydrogenIndex(int index) { _donorhydrogen = index; }
    bool hasDonorHydrogen() const { return _donorhydrogen >= 0; }

    int glycosidicC1Index() const { return _glycosidicc1; }
    int glycosidicNIndex() const { return _glycosidicn; }
    bool hasGlycosidicFrame() const { return _glycosidicc1 >= 0 && _glycosidicn >= 0; }
    void setGlycosidicFrame(int c1, int n)
    {
        _glycosidicc1 = c1;
        _glycosidicn = n;
    }
    void setLobes(int mode, float degrees)
    {
        _hblobemode = mode;
        const float r = degrees * 3.14159265358979323846f / 180.0f;
        _hblobecos = std::cos(r);
        _hblobesin = std::sin(r);
    }

  protected:
  private:
    int _donorhydrogen = -1;
    float _mass;
    float _charge;
    int _electroncharge;
    float _radius;
    float _epsilon;
    float _tempfactor;
    float _occupancy;
    float _hydrophobicity;
    float _solventaccessibilitysurface;
    float _transferenergybyaccessiblesurface;
    bool _ischarged;
    bool _ishydrophobic;
    float _burying;
    unsigned _donorcapacity;
    unsigned _acceptorcapacity;
    int _antecedentindex;
    int _antecedentindex2;
    int _hbgroup = 0;
    int _hblobemode;
    float _hblobecos;
    float _hblobesin;
    int _glycosidicc1;
    int _glycosidicn;
};

} // namespace spn
} // namespace biospring

#endif // __PARTICLEPROPERTY_H__
