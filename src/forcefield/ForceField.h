#ifndef _FORCEFIELD_H_
#define _FORCEFIELD_H_

#include "ParticleProperty.h"
#include <string>

#include <map>
#include <unordered_map>

#include "Vector3f.h"
#include "energy/spring.hpp"
#include "energy/electrostatic.hpp"
#include "energy/hydrophobic.hpp"
#include "energy/hydrogenbond.hpp"
#include "energy/steric.hpp"

namespace biospring
{
// Analytic implicit membranes. Forward declared rather than included: this
// header is pulled in almost everywhere, and the force field only holds a
// pointer to a set it does not own.
namespace membrane
{
class MembraneSet;
}

namespace forcefield
{

typedef std::map<std::string, biospring::spn::ParticleProperty> propertiesmap;

class ForceField
{
  public:
    ForceField()
        : _stericscale(1.0), _radiusrule(BIOSPRING_RADIUS_SUM), _springscale(1.0), _impscale(1.0), _impuppermebraneoffset(0.0), _implowermembraneoffset(0.0),
          _uppermembtubecurv(0.0), _lowermembtubecurv(0.0),
          _forcefieldscale(1.0), _coulombscale(1.0), _hydrophobicityscale(1.0),
          _hydrophobicitydecaylength(10.0), _dielectric(1.0), _distancedependentdielectric(false),
          _hydrogenbondscale(1.0), _hydrogenbondwelldepth(16.7), _hydrogenbondequilibrium(2.9),
          _hydrogenbondwidth(1.34)
    {
    }
    virtual ~ForceField() {}

    // Assignement operator.
    ForceField & operator=(const ForceField & other)
    {
        _stericscale = other._stericscale;
        _radiusrule = other._radiusrule;
        _springscale = other._springscale;
        _impscale = other._impscale;
        // The set is not owned, so copying the pointer is the right thing: two
        // force fields describing one system share one geometry.
        //
        // NOTE, pre-existing and left alone: the four double-membrane
        // offset/curvature fields below are NOT copied here and never were, so
        // a copied force field silently loses a geometry an MDDriver client
        // had set. Not fixed in this change because nothing in the tree copies
        // a ForceField mid-run, and a behaviour change there belongs to its
        // own commit.
        _membranes = other._membranes;
        _forcefieldscale = other._forcefieldscale;
        _coulombscale = other._coulombscale;
        _hydrophobicityscale = other._hydrophobicityscale;
        _hydrophobicitydecaylength = other._hydrophobicitydecaylength;
        _dielectric = other._dielectric;
        _distancedependentdielectric = other._distancedependentdielectric;
        _hydrogenbondscale = other._hydrogenbondscale;
        _hydrogenbondwelldepth = other._hydrogenbondwelldepth;
        _hydrogenbondequilibrium = other._hydrogenbondequilibrium;
        _hydrogenbondwidth = other._hydrogenbondwidth;
        _propertiesfromname = other._propertiesfromname;
        return *this;
    }

    void addPropertiesFromName(const std::string name, const biospring::spn::ParticleProperty & pp);
    biospring::spn::ParticleProperty getPropertiesFromName(const std::string & name) const;
    void print();

    size_t getNumberOfProperties() const { return _propertiesfromname.size(); }

    bool hasProperty(const std::string & name) const
    {
        return _propertiesfromname.find(name) != _propertiesfromname.end();
    }

    float computeElectrostaticFieldEnergy(float potential, float charge) const;

    // NOT virtual, and defined here, for the same reason as the spring pair
    // below: no subclass in the tree overrides either, and the four that exist
    // override the STERIC pair instead. Every charged pair of every step was
    // paying an indirect call, and an uninlinable one, to reach a multiply.
    // The distance-dependent dielectric is handed DOWN rather than applied here.
    // It used to live in these two bodies -- the substitution in one, the factor
    // of two in the other -- and the device, which reaches the shared law
    // straight from the kernel and never passes through here, therefore ran a
    // constant dielectric whatever the .msp asked for. Measured on
    // 080/run_screened, the only shipped file that sets the key: 143 700 kJ/mol
    // of electrostatic energy out of 376 672, 38%, at the first step, in
    // silence. The choice now lives in shared/electrostatic_shared.h, which both
    // backends compile.
    float computeElectrostaticEnergy(float charge1, float charge2, float distance) const
    {
        return _coulombscale * electrostatic_energy(charge1, charge2, distance, _dielectric,
                                                    _distancedependentdielectric);
    }
    float computeElectrostaticForceModule(float charge1, float charge2, float distance) const
    {
        return _coulombscale * electrostatic_force_module(charge1, charge2, distance, _dielectric,
                                                          _distancedependentdielectric);
    }

    virtual float computeStericEnergy(float radius1, float radius2, float epsilon1, float epsilon2,
                                      float distance) const;
    virtual float computeStericForceModule(float radius1, float radius2, float epsilon1, float epsilon2,
                                           float distance) const;

    // NOT virtual, and defined here rather than in ForceField.cpp, unlike their
    // steric neighbours above.
    //
    // Those are genuinely polymorphic -- four subclasses override
    // computeStericEnergy/ForceModule to switch Lennard-Jones variants. These
    // two never were: no subclass in the tree overrides either, so every spring
    // force in every step paid an indirect call, and an uninlinable one, to
    // reach a multiply and a subtraction. A sampling profile of RecA put the
    // pair at about 4 % of the process's own work, on top of what it cost by
    // blocking inlining at the call site.
    //
    // Making them virtual again would be a deliberate act: a subclass that
    // needs a different spring law can have it, but it should be added with
    // the override, not left standing as an option nobody took.
    float computeSpringEnergy(float distance, float stiffness, float equilibrium) const
    {
        return _springscale * spring_energy(distance, stiffness, equilibrium);
    }

    float computeSpringForceModule(float distance, float stiffness, float equilibrium) const
    {
        return _springscale * spring_force_module(distance, stiffness, equilibrium);
    }

    // The Morse pair, for a spring a reaction has given a dissociation energy.
    // spring.scale applies to both laws alike: a Morse well IS the spring term,
    // not a new one, so scaling one and not the other would make a converted
    // spring change strength at the moment of conversion.
    float computeMorseEnergy(float distance, float dissociation, float alpha, float equilibrium) const
    {
        return _springscale * morse_energy(distance, dissociation, alpha, equilibrium);
    }

    float computeMorseForceModule(float distance, float dissociation, float alpha, float equilibrium) const
    {
        return _springscale * morse_force_module(distance, dissociation, alpha, equilibrium);
    }

    float computeIMPEnergy(float x, float y, float z, float surface, float transfer) const;
    Vector3f computeIMPForceVector(float x, float y, float z, float surface, float transfer) const;

    // Same again: nothing overrides these, and they sit on the hydrophobic
    // term's per-pair path.
    float computeHydrophobicityEnergy(float hydrophobicity1, float hydrophobicity2, float distance) const
    {
        return _hydrophobicityscale *
               hydrophobic_energy(hydrophobicity1, hydrophobicity2, distance, _hydrophobicitydecaylength);
    }
    float computeHydrophobicityForceModule(float hydrophobicity1, float hydrophobicity2, float distance) const
    {
        return _hydrophobicityscale *
               hydrophobic_force_module(hydrophobicity1, hydrophobicity2, distance, _hydrophobicitydecaylength);
    }

    // Morse potential between a donor and an acceptor heavy atom (see
    // energy/hydrogenbond.hpp for the derivation of the default De/re/a).
    // NOT virtual, and defined here, for the reason the electrostatic and
    // spring pairs above are: nothing overrides them. They are read once per
    // bond in computeHydrogenBondForces' parallel loop and again for every
    // candidate _assignHydrogenBondPairs ranks, every step.
    float computeHydrogenBondEnergy(float distance) const
    {
        return _hydrogenbondscale *
               hydrogen_bond_energy(distance, _hydrogenbondwelldepth, _hydrogenbondequilibrium,
                                    _hydrogenbondwidth);
    }
    float computeHydrogenBondForceModule(float distance) const
    {
        return _hydrogenbondscale *
               hydrogen_bond_force_module(distance, _hydrogenbondwelldepth, _hydrogenbondequilibrium,
                                          _hydrogenbondwidth);
    }

    // The same two, on parameters the CALLER supplies. A pair whose two ends
    // name the same group does not use the force field's well: a peptide bond's
    // is two orders of magnitude deeper and sits at 1.33 A rather than 2.90.
    // See io::HydrogenBondGroup and SpringNetwork::hydrogenBondParameters.
    float computeHydrogenBondEnergy(float distance, float welldepth, float equilibrium, float width) const
    {
        return _hydrogenbondscale * hydrogen_bond_energy(distance, welldepth, equilibrium, width);
    }
    float computeHydrogenBondForceModule(float distance, float welldepth, float equilibrium, float width) const
    {
        return _hydrogenbondscale * hydrogen_bond_force_module(distance, welldepth, equilibrium, width);
    }
    // The core repulsion's energy, measured from the cutoff its force is applied
    // up to. The scale multiplies the SHIFTED well, so the energy stays zero at
    // equilibrium whatever the scale is.
    float computeHydrogenBondCoreRepulsionEnergy(float distance, float welldepth, float equilibrium,
                                                 float width) const
    {
        return _hydrogenbondscale *
               hydrogen_bond_core_repulsion_energy(distance, welldepth, equilibrium, width);
    }

    // ================================================================================
    // Getters and setters
    //
    // All *Scale members below are dimensionless multipliers applied
    // uniformly to the corresponding energy/force term (see msp options
    // spring.scale, steric.gridscale, coulomb.scale, imp.scale,
    // hydrophobicity.scale in doc/MSP_Options.md); they do not change units,
    // only magnitude. _dielectric is likewise dimensionless (relative
    // permittivity, applied on top of vacuum permittivity in
    // electrostatic_energy/electrostatic_force_module).

    float getCoulombScale() const { return _coulombscale; }
    void setCoulombScale(float coulombscale) { _coulombscale = coulombscale; }

    float getForceFieldScale() const { return _forcefieldscale; }
    void setForceFieldScale(float forcefieldscale) { _forcefieldscale = forcefieldscale; }

    float getStericScale() const { return _stericscale; }
    void setStericScale(float stericscale) { _stericscale = stericscale; }

    // How two radii combine, as one of BIOSPRING_RADIUS_* in
    // shared/steric_shared.h. Each subclass sets the default of its own
    // canonical parameter set in its constructor; this setter exists so that
    // steric.radiusrule in the .msp can override it when a force-field file is
    // paired with a law it did not come from. The .ff files disagree about what
    // their `radius` column holds, so nothing else can get this right.
    int getRadiusRule() const { return _radiusrule; }
    void setRadiusRule(int rule) { _radiusrule = rule; }

    float getSpringScale() const { return _springscale; }
    void setSpringScale(float springscale) { _springscale = springscale; }

    float getIMPScale() const { return _impscale; }
    void setIMPScale(float impscale) { _impscale = impscale; }

    float getImpDoubleMembraneUpperMembOffset() const { return _impuppermebraneoffset; }
    void setImpDoubleMembraneUpperMembOffset(float offset) { _impuppermebraneoffset = offset; }

    float getImpDoubleMembraneLowerMembOffset() const { return _implowermembraneoffset; }
    void setImpDoubleMembraneLowerMembOffset(float offset) { _implowermembraneoffset = offset; }

    float getImpDoubleMembraneUpperMembTubeCurv() const { return _uppermembtubecurv; }
    void setImpDoubleMembraneUpperMembTubeCurv(float curv) { _uppermembtubecurv = curv; }

    float getImpDoubleMembraneLowerMembTubeCurv() const { return _lowermembtubecurv; }
    void setImpDoubleMembraneLowerMembTubeCurv(float curv) { _lowermembtubecurv = curv; }

    // The analytic membranes read from impala.path, or nullptr when the .msp
    // named no file. NOT OWNED: SpringNetwork holds the set, because it also
    // holds the reader that filled it and the configuration that named it.
    //
    // When this is set, the four offset/curvature parameters above are IGNORED
    // -- a .memb file describes the geometry completely, and adding an
    // interactive offset to a formula whose own frame the file chose would
    // move a membrane nobody asked to move. An MDDriver client that sets one
    // against a file is told so once, in SpringNetwork.
    const membrane::MembraneSet * getMembranes() const { return _membranes; }
    void setMembranes(const membrane::MembraneSet * membranes) { _membranes = membranes; }
    bool hasAnalyticMembranes() const;

    float getHydrophobicityScale() const { return _hydrophobicityscale; }
    void setHydrophobicityScale(float hydrophobicityscale) { _hydrophobicityscale = hydrophobicityscale; }

    // The distance over which the pairwise hydrophobic attraction decays, in A
    // (msp: hydrophobicity.decaylength). A solvent property the modeller picks,
    // like _dielectric below, not a universal constant.
    float getHydrophobicityDecayLength() const { return _hydrophobicitydecaylength; }
    void setHydrophobicityDecayLength(float decaylength) { _hydrophobicitydecaylength = decaylength; }

    float getDielectric() const { return _dielectric; }
    void setDielectric(float dielectric) { _dielectric = dielectric; }

    // Distance-dependent dielectric: epsilon(r) = dielectric * r, with r in
    // Angstrom (Warshel & Levitt 1976). A constant dielectric of 78 screens a
    // pair 3 A apart exactly as hard as one 30 A apart, which is wrong in the
    // direction that matters here: no water molecule fits between two atoms
    // at contact, so the short-range interaction is barely screened in
    // reality. Measured on a native alpha-helix hydrogen bond of ubiquitin,
    // the amide/carbonyl attraction is -13.61 kJ/mol unscreened and -0.17 at
    // 78 -- annihilated.
    //
    // The FORCE is not the same substitution. With epsilon(r) = e0*r the
    // energy goes as 1/r^2, so the force goes as 2/r^3: putting e0*r into the
    // force formula alone would give half the right answer, and nothing but a
    // gradient check would notice.
    bool isDistanceDependentDielectric() const { return _distancedependentdielectric; }
    void setDistanceDependentDielectric(bool on) { _distancedependentdielectric = on; }

    // Hydrogen-bond Morse potential parameters. Defaults derived from
    // literature (see energy/hydrogenbond.hpp); settable mainly for testing.
    float getHydrogenBondScale() const { return _hydrogenbondscale; }
    void setHydrogenBondScale(float scale) { _hydrogenbondscale = scale; }

    float getHydrogenBondWellDepth() const { return _hydrogenbondwelldepth; }
    void setHydrogenBondWellDepth(float welldepth) { _hydrogenbondwelldepth = welldepth; }

    float getHydrogenBondEquilibrium() const { return _hydrogenbondequilibrium; }
    void setHydrogenBondEquilibrium(float equilibrium) { _hydrogenbondequilibrium = equilibrium; }

    float getHydrogenBondWidth() const { return _hydrogenbondwidth; }
    void setHydrogenBondWidth(float width) { _hydrogenbondwidth = width; }

  protected:
    float _stericscale;
    int _radiusrule;
    float _springscale;
    float _impscale;
    const membrane::MembraneSet * _membranes = nullptr;
    float _impuppermebraneoffset;
    float _implowermembraneoffset;
    float _uppermembtubecurv;
    float _lowermembtubecurv;
    float _forcefieldscale;
    float _coulombscale;
    float _hydrophobicityscale;
    float _hydrophobicitydecaylength;
    float _dielectric;
    bool _distancedependentdielectric;
    float _hydrogenbondscale;
    float _hydrogenbondwelldepth;
    float _hydrogenbondequilibrium;
    float _hydrogenbondwidth;

  private:
    propertiesmap _propertiesfromname;
};

} // namespace forcefield
} // namespace biospring

#endif
