#ifndef _SPRINGNETWORK_H_
#define _SPRINGNETWORK_H_

#include <array>
#include "configuration/Configuration.hpp"
#include "spn/PeptideBond.h"

#include "forcefield/ForceField.h"

#include "IO/modern.hpp"

#include "grid/PotentialGrid.hpp"

#include "measure.hpp"
#include "nsearch.hpp"
#include "timeit.hpp"

#include "Constraint.h"
#include "InsertionVector.h"
#include "interactor/Interactor.h"
#include "Particle.h"
#include "Selection.h"
#include "Spring.h"
#include "Vector3f.h"

#include <cstdlib>
#include <cstring>
#include <stdio.h>
#include <set>
#include <vector>

#include <iostream>
#include <memory>
#include <utility>

namespace biospring
{
namespace spn
{

class Spring;

class SpringNetwork
{
  private:
    struct Grids
    {
        // PotentialGrid is the container type -- a scalar field with its
        // gradient -- not a statement about which potential. Both members
        // are one, so each is named for what it actually holds.
        grid::PotentialGrid electrostatic;
        grid::PotentialGrid density;
    };

    struct Energies
    {
        // The --rigidbody/ENM mesh's own energy. The torsions keep a
        // dedicated channel instead of being folded in here, since "spring
        // energy" is only a meaningful, self-contained quantity for a plain
        // ENM/rigid-body network.
        float spring = 0.0f;
        float dihedral = 0.0f;
        float electrostatic = 0.0f;
        float steric = 0.0f;
        float kinetic = 0.0f;
        float imp = 0.0f;
        float hydrophobic = 0.0f;
        float hbond = 0.0f;

        void reset()
        {
            spring = 0.0;
            dihedral = 0.0;
            electrostatic = 0.0;
            steric = 0.0;
            kinetic = 0.0;
            imp = 0.0;
            hydrophobic = 0.0;
            hbond = 0.0;
        }
    };

    // Stores FreeSASA parameters.
    struct FreeSASAState
    {
        bool isDynamic = false;
        unsigned step = 1000; // for dynamic FreeSASA
        double sasaTotal = 0.0;
    };

    struct NeighborSearch
    {
        using Container = std::vector<Particle>;
        using Searcher = nsearch::NeighborSearch<Container>;
        using SearcherPtr = std::unique_ptr<Searcher>;

        // Three searchers, and NOT for the reason the device used to have three
        // grids. They differ by which particles they bin, not by how the space
        // is cut: steric holds every particle, electrostatic only the charged
        // ones and hydrophobic only the hydrophobic ones, so each walks a
        // shorter list than a merged grid would hand it.
        //
        // They also cut the space differently: each takes cells the size of
        // its own search radius, so a 5 A steric term and a 16 A Coulomb term
        // both walk 27 cells rather than one of them walking hundreds. Merging
        // them would trade a binning pass for a charge test on every candidate
        // AND force one cell size on both, which is the wrong way round twice.
        SearcherPtr steric;
        SearcherPtr electrostatic;
        SearcherPtr hydrophobic;
        // (not split in two): a donor queries it and filters the returned
        // candidates by isAcceptor() itself, mirroring how steric's single
        // "all particles" grid is filtered per-pair rather than pre-split.
        SearcherPtr hbond;
    };

    static NeighborSearch::SearcherPtr make_nsearch(const NeighborSearch::Container & particles, float cutoff,
                                                     float skin, float cellwidth)
    {
        return std::make_unique<NeighborSearch::Searcher>(particles, cutoff, skin, cellwidth);
    }

    static NeighborSearch::SearcherPtr make_nsearch(const NeighborSearch::Container & particles, float cutoff,
                                                     std::vector<size_t> included_indices, float skin,
                                                     float cellwidth)
    {
        return std::make_unique<NeighborSearch::Searcher>(particles, cutoff, std::move(included_indices), skin,
                                                          cellwidth);
    }

  public:
    SpringNetwork()
        : _interactors(), _initparticles(), _particles(), _staticparticules(), _dynamicparticules(),
          _chargedparticules(), _hydrophobicparticules(), _probeparticule(), _springs(), _staticsprings(),
          _dynamicsprings(),
          _springForceScratch(), _stericPairScratch(), _electrostaticPairScratch(),
          _hydrophobicPairScratch(), _hydrogenBondCoreRepulsionPairScratch(),
          _hbDonorSlot(), _hbDonorOffset(), _hbAcceptorSlot(), _hbAcceptorOffset(),
          _hydrogenBondForceScratch(), _energies(), _nsearch(),
          _neighborSearchesDirty(false),
          _nbiter(0), _end(false), _pause(false), _grids(), _constraintenabled(false), _framerate(0.0),
          _freesasaState(), _ff(nullptr), _trajectories(), _insertionVector(nullptr), _constraints(),
          _meanConstraintsDistances(0.0), _structid(_currentstructid++), _config(), _profiler()
    {
        _profiler.create_timer("main");
        _profiler.create_timer("samplerate");
    }

    virtual ~SpringNetwork();

    // ================================================================================

    const NeighborSearch & getNeighborSearch() { return _nsearch; }

    // ================================================================================

    // Gets/Sets interator.
    void addInteractor(Interactor* interactor) { _interactors.push_back(interactor);}
    Interactor* getInteractor(size_t index) {if (index < _interactors.size()) { return _interactors[index]; } return nullptr;}
    void removeInteractor(size_t index) { if (index < _interactors.size()) { _interactors.erase(_interactors.begin() + static_cast<std::ptrdiff_t>(index)); } }
    const std::vector<Interactor*>& getInteractors() const { return _interactors; }
    template <typename T>
    T* getInteractorInstance() const { return Interactor::getInteractorInstance<T>(_interactors); }

    // Returns current number of iterations so far (read-only).
    int getNbIterations() const { return _nbiter; }

    // Gets/Sets force field.
    // Not declared with const because need to modify the instance of forcefield
    // in InteractorMDDriver::processIMDInteractions to call
    // ForceField::setImpDoubleMembraneOffset 
    biospring::forcefield::ForceField * getForceField() const { return _ff.get(); };

    // Gets/Sets insertion vector.
    void setInsertionVector(unsigned aa1, unsigned aa2);
    const InsertionVector & getInsertionVector() const { return *_insertionVector; }
    InsertionVector & getInsertionVector() { return *_insertionVector; } // Non const usefull to modify their particles!

    // Gets/Sets total SASA value
    void setSASATotal(double sasa_total) {_freesasaState.sasaTotal = sasa_total;}
    double getSASATotal() const { return _freesasaState.sasaTotal; }
    void isFreeSASADynamic(bool isdyn) {_freesasaState.isDynamic = isdyn;}
    // True when FreeSASA recomputes the surface during the run rather than once
    // at setup. The OpenCL backend uploads the surface once, so it needs to know.
    bool isFreeSASADynamic() const { return _freesasaState.isDynamic; }

    // ================================================================================
    // Returns frame rate (read-only).
    float getFrameRate() const { return _framerate; }

    // ================================================================================
    // Returns energies (read-only).
    float getKineticEnergy() const { return _energies.kinetic; }
    // The untouched --rigidbody/ENM mesh only -- see Energies' own comment.
    float getSpringEnergy() const { return _energies.spring; }
    // The dihedral families, used as the index of _dihedralsprings and of
    // anything that has to walk them in a fixed order (NetCDF I/O, the
    // per-family runtime gates, Topology's own collections and
    // BondedForceFieldReader's DihedralFamily, which both alias this).
    // Keep DIHEDRAL_FAMILY_COUNT last.
    //
    // The first five name protein chemistry (phi/psi/omega, chi1-4, and the
    // improper that keeps aromatic rings planar); the nucleic ones are
    // separate families rather than reusing SIDECHAIN because a nucleotide's
    // axes do not map onto a residue's: alpha..zeta are six backbone
    // torsions where a protein has three, and NUCLEIC_SUGAR is split off
    // from the rest of the backbone because those four furanose ring bonds
    // are what governs the sugar pucker -- the single lever selecting the A
    // or B helical form -- so its energy has to be readable, and switchable,
    // on its own.
    struct Torsion
    {
        unsigned atoms[4];
        unsigned family;
        unsigned table;
    };

    struct TorsionTable
    {
        // BINS intervals over phi in [-pi, pi], so BINS + 1 samples.
        unsigned bins = 0;
        std::vector<float> energy; // kJ.mol-1
        std::vector<float> torque; // kJ.mol-1.rad-1, = -dV/dphi
    };

    enum DihedralFamilyIndex
    {
        DIHEDRAL_PHI = 0,
        DIHEDRAL_PSI,
        DIHEDRAL_OMEGA,
        DIHEDRAL_SIDECHAIN,
        DIHEDRAL_PLANARITY,
        DIHEDRAL_NUCLEIC_BACKBONE,
        DIHEDRAL_NUCLEIC_CHI,
        DIHEDRAL_NUCLEIC_SUGAR,
        DIHEDRAL_FAMILY_COUNT
    };

    float getDihedralEnergy() const { return _energies.dihedral; }
    float getStericEnergy() const { return _energies.steric; }
    float getElectrostaticEnergy() const { return _energies.electrostatic; }
    float getIMPEnergy() const { return _energies.imp; }
    float getHydrophobicEnergy() const { return _energies.hydrophobic; }
    float getHydrogenBondEnergy() const { return _energies.hbond; }

    // How many hydrogen bonds are held right now. Walks the donor slots, so
    // each bond counts once. Worth reporting alongside the energy: the total
    // alone cannot distinguish many weak bonds from few strong ones, and the
    // count is what shows a base pair holding its two or three.
    size_t getHydrogenBondCount() const;

    // How many RESIDUE PAIRS hold exactly 1, 2, 3, or 4-or-more bonds right
    // now, index 0 being the 1-bond bucket. This is what shows a base pair
    // holding its two or its three: the total energy cannot tell many weak
    // bonds from few strong ones, and the bond count cannot say how they are
    // distributed. Pairs of ADJACENT residues in one chain are excluded --
    // in a helix their bases are stacked within reach and would crowd the
    // census while carrying almost none of the energy.
    std::array<size_t, 4> getHydrogenBondPairCensus() const;

    // Writes every bond held right now, one per line, to `path`:
    //
    //   donor_chain donor_resid donor_resname donor_atom
    //   acceptor_...  distance_A  angular_weight  energy_kJmol
    //
    // Appended, with a "# step N" header per sample. Written only when
    // hbond.log names a file. This exists because a total and a count cannot
    // settle a disagreement about WHICH bonds are held, and nothing else in
    // the output can.
    void dumpHydrogenBonds(const std::string & path, int step) const;

    // ================================================================================
    // Used to define the minimum IMP energy of all possible conformations at a 
    // given insertion angle (rotation around the axis of the insertion vector).
    // Used in the specific case of automatic sampling in rigid body mode. 
    // This energy must be defined just before calling the write_step function
    //  of a trajectory writer like the CSV one
    void setIMPEnergy(float ener) { _energies.imp = ener; }

    void writeNextStepNow();

    // ================================================================================
    // Grid getters & setters.
    // ================================================================================

    // Gets/Sets potential grid.
    biospring::grid::PotentialGrid & getElectrostaticGrid() { return _grids.electrostatic; }
    const biospring::grid::PotentialGrid & getElectrostaticGrid() const { return _grids.electrostatic; }

    // Gets/Sets density grid.
    biospring::grid::PotentialGrid & getDensityGrid() { return _grids.density; }
    const biospring::grid::PotentialGrid & getDensityGrid() const { return _grids.density; }

    // ================================================================================
    // Modification Methods.
    // Should be used only to convert `Topology` to `SpringNetwork`.

    // Adds a spring to the network.
    void addSpring(unsigned id1, unsigned id2, float equilibrium, float stiffness);

    /// Breaks a spring: it stops pulling AND stops excluding its pair from the
    /// non-bonded terms, which is what makes a leaving group actually leave --
    /// released from the carbon it was bound to, it must then be pushed away by
    /// the same steric and Coulomb terms every other unbonded pair feels.
    ///
    /// The spring keeps its slot in _springs. Erasing it would renumber every
    /// later one, and spring indices are held in _dynamicsprings, in the
    /// per-particle neighbour pointers, in the device buffers and in
    /// PeptideBondFormation's own record; a zero-stiffness entry that nothing
    /// looks up costs one multiply-by-zero per step and no bookkeeping at all.
    void releaseSpring(unsigned id);
    bool isSpringReleased(unsigned id) const { return _releasedsprings.count(id) != 0; }

    void updateSpringState(unsigned id, bool isStatic);
    void addStaticSpring(unsigned id) { _staticsprings.push_back(id); }
    void addDynamicSpring(unsigned id) { _dynamicsprings.push_back(id); }
    void removeStaticSpring(unsigned id) { _staticsprings.erase(std::remove(_staticsprings.begin(), _staticsprings.end(), id), _staticsprings.end()); }
    void removeDynamicSpring(unsigned id) {_dynamicsprings.erase(std::remove(_dynamicsprings.begin(), _dynamicsprings.end(), id), _dynamicsprings.end()); }

    // Adds a particle to the network.
    void addParticle(const Particle & p);

    void updateParticleState(unsigned id, bool isStatic);
    void addStaticParticle(unsigned id) { _staticparticules.push_back(id); }
    void addDynamicParticle(unsigned id) { _dynamicparticules.push_back(id); }
    void removeStaticParticle(unsigned id) { _staticparticules.erase(std::remove(_staticparticules.begin(), _staticparticules.end(), id), _staticparticules.end()); }
    void removeDynamicParticle(unsigned id) {_dynamicparticules.erase(std::remove(_dynamicparticules.begin(), _dynamicparticules.end(), id), _dynamicparticules.end()); }

    // Removes all particles.
    void clearParticles(void);

    // Empties the network.
    void clear();

    // ================================================================================
    // Gets springs/particles.

    // Returns the list of springs.
    const std::vector<Spring> & getSprings() const { return _springs; }

    // Returns ith spring in spring list.
    std::vector<Spring>::const_reference getSpring(unsigned index) const { return _springs[index]; }
    std::vector<Spring>::reference getSpring(unsigned index) { return _springs[index]; }

    // Returns ith particle in particle list.
    std::vector<Particle>::const_reference getParticle(unsigned index) const { return _particles[index]; }
    std::vector<Particle>::reference getParticle(unsigned index) { return _particles[index]; }

    // Returns a particle using its id (see Particle::getId)
    std::vector<Particle>::const_reference getParticleFromId(unsigned extid) const;
    std::vector<Particle>::reference getParticleFromId(unsigned extid);

    // ================================================================================
    // Shortcuts to configuration values.

    int getMaxIteration() const { return _config.sim.nbsteps; }

    float getSampleRate() const { return _config.sim.samplerate; }

    float getTimeStep() const { return _config.sim.timestep; }

    // Steric force scale (also pushed into the ForceField via setStericScale,
    // see SpringNetwork::setup). Named getGridScale for historical reasons;
    // despite the name it has nothing to do with electrostaticgrid or
    // densitygrid, which have their own independent scale (see
    // ForceField::getForceFieldScale and getDensityGridScale below).
    float getGridScale() const { return _config.steric.gridscale; }

    float getDensityGridScale() const { return _config.densitygrid.scale; }

    float getViscosity() const { return _config.viscosity.value; }
    void setViscosity(float visc) { _config.viscosity.value = visc; } // Viscosity able to be updated during simulation

    float getStericCutoff() const { return _config.steric.cutoff; }
    float getHydrogenBondCutoff() const { return _config.hbond.cutoff; }

    /// The Morse parameters a PAIR uses: the force field's own, unless both
    /// ends name the SAME group, in which case that group's.
    ///
    /// Both ends, and that is the whole design. A peptide bond's well is two
    /// orders of magnitude deeper than a hydrogen bond's and sits at 1.33 A
    /// rather than 2.90; a carbonyl carbon carrying it alone would drag every
    /// amine and every hydroxyl in reach down to a covalent distance. It is the
    /// COUPLE that reacts, so it is the couple that has to opt in.
    struct HydrogenBondParameters
    {
        float welldepth;   // kJ.mol-1
        float equilibrium; // A
        float width;       // A-1
    };
    HydrogenBondParameters hydrogenBondParameters(size_t i, size_t j) const;
    /// Installs the groups a donor/acceptor table declared. 1-based: index 0 is
    /// "no group", which is what an untagged particle carries.
    void setHydrogenBondGroups(const std::vector<HydrogenBondParameters> & groups) { _hbgroups = groups; }
    const std::vector<HydrogenBondParameters> & getHydrogenBondGroups() const { return _hbgroups; }
    // -1 if particle `index` currently holds no hydrogen bond at all,
    // otherwise the index of one of its partners. Used by the core-repulsion
    // term, which only needs to know whether two particles are already bound
    // to each other -- see Particle::addHydrogenBondCoreRepulsion.
    int getHydrogenBondPartner(size_t index) const { return _anyHydrogenBondPartner(index); }

    // True when `a` and `b` currently hold a bond together, in either
    // direction.
    bool areHydrogenBonded(size_t a, size_t b) const;
    float getElectrostaticCutoff() const { return _config.electrostatic.cutoff; }
    float getHydrophobicCutoff() const { return _config.hydrophobicity.cutoff; }
    // The neighbour-list skin, in A. The list is built at cutoff + skin and
    // reused until a particle has moved half the skin, so the skin is what
    // decides whether the list can be reused at all rather than rebuilt --
    // and a list rebuilt every step is two walks where the plain cell search
    // does one.
    //
    // A NEGATIVE value in the .msp -- the default -- means "let the backend
    // choose", because the right answer differs between them. Zero is a real
    // choice and is honoured: on the CPU it means no list at all.
    // A fixed seed: two runs of the same input draw the same noise, which is
    // what makes a thermostatted run reproducible and keeps the CPU and the
    // device comparable to the digit. A per-run seed belongs in the .msp, not
    // in a silent call to the clock.
    static constexpr unsigned THERMOSTAT_SEED = 0x5eed1234U;

    // Which step's noise to draw. Deliberately NOT _nbiter: the two backends
    // increment that at opposite ends of their step -- the CPU before
    // integrating, this backend after -- so keying the generator on it made
    // them draw from two different places and their trajectories parted
    // immediately. This one is incremented once per integration, by whoever
    // integrates, so both sides agree on what step they are on.
    unsigned _thermostatstep = 0;

    // BAOAB, used only when the thermostat is on. It has to re-evaluate the
    // force in the MIDDLE of the step, so it cannot reuse computeStep()'s
    // "forces then integrate" shape and gets its own; every .msp that does not
    // ask for a thermostat keeps the old path untouched.
    void computeStepBAOAB();
    void _baoabKickDriftBathDrift();
    void _baoabFinalKick();

    bool isThermostatEnabled() const { return _config.thermostat.enable; }

    // The temperature the run is ACTUALLY at, from equipartition over the
    // integrated degrees of freedom: E_kin = (3/2) N kB T. Reported rather
    // than assumed -- a thermostat that is asked for 300 K and delivers 260 is
    // a thing you want to see, and before this there was no number at all to
    // look at. Static particles are not integrated and do not count.
    float getInstantaneousTemperature() const
    {
        const size_t n = _dynamicparticules.size();
        if (n == 0)
            return 0.0f;
        return _energies.kinetic /
               (1.5f * static_cast<float>(n) *
                static_cast<float>(biospring::forcefield::BOLTZMANJPERK * biospring::forcefield::AVOGADRO_NUMBER *
                                   biospring::forcefield::JOULE_TO_KJOULE));
    }
    float getTemperature() const { return static_cast<float>(_config.thermostat.temperature); }
    // kB*T in the integrator's own units, which is what the thermostat wants.
    // Zero when the thermostat is off, and that is what turns the velocity
    // update back into the pure brake this code had before.
    float getBoltzmannTemperature() const
    {
        return isThermostatEnabled()
                   ? static_cast<float>(biospring::forcefield::BOLTZMANN_INTEGRATOR_UNITS * _config.thermostat.temperature)
                   : 0.0f;
    }

    float getNeighborSkin() const
    {
        const double asked = _config.sim.neighborskin;
        return asked >= 0.0 ? static_cast<float>(asked) : defaultNeighborSkin();
    }

    // 0.5 A on the CPU. Measured on 034.VirusCA with simulation.cellsize
    // pinned, so the list is the only thing that changes:
    //
    //   skin 0 A (no list)  202 pas/s      skin 1 A  323 pas/s
    //   skin 0.5 A          315 pas/s      skin 2 A  332 pas/s
    //
    // The curve is flat from 0.5 to 4 A, so having a skin matters and its
    // exact value does not. The default sits at the low end because a large
    // skin does start to cost where the structure moves fast: 023.Nucleosome
    // gives 43.4 pas/s at 0, 43.5 at 0.5 and 41.5 at 2 A.
    virtual float defaultNeighborSkin() const { return 0.5f; }

    // The width of a neighbour-search cell, in A: what the .msp asked for, or
    // the automatic choice when it asked for nothing.
    // The cell width for ONE term's grid: one cell per search radius, so the
    // term walks the 27 cells around its own. A term looking 5 A gets 5 A
    // cells, a term looking 16 A gets 16 A cells, and neither pays for the
    // other's reach.
    //
    // This replaced a single width shared by every term, chosen so the longest
    // cutoff walked a fixed number of cells while the short ones walked fewer,
    // coarser ones. Measured over 16 examples on both backends, per-term is
    // faster on 12 of them and never slower on the CPU, but it DOES lose 7 to
    // 9 % on the GPU for the two densest -- 041.Alphagalactosidase and
    // 072.GK_RigidBodyDihedralHydrogenBond -- where cells the size of the
    // cutoff hold so many particles that testing them costs more than the
    // cells a finer grid would visit. simulation.cellsize is how such a
    // structure gets its narrower cells; there is no width that suits both
    // regimes, which is why this is not a heuristic.
    //
    // simulation.cellsize overrides it, for every term at once.
    float getCellWidthFor(float cutoff) const
    {
        if (_config.sim.cellsize > 0.0)
            return static_cast<float>(_config.sim.cellsize);
        if (cutoff <= 0.0f)
            return 0.0f;
        return cutoff + getNeighborSkin();
    }

    bool isSpringEnabled() const { return _config.spring.enable; }

    // AMBER's 1-4 scale factors (see configuration::Scale14Setting). Off by
    // default: enabling it changes the energy of every network already built.
    bool isScale14Enabled() const { return _config.scale14.enable; }
    float getScale14Steric() const { return static_cast<float>(_config.scale14.steric); }
    float getScale14Coulomb() const { return static_cast<float>(_config.scale14.coulomb); }

    /// Derives the pairs three covalent bonds apart from the spring mesh and
    /// records them on their two particles. Idempotent, and a no-op when
    /// scale14.enable is unset. Called from setup(), and again whenever the
    /// bonded topology is rewritten (PeptideBond).
    void rebuildOneFourPairs();
    /// How many of the perceived 1-4 pairs carry a spring, as of the last
    /// rebuildOneFourPairs(). Zero is what a bond-and-angle mesh gives; any
    /// other number means the mesh is welding pairs AMBER leaves free, which
    /// deletes them from the non-bonded terms instead of halving them.
    size_t getNumberOfSprungOneFourPairs() const { return _nsprungonefour; }
    // Per-family runtime toggles for the torsions that -dihedral* already
    // decided, at build time, to apply. All eight default to enabled (see
    // defaultConfiguration()): an opt-OUT knob for isolating one family's
    // contribution, not an opt-in feature switch.
    /// The per-family torsion weights, in family order. One number per family
    /// rather than one for all of them, because the families are not the same
    /// question: phi/psi decide a backbone's secondary structure, chi a side
    /// chain's rotamer, and the planarity impropers hold a ring flat.
    ///
    /// This exists because `spring.scale` cannot weigh the torsion term: the
    /// rigid-body mesh that holds every bond and angle reads the same number,
    /// so turning the torsions down turns the bonds down with them.
    void getDihedralFamilyScales(float out[8]) const
    {
        out[0] = static_cast<float>(_config.dihedralphi.scale);
        out[1] = static_cast<float>(_config.dihedralpsi.scale);
        out[2] = static_cast<float>(_config.dihedralomega.scale);
        out[3] = static_cast<float>(_config.dihedralchi.scale);
        out[4] = static_cast<float>(_config.dihedralplanarity.scale);
        out[5] = static_cast<float>(_config.dihedralnucleicbackbone.scale);
        out[6] = static_cast<float>(_config.dihedralnucleicchi.scale);
        out[7] = static_cast<float>(_config.dihedralnucleicsugar.scale);
    }

    bool isDihedralPhiEnabled() const { return _config.dihedralphi.enable; }
    bool isDihedralPsiEnabled() const { return _config.dihedralpsi.enable; }
    bool isDihedralOmegaEnabled() const { return _config.dihedralomega.enable; }
    bool isDihedralChiEnabled() const { return _config.dihedralchi.enable; }
    bool isDihedralPlanarityEnabled() const { return _config.dihedralplanarity.enable; }
    bool isDihedralNucleicBackboneEnabled() const { return _config.dihedralnucleicbackbone.enable; }
    bool isDihedralNucleicChiEnabled() const { return _config.dihedralnucleicchi.enable; }
    bool isDihedralNucleicSugarEnabled() const { return _config.dihedralnucleicsugar.enable; }
    bool isViscosityEnabled() const { return _config.viscosity.enable; }
    bool isStericEnabled() const { return _config.steric.enable; }
    // True when ANY electrostatic term is on, which is not the same thing as
    // the pairwise-Coulomb flag. This used to return _config.electrostatic.enable
    // -- Coulomb's own flag -- and it gates both the setup and the force
    // application, so a configuration asking for the potential grid alone got
    // no electrostatics at all: _setupElectrostatic returned before reading the
    // DX file, and computeParticleForces never reached
    // addElectrostaticFieldForce.
    //
    // Example 011.DNAseI ships exactly that combination (coulomb.enable = 0,
    // electrostaticgrid.enable = 1) and is built around steering an ion through the
    // map. Measured before this fix: turning the map off changed the ion's
    // displacement by nothing at all, 0.3419 A either way, because it was never
    // loaded. The demo steered nothing.
    bool isAnyElectrostaticEnabled() const
    {
        return _config.electrostatic.enable || _config.electrostaticgrid.enable;
    }
    bool isElectrostaticCoulombEnabled() const { return _config.electrostatic.enable; }
    bool isElectrostaticFieldEnabled() const { return _config.electrostaticgrid.enable; }
    bool isIMPEnabled() const { return _config.imp.enable; }
    bool isDensityGridEnabled() const { return _config.densitygrid.enable; }
    bool isConstraintEnabled() const { return _constraintenabled; }
    bool isHydrophobicityEnabled() const { return _config.hydrophobicity.enable; }
    bool isHydrogenBondEnabled() const { return _config.hbond.enable; }
    bool isProbeEnabled() const { return _config.probe.enable; }
    bool isProbeElectrostaticEnabled() const { return _config.probe.enableelectrostatic; }
    bool isProbeStericEnabled() const { return _config.probe.enablesteric; }
    bool isProbeElectrostaticFieldEnabled() const { return false; }
    bool isProbeParticle(size_t index) const
    {
        return isProbeEnabled() && _probeparticule.getId() >= 0 &&
               index == static_cast<size_t>(_probeparticule.getId());
    }
    const Particle & getProbeParticle() const { return _probeparticule; }

    bool isPDBTrajectoryWriterEnabled() const { return _config.pdbtraj.enable; }
    int getPDBTrajectoryWriterFreq() const { return _config.pdbtraj.frequency; }
    bool isXTCTrajectoryWriterEnabled() const { return _config.xtctraj.enable; }
    int getXTCTrajectoryWriterFreq() const { return _config.xtctraj.frequency; }
    bool isCSVTrajectoryWriterEnabled() const { return _config.csvsample.enable; }
    int getCSVTrajectoryWriterFreq() const { return _config.csvsample.frequency; }

    // ================================================================================
    bool isInsertionVectorEnabled() const { return _insertionVector != nullptr; }

    bool isRigidBodyEnabled() const { return _config.rigidbody.enable; }
    bool isImpalaSamplingEnabled() const { return _config.rigidbody.enablesampling; }
    bool isMonteCarloEnabled() const { return _config.rigidbody.enablemontecarlo; }
    double getMonteCarloTemperature() const { return _config.rigidbody.montecarlo_temperature; }
    void setMonteCarloTemperature(float temp) { _config.rigidbody.montecarlo_temperature = temp; }
    double getMonteCarloTranslationNorm() const { return _config.rigidbody.montecarlo_translation_norm; }
    void setMonteCarloTranslationNorm(float norm) { _config.rigidbody.montecarlo_translation_norm = norm; }
    double getMonteCarloRotationNorm() const { return _config.rigidbody.montecarlo_rotation_norm; }
    void setMonteCarloRotationNorm(float norm) { _config.rigidbody.montecarlo_rotation_norm = norm; }

    // ================================================================================

    bool writePDB(const char * pdbin, const char * pdbout);

    virtual void run();
    virtual void computeStep();
    virtual void computeForces();
    virtual void computeSpringForces();
    virtual void computeDihedralForces();
    virtual void computeHydrogenBondForces();

    // The geometry of ONE END of a hydrogen bond: the direction its hydrogen or
    // its lone pair points, and everything the angular gradient needs to reach
    // the atoms that direction is built from. Two forms, chosen by the .hbond
    // table (see ParticleProperties::hasLobes):
    //
    //   BISECTOR  two heavy neighbours, one hydrogen or lone pair. The direction
    //             is -(u1 + u2) normalised, exact for a planar sp2 centre. The
    //             protein backbone amide, guanine N1, thymine N3.
    //   LOBES     one heavy neighbour, TWO hydrogens or lone pairs, so TWO
    //             directions and the bond takes whichever fits it. Two flavours:
    //             IN PLANE at 62 degrees is where an sp2 centre's pair sits -- an
    //             exocyclic amine (guanine N2, adenine N6, cytosine N4) or a
    //             carbonyl oxygen (guanine O6, cytosine O2, thymine O4); OUT OF
    //             PLANE is the Burgi-Dunitz approach to a carbonyl CARBON, at 105
    //             degrees of the C=O axis and perpendicular to the sp2 plane,
    //             because a nucleophile attacks one of the carbon's two FACES.
    //
    // In either lobe form the plane is fixed by a THIRD atom of the same group,
    // which is what antecedentIndex2 holds there -- not a bonded neighbour. The
    // in-plane perpendicular comes from it by Gram-Schmidt against the axis and the
    // out-of-plane one by a cross product; both are unit and orthogonal to the axis,
    // so h = cos a * e1 +/- sin a * shat is unit in both.
    struct HydrogenBondSite
    {
        bool valid = false;
        Vector3f hhat;     // the direction chosen, unit
        Vector3f e1, e2;   // the away-directions from antecedent 1 and 2, unit
        float l1 = 0.0f;   // |self - antecedent1|
        float l2 = 0.0f;   // |self - antecedent2|, bisector form only
        float hlen = 0.0f; // |e1 + e2|, bisector form only
        int lobes = 0;     // ParticleProperties::HBOND_LOBES_*
        float lcos = 1.0f; // cos and sin of the lobe angle
        float lsin = 0.0f;
        Vector3f shat;     // unit, orthogonal to e1: in the plane or its normal
        Vector3f r;        // antecedent2 - antecedent1, lobe form only
        float m = 0.0f;    // the length shat was normalised by
        float sigma = 0.0f;// +1 or -1: which lobe won
        float conek = 0.0f;// d(cos t)/d(cos theta), CONE form only -- see below
    };

    // THE CONE FORM's one extra scalar. A rotating group's direction is the point
    // of its cone nearest the partner, so with s the cosine of the angle to the
    // bond axis and m = sqrt(1 - s^2) its sine,
    //
    //     cos t = lcos * s + lsin * m        (the angle to the partner)
    //     conek = d(cos t)/ds = lcos - lsin * s / m
    //
    // and the chain rule the force already carries for a single antecedent needs
    // only to be multiplied by it. It is 0 at perfect aim (s = cos ANGLE, where
    // the weight is at its maximum) and it DIVERGES as m -> 0, which is the
    // partner sitting on the axis and every azimuth being equivalent: the energy
    // is exactly cos^2(ANGLE) there, the force's azimuth is not defined at all.
    //
    // BOUNDED BY AN ANGLE, and not by an epsilon, because what bounds it is a
    // measurement and not a numerical scale: reconstructing a donor's direction
    // from its antecedent is accurate to 8 to 15 degrees (see
    // ParticleProperty.h). A force whose magnitude goes as 1/sin(theta) claims to
    // resolve theta far below that, so m is floored at sin(1 deg) -- eight times
    // finer than the direction is known -- and the bound is a refusal to compute
    // a force more precisely than the geometry supports. It caps |conek| at
    // lsin/sin(1 deg) = 54.4 for a hydroxyl, hence the angular force at about
    // 300 kJ.mol-1.A-1, where the unbounded form reaches 3000 at a tenth of a
    // degree. It touches no energy, ever: only this derivative.
    //
    // THIS IS NOT THE LEVER-ARM FLOOR THAT WAS REFUSED on the torsion, and the
    // difference is the reason. There, a small lever arm was the SYMPTOM of a
    // mesh that had frozen a valence angle at 178 degrees, so flooring it would
    // have hidden a broken network; the guard stayed a bare NaN test on purpose.
    // Here nothing is broken: a partner on the axis is a legitimate geometry
    // whose AZIMUTH is undefined by rotational symmetry, the energy there is
    // exactly cos^2(ANGLE), and what diverges is the magnitude of a force whose
    // direction does not exist. A bare NaN test is also the WORSE option for a
    // 1/m term -- it lets the force grow to 1e6 and then snap to zero.
    //
    // MEASURED, and it never binds where the term has any energy. 160 frames of
    // 072 over 48 ps, 67 076 (cone site x partner under 7 A) evaluations, and 250
    // frames of 075 over 50 ps:
    //
    //   distance         072: theta min   |conek|      075: theta min   |conek|
    //   < 3.2 A (the well)     37.2 deg       0.9           12.8 deg       3.9
    //   3.2 - 3.5 A             5.7 deg       9.2           20.8 deg       2.2
    //   3.5 - 4.0 A             2.3 deg      23.0           14.6 deg       3.3
    //   5.0 - 7.0 A             0.3 deg     175.3           13.2 deg       3.7
    //
    // theta and distance ANTI-CORRELATE, and not by luck: a partner on the axis
    // sits in the line of the site's own bond extended, against the group's own
    // atoms, which the core repulsion and the steric term forbid. So the 175.3 is
    // reached only at 5.68 A, where the well is 0.6 kJ.mol-1 deep and the pair is
    // never the engaged one. The largest angular force any pair could actually
    // apply is 129.1 kJ.mol-1.A-1 (072, Lys15 NZ to Glu100 O, 3.90 A, 2.33 deg),
    // below this bound's 300. Replacing the floor with a bare 1e-12 NaN test
    // leaves both trajectories IDENTICAL TO THE BIT over those runs, so the bound
    // costs nothing and buys a force that cannot run away.
    //
    // Nor does the cone form itself cost anything measurable. 072, 16 000 steps at
    // 3 fs, CPU, three runs per arm: without the cone 242.42, 229.72 and
    // 242.79 steps/s; with it 236.16, 240.78 and 240.24; with it and the floor
    // replaced by 1e-12, 236.34. The arms overlap, so the difference is under this
    // machine's run-to-run spread of about 6 % and no figure smaller than that can
    // be quoted from it.
    static constexpr float HBOND_CONE_SIN_FLOOR = 0.017452406f; // sin(1 degree)

    // Builds one end's geometry. `towards` is the unit vector from this site to
    // its partner, and it only matters for a lobe site, where it decides which
    // of the two lobes the bond uses. Shared by the candidate ranking, the log
    // and the force, because a direction computed in three places got fixed in
    // one and kept reporting the old answer in the other two.
    HydrogenBondSite hydrogenBondSite(const Particle & self, int a1, int a2, int lobes, float lcos,
                                      float lsin, const Vector3f & towards) const;

    // THE ISOSTERICITY REDUCTION on one candidate or one held bond, with
    // everything its gradient needs. See forcefield/shared/hbond_shared.h for
    // what it measures, why, and the parameter scan behind the centres and
    // widths; this is only the geometry.
    //
    // `applies` is false whenever the factor is not DEFINED -- the term is off,
    // either end names no glycosidic frame (every protein bond, every coarse
    // bead), the two ends belong to the same nucleotide, or the geometry is
    // degenerate. A caller that sees it false must leave the bond exactly as it
    // found it: `value` is then 1.0f and the gradients zero, so multiplying
    // through is also correct, but the test exists so the untouched path can be
    // asserted to the BIT and not merely to a tolerance.
    //
    // The four atoms are the two C1' and the two glycosidic nitrogens, in that
    // order, and NONE of them is the donor or the acceptor: the factor is a
    // function of four third-party positions. Its force therefore lands
    // entirely on atoms that are not in the bond, which is the same shape as
    // the angular factors' antecedent forces -- and the same shape that a
    // stride mismatch silently broke once before, on the GPU, while leaving
    // every energy correct.
    struct IsostericityFactor
    {
        bool applies = false;
        float value = 1.0f;
        int atom[4] = {-1, -1, -1, -1};
        Vector3f grad[4]; // d(value)/d(position of atom[k])
    };

    // `wantGradient` false skips the gradient entirely, for the candidate
    // ranking, which needs the value and nothing else.
    IsostericityFactor isostericityFactor(const Particle & pi, const Particle & pj, bool wantGradient) const;

    // Below this the factor is clipped to EXACTLY zero, so a candidate the term
    // has annihilated cannot win a donor slot: the ranking tests strength < 0
    // against a nearest-so-far of 0, and a Gaussian is never exactly zero.
    static constexpr float ISOSTERICITY_FLOOR = 1.0e-3f;

    // Whether a particle is an atom of a nucleotide BASE, as opposed to its
    // sugar or its phosphate. Told from the name the topology carries: a base
    // atom's name holds neither a prime -- which is what separates the base's
    // C5 and C6 from the sugar's C5' and C4' -- nor a P, which every phosphate
    // atom's name holds and no base atom's does.
    bool _isBaseAtom(const Particle & p) const;

    // The run-time bond formation, for a caller that wants to know what it did.
    // Empty and disabled unless peptidebond.enable is on.
    const PeptideBondFormation & getPeptideBonds() const { return _peptidebond; }
    bool isPeptideBondEnabled() const { return _peptidebond.isEnabled(); }

    // Where a donor's hydrogen or an acceptor's lone pair points, as a unit
    // vector, or zero when it names no antecedent. `towards` selects the lobe.
    /// @param donating true for the end that DONATES this bond, which then takes
    ///     its own explicit hydrogen when it names one (see
    ///     ParticleProperties::HBOND_LOBES_HYDROGEN); false for the accepting
    ///     end, whose lone pairs are in no file and stay reconstructed.
    Vector3f donorDirection(const Particle & p, const Vector3f & towards, bool donating) const;

    // Which atom the DONATING side's direction is built from, and in which form.
    bool _namesItsHydrogen(const Particle & p) const;
    int _donorSideAntecedent(size_t i) const;
    int _donorSideAntecedent2(size_t i) const;
    int _donorSideLobes(size_t i) const;
    virtual void computeParticleForces();
    virtual void updateParticlePositions();

  private:
    // Shared parallel-compute/serial-accumulate loop behind
    // computeDihedralForces -- see its definition for the
    // pattern and why the accumulation stays serial. Returns the summed
    // energy of the collection.
    float _computeSpringCollectionForces(std::vector<Spring> & springs, bool ignoreDynamicState,
                                         bool subtractDcOffset, const std::vector<unsigned> * axes = nullptr);


    // One AMBER torsion, applied as a couple about its own axis. atoms are
    // (substituent, axis B, axis C, substituent); amplitude is V_n in kJ/mol
    // for n = 1, 2, 3 and phase the matching gamma in radians, zero amplitude
    // meaning the harmonic is absent.
    std::vector<Torsion> _torsions;

    // Energy and axial torque of one parameter set, tabulated so the force
    // path carries no trigonometry at all.
    //
    // Indexed by the ANGLE, uniformly over [-pi, pi], so the resolution is even
    // everywhere -- indexing by cos(phi) would save the atan2 but crowd the
    // bins near 0 and 180 degrees, exactly where several torsions put their
    // wells. One atan2 per torsion replaces three cosines and three sines.
    //
    // Torsions sharing a parameter set share a table: 160 torsion types in the
    // protein force field collapse to a handful.
    std::vector<TorsionTable> _torsiontables;


    float computeTorsionForces();

  public:
    // Filled from the topology at build time (see Topology::to_spn). The
    // tables come first: a torsion is useless without the curve it indexes.
    void setTorsionTables(const std::vector<std::array<std::vector<float>, 2>> & tables)
    {
        _torsiontables.clear();
        _torsiontables.reserve(tables.size());
        for (const auto & t : tables)
        {
            TorsionTable tab;
            tab.energy = t[0];
            tab.torque = t[1];
            tab.bins = tab.energy.empty() ? 0u : static_cast<unsigned>(tab.energy.size() - 1);
            _torsiontables.push_back(std::move(tab));
        }
    }
    void addTorsion(unsigned family, unsigned a1, unsigned a2, unsigned a3, unsigned a4, unsigned table)
    {
        if (table >= _torsiontables.size() || _torsiontables[table].bins == 0)
            throw std::out_of_range("SpringNetwork::addTorsion: torsion refers to a table that was never given");
        _torsions.push_back(Torsion{{a1, a2, a3, a4}, family, table});
    }
    const std::vector<Torsion> & getTorsions() const { return _torsions; }
    const std::vector<TorsionTable> & getTorsionTables() const { return _torsiontables; }

  private:

    bool _dihedralAxesBound = false;
    /// Perceived 1-4 pairs that carry a spring; see
    /// getNumberOfSprungOneFourPairs().
    size_t _nsprungonefour = 0;

  public:

    unsigned getNumberOfSprings() const { return _springs.size(); }
    unsigned getNumberOfParticles() const { return _particles.size(); }

    // ================================================================================
    // Returns subsets of particles.

    const std::vector<Particle> & getParticles() const { return _particles; }
    const std::vector<Particle> & getInitParticles() const { return _initparticles; }

    // Returns subsets of particle ids.
    std::vector<unsigned> getDynamicParticles() const { return _dynamicparticules; }
    std::vector<unsigned> getChargedParticles() const { return _chargedparticules; }
    std::vector<unsigned> getStaticParticles() const { return _staticparticules; }
    std::vector<unsigned> getHydrophobicParticles() const { return _hydrophobicparticules; }

    // Returns the particle's centroid.
    auto getCentroid() const { return biospring::measure::centroid(_particles); }

    // ================================================================================
    // Run-related methods.
    virtual void initRun();
    virtual void endRun();
    virtual void idleRun();

    void setPause(bool pause) { _pause = pause; }
    bool getPause() const { return _pause; }

    bool isEnd() const { return _end; }
    void setEnd(bool end) { _end = end; }

    // ================================================================================

    // ================================================================================
    //
    // Setup methods.
    //
    // ================================================================================

    // Sets up the spring network.
    // Copies the configuration so it has ownership of it.
    void setup(const configuration::Configuration & conf);

  protected:
    void _setupSteric();
    void _setupHydrophobic();
    void _setupHydrogenBond();
    void _setupForceField();
    void _setupElectrostatic();
    void _setupDensityGrid();
    void _setupProbe();
    void _setupTrajectories();
    void _setupInsertionVector();
    void _setupSelections();
    void _setupConstraints();
    // Returns a reference into a cache built on first use; see
    // _donorAcceptorIndexCache. The members it fills are mutable because the
    // method is const and its callers hold a const network.
    const std::vector<size_t> & _donorAcceptorParticleIndexes() const;

    // Updates _hydrogenBondPartner: breaks any active pair that has drifted
    // beyond the hbond cutoff, then matches newly-free donors and acceptors
    // by mutual nearest neighbor (a pair forms only if each is the other's
    // closest still-free candidate within cutoff -- the same reciprocal-best-
    // hit criterion used to detect orthologs between two gene sets). Already-
    // engaged particles are excluded from this matching entirely.
    void _assignHydrogenBondPairs();

    // Any partner of `index`, in either role, or -1. Cheap: capacities are
    // 1 or 2 in practice.
    int _anyHydrogenBondPartner(size_t index) const;
    std::vector<size_t> _chargedParticleIndexes() const;
    std::vector<size_t> _hydrophobicParticleIndexes() const;

    void _excludeProbeFromNeighborSearch(NeighborSearch::Searcher & searcher);
    void _updateNeighborSearches();
    void _markNeighborSearchesDirty();
    void _syncProbeParticle();
    void _rebuildSpringNeighbors();
    void _setupScale14();
    /// Springs that releaseSpring has broken. Kept because
    /// _rebuildSpringNeighbors runs whenever the spring vector reallocates and
    /// would otherwise restore, from _springs, exactly the neighbour entries a
    /// release had removed -- so a bond broken before another one formed came
    /// silently back.
    std::set<unsigned> _releasedsprings;

    // Resizes the nonbonded pair scratch buffers to the current number of
    // dynamic particles and clears their contents, reusing prior capacity.
    void _resizeNonbondedPairScratch();

    // Applies deferred nonbonded pair contributions to their target
    // particles and adds their energy to `energy`. Must run serially, after
    // the parallel region that filled `scratch`, since two buckets may defer
    // a contribution to the same target particle.
    void _applyNonbondedPairScratch(const std::vector<std::vector<spn::DeferredNonbondedContribution>> & scratch,
                                     float & energy);

    // ================================================================================
    //
    // Constraint methods.
    //
    // ================================================================================

  public:
    std::vector<Constraint *> getConstraints(void) { return _constraints; }
    void addConstraint(Constraint * constraint) { _constraints.push_back(constraint); }
    void applyConstraints();

    // ================================================================================

    virtual void getParticlePosition(unsigned i, float position[3]) const;

    virtual void setForce(unsigned i, float force[3]);


  protected:
    std::vector<Interactor*> _interactors;
    std::vector<Particle> _initparticles;
    std::vector<Particle> _particles;

    std::vector<unsigned> _staticparticules;
    std::vector<unsigned> _dynamicparticules;
    std::vector<unsigned> _chargedparticules;
    std::vector<unsigned> _hydrophobicparticules;

    Particle _probeparticule;

    std::vector<HydrogenBondParameters> _hbgroups;
    std::vector<Spring> _springs;
    // Stage two of making a covalent bond: see spn/PeptideBond.h.
    PeptideBondFormation _peptidebond;
    std::vector<unsigned> _staticsprings;
    std::vector<unsigned> _dynamicsprings;

    // One force contribution per dynamic spring. Reused between steps to avoid
    // allocations in the simulation loop and to keep OpenMP writes disjoint.
    std::vector<Vector3f> _springForceScratch;

    // One bucket per dynamic-particle-loop index, filled while computing
    // nonbonded pair interactions in parallel: each pair is evaluated once,
    // and the contribution owed to the *other* particle of the pair is
    // recorded here rather than written directly (that particle may be
    // processed concurrently by another thread). Reused between steps to
    // avoid allocations. See computeParticleForces / _applyNonbondedPairScratch.
    std::vector<std::vector<spn::DeferredNonbondedContribution>> _stericPairScratch;
    std::vector<std::vector<spn::DeferredNonbondedContribution>> _electrostaticPairScratch;
    std::vector<std::vector<spn::DeferredNonbondedContribution>> _hydrophobicPairScratch;
    // For Particle::addHydrogenBondCoreRepulsion's always-on, short-range-
    // only repulsive floor -- a neighbor-summed interaction like the
    // buffers above (unlike the exclusive attractive mechanism below),
    // since a particle can be pushed on by several nearby donors/acceptors
    // at once regardless of its own engagement status.
    std::vector<std::vector<spn::DeferredNonbondedContribution>> _hydrogenBondCoreRepulsionPairScratch;

    // Hydrogen bonds are counted pairs, not a neighbor-summed interaction.
    // Each particle has as many donor slots as it has donatable hydrogens
    // and as many acceptor slots as it has lone pairs (see
    // ParticleProperties::donorCapacity) -- an amino nitrogen donates twice,
    // a carbonyl oxygen accepts twice, a hydroxyl does one of each. A bond
    // consumes one DONOR slot on one side and one ACCEPTOR slot on the
    // other, so iterating the donor slots walks every bond exactly once and
    // knows which side donated, which is what the angular weight needs.
    //
    // Both are CSR: slots for particle i live in
    // [offset[i], offset[i+1]), -1 meaning free. They persist across steps
    // -- an engaged slot is not offered again until its own bond breaks
    // (distance beyond the hbond cutoff), so bonds do not flicker toward a
    // momentarily closer alternative -- and a particle with one slot behaves
    // exactly as the old single-partner array did.
    // SCRATCH THAT OUTLIVES THE STEP, like _hydrogenBondForceScratch beside it.
    // These six vectors used to be built fresh inside computeHydrogenBondForces
    // and _assignHydrogenBondPairs, so every step allocated and freed six
    // buffers of a size that never changes. A sampling profile of a 389-particle
    // run put malloc, free and _platform_memmove together at about the same
    // weight as powf. Resizing a member keeps the capacity and does no work
    // after the first step -- the pattern the file already used one line away,
    // which is what makes six allocations next to it an oversight rather than a
    // choice.
    std::vector<float> _hbPairEnergyScratch;
    std::vector<std::array<int, 4>> _hbIsoAtomScratch;
    std::vector<int> _hbNearestScratch;
    struct Bond
    {
        size_t donor, acceptor;
        int antecedent, antecedent2;
        // The acceptor's own antecedents. A carbonyl oxygen's lone pairs are
        // no less directional than the donor's hydrogen: measured on
        // ubiquitin's native helix bonds, the angle between C->O and
        // O->N(donor) is 25 degrees median, never past 30, so cos^2 about
        // the C=O direction describes it as well as it describes the donor.
        int acceptorAntecedent, acceptorAntecedent2;
        // Whether each side's second antecedent is a plane reference rather
        // than a second bond: see ParticleProperties::hasLobes.
        int donorLobes, acceptorLobes;
    };
    // Cleared and refilled each step rather than reconstructed: clear() keeps
    // the capacity, so after the first step it costs nothing where a fresh
    // vector allocated and freed once per step.
    //
    // A MEMBER, and that word is the whole lesson. The first attempt made it
    // `static thread_local`, reasoning that the function is only ever called
    // from the simulation thread. It is -- but the loop that READS it is an
    // OpenMP parallel for, so every worker thread got its own EMPTY copy. The
    // OpenCL comparison test caught it immediately: CPU and GPU 0.51 A apart
    // after 200 steps where the tolerance is 1e-3. Nothing else in the suite
    // noticed, because a single-threaded run is correct either way.
    std::vector<Bond> _hbBondScratch;

    std::vector<float> _hbNearestDistanceScratch;

    // The donor/acceptor index list, built ONCE. Only DonorAcceptorRuleReader
    // sets a particle's donor or acceptor capacity, and it runs before the
    // simulation starts, so this set cannot change while the run is going --
    // yet _donorAcceptorParticleIndexes() rescanned every particle and returned
    // a FRESH vector on each of its two calls per step. That is an O(N) scan
    // and an allocation half a million times over for an answer that was
    // settled before the first step.
    mutable std::vector<size_t> _donorAcceptorIndexCache;
    mutable bool _donorAcceptorIndexCacheValid = false;

    std::vector<int> _hbDonorSlot;
    std::vector<size_t> _hbDonorOffset;
    std::vector<int> _hbAcceptorSlot;
    std::vector<size_t> _hbAcceptorOffset;
    // One force contribution per active bond, reused between steps like
    // _springForceScratch. Three entries per bond: antecedent, donor,
    // acceptor -- the angular weight makes the antecedent a third body.
    std::vector<Vector3f> _hydrogenBondForceScratch;


    Energies _energies;
    NeighborSearch _nsearch;
    bool _neighborSearchesDirty;



    int _nbiter;
    bool _end;
    bool _pause;

    Grids _grids;

    bool _constraintenabled;

    double _framerate;

    FreeSASAState _freesasaState;

    std::unique_ptr<forcefield::ForceField> _ff;

    io::modern::TrajectoryManager _trajectories;

    std::unique_ptr<InsertionVector> _insertionVector;

    std::vector<Constraint *> _constraints;
    float _meanConstraintsDistances;

    static unsigned _currentstructid;
    unsigned _structid;

    configuration::Configuration _config;

    timeit::Profiler _profiler;

    // ================================================================================

    // Computes insertion vector's angle and updates barycentre.
    void _updateInsertionVector();

    // Resets energy values to 0.
    void _resetEnergies();

    // Writes current positions using trajectory writers.
    void _writeNextStep();

    // Returns true if it's time to display current frame data.
    bool _isTimeToLogData() const { return static_cast<unsigned>(_nbiter) % (static_cast<unsigned>(getSampleRate())) == 0; }

    // Displays current frame informations on logging channel.
    //
    // Virtual because a backend that does not evaluate every term must not
    // print the ones it skipped: the OpenCL one computes springs and nothing
    // else, and reporting "Steric energy: 0.00" for a run whose .msp enables
    // steric would be a measurement, not a blank.
    virtual void _displayFrameData();

    // Calculates frame rate.
    void _updateFrameRate();

    // Returns true if the run is endless (i.e. no maximum number of iterations).
    bool _isInfiniteRun() { return getMaxIteration() < 0; }

    // Returns true if reached the maximum number of iterations.
    bool _hasReachedEndOfRun() { return !_isInfiniteRun() && _nbiter == getMaxIteration(); }
};

} // namespace spn
} // namespace biospring

#endif
