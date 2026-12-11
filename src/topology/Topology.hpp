#ifndef __TOPOLOGY_TOPOLOGY_HPP__
#define __TOPOLOGY_TOPOLOGY_HPP__

#include <functional>
#include <array>
#include <cstdint>
#include <cstring>
#include <unordered_map>
#include <utility>

#include "logging.h"
#include "Particle.hpp"
#include "ParticleCollection.hpp"
#include "Spring.hpp"
#include "SpringCollection.hpp"
#include "nsearch.hpp"

#include "SpringNetwork.h"
namespace biospring
{
namespace topology
{

// Topology class.
//
// A `Topology` is a collection of `Particle`s and `Spring`s.

class Topology
{
  public:
    // AMBER's torsions, applied to the four atoms they name rather than
    // through any spring. A torsion is not a distance term and shares none of
    // a spring's fields, so it is kept beside them rather than among them.
    struct Torsion
    {
        pid_t atoms[4];
        unsigned family;
        unsigned table;
    };
    struct TorsionTable
    {
        unsigned bins = 0;
        std::vector<float> energy; // kJ.mol-1
        std::vector<float> torque; // kJ.mol-1.rad-1, = -dV/dphi
    };


  protected:
    // The particles in the topology.
    ParticleCollection _particles;

    // The springs in the topology.
    SpringCollection _springs;

    // One collection per family, indexed by the family itself rather than
    // held as parallel members. Adding a family used to mean repeating the
    // same declaration/clear/copy/convert lines here and in four other
    // layers; indexed, everything below loops instead, and a new family is
    // one enum value.
    //
    // The family list itself is spn::SpringNetwork's -- these collections
    // are copied straight into it, family by family, by to_spring_network
    // below -- and is aliased here rather than restated: two independent
    // enums that have to agree in *order* behind a bare `unsigned family`
    // argument is exactly the kind of drift indexing them was meant to
    // remove.
    using DihedralFamilyIndex = spn::SpringNetwork::DihedralFamilyIndex;
    static constexpr unsigned DIHEDRAL_FAMILY_COUNT = spn::SpringNetwork::DIHEDRAL_FAMILY_COUNT;
    std::vector<Torsion> _torsions;
    std::vector<TorsionTable> _torsiontables;

  protected:
  public:
    // =============================================================================
    // Initialization methods.
    // =============================================================================

    Topology()
        : _springs(_particles)
    {
    }

    // Copy constructor.
    Topology(const Topology & other)
        : _springs(_particles)
    {
        _copy_particles(other);
        _copy_springs(other);
        _copy_torsions(other, 0);
    }

    // Assignment operator.
    //
    // Plain assignment: after it, this topology IS `other`. It used to keep
    // this topology's own springs whenever the two particle counts happened to
    // match, so that `top = reducer.target_topology()` would carry the springs
    // parsed from the input PDB's CONECT records across the reduction. That
    // could not work: _copy_particles replaces the particle list in place,
    // while a Spring holds a Particle& into it, and the reducer emits grains
    // in rule order -- so every kept spring silently moved to an unrelated
    // pair of particles, keeping a correct-looking equilibrium all the while.
    // A B-DNA duplex's 48 base-pair CONECT springs all ended up on wrong
    // atoms, at rest lengths of 2.8-3.1 A between atoms 5-13 A apart.
    //
    // Carrying springs across a reduction needs the atom-to-grain mapping,
    // which only the reducer has: it now re-draws them itself, see
    // reduce::Reducer::_carry_springs_over.
    Topology & operator=(const Topology & other)
    {
        _springs.clear();
        _torsions.clear();
        _torsiontables.clear();
        _copy_particles(other);
        _copy_springs(other);
        _copy_torsions(other, 0);

        return *this;
    }

    // =============================================================================
    // Capacity.
    // =============================================================================

    size_t number_of_particles() const { return _particles.size(); }
    size_t number_of_springs() const { return _springs.size(); }

    // =============================================================================
    // Particle manipulation.
    // =============================================================================

    // Adds a particle to the topology.
    void add_particle(const Particle & particle) { _particles.push_back(particle); }

    // Adds a collection of particles to the topology.
    template <typename container> void add_particles(const container & particles) { _particles.push_back(particles); }
    void add_particles(const std::initializer_list<Particle> & particles) { _particles.push_back(particles); }

    // Reserves capacity for at least `n` particles. Growing the underlying
    // vector past its current capacity reallocates its buffer, which would
    // silently turn every Spring's cached Particle& (a real C++ reference,
    // not an index) into a dangling one (read back as garbage -- huge
    // unique_id, empty name -- the exact failure mode found and fixed by
    // reserving before --rigidbody's spring creation, see
    // pdb2spn-cli.cpp's call site).
    //
    // A second, subtler instance of the same problem (found later, via a
    // real Fs-peptide PDB with CONECT records -- ubiquitin.pdb has none,
    // so it never exercised this path): a spring can already exist by the
    // time this is called even before --rigidbody ever runs, if the input
    // PDB had its own CONECT lines (parsed into real springs inside
    // PDBReader, long before pdb2spn-cli.cpp gets a chance to reserve
    // anything). A plain `_particles.data().reserve(n)` in that case would
    // still invalidate those already-existing springs' references.
    // Handled by detecting that case and rebuilding instead: snapshot the
    // current state into a temporary (a plain copy, always safe -- see the
    // copy constructor), clear this topology's own containers, reserve on
    // the now-empty (so reservation itself can never invalidate anything)
    // particle buffer, then replay the snapshot back in through the same
    // index-based re-resolution _copy_particles/_copy_springs already use
    // for copying -- never lets
    // _particles grow again once anything actually references it.
    void reserve_particles(size_t n)
    {
        if (_springs.size() == 0)
        {
            _particles.data().reserve(n);
            return;
        }

        Topology snapshot(*this);
        _particles.clear();
        _springs.clear();
        _particles.data().reserve(n);
        _copy_particles(snapshot);
        _copy_springs(snapshot);
    }

    // =============================================================================
    // Spring manipulation.
    // =============================================================================

    // Creates a spring between two particles.
    auto & add_spring(Particle & p1, Particle & p2, double equilibrium = -1.0, double stiffness = 1.0)
    {
        return _springs.add_spring(p1, p2, equilibrium, stiffness);
    }

    // Creates a spring between two particles using their position in the list of particles.
    auto & add_spring(size_t p1, size_t p2, double equilibrium = -1.0, double stiffness = 1.0)
    {
        return _springs.add_spring(_particles[p1], _particles[p2], equilibrium, stiffness);
    }

    // Removes the spring between two particles.
    // Returns true if the spring existed.
    bool remove_spring(const Particle & p1, const Particle & p2) { return _springs.remove_spring(p1, p2); }

    // Removes the springs with the given ids. Returns the number of springs removed.
    size_t remove_springs(const std::vector<sid_t> & uids) { return _springs.remove_springs(uids); }

    // Adds springs between all particles within a cutoff distance.
    // Equilibrium distance is set to the distance bewteen each pair.
    void add_springs_from_cutoff(double cutoff, double stiffness = 1.0)
    {
        // Initializes the neighbor search object.
        nsearch::NeighborSearch nsearch(_particles, cutoff);

        // Iterates over all particles.
        for (Particle & p : _particles)
        {
            // Gets the neighbors of the current particle.
            auto neighbor_indexes = nsearch.get_neighbors(p);

            // Iterates over the neighbors.
            for (auto & neighbor_index : neighbor_indexes)
            {
                Particle & neighbor = _particles[neighbor_index];

                // If both particles are static, skip them.
                if (p.properties().is_static() && neighbor.properties().is_static())
                    continue;

                // Adds a spring between the current particle and the neighbor.
                // In this context, it's possible that we're trying to add a spring that
                // already exists.
                try
                {
                    auto & spring = add_spring(p, neighbor);
                    spring.set_stiffness(stiffness);
                }
                catch (const SpringAlreadyExistsException & e)
                {
                }
            }
        }
    }

    // Adds springs betweens particles that originate from different topologies.
    // This function's main purpose is to add springs between particles during
    // topology merging.
    /// A pair the cutoff must NOT weld, answered per pair.
    ///
    /// The caller decides, because the reason to refuse lives outside the
    /// topology: mergespn refuses a pair the hydrogen bond term is meant to
    /// form, which it knows from a donor/acceptor table this class has never
    /// heard of. Keeping it a predicate leaves Topology ignorant of hydrogen
    /// bonds and makes the rule testable on its own.
    using SpringVeto = std::function<bool(const Particle &, const Particle &)>;

    void add_springs_between_topologies_from_cutoff(double cutoff, double stiffness = 1.0,
                                                    const SpringVeto & veto = nullptr)
    {
        // Initializes the neighbor search object.
        nsearch::NeighborSearch nsearch(_particles, cutoff);

        // Iterates over all particles.
        for (Particle & p : _particles)
        {
            // Gets the neighbors of the current particle.
            auto neighbor_indexes = nsearch.get_neighbors(p);

            // Iterates over the neighbors.
            for (auto & neighbor_index : neighbor_indexes)
            {
                Particle & neighbor = _particles[neighbor_index];

                // If the neighbor is in the same topology, skip it.
                if (p.properties().topology_id() == neighbor.properties().topology_id())
                    continue;

                // If both particles are static, skip them.
                if (p.properties().is_static() && neighbor.properties().is_static())
                    continue;
                // A pair the caller has forbidden. See SpringVeto: a spring
                // here is mechanically negligible at the default stiffness and
                // yet pre-empts the pair for every term that refuses to act on
                // sprung atoms, so refusing it is not an optimisation.
                if (veto && veto(p, neighbor))
                    continue;

                // Adds a spring between the current particle and the neighbor.
                // In this context, it's possible that we're trying to add a spring that
                // already exists.
                try
                {
                    auto & spring = add_spring(p, neighbor);
                    spring.set_stiffness(stiffness);
                }
                catch (const SpringAlreadyExistsException & e)
                {
                }
            }
        }
    }

    // =============================================================================
    // Particle Getters.
    // =============================================================================

    auto & particles() { return _particles; }
    const auto & particles() const { return _particles; }

    auto & get_particle(size_t position) { return _particles[position]; }
    const auto & get_particle(size_t position) const { return _particles[position]; }

    auto & get_particle_at_uid(pid_t uid) { return _particles.at_uid(uid); }
    const auto & get_particle_at_uid(pid_t uid) const { return _particles.at_uid(uid); }

    // =============================================================================
    // Spring Getters.
    // =============================================================================

    auto & springs() { return _springs; }
    const auto & springs() const { return _springs; }

    auto & get_spring(size_t position) { return _springs[position]; }
    const auto & get_spring(size_t position) const { return _springs[position]; }

    auto & get_spring(pid_t uid1, pid_t uid2) { return _springs.at_uid({uid1, uid2}); }
    const auto & get_spring(pid_t uid1, pid_t uid2) const { return _springs.at_uid({uid1, uid2}); }

    auto & get_spring(const Particle & p1, const Particle & p2)
    {
        return _springs.at_uid({p1.unique_id(), p2.unique_id()});
    }

    auto & get_spring_at_uid(sid_t uid) { return _springs.at_uid(uid); }
    const auto & get_spring_at_uid(sid_t uid) const { return _springs.at_uid(uid); }

    // =============================================================================
    // Spring Lookup.
    // =============================================================================

    bool has_spring_between(const Particle & p1, const Particle & p2) const { return _springs.exists(p1, p2); }

    // =============================================================================
    // Merge.
    // =============================================================================

    // Returns a new Topology which is the result of merging two topologies.
    // The new topology will contain all particles and springs from both topologies.
    static Topology merge(const Topology & top1, const Topology & top2)
    {
        Topology result;
        result._particles += top1._particles + top2._particles;
        result._copy_springs(top1, 0);
        result._copy_springs(top2, top1.number_of_particles());
        result._copy_torsions(top1, 0);
        result._copy_torsions(top2, top1.number_of_particles());
        return result;
    }

    Topology merge(const Topology & other) const { return merge(*this, other); }

    // =============================================================================
    // Conversion.
    // =============================================================================

    // Converts the topology to a SpringNetwork.
    // The result is passed as argument because SpringNetwork has no copy constructor.
    void to_spring_network(spn::SpringNetwork & spn) const
    {
        // Removes all springs and particles from the SpringNetwork.
        spn.clear();

        // Copies particles.
        for (const topology::Particle & source : _particles)
        {
            spn::Particle target;
            target.setName(source.properties().name());
            target.setOriginalName(source.properties().original_name());
            target.setResName(source.properties().residue_name());
            // residue_id()/atom_id() stay signed ints (some PDB files use
            // negative residue numbering), while the simulation-side
            // Particle assumes a non-negative id; cast explicitly here.
            target.setResId(static_cast<unsigned>(source.properties().residue_id()));
            target.setChainName(source.properties().chain_name());
            target.setExtid(static_cast<unsigned>(source.properties().atom_id()));
            target.setMass(source.properties().mass());
            target.setCharge(source.properties().charge());
            target.setRadius(source.properties().radius());
            // epsilon was missing here, and it silently disabled the whole
            // steric term: it stayed at spn::ParticleProperty's 0.0 default,
            // and every Lennard-Jones form is proportional to epsilon_ij, so
            // both the steric energy AND force came out exactly zero on any
            // topology built this way (found 2026-08-13 while writing
            // example 072 (Biospring-Example): "Steric energy: 0.00" with correct radii/charges
            // in the same .nc). Every other link in the chain was already
            // correct -- ForceFieldReader parses it, Reducer sets it on the
            // grain, SpnBuffer writes it, NetCDFReader restores it -- only
            // this topology-to-network hand-off dropped it.
            target.setEpsilon(source.properties().epsilon());
            target.setPosition(source.properties().position());
            target.setVelocity(source.properties().velocity());
            target.setForce(source.properties().force());
            target.setDynamic(source.properties().is_dynamic());
            target.setHydrophobicity(source.properties().hydrophobicity());
            target.setSolventAccessibilitySurface(source.properties().imp().solvent_accessible_surface());
            target.setTransferEnergyByAccessibleSurface(source.properties().imp().transfert_energy_by_accessible_surface());

            spn.addParticle(target);
        }

        // Copies springs.
        for (const topology::Spring & source : _springs)
        {
            // Retrieves the positions of the particles making up the spring.
            size_t i = _particles.by_uid().at(source.first().unique_id());
            size_t j = _particles.by_uid().at(source.second().unique_id());

            spn.addSpring(i, j, source.equilibrium(), source.stiffness());
        }

        // Copies the torsions, whose tables travel with them: a torsion is
        // useless without the curve it indexes.
        {
            std::vector<std::array<std::vector<float>, 2>> tabs;
            tabs.reserve(_torsiontables.size());
            for (const TorsionTable & t : _torsiontables)
                tabs.push_back({t.energy, t.torque});
            spn.setTorsionTables(tabs);
            const auto & by_uid = _particles.by_uid();
            for (const Torsion & t : _torsions)
            {
                unsigned idx[4];
                bool ok = true;
                for (unsigned k = 0; k < 4 && ok; ++k)
                {
                    const auto it = by_uid.find(t.atoms[k]);
                    ok = it != by_uid.end();
                    if (ok)
                        idx[k] = static_cast<unsigned>(it->second);
                }
                if (ok)
                    spn.addTorsion(t.family, idx[0], idx[1], idx[2], idx[3], t.table);
            }
        }

    }

    // AMBER torsions and the tables they index (see the Torsion member).
    void add_torsion(unsigned family, const Particle & p1, const Particle & p2, const Particle & p3,
                     const Particle & p4, unsigned table)
    {
        _torsions.push_back(Torsion{{p1.unique_id(), p2.unique_id(), p3.unique_id(), p4.unique_id()}, family, table});
    }
    void set_torsion_tables(std::vector<TorsionTable> tables) { _torsiontables = std::move(tables); }
    const std::vector<Torsion> & torsions() const { return _torsions; }
    const std::vector<TorsionTable> & torsion_tables() const { return _torsiontables; }

  protected:
    // Copies `other`'s particles to this topology.
    void _copy_particles(const Topology & other)
    {
        // Copies particles.
        _particles = other._particles;
    }

    // Copies one spring collection (`src`, belonging to `src_particles`)
    // into `dst` (belonging to `this->_particles`), shifting particle
    // positions by `offset`. Shared by _copy_springs below for every spring
    // collection a Topology carries.
    void _copy_spring_collection(SpringCollection & dst, const SpringCollection & src,
                                  const ParticleCollection & src_particles, size_t offset)
    {
        for (const Spring & source : src)
        {
            size_t i = offset + src_particles.by_uid().at(source.first().unique_id());
            size_t j = offset + src_particles.by_uid().at(source.second().unique_id());

            // Two merged topologies may share overlapping particles (e.g. the
            // boundary residues between two structures reduced separately
            // before merging), so the same spring can already exist.
            try
            {
                dst.add_spring(_particles[i], _particles[j], source.equilibrium(), source.stiffness());
            }
            catch (const SpringAlreadyExistsException & e)
            {
            }
        }
    }

    // Copies `other`'s springs (all four collections) to this topology.
    // `offset` is the position at which `other`'s particles begin in
    // `this` collection: 0 when `this` is an exact copy of `other` (copy
    // constructor/assignment operator, same particles in the same order),
    // or the particle count already present in `this` when appending
    // `other` as part of a merge.
    //
    // Note this can't be resolved via unique_id() instead of a plain
    // offset: Particle::copy() (used by ParticleCollection::push_back(),
    // which is what `_particles +=` calls into) assigns each copy a *new*
    // unique id, so by the time this runs, `this->_particles` no longer
    // shares any unique_id with `other._particles` at all -- `other`'s own
    // unique_id lookup only ever finds `other`'s own *local* position.
    void _copy_springs(const Topology & other, size_t offset = 0)
    {
        _copy_spring_collection(_springs, other._springs, other._particles, offset);
    }

    // Copies `other`'s torsions, and the tables they index because a torsion is
    // useless without its curve. `offset` is where `other`'s particles begin in
    // this collection, as for _copy_springs.
    //
    // A TORSION NAMES ITS FOUR ATOMS BY UNIQUE ID, and a merge gives every
    // particle a fresh one -- ParticleCollection::push_back stores
    // Particle::copy(), which assigns a new uid -- so the ids cannot be carried
    // over unchanged. They are translated through the positional correspondence
    // the merge establishes, exactly as a spring's two ends are. Table indices
    // shift by however many tables are already here.
    //
    // Without this, merging silently produced a network with NO torsions at all,
    // whatever its inputs carried: every dihedral family reported 0.00 kJ/mol,
    // and the peptide bond term, which learns what a C-N bond looks like from
    // the network's own torsions, warned that a new bond's omega would be free.
    void _copy_torsions(const Topology & other, size_t offset)
    {
        if (other._torsions.empty() && other._torsiontables.empty())
            return;

        // Two inputs tabulating different numbers of points cannot share one
        // table array, and the writer sizes that array from the first table.
        if (!_torsiontables.empty() && !other._torsiontables.empty() &&
            _torsiontables.front().energy.size() != other._torsiontables.front().energy.size())
            logging::die("Topology::merge: torsion tables are sampled at %zu points here and %zu in the "
                         "topology being merged; they cannot share one table array.",
                         _torsiontables.front().energy.size(), other._torsiontables.front().energy.size());

        // The index is rebuilt here from what the array already holds rather
        // than kept as a member: set_torsion_tables() and operator= replace
        // that array wholesale, and an index allowed to fall out of step with
        // it would point a torsion at someone else's curve. Interning keeps the
        // array at the number of distinct curves -- 66 for a 70S -- so there is
        // never much to re-hash, and the repeated merge an assembly performs
        // gets cheaper rather than dearer as fragments accumulate.
        std::unordered_map<size_t, std::vector<unsigned>> index;
        for (size_t i = 0; i < _torsiontables.size(); ++i)
            index[_torsion_table_hash(_torsiontables[i])].push_back(static_cast<unsigned>(i));

        std::vector<unsigned> remap(other._torsiontables.size(), 0u);
        for (size_t i = 0; i < other._torsiontables.size(); ++i)
            remap[i] = _intern_torsion_table(other._torsiontables[i], index);

        const auto & src_by_uid = other._particles.by_uid();
        for (const Torsion & source : other._torsions)
        {
            Torsion t = source;
            bool resolved = true;
            for (unsigned k = 0; k < 4 && resolved; ++k)
            {
                const auto it = src_by_uid.find(source.atoms[k]);
                resolved = it != src_by_uid.end();
                if (resolved)
                    t.atoms[k] = _particles[offset + it->second].unique_id();
            }
            if (!resolved)
                continue;
            if (source.table >= remap.size())
                logging::die("Topology::merge: a torsion indexes torsion table %u of a topology that carries "
                             "only %zu.",
                             source.table, remap.size());
            t.table = remap[source.table];
            _torsions.push_back(t);
        }
    }

    // Two tables holding the same curve are one table.
    //
    // A merge used to append every input's whole table array unseen, so the
    // count grew with the number of fragments instead of with the number of
    // distinct curves: the 70S of 079, assembled from 135 of them, carried
    // 4615 tables for 66 distinct curves, and 18.9 of its 74.6 MB were those
    // 66 curves written seventy times over.
    //
    // The waste was the lesser half. The peptide bond term learns what a C-N
    // bond looks like from the torsions the network already carries across
    // one, and tells two candidate patterns apart by their TABLE INDEX -- so
    // 55 indices holding one curve read as 55 distinct patterns, and
    // _addTorsions fired every one of them. A bond formed at run time in that
    // 70S received 220 omega torsions on 4 quadruplets instead of 4, worth
    // 5108.6 kJ/mol of barrier where AMBER puts 40 to 120: a 55-fold
    // over-stiff omega on the one bond the example exists to make. Interning
    // the curves is what makes an index mean a curve again.
    //
    // Identity is bitwise. These curves are tabulated by one reader out of one
    // .bi.ff, so genuine duplicates agree to the bit; two that differ in their
    // last digit stay apart, which costs one table and never fuses curves that
    // are not the same one.
    unsigned _intern_torsion_table(const TorsionTable & table,
                                   std::unordered_map<size_t, std::vector<unsigned>> & index)
    {
        std::vector<unsigned> & bucket = index[_torsion_table_hash(table)];
        for (const unsigned candidate : bucket)
            if (_torsion_table_same(_torsiontables[candidate], table))
                return candidate;
        const unsigned fresh = static_cast<unsigned>(_torsiontables.size());
        _torsiontables.push_back(table);
        bucket.push_back(fresh);
        return fresh;
    }

    // FNV-1a over the raw bytes of both curves. Hashing the bit patterns and
    // not the values is deliberate, and matches _torsion_table_same: a hash
    // that called 0.0f and -0.0f equal while memcmp called them different
    // would send one of them to a bucket where its twin is never looked for.
    static size_t _torsion_table_hash(const TorsionTable & table)
    {
        size_t hash = 1469598103934665603ull;
        const auto mix = [&hash](const void * bytes, size_t count) {
            const unsigned char * p = static_cast<const unsigned char *>(bytes);
            for (size_t i = 0; i < count; ++i)
            {
                hash ^= p[i];
                hash *= 1099511628211ull;
            }
        };
        const uint32_t bins = table.bins;
        mix(&bins, sizeof(bins));
        if (!table.energy.empty())
            mix(table.energy.data(), table.energy.size() * sizeof(float));
        if (!table.torque.empty())
            mix(table.torque.data(), table.torque.size() * sizeof(float));
        return hash;
    }

    static bool _torsion_table_same(const TorsionTable & a, const TorsionTable & b)
    {
        if (a.bins != b.bins || a.energy.size() != b.energy.size() || a.torque.size() != b.torque.size())
            return false;
        if (!a.energy.empty() &&
            std::memcmp(a.energy.data(), b.energy.data(), a.energy.size() * sizeof(float)) != 0)
            return false;
        if (!a.torque.empty() &&
            std::memcmp(a.torque.data(), b.torque.data(), a.torque.size() * sizeof(float)) != 0)
            return false;
        return true;
    }

};

} // namespace topology
} // namespace biospring

#endif // __TOPOLOGY_TOPOLOGY_HPP__
