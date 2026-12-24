#include "SpringNetwork.h"

#include <cmath>
#include <vector>
#include <fstream>
#include "logging.h"
#include "measure.hpp"

#include "forcefield/constants.hpp"
#include "forcefield/shared/torsion_shared.h"
#include "forcefield/ForceField.h"
#include "forcefield/energy/hydrogenbond.hpp"
#include "forcefield/ForceFieldElectrostaticCoulombAndStericLennardJones_12_6Amber.h"
#include "forcefield/ForceFieldElectrostaticCoulombAndStericLennardJones_8_6Lewitt.h"
#include "forcefield/ForceFieldElectrostaticCoulombAndStericLennardJones_8_6Zacharias.h"
#include "forcefield/ForceFieldElectrostaticCoulombAndStericLinear.h"

#include "IO/MembraneReader.h"
#include "forcefield/energy/imp.hpp"
#include "IO/CSVSampleWriter.h"
#include "IO/OpenDXReader.h"
#include "IO/PDBTrajectoryWriter.h"
#include "IO/XTCTrajWriter.h"
#include "interactor/Interactor.h"
#ifdef MDDRIVER_SUPPORT
	#include "interactor/mddriver/InteractorMDDriver.h"
#endif
#ifdef FREESASA_SUPPORT
    #include "interactor/freesasa/InteractorFreeSASA.h"
#endif

#include <algorithm>
#include <sstream>
#include <map>
#include <set>
#include <utility>
#include <iostream>
#include <limits>
#include <math.h>
#include <memory>
#include <stdlib.h>
#include <string.h>
#include <utility>
#include <chrono>
#include <thread>

#ifdef OPENMP_SUPPORT
#include <omp.h>
#endif

#include "rigidbody/RigidBodiesManager.h"

namespace biospring
{
namespace spn
{

unsigned SpringNetwork::_currentstructid = 0;

SpringNetwork::~SpringNetwork() {}

// A NOTE SO NOBODY "OPTIMISES" THE OPENMP REGIONS AGAIN, including the author
// of this line, who did.
//
// A sampling profile of a 389-particle run put __kmpc_fork_call,
// __kmp_fork_call, __kmp_serial_fork_call and __kmp_invoke_microtask together
// above powf, the heaviest single symbol -- eight regions are forked per step
// for a few microseconds of work each. The obvious reading, that the system is
// too small to be worth parallelising, is WRONG. Measured, one process alone on
// 16 cores, steps per second:
//
//   particles   always parallel   always serial
//   389              1482             1224
//   879              1057              419
//   1847              439              101
//
// Parallel wins at every size, by 21 % at the smallest and by 4.3x at 1847, so
// a size threshold is a pessimisation on everything this code runs. The profile
// had been taken at OMP_NUM_THREADS=1, where a fork buys nothing and still
// costs its bookkeeping, and that regime was generalised to all of them.
//
// Guarding instead on omp_get_max_threads() > 1, which is the only honest
// version of the question, was then measured too: 1265 against 1267 steps/s at
// one thread, 1868 against 1868 at sixteen. The runtime already handles its own
// serial case. So the guard was removed rather than kept -- it added a function
// and a condition to every region and bought nothing, and a constant tuned on
// one machine would not have held on another anyway.

void SpringNetwork::_resetEnergies()
{
    _energies.reset();
}

void SpringNetwork::_updateInsertionVector()
{
    {
        _insertionVector->computeVector();
        _insertionVector->computeAngle();
        _insertionVector->computeRollAngle();
    }
}

// Calculates spring forces and applies them to the particles.
// Updates global `_energies.spring` variable.
void SpringNetwork::computeSpringForces()
{
    // Double for the reason _applyNonbondedPairScratch gives: this is one add
    // per spring into one running total, and the 70S carries 850 043 springs.
    double springenergy = 0.0;
    _springForceScratch.resize(_dynamicsprings.size());

#ifdef OPENMP_SUPPORT
#pragma omp parallel for schedule(static)
#endif
    for (size_t i = 0; i < _dynamicsprings.size(); ++i)
    {
        Spring & spring = getSpring(_dynamicsprings[i]);
        _springForceScratch[i] = spring.computeForce(*_ff);
    }

    // Particle forces and energies are accumulated in a deterministic serial
    // pass. The expensive spring evaluation remains parallel, while concurrent
    // writes and thread-count-dependent floating-point reductions are avoided.
    for (size_t i = 0; i < _dynamicsprings.size(); ++i)
    {
        Spring & spring = getSpring(_dynamicsprings[i]);
        const Vector3f & force = _springForceScratch[i];
        spring.getParticle1().addForce(force);
        spring.getParticle2().addForce(-force);
        springenergy += spring.getEnergy();
    }

    _energies.spring = static_cast<float>(springenergy);
}

// The DIHEDRAL family switches gate the tabulated torsions, which is all this
// term is now: there is no spring collection per family any more, only the
// tables the families index into.
void SpringNetwork::computeDihedralForces()
{
    _energies.dihedral = computeTorsionForces();
}

int SpringNetwork::_anyHydrogenBondPartner(size_t index) const
{
    if (index + 1 < _hbDonorOffset.size())
        for (size_t s = _hbDonorOffset[index]; s < _hbDonorOffset[index + 1]; ++s)
            if (_hbDonorSlot[s] >= 0)
                return _hbDonorSlot[s];
    if (index + 1 < _hbAcceptorOffset.size())
        for (size_t s = _hbAcceptorOffset[index]; s < _hbAcceptorOffset[index + 1]; ++s)
            if (_hbAcceptorSlot[s] >= 0)
                return _hbAcceptorSlot[s];
    return -1;
}

size_t SpringNetwork::getHydrogenBondCount() const
{
    size_t n = 0;
    for (int slot : _hbDonorSlot)
        if (slot >= 0)
            ++n;
    return n;
}

std::array<size_t, 4> SpringNetwork::getHydrogenBondPairCensus() const
{
    std::map<std::pair<long, long>, size_t> per_pair;
    for (size_t i = 0; i + 1 < _hbDonorOffset.size(); ++i)
        for (size_t s = _hbDonorOffset[i]; s < _hbDonorOffset[i + 1]; ++s)
        {
            const int j = _hbDonorSlot[s];
            if (j < 0)
                continue;
            const Particle & p = _particles[i];
            const Particle & q = _particles[static_cast<size_t>(j)];
            const long dres = static_cast<long>(p.getResId()) - static_cast<long>(q.getResId());
            if (p.getChainName() == q.getChainName() && dres >= -1 && dres <= 1)
                continue;
            // Chain folded into the key by its first character: enough to
            // keep the two strands of a duplex apart.
            const long a = static_cast<long>(p.getResId()) * 256 +
                           (p.getChainName().empty() ? 0 : p.getChainName()[0]);
            const long b = static_cast<long>(q.getResId()) * 256 +
                           (q.getChainName().empty() ? 0 : q.getChainName()[0]);
            per_pair[{std::min(a, b), std::max(a, b)}]++;
        }
    std::array<size_t, 4> census = {0, 0, 0, 0};
    for (const auto & entry : per_pair)
        census[std::min<size_t>(entry.second, 4) - 1]++;
    return census;
}

void SpringNetwork::dumpHydrogenBonds(const std::string & path, int step) const
{
    std::ofstream out(path, std::ios::app);
    if (!out)
    {
        logging::warning("Cannot open hydrogen bond log '%s'.", path.c_str());
        return;
    }
    out << "# step " << step << "\n";
    for (size_t i = 0; i + 1 < _hbDonorOffset.size(); ++i)
        for (size_t s = _hbDonorOffset[i]; s < _hbDonorOffset[i + 1]; ++s)
        {
            const int j = _hbDonorSlot[s];
            if (j < 0)
                continue;
            const Particle & d = _particles[i];
            const Particle & a = _particles[static_cast<size_t>(j)];
            const Vector3f v = a.getPosition() - d.getPosition();
            const float distance = v.norm();
            // BOTH angular factors, as the force applies them. Reporting only
            // the donor's would say the acceptor term does nothing, which is
            // how the previous one-sided version read.
            float w = 1.0f;
            if (distance > 1e-6f)
            {
                const Vector3f vhat = v / distance;
                const Vector3f hd = donorDirection(d, vhat);
                if (hd.norm() > 1e-6f)
                    w *= forcefield::hydrogen_bond_angular_factor(hd.dot(vhat));
                const Vector3f ha = donorDirection(a, -vhat);
                if (ha.norm() > 1e-6f)
                    w *= forcefield::hydrogen_bond_angular_factor(ha.dot(-vhat));
            }
            // And the isostericity reduction, folded into the SAME w the energy
            // column is built from, so the log cannot report a bond as strong
            // that the force path has reduced to nothing. Reported separately
            // in a trailing column as well, because "attenuated by geometry" and
            // "pointing the wrong way" are different diagnoses and a single
            // product cannot tell them apart. The column is appended, so a
            // reader that takes the first eleven fields is unaffected.
            const float isovalue = isostericityFactor(d, a, false).value;
            w *= isovalue;
            // The COUPLE's own well, as hydrogenBondParameters gives it and as
            // the force uses it -- not the force field's default. A pair that
            // carries a group (a peptide bond's, two orders of magnitude
            // deeper at a quarter of the distance) was reported here with the
            // ordinary hydrogen bond's depth, so the log's energy column did
            // not match the energy the run was integrating.
            const HydrogenBondParameters mp = hydrogenBondParameters(i, static_cast<size_t>(j));
            out << d.getChainName() << ' ' << d.getResId() << ' ' << d.getResName() << ' ' << d.getName() << ' '
                << a.getChainName() << ' ' << a.getResId() << ' ' << a.getResName() << ' ' << a.getName() << ' '
                << distance << ' ' << w << ' '
                << _ff->computeHydrogenBondEnergy(distance, mp.welldepth, mp.equilibrium, mp.width) * w << ' '
                << isovalue << '\n';
        }
}

SpringNetwork::HydrogenBondParameters SpringNetwork::hydrogenBondParameters(size_t i, size_t j) const
{
    const int gi = _particles[i].hydrogenBondGroup();
    if (gi > 0 && gi == _particles[j].hydrogenBondGroup() && static_cast<size_t>(gi) <= _hbgroups.size())
        return _hbgroups[static_cast<size_t>(gi) - 1];
    return {_ff->getHydrogenBondWellDepth(), _ff->getHydrogenBondEquilibrium(), _ff->getHydrogenBondWidth()};
}

bool SpringNetwork::areHydrogenBonded(size_t a, size_t b) const
{
    if (a + 1 < _hbDonorOffset.size())
        for (size_t s = _hbDonorOffset[a]; s < _hbDonorOffset[a + 1]; ++s)
            if (_hbDonorSlot[s] == static_cast<int>(b))
                return true;
    if (b + 1 < _hbDonorOffset.size())
        for (size_t s = _hbDonorOffset[b]; s < _hbDonorOffset[b + 1]; ++s)
            if (_hbDonorSlot[s] == static_cast<int>(a))
                return true;
    return false;
}

// Applies the Morse potential to every currently active hydrogen bond --
// see _assignHydrogenBondPairs, called separately beforehand to (re)build
// the slots. Walks the DONOR slots, so every bond is seen exactly once and
// with its direction known, which the angular weight needs.
//
// E = M(d) * w(cos t), M the Morse well in the distance between the two
// heavy atoms and w = max(cos t, 0)^2 the angular weight, t the angle at the
// donor between (donor - antecedent) and (acceptor - donor). Three bodies
// carry force, not two: the antecedent enters through cos t alone. With
// u = donor - antecedent and v = acceptor - donor,
//
//     dE/d(acceptor)   = M'(d) w vhat + M(d) w'(c) (uhat - c vhat)/|v|
//     dE/d(antecedent) = -M(d) w'(c) (vhat - c uhat)/|u|
//     dE/d(donor)      = -(the other two)      [translation invariance]
//
// A donor with no resolved antecedent keeps w = 1 and the old two-body
// behaviour exactly, so a .hbond table without the fifth column is unchanged
// by this. A particle can now appear in several bonds at once, so the
// apply pass stays serial -- it is a genuine write conflict now, not just
// summation order.
// 62 degrees is the DEFAULT lobe angle, and it is where a planar sp2 site's two
// hydrogens or its two lone pairs sit relative to its single heavy bond. Measured
// over 56 amine hydrogens of a B-DNA duplex the angle is 62.0 degrees on guanine N2,
// 62.1 on adenine N6 and 62.9 on cytosine N4, and over the carbonyls the acceptor
// side comes out at 52.7 to 57.6 from the axis. One value serves both: reconstructing
// the lobes at 62 degrees puts every one of the five Watson-Crick bond types within
// 8.2 to 15.3 degrees of its real partner, where naming the real hydrogen gives 8.5
// to 14.0. The reconstruction is as good as knowing where the hydrogen is.
//
// The angle is per site, because the OTHER two-lobe geometry in this chemistry
// wants 105: the Burgi-Dunitz approach of a nucleophile to a carbonyl carbon, which
// leaves the sp2 plane instead of lying in it. The .hbond table carries both, and
// the 62 degrees above is the table's default rather than a constant here.

SpringNetwork::HydrogenBondSite SpringNetwork::hydrogenBondSite(const Particle & self, int a1, int a2, int lobes,
                                                               float lcos, float lsin,
                                                               const Vector3f & towards, int a3) const
{
    HydrogenBondSite site;
    if (a1 < 0)
        return site;
    const Vector3f u1 = self.getPosition() - _particles[static_cast<size_t>(a1)].getPosition();
    site.l1 = u1.norm();
    if (site.l1 <= 1e-6f)
        return site;
    site.e1 = u1 / site.l1;

    if (lobes != Particle::HBOND_LOBES_NONE && a2 >= 0)
    {
        // The plane atom, taken from the SAME atom the bisector form would have
        // used, but read as a plane reference: r runs antecedent1 -> antecedent2, so
        // the three atoms span the group's plane. IN PLANE takes the Gram-Schmidt of
        // r against the axis; OUT OF PLANE takes the plane's normal. Either way shat
        // is unit and orthogonal to e1.
        site.r = _particles[static_cast<size_t>(a2)].getPosition() - _particles[static_cast<size_t>(a1)].getPosition();
        const Vector3f q = lobes == Particle::HBOND_LOBES_OUT_OF_PLANE
                               ? (site.e1 ^ site.r)
                               : site.r - site.e1 * site.e1.dot(site.r);
        site.m = q.norm();
        if (site.m <= 1e-6f)
        {
            // The three atoms are collinear, so no plane exists. Fall back to
            // the axis, which is what a single antecedent would have given.
            site.hhat = site.e1;
            site.hlen = 1.0f;
            site.valid = true;
            return site;
        }
        site.shat = q / site.m;
        site.lobes = lobes;
        site.lcos = lcos;
        site.lsin = lsin;
        // Both lobes, and the bond takes the one it fits. Not the slot index:
        // the slot assignment does not know about lobes, so binding them to
        // slots could seat an acceptor against the lobe pointing away from it.
        // The maximum is continuous, and the two are equal only on the axis,
        // where a lobe pair is at its weakest and the force smallest.
        const Vector3f plus = site.e1 * lcos + site.shat * lsin;
        const Vector3f minus = site.e1 * lcos - site.shat * lsin;
        site.sigma = plus.dot(towards) >= minus.dot(towards) ? 1.0f : -1.0f;
        site.hhat = site.e1 * lcos + site.shat * (site.sigma * lsin);
        site.hlen = 1.0f; // exactly, since e1 and shat are orthonormal
        site.valid = true;
        return site;
    }

    Vector3f h = site.e1;
    if (a2 >= 0)
    {
        const Vector3f u2 = self.getPosition() - _particles[static_cast<size_t>(a2)].getPosition();
        site.l2 = u2.norm();
        if (site.l2 > 1e-6f)
        {
            site.e2 = u2 / site.l2;
            h = h + site.e2;
        }
    }
    // The third bond, summed the same way, which is what makes this the LONE
    // PAIR and not a bisector: on a tetrahedral centre e1 + e2 + e3 is exactly
    // the direction of the fourth bond reversed, so h points where the doublet
    // does. Reached only from a reaction's SITE; see the header on why no force
    // can see it.
    if (a3 >= 0)
    {
        const Vector3f u3 = self.getPosition() - _particles[static_cast<size_t>(a3)].getPosition();
        site.l3 = u3.norm();
        if (site.l3 > 1e-6f)
        {
            site.e3 = u3 / site.l3;
            h = h + site.e3;
        }
    }
    site.hlen = h.norm();
    if (site.hlen <= 1e-6f)
        return site;
    site.hhat = h / site.hlen;
    site.valid = true;
    return site;
}

// The unit vector along which a donor's hydrogen points, or a zero vector
// when the donor has no antecedent at all. `towards` picks the lobe on a site
// that has two; it is ignored otherwise.
//
// It exists because the direction was computed in three separate places (the
// force, the candidate ranking, the log) and fixing one of them left the
// other two reporting the old answer, which read as "the fix does nothing".
Vector3f SpringNetwork::donorDirection(const Particle & p, const Vector3f & towards) const
{
    const HydrogenBondSite s = hydrogenBondSite(p, p.antecedentIndex(), p.antecedentIndex2(), p.lobeMode(),
                                                p.lobeCos(), p.lobeSin(), towards);
    return s.valid ? s.hhat : Vector3f();
}

// A base atom, as opposed to a sugar or a phosphate one. The name the topology
// carries first, then the name it carried before a .grp renamed it, by the same
// rule the donor/acceptor tables resolve on -- a reduced topology spells the
// base's N3 'rN3' and its O2' 'rO2', and only the recorded original name says
// which of those two is the base.
bool SpringNetwork::_isBaseAtom(const Particle & p) const
{
    const std::string & name = p.getOriginalName().empty() ? p.getName() : p.getOriginalName();
    return name.find('\'') == std::string::npos && name.find('*') == std::string::npos &&
           name.find('P') == std::string::npos && name.find('p') == std::string::npos;
}

// The isostericity reduction and its gradient. The shape and the parameters are
// in forcefield/shared/hbond_shared.h; what is here is the geometry that feeds
// it and the chain rule that takes its derivative back to four atoms.
//
//   w = Cj - Ci,  d = |w|,  u = w/d
//   bi = (Ni - Ci)/li,      lambda_i = acos(u . bi)        angle AT Ci
//   bj = (Nj - Cj)/lj,      lambda_j = acos(-u . bj)       angle AT Cj
//   F  = Gd(d) Gl(lambda_i) Gl(lambda_j)
//
// The two angles are the standard angle-at-a-vertex, so their cosine gradients
// are the standard ones; the only thing to be careful about is that Ci appears
// in all THREE coordinates -- it is the vertex of lambda_i, one ray of
// lambda_j, and one end of d -- which is why its gradient is assembled from
// three contributions and not one.
SpringNetwork::IsostericityFactor SpringNetwork::isostericityFactor(const Particle & pi, const Particle & pj,
                                                                    bool wantGradient) const
{
    IsostericityFactor iso;
    if (!_config.hbond.isostericity)
        return iso;
    if (!pi.hasGlycosidicFrame() || !pj.hasGlycosidicFrame())
        return iso;
    // BOTH BONDED ATOMS MUST BE BASE ATOMS. The frame is written onto every
    // particle of a nucleotide, and the shipped tables declare the PHOSPHATE
    // and SUGAR oxygens as sites too -- rOP1, rOP2, rO5, rO4, rO3 acceptors
    // and rO2 both. Without this test a backbone-to-base or a 2'-OH contact is
    // scored against a centre measured only for base-base pairs, and it loses
    // seven orders of magnitude: measured on 074.DNADuplex, 24 of 77 bonds are
    // between sequence neighbours (down to -1.37 kJ.mol-1, mostly through dO3,
    // dO4, dO5) and the term cut them to between 3e-11 and 6e-6, taking the
    // total from -88.95 to -80.27 kJ.mol-1 and REPLACING 31 of the couples.
    // Those contacts are not isosteric geometry at all; the factor has nothing
    // to say about them and must not speak.
    //
    // Told from the name, like the frame itself: a base atom's name carries
    // neither a prime nor a P. The prime separates the base's C5 and C6 from
    // the sugar's C5' and C4', and no base atom's name contains a P while
    // every phosphate atom's does (P, OP1, OP2, O1P, O2P).
    //
    // A bond between two bases of ADJACENT residues is still scored. The
    // calibration population excluded sequence neighbours, so the factor
    // treats such a pair as non-isosteric and attenuates it; that is a real
    // consequence of the choice of population and not a filter anyone designed.
    if (!_isBaseAtom(pi) || !_isBaseAtom(pj))
        return iso;

    const int ic = pi.glycosidicC1Index(), in = pi.glycosidicNIndex();
    const int jc = pj.glycosidicC1Index(), jn = pj.glycosidicNIndex();
    // Two atoms of the SAME nucleotide: there is no pair to measure, d is zero
    // and lambda undefined. The ranking already refuses an intra-residue bond,
    // but the force path must not depend on that staying true.
    if (ic == jc)
        return iso;

    const Vector3f & Ci = _particles[static_cast<size_t>(ic)].getPosition();
    const Vector3f & Ni = _particles[static_cast<size_t>(in)].getPosition();
    const Vector3f & Cj = _particles[static_cast<size_t>(jc)].getPosition();
    const Vector3f & Nj = _particles[static_cast<size_t>(jn)].getPosition();

    const Vector3f w = Cj - Ci;
    const float d = w.norm();
    const Vector3f ni = Ni - Ci;
    const Vector3f nj = Nj - Cj;
    const float li = ni.norm(), lj = nj.norm();
    if (d < 1e-6f || li < 1e-6f || lj < 1e-6f)
        return iso;

    const Vector3f u = w / d;
    const Vector3f bi = ni / li;
    const Vector3f bj = nj / lj;
    const Vector3f a = -u; // lambda_j's ray from Cj towards Ci

    // Clamped before the arc cosine: a dot product of two unit vectors can
    // leave floating point at 1 + 1e-7 and acos returns a NaN, which then
    // propagates through the energy of every bond in the sum.
    const float ci = std::max(-1.0f, std::min(1.0f, u.dot(bi)));
    const float cj = std::max(-1.0f, std::min(1.0f, a.dot(bj)));
    const float rad2deg = BIOSPRING_RAD2DEG;
    const float lami = std::acos(ci) * rad2deg;
    const float lamj = std::acos(cj) * rad2deg;

    const float d0 = static_cast<float>(_config.hbond.isostericitydistance);
    const float l0 = static_cast<float>(_config.hbond.isostericitylambda);
    const float sd = static_cast<float>(_config.hbond.isostericitydistancewidth);
    const float sl = static_cast<float>(_config.hbond.isostericitylambdawidth);

    // A FLOOR, not a window: beyond the centre the acceptance is 1 and its
    // derivative 0, so a pair on its way in is not taxed for not having arrived.
    // See hbond.isostericitytwosided for the measurement behind this.
    const bool twosided = _config.hbond.isostericitytwosided;
    const bool beyond = !twosided && d >= d0;
    const float Gd = beyond ? 1.0f : forcefield::isostericity_gaussian(d, d0, sd);
    const float Gi = forcefield::isostericity_gaussian(lami, l0, sl);
    const float Gj = forcefield::isostericity_gaussian(lamj, l0, sl);
    iso.value = Gd * Gi * Gj;
    // CLIPPED TO EXACTLY ZERO below a floor, for the same reason the angular
    // factor clamps at zero rather than squaring through. A Gaussian is never
    // exactly zero, and the candidate ranking tests `strength < 0` against a
    // nearest-so-far initialised to 0: a factor of 1e-11 still makes the
    // strength strictly negative, so a bond the term has annihilated WINS a
    // free donor slot and holds it against a real partner that arrives later.
    // Measured before this: 8 bonds on 074.DNADuplex occupying slots for
    // -2.3e-6 kJ.mol-1 in total, 7 of them between sequence neighbours. That
    // is precisely the failure the ranking's own comment says scoring by
    // strength avoids -- occupying the donor while holding nothing.
    //
    // The floor costs an energy step of welldepth * w * ISOSTERICITY_FLOOR,
    // under 0.01 kJ.mol-1 at the shipped parameters, in exchange for the slot.
    if (iso.value < ISOSTERICITY_FLOOR)
    {
        iso.value = 0.0f;
        iso.atom[0] = ic;
        iso.atom[1] = in;
        iso.atom[2] = jc;
        iso.atom[3] = jn;
        iso.applies = true;
        return iso; // gradients stay zero: the energy is flat here
    }
    iso.atom[0] = ic;
    iso.atom[1] = in;
    iso.atom[2] = jc;
    iso.atom[3] = jn;
    iso.applies = true;
    if (!wantGradient)
        return iso;

    // d(lambda)/d(cos lambda) = -1/sin(lambda), in degrees per unit cosine. It
    // is unbounded at lambda 0 and 180, so sin is FLOORED rather than the
    // gradient being zeroed there.
    //
    // Why a floor and not a zero is in hbond_shared.h, beside the constant.
    const float SINFLOOR = BIOSPRING_ISOSTERICITY_SINFLOOR;
    const float si = std::max(SINFLOOR, std::sqrt(std::max(0.0f, 1.0f - ci * ci)));
    const float sj = std::max(SINFLOOR, std::sqrt(std::max(0.0f, 1.0f - cj * cj)));
    const float dGd = beyond ? 0.0f : forcefield::isostericity_gaussian_derivative(d, d0, sd);
    const float dGi = forcefield::isostericity_gaussian_derivative(lami, l0, sl);
    const float dGj = forcefield::isostericity_gaussian_derivative(lamj, l0, sl);

    // dF/d(each coordinate), already carrying the other two Gaussians.
    const float kd = Gi * Gj * dGd;                      // per A
    const float ki = Gd * Gj * dGi * (-rad2deg / si);    // per unit cos lambda_i
    const float kj = Gd * Gi * dGj * (-rad2deg / sj);    // per unit cos lambda_j

    // The three cosine gradients, each the standard angle-at-a-vertex form.
    const Vector3f dci_dCj = (bi - u * ci) / d;
    const Vector3f dci_dNi = (u - bi * ci) / li;
    const Vector3f dcj_dCi = (bj - a * cj) / d;
    const Vector3f dcj_dNj = (a - bj * cj) / lj;

    // Ci: vertex of lambda_i, a ray of lambda_j, one end of d.
    iso.grad[0] = u * (-kd) + (dci_dCj + dci_dNi) * (-ki) + dcj_dCi * kj;
    // Ni: lambda_i only.
    iso.grad[1] = dci_dNi * ki;
    // Cj: one end of d, a ray of lambda_i, vertex of lambda_j.
    iso.grad[2] = u * kd + dci_dCj * ki + (dcj_dCi + dcj_dNj) * (-kj);
    // Nj: lambda_j only.
    iso.grad[3] = dcj_dNj * kj;
    return iso;
}

void SpringNetwork::computeHydrogenBondForces()
{
    std::vector<Bond> & bonds = _hbBondScratch;
    bonds.clear();
    bonds.reserve(_hbDonorSlot.size());
    for (size_t i = 0; i + 1 < _hbDonorOffset.size(); ++i)
        for (size_t s = _hbDonorOffset[i]; s < _hbDonorOffset[i + 1]; ++s)
            if (_hbDonorSlot[s] >= 0)
                bonds.push_back({i, static_cast<size_t>(_hbDonorSlot[s]), getParticle(i).antecedentIndex(),
                                 getParticle(i).antecedentIndex2(),
                                 getParticle(static_cast<size_t>(_hbDonorSlot[s])).antecedentIndex(),
                                 getParticle(static_cast<size_t>(_hbDonorSlot[s])).antecedentIndex2(),
                                 getParticle(i).lobeMode(),
                                 getParticle(static_cast<size_t>(_hbDonorSlot[s])).lobeMode()});

    // TEN slots per bond: two antecedents on each side, the donor, the
    // acceptor, and the four atoms of the isostericity frame -- the two C1' and
    // the two glycosidic nitrogens. The angular weight is a product of two
    // factors, one per side, so its gradient reaches both sides' antecedents;
    // the isostericity factor is a function of four further atoms that are not
    // in the bond at all, so its gradient reaches those too.
    //
    // The frame indices are recorded per bond rather than re-derived in the
    // serial pass, because the factor decides for itself whether it applies and
    // the accumulation must agree with the force that was computed, not with a
    // second opinion about the geometry.
    _hydrogenBondForceScratch.resize(bonds.size() * 10);
    _hbPairEnergyScratch.resize(bonds.size());
    _hbIsoAtomScratch.assign(bonds.size(), {-1, -1, -1, -1});
    std::vector<float> & pairEnergyScratch = _hbPairEnergyScratch;
    std::vector<std::array<int, 4>> & isoAtomScratch = _hbIsoAtomScratch;

#ifdef OPENMP_SUPPORT
#pragma omp parallel for schedule(static)
#endif
    for (size_t k = 0; k < bonds.size(); ++k)
    {
        const Particle & pd = getParticle(bonds[k].donor);
        const Particle & pa = getParticle(bonds[k].acceptor);
        Vector3f v = pa.getPosition() - pd.getPosition();
        const float distance = v.norm();
        if (distance < 1e-6f)
        {
            for (size_t slot = 0; slot < 10; ++slot)
                _hydrogenBondForceScratch[10 * k + slot] = Vector3f();
            pairEnergyScratch[k] = 0.0f;
            continue;
        }
        const Vector3f vhat = v / distance;

        // Per PAIR, not per force field: a couple whose two ends name the same
        // group carries that group's well. See hydrogenBondParameters.
        const HydrogenBondParameters mp = hydrogenBondParameters(bonds[k].donor, bonds[k].acceptor);
        const float morse = _ff->computeHydrogenBondEnergy(distance, mp.welldepth, mp.equilibrium, mp.width);
        const float dmorse =
            _ff->computeHydrogenBondForceModule(distance, mp.welldepth, mp.equilibrium, mp.width);

        // A hydrogen bond is directional at BOTH ends. The donor's hydrogen
        // points somewhere, and so do the acceptor's lone pairs: measured on
        // ubiquitin's native helix bonds, the angle between C->O and the
        // direction of the donor is 25 degrees median and never past 30, so
        // the same cos^2 form describes it. Weighting only the donor side
        // overestimates every bond by the factor the acceptor term would have
        // applied -- about 0.82 on ideal geometry.
        //
        // Each side's direction comes from hydrogenBondSite, so the force, the
        // candidate ranking and the log cannot disagree about it.
        const HydrogenBondSite sd = hydrogenBondSite(pd, bonds[k].antecedent, bonds[k].antecedent2,
                                                     bonds[k].donorLobes, pd.lobeCos(), pd.lobeSin(), vhat);
        const HydrogenBondSite sa = hydrogenBondSite(pa, bonds[k].acceptorAntecedent,
                                                     bonds[k].acceptorAntecedent2, bonds[k].acceptorLobes,
                                                     pa.lobeCos(), pa.lobeSin(), -vhat);
        const bool hasD = sd.valid, hasA = sa.valid;
        const Vector3f dhat = sd.hhat, ahat = sa.hhat;

        const float cd = hasD ? dhat.dot(vhat) : 1.0f;
        const float ca = hasA ? ahat.dot(-vhat) : 1.0f;
        const float wd = hasD ? forcefield::hydrogen_bond_angular_factor(cd) : 1.0f;
        const float wa = hasA ? forcefield::hydrogen_bond_angular_factor(ca) : 1.0f;
        const float dwd = hasD ? forcefield::hydrogen_bond_angular_derivative(cd) : 0.0f;
        const float dwa = hasA ? forcefield::hydrogen_bond_angular_derivative(ca) : 0.0f;

        // The isostericity reduction, which is 1.0 and gradient-free unless the
        // term is on AND both ends name a glycosidic frame. Folded into `w`, so
        // it reaches the radial force, both angular forces and the energy by
        // the SAME arithmetic rather than by three separate multiplications
        // that could drift apart.
        const IsostericityFactor iso = isostericityFactor(pd, pa, true);
        isoAtomScratch[k] = {iso.atom[0], iso.atom[1], iso.atom[2], iso.atom[3]};
        const float w = wd * wa * iso.value;

        // Three sub-terms, each balanced on its OWN atoms rather than letting
        // one global "donor takes the rest" absorb everything. The acceptor
        // term acts on the DONOR through the same v that the donor term acts
        // on the acceptor through, and folding both into one balance puts that
        // reaction on the wrong atom with the wrong sign -- which is precisely
        // what the five-atom finite-difference test caught.
        //
        // computeHydrogenBondForceModule's own convention is "positive =
        // attractive, on the FIRST particle" -- here the donor, since v runs
        // donor -> acceptor.
        const float conv = static_cast<float>(forcefield::GLOBAL_SPRING_FORCE_CONVERT);
        Vector3f f_donor, f_acceptor, f_d1, f_d2, f_a1, f_a2;

        // The forces one side's angular factor puts on the ATOMS ITS DIRECTION IS
        // BUILT FROM -- the two antecedents. `towards` is the unit vector from
        // this side to its partner (vhat on the donor, -vhat on the acceptor),
        // `c` is hhat.towards and `k` the scalar the chain rule already carries.
        // The self and the partner are balanced by the caller.
        //
        // BISECTOR FORM. hhat = (e1 + e2)/|e1 + e2|, and with
        // t = towards - hhat c the force on antecedent i is the part of t
        // perpendicular to ei, scaled by k/(|e1+e2| li). e1.t is zero when there
        // is only one antecedent, which is why the same expression serves both.
        //
        // LOBE FORM. hhat = cos a e1 + sigma sin a shat, with shat either the
        // Gram-Schmidt of r = a2 - a1 against e1 (in plane) or e1 x r (out of
        // plane). For the in-plane form, writing
        //     ta = (towards - e1 (e1.towards)) / l1
        //     ts = (towards - shat (shat.towards)) / m
        //     z  = -[ (e1.r) ts + (ts.e1) r ]
        //     P(x) = x - e1 (e1.x)
        //     A = cos62 ta + sigma sin62 P(z)/l1
        //     B = sigma sin62 P(ts)
        // the force is k(A - B) on a1 and +kB on a2. With sin62 set to zero this
        // collapses to A = ta and B = 0, which is the single-antecedent bisector
        // case, so the two forms agree in that limit. Both the signs and the limit
        // are checked by finite differences, on two geometries of opposite sigma --
        // the algebra here went through a Gram-Schmidt projection and the sign of
        // the B term came out inverted on the first attempt.
        auto angular = [&](const HydrogenBondSite & st, const Vector3f & towards, float c, float k,
                           Vector3f & f1, Vector3f & f2) {
            f1 = Vector3f();
            f2 = Vector3f();
            if (!st.lobes)
            {
                const Vector3f t = towards - st.hhat * c;
                const float g = k / st.hlen;
                f1 = (t - st.e1 * st.e1.dot(t)) * (g / st.l1);
                if (st.l2 > 1e-6f)
                    f2 = (t - st.e2 * st.e2.dot(t)) * (g / st.l2);
                return;
            }
            const Vector3f ta = (towards - st.e1 * st.e1.dot(towards)) / st.l1;
            const Vector3f ts = (towards - st.shat * st.shat.dot(towards)) / st.m;
            const auto perp = [&](const Vector3f & x) { return x - st.e1 * st.e1.dot(x); };
            const float ss = st.sigma * st.lsin;
            Vector3f A, B;
            if (st.lobes == Particle::HBOND_LOBES_OUT_OF_PLANE)
            {
                // shat = normalise(e1 x r). d(e1 x r) = de1 x r + e1 x dr, and
                // ts.(de1 x r) = de1.(r x ts) while ts.(e1 x dr) = dr.(ts x e1).
                A = ta * st.lcos + perp(st.r ^ ts) * (ss / st.l1);
                B = (ts ^ st.e1) * ss;
            }
            else
            {
                // shat = normalise(r - e1 (e1.r)), the Gram-Schmidt.
                const Vector3f z = -(ts * st.e1.dot(st.r) + st.r * ts.dot(st.e1));
                A = ta * st.lcos + perp(z) * (ss / st.l1);
                B = perp(ts) * ss;
            }
            f1 = (A + B) * k;
            f2 = B * (-k);
        };

        // (A) radial, on the pair.
        const Vector3f radial = vhat * (-dmorse * w);
        f_acceptor += radial;
        f_donor -= radial;

        // (B) the donor's angular factor: explicit on its antecedents, its
        // v-dependence on the acceptor, the donor balancing the three.
        if (hasD && dwd != 0.0f)
        {
            angular(sd, vhat, cd, morse * wa * iso.value * dwd * conv, f_d1, f_d2);
            const Vector3f on_acceptor =
                (dhat - vhat * cd) * (-morse * wa * iso.value * dwd * conv / distance);
            f_acceptor += on_acceptor;
            f_donor -= (f_d1 + f_d2 + on_acceptor);
        }

        // (C) the acceptor's angular factor, the same expressions with the
        // roles swapped: its partner direction is -vhat and its v-dependence
        // lands on the DONOR, the acceptor balancing the three.
        if (hasA && dwa != 0.0f)
        {
            angular(sa, -vhat, ca, morse * wd * iso.value * dwa * conv, f_a1, f_a2);
            const Vector3f on_donor = (ahat + vhat * ca) * (-morse * wd * iso.value * dwa * conv / distance);
            f_donor += on_donor;
            f_acceptor -= (f_a1 + f_a2 + on_donor);
        }

        // (D) the isostericity factor's own gradient, entirely on the four frame
        // atoms. Nothing lands on the donor or the acceptor here and nothing
        // needs balancing: the factor does not depend on either of their
        // positions, so the couple it exerts is already internal to the frame.
        _hydrogenBondForceScratch[10 * k + 6] = Vector3f();
        _hydrogenBondForceScratch[10 * k + 7] = Vector3f();
        _hydrogenBondForceScratch[10 * k + 8] = Vector3f();
        _hydrogenBondForceScratch[10 * k + 9] = Vector3f();
        if (iso.applies)
        {
            const float kiso = -morse * wd * wa * conv;
            for (size_t f = 0; f < 4; ++f)
                _hydrogenBondForceScratch[10 * k + 6 + f] = iso.grad[f] * kiso;
        }

        _hydrogenBondForceScratch[10 * k + 0] = f_d1;
        _hydrogenBondForceScratch[10 * k + 1] = f_d2;
        _hydrogenBondForceScratch[10 * k + 2] = f_a1;
        _hydrogenBondForceScratch[10 * k + 3] = f_a2;
        _hydrogenBondForceScratch[10 * k + 4] = f_donor;
        _hydrogenBondForceScratch[10 * k + 5] = f_acceptor;
        pairEnergyScratch[k] = morse * w;
    }

    double hbond_energy = 0.0;
    for (size_t k = 0; k < bonds.size(); ++k)
    {
        if (bonds[k].antecedent >= 0)
            getParticle(static_cast<size_t>(bonds[k].antecedent)).addForce(_hydrogenBondForceScratch[10 * k + 0]);
        if (bonds[k].antecedent2 >= 0)
            getParticle(static_cast<size_t>(bonds[k].antecedent2)).addForce(_hydrogenBondForceScratch[10 * k + 1]);
        if (bonds[k].acceptorAntecedent >= 0)
            getParticle(static_cast<size_t>(bonds[k].acceptorAntecedent))
                .addForce(_hydrogenBondForceScratch[10 * k + 2]);
        if (bonds[k].acceptorAntecedent2 >= 0)
            getParticle(static_cast<size_t>(bonds[k].acceptorAntecedent2))
                .addForce(_hydrogenBondForceScratch[10 * k + 3]);
        getParticle(bonds[k].donor).addForce(_hydrogenBondForceScratch[10 * k + 4]);
        getParticle(bonds[k].acceptor).addForce(_hydrogenBondForceScratch[10 * k + 5]);
        // The frame. Each index is checked on its own: a bond whose factor did
        // not apply recorded -1 four times and adds nothing.
        for (size_t f = 0; f < 4; ++f)
            if (isoAtomScratch[k][f] >= 0)
                getParticle(static_cast<size_t>(isoAtomScratch[k][f]))
                    .addForce(_hydrogenBondForceScratch[10 * k + 6 + f]);
        hbond_energy += pairEnergyScratch[k];
    }

    _energies.hbond = static_cast<float>(hbond_energy);}

// Calculate forces that apply on dynamic particles.
void SpringNetwork::computeParticleForces()
{
    // Double, like every nonbonded total here: _applyNonbondedPairScratch below
    // hands these the one-add-per-pair pass, and the reason the width matters is
    // spelled out at its definition. What they SUM stays float -- the
    // per-particle energies, about 900 terms each, worth 0.3 kJ/mol on the whole
    // 70S -- and so do the reported _energies fields, which these are rounded
    // into once at the end of the step, for 6e-8 of relative error on a number
    // the log prints to two decimals.
    double electrostatic_energy = 0.0;
    double steric_energy = 0.0;
    double imp_energy = 0.0;
    double hydrophobic_energy = 0.0;
    double hbond_core_repulsion_energy = 0.0;

    _resizeNonbondedPairScratch();

#ifdef OPENMP_SUPPORT
// GUIDED, not static. The cost of one iteration here is the cost of walking
// that particle's neighbourhood, and that varies by an order of magnitude
// across a structure: a bead buried in a nucleosome core has many neighbours
// inside the 16 A Coulomb cutoff, one on a filament's surface has few. A static
// split hands every thread the same NUMBER of particles, so the thread that got
// the dense end finishes long after the others and they wait at the barrier for
// it.
//
// Measured, asymptotic throughput at 16 threads (median of the last three
// sample windows, so the startup and the structure's early relaxation are both
// out of it):
//
//   023.Nucleosome          46.6 -> 57.9 steps/s   +24.2 %
//   076.RecAFilament        15.0 -> 18.2 steps/s   +21.3 %
//   073.BondedStages       444.6 -> 469.5 steps/s   +5.6 %
//
// The gain tracks how uneven the neighbour counts are, which is why the dense
// examples get four times the benefit of the mesh-bonded one.
//
// Results are unchanged, and that is not an argument from the code: the five
// reported energies of those three examples are identical to the digit under
// both schedules and under 1, 4 and 16 threads. They have to be -- iteration i
// writes only particle i and the bucket _*PairScratch[i], and the sums that
// follow run in particle order precisely so the answer cannot depend on how the
// work was split.
#pragma omp parallel for schedule(guided)
#endif
    for (size_t i = 0; i < _dynamicparticules.size(); ++i)
    {
        Particle & p = getParticle(_dynamicparticules[i]);

        if (isAnyElectrostaticEnabled())
        {
            if (isElectrostaticCoulombEnabled() && p.isCharged() && _nsearch.electrostatic)
                p.addElectrostaticForce(_electrostaticPairScratch[i]);
            if (isElectrostaticFieldEnabled())
                p.addElectrostaticFieldForce();
        }

        if (isDensityGridEnabled())
            p.addDensityFieldForce();

        if (isStericEnabled())
            p.addStericForce(_stericPairScratch[i]);

        // Two paths on purpose. With the thermostat OFF this is the one this
        // code has always taken -- friction folded into the force, integrated
        // with everything else -- so every existing .msp keeps the trajectory
        // it had, to the bit. With the thermostat ON the friction moves to the
        // velocity update, where a bath has to act, and the two are no longer
        // the same arithmetic: the exact update damps the force it has just
        // added, this one does not. Both are legitimate splittings; only one
        // of them is what 45 validated example modes were measured against.
        if (isViscosityEnabled() && !isThermostatEnabled())
            p.applyViscosity(getViscosity());

        if (isIMPEnabled())
            p.addIMPForce();

        if (isHydrophobicityEnabled() && p.isHydrophobic() && _nsearch.hydrophobic)
            p.addHydrophobicityForce(_hydrophobicPairScratch[i]);

        if (isHydrogenBondEnabled() && (p.isDonor() || p.isAcceptor()) && _nsearch.hbond)
            p.addHydrogenBondCoreRepulsion(_hydrogenBondCoreRepulsionPairScratch[i]);

    }

    // Applies the deferred "other side" of each unique nonbonded pair
    // (Newton's third law) serially, since two threads may have deferred a
    // contribution to the same target particle. Must run before the force
    // read by rigid-body torque aggregation and setPreviousForce() below, and
    // before summing per-particle energies, since it feeds both.
    _applyNonbondedPairScratch(_stericPairScratch, steric_energy);
    _applyNonbondedPairScratch(_electrostaticPairScratch, electrostatic_energy);
    _applyNonbondedPairScratch(_hydrophobicPairScratch, hydrophobic_energy);
    _applyNonbondedPairScratch(_hydrogenBondCoreRepulsionPairScratch, hbond_core_repulsion_energy);

    // Sum per-particle energies in particle order to keep results reproducible
    // across OpenMP thread counts.
    for (const unsigned particle_id : _dynamicparticules)
    {
        const Particle & p = getParticle(particle_id);
        electrostatic_energy += p.getElectrostaticEnergy();
        steric_energy += p.getStericEnergy();
        imp_energy += p.getIMPEnergy();
        hydrophobic_energy += p.getHydrophobicityEnergy();
        hbond_core_repulsion_energy += p.getHydrogenBondCoreRepulsionEnergy();
    }

    // The probe is shared by every particle, therefore probe interactions must
    // not mutate it from an OpenMP loop. It is integrated exactly once per step.
    if (isProbeEnabled())
    {
        _probeparticule.resetForce();

        for (const unsigned particle_id : _dynamicparticules)
        {
            Particle & p = getParticle(particle_id);
            if (isProbeStericEnabled())
                steric_energy += p.addStericProbeForce(_probeparticule);
            if (isProbeElectrostaticEnabled())
                electrostatic_energy += p.addElectrostaticProbeForce(_probeparticule);
        }

        if (isProbeElectrostaticFieldEnabled())
        {
            const float previous_energy = _probeparticule.getElectrostaticEnergy();
            _probeparticule.addElectrostaticFieldForce();
            electrostatic_energy += _probeparticule.getElectrostaticEnergy() - previous_energy;
        }

        if (isViscosityEnabled())
            _probeparticule.applyViscosity(getViscosity());

        _probeparticule.IntegrateEuler(getTimeStep());
        _energies.kinetic += _probeparticule.getKineticEnergy();
        _syncProbeParticle();
    }

    // Rigid-body accumulators are shared between their particles. Aggregate
    // them serially after all per-particle forces are complete.
    for (const unsigned particle_id : _dynamicparticules)
    {
        Particle & p = getParticle(particle_id);
        if (isRigidBodyEnabled() && p.isRigid() && !isImpalaSamplingEnabled() && !isMonteCarloEnabled())
            rigidbody::RigidBody::computeParticleForceAndTorque(p);
        p.setPreviousForce();
    }

    _energies.electrostatic = static_cast<float>(electrostatic_energy);
    _energies.steric = static_cast<float>(steric_energy);
    _energies.imp = static_cast<float>(imp_energy);
    _energies.hydrophobic = static_cast<float>(hydrophobic_energy);
    // computeHydrogenBondForces() (called earlier in computeForces(), before
    // this method) already set _energies.hbond to the exclusive engaged-pair
    // energy -- add the always-on core-repulsion contribution on top rather
    // than overwrite it.
    _energies.hbond += static_cast<float>(hbond_core_repulsion_energy);
}

// Update the positions of the particles.
// Update global `_energies.kinetic` variable.
void SpringNetwork::updateParticlePositions()
{
    // Double: one add per dynamic particle, 280 000 of them on the 70S. The
    // OpenMP reduction clause below keeps its meaning at this width.
    double kinetic_energy_particle = 0.0;
    // Read once rather than per particle: they are the same for everybody, and
    // the noise is keyed on the particle's own index so two threads never draw
    // the same number.
    const bool thermostatting = isThermostatEnabled();
    const float viscosity = isViscosityEnabled() ? getViscosity() : 0.0f;
    const float boltzmanntemperature = getBoltzmannTemperature();
    _thermostatstep++;
#ifdef OPENMP_SUPPORT
#pragma omp parallel default(shared)
#endif
    {
#ifdef OPENMP_SUPPORT
#pragma omp for reduction(+ : kinetic_energy_particle) schedule(static)
#endif
        // i stays a signed int: MSVC only supports OpenMP 2.0, which requires
        // a signed loop counter for #pragma omp parallel for.
        for (int i = 0; i < (int)_dynamicparticules.size(); i++)
        {
            Particle & p = getParticle(_dynamicparticules[static_cast<size_t>(i)]);
            if (p.isRigid())
                rigidbody::RigidBody::integrateParticleVelocity(p, i, getTimeStep());
            else if (thermostatting)
                p.IntegrateEulerLangevin(getTimeStep(), viscosity, boltzmanntemperature,
                                         _thermostatstep,
                                         _dynamicparticules[static_cast<size_t>(i)], THERMOSTAT_SEED);
            else
                p.IntegrateEuler(getTimeStep());

            // Check if position exploses, if one of float is NaN
            float x = p.getPosition().getX();
            float y = p.getPosition().getY();
            float z = p.getPosition().getZ();
            if (!std::isfinite(x) || !std::isfinite(y) || !std::isfinite(z))
            {
                logging::die("Found non-finite position for particle %d.", p.getId());
            }

            kinetic_energy_particle += p.getKineticEnergy();
            p.resetForce();
        } // omp for loop
    }     // omp parallel
    _energies.kinetic += static_cast<float>(kinetic_energy_particle);

    // The spatial grids must follow particle motion. Rebuild them once here,
    // after all particle positions have been integrated for the current step.
    _markNeighborSearchesDirty();
    _updateNeighborSearches();
}

/// @brief Compute particles force and, if activated, springs forces.
void SpringNetwork::computeForces()
{
    if (isSpringEnabled())
    {
        computeSpringForces();
        computeDihedralForces();
    }
    // Outside the isSpringEnabled() guard, unlike every family above: a
    // hydrogen bond is not a spring of the network. It is re-assigned each
    // step from the current geometry (see _assignHydrogenBondPairs), so it
    // has its own switch and its own lifetime.
    if (isHydrogenBondEnabled())
    {
        _assignHydrogenBondPairs();
        computeHydrogenBondForces();
    }
    computeParticleForces();
}

// BAOAB (Leimkuhler & Matthews), the splitting that samples configurations
// correctly at a timestep where the naive one does not.
//
// Its shape is forced by the physics, not by taste: the closing half kick uses
// the force at the position the step ENDS at, so the force evaluation sits in
// the middle rather than at the top. It is still exactly ONE evaluation per
// step -- the force computed here serves the closing kick of this step and the
// opening kick of the next.
//
// idleRun() moves with it, which means an interactor and a written frame both
// see the position this step reports rather than the one it started from.
void SpringNetwork::computeStepBAOAB()
{
    _meanConstraintsDistances = 0.0;

    // B A O A, on the force left standing by the previous step. initRun() has
    // evaluated it for the first one.
    _baoabKickDriftBathDrift();

    idleRun();          // interactors, output, energies reset, step counter

    computeForces();    // at the position the drift just reached

    if (isConstraintEnabled())
        applyConstraints();
    if (isRigidBodyEnabled())
        rigidbody::RigidBodiesManager::SolveRigidBodiesDynamic();

    _baoabFinalKick();

    // Same place in the step as the ordinary path's, and it has to be repeated
    // here: computeStep() hands over to this function and RETURNS, so a call
    // added only there never runs under a thermostat. Which is the one case
    // that matters -- a bond forms because something is warm enough to bring
    // its two ends together, and a thermostat is how that is asked for.
    _reaction.update(*this, static_cast<unsigned>(_nbiter));

    if (isInsertionVectorEnabled())
        _updateInsertionVector();
}

void SpringNetwork::_baoabKickDriftBathDrift()
{
    const float viscosity = isViscosityEnabled() ? getViscosity() : 0.0f;
    const float boltzmanntemperature = getBoltzmannTemperature();
    _thermostatstep++;

#ifdef OPENMP_SUPPORT
#pragma omp parallel for schedule(static)
#endif
    for (int i = 0; i < (int)_dynamicparticules.size(); i++)
    {
        Particle & p = getParticle(_dynamicparticules[static_cast<size_t>(i)]);
        if (p.isRigid())
            continue;   // the rigid-body solver owns these
        p.baoabKickDriftBathDrift(getTimeStep(), viscosity, boltzmanntemperature, _thermostatstep,
                                  _dynamicparticules[static_cast<size_t>(i)], THERMOSTAT_SEED);
    }

    // The grids have to follow the motion before the force is evaluated on it.
    _markNeighborSearchesDirty();
    _updateNeighborSearches();
}

void SpringNetwork::_baoabFinalKick()
{
    double kinetic_energy_particle = 0.0;
#ifdef OPENMP_SUPPORT
#pragma omp parallel for reduction(+ : kinetic_energy_particle) schedule(static)
#endif
    for (int i = 0; i < (int)_dynamicparticules.size(); i++)
    {
        Particle & p = getParticle(_dynamicparticules[static_cast<size_t>(i)]);
        if (p.isRigid())
            continue;
        p.baoabFinalKick(getTimeStep());

        const float x = p.getPosition().getX();
        const float y = p.getPosition().getY();
        const float z = p.getPosition().getZ();
        if (!std::isfinite(x) || !std::isfinite(y) || !std::isfinite(z))
            logging::die("Found non-finite position for particle %d.", p.getId());

        kinetic_energy_particle += p.getKineticEnergy();
    }
    _energies.kinetic += static_cast<float>(kinetic_energy_particle);
}

void SpringNetwork::computeStep()
{
    if (isThermostatEnabled())
    {
        computeStepBAOAB();
        return;
    }

    idleRun();
    _meanConstraintsDistances = 0.0;

    computeForces();

    if (isConstraintEnabled())
        applyConstraints();

    if (isRigidBodyEnabled())
        rigidbody::RigidBodiesManager::SolveRigidBodiesDynamic();

    updateParticlePositions();

    // On the MOVED positions, and after the forces: a spring created here is
    // born at the length it already has, so it applies no force until the next
    // step evaluates it.
    _reaction.update(*this, static_cast<unsigned>(_nbiter));

    if (isInsertionVectorEnabled())
        _updateInsertionVector();
}

void SpringNetwork::run()
{
    initRun();

#ifdef MDDRIVER_SUPPORT
    // getInteractorInstance returns null when no interactor of that type was
    // registered, which is every caller that drives a SpringNetwork directly
    // rather than through biospring-cli -- the OpenCL parity tests, for one.
    // Dereferencing it unconditionally segfaulted all of them as soon as
    // MDDriver support was compiled in, and only then, which is why it went
    // unnoticed: the builds those tests were written against had it off.
    // The wait belongs with the announcement: it exists to let the server
    // finish opening its port, and there is no port without an interactor.
    if (interactor::InteractorMDDriver * interactormddriver =
            getInteractorInstance<interactor::InteractorMDDriver>())
    {
        std::this_thread::sleep_for(std::chrono::milliseconds(100));
        logging::info("    MDDriver parameters:");
        logging::info("      port: %d is open for connection.", interactormddriver->getPort());
    }
#endif

    if (isRigidBodyEnabled())
    {
        // Set all structure to rigid.
        rigidbody::RigidBodiesManager::InitRigidBodies(this, getDynamicParticles());

        // If write csv and automatic sampling enabled, do not write relative 
        // to the option csvsampling.frequency (set to a big number)
        // The information will be written at the end of every protein rotation
        // around the insertion vector axis
        if (isImpalaSamplingEnabled() && _config.csvsample.enable)
            _config.csvsample.frequency = 1000000;
    }

    while (!isEnd())
    {
        computeStep();
        if (_isTimeToLogData())
        {
            _updateFrameRate();
            _displayFrameData();
        }
    }

    // Stop measuring time and calculate the elapsed time.
    _profiler["main"].stop();
    float elapsed = _profiler["main"].elapsed_seconds();
    logging::info("Total time measured: %5.2f seconds.", elapsed);
    logging::info("Average framerate: %5.2f sec-1.", getMaxIteration() / elapsed);

    endRun();
}

void SpringNetwork::initRun()
{
    // Starts measuring time.
    _profiler["main"].start();
    _profiler["samplerate"].start();

    _nbiter = 0;

    for (Interactor* interactor : getInteractors()) 
    {
        if (interactor != nullptr)
        {
            interactor->startInteractionThread();
        }
    }

    // BAOAB opens each step with a half kick on the force left standing by the
    // previous one. The first step has no previous one, so the force at the
    // starting structure is evaluated here. Without it the first half step
    // would kick on zero and the trajectory would start half a step behind.
    if (isThermostatEnabled())
    {
        _updateNeighborSearches();
        computeForces();
    }
}

void SpringNetwork::endRun()
{
    _reportNeighborRebuilds();

    for (Interactor* interactor : getInteractors())
    {
        if (interactor != nullptr)
            interactor->stopInteractionThread();
    }
    for (Interactor* interactor : getInteractors())
    {
        if (interactor != nullptr)
            interactor->waitForInteractionThread();
    }
}

void SpringNetwork::idleRun()
{
    while (_pause)
        std::this_thread::sleep_for(std::chrono::milliseconds(10));

    for (Interactor* interactor : getInteractors()) 
    {
        if (interactor != nullptr)
        {
            interactor->syncSystemStateData();
        }
    }

    _writeNextStep();

    _resetEnergies();

    _nbiter++;

    if (_hasReachedEndOfRun())
        setEnd(true);
}

void SpringNetwork::_updateFrameRate()
{
    _framerate = getSampleRate() / _profiler["samplerate"].elapsed_seconds();
    _profiler["samplerate"].reset();
}

void SpringNetwork::_displayFrameData()
{
    logging::info("Step: %5d", _nbiter);
    logging::info("Framerate: %5.2f", _framerate);
    logging::info("Kinetic energy: %5.2f kJ.mol-1", _energies.kinetic);
    logging::info("Temperature: %5.1f K over %zu integrated particles", getInstantaneousTemperature(),
                  _dynamicparticules.size());
    if (isSpringEnabled())
    {
        logging::info("Spring energy: %5.2f kJ.mol-1", _energies.spring);
        logging::info("Dihedral energy: %5.2f kJ.mol-1", _energies.dihedral);
    }
    if (isAnyElectrostaticEnabled())
        logging::info("Electrostatic energy: %5.2f kJ.mol-1", _energies.electrostatic);
    if (isStericEnabled())
        logging::info("Steric energy: %5.2f kJ.mol-1", _energies.steric);
    if (isIMPEnabled())
        logging::info("IMP energy: %5.2f kJ.mol-1", _energies.imp);
    if (isHydrophobicityEnabled())
        logging::info("Hydrophobic energy: %5.2f kJ.mol-1", _energies.hydrophobic);
    if (isHydrogenBondEnabled())
    {
        const std::array<size_t, 4> census = getHydrogenBondPairCensus();
        logging::info("Hydrogen bond energy: %5.2f kJ.mol-1 over %zu bond(s); residue pairs holding "
                      "1/2/3/4+ bonds: %zu/%zu/%zu/%zu",
                      _energies.hbond, getHydrogenBondCount(), census[0], census[1], census[2], census[3]);
        if (!_config.hbond.log.empty())
            dumpHydrogenBonds(_config.hbond.log, _nbiter);
    }
    if (isReactionEnabled())
    {
        // The two thresholds, beside what the structure is actually offering:
        // a run that forms nothing has to be able to say WHICH of the two it is
        // failing, and a bond count of zero says neither.
        logging::info("Peptide bonds formed: %u; closest candidate %5.2f A (forms below %5.2f), best angular "
                      "weight %5.3f (needs %5.3f)",
                      _reaction.getNumberOfBonds(), _reaction.getClosestApproach(), _reaction.getDistanceCriterion(),
                      _reaction.getBestWeight(), _reaction.getWeightCriterion());
    }
    if (isInsertionVectorEnabled())
    {
        logging::info("Insertion angle: %5.2lf °", _insertionVector->getAngle());
        logging::info("Roll angle: %5.2lf °", _insertionVector->getRollAngle());
        logging::info("Insertion depth: %5.2lf.", _insertionVector->getInsertionDepth());
    }
    if (isConstraintEnabled())
        logging::info("Constraints mean distance: %5.2f A", _meanConstraintsDistances);
#ifdef FREESASA_SUPPORT
    // Only when a FreeSASA interactor was actually registered. Printed
    // unconditionally it reported 0 on every run that has none, and on the
    // runs that do have one but are not dynamic it reports a figure computed
    // once at setup -- so say which, rather than letting a frozen number look
    // like a live measurement.
    if (getInteractorInstance<interactor::InteractorFreeSASA>())
        logging::info("Total SASA (%s): %5.2lf A2",
                      _freesasaState.isDynamic ? "updated" : "computed once at setup",
                      _freesasaState.sasaTotal);
#endif

}

// _nbiter stays a signed int: it is compared against getMaxIteration()
// (config's simulation.nbsteps, whose -1 means "infinite run"), and logged
// with %d in several places. Cast explicitly here (always >= 0 in practice,
// only incremented from 0).
void SpringNetwork::_writeNextStep() { _trajectories.write_step(static_cast<size_t>(_nbiter)); }

void SpringNetwork::writeNextStepNow() { _trajectories.write_step(); }

std::vector<Particle>::const_reference SpringNetwork::getParticleFromId(unsigned id) const
{
    for (unsigned i = 0; i < _particles.size(); i++)
    {
        if (_particles[i].getId() == static_cast<int>(id))
            return _particles[i];
    }
    throw std::out_of_range("SpringNetwork::getParticleFromId: Particle id not found.");
}

std::vector<Particle>::reference SpringNetwork::getParticleFromId(unsigned id)
{
    for (unsigned i = 0; i < _particles.size(); i++)
    {
        if (_particles[i].getId() == static_cast<int>(id))
            return _particles[i];
    }
    throw std::out_of_range("SpringNetwork::getParticleFromId: Particle id not found.");
}

void SpringNetwork::getParticlePosition(unsigned i, float position[3]) const
{
    const Particle & p = getParticle(i);
    position[0] = p.getX();
    position[1] = p.getY();
    position[2] = p.getZ();
}

void SpringNetwork::setForce(unsigned i, float force[3])
{
    Vector3f f(force[0], force[1], force[2]);
    getParticle(i).addForce(f);
}

// =====================================================================================
//
// Modification Methods.
//
// Should be used only to convert `Topology` to `SpringNetwork`.
//
// =====================================================================================

void SpringNetwork::addSpring(unsigned id1, unsigned id2, float equilibrium, float stiffness)
{
    if (id1 >= _particles.size() || id2 >= _particles.size())
        throw std::out_of_range("SpringNetwork::addSpring: particle index out of range");
    if (id1 == id2)
        throw std::invalid_argument("SpringNetwork::addSpring: a spring requires two distinct particles");

    // If the spring does not already exist.
    if (!_particles[id1].isInSpringNeighbors(id2))
    {
        // setup() may add one probe particle after springs have been created.
        // Reserve that slot before references to particles are stored in Spring.
        if (_springs.empty() && _particles.capacity() == _particles.size())
            _particles.reserve(_particles.size() + 1);

        Spring * old_storage = _springs.data();
        Particle & p1 = _particles[id1];
        Particle & p2 = _particles[id2];
        _springs.emplace_back(p1, p2, equilibrium, stiffness);
        _springs.back().setId(static_cast<unsigned>(_springs.size() - 1));

        if (old_storage != _springs.data())
            _rebuildSpringNeighbors();
        else
        {
            p1.addToSpringNeighbors(id2, &_springs.back());
            p2.addToSpringNeighbors(id1, &_springs.back());
        }

        if (p1.isStatic() && p2.isStatic())
            addStaticSpring(_springs.back().getId());
        else
            addDynamicSpring(_springs.back().getId());
    }
}

void SpringNetwork::releaseSpring(unsigned id)
{
    if (id >= _springs.size() || _releasedsprings.count(id))
        return;
    Spring & spring = _springs[id];
    spring.setStiffness(0.0f);
    const unsigned i = static_cast<unsigned>(spring.getParticle1().getId());
    const unsigned j = static_cast<unsigned>(spring.getParticle2().getId());
    // Only when no OTHER spring holds the same pair: two rigid-body groups
    // legitimately overlap on a pair (the _PHI/_PSI overlap is the documented
    // case), and dropping the exclusion because one of them broke would let a
    // pair that is still bonded start repelling itself.
    bool held = false;
    for (unsigned k = 0; k < _springs.size(); ++k)
    {
        if (k == id || _releasedsprings.count(k))
            continue;
        const unsigned a = static_cast<unsigned>(_springs[k].getParticle1().getId());
        const unsigned b = static_cast<unsigned>(_springs[k].getParticle2().getId());
        if ((a == i && b == j) || (a == j && b == i))
        {
            held = true;
            break;
        }
    }
    if (!held)
    {
        _particles[i].removeSpringNeighbor(j);
        _particles[j].removeSpringNeighbor(i);
    }
    _releasedsprings.insert(id);
    removeDynamicSpring(id);
    removeStaticSpring(id);
}

void SpringNetwork::updateSpringState(unsigned id, bool isStatic) {
    if (isStatic) {
        removeDynamicSpring(id);
        addStaticSpring(id);
    } else {
        removeStaticSpring(id);
        addDynamicSpring(id);
    }
}

void SpringNetwork::addParticle(const Particle & source)
{
    if (!_springs.empty())
        throw std::logic_error("SpringNetwork::addParticle: particles must be added before springs");

    Particle p = Particle(source);
    p.setSpringNetwork(this);
    // Particle::getId()/setId() stay signed (used as an "unassigned" sentinel
    // for the probe particle, see isProbeParticle()), so cast explicitly at
    // this array-index assignment and below where it's consumed as an
    // unsigned index (always >= 0 once assigned here).
    p.setId(static_cast<int>(_particles.size()));

    p.setInternalStructId(_structid);

    if (p.isStatic())
        addStaticParticle(static_cast<unsigned>(p.getId()));
    else
        addDynamicParticle(static_cast<unsigned>(p.getId()));

    if (p.isCharged())
        _chargedparticules.push_back(static_cast<unsigned>(p.getId()));

    if (p.isHydrophobic())
        _hydrophobicparticules.push_back(static_cast<unsigned>(p.getId()));

    _particles.push_back(p);
    _initparticles.push_back(p);
    _markNeighborSearchesDirty();
}

// AMBER's own V(phi), applied as a couple.
//
// V(phi) = sum_n V_n * (1 + cos(n*phi - gamma_n)), so the torque about the axis
// is -dV/dphi = sum_n n*V_n*sin(n*phi - gamma_n). A rigid side answers to that
// axial torque and to nothing else, which is why handing it to one atom per
// side is exact here rather than a distribution choice: the mesh has already
// removed every other freedom. The reaction on the two axis atoms is left to
// the same closed-form pass that serves the rings.
float SpringNetwork::computeTorsionForces()
{
    if (_torsions.empty())
        return 0.0f;

    const bool enabled[DIHEDRAL_FAMILY_COUNT] = {
        isDihedralPhiEnabled(),        isDihedralPsiEnabled(),           isDihedralOmegaEnabled(),
        isDihedralChiEnabled(),        isDihedralPlanarityEnabled(),     isDihedralNucleicBackboneEnabled(),
        isDihedralNucleicChiEnabled(), isDihedralNucleicSugarEnabled()};

    // Per family, and this is the only way to weigh the torsion term against
    // the rest of the model. `spring.scale` cannot do it: the torsion reads it,
    // but so does every rigid-body spring, so turning the torsions down turns
    // the mesh that holds bonds and angles down with them.
    //
    // The parameter already existed and was already accepted -- EnergySetting
    // carries a scale and every dihedral family is one, so `dihedralphi.scale`
    // parsed, printed in the configuration dump, and changed nothing at all.
    //
    // It is worth having because the two terms disagree about a helix. Measured
    // on a 34-residue beta-alpha-beta motif at 50 K, backbone hydrogen bonds
    // held out of 21: mesh alone 9, mesh + torsions 9, mesh + dynamic hbond 21,
    // all three together 15. The torsion term pulls phi/psi towards AMBER's own
    // minima, which are not the helical ones, and a hydrogen bond strong enough
    // to win that argument has to be worth -38 kJ/mol, which no backbone
    // hydrogen bond is.
    float familyscale[DIHEDRAL_FAMILY_COUNT];
    getDihedralFamilyScales(familyscale);

    const float PI = static_cast<float>(M_PI);
    const float unit = _ff->getSpringScale() * static_cast<float>(forcefield::GLOBAL_SPRING_FORCE_CONVERT);
    // Double, like the other totals: one add per torsion, and the all-atom 70S
    // carries hundreds of thousands of them. See _applyNonbondedPairScratch.
    double energy = 0.0;

    for (const Torsion & t : _torsions)
    {
        if (!enabled[t.family])
            continue;

        Particle & p1 = getParticle(t.atoms[0]);
        Particle & p2 = getParticle(t.atoms[1]);
        Particle & p3 = getParticle(t.atoms[2]);
        Particle & p4 = getParticle(t.atoms[3]);

        const Vector3f b1 = p2.getPosition() - p1.getPosition();
        const Vector3f b2 = p3.getPosition() - p2.getPosition();
        const Vector3f b3 = p4.getPosition() - p3.getPosition();

        const Vector3f n1 = b1 ^ b2;
        const Vector3f n2 = b2 ^ b3;
        const float n1sq = n1.dot(n1);
        const float n2sq = n2.dot(n2);
        const float b2len = b2.norm();
        if (n1sq < 1e-12f || n2sq < 1e-12f || b2len < 1e-6f)
            continue; // three atoms in line: the dihedral is not defined

        const float phi = std::atan2(b2len * b1.dot(n2), n1.dot(n2));

        // One atan2, one index, two lerps: the harmonics were summed once,
        // offline, and the table holds both what the energy is worth and how
        // hard it pulls.
        const TorsionTable & tab = _torsiontables[t.table];
        const int b = biospring_torsion_bin(phi, PI, static_cast<int>(tab.bins));
        const float f = biospring_torsion_fraction(phi, PI, static_cast<int>(tab.bins));
        const float fs = familyscale[t.family];
        energy += fs * (tab.energy[b] + f * (tab.energy[b + 1] - tab.energy[b]));
        const float torque = fs * (tab.torque[b] + f * (tab.torque[b + 1] - tab.torque[b]));
        if (torque == 0.0f)
            continue;

        // The exact gradient of phi, on all four atoms. A couple on the two
        // outer ones carries the same AXIAL torque and would be exact if the
        // two sides were rigid -- the mesh at 500 kJ.mol-1.A-2 is not, and the
        // difference measurably displaced the backbone by 3 degrees. This
        // costs a handful of cross products, needs no reaction on the axis and
        // conserves momentum by construction: the four forces sum to zero
        // identically, since F2 and F3 are built from F1 and F4.
        const float scale = unit * torque;
        const Vector3f F1 = n1 * biospring_torsion_k1(scale, b2len, n1sq);
        const Vector3f F4 = n2 * biospring_torsion_k4(scale, b2len, n2sq);
        const float b2lensq = b2len * b2len;
        const float c1 = biospring_torsion_c(b1.dot(b2), b2lensq);
        const float c3 = biospring_torsion_c(b3.dot(b2), b2lensq);
        // Signs matter here and are not guessable: the decomposition is written
        // in terms of r_ij = r_i - r_j and r_kl = r_k - r_l, which are the
        // NEGATIVES of b1 and b3 as spelled above. Checked against a finite
        // difference of phi itself -- 2.7e-10 -- after the other sign
        // convention passed the sum-to-zero test while being wrong by 5 rad/A.
        const Vector3f F2 = F1 * (-(c1 + 1.0f)) + F4 * c3;
        const Vector3f F3 = F1 * c1 - F4 * (c3 + 1.0f);

        p1.addForce(F1);
        p2.addForce(F2);
        p3.addForce(F3);
        p4.addForce(F4);
    }
    return static_cast<float>(energy);
}

void SpringNetwork::updateParticleState(unsigned id, bool isStatic) {
    if (isStatic) {
        removeDynamicParticle(id);
        addStaticParticle(id);
    } else {
        removeStaticParticle(id);
        addDynamicParticle(id);
    }
    _particles[id].setStatic(isStatic);
}

void SpringNetwork::clear()
{
    _initparticles.clear();
    _particles.clear();
    _staticparticules.clear();
    _dynamicparticules.clear();
    _chargedparticules.clear();
    _hydrophobicparticules.clear();
    _springs.clear();
    _staticsprings.clear();
    _dynamicsprings.clear();
    _springForceScratch.clear();
    _nsearch.steric.reset();
    _nsearch.electrostatic.reset();
    _nsearch.hydrophobic.reset();
    _nsearch.hbond.reset();
    _hbDonorSlot.clear();
    _hbDonorOffset.clear();
    _hbAcceptorSlot.clear();
    _hbAcceptorOffset.clear();
    _neighborSearchesDirty = false;
    _insertionVector.reset();
    _probeparticule = Particle();
}

// TODO: implement this function in `Topology`
// int SpringNetwork::removeSpringsBetweenSelections(std::vector<int> sel1, std::vector<int> sel2)
// {
//     int nbRemove = 0;
//     for (vector<int>::iterator it1 = sel1.begin(); it1 != sel1.end(); it1++)
//     {
//         for (vector<int>::iterator it2 = sel2.begin(); it2 != sel2.end(); it2++)
//         {
//             Spring * s = getSpringFromParticlesIds(*it1, *it2);
//             if (s)
//             {
//                 if (s->getParticle1().getId() == *it1)
//                     s->getParticle1().removeSpringNeighbor(*it2);
//                 else
//                     s->getParticle2().removeSpringNeighbor(*it2);

//                 if (s->getParticle1().getId() == *it2)
//                     s->getParticle1().removeSpringNeighbor(*it1);
//                 else
//                     s->getParticle2().removeSpringNeighbor(*it1);
//                 _springs.erase(std::find(_springs.begin(), _springs.end(), s));
//                 nbRemove++;
//             }
//         }
//     }

//     return nbRemove;
// }

// =====================================================================================

void SpringNetwork::setInsertionVector(unsigned aa1, unsigned aa2)
{
    try
    {
        getParticleFromId(aa1);
        getParticleFromId(aa2);
    }
    catch (const std::out_of_range & e)
    {
        logging::die("Insertion vector could not be initialized. One or both of the pair of particles "
                     "defining the insertion vector have an invalid identifier.");
    }

    //   Check that the two elements of the vector are identical
    if (aa1 == aa2)
    {
        logging::warning("The two values defining the insertion vector are identical: %zu and %zu",
                         aa1, aa2);
    }

    _insertionVector =
        std::make_unique<InsertionVector>(*this, getParticleFromId(aa1), getParticleFromId(aa2));
    
    const Particle p1 = _insertionVector->getParticle(0);
    const Particle p2 = _insertionVector->getParticle(1);
    logging::info("Insertion vector set between %s%d:%s and %s%d:%s",
        p1.getResName().c_str(), p1.getResId(), p1.getName().c_str(),
        p2.getResName().c_str(), p2.getResId(), p2.getName().c_str());
}

void SpringNetwork::applyConstraints()
{
    if (_constraints.empty())
    {
        _meanConstraintsDistances = 0.0f;
        return;
    }

    float sumDistances = 0.0;
    for (unsigned i = 0; i < _constraints.size(); i++)
    {
        _constraints[i]->apply();
        sumDistances += _constraints[i]->getDistance();
    }
    _meanConstraintsDistances = sumDistances / _constraints.size();
}

void SpringNetwork::clearParticles(void) { clear(); }

// =====================================================================================
//
// Setup methods
//
// =====================================================================================

void SpringNetwork::setup(const configuration::Configuration & conf)
{
    _config = conf;

    _setupForceField();
    // After the force field: the perception reads each particle's MASS.
    _setupScale14();
    _setupProbe();
    _setupSteric();
    _setupElectrostatic();
    _setupHydrophobic();
    _setupHydrogenBond();
    // After the hydrogen bond term, whose out-of-plane lobe sites are what
    // brings a nucleophile into the attack conformation this then acts on.
    _reaction.setup(*this, conf.reaction);
    _setupMembranes();
    _setupDensityGrid();
    _setupInsertionVector();
    _setupTrajectories();
    // After everything else: it converts particles and adds springs, so it
    // needs the network whole and the configuration already stored.
    _neighborSearchesDirty = false;
    // _setupConstraints();
    // _setupSelections();
}

// Picks the cell width, in A, from the stencil radius the longest-reaching term
// should walk -- and from nothing else.
//
// WHY NOTHING ELSE, AND PARTICULARLY NOT A DENSITY. The obvious model is to
// price a width at "volume searched x particles per A3, plus what the cells
// cost to visit", and that is what this did. It does not work here, because
// BioSpring has no solvent: a structure is a molecule in vacuum, so there is no
// density to speak of. 76% of the capsid's bounding box is empty and so is 74%
// of the nucleosome's, and a fit of the cell-visit cost against measured times
// came out a factor of 4 apart on the CPU between the two, and a factor of 7 on
// the device. A number that moves by 7x between two examples is not a constant.
//
// What IS stable is the stencil radius. Measured on those same two examples --
// 25069 beads at 0.0175 A-3 with cutoffs of 9 and 16 A, and 37200 beads at
// 0.0015 A-3, twelve times sparser, with cutoffs of 5 and 16 A -- the best width
// is the one that puts the longest term at a radius of 2 cells on the CPU and 3
// on the device, in both cases, to within 1% of the measured optimum. It is a
// dimensionless quantity, which is why it survives the change of system where
// an energy per unit volume does not.
//
// Among the widths that give the longest term exactly that radius, the one that
// walks the fewest cells in total. That is what separates 9 A from 8 A on the
// nucleosome: both put the 16 A coulomb at two cells, but 9 A also puts the 9 A
// steric term at one, 27 cells against 125, and it measured 5% faster.

void SpringNetwork::_setupSteric()
{
    if (isStericEnabled())
    {
        if (getStericCutoff() < 1e-6)
            throw std::runtime_error("Steric cutoff must be > 0");
        _nsearch.steric = make_nsearch(_particles, getStericCutoff(), getNeighborSkin(), getCellWidthFor(getStericCutoff()));
        _excludeProbeFromNeighborSearch(*_nsearch.steric);
    }
}

void SpringNetwork::_setupHydrophobic()
{
    if (isHydrophobicityEnabled())
    {
        if (getHydrophobicCutoff() < 1e-6)
            throw std::runtime_error("Hydrophobic cutoff must be > 0");
        const std::vector<size_t> hydrophobic_particles = _hydrophobicParticleIndexes();
        if (!hydrophobic_particles.empty())
        {
            _nsearch.hydrophobic =
                make_nsearch(_particles, getHydrophobicCutoff(), hydrophobic_particles, getNeighborSkin(), getCellWidthFor(getHydrophobicCutoff()));
            _excludeProbeFromNeighborSearch(*_nsearch.hydrophobic);
        }
    }
}

void SpringNetwork::_setupHydrogenBond()
{
    // The thermostat's friction IS viscosity.value. Asking for one without the
    // other is asking a solvent to kick without dragging, which holds no
    // temperature at all -- the velocity decay would be 1, the kick would come
    // out of sqrt(1 - 1) = 0, and the run would silently be the unthermostatted
    // one. Better to say so than to let someone report a temperature they
    // never had.
    if (isThermostatEnabled() && !isViscosityEnabled())
        logging::die("thermostat.enable needs viscosity.enable: the thermostat's friction is viscosity.value, "
                     "and without it there is nothing for the random kicks to balance.");
    if (isThermostatEnabled() && getTemperature() <= 0.0f)
        logging::die("thermostat.temperature must be > 0 K when the thermostat is enabled "
                     "(use thermostat.enable = 0 for a pure viscous brake).");
    if (isThermostatEnabled())
        logging::info("Langevin thermostat: %.1f K, friction %.4g Da.fs-1.", getTemperature(), getViscosity());

    if (isHydrogenBondEnabled())
    {
        if (getHydrogenBondCutoff() < 1e-6)
            throw std::runtime_error("Hydrogen bond cutoff must be > 0");
        // One grid for the term, holding donors AND acceptors together; both
        // query it and filter candidates by role themselves (see
        // _assignHydrogenBondPairs), rather than pre-splitting them into two.
        // Its cells are the size of its own search radius, like every other
        // term's -- see getCellWidthFor.
        const std::vector<size_t> & donor_acceptor_particles = _donorAcceptorParticleIndexes();
        if (!donor_acceptor_particles.empty())
        {
            _nsearch.hbond =
                make_nsearch(_particles, getHydrogenBondCutoff(), donor_acceptor_particles, getNeighborSkin(),
                             getCellWidthFor(getHydrogenBondCutoff()));
            _excludeProbeFromNeighborSearch(*_nsearch.hbond);
        }

        // Every particle starts unbonded; bonds are matched dynamically as
        // the simulation runs (see _assignHydrogenBondPairs). One slot per
        // donatable hydrogen and one per lone pair, laid out CSR so a
        // particle's slots are contiguous.
        const size_t n = _particles.size();
        _hbDonorOffset.assign(n + 1, 0);
        _hbAcceptorOffset.assign(n + 1, 0);
        for (size_t i = 0; i < n; ++i)
        {
            _hbDonorOffset[i + 1] = _hbDonorOffset[i] + _particles[i].donorCapacity();
            _hbAcceptorOffset[i + 1] = _hbAcceptorOffset[i] + _particles[i].acceptorCapacity();
        }
        _hbDonorSlot.assign(_hbDonorOffset[n], -1);
        _hbAcceptorSlot.assign(_hbAcceptorOffset[n], -1);

        logging::info("Hydrogen bond slots: %zu donor, %zu acceptor.", _hbDonorSlot.size(), _hbAcceptorSlot.size());

        // How many candidate pairs a SPRING has already pre-empted.
        //
        // The assignment refuses any pair its two atoms are sprung by, and that
        // is right -- a spring and a bond on the same pair would count one
        // interaction twice. But it was silent, and silence cost a great deal:
        // a 70S assembled with `mergespn --cutoff 7.0` carried 1780 springs
        // across its own base-edge atoms, at the merge's default stiffness of
        // 1.0 against 650 for the all-atom mesh. Removing all of them moved the
        // spring energy from 40.03 to 40.07 kJ/mol -- they held nothing -- and
        // took the real base pairs held from 16 of 49 to 48 of 49.
        //
        // Mechanically invisible, functionally decisive, and reported by
        // nothing: the spring energy looked normal and the bond count looked
        // plausible. One line here would have said it immediately.
        // isSpringEnabled, because the assignment's refusal is gated on it: with
        // the spring term off no pair is pre-empted, so there is nothing to
        // report and nothing to hand over.
        if (_nsearch.hbond && isSpringEnabled())
        {
            // The springs to hand over, collected before any of them is
            // released: releaseSpring edits the spring-neighbour maps this walk
            // reads, so the two passes are kept apart.
            std::vector<unsigned> preempting;
            size_t preempted = 0;
            for (const size_t i : donor_acceptor_particles)
            {
                const Particle & p = getParticle(i);
                _nsearch.hbond->for_each_neighbor(i, [&](size_t j) {
                    if (j <= i || isProbeParticle(j))
                        return;
                    const Particle & q = getParticle(j);
                    if (p.getResId() == q.getResId() && p.getChainName() == q.getChainName())
                        return;
                    if (!((p.isDonor() && q.isAcceptor()) || (q.isDonor() && p.isAcceptor())))
                        return;
                    const float d = Particle::distance(p, q);
                    if (d >= getHydrogenBondCutoff() || !p.isInSpringNeighbors(static_cast<unsigned>(q.getId())))
                        return;
                    // Only a pair the term would actually have HELD.
                    //
                    // Declining a sprung pair is a defect when the term would
                    // have bonded it and correct when it would not, and the
                    // count is useless if it mixes the two. It did: on a 70S
                    // whose uL1 interface is all-atom it reported 39 pairs that
                    // were every one of them a backbone N(i) with the carbonyl
                    // O(i-1), two bonds apart across the carbonyl carbon, held
                    // at 2.23 to 2.36 A by the rigid-body mesh. The Morse is
                    // REPULSIVE there -- +15.5 kJ/mol at 2.25 A against -16.7
                    // at its 2.9 A minimum -- so the term was never going to
                    // bond them and the spring pre-empted nothing.
                    //
                    // The test is the term's own well, not a list of cases to
                    // excuse: a negative energy means a bond was on offer. It
                    // needs no threshold of its own and it cannot drift from
                    // the parameters the run uses, including a named group's.
                    const HydrogenBondParameters mp = hydrogenBondParameters(i, static_cast<size_t>(j));
                    if (_ff->computeHydrogenBondEnergy(d, mp.welldepth, mp.equilibrium, mp.width) >= 0.0f)
                        return;
                    preempted++;

                    const auto springs = p.getSpringNeighbors();
                    const auto held = springs.find(static_cast<unsigned>(q.getId()));
                    if (held != springs.end() && held->second != nullptr)
                        preempting.push_back(held->second->getId());
                });
            }

            if (preempted && !_config.hbond.releasesprings)
                logging::warning("%zu donor/acceptor pair(s) within the hydrogen bond cutoff are joined by a "
                                 "SPRING, so the term will decline them -- a spring and a bond on one pair "
                                 "would count it twice. If this network was assembled with a cutoff, that "
                                 "cutoff is welding the pairs the term is meant to form. hbond.releasesprings "
                                 "is 0, so they are left sprung.",
                                 preempted);
            else if (preempted)
            {
                // Hand the pair to the term. releaseSpring zeroes the stiffness
                // AND drops the spring-neighbour link, which is what the
                // assignment tests, so the pair becomes a candidate on the very
                // first step. It also returns the pair to the steric and
                // Coulomb terms, which a sprung pair leaves -- the two are one
                // decision, and this is the side of it a hydrogen bond belongs
                // on, since the term's own well was calibrated beside them.
                for (const unsigned id : preempting)
                    releaseSpring(id);

                // A pair two springs hold stays excluded, by design: the second
                // spring is still a declared bond, and releaseSpring keeps the
                // exclusion for exactly that case. Counting what remains makes
                // the difference visible instead of leaving the first number to
                // be read as a promise.
                size_t stillheld = 0;
                for (const unsigned id : preempting)
                {
                    const Spring & spring = _springs[id];
                    const unsigned a = static_cast<unsigned>(spring.getParticle1().getId());
                    const unsigned b = static_cast<unsigned>(spring.getParticle2().getId());
                    if (_particles[a].isInSpringNeighbors(b))
                        stillheld++;
                }

                logging::warning("%zu donor/acceptor pair(s) within the hydrogen bond cutoff were joined by a "
                                 "SPRING, which would have counted one interaction twice. %zu spring(s) "
                                 "released to the dynamic term; %zu pair(s) stay excluded because a second "
                                 "spring still holds them. Set hbond.releasesprings to 0 to keep them sprung.",
                                 preempted, preempting.size() - stillheld, stillheld);

                // The 1-4 perception reads the spring mesh. A released
                // hydrogen-bond spring is far too long to be perceived as a
                // covalent bond, so the set is expected to come back identical;
                // rebuilding costs one setup pass and removes the need to trust
                // that argument.
                if (isScale14Enabled())
                    rebuildOneFourPairs();
            }
        }
    }
}

void SpringNetwork::_setupForceField()
{
    const std::string steric = _config.steric.mode;

    if (steric == "lennard-jones-8-6Lewitt")
        _ff = std::make_unique<forcefield::ForceFieldElectrostaticCoulombAndStericLennardJones_8_6Lewitt>();
    else if (steric == "lennard-jones-8-6Zacharias")
        _ff = std::make_unique<forcefield::ForceFieldElectrostaticCoulombAndStericLennardJones_8_6Zacharias>();
    else if (steric == "lennard-jones-12-6Amber")
        _ff = std::make_unique<forcefield::ForceFieldElectrostaticCoulombAndStericLennardJones_12_6Amber>();
    else
        _ff = std::make_unique<forcefield::ForceFieldElectrostaticCoulombAndStericLinear>();

    // "default" leaves the law's own rule, which each subclass sets in its
    // constructor. Anything else overrides it, which is what a .ff paired with a
    // law it did not come from needs -- the `radius` column does not hold the
    // same quantity in every file. Zacharias' law does not read it.
    const std::string radiusrule = _config.steric.radiusrule;
    if (radiusrule == "sum")
        _ff->setRadiusRule(BIOSPRING_RADIUS_SUM);
    else if (radiusrule == "geometric-mean")
        _ff->setRadiusRule(BIOSPRING_RADIUS_GEOMETRIC_MEAN);
    else if (radiusrule == "arithmetic-mean")
        _ff->setRadiusRule(BIOSPRING_RADIUS_ARITHMETIC_MEAN);

    _ff->setStericScale(_config.steric.gridscale);
    _ff->setCoulombScale(_config.electrostatic.scale);
    _ff->setDielectric(_config.electrostatic.dielectric);
    _ff->setDistanceDependentDielectric(_config.electrostatic.distancedependent);
    // electrostaticgrid, not potentialgrid: the grid was renamed for what it
    // holds (948a0dd), and the old name no longer exists.
    _ff->setForceFieldScale(_config.electrostaticgrid.scale);
    _ff->setSpringScale(_config.spring.scale);
    _ff->setIMPScale(_config.imp.scale);
    _ff->setHydrophobicityScale(_config.hydrophobicity.scale);
    _ff->setHydrophobicityDecayLength(_config.hydrophobicity.decaylength);
    _ff->setHydrogenBondScale(_config.hbond.scale);
}

void SpringNetwork::_setupElectrostatic()
{
    if (!isAnyElectrostaticEnabled())
        return;

    if (isElectrostaticFieldEnabled())
    {
        const std::string dxpath = _config.electrostaticgrid.path;
        logging::info("Reading electrostatic map from DX file '%s'", dxpath.c_str());
        _grids.electrostatic = opendx::readGrid(dxpath);
    }

    if (isElectrostaticCoulombEnabled())
    {
        if (getElectrostaticCutoff() < 1e-6)
            throw std::runtime_error("Electrostatic cutoff must be > 0");

        const std::vector<size_t> charged_particles = _chargedParticleIndexes();
        if (!charged_particles.empty())
        {
            _nsearch.electrostatic =
                make_nsearch(_particles, getElectrostaticCutoff(), charged_particles, getNeighborSkin(), getCellWidthFor(getElectrostaticCutoff()));
            _excludeProbeFromNeighborSearch(*_nsearch.electrostatic);
        }
    }
}

void SpringNetwork::_setupMembranes()
{
    _membranes.clear();
    _ff->setMembranes(nullptr);

    if (!isIMPEnabled())
    {
        // A file named by a .msp that does not switch the term on would be
        // read and never used. That is worth a line: it is exactly the shape
        // of a run someone believes has a membrane and does not.
        if (!_config.imp.path.empty())
            logging::warning("impala.path names '%s' but impala.enable = 0: the file is NOT read and no membrane "
                             "is created.",
                             _config.imp.path.c_str());
        return;
    }

    if (_config.imp.path.empty())
    {
        // THE FALLBACK, ANNOUNCED. Every .msp written before impala.path
        // existed arrives here and must keep behaving exactly as it did, so
        // this is a warning and not an error. But a default geometry that
        // says nothing is how a result comes to be reported against a
        // membrane nobody chose: the term's name does not tell you where the
        // bilayer is, and this does.
        logging::warning("impala.enable = 1 with no impala.path: using the single FLAT membrane -- mid-plane "
                         "z = 0, normal +z, z0 = %.2f A, alpha = %.2f A-1, alip = %.3f kJ.mol-1.A-2. That is what "
                         "BioSpring has always done, and it is the STRUCTURE that gets placed, not the membrane. "
                         "To declare it explicitly, write a .memb file holding: MEMBRANE flat / F = z",
                         static_cast<double>(biospring::forcefield::Z0),
                         static_cast<double>(biospring::forcefield::ALPHA),
                         static_cast<double>(biospring::forcefield::ALIP));
        return;
    }

    logging::info("Reading analytic implicit membranes from '%s'", _config.imp.path.c_str());
    biospring::io::MembraneReader reader(_config.imp.path);
    reader.read();
    _membranes = reader.membranes();
    _membranes.describe();
    _ff->setMembranes(&_membranes);
}

void SpringNetwork::_setupDensityGrid()
{
    if (isDensityGridEnabled())
    {
        const std::string dxpath = _config.densitygrid.path;
        logging::info("Reading density grid from DX file '%s'", dxpath.c_str());
        _grids.density = opendx::readGrid(dxpath);
    }
}

void SpringNetwork::_setupProbe()
{
    if (isProbeEnabled())
    {
        _probeparticule.setSpringNetwork(this);
        _probeparticule.setName("PRB");
        _probeparticule.setResName("PRB");
        _probeparticule.setCharge(_config.probe.charge);
        _probeparticule.setRadius(_config.probe.radius);
        _probeparticule.setEpsilon(_config.probe.epsilon);
        _probeparticule.setMass(_config.probe.mass);
        _probeparticule.setX(_config.probe.x);
        _probeparticule.setY(_config.probe.y);
        _probeparticule.setZ(_config.probe.z);
        _probeparticule.setId(static_cast<int>(_particles.size()));
        _particles.push_back(_probeparticule);
    }
}

void SpringNetwork::_setupTrajectories()
{
    if (_config.pdbtraj.enable)
        _trajectories.add_writer(
            std::make_unique<io::modern::PDBTrajectoryWriter>(_config.pdbtraj.path, *this, _config.pdbtraj.frequency));
    if (_config.xtctraj.enable)
        _trajectories.add_writer(
            std::make_unique<io::modern::XTCTrajectoryWriter>(_config.xtctraj.path, *this, _config.xtctraj.frequency));
    if (_config.csvsample.enable)
        _trajectories.add_writer(std::make_unique<io::modern::CSVTrajectoryWriter>(_config.csvsample.path, *this,
                                                                                   _config.csvsample.frequency));
}

void SpringNetwork::_setupInsertionVector()
{
    if (_config.ivector.enable)
        setInsertionVector(_config.ivector.vector[0], _config.ivector.vector[1]);
}


std::vector<size_t> SpringNetwork::_chargedParticleIndexes() const
{
    std::vector<size_t> indexes;
    indexes.reserve(_particles.size());

    for (size_t i = 0; i < _particles.size(); ++i)
    {
        if (_particles[i].isCharged())
            indexes.push_back(i);
    }

    return indexes;
}

std::vector<size_t> SpringNetwork::_hydrophobicParticleIndexes() const
{
    std::vector<size_t> indexes;
    indexes.reserve(_particles.size());

    for (size_t i = 0; i < _particles.size(); ++i)
    {
        if (_particles[i].isHydrophobic())
            indexes.push_back(i);
    }

    return indexes;
}

const std::vector<size_t> & SpringNetwork::_donorAcceptorParticleIndexes() const
{
    if (_donorAcceptorIndexCacheValid)
        return _donorAcceptorIndexCache;

    _donorAcceptorIndexCache.clear();
    _donorAcceptorIndexCache.reserve(_particles.size());
    for (size_t i = 0; i < _particles.size(); ++i)
        if (_particles[i].isDonor() || _particles[i].isAcceptor())
            _donorAcceptorIndexCache.push_back(i);
    _donorAcceptorIndexCacheValid = true;
    return _donorAcceptorIndexCache;
}

void SpringNetwork::_assignHydrogenBondPairs()
{
    const float cutoff = getHydrogenBondCutoff();
    const size_t n = _particles.size();
    if (_hbDonorOffset.size() != n + 1)
        return;

    // Step 1: free any slot whose bond has drifted beyond the cutoff, or whose
    // two ends have become SPRUNG. Only the donor side is walked -- the
    // acceptor side is cleared with it, so the two never disagree.
    //
    // The sprung test is not symmetry with the proposal step for its own sake.
    // Nothing used to change the springs during a run, so a pair could only be
    // sprung before it was ever proposed, and refusing it there was enough.
    // Reaction does change them, and a bond held from before the
    // change stays held: at the peptide C-N length of 1.33 A the Morse well is
    // deep into its repulsive wall, so the hydrogen bond term ends up pushing
    // apart exactly the pair the new springs are holding together -- measured
    // at +4.31 kJ/mol on two alanines, a positive "hydrogen bond energy".
    for (size_t i = 0; i < n; ++i)
        for (size_t sd = _hbDonorOffset[i]; sd < _hbDonorOffset[i + 1]; ++sd)
        {
            const int j = _hbDonorSlot[sd];
            if (j < 0)
                continue;
            if (Particle::distance(getParticle(i), getParticle(static_cast<size_t>(j))) <= cutoff &&
                !getParticle(i).isInSpringNeighbors(static_cast<unsigned>(j)))
                continue;
            _hbDonorSlot[sd] = -1;
            for (size_t sa = _hbAcceptorOffset[j]; sa < _hbAcceptorOffset[j + 1]; ++sa)
                if (_hbAcceptorSlot[sa] == static_cast<int>(i))
                {
                    _hbAcceptorSlot[sa] = -1;
                    break;
                }
        }

    auto free_donor = [&](size_t i) {
        for (size_t s = _hbDonorOffset[i]; s < _hbDonorOffset[i + 1]; ++s)
            if (_hbDonorSlot[s] < 0)
                return true;
        return false;
    };
    auto free_acceptor = [&](size_t i) {
        for (size_t s = _hbAcceptorOffset[i]; s < _hbAcceptorOffset[i + 1]; ++s)
            if (_hbAcceptorSlot[s] < 0)
                return true;
        return false;
    };

    const std::vector<size_t> & candidates = _donorAcceptorParticleIndexes();

    // Steps 2 and 3, repeated: propose, then confirm mutual proposals. One
    // round fills one slot per particle, so as many rounds as the largest
    // capacity are enough -- 2 or 3 in practice. The loop stops early as
    // soon as a round confirms nothing, so the common single-slot case
    // costs exactly what it did before.
    for (unsigned round = 0; round < 4; ++round)
    {
        _hbNearestScratch.assign(n, -1);
        std::vector<int> & nearest = _hbNearestScratch;
        // Holds the best bond STRENGTH seen so far, in kJ/mol, so it starts
        // at zero: a candidate whose angular factor kills it is worth exactly
        // nothing and must not take a slot from a real partner.
        _hbNearestDistanceScratch.assign(n, 0.0f);
        std::vector<float> & nearest_distance = _hbNearestDistanceScratch;

#ifdef OPENMP_SUPPORT
#pragma omp parallel for schedule(static)
#endif
        for (size_t k = 0; k < candidates.size(); ++k)
        {
            const size_t i = candidates[k];
            const bool i_donor = free_donor(i);
            const bool i_acceptor = free_acceptor(i);
            if (!i_donor && !i_acceptor)
                continue;

            const Particle & p = getParticle(i);
            _nsearch.hbond->for_each_neighbor(p, [&](size_t j) {
                if (isProbeParticle(j))
                    return;

                // A free donor slot needs a free acceptor slot facing it. A
                // particle that is both (a hydroxyl) can pair either way,
                // but never twice with the SAME partner -- that would be one
                // bond counted as two.
                const bool roles_match = (i_donor && free_acceptor(j)) || (i_acceptor && free_donor(j));
                if (!roles_match || areHydrogenBonded(i, j))
                    return;

                const Particle & q = getParticle(j);

                // A residue's own backbone N and O (or a side chain's own
                // donor and acceptor atom, e.g. Asn's ND2/OD1) sit at a
                // fixed, short covalent-geometry distance -- not a real
                // hydrogen bond, and not necessarily an explicit spring
                // neighbour either. Without this, it is invariably the
                // closest candidate and starves the real inter-residue bond.
                if (p.getResId() == q.getResId() && p.getChainName() == q.getChainName())
                    return;

                if (isSpringEnabled() && p.isInSpringNeighbors(static_cast<unsigned>(q.getId())))
                    return;

                const float distance = Particle::distance(p, q);
                if (distance >= cutoff)
                    return;

                // Ranked by what the bond is actually WORTH -- the Morse well
                // times the angular factor -- and not by distance alone.
                //
                // Distance alone hands the slot to whichever candidate is
                // nearest even when the angle says the bond cannot exist, and
                // the angular factor then reduces it to zero energy and zero
                // force. It still occupies the slot. Measured on 071 before
                // this: 47 bonds held, 11 of them with an angular weight of
                // exactly zero, 43 between residues one or two apart, and NOT
                // ONE at i,i+-4 -- the neighbours a chain always has nearby
                // had saturated every donor, so no helical partner could ever
                // win one. Scoring by the real strength drops them without a
                // residue-separation rule, which would have thrown away the
                // legitimate side-chain bonds between adjacent residues too.
                float weight = 1.0f;
                if (distance > 1e-6f)
                {
                    const Vector3f vhat = (q.getPosition() - p.getPosition()) / distance;
                    const Vector3f hd = donorDirection(p, vhat);
                    if (hd.norm() > 1e-6f)
                        weight *= forcefield::hydrogen_bond_angular_factor(hd.dot(vhat));
                    // The acceptor's own geometry decides too: a lone pair
                    // pointing away forbids the bond as surely as a hydrogen
                    // pointing away does.
                    const Vector3f ha = donorDirection(q, -vhat);
                    if (ha.norm() > 1e-6f)
                        weight *= forcefield::hydrogen_bond_angular_factor(ha.dot(-vhat));
                }
                // Ranked on the well this COUPLE would use, not the force
                // field's: a pair that carries a group is worth what its own
                // group says, and ranking it as an ordinary hydrogen bond
                // would let a shallower neighbour take the slot.
                const HydrogenBondParameters mp = hydrogenBondParameters(i, j);
                // And on the isostericity the couple would be REDUCED by. A
                // candidate must be ranked on the energy the force path will
                // actually give it: scoring the mirror of a Watson-Crick pair
                // at its full depth hands it the slot, and the factor then
                // reduces it to 5 % of that -- occupying the donor while
                // holding nothing, which is exactly the failure that ranking by
                // distance alone produced before.
                const float isovalue = isostericityFactor(p, q, false).value;
                const float strength =
                    _ff->computeHydrogenBondEnergy(distance, mp.welldepth, mp.equilibrium, mp.width) * weight *
                    isovalue;
                if (strength < nearest_distance[i])
                {
                    nearest_distance[i] = strength;
                    nearest[i] = static_cast<int>(j);
                }
            });
        }

        // Reciprocal best hit, the same criterion as before -- `nearest` is
        // fixed by this point, so the outcome does not depend on the
        // (serial, deterministic) order pairs are confirmed in.
        unsigned confirmed = 0;
        for (size_t k = 0; k < candidates.size(); ++k)
        {
            const size_t i = candidates[k];
            const int j = nearest[i];
            if (j < 0 || nearest[static_cast<size_t>(j)] != static_cast<int>(i))
                continue;
            const size_t jj = static_cast<size_t>(j);
            if (areHydrogenBonded(i, jj))
                continue;

            // Whichever way round still has both slots free. i first, so a
            // hydroxyl pair resolves deterministically.
            size_t donor = i;
            size_t acceptor = jj;
            if (!(free_donor(i) && free_acceptor(jj)))
            {
                if (!(free_donor(jj) && free_acceptor(i)))
                    continue;
                donor = jj;
                acceptor = i;
            }
            for (size_t sd = _hbDonorOffset[donor]; sd < _hbDonorOffset[donor + 1]; ++sd)
                if (_hbDonorSlot[sd] < 0)
                {
                    _hbDonorSlot[sd] = static_cast<int>(acceptor);
                    break;
                }
            for (size_t sa = _hbAcceptorOffset[acceptor]; sa < _hbAcceptorOffset[acceptor + 1]; ++sa)
                if (_hbAcceptorSlot[sa] < 0)
                {
                    _hbAcceptorSlot[sa] = static_cast<int>(donor);
                    break;
                }
            ++confirmed;
        }
        if (confirmed == 0)
            break;
    }
}

void SpringNetwork::_excludeProbeFromNeighborSearch(NeighborSearch::Searcher & searcher)
{
    if (!isProbeEnabled())
        return;

    const int probe_id = _probeparticule.getId();
    if (probe_id >= 0)
        searcher.exclude_index(static_cast<size_t>(probe_id));
}

void SpringNetwork::_markNeighborSearchesDirty()
{
    if (_nsearch.steric || _nsearch.electrostatic || _nsearch.hydrophobic || _nsearch.hbond)
        _neighborSearchesDirty = true;
}

void SpringNetwork::_updateNeighborSearches()
{
    if (!_neighborSearchesDirty)
        return;

    if (_nsearch.steric)
        _nsearch.steric->update();
    if (_nsearch.electrostatic)
        _nsearch.electrostatic->update();
    if (_nsearch.hydrophobic)
        _nsearch.hydrophobic->update();
    if (_nsearch.hbond)
        _nsearch.hbond->update();

    _neighborSearchesDirty = false;
}

// What the grids cost over the run, which is a rebuild count and nothing else.
//
// Printed because this is the one cost here that no other output makes visible.
// A grid that rebuilds at every step instead of every eighth gives the SAME
// answer -- the list is rebuilt before a pair could be missed, so the energies,
// the temperature and the trajectory are identical -- and takes several times
// as long. There is nothing in a log to tell the two apart. The device has
// reported this since it had lists (see SpringNetworkOpenCL::endRun); the CPU
// did not, and that is what let 024.NucleosomeCoarseGrain drop from 435 to 129
// steps/s at step 3100 and stay there for 17000 steps with nothing in its log
// but one warning about an unrelated particle leaving the field grid.
void SpringNetwork::_reportNeighborRebuilds() const
{
    if (getNeighborSkin() <= 0.0f)
        return;

    const auto report = [&](const char * name, const NeighborSearch::SearcherPtr & searcher) {
        if (!searcher)
            return;
        // A searcher the run never updated is one the device replaced: the
        // OpenCL backend builds its own lists and reports them itself, while
        // these keep the pair count their constructor gave them. Printing that
        // would read as a list that exists and never has to be rebuilt, which
        // is the opposite of what it means.
        if (searcher->update_count() == 0)
            return;
        logging::info("Neighbour list %s: rebuilt %lu times over %lu updates, %zu pairs%s", name,
                      searcher->rebuild_count(), searcher->update_count(), searcher->list_size(),
                      searcher->list_is_paying() ? "" : " (dropped: not reused enough to pay for itself)");
    };

    report("steric", _nsearch.steric);
    report("electrostatic", _nsearch.electrostatic);
    report("hydrophobic", _nsearch.hydrophobic);
    report("hbond", _nsearch.hbond);
}

void SpringNetwork::_resizeNonbondedPairScratch()
{
    const size_t n = _dynamicparticules.size();

    _stericPairScratch.resize(n);
    _electrostaticPairScratch.resize(n);
    _hydrophobicPairScratch.resize(n);
    _hydrogenBondCoreRepulsionPairScratch.resize(n);

    // Clears logical contents but keeps each bucket's capacity, so the
    // simulation loop does not reallocate every step.
    for (auto & bucket : _stericPairScratch)
        bucket.clear();
    for (auto & bucket : _electrostaticPairScratch)
        bucket.clear();
    for (auto & bucket : _hydrophobicPairScratch)
        bucket.clear();
    for (auto & bucket : _hydrogenBondCoreRepulsionPairScratch)
        bucket.clear();
}

// The accumulator is a DOUBLE, and that is the whole of this function's
// arithmetic story. It takes one add per unique nonbonded pair: on the all-atom
// 70S at a 16 A Coulomb cutoff that is 65 million adds into a single running
// total that reaches 1.8e5 kJ/mol, where a float's ulp is already 0.016 -- and
// the half-pair terms being added are about 0.2. Measured against the exact
// float64 sum of the same pair list (cKDTree, sprung pairs excluded) on
// 080's relaxed 70S: the float version landed 8472.66 kJ/mol -- 2.26% -- from
// the truth, while the device, which reduces per particle on the way out, was
// 0.068% from it. The same comparison on the steric term of the same structure
// gave 6.36% against the device's 0.83%. It is the cutoff that decides, not the
// structure: at 8 A, where each particle sees 142 neighbours instead of 935,
// both backends were inside 0.1%.
//
// A double rather than Kahan: 65 million adds with an ulp of 2.9e-11 leave a
// worst case of 2e-3 kJ/mol, four orders below anything this reports, and the
// loop is bound by the scattered write to contribution.target, not by its one
// add.
//
// MEASURED rather than argued, since that last clause is the only reason not to
// stay in float. On the 70S at 16 A with reactions off, by the slope between a
// 2-step and a 22-step run: 0.507 s a step accumulating in double, 0.520 s in
// float, with the repeats spreading +/-0.013 either way. It costs nothing, and
// nothing in the data got wider -- these are loop locals, the stored energies
// and every buffer stay float, and the OpenCL kernels are untouched, so no
// cl_khr_fp64 anywhere. Kahan, the way to keep the float type, would instead
// cost four flops on a dependency chain three times longer, and would stop
// working in silence under -ffast-math or -Ofast, (s - sum) - y being
// algebraically zero. This build carries neither flag today, which is exactly
// the point: a double depends on nobody.
//
// NO FORCE MOVES. The force half of each contribution is still accumulated per
// particle in float, as it always was: a particle's force is the sum of its own
// ~900 neighbours, not of 65 million terms, and widening it would shift every
// trajectory the 45 validated example modes were measured against.
void SpringNetwork::_applyNonbondedPairScratch(
    const std::vector<std::vector<spn::DeferredNonbondedContribution>> & scratch, double & energy)
{
    for (const auto & bucket : scratch)
    {
        for (const auto & contribution : bucket)
        {
            getParticle(contribution.target).addForce(contribution.force);
            energy += contribution.energy;
        }
    }
}

// ======================================================================================
// AMBER's 1-4 pairs, derived from the mesh

namespace
{
// Covalent radius in A -- Cordero et al. 2008 -- keyed by MASS, because that is
// what a .nc carries: it has no atomic number, and getElementName() is empty
// for a particle whose PDB left columns 77-78 blank.
//
// Only the elements that form covalent bonds in an all-atom biomolecular
// network are listed. Anything else -- a counter-ion, a coarse-grain bead --
// returns 0, which makes every pair through it a non-bond. That is the
// conservative answer and the right one: an ion has no AMBER 1-4 pair to
// scale, and giving it a radius would invent bonds to its coordination shell.
float covalentRadiusFromMass(float mass)
{
    static constexpr struct
    {
        float mass;
        float radius;
    } TABLE[] = {
        {1.008f, 0.31f},   // H
        {12.011f, 0.76f},  // C
        {14.007f, 0.71f},  // N
        {15.999f, 0.66f},  // O
        {18.998f, 0.57f},  // F
        {30.974f, 1.07f},  // P
        {32.06f, 1.05f},   // S
        {35.45f, 1.02f},   // Cl
    };
    // The force field files spell the same element several ways -- C is 12.01
    // and 12.011, O is 15.999, 16.0 and 16.000 -- so the match is a tolerance,
    // wide enough for those and far narrower than the gap to the next element.
    for (const auto & e : TABLE)
        if (std::fabs(mass - e.mass) < 0.5f)
            return e.radius;
    return 0.0f;
}

// How much longer than the two radii a pair may be and still be a bond.
//
// It has to separate every real bond from every 1-3 pair of the same elements.
// The tightest pair of cases in a nucleic acid is O-P: the bond is 1.48 to 1.61
// A and the O-P-O 1-3 pair 2.42, against a threshold of 2.18. For carbon the
// bond is 1.53 and the C-C-C 1-3 pair in a furanose 2.38, against 1.97.
constexpr float COVALENT_TOLERANCE = 0.45f;
} // namespace

void SpringNetwork::rebuildOneFourPairs()
{
    for (Particle & particle : _particles)
        particle.clearOneFourNeighbors();
    _nsprungonefour = 0;

    if (!isScale14Enabled())
        return;

    const size_t n = _particles.size();
    std::vector<float> radius(n);
    for (size_t i = 0; i < n; i++)
        radius[i] = covalentRadiusFromMass(_particles[i].getMass());

    // WHY THE BONDS HAVE TO BE PERCEIVED. The mesh holds AMBER's bonds and its
    // valence angles in one undifferentiated spring set, and the two overlap in
    // length: an amine H...H 1-3 pair sits at 1.6 A where a C-C bond sits at
    // 1.53, so no distance threshold alone can tell them apart. Knowing the
    // elements is enough -- two hydrogens are never bonded to each other, and
    // the tolerance above separates the rest with margin.
    //
    // Measured against the force fields the generators read: on 075's hairpin
    // (amber14/RNA.OL3) 419 of 419 bonds, 1165 of 1165 1-2/1-3 pairs and 983 of
    // 983 1-4 pairs, with nothing invented and nothing missed -- on the base
    // CLIQUE mesh as well as the per-vertex one, so the surplus springs of a
    // clique do not fool it. On 073's ubiquitin (amber99sb), 1236 of 1236
    // bonds and 3261 of 3261 1-4 pairs.
    std::vector<std::vector<unsigned>> bonded(n);
    size_t nbond = 0;
    for (unsigned id = 0; id < _springs.size(); id++)
    {
        if (_releasedsprings.count(id))
            continue; // broken: it holds nothing and bonds nothing
        const Spring & spring = _springs[id];
        const unsigned i = static_cast<unsigned>(spring.getParticle1().getId());
        const unsigned j = static_cast<unsigned>(spring.getParticle2().getId());
        if (radius[i] <= 0.0f || radius[j] <= 0.0f)
            continue;
        if (_particles[i].getMass() < 2.0f && _particles[j].getMass() < 2.0f)
            continue; // two hydrogens: a 1-3 pair of a methyl or an amine
        // The REST length, not the current distance: the perception must not
        // depend on where the structure happens to be in a trajectory. A bond
        // still being drawn in by Reaction is therefore not yet perceived,
        // which leaves its 1-4 pairs unscaled -- the behaviour without this
        // setting at all, so nothing regresses.
        // A spring may carry the -1 sentinel for "whatever length it was born
        // at", which spn::Spring stores verbatim instead of resolving; falling
        // back on the length it measured at construction keeps that from being
        // read as an impossibly short bond.
        const float rest = spring.getEquilibrium() > 0.0f ? spring.getEquilibrium() : spring.getLength();
        if (rest >= radius[i] + radius[j] + COVALENT_TOLERANCE)
            continue;
        bonded[i].push_back(j);
        bonded[j].push_back(i);
        nbond++;
    }

    // 1-2 and 1-3 first, because a pair that is BOTH 1-4 and 1-3 -- which
    // happens in any ring of five or six -- is excluded outright by AMBER and
    // must not be scaled. Those are already sprung, so isInSpringNeighbors
    // would catch them, but the set is built explicitly rather than relying on
    // a mesh being exactly AMBER's: that is what the audit below checks, not
    // what this assumes.
    std::set<std::pair<unsigned, unsigned>> close;
    auto key = [](unsigned a, unsigned b) { return std::make_pair(std::min(a, b), std::max(a, b)); };
    for (unsigned v = 0; v < n; v++)
    {
        for (const unsigned u : bonded[v])
            close.insert(key(u, v));
        for (size_t a = 0; a < bonded[v].size(); a++)
            for (size_t b = a + 1; b < bonded[v].size(); b++)
                close.insert(key(bonded[v][a], bonded[v][b]));
    }

    size_t npair = 0, nunsprung = 0;
    for (unsigned b = 0; b < n; b++)
    {
        for (const unsigned c : bonded[b])
        {
            if (c < b)
                continue; // each bond once
            for (const unsigned u : bonded[b])
            {
                if (u == c)
                    continue;
                for (const unsigned v : bonded[c])
                {
                    if (v == b || v == u)
                        continue;
                    if (close.count(key(u, v)))
                        continue; // also 1-2 or 1-3: excluded, never scaled
                    if (_particles[u].isInOneFourNeighbors(v))
                        continue;
                    _particles[u].addToOneFourNeighbors(v);
                    _particles[v].addToOneFourNeighbors(u);
                    npair++;
                    // THE OTHER WAY THE MESH CAN BE WRONG. A sprung pair is
                    // excluded from every non-bonded term, so a mesh that
                    // springs a 1-4 pair deletes it outright where AMBER only
                    // halves it, and the factor never reaches it. That is what
                    // a rigid-body group covering a whole ring does -- it
                    // springs every pair it lists, cross-ring pairs included --
                    // and it is silent: the pair is simply absent from the
                    // energy. Counted here and reported below, because the
                    // numbers it produces look perfectly reasonable.
                    if (_particles[u].isInSpringNeighbors(v))
                        _nsprungonefour++;
                }
            }
        }
    }

    // THE AUDIT. The derivation assumes the mesh is AMBER's bond-and-angle
    // graph, which is true of a --rigidbody mesh built from per-vertex groups
    // and false of a mesh built from a distance cutoff, where "short spring"
    // means "close contact" and perceiving bonds in it is meaningless. A
    // perceived 1-3 pair that carries no spring is the signature of the second
    // case, so it is counted and reported rather than assumed away.
    for (const auto & pair : close)
        if (!_particles[pair.first].isInSpringNeighbors(pair.second))
            nunsprung++;

    logging::info("1-4 scaling: %zu bond(s) perceived, %zu 1-4 pair(s) scaled by %.4f (steric) and %.4f (coulomb), "
                  "%zu of them sprung and therefore excluded.",
                  nbond, npair, _config.scale14.steric, _config.scale14.coulomb, _nsprungonefour);
    if (_nsprungonefour)
        logging::warning("1-4 scaling: %zu of the %zu 1-4 pair(s) carry a spring, so they are excluded from the "
                         "non-bonded terms entirely and the factor does not reach them -- AMBER halves such a pair, "
                         "it does not delete it. A rigid-body group that covers a whole ring does this, since it "
                         "springs every pair it lists; one group per ring VERTEX leaves AMBER's 1-4 pairs free. "
                         "The energies are consistent either way, but they are not AMBER's.",
                         _nsprungonefour, npair);
    if (nunsprung)
        logging::warning("1-4 scaling: %zu perceived bond/angle pair(s) carry no spring. The 1-4 set is derived from "
                         "the mesh, so this means the mesh is not a bond-and-angle graph -- a cutoff-built network, "
                         "most likely -- and the pairs being scaled are not AMBER's. Check the model before trusting "
                         "the non-bonded energies.",
                         nunsprung);
}

void SpringNetwork::_setupScale14() { rebuildOneFourPairs(); }

void SpringNetwork::_syncProbeParticle()
{
    if (!isProbeEnabled())
        return;

    const int probe_id = _probeparticule.getId();
    if (probe_id < 0 || static_cast<size_t>(probe_id) >= _particles.size())
        return;

    _particles[static_cast<size_t>(probe_id)] = _probeparticule;
    _particles[static_cast<size_t>(probe_id)].setSpringNetwork(this);
}

void SpringNetwork::_rebuildSpringNeighbors()
{
    for (Particle & particle : _particles)
        particle.clearSpringNeighbors();

    for (unsigned id = 0; id < _springs.size(); ++id)
    {
        if (_releasedsprings.count(id))
            continue; // broken: it holds nothing and excludes nothing
        Spring & spring = _springs[id];
        Particle & p1 = spring.getParticle1();
        Particle & p2 = spring.getParticle2();
        p1.addToSpringNeighbors(static_cast<unsigned>(p2.getId()), &spring);
        p2.addToSpringNeighbors(static_cast<unsigned>(p1.getId()), &spring);
    }
}

void SpringNetwork::_setupSelections() { throw "Not Implemented Error"; }
void SpringNetwork::_setupConstraints() { throw "Not Implemented Error"; }

} // namespace spn
} // namespace biospring
