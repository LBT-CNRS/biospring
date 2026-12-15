#ifdef OPENCL_SUPPORT

#ifndef _SPRINGNETWORKOPENCL_H_
#define _SPRINGNETWORKOPENCL_H_

#include "SpringNetwork.h"
#include "forcefield/shared/torsion_shared.h"
#define __CL_ENABLE_EXCEPTIONS

// cl.hpp is a vendored, unmodified copy of the legacy Khronos OpenCL C++
// bindings. It intentionally targets deprecated OpenCL 1.x APIs and predates
// modern C++ warning conventions; silence warnings from it here rather than
// editing third-party code to satisfy this project's own compiler flags.
#if defined(__clang__)
#pragma clang diagnostic push
#pragma clang diagnostic ignored "-Wdeprecated-declarations"
#pragma clang diagnostic ignored "-Wdeprecated-copy-with-user-provided-copy"
#pragma clang diagnostic ignored "-Wignored-qualifiers"
#pragma clang diagnostic ignored "-Wunused-parameter"
#elif defined(__GNUC__)
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wdeprecated-declarations"
#pragma GCC diagnostic ignored "-Wignored-qualifiers"
#pragma GCC diagnostic ignored "-Wunused-parameter"
#elif defined(_MSC_VER)
#pragma warning(push)
#pragma warning(disable : 4996) // deprecated declarations
#endif

#include "cl.hpp"

#if defined(__clang__)
#pragma clang diagnostic pop
#elif defined(__GNUC__)
#pragma GCC diagnostic pop
#elif defined(_MSC_VER)
#pragma warning(pop)
#endif

#include <utility>

using biospring::spn::Spring;
using biospring::spn::SpringNetwork;
//#define __NO_STD_VECTOR // Use cl::vector instead of STL version


#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <string>
#include <iterator>
#include <vector>

using namespace std;

typedef struct
	{
	float x, y, z;
	} Vec3ocl;

typedef struct
{
	float x, y, z, w;
} float4;



typedef struct{
	Vec3ocl pos, accel, vel;
	float mass;
	float radius;
} Particleocl;

typedef struct{
	unsigned id1,id2;
	float equilibrium;
	float stiffness;
	// A spring a reaction has turned into a Morse well, so that its bond can
	// break by being pulled instead of being deleted. Zero means harmonic,
	// which is every spring unless a BREAK named a dissociation energy. Both
	// fields are carried rather than derived on the device: alpha costs a
	// square root and, more to the point, the host and the device must use the
	// SAME number -- the mistake this file's shared headers exist to prevent.
	float dissociation;
	float morsealpha;
	} Springocl;


class SpringNetworkOpenCL : public SpringNetwork
	{
	public :
		SpringNetworkOpenCL();
		virtual ~SpringNetworkOpenCL();
		virtual void run() override;
		virtual void idleRun() override;
		virtual void initRun() override;
		virtual void endRun() override;

		// A cell list: the linked-list grid of biospring.cl, plus the frame it
		// is counted in.
		//
		// ONE grid for every non-bonded term, not one each. A cell is not a
		// cutoff -- see forcefield/shared/cellgrid_shared.h -- so a term is not
		// tied to a grid of its own size: it takes its own stencil radius out of
		// the same bins, `biospring_stencil_radius(its cutoff, this width)`.
		// That is what removes two of the three rangings per step, and it is
		// what lets the width be narrower than any cutoff.
		struct CellGrid
		{
			cl::Buffer headbuffer;       // one head per cell
			cl::Buffer nextbuffer;       // one successor per particle
			unsigned * head = nullptr;
			unsigned * next = nullptr;
			unsigned ncellstotal = 0;    // 0 = never measured
			cl_int4 ncells = {{0, 0, 0, 0}};
			cl_float4 origin = {{0.0f, 0.0f, 0.0f, 0.0f}};
			cl::Buffer includedbuffer;   // N uchars: the subset binned here, if any
			bool restricted = false;
			float requestedwidth = 0.0f; // what getCellWidthFor() asked for
			float width = 0.0f;          // the cells actually built; >= requested
		};

		// A term's stored neighbours, in the same packed layout as the cells:
		// particle i owns [offsets[i], offsets[i + 1]) of `items`.
		//
		// Built at cutoff + skin so that a pair can cross into the cutoff
		// without a rebuild, and rebuilt when something has drifted half the
		// skin -- half, because both ends of a pair are stale. nsearch.hpp
		// carries the same construction for the CPU, and the same reasoning.
		//
		// `included` is what the device never had: the particles a term acts
		// on. Coulomb only concerns the charged ones, and on 034 that is 15% of
		// the beads at both ends of every pair.
	public:
		struct NeighbourList
		{
			cl::Buffer offsetsbuffer;   // N + 1 uints
			cl::Buffer itemsbuffer;     // `total` uints
			cl::Buffer countsbuffer;    // N uints, the first pass's answer
			cl::Buffer blocksumsbuffer; // one uint per work group, for the scan
			cl::Buffer totalbuffer;     // one uint: the grand total
			// One uint the DEVICE writes: whether the list it just built fits
			// in the room the host had allocated. Every kernel that would walk
			// the list reads it, so the question never comes back to the host.
			cl::Buffer guardbuffer;
			cl::Buffer targetsbuffer;    // N uchars: who gets a list at all
			cl::Buffer candidatesbuffer; // N uchars: who may appear in one
			unsigned total = 0;
			unsigned buffersfor = 0;    // particle count the buffers were sized for
			unsigned capacity = 0;      // what itemsbuffer currently holds
			unsigned blocksumsfor = 0;  // block count the scan buffers were sized for
			float radius = 0.0f;
			bool valid = false;
			bool hastargets = false;
			// The target mask is invariant, so it is uploaded on the first
			// build and kept. It used to be rebuilt as a fresh COPY_HOST_PTR
			// buffer on every step of every term.
			bool targetsuploaded = false;
			bool hascandidates = false;
		};

		// Walks the device's cell list the way a force kernel has to, and
		// returns the particles within `cutoff` of particle `i`.
		//
		// Public because it is what makes the grid testable. A neighbour
		// structure that quietly misses pairs does not crash and does not look
		// wrong: it just makes every term built on it too weak, by an amount
		// nothing reports. The parity test compares this against the O(N^2)
		// answer, which is the only way to see it.
		//
		// Empty when no grid has been built -- no non-bonded term is enabled,
		// or the box needed more cells than this build allocates.
		std::vector<unsigned> neighborsFromCellList(const CellGrid & grid, unsigned i,
		                                            float cutoff);

		// The grid, for the parity test to walk. One for every term; see the
		// CellGrid declaration for why.
		const CellGrid & cells() const { return _cells; }
		// The other two terms have grids of their own, at their own cell width
		// and holding only the particles they can interact with.
		const CellGrid & chargedCells() const { return _chargedcells; }
		const CellGrid & hydrophobicCells() const { return _hydrophobiccells; }

		// How many times the stored neighbours were rebuilt. Zero without a
		// skin, since there is then no list; otherwise far below the step count
		// or the list is not paying for itself.
		unsigned neighbourListRebuilds() const { return _listrebuilds; }


		// The stored neighbours of particle `i`, read back off the device.
		//
		// Public for the same reason neighborsFromCellList is: a neighbour
		// structure that quietly drops pairs does not crash and does not look
		// wrong, it just makes every term built on it too weak. Comparing the
		// forces it produces is far too blunt to see that -- a dropped pair
		// near the cutoff is worth almost nothing -- so the structure itself
		// has to be held against the O(N^2) answer.
		std::vector<unsigned> neighboursFromList(const NeighbourList & list, unsigned i);

		/// Measures the structure's box on the device. Returns false when a
		/// coordinate is not finite, exactly as the host pass it replaces
		/// does: a diverging structure has no box, and a frame measured around
		/// one describes nothing.
		///
		/// Public for the same reason neighboursFromList is: a reduction that
		/// quietly disagrees with the host pass does not crash and does not
		/// look wrong, it just sizes every grid slightly differently, and the
		/// only way to see that is to hold the two answers against each other.
		bool _measureBoundsOnDevice(float lo[3], float hi[3]);

		/// The same question _frameStillHolds answers, asked of the device.
		/// Public for the same reason: a frame check that disagrees with the
		/// host pass does not crash, it just re-measures the grid at different
		/// moments -- or fails to -- and a particle outside a frame is
		/// invisible to every walk without a word.
		bool _frameStillHoldsOnDevice(const CellGrid & grid);

		/// The same question _listsNeedRebuilding answers, asked of the device.
		/// Public for the same reason as the two above: a criterion that
		/// disagrees rebuilds too often, which only costs time, or too rarely,
		/// which silently drops pairs.
		bool _listsNeedRebuildingOnDevice();
		/// Records the positions the lists have just been built from.
		void _snapshotListReferenceOnDevice();

		/// Pushes the Particle objects' positions back down, so a test can
		/// move one and ask the device about it. Nothing in a run needs this:
		/// positions travel the other way.
		void uploadPositionsForTesting();
		/// Leaves every list's items array far too small, so that the next
		/// rebuild overflows it and the device has to fall back to the cells.
		/// There is no other way to reach that path: it needs a structure whose
		/// neighbour count jumps past the margin between two rebuilds.
		void starveListsForTesting() { _starvelists = true; }
		unsigned listOverflows() const { return _listoverflows; }
		/// Enqueues the one pass over the positions and the read of its two
		/// ints. Does NOT wait: the step's own finish() collects it.
		void _enqueueDeviceFlags();
		/// The cached answer to one question, or `absent` when the last
		/// evaluation did not ask it.
		bool _deviceFlagSaid(int bit, bool absent) const
			{
			return (_deviceflagsasked & bit) ? ((_deviceflags[0] & bit) != 0) : absent;
			}
		/// Whether every particle sits inside this grid's frame. Production
		/// reads the cached device answer and falls back to a host pass; both
		/// paths go through here, so a test holding this against its own walk
		/// over the positions is testing what the step actually consults.
		bool _frameStillHolds(const CellGrid & grid) const;

		const CellGrid & stericCells() const { return _cells; }

		const NeighbourList & stericList() const { return _stericlist; }
		const NeighbourList & electrostaticList() const { return _electrostaticlist; }
		const NeighbourList & hydrophobicList() const { return _hydrophobiclist; }

		// Wider than the CPU's 0.5 A, and for the reason the device makes
		// visible: the build is not the cheap part. Per-kernel profiling over
		// 1000 steps puts countNeighbours + fillNeighbours at 45% of all device
		// time on 023 and 58% on 024 -- on 023 building the coulomb list costs
		// 2.00 s against the 2.41 s of using it. Rebuilding every step, which is
		// what a skin of 0 forces, pays that twice over.
		//
		// A skin trades it for longer lists: fewer rebuilds, more entries read on
		// every step by every work item. Measured on four examples, three runs
		// each, backend order reversed between runs so no width sits always on a
		// cold or a hot machine:
		//
		//   skin (A)        0      0.5      1.0      2.0
		//   023        158.98  +27.1%  +30.0%   +22.4%     165 rebuilds / 1000
		//   024        301.20  +35.5%  +43.1%   +40.1%     188
		//   034        512.82  +38.3%  +37.3%   +36.4%       9
		//   042        523.56  +45.8%  +49.2%   +52.8%       3
		//
		// Every example gains, and 1.0 A is the optimum on two of them and
		// within 3.5% of it on the other two, so it is the default rather than
		// the per-example best. 024 crosses over from 0.85x the CPU to 1.22x.
		//
		// The earlier claim here -- "the build is parallel and costs little" --
		// came from comparing a tight list against walking the cells, which is a
		// different question and still answered the same way. What it never
		// tested was a list that SURVIVES a few steps.
		float defaultNeighborSkin() const override { return 1.0f; }




		cl::Context * getContext() ;
		static const char* oclErrorString(cl_int error);

		unsigned * _springparticlesindexes;
		void getOpenCLRessources();

	private :

		unsigned _nbparticlesocl;
		unsigned _nbspringsocl;


		float4 * _particlepositions;
		float4 * _particlevelocities;
		float4 * _particleforces;
		float4 * _particleexternalforces;
		float * _particlemasses;
		float * _particlecharges = nullptr;
		float * _particleradii = nullptr;
		float * _particleepsilons = nullptr;
		float * _particlehydrophobicities = nullptr;
		int * _particledynamic;
		int * _particletospringindexes;
		// Per particle, the largest |id1 - id2| over its own springs. The
		// non-bonded kernels use it to skip the exclusion scan for any candidate
		// further away than that in INDEX, which cannot be sprung to it. See
		// biospring_sprung_together in biospring.cl for why this is where the
		// cost of those kernels was going.
		unsigned * _particlespringspan;

		// The 1-4 CSR: AMBER's pairs three covalent bonds apart, laid out like
		// the spring CSR above (offsets of N+1 entries, ids sorted by owner,
		// one index span per particle) because the kernels scan it the same
		// way. Null and empty unless scale14.enable is set, which is what
		// makes the factor cost nothing in a run that does not ask for it.
		unsigned * _onefourids;
		int * _onefouroffsets;
		unsigned * _onefourspan;
		unsigned _nbonefourocl;



		Springocl * _springsocl;


		cl_int _err;


		vector< cl::Platform > _platforms;
		vector<cl::Device> _devices;
		cl::Buffer _inoutPositionBuffer;
		cl::Buffer _inoutVelocityBuffer;
		cl::Buffer _inoutForceBuffer;
		// Where the BONDED terms accumulate, so that they can run beside the
		// non-bonded ones instead of behind them. Two kernels doing
		// forces[tid] += ... at the same time would race; two kernels writing
		// two arrays do not. The integrators regroup the pair -- see
		// biospring.cl -- which costs one load and one store per particle and
		// no kernel of its own.
		cl::Buffer _bondedForceBuffer;
		// The bonded terms' own in-order queue. Apple's OpenCL has no
		// out-of-order queue (checked at run time), and several in-order queues
		// is the portable construct anyway: it is what CUDA streams are.
		cl::CommandQueue _queuebonded;
		cl::Event _forceszeroedevent;   // the integrator that cleared both arrays
		cl::Event _bondeddoneevent;     // the last bonded kernel of this step
		bool _forceszeroed = false;
		bool _bondedpending = false;

		cl::Buffer _inSpringBuffer;
		cl::Buffer _inSpringIndexesBuffer;
		cl::Buffer _inSpringSpanBuffer;
		cl::Buffer _inOneFourBuffer;
		cl::Buffer _inOneFourIndexesBuffer;
		cl::Buffer _inOneFourSpanBuffer;

		cl::Buffer _inExternalForceBuffer;

		cl::Buffer _inMassBuffer;
		cl::Buffer _inChargeBuffer;
		cl::Buffer _inRadiusBuffer;
		cl::Buffer _inEpsilonBuffer;
		cl::Buffer _inHydrophobicityBuffer;

		// IMPALA's two per-particle inputs: the solvent-accessible surface in A2
		// and the transfer energy PER UNIT of that surface in kJ.mol-1.A-2 (the
		// .ff's sixth column -- not the seventh, which is the pairwise
		// hydrophobic term). Uploaded once, since this port covers the STATIC
		// surface; a dynamic FreeSASA would have to re-upload _particlesurfaces.
		cl::Buffer _inSurfaceBuffer;
		cl::Buffer _inTransferBuffer;
		float * _particlesurfaces = nullptr;
		float * _particletransfers = nullptr;

		// A .dx map on the device: the cells, flattened row-major into one
		// float4 each -- the scalar in .x and the field PotentialGrid::
		// compute_gradient already derived in .yzw -- plus the frame needed to
		// find a cell from a position.
		//
		// Uploaded once. Both maps are read from their .dx at setup and nothing
		// changes them afterwards, not even MDDriver, so they never cross the
		// bus again. Held as CL_MEM_USE_HOST_PTR like every other input, so on
		// unified memory they are not copied at all.
		//
		// The frame carries one INVERSE STEP PER AXIS rather than a cell width,
		// because the maps are anisotropic: eleven of the twelve in the examples
		// have a different step on each axis. boxmax already carries
		// GridCoordinatesSystem's -1e-6.
		struct MapOnDevice
		{
			cl::Buffer buffer;
			cl_float4 * cells = nullptr;
			size_t cellcount = 0;
			cl_float4 origin = {{0.0f, 0.0f, 0.0f, 0.0f}};
			cl_float4 invstep = {{0.0f, 0.0f, 0.0f, 0.0f}};
			cl_float4 boxmin = {{0.0f, 0.0f, 0.0f, 0.0f}};
			cl_float4 boxmax = {{0.0f, 0.0f, 0.0f, 0.0f}};
			cl_int4 shape = {{0, 0, 0, 0}};
		};
		MapOnDevice _electrostaticmap;
		MapOnDevice _densitymap;

		// The per-particle weight each map is multiplied by: the charge for the
		// electrostatic one, the burying factor for the density one. Same
		// kernel, different weights.
		cl::Buffer _inBuryingBuffer;

		// Where the probe kernel scatters each particle's reaction on the probe,
		// for probegather to fold into one float4. Device-only: nothing reads it
		// on the host.
		cl::Buffer _probeForceBuffer;
		float * _particleburyings = nullptr;

		// Torsions: the quadruplets and their tables, plus a CSR from each
		// particle to the torsions it takes part in. See the torsion kernel for
		// why it gathers rather than scatters.
		cl::Buffer _inTorsionAtomsBuffer;
		cl::Buffer _inTorsionTableBuffer;
		cl::Buffer _inTorsionFamilyBuffer;
		cl::Buffer _inTorsionEnergyBuffer;
		cl::Buffer _inTorsionTorqueBuffer;
		cl::Buffer _inTorsionOffsetsBuffer;
		cl::Buffer _inTorsionEntriesBuffer;
		cl_uint4 * _torsionatoms = nullptr;
		unsigned * _torsiontable = nullptr;
		unsigned * _torsionfamily = nullptr;
		float * _torsiontableenergy = nullptr;
		float * _torsiontabletorque = nullptr;
		int * _torsionoffsets = nullptr;
		unsigned * _torsionentries = nullptr;
		unsigned _nbtorsionsocl = 0;
		unsigned _nbtorsionentries = 0;
		unsigned _torsionbins = 0;
		cl::Buffer _inDynamicBuffer;

		cl_context_properties * _contextproperties;
		cl::Context _context;
		cl::Program::Sources _source;
		cl::Program _program;
		cl::Kernel _kernelspring;
		cl::Kernel _kernelintegration;
		cl::Kernel _kerneldamping;
		cl::Kernel _kernelexternal;
		cl::Kernel _kernelblankcells;
		cl::Kernel _kernelbinparticles;
		cl::Kernel _kernelelectrostatic;
		cl::Kernel _kernelsteric;
		cl::Kernel _kernelhydrophobic;
		cl::Kernel _kernelelectrostaticfield;
		cl::Kernel _kerneldensityfield;
		cl::Kernel _kernelprobe;
		cl::Kernel _kernelprobegather;
		cl::Kernel _kernelimpala;

		// What one unit of a profiling timestamp is worth, in nanoseconds.
		//
		// OpenCL says those timestamps ARE nanoseconds. Apple's implementation
		// returns mach ticks instead, and on Apple Silicon a tick is
		// mach_timebase_info's 125/3 = 41.6667 ns, the 24 MHz timebase. Taking
		// them for nanoseconds under-reports every kernel by that factor --
		// measured 41.8 to 42.1 against a host clock on a kernel whose duration
		// was varied over three orders of magnitude, and it is why the kernels
		// looked like 0.9% of a step when they are most of it.
		//
		// CL_DEVICE_PROFILING_TIMER_RESOLUTION does not help: this device
		// answers 1000 ns, which is neither the resolution nor the unit.
		//
		// 1.0 anywhere else, where the spec is followed.
		double _profilingtickns = 1.0;

		// The kernels of one step, with the timer each one feeds, queried after
		// the step's single synchronisation instead of one at a time.
		//
		// The queue is in-order (created with CL_QUEUE_PROFILING_ENABLE alone),
		// so a kernel cannot start before its predecessor has finished and the
		// waits bought nothing: nine cl::Event::wait() and eighteen
		// getProfilingInfo() per step, blocking the host each time, for 0.27 ms
		// of actual kernel work on a 25069-particle system. Profiling info is
		// readable once an event has completed, which the blocking read at the
		// end of the step guarantees for all of them.
		std::vector<std::pair<cl::Event, double *>> _pendingevents;
		cl::Kernel _kerneltorsion;

		cl::KernelFunctor _kernelfunctorspring;
		cl::KernelFunctor _kernelfunctordamping;
		cl::KernelFunctor _kernelfunctorintegration;
		cl::KernelFunctor _kernelfunctorexternal;

		// ------------------------------------------------------------------
		// Cell lists
		// ------------------------------------------------------------------
		//
		// The device's answer to "which particles are near this one". See
		// biospring.cl for the structure: a linked list per cell, after
		// Bannerman's exercise 3.
		//
		// One per term. _cells holds every particle at the steric term's cell
		// width; _chargedcells and _hydrophobiccells hold their own subsets at
		// their own widths. Each term therefore walks the 27 cells around its
		// own and no more, whatever the other cutoffs are.
		//
		// The middle design, a single grid with a per-term stencil radius, was
		// measured against this one over 16 examples: see getCellWidthFor.
		//
		// Must match BIOSPRING_EMPTY_CELL in biospring.cl.
		static const unsigned EMPTY_CELL = static_cast<unsigned>(-1);

		CellGrid _cells;
		// The same frame binned over a subset: Coulomb walks only the charged
		// particles, the pairwise hydrophobic term only the hydrophobic ones.
		// One more cellhead array each, which is the memory this trades for not
		// walking past four beads in five.
		CellGrid _chargedcells;
		CellGrid _hydrophobiccells;
		CellGrid _hydrogenbondcells;


		NeighbourList _stericlist;
		NeighbourList _electrostaticlist;
		NeighbourList _hydrophobiclist;

		// Where every particle was when the lists were last built, and whether
		// building them is worth it at all -- see _updateNeighbourLists.
		std::vector<float4> _listreference;
		bool _listsarebuilt = false;
		// How many times the lists were rebuilt over the run. A list that is
		// rebuilt every step is a list that never served, which is the failure
		// mode a skin has to be checked against.
		unsigned _listrebuilds = 0;

		// Two different things, deliberately not one function.
		//
		// The GRID -- the cells, their width, the origin they are counted from
		// -- is a frame, and it does not move every step. What moves is which
		// cell each particle is in. Measuring the frame costs a pass over every
		// position; placing the particles in it costs two kernel launches. Only
		// the second is per-step work.
		//
		// The frame is remeasured when the device reports that a particle fell
		// outside it, which is a four-byte read rather than that pass.
		bool _measureCellGrid(CellGrid & grid, float width);
		void _binParticlesIntoCells(CellGrid & grid);
		// Measures `subset` its own frame at `width` and bins into it only the
		// particles the mask keeps.
		void _binSubsetIntoCells(CellGrid & subset, const std::vector<unsigned char> & mask,
		                         float width);

		// Who each term computes a force FOR (targets) and who may appear as
		// someone's neighbour (candidates). isDynamic, isCharged, isHydrophobic
		// and the probe's identity are all fixed for the run, so these are
		// built once rather than once per step -- and the same target mask
		// gates the force kernel, which is what keeps a static or uncharged
		// particle from walking a neighbourhood whose result nobody reads.
		struct TermMasks
			{
			std::vector<unsigned char> dynamic;            // steric targets
			std::vector<unsigned char> dynamiccharged;     // Coulomb targets
			std::vector<unsigned char> charged;            // Coulomb candidates
			std::vector<unsigned char> dynamichydrophobic; // hydrophobic targets
			std::vector<unsigned char> hydrophobic;        // hydrophobic candidates
			// Donors AND acceptors together, as targets and as candidates:
			// the hydrogen bond term filters roles inside its own kernels
			// rather than keeping two grids, because a hydroxyl is both.
			std::vector<unsigned char> hydrogenbond;
			unsigned builtfor = 0;                         // particle count they were built for
			};
		TermMasks _masks;

		// Everything the hydrogen bond term keeps on the device. It is unlike
		// every other pairwise term in that it CHOOSES its pairs and holds
		// them between steps, so the slots are device state rather than a list
		// rebuilt from the geometry. Nothing here comes back to the host: the
		// four rounds of the assignment run as kernels, so an interactive step
		// pays no transfer for it at all.
		struct HydrogenBondState
			{
			cl::Buffer donoroffsetbuffer;     // N + 1 uints, CSR
			cl::Buffer donorslotbuffer;       // one int per donatable hydrogen, -1 = free
			cl::Buffer acceptoroffsetbuffer;  // N + 1 uints, CSR
			cl::Buffer acceptorslotbuffer;    // one int per lone pair
			// N int4: x and y the two antecedents (-1 where there is none), z the
			// lobe mode, w the lobe angle in millidegrees. Every kernel that takes
			// it must declare int4 -- an int2 parameter compiles, reads the array
			// at half the stride, and silently answers with another particle's
			// antecedents.
			cl::Buffer antecedentbuffer;
			// THE GLYCOSIDIC FRAME, one int4 per particle, uploaded with the
			// same stride the kernels read it at. An int2 would have fitted the
			// two indices, and that is exactly the shape that broke this term
			// once before: hbondForce and hbondScore declared the antecedent
			// parameter int2 while the host uploaded int4, so the indices
			// deciding WHICH atoms the gradient lands on were read at half the
			// stride and named the wrong particles -- while the energies stayed
			// correct, because the energy never touches those indices.
			//
			//   x : the residue's C1', -1 if it has none
			//   y : its glycosidic N9/N1/C5, -1 if it has none
			//   z : 1 if THIS particle is a base atom, 0 otherwise
			//   w : unused, -1
			cl::Buffer glycosidicbuffer;
			cl::Buffer residbuffer;           // N ints
			cl::Buffer chainbuffer;           // N ints: chain NAMES, mapped to indices here
			cl::Buffer nearestbuffer;         // N ints, one round's proposal
			cl::Buffer strengthbuffer;        // N floats, what that proposal is worth
			cl::Buffer energybuffer;          // N floats, one per donor
			bool uploaded = false;
			};
		HydrogenBondState _hbond;
		NeighbourList _hydrogenbondlist;
		float * _hbondenergyper = nullptr;
		// Uploaded once: capacities, antecedents, residue and chain identity
		// are all fixed for the run.
		void _uploadHydrogenBondTopology();
		// The four rounds, entirely on the device.
		void _assignHydrogenBondPairsOnDevice();
		cl::Kernel _kernelhbondbreak;
		cl::Kernel _kernelhbondscore;
		cl::Kernel _kernelhbondconfirm;
		cl::Kernel _kernelhbondforce;
		cl::Kernel _kernelhbondrepulsion;
		cl::Kernel _kernelbaoabdrift;
		cl::Kernel _kernelbaoabkick;
		// The structure's bounding box, measured on the device. The host loop
		// this replaces is one of the three reasons the positions had to come
		// down every step; see _measureBoundsOnDevice.
		cl::Kernel _kernelsnapshot;
		cl::Buffer _listreferencebuffer;  // N float4: where the lists were built from
		unsigned _referencefor = 0;       // particle count the reference was sized for
		// Every question the host used to answer by walking the positions, in
		// one kernel over one pass -- see checkPositions in biospring.cl.
		//
		// Evaluated at the END of a step, in the same batch as the position
		// read and behind the same single finish(), so the next step reads the
		// answers from this cache and waits for nothing. That placement is the
		// design: the same kernels asked at the TOP of the step instead are a
		// SECOND synchronisation per step, measured at -3.6% on 023 and -20%
		// on 042 -- see _enqueueDeviceFlags.
		enum { BIOSPRING_BIT_FINITE = 1,
		       BIOSPRING_BIT_DRIFT = 2,
		       BIOSPRING_BIT_FRAME = 4,   // grid k is this bit shifted by k
		       BIOSPRING_MAX_FRAMES = 4 };
		cl::Kernel _kernelresetflags;
		bool _starvelists = false;      // tests only, see starveListsForTesting
		unsigned _listoverflows = 0;    // rebuilds the device had to refuse
		cl::Buffer _torsionScaleBuffer;
		float _uploadedtorsionscales[8] = {0};
		void _uploadTorsionFamilyScales();
		cl::Kernel _kernelmarklistusable;
		cl::Kernel _kernelcheckpositions;
		cl::Buffer _deviceflagsbuffer;
		cl::Buffer _framesbuffer;        // float4 per grid, .w = cell width
		cl::Buffer _framencellsbuffer;
		/// [0] the answer bits, [1] the first non-finite index. Zero means "no",
		/// which is the safe answer before the first step has produced one.
		int _deviceflags[2] = {0, 0};
		/// Which questions the last evaluation actually asked. A grid that had
		/// no cells was not asked about, and its bit must not be read as "no".
		int _deviceflagsasked = 0;
		/// The grids of the last evaluation, in bit order, so a caller can find
		/// its own answer. Compared by address: these are our own members.
		const CellGrid * _flaggedgrids[BIOSPRING_MAX_FRAMES] = {nullptr};
		cl_float4 _uploadedframes[BIOSPRING_MAX_FRAMES] = {};
		cl_int4 _uploadedncells[BIOSPRING_MAX_FRAMES] = {};
		bool _framesuploaded = false;
		int _gridFlagBit(const CellGrid & grid) const;
		cl::Kernel _kernelboundsblocks;
		cl::Kernel _kernelboundsfinal;
		cl::Buffer _boundsblocksbuffer;   // 6 floats per work group
		cl::Buffer _boundsfiniteblocks;   // one int per work group
		cl::Buffer _boundsbuffer;         // 6 floats: min xyz then max xyz
		cl::Buffer _boundsfinitebuffer;   // one int, 0 when a coordinate is not a number
		unsigned _boundsblocksfor = 0;    // block count the two above were sized for
		cl::Kernel _kernelscancounts;
		cl::Kernel _kernelscanblocksums;
		cl::Kernel _kerneladdblocksums;
		// BAOAB moves the positions BEFORE the forces are evaluated, so the
		// grids and the neighbour lists have to be measured on the moved ones.
		// The host only has last step's copy, hence this extra read -- the one
		// transfer the thermostatted path pays that the ordinary one does not.
		void _readPositionsBack();
		void _buildTermMasks();
		bool _buildCellList(CellGrid & grid, float width);

		// The stored neighbours of every enabled pairwise term, rebuilt only
		// when the positions have moved past half the skin.
		void _updateNeighbourLists();
		/// The grid walk's arguments, shared by the counting and the filling
		/// kernel because they walk the same neighbourhood.
		unsigned _setWalkArgs(cl::Kernel & kernel, const NeighbourList & list, const CellGrid & grid);
		void _buildNeighbourList(NeighbourList & list, float cutoff,
		                         const std::vector<unsigned char> & targets,
		                         const std::vector<unsigned char> & candidates,
		                         const CellGrid & grid);
		bool _listsNeedRebuilding();
		// The kernels that fill a list, held beside the force kernels.
		cl::Kernel _kernelcountneighbours;
		cl::Kernel _kernelfillneighbours;
		// The widest stencil any enabled term asks of cells of `width`.
		// The longest reach of any enabled pairwise term, in A: what the grid's
		// margin is measured against.
		float _largestPairwiseCutoff() const;

		// Refreshes the grid of every enabled non-bonded term.
		void _updateCellLists();



		cl::CommandQueue _queue;
		cl::Event _event;

		void checkErr(const char * name);
		static float distance (const float4 p1,const float4 p2) ;

		void computeOpenCLSprings();
		void computeOpenCLPositions();
		void computeOpenCLVelocities();
		void computeOpenCLMasses();
		void computeOpenCLCharges();
		void computeOpenCLStericParameters();
		void computeOpenCLHydrophobicity();
		// Flattens the .dx potential map into _electrostaticgridcells and fills
		// the frame beside it. Called once: the map never changes.
		// Flattens a .dx map into a MapOnDevice and fills its frame. Called once
		// per map: neither changes during a run.
		void computeOpenCLMap(MapOnDevice & map, const biospring::grid::PotentialGrid & grid,
		                      const char * what);
		void computeOpenCLBuryings();
		// Fills _particlesurfaces and _particletransfers, IMPALA's per-particle
		// inputs. Called once: this port covers the static surface.
		void computeOpenCLSurfaces();
		// Re-reads the accessible surfaces from the Particle objects and, if any
		// changed, sends them to the device. For --sasa-dynamic, where a worker
		// thread recomputes them during the run.
		void _refreshSurfacesIfChanged();

		// True when the membrane is the flat single one -- i.e. when no MDDriver
		// client has given any of the four double-membrane geometry parameters
		// a value. They default to 0 and only a client can change them,
		// mid-run, so this is re-read every step.
		bool _membraneIsFlat() const;

		// True when the impala kernel is the model the configuration asked for:
		// the flat sigmoid, or the .memb formulas the program was BUILT with.
		bool _membraneKernelApplies() const;

		// How many analytic membranes the program was compiled for, and the
		// OpenCL C they were compiled from.
		//
		// The count is what selects the kernel's geometry through
		// BIOSPRING_MEMBRANE_COUNT, so it is a property of the built program
		// and not of the force field: _membraneKernelApplies compares the two
		// rather than trusting either. The source is kept only to be printed
		// when the build fails, because a build log points at a line number in
		// a text that exists nowhere on disk.
		std::size_t _membranesinprogram = 0;
		std::string _membraneprogramsource;
		void computeOpenCLTorsions();

		// Sends the springs and the torsions down again, after something on the
		// host has changed them mid-run. Only Reaction does, and
		// only on the step a bond forms, so this is not per-step work.
		//
		// The buffers are RECREATED rather than written into: they alias the
		// host arrays through CL_MEM_USE_HOST_PTR, and those arrays are
		// reallocated at a new size and a new address. Every kernel argument is
		// set per step, so the next step picks the new buffers up on its own.
		void _reuploadTopology();
		// Just the springs, for a ramp: their REST LENGTHS change every step
		// while a new bond contracts, and the device holds a copy.
		void _reuploadSprings();

		// Which families the .msp turns on, as the bitmask the kernel takes.
		int _torsionFamilyMask() const;



		// The .msp's steric.mode as the kernel's integer. Resolved once rather
		// than compared as a string per step; see steric_shared.h.
		int _stericMode() const;
		void computeOpenCLDynamicState();
		void computeOpenCLForces();

		void computeParticleToSpringIndexes();

		/// Flattens each particle's 1-4 neighbour set into the CSR the kernels
		/// scan. A no-op leaving an empty list when scale14.enable is unset.
		void computeOneFourCSR();
		void _syncParticlesFromDevice();

		// The kernels replace computeForces(), which is where the CPU fills
		// _energies as a by-product of evaluating each term. Nothing did so
		// here, so a GPU run reported no energy at all -- not zero, absent --
		// and there was no way to compare the two backends on anything but
		// coordinates. These recompute what the device actually evaluated,
		// each from the same side of the integration as the CPU.
		void _computeEnergiesFromDeviceState();

		// Measured before the kernels run, reported after (_resetEnergies sits
		// between the two).

		// Per-particle energy, written by the spring and torsion kernels as a
		// by-product of the force they were already computing: an energy and a
		// force are the same function, one the derivative of the other, so once
		// the distance or the angle is in hand the second costs three flops or
		// one more lerp of the SAME table at the SAME index.
		//
		// Read back only on the steps that report it -- that part is not free,
		// being a transfer and a synchronisation.
		cl::Buffer _springEnergyBuffer;
		// Per-particle energy for the three PAIRWISE terms. They had none, so
		// the device reported no steric, no Coulomb and no hydrophobic energy --
		// only the terms whose kernels already wrote one (spring, torsion,
		// hydrogen bond) reached _computeEnergiesFromDeviceState.
		cl::Buffer _stericEnergyBuffer;
		cl::Buffer _electrostaticEnergyBuffer;
		cl::Buffer _hydrophobicEnergyBuffer;
		cl::Buffer _impEnergyBuffer;
		// The field's energy belongs to the SAME total as Coulomb's, as it does
		// on the CPU, so this one is summed INTO _energies.electrostatic.
		cl::Buffer _fieldEnergyBuffer;
		// The probe's own pair energies, per particle. Separate from the walks'
		// buffers because the probe's steric can be enabled while the pairwise
		// steric is not: adding into a buffer no kernel wrote would accumulate
		// stale memory. Summed on the host into the same totals the CPU uses.
		cl::Buffer _probeStericEnergyBuffer;
		cl::Buffer _probeElectrostaticEnergyBuffer;
		cl::Buffer _torsionEnergyBuffer;
		float * _springenergyper = nullptr;
		float * _torsionenergyper = nullptr;

		// Whether the step now running will have its energies reported.
		// An interactor has set a force that the device has not been given yet,
		// and: the device holds one that the host copy must stop repeating.
		bool _externalforcespending = false;
		bool _externalforcesneedclearing = false;

		bool _measuringthisstep = false;
		bool _willLogAfterThisStep() const
			{
			const unsigned rate = static_cast<unsigned>(getSampleRate());
			const unsigned next = static_cast<unsigned>(_nbiter) + 1u;
			if (rate == 0 || next % rate == 0u)
				return true;
			// And the LAST step of a finite run, whatever the rate. The CPU
			// computes its energies unconditionally, so after the same run()
			// getStericEnergy() answered with a real number there and with zero
			// here -- a caller reading the two could not tell a measurement it
			// had not asked for from one the device had refused to make. One
			// extra measured step in a whole run is not a cost worth that.
			const unsigned last = static_cast<unsigned>(getMaxIteration());
			return last > 0u && next >= last;
			}

		// Says once, at startup, which terms the .msp turns on that the device
		// does not evaluate. Silence there means a --opencl run quietly
		// computes different physics from the same .msp.
		void _warnAboutTermsTheDeviceIgnores() const;

		// Prints only what this backend measured (see SpringNetwork's).
		virtual void _displayFrameData() override;
		void _readBackHydrogenBondSlots();
		void wrappingOcl();
		void InitOcl();
		void createBuffer();
		static void convertSpringtoSpringocl(const Spring & spin, Springocl & spout) ;
		void computeRandomSet();
		virtual void getParticlePosition(unsigned i, float position[3]) const override;
		virtual unsigned getNumberOfParticles() const;
		virtual unsigned getNumberOfSprings() const;

		virtual void setForce(unsigned i, float force[3]) override;




		};
#endif
#endif
