BioSpring Simulation Parameter File (.msp file)
===============================================

Introduction
------------

The BioSpring simulation parameter file describes the parameters and settings of
the simulation. Its extension is `.msp`.

The syntax is:

    [Setting].[Parameter]<space>=<space>value

Example:

	viscosity.enable = 1
    
The parameters can be written in any order and none are compulsory as each
parameter has a default value.

You can comment a line using the # character.

Two mistakes are fatal rather than ignored, each reported with its line number: a parameter name
that does not exist (`SafeConfigurationReader: line N: invalid parameter "..."`) and the same
parameter given twice. A typo therefore never silently runs a different simulation -- and a group
this manual marks as *not implemented* cannot be left in a file "harmlessly".

Example of .msp file for BioSpring
----------------------------------

The following example file parameterizes a simulation run with a *2 fs* timestep
for *1000* steps. The viscosity is set to *0.1 Da.fs-1* and the steric 
interaction is set to the linear mode with a 8Å cutoff.These parameters are 
describe in the next section of this manual.

    #001_GKinase - Molecular Simulation Parameter file

   	#fs
   	simulation.timestep = 2.0
   	simulation.nbsteps = 1000
   	
   	#Da.fs-1
	viscosity.enable = 1
	viscosity.value = 0.1

   	#kJ.mol-1.A-2
	spring.enable = 1
	spring.scale = 1

	#A
	steric.enable = 1
	steric.gridscale = 1
	steric.cutoff = 8.0
	steric.mode = linear

General Simulation Parameters Description
-----------------------------------------

Define the steps and IO settings. The values written here are the default values.

* **simulation.timestep = 0.01** *(fs, float)* Timestep used in this run. The default is
`defaultConfiguration()`'s own value and not a recommendation: it sits far below anything usable,
so an `.msp` that forgets this line crawls instead of exploding. Every real run sets it -- see
*Choosing `--stiffness` and `simulation.timestep`* below for the measured values, **3.0 fs** on a
protein and **2.0 fs** on a nucleic acid, both at `--stiffness 650` kJ.mol-1.A-2.
* **simulation.nbsteps = -1** *(integer)* Number of simulation steps. The run stops after this step.
-1 defines an infinite run and you will have to kill the process manually. 
* **simulation.samplerate = 100** *(integer)* Frequence at which energies are printed on the standard
output.
* **simulation.neighborskin = -1** *(A, float)* Extra margin added to the steric, electrostatic
and hydrophobic cutoffs when a term builds its list of neighbour pairs. The list holds every
pair within `cutoff + skin`, so it stays valid until a particle has moved half the margin, and
is reused until then instead of being rebuilt. A negative value, the default, lets the backend
choose: **0.5 A on the CPU** and **1.0 A on the GPU**. `0` is a real setting and turns reuse
off, so every step rebuilds; on the CPU it falls back to walking the cells.

Reuse matters more than the exact margin, and it matters on both backends. On the GPU, median
steps/s over three runs of 1000 steps, against the same run at `0`:

| skin (A) | 023.Nucleosome | 024.CoarseGrain | 034.VirusCA | 042.FepA |
|---|---:|---:|---:|---:|
| 0 | 158.98 | 301.20 | 512.82 | 523.56 |
| 0.5 | +27.1 % | +35.5 % | **+38.3 %** | +45.8 % |
| **1.0** | **+30.0 %** | **+43.1 %** | +37.3 % | +49.2 % |
| 2.0 | +22.4 % | +40.1 % | +36.4 % | **+52.8 %** |

The optimum moves with how fast the structure drifts -- 023 rebuilds 165 times in 1000 steps at
1 A where the capsid rebuilds 9 -- but 1.0 A is the best of the four on two of them and within
3.5 % of it on the others, which is why it is the default.

The CPU wants a skin too, and a narrower one, so the two defaults differ on purpose:

| skin (A) | 023.Nucleosome | 024.CoarseGrain | 034.VirusCA | 042.FepA |
|---|---:|---:|---:|---:|
| 0 | 46.47 | 338.98 | 231.48 | 3846.15 |
| **0.5** | **+2.1 %** | **+4.6 %** | +57.1 % | +4.0 % |
| 1.0 | +0.6 % | +2.8 % | +58.8 % | +4.0 % |
| 2.0 | -5.5 % | +1.0 % | **+60.6 %** | +4.0 % |

0.5 A is the outright best on two of them and within 1.7 % on a third; 042's framerate print
quantises at 4000 steps/s, so its three margins are indistinguishable. Note 034: on the CPU any
margin at all is worth 57 to 61 %, which is what makes a list worth building there.
---
* **thermostat.enable = 0** *(boolean)* Turns the Langevin thermostat on. Off, the default,
`viscosity.value` is a pure brake: energy only ever leaves the system, so a run is a viscous
relaxation and not a dynamics at any temperature. Measured on 072.GK, the kinetic energy falls
from 15.93 to 0.63 kJ.mol-1 over 4000 steps -- 300 K on that system is around 10500.

  Its friction IS `viscosity.value`, not a second coefficient, so `viscosity.enable` must be on
too and setup refuses the combination otherwise. Friction and the random kicks are one physical
effect -- the solvent this model does not simulate -- and the fluctuation-dissipation relation
fixes the size of one from the other. Raising the viscosity therefore no longer just calms a
run: it couples it harder to the bath, in both directions, and the temperature it settles at is
unchanged.

* **thermostat.temperature = 300** *(K, float)* The bath temperature, used only when the
thermostat is enabled.

  The velocity update is the exact solution of the Langevin equation over one step,
`v <- c.v + sigma.xi` with `c = exp(-gamma.dt/m)`, not a first-order approximation of it, so the
temperature reached does not drift with the timestep. Measured on 042.FepA, asking for 300 K:

  | timestep (fs) | 2.0 | 1.0 | 0.5 | 0.25 |
  |---|---:|---:|---:|---:|
  | kinetic energy (kJ.mol-1) | 834.9 | 815.4 | 824.1 | 809.6 |

  The noise comes from a counter-based generator keyed on (step, particle, component), so a run
is reproducible from its seed, an OpenMP loop needs no per-thread state, and the CPU and the
device draw the SAME sequence -- which is what keeps the two backends comparable to the digit.

  **A timestep that was stable without the thermostat may not be with it.** The damping was
bleeding off the energy that makes a structure move; put it back and the integrator has to cope
with it. 072.GK ships with 3.0 fs and diverges at 300 K around step 3000, while 1.5 fs holds at
312 K indefinitely. The reported `Temperature:` line is there to be watched.
---
* **simulation.cellsize = 0** *(A, float)* Width of one neighbour-grid cell, for every term at
once. `0`, the default, gives each term cells the size of its own search radius, so each walks
the 27 cells around its own. Set it smaller to trade more cells walked for fewer candidates
tested, which pays on a dense structure: 041.Alphagalactosidase runs at 778 steps/s on the GPU
with the default and 844 at half its Coulomb cutoff. Set it larger on a hollow one, where most
cells are empty and visiting them is the cost. There is no value that suits every structure,
which is why this is a knob and not a heuristic.
---
* **pdbtrajectory.enable = 0** *(boolean)* Enables trajectory writing in pdb format.
* **pdbtrajectory.frequency = 100** *(integer)* Frequence at which frames are written.
* **pdbtrajectory.path = ""** *(string)* Name of the pdb trajectory file.
---
* **csvsampling.enable = 0** *(boolean)* Enables energies logging in csv format.
* **csvsampling.frequency = 100** *(integer)* Frequence of energy logging.
* **csvsampling.path = ""** *(string)* Name of the csv energies log.
---
* **xtctrajectory.enable = 0** *(boolean)* Enables trajectory writing in xtc format.
* **xtctrajectory.frequency = 100** *(integer)* Frequence at which frames are written.
* **xtctrajectory.path = ""** *(string)* Name of the xtc trajectory file.

The three writers share one rule: a frame goes out when the step counter is an exact multiple of
`frequency`, and that counter starts at **0**. So step 0 always produces a frame, and a run of
exactly `frequency` steps produces only that one -- `simulation.nbsteps = 1000` with
`frequency = 1000` writes a single-frame trajectory of the input structure.

`rigidbody.enable` and `rigidbody.enablesampling` together override `csvsampling.frequency` to
1000000 at setup: the line is then written at the end of every rotation about the insertion
vector, not on a step count.

Spring Network Parameters Description
-------------------------------------

Define how the spring network behavior. More details are given in the examples.

* **spring.enable = 0** *(boolean)* Enable spring forces.
* **spring.scale = 1.0** *(dimensionless factor, float)* Multiplier applied to the per-spring
stiffness (itself in kJ.mol-1.A-2, set at topology creation time by pdb2spn/editspn/mergespn's
`--stiffness` option). See doc/User_Manual.md for the usual literature value (~0.6 kcal.mol-1.A-2,
i.e. ~2.5 kJ.mol-1.A-2).
* **spring.cutoff = 15.0** *(Angstroms, float)* Currently unused: springs are created once, ahead of
time, by pdb2spn/editspn/mergespn's own `--cutoff` option (see there), not rebuilt at runtime from
this value.
---
---
* **dihedralphi.enable = 1** *(boolean)* Runtime on/off for the phi (backbone) torsions,
independently of psi/omega/chi. Only meaningful if the topology was actually built with
`-dihedralbackbone` (or `-dihedral`) in the first place -- a family not built has no torsions to
enable/disable either way. Defaults to enabled so an `.msp` written before this setting existed
keeps the same behaviour.
* **dihedralpsi.enable = 1** *(boolean)* Same as `dihedralphi.enable`, for the psi axis.
* **dihedralomega.enable = 1** *(boolean)* Same as `dihedralphi.enable`, for the omega
(peptide-bond) axis.
* **dihedralchi.enable = 1** *(boolean)* Same as `dihedralphi.enable`, for every side-chain
chi1-4 dihedral (the SIDECHAIN family in the `.bi.ff`).
* **dihedralplanarity.enable = 1** *(boolean)* Same as `dihedralphi.enable`, for the PLANARITY
impropers.
* **dihedralnucleicbackbone.enable = 1** *(boolean)* Same, for a nucleotide's alpha..zeta,
and for the 5'-OH and 3'-OH rotors of a chain end: those turn about the beta and epsilon axes
themselves, so they belong here rather than with the 2'-OH, which turns about C2'-O2'.
* **dihedralnucleicchi.enable = 1** *(boolean)* Same, for the glycosidic torsion and RNA's
2'-OH rotor.
* **dihedralnucleicsugar.enable = 1** *(boolean)* Same, for the four furanose ring bonds. A
family of its own rather than part of the nucleic backbone, because those bonds carry the sugar
pucker -- the single lever choosing the A or B helical form -- so its energy has to be readable,
and switchable, on its own. At build time it is opted in by `-dihedralbackbone`, not by
`-dihedralsidechain`: the chain runs *through* the ring (C4'-C3').

  These are not a refinement on top of the mesh, and they are not only about aromatic rings.
  Displace an sp2 hub by `z` out of its three substituents' plane: the three 1-3 distances do
  not change at all, and each bond changes by `z^2/2r`. Every pairwise distance among those
  four atoms is therefore an **even** function of `z`, stationary at `z = 0`, so a spring
  network's energy is `O(z^4)` -- it has no second-order stiffness in that mode at all, at any
  `--stiffness`. An improper's energy is `O(z^2)`.

  The mesh only holds a plane where the group is over-determined by a neighbour off it: a
  closed ring, or two overlapping `.rbody` groups. Where it is not -- a carboxylate, whose two
  oxygens appear in no other group -- the impropers are the only term doing the work.
  Ubiquitin, deviation from planarity in degrees, median (max), against OpenMM/amber99sb:

  | hub | AMBER | on, k=500 | on, k=100 | on, k=50 | off, k=500 | off, k=100 | off, k=50 |
  |---|---|---|---|---|---|---|---|
  | Asp CG | 0.02 | 0.04 | 0.03 | 0.02 | 6.20 | 17.35 | 24.31 |
  | Glu CD | 0.05 | 0.05 | 0.03 | 0.07 | 4.98 | 8.16 | 12.23 |
  | backbone C | 0.58 | 0.49 | 0.50 | 0.40 | 2.37 | 2.30 | 1.91 |
  | aromatic, Arg CZ, Asn/Gln | 0.04 | 0.02 | -- | -- | 0.01 | -- | -- |

  With the impropers on, planarity is **independent of `--stiffness`**; without them it is the
  mesh's job and it degrades as the mesh softens. That is what makes lowering `--stiffness`
  safe (see the next section). Widening the `.rbody` group instead was measured and rejected:
  it restores the plane but freezes the terminal torsion, because nothing beyond the hub's
  substituents can be reached without crossing the rotatable bond.

* **dihedralphi.scale = 1.0** *(dimensionless factor, float)* A multiplier on that family's
torsion energy and torque, and so for each of the seven others: `dihedralpsi.scale`,
`dihedralomega.scale`, `dihedralchi.scale`, `dihedralplanarity.scale`,
`dihedralnucleicbackbone.scale`, `dihedralnucleicchi.scale` and `dihedralnucleicsugar.scale`, all
`1.0` by default.

  It is the only way to weigh torsions against the rest of the model. `spring.scale` does reach
them, but the rigid-body mesh holding every bond and valence angle reads that same number, so
turning the torsions down with it turns the bonds down too.
* **dihedralphi.cutoff = 0** *(Angstroms, float)* Parsed, printed in the configuration dump, and
read by nothing -- as are `dihedralpsi.cutoff`, `dihedralomega.cutoff`, `dihedralchi.cutoff`,
`dihedralplanarity.cutoff`, `dihedralnucleicbackbone.cutoff`, `dihedralnucleicchi.cutoff` and
`dihedralnucleicsugar.cutoff`. Every dihedral family is an `EnergySetting`, which carries the
whole `enable`/`scale`/`cutoff` triplet, and a torsion is four named atoms rather than a search
radius.

**All eight default to enabled** (`defaultConfiguration()` sets them so deliberately): they are
an opt-OUT knob for isolating one family's contribution, not an opt-in feature switch, so
`-rigidbody ... -dihedral` needs nothing in the `.msp` to apply every family.

**They isolate a family's contribution; they do not undo the model.** Turning every one of them
off does *not* reproduce a topology built without the corresponding `pdb2spn` flags: a family
not requested at build time never gets a torsion or a NetCDF entry, so nothing at runtime can
bring it back.

To compare a rigid-body model against a bonded one, **build one `.nc` per stage**
(`--rigidbody` alone, then `+ --dihedral`) rather than toggling one `.nc` at runtime. See
`073.BondedStages` in the Biospring-Example repository, which does exactly that.

Bonds and valence angles have no `.msp` switch and no `pdb2spn` flag of their own: they are
held by the `--rigidbody` mesh at `--stiffness`. See `073.BondedStages`' README in the
Biospring-Example repository for
why the model is built that way, and for the `--stiffness` value it needs.

### Choosing `--stiffness` and `simulation.timestep`

The mesh is what limits the timestep -- verified, not assumed: with every torsion family
disabled the ceiling is unchanged (10 fs either way at k = 50), and `dt` tracks `1/sqrt(k)`
across the whole range. So the two settings are one choice, and the only question is how much
well fidelity a softer mesh costs.

**Use 650 kJ.mol-1.A-2, with `simulation.timestep = 3.0` on a protein and `2.0` on a nucleic
acid.** The rest of this section is how that was arrived at, and when to depart from it.

Measured by perturbing every chi1 (protein) or glycosidic chi (nucleic) by +40 deg off AMBER's
own bonded minimum, quenching 40 ps at `viscosity.value = 0.1`, and comparing every torsion
against OpenMM. `dt` is the largest value that survived 40 ps; cost is relative to the
recommended row at equal simulated time.

**What is being scored, and what is not.** A rotamer turns about a single bond and the mesh
must simply be rigid enough not to deform in its place. A furanose pucker is not a rotamer:
`nu1`, `nu2` and `delta` are ring coordinates, set by the ring's own bonds and angles, so the
mesh is their only support and they keep rewarding stiffness indefinitely -- see
`generate_ring_bonded.py`, which is the real answer to them. They are therefore reported apart:
the rotamers are the target, and the ring only has to stay a chemically sound furanose.

Ubiquitin, 1228 particles, against amber99sb. Its rings (Phe, Tyr, Trp, His, Pro) carry no
measured torsion -- chi2 turns about a single bond -- so there is nothing to separate:

| `--stiffness` (kJ.mol-1.A-2) | `timestep` (fs) | cost | median (deg) | p95 | within 10 deg | bond drift (A) |
|---|---|---|---|---|---|---|
| 250 | 4 | 0.75 | 1.15 | 9.98 | 95.0 % | 0.0022 |
| 500 | 3 | 1.00 | 0.85 | 7.27 | 96.2 % | 0.0013 |
| **650** | **3** | **1.00** | **0.75** | 6.99 | **96.6 %** | 0.0010 |
| 800 | 3 | 1.00 | 0.66 | 6.77 | 96.6 % | 0.0008 |
| 1200 | 2 | 1.50 | 0.82 | 7.13 | 96.6 % | 0.0006 |
| 1600 | 2 | 1.50 | 0.80 | 7.01 | 96.6 % | 0.0005 |

The protein has an interior optimum at 800: it is the last value that still runs at 3 fs, and
above it the timestep halves while the wells stop improving. 650 gives up 0.09 deg of median
for nothing else.

B-DNA duplex, 1270 particles, against amber14/DNA.OL15 -- rotamers (alpha, beta, gamma,
epsilon, zeta, chi; 252 angles) apart from the ring:

| `--stiffness` | `timestep` | cost | rotamers, median | within 10 deg | ring bonds (A) | ring angles (deg) |
|---|---|---|---|---|---|---|
| 250 | 3 | 0.67 | 2.00 | 94.0 % | 0.0266 | 7.90 |
| 500 | 2 | 1.00 | 1.40 | 94.4 % | 0.0163 | 7.51 |
| **650** | **2** | **1.00** | **1.30** | **93.7 %** | **0.0128** | 7.46 |
| 1000 | 1.5 | 1.33 | 1.17 | 94.4 % | 0.0087 | 7.33 |
| 2000 | 1 | 2.00 | 0.94 | 98.4 % | 0.0057 | 6.85 |
| 8000 | 0.5 | 4.00 | 0.67 | 100.0 % | 0.0028 | 5.80 |
| *AMBER itself* | | | | | *0.0013* | *5.12* |

RNA hairpin, 389 particles, against amber14/RNA.OL3:

| `--stiffness` | `timestep` | cost | rotamers, median | within 10 deg | ring bonds (A) | ring angles (deg) |
|---|---|---|---|---|---|---|
| 500 | 2 | 1.00 | 1.64 | 100.0 % | 0.0092 | 7.19 |
| **650** | **2** | **1.00** | **1.52** | **100.0 %** | **0.0079** | 6.48 |
| 1000 | 1.5 | 1.33 | 1.28 | 100.0 % | 0.0065 | 5.65 |
| 2000 | 1 | 2.00 | 1.06 | 100.0 % | 0.0045 | 3.88 |
| *AMBER itself* | | | | | *0.0004* | |

The nucleic rotamers are flat over the whole usable range -- 93.7 to 94.4 % on DNA from k = 100
to 500, and a clean 100 % on RNA from 500 to 2000 -- so there is no interior optimum there,
only a trade: everything that still improves with stiffness is the ring. RNA's ring is the
tighter of the two at equal k (0.0079 A against 0.0128) because the 2'-OH gives C2' one more
substituent, hence more 1-3 springs holding the ring closed.

So 650 is optimal nowhere and measurably worse nowhere, and it removes the need for three
values: it keeps each system's best timestep (3 fs and 2 fs), costs the protein 0.09 deg
against its own optimum, and holds the DNA ring 25 % tighter than 500 does.

**Depart from it** when the sugar pucker itself is the object of study: the ring wants 2000
(DNA 98.4 % of its ring coordinates, RNA 100 %) at half the speed. The right fix is the ring's
real bonded terms rather than a stiffer mesh -- with them, k = 250 beats k = 2000 at three
times the timestep.

Two things do *not* limit how far `--stiffness` can drop. The torsions do not: the timestep
ceiling is the same with them disabled. Planarity does not either, as long as the PLANARITY
impropers are on -- see `dihedralplanarity.enable` above, where the deviation is flat at
0.02-0.07 deg from k = 500 down to k = 50. What degrades is the mesh's grip on the torsion
wells themselves, and nothing else compensates for that.

`pdb2spn` applies this by itself: with `-rigidbody` and no explicit `-stiffness`, the default
is 650 rather than the generic 1.0, which suits a soft elastic network built from a distance
cutoff and does not hold a bond here, let alone a valence angle. An explicit `-stiffness` is
honoured whatever it says, so nothing that already passes one changes behaviour, and a
`-cutoff` network keeps its own 1.0.

Finally, `--rigidbody` takes every mesh spring's rest length from the **input structure's own
distances** (`RigidBodyBuilder` passes -1.0, meaning "use the current one"). Whatever geometry
the input has is thereby declared to be equilibrium. A torsion about a single bond does not
care, but a ring coordinate does: on an unminimised B-DNA the furanose pucker was frozen at
the input's value, putting nu1 31.6 deg off AMBER while raising `--stiffness` made it *worse*
(42.5 deg at k = 8000). Relax the structure under AMBER's bonded terms before building the
`.nc`, or the numbers above do not apply.
* **viscosity.enable = 0** *(boolean)* Enables a damping factor on the particles.
* **viscosity.value = 1.0** *(Da.fs-1, float)* Damping factor.

Force Field Parameters Description
----------------------------------

In addition to springs interaction, you can define steric (short-range)
and electrostatic (long-range) interactions. Steric interactions are simulated
by a linear repulsive force or a Lennard-Jones potential. Electrostatic interactions
are simulated by Coulomb equation.

A pre-computed electrostatic potential grid from APBS[1] can be used in some cases, as well as an
implicit membrane potential [2]. Both are shown by the examples that use them, in the
Biospring-Example repository: `011.DNAseI`, `012.MgSite_GK` and `021.Pax5` for the APBS grid,
`053.IMPALA_spheniscine`, `054.OmpA` and `057.TestIMP` for the implicit membrane.

* **steric.enable = 0** *(boolean)* Enable steric interaction.
* **steric.mode = linear** *(string)* Type of steric interaction Can be *linear, lennard-jones-8-6Lewitt, lennard-jones-8-6Zacharias, lennard-jones-12-6Amber*.
  `lennard-jones-8-6Amber` is the former spelling of `lennard-jones-12-6Amber`, still
  accepted: it is translated to the current name with a warning, so existing `.msp`
  files keep running the force field they ask for. Prefer the current name in new files.
* **steric.gridscale = 1** *(dimensionless factor, float)* Multiplier applied to steric forces
(steric stiffness in the *linear* mode is a fixed kJ.mol-1.A-2 constant in the code; the
Lennard-Jones modes use each particle's `epsilon`, in kJ.mol-1, from the .ff file).
* **steric.cutoff = 1** *(Angstroms, float)* Cutoff distance for steric calculation.
* **steric.radiusrule = default** *(string)* How a pair's two radii combine, for the
Lennard-Jones modes: *default, sum, geometric-mean, arithmetic-mean*. `default` means the law's
own rule, which is the rule of the parameter set that law was published with
(`STERIC_RADIUS_RULE_*` in `forcefield/energy/steric.hpp`). Set it explicitly only when pairing a
`.ff` with a law it did not come from, because **the `radius` column does not hold the same
quantity in every file**:

  | shipped `.ff` | what column 3 holds | rule its radii want |
  |---|---|---|
  | `amber*.ff` | AMBER's R\* = rmin/2, 0.6-2.0 A | sum |
  | `model.ff`, `CAonlyBaaden.ff`, `CAallresBaaden.ff` | bead radius, 2.6-3.9 A | sum |
  | `CAonlyLewitt.ff` | CA-CA **contact** distance, 5.0-7.4 A | geometric mean |
  | `CGZaccharias.ff` | its own parameterisation | product, inside the law |

  Each shipped file's header states its own. Getting it wrong is not subtle: summing Levitt's
contact distances puts a residue pair's minimum at 10-13 A where a real protein's closest
non-bonded CA pair is 3.71 A, and taking the geometric mean of AMBER's half-distances put two
carbons at 1.91 A instead of 3.82, which left nucleobases stacked 3.4 A apart with no minimum at
all -- the RNA hairpin's steric energy was -41.17 kJ.mol-1 where it should be -571.37. Zacharias'
law ignores this setting: its product on the radius is inseparable from its product on epsilon.
A multi-resolution network (a ribosome) needs both conventions at once, which is what made this
selectable rather than fixed.

  **Note that `steric.mode` defaults to `linear`, which is no Lennard-Jones at all**, so an
`.msp` that enables sterics without naming a mode never reads a `radius` column written as
rmin/2. The linear wall is soft: on Martini 3's large beads (rmin up to 5.28 A), with Coulomb on
at an 11 A cutoff and 300 K asked of the thermostat, glucokinase ran at 1377 K and two neutral,
unbonded beads were pushed from 7.69 A to 0.91 A -- where the same run under
`lennard-jones-12-6Amber` held 301.3 K.
---
* **coulomb.enable = 0** *(boolean)* Enables Coulomb interaction.
* **coulomb.scale = 1.0** *(dimensionless factor, float)* Multiplier applied to electrostatic
forces (charges, in elementary charge units *e*, come from the .ff file).
* **coulomb.cutoff = 16.0** *(Angstroms, float)* Cutoff distance for Coulomb.
calculation
* **coulomb.dielectric = 1.0** *(dimensionless, float)* Relative dielectric constant used in
Coulomb's equation.
* **coulomb.distancedependent = 0** *(boolean)* Makes the dielectric grow with distance,
`epsilon(r) = coulomb.dielectric * r` with r in Angstrom (Warshel & Levitt 1976), instead of
holding it constant.

  A constant 78 screens a pair at contact exactly as hard as one 30 A away, and that is wrong in
the direction that matters: no water fits between two atoms 3 A apart, so the short-range
interaction is barely screened in reality. Measured on a native alpha-helix hydrogen bond of
ubiquitin, the amide/carbonyl attraction is **-13.61 kJ.mol-1** unscreened and **-0.17 kJ.mol-1**
at a constant 78.

  Off by default: it changes every electrostatic energy in the model, so it is a modelling choice
and not a correction.

  **Honoured on both backends.** It used to be applied in `ForceField::computeElectrostaticEnergy`,
which the device never calls -- so `--opencl` read the key, took its dielectric from the same file,
and applied it as a CONSTANT. On `080/run_screened.msp`, the one shipped file that sets it, that was
143 700 kJ.mol-1 of electrostatic energy out of 376 672 at the first step, in silence; and it is the
worst case possible, since a dielectric meant as a slope (4.0) only means anything multiplied by r.
The choice now lives in `forcefield/shared/electrostatic_shared.h`, which both backends compile, and
`SpringNetworkOpenCL.ADistanceDependentDielectricReachesTheDevice` holds the two to each other.

  Measured against the sum in double precision on the 70S (279 676 particles, 1.3e8 pairs, scale14
off, dielectric 4.0, 16 A cutoff): both backends now hold **0.069 %** and agree with each other to
0.57 kJ.mol-1 out of -364 217. They did not. The CPU used to reach **2.26 %** there -- 8 472.66
kJ.mol-1 -- against the device's 0.068 %, and its steric energy was -52 574.25 kJ.mol-1 where the
device read -55 677.45, a gap of 3 101.62 that is now 0.02.

  That was never a disagreement about the law, nor the per-particle sum over the 935 neighbours each
particle has at that cutoff: it was the ONE running float total that takes an add per unique pair,
65 million of them into 1.8e5 kJ.mol-1, where a float's ulp is already 0.016 and the terms being
added are about 0.2. Every non-bonded total -- and the spring, torsion, hydrogen bond and kinetic
ones with them -- now accumulates in a double on both backends, rounded once into the reported
float at the end of the step. No force moved: a particle's force is the sum of its own ~900
neighbours, not of 65 million terms. See `SpringNetwork::_applyNonbondedPairScratch` and
`TestElectrostaticEnergySum.a_million_pairs_sum_to_their_double_precision_total`, which fails by a
factor of 10 if the accumulator goes back to float.

  What is left -- 0.069 % here, 0.26 % under a constant dielectric -- barely moved when the
accumulation widened (the device's own residual went from 247 to 251 kJ.mol-1), so it is not
summation. It is a difference between the engine's pair set and the reference script's, and it is
still unexplained.
---
* **scale14.enable = 0** *(boolean)* Applies AMBER's 1-4 scale factors -- `scnb` on the
Lennard-Jones, `scee` on the Coulomb -- to the pairs three covalent bonds apart.

  BioSpring excludes only SPRUNG pairs from the non-bonded terms and scales nothing, so without
this its 1-4 pairs are live at full strength. AMBER's are not, and its bonded parameters were
fitted with those factors in place. Measured on 075.RNAHairpin, the 983 1-4 pairs carry +891
kJ.mol-1 of Lennard-Jones unscaled against AMBER's own +449 on the same pairs -- the error is
exactly the missing factor of two -- and on 073's ubiquitin +3069 against +1536. With the factor
on, the model's 1-4 Lennard-Jones lands within 0.7 % of AMBER's on the RNA and 0.1 % on the
protein, in absolute kJ.mol-1.

  Off by default, because enabling it changes the energy of every network already built. No `.nc`
has to be rebuilt: the 1-4 pairs are derived at setup from the spring mesh itself, by perceiving
which of its springs are covalent bonds. That perception needs the mesh to BE a bond-and-angle
graph -- which a `--rigidbody` mesh is and a `--cutoff` mesh is not -- and it says so: a perceived
bond or angle pair that carries no spring is counted and reported as a warning. Measured against
the force fields the generators read, the derivation is exact: 419 of 419 bonds, 1165 of 1165
1-2/1-3 pairs and 983 of 983 1-4 pairs on 075 (amber14/RNA.OL3), 1236 of 1236 bonds and 3261 of
3261 1-4 pairs on 073 (amber99sb), with nothing invented and nothing missed.

  It costs a second scan per candidate pair, over its own CSR, next to the spring exclusion's.
Measured over 3000 steps:

  | | 072.GK | 073.ubiquitin | 034.VirusCA |
  |---|---:|---:|---:|
  | CPU, steps/s off then on | 223.2 / 205.2 | 477.9 / 442.2 | 453.8 / 451.1 |
  | GPU, steps/s off then on | 404.5 / 329.3 | 488.0 / 395.7 | 1748 / 1762 |

  8 % on a core and 19 % on the device for an all-atom network, and nothing at all on a
coarse-grain one, which has no covalent bond to perceive: the list is empty, the kernels get a
null pointer and the test is one comparison.

* **scale14.steric = 0.5** *(dimensionless factor, float)* AMBER's `1/scnb`. Used only when
`scale14.enable` is set.

* **scale14.coulomb = 0.8333** *(dimensionless factor, float)* AMBER's `1/scee`, i.e. 1/1.2. Used
only when `scale14.enable` is set.
---
* **electrostaticgrid.enable = 0** *(boolean)* Enable the APBS electrostatic potential grid.
Renamed from `potentialgrid`, which said only that it was a grid: `densitygrid` below is one
too. An .msp still using the old name keeps working and prints one deprecation warning per
obsolete group.
* **electrostaticgrid.path = ""** *(string)* Name of the APBS potential grid file in OpenDX format.
* **electrostaticgrid.scale = 1** *(dimensionless factor, float)* Multiplier applied to electrostatic
forces derived from the grid.

`electrostaticgrid` and `coulomb` are independent and may be combined: a receptor built with
`pdb2spn --charge 0.0` contributes only through the map, while explicitly charged particles
(ions, say) feel the map *and* each other pairwise, with no double counting. Pairwise cost
scales with the number of *charged* particles, not the total. Before this was fixed, enabling
the grid alone silently produced no electrostatics at all: its gate was Coulomb's own flag,
so the DX file was never even read.
---
* **densitygrid.enable = 0** *(boolean)* Enable density grid.
* **densitygrid.path = ""** *(string)* Name of the density grid file in OpenDX format.
* **densitygrid.scale = 1** *(dimensionless factor, float)* Multiplier applied to forces derived
from the density grid (e.g. a SAXS/cryoEM-derived envelope). Independent from steric.gridscale
and electrostaticgrid.scale.

Dynamic Hydrogen Bonds
----------------------

A hydrogen bond here is a Morse well in the donor-acceptor **heavy-atom** distance, weighted at
both ends by how well the bond lines up with the direction each side offers -- the donor's
hydrogen standing in as "away from the antecedent", the acceptor's lone pairs standing in the
same way (`forcefield/shared/hbond_shared.h`). There is no explicit hydrogen in the model, and
the pairs are **not** fixed: they are re-assigned from the neighbour grid as the run goes, so a
bond can break and another form. For springs that cannot break, see `pdb2spn --static-hbond`
instead.

The well's own three parameters are compiled in rather than `.msp` settings: De = **16.7
kJ.mol-1**, re = **2.90 A**, a = **1.34 A-1** (`forcefield/ForceField.h`). `hbond.scale` is the
only handle on the depth.

* **hbond.enable = 0** *(boolean)* Enable the dynamic hydrogen-bond term.
* **hbond.scale = 1.0** *(dimensionless factor, float)* Multiplier on the well depth and on the
force. `1.0` means the 16.7 kJ.mol-1 above.
* **hbond.cutoff = 7.0** *(Angstroms, float)* Sizes the cells of this term's own neighbour grid.
It is the practical range of the Morse well -- under 1 % of the depth is left beyond ~7 A at the
shipped De/re/a -- and not a long-range, electrostatics-style cutoff.
* **hbond.path = ""** *(string)* The donor/acceptor table, a `.hbond` file: see
`data/reducerules/ProteinDonorAcceptor.hbond`, `DNADonorAcceptor.hbond` and
`RNADonorAcceptor.hbond`. It classifies each atom by its **group name**, the first column of the
`.grp` the network was reduced with, so there is nothing to translate in the `.msp`. Empty leaves
every atom neither donor nor acceptor, and the term with nothing to do.
* **hbond.log = ""** *(string)* Where to write the list of bonds actually held, one line each, at
every sample step. Empty writes nothing. A total energy and a bond count cannot say WHICH bonds
are held, and that is the only thing that settles a disagreement about pairing: a fully extended
chain reports a perfectly healthy count made entirely of contacts between neighbouring residues.

* **hbond.releasesprings = 1** *(boolean)* What happens to a **spring** that joins a pair this
term would have bonded. The assignment refuses any sprung pair, since a spring and a bond on one
pair would count one interaction twice -- which left the spring holding a pair the term exists to
form and break, and a spring never breaks. A PDB whose `CONECT` records declare its hydrogen bonds
produces exactly that: 47 of them on `073.BondedStages`, 48 base-pair bonds on `074.DNADuplex`, 9
on `075.RNAHairpin`. With this on, each such spring is released -- it stops pulling, and its pair
returns to the steric and Coulomb terms -- and the term takes the pair. Measured at step 200 of
`074.DNADuplex`'s `full_dynamic_hbond.msp`, in kJ.mol-1: hydrogen bond **-102.88 -> -624.22**,
spring 754.49 -> 764.05, electrostatic 7.67 -> 127.10, steric -2799.61 -> -2755.68, and the residue
pairs holding **three** bonds -- a G.C pair -- went from 2 to 7. Only pairs the term would actually
have bonded are released: the test is the Morse well's own sign, so a mesh spring shorter than the
well's minimum, where the potential is repulsive, is left alone (`071.RigidBodyDihedralHydrogenBond`
releases nothing at all). It can act only where `hbond.enable` and `spring.enable` are both on, so
any other `.msp` keeps its trajectory to the bit. Set it to **0** to keep a sprung pair sprung,
which is what every run before this option did.

### Isostericity (nucleic acids)

A **reduction**, in [0, 1], on a pair of nucleotides whose base pair does not sit where a
Watson-Crick pair sits *with respect to its own backbone* -- the C1'-C1' distance and the two
glycosidic angles. It exists because the pairing term provably cannot see the difference: the
distance and both angles are preserved exactly when the partner is turned 180 deg about the
donor-acceptor axis, measured at **-0.00 +/- 0.01 kJ.mol-1** over 49 bonds, so without this a
mirrored pair scores like the real one.

* **hbond.isostericity = 0** *(boolean)* Enable the reduction. Off by default, because it is a
factor on an already-calibrated depth: every existing `.msp` keeps the trajectory it had.
* **hbond.isostericitytwosided = 0** *(boolean)* Whether the **distance** acceptance is a window
(`1`, both sides) or a floor (`0`, the default, long distances unpenalised). A window is wrong for
anything dynamic and measurably so: two bases on their way to pairing are FURTHER apart than the
centre, so the Gaussian switches the well off during the approach -- the factor is 0.157 at a
C1'-C1' of 12.5 A, 7e-4 at 14.5 A, and zero at the 18.6 A a free tRNA starts from. The parasites
this term exists to reject are SHORTER than a real pair, not longer:

  | form | native/parasite | approach kept |
  |---|---:|---:|
  | window (`= 1`) | 7.3 x | 5.3 % |
  | **floor (`= 0`, default)** | **7.0 x** | **100.0 %** |

  The window is kept only to reproduce the measurements that were made with it.
* **hbond.isostericitydistance = 10.46** *(Angstroms, float)* The Watson-Crick C1'-C1' centre,
measured on 8PKL over 1121 strict pairs (10.46 +/- 0.59 A).
* **hbond.isostericitylambda = 54.9** *(degrees, float)* The glycosidic-angle centre, same
measurement (54.9 +/- 5.6 deg).
* **hbond.isostericitydistancewidth = 1.5** *(Angstroms, float)* Gaussian width on the distance.
* **hbond.isostericitylambdawidth = 18.0** *(degrees, float)* Gaussian width on the angle.

  The two widths are **not** the standard deviations above. They were scanned against the native,
mirror and non-canonical populations at once, and came out wider, so that a real pair keeps 84 %
of its well while its mirror keeps 4.7 %.

Reaction
--------

A chemical step and the mechanical work it delivers, declared together in a `.react` file.
Replaces `peptidebond` and `powerstroke`, which were two halves of one thing: the reaction fired
on geometry -- a distance, an angular weight at both ends, a dwell -- while the stroke that would
have converted its energy fired on a STEP NUMBER, and the two never spoke.

Everything that describes the chemistry is in the file, so only numerics are left here. The file
carries two templates: `PRE` declares the atoms, their attack sites, the approach that is measured
and the criteria; `POST` declares the product's internal coordinates, which springs it makes, what
leaves, and the work it delivers. A record offered to the wrong template is a read error, and so
is a `PAIR` end with no `SITE` whenever a `WEIGHT` is asked for -- the `.psite` this replaces
SKIPPED its angular factor when a site was absent, and a factor that can only reduce a score,
skipped, passes the end: a table missing one line made that residue's bonds form **more** readily
than a declared one, and said nothing.

Shipped templates live in `data/reducerules/`: `ProteinPeptideBond.react` and
`NucleotideHydrolysis.react`, the latter covering ATP and GTP at once because a label resolves on
the atom name and both carry `PA`, `PB`, `PG` and `O1A`..`O3G`.

* **reaction.enable = 0** *(boolean)* Enable the term. Off, and with no path: forming a covalent
bond is never something an `.msp` should start doing because it was left on.
* **reaction.path = ""** *(string)* The `.react` file. Its grammar is documented in the shipped
templates' own headers, which is the one place it is written down.
* **reaction.group = ""** *(string)* Which reaction in that file, by the name its `REACTION`
record gives. A file may carry several; a run fires one.
* **reaction.stiffness = 650** *(kJ.mol-1.A-2, float)* What the new springs get. Here and not in
the file because it pairs with the global spring stiffness and the timestep, not with the
chemistry.
* **reaction.naming = ""** *(string)* The `.grp` the network was REDUCED with, for a topology
built before the reduction recorded what it renamed. A current one needs nothing: the name before
the renaming is in the `.nc`, put there by the only code that had the `.grp`.
* **reaction.log = ""** *(string)* Parsed, printed in the configuration dump, and **read by
nothing** -- like `spring.cutoff` above. The per-step view of the gate goes to the standard-output
frame block instead.

  **The product's geometry is three numbers, not fifteen.** Six points have fifteen pairwise
distances, enough to fix them up to a reflection, so a table of fifteen determines omega -- and the
first version of the peptide bond used one, from a fully idealised trans plane. It came out 17.3
degrees from trans with the six atoms 0.195 A off coplanar, because six of those pairs are internal
to one residue, already sprung, and keep whatever length the structure gave them. `POST` therefore
declares only `LENGTH`, the `ANGLE`s and the `TORSION`, and the mesh is BUILT from them.

  **`ENERGY` is where the chemistry gets its energy, and without it nothing accounts for the
work.** A reaction in this engine converts energy only by changing the potential's parameters:
mechanical energy lives in the potential's own terms and nowhere else. Left to itself, the ramp
that draws a new bond's REST LENGTH from where the atoms are to where the product wants them is an
external agent with no budget. Measured on 1QRA against a `reaction.enable = 0` control sampled
every step, pulling the attacking oxygen from 3.98 A to 1.61 A at 650 kJ.mol-1.A-2 put **+1906
kJ/mol** of strain and **+1446 kJ/mol** of heat into the protein by step 200, while the chemistry
itself -- seven charges rewritten -- was worth **-2.43 kJ/mol**. A reaction that consumes energy
and heats the system cannot be used to watch chemical energy become mechanical, and anything that
moves afterwards was moved by the ramp.

  So a declared `ENERGY` changes how a new bond is made. It is born AT the product's rest length,
with the stiffness that makes the strain it holds there equal the declared number:

      k = ENERGY / sum over the drawn springs of 0.5 * (born - target)^2

and nothing touches it again while it does its work. The spring releases exactly the declared
energy as it pulls -- mechanical work, from one parameter set fixed at the firing step. Measured:
`ENERGY 30.5` gives +30.47 kJ/mol of spring energy on the step after firing, against the same
control. It is soft on purpose (7.68 kJ.mol-1.A-2 for 092, a few tens of pN) and is stiffened to
`reaction.stiffness` only once the atoms have ARRIVED within 0.1 A of the product length, where
the change costs at most 3 kJ/mol. Applying it on a clock instead, to a spring still 4.9 A out,
is 7800 kJ/mol in one step: measured, the run reached 2.3e12 kJ/mol ninety steps later.

### Breaking a bond: `BREAK <label> <label> [<dissociation energy>]`

  A harmonic spring cannot break. The further it is stretched the harder it pulls, for ever, so a
reaction has to REMOVE one -- and removing it is what costs. Deleting a spring also drops a
non-bonded exclusion, and the pair then meets the full steric wall of its own neighbour in one
step; this tree has already paid that bill once, "325 K to 3.8e+18 K on the step a bond formed".
The protection is to drag the rest length outward to steric contact FIRST, so that when the
exclusion goes the pair is already clear of it. That is what `BREAK` with two tokens does, and it
leaks in both halves, each measured on 1QRA's hydrolysis against a `reaction.enable = 0` control:

  * **the drag does work** the declared energy never paid for. The structure resists, the ramp
    pushes anyway, and the force it exerted on the way has already gone into the atoms: **+1906
    kJ/mol** of strain and **+1446 kJ/mol** of heat.
  * **the deletion destroys.** `releaseSpring` sets the stiffness to zero and whatever was still
    stored leaves the potential: **256.74 kJ/mol** on that run.

  **A third token gives that bond a dissociation energy, in kJ.mol-1, and it becomes a Morse well
instead.** A Morse well is the harmonic law at the bottom and flattens to `De` when stretched, so
the bond breaks by being PULLED: nothing is dragged out, nothing is deleted, and because the term
stays in the spring list the pair stays excluded, so no wall is met either. The cost of breaking is
bounded by `De` and declared. This is the route IFF-R takes (*Nat. Commun.* 2024), which replaces a
harmonic force field's bond terms by Morse wells fitted to the harmonic near equilibrium and to the
dissociation energy, with nothing else touched; it keeps the template for bond FORMATION, exactly as
`BOND` does here.

  **`De` and the stiffness are ONE choice**, through

      alpha = sqrt(k / (2 * De))

which is what makes the two laws share a curvature at the minimum, so a converted spring does not
change strength at the moment of conversion. IFF-R reports `alpha = 2.1 +/- 0.2 A-1` for many
chemical bonds, and that band is reproduced by this tree's own force constants: `De = k/(2.alpha^2)`
lands within -22 % to +17 % of handbook bond dissociation energies on C-C, C-N, C-O, C-H, O-H and
P-O, and the `alpha` each of those would need to land exactly is 1.86 to 2.27 A-1. So the depth
follows from the `STIFFNESS` records a `.bi.ff` already carries, and no new table is needed for an
ordinary bond. The consequence for a mesh at the uniform 650 kJ.mol-1.A-2 is that a well of the
right WIDTH can only be 73.7 kJ/mol deep, where AMBER's own constant for a P-O, 3464, admits 392.7:
**a Morse that is both the right depth and the right width needs `-bondstiffness`.**

  **It is an effective depth, not a handbook bond energy, for a scissile bond.** A real P-O is
500-600 kJ/mol, which at 300 K is 240 kT and would never break thermally -- correctly, since bonds
break catalytically and not by agitation. A hydrolysis is exergonic by only -30.5 kJ/mol because its
products are stabilised by solvation and resonance that an implicit solvent does not contain, so
that difference has to be put in by hand: as an asymmetry between the well that breaks and the well
that forms, and not as `De` itself. Calibrating it is the same concession EVB makes for its
off-diagonal coupling, which is fitted to experiment because a classical force field cannot predict
it.

  **What a Morse well does NOT do**, and the engine reports both: it lets ITS OWN bond break and
says nothing about the other springs on the same two atoms. `-rigidbody` puts a spring across every
valence angle as well as every bond, so the 1-3 pairs of the angles that used the broken bond as a
leg still tie the two sides together -- `(degree of a - 1) + (degree of b - 1)` of them, four on
this rupture, holding up to **210 kJ/mol** against 4 to 16 for the control. Nothing deletes them and
their energy stays in the potential, so they are not a leak -- but calling them a mere restraint was
wrong, and `PLACE` below is what measured it: they are the single reason a placed product springs
back. An angle whose bond is gone is not an angle.

  **A bond the declared energy cannot close stays open, and the engine says by how much.** This is
the honest outcome and it is a result about the reaction, not a failure: 30.5 kJ/mol spread over
the 2.37 A an attacking oxygen has to travel buys 7.68 kJ.mol-1.A-2, which does not move it
against a network built as a rigid cage from one structure. Forcing it would be the ramp again.

  `ENERGY` is the energy the reaction RELEASES, so it is positive and a negative one is refused:
a condensation of two free amino acids is +8 to +16 kJ/mol uphill and has nothing to give. Such a
reaction declares no `ENERGY`, its bond is closed by the geometric ramp, and the warning that
prints says the work is unaccounted.

  **`ENERGY` never scales a `MESH`.** It scales a `STROKE`'s targets toward the length each spring
actually has, by one factor sqrt(ENERGY / raw); on a mesh that is exactly the operation above, and
it makes the pairwise distances unrealisable by any arrangement of its atoms. A `STROKE`'s springs
already exist and carry no realisability condition. A reaction spends its energy ONCE: where a
`STROKE` is declared it takes it, and the bonds are then made the old way. A stroke is only worth
its energy on a mode soft enough to yield -- measured on one VirB2 subunit, nine springs across a
44-77/78-112 hinge, 50.00 kJ/mol armed closed it by 0.0007 A, the fold's effective stiffness there
being 1.4e6 kJ.mol-1.A-2. 50 kJ/mol over 2.65 A is 18.9 kJ.mol-1.A-1, so the mode has to be softer
than 7 kJ.mol-1.A-2, measured BEFORE.

  **The engine prints the budget and the control is what separates it.** Every firing reports the
surface gap one step later, the budget term by term over the ramp, and how much of the travel a
stroke asked for actually happened. The gap carries one step of the network's own drift -- tens of
kJ/mol on a structure that has not equilibrated -- so the examples run a second time with
`reaction.enable = 0` and subtract term by term. Up to the step the reaction fires the two
trajectories are identical to 0.00 kJ/mol, which is what makes the subtraction exact.


Implicit Membrane (IMPALA)
-----------------

Particles with their transfer energies preconfigured via pdb2spn (using the forcefield and reducerules options) can interact with an implicit membrane according to the IMPALA model.

* **impala.enable = 0** *(boolean)* Enable IMPALA membrane interaction.
* **impala.scale = 1.0** *(dimensionless factor, float)* Multiplier applied to IMPALA forces
(particle transfer energies, in kJ.mol-1, come from the .ff file, see pdb2spn's forcefield/reducerule
options).
* **impala.path = ""** *(string)* A `.memb` file of analytic implicit membranes. Empty keeps the
single **flat** membrane BioSpring has always had -- mid-plane `z = 0`, normal `+z`,
`z0 = 15.75 A` -- and biospring **warns** which geometry it fell back to, because the term's name
does not tell you where the bilayer is. Every `.msp` written before this key therefore reads the
same; the warning is the only new output.

### Placing the product: `PLACE <departure>`

  **A reaction can be geometrically impossible while being energetically favourable, and on a
hydrolysis it is.** What holds an attacking oxygen 3 A from the phosphorus it is to bond to is the
12-6, not the mesh: there is a steric minimum right there, and every method that tries to pull the
atom in alone stops at it. Measured on 1QRA with the reacting pair excluded exactly as the reaction
excludes it, moving that one oxygen to the product's 1.61 A costs **2544 kJ/mol** along the apical
axis and 6048 along the direction it actually sits (16.3 degrees off), its worst neighbour being an
oxygen OF THE PHOSPHATE ITSELF at 1.86 A where a real phosphate has 2.5. The destination is
occupied, so no amount of declared energy, and no well of any depth, will put an atom there.

  Moving the whole group is a different question, and the answer is a window:

| departure | P-O3B | steric | worst neighbour |
|---|---|---|---|
| 0.00 A | 1.65 A | 390.9 kJ/mol | 2.30 A |
| 0.30 A | 1.95 A | 70.5 kJ/mol | 2.59 A |
| **0.60 A** | **2.25 A** | **-4.9 kJ/mol** | Lys16 at 2.64 A |
| 1.00 A | 2.65 A | 71.2 kJ/mol | 2.33 A |
| 1.40 A | 3.05 A | 808.7 kJ/mol | Thr35 at 1.23 A |
| reactant | 1.65 A | **+481.0 kJ/mol** | |

  So `PLACE <departure>` moves the electrophile's group -- the centre, the atoms bonded to it except
the one `BREAK` names, and the nucleophile -- to a free tetrahedral centre displaced along the
apical axis by `departure` angstroms. The geometry is hardcoded for a tetrahedral centre exactly as
the peptide-plane reference is for a peptide bond, and for the same reason: a `.bi.ff` carries force
constants and torsions and no equilibrium lengths at all. **The moved atoms' velocities are zeroed**,
because a jump the integrator did not make leaves momenta pointing at the old geometry; SF2MD
(bioRxiv 2021) does the same for its released phosphate, and builds its product geometry with QM/MM
for want of a classical way to do it.

  **The group's own springs are re-rested to where they now are, the ones that span the cut
included, and that half is not optional.** Re-resting only the springs INTERNAL to the group
released 5.87 kJ/mol while the spring term still rose by 1093, and the placement was ejected in
40 fs: the new bond reached 1.75 A, the closest any other method got, and sprang out to 5.20 while
the broken one closed to 1.36 A, tighter than its own rest length. Including the spanning 1-3 pairs
releases 1113.14 kJ/mol instead, and the surface gap goes from +289 kJ/mol to **-738.65**. This is
the Class II warning in *Nat. Comput. Mater.* 2025 -- removing a dissociated bond releases the energy
of the 3- and 4-body terms built on it -- arriving from the other direction.

  **A placed bond has no ramp**, because a placement IS the arrival: the ramp rewrites every rest
length each step from the value recorded BEFORE the placement, which undoes the re-resting on the
next step and then drags a freshly stiffened spring towards a geometry 0.6 A away. Measured:
divergence at step 640 with 3.9e25 kJ/mol of spring energy. A placed bond is also checked for
arrival every step rather than once its ramp is over, since it arrives immediately; a bond drawn in
slowly keeps the old behaviour, because mid-ramp it can sit inside the arrival window of an
equilibrium that is still moving, and stiffening there would hand the ramp a stiff spring to drag
the rest of the way.

  Measured end to end, over the 200 frames of a 2 ps run, on two proteins and two nucleotides:

| | Ras / GTP | actin / ATP |
|---|---|---|
| new bond | 1.78 +/- 0.09 A | 1.76 +/- 0.04 A |
| below 2.0 A | 98 % of the film | 100 % of the film |
| scissile bond | 2.27 +/- 0.07 A | 2.25 +/- 0.05 A |
| erased | 1.07 kJ/mol | -- |

  **What the gap does NOT measure is the chemistry.** On Ras the placement drops the potential by
738.65 kJ/mol and on actin by 17.85, and the whole difference is steric: -807 against -224. The
difference between the inputs is that actin's was energy-minimised and 1QRA's is a raw crystal
carrying +481 kJ/mol of steric strain around its gamma phosphate. On a clean input a placement costs
very nearly NOTHING, which is the honest reading of the mechanism: it puts the system in the
product's geometry without offering it energy, and what the chemistry is worth stays to be declared
separately, through the depth of the wells and their asymmetry.

### Giving the reaction a reverse: `MORSE <label> <label> <depth>`

  **A harmonic spring cannot break, so a reaction that only makes them is a
ratchet.** `BREAK` gives a well to a bond the reaction DESTROYS; this gives one to
the bond it MAKES, so the same bond can come apart again. Measured on 096's soup
of free amino acids: 18 of its 24 molecules were bonded within 50 ps, where
equilibrium puts about 0.4 % of them in a dipeptide. That is not a displaced
equilibrium, it is the absence of one.

  **The well is dug once the bond has ARRIVED, not at its birth**, and the reason
is the same property that makes a Morse break at all: it is flat far from its
minimum. A bond born as a well would never be drawn in, because the force would
fall off faster than the ramp closes the gap. So the conversion happens where the
ramp ends, with the bond already at its declared length, and the engine reports
the depth, the `alpha` it implies, and how many kT that is at 300 K.

  **The depth is the enthalpic side of the reverse, and its order of magnitude
follows from the rate you want.** The barrier to dissociation IS the depth, so
the rate goes as `nu.exp(-De/kT)` with `nu` a bond vibration, of order 10 per
picosecond. Over 50 ps that is about 500 attempts, so one break per bond needs
`De/kT` near 6.2, which at 300 K is **about 15 kJ/mol**. That lands close to the
+8 to +16 kJ/mol a condensation of two free amino acids is uphill by, and the
proximity is not a coincidence: both are the same reverse reaction seen from
different sides.

  **What it does NOT buy is realism in the rate.** A real peptide bond does not
come apart in picoseconds either -- its hydrolysis has a half-life of about 400
years at 25 C (Radzicka & Wolfenden) -- so a model that makes bonds in
picoseconds AND breaks them in picoseconds is not closer to the chemistry, it is
differently wrong. What the reverse buys is that the bond count reaches a
PLATEAU instead of consuming every molecule in the box, which is what makes a
forward rate measurable at all, and that the reaction stops being thermodynamic
nonsense in direction.

### Breaking is a SECOND RULE, not the first one run backwards

  **Forming a bond and breaking one are two reactions.** A peptide bond is formed
on the ribosome from an ACTIVATED ester -- the amine attacks, the tRNA leaves --
and hydrolysed by a WATER in a protease's site, through another transition state
entirely. Microscopic reversibility binds a reaction to its own reverse under the
same conditions, and these have different leaving groups: the reverse of
ribosomal formation is aminolysis by the tRNA, not hydrolysis. `REACTER` takes
the same view -- one template pair per reaction, and a second pair for the other
direction, never a reversible one.

  So this engine does not make a reaction reversible. `data/reducerules` ships
`ProteinPeptideBond.react` and `ProteinPeptideHydrolysis.react`, and
`NucleotideHydrolysis.react` was already that shape. Each declares its own
trigger, its own geometry and its own energy; neither claims a rate, which is the
trade the discrete topology switch was chosen with in the first place.

  **A hydrolysis rule needed three things the engine did not have**, and all three
come back to one fact: *the mesh records no difference between a bond and a
valence angle's 1-3 pair*. `--rigidbody` springs every angle as well as every
bond, so "is there a spring between these two" answers yes for an atom two bonds
away.

  * **A label resolves chemically when the rule declares it bonded.** A label is
    looked for in the reacting pair's two residues -- the carbonyl's and the
    WATER's -- and a peptide's scissile bond spans the carbonyl's residue and the
    AMINE's, so the amide nitrogen is in neither. Worse, the carbonyl's own
    residue has an N as well, two bonds away, and the residue lookup found that
    one. Naming a label in a `BREAK` beside the electrophile's own label declares
    the bond, so such a label is resolved as the atom of that name BONDED to the
    electrophile -- the rule `SLEEP` has always used for a leaving group, applied
    to `BREAK` and `BOND` as a fallback, so nothing that resolved before resolves
    differently.
  * **Bonded means 2.0 A or less.** Without that the chemical rule was fooled in
    its turn: a free amino acid's N is a spring neighbour of its own C through
    the angle N-CA-C, and the hydrolysis fired on a free leucine. A real bond
    measures 1.2 to 1.9 A -- methionine's C-S, the longest here, is 1.820 --
    while a 1-3 pair between heavy atoms starts near 2.2. `081`'s cleanup already
    cuts on a length for the same reason.
  * **A site whose bond to break is absent is not a site.** The hydrolysis armed
    on all 25 carbonyls of a soup of free amino acids, where exactly ONE amide
    bond exists. And removing a site is not enough on its own: the angular weight
    starts at 1.0 and is only multiplied when the site is VALID, so an atom
    without one passed every threshold instead of failing it -- it reported
    "best angular weight 1.000". An atom with no site is now no candidate, where
    the rule declares a site for its role.

### Letting the junction go: what a Morse'd `BREAK` could not do alone

  **A well lets the bond's own spring go slack and says nothing about the angles
built on it.** Those are the 1-3 pairs of X-a-b and a-b-Y, `(degree of a - 1) +
(degree of b - 1)` of them, and they tie the two sides together whatever the bond
does -- which is why, as the `BREAK` section says, a leaving group did not
actually leave. Measured with a well of 2.00 kJ/mol, which is 0.8 kT and should
open on contact, four bonds of a soup held at **1.36 +/- 0.05 A** and never
passed 1.76. With the junction fading, the same well let them go to 4.3-16.6 A.

  **What fades is the STIFFNESS, and that is forced rather than chosen.** A
shallow well is a NARROW one, `alpha = sqrt(k / 2De)`: at 2 kJ/mol that is 12.75
A-1, flat within 0.08 A. For a 1-3 pair to let go over an angstrom it would need
`alpha` near 1.5 and hence `De` near 145 kJ/mol -- DEEPER than the bond it is
meant to release. So the spanning springs keep their rest lengths and have their
stiffness multiplied by the broken bond's own order, `u = exp(-alpha.dr)`: 1 while
it sits at its minimum, 0 once it is gone. An angle whose bond has gone is not an
angle.

  The energy this moves is not conservative -- scaling a stiffness is not work --
so the engine accumulates and reports it, as `COUPLE` does. Measured on actin's
hydrolysis: the junction let go at an order of 0.098, the 8 springs across it down
to 9.8 % of their stiffness, and the fading moved **12.99 kJ/mol**, against the
**256.74** the deleting path used to erase.

  It also says when a bond has come undone, which nothing else did:
`getNumberOfBonds()` is `_bonds.size()` and no entry is ever removed, so the
"bonds formed" line counts formations and cannot fall.

### Coupling the two wells: `COUPLE`

  `COUPLE` scales the depth of every well `BREAK` opened by `1 - exp(-alpha.dr)` of the bond being
formed, so the old bond weakens as the new one closes. That quantity is the bond order ReaxFF
computes and the thing EVB puts off its diagonal, and here it is **useless as a starter and useful as
a finisher**. The arithmetic says why: at the 2 A a new bond still has to cross, `exp(-2.1 x 2)` is
0.015, so the well to be undone keeps 98.5 % of its depth, and the engine duly reports "the coupling
moved -0.00 kJ/mol". After a `PLACE`, with the new bond at 1.61 A, the same record moved **-119.23
kJ/mol**. The energy is not conservative -- scaling a depth is not work -- so the engine reports the
amount rather than hiding it, which is the same concession EVB makes for a coupling it fits rather
than derives.

### The `.memb` file: a membrane is a formula, not a shape

A membrane is declared by **one scalar expression** of `x`, `y` and `z` in angstrom, whose zero
set **is** the bilayer mid-surface. The term takes everything geometric from it:

    d = F / |grad F|          n = grad F / |grad F|

so `|grad F|` carries the slope correction for any surface, and `F` and `2F` are the same
membrane -- only the zero set matters. `grad F` comes from forward-mode differentiation in the
**same pass** as `F`, so one `exp` serves the value and all three partials.

One record per membrane, opened by a `MEMBRANE` line and filled by `key = value` lines:

    MEMBRANE inner
      F  = z - 2.4 + 46.0*exp(-(x*x + y*y)/5431.69)
      z0 = 12.0

    MEMBRANE outer
      F  = z - 211.2
      z0 = 15.75

| key | default | unit | meaning |
|---|---|---|---|
| `F` | *required* | A | its zero set is the mid-surface |
| `z0` | 15.75 | A | half thickness: where the profile crosses zero, so the slab is `2*z0` thick |
| `alpha` | 1.99 | A-1 | interface steepness |
| `alip` | -0.018 | kJ.mol-1.A-2 | the lipid perturbation term |
| `newton` | 1 | passes | refinement passes on the distance, 0 to 4 |

The three numeric defaults are IMPALA's published values (Ducarme, Rahman & Brasseur, *Proteins*
**30**:357, 1998) and are the same constants the flat membrane uses. So a file holding only

    MEMBRANE flat
      F = z

is exactly the membrane BioSpring has always had, pinned by
`src/tests/regression/test-analytic-membrane.cpp` over 40000 points.

**Operators**: `+ - * /`, unary `-`, and `^` with a **numeric literal** exponent. **Functions**:
`exp`, `log`, `sqrt`, `abs`, `sin`, `cos`, `tanh`, `min(a,b)`, `max(a,b)`. **Constants**: `pi`.
A `#` anywhere starts a comment.

**Write `F` distance-like.** `d = F/|grad F|` is exact where `|grad F| = 1` on the surface and
first order otherwise: write `sqrt(x*x+y*y+z*z) - 100`, not `x*x+y*y+z*z - 10000`. The second has
`|grad F| = 2r` and is short by `delta/(2R)` -- 1.24 A at the headgroups of a 100 A vesicle.

**Keep `newton` at 1 or more.** At 0 passes the force is **not** the gradient of the energy:
`grad(F/|grad F|) = n + F*grad(1/|grad F|)`, and the second term is `d` times how fast the slope
changes. Measured on the funnel above, worst mismatch against a central difference of BioSpring's
own energy, as a fraction of the peak force: **4.6 % at 0 passes, 0.66 % at 1, 0.108 % at 2**.
Each pass costs one more evaluation of `F`.

**Several membranes compose by the nearest mid-surface**, never by summing their profiles the way
`impala`'s old MDDriver-only double membrane does. A sum gives `C = +1.0` in bulk water instead of
`+0.5`, and is a correct force field only where the mid-surfaces are more than **39.8 A** apart --
which is where the interfacial bands, `|d|` in `[z0-4.2, z0+4.2] A`, stop overlapping. For the
T4SS envelope above the two are 211 A apart, so both conventions would have agreed; for one curved
membrane built out of patches they do not.

**`min` and `max` are allowed and are a hazard**: they put a gradient kink wherever the formula
says, including through a headgroup region, and a discontinuity in a force tears a molecule. The
seam of a nearest-of-two *composition* is safe by contrast -- it lies in bulk water, where `C'` is
`4e-4 A-1` against a peak of `0.4975`.

**`--opencl` runs the same formulas.** They are not interpreted on the device, they are *compiled*
into it: a membrane's formula is known at startup, before any particle has moved, so BioSpring emits
it as OpenCL C -- from the same bytecode the CPU evaluates -- and prepends it to the kernel source
before the program is built. The device then runs straight-line arithmetic in registers, with no
stack and no branch to diverge on.

Measured against the host over 5577 positions on an Apple M4 Max: **nine of the sixteen operators
agree bit for bit** (`+ - * /`, unary minus, `abs`, `min`, `max`, `pi`), which is what IEEE 754 owes
two engines doing the same operations in the same order. The seven that call a library function
differ by what OpenCL allows a conforming device -- worst **3.8e-06** relative, on `exp` -- and the
composed sample differs by **7.6e-06 A** on the distance and **1.2e-07** on a normal component, with
the accept/reject decision identical at every point. On the examples the two backends print the same
IMP energy to the digit: `-13496.71 kJ.mol-1` on 054.OmpA, flat or funnel.

What `--opencl` still does not evaluate is the *double* membrane with a tube curvature, which only
an MDDriver client can switch on and which no kernel implements; it is named in the ignored-terms
list. A `.memb` file makes those four parameters refuse a client's value, so an analytic run cannot
land in that case.

Ready-made files live in `data/membrane/`.
---
* **insertionvector.enable = 0** *(boolean)* Enable Insertion Vector.
* **insertionvector.vector = 0 0** *(int int)* Set the IDs of the two particles defining the insertion vector.

RigidBody
---------

Switch from flexible spring network dynamics mode to rigid body dynamics mode.

* **rigidbody.enable = 0** *(boolean)* Enable Rigid Body mode.
* **rigidbody.enablesampling = 0** *(boolean)* Enable Automatic Sampling of insertion into the implicit membrane.
* **rigidbody.enablemontecarlo = 0** *(boolean)* Enable Monte Carlo Rigid Body to run exploration of random steps in conformational space.
* **rigidbody.montecarlo_translation_norm = 0.1** *(float)* Magnitude of translation in angstroms (Å) for the Monte Carlo rigid body.
* **rigidbody.montecarlo_rotation_norm = 0.1** *(float)* Angle of rotation in degrees (°) for the Monte Carlo rigid body.
* **rigidbody.montecarlo_temperature = 298.1** *(float)* Temperature in Kelvin (K) for the Monte Carlo simulations rigid body.

Hydrophobicity (experimental)
--------------

Add a pseudo-hydrophobicity interaction for multimeric assembly into a rigid body in an implicit membrane.

This is a **two-body** term between particles, `E = -h_i h_j L exp(-r/L)`, and it
is not the IMPALA implicit-membrane term. The two read different columns of the
`.ff` file and must not be confused:

| `.ff` column | `.nc` variable | term | unit |
|---|---|---|---|
| 6, `transferIMP` | `hydrophobicityscale` | IMPALA, one-body against a membrane | kJ.mol-1.A-2 |
| 7, `Hydrophobicity` | `hydrophobicity` | this one, two-body between particles | see `scale` below |

* **hydrophobicity.enable = 0** *(boolean)* Enable the pairwise hydrophobic interaction.
* **hydrophobicity.scale = 1.0** *(dimensionless factor, float)* Multiplier applied to
hydrophobicity forces. The per-particle `h` comes from the seventh column of the `.ff`
file; the product `h_i h_j` is in kJ.mol-1.A-1. The product form means `h` cannot be a
signed hydrophobicity scale -- two hydrophilic particles would both be negative, their
product positive, and they would attract each other as if they were oil -- so a rectified
scale is required and a particle that is not hydrophobic gets exactly 0.
* **hydrophobicity.cutoff = 15.0** *(Angstroms, float)* Cutoff distance for the pair search.
* **hydrophobicity.decaylength = 10.0** *(Angstroms, float)* The distance over which the
attraction decays. A property of the solvent that you pick, in the same way
`coulomb.dielectric` is, rather than a universal constant. The default is the decay length
Israelachvili & Pashley measured between two **macroscopic** hydrophobic surfaces
(Nature 300:341, 1982, published as `22 exp(-D/10)` mJ.m-2 with D in Angstrom), which is
where this law comes from; later work puts the range anywhere between 3 and 10 A depending
on the system, and two coarse-grained beads are not two macroscopic plates. See example
058.Hydrophobicity.


Probe
-----

The probe is a charged entity used to explore and characterize binding sites through electrostatic interactions.

* **probe.enable = 0** *(boolean)* Enable probe.
* **probe.enableelectrostatic = 0** *(boolean)* Enable probe electrostatic interaction.
* **probe.enablesteric = 0** *(boolean)* Enable probe steric interaction.
* **probe.x = 1.0** *(Å, float)* Initial x position of the probe.
* **probe.y = 1.0** *(Å, float)* Initial y position of the probe.
* **probe.z = 1.0** *(Å, float)* Initial z position of the probe.
* **probe.mass = 1.0** *(Da, float)* Mass of the probe.
* **probe.epsilon = 1.0** *(kJ.mol-1, float)* Set the probe's interaction energy.
* **probe.radius = 1.0** *(Å, float)* Sets the probe's radius
* **probe.charge = 0.0** *(e, float)* Sets the probe's charge


Automatic Constraints (NOT IMPLEMENTED -- do not put these in a file)
--------------------------------------------------------------------

There is no `constraint` setting group in the code. `Configuration` registers none, so
`SafeConfigurationReader` kills the run on the first `constraint.*` line it reads
(`invalid parameter "constraint.enable"`). The four parameters this section used to list --
`enable`, `src`, `dest` and `scale`, the last in Da.A.fs-2 -- were a design note, never a feature,
and an `.msp` carrying them does not start.

To pull one group of particles toward another, steer it interactively over MDDriver/IMD (see
`doc/User_Manual.md`), optionally freezing the partner at build time with `pdb2spn --static`.


    
## References
[1]: Jurrus E, Engel D, Star K, et al. Improvements to the APBS biomolecular solvation software suite. Protein Sci. 2018;27(1):112-128. doi:10.1002/pro.3280  
[2]: Ducarme P, Rahman M, Brasseur R. IMPALA: a simple restraint field to simulate the biological membrane in molecular structure studies. Proteins. 1998;30(4):357-371. 