# Data milestone DM1 Plan · Single-assembly library

**Status.** **Done 2026-12-29**, without its Zenodo record, which the Captain moved to DM3 (§8).
Approved by the Captain, 2026-12-01, as a working plan, with the proposals of §1.2;
problems found during the work are corrected through §11. The scope-1 decisions in §1.1 are
hers, made 2026-11-19 to 2026-12-01. Each sub-milestone's contract freezes when its session
starts (§6). The approval releases the OpenMC runs of §6 in their order, each on machine time
the Captain grants. DM1.1 started 2026-12-01; DM1.1 and DM1.2 done 2026-12-06; DM1.3 started
2026-12-06, its contract frozen (§6), and done 2026-12-06 with one decision open (§6 DM1.3).
DM1.4 started 2026-12-07 and done 2026-12-15. DM1.5 started 2026-12-15, its contract frozen
(§6); DM1.5, DM1.6 and DM1.7 done 2026-12-29.

**Outcome** (Project plan §4). A BEAVRS nodal library from single-assembly OpenMC lattice
calculations, one per assembly composition and branch state, plus reflector models for the
radial, top and bottom reflectors, written under the library contract. Work happens in
`external/BEAVRS_minimal` through its own commits, then a pointer update here.

**Closes on** (Project plan §4, made precise in §7). The library passes the engine's input
validation; at every branch state the infinite-medium eigenvalue from the library's data
reproduces the lattice calculation's eigenvalue within its tally uncertainty; every entry
carries its uncertainty and validity flag. (2026-12-29, the Captain: the statepoints on Zenodo with
the DOI recorded, a condition until then, moved to the close of DM3.)

**Sub-milestones** (§6 gives each one's contract, acceptance and state):

| Sub-milestone | The Captain can then | Concept nodes it builds |
|---|---|---|
| DM1.1 Sizing closure | Know that the branch grid meets the accuracy criterion on the new moderator-temperature intervals and for rodded data, from the 107 relaunch runs | `BranchGrid` (the production grid confirmed), `LatticeGeneration` |
| DM1.2 Doppler weight, fuel axis and second photon run | Set the Doppler weight ω_D and confirm the direct heating fraction η_c from runs, and know whether the 1200–2500 K fuel interval meets the accuracy criterion | `LatticeGeneration`; the ω_D default of `FuelRod` |
| DM1.3 Library contract version 2 and the lattice library writer | Get every data item L1–L3, L6–L10, L12–L14 from lattice statepoints into a library file the engine reads, shown end to end on the development library | `LibraryContract`, `LatticeGeneration` (the writer), `LibraryReader` (reads version 2) |
| DM1.4 Pilot | See one assembly at one state go through the whole chain at production settings, with the run time measured | `LatticeGeneration` |
| DM1.5 Production runs and library | Use the production library of the 15 assembly compositions | `LatticeGeneration`, `BranchGrid` |
| DM1.6 Reflector models | Use radial, top and bottom reflector data with their factor matrices | `ReflectorData` |
| DM1.6-x1 Rodded assembly study | Know why the bank worths are low, and choose how the rodded data are corrected or remade | `LatticeGeneration` |
| DM1.7 Closing checks and archive | Trust the final library on the closing checks, and cite its statepoints by DOI | all of the above |

DM1.2 and DM1.3 run side by side; DM1.4 needs DM1.1–DM1.3; DM1.5 needs DM1.4; DM1.6 needs
DM1.3 and runs after DM1.5 on the same machine.

## 1. Decisions and prerequisites

### 1.1 Decided

| Item | Decision | Consequence for this plan |
|---|---|---|
| O1 (2026-11-16) | Single-assembly generation for the library, full-core runs for verification | Every assembly entry comes from a lattice calculation; full-core runs belong to DM2 |
| P2 (2026-11-19) | Reflector data, discontinuity factors, form functions and rodded data generated now | All four are in this milestone (§3, §4) |
| O5 (2026-11-19) | Effective delayed fractions tallied into the library | Iterated fission probability in every production run (A7) |
| Nuclear data (2026-11-20) | ENDF/B-VII.1, the official OpenMC library | All runs, including the reflector models |
| Development library (2026-11-23) | 17,280 runs at 1e6 active histories as test data, not production | DM1.3 builds and tests the writer on it; done 2026-11-30, verified |
| Process (2026-12-01) | Stick to the plan: scopes 1–4, closing checks, Zenodo | This plan follows Project plan §4 |
| A1 | Statistics target 1e7 active histories | §2.3 |
| A2–A6 | Branch grid as defined in DEFINITIONS (fuel 5, moderator temperature 6, density 6 with bounds 0.5 and 1.01 g/cm³, boron 6; 1,080 states; 2026-12-06, before: fuel 4, 864 states) | §2.2; a lower density slice can be added later under the reproducibility pin (§2.4) |
| A7 | Iterated fission probability on in every production run | Effective delayed fractions per entry, about 1.25 % relative σ at 1e7 |
| A8 | Full tally set in every production run | §2.3 |
| B1 | Sizing relaunch of the 107 priority runs on banyan | DM1.1 |
| B2, B3 | ω_D from profile runs with windowed multipole data; windowed multipole only for those runs | DM1.2, §5.1 |
| B4 | η_c = 0.038 (water and cladding), plus a second photon run, C31-20 at low density | DM1.2, §5.2 |
| B5 | Accuracy criterion 50 pcm per axis | DM1.1, DM1.2 acceptance |
| B6 (L12) | The library stores OpenMC's reported σ, labelled as an upper bound | §4 |
| B7 | Reflector models proposed by the orchestrator | §3 |
| B8 | The six ENDF/B-VII.1 delayed groups held in the engine's eight, groups 7 and 8 at zero abundance (P7) | §4; TM §7.5 rewritten in DM1.3 |
| R1 | Two radial reflector models, flat face and inner corner; corner-only positions use the flat-face data; one full-core radial check at the nominal state | §3 |
| R2 | Separate top and bottom models with B24 fuel; sensitivity runs at the nominal state with A16 and C31 | §3 |
| DM1.2 ω_D (2026-12-06) | The engine uses ω_D = 0.42 (measured 0.4225 ± 0.0106) | The default of `FuelRod` (milestone 2, sub-milestone 2.3); TM §14.6 |
| DM1.2 fuel axis (2026-12-06) | The branch grid gains the fuel node 1800 K: 294, 600, 1200, 1800, 2500 K | 1,080 states per composition, 16,200 production runs (§2.2, §2.5) |
| DM1.2 η_c (2026-12-06) | η_c = 0.038 stays (0.0364 at 0.5 g/cm³, inside the 0.003 threshold) | No engine input changes |
| L8 (2026-12-06) | The ANSI/ANS-5.1-1979 group constants, 23 groups each for U-235 and U-238, energy fractions with κ from ENDF/B-VII.1; equilibrium start; no capture correction | 46 decay-heat groups in the library file (contract version 2, §4.1); TM §12.3 |
| Discontinuity factors (2026-12-15) | Option A: side and corner factors per face and corner, averaged only over the faces and corners the assembly's layout symmetry makes equal; the writer derives one rotated composition per BEAVRS orientation for C31-06 and C31-15 (face, corner and pin data moved by the rotation). Follows the per-face factors of PARCS Eq. (4.99) | Library contract §7.5; 21 library compositions from the 15 run compositions, no extra runs, no engine change; DM1.5 builds the writer change; milestone 2's BEAVRS input names the rotated compositions |

### 1.2 Proposed in this plan, decided with its approval (2026-12-01)

| Item | Proposal | Alternative |
|---|---|---|
| R3 | Reflector state axes moderator temperature × density × boron on the branch-grid points, 216 states per model; fuel in the models at 900 K | Fewer points per axis (fewer runs, coarser reflector interpolation) |
| R4 | Each model extends to the vessel with a vacuum boundary; the outer-face currents give a two-group albedo the engine uses at the reflector's outer face (TM §4.2) | Stop at the barrel with vacuum (overstates leakage); or more reflector nodes in the engine |
| Reflector discontinuity factors | Generalized equivalence theory on the reflector side (§3.2); the fuel keeps its single-assembly factors | Factors on both sides from the reflector model (fuel data then depend on the position) |
| Contract version | Library contract format version 2 (§4.1): Σa net of the (n,xn) gain, plus new optional quantities; the engine reads versions 1 and 2 | Stay at version 1 and add an (n,xn) quantity the engine subtracts (an engine change in every cross-section path) |
| Run order | Relaunch, DM1.2 runs, pilot, production (coarse tier first), reflector models | Reflector models before production (reflectors early, assemblies late) |

### 1.3 Prerequisites and when they are presented

| Category | Item | Due | Presented |
|---|---|---|---|
| Run | Machine time for the sizing relaunch (107 runs, about 3–4 h on banyan) | DM1.1 | Approved 2026-12-01; run 2026-12-01 (120 runs, 0 failed) |
| Run | Machine time for the DM1.2 runs (about 21 runs at 2e7, about 2 h on banyan [INFERENCE]) | DM1.2 | Done 2026-12-05: 22 runs on banyan, 22 runners × 16 threads, none failed |
| Obtain | Windowed multipole files of the fuel nuclides, extracted from the local `endfb71.tar.xz` (its `endfb-vii.1-hdf5/wmp/` holds them; nothing is downloaded) | DM1.2 | Done 2026-12-05: U-234, U-235, U-236, U-238 in the laptop's ENDF/B-VII.1 subset |
| Obtain | The decay-heat curve and its group fits (PARCS §9.5 Reference [24], Dunn 1989, or a decay-heat standard) | Start of DM1.3 | Done 2026-12-06: ANSI/ANS-5.1-1979 (the standard itself is not free) with its 23 groups per isotope kept, U-235 (thermal) and U-238 (fast) mixed by fission share. Amplitudes and decay constants from Schrock 1979, Table 1 (INIS 10455380), the same as JAERI-M 8998 Table 1. Both PDFs are in `Resources/`. Summing the transcribed groups reproduces Schrock's Table 2 within 0.05 %, the rounding of its 4 digits. The RELAP5/MOD3 and SCDAP/RELAP5 manuals print no constants |
| Approve data | The decay-heat group constants (L8): energy fractions with κ from ENDF/B-VII.1 (U-235 193.405 MeV at 0.0253 eV, U-238 197.266 MeV at 500 keV); equilibrium start; no capture correction | DM1.3 | Done 2026-12-06: approved by the Captain (equilibrium start, no capture correction) |
| Obtain | Fission yields of I-135, Xe-135, Pm-149 and Sm-149 and their decay constants for U-235 and U-238 (L7): ENDF/B-VII.1 fission-yield and decay files, which are not on the laptop; the JEFF-4.0 depletion chain on the laptop is the fallback, at the cost of mixing libraries | Start of DM1.3 | Done 2026-12-06: ENDF/B-VII.1 fission-yield and decay sublibraries from NNDC, MD5 and SHA1 match NNDC's, unpacked in `~/Nuclear_Software/endf-b-vii.1/`. Yields of U-235 at 0.0253 eV and U-238 at 500 keV (approved 2026-12-06) |
| Run | The run list of the production runs: compositions, branch grid, statistics, tallies, compute estimate (§2) | DM1.4 | Done 2026-12-01: approved with this plan |
| Run | Machine time for the pilot (2 runs, under 1 h) | DM1.4 | Done 2026-12-08: 2 runs on banyan, 2 runners × 16 threads, none failed |
| Run | Machine time for the production runs (16,200 runs, about 10.8 days on banyan [INFERENCE]; 7.6 days at the pilot's rate, §2.5) and the reflector models (868 runs and one full-core run, about 1 day [INFERENCE]; 872 runs from the DM1.6 freeze, about 15 hours plus the full-core run's 20, §6 DM1.6) | DM1.5, DM1.6 | Granted 2026-12-15 by the Captain |
| Decide | Where the production library file lives: committed to the submodule if it compresses below 50 MB, else on Zenodo with its checksum in the submodule | DM1.5 | Done 2026-12-15: the Captain chose Zenodo, CC-BY-4.0, a record of its own, apart from the statepoints. The library does not compress below 50 MB: the development library (15 compositions × 1,152 states) is 159 MB, already gzip-compressed inside HDF5 (an external gzip gives 155 MB), so the production library is projected at about 209 MB. Nothing is uploaded until the Captain ships a real production version; until then the library stays on local disk (`~/Programming/OpenMC_inputs/DM1_production/libraries/`) and the submodule records its sha256 and size. The DOI and the fetch step are worked out and added at the upload |
| Obtain | Zenodo record of the DM1 statepoints and the 72 present statepoints, DOI recorded | Close of DM3 (was DM1.7) | Moved to DM3 by the Captain, 2026-12-29: it waits for the second production library. Before: no upload until she ships a real production version (her instruction 2026-12-15) |

## 2. The production runs

### 2.1 Compositions

Fifteen assembly compositions (BEAVRS cycle 1, NUREG Table 2-3, with the rodded variants of
L6): A16, B24, B24-12, B24-16, C31, C31-06, C31-15, C31-16, C31-20, and A16, B24, C31 each
rodded with Ag-In-Cd and with B₄C. A composition name is the assembly type, its burnable
absorber count and, rodded, the absorber. C31-06 and C31-15 lack eight-fold symmetry; the
library holds them as rotated compositions, one per BEAVRS orientation (C31-06N, C31-06S,
C31-06E, C31-06W; C31-15NE, C31-15NW, C31-15SE, C31-15SW), 21 library compositions in all
(library contract §7.5; decided 2026-12-15).

### 2.2 Branch grid

The branch grid of DEFINITIONS: fuel temperature 294, 600, 1200, 1800, 2500 K; moderator
temperature 294, 400, 500, 550, 600, 650 K; moderator density 0.5, 0.6, 0.71187, 0.8, 0.9,
1.01 g/cm³; boron 0, 500, 975, 1500, 2000, 2500 ppm. 1,080 states per composition, 16,200
runs (the fuel node 1800 K added 2026-12-06 from DM1.2). The grid is
a full tensor: it includes states the engine never reaches (cold water at 650 K), because the
multilinear interpolation (TM §7.2) needs every corner of a cell.

### 2.3 Model and statistics

- The lattice model of the sizing campaign (`lattice_model.build_model`): one assembly in a
  reflective box on the BEAVRS builder's 10 cm slice, two groups split at 0.625 eV, eight
  delayed-group bins.
- 100,000 particles per batch, 40 inactive and 100 active batches (1e7 active histories);
  the batch layout is confirmed by the pilot's source entropy.
- Tallies: the cross sections of the library, iterated fission probability (10 generations),
  pin mesh, edge strips and corner squares, the library tallies, source entropy on the pin
  mesh.
- One seed per run, derived from its run identifier as in the development library.

### 2.4 Reproducibility pin

Every production and reflector run uses one recorded set: the OpenMC build of the campaign
environment on banyan (OpenMC 0.15.3 from conda-forge, installed by `setup_server.sh`; every
sizing and development-library run so far used 0.15.3, on adama and on banyan; the laptop's
0.15.4-dev94 build is not the campaign build), with its exact package build read from the
environment before the pilot; the nuclear data files by SHA-256 (`pack_nuclear_data.verify`
before each campaign); the submodule commit of the model; and the statistics and tallies of
§2.3. Each run directory and the library provenance record all four. A later slice (for example
densities below 0.5 g/cm³) may join the library only with the same pin and after a consistency
check: replicas at four existing states agree with the library entries within 3σ.

The pin recorded by the pilot (2026-12-08, both runs agreeing) and required of every DM1.5 and
DM1.6 run: OpenMC package `openmc 0.15.3 dagmc_nompi_py313h6424856_102 conda-forge`;
environment SHA-256 `f57411eefdda5d4571e96ec848351b053bd97afd0f258abefd935f879b7e719d`; nuclear
data manifest SHA-256 `245916a55c793af4f6d62363420da5879a1c7e732416d03508e06ff4f8b217ef`; model
commit `49b4978eb0d01a2a427fecd5760c89910ef2a480`; the §2.3 statistics. A later model commit
changes the pin: production then runs on that commit, and the pilot's agreement with it is not
assumed.

### 2.5 Compute estimate

From the development library on banyan (24 runners × 16 threads at nice 18): 121 s active
time per 1e6 histories, 41 s per 1e6 inactive histories, about 15 s start-up. One production
run: about 23 min. 16,200 runs on 24 runners: about 10.8 days [INFERENCE: scaled from the
development-library means; the pilot measures it]. The coarse tier runs first, so a campaign
stopped early still leaves a complete coarser library.

The pilot (2026-12-08, 2 runners × 16 threads, banyan load average about 400 from other work):
mean 968 s per run, 30 % below the estimate (active 82–91 s and inactive 21–24 s per 1e6
histories, start-up 11–12 s); at that rate 16,200 runs on 24 runners take 7.6 days. Two
runners do not measure the contention of 24, which the development-library rates do. The
Captain kept 10.8 days as the planning figure [INFERENCE] for now (2026-12-15).

## 3. Reflector models (L11)

### 3.1 Models

Around BEAVRS's 193 assemblies there are 64 reflector positions: 36 next to one fuel face, 12
next to two (an inner corner of the core outline) and 16 touching fuel only at a corner.

| Model | Geometry | Reflector positions served |
|---|---|---|
| Flat-face | A window of the BEAVRS builder's core on the lattice model's slice (220–230 cm, reflective top and bottom) on the core's middle row: x from 6.5 to the vessel outer radius, y within ±½ pitch, reflective at x = 6.5 pitches and at y = ±½ pitch, vacuum at the vessel outer radius. C31 in the fuel position (x index 7); then baffle, water, barrel, water, liner and vessel. No neutron shield: at 0° BEAVRS has none (its panels span about 29°–61° of each quadrant), and 28 of the 36 one-face positions lie on the flats. Changed 2026-12-23 at the DM1.6 freeze; was "C31 assembly, then baffle, water, barrel, neutron shield, water to the vessel liner along x" | 36 one-face positions and the 16 corner-only positions |
| Inner-corner | A window of the same core around the north-east inner corner at x, y index 6: x, y from 4.5 pitches to the vessel outer radius, reflective at x = 4.5 and y = 4.5 pitches, vacuum at the vessel outer radius; C31 in the fuel positions (5, 5), (5, 6), (6, 5); the reflector node is position (6, 6). The window is symmetric under the diagonal reflection x ↔ y, and its mirror planes reproduce the core's own fuel positions (4, 5), (4, 6), (5, 4), (6, 4). The node (6, 6) reaches past the barrel's inner radius: about 17 % of its area is barrel and 2 % neutron shield, while the other 8 inner corners ((7, 4), (4, 7) and their images) hold neither; the full-core check reports the 4 diagonal inner corners apart (recorded 2026-12-23 from the model review, area fractions sampled by the reviewer) | 12 two-face positions |
| Top | A three-dimensional B24 assembly column of the BEAVRS builder's core, one pitch square with reflective sides: from 342.72031 cm (the bottom of heated layer 17 of the BEAVRS axial mesh, reflective) up through the active fuel top at 402.508 cm, the reflector node 402.508–424.01164 cm, and on to 60 cm past the node's outer face (484.01164 cm, vacuum). Beyond the builder's structures, water at the model state. Changed 2026-12-23 at the DM1.6 freeze; was "up to the vessel head": BEAVRS gives no geometry above its upper nozzle (431.876 cm; its upper extent, 460 cm, is arbitrary water), and 60 cm of water is at least six fast removal lengths | The top reflector node of every column |
| Bottom | The same downwards: reflective at 82.468 cm (the top of heated layer 3), the active fuel bottom at 36.748 cm, the reflector node 15.24436–36.748 cm (water, support plate, lower nozzle, rod end plugs), water to 60 cm past the node's outer face (−44.75564 cm, vacuum). Changed likewise; BEAVRS gives no geometry below its support plate (20 cm; below it "arbitrary water") | The bottom reflector node of every column |

- Positions are numbered from the core centre in assembly pitches (21.50364 cm), x east and y
  north, as the core map; index 7 is the outermost fuel column.
- Every model runs beside two fuels, A16 and C31, the lattice campaign's universes; B24 at the
  nominal state is the test fuel. (2026-12-26; was C31 radially and B24 axially.)
- State axes (R3): moderator temperature × density × boron on the branch-grid points, 216
  states per model and fuel; the fuel stays at 900 K. 4 × 2 × 216 = 1,728 runs. At the nominal state (§6
  DM1.6), off the grid: the four models with their own fuel, and the four sensitivity runs, 8
  runs. The engine evaluates the radial reflector at the bypass channel state, the bottom at
  the inlet and the top at the outlet (TM §18.1).
- Each model ends in vacuum (R4); the reflector node is one engine node wide next to the fuel.
  The top and bottom reflector nodes are 21.50364 cm high (one assembly pitch), the reflector
  layers of the BEAVRS axial mesh (the Captain's decision of 2026-12-23, milestone 2 plan §3
  2.8).
- **Full-core radial check (R1).** Amended 2026-12-27 (the Captain's go-ahead for the run at the state of the DM2
  references; eight seeds instead of one, since one run's power shape is too noisy): 1,000,000 particles × (400 inactive + 500
  active) batches each, submodule `ac1cbce`. It starts by itself on banyan when the reflector grid ends
  (`/home/aurja/dm1-fullcore/start_after_grid.sh`, 8 runners × 32 threads); the paused spacer-grid runs resume beside it.
  It is to give the net currents at every assembly face and reflector data for each position. Before: One two-dimensional full-core run at the nominal state with
  node-wise tallies in every reflector position: each position's data against the model that
  serves it. Reported for milestone 2; not a pass/fail check.
- **For milestone 2.** The models also give NUREG-style variants without new OpenMC runs (flat-
  face data in every position; the top data used at the bottom), for the reflector-sensitivity
  comparison of the full-core results.

### 3.2 Reflector equivalence

**Superseded 2026-12-26 by the factor matrix** (§6 DM1.6, the matrix contract; library contract §7.6;
TM Eq. 5.29): the same slab, but with a black outer face instead of the tallied node-average flux, and
without an albedo. What follows is the form of 2026-12-23, kept for its reasons.

Generalized equivalence theory (TM §5.9, Eq. 5.28; Dem §3.9), reflector side only. In each
group the homogeneous diffusion equation of the reflector node, with its tallied cross
sections, is solved in one dimension across the node, coordinate $x$ from the fuel face
($x=0$) to the outer face ($x=h$), current $J=-D\,d\phi/dx$ positive outward:

$$
-D_1\phi_1''+(\Sigma_{a1}+\Sigma_{12})\phi_1=-L_1,\qquad
-D_2\phi_2''+\Sigma_{a2}\phi_2=\Sigma_{12}\phi_1-L_2,
$$

with the library's $D_g$, net $\Sigma_{ag}$ and effective $\Sigma_{12}$ (TM Eq. 3.5) and the flat
transverse leakage $L_g$ from the tallied currents on the other faces (zero where those faces
are reflective). The two constants of each group are fixed by the tallied net current at the
fuel face and the tallied node-average flux; the outer-face current then follows from the
node balance. The discontinuity factor of the fuel face is the tallied surface flux (the
reflector-side edge strip) over $\phi^\text{hom}(0)$; the **albedo** is
$\alpha_g=J^\text{hom}_g(h)/\phi^\text{hom}_g(h)$, the relation of TM Eq. (4.4) at the outer
face, whose factor is 1. The tallied outer-face current is compared with the balance
statistically (the balance z of §6 DM1.6). Changed 2026-12-23 at the DM1.6 freeze; was
"matched to the tallied net currents at its fuel face and outer face and to its tallied
node-average flux": three conditions for two constants agree only within the tallies' noise.

For the inner-corner model the tallies are first averaged with their images under the
diagonal reflection, then solved once, with the flat transverse leakage of the averaged
currents: an approximation the full-core radial check measures. The fuel keeps its
single-assembly factors.

The library holds each radial reflector composition in four orientations (fuel face x−, x+,
y−, y+; inner corners x−y−, x+y−, x−y+, x+y+), the factors placed on the matching faces, so
the engine needs no rotation.

## 4. Generator and library (scope 2)

### 4.1 Library contract format version 2

Frozen 2026-12-06 in `docs/contracts/nodal_library.md`; the contract is the reference, this
is its summary. Changes against version 1:

- **Σa net of the (n,xn) gain.** `Sigma_a1`, `Sigma_a2` become absorption minus the excess
  neutrons of (n,xn) reactions. Without it the two-group k misses the Monte Carlo k by −119 to
  −204 pcm (sizing analysis §1). A changed meaning, hence version 2.
- New optional quantities: `beta_effective` [8] (iterated fission probability; L9);
  `corner_discontinuity_factor` [4, 2], `form_function` [P, P, 2] (pin powers over the
  assembly mean, P = 17 for the assemblies), `detector_cross_section` [2] and
  `detector_form_function` [2] (L10); `sigma_a_Xe135` [2], `sigma_a_Sm149` [2] and
  `fission_yield` [3] for I-135, Xe-135, Pm-149 (L7); `decay_heat_fraction` [G] (L8).
- File-level constants: `/decay_heat` (G = 46 decay constants, with amplitudes, nuclides and
  source as provenance; L8) and `/decay_chains` (the I-135, Xe-135 and Pm-149 decay
  constants; L7).
- The `lambda` rule widens: λ_k > 0 also where β_eff,k > 0.
- `std_dev.method` gains `tally, reported upper bound` (B6).
- The lattice writer's definitions (contract §7.5): side and corner factors from the edge
  strips, averaged over the faces and corners the layout symmetry makes equal, with rotated
  compositions for layouts without eight-fold symmetry (2026-12-15); form functions from the
  pin kappa-fission, detector and poison data per unit node-average density, yields and
  decay-heat fractions mixed by the fission shares of U-235 (with U-234 and U-236) and U-238.
- The present library stays at version 1; the engine reads both.
- `albedo` [2] for reflector compositions is added in DM1.6 as an additive change (contract
  §8), with the reflector part of the writer.

### 4.2 Data items

| Item | From | Library quantity | Check in DM1.3 |
|---|---|---|---|
| L1 | Edge-strip flux over the assembly-mean flux | `discontinuity_factor`, averaged over the faces the layout symmetry makes equal (2026-12-15; before: all faces equal by symmetry) | Faces the layout symmetry makes equal agree as closely as in the eight-fold symmetric compositions (the orientation check of §6 DM1.5); the factor at the nominal state against the sizing value |
| L2 | ν-scatter matrix, TM Eq. 3.5 | `Sigma_s12` effective, `Sigma_s21` | As version 1 |
| L3 | Fission tally | `Sigma_f1`, `Sigma_f2` | ν = νΣf/Σf within 2.4–2.9 |
| L6 | Rodded compositions | Their own compositions | Rod worth sign and size against the sizing runs |
| L7 | Trace Xe-135 and Sm-149 tallies; fission per uranium isotope with the obtained yields | Microscopic absorption, effective yields | Yields within the isotope values they mix |
| L8 | Obtained and approved data (TM §12.3) | `/decay_heat`, `decay_heat_fraction` | The 46 groups reproduce Schrock 1979 Table 2 (operating time 1e13 s) within 0.05 %; Σα_i between the U-235 and U-238 values |
| L9 | Iterated fission probability | `beta_effective` | Ratio to physical β within the sizing range (0.90–0.96) |
| L10 | Pin mesh, corner squares, detector tallies | Form functions, corner factors (averaged over the corners the layout symmetry makes equal, 2026-12-15), detector data | Form functions average to one; symmetric within σ under the layout symmetry |
| L12 | Every tally | `std_dev` with its method | Finite and ≥ 0 in valid entries |
| L13 | Units and provenance | As version 1, plus the reproducibility pin | Engine reads it |
| L14 | Entry rules | `valid` | Every invalid entry named in the writer's report |

The delayed groups (B8): ENDF/B-VII.1 has six groups with decay constants that differ between
nuclides, so λ_k varies slightly between compositions and states; groups 7 and 8 carry zero
abundance. TM §7.5, which states the fixed Spriggs set of the present library, is rewritten in
DM1.3.

## 5. Doppler weight and direct heating

### 5.1 Profile runs (O9)

A16 at three linear powers giving centre-to-surface temperature differences of about 300, 600
and 900 K, with the pellet split into ten equal-area rings at the temperatures of the engine's
steady pellet profile (TM §14); C31-20 at the middle power as a check. Uniform-temperature
references at 600, 900, 1200 and 1500 K for both compositions. All with windowed multipole data
and 2e7 active histories. Each profile run's k, placed on its composition's uniform curve
(interpolated in √T), gives T_eff and ω_D = (T_eff − T_surface)/(T_centre − T_surface)
(TM Eq. 14.10); expected resolution ±0.015–0.02 (sizing analysis §6). The four values agreeing
within 2σ give one ω_D; otherwise ω_D against power goes to the Captain.

The windowed-multipole check of the fuel axis (sizing analysis §7): A16 at 1500, 1800 and
2100 K and at the data temperatures, 8 runs, which measure the 1200–2500 K interval against
the accuracy criterion.

### 5.2 Second photon run (O10)

C31-20 at 0.5 g/cm³, otherwise nominal, with photon transport at 2e7: the share of heat
deposited outside the pellets. A difference from 0.038 above 0.003 (8 % of η_c) goes to the
Captain.

## 6. Sub-milestones

At each session start the orchestrator freezes the contract below, marks the nodes `partial`
and records it here; at its close, the nodes go to `implemented`.

### DM1.1 Sizing closure

- **Contract frozen 2026-12-01.** Nodes `BranchGrid` and `LatticeGeneration` `partial`.
- **Runs.** The 107 relaunch runs on banyan (the Captain launches them; SIZING_ANALYSIS §7):
  24 runners of 16 threads with `--limit 5`, each runner starting at most 5 runs. That takes
  the 107 priority runs and the next 13 of the list (fuel- and moderator-temperature scan
  points of C31-B4C), 120 runs, about 3.7 h [INFERENCE: 5 rounds of about 44 min at the
  development library's rate per runner]; the runners then stop by themselves.
- **Builds.** SIZING_ANALYSIS §2 rerun with the new runs: measured errors of the moderator
  intervals 500–550–600–650 K, off-nominal factors of the rodded and the C31-20 patches.
- **Acceptance.** Every grid interval measured or predicted at most 50 pcm per axis at
  densities ≥ 0.5 g/cm³ (B5), with its noise stated; else the failing interval goes to the
  Captain with the extra grid points it needs and their cost.
- **Done 2026-12-06** (results 2026-12-01, SIZING_ANALYSIS §8; nodes `implemented`). The
  relaunch: 120 runs on banyan, none failed; then eight replicas (seeds 2 and 3) at the four
  scan points whose interval errors exceeded 50 pcm, all four below 50 pcm on the replicas
  alone. 59 measured interval errors, none above 50 pcm (mean z² 1.17). Worst interval per
  axis at ρ ≥ 0.5: T_fuel 1200–2500 K −41 ± 20 pcm predicted (left to DM1.2), T_mod 500–550 K
  +45 ± 19 measured, ρ 0.5–0.6 +43 ± 6 predicted, boron 975–1500 ppm +38 ± 16 measured. The
  rodded data fail below 0.5 g/cm³ (+121 to +171 pcm at 0.35 g/cm³), confirming the bound.
  Balance over 313 runs: (k_2g − k_MC)/σ_k mean −0.11, rms 0.96, max 2.69. Statepoints in
  `DM1_sizing/sizing`, every one matching the sha256 of its `done.json`.

### DM1.2 Doppler weight, fuel axis and second photon run

- **Builds.** Profile-run and windowed-multipole options in `lattice_model.py`; the pellet
  profile from TM §14 in Python; the runs of §5; their analysis appended to SIZING_ANALYSIS.
- **Acceptance.** ω_D with its uncertainty, or ω_D against power; the 1200–2500 K interval
  error against 50 pcm; η_c at low density against 0.038. Each to the Captain as a decision
  when it changes an engine input or the grid.
- **Contract** not recorded at its start; built, run and analysed on the text above, finished
  2026-12-06. Code reviewed and approved (findings D0–D7 fixed).
- **Done 2026-12-06** (SIZING_ANALYSIS §9; nodes `implemented`). Campaign `doppler`: 22 runs
  at 2e7 active histories with iterated fission probability, none failed, σ_k 14–21 pcm; mean
  generation k of active batches 41–140 and 141–240 within 1.8σ in every run. ω_D =
  0.4225 ± 0.0106 (generalized least squares over the four profile runs, χ² 0.76 for 3
  degrees of freedom, every run within 2σ, rises 300–900 K, A16 and C31-20); the Captain set
  ω_D = 0.42. The fuel axis 1200–2500 K reaches −50 ± 25 pcm at 1800 K for A16-B4C; the
  Captain added the fuel node 1800 K (worst fuel error then −13 ± 20 pcm). η_c at 0.5 g/cm³:
  0.0364, inside the 0.003 threshold; 0.038 stays. Multipole and pointwise k agree at ten
  states (largest 1.91σ, χ² 12.3 for 10 degrees of freedom).

### DM1.3 Library contract version 2 and the lattice library writer

- **Contract frozen 2026-12-06.** Nodes `LibraryContract`, `LatticeGeneration` and
  `LibraryReader` `partial`, and with them `NodalLibrary`. L8 approved the same day (§1.1).
- **Builds.**
  - Contract version 2 (§4.1), written by the orchestrator.
  - The library writer extended to lattice statepoints (contract §7.5), one writer:
    `library_writer.py` and `nodal_extraction.py`, with the L7 and L8 constants in one
    submodule module that names their sources.
  - The engine's library reader accepting versions 1 and 2: the nine new quantities, the two
    file-level groups, the widened `lambda` rule and the version-2 diagnostics (contract §4,
    §5); the library object carries them. No engine computation changes: the cross-section
    model uses Σa as stored.
  - A development-library test in the end-to-end tests, compiled only when the CMake cache
    variable `NTS_DEVELOPMENT_LIBRARY` names a file.
  - TM §7.5, §10.4 and §19.3 updated (§12.3 updated with the L8 approval).
  - The development library written to
    `~/Programming/OpenMC_inputs/DM1_devlib/devlib_v2.h5`, outside the repository.
- **Tests.**
  - Writer tests on synthetic tallies and model files for every new quantity, its standard
    deviation and its entry rule; the full-tensor, state and missing-tally stops; the L8
    constants against Schrock 1979 Table 2 within 0.05 %.
  - Reader tests for version 2 files: a valid file read back; each new rule broken, named in
    its diagnostic; a missing or mismatched `/decay_heat` or `/decay_chains`; version-2
    members ignored in a version-1 file.
  - The existing present-library tests unchanged; the present library rewritten
    bit-identical (contract §7.4).
- **Acceptance.** On the development library (17,280 runs at 1e6 active histories): C1
  through the engine's reader; C2 (§7); C3, no invalid entry in any assembly composition; the
  §4.2 checks in the writer's report.
- **Done 2026-12-06** (nodes `implemented`; TM §7.5, §19.3; BENCHMARKS "Development lattice
  library"). Reader and writer each reviewed and approved after fixes (reader B1–B3, M1–M5;
  writer B1–B2, M1–M4; the later report-only changes reviewed and approved). Contract §8
  records five clarifications (1-based groups in diagnostics, Σ21 an upper bound, groups 7 and
  8 zero, the Σa deviation the absorption's, boron rounding for the present library only).
  - The present library: reproduction check passed against the pre-contract library (72
    runs, 7,435,800 values bit-identical); the composition set written is identical to the
    committed one.
  - The development library (`devlib_v2.h5`, 15 compositions × 1152 states): C1, the
    engine's reader accepts it, every entry valid, every composition usable (9 of 9 tests).
    C2: z mean −0.013, rms 0.974, largest 4.31. C3: no invalid entry.
  - §4.2: L1 factors at the sizing nominal state within 1.3σ of the sizing runs; faces agree
    within σ (rms z 0.98–1.06) in 13 compositions, **not** in C31-06 and C31-15 (rms z 10.8
    and 13.4), which lack eight-fold symmetry. L3 ν 2.536–2.615 and 2.437. L6 rod worth of
    A16-AIC and A16-B4C within 0.3 % of the sizing runs. L7 yields inside their bounds. L8
    Table 2 within 0.048 %; Σα 0.0687–0.0716 inside 0.0682–0.0823. L9 Σβ_eff/Σβ per
    composition 0.882–0.961, at the nominal state 0.906–0.965; the per-entry scatter (4–8 %)
    is IFP noise at 1e6 histories, so L9 is decided on the production library. L10 form
    functions average to one within 3e-15, symmetric within 5.2–6.9σ largest in the 13
    symmetric compositions, not in C31-06 and C31-15. L12–L14 by the reader and the report.
  - **Decided 2026-12-15** (the Captain, option A): C31-06 and C31-15 get side and corner
    factors per face and corner, averaged over the faces and corners their layout symmetry
    makes equal, and one rotated composition per BEAVRS orientation (library contract §7.5,
    TM §19.3). DM1.5 builds the writer change before it writes the production library.
  - Gates on the closing snapshot: local CI passed (14 steps: format, lint, basedpyright,
    pytest, DBC, five presets built and tested, clang-tidy); the submodule's pytest 69
    passed. The development-library tests form their own executable, always built and
    tidy-checked, registered only when `NTS_DEVELOPMENT_LIBRARY` names the file.

### DM1.4 Pilot

- **Runs.** A16 at the nominal state, two seeds, at production settings under the
  reproducibility pin.
- **Acceptance.** Through the writer into a one-composition library the engine reads; C2 at
  both runs; the source entropy flat over the active batches; the measured run time gives the
  production estimate, presented again if it differs from 23 min by more than 20 %.
- **Contract frozen 2026-12-07.** Nodes `LatticeGeneration` and `LibraryContract` `partial`,
  and with them `NodalLibrary`.
- **Runs, made precise.** Campaign `pilot`: A16 at the sizing nominal state (fuel 900 K,
  moderator 580 K, 0.71187 g/cm³, 975 ppm; the state the sizing replicas ran at, so the
  pilot's k can be set against them), seeds 1 and 2, each seed derived from its run id as in
  every campaign; the §2.3 statistics (100,000 particles per batch, 40 inactive and 100 active
  batches, iterated fission probability, library tallies, source entropy on the pin mesh).
  Two runners of 16 threads at nice 18 on banyan, under 1 h.
- **Builds.**
  - The production statistics as one set of constants in `campaign.py`, used by `pilot` and
    later by the production campaign.
  - The reproducibility pin (§2.4), read by the runner before a pinned campaign starts and
    recorded in each run's `done.json`: the OpenMC conda package (name, version, build,
    channel) and a SHA-256 over the environment's package list, both from the environment's
    `conda-meta`, with the `openmc` executable inside that environment; the SHA-256 of the
    nuclear data's `manifest.json`; the submodule commit, with no modified tracked file; the
    statistics. A pinned campaign does not start without a complete pin; a smoke run records
    the pin when complete and otherwise none (it never enters a library). `start_campaign.sh`
    verifies the nuclear data before a pinned campaign. Each `done.json` also records the
    load average at the run's start and end, which qualifies the measured run time.
  - The library writer records the pin in `/provenance/lattice` (contract §6, additive):
    `model_commit` from the runs instead of `unrecorded`, and `openmc_package`,
    `environment_sha256`, `nuclear_data_sha256`; it stops when the runs of one library
    disagree on any of them or when some runs recorded a pin and others did not.
  - A pilot analysis in the submodule: one one-composition library per run through the writer;
    C2 per run; the entropy checks below; the run time and the production estimate; the
    pilot's k against the sizing replicas at the same state, reported.
  - A one-node check in `tools/`: for one library entry, a problem input of one node with
    reflective faces at the entry's branch state, solved by `urus`; the engine's eigenvalue
    against the infinite-medium eigenvalue of the entry's two-group data.
- **Tests.** Submodule: the pin read from a synthetic `conda-meta` and from a clean and a
  dirty git tree, each incomplete pin refused; the `pilot` run list (two runs, production
  statistics, distinct seeds); the entropy checks on synthetic series (flat passes, a drift
  fails, a late convergence fails); the production estimate's arithmetic; the writer's pin
  provenance (agreeing runs written, disagreeing or mixed runs stopped). `tools/`: the one-node
  input read back; its eigenvalue formula by hand. No engine code changes, so no physics test
  is affected.
- **Acceptance, made precise.**
  - C1: `urus` solves the one-node problem of each run's library with no error diagnostic and
    converged; the engine's eigenvalue equals the entry's infinite-medium eigenvalue within
    1e-10 relative (the same balance solved on one node with reflective faces, at the
    verification eigenvalue tolerance 1e-12).
  - C2 at both runs: |z| ≤ 5 (the per-entry bound of C2; its rms and mean bounds need many
    entries and apply to the production library).
  - Source entropy, per run, over the active batches 41–140: the least-squares drift over the
    100 batches lies within 3 standard errors, the standard error widened for the lag-1
    autocorrelation of the residuals (n_eff = n (1 − ρ₁)/(1 + ρ₁)); and the entropy enters
    the band of the active mean ± 4 active standard deviations by batch 40 and stays in it
    (a 100-batch normal series leaves a 4σ band with probability 0.6 %).
  - Run time: the mean wall time per run gives the production estimate (16,200 runs on 24
    runners), with the load average it ran under; presented again if the run time differs
    from 23 min by more than 20 %.
  - The pin's values recorded in §2.4 for DM1.5.
- **Done 2026-12-15** (runs 2026-12-08 on banyan, analysed 2026-12-15; nodes `implemented`;
  BENCHMARKS "Pilot"). Built and reviewed 2026-12-07 (one review round; blockers: tracked
  bytecode in the submodule that made every fresh clone look modified, now untracked; an
  analysis that passed with a run missing or at other statistics, now refused). Runs copied
  to `~/Programming/OpenMC_inputs/DM1_pilot/pilot` (rsync checksum pass clean; 2/2 statepoints
  match their recorded SHA-256), libraries in `DM1_pilot/libraries`.
  - Runs: both at 100,000 particles, 40 inactive and 100 active batches; `A16_pilot_s1`
    k∞ = 0.98977 ± 0.00027, `A16_pilot_s2` 0.98960 ± 0.00031; the two pins agree (§2.4).
  - C1: one entry per library, `urus` converged in 2 outer and 2 inner iterations, no error;
    engine k = k∞ of the entry within 2.2e-16 relative (tolerance 1e-10): pass, both.
  - C2: z = −0.019 (s1) and +0.107 (s2) against each run's own k; |z| ≤ 5: pass.
  - Source entropy (pin mesh, 264 fuel pins; flat source log₂ 264 = 8.044 bits): active mean
    8.0404 bits, standard deviation 0.00034, both runs. Drift over the 100 active batches
    9.7e-5 (s1) and 2.6e-4 (s2) against 3 widened standard errors 3.5e-4: pass. Inside the 4σ
    band from batch 1 (largest inactive deviation 2.4σ and 3.4σ): the starting source is
    already close to the near-flat fundamental mode of an assembly with reflective faces.
  - Run time: mean 968.1 s against 1380 s (−29.8 %), more than 20 %: presented again (§2.5).
    Production estimate at the pilot's rate 7.6 days; at the development-library rate 10.8.
  - The pilot's k against the sizing replicas at the same state (0.98991 ± 0.00006), reported:
    z = −0.49 and −0.98.
  - Physics tests: none run; no engine code changed in DM1.4 (`tools/library` and the
    submodule only). Local CI on the closing snapshot: all 14 steps passed, 1042.8 s.

### DM1.5 Production runs and library

- **Contract frozen 2026-12-15** at the start of the session; nodes `LatticeGeneration`,
  `BranchGrid` and `AssemblyOrientation` `partial`.
- **Progress 2026-12-15.**
  - Code: submodule commit `f4b6e49` (campaign, required pin, per-run check `check_production`,
    writer change of §7.5, purpose filter), reviewed and approved per slice; tests 190 passed.
  - Development library rewritten: `~/Programming/OpenMC_inputs/DM1_devlib/devlib_v2_oriented.h5`
    (SHA-256 `755b6aec…dcb090`, 215,293,605 bytes; the old `devlib_v2.h5` kept). 21 compositions
    × 1,152 states, 0 of 24,192 entries invalid, C2 z rms 0.977, max |z| 4.31. The engine's
    development-library test (21 compositions by name) passes on it, 9 of 9.
  - Orientation check on it (side strips; corners, rms z): largest eight-fold symmetric
    1.23 (A16-AIC, A16-B4C); 1.04 (A16); bound 1.54; 1.30. C31-06 1.24; 1.02. C31-15 1.13;
    1.02. Passes.
  - Smoke run on banyan (2 runs, 2,000 particles): the required pin complete, model commit
    `f4b6e49`. Campaign launched 2026-12-15 11:18 EST (banyan's clock), 24 runners × 16 threads
    at nice 18; banyan's load was about 1,100–1,500 on 384 threads (other users). The first runs
    (A16, 294 K fuel) took 15–25 min each, about 9–10 days for the campaign at that rate. The
    per-run check on the first 14 copied runs: all pass, entropy drift z rms 0.88, largest
    |z| 1.71, largest batch deviation 3.15 sd. Copying from banyan ran at about 15–80 KB/s on
    2026-12-15 (the server's link), against 11 GB of campaign output.
- **Interruption 2026-12-17.** banyan was shut down in an orderly way on 2026-12-15 at 17:24 EST
  and rebooted at 17:28; the runners do not survive a reboot. 457 runs were done (about 76 per
  hour). The 24 runs in progress were lost and are rerun, because a run without `done.json` is
  removed and started again. The campaign was restarted 2026-12-17 at 10:59 EST with the same
  command, nice 18, on the same checkout. The machine was idle for about 1.7 days. The
  remaining 15,743 runs take about 8.6 days at the measured rate.
- **Interruption 2026-12-22.** banyan was shut down again on 2026-12-20 at 21:42 EST and
  rebooted at 21:49 (kernel update). 7,597 runs were done. From 2026-12-17 to 2026-12-18 the
  rate was about 41 runs per hour, with `monerod` (a system service whose cgroup has the same CPU
  weight as the login session's) taking about 262 of 384 threads. From 2026-12-18 to the
  shutdown it was about 106 runs per hour. Restarted 2026-12-22 at 11:43 EST with the same
  command, nice 18, on the same checkout. 24 runners were running; `monerod` used no measurable
  CPU. The machine was idle for the campaign for about 1.6 days. 8,603 runs remain.
- **Coarse tier and coarse library 2026-12-22.** The coarse tier is complete (3,840 runs).
  7,754 finished runs were copied to the laptop with `rsync -az` (about 7 MB/s; 0.75 MB/s
  uncompressed). The per-run check now runs in parallel (`--jobs`, submodule `f0a1b75`,
  reviewed and approved): 7,754 runs in 6 min 17 s against 50 min serially, with results
  identical to the serial check in all 7,754 records.
  - Per-run check on 7,754 runs (3,840 coarse, 3,914 fine): 7,753 pass. Entropy drift z rms
    1.02 (bound 1.2), largest |z| 4.37 (bound 5).
  - One failure, a fine run, so not in the coarse library: `C31_prod_tf1200_tm294_rho0.6_b0`.
    Its batch 60 lies 5.501 sd from the active mean (bound 5.5); it is an isolated dip of the
    entropy, the batches before and after are normal, k of that batch is normal and its drift
    z is −0.42. Over the 7,754 runs the counts of runs with a largest batch deviation above
    4.0, 4.5, 5.0 and 5.5 sd are 46, 6, 2 and 1, against 49.1, 5.3, 0.44 and 0.03 for normal
    batch noise.
    - One-off rerun 2026-12-23, at the Captain's request: the run's own `model.xml` with only
      the seed changed (905868675 to 314159265), on banyan in the pinned environment, 16
      threads at nice 18, outside the campaign directory (`/home/aurja/dm1/oneoff/`; laptop
      copy `~/Programming/OpenMC_inputs/DM1_production/oneoff/`). It passes the per-run
      entropy checks: largest batch deviation 3.26 sd (batch 111), drift z −2.45, no library
      problem. k 1.33231 ± 0.00032 against 1.33299 ± 0.00029, a difference of 1.57 combined
      sigma. The 5.501 sd batch belongs to the seed, not to the state or the model.
    - Captain's decision 2026-12-23: the one-off replaces the original. The run list carries
      it as a seed override, and the campaign's `adopt` step records it as an adopted run, in
      place of the derived-seed run, which moves to `$ROOT/production.replaced/`. Order on
      banyan: the campaign complete and no runner left, the checkout updated to the commit
      holding the override, `adopt`, then `finish_campaign.sh`, with `production.replaced/` and
      `oneoff/` copied beside the campaign before ROOT is deleted. Until then the per-run check
      of the newer code reports the original run as differing from the run list, as it should.
  - A first full check also failed `A16_prod_tf2500_tm500_rho0.5_b0`: its `summary.h5` copy
    was truncated by two `rsync` processes writing at once. Copied again, its SHA-256 equals
    the server's, and the run passes.
  - Coarse production library `~/Programming/OpenMC_inputs/DM1_production/libraries/production_coarse.h5`
    (47,267,808 bytes, SHA-256 `9519e3d3…ac905`, recorded in the submodule), written from the
    3,840 coarse runs: 21 compositions × 256 states.
    - C1: the engine's reader reads it with no diagnostic, every composition usable (the
      development-library test run against it: 8 of 9 tests pass; the one that fails asserts
      the development grid, 4 × 8 × 6 × 6 = 1,152 states, against the coarse 4 × 4 × 4 × 4 =
      256).
    - C2: mean z −0.072, rms 0.945, max |z| 3.905.
    - C3: 0 of 5,376 entries invalid.
    - Orientation check: largest eight-fold symmetric rms, side strips 1.28 (A16-AIC), corners
      1.05 (C31); bounds 1.60 and 1.31. C31-06 1.23 and 0.99; C31-15 1.17 and 1.04. Passes.
- **Production runs and library 2026-12-26.** The campaign ended 2026-12-25 at 19:25 EST: 16,200
  of 16,200 runs, none failed. The banyan checkout went to submodule `1189fc9`, the Captain's
  replacement run was adopted, and the campaign, `production.replaced/` and `oneoff/` were copied to
  the laptop. The copies on banyan are kept; nothing there was deleted.
  - Per-run check: 16,200 of 16,200 pass. Entropy drift z rms 1.02 (bound 1.2), largest |z| 4.37
    (bound 5); largest batch deviation 5.09 sd (bound 5.5).
  - Production library `~/Programming/OpenMC_inputs/DM1_production/libraries/production.h5`
    (199,804,529 bytes, SHA-256 `566b678e…c3e85`, recorded in the submodule): 21 compositions ×
    1,080 states.
    - C1: the engine's reader reads it with no diagnostic, every composition usable (the
      development-library test run against it: 8 of 9 pass; the ninth asserts the development grid).
    - C2: mean z −0.091 (bound 0.1), rms 0.962, max |z| 3.905.
    - C3: 0 of 22,680 entries invalid.
    - Orientation check: largest eight-fold symmetric rms, side strips 1.27 (A16-AIC), corners 1.02;
      bounds 1.59 and 1.28. C31-06 1.23 and 0.99; C31-15 1.14 and 1.06. Passes.
  - **Done 2026-12-29:** every item of the acceptance below holds (runs, C1–C3, grid, orientation check); the nodes
    `implemented` with the milestone 2 gate, whose CI covers the reader and the submodule's record.
- **Campaign.** The pinned campaign `production`: the 15 run compositions (§2.1) on the
  branch grid (§2.2) at the §2.3 statistics (100,000 particles, 40 inactive and 100 active
  batches, library tallies, iterated fission probability, one seed per run identifier), run
  identifiers `<composition>_prod_tf<K>_tm<K>_rho<g/cm³>_b<ppm>`. Order: the coarse tier
  first (fuel 294, 600, 1200, 2500 K; moderator 294, 400, 500, 600 K; density 0.5, 0.71187,
  0.9, 1.01 g/cm³; boron 0, 975, 2000, 2500 ppm: 256 states, 3,840 runs, about 2.6 days at
  the planning rate), compositions in turn, purpose `production coarse`; then the other 824
  states (12,360 runs), compositions in turn, purpose `production fine`. Banyan, 24 runners ×
  16 threads at nice 18, as the development library.
- **Required pin.** The `production` runner refuses to start unless the OpenMC package, the
  environment SHA-256 and the nuclear-data SHA-256 equal those of §2.4, and the model files
  (`dm1_sizing/lattice_model.py`, `dm1_sizing/pellet_profile.py`, `beavrs/`) are identical
  to those of the pilot's commit `49b4978`. Adding the campaign changes the model commit, not
  the model, so the pilot's agreement still holds; each run records its own commit. A smoke
  run (`--smoke-particles`) warns instead, as in the pilot.
- **Per-run check** (a new check script, run on the copies on the laptop as runs finish).
  Each run: statepoint SHA-256 equal to its `done.json`; pin equal to the required pin, one
  model commit across the campaign; the §2.3 statistics; source entropy with drift z =
  drift/σ (least-squares drift over the active batches, σ widened for lag-one correlation, as
  in the pilot) and |z| ≤ 5, and every active batch within 5.5 standard deviations of the
  active mean; the run's one-entry library valid in every entry (library contract §3.4,
  which includes every cross section positive and finite). The campaign: rms of the drift z
  ≤ 1.2 (the C2 rule). Why these bounds: among 16,200 runs, |z| > 5 has probability 0.009 for
  a unit-normal z, and a batch beyond 5.5σ 3.8e-8 per batch (0.06 runs expected); the
  pilot's 3σ drift and 4σ band would flag about 44 and 100 runs by chance alone. Measured on
  400 random development-library runs (40 active batches): drift z rms 1.03, max 3.5;
  largest active deviation 3.8σ. A run that fails goes to the Captain with its evidence
  before any library is written from it.
- **Writer.** The change of library contract §7.5 (2026-12-15): layout symmetry, side and
  corner factors averaged over the faces and corners it makes equal, rotated compositions;
  the writer report as §7.5 states it. A purpose filter in the writer's lattice mode, so that
  the coarse library is written from the coarse-tier runs while the rest run. Writer tests:
  the layout symmetry of every BEAVRS pattern (eight symmetries for the eight-fold symmetric
  ones, two for the 6- and 15-absorber patterns); each rotated composition's layout equals
  its BEAVRS pattern's; faces, corners and pin cells moved by each of the eight symmetries on
  a constructed entry; eight-fold symmetric compositions written as before the change; the
  purpose filter.
- **Development library** rewritten with the changed writer (21 compositions × 1,152
  states) and the engine's development-library test updated to 21 compositions.
- **Libraries.** The coarse production library (256 states) when the coarse tier is done;
  the production library (1,080 states) when all runs are done. Both in
  `~/Programming/OpenMC_inputs/DM1_production/libraries/` (§1.3: nothing uploaded); the
  submodule records each file's SHA-256 and size.
- **Acceptance.**
  - Every run passes its per-run check, or the Captain has decided on each one that fails.
  - C1–C3 on the coarse library (reported) and on the production library (the gate).
  - The production branch grid replaces the present grid in `BranchGrid`'s meaning.
  - Orientation check: the faces and corners that the layout symmetry makes equal agree in
    C31-06 and C31-15 as closely as in the 13 eight-fold symmetric compositions, where the
    symmetry is exact and every difference is noise. Per run composition, the rms over all
    its entries and both groups of the side-strip (corner) z of the writer report (library
    contract §7.5) is at most 1.25 times the largest such rms among the eight-fold symmetric
    compositions of the same library. Measured 2026-12-15 on 60 random development-library
    runs per composition: eight-fold symmetric side strips 1.08–1.29, corners 0.93–1.07;
    C31-06 and C31-15 under their layout symmetry side strips 1.22 and 1.02, corners 1.06 and
    1.08; averaged over all four faces their side strips would give 12.4 and 15.8 and their
    corners 1.95 and 1.94, so the check sees a wrong symmetry. The factor 1.25: the rms is
    above one by a composition-dependent amount (the spread among the symmetric compositions
    is a factor 1.19 for side strips and 1.15 for corners), so without a margin C31-06 or
    C31-15 at the noise level would exceed the largest of the 13 by chance alone, as C31-15's
    corners do in the measurement; a wrong symmetry gives at least 1.8 times. This replaces
    the bound written 2026-12-15 before the measurement, rms ≤ 1.2: the z treats the strips
    as independent, which they are not (a batch's source tilt moves opposite strips apart),
    and that bound fails on eight-fold symmetric compositions (A16-AIC 1.27, B24-AIC 1.29,
    C31-AIC 1.29).

### DM1.6 Reflector models

- **Contract frozen 2026-12-23** while the `production` campaign runs; node `ReflectorData`
  and the nodes of its L3 diagram `partial`. The session builds everything up to the runs and
  stops before them: the runs need banyan, which DM1.5 occupies. The freeze-time changes of
  §3.1 (no neutron shield in the flat-face model; 60 cm of water past the axial nodes) and
  §3.2 (two constants from the fuel-face current and the node flux) are recorded there.
- **Models** (§3.1), one builder module beside the lattice model, reusing the BEAVRS
  builder's core, its materials at the model state and the lattice campaign's assembly
  universes (C31, B24, A16; rods out, the lattice model's rod position).
  - Radial models: the root cell is the window box intersected with the inside of the vessel
    outer cylinder, filled with the builder's core universe (the lattice model's builder call) with the window's
    fuel positions replaced by the chosen assembly; the boundary conditions of the root
    cell's surfaces (reflective on the window planes and the slice planes, vacuum on the
    cylinder); the builder's own vacuum surfaces inside the window (the vessel cylinder,
    z = 0 and 460 cm) coincide with the root's or lie outside the slice. Window positions
    that are not fuel keep the builder's baffle and water universes.
  - Axial models: the root cell is the column box (one pitch square centred on the
    assembly, reflective sides) between the two z planes of §3.1, filled with the builder's
    three-dimensional assembly stack (B24, A16 or C31; the lattice composition's pattern, no
    burnable absorber, no RCCA: an approximation recorded with the data, since rodded
    columns would see the rod's plenum and spider in the top reflector); outside the
    builder's axial extent (below 0 cm, above 460 cm) water at the model state.
  - Every material at the model state: moderator temperature, density and boron everywhere
    there is water (the whole reflector is at the model state; the engine picks the state per
    region, TM §18.1); fuel at 900 K; structures at the moderator temperature.
  - A geometry specification per model kind (`face`, `corner`, `top`, `bottom`; the full-core
    model `fullcore`) that the writer and the check read: the node mesh edges (cm), the
    reflector node's index, its fuel faces, its outer faces, the strip width.
- **Tallies** (every reflector model; names are part of the contract).
  - `nodes`: a rectilinear mesh of the engine nodes of the window: radial models one pitch per
    node in x and y, the slice in z; axial models the column in x and y and in z the fuel
    layers and the reflector node of §3.1 (top: 342.72031, 362.64954, 382.57877, 402.508,
    424.01164 cm; bottom: 15.24436, 36.748, 41.828, 62.148, 82.468 cm).
  - The multigroup library of the lattice model's types without the delayed-neutron and
    χ types, two groups at 0.625 eV, on the regular mesh `mgxs nodes`: the `nodes` bins for
    the radial and full-core models, the reflector node alone for the axial models. (Amended
    2026-12-23, before any run: OpenMC's mesh domain takes only regular meshes; was "on the
    `nodes` mesh domain".) Whether OpenMC 0.15.3 gives the mesh-domain diffusion coefficient
    is checked by the smoke run below; if not, the contract comes back.
  - `node flux`: `nodes` mesh × two groups, score flux.
  - `node currents`: `nodes` mesh surfaces × two groups, score current; the net current at a
    face is outgoing minus incoming, signed along the outward normal of the reflector node.
  - `strips`: a rectilinear mesh whose edges are those of `nodes` plus planes at w = 0.04 cm
    (the lattice edge strip width) from every `nodes` edge, on both sides inside the mesh: in x
    and y at every edge, in z (axial models) at the interior edges; × two groups, score flux. A
    face's strip is the w-thick layer of the node along that face without the corner squares
    (volume w(a − 2w)·H radially, a²·w axially), on both sides of every face between two nodes.
    (2026-12-23, before any code: the planes at the outer x and y edges added, which the corner
    squares need.)
  - Source entropy on the fuel: 17 × 17 per assembly position in the window (the corner
    model's 34 × 34 over [4.5, 6.5]² pitches), the axial models also 30 bins in z over their
    fuel.
  - The full-core model: `nodes` is 17 × 17 over ±8.5 pitches (every reflector position; the
    outer nodes cross the barrel, and some the shield; corrected 2026-12-23, was "inside the
    barrel's inner radius"); the multigroup library, `node flux`, `node currents`
    and `strips` as above; entropy 17 × 17 per fuel assembly.
- **Campaigns** (all pinned; the runner, its resume and `done.json` as the production's).
  - `reflector-nominal`: 8 runs at the nominal state (fuel 900 K, moderator 580 K,
    0.71187 g/cm³, 975 ppm): first `face_C31_nominal`, `corner_C31_nominal`,
    `top_B24_nominal`, `bottom_B24_nominal` (the measurement of the §10 albedo risk), then
    `top_A16_nominal`, `top_C31_nominal`, `bottom_A16_nominal`, `bottom_C31_nominal`
    (the sensitivity runs). It runs first; the orchestrator analyses the first four (albedo
    sign, balance z, entropy) before `reflector` is launched.
  - `reflector`: the four models × 216 states (§3.1: moderator 294, 400, 500, 550, 600,
    650 K × density 0.5, 0.6, 0.71187, 0.8, 0.9, 1.01 g/cm³ × boron 0, 500, 975, 1500, 2000,
    2500 ppm; fuel 900 K), 864 runs (2026-12-26: 1,728, beside A16 and beside C31, `<model>_<fuel>_refl_…`), identifiers `<model>_refl_tm<K>_rho<g/cm³>_b<ppm>`,
    models in turn, purpose `reflector`.
  - `fullcore`: one run `fullcore_radial_nominal`, the BEAVRS cycle-1 two-dimensional core
    (the builder's loading, the 10 cm slice, all rods out, vacuum at the vessel) at the
    nominal state, 1,000,000 particles × (300 inactive + 500 active) batches, entropy as
    above. About 20 hours on 16 threads [INFERENCE: lattice histories per second].
  - Reflector runs use the §2.3 statistics without iterated fission probability and without
    the lattice library tallies: 100,000 particles, 40 inactive and 100 active batches, one
    seed per run identifier.
  - Machine time: 872 runs at about 25 minutes on 24 runners ≈ 15 hours, plus the full-core
    run [INFERENCE: the production's rate; the axial models are three-dimensional].
- **Required pin.** As DM1.5's (package, environment SHA-256, nuclear-data SHA-256 of §2.4),
  with the model files `dm1_sizing/lattice_model.py`, `dm1_sizing/pellet_profile.py`,
  `beavrs/` and the reflector model module identical to those of the reflector model
  commit, the submodule commit that holds the reviewed models, recorded in the campaign
  module after review. The `production` campaign keeps its own files and the pilot's commit.
  The packed nuclear data cover every material of the BEAVRS core (checked 2026-12-23: the 18
  materials the builder creates need no nuclide outside the packed set), so the data SHA-256
  holds.
- **Per-run check** extended to the three campaigns: the statepoint SHA-256, the pin, the
  statistics of the campaign, the entropy drift |z| ≤ 5 and every active batch within 5.5
  standard deviations (bounds and reasons of DM1.5), the campaign's rms drift z ≤ 1.2; a
  `reflector` or `reflector-nominal` run's one-entry reflector data valid (library
  contract §3.4 and §7.6, which includes the albedo ≥ 0).
- **Writer** (library contract §7.6): the reflector set `beavrs_reflectors` from the
  `reflector` campaign: axes moderator density, moderator temperature, boron; 10
  compositions (the flat-face and inner-corner data in their four orientations, top,
  bottom); the equivalence of §3.2 with first-order standard deviations; the `albedo`
  quantity (library contract §3.3, additive); the provenance group `/provenance/reflectors`.
  The lattice mode takes the reflector campaign directory and writes both sets into one file;
  a reflector-only mode writes the reflector set alone. The writer report gives per model the
  C4 residuals, the balance z (the tallied outer-face current minus the balance's, over their
  combined standard deviation; mean, rms and largest |z|), the continuity of the strip flux
  across the fuel face and the range of every quantity. (Library contract §7.6 amended
  2026-12-23, before any run: the node's fission cross sections are bounded by round-off
  instead of required to be exactly 0, since tracks on the shared fuel plane score; §6: the
  reflector provenance's pin attributes exist only for pinned runs, as the lattice's, and its
  runs are rows of the one `/provenance/runs`.)
- **Engine reader.** `albedo` read and validated (library contract §3.3, §3.4); its use as
  a boundary condition comes in milestone 2 (2.8).
- **Full-core radial check.** Every reflector position of the full-core run solved by §3.2 in
  each direction in which it has a fuel neighbour (its fuel-face current, its node flux, the
  flat transverse leakage of its other faces' tallied currents; corner-only positions in the
  direction away from the core in x and in y, no discontinuity factor), against the
  `reflector-nominal` entry of the model that serves it, in the matching orientation: D, Σa,
  Σ12, fuel-face factor and albedo, each as a difference with its combined standard
  deviation. The sensitivity runs: the top and bottom data with A16 and C31 against B24 at
  the nominal state, likewise. Both reported, not pass/fail.
- **Smoke runs** (the Captain's permission of 2026-12-23: smoke runs only on the laptop):
  the five models (face, corner, top, bottom, full core) at the nominal state at about 2,000
  particles × 10 batches, unpinned, to test the models, the tallies, the writer and the check
  end to end; not data.
- **Tests.** Model builders: geometry (window extents, boundary conditions, the fuel
  positions and their universes, no shield at 0°, the corner's diagonal symmetry, the axial
  node edges and water extension), materials at the state, tallies and meshes by name,
  entropy meshes. Campaign: run lists (counts, identifiers, order, statistics, seeds), the
  required pin per campaign. Writer: the equivalence on constructed nodes with analytic
  solutions (zero and nonzero transverse leakage, a degenerate κ1 = κ2 rejected), C4 solved
  back, the propagated standard deviation against finite differences, the diagonal average,
  the orientations, the zero quantities, provenance, a reflector-only file read back. Reader:
  `albedo` valid, absent, negative and NaN.
- **Acceptance.**
  - Built: models, campaigns, writer, check and reader reviewed and their tests passing; the
    smoke runs written to a reflector-only library that the engine reads with no diagnostic.
  - After the runs: every run passes its per-run check, or the Captain has decided on it; no
    negative albedo, or the Captain has chosen an option (§10); C4 (§7) on every entry; the
    reflector set passes the engine's validation (C1); the full-core check and the
    sensitivities reported.

- **First four runs 2026-12-26** (`face_C31`, `corner_C31`, `top_B24`, `bottom_B24`, 8 to 10 minutes
  each). The `reflector` grid is held: the flat-face and bottom data are invalid, with negative
  albedos in both groups.
  - The risk of §10 did not occur. The tallied outer-face current points outward in both groups in
    all four runs, by 9 standard deviations or more, and agrees with the node balance (largest
    balance z 1.79).
  - The cause is the equivalence of §3.2. The nodes are 2.9 to 9 diffusion lengths thick, and
    fixing the slab by its fuel-face current and node-average flux leaves the outer-face flux as a
    small remainder of large terms. The heterogeneous node (baffle, water, barrel) is not that slab.

    | Model | Slab flux at the outer face / node average, fast and thermal | Tallied there | Albedo now | Tallied current / tallied flux |
    |---|---|---|---|---|
    | Flat face | −0.043, −0.070 | 0.121, 0.254 | −0.75, −0.18 | 0.266, 0.044 |
    | Inner corner | 0.317, 0.282 | 0.387, 0.228 | 0.128, 0.055 | 0.107, 0.072 |
    | Top | 0.124, 0.060 | not tallied | 0.34 ± 0.11, 0.47 ± 0.49 | – |
    | Bottom | −0.040, −0.004 | not tallied | −0.92 ± 0.29, −2.1 ± 23 | – |

  - The outer albedo hardly matters to the fuel. Fixing it beforehand and solving the slab from the
    fuel-face current and that albedo, the fuel-face factor (which then keeps the tallied fuel-face
    flux and current) changes by at most 0.4 % for an albedo of 1/2 (its sd is 0.2 to 1.5 %), and by
    at most 0.7 % radially and 1.9 % axially for any albedo from 0.03 to zero flux. The slab's node
    flux is then no longer the tallied one: up to 2.4 % off (flat face, top, bottom) and 5.6 %
    (inner corner) for 1/2.
  - **Open, the Captain's:** the option. (A) the vacuum albedo 1/2, fixed for every model: no change
    to models or runs, never negative. (B) the tallied current over the tallied outer-face flux: the
    axial models need one more strip tally and their runs repeated, and it can still be negative at
    another state. (C) the options of §10 (two reflector nodes, an albedo matrix). A and B change
    §3.2, C4, library contract §7.6 and the writer.
  - The entropy drift z of the four has rms 1.47 (bound 1.2, meant for a whole campaign: four
    normal draws exceed it about one time in five), largest |z| 2.55 (bound 5).

- **Captain's decision 2026-12-26: option C, more detail than one outer albedo; before a form is
  chosen, what other codes and recent research do.** Survey the same day (papers marked * read in
  abstract only):
  - Production practice is one reflector node, a black outer edge in the lattice calculation, and
    discontinuity factors at the fuel face from the homogeneous solution: CASMO5/SIMULATE (CASMO5 PWR
    Methods and Validation Report, ML15355A290, §2.3.8), McCARD/MASTER (Energies 18, 5065, 2025),
    Scarabée (source, `reseau/reflector`). CASMO5 gives typical factors 1.25–1.30 fast, 0.20–0.35
    thermal. SIMULATE5 can also model the baffle explicitly (ML15083A470).
  - The negative flux at the outer edge is known: Scarabée raises both diffusion coefficients in 1 %
    steps until it is positive.
  - An albedo matrix at the fuel face: Lefebvre-Lebigot (Marguet §13.7–13.8), from slabs with two
    driver spectra. Response-matrix equivalence puts it into a reflector node and depends less on the
    neighbouring fuel: Müller, NSE 103 (1989)* and 109 (1991)*, Machach and Hébert, NSE 201 (2027)*.
    The 1991 paper warns of significant power errors from one-dimensional data at core corners.
  - The in-scatter diffusion coefficient improved the core power in every benchmark of Machach et al.,
    NSE 199 (2025)*. No source found uses a second reflector node against the negative flux.
- **Last four nominal runs and tests, 2026-12-26.** All eight are done. The bottom data are invalid with
  all three fuels.
  - A second reflector node does not help: with both tallied face currents the slab's outer flux is
    still negative (flat face −0.043 ± 0.002 and −0.056 ± 0.005 of the average).
  - One matrix at the fuel face, $J_1=R_{11}\phi_1$, $J_2=-R_{21}\phi_1+R_{22}\phi_2$, fits A16, B24 and
    C31 within noise: top χ² 2.5 (2 degrees of freedom) and 0.5 (1), bottom 4.0 and 0.3.
  - The fast diffusion coefficient is suspect. The flat face has 0.89 cm and a fast factor of 0.97; with
    1.2 to 1.3 cm both outer fluxes are positive and the factors 1.12–1.17 and 0.30–0.31. That it is
    too small, and that OpenMC's transport correction is why, is [INFERENCE]; the fuel's coefficients
    come from the same tally type.
  - The entropy drift z of the eight has rms 1.63 (chance about 0.6 %), largest 3.29 (`top_A16`): the
    source convergence of these models must be looked at before the grid.
- **Machach and Hébert read in full, 2026-12-26** (NSE, DOI 10.1080/00295639.2025.2607283; also the
  SIMULATE5 slides ML15083A470: SIMULATE-3 has the baffle implicit from 1D data, SIMULATE5 explicit on a
  submesh from 2D data).
  - Their method (LERM, §II): one reflector node with its own averaged cross sections; at the fuel face
    a 2 × 2 factor matrix, $\phi^*=\mathbf F\phi$ (Eq. 7), from as many driver fuels as groups (Eq. 12);
    at the outer edge an albedo matrix from both tallied face currents (Eq. 16). A core corner is only
    approximate in it (§II.B.4).
  - On our runs, matrix from A16 and C31. As published, the outer albedo matrix is unusable (top
    −27, 14; −7.9, 4.1; bottom −0.4, −3.4; 0.0, −1.1). With a black outer edge (1/2) instead,
    $\mathbf F=\mathbf R^{-1}\mathbf M$, where R is the tallied response $J=\mathbf R\phi^*$ and M that of the
    homogeneous node: no outer flux enters. It predicts the currents beside B24 within noise: errors
    (0.0001 ± 0.0013, −0.0006 ± 0.0008) top and (0.0006 ± 0.0010, 0.0003 ± 0.0005) bottom, in units of
    the fast face flux.
  - One-fuel factors from C31 used beside A16 miss the thermal current by 0.0029 ± 0.0010 (top) and
    0.0041 ± 0.0008 (bottom), of −0.020 and −0.011.
  - The response at the fuel face is the same for any diffusion coefficient, which F absorbs. The paper's
    own fast reflector factor is 0.90 (Table 2, heavy steel reflector), so our 0.97 alone does not show
    that the coefficient is wrong.
  - The engine's two-node solve (TM Eq. 5.23) takes a full matrix in place of the diagonal factors.
  - The Captain approves this form 2026-12-26 (the matrix with the black outer edge), and the small runs
    below; the contract that follows is for her approval.
- **Check runs, 2026-12-26** (`reflector-check`, submodule `8a491ef`, own checkout
  `/home/aurja/dm1-reflector` on banyan; 12 runs, none failed, 12 to 19 minutes each).
  - Matrix from A16 and C31, tested on B24, error in the current over its standard deviation (fast,
    thermal), lower triangular: flat face −1.3, 0.5; inner corner −0.4, −0.2; top 0.4, −0.9; bottom 0.8,
    0.4. One-fuel factors from C31 used beside A16 miss the thermal current by 39 % (flat face, z 23)
    and 31 % (inner corner, z 14).
  - The upper off-diagonal element is zero within noise in all four models; setting it to zero cuts the
    standard deviation of the fast element from 0.02–0.03 to 0.001–0.006.
  - Source drift: not an unconverged source. Repeats of `top_A16` drift with either sign after 40
    inactive batches (z −0.4, 1.8, 2.3, −0.6) and after 240 (−0.1, −2.4, 0.0, 0.4), rms 1.36; the
    interface ratios agree between the two groups within 0.0005, and their spread does not exceed the
    reported standard deviations. The z understates the noise of slow axial modes.
- **The fast diffusion coefficient of the library is too low, 2026-12-26.** Unrodded A16,
  B24 and C31 have 1.11 cm in the production library at the nominal state; the others not checked.
  - Measured inside the fuel of the six axial runs, as minus the tallied current over the flux gradient:
    1.44 to 1.48 cm, 30 to 34 % higher (σ 0.01 to 0.03).
  - Library fuel with the tallied reflector response gives k above OpenMC in all nine slab cases: 2,270
    to 2,830 pcm (flat face, 15 % leakage), 570 to 650 (top, 3 %), 800 to 1,070 (bottom, 5 %). With the
    fast coefficient 1.3 times larger: 570 to 660, 90 to 125 and 130 to 240.
  - Cause: OpenMC's `DiffusionCoefficient` averages the transport cross section over the whole fast
    group and inverts the average. The statepoints hold only the two-group sums, so it cannot be
    recomputed from them. Cross sections, factors and form functions do not use it.
  - The reflector matrix does not depend on it at the fuel face. The other libraries (development,
    second core, present) come from the same tally type [INFERENCE: equally low].
  - The Captain, 2026-12-26: work on the present data with a simple correction factor, make the code work,
    and redo the runs later if necessary (item 8 below).

- **Fine-group diffusion coefficient, 2026-12-26.** 16 lattice runs with XMAS-172 flux, total and P1
  scattering tallies (`dm1_sizing/diffusion_check.py`, 1e5 × (40 + 100), no pin; laptop copy
  `DM1_production/diffusion`). The P1 equations with in-scatter give 1.434 to 1.439 cm in the fast group for
  A16, B24 and C31 at the nominal state, where the axial runs measured 1.44 to 1.48; the out-scatter formula
  gives 1.56. From the same tallies, OpenMC's formula gives the library's 1.105 to 1.107.

  | A16, nominal except | Fast, over the library's | Thermal, over the library's |
  |---|---|---|
  | nominal | 1.298 | 1.167 |
  | density 0.5 g/cm³ | 1.268 | 1.154 |
  | density 0.6 | 1.283 | 1.160 |
  | density 0.8 | 1.308 | 1.169 |
  | density 0.9 | 1.321 | 1.171 |
  | density 1.01 | 1.331 | 1.174 |
  | boron 0 / 2500 ppm | 1.297 / 1.299 | 1.159 / 1.176 |
  | moderator 294 K | 1.299 | 1.238 |
  | fuel 294 / 2500 K | 1.295 / 1.304 | 1.166 / 1.166 |

  Other assemblies at the nominal state: fast 1.291 (A16-AIC) to 1.301 (B24), thermal 1.166 to 1.191. So the
  fast correction depends on density and hardly on anything else.
- **Interim library, 2026-12-26**: `libraries/interim_reflector.h5`, the production assemblies with the fast
  coefficient × 1.30 and the reflector set from the nominal runs. Taken from the tallies above, not from
  the plant. On BEAVRS, a density-dependent fast and thermal correction instead moves critical boron by 3 to
  8 ppm and no bank worth by more than 17 pcm, so one number is enough for now. Results: milestone 2 plan §3 2.8.

- **Reflector runs at the state of the DM2 references, 2026-12-26** (550 K, 0.8 g/cm³, 975 ppm; the first
  eight of the grid, submodule `7e9b9fa`, 10 to 15 minutes each; `DM1_production/reflector-reference-state`). Every run
  passes its check; source drift rms 0.64 radial, 1.56 axial (bounds 1.2, 1.7). Every element of the
  matrices agrees with the nominal state's within 2.5 standard deviations. `libraries/interim_reference_state.h5` holds them with the
  assemblies' fast coefficient × 1.308. BEAVRS there, converged, predicted before any reference is known: k
  1.00323 with all rods out, 0.99609 with bank D in, bank D 714 pcm.

- **Fine-group tallies of the reflector models, 2026-12-26** (contract item 8, §12 H3). Every node keeps its
  flux, collision rate and P1 scattering matrix in 172 groups; the writer forms the reflector's diffusion
  coefficients with the in-scatter formula and propagates their standard deviations. The flux must be a
  track-length estimate: scored at collisions, as in the lattice study, the helium of the rod plenum gave
  5.3 ± 4.0 cm in the top reflector. Laptop smoke runs (nominal state, A16, 1e5 active histories), fast
  coefficient against the library formula's: face 1.24 ± 0.02 (0.89), corner 1.19 ± 0.02 (0.82), bottom 1.42 ±
  0.04 (1.01), top 2.03 ± 0.06 (1.46) cm. The formula assumes one spatial shape for all fine groups, which
  holds less well in a reflector than in fuel; no independent measurement of the reflector's coefficient
  exists. The fuel-face response does not depend on it. The grid runs with these tallies, so the
  eight runs already made at the state of the DM2 references are made again with it. One reviewer approved
  the change for pinning (`b94d5c6`; the full-core check now leaves out coefficients formed by another
  method). `REFLECTOR_MODEL_COMMIT` is `b94d5c6`; both the top and corner models read back from smoke runs on
  banyan. The grid is armed there: `/home/aurja/dm1-reflector/start_grid.sh` starts its 24 runners of 16
  threads when the last `reference` runner ends (submodule `eb87d0d`).

#### Contract: the factor matrix of the reflector nodes (approved by the Captain and frozen 2026-12-26)

1. **Definition.** On a reflector node's fuel face the true surface flux is
   $\phi^*_g=\sum_{g'}F_{gg'}\phi_{g'}$, $\phi$ the homogeneous flux of the reflector node at that face
   (Machach and Hébert, Eq. 7), with $F_{12}=0$: up-scatter is folded into $\Sigma_{12}$, so the thermal
   flux does not act on the fast one. Departure from the paper: the outer edge is black, albedo 1/2 in
   both groups, instead of an albedo matrix.
2. **Runs.** Each of the four models at the 216 states with A16 and with C31: 1,728 runs, statistics
   unchanged. B24 at the nominal state is the test fuel.
   **Done 2026-12-27, 22:21 CET.** 1,726 of 1,728 runs passed the per-run check. Two fail one criterion, the entropy drift (limit 5):
   `corner_A16_refl_tm500_rho0.9_b2000` 5.13 and `top_A16_refl_tm600_rho0.9_b0` 5.02; drift over all runs rms 1.17, axial models 1.46. The limit stands; the
   two runs stay marked failed until repeated or judged by the Captain. `reflectors.h5` was written from all 1,728, those two included: no invalid entry, largest
   node balance defect 3.1 standard deviations. Fast factor beside A16 against C31 differs by 1.7 to 1.8 standard deviations rms in the axial models (largest 4.1), below 0.8 in the radial ones.
3. **Equivalence.** Node cross sections: the mean of the two runs. Per run, the slab of §3.2 with the
   tallied fuel-face current and transverse leakage and the black outer edge gives $\phi$; the
   reflector-side strip gives $\phi^*$. $F_{11}$ is the least-squares fit of the two runs, $F_{21}$ and
   $F_{22}$ solve them exactly. The inner corner is averaged over its diagonal as now. Standard deviations
   by first-order propagation.
4. **Library contract.** New optional quantity `discontinuity_matrix`, `[6, 2, 2]`, unit `1`, the unit
   matrix on faces without fuel; the reflector set holds it instead of `discontinuity_factor`, never
   both. Valid when finite, $F_{11}>0$, $F_{22}>0$, $F_{12}=0$. The writer no longer writes `albedo`; the
   reader and the boundary kind `library` stay.
5. **Engine.** TM Eq. (5.23) takes the full matrix; interpolation per element. The outer faces of the
   BEAVRS input become `vacuum`. In a reflector node the hybrid kernel is the analytic one, as in item 3;
   with pure NEM or finite differences the response differs, and that is reported.
6. **Checks.** The stored data solved back give the tallied thermal strip flux of both fuels to 1e-10; the
   fast fit's residual at most 5 standard deviations. B24 at the nominal state: every current within 3
   standard deviations. Engine: a diagonal matrix gives today's result bit for bit; a slab with a
   reflector node reproduces the response of item 3 for each fuel; forward and adjoint k agree as today.
7. **Source drift.** Per run |z| ≤ 5 as now. The campaign bound 1.2 becomes 1.7 for the axial models: the
   measured 1.36 with a quarter added, since eight repeats fix it only to about that.
8. **Diffusion coefficient first.** Before the grid starts, a fine-group transport tally is chosen on a few
   nominal runs so that the fast coefficient reproduces the measured 1.44 to 1.48 cm in the fuel, and is
   added to the reflector runs. Amended by the Captain 2026-12-26: until then an **interim library** carries
   the assemblies' fast coefficient times one recorded factor and the reflector set from the nominal runs,
   which holds at one state and has no state axes. Runs are redone later if the results need it.
9. **Not covered.** The inner corner is approximate in this method; the full-core run measures it.
   Whether the matrix should also absorb the fuel side's error (the paper's normalization) is decided
   after item 8, because the wrong coefficient hides it.

- **Done 2026-12-29.** The two failed runs were repeated with 240 inactive batches and pass (`reflector-repeat`, 2 of 2, largest
  batch deviation 2.8 sd); the final library uses them in place of the failed ones. C4 on every entry, C1: DM1.7. *Full-core radial check, reported*
  (eight runs at the state of the DM2 references, against the flat-face and inner-corner models at that state with fuel at 900 instead
  of 600 K; `DM1_production/fullcore/fullcore_radial_reference_s1` to `s8` against `reflector-final/{face,corner}_{A16,C31}_refl_tm550_rho0.8_b975`; `check_fullcore` of `dm1_sizing/reflector_check.py`, submodule `6648382`, called on each run, the eight differences averaged; its command takes the nominal state only, so the call is a one-off, not kept in git). Model minus full core, rms over the positions:

  | Positions | Fast D | Thermal D | Thermal absorption | Σ12 | Fuel-face current, fast and thermal (per fast face flux) |
  |---|---|---|---|---|---|
  | Flat (36 solves) | 2.0 % | 1.1 % | 5.6 % | 6.4 % | 0.0013, 0.0002 |
  | Inner corner (16) | 2.4 % | 2.0 % | 13 % | 6.5 % | 0.0079, 0.0012 |
  | Diagonal corner (8) | 0.1 % | 0.2 % | 3.0 % | 0.0 % | 0.0025, 0.0003 |
  | Fuel at a corner only (32) | 9.5 % | 8.7 % | 50 % | 42 % | — |

  In per cent of the flat-face model's value. The positions with fuel at a corner only hold other steel than the flat-face model that stands in for them; they touch no fuel face. The effect of all
  this on the core is inside the DM2 comparison of milestone 2 plan 2.8.

### DM1.6-x1 Rodded assembly study

**State.** Contract, run list and the 2 % tolerance approved by the Captain 2026-12-26. Model and campaign
`rodded` built (submodule `ae1f137`); one reviewer approved them for pinning after comparing material and
temperature at 3,600 points of each of the 81 assemblies with the library's lattice models, without a
mismatch. His correction to the table below: set 1 does not stand for banks B, SB, SC and SD, nor set 3 for
bank SA in place.

**Question.** The nine banks come out 10 % weak (§12 H4). The library computes a rodded assembly in an
infinite array of rodded assemblies; in the core it stands among unrodded ones. How much of the deficit
is that, once the diffusion coefficients are corrected?

**Model.** Three by three assemblies on the lattice model's slice, whole assemblies, reflective on every
side: the rodded assembly in the middle, its four neighbours and the four diagonal ones without rods. The
engine solves the same nine nodes. The surroundings are those of BEAVRS:

| Set | Middle | Beside it | Diagonal | Stands for |
|---|---|---|---|---|
| 1 | A16 | B24-12 | A16 | Banks A and SE (three B24-12 and one B24-16 beside each), and exactly the four inner positions of bank C. Banks B, SB, SC and SD have C31 beside them on one to three sides |
| 2 | B24 | B24-16 | A16 | Bank D, four of its five positions |
| 3 | C31 | C31-16 | C31 | The third rodded fuel of the library; bank SA itself stands at the reflector, with other neighbours |

**Runs.** Each set with the middle unrodded, with Ag-In-Cd and with B₄C: **9 runs** at 600 K, 550 K,
0.8 g/cm³, 975 ppm, the state of the DM2 references and a point of the production grid, so the
infinite-lattice data exist already. 400,000 particles × (50 inactive + 100 active), 4e7 active histories:
about 13 pcm in k and 19 pcm in a worth [scaled from 27 pcm at 1e7]. About 55 minutes each on 16 threads at
the planning rate of 15,000 histories per second [INFERENCE]; all nine at once beside the reflector grid.

**Tallies.** Per assembly as in the reflector models: two-group data, node flux, currents, edge strips, and
the fine-group tallies.

**What is compared**, each set and absorber, the bank worth by OpenMC against the engine's:

1. with the library's data and the corrected diffusion coefficients;
2. with the middle assembly's cross sections taken from the 3 × 3 run;
3. with its discontinuity factors taken from there as well (from the tallied currents and surface fluxes);
4. with every assembly's data from there. (Made precise
   2026-12-26: the factors are built from the run, with the engine's own leakage shape, so that the engine
   must give it back; this step checks the tallies, the factors and the solver together, and the 2 % is its
   bound. A 1e6-history trial of A16 gave the tallied k within 12 pcm and every flux within 0.5 %.)

The steps split the deficit into spectrum, factors, neighbours and method.

**Outcome, for the Captain's decision.** If steps 2 and 3 close the gap: rodded data from this model, either
as a ratio applied to the present rodded compositions or by rerunning them (six compositions at 1,080
states, 6,480 runs of a nine times larger model, which would belong to DM3). If they do not: the cause
lies elsewhere and the rodded data stay.

**Not covered.** Banks beside the reflector, partial insertion, other states. Whether the correction
depends on density and boron is checked afterwards on a few states, if a correction is chosen.

**Acceptance.** Every run passes the per-run checks of DM1.6; step 4 agrees with OpenMC within
2 % of the worth; results recorded here.

**Result, 2026-12-26.** Nine runs, 33 to 68 minutes each, every one passing its check (submodule `6d33dd6`; copy
`DM1_production/rodded`; study library `libraries/rodded_study.h5`, submodule `ab9452e`). 36 engine runs, all
converged, largest residual 2.5e-10. Rod worth of the engine against OpenMC:

| Middle | OpenMC (pcm) | As the library is, D not corrected | 1. Library, D corrected | 2. + middle's cross sections | 3. + its factors | 4. All from the run |
|---|---|---|---|---|---|---|
| A16-AIC | 2859 ± 20 | −10.0 % | −3.6 % | −2.7 % | −1.2 % | +0.4 % |
| A16-B4C | 3139 ± 20 | −10.4 % | −3.3 % | −2.2 % | −0.6 % | +1.1 % |
| B24-AIC | 3775 ± 21 | +0.6 % | +0.7 % | −1.1 % | −0.8 % | −0.5 % |
| B24-B4C | 4174 ± 21 | −0.2 % | +0.9 % | −0.7 % | −0.3 % | +0.1 % |
| C31-AIC | 2064 ± 15 | −11.3 % | −1.2 % | −1.8 % | −1.2 % | −1.1 % |
| C31-B4C | 2300 ± 16 | −11.6 % | −0.5 % | −0.7 % | +0.1 % | +0.2 % |

- Step 4 is within the 2 % bound: the tallies, the factors and the engine agree.
- The 10 % deficit in A16 and C31 came mostly from the diffusion coefficients (D1 × 1.308, D2 × 1.1685 here). The
  thermal one matters little: without it the first step is 0.2 to 0.6 % lower.
- What the infinite rodded lattice costs is at most 3.6 %, in A16: its down-scatter is 7 to 9 % too low
  and its fast absorption 3 to 4 %, and its thermal factor 3 % too high. In B24 the errors cancel.
- Reading for banks A and SE: their surroundings are set 1, so the lattice's rodded data cost them about 3 %, some
  15 pcm (4 % with the interim library, which has no thermal correction), not the 300 pcm they miss. The power shape remains the suspect; the DM2 references show it.
- One state only (600 K, 550 K, 0.8 g/cm³, 975 ppm), mid-core positions, full insertion.

- **Review.** One reviewer confirmed the conclusion: every table cell reproduced, the lattice data at all nodes
  bit-identical to the library's, the factors rebuilt from a statepoint within noise, and the worths by a
  fine-mesh solver of his own within 0.9 % of the engine's. By that solver the infinite rodded lattice
  alone costs A16 2.5 to 2.9 %. The "D not corrected" column is `production.h5` with `--thermal-factor 1`.

**Recommended to the Captain:** keep the present rodded data with corrected diffusion coefficients; no rerun of the
6,480 rodded states.

### DM1.7 Closing checks and archive

- **Acceptance.** C1–C4 on the final library file; the DBC current; the gate of §8. (The Zenodo DOI,
  part of it until 2026-12-29, moved to DM3.)
- **State, 2026-12-29.** C1–C4 hold on the final library `beavrs.h5`: C1, the engine reads it and solves the 50 runs of
  the milestone 2 comparison; C2, of the assembly data in `production.h5` (C2 passed, DM1.5) only D1 and D2 are
  changed, and flux slope, leakage and reflector-face coefficients are added; none enters the infinite-medium eigenvalue; C3, 0 of 22,680 entries invalid (reflectors 0 of 2,376); C4,
  its reflector set is that of `reflectors.h5` bit for bit, and the writer refuses a set above 1e-10. The submodule's
  Python tests, run after the close: 454 passed on its final commit `6648382`. **Decided by the Captain, 2026-12-29:**
  the Zenodo record waits for the second production library (DM3) and closes with it; DM1 is done without it.

## 7. Checks, references and tolerances

| Check | What | Reference | Tolerance and why |
|---|---|---|---|
| C1 | The engine reads the library | Library contract §4 | All checks pass; zero diagnostics |
| C2 | Infinite-medium two-group eigenvalue from the library entry against the Monte Carlo k of its run: z = (k_lib − k_MC)/σ_k | The lattice calculation itself | Every \|z\| ≤ 5, rms z ≤ 1.2, \|mean z\| ≤ 0.1. In 185 sizing runs: mean −0.09, rms 0.96, max 2.69. Among 16,200 normal draws, \|z\| > 5 has probability 0.009; a mean of 0.1σ_k is about 3 pcm at 1e7 (σ_k about 27 pcm), far below the 50 pcm criterion |
| C3 | Every entry with σ and validity flag; no invalid entry in an assembly composition | Library contract §3.4 | Zero invalid entries: every assembly composition is used in BEAVRS, and the engine rejects a used composition with one |
| C4 | Factor matrix: the homogeneous one-dimensional solution with the stored cross sections, the tallied fuel-face current and the black outer face, times the stored matrix, reproduces the tallied thermal strip flux beside both fuels (library contract §7.6) | §6 DM1.6 | 1e-10 relative: it is the same equation solved back. The fast element is a fit: its two runs agree within 5 standard deviations. Changed 2026-12-26 with the factor matrix; was the node flux and the strip flux from the factor and the albedo of §3.2 |

C2 is not a check of the grid's interpolation accuracy; DM1.1 and DM1.2 cover that against the
accuracy criterion.

## 8. Gate

DM1 closes when C1–C4 pass on the final library, the submodule's Python tests and the
engine's affected tests pass in the local CI, reviewers have approved the writer and reader
changes (AGENTS.md, Review), the DBC checker passes and Planning is updated. (2026-12-29, the
Captain: the recorded Zenodo DOI, a condition until then, moved to the close of DM3.)

## 9. Workflow

- The orchestrator writes every contract, prepares each campaign directory and the launch
  command; the Captain transfers and launches it on banyan. Agents may log in to
  banyan and launch there on her word (2026-12-26; was "Agents never log in to her machines").
- Workers write the generator, the models and the reader change; reviewers review them
  read-only; the orchestrator runs the checks.
- OpenMC runs only as scheduled here, on time the Captain grants.

## 10. Risks

| Risk | Consequence | Response |
|---|---|---|
| Banyan time is shared and the production takes about 10.8 days | Late library for milestone 2 | Coarse tier first; resumable runner with deadline guard |
| The thermal net current at a radial reflector's outer face points inward | Negative group-2 albedo; the engine's boundary condition may not accept it (TM §4.2) | Measured by the first four `reflector-nominal` runs on banyan before the `reflector` runs (the Captain allowed only smoke runs on the laptop, 2026-12-23); options (two reflector nodes, albedo matrix) to the Captain |
| The milestone 2 axial mesh is not fixed when DM1.6 freezes | Top and bottom node heights unknown | Resolved 2026-12-23: the BEAVRS axial mesh, reflector layers 21.50364 cm |
| Library file size | May not fit the repository | Decision at DM1.5 (§1.3) |
| ENDF/B-VII.1 yields not available | Mixed-library yields | JEFF-4.0 fallback, reported in provenance |
| β_eff per group carries 2–8 % noise per state (A7) | Noisy kinetics data | Accepted with A7; the total β_eff is at about 1.25 % |
| Production on another OpenMC build or other data | The library mixes runs | The pin of §2.4 checked before every campaign |

## 11. Changes

| Date | Change |
|---|---|
| 2026-12-01 | First draft, for the Captain's approval. |
| 2026-12-01 | Approved by the Captain with the proposals of §1.2. §2.4 corrected: the campaign build is OpenMC 0.15.3 (conda-forge), not the laptop's 0.15.4-dev94. DM1.1 frozen; its launch uses `--limit 5` (120 runs). |
| 2026-12-06 | DM1.1 and DM1.2 done (§6). The Captain's DM1.2 decisions: ω_D = 0.42; the branch grid gains the fuel node 1800 K (1,080 states per composition, 16,200 production runs, about 10.8 days); η_c = 0.038 stays. §1.1, §1.3, §2.2, §2.5, C2 and §10 updated for the grid. |
| 2026-12-06 | §1.3: the Captain chose ANSI/ANS-5.1-1979 with its 23 groups per isotope for L8, and the ENDF/B-VII.1 fission-yield and decay files for L7, with U-235 yields at 0.0253 eV and U-238 yields at 500 keV; the L7 files obtained. |
| 2026-12-06 | §1.3: the ANSI/ANS-5.1-1979 group constants were found in Schrock 1979 and JAERI-M 8998, and the transcription checked against Schrock's Table 2; the L8 constants proposed to the Captain. |
| 2026-12-06 | L8 approved by the Captain: equilibrium start, no capture correction (§1.1, §1.3). DM1.3 started; its contract frozen (§6), library contract version 2 written (§4.1 summarises it; `albedo` moved to DM1.6 as an additive change); §4.2 L8 check made precise. |
| 2026-12-06 | DM1.3 done (§6): writer and reader approved, the development library written and read by the engine, the present library reproduced. The asymmetric compositions C31-06 and C31-15 to the Captain. |
| 2026-12-07 | DM1.4 started; its contract frozen (§6): the `pilot` campaign at the sizing nominal state, the reproducibility pin recorded by the runner and the writer (library contract §6, additive), the pilot analysis and the one-node check. |
| 2026-12-15 | DM1.4 done (§6): the pilot runs (2026-12-08) pass C1, C2 and the entropy checks; the pin recorded in §2.4; the run time 30 % below the estimate, so the production estimate is presented again (§2.5: 7.6 days at the pilot's rate, 10.8 days kept for planning). |
| 2026-12-15 | The Captain keeps 10.8 days as the production planning figure for now (§2.5). |
| 2026-12-15 | The Captain decides the discontinuity factors of C31-06 and C31-15 (option A, §1.1): averaged over the faces and corners the layout symmetry makes equal, rotated compositions per BEAVRS orientation (§2.1, §4.1, §4.2, DM1.3, DM1.5; library contract §7.5). |
| 2026-12-15 | The Captain grants the machine time for the production runs and the reflector models (§1.3). |
| 2026-12-15 | The Captain decides where the production library lives: Zenodo, CC-BY-4.0, a record of its own; nothing uploaded, library or statepoints, until she ships a real production version (§1.3). |
| 2026-12-15 | DM1.5 started; its contract frozen (§6): the `production` campaign with its coarse tier and required pin, the per-run check, the writer change with a purpose filter, the development library rewritten. The orientation check replaces the bound rms ≤ 1.2 written earlier that day, which eight-fold symmetric compositions fail (§6 DM1.5, L1 in §4.2); library contract §7.5 defines the writer report's strip z. |
| 2026-12-23 | The Captain decides the one failing production run, `C31_prod_tf1200_tm294_rho0.6_b0`: its one-off rerun with seed 314159265 replaces it, as a seed override and an adopted run, adopted once the campaign is complete (§6 DM1.5, acceptance first item). |
| 2026-12-23 | The Captain decides the BEAVRS axial mesh (mesh A, DEFINITIONS): the top and bottom reflector nodes are one assembly pitch high, 21.50364 cm (§3.1); the risk of §10 resolved. |
| 2026-12-23 | The Captain allows OpenMC on the laptop for DM1.6 smoke runs only (about 2,000 particles × 10 batches); the albedo-sign measurement runs on banyan as the first `reflector-nominal` runs (§10). |
| 2026-12-23 | DM1.6 started; its contract frozen (§6): the four models as windows of the BEAVRS builder's core (§3.1), the `reflector-nominal`, `reflector` and `fullcore` campaigns with their own required pin, the tallies, the reflector writer and `albedo` (library contract §3.3, §6, §7.6, additive), the reader change, the full-core check. Freeze-time changes, each with its reason in place: no neutron shield in the flat-face model and 60 cm of water past the axial nodes (§3.1); the two constants from the fuel-face current and the node flux, the outer current compared as a balance z (§3.2, C4); 8 nominal runs instead of 4 sensitivity runs (§3.1). |
| 2026-12-26 | The Captain asks for every hole in the data to be logged for a second production library: §12. |
| 2026-12-26 | The Captain approves the factor matrix and its contract (§6 DM1.6), and that work goes on with the present data and a simple correction factor on the fast diffusion coefficient; runs are redone later if necessary. |
| 2026-12-29 | The Captain closes DM1 without the Zenodo record, which waits for the second production library and moves to the close of DM3 (§1.3, §6 DM1.7, §8). |

## 12. Holes in the data, for the second production library (DM3)

Every known shortcoming of the present data, logged 2026-12-26 on the Captain's instruction, so that the
second production library (DEFINITIONS) closes them together. New holes are added here when found; a
closed one keeps its row with the date. The evidence is in §6 DM1.6 and milestone 2 plan §3 (2.8
groundwork) unless named. Sizes marked [INFERENCE] are not measured. Nothing here is approved to run.

### 12.1 Wrong or missing data

| ID | Hole | Evidence and size | Fix | Runs |
|---|---|---|---|---|
| H1 | Fast diffusion coefficient of the assemblies too low: OpenMC averages the transport cross section over the group and inverts the average | 1.105–1.107 cm against 1.434–1.439 by the in-scatter formula and 1.44–1.48 measured. Ratio 1.268 (0.5 g/cm³) to 1.331 (1.01), 1.291–1.301 over six assemblies. On BEAVRS (corrected to 1.31 against uncorrected) 64 to 149 ppm of boron, 1,168 pcm of the seven banks. **2026-12-27: along z the in-scatter value agrees with a measurement on 148 runs (1.00, method error about 1.5 %); radially the corner runs ask for 2 % more, cause open (milestone 2 plan §3 2.8)** | In-scatter formula from fine-group tallies in every run. Until then × 1.30 | Every state; or a small campaign over density, composition and moderator temperature, applied as a ratio |
| H2 | Thermal diffusion coefficient too low, same cause | Ratio 1.154–1.191, 1.238 at 294 K moderator. With H1 varying by density: at most 9 ppm and 18 pcm per bank. Not corrected in the interim library, not checked against a measured gradient | As H1; check against the thermal gradient of the axial runs | With H1 |
| H3 | Diffusion coefficients of the reflector nodes come from the same tally type | Fast 0.82–0.89 cm radial, 1.01 bottom, 1.46 top; correct values unknown. The response at the fuel face does not depend on them once the matrix is refitted; transverse leakage does | Fine-group tally on the reflector node, then refit the matrix | With the reflector grid |
| H4 | Rodded assemblies are computed in an infinite lattice of rodded assemblies. **Measured 2026-12-26 (DM1.6-x1): at most 3.6 % of the worth once H1 is corrected; most of what follows was H1** | All nine banks 8013 against 8951 ± 59 pcm (coarse library, made-up reflector). About 460 pcm from the factors, 130 from the fast spectrum, 350 unexplained. H1 was in that library, so the split is to be redone | Rodded data from a model of a rodded assembly among unrodded ones | New model; the rodded compositions' states |
| H5 | Reflector data at one state only (580 K, 0.712 g/cm³, 975 ppm) | No reflector feedback: the temperature coefficients (−3.82 against −1.75 pcm/F, rods out) and the boron and power rows are incomplete | The reflector grid | 1,728 |
| H6 | No reflector data at the state of the full-core references (550 K, 0.8 g/cm³, 975 ppm) | The DM2 comparison would mix a reflector state error with the method's; size unknown | The 8 grid runs at that state first; they are part of H5 | 8 of the 1,728 |
| H7 | Assembly data beside the reflector are those of an infinite lattice. **2026-12-27: the down-scatter falls 1 to 5 % where fast neutrons leak out. It explains 97 of 293 pcm and a quarter of the core's tilt; the rest is open (milestone 2 plan §3 2.8, Correction)** | With the fast coefficient × 1.3, k of the slab cases still 570–660 pcm high (flat face, 15 % leakage), 90–125 (top), 130–240 (bottom). BEAVRS errors point the same way [INFERENCE: same cause] | Open: let the matrix absorb it (the paper's normalization), or fuel data from the reflector models. Decide after DM2 | Perhaps none |

### 12.2 Parts the models leave out

| ID | Hole | Evidence and size | Fix |
|---|---|---|---|
| H8 | No spacer grids over the active fuel | **Measured 2026-12-29 (DM2 plan §5):** 66 ± 2 pcm in k, rods out; power moves inwards, +3.1 ± 0.2 % at the central assembly, −1.2 % in the outermost ones. Before: unknown | Smeared or explicit grids in the lattice model |
| H9 | No instrument tubes (58 in BEAVRS) | Unknown | A composition with the tube, or a correction |
| H10 | Withdrawn rods missing from the top reflector; their tips missing from the top 1.87 cm of fuel in 53 assemblies | Unknown; the DM2 references hold them | A top reflector model with the withdrawn rod |
| H11 | The inner corner is treated as one-dimensional, and the four diagonal corners hold barrel that the model's place may not | **2026-12-27:** 0 to 25 % barrel steel by position against 0 (flat) and 17 % (corner) in the models; OpenMC's reflector flux differs by up to 17 % (milestone 2 plan §3 2.8, Bayesian adjustment) | The full-core radial run: data for each reflector position |
| H12 | Fresh fuel only: no burnup axis | Hot full power is compared at 25 EFPD; bias not yet computed | The `depletion` runs give the bias; a burnup axis is not planned before the simulator is finished |
| H20 | No neutron source: neither its strength nor its place in BEAVRS is in the library or in our inputs, and a text search of the BEAVRS specification finds no mention of one. Needed for a subcritical core (project plan P15, the Captain, 2026-12-30) | No effect on any run of today, all critical | Found 2026-12-31: places in Zion's safety report, Fig. 4.2-3; strength in Salem 2's startup report, p. 5. Proposed in the milestone 5 plan §1.2 |
| H21 | The library reaches down to 294 K, but nothing was compared there: no full-core reference below 550 K. Needed for the cold core (P15) | **Compared 2027-01-02** (milestone 5 plan §1.4, Result): k −42, −91 and −60 pcm at 294 K without and with control banks and at 450 K; assembly power rms 1.3 to 2.2 %, within limits that the noise of the reference doubles. Before: unknown | k: closed. Powers: confirmed only loosely, until H23 is closed |
| H22 | Found 2027-01-01: the library's fuel node 1800 K was added because multipole data showed it was needed, but the production runs took no multipole data. OpenMC mixes the data of 1200 and 2500 K there | From finished sizing runs, k at 1800 K without less with multipole data: A16 +121 ± 27 pcm, A16-B4C +47 ± 21, of a Doppler effect of some 2,500 pcm from 600 K. Only fuel hotter than 1200 K is concerned: no steady state of today below full power, hot rods in transients [INFERENCE] | The runs of this node again with multipole data, or a correction from the finished pairs; the Captain decides |
| H23 | Found 2027-01-02: the cold references (`reference-cold`) miss their power statistics by far more than DM2's. Accepted by the Captain the same day with that caveat | σ of the assembly power 0.94, 1.41 and 1.28 % rms, target 0.30; node power 1.21 to 1.71 %, target 1.0; pin power 3.6 to 5.2 %, target 3.0. k is within its target | Some 380 more runs, 4 to 5 days of banyan as run; or another way to less noise, such as fewer, larger runs or octant averages. Considered in DM3 |

### 12.3 Lessons for the campaign itself

| ID | Hole | Fix |
|---|---|---|
| H13 | Finished statepoints hold two-group sums only, so a wrong group formula cannot be repaired from them | Keep fine-group flux, total and P1 scattering in every run |
| H14 | A diffusion coefficient was never checked against a flux gradient before 16,200 runs were spent | Test each quantity against an independent calculation, and run the whole chain to BEAVRS on a coarse library, before the campaign |
| H15 | β_eff per delayed group has 2–8 % noise per state | Accepted 2026-12-01 (A7); reconsider for kinetics (milestone 3) |
| H16 | Library uncertainties of some quantities are upper bounds, since tallies are correlated | Accepted (B6); reconsider if uncertainties are propagated |
| H18 | DM2 assembly powers are known to 0.49–0.51 % rms, with the spacer grids 0.58 %, target 0.3 % | Accepted by the Captain, 2026-12-27 and 2026-12-29; 14 to 15 more seeds per case reach it (about 22 for the grid case), about a day of banyan for the first two |
| H17 | No leakage correction of the assembly spectrum: every lattice is infinite with its own k | **2026-12-27: the same effect as H7. Computed from the 16 fine-group runs: Σ12 falls 0.23 per unit of fast leakage per removal; in its critical spectrum C31 has Σ12 4.5 % lower (milestone 2 plan §3 2.8).** Before: Lattice codes commonly use a critical spectrum [from general knowledge, not checked in `Resources/`]. Compare one state before the campaign |
| H19 | Six delayed groups, not eight: ENDF/B-VII.1 has six, with decay constants that differ by nuclide, so the library's are averages over the fissions; groups 7 and 8 are empty | Logged on the Captain's instruction, 2026-12-27. No effect on steady states. On transients not measured; expected in slow ones and long after a scram [INFERENCE] | True eight-group data with the common half-lives (Spriggs and Campbell): from a nuclear data library that has them, such as JEFF-4.0, or a conversion of the six groups |

**The Captain, 2026-12-27:** the edge compositions, the kept rodded data and the precision of the DM2 references
(H18) are accepted for now; every hole in this section is to be closed by making the runs again when the code is
fully built.

### 12.4 Which hole is closed where (the path agreed by the Captain, 2026-12-26)

DM1 and milestone 2 close on the present runs with corrected data. The second production library is
DM3, a scope proposal (Project plan §4, P12).

| Hole | In DM1, before milestone 2 closes | Left to DM3 (proposed) |
|---|---|---|
| H1, H2 | The present library corrected by the ratio of the fine-group to the coarse coefficient, tallied in the fuel of the reflector grid at all 216 states beside A16 and C31 (found 2026-12-27; noise 0.06 %, fast ratio 1.266 to 1.331 by density alone, thermal 1.147 to 1.286 by moderator temperature first). No further runs. The rodded and burnable-absorber assemblies take it from the 16 fine-group runs [to be checked] | Fine-group tallies in every run |
| H3 | The reflector coefficients from the fine-group tallies the grid runs with | — |
| H4 | Decided by the Captain 2026-12-27: the present rodded data stay, with the diffusion coefficients corrected | The whole branch grid in the chosen model |
| H5, H6 | The reflector grid; its eight runs at the state of the DM2 references first | — |
| H7 | Decided by the Captain 2026-12-27: edge compositions from the reflector grid (milestone 2 plan §3, Proposal 6 option A) | Fuel data in their real surroundings, axial ends included |
| H8–H10 | Measured where DM2 can; reported | Closed if they matter |
| H11 | The full-core radial run | — |
| H12 | The bias from the `depletion` runs (milestone 2) | Not proposed |
| H13, H14, H17 | — | Before and in the campaign |
| H19 | — | Eight-group data |
| H20, H21 | — | Milestone 5 (P15) |
| H22 | — | **Open:** the Captain decides |
| H23 | — | To be considered in DM3 (the Captain, 2027-01-02) |
| H15, H16, H18 | Accepted | Reconsidered |

Order of the work:

1. The eight reflector runs (done 2026-12-26), then the interim library's comparison with the DM2
   references. What remains there of the holes is H1–H4, H7, H10, H11 and H17.
2. DM1.6-x1, a small study on runs the Captain approves.
3. The reflector grid with the fine-group tallies, once the `reference` runs free banyan, before
   `reference-grids` and `depletion`; then the full-core radial run.
4. The corrected production library, DM1.7 and the milestone 2 comparison. A bank that still fails goes to
   the Captain as an exception with its cause shown; no tolerance is loosened.

**Open, the Captain's:** the Zenodo record. DM1 closes on its DOI (§8), and she wants no upload before a
real production version (§1.3): whether the corrected library is that version or DM3's. **Decided 2026-12-29: DM3's.**
