# Data milestone DM1 Plan · Single-assembly library

**Status.** Approved by the Captain, 2026-12-01, as a working plan, with the proposals of §1.2;
problems found during the work are corrected through §11. The scope-1 decisions in §1.1 are
hers, made 2026-11-19 to 2026-12-01. Each sub-milestone's contract freezes when its session
starts (§6). The approval releases the OpenMC runs of §6 in their order, each on machine time
the Captain grants. DM1.1 started and closed 2026-12-01. DM1.2 started 2026-12-05 and closed
2026-12-06.

**Outcome** (Project plan §4). A BEAVRS nodal library from single-assembly OpenMC lattice
calculations, one per assembly composition and branch state, plus reflector models for the
radial, top and bottom reflectors, written under the library contract. Work happens in
`external/BEAVRS_minimal` through its own commits, then a pointer update here.

**Closes on** (Project plan §4, made precise in §7). The library passes the engine's input
validation; at every branch state the infinite-medium eigenvalue from the library's data
reproduces the lattice calculation's eigenvalue within its tally uncertainty; every entry
carries its uncertainty and validity flag. The statepoints are on Zenodo with the DOI recorded.

**Sub-milestones** (§6 gives each one's contract, acceptance and state):

| Sub-milestone | The Captain can then | Concept nodes it builds |
|---|---|---|
| DM1.1 Sizing closure | Know that the branch grid meets the accuracy criterion on the new moderator-temperature intervals and for rodded data, from the 107 relaunch runs | `BranchGrid` (the production grid confirmed), `LatticeGeneration` |
| DM1.2 Doppler weight, fuel axis and second photon run | Set the Doppler weight ω_D and confirm the direct heating fraction η_c from runs, and know whether the 1200–2500 K fuel interval meets the accuracy criterion | `LatticeGeneration`; the ω_D default of `FuelRod` |
| DM1.3 Library contract version 2 and the lattice library writer | Get every data item L1–L3, L6–L10, L12–L14 from lattice statepoints into a library file the engine reads, shown end to end on the development library | `LibraryContract`, `LatticeGeneration` (the writer), `LibraryReader` (reads version 2) |
| DM1.4 Pilot | See one assembly at one state go through the whole chain at production settings, with the run time measured | `LatticeGeneration` |
| DM1.5 Production runs and library | Use the production library of the 15 assembly compositions | `LatticeGeneration`, `BranchGrid` |
| DM1.6 Reflector models | Use radial, top and bottom reflector data with their discontinuity factors and outer albedos | `ReflectorData` |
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
| A2–A6 | Branch grid as defined in DEFINITIONS (fuel 4, moderator temperature 6, density 6 with bounds 0.5 and 1.01 g/cm³, boron 6; 864 states); fuel 5 since 2026-12-06 (1,080 states) | §2.2; a lower density slice can be added later under the reproducibility pin (§2.4) |
| A7 | Iterated fission probability on in every production run | Effective delayed fractions per entry, about 1.25 % relative σ at 1e7 |
| A8 | Full tally set in every production run | §2.3 |
| B1 | Sizing relaunch of the 107 priority runs on banyan | DM1.1 |
| B2, B3 | ω_D from profile runs with windowed multipole data; windowed multipole only for those runs | DM1.2, §5.1 |
| B4 | η_c = 0.038 (water and cladding), plus a second photon run, C31-20 at low density | DM1.2, §5.2 |
| B5 | Accuracy criterion 50 pcm per axis | DM1.1, DM1.2 acceptance |
| DM1.2 (2026-12-06) | ω_D = 0.42 from the profile runs (option A); the fuel node 1800 K joins the branch grid (option B) | `FuelRod` uses ω_D = 0.42; §2.2, §2.5 |
| B6 (L12) | The library stores OpenMC's reported σ, labelled as an upper bound | §4 |
| B7 | Reflector models proposed by the orchestrator | §3 |
| B8 | The six ENDF/B-VII.1 delayed groups held in the engine's eight, groups 7 and 8 at zero abundance (P7) | §4; TM §7.5 rewritten in DM1.3 |
| R1 | Two radial reflector models, flat face and inner corner; corner-only positions use the flat-face data; one full-core radial check at the nominal state | §3 |
| R2 | Separate top and bottom models with B24 fuel; sensitivity runs at the nominal state with A16 and C31 | §3 |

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
| Run | Machine time for the 8 confirmation runs (one round of about 35–60 min on banyan) | DM1.1 | Approved 2026-12-01 (option B); run 2026-12-01 (8 runs, 0 failed, 20–27 min each) |
| Run | Machine time for the DM1.2 runs (about 21 runs at 2e7, about 2 h on banyan [INFERENCE]) | DM1.2 | Approved 2026-12-05; run 2026-12-05 (22 runs with the A16-B4C block, 0 failed, 28–149 min each) |
| Obtain | Windowed multipole files of the fuel nuclides, extracted from the local `endfb71.tar.xz` (its `endfb-vii.1-hdf5/wmp/` holds them; nothing is downloaded) | DM1.2 | Approved 2026-12-05; done 2026-12-05: U-234, U-235, U-236, U-238 extracted (the fuel's uranium nuclides) |
| Obtain | The decay-heat curve and its group fits (PARCS §9.5 Reference [24], Dunn 1989, or a decay-heat standard) | Start of DM1.3 | Open |
| Approve data | The decay-heat group constants (L8) | DM1.3 | Open |
| Obtain | Fission yields of I-135, Xe-135, Pm-149 and Sm-149 and their decay constants for U-235 and U-238 (L7): ENDF/B-VII.1 fission-yield and decay files, which are not on the laptop; the JEFF-4.0 depletion chain on the laptop is the fallback, at the cost of mixing libraries | Start of DM1.3 | Open |
| Run | The run list of the production runs: compositions, branch grid, statistics, tallies, compute estimate (§2) | DM1.4 | With this plan |
| Run | Machine time for the pilot (2 runs, under 1 h) | DM1.4 | Open |
| Run | Machine time for the production runs (16,200 runs, about 10.8 days on banyan [INFERENCE]) and the reflector models (868 runs and one full-core run, about 1 day [INFERENCE]) | DM1.5, DM1.6 | Open |
| Decide | Where the production library file lives: committed to the submodule if it compresses below 50 MB, else on Zenodo with its checksum in the submodule | DM1.5 | Open |
| Obtain | Zenodo record of the DM1 statepoints and the 72 present statepoints, DOI recorded | DM1.7 | Open |

## 2. The production runs

### 2.1 Compositions

Fifteen assembly compositions (BEAVRS cycle 1, NUREG Table 2-3, with the rodded variants of
L6): A16, B24, B24-12, B24-16, C31, C31-06, C31-15, C31-16, C31-20, and A16, B24, C31 each
rodded with Ag-In-Cd and with B₄C. A composition name is the assembly type, its burnable
absorber count and, rodded, the absorber.

### 2.2 Branch grid

The branch grid of DEFINITIONS: fuel temperature 294, 600, 1200, 1800, 2500 K (1800 K added
2026-12-06, DM1.2); moderator temperature 294, 400, 500, 550, 600, 650 K; moderator density
0.5, 0.6, 0.71187, 0.8, 0.9, 1.01 g/cm³; boron 0, 500, 975, 1500, 2000, 2500 ppm. 1,080 states
per composition, 16,200 runs. The grid is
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

### 2.5 Compute estimate

From the development library on banyan (24 runners × 16 threads at nice 18): 121 s active
time per 1e6 histories, 41 s per 1e6 inactive histories, about 15 s start-up. One production
run: about 23 min. 16,200 runs on 24 runners: about 10.8 days [INFERENCE: scaled from the
development-library means; the pilot measures it]. The coarse tier runs first, so a campaign
stopped early still leaves a complete coarser library.

## 3. Reflector models (L11)

### 3.1 Models

Around BEAVRS's 193 assemblies there are 64 reflector positions: 36 next to one fuel face, 12
next to two (an inner corner of the core outline) and 16 touching fuel only at a corner.

| Model | Geometry | Reflector positions served |
|---|---|---|
| Flat-face | C31 assembly, then baffle, water, barrel, neutron shield, water to the vessel liner along x; reflective in y; 10 cm slice as the lattice model | 36 one-face positions and the 16 corner-only positions |
| Inner-corner | C31 assembly with the reflector on two faces, out to the vessel; 2D | 12 two-face positions |
| Top | Three-dimensional B24 assembly with active fuel below the top, then plenum, upper nozzle and core plate region up to the vessel head; reflective sides | The top reflector node of every column |
| Bottom | The same downwards: active fuel, lower nozzle, core plate region | The bottom reflector node of every column |

- Fuel is C31 radially (the outer ring of BEAVRS cycle 1 is region 3) and B24 axially. The
  sensitivity runs repeat the top and bottom models with A16 and C31 at the nominal state.
- State axes (R3): moderator temperature × density × boron on the branch-grid points, 216
  states per model; the fuel stays at 900 K. 4 × 216 = 864 runs, plus 4 sensitivity runs. The
  engine evaluates the radial reflector at the bypass channel state, the bottom at the inlet
  and the top at the outlet (TM §18.1).
- Each model extends to the vessel and ends in vacuum (R4); the reflector node is one engine
  node wide next to the fuel. The axial node heights of the top and bottom reflectors are those
  of the milestone 2 axial mesh, fixed with that milestone before the DM1.6 contract freezes.
- **Full-core radial check (R1).** One two-dimensional full-core run at the nominal state with
  node-wise tallies in every reflector position: each position's data against the model that
  serves it. Reported for milestone 2; not a pass/fail check.
- **For milestone 2.** The models also give NUREG-style variants without new OpenMC runs (flat-
  face data in every position; the top data used at the bottom), for the reflector-sensitivity
  comparison of the full-core results.

### 3.2 Reflector discontinuity factors and albedo

Generalized equivalence theory (TM §5.9, Eq. 5.28; Dem §3.9), reflector side only: in each
group, the homogeneous diffusion equation in the reflector node with its tallied cross
sections is solved in one dimension across the node, matched to the tallied net currents at
its fuel face and outer face and to its tallied node-average flux. The discontinuity factor of
the fuel face is the tallied surface flux over the homogeneous surface flux there; the albedo
of the outer face is the tallied net current over the homogeneous surface flux there (TM
Eq. 4.4). The fuel keeps its single-assembly factors. For the inner-corner model the same is
done on each fuel face with its face-integrated currents, an approximation the full-core
radial check measures.

The library holds each radial reflector composition in four orientations (fuel face x−, x+,
y−, y+), the factors placed on the matching face, so the engine needs no rotation.

## 4. Generator and library (scope 2)

### 4.1 Library contract format version 2

Changes against version 1 (`docs/contracts/nodal_library.md`), written in DM1.3:

- **Σa net of the (n,xn) gain.** `Sigma_a1`, `Sigma_a2` become absorption minus the excess
  neutrons of (n,xn) reactions. Without it the two-group k misses the Monte Carlo k by −119 to
  −204 pcm (sizing analysis §1). A changed meaning, hence version 2.
- New optional quantities: `beta_effective` [8] (iterated fission probability; L9),
  `corner_discontinuity_factor` [4, 2] and `form_function` (pin powers over the assembly
  mean, shape fixed in the DM1.3 contract; L10), detector data (L10), Xe-135 and Sm-149
  microscopic absorption per group and the effective yields of I-135, Xe-135 and Pm-149 (L7),
  `albedo` [2] for reflector compositions.
- File-level constants: the decay-heat group constants (L8) and the decay constants of the
  xenon and samarium chains (L7), with their sources.
- `std_dev.method` gains `tally, reported upper bound` (B6).
- The present library stays at version 1; the engine reads both.

### 4.2 Data items

| Item | From | Library quantity | Check in DM1.3 |
|---|---|---|---|
| L1 | Edge-strip flux over the assembly-mean flux | `discontinuity_factor` (all faces equal by symmetry) | Faces agree within σ; the factor at the nominal state against the sizing value |
| L2 | ν-scatter matrix, TM Eq. 3.5 | `Sigma_s12` effective, `Sigma_s21` | As version 1 |
| L3 | Fission tally | `Sigma_f1`, `Sigma_f2` | ν = νΣf/Σf within 2.4–2.9 |
| L6 | Rodded compositions | Their own compositions | Rod worth sign and size against the sizing runs |
| L7 | Trace Xe-135 and Sm-149 tallies; fission per uranium isotope with the obtained yields | Microscopic absorption, effective yields | Yields within the isotope values they mix |
| L8 | Obtained and approved data (TM §12.3) | File-level constants | Fit reproduces the source curve within its stated accuracy |
| L9 | Iterated fission probability | `beta_effective` | Ratio to physical β within the sizing range (0.90–0.96) |
| L10 | Pin mesh, corner squares, detector tallies | Form functions, corner factors, detector data | Form functions average to one; symmetric within σ |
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
- **Result of the relaunch (2026-12-01).** 4 of 59 measured intervals above 50 pcm (A16-AIC
  boron 500–975 ppm +85±27 pcm, A16-AIC moderator 500–550 K +61±28, A16-B4C moderator
  550–600 K −55±31, C31-B4C boron 975–1500 ppm +52±25), against about 2 expected if every
  true error were zero; χ²/n against zero 1.11 over all 59. The Captain chose (2026-12-01) to
  confirm with 8 confirmation runs: seeds 2 and 3 at the four points, one block after the
  relaunch priorities, launched with 8 runners and `--limit 1`. Their analysis judges the
  seed-only interval error against 50 pcm (the original runs were chosen for their error).
- **Closed 2026-12-01.** The confirmation runs' seeds alone give −5 ± 18, +30 ± 18, +37 ± 20
  and −10 ± 22 pcm at the four points (A16-AIC boron 750 ppm, C31-B4C boron 1250 ppm, A16-AIC
  540 K, A16-B4C 560 K); the original runs were the outliers. With all runs at a point pooled,
  none of the 59 measured intervals exceeds 50 pcm (about 1 expected from noise alone); worst
  per axis at ρ ≥ 0.5: T_fuel 1200–2500 K −41 ± 20 predicted (A16-B4C), T_mod 500–550 K
  +45 ± 19 measured (A16-AIC), ρ 0.5–0.6 +43 ± 6 predicted (C31-B4C), boron 975–1500 ppm
  +38 ± 16 measured (C31-B4C). The production grid of §2.2 meets the acceptance (B5).
  Rodded data fail below ρ 0.5 (+121 to +171 pcm at 0.35), confirming the 0.5 bound. Risk
  outside the criterion: at the rodded off-nominal ρ curvature (factor 2.75 ± 1.06),
  C31-B4C ρ 0.5–0.6 reaches about 120 pcm at 2500 ppm. Findings: SIZING_ANALYSIS §8.
  `LatticeGeneration` stays `partial` (DM1.2 continues it); `BranchGrid` stays `partial`:
  DM1.2 tests its fuel axis and DM1.5 builds the production grid in code.

### DM1.2 Doppler weight, fuel axis and second photon run

- **Builds.** Profile-run and windowed-multipole options in `lattice_model.py`; the pellet
  profile from TM §14 in Python; the runs of §5; their analysis appended to SIZING_ANALYSIS.
- **Acceptance.** ω_D with its uncertainty, or ω_D against power; the 1200–2500 K interval
  error against 50 pcm; η_c at low density against 0.038. Each to the Captain as a decision
  when it changes an engine input or the grid.
- **Contract frozen 2026-12-05.** Node `LatticeGeneration` `partial` (unchanged). `FuelRod`
  stays `planned`: DM1.2 measures the value of ω_D that it will use, and builds none of it.
- **Data.** Windowed multipole files of U-234, U-235, U-236 and U-238 join the nuclear-data pack
  (sha256 in its manifest, listed in its `cross_sections.xml`); OpenMC reads them only in runs
  that switch multipole on. Oxygen and the non-fuel nuclides keep pointwise data, so the
  non-fuel part of every run equals the production model, and all multipole runs share one
  moderator and cladding state. The production pin (§2.4) is unchanged: its files keep their
  checksums.
- **Pellet profile.** The steady discrete profile of TM §14.3–14.4 with ten equal-area rings,
  the UO₂ conductivity of TM §14.7 with the porosity factor (porosity from the BEAVRS fuel
  density and the UO₂ theoretical density 10.96 g/cm³), a uniform source, and the centreline
  and surface temperatures of TM Eq. 14.9. The surface temperature at linear power q′ is
  T_fs = 580 K + q′·R_out, with R_out the gap (5,700 W m⁻² K⁻¹), cladding (16.5 W m⁻¹ K⁻¹)
  and wall (34,000 W m⁻² K⁻¹) resistances in series: assumptions of DM1.2 giving typical
  fresh-fuel surface temperatures, not engine defaults (the cladding conductivity is O11).
  ω_D is a ratio of temperature differences and moves by about 0.003 when T_fs moves by
  200 K [INFERENCE: √T weighting of a linear-in-r² profile], below its resolution.
- **Runs** (campaign `doppler`, 2e7 active histories each, as the sizing scans; every state
  nominal except as stated):

| # | Runs | Count | Purpose |
|---|---|---|---|
| 1 | A16 uniform fuel temperature, multipole: 294, 600, 900, 1200, 1500, 1800, 2100, 2500 K | 8 | Uniform curve for ω_D; the 1200–2500 K interval measured at 1500, 1800, 2100 K |
| 2 | C31-20 uniform, multipole: 600, 900, 1200, 1500 K | 4 | Uniform curve for the C31-20 profile run |
| 3 | Profile runs, multipole: A16 at centre-to-surface rises of 300, 600, 900 K; C31-20 at 600 K | 4 | ω_D and its dependence on power |
| 4 | C31-20 at 0.5 g/cm³, photon transport, pointwise data | 1 | η_c at low density |
| 5 | A16-B4C uniform, multipole: 1200, 1500, 1800, 2100, 2500 K | 5 | Proposed addition, the Captain's call at launch: measures the 1200–2500 K interval where DM1.1 predicted its worst error (−41 ± 20 pcm) |

  The plan's "about 21" counted the data-temperature runs of the fuel-axis check apart from
  the A16 uniform references; they are the same runs.
- **Analysis.** T_eff of each profile run from a weighted fit k = a + b√T + cT to its
  composition's uniform runs at 600–1500 K (piecewise-linear interpolation in √T as a
  cross-check); ω_D = (T_eff − T_fs)/(T_cl − T_fs) (TM Eq. 14.10). The four agree when each
  lies within 2σ of their weighted mean. Interval errors with the DM1.1 metric (relative error
  of k_2g, noise from the k_2g spread ratio 0.80 of SIZING_ANALYSIS §8). η_c = 1 − fuel share
  of the heating tally.
- **Result** (SIZING_ANALYSIS §9; 22 runs, 0 failed, each 2e7 active histories, σ_k 14–21 pcm,
  the two halves of the active batches within 1.8σ in every run). ω_D = 0.4225 ± 0.0106 from
  the four profile runs (each within 2σ of the mean, χ² 0.76 for 3), no measurable dependence
  on power; the Captain chose ω_D = 0.42 (2026-12-06). Fuel axis with multipole data: the
  1200–2500 K interval reaches −50 ± 25 pcm at 1800 K (A16-B4C), A16 at most −23 ± 21; the
  Captain added the fuel node 1800 K (worst then −13 ± 20). η_c at 0.5 g/cm³ 0.0364, within
  0.003 of 0.038, which stays. Multipole and pointwise k agree at ten data-temperature states
  (χ² 12.3 for 10). `LatticeGeneration` and `BranchGrid` stay `partial` (DM1.3–DM1.5);
  `FuelRod` stays `planned` (milestone 2 builds it with ω_D = 0.42).

### DM1.3 Library contract version 2 and the lattice library writer

- **Builds.** Contract version 2 (§4.1); the library writer extended to lattice statepoints
  (one writer, `library_writer.py` and `nodal_extraction.py`); the engine's library reader
  accepting versions 1 and 2; TM §7.5 and §19.3 updated; the development library written to a
  file outside the repository.
- **Tests.** Writer tests on synthetic statepoints for every new quantity and rule; reader
  tests for version 2 files (valid, and each new rule broken); the existing present-library
  tests unchanged.
- **Acceptance.** The development library file passes the engine's validation; its
  infinite-medium eigenvalues pass check C2 (§7) at the development statistics; no invalid
  entry in any assembly composition.

### DM1.4 Pilot

- **Runs.** A16 at the nominal state, two seeds, at production settings under the
  reproducibility pin.
- **Acceptance.** Through the writer into a one-composition library the engine reads; C2 at
  both runs; the source entropy flat over the active batches; the measured run time gives the
  production estimate, presented again if it differs from 23 min by more than 20 %.

### DM1.5 Production runs and library

- **Runs.** The 16,200 runs, coarse tier first, each checked when it finishes (statepoint
  checksum, entropy, every library cross section positive and finite).
- **Acceptance.** The production library passes the engine's validation and C1–C3; the
  production branch grid replaces the present grid in `BranchGrid`'s meaning.

### DM1.6 Reflector models

- **Builds.** The four models (§3.1); the reflector part of the writer (§3.2); the full-core
  radial check model.
- **Runs.** 864 model runs, 4 sensitivity runs, one full-core run.
- **Acceptance.** C4 (§7); the reflector set passes the engine's validation; the full-core
  check and the sensitivities reported.

### DM1.7 Closing checks and archive

- **Acceptance.** C1–C4 on the final library file; the Zenodo DOI recorded in the library
  provenance and CURRENT_PROJECT_STATE; the DBC current; the gate of §8.

## 7. Checks, references and tolerances

| Check | What | Reference | Tolerance and why |
|---|---|---|---|
| C1 | The engine reads the library | Library contract §4 | All checks pass; zero diagnostics |
| C2 | Infinite-medium two-group eigenvalue from the library entry against the Monte Carlo k of its run: z = (k_lib − k_MC)/σ_k | The lattice calculation itself | Every \|z\| ≤ 5, rms z ≤ 1.2, \|mean z\| ≤ 0.1. In 185 sizing runs: mean −0.09, rms 0.96, max 2.69. Among 12,960 normal draws, \|z\| > 5 has probability 0.007; a mean of 0.1σ_k is about 3 pcm at 1e7 (σ_k about 27 pcm), far below the 50 pcm criterion |
| C3 | Every entry with σ and validity flag; no invalid entry in an assembly composition | Library contract §3.4 | Zero invalid entries: every assembly composition is used in BEAVRS, and the engine rejects a used composition with one |
| C4 | Reflector equivalence: the homogeneous one-dimensional solution with the generated factors and albedo reproduces the tallied face currents and node flux | §3.2 | 1e-10 relative: it is the same equation solved back |

C2 is not a check of the grid's interpolation accuracy; DM1.1 and DM1.2 cover that against the
accuracy criterion.

## 8. Gate

DM1 closes when C1–C4 pass on the final library, the submodule's Python tests and the
engine's affected tests pass in the local CI, reviewers have approved the writer and reader
changes (AGENTS.md, Review), the Zenodo DOI is recorded, the DBC checker passes and Planning is
updated.

## 9. Workflow

- The orchestrator writes every contract, prepares each campaign directory and the launch
  command; the Captain transfers and launches it on banyan. Agents never log in to her
  machines.
- Workers write the generator, the models and the reader change; reviewers review them
  read-only; the orchestrator runs the checks.
- OpenMC runs only as scheduled here, on time the Captain grants.

## 10. Risks

| Risk | Consequence | Response |
|---|---|---|
| Banyan time is shared and the production takes about 10.8 days | Late library for milestone 2 | Coarse tier first; resumable runner with deadline guard |
| The thermal net current at a radial reflector's outer face points inward | Negative group-2 albedo; the engine's boundary condition may not accept it (TM §4.2) | Measured in DM1.6 before the runs; options (two reflector nodes, albedo matrix) to the Captain |
| The milestone 2 axial mesh is not fixed when DM1.6 freezes | Top and bottom node heights unknown | Fix them with milestone 2 first |
| Library file size | May not fit the repository | Decision at DM1.5 (§1.3) |
| ENDF/B-VII.1 yields not available | Mixed-library yields | JEFF-4.0 fallback, reported in provenance |
| β_eff per group carries 2–8 % noise per state (A7) | Noisy kinetics data | Accepted with A7; the total β_eff is at about 1.25 % |
| Production on another OpenMC build or other data | The library mixes runs | The pin of §2.4 checked before every campaign |

## 11. Changes

| Date | Change |
|---|---|
| 2026-12-01 | First draft, for the Captain's approval. |
| 2026-12-01 | Approved by the Captain with the proposals of §1.2. §2.4 corrected: the campaign build is OpenMC 0.15.3 (conda-forge), not the laptop's 0.15.4-dev94. DM1.1 frozen; its launch uses `--limit 5` (120 runs). |
| 2026-12-01 | DM1.1 closed: the 8 confirmation runs (the Captain's option B) show the four exceedances were noise; the production grid meets 50 pcm per axis at ρ ≥ 0.5. |
| 2026-12-05 | The Captain approved the DM1.2 prerequisites (windowed multipole extraction, machine time). DM1.2 frozen: 17 runs plus a proposed block of 5 A16-B4C runs; pellet surface temperatures from stated resistances. |
| 2026-12-06 | DM1.2 closed. The Captain's decisions: ω_D = 0.42 from the profile runs; the fuel node 1800 K joins the branch grid (§2.2: 1,080 states per composition, 16,200 runs; §2.5: about 10.8 days), because the rodded 1200–2500 K interval reached the 50 pcm criterion. |
