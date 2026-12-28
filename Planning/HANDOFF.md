# Handoff, 2026-12-27, 13:10 CET

For the session that takes over. It holds the state at that moment; the plans hold the detail. Delete this file once
its open work is done or recorded elsewhere.

Read first: this file; [milestone 2 plan](MILESTONE_2/MILESTONE_2_PLAN.md) §3, "2.8 groundwork: library albedo, BEAVRS input and
comparisons", from the item "CORRECTION, 2026-12-27" to Proposal 6; [DM1 plan](MILESTONE_DM1/MILESTONE_DM1_PLAN.md) §12 (holes in the data).
Branch `milestone-2.8`. Submodule at `ac1cbce`. `.clangd` (untracked) is the Captain's: leave it.

## The problem being worked on

The engine gives the BEAVRS core a wrong power shape against the DM2 OpenMC references: too little power at the centre, too much
at the edge, k too high. All numbers: all rods out, uniform 600 K fuel, 550 K water, 0.8 g/cm³, 975 ppm, no feedback.

| Data and mesh in the engine | k (pcm) | Centre | Assembly power rms |
|---|---|---|---|
| Lattice data, thermal diffusion coefficient × 1.198 | +293 | −19.3 % | 8.8 % |
| + edge assemblies' own cross sections (reflector grid) | +196 | −14.8 % | 6.5 % |
| + assemblies' change beside unlike neighbours | +231 | −15.2 % | 8.1 % (*) |
| + 2 × 2 nodes per assembly | +187 | −13.3 % | 6.9 % |
| + diffusion coefficients measured in the fuel (fast × 1.022, thermal × 1.14) | +94 | −8.0 % | 4.3 % |

(*) From this row on the rms is of the logarithm over the 31 octant positions; the rows above use another measure (6.5 % is
6.8 to 6.9 % for the neighbour row in it). Do not compare rms across the line.

About half of the tilt has no known cause. SIMULATE-5 has 1.1 % rms on this core with its simplest reflector model and a tilt of
the opposite sign (Bahadir 2015, in `Resources/`), so the rest is most likely ours.

**Established** (prototype scripts, unreviewed, unless stated)
- Solver: 1 × 1 nodes without factors are within 0.6 % rms and 20 pcm of 4 × 4.
- Setup: at 1,160 points per assembly at 225 cm, all 193 assemblies match the lattice model used there in material, density and
  temperature. Not checked: other heights, the reflector, the step from the runs to the library.
- The factor matrix in one large inner-corner node leaves the corner model 295 (A16) and 166 pcm (C31) high; 57 and 19 with 2 × 2.
- Flat reflector: closes to −74 and −85 pcm with the assembly's own data.
- One flat and one corner reflector set do not fit every position: barrel steel is 0 to 25 % of the node by position. A real error in
  the reflector flux, little effect on the tilt.
- Fast diffusion coefficient (in-scatter P1) 2.0 % low, 1.4 to 2.9 % with density; thermal 16 to 17 % low; 428 corner runs. The method's
  own error is not bounded, and why P1 is low is open.
- The core is very sensitive: 1 % of the fast coefficient moves the centre by about 1.5 %. A fit of +9 to 10 % would remove the tilt;
  nothing measured supports it, so it must not be used.
- The Bayesian adjustment (the Captain's idea) is a diagnosis only. It points at the two-sided edge assemblies.

**Voided: do not reuse.** The night results of 2026-12-26 to 27 with "edge" or "leakage law" (k −71 pcm, centre −1 %, 16 of 18 plant
rows). They divided cross sections at 900 K fuel by lattice data at 600 K. The last valid plant comparison is 12 of 18.

## Runs on banyan (13:05 CET)

| Runs | State | Then |
|---|---|---|
| Reflector grid, 1,728 (`~/dm1-reflector/reflector`) | 985 done, 0 failed, about 77 per hour: ends about 22:45 on 27 December | copy, check, write the reflector library: `after_grid.sh` |
| Full-core radial, 8 seeds × 32 threads (`~/dm1-fullcore`) | Armed: `start_after_grid.sh` starts it when the grid ends | 5 to 10 hours [INFERENCE] |
| DM2 spacer grids, 8 (`~/dm1/reference-grids`) | Paused (SIGSTOP); the same script resumes them beside the full-core runs | reference writer, campaign `reference-grids` |
| Burnup, 19 (`depletion`) | Running since 2026-12-28, `/home/aurja/dm1-depletion` | milestone 2 burnup bias |

banyan needs nothing from the laptop. **The two laptop watchers belong to the old session and die with it.** Restart both, in the
background and without a deadline: `bash build/interim/watch_banyan.sh` (a line every 15 minutes, `ALERT` when something is
wrong) and `bash build/interim/after_grid.sh`. The grid's check and library go to
`~/Programming/OpenMC_inputs/DM1_production/{reflector,libraries/reflectors.h5}`. Nothing copies the full-core runs yet.

banyan rules: never touch `/home/aurja/dm1/BEAVRS_minimal` while DM2 runs, nor `/home/aurja/dm1-reflector/BEAVRS_minimal` while the grid
runs; git there only inside `nix-shell -p git --run "bash script"`; nice 18; `xmrig` is someone else's.

## Code in progress: `nodes_per_assembly`

The Captain approved 2 × 2 nodes. Contract: `docs/contracts/problem_input.md` §3. New `src/nts/solve/nodal_mesh.{hpp,cpp}`, its users, the
input tools and tests; committed together with this file.

- Done: builds in dev-clang and release-gcc; 269 affected C++ tests and 283 tests of `tools/inputs` pass; ruff, format and basedpyright
  clean. BEAVRS uniform with 1, 2, 3: 1.003225, 1.002749, 1.002722. Hot zero power (feedback, rods, boron search) converges with 2.
- Since then: reviewed and approved, notes corrected; bit identity, xenon with 2 × 2, the output record and the option of `beavrs_plant.py`
  done (milestone 2 plan §3, "Nodes per assembly in the engine"). The gate is recorded in `CURRENT_PROJECT_STATE.md` §3.
- A worker wrote the engine part and left it untested; its one bug found (the `--kernel` option ignored) is fixed and tested.

## Next steps

1. Done 2026-12-27: the watchers restarted (they belong to the session of that afternoon), `nodes_per_assembly` finished.
2. Use 2 × 2 in the BEAVRS comparisons (`beavrs_plant --nodes-per-assembly 2`).
3. The measured diffusion coefficients do **not** go to the Captain as a library correction yet: along z the fast P1 value is right
   (milestone 2 plan §3). Repeat with the bottom runs when done (`daxial.py`), then decide coefficient against face factor
   with the full-core runs.
4. When the full-core runs end: from the net currents at every assembly face, measure the diffusion coefficients and factors in
   place, make reflector data by position, and find which assemblies leak too little. The runs are at 600 K fuel, the grid at 900 K.
5. Done 2026-12-27: the spectrum's answer to leakage (hole H17). The grid's edge ratios must be moved to the core's leakage; the centre is
   then at about −10 % without raising the diffusion coefficients (milestone 2 plan §3). Test the moved ratios (Σ12 0.965
   and 0.969) against the edge assemblies of the full-core runs.
6. Then: the edge compositions (Proposal 6), the corrected library, the DM2 and plant comparisons, DM1 and 2.8 close.

## The Captain's decisions

- Approved: 2 × 2 nodes; the full-core runs at the DM2 state; the present rodded data with corrected diffusion coefficients; the DM2
  precision of 0.5 % (target 0.3 %); data holes are logged and closed by making all runs again once the code is built.
- Open: the edge compositions (her approval rested on the voided numbers; advised to wait); the diffusion correction; the DM2
  tolerances; whether the corrected library or DM3's goes to Zenodo.

## Traps met here

- Reflector-grid runs have 900 K fuel; DM2, the rodded study and the full-core runs 600 K. Compare at one temperature.
- `node current` and `node flux` tallies: raw tally means run from low to high energy (thermal first); the readers in
  `library_writer.py` return fast first.
- Splitting nodes by hand needs factor 1 on inner faces: C31-06 and C31-15 have different factors on opposite sides.
- Set `OPENBLAS_NUM_THREADS=1` for readers in parallel processes; without it they are more than ten times slower.
- `edgecore.py` has no rods: its `core-d-in` output is meaningless. `adjust2.py` and `refine.py` insert bank D.

## Prototype scripts

In `build/interim/` (not in git), copied to `~/Programming/OpenMC_inputs/prototypes_2026-12-27/`; run from the repository root, they
import each other from `build/interim`. `gridfuel.py`, `gridan.py`: fuel data of the grid. `corner.py`, `refine3.py`: corner and flat models in the
engine. `adjust2.py`, `adjfit2.py`: adjustment. `refine.py`: finer mesh in the core. `setup.py`: setup check. `dmeas.py`, `dmeas_all.py`: measured
diffusion coefficients. `dmcore.py`: these in the core. `edge.py`, `edgecore.py`, `leak*.py`, `plantedge.py`, `clean.py`: hold or use the voided ratios.

Libraries: `~/Programming/OpenMC_inputs/DM1_production/libraries/` (`production.h5`; `interim_reference_state.h5`: fast coefficient × 1.308,
reflector at the DM2 state). References: `~/Programming/OpenMC_inputs/DM2/reference.h5`.
