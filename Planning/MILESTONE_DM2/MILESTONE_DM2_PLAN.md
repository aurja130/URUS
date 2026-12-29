# Data milestone DM2 Plan · Full-core references

**Status.** **Done 2026-12-29** (§5 DM2.2). Approved by the Captain, 2026-12-25, with the run list
(§2.2, all 24 runs) and the statistics targets (§2.3).

**Outcome** (Project plan §4). Full-core OpenMC solutions of BEAVRS at uniform library states,
with node and pin fission-rate tallies and their standard deviations, in a reference file the
verification tests read: the [full-core reference contract](../../docs/contracts/full_core_reference.md).
Work happens in `external/BEAVRS_minimal`, then a pointer update here.

**Closes on** (Project plan §4, made precise in §2.3 and §4). The standard deviations meet the
targets; the octant symmetry of the node powers holds within the reported standard deviations.

| Sub-milestone | The Captain can then | Concept nodes it builds |
|---|---|---|
| DM2.1 Models, campaign and reference writer | See the whole chain work on smoke runs, and approve the run list | `FullCoreReference` |
| DM2.2 Runs and reference file | Compare the nodal results with Monte Carlo solutions free of measurement uncertainty | `FullCoreReference` |

## 1. What the reference contains, and what it leaves out

The reference checks the nodal method, so the model shares the approximations of the nodal data
it is compared with. A difference then comes from homogenization and the nodal solution, not from
geometry the library never saw.

| Feature | In the reference | Why |
|---|---|---|
| Instrument tubes | None | The lattice library has none. BEAVRS's 58 tubes also break the core's octant symmetry, which DM2 closes on |
| Spacer grids 1–7, over the active fuel | None in the two main cases; kept in the third (§2.2) | The lattice slice lies between two grids, so the library has no grids |
| Grid 8, above the fuel | Kept | The top reflector model holds it (DM1 plan §3.1) |
| Rods | At 228 steps when out, at 0 when in; the builder's full rod | The library's rod states. Withdrawn rods stand in the top reflector of the rodded positions, which the top reflector data leave out (DM1 plan §6 DM1.6), and their steel tips fill the guide tubes of the top 1.87 cm of fuel in 53 assemblies, where the library has water: known differences |
| Vessel, barrel, baffle, neutron shield, nozzles | The builder's core, vacuum at the vessel and at 0 and 460 cm | As built |
| Temperatures and density | Uniform; no feedback | The nodal run states the same uniform state |

## 2. Runs

### 2.1 State

Fuel 600 K, moderator 550 K, 0.8 g/cm³, 975 ppm: close to hot zero power, and a node of the
production grid and, but for the fuel temperature the reflector data do not depend on, of the
reflector grid. The comparison carries no interpolation error. (2026-12-26: the reflector grid has not
run; the interim reflector data are at 580 K and 0.712 g/cm³, so the comparison first needs the eight
reflector runs at this state, DM1 plan §12 H6.)

### 2.2 Run list (approved 2026-12-25)

| Campaign | Case | Runs | What it is for |
|---|---|---|---|
| `reference` | `core-aro`: all rods out | 8 | Node powers, pin powers and eigenvalue without rods |
| `reference` | `core-d-in`: bank D fully inserted | 8 | The same with five rodded assemblies; the bank worth |
| `reference-grids` | `core-aro-grids`: all rods out, spacer grids as built | 8 | The effect of the grids the library leaves out, the part of a later difference from the plant that no nodal method can remove |

A hot-full-power-like state is not included: without feedback in OpenMC it tests the same method
at another table point.

Each run: 1,000,000 particles, 400 inactive and 500 active batches, statepoints at batches 650
and 900. The runs of a case differ in their seed alone.

### 2.3 Statistics

In a core this size successive batches are correlated, so the standard deviation within one run
is too small. Every standard deviation of the reference file is therefore that of the mean of the
eight runs, from their spread. Targets, approved 2026-12-25:

| Quantity | Target | Reason |
|---|---|---|
| k_eff | 5 pcm | Small against the proposed 300 pcm tolerance (milestone 2 plan §5) |
| Assembly power, rms | 0.3 % | Small against the proposed 2 % rms |
| Node power, rms, without the 5.08 cm layer | 1 % | Node errors of a few percent are visible [INFERENCE] |
| Pin power per layer, rms | 3 % | Pin comparisons sum over layers or octants [INFERENCE] |

Scaled from the smoke runs (32,000 active histories per case, §5 DM2.1) with the square root of
the histories, a case gives 2 pcm, 0.05 % and 0.16 % for the first three. Batch correlation and the
unconverged smoke source are not in that scaling, so whether the runs reach the targets is an
inference until the first case is done. If a target is missed, more seeds are added; no run is thrown away.

### 2.4 Machine time

[INFERENCE, from the campaign's planning rate of 15,000 active histories per second on 16 threads
of banyan, inactive batches three times faster:] about 11.7 hours for one run on 16 threads. The
machine holds 24 such runners, so all 24 runs end together in about 12 hours. The pin tally's cost at full statistics is not measured.

### 2.5 Order and pin

After DM1.6, on the same machine. The pin is DM1's (DM1 plan §2.4) with its own model commit,
`REFERENCE_MODEL_COMMIT`, recorded 2026-12-25 after review as submodule `889cf9f`. The runner
refuses a real run on other model files.

## 3. Reference file

The [full-core reference contract](../../docs/contracts/full_core_reference.md) fixes layout,
units and normalization.

## 4. Checks

| Check | What | Tolerance and why |
|---|---|---|
| Identity | Every run of the campaign present, its record equal to the run list, its statepoints equal to their SHA-256, one pin, with the required OpenMC package, environment and nuclear data | Exact; otherwise no file is written. The model files are checked by the runner, which refuses to start on others than `REFERENCE_MODEL_COMMIT`'s |
| Pin sum | The pin cells of a node sum to the node, fission and fission energy | 1e-9 relative: the cells fill the node and score the same tracks |
| Nothing outside the fuel | Fission in the radial reflector nodes, the guide tubes and the axial reflector nodes | Exactly 0, except 1e-12 of the core's in the axial reflector, which shares a plane with the fuel and scores round-off tracks across it (2e-18 in the smoke runs) |
| Statistics | §2.3 | The targets |
| Source convergence | Per case, the change of the source entropy and of the axial offset between the two halves of the active batches, as a t value over the eight runs | \|t\| ≤ 5: about 0.2 % by chance at 7 degrees of freedom. The spread between runs carries the batch correlation, which DM1's per-run drift z only estimates |
| Octant symmetry | A randomization test on the node powers: each run's field is as likely as any of its eight images, so the mean field's asymmetry is compared with its values under 4,999 random choices of image per run | p ≥ 0.01. Exact whatever the correlation between nodes, which a z test per node would need to know |

A failed check is recorded in the file and goes to the Captain; the runs are kept.

## 5. Sub-milestones

### DM2.1 Models, campaign and reference writer

- **Builds.** `dm1_sizing/reference_model.py` (the three cases, the `nodes` and `pins` tallies on
  the BEAVRS axial mesh), the `reference` and `reference-grids` campaigns with their pin,
  `dm1_sizing/reference_writer.py` (the file, the checks of §4, the report).
- **Non-goals.** Engine inputs and the comparison itself (milestone 2, 2.8); pin power
  reconstruction (milestone 5); diffusion data from the full core.
- **Acceptance.** Tests pass; smoke runs of every case go through the writer; a reviewer approves.
- **State.** Built and reviewed 2026-12-25. The 24 smoke runs (2,000 particles × 12 batches,
  laptop, OpenMC 0.15.4-dev94, ENDF/B-VII.1) finish and go through the writer; their statistics
  and drift checks fail, as they must at that size, and their values are not data. A separate run
  with two statepoints exercised the half-batch comparison. The Captain approved this
  plan 2026-12-25; done 2026-12-25 (`CURRENT_PROJECT_STATE.md` §3).
- **Review ledger.** Two reviewers, 2026-12-25; the model reviewer approved.

| ID | Finding | Correction | Status |
|---|---|---|---|
| W-B1 (blocker) | `node_flux` held the thermal group first; the contract puts the fast group first | Groups reversed where the tally is read; regression test on the order of OpenMC's own filter bins, unequal groups in the flux test | Fixed |
| W-N1 | Fission in the axial reflector unchecked | Checked against round-off (§4) | Fixed |
| W-N2 | An unreadable file exited 1, the status of a written file | Exit 2, tested | Fixed |
| W-N3 | The writer does not compare the model commit | §4 states the runner's check | Fixed in text |
| M-N1 | Steel tips of withdrawn rods in the top fuel layer | §1 | Fixed in text |

### DM2.2 Runs and reference file

- **Acceptance.** The checks of §4 pass on every case, or the Captain has decided on each one that
  fails; the file's SHA-256 and size are recorded in the submodule.
- **State.** The 16 runs of `reference` started 2026-12-26 at 05:56 EST on banyan (16 runners × 16
  threads, nice 18, submodule `1189fc9`), before DM1.6, whose grid waits for a decision (DM1 plan §6
  DM1.6); they use no reflector data, and "after DM1.6" was the order on the machine. The 8 runs of
  `reference-grids` wait, so that 128 threads stay free for the reflector runs; since 2026-12-26 they were to
  follow the reflector grid (DM1 plan §12.4), but the threads stood idle: started 2026-12-26 beside the
  `reference` runs at nice 19, below the grid's 18.

- **Results of `reference-grids`, 2026-12-28 and 2026-12-29.** All 8 runs done on banyan, none failed (paused beside the
  reflector grid from 2026-12-27). Reference file `~/Programming/OpenMC_inputs/DM2/reference_grids.h5`.

  | Quantity | All rods out, spacer grids | Target |
  |---|---|---|
  | k_eff | 0.999112 ± 0.000018 | 0.00005 |
  | Assembly power, σ rms | 0.58 % | 0.3 % **missed**, accepted by the Captain 2026-12-29 |
  | Node power, σ rms | 0.72 % | 1 % |
  | Pin power, σ rms | 2.1 % | 3 % |
  | Entropy and axial drift, t | −1.16, −0.93 | 5 |
  | Octant symmetry, p | 0.16 | ≥ 0.01 |

  **What the grids do** (`core-aro-grids` against `core-aro`, every other input the same): they cost 66 ± 2 pcm, and they move
  power inwards. The central assembly gains 3.1 ± 0.2 %; the 21 assemblies within 2.5 pitches of the centre gain 2.8 % in
  the mean, the 56 beyond 6.5 pitches lose 1.2 %. Averaged over the octants the change is 1.4 % rms, −1.5 to +3.1 %. Along z
  the layer from 36.7 to 41.8 cm loses 12.2 ± 0.6 %, every other layer changes by at most 1.7 %. The cause of the inward shift
  is not studied. The uncertainties are those of the two means, from the spread of eight runs each.
- **Results of `reference`, 2026-12-27.** All 16 runs done, 588 to 730 minutes each, none failed. Reference file
  `~/Programming/OpenMC_inputs/DM2/reference.h5`.

  | Quantity | All rods out | Bank D in | Target |
  |---|---|---|---|
  | k_eff | 0.999771 ± 0.000013 | 0.992319 ± 0.000017 | 0.00005 |
  | Assembly power, σ rms | 0.49 % | 0.51 % | 0.3 % **missed** |
  | Node power, σ rms | 0.71 % | 0.69 % | 1 % |
  | Pin power, σ rms | 2.0 % | 2.0 % | 3 % |
  | Entropy and axial drift, t | 0.44, −0.66 | 0.48, −0.15 | 5 |
  | Octant symmetry, p | 0.56 | 0.94 | ≥ 0.01 |

  Bank D is worth 751 ± 2 pcm. Every other check passes. Batches are correlated over the core's slow tilt, which the smoke
  runs could not show. Reaching 0.3 % takes 2.7 to 2.9 times the runs: 14 to 15 more seeds per case, about a day of the whole
  machine. **Decided by the Captain, 2026-12-29:** 0.49 and 0.51 % accepted, small against the 2 % tolerance and carried in it.
- **Closed 2026-12-29.** Every check of §4 passes on the three cases but the assembly power's σ, accepted by the Captain on
  each; SHA-256 and size of both files are recorded in the submodule (`dm1_sizing/README.md`). Gate:
  `CURRENT_PROJECT_STATE.md` §3.

## 6. Risks

| Risk | Consequence | Response |
|---|---|---|
| The source is not converged after 400 inactive batches | Biased powers | The source convergence check; more inactive batches and a rerun, to the Captain |
| The full-core tallies run slower than the planning rate | Longer campaign | The first case shows the rate; the runner resumes |
| The reference leaves out grids and instrument tubes | Not a prediction of the plant | Stated in the file; the plant comparison is milestone 2's own validation |

## 7. Changes

| Date | Change |
|---|---|
| 2026-12-25 | First draft, for the Captain's approval. |
| 2026-12-25 | Approved by the Captain; the optional `reference-grids` campaign stays open. |
| 2026-12-25 | The Captain approves `reference-grids` as well: 24 runs. |
| 2026-12-29 | The Captain accepts the reached statistics of the assembly power, σ 0.49 and 0.51 % (target 0.30 %), as good enough for limits of 2 and 5 %. |
| 2026-12-29 | The Captain accepts σ 0.58 % of the assembly power in the spacer-grid case as well, and closes DM2. |
