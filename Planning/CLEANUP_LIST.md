# Clean-up list

Asked for by the Captain, 2026-12-29: every known weakness that did not stop a milestone, to be worked through when the
main engine is mostly done. None is a known wrong result; each says how large it is where we know. New ones are added here
when found; a closed one keeps its row with the date. Holes in the library data have their own list, H1 to H23, in the
[DM1 plan](MILESTONE_DM1/MILESTONE_DM1_PLAN.md) §12, and are not repeated. Results and limits:
[CODE_COMPARISONS](CODE_COMPARISONS.md). Terms: [DEFINITIONS](DBC/DEFINITIONS.md).

## 1. What the BEAVRS evidence does not show

| ID | Caveat | Size | To close it |
|---|---|---|---|
| C1 | The boron rule of the bank worths was changed after the result was known. That the plant measured by dilution is an inference; the specification does not say | At 975 ppm A is −146 and SE −114 pcm off, 16 of 18 rows | A source on how the worths were measured. VERA's paper does nearly the same (CODE_COMPARISONS §1.2), which supports the rule |
| C2 | Both 3D cores of DM2 were in view while the neighbour correction and the reflector-face factors were made | Their +2 and +11 pcm, 1.17 and 1.37 % are no independent test | A core nobody has looked at, in 3D; the exam cores were radial slices at one state |
| C3 | The DM2 reference misses its own statistics target; accepted by the Captain | Assembly power σ 0.49 and 0.51 %, with the spacer grids 0.58 %, target 0.30 % | 14 to 15 more seeds per case, about 22 for the grid case; about a day of banyan for the first two |
| C4 | No spacer grids in the library or in the judged Monte Carlo cores; the plant has them. Looked at 2026-12-29 (DM2 plan §5) | 66 ± 2 pcm in k with rods out; power moves inwards, +3.1 ± 0.2 % at the central assembly, −1.2 % in the outermost ones; −12 % in the layer from 36.7 to 41.8 cm | Grids in the second library (H8); until then, count the shift when power is compared with the plant (C5) |
| C5 | No measured power distribution compared yet: the flux maps need the detector response | Unknown | Milestone 6 |
| C6 | Beginning of cycle only, fresh fuel. The burnup bias comes from single assemblies, not from the core | −61 ± 16 pcm in the mean, −767 to +885 pcm by assembly type | Burnup (Project plan P11) |
| C7 | The power defect is reported in parts and only its boron swing is compared | Swing −18 ppm | Published parts of another code, if found |
| C8 | Bank slices and exam runs fail the campaign's entropy drift check, because it takes successive batches as independent; used on other evidence | rms 1.70 and 2.04, limit 1.2; with the correlation counted at most 1.6 σ | A check that measures the correlation, written and reviewed, in `check_production` |
| C9 | What is left of the power error has one shape: too little in the centre, too much in the edge assemblies on the flat sides | Centre −0.9 to −4.5 %, edge +2 to +4 % in the radial slices | Reflector data by position (C12), C13 |

## 2. Method

| ID | Caveat | Size | To close it |
|---|---|---|---|
| C10 | **Closed 2027-01-02 (5.6).** A rod tip inside a node was mixed without correction (cusping) | Corrected by the three-node problem; on high layers in small cores an error stays (TM §8.3, *What it leaves*) | Done |
| C11 | Two NEACRP numbers, four before the cusping correction, outside their limits, accepted and still misses | A2 and C2 power at 5 s, still; B2 peak and A2 centre temperature no longer, 2027-01-02; CODE_COMPARISONS §2 | A converged reference, if one is found; the present one is not |
| C12 | The reflector node at an inner corner of the core is treated as one-dimensional; positions with fuel at a corner only borrow the flat-side data | Inner corner: thermal absorption 13 %, fast current 0.008 of the fast face flux. Corner only: absorption 50 %, but they touch no fuel face | Data for each reflector position from the full-core radial runs, which exist (H11) |
| C13 | The factors at the reflector are one pair for every state and fuel | Cold cores 0.03 and 0.05 higher at outward corners; 1.6 % fuel at the edge 0.015 and 0.05 higher; no quarter core ran with 2.4 % fuel | Factors by state and fuel in the second library |
| C14 | The neighbour correction was fitted on radial models: no axial leakage, no burnt fuel | Unknown | The second library; a 3D core not seen before (C2) |
| C15 | The adjoint flux can be negative in reflector nodes; accepted when positive in all fuel | 2 × 2 against 3 × 3 nodes: 0.1 % in reactivity, 0.3 % in the generation time | Three nodes per assembly in runs with the adjoint |
| C16 | The analytic kernel alone is singular in an infinite medium at k; left out of those tests, the hybrid switch avoids it | None in the hybrid kernel | Nothing, unless pure ANM is ever used |

## 3. Transients and xenon

| ID | Caveat | Size | To close it |
|---|---|---|---|
| C17 | No BEAVRS transient is validated. The reference transient exercises the code and times it | — | Milestone 4 and published results |
| C18 | With nobody holding the power and a fixed inlet, BEAVRS swings by itself with moving xenon; the size is not confirmed. **With the plant it does not** (4.3, 2026-12-30): the heat load holds the power | Kick of 0.5 ppm for 2 h, steps of 900 s: fixed inlet, 2.8 % after 14 h and shut down after 30 h; the four loops merged into one at constant heat load, within 6e-6 after the kick to 48 h, the inlet within 0.02 K | The size with a fixed inlet: repeat with the final library; it matters only for runs without a plant |
| C19 | The axial xenon swing is compared with no measurement | Axial offset −47 to +50 % after a day at half power, no rods moved | WCAP-7964, tests at the Ginna plant (`PAPER_WISHLIST.md`); Kruners 2010, load follows of Ringhals 2 |
| C20 | With the default threshold for nodal updates, steps of an hour carry a small error | About 1 pcm, 0.1 % in power | A smaller default for long steps, after a timing study |
| C21 | A transient on a library without decay-heat data runs with decay heat off | Too little power after a scram | Nothing: the output says so. Look again when scrams are modelled |
| C30 | Our pumps run down too slowly against startup tests of like plants (milestone 4 plan §3 4.8) | Core flow too high by 2.5 to 5.9 % of its start within 10 s; 2 of 8 tests outside 5 % | The Captain's choice: a friction torque with a source, or the inertia; 10 % less brings all eight inside 5 % |
| C31 | Steps become slow when the hottest channels start to boil while flow and power change much | Second core, one of two pumps tripped: 10 s and more a step, against 0.4 s | Derivatives of the core's answer near saturation: a candidate of 5.8; two-phase flow comes with milestone 6 |
| C32 | A load written beforehand for a shutdown by boron leaves heat over | Inlet +17 K after 12 min, +9.5 K after 30 | An operator, or automatic control (P10) |

## 4. Tests and evidence that could rot

| ID | Caveat | Consequence | To close it |
|---|---|---|---|
| C22 | Scripts behind recorded results lie only in `build/interim/`, which git ignores: bank slices, exam, entropy correlation, full-core reflector check, worth study, the scripts that made the four reflector-face factors | **Do not delete `build/interim/`.** Those results cannot be repeated from the repository alone | Move those still cited into `tools/` or the submodule, reviewed; delete the rest |
| C23 | No committed test repeats the engine against the prototype on the BEAVRS slice (1 pcm, 0.02 %), nor BEAVRS problems bit-identical without the correction data | A change that breaks only these passes every gate | A physics test on a small library cut from `beavrs.h5` |
| C24 | The BEAVRS and NEACRP comparisons are run by hand; no gate runs them | A later change could worsen them unnoticed | Decided by the Captain, 2026-12-30: offered at the end of every milestone, run when she asks (project plan §2); run at the gate of milestone 4 |
| C25 | `reflector_check` takes runs at the nominal state only; the full-core runs are at another | It had not been run on the final data before 2026-12-29 | A state option for the command |
| C26 | Runs, libraries and references existed only on the laptop and partly on banyan. **Backed up 2026-12-29** to banyan, `~/urus-backup/2026-12-29` (10.6 GB, seven archives, unpacked there and every one of 183,884 files checked; its README says how to restore), without `Resources/` and the chat sessions | The disks behind the home folders of banyan have no redundancy, and later work is not in it | A third copy (thumb drive, or the shared pool of banyan if its owner agrees); a new backup at every milestone close; the Zenodo record |

## 5. Paperwork

| ID | Caveat | To close it |
|---|---|---|
| C27 | Zenodo record of the library and its statepoints: waits for the second production library (the Captain, 2026-12-29) | With DM3 |
| C28 | The definitions of `edge composition` and `spectral leakage correction` are marked open, though the neighbour correction took their place | Mark them as superseded, with the Captain's word |
| C29 | The original of the refined PANTHER solution (Knight and Bryce 1997) was not obtained; its numbers come from a paper that quotes it | Find it |
