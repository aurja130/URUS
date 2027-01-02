# Project Plan

The overall plan: the milestones from an empty engine to the student-ready simulator, what
each one delivers, and what has to be in hand before it can close. Written 2026-11-17 from
[the vision](VISION.md) and [the theory manual](THEORY_MANUAL.md) ("TM §n"). The vision wins
over the theory manual, and both win over this plan. Terms are defined in
[DEFINITIONS](DBC/DEFINITIONS.md); concept nodes are those of [CONCEPTS](DBC/CONCEPTS.md).

Each milestone gets a folder `Planning/MILESTONE_<n>/` when it starts, holding its plan
`MILESTONE_<n>_PLAN.md` and any other document of that milestone. That plan splits it into
sub-milestones (one per session), freezes the contracts, and sets every tolerance with its
justification. This plan says what and in which order; it does not set tolerances. It
changes only by the Captain's decision, recorded in §7.

## 1. Shape

Seven engine milestones carry the numbers of the seven stages of `VISION.md` §7, so that "stage n"
in TM §21 and §22 and "milestone n" mean the same thing. (Until 2026-12-31 there were six: milestone 5
was fidelity and milestone 6 polishing, now 6 and 7. Records written before that day use the old numbers.) Two data milestones, DM1 and DM2,
produce the nodal data and the reference solutions with OpenMC. They run beside the engine
milestones; each one gates the engine milestone that first needs its output. A third, DM3, which makes
the production library again without its known holes, is a scope proposal (§4, P12); it gates no
engine milestone. Version 0.1 is released at the end of milestone 7; versions 0.x are for the Captain alone.

```mermaid
flowchart LR
    M1["1 Core engine"] --> M2["2 Coupled steady state"]
    M1 -->|library contract| DM1["DM1 Single-assembly library"]
    DM1 -->|production library| M2
    DM1 -->|state list| DM2["DM2 Full-core references"]
    DM2 -->|node references| M2
    M2 --> M3["3 Kinetics"]
    M3 --> M4["4 Primary loop"]
    M4 --> M5["5 Plant and roundtrip"]
    M5 --> M6["6 Fidelity"]
    DM2 -->|pin references| M6
    DM1 -.->|holes in the data| DM3["DM3 Second production library (proposed)"]
    DM2 -.->|causes| DM3
    DM3 -.->|better library| M6
    M6 --> M7["7 Polishing"]
```

| Milestone | The Captain can then | Concept nodes it builds |
|---|---|---|
| 1 Core engine | Run any Cartesian core from HDF5 input to a steady-state eigenvalue and node fluxes, verified against analytic and published benchmarks | `ProblemInput`, `LibraryContract`, `CrossSectionModel`, `CmfdSolve`, `NodalKernels`, `EigenvalueSolve`, adjoint part of `AdjointEdits`, `FieldOutput`, `RunRecord`, `BuildPresets`, `LocalCi` |
| DM1 Single-assembly library | Hand the engine a BEAVRS library made the way PARCS and SIMULATE-5 libraries are made, with every quantity the later milestones read | `LatticeGeneration`, `ReflectorData`, `BranchGrid` (extended) |
| DM2 Full-core references | Compare nodal node and pin powers with Monte Carlo solutions free of measurement uncertainty | `FullCoreReference` (extended) |
| 2 Coupled steady state | Compute BEAVRS at hot zero power and hot full power with feedback, critical boron, equilibrium xenon and rods, and compare with the plant | `CoreThermalHydraulics` (single phase), `SteadyCoupledSolve`, `FieldExchange`, `ConvergenceTest`, `CriticalBoron`, `RodBanks`, `RoddedMixing`, equilibrium part of `XenonSamarium` |
| 3 Kinetics | Run transients driven by rods and boron with the core inlet held fixed, including scram, decay heat and xenon over days | `Kinetics`, `DecayHeat`, `AdjointEdits`, `XenonSamarium`, `TransientStep`, `TimeStepControl`, `KnobSchedule`, `HistoryOutput` |
| 4 Primary loop | Use all four knobs as a student will: flow and heat load act through the loop, boron is injected and transported | `PrimaryLoop`, `BoronTransport`, `FlowKnob`, `HeatLoadKnob`, `BoronKnob` |
| 5 Plant and roundtrip | Put a plant together from parts and run it from cold shutdown to full power and back, faster than real time | `CuspingCorrection`; new concepts for the secondary side, residual heat removal, neutron source and operator, added when their contracts freeze |
| 6 Fidelity | Trust pin powers and detector signals, and see boiling, cross flow and DNB margin | `DiscontinuityFactors` with data, `PinPower`, `CrossFlow`, `DriftFluxParameters`, `DnbMonitor` |
| 7 Polishing | Give students a Python package, documentation and worked scenarios; version 0.1 | New concepts for the package, added when its contract freezes |

## 2. What closes a milestone

The gate of every milestone, engine or data, on one verified snapshot (`.omp/AGENTS.md`,
Review and Deliver):

1. Every affected build preset builds; the whole physics suite passes, then the local CI
   passes, including the concept-map check (the local CI runs the code tests only; the
   Captain's decision, 2026-12-07).
2. Every benchmark family the milestone names in §3 or §4 has been run as a test or a
   recorded run, with its reference, its tolerance justified in the milestone plan, and the
   convergence state of TM §18.4 attached. A benchmark whose reference cannot be obtained is
   reported as not run; it is never counted as passed.
3. Every new capability is also run on at least one core that is not BEAVRS (different size,
   layout and axial zoning), so that nothing about BEAVRS is built in (`VISION.md` §5).
4. Reviewers approve the final snapshot.
5. The concept nodes it built are `implemented`, the DBC files are current, and
   `CURRENT_PROJECT_STATE.md` records the gate results.
6. Before the gate the orchestrator asks the Captain whether to repeat the BEAVRS and NEACRP
   comparisons (`CODE_COMPARISONS.md`), and says which of the milestone's changes could move
   them; she decides each time (the Captain's decision, 2026-12-30).

Two standing rules: no validation claim rests on the present library (TM §19.3, its
statistics support code exercise only), and no OpenMC run starts before the Captain approves
the run list of DM1 or DM2.

## 3. Engine milestones

Inside each milestone the order is the order in which a later item can be tested against an
earlier one (TM §22).

### Milestone 1 · Core engine: steady-state nodal neutronics

**Outcome.** The engine reads a problem input and a nodal library, solves the steady-state
two-group eigenvalue problem with CMFD and the ANM/NEM hybrid, and writes the node fluxes,
powers and the run record. BEAVRS runs end to end on the present library, as an exercise of
the code path only.

**Scope.**
1. Foundations: `CODING_STANDARDS.md`, `CURRENT_PROJECT_STATE.md`, build presets (GCC and
   Clang, warnings as errors, address and undefined-behaviour sanitizers, thread sanitizer,
   release), the local CI script, and the C++ standard (§6, P6).
2. Input and output: problem input layout and input validation (rejects any group structure
   other than two and eight); the library contract, including units, statistical
   uncertainties and validity flags (TM §19.3 items L12–L14); the submodule's library writer
   re-extracts the present library from its 72 statepoints and writes it under the contract,
   with the empty corner tallies flagged invalid, replacing the present file; field output
   and run record.
3. Cross-section model: multilinear interpolation with clamp counting (TM §7.1–§7.5).
4. CMFD with zero coupling corrections: assembly and boundary conditions, outer iteration
   with Wielandt shift, linear solver, normalization (TM §3.3, §4).
5. Nodal kernels: transverse leakage, NEM, ANM, kernel switch, interface solve with
   discontinuity factors (one by default), nonlinear iteration and its safeguards (TM §5,
   §6.1–§6.2).
6. Adjoint flux (TM §9.1).

**Closes on.** Bare homogeneous slab and cuboid; one-dimensional fuel and reflector slab;
two-region slab with discontinuity factors; cross-section table interpolation; IAEA two- and
three-dimensional PWR benchmarks; forward and adjoint eigenvalues equal (adjoint and
reactivity edits). A converged BEAVRS run on the present library.

**Prerequisites.** §5.1.

**State.** Done 2026-11-30 (milestone 1 plan; gate results in `CURRENT_PROJECT_STATE.md` §3).
Reopened 2026-11-30 for sub-milestone 1.8, the parallel local CI, and 1.9, the safeguarded
Wielandt shift (departure D6, TM §4.7), and 2026-12-01 for 1.10, the eigenvalue bracket after
a nodal update (amendment of D6), and PostM1.10-x1, the eigenvalue stop under PARCS's rule, all
approved by the Captain and done (1.10 and PostM1.10-x1 on 2026-12-01); milestone 2 is next.

### Milestone 2 · Coupled steady state

**Outcome.** BEAVRS at hot zero power and hot full power with fuel and coolant feedback,
critical boron, equilibrium xenon and samarium, and rod banks, on the DM1 library. Core inlet
temperature, flow and pressure are imposed, as in PARCS and SIMULATE-5. First comparison with
the plant and with the published PARCS results.

**Scope.**
1. Water properties, IAPWS-IF97 (TM §16.1).
2. Coolant channels, single phase, steady, with flow distribution; wall heat transfer and
   pressure drop, single phase (TM §15.1–§15.4, §15.6, §15.8, §16.2–§16.3).
3. Fuel rod, steady, with gap conductance, material properties and Doppler temperature
   (TM §14.1–§14.4, §14.6–§14.8).
4. Field exchange and the steady coupled solve with its convergence test (TM §18.1–§18.2).
5. Rod banks and volume- and flux-weighted rodded mixing (TM §8.1–§8.2). Partial insertion
   carries the rod cusping error until milestone 5, and results say so.
6. Critical boron search (TM §6.3).
7. Equilibrium xenon and samarium (TM §10.1–§10.2, §10.4).

**Closes on.** Water properties; fuel rod conduction (steady part); coolant channels;
critical boron search (verification, and BEAVRS hot zero power, 975 ppm with bank D at step
213, BEAVRS Table 21); xenon and samarium (equilibrium); coupled steady state (verification,
and BEAVRS hot zero power and hot full power with the power defect, NUREG §3.3); full-core
OpenMC reference at library states (node powers and eigenvalue against DM2). Fully inserted
bank worths against BEAVRS §3.2 and NUREG §3.3.1.

**Prerequisites.** §5.4. Also DM1.3 before scope items 6 and 7 close (boron axis, xenon data);
DM1 closed (reflectors, the production library with its corrections), but for its Zenodo record (the Captain's order to close, 2026-12-29), and the DM2 node references before
the BEAVRS comparisons and close; not DM3 (the Captain, 2026-12-26). Changed 2026-12-17 (milestone 2 plan Proposal 2); was "DM1 closed before
scope item 6 (boron axis, xenon data, reflectors, rodded compositions) and the DM2 node
references before close."

**State.** Started 2026-12-01; milestone 2 plan approved 2026-12-01 (`MILESTONE_2/MILESTONE_2_PLAN.md`,
sub-milestones 2.1–2.8). **Done 2026-12-29** (gate results in `CURRENT_PROJECT_STATE.md` §3; BEAVRS results in the plan, 2.8); DM1's Zenodo record moved to DM3 (the Captain, 2026-12-29).

### Milestone 3 · Kinetics

**Outcome.** Transients driven by rod and boron schedules with fuel and coolant feedback,
the core inlet held at its imposed state: rod withdrawal and ejection, scram with decay heat,
xenon and samarium over hours and days. Every step converged (D1); the PARCS sequence
available for code-to-code comparison. Reactivity split by cause.

**Scope.**
1. Knob schedules for rods and uniform boron; time-step control with schedule breakpoints
   (TM §18.5).
2. Precursor integration, theta method, exponential transform, transient fixed-source
   problem, nodal update test (TM §11).
3. Fuel rod and channel transients (TM §14.5, §15.5).
4. Decay heat (TM §12, D4) and xenon and samarium over a step (TM §10.3, D3).
5. The transient step and the null transient (TM §18.3, §18.6).
6. Dynamic reactivity and point-kinetics parameters (TM §9.2–§9.3); history output.

**Closes on.** Null transient; precursor integration weights; infinite-medium kinetics
ramps; point-kinetics equivalence; decay heat; xenon and samarium (transient part, shutdown
peak); LMW and NEACRP transient benchmarks; coupled transients (step refinement, energy
balance, PARCS sequence against the converged iteration).

**Prerequisites.** §5.5. Both kinetics benchmarks use six delayed groups; they enter as
eight-group data with two groups of zero abundance (P7).

### Milestone 4 · Primary loop

**Closed 2026-12-31** (`CURRENT_PROJECT_STATE.md` §3).

**Outcome.** The closed loop sets the core inlet temperature, flow, pressure and boron, so all four
knobs act where they act in a plant: load change through the heat load, pump speed changes
and coastdown, boron injection with its transport delay, rod moves with loop feedback.
Nothing in PARCS or SIMULATE-5 to compare with; the evidence is balances, refinement and
limiting cases, and since 2026-12-31 startup tests of like plants for coastdown and natural circulation.

**Scope.**
1. Loop components joined by connections, solved by a general solver (the Captain, 2026-12-29): plena,
   hot and cold legs with transport delay, steam generator primary side with the
   conductance-weighted heat load (O14) (TM §17.1–§17.5).
2. Loop steady state and its initialization from the core (TM §17.6).
3. Loop time integration and loop closure inside each coupled pass (TM §17.8, its method replaced).
4. Flow knob: imposed flow first, then pump speed with the homologous curves (O3).
5. Boron knob: uniform first, then injection with transport in channels and loop (O6;
   TM §15.7, §17.7).
6. Heat load knob; a secondary side replaces it later (the Captain, 2026-12-29).
7. Pressurizer with heaters, spray, relief and safety valves, making the system pressure a result (the
   Captain, 2026-12-29; was the imposed pressure of O4).

**Closes on.** Primary loop checks (TM §17.9, including natural circulation); null transient
with the loop; coupled transients with the loop (step refinement, energy, mass and boron
balances). One scenario per knob with the response's sign and time constant checked against
a hand estimate stated in the milestone plan.

**Prerequisites.** §5.6.

### Milestone 5 · Plant and roundtrip

**Outcome.** A plant is put together from verified parts, and one run takes it from cold shutdown through heating, first
criticality and the rise to full power, and back to cold shutdown, an operator following a written procedure. Faster
than real time throughout.

**Scope.** Decided by the Captain 2026-12-31; details in the [milestone 5 plan](MILESTONE_5/MILESTONE_5_PLAN.md), approved the same day.
1. Components built from a few parts, each with a choice of physics; several circuits (new).
2. The secondary side of the steam generators as one boiling volume each (part 2 of P10).
3. A pressurizer full of water, letdown apart from charging (P15).
4. Residual heat removal, slow flow (P15).
5. A subcritical core with a neutron source (P15).
6. Cusping correction: fine-mesh three-node problem first; the kernel form only after its
   two tests (D5; TM §8.3).
7. An operator, runs stored and continued (P15; the control part of P10 as far as the roundtrip needs it).
8. The speed target (P8).

**Closes on.** The roundtrip against hand estimates; the speed target; plants of other shapes; rod cusping (smoothness and
split-node match; integral bank worths against BEAVRS §3.2 and NUREG §3.3.1).

**Prerequisites.** §5.7. Also DM1 item L6.

### Milestone 6 · Fidelity

**Outcome.** Pin powers and detector signals
reconstructed and compared with Monte Carlo and the plant, subcooled boiling, cross flow, and
the DNB margin reported.

**Scope.**
1. Discontinuity factors with data, assessed against the DM2 references (TM §5.9).
2. Pin power reconstruction and detector response (TM §13).
3. Two-phase channels: subcooled boiling and drift flux, after the Captain chooses the
   correlations (O13; TM §15.3, §16.4).
4. Cross flow (TM §15.9) and the DNB monitor (TM §16.5). Since 4.5 the assemblies can have different inlet
   temperatures; without cross flow such a difference rises through closed channels unspread, so the engine may
   overstate it when the loops differ. SIMULATE-5 has cross flow in its PWR model (S5 §2.5).
5. The scan that fixes the default kernel switch threshold on IAEA 3D and BEAVRS (O8).

**Closes on.** Pin power reconstruction (analytic mode, DM2 pin references,
BEAVRS hot zero power flux maps, BEAVRS §3.1–§3.3); full-core OpenMC reference rerun with
discontinuity factors; coupled steady state rerun with the two-phase model.

**Prerequisites.** §5.8. Also DM1 items L1, L10 and the DM2 pin references.

### Milestone 7 · Polishing

**Outcome.** Students use the simulator through a Python package that writes the problem
input, runs the engine and reads the output, depending only on the HDF5 contract; the engine
does not change for it (`VISION.md` §1). User documentation of the input and output contract
and of the knobs. Worked scenarios: one per knob, and combined ones.

**Closes on.** Package round trip against the engine on every scenario; every scenario
converges and carries its run record; documentation reviewed against the contract.

**Prerequisites.** §5.9.

## 4. Data milestones

### DM1 · Single-assembly library (O1)

**Outcome.** A BEAVRS nodal library from single-assembly OpenMC lattice calculations, one per
assembly type and branch state, plus fuel-and-reflector models for the reflectors, written
under the library contract. Work happens in `external/BEAVRS_minimal` through its own
commits, then a pointer update here.

**Scope.**
1. The milestone plan, approved before any OpenMC run except the sizing campaign: the assembly
   types (nine in BEAVRS cycle 1, NUREG Table 2-3); the tensor grid with a boron axis and
   separate moderator temperature and density (L4, L5), sized so that D2 needs no fallback;
   rodded data per composition and absorber type (L6); statistics target; run count and
   compute estimate. The sizing campaign supplies the last four: lattice calculations at the
   nominal state, along one-dimensional scans of each branch-state axis and on two-dimensional
   patches, for each unrodded assembly type and with each absorber, and one with photon
   transport for the direct heating fraction; it produces no library data. The lattice
   calculations use ENDF/B-VII.1, the official OpenMC library (Captain, 2026-11-20).
   The decisions deferred to it are made here: Doppler weight (O9), direct heating fraction
   (O10); it also plans the tally of effective delayed fractions (O5, decided 2026-11-19).
2. Generator changes producing L1–L3, L6–L8, L10, L12–L14 of TM §19.3. The decay-heat fits
   (L8) are input data from a decay-heat standard, not OpenMC tallies (TM §12.3).
3. A pilot: one assembly type at one branch state through the whole chain. Before it, the
   development library (Captain, 2026-11-23): every composition on the proposed grid at 1e6
   active histories with the library tallies, coarse tier first, as the test data from which
   scope 2 and the library writer are built and the engine's library input is exercised; it
   is not the production library.
4. The production runs; then the reflector models (L11).

**Closes on.** The library passes the engine's input validation; at every branch state the
infinite-medium eigenvalue from the library's data reproduces the lattice calculation's
eigenvalue within its tally uncertainty; every entry carries its uncertainty and validity
flag.

**Timing.** Starts when milestone 1 freezes the library contract; closes before milestone 2
reaches critical boron and xenon. The OpenMC runs can proceed while milestone 1 work
continues.

**Prerequisites.** §5.2.

### DM2 · Full-core references

**Outcome.** Full-core OpenMC solutions of BEAVRS at a few library states (uniform fuel
and moderator temperature, since OpenMC has no feedback here), with node and pin fission-rate
tallies and their uncertainties, in a reference file the verification tests read.

**Scope.** State list chosen with DM1 (at least hot zero power all rods out and one rodded
state); statistics target; runs; the reference file.

**Closes on.** Tally standard deviations meet the target; the octant-symmetry spread of the
node powers agrees with the reported standard deviations.

**Timing.** Node references before milestone 2 closes; pin references before milestone 6
closes. One campaign serves both.

**Prerequisites.** §5.3.

### DM3 · Second production library (scope proposal, P12)

**Proposed 2026-12-26, scope open.** The Captain agreed the path: DM1 and milestone 2 finish on the
present runs, corrected, and the long rerun becomes a milestone of its own. The scope below is for her
decision once the DM2 comparison is in; nothing here is approved to run.

**Outcome.** A BEAVRS nodal library with every known hole in the data closed or accepted by name, made
the way DM1 made the first one, and shown to improve the comparison with the DM2 references.

**Scope proposed.** The holes H1–H19 of the [DM1 plan](MILESTONE_DM1/MILESTONE_DM1_PLAN.md) §12:
1. Before any campaign: a check of every library quantity against an independent calculation, and the
   whole chain to BEAVRS on a coarse library (H14); the spectrum study on one state (H17).
2. Fine-group tallies in every run, from which the diffusion coefficients and any later group formula
   follow (H1–H3, H13).
3. Rodded assemblies in the model the DM1 study chooses, over the whole branch grid (H4).
4. The reflector grid with fine-group tallies, and with the fuel side as decided after DM2 (H3, H7); a
   top reflector with the withdrawn rod (H10).
5. Spacer grids and instrument tubes, if the DM2 grid case and a study show that they matter (H8, H9).
6. Not proposed: a burnup axis (H12; it belongs to P11).
7. To be considered (the Captain, 2027-01-02): better power statistics of the cold full-core references (H23).

**Size, to be decided.** (a) Everything again: 16,200 assembly runs, about 11 days on banyan as the
first time, plus the reflector grid, more if the rodded model is larger; or (b) only what is known to be
wrong: rodded compositions, reflectors and a diffusion campaign, the rest taken from DM1. Recommended
now: decide after DM2, and take (a) only if a quantity other than these proves wrong.

**Closes on (proposed).** The DM1 checks C1–C4; the DM2 references met at least as well as with the
DM1 library in k, assembly and node power; each hole closed or accepted by the Captain.

**Timing (proposed).** After milestone 2 closes, beside milestone 3, whose equations and benchmarks do
not depend on it; before milestone 6, which judges fidelity. No engine milestone waits for it.

## 5. Prerequisites by milestone

What the Captain does so that a milestone can proceed, sorted into four categories and
placed at the step that first needs it, so that she meets each one only when it is due.

| Category | What the Captain does |
|---|---|
| Decide | Chooses between options the agents present with a recommendation. |
| Obtain | Gets a document that is not in `Resources/` (download, library, purchase) and puts it there, or approves a source the agents found. Nothing marked "not in Resources" in TM is coded from memory. |
| Run | Approves an OpenMC run list with its compute estimate and gives it machine time. |
| Approve data | Checks a data set the agents assembled from obtained documents, with every value's source, before it enters an input file. |

The **When** column names the point by which the item must be done: **Start** (before the
milestone plan freezes), **Scope n** (before the sub-milestone that builds scope item n of
§3 or §4), or **Close** (before the gate).

**How the agents present them.** Approving each milestone plan is the standing first step
and is not repeated in the tables.

1. When a milestone starts, the orchestrator presents only that milestone's **Start**
   items, in the order Decide, Obtain, Run, Approve data. Decisions come as a form with the
   options, their consequences and the recommendation preselected; documents with a
   suggested source and what they are used for; runs with the run list, compute estimate
   and what each run feeds; data sets with the value table and its sources.
2. **Scope n** items are presented when the sub-milestone that needs them is planned, and
   **Close** items when the gate comes into view; never earlier, unless the Captain asks.
3. Work that a missing item does not block goes on. Work it blocks stops and is reported
   with the item; it is never worked around with a guessed value or a placeholder.
4. A decision is recorded with its date where its question lives: P items in §6, O items
   in TM §21. Each item's state (open, done, waived by the Captain) is recorded in
   `CURRENT_PROJECT_STATE.md`.

### 5.1 Milestone 1

| Category | Item | When |
|---|---|---|
| Decide | P6: the C++ standard | Start (decided 2026-11-17) |
| Decide | P1: data work as separate data milestones | Start (decided 2026-11-17) |
| Obtain | GoogleTest installed (`gtest-devel`), the test framework chosen 2026-11-17 | Scope 1 |
| Obtain | IAEA 2D and 3D PWR specifications, reference eigenvalues and assembly powers | Scope 5 |

### 5.2 DM1

| Category | Item | When |
|---|---|---|
| Decide | P2: reflector data, discontinuity factors, form functions and rodded data generated now | Start |
| Decide | O5: effective or physical delayed-neutron fractions in the library | Start |
| Obtain | The decay-heat curve and its group fits (PARCS §9.5 Reference [24], or a decay-heat standard) | Scope 2 |
| Approve data | The decay-heat group constants (L8) | Scope 2 |
| Run | Machine time for the sizing campaign | Scope 1 |
| Run | The run list: assembly types, branch grid, statistics target, the tallies for O9 and O10, compute estimate | Scope 3 |
| Run | Machine time for the development library (17,280 runs at 1e6 active histories) | Scope 3 |
| Run | Machine time for the pilot | Scope 3 |
| Run | Machine time for the production runs and the reflector models | Scope 4 |
| Obtain | A Zenodo record of the DM1 statepoints and the 72 present statepoints, its DOI recorded | Close of DM3 (moved 2026-12-29; was close of DM1) |

### 5.3 DM2

| Category | Item | When |
|---|---|---|
| Run | The run list: states, statistics target, node and pin tallies, compute estimate | Start |
| Run | Machine time for the runs | Start |

### 5.4 Milestone 2

| Category | Item | When |
|---|---|---|
| Decide | P3: grid and nozzle loss coefficients now, not before milestone 4 | Start (decided 2026-12-01) |
| Decide | P4: rod banks and rodded mixing in this milestone | Start (decided 2026-12-01) |
| Decide | P5: validation limited to beginning of cycle; the edit of `VISION.md` §6 and §8 | Start (decided 2026-12-01) |
| Decide | P8: recording the run time at every gate | Start (decided 2026-12-01) |
| Obtain | The IAPWS-IF97 release with its verification tables | Scope 1 |
| Obtain | A source for spacer grid and nozzle loss coefficients | Scope 2 |
| Approve data | The grid and nozzle loss coefficients (core part of O12) | Scope 2 |
| Obtain | The MATPRO Zircaloy conductivity, to verify the coefficient of O11 | Scope 3 |

### 5.5 Milestone 3

| Category | Item | When |
|---|---|---|
| Decide | P7: six-group benchmarks as eight-group data with two zero-abundance groups | Start |
| Obtain | LMW and NEACRP rod-ejection specifications and reference solutions | Close |
| Obtain | Published PARCS or SIMULATE transient results for BEAVRS, if any exist | Close, optional |

### 5.6 Milestone 4

| Category | Item | When |
|---|---|---|
| Obtain | Sources for a generic four-loop PWR: loop volumes and lengths, steam generator, pump rated values and homologous curves | Start |
| Approve data | The generic four-loop data set (loop part of O12) | Scope 1 |

### 5.7 Milestone 5

| Category | Item | When |
|---|---|---|
| Decide | The proposals of the milestone 5 plan §1.2 | Approval; Scope 4, 5 and 7 |
| Obtain | Westinghouse Technology Systems Manual §5.1, §8.1, §11.2 and §19.0 (free of charge, NRC) | Scopes 2, 3, 4 and 7 |
| Approve data | Additions to the Zion data set (milestone 5 plan §8) | The scope that uses them |
| Run | Three full-core references, cold and halfway to hot, 24 runs (milestone 5 plan §1.4) | Done 2027-01-01, accepted with a caveat |

### 5.8 Milestone 6

| Category | Item | When |
|---|---|---|
| Decide | O13: the critical heat flux correlation and the drift-flux correlation valid at PWR pressure | Scope 3 |
| Obtain | The documents of the chosen correlations | Scope 3 |
| Obtain | Published PARCS or SIMULATE steady-state results for BEAVRS beyond NUREG/IA-0529, if any exist | Close, optional |

The BEAVRS measured detector signals are already on this machine, in the `measurements/`
directory of the BEAVRS repository (`.omp/LOCAL_ENVIRONMENT.md`); nothing to obtain.

### 5.9 Milestone 7

| Category | Item | When |
|---|---|---|
| Decide | The worked scenarios, the audience and form of the user documentation, the supported Python versions and how the package is distributed | Start |

## 6. Decisions this plan asks for

Each is **Open** until the Captain decides; the recommendation stands meanwhile. §5 says when
each one is due.

| ID | Question | Recommendation |
|---|---|---|
| P1 | Data work as separate data milestones DM1 and DM2, beside the engine milestones | Yes: OpenMC campaigns take compute time and Captain approval, not engine sessions; separating them lets both proceed. **Decided 2026-11-17: yes.** |
| P2 | Reflector data, discontinuity factors, form functions and rodded data per composition (L1, L6, L10, L11) generated in DM1, before milestone 2, not just before milestone 5 as TM §22 allows | Yes: a lattice library without reflectors cannot run BEAVRS at all, and one lattice run produces all of them at no extra cost. The engine uses the factors from milestone 2 on, as PARCS does; milestone 5 assesses them. **Decided 2026-11-19: yes.** |
| P3 | Grid and nozzle loss coefficients before milestone 2, not before stage 4 as O12 says | Yes: the steady channels need them. Only the loop part of O12 waits for milestone 4. **Decided 2026-12-01: yes**; the core part of O12 is a referenced data set the Captain approves before milestone 2 scope 2 (TM §21 O12). |
| P4 | Rod banks and rodded mixing (TM §8.1–§8.2), which TM §22 does not place | Milestone 2: the hot zero power comparison is at bank D, step 213. **Decided 2026-12-01: milestone 2**, scope item 5. |
| P5 | `VISION.md` §6 lists the cycle 1 boron letdown, which needs depletion, out of scope (TM §0.1) | Narrow validation to beginning-of-cycle measurements: hot zero power physics tests, hot full power boron, beginning-of-cycle flux maps. Edit `VISION.md` §6, and §8, whose open questions TM §0.1 has answered. **Decided 2026-12-01: yes**; `VISION.md` §6 and §8 edited the same day, the BWR question (P9) left open. |
| P6 | C++ standard (`VISION.md` §8 proposes C++20; the toolchain also supports C++23) | C++20, fixed in the coding standards at the start of milestone 1. **Decided 2026-11-17: C++23** (`std::expected`, `std::mdspan`, `std::print`; students need GCC ≥ 14 or Clang ≥ 18). |
| P7 | Six-group kinetics benchmarks (LMW, NEACRP) as eight-group data with two zero-abundance groups | Yes: the structure stays fixed at eight; input validation accepts a zero abundance. **Decided 2026-12-27: yes** |
| P8 | A run-time target for student use; the vision states none | Record the run time of the BEAVRS hot full power steady state and of one reference transient at every milestone gate from milestone 2 on; the Captain sets the target before milestone 6. **Decided 2026-12-01: yes**, the transient from milestone 3 on. **Target set 2026-12-31:** the roundtrip of P15 on this laptop with nothing else running: every stretch of ten simulated minutes at least in real time, the whole in at most two hours, and no material change with halved steps (milestone 5 plan §2.3). |
| P9 | BWR cores (Captain's proposal, 2026-11-26), after milestone 5, when the core components are built and PWRs are handled properly. Today the plan is PWR-only: single-phase channels with local subcooled boiling at most (TM §15.3), no void axis in the library (library contract §3.1), no control blades, and a PWR primary loop | A later milestone beyond milestone 6, scoped when due: (1) library axes for instantaneous void and void history, and the DM work to generate them; (2) bulk-boiling channels on the drift-flux model of milestone 5 with BWR correlations and a critical power ratio monitor in place of DNB; (3) cruciform control blades in the rod model; (4) a BWR plant loop (recirculation, steam separation, pressure control) beside the PWR loop; (5) a BWR benchmark with plant or Monte Carlo references. The nodal neutronics, kinetics and coupling carry over unchanged. Decide before milestone 6 closes |
| P10 | Plant systems (Captain's proposal, 2026-12-25), visited once the core simulator is finished (milestone 5). Aim: the exercises of the IAEA PCTRAN handbook (`Resources/TCS-68web.pdf`) and the PWR simulator workshop (`Resources/TCS-22_web.pdf`). Then the plan merged the loops into one, imposed the system pressure (O4) and the heat load, and had no automatic control | (1) a pressurizer with heaters, spray and relief, making the system pressure a result: **done in milestone 4**; (2) the steam generator secondary side with water inventory, pressure, feedwater and steam flow: **milestone 5 as one boiling volume each, the Captain, 2026-12-31**; (3) separate coolant loops, so that one pump can trip: **done in milestone 4**; (4) automatic control and trips (rods on average coolant temperature, pressurizer pressure, steam generator level): **milestone 5 as far as the roundtrip needs an operator; trips stay open**. Turbine, condenser and feedwater train stay **open**, with the loss of feedwater. Left out: pipe breaks and severe accidents, which need another class of code; steam generator tube rupture is a stretch goal. Comparison by trend only: PCTRAN models a generic 1800 MWt two-loop plant. Parts and data of the secondary loop: [PLANT_MODEL](DBC/PLANT_MODEL.md) §2 |
| P11 | Full-cycle burnup (Captain's proposal, 2026-12-25): the middle and end of cycle 1, and following the cycle with long time steps. Today depletion is out of scope (TM §0.1) and every model holds fresh fuel | After the core simulator is finished (milestone 5), as P10, the Captain's decision; scoped when due: (1) single-assembly depletion runs, one per unrodded composition, to the end of cycle 1 (326 EFPD core average, and beyond it to the highest assembly exposure), extending the runs to about 30 EFPD of milestone 2 plan §1.3; (2) a burnup axis in the nodal library, lattice calculations with the depleted fuel at several burnups (at least the middle and end of cycle; the number set by a sensitivity check, since the absorbers deplete unevenly), about 2–2.5 days of banyan per burnup point on the coarse grid and 8–11 on the full grid [INFERENCE, DM1's planning rate]; (3) burnup tracked per node in the engine: a steady critical-boron solve, a burnup step of days to weeks, repeated. Validated on the measured cycle 1 boron letdown (BEAVRS Tables 24 and 25). To settle when scoped: the state history the fuel is depleted at, delayed-neutron data and fission yields with plutonium, burnt-fuel conductivity. Changes `VISION.md` §6 and §8 if adopted |
| P12 | DM3, a second production library without the known holes in the data, as a data milestone of its own (§4) | Yes. **The path agreed 2026-12-26:** DM1 and milestone 2 close on the present runs with corrections, and milestone 3 does not wait. The scope and the size stay **Open** until the DM2 comparison is in. |
| P13 | Newer nuclear data (the Captain, 2026-12-27): validate the engine with ENDF/B-VII.1 first, then move to JEFF-4.0 or ENDF/B-IX | After the main work, her decision: not before the engine is validated on ENDF/B-VII.1, so that data and engine never change together. A new production library with the same code. JEFF-4.0 is installed and holds eight delayed groups, which closes hole H19; ENDF/B-IX.0 was still being prepared for a first beta release in November 2026 (CSEWG meeting), so its date is open |
| P14 | Tertiary loop (the Captain, 2026-12-30): the cooling water of the condenser and its heat sink. Today the plant ends at the heat load of the steam generators | After the secondary loop of P10, which must bring the condenser first; scope in [PLANT_MODEL](DBC/PLANT_MODEL.md) §3 |
| P15 | From cold shutdown to full power and back to cold shutdown (the Captain, 2026-12-30): one run through heating, first criticality, rise to full power, shutdown and cooling. Today a run starts critical, at operating pressure, with a pump running | **Decided 2026-12-31: milestone 5.** The plant's first startup, with fresh fuel. Scope, by what is missing, in [PLANT_MODEL](DBC/PLANT_MODEL.md) §4: (1) a subcritical core with a neutron source; (2) the pressurizer full of water, and the drawing of its steam bubble; (3) residual heat removal; (4) an operator: rules that read the plant and move the knobs, which overlaps P10 (4); (5) runs over days, stored and continued; and the secondary side of the steam generators, whose water stores more heat than the primary's. Holes H20 and H21 of the library data |

## 7. Changes

| Date | Change |
|---|---|
| 2026-11-17 | First version. |
| 2026-11-17 | §5 rewritten as prerequisites by milestone in four categories, presented to the Captain when due; the "Needs" lines of §3 and §4 point to it. |
| 2026-11-17 | P1 and P6 decided. Milestone 1 scope item 2: the converter is replaced by re-extraction from the statepoints in the submodule's library writer, whose contract file replaces the present library file; GoogleTest is the test framework (§5.1). Milestone plan: `MILESTONE_1_PLAN.md`. |
| 2026-11-18 | §5.2: DM1 closes with a Zenodo record of its statepoints and the present ones; the Captain accepted the risk of keeping the present statepoints without a backup during milestone 1. |
| 2026-11-19 | DM1 start decisions: P2 yes (reflector data, discontinuity factors, form functions and rodded data generated in DM1); O5 (a), effective (adjoint-weighted) delayed fractions tallied into the library (TM §21). |
| 2026-11-20 | The Captain's decision: each milestone's documents live in its own folder, `Planning/MILESTONE_<n>/`; the milestone 1 plan moved to `Planning/MILESTONE_1/MILESTONE_1_PLAN.md`. |
| 2026-11-20 | The Captain's decision: the problem input becomes four input documents, one responsibility each (reactor, initial state, control signals, settings), stored in one file or as separate files linked from it; Vision §1 amended. Milestone 1 gains sub-milestone 1.3a before 1.4 (milestone 1 plan §9). |
| 2026-11-20 | The Captain's decision: DM1 starts with a sizing campaign before its plan is approved (scope 1, §5.2), on the university server galactica, 2026-11-20 to 2026-11-23 10:00. Photon transport is left out of it: with the JEFF-4.0 library in use, the photon heating tally gives 0.06 % of the neutron heating, so it cannot give the direct heating fraction (O10); the DM1 plan must find another way. (Corrected the same day, next row.) |
| 2026-11-20 | Correction: the 0.06 % photon finding was a tally error. A photon hands most of its energy to electrons and positrons, which score their own heating; with them counted, photon, electron and positron heating is 9.95 % of the total (A16 nominal, JEFF-4.0, 2e5 active histories, relative σ 0.2 %). Photon transport costs 2.5 times the wall time, so the sizing campaign gains one photon-transport run for the direct heating fraction (O10) (Captain). The Captain's decision: the lattice calculations use ENDF/B-VII.1 in place of JEFF-4.0 (scope 1). |
| 2026-11-23 | The Captain's decision: before the pilot (scope 3), DM1 runs the development library, all 15 compositions on the proposed 4 × 6 × 8 × 6 grid at 1e6 active histories (17,280 runs, the 4,800 of the coarse tier first), with the library tallies for the xenon and samarium chains (L7) and the detector response (L10), on a 192-core server without root rights; production statistics (1e7 proposed) stay open. |
| 2026-11-26 | The Captain's proposal recorded as P9 (§6): BWR cores once the core components are built and PWRs are handled properly; `VISION.md` §8 gains the open question. No scope change until decided. |
| 2026-11-30 | The Captain's decision on E1: the safeguarded Wielandt shift (relaxed Noda iteration) approved as departure D6 (TM §4.7, §20.2); milestone 1 reopened for sub-milestone 1.8 (milestone 1 plan §3), which comes before milestone 2. |
| 2026-11-30 | The Captain's decision: the parallel local CI becomes sub-milestone 1.8 and the safeguarded Wielandt shift moves to 1.9, so that its gate runs on the faster CI. |
| 2026-12-01 | The Captain's decision on N2 of the 1.9 review: the eigenvalue bracket is evaluated on the new matrix right after each nodal update (option 2), so that the convergence test after an update runs on a shifted step where a bound vector exists; an amendment of D6, recorded as sub-milestone 1.10 of milestone 1, before milestone 2. |
| 2026-12-01 | Sub-milestone 1.10 frozen, extended by the Captain at freeze: the first outer iteration after a nodal update is shifted from the eigenvalue bracket on the new matrix, proven where a bound vector exists and an estimate otherwise (amendment of D6; milestone 1 plan §3 1.10). |
| 2026-12-01 | The Captain's decision: the local CI runs once per sub-milestone, on the snapshot that wraps it up; each change in between is checked by building it and running the tests that exercise the changed code (milestone 1 plan §7). Sub-milestone 1.10 done. |
| 2026-12-01 | The Captain's decisions on the period-1 diagnosis: the positivity stop under a short nodal update period is kept and documented in the problem input contract; the abort under PARCS's rule becomes a reported stop, not converged (the eigenvalue stop). Built and done as sub-milestone PostM1.10-x1 of milestone 1. |
| 2026-12-01 | The Captain's decisions for the DM1 plan (scope 1): statistics target 1e7 active histories per lattice calculation; effective delayed fractions from the iterated fission probability in every production run (O5); the full set of library tallies; the branch grid keeps the 550 K moderator node, the 0.8 g/cm³ density node and six boron nodes, and its top density node becomes 1.01 g/cm³ so cold water stays on the table; the accuracy criterion of the branch grid is 50 pcm per axis; the Doppler weight comes from profile runs with windowed multipole data (O9); the direct heating fraction is 0.038, counting the cladding (O10, TM §14.2 redefined); the sizing relaunch of 107 priority runs runs on banyan; reflector models are proposed by the orchestrator. Open: the lower density bound. |
| 2026-12-01 | The Captain's decisions for the DM1 plan, continued: the lower bound of the moderator density axis is 0.5 g/cm³ (about 19 % steam at 15.5 MPa; six density nodes, 864 branch states per composition, 12,960 production runs); a lower slice can be added later from the same OpenMC build, nuclear data and model code, after a consistency check on existing states. The library's uncertainty entries (L12) are OpenMC's reported σ, labelled as an upper bound. A second photon run (C31-20 at low density) bounds the direct heating fraction. |
| 2026-12-01 | The Captain's decisions on the reflector models for DM1: two radial models, flat face (also serving the positions that touch fuel only at a corner) and inner corner, with one full-core radial check at the nominal state; separate top and bottom models with B24 fuel and sensitivity runs with A16 and C31. The DM1 milestone plan is drafted (`MILESTONE_DM1/MILESTONE_DM1_PLAN.md`). |
| 2026-12-01 | The Captain approved the DM1 milestone plan with its proposals: reflector states moderator temperature × density × boron (216 per model, fuel at 900 K); reflector models out to the vessel with a vacuum boundary and an outer-face albedo; reflector discontinuity factors by generalized equivalence theory on the reflector side; library contract format version 2; the run order relaunch, Doppler-weight runs, pilot, production, reflector models. DM1.1 started. |
| 2026-12-01 | Milestone 2 started. The Captain's Start decisions (§5.4): P3 yes, P4 milestone 2, P5 yes with the edit of `VISION.md` §6 and §8, P8 yes (§6). TM §21 O12 amended for P3. |
| 2026-12-01 | The Captain approved the milestone 2 plan (`MILESTONE_2/MILESTONE_2_PLAN.md`), sub-milestones 2.1–2.8, with its Proposals 1–5 left open, each decided by its due point (plan §1.2). Proposal 2, if adopted, changes the Prerequisites line of Milestone 2 above. |
| 2026-12-06 | DM1.1 and DM1.2 done. The Captain's DM1.2 decisions: the Doppler weight ω_D = 0.42 (TM §14.6, O9); the branch grid gains the fuel node 1800 K (1,080 branch states per composition, 16,200 production runs); η_c = 0.038 stays. |
| 2026-12-07 | The Captain separated code tests from physics tests: the local CI runs the code tests; the physics tests run in their own suite, at each sub-milestone close the ones its changes can plausibly affect and at a milestone's close all of them, before the local CI (§2 item 1; Coding standards §8). |
| 2026-12-17 | The Captain adopted milestone 2 plan Proposal 2: Milestone 2 Prerequisites now need DM1.3 before scope items 6 and 7 close, and DM1 closed with the DM2 node references only before the BEAVRS comparisons (sub-milestone 2.8) and close; was DM1 closed before scope item 6. |
| 2026-12-25 | The Captain's proposal recorded as P10 (§6): a plant systems milestone, visited once the core simulator is finished (milestone 5); `VISION.md` §8 gains the open question. No scope change until decided. |
| 2026-12-25 | The Captain's proposal recorded as P11 (§6): full-cycle burnup, after milestone 2; its early step decided: the milestone 2 depletion runs go to the end of cycle 1. No other scope change until decided. |
| 2026-12-25 | The Captain defers P11 with its early step until the core simulator is finished (milestone 5); the milestone 2 depletion runs stay at about 30 EFPD. |
| 2026-12-26 | The Captain agrees that DM1 and milestone 2 close on the present runs with corrected data, without the long rerun, and that milestone 3 does not wait for it. DM3, the second production library, recorded as a scope proposal (§4, P12). |
| 2026-12-27 | The Captain decides P7 (yes) and that milestone 3 starts beside the open sub-milestone 2.8, which stays open; the engine is validated on ENDF/B-VII.1 before any newer nuclear data (P13). The [milestone 3 plan](MILESTONE_3/MILESTONE_3_PLAN.md) drafted. |
| 2026-12-29 | Milestones 2 and 3 closed. The Captain: the Zenodo record waits for the second production library, DM3, so DM1 is done without it. The known weaknesses go to `CLEANUP_LIST.md`, to be worked through when the main engine is mostly done; results of other codes and the basis of the limits to `CODE_COMPARISONS.md`. |
| 2026-12-29 | DM2 closed: the Captain accepts the statistics of all three cases. The agent workspace `.omp/` leaves the repository and stays on her machine, on her word. |
| 2026-12-29 | The Captain decides for milestone 4: Zion as the generic four-loop plant, SI units for plant data, and a loop of components with a general solver in place of one fixed ring (TM §17.8). The [milestone 4 plan](MILESTONE_4/MILESTONE_4_PLAN.md) drafted. |
| 2026-12-29 | The Captain adds the pressurizer to milestone 4 (part 1 of P10; replaces O4), keeps the heat load a knob until a secondary side replaces it, and leaves local pressure differences out of the loop's densities for now. Separate loops, so that one pump can trip (part 3 of P10), are proposed for milestone 4 in its second draft. |
| 2026-12-29 | The Captain approves the milestone 4 plan with the Zion data set: four loops, reversed flow in the loops but not in the core, vessel mixing, heat in the metal, and the water properties extended to 20 MPa (IAPWS-IF97 region 3). |
| 2026-12-30 | The Captain asks for cross flow; it is already scope item 5 of milestone 5, whose reason is now written there. |
| 2026-12-30 | The Captain asks for one document of what the plant model holds, `DBC/PLANT_MODEL.md`: the primary loop, and the secondary (P10) and tertiary loop (P14, new) as scope proposals. |
| 2026-12-30 | The Captain's decision: the sanitizer presets run only in the full local CI at the close of a milestone, no longer at the close of a sub-milestone; they took about 55 of 85 minutes and our records show no engine fault they caught. |
| 2026-12-30 | The Captain adds the way from cold shutdown to full power and back as a scope proposal (§6 P15), with its data holes H20 and H21 (DM1 plan §12) and the parts it needs (`DBC/PLANT_MODEL.md` §4). |
| 2026-12-30 | The Captain's decision: the two development builds are compiled with `-Og`. |
| 2026-12-30 | The Captain's decision: the BEAVRS and NEACRP comparisons are offered at the end of every milestone and repeated when she asks (§2 point 6); at the close of milestone 4 they are. |
| 2026-12-31 | Milestone 4 closed. On the Captain's question it was also compared with measurements: coastdowns and natural circulation of like plants. |
| 2026-12-31 | The Captain's decisions: milestone 5 becomes the plant and its roundtrip (P15, parts of P10, a plant built from parts, the cusping correction); fidelity moves to milestone 6 and polishing to 7. Version 0.1 at the end of milestone 7, all 0.x for her alone; by then the roundtrip, a four-loop Westinghouse plant from parts and the speed target (P8) must be met. The [milestone 5 plan](MILESTONE_5/MILESTONE_5_PLAN.md) drafted and approved. |
