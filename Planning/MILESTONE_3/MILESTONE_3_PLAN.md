# Milestone 3 Plan · Kinetics

**Status.** Approved by the Captain 2026-12-27. Starting beside the open
sub-milestone 2.8 and the Start decision P7 are hers (2026-12-27, §1.1). The proposals of §1.2 stay open after approval, each
decided by its due point. Each sub-milestone's contract freezes when its session starts (§4).

**Outcome** (Project plan §3). Transients driven by rod and boron schedules with fuel and coolant feedback, the core
inlet held at its imposed state: rod withdrawal and ejection, scram with decay heat, xenon and samarium over
hours and days. Every step converged (departure D1), the PARCS sequence available for comparison between codes. Reactivity split
by cause.

**Closes on** (Project plan §2, §3, made precise in §5). Null transient; precursor integration weights;
infinite-medium kinetics ramps; point-kinetics equivalence; decay heat; xenon and samarium in time with the shutdown peak; the LMW
and NEACRP transient benchmarks; coupled transients (step refinement, energy balance, the PARCS sequence against the
converged iteration). Every capability also runs on the second core. The run time of one reference transient is recorded (P8).

**Sub-milestones** (§3 gives each one's scope and acceptance):

| Sub-milestone | The Captain can then | Concept nodes it builds |
|---|---|---|
| 3.1 Kinetics with schedules | Give rods and boron a schedule in time and get the power history of a core without feedback, with the finite-difference kernel | `KnobSchedule`, `BoronKnob` (uniform), `ThetaMethod`, `ExponentialTransform`, `PrecursorIntegration`, `TransientFixedSource`, `HistoryOutput` (first part); `RodKnob` changes |
| 3.2 Nodal kernels in time | The same with the nodal kernels, renewed only when needed, and the LMW benchmark | `NodalUpdateTest`, `Kinetics`; `NodalKernels` changes |
| 3.3 Reactivity and point kinetics | See the reactivity of a transient split by cause, and the core's delayed fractions and generation time | `DynamicReactivity`, `PointKineticsParameters`, `AdjointEdits` |
| 3.4 Fuel rod in time and decay heat | Follow the fuel's temperatures as its power changes, and the heat that remains after shutdown | `RodTransient`, `DecayHeat` |
| 3.5 Coolant channels in time | Follow each channel's temperature, density and flow as the power changes | `ChannelTransient`; `FlowDistribution` changes |
| 3.6 Coupled transients | Run a rod or boron transient at power with feedback, every time step converged | `TransientStep`, `TimeStepControl`, `TsSetKnobs`, `TsPredict`, `TsTimeData`, `TsAdvanceThermal`, `TsCrossSections`, `TsSolveNeutronics`, `TsUpdate`, `TsConverged`, `TsCommit`; `Coupling`, `BalanceChecks` changes |
| 3.7 Xenon and samarium in time | Follow xenon over days: a power change, a shutdown, a restart | `XsStep`, `XenonSamarium` |
| 3.8 Benchmarks and milestone gate | Compare rod ejections with the NEACRP benchmark | `HistoryOutput` complete; every node above `implemented` |

```mermaid
flowchart LR
    A["3.1 Kinetics with schedules"] --> B["3.2 Nodal kernels in time"]
    B --> C["3.3 Reactivity"]
    D["3.4 Fuel rod, decay heat"] --> F["3.6 Coupled transients"]
    E["3.5 Channels"] --> F
    B --> F
    F --> G["3.7 Xenon in time"]
    G --> H["3.8 Benchmarks, gate"]
    C --> H
```

3.3, 3.4 and 3.5 can be done in any order after 3.2.

## 1. Decisions and prerequisites

### 1.1 Decided at the start, 2026-12-27

| Item | Decision | Consequence |
|---|---|---|
| Start beside 2.8 | Milestone 3 starts while 2.8 stays open. 2.8 is not counted as cleared | §1.4 |
| P7 | The six-group benchmarks enter as eight-group data with two groups of zero abundance | An empty group has β = 0 and λ = 0, as the library contract allows and the DM1 library already holds. (11.4) divides by λ, so the engine must treat an empty group as carrying nothing (3.1) |

Decided earlier and used here: D1 (every step converged, the PARCS sequence as an option), D3 (exact xenon and samarium
steps), D4 (decay heat with the power linear over a step), O5 (effective delayed fractions tallied into the
library), O6 (uniform boron first; injection with transport is milestone 4), L8 (the decay-heat data).

### 1.2 Proposed in this plan

| Item | Proposal | Alternative | Due |
|---|---|---|---|
| Proposal 1: which delayed fractions drive the kinetics. **Decided 2026-12-27 by the Captain: effective, with one ratio per composition, the same for all groups** | The effective ones, β_eff, since the model gives a delayed neutron the importance of a prompt one (TM §9.3), which makes physical fractions about 4 % too large for the BEAVRS fuels. Each state's tallied β_eff has 2 to 8 % noise per group (hole H15), so the engine would see β jump as the state changes. Therefore: β_eff,k = r_k β_k with one ratio r_k per composition, averaged over all states of the library, and the physical β_k of the state. An input setting chooses physical fractions, which the benchmarks use [OURS] | β_eff as tallied per state: noisy. Physical β only, as PARCS: about 4 % high | Start of 3.1 |
| Proposal 2: a rod tip inside a node, before milestone 5 | Keep the uncorrected mixing, and run the rod benchmarks on a refined axial mesh with the cusping error measured by refinement. A result with a moving tip states it | **Decided 2026-12-27 by the Captain: keep it uncorrected and refine, until milestone 5.** Bring the three-node correction (TM §8.3) forward from milestone 5 into 3.2. To be taken if refinement cannot bring LMW within its tolerance at a reasonable cost | Close of 3.2 |
| Proposal 3: the adjoint with nodal kernels | The adjoint of the transposed system is partly negative for BEAVRS on the interim library (1,344 entries, the uniform state; before 2 × 2 nodes as after). It weights every reactivity of 3.3. Cause found 2026-12-28 (§3 3.3): coupling corrections in reflector nodes much wider than the thermal neutrons' path, gone with 3 × 3 nodes per assembly. **Proposed (measured, §3 3.3; the Captain's):** a converged adjoint is valid when it is positive in every node with fission; negative entries elsewhere are counted and reported with the smallest one, and do not change the run's status. Today any negative entry gives exit status 3 | Three by three nodes for runs with the adjoint, 2.3 times the nodes. Or weight with the finite-difference adjoint, positive by construction but of a slightly different operator | Close of 3.3 **Accepted by the Captain, 2026-12-28:** positive in every fission node, negative entries elsewhere counted and reported. *Caveat:* reflector values near a negative entry have no meaning by themselves; 2 × 2 against 3 × 3 nodes differs by 0.1 % in reactivity and 0.3 % in the generation time. Built 2026-12-28 |
| Proposal 4: time steps | The input gives the step sizes; every kink and jump of a schedule is a time level. Automatic halving and doubling (TM §18.5) is built in 3.6 and off by default, so that refinement studies are clean | On by default | Start of 3.6 |
| Proposal 5: the reference transient of P8. **Decided 2026-12-29 by the Captain: as proposed** | A BEAVRS bank D withdrawal from hot zero power with feedback, 10 s, a code-path exercise until 2.8 closes | The NEACRP case C1 | Start of 3.8 |
| Proposal 6: the precursor source after a very short step (2026-12-27, from the 3.1 review) | When a step is far longer than the one before it, take the fission source linear instead of parabolic over it, at the step ratio beyond which the transform is off (default 2). The parabola through two almost equal times multiplies the solver's error by the step ratio: a field time 1e-7 s before a step's end puts about 0.3 % error on the fastest group's delayed source at the default tolerance, 1e-9 s about 30 % [the reviewer's estimate, not measured]. One linear step keeps second order overall [OURS]. **Decided 2026-12-27 by the Captain: yes.** Measured while building it: the error the reviewer expected does not appear, the parabola's extrapolation does (after a sharp kink 1.1 % instead of 0.26 % a second later), so the step stays linear for that reason; the harm of a very short step came from the balance R carried on, corrected in TM §11.4 | As built: the parabola always (TM Eq. (11.5)); the user avoids such times | Start of 3.2 |

### 1.3 Prerequisites

| Category | Item | Due | State |
|---|---|---|---|
| Decide | P7 | Start | Done 2026-12-27 |
| Obtain | NEACRP specification: Finnemann and Galati, NEACRP-L-335 (Revision 1), free from the NEA (`oecd-nea.org/upload/docs/application/pdf/2020-01/neacrp-l-1991-335.pdf`) | Start of 3.6 | Found 2026-12-27; to be read for completeness, then approved by the Captain and put into `Resources/benchmarks/` |
| Obtain | NEACRP reference results: NEA report NSC/DOC(93)25, free from the NEA (`…/2020-01/nsc-doc93-25.pdf`) | Start of 3.8 | As above |
| Obtain | LMW specification and reference: the nodal expansion method report in INIS (`inis.iaea.org/records/gjs2k-qpc27`), whose appendix describes it; the original is Langenbuch, Maurer and Werner (1977) | Start of 3.2 | Done 2026-12-27: Risø-R-496 obtained by the Captain (`Resources/13751306.pdf`); complete, with a reference solution (§3 3.2) |
| Approve data | The input data of both benchmarks, every value with its source. LMW: Risø-R-496 Appendix B.7, the same in Bandini's thesis, Appendix B.3; the upper reflector where rods pass is region 2 in both, against a later report (`tests/verification/lmw_test.cpp`) | Close of 3.2 (LMW), of 3.8 (NEACRP) | — |
| Obtain | Published PARCS or SIMULATE transient results for BEAVRS, if any exist | Close, optional | — |

### 1.4 Beside 2.8

- `milestone-3` is branched from `milestone-2.8` when this plan is approved, so that it holds the 2 × 2 nodes. Engine changes that 2.8
  still needs are made on `milestone-2.8` and merged into `milestone-3`.
- **No BEAVRS transient counts as a result before 2.8 closes.** Each is labelled a code-path exercise.
- The unexplained part of the power tilt may lie in how the engine uses its data. If it does, the fix belongs to 2.8, and the physics suite
  of this milestone runs again on it. Nothing in §5 rests on BEAVRS data.
- When the full-core runs or another 2.8 item is ready, the Captain is told; she says which goes first.

## 2. Engineering baseline (all sub-milestones)

As milestone 2 plan §2. Additions:

- **Layout.** `src/nts/kinetics/` (schedules, time integration, the fixed-source problem, point kinetics, the transient step);
  the rod and channel transients beside their steady forms in `src/nts/th/`; decay heat in `src/nts/couple/`.
- **One solver.** The fixed-source problem uses the linear solver and preconditioner of the eigenvalue problem.
- **Node level.** Fluxes, fission sources and neutron precursors live on the nodal mesh (problem input contract §3). Decay heat, xenon,
  samarium, fuel rods and channels are per assembly node, on summed powers and averaged fluxes.
- **Committed and tentative state.** A step works on a copy; the state at the step's start changes only when the step is accepted
  (TM §18.3). A repeated or halved step gives what a fresh one would, bit for bit.
- **Steady runs stay as they are.** An input without a transient gives its earlier output bit for bit, new datasets aside; checked at every close.
- **References.** As in milestone 2: scripts in `tools/references/` that share no code with the engine, or obtained tables.

### 2.1 Tolerances of a time step (proposed)

| Set | Linear residual (11.9), L2 | Change of node power, T_D, ρ_m per pass (relative, L∞) | Used for |
|---|---|---|---|
| Production | 1e-6 | 1e-5 | Solver defaults, BEAVRS runs |
| Verification | 1e-12 | 1e-10 | Every verification case of §5 |

PARCS's default residual is 1e-3 (TM §11.5). The production values are tighter because the error adds up over
steps: at 1e-6 per step, a thousand steps leave at most about 1e-3 in power [INFERENCE: errors adding with one sign]. Checked by a
tolerance study in 3.6, and changed there if it shows otherwise.

## 3. Sub-milestones

### 3.1 Kinetics with schedules

**Builds.** The transient part of the input and output contracts; schedules; TM §11.1–§11.5 with D̂ = 0; stated node states.
- *Input.* The control signals document takes a table of times and positions per rod bank and a table for uniform
  boron, linear between points; two values at one time are a jump. The settings take the end time, the step
  sizes over time, θ, the transform switch and its limits, and the step tolerances.
- *Start.* The converged steady state with λ₀ = 1/k_eff, precursors in equilibrium (TM §11.4).
- *Jumps.* The step after a jump takes θ = 1 (TM §11.4).
- *Empty groups.* β = λ = 0 contributes nothing; no division by λ (TM §7.5).
- *Output.* Per step: time, total power, step size, iteration counts, residual, knob values. Full fields at chosen times.
- *Delayed fractions.* Proposal 1, decided 2026-12-27: the physical fractions of the state times one ratio per library composition.
- *Contract* (frozen 2026-12-27): problem input contract §8.1, §9 and items 17–18; output contract §5c, §6. The boron schedule is a
  change against the steady state, so that it also follows a critical boron search.
- *Freeze-time prototype* (`build/interim/kin.py`, C31-20 near critical, six delayed groups, 20 to 640 steps against Radau at 1e-11). Ramp of 1.2 $ in 0.1 s, power × 106 at
  0.12 s: θ = ½ order 1.99 to 2.20, with the transform 2.03 to 2.35 and 7 to 9 times more accurate at the same step; θ = 1 order 1.03. Ramp of 0.56 $
  in 0.5 s: order 2.0 to 2.2 with θ = ½. Jumps of 0.5 $ and −3 $: order 0.96 to 1.0 with θ = 1; with θ = ½ between 1 and 1.8, since 20 to 640 steps do not
  resolve the prompt response (Λ/β = 2.4 ms). The limits of the transform (1, and a step ratio of 2) did not act on the ramps.

**State.** Done 2026-12-27; every §5 row of 3.1 passes, both reviewers approve. Six steady BEAVRS problems are bit-identical with the engine before the milestone (`2b3d241`). The second core runs a transient from its critical
boron search from input file to output file (0.12 s for 20 steps).
- *Contract changes while building* (text of problem input §8.1 and §10): an interval holds at most 10⁷ steps; the boron check before the run covers each node's own composition, a rodded
  composition with a shorter boron axis is clamped and counted in the step; a change of 0 is not checked, since the stated boron is checked already.
- *Finding: ringing after a jump.* With 0.1 s steps the second core's power swings by 1 to 3 % from step to step after a jump of the boron, dying out over some ten steps: θ = ½ does not damp a prompt
  response that the steps do not resolve, and one θ = 1 step leaves part of it. Two θ = 1 steps flatten it but double the error at 2 s (0.48 to 0.65 % and 0.16 to 0.83 % at 0.1 s), so TM §11.4 stays. Steps of
  0.01 s bring it below 0.2 % after three steps for a small jump. The step control of 3.6 should shorten the step after a jump; until then the input's step sizes do it.
- *Review* (2026-12-27, two reviewers on `291c0dc`): no blocker. Fixed: a linked bank schedule was dropped without a diagnostic; the growth rate α gives the first guess also without the transform
  (TM §11.2); the first position of a bank is checked whatever the other banks' positions; a stated boron outside its table is reported once; tests for rodded nodes with a delayed-fraction ratio, a jump
  during the transient, the step-ratio limit and more refused inputs. Kept: ψ at a jump is that before it (TM §11.4, first order); a transient also runs when only the adjoint or the mode check failed, and
  the run's status then stays that of the steady state. Proposal 6 decided the same day, built in 3.2.
- *The freeze commit `3cd31e3` does not compile with GCC* (a member without initializer); the following ones do.

**Non-goals.** Nodal kernels in time, feedback, reactivity.
**Acceptance.** §5 rows: precursor weights, infinite-medium ramps, limits of a step, null transient (finite differences), empty groups, schedules, thread count.

### 3.2 Nodal kernels in time

**Builds.** The transient source terms in the transverse leakage of the two-node problems (TM §11.6), the conditional nodal update (TM §11.7),
moving rods with the current rodded fraction (TM §8.1–§8.2).
- *Contract* (frozen 2026-12-27): problem input contract §8.1 (`nodal_update_threshold`, every kernel; the number of updates per step replaced by `nodal_update_tolerance` and `nodal_update_limit` before delivery, see State), item 17; output contract §5c, §6; TM §11.3 (Proposal 6) and §11.7, "Our form".
- *Freeze-time prototype* (`build/interim/slab_proto.py`: the slab of §5 with NEM and TM §11.6, against the reference script). Power at 2 s: +1.4e-3 with 20 cm nodes, +1.7e-4 with 10 cm, +2.7e-5 with 5 cm
  (160 steps); share of region 2 within 4e-5 and 5e-6. Updates inside a step converge about sevenfold each; one per step equals the converged result within 1e-5. With 80 steps, threshold 1e-3: 6 updates instead of 80, power within 3.7e-4;
  5e-3: 9e-4; no update at all: 3.8e-3.
- *LMW source* (`Resources/13751306.pdf`, Risø-R-496, 1985): complete. Geometry Figs. B.6 and B.7, data and rod speeds p. 144, reference power of QUANDRY in Table 5.17, whose deviations in Table 5.18 agree with it. One misprint: rod
  group 2 moves for "7.5 < t < 7.5" s; its path of 120 cm at 3 cm/s (Fig. B.7) gives 7.5 to 47.5 s.

**State.** Done 2026-12-27. Every §5 row of 3.2 passes; the LMW reference frozen first turned out to be a coarse solution, and the Captain approved a better one (§5). Both reviewers approve.
- *A defect of 3.1 corrected.* The balance handed from step to step held the solver's error divided by the step, so that an output time 1e-7 s before the end of a step moved the next power by 1.8 %; now less than 0.1 % (TM §11.4).
- *The freeze's "one update per step" was wrong.* The prototype was one-dimensional. In the small three-dimensional test core one update left the power 2.2 % off after a boron jump and 1.3 % off at the end. The updates of a
  step now repeat until no node's power changes by more than 1e-5, the pass tolerance of §2.1; a step that does not settle within 50 is not accepted. On LMW it makes no difference (1e-4).
- *Review* (2026-12-27, two reviewers on `c69a3ac`): no blocker. Fixed: the transverse leakage of a step took the solver's error as the balance R had (found by the review); a finite-difference transient end to end; the new settings and
  results tested in the output; the LMW comparison with QUANDRY printed by the test; wording of the LMW evidence.
- *Proposal 2:* decided 2026-12-27, the uncorrected mixing stays until milestone 5. Refinement brings LMW within its tolerance at small cost: 2.5 cm layers and 120 steps; that solution and its two refinements take 60 s together on 4 threads.

**Non-goals.** The cusping correction, unless Proposal 2 is decided otherwise.
**Acceptance.** §5 rows: null transient with every kernel, spatial kinetics against a fine mesh, conditional update, LMW.

### 3.3 Reactivity and point kinetics

**Builds.** TM §9.2–§9.3 as edits of a transient: the reactivity of every time level, its parts by cause (rods, boron, coupling corrections;
Doppler, moderator and poisons follow with their feedback in 3.6 and 3.7), the initial operator's own part and the remainder; the
effective delayed fractions, the generation time and the amplitude.
- *When.* With a transient and the setting `adjoint` 1, once the adjoint has converged. They read the solution and change nothing in it.
- *Contract* (frozen 2026-12-28): output contract §5c, `history/reactivity/` and `history/point_kinetics/`. No new setting.
- *Mesh.* Weighted on the solve nodes, with the adjoint flux of the solve nodes.
- *Single causes.* The operator with one knob at its new value and everything else, coupling corrections included, as at the start; for the coupling
  corrections the start's cross sections with the new D̂. Computed anew only when that knob or D̂ has moved.
- *Point kinetics.* The amplitude F of (9.4) obeys the point-kinetics equations exactly with (9.2) and (9.4) of the same flux, whatever the shape does,
  because they are the kinetics equations weighted with φ*₀ and summed. In the discrete form this holds step by step for the theta method without the
  exponential transform when the decay constants are the same everywhere and neither β_k nor 1/v of a node changes. The test therefore solves the point equations with the engine's own
  steps on a core with moving rods and a boron jump. The point solver stands in the test, not in `tools/references/` (changed at the freeze: it needs the engine's levels, not a file).

**The partly negative adjoint: cause found, 2026-12-28** (`build/interim/adj.py`; BEAVRS, uniform state, interim library).

| Nodes per assembly | Negative entries | Smallest over largest | Where |
|---|---|---|---|
| 1 | 1,344 | −6.6e-3 | thermal group, every radial reflector node |
| 2 | 56 | −2.2e-5 | thermal group, top reflector layer |
| 3, 4, 6 | 0 | +1.7e-6, +2.6e-6, +3.4e-6 | — |

Never in a node with fission, never with finite differences (D̂ = 0), the same with NEM and ANM. A thermal neutron travels a few centimetres in the reflector, a node is
21.5 cm wide: the coupling correction at its face exceeds the diffusion coupling (up to 2.6 times), so one entry of the transposed matrix has the
wrong sign (TM §4.7, fundamental-mode check). It fades as the nodes shrink. Remedy: Proposal 3, the Captain's.
What it does to the edits (`build/interim/adjmesh.py`, interim library, hybrid kernel, uniform state, ten steps of 0.1 s; values in pcm at the end, a code-path exercise):

| Nodes per assembly | Smallest over largest | 10 ppm of boron out: ρ | Bank D from 228 to 200 steps: ρ | Λ (µs) | β_eff |
|---|---|---|---|---|---|
| 1 | −6.6e-3 | +132.24 | −15.672 | 26.88 | 677.37 |
| 2 | −2.2e-5 | +132.66 | −15.655 | 27.22 | 677.42 |
| 3 | +1.7e-6 | +132.80 | −15.663 | 27.30 | 677.43 |
| 4 | +2.6e-6 | +132.85 | −15.670 | 27.34 | 677.43 |

The edits move smoothly with the mesh, 0.1 % in ρ and 0.3 % in Λ from 2 to 3 nodes, with no step where the negative entries vanish. ρ_NULL stays below 2e-6 pcm on every mesh: a partly
negative adjoint is still the exact adjoint of its operator. The first form of the proposal, a bound of −1e-3 with an inference behind it, was refuted in review.
**State, 2026-12-28.** Built on `milestone-3.3`. Point kinetics gives the amplitude within 3e-13 (limit 1e-8) with every kernel on 1 × 1 and 2 × 2 nodes; static reactivity 5.0e-4 at 7 pcm and 5.0e-5 at 0.7 pcm
(limit 1e-3, falling in proportion); one cause alone leaves nothing, rods and boron together 0.12 % of the total (limit 1 %). One reviewer approved the build with four notes, all corrected; a flux that an unstable
transient leaves no longer stops the program in the edits. Proposal 3 accepted and built 2026-12-28 (TM §4.7). The BEAVRS uniform state now ends valid: 1,344 negative entries, none in a node with fission, smallest −6.6e-3 of the largest. **Closed 2026-12-28**, gate on `cab135e`.
**Acceptance.** §5 rows: point-kinetics equivalence, static reactivity, the split's remainder; the BEAVRS adjoint positive, or a decision of the Captain.

### 3.4 Fuel rod in time and decay heat

**Builds.** The two models as functions of one rod and one node; the coupled step that uses them is 3.6.
- *Rod* (`src/nts/th/`). One theta step of TM §14.5 on the steady rod's mesh and conductances, with the heat capacities of TM §14.7: UO₂ by MATPRO-11
  Eq. (A-1.1), Zircaloy by Kolev §17.5.1.1 (Kelly). Heat is stored as the enthalpy difference of each ring over the step, so that the step conserves energy
  with real heat capacities too [OURS]. The gas gap's conductance follows from the gap's own temperatures, since in time the heat crossing it is not the rod's power.
- *Decay heat* (`src/nts/couple/`). Equilibrium, step (12.3), thermal power (12.1) and step-mean heat (18.1) of a node, for any number of groups.
- *Contract* (frozen 2026-12-28): TM §14.5 and §14.7 as changed at the freeze; no input or output member before 3.6, where a library without decay-heat data runs with decay
  heat off and says so. The group fractions of a node are those of its composition at the start and stay fixed, so that no stored energy appears or vanishes as the state moves.
- *Sources checked.* Kolev prints the UO₂ Einstein temperature as 535.825 K; MATPRO-11 has 535.285 K in Table A-1.I and in its listing, which is used. The Zircaloy form agrees with
  MATPRO-11's table within its standard error of 10 J/(kg K) from 300 to 1090 K at 6,550 kg/m³.
**Acceptance.** §5 rows: lumped rod, rod step refinement, rod energy, decay heat, energy after shutdown, decay-heat curve.
**State, 2026-12-28.** Built on `milestone-3.4`; freeze and build share the commit `0414c27`, so the history does not show the freeze by itself. Review found the energy balance broken for steps that change a ring by less
than 0.1 K; corrected with Simpson's rule and tested. For 3.6: one rod step allocates its work arrays, and with θ < 1 repeats the start's conductances in every pass.
Moved from 3.4 to 3.6 at the freeze, accepted by the Captain 2026-12-28: "a library without decay-heat data runs with decay heat off, and says so". *Caveat:* 3.4 closed without it, and such a run gives too little power after a scram, so the output must say so, not only the terminal; nothing in 3.4 reads the library's decay data.

### 3.5 Coolant channels in time

**Builds.** TM §15.5: implicit donor-cell mass and energy balances, the flow's inertia in the pressure drop, the flow split over channels in every step;
the bypass channel. In `src/nts/th/`: one channel over one step, and all channels over one step; the coupled step that uses them is 3.6.
**Settled at the freeze, 2026-12-28.** The transient's equations have the steady state of TM §15.4 as their own: the enthalpy that leaves a cell is its mean enthalpy plus
half of its heat rise (TM Eq. (15.11a)). This takes the place of the recommendation above it until then, a second steady solve as the start, and leaves no difference between
the two steady states to report. Without heat it is the donor-cell scheme as approved. It is first order in the cell for a moving front, second order for the steady
profile. Each cell is one linear equation, without the Newton iteration that TM §15.5 named. No input or output member before 3.6.
*Limits:* upward flow only, as in the steady channel (`flow_reversal` otherwise); a wall colder than the coolant gives heat back by the convective law alone.
**Acceptance.** §5 rows: channel null transient, enthalpy front, channel mass and energy, inertia, identical channels.
**State, 2026-12-28.** Built on `milestone-3.5`; every §5 row met on its first run, two of them as changed or added after the freeze (see the rows). For 3.6: one channel cell takes about 40 µs, nearly all in the water properties, and a step solves every channel about seven times
(two evaluations per iteration of the flow split); a BEAVRS step would take some 2 s of one core's time, to be measured and reduced there.

### 3.6 Coupled transients

**Builds.** The step of TM §18.3 with every pass restarted from the step's start; the PARCS sequence as an option; the step control of TM §18.5 (Proposal 4);
the energy account of every step; a library without decay-heat data runs with decay heat off, and says so (from 3.4).
**Contract, frozen 2026-12-28** (TM §18.3, §18.5; problem input contract §8.1; output contract §5c), after a prototype of the pass order.
- *Structure.* The time loop of `solve_transient` stays the only one. A step asks a feedback object for the node states at its end, given the power at both ends; without feedback the states are the
  stated ones and nothing changes, bit for bit. The object keeps the committed thermal state and a proposed one; a pass always starts from the committed one, and only an accepted step commits.
- *One pass.* Step-mean heat of every heated node from (18.1); each rod over the step, fully implicit, with the coolant of the last pass; each channel over the step with the wall heat its rods released and the
  direct heat; node states from the new cells and Doppler temperatures; cross sections, with the neighbour correction's states held; the kinetics step with its nodal updates; new powers. The rods come first because
  the coolant changes slowly within a step and the wall heat is what the channel needs. The step ends when node power, T_D and ρ_m change by at most the tolerance from one pass to the next.
- *Decay heat.* The energy fractions α_i of a node are those of its unrodded composition at its steady state, held through the transient [OURS]: they hardly depend on the state, and the steady state stays in equilibrium.
- *Fixed in 3.6.* Core flow, inlet temperature and system pressure stay those of the steady state; their schedules come with the loop (milestone 4). Xenon stays frozen (3.7).
- *Step control.* A step between two time levels is cut in halves, never moved off the levels; a rejected step leaves no trace in the committed state.
- *Failure.* A step whose sub-solve fails ends the transient as one that does not converge: the steps before it are written, with the message.

**Changed after the freeze** (2026-12-28, while it was built): (a) an accepted step is advanced once more, rods and coolant, with its final powers before it is committed; else the energy account is off by the pass
tolerance. (b) The Doppler and moderator parts of the reactivity, promised in 3.3 for this sub-milestone and forgotten in the freeze. (c) With the step control, a step that converged is accepted after the last halving
even if it changes the power by more than the limit: a jump of a rod does so at any step size. With the control a failed sub-solve halves the step too, and ends the transient only after the last halving.
(d) After the review of `b6c4b4e`: `coupled_pass_limit` at least 2, since a first pass has none to compare with; the decay-heat data are asked of the compositions the map holds at heated nodes, no more and no less; the change of power
of a step is relative to its own start, so that a rise from low power is cut too. (e) §5 row of the step refinement: the rod withdrawal runs on the second core as frozen, a boron ramp on the verification core beside it; the steps halve four times from
0.05 s and all three observed orders are judged; from 0.2 or 0.1 s the first ones are irregular; nodal updates in every step, for the reason below. The PARCS row runs with the boron ramp.

**Prototype, 2026-12-28** (`build/interim/coupled36.py`, `coupled36ramp.py`, `null1000.py`; unreviewed; no decay heat): BEAVRS at full power on the interim library, xenon held, one node per assembly, so no result about BEAVRS.
Null transient, 1,000 steps of 0.05 s: core power within 9e-13. Boron +20 ppm in 1 s, power at 4 s 0.795 of the start; pass tolerance 1e-6; against steps of 0.0125 s:

| Step (s) | Power at 4 s | Passes, mean and most | Time per step, 16 threads |
|---|---|---|---|
| 0.05 | −0.056 % | 4.0, 5 | 0.34 s |
| 0.1 | −0.132 % | 4.4, 5 | 0.42 s |
| 0.2 | −0.357 % | 4.8, 5 | 0.47 s |
| 0.5 | −0.827 % | 5.6, 7 | 0.66 s |

First order in the step. With steps of 0.1 s the pass tolerances 1e-3, 1e-4 and 1e-8 differ from 1e-6 by 1.4e-4, 8.7e-6 and 2.6e-8 in power, with 2.0, 2.9 and 7.2 passes: 1e-4 is the default.
**Closed 2026-12-28**, gate on `54423a7`. Two reviewers: the interface one did not approve `b6c4b4e` (three blockers: decay-heat data asked of the wrong sets, both ways; a refinement row not run as frozen), both approve `54423a7`. Left for 3.7: a scram
with rods in the core, so that a test tells the unrodded composition's decay fractions from the rodded one's. `TsUpdate` and `TsCommit` stay partial until 3.7 (poisons), `TsSetKnobs` and `TsAdvanceThermal` until milestone 4 (pump, loop).

**Built 2026-12-28 on `milestone-3.6`.** All with invented decay-heat groups on the two small cores; steady states and steps converged to 1e-9 or tighter.

| Row | Limit | Found |
|---|---|---|
| Null transient, 1,000 steps | 1e-9 | node power 6e-14 and 1.1e-11; T_D and ρ_m 6e-12 and 2.2e-11 (verification core, second core) |
| Order in the step, 0.05 s halved four times | 1 ± 0.2, all three | rods on the second core 1.03, 1.06, 1.02; boron on the verification core 0.96, 1.05, 1.02 |
| Energy of each step, and over the run | 1e-9 | 8e-14, 2e-14; on BEAVRS 5e-10 with the rods' default tolerance |
| PARCS sequence against the converged one | order 1 | 1.005; −0.11 % at steps of 0.1 s |
| Repeated step; 1 to 8 threads | bit-identical | bit-identical |
| Scram, power at 1,000 s | decay heat alone, 1e-4 relative | 0.0125883 of the start's power, 0.0125883 from the closed form with every node's own fractions |
| Without feedback, three transients of the second core | bit-identical | bit-identical with `187bce9` |

The order is seen only with nodal updates in every step (`nodal_update_threshold` 0): with the default threshold the steps that update change with the step size, which moves the power by about 1e-4.
Found while it was built: the decay-heat groups store so much energy that a difference of totals loses a step's change to round-off, now summed from the changes; the nodal updates of all but the last pass were not counted, so their
reactivity stood in the remainder (46 pcm of 25 total on the second core, now 0.09).
**Cost.** The channels no longer need measures before the build: a step costs less than a second. Starting the flow split from the last pass's flows stays open for a measurement.
**Acceptance.** §5 rows: coupled null transient, step refinement, energy, PARCS sequence, repeated step; without feedback every transient of 3.1 to 3.3 bit-identical; the second core with a rod withdrawal
and a boron ramp; a scram from power with decay heat to 1,000 s; a library without decay-heat data runs with it off, and both the output and the terminal say so.

### 3.7 Xenon and samarium in time

**Builds.** TM §10.3 (D3) inside the coupled pass; the options frozen and transient (TM §10.5).
**Long steps.** Steps of minutes to hours, with the neutronics nearly steady in each. Shown at the freeze by a prototype: that θ = 1 and the transform off are right there.
**Acceptance.** §5 rows: one-step closed form, shutdown peak, equilibrium from zero, very long steps.

**Contract, frozen 2026-12-29** (TM §10.3, §18.3; input contract §7, §8.1; output contract §5c, §6; a prototype first, `build/interim/long37.py`).
- *Option.* `transient/xenon_samarium`: `frozen` (default; what else changes for earlier inputs stands under Changed after the freeze) or `transient`. `transient` starts from the equilibrium of the steady state, or with `input` from four stated densities; the iodine and promethium densities are new inputs.
- *In a pass.* The four densities follow (10.5)–(10.8) from the committed ones with the rates (1 − θ) r_start + θ r_end, r_end from the flux and cross sections of the pass before; the change of N_Xe joins the pass test. Accepted: once more with the final rates, then
  committed. Without thermal feedback a step is then iterated the same way.
- *Passes in long steps.* Handing the new powers straight on diverges from steps of about 10 s: the core is nearly critical, and its power has a pole in the power it was given. The core power comes from the line of 1/B over the last two passes, the shape is relaxed by
  Aitken's rule. A step whose core power is not positive cannot be accepted (before, one was).
- *θ.* The heat of a step follows its θ like the neutronics: mean (1 − θ) P_start + θ P_end; for θ = 1/2 this is (18.1) as before, so steps after a jump and every input with another θ change. `theta` may be given per interval of `step_end_time`: 1/2 for seconds, 1 for minutes and longer.
- *Low power.* A core shut down for days would pass the smallest number a computer holds. A real one stays at the level its neutron source keeps. When the core power falls below 1e-12 of the steady state's, the whole neutronic state is scaled up to that level, and the steps where it happens are counted.
- *Output.* Mean densities over the nodes with fission in every entry of the history, the four fields at the field times, the part of the reactivity from xenon and samarium.
- *Tests.* The §5 rows; the null transient with moving poisons; a scram with rods in the core at the start (left from 3.6); a step of 3,600 s with feedback.

**Changed after the freeze, 2026-12-29, while it was built.** (a) *Passes in long steps.* The line of 1/B with a relaxed shape failed as soon as xenon moved: near the pole a change of the shape alone throws the power. Replaced by a solve at the power tried, with a multiplier of
the fission source near 1 as what is left to bring to 1, and Anderson's method (TM §18.3). (b) The acceptance of a long step: |μ − 1| ≤ 1e-8 and the change of the powers tried, not of those found; the latter would ask for a reactivity to 2e-10. (c) The poison rates of a pass belong to the powers
tried. (d) Steps with θ = 1 take the fission source linear in time: after a fall by thousands the parabola of (11.5) goes below 0. (e) The prediction of the powers never falls below a tenth and is left out in a step more than `transform_step_ratio_limit` longer than the last. (f) §5 rows added: a shutdown in
the core, hour-long steps against the steady solver. (h) Earlier inputs: with θ = 1 the fission source is linear in every step; with feedback and θ ≠ 1/2 the heat follows θ; with feedback the powers move within the pass tolerance, since the passes are searched otherwise. θ = 1/2 without feedback and with xenon frozen: bit for bit as before.
(g) A test of 3.6 provoked a negative power to see a message; that no longer happens, another change does it now.

**A core whose power nobody holds can be unstable with xenon** (2026-12-29). BEAVRS at full power, no change of any knob, xenon moving: the core power swings, 13-fold more every 18 h, 0.14 per hour. Less power means more xenon. Not a fault of the time integration: a one-point iodine-xenon model with the
engine's burnout rate and power coefficient grows alike (0.13 to 0.21 per hour). *Literature:* Oka §6.3.1 (the one-point reactor "may become unstable in some cases", slowly enough for the operator); a modal model of Ringhals (3,293 MW, 920 full-power hours, SIMULATE-5 data, free power;
Chalmers 554246) puts the total-power mode at the edge, −0.001 per hour, period 31 to 39 h, unstable with somewhat less feedback. Westinghouse safety reports call the total power inherently stable for the negative power coefficient; there other systems hold it. *Open:* whether +0.14 per hour is right for a fresh
core, whose moderator feedback is weaker. The size hangs on the power coefficient and on the fixed inlet temperature. No number for BEAVRS until then. A plant holds the power with boron and rods, the engine cannot yet: proposed to the Captain, her answer 2026-12-29: literature first (`Planning/PAPER_WISHLIST.md`). *Read the same day:* Kastin et al. 2019 find the uniform mode, the total power, the fastest growing one, and the power feedback decisive. KOMODO holds the power as we would: power and rods given over time, the critical boron found in every step. **Proposal 7:** a transient with a given power over time, whose boron is found
in every long step from the multiplier of TM §18.3 (what the core lacks to be critical at that power), reported as a history. Needs no new physics. Awaits the Captain.

**Prototype, 2026-12-29** (BEAVRS at full power, xenon frozen, +1 ppm boron over the first step, unreviewed): core power over the start after 1, 2, … steps:

| Step (s) | θ = 1 | Most passes | θ = 1/2 |
|---|---|---|---|
| 60 | 0.99110, 0.99094, 0.99104, 0.99103 | 14 | 0.98336, 0.99597, 0.98802, 0.99287 |
| 3,600 | 0.99103, 0.99102, 0.99102, 0.99102 | 24 | 0.98205, 0.99990, 0.98216, 0.99973 |

θ = 1/2 rings by 2 % without end in long steps, and converges doing so. The transform makes no difference there and stays on by default. Pass tolerance 1e-5, no decay heat.

**Closed 2026-12-29**, gate on `ebd1837`. One reviewer: not approved at `5c68ef0` (one blocker: earlier inputs with θ ≠ 1/2 change, unsaid in the documents), approved after the correction. Left open: the power held in time by boron (above).

### 3.7b Power held by boron

Proposal 7, accepted by the Captain 2026-12-29: "build it the KOMODO way", with a switch that is on by default.

**Contract, frozen 2026-12-29** (TM §18.7; input contract §8.1, §9; output contract §5c).
- *Switch.* `transient/power_control`: `boron` or `none`. Default `boron` with moving xenon, `none` with frozen: a rod ejection must not hold its power. `none` is the transient as before.
- *Held.* The power follows the new schedule `power`, relative to the steady state, 1 without one. At every time level the core is critical, at the eigenvalue of the start: a coupled steady solve with the critical boron search, the rods at their positions, and xenon, samarium and their parents after the exact step (10.5)–(10.8) with the rates
  (1 − θ) r_start + θ r_end of the state being solved. Neutron kinetics, precursors and decay heat play no part. Power 0 is 1e-12 of the steady state.
- *Refused.* A boron schedule with the power held; a power schedule without it.
- *Output.* The history of the ordinary transient, `boron_change` being the found one; new for both kinds: the axial offset. No reactivity edits with the power held.
- *Added after the review, 2026-12-29:* the boron must be a scalar inside the library's range, as for the search; `decay_heat` 1 and `step_control` 1 are refused with the power held; a failed level says why.
- *Failure.* A level that does not converge, a search at the end of the boron range included, ends the transient with the levels before it.

**Acceptance.** §5 rows below. The switch off gives the results of 3.7 bit for bit.

**Results, 2026-12-29** (verification core; tolerances of the contract). *Steady:* 6e-10 ppm, power distribution 2e-11, over 10 h with feedback; without it 3e-10 ppm, 1e-11. *Half power for 160 days against the steady solver:* boron 4e-5 ppm of a change of 80.5, xenon 1e-8, samarium 3e-6.
*Step refinement:* order 1.79 and 1.89. *Free core with the boron found:* power within 1.8e-4.
*BEAVRS, first look, no verified numbers* (2.8 is open; steps of 1 h, θ 1/2; free runs 0.25 h, θ 1): undisturbed, the core holds its boron over 24 h within 0.01 ppm. 24 h at half power and back swings the boron between −26 and +59 ppm and the axial offset between −47 and +50 %, with no rods moved. Free, 5 ppm more boron over one hour shuts the core down within 6 h;
5 ppm less takes it to 120 % power after 6 h and then shuts it down within 16 to 20 h.

**Closed 2026-12-29**, gate on `6104f47`. For the Captain: two acceptance rows (§5) were changed after the freeze, in their conditions and not in their tolerances: 160 days instead of 60, and steps of 1 to 0.125 h over 16 h instead of 2 to 0.25 h over 20 h.

### 3.8 Benchmarks and milestone gate

**Builds.** The NEACRP input and comparison; the reference transient (Proposal 5); the rest of the history output.
**Acceptance.** §5 and §6.

**Contract, frozen 2026-12-29, before any engine result.**
- *Data.* All of the PWR part of NEACRP-L-335 (Rev. 1): the addendum's rod data (Tables 2.5.1 and 2.5.2), Tables 2.1 to 2.8, the maps of Figures 2.1 to 2.5 and 3.1 to 3.6. The tables are pictures in the scan: typed in, then compared with KOMODO's input files (MIT licence), which hold the same numbers but for the fission cross sections.
- *Cross sections.* The specification's sum is linear in boron, density, moderator temperature and √T_D; so is the library's interpolation (TM §7.2) between two points per axis. Only D = 1/(3 Σ_tr) is not: its axes get points until the table is within 1e-4 of the formula at the middle of every cell.
- *Materials.* A fuel conductivity model `neacrp` with its heat capacity (TM §14.7), from the specification's §2.7. Its Zircaloy conductivity is MATPRO's, which the engine has; its heat capacity is within 1.1 % of the engine's (Kelly) up to 900 K, which is kept. The dishing of 1.248 % lowers the pellet density.
- *Model.* Doppler weight 0.3 (the specification's α = 0.7 is the weight of the surface), 1.9 % direct heat, gap 10⁴ W/(m² K), equal flow per channel, no bypass, zero flux outside the reflector, physical delayed fractions in six of the eight groups, IAPWS-IF97 water, the whole core in every case (the octant cases too).
- *Runs.* The critical boron search at the start; the rod out in 0.1 s; 5 s. Mesh and steps refined until neither halving the nodes, across and along, nor halving the steps moves a judged number by more than a quarter of its tolerance; where that costs too much, the size of the last change is stated with the result.
- *Added 2026-12-29, after a first result:* the ejected worth is 1/k before less 1/k after at the start's boron and constant power, the temperatures settled. The report does not define it, and the original of the refined solution was not obtained: that this is its reading is an [INFERENCE]. Read with the temperatures held, the full-power worths came out as 54, 37 and 52 pcm against 92, 99 and 79; but the reference's own powers contradict that reading: 92 pcm at once would give a peak near 114 %, not 108, and B2 has the larger worth with the smaller peak. Tolerance unchanged.
- *Not our choice.* A tip inside a node is mixed without correction (Proposal 2).

**Reference transient (P8), contract, frozen 2026-12-29.** BEAVRS from hot zero power (25 MW, critical boron, the other banks out), 2 × 2 nodes, hybrid kernel, feedback; bank D withdrawn from step 120 to 132 in 10 s, 72 steps per minute [OURS: the usual upper limit of rod speed in Westinghouse plants]; steps of 0.1 s, effective delayed fractions, decay heat as the library gives it, no moving xenon. `python3 -m tools.inputs.beavrs_core --reference-transient`. *Acceptance:* every step converges; the energy defect of a step stays below 1e-6; half the step moves the power at 10 s by less than 1 %. Its run time is recorded at every milestone gate from here on. It exercises the code; no result of it is a statement about BEAVRS before 2.8 closes.
*Result, 2026-12-29:* 100 steps, all converged, two passes at most; power 25.0 to 31.2 MW; largest energy defect 3e-10; half the step moves the power at 10 s by 2e-5. 36 s with 16 threads beside other work; the recorded run time is that of the gate, on a quiet machine.

**First results, 2026-12-29** (`python3 -m tools.comparisons.neacrp`, 2 × 2 nodes, layers of at most 10 cm, steps of 5 ms, 50 ms after 1 s; every run converged; not yet reviewed): of 39 judged numbers 35 pass. Critical boron within 3.3 ppm (zero power 0.2), worths within 4.8 pcm.

| Case | Peak power (%), reference | Its time (s), reference | Power at 5 s (%), reference |
|---|---|---|---|
| A1 | 129.9, 117.9 | 0.545, 0.560 | 20.1, 19.6 |
| A2 | 108.3, 108.0 | listed | **103.63, 103.5** |
| B1 | 239.4, 244.1 | 0.529, 0.517 | 32.8, 32.0 |
| B2 | **106.61, 106.3** | listed | 104.1, 103.8 |
| C1 | 462.6, 477.3 | 0.274, 0.268 | 15.1, 14.6 |
| C2 | 107.6, 107.1 | listed | **103.24, 103.0** |

Outside, all at full power and by little: power at 5 s of A2 (+0.13, tolerance 0.10) and C2 (+0.24, 0.20), peak of B2 (+0.31, 0.30), centre temperature of A2 (+20.7 K, 19.8). The three limits on power (0.1 to 0.3) are barely above the reference's own rounding of 0.1. **The Captain, 2026-12-29:** these four are accepted as they are; they stay recorded as misses, the tolerances unchanged. Another number that misses after refinement is not covered.
*Refinement*, all six cases against the table above, the change over the tolerance, largest of the 39 judged numbers: layers of 5 cm 0.17, half the steps 0.03, 4 × 4 nodes 0.13; the contract's limit is 0.25. The four that miss: power at 5 s of A2 103.633, with 5 cm layers 103.624, half steps 103.631, 4 × 4 nodes 103.636; of C2 103.240, 103.230, 103.238, 103.239; centre temperature of A2 1712.51 °C, 1712.47, 1712.51, 1712.67;
peak of B2 106.611, 106.567 (inside), 106.612, 106.613. So three are differences of the models or of the unrefined reference, and B2 is on the edge. On the benchmark's own layers of up to 30 cm the peaks of A2 and C2 are 0.3 higher and outside: the smeared tip.
*Review, 2026-12-29:* data, reference numbers, tolerances and fuel model found correct; asked for the refinement of every judged number, one set of defaults (now 10 cm and 5 ms in both tools), both readings of the worth printed, the reasoning marked as an inference, and tests against the specification: done.

**Closed 2026-12-29**, milestone gate on `a20e603`: physics suite 59 of 59, full local CI 14 of 14. The reference transient takes 28.2 s with 16 threads. Milestone 3 is closed with 2.8 open (§6): no BEAVRS transient is validated.

## 4. Contract freeze and status flips

As milestone 2 plan §4. This milestone finishes `XenonSamarium`, `AdjointEdits`, `Kinetics` and `DecayHeat`. Parts stay open in `ControlRods` (cusping, milestone 5),
`CoreThermalHydraulics` and `Closures` (two-phase, milestone 5), `Coupling`, `BalanceChecks` and `KnobSchedule` (loop, milestone 4).
The transient input and output are additive in format version 3 if they can be; otherwise a new version.

## 5. Benchmarks, references and tolerances (proposed)

Verification cases run at the verification tolerances of §2.1. A tolerance marked (freeze) is fixed at its sub-milestone's contract freeze,
from a prototype, before the engine's result is known.

| Case | Sub | Reference | Tolerance | Justification |
|---|---|---|---|---|
| Precursor weights (11.5) | 3.1 | Numerical integration of a parabolic source, unequal steps, x from 1e-8 to 1e3 | 1e-11 relative; the weights' sum within 1e-15 of 1 − κ | TM §19.1 row 3: 3e-12 and 4e-17 |
| Infinite-medium ramps | 3.1 | Stiff integration of the ordinary equations at 1e-11; ramps to 0.56 $ in 0.5 s and 1.2 $ in 0.1 s | θ = ½, with and without the transform: order 2 ± 0.15 from 160 to 640 steps on both ramps; θ = 1: order 1 ± 0.1 on the 1.2 $ ramp; the transform at least 4 times more accurate there at 320 steps | TM §19.1 row 4; the prototype gives 1.98 to 2.13, 1.03 and 8. On the slow ramp θ = 1 shows order 2 at these steps, its first-order part being tiny, so it is not judged |
| A step with a jump | 3.1 | The same, jumps of 0.5 $ and −3 $ | Order ≥ 0.9 from 160 to 640 steps; error ≤ 1e-3 at 640 steps | Frozen 2026-12-27: the prototype gives 0.96 and more, and at most 2.7e-4. Order 2 needs steps below the prompt response (TM §11.4). The order is judged for the combinations the prototype ran: θ = ½ with and without the transform, θ = 1 without. Measured afterwards: θ = 1 with the transform has order 0.79 on the upward jump (0.95 from 1,280 to 5,120 steps) and an error of 2.7e-4 at 640, so it is held to the error only |
| Limits of a step | 3.1 | One step of 1e5 s with θ = 1 and nothing changed keeps the steady flux | 1e-7 relative per node flux | Frozen 2026-12-27: the system tends to the singular steady one as 1/Δt, so round-off and the start's residual grow by about β/(β−ω) = λΔt, 1e3 to 1e5. Run at a step residual of 1e-10: relative to a source 1e5 times smaller than the cancelling terms, 1e-12 is below round-off |
| Null transient, stated states | 3.1, 3.2 | The initial state after 1,000 steps, every kernel | 1e-8 relative in power | The residual of the start, 1e-12, over 1,000 steps, with a factor 10 [INFERENCE] |
| Empty groups | 3.1 | Six groups in eight places against the same data with the empty places moved | Bit-identical | Nothing is added for an empty group |
| Schedules | 3.1 | Values at, between and beside the points of a table by hand; every kink a time level | Exact | Arithmetic |
| Thread count | 3.1, 3.6 | 1, 2, 4 and 8 threads | Bit-identical | Coding standards §6 |
| Steady inputs unchanged | each | The engine at the milestone's start | Bit-identical but for new datasets | §2 |
| Spatial kinetics | 3.2 | A slab of 200 cm, zero flux at its ends, the thermal absorption of one half falling in 0.5 s: `tools/references/slab_kinetics.py`, finite differences extrapolated to zero cell width, integrated by Radau at 1e-9 | NEM, ANM and hybrid, 160 steps, updates in every step, at 0.25, 0.5, 1 and 2 s: power within 3e-3 and share of region 2 within 1e-4 with 20 cm nodes; 5e-4 and 2e-5 with 10 cm; the power error at 2 s at least 4 times smaller with 10 cm | Frozen 2026-12-27: twice the prototype's error of the nodal method and more; the reference is converged to about 1e-6 |
| Conditional nodal update | 3.2 | The same slab with updates in every step | 1e-3 relative in power at every level with the default threshold of 1e-3, and fewer than a quarter of the updates | Frozen 2026-12-27: the prototype gives 3.7e-4 and 6 of 80 |
| LMW | 3.2 | Risø-R-496 Table 5.17, QUANDRY: average power 150, 167.1, 196.9, 250.3, 201.0, 119.0, 74.1, 56.9 W/cm³ at 0, 5, 10, 20, 30, 40, 50, 60 s; its nodal expansion solution at 20 cm: static k 0.99954 | Power 2 % at every tabled time, on a mesh where halving the axial nodes, and separately the time step, moves it by less than 0.5 %; static k within 50 pcm | Frozen 2026-12-27: the report's own two solutions differ by up to 0.9 %, and neither is converged in the mesh. **Not met: at most 2.45 % above it (256.4 against 250.3 W/cm³ at 20 s), very probably because that solution is on 20 cm layers [INFERENCE: the report does not give its mesh; the engine on 20 cm layers is within 1.2 % of it, and Bandini reports like errors of Smith's solutions on 20 cm].** |
| LMW, **approved by the Captain 2026-12-27 in place of the row above** | 3.2 | B. R. Bandini, thesis, Pennsylvania State University 1990: his nodal solutions on 20, 10 and 5 cm layers (Tables 5.9, 5.10); in them a fine-mesh CUBBOX solution run by K. S. Smith; Smith's static k with four nodes per assembly on 20 cm layers, 10 cm in the reflectors, 0.99966 (Table 4.14); Bandini's 5 cm solution keeps 10 cm layers in the reflectors | Power 1 % at every tabled time on the same layers in the fuel; 2 % against the fine mesh, on layers where halving layers or steps moves it by less than 0.5 %; static k 10 pcm | Run at a nodal update tolerance of 1e-5, the default, not 1e-10: it moves the power by about 1e-4 at most, and 1e-10 takes several times as long. Set after the engine's results were known: at most 0.51 %, 1.98 % (at 30 s), 0.05 % and 0.4 pcm. The 2 % is the frozen limit, unchanged; 1 % is what two codes of the report differed by |
| Point-kinetics equivalence | 3.3 | A small core with two fuels, reflector, moving rods and a boron jump, finite differences, NEM, ANM and hybrid, 1 and 2 nodes per assembly, against point kinetics with (9.2) and (9.4) of every level, solved with the same steps | 1e-8 relative in the amplitude at every level | Frozen 2026-12-28, before the engine's result: the same equations, weighted and summed (§3 3.3), so only the solves' residual of 1e-12 and round-off are left, over about 20 steps. Was: a spatially uniform core, against power |
| Static reactivity | 3.3 | (9.2) for a small uniform change of absorption against the change of 1/k: the small core, Σ_a2 of one fuel, initial flux and adjoint, coupling corrections kept | 1e-3 relative at 10 pcm; at least 5 times smaller at 1 pcm | First-order perturbation; frozen 2026-12-28. Finite differences, where the operator is the whole model: a nodal update would change D̂ as well |
| Split by cause | 3.3 | The sum of parts against ρ | The remainder reported; below 1e-12 when one cause alone changes, coupling corrections beside it included; below 1 % of the total with rods and boron together | (9.3); D̂ adds to the operator without a cross term. The 1 % frozen 2026-12-28; judged with a boron change of the rods' sign, since parts that cancel leave no total to compare with |
| Lumped rod | 3.4 | A rod with a very high conductivity: the exponential of a single heat capacity | Order 1 and 2 ± 0.1 in the step for θ = 1 and ½, 20 to 80 steps over two time constants | Closed form; the steps named at the freeze, 2026-12-28 |
| Rod heat capacities | 3.4 | `tools/references/fuel_rod_transient.py`: the correlations written anew, their enthalpies by quadrature; MATPRO-11's Zircaloy table | 1e-12 relative for the heat capacity, 1e-9 for enthalpy differences; within 10 J/(kg K) of the table | Added at the freeze. The table's limit is MATPRO's own standard error below 1090 K, **set after the result**: the 2 % first written had not been computed, and the difference at 300 K is 7.5 J/(kg K), 2.7 % |
| Rod, long step | 3.4 | The steady rod at the new power, one step of 1e12 s, θ = 1, gas gap | 1e-6 K in every ring | Added at the freeze: the storage term is then below 1e-7 K |
| Rod step refinement | 3.4 | A BEAVRS rod, power step, against 1/16 of the step | Order 1 ± 0.1 for θ = 1 | TM §14.5 |
| Rod energy | 3.4 | Heat in − heat out − change of stored heat | 1e-10 relative, with constant and with real heat capacities, θ = 1 and ½ | A sum that telescopes; with the enthalpy form also for real ones (changed at the freeze, 2026-12-28; was reported only). Run at a temperature tolerance of 1e-9 K, with steps that change the rings by more and by less than 0.1 K |
| Decay heat, one step | 3.4 | (12.3) against numerical integration with linear power | 1e-12 relative | TM §19.1 row 6: 3e-13 |
| Energy after shutdown | 3.4 | The released decay energy against the energy stored at shutdown | 1e-10 relative | (12.1) summed over time |
| Decay-heat curve | 3.4 | Schrock 1979, Table 2, through the engine: 1e13 s of operation, the table's "infinite", then shutdown (the operating time named 2026-12-28, after a first run from equilibrium missed the table by a constant) | 0.1 % | TM §12.3: the constants reproduce it within 0.05 % |
| Channel null transient | 3.5 | The steady start after 1,000 steps of 0.01 s, unequal heated channels with grids, equal pressure drop | 1e-9 relative in enthalpy, density, flow and pressure drop | As above; against the ordinary steady state itself (freeze, 2026-12-28) |
| Enthalpy front | 3.5 | A smooth rise of the inlet enthalpy by 1 kJ/kg in 1 s through an unheated channel, against the same rise delayed by the transit time of the coolant | Mean delay at the outlet within the transit time of one cell of 40; order 1 ± 0.2 from 40 to 160 cells with the step in proportion; no value outside the inlet's range | First-order donor cell; frozen 2026-12-28. The density changes by 2e-3, far below the scheme's error at these cells |
| Channel mass and energy | 3.5 | (15.10) and (15.11) summed over cells, with changing heat, flow, inlet enthalpy and pressure | 1e-12 relative to the flow through the channel | Sums that telescope |
| Inertia | 3.5 | A cold unheated channel whose flow changes in one step: the first term of (15.12) by hand | 1e-9 relative in the difference to the drop at steady flow | Added at the freeze: at uniform density every other term is that of the same flow reached in 1e12 s. Changed after the freeze, before the first run, 2026-12-28. Was: "that of the steady channel"; the steady solve at the new flow has another pressure profile, some 1 kPa, which alone moves the other terms by about 0.1 Pa against a limit of 2e-6 Pa |
| Identical channels | 3.5 | Three equal channels while the core flow falls | Equal flows within 1e-10 relative | Symmetry, at the flow split's tolerance. The acceptance named the case at the freeze without a row; row and tolerance added after it, before the first run, 2026-12-28 |
| Coupled null transient | 3.6 | The converged steady state after 1,000 steps, verification core and second core | 1e-9 relative in power, T_D and ρ_m, from a steady state converged to 1e-9 | Was 1e-7 in the draft; the prototype keeps 9e-13 on BEAVRS |
| Coupled step refinement | 3.6 | Second core, rod withdrawal at power, steps halved four times | Order 1 ± 0.2 | The channels and rods are first order in time |
| Core energy | 3.6 | Fission energy against heat to the coolant and changes of stored decay, fuel and coolant energy, each step and over the run | 1e-9 relative | (18.1) |
| PARCS sequence | 3.6 | The same transient with converged steps | The two approach each other at order 1 as the step falls | The lag is one step (D1) |
| Repeated step | 3.6 | A step rejected and taken again | Bit-identical | §2 |
| Xenon and samarium, one step | 3.7 | Integration of (10.1)–(10.2) at 1e-12 (as built: the matrix exponential in 90-digit arithmetic, `tools/references/poison_step.py`), with the limits a → 0, a → λ | 1e-11 relative | TM §19.1 row 6: 3e-13 |
| Shutdown peak | 3.7 | The time and height of the xenon peak from the two-nuclide solution | Height 1e-6 relative at 100 s steps; the time within one step | Exact between steps when the flux is zero |
| Equilibrium from zero | 3.7 | (10.3) after long constant power | 1e-8 relative | (10.5)–(10.8) tend to it exactly |
| Very long steps | 3.7 | Verification core, +2 ppm, steps of 1 h for 40 h, xenon frozen: the coupled steady solver at the power reached and the new boron must find the eigenvalue of the start | 1e-7 in k; last step within 1e-6 in power | Two solvers; ten times the pass tolerance over the power coefficient. Tolerance set at the freeze of the test, before its first run; the first run missed it by 1.1e-5 with the nodal updates at their default threshold, and meets it with an update in every step |
| Null transient, moving xenon | 3.7 | Verification core, 100 steps of 0.1 s, then 10 of 1 h | 1e-5 relative in power and mean xenon | The steady state's tolerances times the growth of the steps |
| Power held, steady | 3.7b | Verification core, equilibrium xenon, 10 steps of 1 h, nothing changed | boron within 0.01 ppm, power distribution within 1e-6 of the start | The boron test of the search, 1e-3 ppm in the test, with margin |
| Power held, long after a change | 3.7b | Half power for 160 days in steps of 24 h (frozen as 60 days of 12 h; changed 2026-12-29: samarium has a time constant of 16 days, 60 leave 0.2 %): the steady solver at half power with equilibrium xenon | boron 0.05 ppm, mean xenon 1e-5, mean samarium 1e-4 | Two paths to one state; samarium needs weeks |
| Power held, step refinement | 3.7b | Half power for 10 h, then back for 6 h: steps of 1, 0.5, 0.25, 0.125 h, mean xenon at the end (frozen as 2 to 0.25 h over 20 h; changed 2026-12-29: the error passes through zero near 20 h, and steps of 2 h are too coarse for an order) | Order 2 ± 0.3 with θ = 1/2 | KOMODO's own check of the same scheme gives a factor of 4 |
| Power held against the free transient | 3.7b | The boron history of a held run given to a free one as schedule, small core, 5 h | power within 1e-3 of the held one | Quasi-steady against kinetics; the difference is that of the precursors [INFERENCE] |
| Shutdown in the core | 3.7 | From 600 s on, the chain at zero flux from the core's mean densities, 72 h | 1e-6 relative in mean xenon and samarium | The fission left is all that differs |
| NEACRP, steady state | 3.8 | The refined PANTHER solution (Knight and Bryce 1997), as quoted in the RESTA-3D paper (Cui 2025, Table 3; the original not obtained). Critical boron 561.20, 1156.63, 1247.98, 1183.83, 1128.29, 1156.63 ppm and ejected worth 824.3, 91.6, 826.2, 99.5, 949.1, 79.2 pcm in A1, A2, B1, B2, C1, C2 | 5 ppm; 6 pcm | KOMODO is within 0.8 ppm of it, NODAL3 on its finest mesh within 5 ppm; RESTA-3D within 5.4 pcm. The report of 1993 gives boron 4 to 7 ppm higher, on a coarser mesh: listed, not judged |
| NEACRP, transient | 3.8 | The reference of the NEA report NSC/DOC(93)25, Table 3.2, in the same order. Peak power 117.9, 108.0, 244.1, 106.3, 477.3, 107.1 %; its time 0.560, 0.517, 0.268 s in A1, B1, C1; power at 5 s 19.6, 103.5, 32.0, 103.8, 14.6, 103.0 %; core-average Doppler temperature at 5 s 324.3, 554.6, 349.9, 552.0, 315.9, 553.5 °C; largest centre temperature at 5 s 673.3, 1691.8, 559.8, 1588.1, 676.1, 1733.5 °C | Peak 33.4, 0.3, 20.0, 0.3, 79.9, 0.6 points of nominal power; time 0.09, 0.02, 0.02 s; power at 5 s 1.2, 0.1, 1.5, 0.3, 0.9, 0.2 points; Doppler 3.5, 12.0, 5.6, 12.0, 3.0, 12.1 K; centre 25.6, 19.8, 16.9, 10.9, 34.6, 26.8 K | The largest deviation from it, in the report (Tables 5.5 to 5.10), of the three nodal codes in three dimensions that gave every case: PANBOX, SIMTRAN, PANTHER on its standard mesh; 0.02 s at least for a time. The reference has 2 × 2 nodes and 18 layers and is not converged: NODAL3 finds the peak of A1 at 117 % on that mesh and 133 % on 8 × 8. The time at full power is listed only: the maximum is flat |
| Reference transient run time (P8) | 3.8 | None | Recorded | P8 |

## 6. Gate

As milestone 2 plan §6: one verified snapshot, the whole physics suite, then the full local CI, every §5 case passed or reported as not run with its
reason, every capability run on the second core, reviewers' approval with a gate reviewer, DBC current.

If 2.8 is still open then, milestone 3 can close, since no §5 row rests on BEAVRS; its record says that no BEAVRS transient is
validated. It merges into `main` only after milestone 2.

## 7. Workflow per sub-milestone

As milestone 2 plan §7, on `milestone-3` with branches `milestone-3.<k>`. New physics tests carry the label `physics`.

## 8. Risks

| Risk | Consequence | Mitigation |
|---|---|---|
| The tilt's cause lies in the engine | The shared nodal part changes under milestone 3 | §1.4: fixed in 2.8, merged, physics suite again |
| Rod cusping while a rod moves | False ripples on the power; LMW missed | Axial refinement with its error measured; Proposal 2's alternative |
| The adjoint partly negative | Reactivity edits without meaning on BEAVRS | Proposal 3, before 3.3 builds on it |
| Noise in β_eff | False changes of the delayed source as the state moves | Proposal 1 |
| Coupled passes slow or oscillating near prompt critical | Long or rejected steps | Predictor (TM §18.3 step 3), under-relaxation, step halving; a step not converged is reported, never accepted in silence |
| Steady and transient channels differ in their mesh error | The null transient drifts | 3.5: start from the transient's own steady state |
| A benchmark source is incomplete | The row is not run | Named in §1.3 and read before the sub-milestone starts; never filled from memory |
| Long run times: thousands of steps | Slow tests | Small cores for code tests; time per step measured from 3.2 on |

## 9. Changes

| Date | Change |
|---|---|
| 2026-12-27 | First draft; approved by the Captain the same day, with the download of the benchmark documents |
