# Current Project State

Where the project stands: milestones and sub-milestones, every prerequisite of
[the project plan](PROJECT_PLAN.md) §5 with its state, and the last gate results. Updated in
the commit that changes any of them. Terms: [DEFINITIONS](DBC/DEFINITIONS.md).
Results beside other codes and the basis of our limits: [CODE_COMPARISONS](CODE_COMPARISONS.md).
Known weaknesses to clean up later: [CLEANUP_LIST](CLEANUP_LIST.md).
What is modelled of the plant outside the core, and what is not: [PLANT_MODEL](DBC/PLANT_MODEL.md).

## 1. Milestones

| Milestone | Branch | State |
|---|---|---|
| 1 Core engine | `milestone-1` | Done 2026-11-30; merged into `main` ([plan](MILESTONE_1/MILESTONE_1_PLAN.md), approved 2026-11-17). Reopened 2026-11-30 for sub-milestones 1.8 and 1.9 and 2026-12-01 for 1.10 (the Captain's decision on N2 of the 1.9 review) and PostM1.10-x1 (her decisions on the period-1 diagnosis), all four done (1.10 and PostM1.10-x1 on 2026-12-01); milestone 2 is next |
| DM1 Single-assembly library | — | **Done 2026-12-29**; its Zenodo record moved to DM3. Started 2026-11-20 ([plan](MILESTONE_DM1/MILESTONE_DM1_PLAN.md), approved 2026-12-01; sub-milestones DM1.1–DM1.7, §1.3). DM1.1 and DM1.2 done 2026-12-06; DM1.3 (library contract version 2 and the lattice library writer) done 2026-12-06: [nodal library contract](../docs/contracts/nodal_library.md) format version 2, the lattice library writer, the engine's reader for both versions; the development library written to `~/Programming/OpenMC_inputs/DM1_devlib/devlib_v2.h5`. DM1.4 (pilot) done 2026-12-15: two runs at production settings under the reproducibility pin, in `~/Programming/OpenMC_inputs/DM1_pilot/`. DM1.5 (production runs and library) started 2026-12-15; runs and libraries in `~/Programming/OpenMC_inputs/DM1_production/`. The sizing campaign (scope 1; ENDF/B-VII.1) ran 186 runs on adama until 2026-11-23 and 128 more on banyan for DM1.1; the development library (scope 3; 17,280 runs at 1e6 active histories with the library tallies) ran on banyan 2026-11-28 to 2026-11-30, copied to the laptop and verified 2026-12-01. Analysis: `dm1_sizing/SIZING_ANALYSIS.md`. Branch grid since 2026-12-06: 1,080 states per composition, 16,200 production runs. Work in `external/BEAVRS_minimal`, directory `dm1_sizing/` |
| DM2 Full-core references | — | **Done 2026-12-29** (gate §3). Started 2026-12-25 on the Captain's word ([plan](MILESTONE_DM2/MILESTONE_DM2_PLAN.md), approved 2026-12-25). DM2.1 (models, campaign, reference writer) built and reviewed 2026-12-25: submodule `889cf9f`, `REFERENCE_MODEL_COMMIT` recorded in `5289e00`; done 2026-12-25 (§3). DM2.2 (runs): all 24 runs done on banyan by 2026-12-28; every check passes but the assembly power's σ (0.49, 0.51 and, with the spacer grids, 0.58 % against 0.3 %), accepted by the Captain 2026-12-29. The spacer grids cost 66 ± 2 pcm and move power inwards, +3.1 ± 0.2 % at the central assembly (DM2 plan §5) |
| DM3 Second production library | — | Scope proposal of 2026-12-26 ([project plan](PROJECT_PLAN.md) §4, P12); the DM2 comparison it waited for is in, scope and size are the Captain's. No engine milestone waits for it |
| 2 Coupled steady state | `milestone-2` | **Closed 2026-12-29** (gate §3). Started 2026-12-01: Start decisions P3, P4, P5 and P8 made (§2). Plan approved 2026-12-01 ([plan](MILESTONE_2/MILESTONE_2_PLAN.md), sub-milestones 2.1–2.8); its Proposals 1–3 stay open, each due at its sub-milestone (§2). 2.1 Water properties done 2026-12-01, 2.2 Coolant channels and closures done 2026-12-06, 2.3 Steady fuel rod done 2026-12-06, 2.4 Coupled steady state done 2026-12-06 (§1.2), the BEAVRS fuel rod data approved and Proposals 4 and 5 adopted (§2); Proposal 3 adopted 2026-12-07 (constant α); 2.5 Rod banks done 2026-12-07 (§1.2); Proposal 2 adopted 2026-12-17: 2.6 and 2.7 proceed on the development library before DM1 closes, only 2.8 waits for DM1 and DM2. 2.6 Critical boron done 2026-12-17 (§1.2). 2.7 Equilibrium xenon and samarium done 2026-12-18 (§1.2) |
| 3 Kinetics | — | The Captain starts it beside the open 2.8, 2026-12-27. [Plan](MILESTONE_3/MILESTONE_3_PLAN.md) approved 2026-12-27; 3.1 and 3.2 done 2026-12-27; 3.3 (reactivity and point kinetics) done 2026-12-28; 3.4 (fuel rod in time, decay heat) done 2026-12-28; 3.5 (coolant channels in time) done 2026-12-28; 3.6 (coupled transients) done 2026-12-28; 3.7 (xenon and samarium in time, long steps), 3.7b (power held by boron) and 3.8 (NEACRP benchmark, reference transient, milestone gate) done 2026-12-29. **Closed 2026-12-29**; merged into `main` with milestone 2 |
| 4 Primary loop | `milestone-4` | **Closed 2026-12-31** (gate §3); merged into `main`. [Plan](MILESTONE_4/MILESTONE_4_PLAN.md) approved by the Captain 2026-12-29, with the Zion data set (§8); sub-milestones 4.1 to 4.8 with 4.4-x1 and 4.6-x1 done 2026-12-29 to 2026-12-31 (§1.2b). Open for her: the pumps run down too slowly against startup tests, 2 of 8 outside 5 % (clean-up list C30) |
| 5 Plant and roundtrip | `milestone-5` | Started 2026-12-31. [Plan](MILESTONE_5/MILESTONE_5_PLAN.md) approved by the Captain the same day; 5.1 done, 5.2 and 5.3 done 2027-01-01, 5.4 done 2027-01-02 |
| 6 Fidelity | — | Not started. Was milestone 5 until 2026-12-31 |
| 7 Polishing | — | Not started. Was milestone 6 until 2026-12-31; ends with version 0.1 |

### 1.1 Milestone 1 sub-milestones

| Sub-milestone | Branch | State |
|---|---|---|
| 1.1 Foundations | `milestone-1.1` | Done 2026-11-17; merged into `milestone-1` |
| 1.2 Library contract and the present library | `milestone-1.2` | Done 2026-11-19; merged into `milestone-1` ([nodal library contract](../docs/contracts/nodal_library.md), format version 1) |
| 1.3 Problem input and cross-section model | `milestone-1.3` | Done 2026-11-19; merged into `milestone-1` ([problem input contract](../docs/contracts/problem_input.md), format version 1) |
| 1.3a Input documents | `milestone-1.3a` | Done 2026-11-20; merged into `milestone-1` ([problem input contract](../docs/contracts/problem_input.md), format version 2) |
| 1.4 CMFD with zero coupling corrections, eigenvalue, output | `milestone-1.4` | Done 2026-11-27; merged into `milestone-1` ([output contract](../docs/contracts/output.md), format version 2) |
| 1.5 Nodal kernels and the interface solve | `milestone-1.5` | Done 2026-11-28; merged into `milestone-1` (output contract format version 2, two datasets added) |
| 1.6 Transverse leakage and the three-dimensional nodal solution | `milestone-1.6` | Done 2026-11-29; merged into `milestone-1` (problem input and output contracts format version 2, one setting and two datasets added) |
| PostM1.6-x1 Parallel processing architecture | `milestone-1.6-x1` | Done 2026-11-30; merged into `milestone-1` (problem input and output contracts format version 2: the inner iteration limit default changed to 5, one dataset added; `urus --threads`) |
| 1.7 Adjoint, BEAVRS on the present library, milestone gate | `milestone-1.7` | Done 2026-11-30; merged into `milestone-1` (output contract format version 2, additive: the adjoint flux, eigenvalue, convergence state and method added; the adjoint setting no longer rejected) |
| 1.8 Parallel local CI | `milestone-1.8` (from `main`) | Done 2026-11-30; merged into `main` (plan §3 1.8): parallel test presets, fixed and declared test thread counts, unique temporary paths, `openmc` required (note N2); local CI 751.3 s instead of 2447.1 s |
| 1.9 Safeguarded eigenvalue iteration | `milestone-1.9` (from `main`) | Done 2026-12-01; merged into `main` (plan §3 1.9, departure D6): safeguarded Wielandt shift (default) and PARCS's rule as `wielandt_shift_rule`; eigenvalue bracket with a bound vector, proven on an M-matrix; positivity continuation; fundamental-mode check; output contract format version 2, additive |
| 1.10 Eigenvalue bracket after a nodal update | `milestone-1.10` (from `main`) | Done 2026-12-01; merged into `main` (plan §3 1.10; amendment of departure D6): under the safeguarded rule the bracket of Eq. (4.11) is taken on the rebuilt matrix right after each nodal update, proven with a bound vector and an estimate otherwise, and shifts the first step after the update; a nodal-update observer report; output contract format version 2, unchanged except the bracket after an outer limit or a positivity stop right after an update |
| PostM1.10-x1 Stop on a non-positive eigenvalue and the short nodal update period | `milestone-1.10-x1` (from `main`) | Done 2026-12-01; merged into `main` (plan §3 PostM1.10-x1): the eigenvalue stop (TM §4.4 [OURS]) replaces the abort under PARCS's rule, with exit status 3 and its own reason; the problem input contract says a short nodal update period can stop the solve not converged; output contract format version 2, additive reasons |

### 1.2 Milestone 2 sub-milestones

| Sub-milestone | Branch | State |
|---|---|---|
| 2.1 Water properties | `milestone-2.1` | Done 2026-12-01, merged into `milestone-2` (plan §3 2.1): IAPWS-IF97 regions 1, 2 and 4 with the backward equations, viscosity and thermal conductivity, the water property envelope; C++ only. Contract amended at review (the (p, h) phase bounds carry the Newton tolerance; p_sat(T) refused above T_sat(16.5 MPa)) |
| 2.2 Coolant channels and closures | `milestone-2.2` | Done 2026-12-06, merged into `milestone-2` (plan §3 2.2): steady single-phase channel with the equilibrium two-phase fallback, flow distribution with bypass, friction, form losses, Dittus–Boelter and Thom with out-of-range counts; C++ only. Contract unchanged at review; the reference flow split stops at a residual of 1e-13 (plan §5, CC-3/F6) |
| 2.3 Steady fuel rod | `milestone-2.3` | Done 2026-12-06, merged into `milestone-2` (plan §3 2.3): equal-area rings, the property iteration, the UO₂ and Zircaloy conductivities with property clamps, constant gap conductance and the gas-gap model; C++ only. Contract amended at review: the gas-gap conductance of every iterate is the gas-gap root, no longer lagged (FR-P1), the root stopping at 1e-10 K or adjacent doubles (FR-P5); unset ring counts, rod count and node height are input errors |
| 2.4 Coupled steady state | `milestone-2.4` | Done 2026-12-06, merged into `milestone-2` (plan §3 2.4): problem input and output contracts format version 3; field exchange, the coupled steady state with every kernel, the convergence test with the Doppler temperature, output version 3 and `urus` exit status 5; verification core and second core within their §5 tolerances, BEAVRS hot zero and hot full power converged on the present library; feedback-off results bit-identical with `5c6d678` |
| 2.5 Rod banks | `milestone-2.5` | Done 2026-12-07, merged into `milestone-2` (plan §3 2.5): rod banks with absorber zones, the rodded fraction, rodded mixing with constant input α (Proposal 3), constant bank positions, `/rods/` output and the cusping note; problem input and output contracts extended (§6a, §9, §5a), TM §8.1–8.2 amended. Contract unchanged at review; second core AIC sweep k non-increasing, uncorrected cusping visible, every run converged |
| 2.6 Critical boron | `milestone-2.6` | Done 2026-12-17, merged into `milestone-2` (plan §3 2.6): the critical boron search at every nodal or thermal-hydraulic update with the range-end stop (exit status 3); problem input and output contracts extended (§7, §8, §10; §5b, §6), TM §6.3 amended; contract amended at review in text only. Infinite medium within 1e-9 ppm, consistency within 1e-10 in k; pure ANM left out of the infinite medium, accepted by the Captain 2026-12-18 (plan §9); BEAVRS hot zero power on the development library 962.17 ppm, converged (code-path exercise) |
| 2.7 Equilibrium xenon and samarium | `milestone-2.7` | Done 2026-12-18, merged into `milestone-2` (plan §3 2.7): the poison option (none, equilibrium, input densities), the poison update at every nodal-update point, the poison data in the cross sections, poison densities and the poison convergence record in the output; problem input and output contracts extended in version 3 (§7, §8, §10; §5, §6), TM §8.2, §10.2 and §10.5 amended; the second-core library gains the poison data through the library writer's subset (Option A, the Captain's decision 2026-12-18); contract amended at review (TM §10.2: a range-end stop does not apply the poison update [OURS]; problem input item 15 and output §5 in text). Closed form within 1e-12, one-node infinite medium within 1e-10 in k and 1e-9 in the densities, consistency within 1e-10 in k, threads and option none bit-identical; BEAVRS hot full power on the development library 606.41 ppm, converged (code-path exercise) |
| 2.8 BEAVRS at the beginning of cycle 1 | `milestone-2.8` | **2026-12-29: 18 of 18 plant rows and 6 of 6 full-core rows pass on the final library, bank worths at the falling boron (the Captain; at 975 ppm 16 of 18); closed with the milestone 2 gate (plan §3, 2.8 Result).** Earlier: **2026-12-27: the edge trial of the night before is void (fuel temperature mix-up; plan §3, Correction); most of the core's tilt against DM2 is unexplained. With the diffusion coefficients measured in the fuel (fast +2 %, thermal +14 %) and 2 × 2 nodes per assembly the centre is 8 % low instead of 15 %; the rest is open.** Later the same day: the fast coefficient's 2 % is not confirmed along z and not credited; with the edge data moved to the core's leakage the centre is about 10 % low (plan §3). The Captain approved 2 × 2 nodes per assembly (problem input contract §3 `nodes_per_assembly`, built and reviewed 2026-12-27). Groundwork done 2026-12-25 (plan §3, the two 2.8 groundwork sections): the burnup runs (built, waiting for banyan); the library albedo as a boundary condition (problem input contract §4, approved by the Captain 2026-12-25), the BEAVRS input with reflectors and rod banks, the plant and full-core comparison, on `milestone-2.8`. 2026-12-26: a first plant comparison on the interim library, not a validation (plan §3): 6 of its 18 tolerance rows fail. 2026-12-27: against the DM2 references k is 344 pcm high and the centre 22 % low; cause found (assembly data lack the effect of leakage on the spectrum); with the edge assemblies' own data (trial) −71 pcm and 1.8 % rms. Criticised by an independent critic: the cause stands at the core's edge. Proposal 6 (option A recommended) awaits the Captain |

### 1.2a Milestone 3 sub-milestones

| Sub-milestone | Branch | State |
|---|---|---|
| 3.1 Kinetics with schedules | `milestone-3.1` | Done 2026-12-27, merged into `milestone-3` (plan §3 3.1): transients at stated node states with the finite-difference kernel; rod and boron schedules; transient settings and output, format version 3 kept. Orders of convergence, jumps, null transient and precursor weights within their §5 tolerances; the second core runs a transient. Proposal 6 decided 2026-12-27, built in 3.2 |
| 3.2 Nodal kernels in time | `milestone-3.2` | Done 2026-12-27, merged into `milestone-3` (plan §3 3.2): transients with every kernel, nodal updates only when the cross sections have moved, the slab and LMW benchmarks. LMW reference and Proposal 2 decided by the Captain |

### 1.2b Milestone 4 sub-milestones

| Sub-milestone | Branch | State |
|---|---|---|
| 4.1 Module borders and plant data | `milestone-4.1` | Done 2026-12-29, merged into `milestone-4` (plan §3 4.1): the core border as arguments of the core thermal hydraulics, four layered libraries with the module-borders step of the local CI, the optional plant document (problem input contract §9a, format version 3 kept), read and checked but not solved, the Zion plant with four loops or merged, and a made-up plant of two loops for the second core. The pressurizer comes as a component kind in 4.6 |
| 4.2 Components and the steady loop | `milestone-4.2` | Done 2026-12-29, merged into `milestone-4` (plan §3 4.2): the steady loop of any network solved around the converged core, with pump speed, heat load, secondary temperature and every cell in the output (output contract §5d); an independent reference; the vessel losses from BEMUSE. BEAVRS on four Zion loops: 0.989 of the rated pump speed |
| 4.3 Loop in time | `milestone-4.3` | Done 2026-12-30, merged into `milestone-4` (plan §3 4.3): in a transient the loop is solved with the core in every coupled pass; heat load, imposed flow and pressure are knobs; steps up to an hour. At constant heat load the xenon swing is gone (clean-up list C18) |
| 4.4 Pumps and reversed flow | `milestone-4.4` | Done 2026-12-30, merged into `milestone-4` (plan §3 4.4): a speed schedule or a trip per pump, the flow then follows; rotor with ratchet and without friction; loops run backwards; natural circulation. Two choices for the Captain are open in the plan |
| 4.4-x1 Pumps that hold their speed, pumps at rest, fewer thread checks | `milestone-4.4-x1` | Done 2026-12-30, merged into `milestone-4` (plan §3 4.4-x1): the Captain's three decisions after 4.4, which close its two open choices |
| 4.5 Vessel mixing and metal | `milestone-4.5` | Done 2026-12-30, merged into `milestone-4` (plan §3 4.5): each loop's water reaches its own sector of the core, as wide as its share of the flow, so that every channel has its own inlet; walls of metal in every loop component and beside the core's bypass; both optional in the input. An independent reference and the ROCOM maps. BEAVRS on four Zion loops with a pump at rest, a pump trip, a load change and natural circulation, at mixing widths 0.2 and 0.5 |
| 4.6 Pressurizer | `milestone-4.6` | Done 2026-12-30, merged into `milestone-4` (plan §3 4.6): water properties to 20 MPa; a vessel of water and steam that holds the pressure with heaters, spray, relief and safety valves and a relief tank, solved with the loop in every pass; devices by hand as knobs; Zion's by default in the BEAVRS runs. BEAVRS through load changes, a pump trip and a loss of load |
| 4.6-x1 Steam in the loop | `milestone-4.6-x1` | Done 2026-12-30, merged into `milestone-4` (plan §3 4.6-x1): every cell of the loop may hold water and steam in equilibrium; the output counts them and the run says where |
| 4.7 Boron through the loop | `milestone-4.7` | Done 2026-12-30, merged into `milestone-4` (plan §3 4.7): charging, seal water and letdown in the balances; boron moves with the water through channels, loop and pressurizer; charging flow and boron as knobs, the uniform change as the other choice. BEAVRS through 30 minutes of clean water, and with borated water until the pressurizer is empty |
| 4.8 Scenarios and milestone gate | `milestone-4.8` | Done 2026-12-31, merged into `milestone-4` (plan §3 4.8): seven scenarios on BEAVRS against hand estimates, among them two days from hot zero to full power, and each knob on the second core; coastdown and natural circulation against startup tests of Salem 2, McGuire, Catawba and Zion; transients drawn in a browser while they run (`urus --progress`, the live view) |

### 1.2c Milestone 5 sub-milestones

| Sub-milestone | Branch | State |
|---|---|---|
| 5.1 Plant from parts | `milestone-5.1` | Done 2026-12-31, merged into `milestone-5` (plan §3 5.1): any number of circuits, valves, water sources, heated pipes and heat connections by conductance or wall; a plant without a reactor as a problem of its own; building blocks for heat exchangers and plants of any number of loops; three plants nobody designed the parts for |
| 5.2 Secondary side | `milestone-5.2` | Done 2027-01-01, merged into `milestone-5` (plan §3 5.2): per steam generator one boiling volume with its shell, feedwater on a programme, a common line, steam valves; the steam demand as a knob in the place of the heat load; Zion's data. Eight transients within 3e-14 of the independent reference; BEAVRS's primary loop the same as with the heat load; a step of the demand followed by the reactor without a rod moved |
| 5.3 Water-full pressurizer | `milestone-5.3` | Done 2027-01-01, merged into `milestone-5` (plan §3 5.3): a pressurizer without steam, first steam and its collapse; letdown by hand, holding the pressure or the water in the pressurizer; auxiliary spray from the charging; Zion's cold plant. Seven cases within 2e-11 of the independent reference; BEAVRS from a full pressurizer at 333 K to a water level at 497 K in nine hours, every hand estimate met |
| 5.4 Residual heat removal and low flow | `milestone-5.4` | Done 2027-01-02, merged into `milestone-5` (plan §3 5.4): two trains with Wolf Creek's data; steady states with every coolant pump at rest, held at a temperature by the trains' valves; the bypass by choice a pipe that may turn; heat transfer of a rod bundle in slow flow. Independent reference within 1e-9; BEAVRS at 333 K held at 0, 8 and 20 MW, flows within 6 % of the estimates, one estimate missed (the bypass does not turn at 20 MW) |

### 1.3 DM1 sub-milestones

DM1 work is committed in `external/BEAVRS_minimal`; this repository records the pointer.

| Sub-milestone | State |
|---|---|
| DM1.1 Sizing closure | Done 2026-12-06 (results 2026-12-01; plan §6 DM1.1): the production grid meets the accuracy criterion of the branch grid at ρ ≥ 0.5 g/cm³; worst intervals T_mod 500–550 K +45 ± 19 pcm, ρ 0.5–0.6 +43 ± 6 pcm, boron 975–1500 ppm +38 ± 16 pcm; the four scan points above 50 pcm fall below it on their replicas |
| DM1.2 Doppler weight, fuel axis and second photon run | Done 2026-12-06 (plan §6 DM1.2): ω_D = 0.4225 ± 0.0106, the Captain set 0.42; the fuel node 1800 K added (A16-B4C reached −50 ± 25 pcm at 1800 K); η_c = 0.0364 at 0.5 g/cm³, 0.038 stays |
| DM1.3 Library contract version 2 and the lattice library writer | Done 2026-12-06 (plan §6 DM1.3): the library writer writes lattice libraries of format version 2 and the engine reads them; the development library (15 compositions × 1152 states) is accepted by the engine with every entry valid, C2 z rms 0.974; the present library reproduced bit-identical. Discontinuity factors of C31-06 and C31-15, which lack eight-fold symmetry: decided 2026-12-15 (option A, row in §3); DM1.5 builds the writer change |
| DM1.4 Pilot | Done 2026-12-15 (plan §6 DM1.4): the two pilot runs (A16 at the nominal state, production statistics, under the reproducibility pin, run 2026-12-08 on banyan) pass the one-node check (2.2e-16 relative), C2 (z −0.019 and +0.107) and the source-entropy checks; the pin recorded in plan §2.4. Run time 968 s, 30 % below the estimate: production 7.6 days at the pilot's rate; the Captain kept 10.8 days for planning for now (2026-12-15, plan §2.5) |
| DM1.5 Production runs and library | **Done 2026-12-29** (plan §6 DM1.5). Started 2026-12-15; contract frozen (plan §6 DM1.5): the production campaign (16,200 runs, coarse tier of 3,840 first) under the required pin, the per-run check, the writer change of option A, the development library rewritten to 21 compositions, the orientation check. Code done 2026-12-15 (submodule `f4b6e49`); the development library rewritten to `devlib_v2_oriented.h5`, accepted by the engine, the orientation check passing on it; the campaign running on banyan since 2026-12-15 11:18 (restarted after reboots 2026-12-17 and 2026-12-22). 2026-12-22: coarse tier complete; the per-run check parallel (submodule `f0a1b75`); 7,753 of 7,754 runs pass, one fine run at 5.501 sd awaits the Captain; the coarse production library written (21 × 256 states): C1 read with no diagnostic, C2 z rms 0.945, largest magnitude 3.905, mean −0.072, C3 0 invalid, orientation check passes (plan §6 DM1.5). 2026-12-23: the failing run rerun once with another seed, passing; the Captain's decision: it replaces the original, through a seed override and the campaign's adopt step (submodule `cb1785e`), adopted on banyan once the campaign is complete (plan §6 DM1.5) 2026-12-26: all 16,200 runs done and passing the per-run check; the production library (1,080 states) written, C1 to C3 and the orientation check pass; closed with the milestone 2 gate |
| DM1.6 Reflector models | **Done 2026-12-29** (plan §6 DM1.6, with the full-core radial check). Started 2026-12-23 while DM1.5 runs; contract frozen (plan §3, §6 DM1.6, §7 C4; library contract §3.3, §6, §7.6): the flat-face, inner-corner, top and bottom models as windows of the BEAVRS core, the `reflector-nominal` (8), `reflector` (864) and `fullcore` (1) campaigns under their own required pin, the reflector equivalence and the `albedo` quantity, the reader change, the full-core radial check. Laptop OpenMC: smoke runs only (the Captain, 2026-12-23); the albedo-sign measurement is the first four `reflector-nominal` runs on banyan, after DM1.5. 2026-12-23: code built up to the runs and reviewed (two reviews, every finding fixed, re-review without blockers); submodule `c777010`, `REFLECTOR_MODEL_COMMIT` recorded in `1c97634`; smoke runs of all 9 models written to a reflector set that the engine reads; library contract §6 clarified (pin attributes only for pinned runs; reflector runs in the one run table). Waits for banyan 2026-12-26: first four runs done; the flat-face and bottom albedos are negative because of the equivalence, not of an inward current; the `reflector` grid is held for the Captain's decision (plan §6 DM1.6) 2026-12-26, later: the Captain approved the factor matrix with a black outer edge; it passes on all four models beside a third fuel; contract draft in the plan, awaiting her approval. The library's fast diffusion coefficient found 23 to 25 % too low; correction open 2026-12-26: `reflector-nominal` and `reflector-check` done (20 runs); the factor matrix approved by the Captain and built in engine, library contract and writer (submodule `65dae03`), every test-fuel current within 1.4 standard deviations; two reviews approve; the interim library written and run on BEAVRS (milestone 2 plan §3 2.8). Then open, done since: the grid runs (1,728) with a fine-group diffusion tally, the full-core run. Holes in the data for the second production library: DM1 plan §12. 2026-12-26, 09:42 EST: the eight grid runs at the state of the DM2 references done and passing (submodule `7e9b9fa`); library `interim_reference_state.h5` ready for the DM2 comparison. The grid (1,728 runs, now with fine-group tallies, reviewed and pinned) starts on banyan by itself when the DM2 `reference` runs end |
| DM1.6-x1 Rodded assembly study | Runs and comparison done 2026-12-26 (DM1 plan §6): with corrected diffusion coefficients the lattice's rodded data miss the worth by at most 3.6 %, against 10 to 12 % without; the engine closes within 1.1 % on the runs' own data. The Captain decides whether the rodded data stay (recommended); one reviewer confirmed the conclusion with a solver of his own |
| DM1.7 Closing checks and archive | Done 2026-12-29: C1–C4 hold on the final library `beavrs.h5` (plan DM1.7), its sha256 and size recorded in the submodule; the submodule's Python tests, 454 passed on `6648382`. The Zenodo record moved to DM3 (the Captain, 2026-12-29) |

## 2. Prerequisites

States: open, done (with date), waived (by the Captain, with date).

| Milestone | Category | Item | When | State |
|---|---|---|---|---|
| 1 | Decide | P6: the C++ standard | Start | Done 2026-11-17: C++23 |
| 1 | Decide | P1: data work as separate data milestones | Start | Done 2026-11-17: yes |
| 1 | Obtain | GoogleTest installed (`gtest-devel`) | Scope 1 | Done 2026-11-17: `gtest-devel-1.17.0-2.fc44` |
| 1 | Obtain | Statepoint archive published on Zenodo | Before 1.2 | Waived 2026-11-18 by the Captain: risk accepted; moved to DM1 close |
| 1 | Obtain | IAEA 2D and 3D PWR specifications, reference eigenvalues and assembly powers | Scope 5 | Done 2026-11-27: ANL-7416 Supplement 2 from IAEA INIS; references and tolerances set by the Captain (plan §5) |
| DM1 | Decide | P2: reflector data, discontinuity factors, form functions and rodded data generated now | Start | Decided 2026-11-19: yes |
| DM1 | Decide | O5: effective or physical delayed-neutron fractions | Start | Decided 2026-11-19: effective fractions tallied into the library |
| DM1 | Run | Machine time for the sizing campaign | Scope 1 | Done 2026-11-20: 64 cores until 2026-11-23 10:00, used on adama (186 of 653 runs). Relaunch done 2026-12-01 on banyan (24 runners with `--limit 5`): 120 runs, 0 failed, median 33 min per run; copied to `DM1_sizing/sizing`, all 310 statepoints match their sha256 |
| DM1 | Run | Machine time for the DM1.2 runs | DM1.2 | Done 2026-12-05: banyan, 22 runners × 16 threads at nice 18; 22 runs, 0 failed |
| DM1 | Obtain | Windowed multipole files of the fuel uranium (U-234, U-235, U-236, U-238) from the local `endfb71.tar.xz` | DM1.2 | Done 2026-12-05 |
| DM1 | Decide | Doppler weight ω_D | DM1.2 | Done 2026-12-06: 0.42 (measured 0.4225 ± 0.0106) |
| DM1 | Decide | Fuel-temperature axis 1200–2500 K (A16-B4C −50 ± 25 pcm at 1800 K) | DM1.2 | Done 2026-12-06: fuel node 1800 K added; 1,080 states per composition, 16,200 production runs |
| DM1 | Decide | Direct heating fraction at low density (0.0364 at 0.5 g/cm³) | DM1.2 | Done 2026-12-06: 0.038 stays |
| DM1 | Obtain | Decay-heat curve and its group fits | Scope 2 (start of DM1.3) | Done 2026-12-06: ANSI/ANS-5.1-1979, 23 groups per isotope; constants from Schrock 1979 Table 1, the same as JAERI-M 8998; reproduces Schrock's Table 2 within 0.05 % |
| DM1 | Approve data | Decay-heat group constants (L8) | Scope 2 | Done 2026-12-06: approved by the Captain; equilibrium start, no capture correction |
| DM1 | Obtain | Fission yields of I-135, Xe-135, Pm-149 and Sm-149 for U-235 and U-238 and their decay constants (L7) | Scope 2 (start of DM1.3) | Done 2026-12-06: ENDF/B-VII.1 fission-yield and decay sublibraries from NNDC (checksums match) in `~/Nuclear_Software/endf-b-vii.1/`; U-235 at 0.0253 eV, U-238 at 500 keV |
| DM1 | Decide | Discontinuity factors of C31-06 and C31-15, which lack eight-fold symmetry: face-dependent with the assembly's orientation, or the face mean accepted | DM1.3 result; before DM1.5 | Done 2026-12-15: option A, side and corner factors averaged over the faces and corners the layout symmetry makes equal, and one rotated composition per BEAVRS orientation (21 library compositions from 15 run compositions; no extra runs, no engine change); library contract §7.5, DM1 plan §1.1 |
| DM1 | Run | Run list | Scope 3 | Done 2026-12-01: approved with the DM1 plan (§2) |
| DM1 | Run | Machine time for the pilot | Scope 3 | Done 2026-12-08: 2 runs on banyan, 2 runners × 16 threads, none failed |
| DM1 | Run | Machine time for the development library | Scope 3 | Done: banyan, 2 × AMD EPYC 9684X (192 cores, 384 hardware threads), no root rights; 24 runners × 16 threads at nice 18, 2026-11-28 to 2026-11-30; all 17,280 runs done |
| DM1 | Run | Machine time for the production runs and reflector models (production planned at about 10.8 days, the Captain's choice 2026-12-15; 7.6 at the pilot's rate; plan §2.5) | Scope 4 | Granted 2026-12-15 by the Captain |
| DM1 | Decide | Where the production library file lives: the submodule if it compresses below 50 MB, else Zenodo with its checksum in the submodule | Scope 4 (DM1.5) | Done 2026-12-15: Zenodo, CC-BY-4.0, a record of its own (projected about 209 MB; the development library's 159 MB is already gzip-compressed inside HDF5). Nothing is uploaded until the Captain ships a real production version; until then the library stays on local disk, with its sha256 and size recorded in the submodule (DM1 plan §1.3) |
| DM3 | Obtain | Zenodo record of the statepoints and the library, DOI recorded | Close | Open; moved from DM1 by the Captain, 2026-12-29: it waits for the second production library |
| DM2 | Run | Run list | Start | Done 2026-12-25: approved with the DM2 plan (§2.2), 24 runs: `reference` (all rods out and bank D inserted, 8 runs each) and `reference-grids` (all rods out with the spacer grids, 8 runs) |
| DM2 | Run | Machine time for the runs | Start | Done 2026-12-28: given 2026-12-26 ("start the next batches"); all 24 runs done on banyan, none failed. OpenMC on the laptop: smoke runs allowed by the Captain, 2026-12-25 |
| 2 | Decide | P3: grid and nozzle loss coefficients now | Start | Done 2026-12-01: yes, core part of O12 before scope 2 |
| 2 | Decide | P4: rod banks and rodded mixing in milestone 2 | Start | Done 2026-12-01: yes, scope 5 |
| 2 | Decide | P5: validation limited to beginning of cycle | Start | Done 2026-12-01: yes; `VISION.md` §6 and §8 edited |
| 2 | Decide | P8: recording the run time at every gate | Start | Done 2026-12-01: yes; target before milestone 6 |
| 2 | Obtain | IAPWS-IF97 release with its verification tables, and the IAPWS viscosity and thermal-conductivity releases | Scope 1 | Done 2026-12-01: R7-97(2012), R12-08 and R15-11 from iapws.org, in `Resources/iapws/` |
| 2 | Obtain | Source for spacer grid and nozzle loss coefficients | Scope 2 | Done 2026-12-05: grids from the VERA Watts Bar inputs (end 0.9070, mid 0.9065) and PSBT Table 18, in `Resources/th/`; no open source for nozzles, the Captain chose 0 (VERA practice) |
| 2 | Obtain | Source of the McAdams friction factor (alternative: Rehme, Kolev §5.2); proposed in the draft plan | Scope 2 | Done 2026-12-05: McAdams, Heat Transmission, 2nd ed. 1942, Eq. (9a), in `Resources/th/`; valid to Re 2e5, BEAVRS runs at about 4.5e5 (TM §16.2). The BEAVRS input uses the CTF form a = 0.204 (decided 2026-12-05; plan §8.1 MC-2) |
| 2 | Decide | Hydraulic or heated diameter in Dittus–Boelter; proposed in the draft plan | Scope 2 | Done 2026-12-05: hydraulic (TM §16.3; plan §8.1 MC-7) |
| 2 | Approve data | Grid and nozzle loss coefficients | Scope 2 | Done 2026-12-05: VERA values, nozzles 0, for now; revisited if results disagree with published data (plan §8.1 MC-1, MC-8) |
| 2 | Decide | Flow correlations outside their range (raised 2026-12-05) | Scope 2 | Done 2026-12-05: evaluated as written and counted, as CTF and RELAP5 do (plan §2; §8.1 MC-3, MC-4) |
| 2 | Obtain | MATPRO Zircaloy conductivity | Scope 3 | Done 2026-12-05: c₁ = 2.09e-2 confirmed, MATPRO-11 and NUREG/CR-5273 Vol. 4, in `Resources/th/` |
| 2 | Approve data | BEAVRS fuel rod data (gap conductance, pellet density); proposed in the draft plan | Scope 3 | Done 2026-12-06: radii 0.39218, 0.40005, 0.45720 cm; pellet densities 10.31341, 10.29748, 10.30166 g/cm³ (porosity 0.0600, 0.0614, 0.0610 against 10.97 g/cm³); gap conductance 1e4 W m⁻² K⁻¹, the PARCS default, MC-9 (milestone 2 plan §1.3, §8.1) |
| 2 | Obtain | Startup-test acceptance criteria | Start of 2.8 | Done 2026-12-25, sources approved by the Captain, in `Resources/`: NRC startup reports, free of charge: South Texas Project Unit 2 Cycle 10 (ML030700584, Attachment A items II–IV), Comanche Peak Unit 1 Cycle 10 (ML030420421, §3.4), Framatome BAW-10242(NP) (ML032260113, test criteria table), in place of the paywalled ANSI/ANS-19.6.1; values as planned |
| 2 | Run | Single-assembly depletion runs to about 30 EFPD, for the burnup bias | Start of 2.8 | Built and reviewed 2026-12-25 (plan §3, 2.8 groundwork; submodule `1189fc9`): 19 runs, about 22 hours side by side on banyan [INFERENCE]; run list approved by the Captain 2026-12-25; running on banyan since 2026-12-28. Their extension to the end of cycle 1 is Project plan P11, deferred |
| 2 | Decide | Plan Proposal 5: the coupled convergence test also tests the Doppler temperature | Start of 2.4 | Done 2026-12-06: adopted |
| 2 | Decide | Plan Proposal 4: the second core | Start of 2.4 | Done 2026-12-06: adopted (development-library subset and a made-up reflector until DM1.6 closes) |
| 2 | Decide | Plan Proposal 3: source of the flux-weighting factor | Start of 2.5 | Done 2026-12-07: adopted with one constant α per absorber zone and group from the input, default 1, no α(ζ) table |
| 2 | Decide | Plan Proposal 2: build 2.6 and 2.7 before DM1 closes | Start of 2.6 | Done 2026-12-17: adopted (Project plan §3 Milestone 2 Prerequisites changed) |
| 2 | Decide | Plan Proposal 1: hot full power boron reference | Close of 2.7 (held until then, 2026-12-18) | Done 2026-12-25: adopted with the computed burnup bias, from the runs to about 30 EFPD |
| 2 | Decide | Second-core poison data (raised at the 2.7 freeze) | Start of 2.7 | Done 2026-12-18: Option A, the library writer's subset carries the poison data, regenerated from the development library with the existing data bit-identical |
| 2 | Decide | Pure ANM left out of the infinite-medium cases (raised 2026-12-17) | Start of 2.7 | Done 2026-12-18: accepted (plan §9) |
| 3 | Decide | P7: six-group benchmarks as eight-group data | Start | Done 2026-12-27: yes |
| 3 | Obtain | LMW and NEACRP specifications and reference solutions | Close; read before 3.2 and 3.6 | LMW obtained and complete 2026-12-27 (milestone 3 plan §3 3.2); NEACRP found, its completeness and the Captain's approval open |
| 3 | Obtain | Published PARCS or SIMULATE transient results for BEAVRS (optional) | Close | Open |
| 4 | Obtain | Sources for a generic four-loop PWR | Start | Done 2026-12-29: Zion (safety report, NEA benchmark), completed from NUREG/CR-2401 (milestone 4 plan §8.1) |
| 4 | Approve data | Generic four-loop data set | Scope 1 | Done 2026-12-29: the Zion data set approved by the Captain (milestone 4 plan §8) |
| 4 | Approve data | Derived values added to the Zion data set in 4.1 (plan §8.3, marked) | Start of 4.2 | Done 2026-12-29: approved by the Captain |
| 4 | Decide | Plan Proposal 8: loss coefficients of the vessel | Start of 4.2 | Done 2026-12-29: from the pressures of BEMUSE Table A.2 |
| 4 | Decide | Plan Proposal 7: pump friction | Start of 4.4 | Done 2026-12-29: none |
| 4 | Obtain | Densities and heat capacities of the metals, with sources | Start of 4.5 | Done 2026-12-29: BEMUSE Tables A.7 to A.10, approved |
| 4 | Decide | Plan Proposal 6: pressurizer model | Start of 4.6 | Done 2026-12-29: two regions |
| 4 | Decide | How the loops' water is shared among the assemblies (plan §3 4.5: A, B or C) | Start of 4.5 | Done 2026-12-30: B, sectors that follow the loop flows |
| 4 | Approve data | Mixing width 0.2 below and above the core for Zion, results with unequal loops also at 0.5; directions of the loops in BEAVRS's core map (plan §3 4.5) | Before results of 4.5 are shown | Done 2026-12-30: approved |
| 4 | Decide | Channel heads of Zion's steam generators, whose thickness is blanked out in the sources (plan §8.3) | Before 4.8 | Done 2026-12-30: 7.5 in, marked as our estimate |
| 4 | Approve data | Charging and letdown: flows and places (plan §8.3) | Start of 4.7 | Done 2026-12-29 |
| 4 | Obtain | Division of the pressurizer heaters, steady spray, surge line length | Start of 4.6 | Done 2026-12-29, sources and approval in plan §8.3 |
| 4 | Obtain | The Zion safety report and NUREG/CR-2401 as PDF, to check the values read from extracted text | Close of 4.1 | Done 2026-12-29: downloaded by the Captain; every table used compared with its page, all values equal (milestone 4 plan §1.3) |
| 5 | Decide | Milestone 5 plan, Proposals 1, 5 and 6 | Approval | Done 2026-12-31: approved |
| 5 | Decide | Milestone 5 plan, Proposals 2 and 3 (neutron source; departure D8), 4 (bypass may turn), 7 (operator's rules) | Start of 5.5, 5.4, 5.7 | 4 approved 2027-01-02; 2, 3 and 7 open |
| 5 | Decide | P8: the run-time target | Start | Done 2026-12-31 (milestone 5 plan §2.3) |
| 5 | Obtain | Westinghouse Technology Systems Manual §19.0, §5.1, §8.1, §11.2 | Start of 5.3, 5.4, 5.7, 5.2 | Done 2026-12-31: from the Captain, `Resources/` |
| 5 | Obtain | The whole Westinghouse manual, Surry's steam generator repair program, Turkey Point's safety report chapter 4 (wishlist) | Start of 5.2 | Done 2027-01-01: `Resources/`, from the Captain |
| 5 | Obtain | Wolf Creek chapter 5, Vogtle chapter 5, TRACE theory manual (wishlist) | Start of 5.4 | Done 2027-01-02: `Resources/`, from the Captain |
| 5 | Approve data | Additions to the Zion data set (milestone 5 plan §8) | Start of the sub-milestone that uses them | Those of 5.2 and 5.3 approved 2027-01-01, of 5.4 2027-01-02; open for later |
| 5 | Run | Cold references, 24 runs (milestone 5 plan §1.4) | Any time; wanted before 5.9 | Done 2027-01-01, none failed. Accepted by the Captain 2027-01-02 **with a caveat**: σ of the assembly power 0.94 to 1.41 %, target 0.30 %, so k is confirmed and the powers only loosely. Hole H23, considered in DM3 |
| 6 | Decide | O13: critical heat flux and drift-flux correlations | Scope 3 | Open |
| 6 | Obtain | Documents of the chosen correlations | Scope 3 | Open |
| 6 | Obtain | Published PARCS or SIMULATE steady-state results for BEAVRS (optional) | Close | Open |
| 7 | Decide | Worked scenarios, documentation, Python versions, distribution | Start | Open |

## 3. Last gate results

Sub-milestone 5.4 close (residual heat removal and low flow), 2027-01-02, on snapshot `341a05e` of `milestone-5.4`: two reviewers did not approve `2552625` (one blocker, found by both: a valve of another circuit could be told to hold the temperature) and approved `f3b23cc`; `341a05e` holds clang-tidy corrections without change of meaning, approved by one of them. The blocker has a regression test. BEAVRS at full power and three transients of the second core that use nothing of 5.4 bit-identical with the engine at `6600749`, run before the last corrections. *Physics tests:* the changes touch the loops, the channels' flow split and heat transfer, and the coupling, so every coupled, loop and second-core test, coupled xenon and BEAVRS at zero and full power were run, 36 of 36 passed on `f3b23cc` (941 s); the pure neutronics tests (fundamental mode, LMW, IAEA, homogeneous, nodal and point kinetics, xenon in a medium, the adjoint) cannot see them. *Local CI,* change selection since `fbd7298`, 8 test jobs, 6 of clang-tidy: toolchain, license-headers, module-borders, clang-format, ruff check and format, basedpyright, pytest, dbc, dev-gcc, dev-clang, release-gcc and clang-tidy passed (22 min). A first run on `f3b23cc` ended with the machine out of memory, clang-tidy and another test run together. *Cold BEAVRS runs,* `tools.comparisons.cold_plant`: converged, loop residuals below 1e-8, one known miss.

Sub-milestone 5.3 close (water-full pressurizer), 2027-01-01, on snapshot `fbd7298` of `milestone-5.3`: two reviewers did not approve `de31398` (three blockers: a held pressure given up although a letdown holds it; water through the valves leaving its boron behind; diagnostics lost behind a malformed schedule group) nor `d678053` (one new blocker, found by both: a pressure held from rest not found), and approved `3ac6ea3`; after it one unused include of a test, not reviewed again. Each blocker has a regression test. One note is open: in `letdown_that_fills` a vessel filled to the last bit at no letdown would be missed; no case known. Five transients of the second core that use nothing of 5.3 bit-identical with the engine at `c7769d2`, on the code of `3ac6ea3`. Physics tests on `3ac6ea3`: pressurizer, charging, boron of the loop and the coupled step changed, so `ctest --preset physics -R 'CoupledTransient|PrimaryLoop|SecondCoreEndToEnd'`, 28 of 28, 1286.5 s; left out: cases without a loop in time (fundamental mode, IAEA, slab, LMW, point kinetics, steady solves), whose code did not change. Local CI change selection, `python3 -m tools.ci.local_ci --changed-since 3fcbe32`: 13 of 15 steps passed (toolchain, license headers, module borders, clang-format, ruff check and format, basedpyright, pytest 194.9 s, dbc, `dev-gcc` 222.8 s, `dev-clang` 135.4 s, `release-gcc` 120.8 s, clang-tidy 279.9 s); not run: `asan-ubsan-clang`, `tsan-clang`. A first run on `3ac6ea3` failed clang-tidy on that include alone.

Sub-milestone 5.2 close (secondary side), 2027-01-01, on snapshot `3fcbe32` of `milestone-5.2`: two reviewers approved `4aaa6e3` without a blocker and `0ce02c5` with their notes taken up; after it a test comment and planning text, not reviewed again. Four problems of the second core without a secondary side, three of them with a plant, bit-identical with the engine at `827bebb`, on the code of `4aaa6e3`; after it only comments of the engine changed. Local CI change selection, `python3 -m tools.ci.local_ci --changed-since adf2807`: 13 of 15 steps passed (toolchain, license headers, module borders, clang-format, ruff check and format, basedpyright, pytest, dbc, `dev-gcc` 132.1 s, `dev-clang` 72.4 s, `release-gcc` 61.5 s, clang-tidy 194.2 s); not run: `asan-ubsan-clang`, `tsan-clang`. Affected physics tests: the loop's equations and its step gained columns that exist only with a secondary side, so those with a plant: `ctest --preset physics -R 'CoupledTransient|PrimaryLoop|SecondCoreEndToEnd'`, 28 of 28 passed in 863 s on the code of `0ce02c5`; a core without a plant is untouched and gave the same bits. BEAVRS: scenarios `steam` and `load` converged in all 520 steps, 10 of 10 rows within their estimates.

Sub-milestone 5.1 close (plant from parts), 2026-12-31, on snapshot `adf2807` of `milestone-5.1`: one reviewer found one blocker in `019744c` (a plant whose core circuit has no pump of its own was accepted and divided by zero) and three notes; all fixed in `2e364c6`, which it approved, as it did the split of long functions in `adf2807`. It was one reviewer where milestone 4 had two: the weekly allowance stood at 97 %. Local CI change selection, `python3 -m tools.ci.local_ci --changed-since 93e26eb`: 13 of 15 steps passed (toolchain, license headers, module borders, clang-format, ruff check and format, basedpyright, pytest, dbc, `dev-gcc` 134.2 s, `dev-clang` 84.0 s, `release-gcc` 67.1 s, clang-tidy 239.7 s); not run: `asan-ubsan-clang`, `tsan-clang`. Physics tests: the change reaches only the solve of a plant, so those of coupled transients and the primary loop, `ctest --preset physics -R 'Plant|Loop|Rocom|ROCOM|CoupledTransient'`, 23 of 23 in 900 s. Bit-identical with the engine at the close of milestone 4 (`build/interim/bin/urus50`) outside provenance: eleven problems without a plant and five of BEAVRS with the Zion plant (steady, pump trip, null transient, load rise, dilution), on `019744c` or earlier; after the split again two without a plant, the steady state and the pump trip. One more, the loss of all pumps, was not compared: the old engine ran into the time limit of 400 s set for it. A heated loop without a core against a balance by hand within 1e-8; heat exchanger of order 1 in its cells towards the effectiveness of its transfer units; balances of every step of the unforeseen plants within 1e-9.

Milestone 4 gate, with sub-milestone 4.8 (scenarios, startup tests), 2026-12-31, on snapshot `93e26eb` of `milestone-4.8`: of two reviewers neither approved `69f247e` (one blocker, found by both: the least water in the pressurizer of one scenario judged by a range the plan never set and called met; it is a miss), both approved `93e26eb`; after it only planning text. The whole physics suite, `ctest --preset physics`, 72 of 72, 885.5 s. The full local CI, `python3 -m tools.ci.local_ci`, passed all 15 steps in 3304.6 s (`dev-gcc` 130.4 s, `dev-clang` 71.4 s, `asan-ubsan-clang` 1379.6 s, `tsan-clang` 1403.1 s, `release-gcc` 54.5 s, `clang-tidy` 186.1 s). Eleven problems without a plant bit-identical with the engine at the milestone's start (`d5c07c9`), six with one bit-identical with 4.7. (Bit identity began on `7c4569d`, which differs in planning text only.) Repeated on the Captain's decision, on the engine of `de67744`, whose solver is that of the snapshot: BEAVRS (`python3 -m tools.comparisons.beavrs_plant`, 50 runs, all converged, no clamps) passes 24 of 24 judged rows, every number equal to that of 2026-12-29; NEACRP 35 of 39, the same four accepted misses. **Measured checks of the loop:** pump coastdown 6 of 8 within 5 % of the starting flow, two misses of 5.9 and 5.8 % at Salem 2; natural circulation, temperature rise 34.8 °F against about 40, inside 20 %. Scenarios: every BEAVRS run converged, three estimates missed on BEAVRS and two on the second core, explained in the plan. No other row rests on a comparison with a plant, and no transient of BEAVRS itself is validated. Run times, `release-gcc`, 16 threads, one run at a time beside the reviewers: the reference transient 27.5 s (100 steps, all converged), BEAVRS at hot full power 2.6 s (48 outer iterations, 13 coupled passes, converged).

Milestone 4 sub-milestone 4.7 (boron through the loop), 2026-12-30, on snapshot `eee8a36` of `milestone-4.7`: of two reviewers one did not approve `b295dae` (one blocker: the input contract did not list the diagnostics of the charging), both approved `4549999`, whose engine code and input tools the snapshot has. The BEAVRS runs were made with the code of `b295dae`; what changed after it is the first guess of the power in a step, messages and text. Eleven problems without a plant bit-identical with the engine at `d5c07c9`, on the snapshot; six runs of the second core with its plant but without charging bit-identical with 4.6-x1, on the code of `4549999`. Affected physics tests: without a plant the bits stand, so those with one: `ctest --preset physics -R 'CoupledTransient.With|PrimaryLoop'`, 13 of 13, 717.6 s. Local CI `python3 -m tools.ci.local_ci --changed-since b895ad0` (REV: the 4.6-x1 snapshot) passed the 13 steps it selects: `dev-gcc` 533.9 s, `dev-clang` 508.3 s, `release-gcc` 61.3 s, `clang-tidy` 282.2 s, `pytest` 73.0 s. The sanitizers have not run on this code; they do at the close of milestone 4.

Milestone 4 sub-milestone 4.6-x1 (steam in the loop), 2026-12-30, on snapshot `b895ad0` of `milestone-4.6-x1`: of two reviewers one did not approve `6af849d` (one blocker: a term without definition and a changed concept not marked), both approved `e604cb1`, whose engine code the snapshot has. Six runs of the second core with its plant bit-identical with 4.6 (`c759e3a`), on the code of `e604cb1`. Affected physics tests: without a plant nothing changed, so those with one: `ctest --preset physics -R 'CoupledTransient.With|PrimaryLoop'`, 13 of 13, 702.6 s. Local CI `python3 -m tools.ci.local_ci --changed-since c759e3a` (REV: the 4.6 snapshot) passed the 13 steps it selects, the first without the sanitizers on the Captain's decision: `dev-gcc` 499.2 s, `dev-clang` 464.9 s, `release-gcc` 46.1 s, `clang-tidy` 292.6 s, `pytest` 73.0 s. The sanitizers have not run on this code; they do at the close of milestone 4.

Milestone 4 sub-milestone 4.6 (pressurizer), 2026-12-30, on snapshot `c759e3a` of `milestone-4.6`: of two reviewers one did not approve `4008592` (two blockers: a spray whose pipes have no steady flow divided by zero, and two plan rows without a proving test); both approved `c759e3a`, which corrects them. Eleven problems without a plant bit-identical with the engine at `d5c07c9`, on the code of `4008592`; the corrections touch only what runs with a pressurizer. Affected physics tests: the water properties gained region 3, the core's inlet may change its pressure within a step and the loop is new with a pressurizer, so every coupled case, steady and in time, the primary loop and the second core end to end: `ctest --preset physics -R 'CoupledTransient|PrimaryLoop|SecondCoreEndToEnd|Coupled'`, 34 of 34, 1468.5 s. Local CI in two parts on the same snapshot: `python3 -m tools.ci.local_ci --changed-since 186e741` (REV: the 4.5 snapshot) passed its first twelve steps (`dev-gcc` 674.0 s, `dev-clang` 627.3 s, `asan-ubsan-clang` 2133.2 s) and was cut off by the orchestrator's time limit of an hour; the rest with `--only`: `asan-ubsan-clang` again 1992.1 s, `tsan-clang` 1310.1 s, `release-gcc` 46.2 s, `clang-tidy` 291.4 s. All 15 steps passed. Other work shared the machine, so the times are upper bounds.

Milestone 4 sub-milestone 4.5 (vessel mixing and metal), 2026-12-30, on snapshot `186e741` of `milestone-4.5`: of two reviewers one did not approve `99e2584` (two blockers: a false message about the bypass beside an unusable description of the core, and the missing test of equal loops), both approved the corrections; after that a test label, comments, two component counts in one end-to-end test and planning text, not reviewed again. Eleven problems without a plant bit-identical with the engine of 4.4-x1, run on the code of `99e2584`; one with a plant but without sectors and metal likewise, run before the last tidying of the code. Affected physics tests: the coupled steady state was rearranged, the loop, the channels and the core's inlet changed, while runs without a plant are bit-identical, so the coupled steady state, the coupled transients, the primary loop and the second core end to end: `ctest --preset physics -R 'CoupledTransient|PrimaryLoop|SecondCoreEndToEnd|CoupledSteadyState'`, 30 of 30, 883.0 s, on `b3031a4`; the engine changed after it in a comment only. Local CI, `python3 -m tools.ci.local_ci --changed-since 3fcc2ad` (REV: the 4.4-x1 gate below), selected all 15 steps. A first run failed in `dev-gcc` on the outdated component counts. The run on `186e741` passed 13 steps (`dev-gcc` 394.1 s, `dev-clang` 378.0 s, `asan-ubsan-clang` 1369.2 s, `tsan-clang` 1343.7 s) and was then cut off by a time limit of 60 minutes on the command; the two missing steps were run by themselves on the same commit with `--only` and passed (`release-gcc` 39.4 s, `clang-tidy` 280.4 s).

Milestone 4 sub-milestone 4.4-x1 (pumps that hold their speed, pumps at rest, fewer thread checks), 2026-12-30, on snapshot `3fcc2ad` of `milestone-4.4-x1`: two reviewers approved `ecb64d0` without a blocker, and `10d076c` with their ten notes taken up; `3fcc2ad` changes one name in a Python test, as one of them asked. Eleven problems without a plant bit-identical with the engine at `d5c07c9`, on the code of `ecb64d0`. Affected physics tests: what drives the pumps in a transient changed, runs without a plant did not, so the coupled transients, the primary loop and the second core end to end: `ctest --preset physics -R 'CoupledTransient|PrimaryLoop|SecondCoreEndToEnd'`, 21 of 21, 1507.4 s, on `ecb64d0`; after it only input diagnostics, comments, tests and text changed. Local CI, `python3 -m tools.ci.local_ci --changed-since 5d0871e`, passed all 15 steps in 4352.7 s (none left out): toolchain to dbc 142.9 s, `dev-gcc` 617.6 s, `dev-clang` 590.4 s, `asan-ubsan-clang` 1615.0 s, `tsan-clang` 1062.7 s, `release-gcc` 97.5 s, clang-tidy 226.6 s. The machine was slower than at the last gate (`asan-ubsan-clang`, unchanged, took 1.56 times as long); measured by that step the thread check became some 40 % shorter, 76 s in absolute time.

Milestone 4 sub-milestone 4.4 (pumps and reversed flow), 2026-12-30, on snapshot `5d0871e` of `milestone-4.4`: two reviewers approved `1bcc901` without a blocker, and `5d0871e` with their remarks taken up. Eleven problems without a plant bit-identical with the engine at `d5c07c9`, and a transient with a plant but without pump knobs bit-identical with 4.3, both run on the code of `1bcc901`. Affected physics tests: the equations of the loop and what drives its pumps changed, while the runs just named are bit-identical, so the coupled transients, the primary loop and the second core end to end: `ctest --preset physics -R 'CoupledTransient|PrimaryLoop|SecondCoreEndToEnd'`, 21 of 21, 819.9 s, on `1bcc901`; after it only input diagnostics, a unit test and text changed. Local CI, `python3 -m tools.ci.local_ci --changed-since 9214371`, on `5d0871e`: every step selected and passed, 15 of 15, 3293.6 s. Against the reference: solver at 1e-12, every value within 1e-9.

Milestone 4 sub-milestone 4.3 (loop in time), 2026-12-30, on snapshot `9214371` of `milestone-4.3`: of two reviewers one did not approve `09489ba` (one blocker, found by both: after a shutdown with a plant every step began at full power), both approved `f4872de`; after it only planning text. Eleven problems without a plant bit-identical with the engine at `d5c07c9`, run on the code of `f4872de`. Affected physics tests: the step of a transient with feedback changed and the loop is new, while runs without a plant are bit-identical, so the coupled transients, the primary loop and the second core end to end: `ctest --preset physics -R 'CoupledTransient|PrimaryLoop|SecondCoreEndToEnd'`, 19 of 19, 901.6 s. Local CI, `python3 -m tools.ci.local_ci --changed-since bb44b12`, which selected every step, in two runs on this snapshot, since a time limit of one hour of the session stopped the first during tsan-clang: toolchain, license headers, module borders, clang-format, ruff check and format, basedpyright, pytest, dbc, dev-gcc, dev-clang and asan-ubsan-clang passed in the first, tsan-clang (1120.5 s), release-gcc and clang-tidy in the second (`--only`); together 15 of 15. The loop's steps converge to residuals of 1e-10.

Milestone 4 sub-milestone 4.2 (components and the steady loop), 2026-12-29, on snapshot `bb44b12` of `milestone-4.2`: two reviewers on `34b6de6` (one blocker, found by both: heat on a branch without flow), both approved `ebba08e`; after it the Zion check at 10 % as the Captain decided, one test and planning text, not reviewed again. Eleven problems without a plant bit-identical with the engine at `d5c07c9`, run on `bb44b12`. Affected physics tests: none, so none run. The loop is solved after the coupled solve and only with a plant, no physics test has one, and nothing the core's solution uses was changed. `python3 -m tools.ci.local_ci --changed-since 939154a` (REV: the 4.1 close below) passed all 15 steps in 3058.2 s (`dev-gcc` 264.0 s, `dev-clang` 251.5 s, `asan-ubsan-clang` 843.2 s, `tsan-clang` 1248.3 s, `release-gcc` 72.9 s, `clang-tidy` 305.0 s); it was started on the files of `bb44b12` just before they were committed, and the quick steps were repeated after the commit.

Milestone 4 sub-milestone 4.1 (module borders and plant data), 2026-12-29, on snapshot `939154a` of `milestone-4.1`: of two reviewers one did not approve `67c45e6` (one blocker: a plenum with swapped heights gave several diagnostics), both approved `939154a`; after it only planning text. Eleven problems without a plant bit-identical with the engine at `d5c07c9`, with 0 differing datasets outside the provenance (plan §3 4.1). Affected physics tests: the border of the core's thermal hydraulics changed, so every case with feedback, a boron search, poisons or a held power, `ctest --preset physics -R 'CoupledSteady|CoupledTransient|Xenon|CriticalBoron|Beavrs|SecondCore|NullTransient'`, 32 of 32, 486.4 s, on `67c45e6`; since then the engine changed only in the reading and checking of a plant, which these cases do not have. Left out: cases without thermal hydraulics (fundamental mode, IAEA, slab, LMW, point kinetics). `python3 -m tools.ci.local_ci --changed-since d2e4bac` (REV: the DM2 close below) passed all 15 steps in 2647.2 s (`dev-gcc` 265.5 s, `dev-clang` 275.6 s, `asan-ubsan-clang` 842.2 s, `tsan-clang` 926.2 s, `release-gcc` 89.3 s, `clang-tidy` 213.9 s).

DM2 close, 2026-12-29, on snapshot `d2e4bac` (records only: since the milestone 2 gate on `240c29c`, whose physics suite and full local CI stand for the code, only planning text, `.gitignore`, the removal of `.omp/` and a README of the submodule changed). Reference checks: DM2 plan §5. Submodule: 454 Python tests passed on `6648382`; only its README changed since. `python3 -m tools.ci.local_ci --changed-since 240c29c` selected every step because of `.gitignore`; stopped by hand in the first preset as needless: toolchain, license-headers, clang-format, ruff check, ruff format, basedpyright, pytest and dbc passed; the five presets and clang-tidy did not run. No review: records only.

Milestone 2 gate, with sub-milestone 2.8 (BEAVRS at the beginning of cycle 1), 2026-12-29, on snapshot `240c29c` of `milestone-3`: one gate reviewer did not approve `8d453c4` (a wrong run count, DM1 records behind the concept statuses, one tolerance still open in BENCHMARKS, gate evidence missing) and approved `240c29c`; after it only planning text. The whole physics suite, `ctest --preset physics`, 59 of 59, 435.5 s, run on `8d453c4` (engine, tests and build files unchanged from there to the snapshot, and since the milestone 3 gate). The full local CI, `python3 -m tools.ci.local_ci`, passed all 14 steps in 2690.8 s (`dev-gcc` 316.3 s, `dev-clang` 286.0 s, `asan-ubsan-clang` 859.9 s, `tsan-clang` 965.0 s, `release-gcc` 27.0 s, `clang-tidy` 207.0 s). BEAVRS (not in a gate, `python3 -m tools.comparisons.beavrs_plant --validation`, engine and tool `cb73d90`): 18 of 18 plant rows and 6 of 6 full-core rows within tolerance, 50 runs converged; hot full power solve 4.5 s with 8 threads. Open: the Zenodo record of DM1, the Captain's.

Milestone 3 gate, with sub-milestone 3.8 (NEACRP benchmark, reference transient), 2026-12-29, on snapshot `a20e603` of `milestone-3.8`: one reviewer found the data and the engine correct and asked for more evidence at `1f1f122` (no blocker), and approved `7c99ce8`; after it only concept statuses and planning text. The whole physics suite, `ctest --preset physics`, 59 of 59, 426.8 s (started on `169a057`, which differs in `CONCEPTS.md` only). The full local CI, `python3 -m tools.ci.local_ci`, passed all 14 steps in 2648.7 s (`dev-gcc` 316.7 s, `dev-clang` 289.0 s, `asan-ubsan-clang` 849.1 s, `tsan-clang` 942.4 s, `release-gcc` 24.5 s, `clang-tidy` 197.4 s). NEACRP (not in a gate, `python3 -m tools.comparisons.neacrp`): 35 of 39 judged numbers within tolerance, the four misses accepted by the Captain. Run time of the reference transient (P8), 16 threads, machine otherwise idle: 28.2 s. No BEAVRS transient is validated: 2.8 is open.

Milestone 3 sub-milestone 3.7b (power held by boron), 2026-12-29, on snapshot `6104f47` of `milestone-3.7b`: one reviewer did not approve `4f356b1` (one blocker: an input without a usable boron range stopped the program at an assertion) and approved `f5b8115`; after it his remaining notes, lint and the label of three tests. With the switch off, two BEAVRS transients are bit-identical with 3.7 but for the new axial offset. Affected physics tests: the steady solves with poisons or a boron search and the time loop changed, so `ctest --preset physics -R 'CoupledSteady|CoupledTransient|Xenon|CriticalBoron|Beavrs|SecondCore|NullTransient'`, 32 of 32, 480.6 s; left out: cases without either (fundamental mode, IAEA, slab, LMW, point kinetics). `python3 -m tools.ci.local_ci --changed-since ebd1837` (REV: the gate below) passed all 14 steps in 2749.3 s, NEACRP runs beside it (`dev-gcc` 341.1 s, `dev-clang` 340.0 s, `asan-ubsan-clang` 915.2 s, `tsan-clang` 891.8 s, `release-gcc` 22.7 s, `clang-tidy` 205.4 s).

Milestone 3 sub-milestone 3.7 (xenon and samarium in time, long steps), 2026-12-29, on snapshot `ebd1837` of `milestone-3.7`: one reviewer approves; commits made during the run changed only `Planning/`, `docs/contracts/nodal_library.md` and the submodule pointer. Affected physics tests: every transient test (the step and its passes), so the whole label, `ctest --preset physics` 56 of 56, 491.2 s (beside other work). Against `cab135e` a run without feedback is bit-identical in all 123 datasets; with feedback within 1.3e-6. `python3 -m tools.ci.local_ci --changed-since cab135e` (REV: the gate below) passed all 14 steps in 2432.3 s (`dev-gcc` 265.0 s, `dev-clang` 291.9 s, `asan-ubsan-clang` 759.3 s, `tsan-clang` 818.8 s, `release-gcc` 20.6 s, `clang-tidy` 258.9 s).

Merged state of `milestone-3` with 3.6 and the adjoint rule (closes 3.3), 2026-12-28, on snapshot `cab135e`: one reviewer approved the adjoint rule at `06216e1`, his notes on missing tests followed. Commits made during the run changed only `Planning/`. BEAVRS uniform state with the adjoint: fluxes bit-identical, exit status 0 instead of 3. Physics tests, the whole label: `ctest --preset physics` 55 of 55, 285.9 s. `python3 -m tools.ci.local_ci --changed-since 54423a7` (REV: the gate below) passed all 14 steps in 2021.8 s (`dev-gcc` 295.3 s, `dev-clang` 235.4 s, `asan-ubsan-clang` 598.8 s, `tsan-clang` 656.9 s, `release-gcc` 16.2 s, `clang-tidy` 201.3 s).

Sub-milestone 3.6 (coupled transients), 2026-12-28, on snapshot `54423a7`: two reviewers approve it; `b6c4b4e` had three blockers, all corrected (milestone 3 plan §3 3.6). Transients without feedback bit-identical with `187bce9` in three cases of the second core. Physics tests, the whole label since the coupled steady solve and the time loop changed: `ctest --preset physics` 55 of 55, 269.9 s. `python3 -m tools.ci.local_ci --changed-since 03e192c` (REV: the gate below) passed all 14 steps in 1849.2 s (`dev-gcc` 165.4 s, `dev-clang` 187.2 s, `asan-ubsan-clang` 585.8 s, `tsan-clang` 674.9 s, `release-gcc` 20.8 s, `clang-tidy` 198.5 s).

Factors at the reflector (2.8, second part of the neighbour correction, on `milestone-3`), 2026-12-28, on snapshot `03e192c`: the reviewer found no fault in the engine at `cfb3994` but did not approve (a rule changed after the freeze and not named; no test through the cross-section evaluation), and approved `03e192c`. Commits made during the run changed only `Planning/`. BEAVRS problems bit-identical without the data. Physics tests, the whole label since every steady solve reads these factors: `ctest --preset physics` 48 of 48, 146.7 s. `python3 -m tools.ci.local_ci --changed-since 296e76a` (REV: the gate below) passed all 14 steps in 2238.4 s (`dev-gcc` 224.1 s, `dev-clang` 195.5 s, `asan-ubsan-clang` 697.1 s, `tsan-clang` 788.1 s, `release-gcc` 26.8 s, `clang-tidy` 272.4 s). Open in 2.8: the exam limits (the Captain), the exam, the final library, the plant comparison.

Neighbour correction (2.8, on `milestone-3`), 2026-12-28, on snapshot `296e76a`: two reviewers did not approve `e708367` (acceptance not covered by tests; a boron search that could stop at a range end before the correction had acted; a rodded coefficient that failed on a fuel it had not seen) and approved the engine at `0b640a5` and the coefficients at submodule `4777b32`; after that merges, one include order and the equation test, which read past an empty array with finite differences and now runs both kernels. Nine BEAVRS problems bit-identical without the correction's data. Physics tests, the whole label since the steady solves changed: `ctest --preset physics` 48 of 48, 84.0 s. `python3 -m tools.ci.local_ci --changed-since ebb6d24` (REV: the 3.5 gate) passed all 14 steps in 1459.5 s (`dev-gcc` 123.1 s, `dev-clang` 114.6 s, `asan-ubsan-clang` 466.4 s, `tsan-clang` 489.6 s, `release-gcc` 12.6 s, `clang-tidy` 236.2 s). The reflector-face factor, the exam and the library are still open (milestone 2 plan §3 2.8).

Sub-milestone 3.5 (coolant channels in time), 2026-12-28, on snapshot `ebb6d24`: one reviewer found no fault in the code of `3adc28b` and one blocker in the plan (two acceptance rows changed or added after the freeze without saying so), and approved the corrected tree, committed as `5e0f3d2`; `8330caa` corrects the notation of the theory manual, `ebb6d24` merges 3.4. Physics tests: the steady channel and flow split were restructured, so every case with feedback, `ctest --preset physics -R 'CoupledSteadyState|XenonEquilibrium|BeavrsEndToEnd|SecondCoreEndToEnd'`, 20 of 20; left out: cases without channels. `python3 -m tools.ci.local_ci --changed-since ea341c8` (REV: the 3.4 gate) passed all 14 steps in 1694.1 s; other work ran beside it.

Sub-milestone 3.4 (fuel rod in time and decay heat), 2026-12-28, on snapshot `ea341c8`: one reviewer found one blocker on `0414c27` (energy not balanced within 1e-10 in steps that change a ring by less than 0.1 K) and approved `3cee2ef`; after it only text changed. Physics tests: the steady rod's solver was restructured, so every case with feedback, `ctest --preset physics -R 'CoupledSteadyState|XenonEquilibrium|BeavrsEndToEnd|SecondCoreEndToEnd'`, 20 of 20; left out: cases without a fuel rod. `python3 -m tools.ci.local_ci --changed-since 6564cae` (REV: the 3.3 gate) passed all 14 steps in 1867.1 s (`dev-gcc` 159.6 s, `dev-clang` 157.8 s, `asan-ubsan-clang` 476.7 s, `tsan-clang` 624.4 s, `release-gcc` 109.0 s, `clang-tidy` 322.1 s; other work ran beside it). One contract point moved to 3.6, for the Captain's word (milestone 3 plan §3 3.4).

Sub-milestone 3.3 (reactivity and point kinetics), 2026-12-28, on snapshot `6564cae`: one reviewer approved `0477216` with four notes and, with these corrected, `4a4d845`; `6564cae` formats one test. Accepted without a test: a not-a-number edit on its way into the output file (F = 0 needs a flux of zero in all fuel). Physics tests: the edits read the transient's state and change none of it, so the cases with edits or an adjoint, `ctest --preset physics -R 'PointKinetics|DynamicReactivity|Adjoint|SecondCore'`, 11 of 11; the whole label 48 of 48 on `0477216`. `python3 -m tools.ci.local_ci --changed-since 942a0e6` (REV: the kernel switch gate) passed all 14 steps in 1847.1 s (`dev-gcc` 161.8 s, `dev-clang` 148.1 s, `asan-ubsan-clang` 621.4 s, `tsan-clang` 579.1 s, `release-gcc` 46.1 s, `clang-tidy` 273.6 s; other work ran beside it). **Not closed:** its acceptance asks for a positive adjoint on BEAVRS or the Captain's decision, Proposal 3 (milestone 3 plan §1.2).

Kernel switch settled (2.8 groundwork, on `milestone-3`), 2026-12-28, on snapshot `942a0e6`: a node of the hybrid kernel that enters the expansion method for the third time in a steady solve keeps it, also in a transient started from it (TM §5.8). One reviewer found one blocker on `c7134c8` (a transient dropped the kept kernels) and approved `942a0e6`; accepted without a unit test of its own: the stated and coupled solves. Six BEAVRS problems bit-identical with the engine at `f1e4d10` outside the provenance (checked on `c7134c8`; `942a0e6` changes transients only). Physics tests (every nodal case runs the changed update, so the whole label): `ctest --preset physics` 45 of 45, 78.0 s. `python3 -m tools.ci.local_ci --changed-since 3a6ea8b` (REV: the 3.2 gate) passed all 14 steps in 1219.9 s (`dev-gcc` 126.4 s, `dev-clang` 91.7 s, `asan-ubsan-clang` 377.5 s, `tsan-clang` 384.7 s, `release-gcc` 11.8 s, clang-tidy 211.4 s, no finding).

Sub-milestone 3.2 close (nodal kernels in time), 2026-12-27, on snapshot `3a6ea8b`: two reviewers on `c69a3ac` found no blocker; their findings fixed in `b432909`, which both approved, and their last notes in `93710ac`; `3a6ea8b` shortens one test. The Captain approved the LMW reference and decided Proposal 2 (milestone 3 plan §1.2, §5). Six steady BEAVRS problems bit-identical with the engine at `c271985` outside the provenance. Physics tests on `93710ac` (the nodal update, which every nodal case runs, changed, so the whole label): `ctest --preset physics` 44 of 44, 75.8 s. `python3 -m tools.ci.local_ci --changed-since dcc83fb` (REV: the 3.1 gate) passed all 14 steps in 1131.1 s (`dev-gcc` 97.7 s, `dev-clang` 88.5 s, `asan-ubsan-clang` 332.5 s, `tsan-clang` 350.7 s, `release-gcc` 19.1 s, clang-tidy 225.4 s, no finding).

Sub-milestone 3.1 close (kinetics with schedules), 2026-12-27, on snapshot `dcc83fb` (with the change note of the problem input contract in the tree, committed with this record): two reviewers on `291c0dc` found no blocker; the findings fixed in `705c494`, which both approved; one method question is milestone 3 Proposal 6 (milestone 3 plan §1.2, §3 3.1). Six steady BEAVRS problems bit-identical with the engine at `2b3d241` outside the provenance. Physics tests: the evaluation of library cross sections and the reading of rod positions changed, so every case with a library or a transient ran, `ctest --preset physics -R 'InfiniteMediumTransient|CoupledSteadyState|XenonEquilibrium|BeavrsEndToEnd|SecondCoreEndToEnd'`, 25 of 25; left out: the bare slab, IAEA and fundamental-mode cases, with stated cross sections on undivided nodes, whose path did not change. `python3 -m tools.ci.local_ci --changed-since 2b3d241` (REV: the nodes-per-assembly gate) passed all 14 steps in 973.1 s (`dev-gcc` 101.0 s, `dev-clang` 66.4 s, `asan-ubsan-clang` 268.3 s, `tsan-clang` 286.7 s, `release-gcc` 13.4 s, clang-tidy 222.6 s, no finding).

Nodes per assembly (2.8 groundwork), 2026-12-27, on snapshot `2b3d241`: one reviewer approved `e1810b9` with five notes, all corrected, and then `0a7b19d` (after it one word in the milestone 2 plan). Six BEAVRS problems bit-identical with the engine at `b7aeee8` outside the provenance and the new dataset `methods/nodes_per_assembly`. Physics tests on `0a7b19d` (every solve passes through the nodal mesh, so the whole label): 33 of 33. `python3 -m tools.ci.local_ci --changed-since 0c9d213` (REV: the factor-matrix gate) passed all 14 steps in 957.3 s (`dev-gcc` 99.5 s, `dev-clang` 60.4 s, `asan-ubsan-clang` 245.1 s, `tsan-clang` 301.7 s, `release-gcc` 14.4 s, clang-tidy 222.5 s, no finding). Coupled equilibrium poisons on divided nodes have no automatic test; BEAVRS hot full power converges with them.

Factor matrix of the reflector nodes (DM1.6), 2026-12-26, on snapshot `0c9d213` (submodule `65dae03`): two reviewers approved `fb934cc` (engine: the corner-only positions carried a fuel-face matrix on a vacuum face, two tests too weak, DBC rows; writer: `run_index` against the contract); all fixed, a third reviewer approved the corrections (two wording notes, fixed after the gate). Two BEAVRS lattice problems bit-identical outside the provenance with the engine before the change. Physics tests: the interface and boundary solves enter every nodal case, so the whole suite ran, 33 of 33. Local CI by change selection from `8898f45`: 14 of 14 steps in 678 s. Submodule: 400 Python tests; every test-fuel current of the nominal matrices within 1.4 standard deviations. DM1.6 stays open: the grid and the full-core run.

Coolant channels on several threads, 2026-12-25, on snapshot `8898f45`: one reviewer approved the source at `e159095` and the tests at `8898f45` (two notes on the tests, both fixed). Hot full and hot zero power BEAVRS runs bit-identical to the engine before the change at 1, 4, 8 and 20 threads; run times in milestone 2 plan §3, 2.8 groundwork. Physics tests (the thermal hydraulics of every coupled case changed; the whole label run): `ctest --preset physics` 33/33 passed, 54.8 s wall (119.4 s before). `python3 -m tools.ci.local_ci --changed-since f5afd2b` (REV: the 2.8 groundwork gate) passed all 14 steps in 1297.2 s (`dev-gcc` 147.4 s, `dev-clang` 97.6 s, `asan-ubsan-clang` 323.3 s, `tsan-clang` 353.0 s, `release-gcc` 17.7 s, clang-tidy 331.2 s, no finding). It covers the two edits made after the gate below.

2.8 groundwork (library albedo, BEAVRS input, comparisons), 2026-12-25, on snapshot `f5afd2b`: the review of `7500c77` approved the engine part and found blocker F1 in the comparison (exit status 0 with runs not converged); all findings fixed, both reviewers approved `f5afd2b` (ledger in milestone 2 plan §3). Four earlier problems bit-identical with the engine at `1940eed` (checked on `7500c77`). Physics tests (the couplings, the cross sections and the nodal update changed, which every physics case runs, so the whole label): `ctest --preset physics` 33/33 passed, 119.4 s wall. `python3 -m tools.ci.local_ci --changed-since 384e507` (REV: the DM2.1 close record) on `f5afd2b`: 13 of 14 steps passed (`dev-gcc` 122.1 s, `dev-clang` 147.4 s, `asan-ubsan-clang` 364.9 s, `tsan-clang` 403.4 s, `release-gcc` 21.1 s), clang-tidy failed on a missing include in a test file. Fixed with one source comment; then the clang-tidy step over every source passed, and the 164 tests of the touched files in `dev-clang`. The five presets were not rerun after those two edits.

DM2.1 close, 2026-12-25, on snapshot `384e507` (with the milestone 2 burnup runs, submodule `1189fc9`): both reviewers approved DM2.1 and the reviewer of the burnup runs approved (ledgers in DM2 plan §5 and milestone 2 plan §3). `external/BEAVRS_minimal`: its Python tests passed on the code before the commit that records `DEPLETION_MODEL_COMMIT`, the campaign and burnup tests after it (70 passed). Physics tests: DM2.1 and the burnup runs change no engine code, so none is affected; the relabelled `SecondCoreEndToEnd.EquilibriumXenonAgreesWithTheInputDensitiesItProduces` passed in the `physics` preset. `python3 -m tools.ci.local_ci --changed-since f9dba9a` (REV: the 2.7 close record) passed all 14 steps in 723.4 s (2.7: 3128.8 s; the relabelled test had taken most of it): toolchain to dbc 13.9 s; `dev-gcc` 66.1 s, `dev-clang` 62.9 s, `asan-ubsan-clang` 179.6 s, `tsan-clang` 221.3 s, `release-gcc` 13.4 s; clang-tidy 166.3 s, no finding.

Sub-milestone 2.7 close, 2026-12-18, on snapshot `f9dba9a`: the review of `01566b7` found P-1 and P-2 (physics and engine, approving) and IO-1 to IO-8 (input/output and tests, requesting changes; IO-6 exposed a NaN flux trapped in the debug builds); all fixed, IO-4 and IO-5 by contract text; both reviewers approved `f9dba9a` with no new finding (ledger in plan §9). Physics tests on `f9dba9a` (the coupled and stated drivers and the cross sections changed, which every physics case runs, so the whole label): `ctest --preset physics` 32/32 passed. `python3 -m tools.ci.local_ci --changed-since 14eaea9` (REV: the 2.6 close record) on `f9dba9a` passed all 14 steps in 3128.8 s: toolchain 0.8 s, license-headers 0.1 s, clang-format 0.8 s, ruff check 0.1 s, ruff format 0.1 s, basedpyright 4.9 s, pytest 7.5 s, dbc 0.4 s; `dev-gcc` 440.7 s, `dev-clang` 387.0 s, `asan-ubsan-clang` 948.6 s, `tsan-clang` 1071.9 s, `release-gcc` 66.4 s; clang-tidy 199.8 s, no finding. Since the snapshot only `Planning/` changed (close records, TM §10.2 wording). Before the gate: unit tests 1634 passed in `dev-gcc` and in `dev-clang`; the xenon, rodded-mixing, critical-boron and coupled verification 38 passed; the second-core tests 13/13 (`dev-clang`); the xenon reference script's pytest 16 passed. The poison option none bit-identical to `14eaea9` on four problems (`h5diff`). BEAVRS hot full power with its convergence state in plan §3 2.7 and BENCHMARKS (Equilibrium xenon and samarium in the steady state).

Sub-milestone 2.6 close, 2026-12-17, on snapshot `14eaea9`: the review of `108cb55` found blocker F1 (no `feedback` 0 consistency case on the verification core, the `urus` path without feedback untested) and notes F2–F8, IO-N1, IO-N2, IO-T1–T4, EN-N1, EN-N2; all fixed, three by contract text; the three reviewers approved `ae2297c`, and the input/output reviewer the delta `14eaea9` (two notes; ledger in plan §9). Physics tests on `ae2297c` (the eigenvalue convergence test, the nodal-update hook and the coupled steady state changed, which every physics case runs, so the whole label): `ctest --preset physics` 25/25 passed, 136.7 s wall; the engine is unchanged since. `python3 -m tools.ci.local_ci --changed-since febaa0b` (REV: the DM1.4 close record; 69 files changed, `tools/ci/local_ci.py` among them, so every step ran) passed all 14 steps in 833.4 s: toolchain to dbc 12.7 s; `dev-gcc` 107.7 s, `dev-clang` 66.3 s, `asan-ubsan-clang` 187.2 s, `tsan-clang` 254.6 s, `release-gcc` 19.8 s (1704 tests per preset, physics excluded); clang-tidy 185.3 s, no finding. The BEAVRS hot zero power search with its convergence state is in BENCHMARKS (Critical boron search).

Local CI change selection, 2026-12-15 (the Captain's decision; between sub-milestones, not a local CI gate record): `python3 -m tools.ci.local_ci --changed-since REV` runs only the steps the files changed since REV concern (change selection); a sub-milestone close runs it since the snapshot of the previous local CI gate record, the close of a milestone's last sub-milestone runs the full local CI (`.omp/AGENTS.md`, Verification). The first code review requested changes: B1 (the input tools the engine tests run selected only the Python steps), B2 (the reference tables under `tests/verification/` skipped pytest), B3 (the CI runner's own changes selected only the Python steps), B4 (the git-repository tests read the user's git configuration); all fixed with regression tests, nits N1–N3 fixed. The re-review found NB1 (the new guard test reads the C++ test sources, which did not select pytest): every path under `tests/` now selects the Python steps. Checks on the final tree: `pytest tools/ci` 110 passed, ruff check and ruff format --check clean, basedpyright 0 errors, `check_dbc.py` ok. Because `tools/ci/local_ci.py` changed, the next close's change selection since `febaa0b` runs every step.

DM1.4 close, 2026-12-15 (records only; no C++ or CMake change since the code and physics test split; snapshot `febaa0b`): one code review round, approved (ledger in DM1 plan §6). `external/BEAVRS_minimal`: `python3 -m pytest test_library_writer.py dm1_sizing/` 115 passed. Physics tests: none run, no engine code changed. `python3 -m tools.ci.local_ci` passed all 14 steps in 1042.8 s: toolchain to dbc 22.8 s (pytest 10.5 s, including `tools/library`); `dev-gcc` 104.8 s, `dev-clang` 101.5 s, `asan-ubsan-clang` 311.4 s, `tsan-clang` 347.7 s, `release-gcc` 12.8 s; clang-tidy 141.8 s, no finding. The pilot results with their convergence state are in DM1 plan §6 DM1.4.

Code and physics test split, 2026-12-07 (the Captain's decision; plan §9): physics tests carry the CTest label `physics` and run in the `physics` test preset; the five CI presets run the 1665 code tests each. The second-core rod bit-identity tests moved to the verification core, the thread-invariance core shrank to 540 nodes. One review: B1 (a `CODE.md` row) fixed. `ctest --preset physics` on `release-gcc`: 23/23 passed, 33.5 s wall (446.3 s·proc). `python3 -m tools.ci.local_ci` passed all 14 steps in 696.8 s (was 1258.1 s): toolchain to dbc 11.4 s; `dev-gcc` 48.2 s, `dev-clang` 64.1 s, `asan-ubsan-clang` 188.8 s, `tsan-clang` 188.2 s, `release-gcc` 13.4 s; clang-tidy 181.9 s, no finding. This supersedes the scope record below.

Local CI scope change, 2026-12-07 (the Captain's decision; plan §9): the Debug test presets exclude the full-core solves, `release-gcc` runs every test. `python3 -m tools.ci.local_ci` passed all 14 steps in 1258.1 s (was 2240.6 s): toolchain to dbc 12.0 s; `dev-gcc` 133.1 s, `dev-clang` 118.9 s, `asan-ubsan-clang` 336.3 s, `tsan-clang` 375.6 s (1676 tests each), `release-gcc` 101.2 s (1688); clang-tidy 181.1 s, no finding.

Sub-milestone 2.5 close, 2026-12-07: four review rounds (ledger in plan §9): the review of `a6f7695` found RM-1 (bit-identity tests compared k and fluxes only) and B1–B5 (an out-of-bounds read of the rodded compositions with K unknown, entry and location text, checks skipped behind unusable data, untested item-10/12 errors); re-reviews found N8–N12 and one TM wording nit; the physics reviewer approved `d1c1f2b`, the I/O reviewer `23dbf4e`. The first closing CI run (`ea804d1`) failed at clang-tidy on the rod tests, fixed mechanically in `d95dc90`. `python3 -m tools.ci.local_ci` on `d95dc90` passed all 14 steps in 2240.6 s: toolchain to dbc 12.8 s; `dev-gcc` 269.5 s, `dev-clang` 266.1 s, `asan-ubsan-clang` 662.3 s, `tsan-clang` 780.9 s (1684 tests each), `release-gcc` 59.9 s (1687); clang-tidy 189.3 s, no finding. AIC sweep at production tolerances with convergence states in plan §3 2.5.

Sub-milestone 2.4 close, 2026-12-06: the first review of `be42565` found blockers B1 (a grid the reader accepted at the top of the heated length could lie above the channel, exiting 5) and T-1 (contract §10 items 9–10 untested), both reviewers requesting changes; fixed with a text-only clarification of problem input contract §6; both reviewers approved `acd6465` with two text slips, fixed (ledger in plan §9). `python3 -m tools.ci.local_ci` passed all 14 steps in 1844.9 s: toolchain to dbc 10.9 s; `dev-gcc` 230.4 s, `dev-clang` 219.4 s, `asan-ubsan-clang` 560.9 s, `tsan-clang` 622.7 s, `release-gcc` 73.7 s; clang-tidy 126.9 s, no finding. Before the gate: unit 1465/1465 and the coupled verification 7/7 in `dev-gcc` and `dev-clang`; `external/BEAVRS_minimal/test_library_writer.py` 69 passed. The coupled results with their convergence states are in plan §3 2.4 State.

Sub-milestone 2.3 close, 2026-12-06: the first review of `e9a288c` found blocker FR-T1 (one reviewer approved, one requested changes) and the gas-gap cycle FR-P1, fixed by a contract amendment; the re-review found FR-P5/FR-T11 (a non-ending gas-gap bisection above 2¹⁹ K), fixed; both reviewers approved `73805f5` (ledger in plan §9). `python3 -m tools.ci.local_ci` passed all 14 steps in 1381.4 s: toolchain to dbc 19.4 s; `dev-gcc` 125.0 s, `dev-clang` 114.0 s, `asan-ubsan-clang` 418.3 s and `tsan-clang` 466.7 s, each 1517 tests passed; `release-gcc` 46.5 s, 1520 passed with 1 disabled (the worker floating-point trap test); clang-tidy 191.6 s, no finding. The fuel rod conduction benchmark against the reference script (ε_T 1e-9 K): constant rods exact within 1e-9 K in 2 iterations; the Fink pellet's T_cl error 0.1033, 0.0258, 0.00645, 0.00161 K over 5–40 rings (order 2.000, 11 iterations, last change ≤ 9.7e-10 K); the MATPRO cladding order 2.000 over 2–16 rings (6 iterations, last change ≤ 4.6e-10 K); the He, He–Xe and Xe gas rods within 7e-12 K in 2 iterations (last change 0; 42, 43, 46 bisections); hand values and the power split within 1e-12 (plan §3 2.3). No earlier result changes.

DM1.1 and DM1.2 close, 2026-12-06 (records only; the engine is unchanged since the 2.2 gate):
the DM1.2 code review approved (findings D0–D7 fixed). The DM1.2 analysis tests and the library
writer tests, run separately because the local CI's pytest covers `tools/` only: 35 passed in
`external/BEAVRS_minimal` (`dm1_sizing/test_pellet_profile.py`,
`dm1_sizing/test_doppler_analysis.py`, `test_library_writer.py`). `python3 -m tools.ci.local_ci`
passed all 14 steps in 1196.4 s (`dev-gcc` 141.2 s, `dev-clang` 160.8 s, `asan-ubsan-clang`
395.9 s, `tsan-clang` 338.6 s, `release-gcc` 16.8 s, clang-tidy 121.1 s). The DM1.2 results
with their statistics are in DM1 plan §6 and `dm1_sizing/SIZING_ANALYSIS.md` §9.

Sub-milestone 2.2 close, 2026-12-06: the first review found blockers F1 and F2 (one reviewer
approved, one requested changes); all findings were fixed (ledger in plan §9) and both reviewers
approved the corrected snapshot. The local CI's clang-tidy step then failed on lint in the 2.2
tests (CI-1), corrected mechanically. `python3 -m tools.ci.local_ci` passed all 14 steps in
1346.1 s: toolchain to dbc 22.0 s; `dev-gcc` 131.7 s, `dev-clang` 113.2 s, `asan-ubsan-clang`
414.2 s and `tsan-clang` 481.9 s, each 1454 tests passed; `release-gcc` 28.8 s, 1457 passed with
1 disabled (the worker floating-point trap test); clang-tidy 154.4 s, no finding. The coolant
channel benchmark against the reference script: case A converged in 4 sweeps, B1 and B2 in 4
Newton iterations each (last relative flow change at most 1.80e-13); largest relative difference
7.84e-13 against a tolerance of 1e-10, closures within 1e-12 (plan §3 2.2). No earlier result
changes.

Sub-milestone 2.1 close, 2026-12-01: two reviewers found no blocker; their findings were fixed
(ledger in plan §9) and both approved the corrected snapshot; their documentation notes were
applied as specified. `python3 -m tools.ci.local_ci` passed all 14 steps in 940.3 s: toolchain
to dbc 13.0 s; `dev-gcc` 87.0 s, `dev-clang` 78.4 s, `asan-ubsan-clang` 278.2 s and
`tsan-clang` 330.8 s, each 1386 tests; `release-gcc` 17.9 s, 1390 tests with 1 disabled (the
worker floating-point trap test); clang-tidy 135.0 s, no finding. The 30 water property tests:
every IAPWS acceptance value within half a unit in its last printed place, T → h → T within
1e-8 K, at most 2 Newton steps (plan §3 2.1). No earlier result changes.

Sub-milestone PostM1.10-x1 close, 2026-12-01: one reviewer (numerics and output) approved with
no blocker; its two non-blocking findings were fixed (plan §3 PostM1.10-x1, Measured at close).
`python3 -m tools.ci.local_ci` passed all 14 steps in 998.1 s: toolchain to dbc 10.1 s;
`dev-gcc` 95.3 s, `dev-clang` 69.7 s, `asan-ubsan-clang` 294.5 s and `tsan-clang` 344.0 s, each
1356 of 1356 passed; `release-gcc` 56.9 s, 1359 of 1360 passed, 1 disabled (the worker
floating-point trap test); clang-tidy 127.6 s, no finding. The 1.10 results below stand: no
converged result changes.

Sub-milestone 1.10 close, 2026-12-01, on snapshot `6b3014d`: the numerics reviewer approved
`76a934f` and `6b3014d`; the output and tests reviewer requested changes on `76a934f` (B1, B2)
and approved `6b3014d` (ledger in plan §9); after that only `Planning/` documents changed.
`python3 -m tools.ci.local_ci` passed all 14 steps in 1284.7 s (the first run of the
sub-milestone, on `76a934f`, 1301 s; from now on the local CI runs once per sub-milestone, at
wrap-up, the Captain's decision of 2026-12-01).

| Step | 1.10 local CI (s) | Result |
|---|---|---|
| toolchain to dbc (8 steps) | 20.2 | Pass; basedpyright 0 errors |
| preset `dev-gcc` | 153.5 | 1353 of 1353 passed |
| preset `dev-clang` | 127.4 | 1353 of 1353 passed |
| preset `asan-ubsan-clang` | 431.9 | 1353 of 1353 passed |
| preset `tsan-clang` | 436.3 | 1353 of 1353 passed |
| preset `release-gcc` | 18.8 | 1356 of 1357 passed, 1 skipped (the worker floating-point trap test) |
| clang-tidy | 96.5 | No finding |
| **Total** | **1284.7** | |

BEAVRS on the present library through `urus`, production tolerances (ε_k 5e-6, ε_L2 5e-5, ε_L∞
5e-4, shift 0.04, inner iteration limit 5), `release-gcc`, 8 threads: every solve converged,
no non-positive flux; eigenvalue, fields and convergence datasets byte-identical at 1, 2, 3 and
8 threads for each run.

| Run | k_eff | Outer / inner | δ_k | δ_L2 | δ_L∞ | Residual | Bracket | Proven |
|---|---|---|---|---|---|---|---|---|
| Hybrid, safeguarded, forward | 0.9921605679 | 45 / 87 | 7.990e-7 | 4.573e-5 | 1.931e-4 | 1.579e-6 | [0.9921539393, 0.9921628999] | no (715 dominance-loss faces) |
| Hybrid, safeguarded, adjoint | 0.9921605344 | 33 / 63 | 3.77e-10 | 4.840e-5 | 9.263e-5 | 1.876e-6 | [0.9921569729, 0.9921635817] | no |
| Hybrid, PARCS, forward | 0.9921605704 | 45 / 89 | 8.008e-7 | 4.472e-5 | 1.750e-4 | 1.534e-6 | [0.9921546419, 0.9921627755] | no |
| Hybrid, PARCS, adjoint | 0.9921605369 | 31 / 61 | 3.97e-10 | 4.723e-5 | 8.789e-5 | 1.830e-6 | [0.9921571580, 0.9921635575] | no |
| Finite differences, safeguarded, forward | 0.9975953268 | 52 / 102 | 8.2e-11 | 4.914e-5 | 8.664e-5 | 1.895e-6 | [0.9975919863, 0.9975982307] | yes |
| Finite differences, safeguarded, adjoint | 0.9975953290 | 52 / 101 | 2.80e-10 | 4.940e-5 | 8.565e-5 | 1.904e-6 | [0.9975920352, 0.9975981918] | yes |
| Finite differences, PARCS, forward | 0.9975953268 | 50 / 99 | 8.8e-11 | 4.611e-5 | 8.124e-5 | 1.778e-6 | [0.9975922026, 0.9975980435] | no |

Hybrid: 10 nodal updates under both rules (last coupling-correction change 3.54e-5
safeguarded, 3.41e-5 PARCS). Against the tight reference 0.9921596278, the safeguarded k is
+0.94e-6 (1.9: +3.51e-6) and PARCS's +0.94e-6; adjoint − forward −3.35e-8 under both rules.
Finite differences: safeguarded bit-for-bit 1.9. `NodalUpdateBracket` (verification
tolerances, converged): 56 of 155 nodal updates proven, every proven bracket containing the
dense reference within 1e-12 (plan §3 1.10, "Measured at close").

Sub-milestone 1.9 close, 2026-12-01, on snapshot `99bfa0a`: the numerics reviewer and the
output and tests reviewer approved after two rounds and a one-hunk delta (ledger in plan §9);
after that only `Planning/` documents changed. `python3 -m tools.ci.local_ci` passed all 14
steps in 802.5 s.

| Step | 1.9 local CI (s) | Result |
|---|---|---|
| toolchain to dbc (8 steps) | 10.4 | Pass; basedpyright 0 errors |
| preset `dev-gcc` | 68.0 | 1350 of 1350 passed |
| preset `dev-clang` | 63.1 | 1350 of 1350 passed |
| preset `asan-ubsan-clang` | 241.7 | 1350 of 1350 passed |
| preset `tsan-clang` | 296.3 | 1350 of 1350 passed |
| preset `release-gcc` | 13.7 | 1353 of 1354 passed, 1 skipped (the worker floating-point trap test) |
| clang-tidy | 109.4 | No finding |
| **Total** | **802.5** | |

E1 (large grid, finite differences, verification tolerances; reference k₀ 1.181571934409857 from
ARPACK on M⁻¹F): under the safeguarded rule every shift (1e-6, 0.001, 0.01, 0.04, 0.1) gives k
1.181571934410 forward and adjoint, every flux positive, the bracket proven and containing k₀ at
every outer iteration (forward outer / inner 28/134, 11/48, 14/52, 24/50, 39/77). Under PARCS's
rule at 0.01 (production tolerances) k 1.114878220046, rejected with 1116 non-positive forward
and adjoint entries.

BEAVRS on the present library through `urus`, production tolerances (ε_k 5e-6, ε_L2 5e-5, ε_L∞
5e-4, shift 0.04, inner iteration limit 5), `release-gcc`: every solve converged, run record
valid, no non-positive flux.

| Run | k_eff | Outer / inner | δ_k | δ_L2 | δ_L∞ | Residual | Bracket | Proven |
|---|---|---|---|---|---|---|---|---|
| Hybrid, forward | 0.9921631426 | 41 / 71 | 2.961e-6 | 1.440e-5 | 7.763e-5 | 1.409e-5 | [0.9920890830, 0.9922244715] | no (715 dominance-loss faces) |
| Hybrid, adjoint | 0.9921629404 | 33 / 63 | 3.766e-10 | 4.841e-5 | 9.264e-5 | 1.876e-6 | [0.9921593786, 0.9921659882] | no |
| Finite differences, forward | 0.9975953268 | 52 / 102 | 8.168e-11 | 4.914e-5 | 8.664e-5 | 1.895e-6 | [0.9975919863, 0.9975982307] | yes |
| Finite differences, adjoint | 0.9975953290 | 52 / 101 | 2.802e-10 | 4.940e-5 | 8.565e-5 | 1.904e-6 | [0.9975920352, 0.9975981918] | yes |

Hybrid: 8 nodal updates, last coupling-correction change 1.194e-4; k moved 2.57e-6 from 1.7
(0.9921605704), within ε_k; adjoint − forward −2.022e-7. Finite differences: k unchanged from
1.7; adjoint − forward 2.138e-9.

Sub-milestone 1.8 close, 2026-11-30, on snapshot `0893d4c`: one tooling reviewer approved
`dae9c3f` with six non-blocking findings, all fixed, and re-approved `0893d4c` (ledger in plan
§9); after that only `Planning/` documents changed. `python3 -m tools.ci.local_ci` passed all
14 steps in 751.3 s; every preset now runs its tests in parallel (20 hardware threads).

| Step | Milestone 1 gate (s) | 1.8 local CI (s) | Tests alone, 3 parallel runs (s) | Result |
|---|---|---|---|---|
| toolchain to dbc (8 steps) | — | 7.9 | — | Pass; basedpyright 0 errors; pytest 277 passed |
| preset `dev-gcc` | 281.8 | 43.5 | 47.6, 44.6, 44.5 | 1304 of 1304 passed |
| preset `dev-clang` | 232.5 | 41.3 | 35.3, 36.6, 37.3 | 1304 of 1304 passed |
| preset `asan-ubsan-clang` | 801.0 | 230.7 | 150.5, 149.4, 150.3 | 1304 of 1304 passed |
| preset `tsan-clang` | 922.3 | 275.7 | 172.1, 171.2, 173.4 | 1304 of 1304 passed |
| preset `release-gcc` | 83.2 | 25.7 | 8.7, 7.5, 7.4 | 1305 of 1306 passed, 1 skipped (the worker floating-point trap test) |
| clang-tidy | 109.7 | 126.4 | — | No finding |
| **Total** | **2447.1** | **751.3** | | |

The 1.8 local CI times include each preset's reconfigure and the rebuild of the test files the
review fixes touched; the three test-only runs per preset were on `dae9c3f`. Peak memory use of
the whole machine during those runs was 13.2 GB of 15 GB. The thread-invariance tests stayed
bit-for-bit identical.

Milestone 1 gate (1.7 close), 2026-11-30, on snapshot `67877c0`: the three 1.7 reviewers
(adjoint; BEAVRS runs; gate) approved after two rounds (ledger in plan §9); after their approval
only `Planning/` documents changed. `python3 -m tools.ci.local_ci` passed all 14 steps in
2447.1 s.

| Step | Result |
|---|---|
| toolchain, license-headers, clang-format, ruff check, ruff format | Pass |
| basedpyright | 0 errors |
| pytest | 268 passed |
| dbc | `check_dbc.py` ok |
| presets `dev-gcc` (281.8 s), `dev-clang` (232.5 s), `asan-ubsan-clang` (801.0 s), `tsan-clang` (922.3 s) | 1304 of 1304 tests passed (the two three-dimensional IAEA tests excluded by the `debug-test` filter) |
| preset `release-gcc` (83.2 s) | 1305 of 1306 tests passed, 1 skipped (the worker floating-point trap test; traps are off in release) |
| clang-tidy (109.7 s) | No finding on every engine source in the `dev-clang` database |

Every "Closes on" item of the milestone 1 plan passes on this snapshot: the bare homogeneous,
slab, two-region and interpolation cases and IAEA 2D in every preset, IAEA 3D in `release-gcc`,
with the assertions recorded at their closes below; the forward and adjoint eigenvalues equal;
BEAVRS converged on the present library. The present-library reproduction of 2026-11-18 stands:
the library file has not changed since (submodule commit `61821b4`; submodule now at `12ed20b`).

BEAVRS on the present library (BENCHMARKS), through `urus`, production tolerances (ε_k 5e-6,
ε_L2 5e-5, ε_L∞ 5e-4, Wielandt shift 0.04, inner iteration limit 5): in all five presets the
printed states are identical to the last digit; every solve converged, zero clamps, run record
valid, exit status 0, every forward and adjoint flux in the domain finite and positive. No
accuracy claim: the library has no reflectors and 2–6 % tally noise.

| Run | k_eff | Outer / inner | Nodal updates | δ_k | δ_L2 | δ_L∞ | Residual |
|---|---|---|---|---|---|---|---|
| Hybrid, forward | 0.9921605704 | 45 / 89 | 10 | 8.008e-7 | 4.472e-5 | 1.750e-4 | 1.534e-6 |
| Hybrid, adjoint | 0.9921605369 | 31 / 61 | — | 3.967e-10 | 4.723e-5 | 8.789e-5 | 1.830e-6 |
| Finite differences, forward | 0.9975953268 | 50 / 99 | 0 | 8.758e-11 | 4.611e-5 | 8.124e-5 | 1.778e-6 |
| Finite differences, adjoint | 0.9975953288 | 50 / 99 | — | 2.773e-10 | 4.767e-5 | 8.269e-5 | 1.838e-6 |

Eigenvalue differences (adjoint − forward): hybrid −3.349e-8, finite differences 2.096e-9, both
below ε_k. Hybrid forward: last coupling-correction change 3.407e-5, no skipped face update, 715
dominance-loss faces; finite differences: 0, none, none. Run time: `release-gcc` 5.1 s (hybrid)
and 3.9 s (finite differences), `dev-gcc` 24.5 s and 29.5 s.

Adjoint verification (BENCHMARKS; `dev-clang`, verification tolerances ε_k 1e-12, ε_L2 1e-11,
ε_L∞ 1e-10, every solve converged, forward and adjoint δ_k ≤ 3.5e-13):

| Case | k_eff | Adjoint − forward | Oracle − forward | Largest relative adjoint error | Forward outer / inner / updates, residual | Adjoint outer / inner, δ_L∞, residual |
|---|---|---|---|---|---|---|
| Zero-flux exterior, FD | 0.416266027656019 | 4.3e-14 | 2.3e-14 | 4.2e-12 | 15 / 29 / 0, 4.0e-13 | 15 / 15, 1.9e-11, 6.7e-13 |
| Vacuum exterior, FD | 0.248768806533503 | −8.9e-16 | −5.7e-15 | 2.1e-12 | 11 / 13 / 0, 1.1e-13 | 12 / 12, 1.6e-11, 5.3e-14 |
| Albedo exterior, FD | 0.305242327722523 | −6.6e-15 | −2.0e-14 | 1.0e-11 | 13 / 13 / 0, 8.4e-13 | 13 / 13, 5.3e-11, 4.1e-13 |
| Zero-flux exterior, hybrid | 0.387139787979798 | 2.6e-14 | −1.4e-14 | 3.3e-12 | 223 / 317 / 53, 2.2e-13 | 16 / 16, 1.9e-11, 3.8e-13 |
| Vacuum exterior, hybrid | 0.284698582188844 | 2.3e-14 | 2.7e-15 | 2.2e-12 | 212 / 214 / 51, 4.7e-14 | 11 / 11, 2.6e-11, 1.3e-13 |
| Albedo exterior, hybrid | 0.316116091031834 | 1.6e-14 | −1.1e-16 | 4.2e-12 | 207 / 207 / 51, 2.2e-14 | 12 / 12, 2.7e-11, 4.8e-13 |

Volume weighting (FD, unequal node volumes): k 0.112880328677892, adjoint − forward 6.1e-15,
largest relative deviation of φ*/φ from a constant 1.1e-12; forward 15 outer, δ_k 1.1e-13, δ_L∞
6.4e-12, residual 3.2e-13; adjoint 16 outer, δ_k 1.4e-13, δ_L∞ 9.7e-12, residual 3.7e-13. An
adjoint stopped by its outer iteration limit (large grid, FD, production tolerances, limit 11)
gives exit status 3 and an invalid record with the reason "not converged: adjoint outer
iteration limit 11 reached": forward converged in 10 outer iterations, the adjoint stopped at
11 with δ_L2 6.98e-5 above ε_L2 (the same in `dev-clang`, `dev-gcc`, `release-gcc` and
`asan-ubsan-clang`).

Open after milestone 1:

- E1, decided 2026-11-30: with a small Wielandt shift (0.01) and a distant start, the shifted
  inverse iteration can converge to a higher harmonic and report it as converged (large grid,
  FD: k 1.1148782200 instead of 1.18157193, 1116 non-positive forward and adjoint flux
  entries, exit status 0, record valid). The method follows PARCS §2.1 Eqs. (2.5)–(2.14), which
  has no guard; present since 1.4; the default shift 0.04 is not affected in any case run. The
  Captain approved the safeguarded Wielandt shift (relaxed Noda iteration, departure D6,
  TM §4.7) with a fundamental-mode check; built in sub-milestone 1.9.

PostM1.6-x1 close, 2026-11-30, on the final snapshot: the three reviewers (execution layer;
BiCGSTAB and BILU3D; engine loops, API, `urus` and tooling) approved after two rounds (ledger in
plan §9); after their approval only two code comments (a citation and a line break, raised in
the review) and `Planning/` documents changed, and the local CI ran after the comment change.
`python3 -m tools.ci.local_ci` passed all 14 steps in 918.9 s.

| Step | Result |
|---|---|
| toolchain, license-headers, clang-format, ruff check, ruff format | Pass |
| basedpyright | 0 errors |
| pytest | 254 passed |
| dbc | `check_dbc.py` ok |
| presets `dev-gcc` (93.9 s), `dev-clang` (84.8 s), `asan-ubsan-clang` (277.7 s), `tsan-clang` (303.9 s) | 1287 of 1287 tests passed (the two three-dimensional IAEA tests excluded by the `debug-test` filter) |
| preset `release-gcc` (44.6 s) | 1288 of 1289 tests passed, 1 skipped (the worker floating-point trap test; traps are off in release) |
| clang-tidy (107.1 s) | No finding on every engine source in the `dev-clang` database |

The `asan-ubsan-clang` preset runs OpenMP on LLVM's runtime with `KMP_AFFINITY=disabled` (plan
§3 PostM1.6-x1, settled during the work); before, it had run serially without notice.

IAEA 3D on the NESTLE mesh, hybrid kernel with quadratic transverse leakage, `release-gcc`,
verification tolerances (ε_k 1e-12, ε_L2 1e-11, ε_L∞ 1e-10, Wielandt shift 0.04), inner
iteration limit 5, thread count set by `NTS_THREADS`, on the snapshot before the review (the
review changed no arithmetic). Every run converged with the same bits: k 1.0290746604324896
(+0.47 pcm from NESTLE NEM, tolerance 5 pcm), 112 outer iterations, 27 nodal updates, final δ_k
1.11e-15, δ_L2 2.31e-12, δ_L∞ 8.73e-11, residual 8.95e-14, last coupling-correction change
2.55e-9, no skipped face update, largest power error 0.0022 at assembly 2 (tolerance 0.005).
Machine: i7-1370P, 20 hardware threads. The 1.6 engine took about 9 min 20 s.

| Threads | 1 | 2 | 4 | 8 | 14 | 20 |
|---|---|---|---|---|---|---|
| Wall time (s) | 7.38 | 6.18 | 5.65 | 6.19 | 6.02 | 7.01 |
| User time (s) | 7.26 | 7.70 | 8.33 | 10.71 | 12.16 | 15.53 |

1.6 close, 2026-11-29, on the final snapshot: the three reviewers (engine leakage; settings,
input and output; IAEA benchmarks) approved after up to four rounds (ledger in plan §9); only
`Planning/` documents changed after the run. `python3 -m tools.ci.local_ci` passed all 14 steps
in 1870.7 s.

| Step | Result |
|---|---|
| toolchain, license-headers, clang-format, ruff check, ruff format | Pass |
| basedpyright | 0 errors |
| pytest | 253 passed |
| dbc | `check_dbc.py` ok |
| presets `dev-gcc`, `dev-clang`, `asan-ubsan-clang`, `tsan-gcc` | 1253 of 1253 tests passed (the two three-dimensional IAEA tests excluded by the `debug-test` filter) |
| preset `release-gcc` | 1255 of 1255 tests passed, the three-dimensional IAEA tests included |
| clang-tidy | No finding on every engine source in the `dev-clang` database |

IAEA PWR benchmarks (BENCHMARKS), hybrid kernel with quadratic transverse leakage, verification
tolerances (ε_k 1e-12, ε_L2 1e-11, ε_L∞ 1e-10, Wielandt shift 0.04), every run converged with no
skipped face update. Values from a `release-gcc` run of the 1.6 engine before the review; the
review changed only tests, comments and one parenthesisation with the same evaluation order, and
the final release-gcc run passed the same assertions.

| Case | k_eff | Against reference | Outer iterations | Nodal updates | Largest power error |
|---|---|---|---|---|---|
| 2D, 10 cm, against the TM §19.1 script (FD / NEM / ANM / hybrid) | 1.0296497 / 1.0296092 / 1.0296079 / 1.0296079 | −0.028 / +0.024 / −0.012 / −0.012 pcm (0.1 pcm) | 32 / 114 / 114 / 114 | 0 / 26 / 26 / 26 | — |
| 2D, 10 cm, against MEDIUM-2 | 1.0296079 | +2.288 pcm (3 pcm) | 114 | 26 | 0.0023 at assembly 2 (0.003) |
| 2D flat transverse leakage | 1.0297099 | +10.21 pcm above quadratic (reported) | 125 | 28 | — |
| 3D, NESTLE mesh 5 × 5 × 10 cm, against NESTLE NEM | 1.0290747 | +0.47 pcm (5 pcm) | 124 | 30 | 0.0022 at assembly 2 (0.005) |
| 3D, 10 cm radial mesh, against VENTURE extrapolated | 1.0290969 | +6.69 pcm (reported) | 120 | 28 | 0.0073 at assembly 11 (reported) |

Final changes: 2D hybrid δ_k 5.5e-14, δ_L2 6.8e-12, residual 2.5e-13, last coupling-correction
change 1.6e-9; 3D NESTLE mesh δ_k 2.7e-15, δ_L2 2.0e-12, residual 2.1e-13, coupling-correction
change 5.0e-9. The NESTLE-mesh run takes about 9 min 20 s on one thread in release. The 1.5
slab cases give the same results as thin three-dimensional problems (dev-gcc; BENCHMARKS).

1.5 close, 2026-11-28, on the final snapshot: both reviewers (kernels and interface solve;
nodal update, iteration and output) approved after three rounds (ledger in plan §9); only
`Planning/` documents changed after the run. `python3 -m tools.ci.local_ci` passed all 14 steps
in 2268.1 s.

| Step | Result |
|---|---|
| toolchain | Every pinned tool matches `manifests/toolchain.txt` |
| license-headers | Every code file of ours has its header |
| clang-format | No change needed |
| ruff check, ruff format | Clean |
| basedpyright | 0 errors |
| pytest | 250 passed |
| dbc | `check_dbc.py` ok |
| preset `dev-gcc` | 1237 of 1237 tests passed |
| preset `dev-clang` | 1237 of 1237 tests passed |
| preset `asan-ubsan-clang` | 1237 of 1237 tests passed |
| preset `tsan-gcc` | 1237 of 1237 tests passed |
| preset `release-gcc` | 1237 of 1237 tests passed |
| clang-tidy | No finding on every engine source in the `dev-clang` database |

One-dimensional fuel and reflector slab and the two-region slab with discontinuity factors
(BENCHMARKS), against the reference script (k 1.0507066586811504 without factors,
1.0507347593021112 with), at the verification tolerances (ε_k 1e-12, ε_L2 1e-11, ε_L∞ 1e-10,
Wielandt shift 0.04); every run converged with no skipped face update, final δ_k ≤ 1.6e-13,
residual ≤ 3.1e-13, last coupling-correction change ≤ 4.6e-12 (dev-gcc values):

| Run | k error (pcm) | Outer iterations | Nodal updates |
|---|---|---|---|
| Analytic kernel, 30 cm | +4.0e-9 | 77 | 16 |
| Analytic kernel, 15 cm | −2.4e-9 | 80 | 17 |
| Analytic kernel with factors, 30 cm | +3.7e-9 | 82 | 17 |
| Analytic kernel with factors, 15 cm | −2.1e-9 | 83 | 18 |
| Expansion kernel, 30 cm | −8.9106 | 76 | 16 |
| Expansion kernel, 15 cm | −1.0269 | 80 | 17 |
| Finite difference, 30 cm | +32.903 | 27 | 0 |
| Finite difference, 15 cm | −17.613 | 25 | 0 |

Node fluxes within their tolerances; the slab along y and z and mirrored gives the same k to the
last digit. Known limits of the analytic kernel: a node whose two-group operator has a repeated
eigenvalue (defective) gives no response and the face update is skipped and counted; a leaky
node very close to k∞ = k loses accuracy as round-off divided by the determinant of the
operator (the particular solution inverts it); the hybrid kernel switch sends such nodes to the
expansion kernel.

1.4 close, 2026-11-27: local CI passed all 14 steps (1191 tests per preset, 226 pytest); bare
homogeneous benchmark results in BENCHMARKS.

Submodule `external/BEAVRS_minimal` at `f041ee7` since 2026-11-20 (was `4bf2d26`, then
`aedc5a8`): adds the DM1 sizing campaign (`dm1_sizing/`) on ENDF/B-VII.1 with one
photon-transport run, reviewed and approved; local end-to-end test with OpenMC 0.15.3 (setup,
data subset of 119 files verified, smoke runs of two replicas and the photon run, copy-back with
removal at `aedc5a8`). Smoke runs have 2 active batches of 2000 histories and are not converged;
they test the chain only. Caveats for the analysis: fuel temperatures between the six neutron
data temperatures, and moderator temperatures between the nine thermal-scattering temperatures
(294–800 K in 50 K steps up to 650 K), are OpenMC's stochastic interpolation, so the scans there
show the data grid, not physics; the moderator-temperature spacing found holds for ENDF/B-VII.1
with interpolation only. The photon cost factor (2.5) was measured with JEFF-4.0; the photon
run's wall time re-measures it.

Sizing campaign result (2026-11-23): 186 of 653 runs done on adama (4 runners × 16 threads),
none failed; every run 2e7 active histories after 40 inactive batches, the long run 1e8. The
analysis module `dm1_sizing/analyze.py` regenerates every number; findings and the decisions they
ask for in `dm1_sizing/SIZING_ANALYSIS.md`. Convergence: the two-group balance reproduces the
Monte Carlo k in 185 runs (rms 0.96 σ, max 2.69 σ); σ·√n constant within 8 % over 100–1000
active batches; no Shannon entropy tallied. Grid: moderator nodes on the thermal-scattering
data temperatures (550 K required); proposed 4 × 6 × 8 × 6 = 1,152 states per composition,
worst interval errors 35–62 pcm per axis at nominal curvature (157 pcm for rodded ρ at
0.3–0.4 g/cm³ with the unrodded off-nominal factor 2.5); the ρ node 0.8 keeps the isothermal
temperature coefficient's grid bias near +0.1 pcm/°F.
Open for the Captain: the delayed-group count (the library has 6, the engine 8), the grid
accuracy criterion (per axis at nominal curvature proposed), the statistics target (1e7
proposed), production compute (the proposed tensor takes 121 days on adama at 1e7, 41 without
scoring cost), the O5 route (fitted delayed-fraction ratio proposed), η_c (0.028 or 0.038,
O10), ω_D (Rowlands 4/9 until O9 profile runs), windowed multipole, and the relaunch (107
priority runs in the reordered list).

Development library set up (2026-11-23, submodule `dm1_sizing/`): campaign `devlib`, 17,280
runs (15 compositions × 1,152 states, the 4,800 of the coarse tier first), 25,000 histories ×
(40 inactive + 40 active) batches, IFP on, with the library tallies. Local checks with OpenMC
0.15.4-dev94 and ENDF/B-VII.1 (123 files, Xe-135 and Sm-149 added from the official archive):
one full-statistics run (A16, 294 K, 0.3 g/cm³, 0 ppm) took 2.2 min on 20 threads, k_inf 1.08818
± 0.00095 after 40 inactive batches, entropy 8.031 → 8.032 over the active batches; thermal
microscopic cross sections Xe-135 absorption 1.79e6 b, Sm-149 absorption 4.69e4 b, U-235
detector fission 353 b; `(n,fission)` and `fission` agree for U-235 in the fuel within 4e-5
relative (OpenMC skips a `fission` score where the material does not fission, so the detector
uses `(n,fission)`). The library tallies cost about 15 % of the active rate (two states, 20
batches each). Estimate [inference]: 6–7 min per run on an adama runner; on 12 runners × 16
threads, 1–2 days for the coarse tier and 4–7 days for all runs.

First launch on banyan (2026-11-28, 24 runners × 16 threads, nice 18): 57 runs done at about
6,800 active histories/s per runner, then from 12:41 every run failed within a second (17,223
error records, no physics failure). Cause: the runners inherited the TMPDIR of the nix-shell
they were started from; it was deleted when that shell exited, and OpenMC's run wrapper creates
a temporary file there. Reproduced locally by deleting TMPDIR under a running runner. Fixed in
the submodule (2026-11-29): `start_campaign.sh` gives the runners `ROOT/tmp`, and a runner stops
after 5 failed runs in a row. The 57 finished runs stand; relaunching reruns the failed ones.

Development library result (2026-12-01): all 17,280 runs done (relaunch 2026-11-29 03:01 to
2026-11-30 16:42, 852 runner-hours, median 2.8 min per run, OpenMC 0.15.3 with the packed
ENDF/B-VII.1 subset, every run on banyan with 16 threads), copied by hand to
`~/Programming/OpenMC_inputs/DM1_devlib/devlib` (14 GB) without `finish_campaign.sh`. Full
check of every run on the laptop: statepoint SHA-256 equal to the one recorded at the run's end
(the copy is intact); run id, state, seed and statistics equal to the run list; k_inf in the
statepoint equal to `done.json`; library tallies positive and finite (thermal Xe-135 absorption
1.02e6 to 2.27e6 b, Sm-149 3.2e4 to 5.7e4 b, U-235 detector fission 235 to 443 b); every
two-group quantity finite. Convergence: 25,000 histories × (40 inactive + 40 active) batches,
no tolerance-based stop; k_inf 0.442 to 1.413, sd(k) 39 to 137 pcm (median 83). Source
entropy: the mean over inactive batches 21–40 minus the mean over the active batches, in units
of its standard deviation, is symmetric about zero (mean +0.02, 1st and 99th percentiles
−2.5 and +2.7, 16 runs beyond ±4, no sign trend, where batch-to-batch correlation widens the
tails), so the source had converged by batch 20. Balance check (`analyze` extraction): the
two-group k minus the Monte Carlo k, in units of sd(k), mean −0.01, rms 0.97, max |z| 4.3,
69 runs beyond 3 against 47 expected for independent normal deviations. Trends: k_inf falls
with boron and with fuel temperature between every pair of neighbouring grid points (14,400
and 12,960 pairs, none rising). The grid holds fuel temperatures 294, 600, 1200 and 2500 K,
moderator temperatures 294, 400, 500, 550, 600 and 650 K, densities 0.3, 0.4, 0.5, 0.6,
0.71187, 0.8, 0.9 and 1.0 g/cm³, and boron 0, 500, 975, 1500, 2000 and 2500 ppm.
