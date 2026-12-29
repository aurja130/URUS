# Milestone 2 Plan · Coupled steady state

**Status.** Approved by the Captain 2026-12-01. The Start decisions are hers (Project plan §6:
P3, P4, P5, P8, decided 2026-12-01). The proposals of §1.2 stay open after the plan's approval;
each is decided by its due point (§1.2). Each sub-milestone's contract freezes when its session
starts (§4).

**Outcome** (Project plan §3). BEAVRS at hot zero power and hot full power with fuel and
coolant feedback, critical boron, equilibrium xenon and samarium, and rod banks, on the DM1
library. Core inlet temperature, flow and pressure are imposed, as in PARCS and SIMULATE-5.
First comparison with the plant and with the published PARCS results.

**Closes on** (Project plan §2, §3, made precise in §5). Water properties; steady fuel rod
conduction; coolant channels; critical boron search (verification, and the BEAVRS hot zero
power critical boron, 975 ppm with bank D at step 213, BEAVRS Table 21); equilibrium xenon and
samarium; coupled steady state (verification, and BEAVRS hot zero power and hot full power
with the power defect, NUREG §3.3); full-core OpenMC references at branch states (node powers
and eigenvalue against DM2); fully inserted bank worths against BEAVRS §3.2 and NUREG §3.3.1.
From 2.4 on every capability also runs on the second core (Project plan §2 item 3; its form is
Proposal 4, §1.2). The BEAVRS hot full power
steady-state run time is recorded (P8).

**Sub-milestones** (§3 gives each one's contract, acceptance and state):

| Sub-milestone | The Captain can then | Concept nodes it builds |
|---|---|---|
| 2.1 Water properties | Get water and steam properties from IAPWS-IF97, checked against the release's own verification tables | `WaterProperties` |
| 2.2 Coolant channels and closures | Compute the coolant enthalpy, temperature, density and pressure drop along every assembly channel, with the flow divided so that all channels share one pressure drop | `CoolantChannel`, `FlowDistribution`, `Closures`, `WallHeatTransfer`, `WallFriction` |
| 2.3 Steady fuel rod | Compute the radial temperature profile of a node's average pin and its Doppler temperature | `FuelRod` |
| 2.4 Coupled steady state | Run a core at power with fuel and coolant feedback to one consistent state, from a problem input that describes the channels, rods and operating state, and get every temperature, density and flow in the output | `FieldExchange`, `SteadyCoupledSolve`, `ConvergenceTest`, `CoreThermalHydraulics`, `Coupling`, `BalanceChecks` (core energy); `ReactorDescription`, `OperatingState`, `SolverOptions`, `InputValidation`, `InputWriter`, `FieldOutput`, `RunRecord` change |
| 2.5 Rod banks | Position rod banks by step and get the cross sections of partly rodded nodes | `ControlRods`, `RodBanks`, `RoddedMixing`, `RodKnob` (constant positions); `ReactorDescription` changes |
| 2.6 Critical boron | Ask for the boron concentration that makes the core critical | `CriticalBoron`; `SteadyCoupledSolve` changes |
| 2.7 Equilibrium xenon and samarium | Run the steady state with equilibrium xenon and samarium, or with input densities, or without them | `XenonSamarium` (equilibrium part) |
| 2.8 BEAVRS at the beginning of cycle 1, milestone gate | Compare BEAVRS with the plant at hot zero power and hot full power, and with full-core OpenMC solutions | none new; every node above `implemented` |

Order: 2.1 → 2.2 → 2.3 → 2.4 → 2.5, 2.6, 2.7 (any order) → 2.8. 2.6 and 2.7 close with an
exercise on the development library, so they need DM1.3; 2.8 needs DM1 closed and the DM2
node references (§1.3).

## 1. Decisions and prerequisites

### 1.1 Decided at the start, 2026-12-01

| Item | Decision | Consequence for this plan |
|---|---|---|
| P3 | Grid and nozzle loss coefficients now, as a referenced generic data set the Captain approves before scope 2 (core part of O12); the loop part waits for milestone 4 | 2.2 cannot close without the approved coefficients (§1.3) |
| P4 | Rod banks and rodded mixing in this milestone, scope item 5 | 2.5. Partial insertion carries the rod cusping error until milestone 5, and every result with a partly rodded node says so |
| P5 | Validation at the beginning of cycle only: hot zero power physics tests, hot full power boron, beginning-of-cycle flux maps | 2.8 compares hot zero power critical boron, bank worths and isothermal temperature coefficients, and hot full power boron. The flux maps need the detector response (TM §13.7) and wait for milestone 5 |
| P8 | Record the BEAVRS hot full power steady-state run time at every gate from milestone 2 on; the target is set before milestone 6 | The run record carries the wall time (2.4); the gate records it with machine, preset and thread count (§6) |

### 1.2 Proposed in this plan, decided by their due points

Each proposal stays open until the Captain decides it. It is presented when the sub-milestone at
its due point is planned and decided before that sub-milestone's contract freezes; an open
proposal holds back only that sub-milestone. The rest of this plan is written as if each
proposal is adopted; a different decision is recorded in §9 and the affected sections are
rewritten in the same commit.

| Item | Proposal | Alternative | Due | State |
|---|---|---|---|---|
| Proposal 5: coupled convergence test | TM §18.2 tests (4.10) and the moderator density. This plan also tests the Doppler temperature, which the concept node `ConvergenceTest` already names, with the same relative test; TM §18.2 is amended at the 2.4 freeze | TM §18.2 as written, the Doppler temperature change only reported | Start of 2.4 | Adopted 2026-12-06 by the Captain (a departure from PARCS; its rationale is written into TM §18.2 at the 2.4 freeze) |
| Proposal 4: the second core of Project plan §2 item 3 | A core written for the purpose with `tools/inputs/`: 69 assembly positions in a 9 × 9 map with the corners excluded, a reflector ring, quarter symmetry, three axial zones with non-uniform node heights, two rod banks, a different power density, flow and bypass fraction. Data source (adopted): until DM1.6 closes, the fuel and rodded compositions come from a small committed subset of the DM1 development library (cross sections only, written by a subset option of the library writer in `external/BEAVRS_minimal`), and the reflector is one made-up composition, labelled as such; when DM1.6 closes, a committed subset of the production library and the DM1.6 reflector set replace them, with the top and bottom reflector node heights set to the BEAVRS axial mesh (library albedos come with 2.8). It carries verification checks only (no reference solution): iteration-parameter independence, balances, symmetry, the boron and xenon consistency checks of §5 | The NEACRP rod-ejection benchmark's steady states, which have published critical boron and power distributions: the specification is a milestone 3 Close item not in `Resources/`; its derivative-form cross sections (PARCS Eq. (9.2)) are linear in √T_F, which a multilinear table in T_D reproduces only approximately | Start of 2.4 | Adopted 2026-12-06 by the Captain, with the data source above |
| Proposal 3: source of the flux-weighting factor | PARCS Eq. (9.4) as TM §8.2 writes it: w = α ζ with α per absorber zone and group, stored between solutions while ζ is current. In this milestone α comes from the input, as one value or as a table α(ζ) (PARCS §9.1: "can be specified as a function of ξ"), default 1, which is volume weighting. α computed by the three-node problem (TM §8.3) comes with milestone 5. No α(ζ) data exist for BEAVRS, so the BEAVRS runs use volume weighting and report the rod cusping error | α from the converged nodal solution's own axial flux shape in the node [OURS, a departure needing a rationale]: it sees the flux gradient across the node but not the depression inside the rodded part, which is the cause of rod cusping | Start of 2.5 | Adopted 2026-12-07 by the Captain with one constant α per absorber zone and group from the input, default 1; no α(ζ) table (§3 2.5) |
| Proposal 2: build 2.6 and 2.7 before DM1 closes | Build and verify the critical boron search and equilibrium xenon and samarium on verification problems and on the development library (17,280 runs at 1e6, the full branch grid, the library tallies, no reflectors), once DM1.3 has written it under library contract version 2. Only the BEAVRS comparisons (2.8) wait for the production library and the reflector models. Project plan §3, Milestone 2 Prerequisites, changes from "DM1 closed before scope item 6" to "DM1.3 before 2.6 and 2.7 close; DM1 closed and the DM2 node references before 2.8", recorded in Project plan §7 | Keep the Project plan rule: 2.6 and 2.7 start only after DM1.7, which idles the engine work for the length of the production campaign (about 8.6 days of runs on banyan [INFERENCE], DM1 plan §2.5, plus DM1.4, DM1.6 and DM1.7) | Start of 2.6; moot if DM1 has closed by then | Adopted 2026-12-17 by the Captain; Project plan §3 and §7 changed |
| Proposal 1: hot full power boron reference | Compare with the lowest-exposure full-power point of BEAVRS Table 25: 25 EFPD, 598 ppm, 98.5 % power, bank D at step 207, inlet 561.5 °F (567.3 K), modelled at those conditions with equilibrium xenon and samarium. The fresh-fuel library cannot represent 25 EFPD of burnup; that burnup bias is stated in the tolerance (§5). The bias is either estimated from the letdown data (tolerance 90 ppm, the comparison labelled indicative) or computed by single-assembly OpenMC depletion runs to about 30 EFPD (tolerance 50 ppm plus the bias uncertainty), whose run list the Captain approves separately (§1.3). Table 24 at 4 EFPD (599 ppm) is reported beside it, not counted: at 4 EFPD samarium is far from equilibrium | Table 24 at 4 EFPD as the reference: less burnup, but samarium at roughly 15–30 % of equilibrium [INFERENCE: one-group estimate with the 53 h promethium half-life; the plant also ran at 48.6 % power then], which equilibrium samarium overstates by several hundred pcm | Start of 2.8; whether the bias is computed, when 2.7 closes, so that the depletion runs finish before 2.8 | Adopted 2026-12-25 by the Captain with the computed bias, from depletion runs to about 30 EFPD; extending them to the end of cycle 1 is Project plan §6 P11, deferred |

### 1.3 Prerequisites and when they are presented

| Category | Item | Due | Presented |
|---|---|---|---|
| Obtain | IAPWS-IF97 release (IAPWS R7-97(2012)) with its verification tables, and the IAPWS releases on the viscosity (R12-08) and thermal conductivity (R15-11) of water, used for the Reynolds and Prandtl numbers (TM §16.1); freely downloadable from iapws.org [INFERENCE] | Start of 2.1 | With this plan |
| Obtain | A source for spacer grid and nozzle loss coefficients (P3). Grids found 2026-12-05 (VERA Watts Bar inputs, PSBT Table 18; TM §16.2); no open source for nozzles | Start of 2.2 | At the close of 2.1 |
| Obtain | The source of the McAdams turbulent friction factor a = 0.184, b = 0.2 (TM §16.2); otherwise the Captain chooses Rehme's bundle law from Kolev §5.2. Obtained 2026-12-05: McAdams (1942) Eq. (9a). The BEAVRS input uses a = 0.204, the CTF form VERA's grid values were used with (decided 2026-12-05, TM §16.2; §8.1) | Start of 2.2 | At the close of 2.1 |
| Decide | Hydraulic or heated diameter in Dittus–Boelter (TM §16.3; the diameters differ by 12 % in BEAVRS, the heat transfer coefficient by 2.4 %); recommendation: hydraulic, which McAdams (1942) p. 200 recommends. Decided 2026-12-05: hydraulic | Start of 2.2 | At the close of 2.1 |
| Approve data | The grid and nozzle loss coefficients with their sources (core part of O12). Approved 2026-12-05: the VERA Watts Bar Unit 1 values (end grids 0.9070, mid grids 0.9065), nozzles 0, for now; revisited if results disagree with published data (§8.1) | Close of 2.2 | When assembled |
| Obtain | MATPRO Zircaloy conductivity, to verify c₁ = 2.09e-2 (O11). Verified 2026-12-05 (TM §14.7) | Start of 2.3 | At the close of 2.1 |
| Approve data | BEAVRS fuel rod data: gap conductance 1e4 W m⁻² K⁻¹ (NUREG Table 2-10, the PARCS default used there), pellet density and porosity (BEAVRS §2.4). Approved 2026-12-06: radii 0.39218, 0.40005, 0.45720 cm (BEAVRS Fig. 2, Sources 8–10); 264 fuel rods per assembly; pellet densities 10.31341, 10.29748, 10.30166 g/cm³ for 1.6, 2.4, 3.1 % (Tables 4–6), porosity 0.0600, 0.0614, 0.0610 against the theoretical density 10.97 g/cm³ (Kolev Eq. (17.2.30) at 293.15 K); gap conductance 1e4 W m⁻² K⁻¹, recorded as MC-9 (§8.1) | Close of 2.3 | When assembled |
| DM1 | DM1.2: the Doppler weight ω_D. Until then ω_D is a required input with no default | Default set when DM1.2 closes | Done 2026-12-06: ω_D = 0.42 (DM1 plan §6 DM1.2) |
| DM1 | DM1.3: the development library under contract version 2, with the boron axis, Σ_f (L3) and the xenon and samarium data (L7); its own prerequisite, the fission yields (DM1 plan §1.3), is DM1's | Close of 2.6 and 2.7 (Proposal 2) | Done 2026-12-06 (DM1 plan §6 DM1.3); rewritten to 21 compositions in DM1.5 (`devlib_v2_oriented.h5`, 2026-12-15) |
| DM1 | DM1 closed: the production library and the reflector models | Start of 2.8 | — |
| DM2 | The DM2 node references; DM2's Start items (run list, machine time) are presented when DM2 starts. Recommendation: start DM2 when 2.4 closes, so that its runs finish before 2.8 | Start of 2.8 | When DM2 starts |
| Obtain | Acceptance criteria of bank worths, isothermal temperature coefficients and critical boron. The Captain uses no paywalled documents (2026-12-25), so ANSI/ANS-19.6.1 is replaced by NRC startup reports, free of charge: South Texas Project Unit 2 Cycle 10 (ML030700584, Attachment A items II–IV), Comanche Peak Unit 1 Cycle 10 (ML030420421, §3.4), Framatome BAW-10242(NP) (ML032260113, test criteria table); they state the values of §5 | Start of 2.8 | Done 2026-12-25: approved by the Captain; the four reports are in `Resources/` |
| Run | Single-assembly OpenMC depletion runs to about 30 EFPD at hot full power, one per unrodded composition (9), to compute the burnup bias of Proposal 1; run list, compute estimate and a check of the depletion chain and fission-product data with the request | Start of 2.8 | Decided 2026-12-25; run list approved 2026-12-25 |
| Obtain | Optional, Project plan §5.7: published PARCS or SIMULATE steady-state results for BEAVRS beyond NUREG §3.3 | Close | Presented 2026-12-18 at the 2.7 close |

## 2. Engineering baseline (all sub-milestones)

Unchanged from `CODING_STANDARDS.md` and milestone 1 plan §2. Additions:

- **Layout.** `src/nts/th/` (water properties, closures, channels, fuel rod); `src/nts/couple/`
  (field exchange, the steady coupled solve, critical boron, poisons); rod banks in
  `src/nts/xs/`.
- **Units.** Inside the thermal-hydraulic code: Pa, J kg⁻¹, kg s⁻¹, m, W m⁻¹, K. The engine's cm
  is converted at the field exchange (TM §18.1), and only there; each conversion is a named
  function with a unit test.
- **Validity ranges.** Every correlation states its range. Material property correlations
  outside their range are clamped and counted (TM §14.7). The flow correlations (friction,
  Dittus–Boelter, Thom) are evaluated as written outside their range, and every evaluation
  outside is counted per correlation and reported (decided 2026-12-05, TM §16.3, following
  CTF and RELAP5). Water states outside regions 1, 2 and 4 are errors (TM §16.1).
- **References.** Each verification reference is a committed script in `tools/references/`
  that shares no code with the engine, or a table copied from an obtained document with its
  section and table number.

### 2.1 Iteration tolerances

| Set | ε_k | ε_L2 | ε_L∞ | ρ_m and T_D (relative, L∞) | Boron change ε_B | Fuel rod ΔT | Channel pressure and flow split (relative) | Used for |
|---|---|---|---|---|---|---|---|---|
| Production | 5e-6 | 5e-5 | 5e-4 | 5e-4 | 0.05 ppm | 1e-3 K | 1e-10 | BEAVRS runs; solver option defaults |
| Verification | 1e-12 | 1e-11 | 1e-10 | 1e-10 | 1e-8 ppm | 1e-9 K | 1e-12 | Every verification case of §5 |

Justification. The first three are milestone 1's. TM §18.2 applies "the same relative test"
to ρ_m, so it takes ε_L∞; T_D follows it (Proposal 5; if it is not adopted, T_D is reported, not
tested). ε_B: at hot zero power BEAVRS Table 22 gives
788 pcm for the 73 ppm between all rods out and bank D in, 10.8 pcm/ppm, so 0.05 ppm is
0.5 pcm, the size of ε_k, and 1000 times below the 50 ppm acceptance of §5. Fuel rod: 1e-3 K
moves k by about 3e-3 pcm at a Doppler coefficient of a few pcm per kelvin [INFERENCE]. The
channel tolerances are cheap (Newton on a bordered system, TM §15.8) and sit far below every
§5 tolerance. Verification values keep the milestone 1 rule: each tolerance in §5 is at least
100 times the iteration error. Every result carries the convergence state of TM §18.4, with
the Picard iteration count, the last change of each tested field, the boron change when the
search is on, the clamp counts of TM §7.2 and §14.7, and the out-of-range counts of the flow
correlations (TM §16.3).

## 3. Sub-milestones

Ordered by TM §22, stage 2. One session each; branch per §7. Each lists the DBC nodes it
builds or changes; at contract freeze those nodes become `partial`.

### 2.1 Water properties

**State.** Done 2026-12-01 on `milestone-2.1`, merged into `milestone-2`; contract frozen
2026-12-01 and amended at review (WP-1, WP-2, §9). The three IAPWS releases were obtained from
iapws.org on 2026-12-01: R7-97(2012) (IAPWS-IF97), R12-08 (viscosity) and R15-11 (thermal
conductivity), kept in `Resources/iapws/`. Measured at close: every printed value of the
acceptance tables within half a unit in its last place; T → h → T within 1e-8 K over the
envelope and on 2000 saturation-line states per phase; Newton steps after the backward
equation at most 2 (58 of 300 round-trip states took 1, 242 took 2; TM §16.1 expects one, the
stop test 1e-12 max(\|h\|, R T) asks more than the backward equations' consistency gives in
one step); p → T_sat → p within 1e-12 relative. Gates: two reviewers approved the corrected
snapshot (ledger in §9); `python3 -m tools.ci.local_ci` passed all 14 steps in 940.3 s, every
preset with floating-point traps on in its Debug builds.

**Builds.** `WaterProperties` (TM §16.1): IAPWS-IF97 regions 1 and 2 (ρ, h, c_p, T from
(p, T)), the backward equations T(p, h) of regions 1 and 2, region 4 (T_sat(p), p_sat(T)),
saturated liquid and vapour properties, viscosity and thermal conductivity. Range: up to
16.5 MPa and 623.15 K (TM §16.1); outside, an error that names the state. After the backward
equation, Newton steps on h(p, T) until |h(p, T) − h| ≤ 1e-12 max(|h|, R T); TM §16.1 expects
one step to suffice, and the test records how many are taken.

**Contract** (C++ only; no file format changes). Units Pa, K, J kg⁻¹, kg m⁻³, Pa s,
W m⁻¹ K⁻¹.

- Formulation (namespace `nts::th::if97`). Region 1, IF97 Eq. (7), and region 2, Eq. (15),
  give v, ρ, h, u, s, c_p, c_v, w and (∂ρ/∂p)_T from (p, T) by the relations of IF97 Tables 3
  and 12; the backward T(p, h) of region 1, Eq. (11), and of subregions 2a, 2b, 2c, Eqs.
  (22)–(24), split at 4 MPa and by the B2bc equation, Eqs. (20) and (21); region 4, Eqs.
  (30) and (31). These functions evaluate their equations wherever they are called, with no
  range check, so that the verification tables are reproduced at their own states, several of
  which lie outside the envelope (region 1 at 80 MPa, IF97 Table 5; region 2 at 700 K,
  Table 15).
- Transport (namespace `nts::th`). Viscosity: R12-08 Eq. (10) with μ₂ = 1 (§3, industrial
  use). Thermal conductivity: R15-11 Eq. (15) with λ₂ by its §3.1 (industrial use): c_p, c_v
  and (∂ρ/∂p)_T from IF97, ζ(T_R, ρ) from Eqs. (25) and (26), μ from the industrial viscosity,
  and the bounds of its footnote 2.
- The water property envelope (namespace `nts::th`, the `WaterProperties` node): 273.15 K ≤ T
  ≤ 623.15 K and p_sat(273.15 K) ≤ p ≤ 16.5 MPa. A (p, T) state is liquid (region 1) when
  p ≥ p_sat(T), else vapour (region 2). A (p, h) state is liquid for h ≤ h_f(p) + δ_f and
  vapour for h ≥ h_g(p) − δ_g, with δ = 1e-12 max(|h_sat|, R T_sat(p)) the Newton tolerance at
  the saturated state (amended 2026-12-01, review finding WP-2: without the band, about a third
  of the (p, T) states on the saturation line came back two-phase through round-off in h_f and
  h_g), its T from the backward equation and Newton steps on h(p, T) of that region
  until |h(p, T) − h| ≤ 1e-12 max(|h|, R T), at most 8 steps (an invariant check), the step
  count returned with the state. Saturation at p: T_sat and the saturated liquid and vapour
  states; p_sat(T), an error above T_sat(16.5 MPa) where p_sat leaves the envelope (amended
  2026-12-01, WP-1). A state outside the envelope, a non-finite argument, and a (p, h) state
  between the two bounds return an error (`std::expected`) whose message names the state;
  the two-phase mixture is built by 2.2 (homogeneous equilibrium model) from the saturation
  states. Viscosity and thermal conductivity of an envelope state.
- The coefficient tables are copied into the source from the releases, each with its release,
  table and equation; the IAPWS copyright notice of each release allows publication with
  attribution.
- Not built: regions 3 and 5, the metastable-vapour equation, the backward T(p, s), the B23
  boundary (needed only above 623.15 K), surface tension (drift flux, milestone 5).

**Acceptance.** Every value of the release's verification tables for regions 1, 2 and 4, the
backward equations and the transport properties (§5): IF97 Tables 5, 7, 15, 24, 35 and 36 and
the B2bc check point of its §6.3; R12-08 Table 4; R15-11 Table 4, the λ₀ and λ₁ of its
Table 5, Tables 7 and 8, and the (∂ρ/∂p)_T at (ρ, T_R) row of its Table 9 (it depends on ρ
only; added 2026-12-01, review finding TT-2). Not applicable: R12-08 Table 5 and the λ₂ of
R15-11 Table 5 (both use IAPWS-95 at the critical point) and the rest of R15-11 Table 9
(region 3). Round trips T → h → T, including the states on the saturation line, and
p → T_sat → p; out-of-range states rejected with a diagnostic; floating-point traps clean on
all presets.

### 2.2 Coolant channels and closures

**State.** Done 2026-12-06 on `milestone-2.2`, merged into `milestone-2`; contract frozen
2026-12-05, unchanged at review (the §5 flow-split row amended, CC-3/F6). The 2.2 items of §1.3
settled 2026-12-05 (§9). Measured at close against the reference script (§5): case A converged
in 4 sweeps (last pressure change 1.86e-9 Pa), B1 in 4 Newton iterations (last relative flow
change 1.80e-13, Δp spread 2.64e-14), B2 in 4 (1.27e-13, 4.89e-14); largest relative
differences 7.84e-13 (acceleration terms, tolerance 1e-10), 7.5e-14 (B channel drops), 5.67e-14
(B flows), every other value at most 1.1e-14; closures and the onset heat flux within 1e-12;
the node temperature order 2 in the axial mesh; the reference table regenerates byte-identically.
Gates: two reviewers approved the corrected snapshot (ledger in §9); the local CI's clang-tidy
step then found lint in the 2.2 tests, corrected mechanically (CI-1); `python3 -m
tools.ci.local_ci` passed all 14 steps in 1346.1 s, every preset with floating-point traps on in
its Debug builds.

**Builds.**

- `CoolantChannel`, single phase, steady (TM §15.1, §15.2, §15.4, §15.6): one channel per
  assembly on the neutronic axial mesh; geometry (A, P_w, P_h, D_h) from pitch, radii and rod
  counts; (15.8) marched upward, (15.9) downward, repeated until the pressure profile stops
  changing; the node state at the mean enthalpy (15.13). Bulk enthalpy reaching saturation
  switches the cell to the homogeneous equilibrium model (TM §15.3: C₀ = 1, V_gj = 0,
  homogeneous two-phase multiplier of TM §16.2), and the run record reports every such cell; a
  state leaving the envelope of TM §15.10 stops the run with a message.
- `FlowDistribution` (TM §15.8): equal pressure drop by Newton on the bordered system, with
  inlet and outlet loss coefficients; the bypass a fixed input fraction of the core flow
  (BEAVRS Table 1: 5 %), one unheated channel; the uniform-inlet-flow option.
- `Closures`, `WallFriction` (TM §16.2): laminar and turbulent friction with the source chosen
  in §1.3; form losses of the grids in the cell that holds each grid's mid-elevation [OURS];
  `WallHeatTransfer` (TM §16.3): Dittus–Boelter (16.1) with the diameter chosen in §1.3, Thom
  (16.2) above saturation, the lower wall temperature, the onset of nucleate boiling
  reported.

Interfaces are C++ only in 2.2; the problem input gains the channel description in 2.4.

**Contract** (C++ only; no file format changes). Namespace `nts::th`, SI units in every name
(Pa, J kg⁻¹, kg s⁻¹, m, W, K). Input and data errors return `std::expected<…, ChannelError>`
with a kind (`invalid_input`, `water_state`, `dryout`, `flow_reversal`, `not_converged`) and a
message naming the channel, the cell and the state; invariants use `NTS_ASSERT`.

- Closures (`WallFriction`, `WallHeatTransfer`). Each function evaluates one relation of
  TM §16.2–§16.3 and returns its value with an out-of-range flag; the caller counts.
  - Friction law, an input with defaults a = 0.184, b = 0.2 and the turbulent range
    5000 ≤ Re ≤ 2e5 (McAdams Eq. (9a)): f = max(64/Re, a Re^−b) for Re > 0; flagged when the
    turbulent term is the larger and Re lies outside the range. The laminar term is not flagged.
  - Homogeneous multiplier Φ²_lo = 1 + x (ρ_f/ρ_g − 1) (TM §16.2).
  - Dittus–Boelter (16.1) from Re, Pr, k and D_h; flagged for Re ≤ 2100 (McAdams p. 168).
  - Thom (16.2): C(p) = 1942 exp(p/4.35e6) W m⁻² K⁻², q'' = C(p) (T_w − T_sat)² for
    T_w > T_sat, else 0; flagged outside 750–2000 psi, 5 171 067.97–13 789 514.59 Pa
    (1 psi = 6894.757293168 Pa).
  - Wall temperature from q'' ≥ 0, T_b, T_sat, p and the Dittus–Boelter inputs: T_c = T_b +
    q''/h_DB; T_w = T_c when T_c ≤ T_sat, else T_w = min(T_c, T_sat + √(q''/C(p))). Returned:
    T_w, h_DB, the effective h = q''/(T_w − T_b) (h_DB at q'' = 0), whether the boiling
    temperature is the lower (nucleate boiling, past the onset), and the two flags (Thom's only
    when evaluated, T_c > T_sat).
  - Onset heat flux for subcooling ΔT_sub = T_sat − T_b ≥ 0: the root of T_c = T_sat +
    √(q''/C), q''_ONB = s², s = (h_DB/2)[C^−1/2 + (C⁻¹ + 4 ΔT_sub/h_DB)^1/2].
- Channel geometry (`ChannelGeometry`): from the assembly pitch, the fuel rod count and outer
  radius and the tube count and outer radius, A = pitch² − π(N_fr r_fr² + N_t r_t²),
  P_w = 2π(N_fr r_fr + N_t r_t), P_h = 2π N_fr r_fr, D_h = 4A/P_w; a geometry may also be given
  directly (the bypass). A ≤ 0 or a non-finite or negative dimension is an error.
- Channel description: geometry, cell heights bottom to top (each > 0), the bottom elevation,
  grids (elevation, loss coefficient ≥ 0), inlet and outlet loss coefficients, the friction
  law. A grid belongs to the cell with z_{k−1/2} ≤ z_s < z_{k+1/2}, the top edge to the top
  cell [OURS]; a grid outside the channel is an error. Heat per cell: wall heat and direct
  heat in W, each ≥ 0, empty meaning zero; wall heat needs P_h > 0.
- Steady channel solve (`CoolantChannel`, TM §15.4, §15.6), given the inlet enthalpy, the
  outlet (upper plenum) pressure and the mass flow W > 0 (W ≤ 0: `flow_reversal`).
  - `EnthalpyMarch`: (15.8) upward, h_{1/2} = h_in, Q_k = wall + direct heat; the edge
    enthalpies do not depend on pressure.
  - `PressureSweep`: cell pressure p_k = ½(p_{k−1/2} + p_{k+1/2}); every state of sweep m is
    evaluated at the pressures of sweep m − 1 (sweep 1 at the outlet pressure everywhere);
    p_{K+1/2} = p_out + K_out G² v⁺_{K+1/2}/2, then (15.9) downward, then the lower plenum
    pressure p_{1/2} + K_in G² v⁺_{1/2}/2, with v⁺ = 1/ρ⁺ at the edge state, G = W/A,
    g = 9.80665 m s⁻² (standard gravity), friction and form loss with Φ²_lo/ρ̄_f = v̄, the
    homogeneous specific volume of the cell state, and Re = G D_h/μ (μ of the liquid, saturated
    in a two-phase cell). Repeated until the largest change of the K + 2 pressures is at most
    ε_p |p_in − p_out| (ε_p of §2.1, an option, default 1e-10); a sweep cap (default 50)
    returns `not_converged` with the last change. Returned states and terms are those of the
    last sweep.
  - `NodeCoolantState` (15.13): h̄_k = ½(h_{k−1/2} + h_{k+1/2}) at p_k gives T, ρ, μ, k, c_p,
    Re, Pr, f, the wall heat flux q''_k = Q_wall,k/(P_h Δz_k), the wall temperature and its
    regime.
  - `EquilibriumTwoPhase` (TM §15.3): a state between the phase bounds of 2.1 is saturated at
    its pressure, x = (h − h_f)/(h_g − h_f), 1/ρ = x/ρ_g + (1 − x)/ρ_f (which is ρ⁺ and ρ_m
    with C₀ = 1, V_gj = 0), α = (x/ρ_g) ρ, T = T_sat; such cells are flagged and counted. A
    vapour state (h ≥ h_g − δ_g) is `dryout`, outside TM §15.10; any other refused water state
    is `water_state` with 2.1's message.
  - Solution: edge enthalpies and pressures, the plenum pressures and inlet and outlet losses,
    per cell the state, the four terms of (15.9) and the wall result; the channel pressure
    drop; sweeps and last change; out-of-range counts per correlation (cells of the returned
    state); two-phase and nucleate-boiling cell counts.
- Flow distribution (`FlowDistribution`, TM §15.8): channels with their heat, an optional
  bypass (description and heat, default unheated) with a fixed fraction f_b ∈ [0, 1) of the
  core flow, the core flow, inlet enthalpy and outlet pressure, all shared.
  - Equal pressure drop (default): unknowns W_i and Δp_c; start W_i ∝ A_i. Each iteration
    solves every channel, d_i = [Δp_i(W_i(1 + δ)) − Δp_i(W_i)]/(δ W_i) with δ = 1e-6 (an
    option), r_i = Δp_i − Δp_c, s = (1 − f_b) W_core − Σ W_i, ΔΔp_c = (s + Σ r_i/d_i)/Σ(1/d_i),
    ΔW_i = (ΔΔp_c − r_i)/d_i. Stops when max |ΔW_i|/W_i ≤ ε_W (§2.1, an option, default
    1e-10), then solves every channel at the final flows; an iteration cap (default 50)
    returns `not_converged`; W_i ≤ 0 returns `flow_reversal`; d_i ≤ 0 returns `not_converged`
    (a falling pressure-drop curve, outside the model).
  - Uniform inlet mass flux option: W_i ∝ A_i, no iteration.
  - Solution: W_i, each channel's solution, the bypass flow and solution, Δp_c (the flow-weighted
    mean of Δp_i for the uniform option), iterations, the last relative flow change and the
    spread max_i |Δp_i − Δp_c|/Δp_c.
- Files: `src/nts/th/closures.{hpp,cpp}`, `coolant_channel.{hpp,cpp}`,
  `flow_distribution.{hpp,cpp}`; tests `tests/unit/th/{closures,coolant_channel,
  flow_distribution}_test.cpp`; the reference script `tools/references/coolant_channel.py`
  (its own IAPWS-IF97 region 1, backward T(p, h) and R12-08 viscosity, no engine code) writing
  `tests/verification/coolant_channel_reference.csv`, read by
  `tests/verification/coolant_channel_test.cpp`.
- Not built: the transient channel (milestone 3), subcooled boiling and drift flux
  (milestone 5), cross flow, the DNB monitor, boron transport.

**Acceptance.** The channel cases of §5 at the verification tolerances: energy balance and
enthalpy rise against P/W; the pressure-drop terms against the reference script; the flow
split against the reference script, identical channels, and W ∝ K^−1/2 as a plausibility
check; the axial order of the node moderator temperature; the closures against hand values,
with their range flags at the range bounds; the two-phase cells, the dryout and flow-reversal
errors and the sweep and iteration caps exercised.

### 2.3 Steady fuel rod

**State.** Done 2026-12-06 on `milestone-2.3`, merged into `milestone-2`; contract frozen
2026-12-06, amended at review: the gas-gap conductance of every iterate is the gas-gap root
(FR-P1), its bisection ending at 1e-10 K or adjacent doubles (FR-P5); unset ring counts, rod
count and node height are input errors (FR-T6). MATPRO verified 2026-12-05, ω_D = 0.42 set
2026-12-06, the BEAVRS fuel rod data approved 2026-12-06 (§1.3). Measured at close against the
reference script (§5), ε_T = 1e-9 K: constant rods within 1e-9 K in 2 iterations (last change
0); Fink T_cl errors 0.1033, 0.0258, 0.00645, 0.00161 K over N_f 5–40, orders 2.0006, 2.0001,
2.0000 (11 iterations, last change ≤ 9.7e-10 K); MATPRO T_ci errors 3.01e-3 to 4.73e-5 K over
N_c 2–16, orders 1.995, 1.999, 2.000 (6 iterations, last change ≤ 4.6e-10 K); He, He–Xe and Xe
gas rods within 7e-12 K in 2 iterations (last change 0; 42, 43, 46 bisections); hand values and
the power split within 1e-12; the reference table regenerates byte-identically. Gates: two
reviewers approved `73805f5` (ledger in §9); `python3 -m tools.ci.local_ci` passed all 14
steps in 1381.4 s, every preset with floating-point traps on in its Debug builds.

**Builds.** `FuelRod`, steady (TM §14.1–§14.4, §14.6–§14.8): the radial mesh in r², the heat
source split with η_c = 0.038 (O10, TM §14.2), the conduction equations with temperature-
dependent conductivity iterated to the fuel rod tolerance of §2.1, gap conductance constant by
default and the gas-gap model of TM §14.8 as an option, the material correlations of TM §14.7
with a constant-property option per material and clamp counting outside their ranges, the
Doppler temperature (14.10) with ω_D from the input, default 0.42 (DM1.2, TM §14.6).

**Contract** (C++ only; no file format changes). Namespace `nts::th`, SI units in every name
(m, W, W m⁻¹, W m⁻³, W m⁻² K⁻¹, W m⁻¹ K⁻¹, K, kg m⁻³). Input errors and the iteration cap
return `std::expected<…, FuelRodError>` with a kind (`invalid_input`, `not_converged`) and a
message naming the quantity, the ring and the value; invariants use `NTS_ASSERT`.

- Material properties (`FuelMaterialProperties`, TM §14.7). Each function returns its value
  and a flag; a temperature outside the range is replaced by the nearest bound and flagged
  (a property clamp); the caller counts.
  - UO₂ conductivity: Kolev Eq. (17.2.34) times 1 − 2.5 P (Eq. (17.2.36)), valid for
    T ≤ 2670 K; above, evaluated at 2670 K and flagged (Kolev's Eq. (17.2.35) is not used).
    Porosity P ∈ [0, 0.4), else `invalid_input`.
  - Porosity from the pellet density: P = 1 − ρ/ρ_TD with ρ_TD = 10 970 kg m⁻³ ×
    (c₁ + c₂T + c₃T² + c₄T³) at T = 293.15 K (Kolev Eq. (17.2.30)), 10 971.14 kg m⁻³; a
    density outside (0.6 ρ_TD, ρ_TD] is `invalid_input`.
  - Zircaloy conductivity: MATPRO-11 Eq. (B-2.1) with c₁ = 2.09e-2, valid for
    300 ≤ T ≤ 1800 K; outside, evaluated at the bound and flagged.
  - Constant option per material: k > 0, never flagged.
  - Heat capacities are not built (transient, milestone 3).
- Gap conductance (`GapConductance`, TM §14.8), referred to the pellet surface.
  - Constant (default): h_gap > 0 from the input; no default in C++ (the problem input sets it
    in 2.4; BEAVRS 1e4 W m⁻² K⁻¹, MC-9).
  - Gas-gap model (option): h_gap = λ_mix(T_g)/δ_eff + σ (T_fs² + T_ci²)(T_fs + T_ci) /
    (1/ε_f + 1/ε_c − 1), the radiation term of Kolev §2.1 item (e) written without the
    division by T_fs − T_ci; T_g = ½(T_fs + T_ci) [OURS]; σ = 5.670374419e-8 W m⁻² K⁻⁴
    (CODATA 2018; Kolev prints 5.7e-8); ε_f, ε_c ∈ (0, 1], defaults 0.8 and 0.9 (item (e));
    δ_eff > 0 from the input (no thermal expansion, gap closure or burnup, TM §14.8).
    λ_i = λ₀ᵢ T_g^{mᵢ} for helium, argon, nitrogen, xenon and krypton (Kolev Table 2.5), λ_mix
    by Mason and Saxena (Kolev §2.1 item (g); the j of the printed first bracket read as k);
    mole fractions ≥ 0 summing to 1 within 1e-12, else `invalid_input`. Not flagged (Table
    2.5 states no range).
- Rod description (`RodMesh`, TM §14.3): R_f > 0, R_ci ≥ R_f, R_co > R_ci, N_f ≥ 1 pellet
  rings and N_c ≥ 1 cladding rings, each of equal area (14.3), cladding nodes at r_j = √s_j.
- Heat source (`PelletHeatSource`, TM (14.2)): from the node thermal power P_T ≥ 0, η_c ∈ [0, 1)
  (default 0.038), N_fr ≥ 1 and h_z > 0: the pellet linear power per rod
  q′ = (1 − η_c) P_T/(N_fr h_z) and the direct heat Q_γ = η_c P_T; uniform q‴ = q′/(π R_f²).
- Steady solve (`SteadyConduction`, TM (14.4)–(14.8), §14.5): given the rod description, the
  materials, the gap, q′ ≥ 0, the bulk temperature T_b > 0 and the wall heat transfer
  coefficient h_w > 0 (in 2.4 the effective coefficient of 2.2's wall result), the tolerance
  ε_T > 0 (default 1e-3 K, §2.1), an iteration cap (default 50) and optional start
  temperatures (N_f + N_c values, each finite and > 0; default T_b everywhere).
  - Iteration m = 1, 2, …: the conductivities of every ring at the temperatures of iterate
    m − 1 (property clamps flagged), h_gap (constant, or the gas-gap root below), the conductances (14.5)–(14.8), the tridiagonal
    system (14.4) at steady state solved directly. Stops when max_i |T_i^m − T_i^{m−1}| ≤ ε_T;
    the cap returns `not_converged` with the last change. The gas-gap model in iterate m
    [OURS]: the gap carries q′ at steady state, so T_ci follows from the wall and cladding
    conductances alone (14.9); h_gap is then the root in T_fs of
    g(T_fs) = (T_fs − T_ci) h_gap(T_fs, T_ci) − q′/(2π R_f), bracketed by [T_ci, T_ci +
    q′/(2π R_f h_gap(T_ci, T_ci))] with the upper end doubled away from T_ci until g ≥ 0, solved
    by bisection to a bracket width ≤ 1e-10 K or adjacent doubles (FR-P5); the bisection count of the last iterate is
    reported. Amended 2026-12-06 at the 2.3 review (FR-P1); before, h_gap of iterate m used T_fs
    and T_ci of iterate m − 1, which cycles for xenon- or krypton-rich fills (pure Xe at
    17.6 kW m⁻¹ alternates between h_gap 238 and 2804 W m⁻² K⁻¹).
  - Derived from the temperatures and conductances of the last solve (TM (14.9), (14.10)):
    T_cl (the heat leaving ring 1 is K_{3/2}(T_1 − T_2), or q′_gap when N_f = 1), T_fs, the
    cladding inner surface T_ci = T_{c,1} + q′_gap ln(r_{c,1}/R_ci)/(2π k_{c,1}) [OURS],
    T_co = T_b + q″_w/h_w, T̄_f, T_D = ω_D T_cl + (1 − ω_D) T_fs with ω_D ∈ [0, 1] (default
    0.42); q′_gap, q′_w = K_w(T_{c,N_c} − T_b), q″_w = q′_w/(2π R_co), the h_gap used.
  - Solution: the ring temperatures, the derived values, iterations and the last change, and
    per correlation (UO₂, Zircaloy) the number of rings clamped in the last solve's properties.
- Files: `src/nts/th/fuel_materials.{hpp,cpp}` (conductivities, porosity, gas conductivities),
  `src/nts/th/fuel_rod.{hpp,cpp}` (mesh, heat source, gap, steady solve); tests
  `tests/unit/th/{fuel_materials,fuel_rod}_test.cpp`; the reference script
  `tools/references/fuel_rod.py` (closed forms, the Kirchhoff transform, the gas-gap fixed
  point and hand values with its own correlations, no engine code), its pytest in
  `tools/references/tests/`, writing `tests/verification/fuel_rod_reference.csv`, read by
  `tests/verification/fuel_rod_test.cpp`.
- Not built: the transient rod and heat capacities (milestone 3), thermal expansion, gap
  closure and burnup effects (out of scope, TM §14.8), a radial power profile, the coupling of
  rods to channels (2.4).

**Acceptance.** The fuel rod cases of §5 at the verification tolerances: closed form with
constant conductivity; observed order 2 with the Fink conductivity in the pellet rings and
with the MATPRO conductivity in the cladding rings; the gas-gap model against hand values and
its fixed point; heat to the coolant equal to the node power (TM §14.5); the material functions
against hand values with their clamp flags at the range bounds; the input errors and the
iteration cap exercised.

### 2.4 Coupled steady state

**State.** Done 2026-12-06 on `milestone-2.4`, merged into `milestone-2`; contract frozen
2026-12-06 (Proposals 4 and 5 adopted the same day), clarified at review: the heated length's
top is z_b plus each heated layer's height in m in layer order (B1, problem input contract §6,
format version 3 kept). Measured at close (dev-gcc, §2.1 verification tolerances on the
verification core: ε_k 1e-12, L2 1e-11, L∞ 1e-10, fields 1e-10, rods 1e-9 K, channel 1e-12):
zero power k 0.973280072752 (297 outer iterations, 66 nodal updates, 66 coupled passes,
residual 3.0e-13); hybrid base k 0.961696528470 (291, 65, 65, 3.2e-13); finite differences
k 0.982122852699 (62 outer iterations, 13 passes, 1.9e-14); second core at verification
tolerances k 1.039922927902 (318, 64, 64, 3.4e-13), mirror symmetric within 1e-10; every §5
coupled row within its tolerance; 1, 2, 4 and 8 threads bit-identical in every convergence-state
member. Second core at production tolerances (ε_k 5e-6, L2 5e-5, L∞ 5e-4, fields 5e-4, rods
1e-3 K): k 1.039924624460 in 9 passes, energy balance within 1e-12. BEAVRS on the present
library, hybrid kernel, production tolerances: HZP k 0.9970101514 (47 outer iterations, 10
nodal updates, 10 passes; moderator density change 1.393e-6, Doppler temperature change
9.009e-6, residual 1.733e-6); HFP with power relaxation 0.5 [OURS] k 0.9861137911 (50, 13, 13;
1.560e-5, 3.162e-4, residual 2.945e-7); power defect 1108.3 pcm; no table clamps; no two-phase
cell; the friction law outside
its range in all 3298 cells, Thom in 695 and nucleate boiling in 407 at HFP (code-path runs, not
validation: the library is the development library). Feedback off (§5 row): all thirteen
end-to-end cases written as version 3 with `feedback` 0 bit-identical with `5c6d678` from
version 2 inputs in k, fluxes, powers and convergence state, `run_record/provenance` aside; the
two Wielandt-shift cases exit 2 in both. Gates: two reviewers approved `acd6465` (ledger in §9);
`python3 -m tools.ci.local_ci` passed all 14 steps in 1844.9 s, every preset with floating-point
traps on in its Debug builds.

**Builds.** `FieldExchange` (TM §18.1, including the reflector nodes' coolant state);
`SteadyCoupledSolve` (TM §18.2 steps 1–4 and 6; step 5, the loop initialization, is milestone
4; step 6 is the adjoint at the coupled state, the initial values of §11.4 are milestone 3);
`ConvergenceTest` (§2.1, Proposal 5); the core energy balance in `BalanceChecks`. The
under-relaxation of node powers (Dem Eq. (6.26)) is available and off by default. Feedback can
be switched off, in which case the node states are stated as in version 2 and every result is
bit-for-bit that of the engine before 2.4.

**Contract.** The file formats are frozen in the contracts; the engine interfaces below.
Neutronic quantities stay in cm; the thermal-hydraulic code stays in SI; the conversion
happens only in the field exchange, through named functions with unit tests
(`metres_from_centimetres`, `square_metres_from_square_centimetres`, …).

- Problem input format version 3 (`docs/contracts/problem_input.md`, written at this freeze),
  replacing version 2; every input writer and test input is migrated in the same commit. The
  `initial_state` document becomes `operating_state`; the setting `feedback` (default 0)
  selects stated node states (version-2 behaviour) or the coupled solve; the reactor gains the
  optional `thermal_hydraulics` group (channel map, heated layers, bypass, assembly types with
  the lattice, grids, losses and fuel rod); the operating state with `feedback` 1 gives the
  system pressure, inlet temperature, core flow and inlet boron; the coupling options join the
  settings with the defaults of §2.1, η_c = 0.038, ω = 0.42, N_f = 20, N_c = 4 [OURS], a cosine
  start, relaxation off and the equal-pressure-drop split. The engine types: `ProblemInput`
  gains `std::optional<ThermalHydraulicDescription> thermal_hydraulics` (SI, the members of
  contract §6 with the porosity derived from the density by `th::porosity_from_density`) and
  `CouplingOptions coupling_options` (contract §8, `bool feedback`); `OperatingState` gains
  `std::optional<CoreConditions> core_conditions` (pressure Pa, inlet temperature K, core flow
  kg s⁻¹, boron ppm), present exactly when `feedback` is 1, and keeps `node_states`, filled with
  the stated states when `feedback` is 0 and empty otherwise. `InputDocument::initial_state`
  becomes `operating_state`.
- Field exchange (`nts::couple`, TM §18.1). `make_core_layout(const Problem&)` derives once,
  from a validated problem: per channel its position, its `th::ChannelDescription` (pitch from
  the node width, cells the heated layers, bottom elevation z_b, the type's grids and losses,
  the friction law of the settings) and its assembly type; the bypass description; per node its
  role (heated: channel and cell; axial reflector below or above a channel; radial reflector
  at a layer); per assembly type the `th::FuelRodDescription` with the settings' ring counts.
  `solve_thermal_hydraulics(problem, layout, node_power_w, previous, parallelism)` takes P_T = P_f per node
  (steady state, TM (12.1) with no decay heat), splits each heated node's power by
  `split_node_power` (TM (14.2)) into wall heat (1 − η_c)P_T and direct heat η_c P_T of its
  cell, runs `distribute_flow` once, then `solve_fuel_rod` per heated node with T_b the cell
  temperature, h_w the cell wall result's effective coefficient and the previous pass's ring
  temperatures as the start (one pass is exact at steady state, TM §18.2 step 3.3). Node
  states: heated nodes T_m, ρ_m of their cell (15.13) and T_D of their rod (14.10); reflector
  nodes the states of TM §18.1 with T_D = T_m; every node C_B = the inlet boron. A sub-solve
  error is a `ThermalHydraulicFailure` naming the channel or node and the sub-solve's message
  (exit status 5). `initial_node_power(problem, layout, shape)`: flat P ∝ V^m over the heated
  nodes; cosine P ∝ V^m (1/h_k) ∫ cos(π (z − z_mid)/H) dz over the node's height, H the heated
  length and z_mid its centre; both scaled to P_th, zero at reflector nodes.
- Steady coupled solve (`solve_coupled_steady_state`, TM §18.2). Step 1: the thermal
  hydraulics at the initial power shape, the cross sections by
  `evaluate_cross_sections(problem, node_states)` (a new overload; the existing one becomes a
  call of it with the stated states), D̂ = 0, k = 1. The eigenvalue hook, used with every kernel
  when `feedback` is 1, runs at each nodal-update point, in order: the nodal update when the
  kernel is nodal (`update_coupling_corrections` with the current cross sections); the node
  powers of the current flux normalized to P_th (TM §3.3), then relaxed, P ← ω P_new +
  (1 − ω) P_old (Dem Eq. (6.26)); the thermal hydraulics; the field changes
  δ_ρ = max_m |Δρ_m|/ρ_m,new and δ_TD = max_m |ΔT_D|/T_D,new over all nodes; the cross sections
  at the new states; D̃ from `make_cmfd_coupling` with the current D̂ kept; reassembly.
  Converged when (4.10) holds at the outer iteration directly after a coupled pass whose two
  field changes were ≤ `field_tolerance`; otherwise the tests passing trigger a further pass.
  Changes to the eigenvalue iteration: `NodalUpdate` gains `fields_converged` and whether D̂
  was updated (so `nodal_updates` stays 0 for finite differences); `ConvergenceState` gains the
  coupled passes, the last δ_ρ and δ_TD and `largest_coupling_correction_ratio`;
  the bracket after an update recomputes ψ = Fφ with the new F (bit-identical when F is
  unchanged); the fissile node set must not change (asserted). A node-power helper is exported
  from `steady_state.hpp` for reuse. With `feedback` 0 no code path changes: results are
  bit-for-bit those of commit `5c6d678`. Rejected before the solve (exit 2, output contract
  §6): a reflector node with κΣ_f > 0 at its initial state. Table clamps of computed states
  are clamped and counted (TM §7.2) whatever `allow_table_clamps`; a converged result with a
  clamp at its final state exits 4.
- Output format version 3 (`docs/contracts/output.md`, written at this freeze): the node
  states always; T_cl, T_fs, T_co per node, the channel group (positions, inlet flows, outlet
  enthalpies, pressure drops, core pressure drop, bypass flow, inlet enthalpy, energy balance)
  and `run_record/coupled_convergence/` with `feedback` 1; `largest_coupling_correction_ratio`;
  every setting under `options/`; `methods/coupling`; `provenance/solve_wall_time` (P8); exit
  status 5.
- Library contract unchanged: the engine reads versions 1 and 2.
- Data (Proposal 4). A subset option of `external/BEAVRS_minimal/library_writer.py` writes,
  from the DM1 development library (format 2, set `beavrs_assemblies`, axes T_D 4, ρ_m 8, T_m 6,
  C_B 6 points), the cross sections of the compositions the second core needs plus one made-up
  reflector composition, constant over the states and labelled made up in its provenance (the
  IAEA two-dimensional PWR benchmark reflector: D₁ 2.0, D₂ 0.3 cm, Σ_a1 1e-6, Σ_a2 0.01, Σ₁₂
  0.04 cm⁻¹, νΣ_f 0; amended 2026-12-06, was Σ_a1 0, which the library contract refuses since
  Σ_a must be positive; the fast removal changes by 2.5e-5 relative), committed in the
  submodule as `second_core_library.hdf5` (≤ 5 MB), then
  the pointer updated here. `tools/inputs/` writes the second core (69 fuel positions of a 9 × 9
  map with three positions excluded at each corner, a reflector ring, quarter-symmetric, a
  bottom and a top reflector layer, heated layers of non-uniform heights in three axial zones,
  two rod-bank compositions placed for 2.5, its own power, flow and bypass) and a small
  verification core on the same library (3 × 3 fuel positions, a reflector ring, a bottom and
  a top reflector layer and four heated layers of non-uniform heights). The BEAVRS input
  writer gains the thermal-hydraulic description and the two operating states of the
  code-path runs: 15 × 15 × 17 nodes, all layers heated, 193 channels, 5 % bypass (spec
  "Performance" table and Source 7; the bypass flow area and wetted perimeter are [OURS]
  placeholders, since this model has no reflector node and no node takes the bypass state),
  2250 psia, 61.5e6 kg h⁻¹, 975 ppm (the present library's only boron); hot zero power 25 MWth
  at 560 °F (Table 21), hot full power 3411 MWth at 561.6 °F (Table 25, the 100 % rows); the
  grids inside the heated length; friction a = 0.204.
- Files: `src/nts/io/problem.{hpp,cpp}` and `problem_thermal_hydraulics.cpp`;
  `src/nts/xs/cross_section_model.{hpp,cpp}`; `src/nts/solve/{eigenvalue,steady_state}.{hpp,cpp}`;
  `src/nts/couple/{field_exchange,coupled_steady_state}.{hpp,cpp}`;
  `src/nts/io/output.{hpp,cpp}`; `app/urus.cpp`; `tools/inputs/{problem_input,cases,beavrs}.py`,
  `tools/inputs/second_core.py` and their tests; tests
  `tests/unit/couple/{field_exchange,coupled_steady_state}_test.cpp`,
  `tests/unit/io/problem_thermal_hydraulics_test.cpp`,
  `tests/verification/coupled_steady_state_test.cpp`, `tests/end_to_end/second_core_test.cpp`,
  and the BEAVRS and `urus` end-to-end tests extended.
- Not built: the loop initialization (milestone 4), the transient initial values (milestone
  3), rods (2.5), critical boron (2.6), xenon and samarium (2.7), cross flow (option, later).

**Acceptance.** The coupled cases of §5 at the verification tolerances on the verification
core and, for symmetry, on the second core; the second core converges at the production
tolerances with its convergence state recorded; BEAVRS at hot zero power and hot full power on
the present library as a code-path exercise (boron fixed at 975 ppm, production tolerances,
clamps and out-of-range counts reported); every problem input error of contract §10 items 8–10
exercised; exit status 5 exercised.

### 2.5 Rod banks

**State.** Done 2026-12-07 on `milestone-2.5` (from `milestone-2`), merged into `milestone-2`;
Proposal 3 adopted the same day with one constant α per absorber zone and group, no α(ζ) table;
contract frozen 2026-12-07 and unchanged at review (every correction implements the frozen
text; TM §8.1 and §8.2 gained round-off notes, RM-3, RM-6, N-R2-1). Measured at close: rodded
fraction and mixing within 1e-15 absolute and 1e-14 relative, the limits bit for bit; the
second core with the AIC bank at step 0 bit-identical with `second_core_rodded_map`, and with
both banks withdrawn bit-identical with `--no-rod-banks`, in k, every node field and both
convergence states (dev-gcc, verification tolerances). AIC sweep (release-gcc `a6f7695`, mixing
unchanged since, 8 threads, production tolerances ε_k 5e-6, L2 5e-5, L∞ 5e-4, fields 5e-4,
rods 1e-3 K, channel 1e-10; B₄C at 200; every run converged, exit 0):

| AIC step | k | Partly rodded nodes | Passes | Outer iterations | Last δk | Residual |
|---|---|---|---|---|---|---|
| 200 | 1.0399246245 | 0 | 9 | 41 | 1.66e-6 | 7.1e-7 |
| 100 | 1.0315017773 | 0 | 10 | 41 | 1.22e-6 | 4.8e-7 |
| 95 | 1.0299075866 | 5 | 10 | 41 | 1.32e-6 | 4.9e-7 |
| 90 | 1.0288373093 | 5 | 10 | 42 | 1.39e-6 | 4.9e-7 |
| 85 | 1.0280723701 | 5 | 10 | 43 | 1.46e-6 | 5.0e-7 |
| 80 | 1.0275001670 | 0 | 10 | 43 | 1.51e-6 | 5.1e-7 |
| 75 | 1.0260887703 | 5 | 11 | 50 | 4.97e-7 | 4.0e-7 |
| 70 | 1.0251610246 | 5 | 11 | 51 | 4.50e-7 | 4.5e-7 |
| 65 | 1.0245087140 | 5 | 11 | 52 | 3.57e-7 | 4.7e-7 |
| 60 | 1.0240273130 | 0 | 11 | 52 | 3.67e-7 | 4.7e-7 |
| 0 | 1.0220206649 | 0 | 11 | 53 | 1.32e-7 | 1.4e-6 |

Step 200 equals the 2.4 production k 1.039924624460 to ten digits. k is non-increasing; the worth
of 5 steps shrinks within each 30 cm node and jumps on entering the next (1.59e-3, 1.07e-3,
7.6e-4, 5.7e-4, then 1.41e-3, …): uncorrected rod cusping, as Proposal 3 expects. The DBC
checker sets a parent to its highest child, so `ControlRods` is `implemented` while its
`CuspingCorrection` stays `planned` (milestone 5). Gates: four review rounds, RodReviewPhysics
approved `d1c1f2b` and RodReviewIO `23dbf4e` (ledger in §9); the clang-tidy findings the first
closing CI run found in the rod tests were fixed in `d95dc90` (mechanical);
`python3 -m tools.ci.local_ci` on `d95dc90` passed all 14 steps in 2240.6 s (dev-gcc 269.5 s,
dev-clang 266.1 s, asan-ubsan-clang 662.3 s, tsan-clang 780.9 s, release-gcc 59.9 s,
clang-tidy 189.3 s; 1684 tests in each Debug preset, 1687 in release-gcc, none failed).

**Builds.** `RodBanks` (TM §8.1): banks of assemblies, step length, tip elevation at step 0,
absorber zones (BEAVRS §2.3.5: B₄C above Ag-In-Cd), the rodded fraction (8.1) per node and
zone. `RoddedMixing` (TM §8.2): (8.2) per zone and group on every reaction cross section and
on 1/(3D), the discontinuity factors of all six faces mixed with the same weights;
w = α ζ with one constant input α per zone and group (Proposal 3 as adopted). `RodKnob`:
constant bank positions; their schedules come with milestone 3. The cusping correction
(`CuspingCorrection`) comes with milestone 5.

**Contract.** The file formats are frozen in the contracts; the engine interfaces below. TM
§8.1 and §8.2 amended at this freeze: the evaluation of the tip and zone elevations and of the
node edges, the constant α with w = ζ at ζ ∈ {0, 1}, the convex form of (8.2), the quantities
it covers and the weights of Σ_12, β_k and λ_k [OURS].

- Problem input format version 3, additive (`docs/contracts/problem_input.md` §6a, §9, §10,
  written at this freeze): the reactor's optional group `rod_banks`, per bank a name, its
  assembly positions, the step length (cm), the tip elevation at step 0 (cm from the `z_minus`
  face), the maximum step, the zone lengths (zone 0 the tip), the rodded input composition of
  each zone and input composition (−1: unchanged), and the optional flux-weighting factor α per
  zone and group in (0, 1], default 1. α sits with the bank, not in the settings as this
  section said before the freeze: every setting is a scalar, and α belongs to an absorber
  material. The control signals document holds `rod_bank_position` (steps), required exactly
  when the reactor has banks. Validation item 10 checks the banks; items 11–13 are the
  operating state, the control signals and the library coverage, which covers every
  composition taking part in a rodded node. The engine types (`src/nts/io/problem.hpp`):
  `RodBank` (the members of §6a, cm; `flux_weighting_factor` filled with 1 when absent) and
  `ControlSignals { std::vector<double> rod_bank_position; }`; `ProblemInput` gains
  `std::vector<RodBank> rod_banks` and `ControlSignals control_signals`.
- Rods (`src/nts/xs/control_rods.hpp`): `tip_elevation_cm(bank, s)`, `rodded_fraction(z_b, z_t,
  z_lo, z_hi)` (TM (8.1)) and `rod_weights(reactor, banks, positions)`, which returns per bank
  the tip elevation and, for every node at a bank position, ζ_a, the applied w_{a,g} and the
  rodded composition of each zone, whether the node is partly rodded, and the count of partly
  rodded nodes. The node edges are the cumulative `width_z` sums in layer order.
- Cross sections (`src/nts/xs/cross_section_model.hpp`): `evaluate_cross_sections` keeps its
  signatures and mixes the rodded nodes (problem input contract §6a): the convex form over
  the compositions taking part, each interpolated at the node's state; D from the mixed
  1/(3D), the removal after mixing, Σ_f only when every composition taking part has it, the
  clamp of each axis the first among them in the order unrodded, zone 0, …; a node with one
  composition taking part takes its interpolated data unchanged. Without rod banks every node
  is evaluated as before, bit for bit.
- Output format version 3, additive (`docs/contracts/output.md` §5a): the root group `rods/`
  with the bank names, positions and tip elevations, ζ and w per zone and node, the count of
  partly rodded nodes and the rod cusping note, which `urus` also prints (P4);
  `methods/rod_mixing`. `write_output` gains `const std::optional<RodOutput>& rods`, with
  `RodOutput` the banks, the positions and the `RodWeights`.
- Problem input writer (`tools/inputs/problem_input.py`): `RodBank` and
  `ReactorDocument.rod_banks`, `ControlSignalsDocument.rod_bank_position`; it writes and does
  not validate.
- Second core (`tools/inputs/second_core.py`) [OURS]: the input compositions gain `A16-AIC`
  (4) and `A16-B4C` (5) of the library set `second_core`. Two banks on the zone-2 A16
  positions of `ROD_BANKS`: `AIC`, one zone of 340 cm of `A16-AIC`; `B4C`, a 20 cm `A16-AIC`
  tip below 320 cm of `A16-B4C` (after BEAVRS §2.3.5). Both: step 1.5 cm, the tip at step 0 at
  20 cm (the bottom of the heated length), maximum step 200 (tip at 320 cm, the top of the
  heated length), α 1, rodded composition only for A16 (−1 for every other composition). The
  cases `second_core` and `second_core_verification` carry both banks at step 200, fully
  withdrawn: every fuel node unrodded, so their results do not change. CLI options
  `--bank-position NAME=STEP` (repeatable) and `--no-rod-banks`; the case
  `second_core_rodded_map` is `second_core` without banks, its map holding `A16-AIC` at the
  `AIC` bank's positions in the heated layers 1–12. `verification_core` keeps no banks.
- Non-goals: the BEAVRS rod inputs (2.8); the cusping correction and the three-node α
  (milestone 5); rod schedules (milestone 3); any change of the thermal-hydraulic channel by
  the rods.

**Acceptance.** The rod cases of §5. Every output with a partly rodded node carries the note
that rod cusping is uncorrected (P4). Every problem input error of contract §10 items 10 and
12 exercised, and the rodded compositions of item 13.

### 2.6 Critical boron

**State.** Done 2026-12-17 on `milestone-2.6` (from `milestone-2`), merged into `milestone-2`;
contract frozen 2026-12-17 and amended at review in text only (problem input §10 items 11 and
14, output §6 `coupled_convergence/`; ledger in §9). Measured at close (verification tolerances
ε_k 1e-12, ε_B 1e-8 ppm, every search converged or ending in the range-end stop as designed):
the infinite medium within 1e-9 ppm of the closed form on its three in-axis rows with finite
differences, NEM and the hybrid kernel, its two out-of-axis rows stopping exactly at the lower
and upper end; pure ANM left out of the infinite medium (§9; accepted by the Captain 2026-12-18) and run on
the heterogeneous case, bit-identical at one and four threads; consistency |k − k_target| ≤
1e-10 on the verification core with `feedback` 0 and 1 and on the second core with `feedback`
1, the found boron independent of the start and the worth estimate within 1e-6 ppm. BEAVRS hot
zero power on the development library (code-path exercise, production tolerances): 962.17 ppm
after 11 steps, k 0.9999989966 converged in 47 outer iterations, 11 coupled passes, no table
clamp (BENCHMARKS, Critical boron search).

**Builds.** `CriticalBoron` (TM §6.3): the secant step (6.1) at each nodal or thermal-hydraulic
update, no outer iterations of its own; the second start point from an input boron-worth
estimate, the step limit, the search kept in the library's boron range and a critical boron
beyond it reported as not converged; the added tests |k − k_target| < ε_k and |ΔC_B| < ε_B.
Settings gain the search switch, k_target (default 1), the worth estimate, the step limit and
ε_B; output gains the critical boron and the search history.

**Contract.** The file formats are frozen in the contracts; the engine interfaces below. TM
§6.3 amended at this freeze: the search range, the slope rule, the step limit and clamp, the
boron test and where it ends the solve, the range-end stop and how the boron reaches the node
states with and without feedback [OURS]. "A result clamped to the library's boron range
reported as an error" became the range-end stop with exit status 3: a clamped boron is never
used, and the output of the stop names the end, which a rejected run could not.

- Problem input format version 3, additive (`docs/contracts/problem_input.md` §7, §8, §10,
  written at this freeze): the critical boron options `critical_boron_search` (0/1, default 0),
  `target_eigenvalue` (default 1), `boron_worth_estimate` (per ppm, default 1e-4),
  `boron_step_limit` (ppm, default 500 [OURS]) and `boron_tolerance` (ppm, default 0.05; 1e-8
  in verification runs, §2.1). With the search on, `boron` is a scalar start point with
  `feedback` 0 and 1, inside the boron search range [C_lo, C_hi] of the bound sets whatever
  `allow_table_clamps` is: validation item 14. The engine types (`src/nts/io/problem.hpp`):
  `CriticalBoronOptions { bool search; double target_eigenvalue, worth_estimate,
  step_limit_ppm, tolerance_ppm; }` in `ProblemInput::critical_boron`, and
  `boron_search_range(library, compositions)` → `std::optional<std::array<double, 2>>`
  (ppm; empty without a boron axis).
- Eigenvalue solve (`src/nts/solve/eigenvalue.hpp`): `NodalUpdateHook` gains `bool
  tests_held`, whether (4.10) held at the outer iteration of the update; `NodalUpdate` gains
  `std::optional<BoronStepRecord> boron_step` (`boron_ppm`, `boron_change_ppm`,
  `eigenvalue_deviation`, `converged`); with a step, (4.10) ends the solve only directly after
  an update whose step passed, and whose coupled pass, when there is one, met the field test.
  `ConvergenceState` gains the last step's record and the step count. The fission source is
  refreshed after an update with a coupled pass or a boron step.
- Search (`src/nts/couple/critical_boron.hpp`, new): `CriticalBoronSearch`, built from the
  options, the range and the start; `step(k_eff, tests_held, fields_converged)` returns the
  next boron, the record and whether the range-end stop applies; `result()` gives the boron,
  the range, the history (per step the boron in effect, k, the next boron, the rule `worth
  estimate` or `secant`, the step limit and the range clamp) and the stop.
  `solve_critical_boron_stated(problem, parallelism)` runs the search with `feedback` 0 and
  returns the steady state, the final cross sections, the node states at the found boron and
  the search result.
- Coupled steady state (`src/nts/couple/coupled_steady_state.hpp`): with the search on, the
  boron of every node state becomes the search's after every thermal-hydraulic solve and at
  the start; `CoupledSteadyState` gains `std::optional<CriticalBoronResult> boron_search`.
- Output format version 3, additive (`docs/contracts/output.md` §5b, §6): the root group
  `critical_boron/`, `methods/boron_search`, the options, the reason of the range-end stop and
  the meaning of `converged`; `classify_run` and `write_output` take the search result.
- Problem input writer (`tools/inputs/problem_input.py`): `CriticalBoronOptions` in the
  settings document. Second core (`tools/inputs/second_core.py`): `--critical-boron` on every
  case. BEAVRS on the development library (`tools/inputs/beavrs_lattice.py`, new) [OURS]: the
  15 × 15 core at the library's assembly pitch, 17 equal layers over the heated length of the
  present library's tally mesh, vacuum faces and no reflector, each fuel assembly the set
  `beavrs_assemblies` composition of its enrichment and burnable-absorber pattern from the
  BEAVRS package, all rods out, hot zero power coupled with the search on from 975 ppm.
- Non-goals: a boron search with xenon (2.7); search in transients (milestone 3); a
  non-uniform boron; any change of the boron axes or of the library.

**Acceptance.** The boron cases of §5 on verification problems and the second core: the
infinite medium against its closed form with `feedback` 0 and every kernel but pure ANM, singular there by construction (TM §5.8; amended 2026-12-18, the Captain's decision, §9); the consistency
case on the verification core with `feedback` 0 and 1 and on the second core with `feedback` 1.
Every problem input error of contract §10 item 14 exercised, and the range-end stop. BEAVRS
hot zero power on the development library as a code-path exercise: a recorded run with its
convergence state, no gate.

### 2.7 Equilibrium xenon and samarium

**State.** Done 2026-12-18 on `milestone-2.7` (from `milestone-2`), merged into `milestone-2`;
contract frozen 2026-12-18 and amended at review: problem input §10 item 15 and output §5 in
text, TM §10.2 with the range-end stop of the poison update [OURS] (ledger in §9). Measured at
close (verification tolerances, every solve converged except the range-end stops provoked by
design): every §5 xenon row within its tolerance (BENCHMARKS, Equilibrium xenon and samarium):
the closed form within 1e-12 on five nodes, two of them skipped; the one-node infinite medium
with finite differences, NEM and the hybrid kernel within 1e-10 in k and 1e-9 in the densities,
its critical boron within 1e-9 ppm; consistency within 1e-10 in k and 1e-8 in flux on the
verification core with `feedback` 0 and 1 and on the second core with `feedback` 1 and the
search (boron within 1e-6 ppm); 1, 2, 4 and 8 threads bit-identical in the whole result; the
poison option none bit-identical to the engine at `14eaea9` on four problems (`h5diff`, the
provenance and wall times excluded), and the hot full power run below bit-identical before and
after the review fixes. BEAVRS hot full power on the development library
(code-path exercise, production tolerances, not a validation): 606.41 ppm after 14 steps, k
0.9999999217, converged in 53 outer iterations (eigenvalue change 1.27e-7, bracket proven),
14 coupled passes (moderator density change 1.14e-5, Doppler 3.39e-4), 14 poison updates, no
node skipped, last xenon change 1.07e-4, energy imbalance 8.4e-16, no table clamp; N_Xe
7.0e14–2.5e15 cm⁻³, N_Sm 7.9e15–1.7e16 cm⁻³. Hot zero power without poisons reproduces 2.6
bit for bit (962.17 ppm). `classify_run` is unchanged: the convergence state carries the
skipped-node rule (the Contract bullet below said it takes the densities).

**Builds.** `XenonSamarium`, equilibrium part (TM §10.1, §10.2, §10.4, §10.5): (10.3)
re-evaluated at every nodal-update point, (10.9) on the absorption cross sections, the poison
options none, equilibrium and input densities; Σ_f, yields, decay constants and microscopic
absorption from the library (L3, L7), mixed in rodded nodes. The densities enter the output.
The second-core library gains the xenon and samarium data (Option A, §9). Time integration
(10.5)–(10.8) is milestone 3.

**Contract.** The file formats are frozen in the contracts; the engine interfaces below. TM
§10.2 amended at this freeze with the steady-state evaluation [OURS]: where the poison update
runs, the flux and data it uses, zero densities at nodes without fission, the skipped poison
node and its effect on (4.10), no density test; TM §8.2 with the mixing of the poison data
(σ^X_ag with w_{a,g}, the yields with w_{a,2}); TM §10.5 with the options this milestone
builds.

- Problem input format version 3, additive (`docs/contracts/problem_input.md` §7, §8, §10,
  written at this freeze): the poison option `xenon_samarium` (`none` default, `equilibrium`,
  `input`); the input densities `xenon_density`, `samarium_density` (cm⁻³, scalar or per
  node, finite and ≥ 0), required with `input` and rejected otherwise, with `feedback` 0 and 1
  alike; validation item 15 (every bound set, rodded ones included, holds σ^Xe and σ^Sm, and
  with `equilibrium` Σ_f1, Σ_f2 and the yields). Engine types (`src/nts/io/problem.hpp`):
  `enum class PoisonOption { none, equilibrium, input }` in `ProblemInput`;
  `OperatingState` gains the per-node `xenon_density_per_cm3` and
  `samarium_density_per_cm3`, empty unless `input`.
- Cross sections (`src/nts/xs/cross_section_model.hpp`): `NodeCrossSections` gains
  `std::optional<PoisonData>` (`xenon_absorption_cm2[2]`, `samarium_absorption_cm2[2]`, the
  yields `[3]` when the sets hold them), present when the poison option is not `none`,
  interpolated at the node state and mixed in a rodded node (TM §8.2). The evaluated Σ_a stays
  poison-free.
- Poisons (`src/nts/xs/poisons.hpp`, new): `PoisonDensities` (per node I-135, Xe-135, Pm-149,
  Sm-149, cm⁻³); `equilibrium_poison_update(cross_sections, absolute_flux, decay_chains,
  densities)` evaluates (10.3) in place under the rules of TM §10.2 and returns a
  `PoisonUpdateRecord { skipped_nodes, xenon_density_change }`; `apply_poison_absorption`
  adds (10.9) to Σ_ag before Σ_rg is formed (TM §7.4 step 3).
- Eigenvalue solve (`src/nts/solve/eigenvalue.hpp`): `NodalUpdate` gains
  `std::optional<PoisonUpdateRecord> poison_update`; with an update, (4.10) ends the solve
  only directly after an update that skipped no node. `ConvergenceState` gains the update
  count and the last record. A poison update alone does not refresh the fission source.
- Stated node states: `solve_critical_boron_stated` becomes `solve_stated_with_updates
  (problem, parallelism)` in `src/nts/couple/stated_steady_state.hpp` (new), the `feedback` 0
  driver for the boron search, the equilibrium option or both, in the order nodal update,
  boron step, poison update (changed at the 2.7 review: was poison update, boron step; the
  order changes no result except on a range-end stop, TM §10.2); it returns the steady state,
  the final cross sections, the node states, the search result and the densities. Clean
  cutover: every caller migrates. A
  `feedback` 0 run with neither keeps `solve_steady_state`, the input densities applied in its
  cross sections.
- Coupled steady state (`src/nts/couple/coupled_steady_state.hpp`): the poison update is item
  4 of TM §18.2 step 3; `CoupledSteadyState` gains `std::optional<PoisonDensities>`.
- Output format version 3, additive (`docs/contracts/output.md` §5, §6): the poison density
  fields, `convergence/poison_updates`, `poison_skipped_nodes`, `xenon_density_change`, the
  meaning of `converged`, `options/xenon_samarium` and `methods/poisons`; `write_output` takes
  the densities (`classify_run` unchanged, the convergence state carrying the rule).
- Second-core library (Option A, §9): in `external/BEAVRS_minimal`, the library writer's
  subset carries `Sigma_f1`, `Sigma_f2`, `fission_yield`, `sigma_a_Xe135`, `sigma_a_Sm149` and
  `decay_chains`, the made-up reflector zeros for them, with a test; committed there, the
  pointer updated here, and `second_core_library.hdf5` regenerated from `devlib_v2.h5` after
  checking that A16, B24, C31, A16-AIC and A16-B4C are unchanged in it, so that every existing
  quantity stays bit-identical (a change goes to the Captain).
- Input writers: `tools/inputs/problem_input.py` gains the poison option and the input
  densities; `tools/inputs/second_core.py` gains `--xenon-samarium {none,equilibrium}`;
  `tools/inputs/beavrs_lattice.py` gains `--state {hzp,hfp}`, hot full power being 3411 MW,
  inlet 561.6 °F, equilibrium xenon and samarium and the search from 975 ppm.
- Non-goals: time integration (10.5)–(10.8) and the transient options (milestone 3); a start
  from an earlier output; stated I-135 and Pm-149; the BEAVRS hot full power comparison with the
  plant (2.8, Proposal 1). Known for 2.8: with poisons on, the DM1.6 reflector sets need the
  poison quantities, zeros allowed (validation item 15).

**Acceptance.** The xenon cases of §5 on verification problems and the second core: the
closed form of the poison update, nodes without fission included; the infinite medium with
`feedback` 0 and every kernel but pure ANM, which is singular there by construction (TM §5.8;
the Captain, 2026-12-18), alone and with the search; consistency on the verification core with
`feedback` 0 and 1 and on the second core with `feedback` 1 and the search; the input
densities; the poison option none unchanged bit for bit; thread count. Every problem input
error of contract §10 items 11 and 15 exercised. BEAVRS hot full power on the development
library as a code-path exercise: a recorded run with its convergence state, no gate.

### 2.8 groundwork: depletion runs for the burnup bias

Built from 2026-12-25 on the Captain's word, ahead of 2.8, so that the runs can follow DM1.6 and
DM2 on banyan. Work in `external/BEAVRS_minimal`: `dm1_sizing/depletion.py` (the runs) and
`dm1_sizing/burnup_bias.py` (the result).

- **What the bias is.** The engine represents 25 EFPD by fresh fuel with equilibrium xenon and
  samarium. For each unrodded composition: $\delta\rho = 1/k_\text{eq} - 1/k_{25}$, with
  $k_\text{eq}$ the lattice calculation of that representation and $k_{25}$ the one of the
  assembly burnt to 25 EFPD; positive when the burnt assembly is the more reactive. The core value
  weights the nine compositions with their number of assemblies. 2.8 applies it as the target
  eigenvalue of the critical boron search, $k_\text{target}=1/(1+\delta\rho)$, so the engine's own
  boron worth turns it into ppm.
- **State.** The sizing nominal state (900 K, 580 K, 0.71187 g/cm³) with 600 ppm, the boron of 21
  to 25 EFPD (BEAVRS Table 25: 609 and 598 ppm), held over the burnup; the core-average power, so
  that a day of the run is an EFPD of the core.
- **`equilibrium` runs** (9). Xe-135 and Sm-149 of TM Eq. (10.3) with the library's yields and decay
  constants, iterated with the flux over four transport solves; the last gives $k_\text{eq}$.
- **`deplete` runs** (9). OpenMC's CE/LI integrator over steps ending at 0.5, 1, 2, 3, 5, 8, 12, 16,
  20, 25 and 30 EFPD (23 solves), the simplified ENDF/B-VII.1 chain of 228 nuclides (ORNL/TM-2016/53,
  thermal branching ratios), energy per fission from the chain. The fuel of an assembly is one
  depletion zone; the absorber glass is three rings of equal area.
- **Sensitivity run** (1). C31-20 with every fuel pin and every absorber rod its own zones: what
  the shared zones hide.
- **Statistics.** 1e7 active histories per solve, as the production library. About 30 pcm on each
  eigenvalue (scaled from the development library), so about 20 pcm, or 2 ppm, on the core value
  [INFERENCE]; it enters the tolerance of §5 as σ.
- **Machine time.** The 228 nuclides make a burn about 4.5 times slower per history than a plain run
  (smoke runs): about 22 hours for a `deplete` run on 16 threads, all 19 runs side by side
  [INFERENCE from 2,000-particle runs; the first run shows the real rate].
- **Pin.** DM1's environment, its own model commit `DEPLETION_MODEL_COMMIT`
  (submodule `91c8bf4`, recorded in `1189fc9`), and its own nuclear
  data: DM1's files plus those of the chain's nuclides, 289 files, manifest
  `df3d565681a93e9283bc2317fb632c76a988cfd5b8b43c5a5ccaba95934273fc`. The builder's materials are
  identical under both sets.
- **Left out.** The spread of assembly powers about the core average, the axial power shape, bank D
  at step 207 and the power history before 25 EFPD (48.6 % to 98.5 %).
- **Acceptance.** Tests pass; smoke runs of every run go through the report; a reviewer approves.
  The Captain approved the run list 2026-12-25; the runs start after DM2's.
  Started 2026-12-28, 08:01 EST, on banyan (`/home/aurja/dm1-depletion`, submodule `ac1cbce`, 19 runners × 16 threads, nice 18).
- **State.** Built and reviewed 2026-12-25; the 19 smoke runs (2,000 particles, laptop) finish and go
  through the report; their values are not data. In them the burnt fuel's xenon and samarium at
  25 EFPD lie within 4 % of the `equilibrium` runs', and the uranium burnt matches the energy
  released.
- **Review ledger.** One reviewer, 2026-12-25, no blocker.

| ID | Finding | Correction | Status |
|---|---|---|---|
| D-N1 | The report read any record it found, a smoke run beside a real one included | It reads the campaign's run list, with the checks of the DM2 writer (record, checksums, pin) | Fixed, tested |
| D-N2 | The error of the sensitivity shift was that of k, not of 1/k | Divided by k² | Fixed, tested |
| D-N3 | The sensitivity run also splits the absorber rods | Text | Fixed |
| D-N4 | OpenMC starts one process per CPU of the machine at each burnup step, whatever the thread count | Limited to the run's threads | Fixed, measured in a smoke run |
| D-N5 | The cost factor comes from small runs | Marked [INFERENCE] | Fixed in text |

### 2.8 groundwork: library albedo, BEAVRS input and comparisons

Built from 2026-12-25 on the Captain's word, ahead of 2.8, while DM1.5 runs. Nothing here reads a
result of DM1.6 or DM2; every run is a code-path exercise.

- **Library albedo.** The boundary condition `library` of problem input contract §4: a face takes
  the albedo of its node's own composition from the library, at the node state (TM §4.2). Engine:
  the cross sections of a node with such a face carry its albedo, and the coupling reads it there.
  Validation item 16. If the first DM1.6 runs give a negative thermal albedo, the options of DM1
  plan §10 go to the Captain and this contract is reopened.
- **BEAVRS input.** The input of 2.8 (Builds, below): the BEAVRS axial mesh, the 64 radial
  reflector positions with their orientations, the axial reflectors, the nine rod banks with
  their positions, hot zero power and hot full power.
- **Comparisons.** Scripts that set the engine's outputs beside the plant and the DM2 reference
  file, with the tolerances of §5 and the convergence state of every run.
- **Tests.** Library albedo: a one-composition slab whose library albedo is constant equals the
  same slab with the kind `albedo` bit for bit, forward and adjoint, for each kernel; an albedo that
  depends on boron and on moderator density gives the k of an input `albedo` at the interpolated
  value; with feedback the final albedo belongs to the final node states; mixed kinds on different
  faces; a rodded outer node keeps the albedo of its own composition; an axis clamp; thread
  count; item 16 for a bounding face and for `exterior`; every earlier input unchanged bit for bit.
- **Non-goals.** Results against the plant or DM2; the tolerance freeze of 2.8; a full 2 × 2
  albedo matrix; two reflector nodes.
- **State.** Contract approved by the Captain 2026-12-25; built 2026-12-25 on `milestone-2.8`.
  - Library albedo: `tests/verification/library_albedo_test.cpp` passes. The BEAVRS lattice, the
    second core, the verification core and BEAVRS on the present library give every output dataset
    outside the provenance bit-identical with the engine at `1940eed`.
  - BEAVRS input: `tools/inputs/beavrs_core.py`. No reflector composition exists for the 16
    corner-only positions; the flat-face factor on their outer face changes k by 0.03 pcm and no
    assembly power by more than 0.004 % against unit factors there (0.5 pcm and 0.08 % on the
    inner face), so no further composition is needed [measured with a made-up reflector]. (2026-12-26: with the factor
    matrix they take a composition of their own without a matrix, `REFLECTOR-CORNER-ONLY`.)
  - Comparisons: `tools/comparisons/beavrs_plant.py`, 28 runs in under 3 minutes on the laptop without
    the two DM2 cases. Exercised on the coarse production library with a made-up reflector whose
    leakage was set by hand to the OpenMC k of the core-map check; every run converged. Nothing in it
    is a result: the critical boron and most bank worths lie within their tolerances, banks A and SE
    150 to 160 pcm low. Hot full power clamps there, since the coarse tier ends at 600 K; the production
    library ends at 650 K.
- **Review ledger.** Two reviewers, 2026-12-25, on `7500c77`: the engine part approved, the input
  and comparison part with one blocker.

| ID | Finding | Correction | Status |
|---|---|---|---|
| F1 (blocker) | The comparison exited 0 when a run had not converged or was clamped: its rows are not judged, which was not counted as a failure | Exit 0 only when every run is valid and every row passes or is only reported; tested on the command | Fixed |
| F2 | Rows against a smoke reference file, or a case that failed its own checks, could pass | Not judged; tested | Fixed |
| F3 | The all-rods-out temperature coefficient took the boron of bank D at step 213 | Its own critical boron run | Fixed |
| F4 | A search that never moves the boron gave a division by zero | σ left out of the tolerance, said in the note; tested | Fixed |
| N1 | With a rod fully in a node on a library face, a clamp of the albedo alone was neither checked nor counted | Library coverage checks the node's own composition there, and its clamp counts; contract §4; tested | Fixed |
| N2 | An albedo becoming zero in both groups left the old coupling correction on a reflective face | The correction goes to zero; tested | Fixed |
| N3 | No test gave the nodes different states | Added | Fixed |
| N4 | Re-review: the comment of N2 says the correction is zero, but it is relaxed to zero | Comment | Fixed after the gates |

  Both reviewers approved `f5afd2b`. After it only that comment and a missing test include changed
  (clang-tidy in the local CI).

- **For 2.8.**
  - Bank worths will come out low with single-assembly rodded data. Diagnosed 2026-12-25 on the
    full-core runs of the present library's sweep (JEFF-4.0; BENCHMARKS, Full-core OpenMC
    reference), at 600 K, 560 K and 0.752 g/cm³: all nine banks 8013 pcm against 8951 ± 59.

    | Change to the input | Worth (pcm) |
    |---|---|
    | None (coarse production library, made-up reflector) | 8013 |
    | Seven other made-up reflectors | 7816–8078 |
    | Four nodes per assembly | 7975 |
    | Cross sections of the full core in every assembly | 8143 |
    | Unit discontinuity factors | 8469 |
    | Both | 8605 |

    So neither the reflector nor the mesh explains it. Factors from an infinite rodded lattice
    (thermal 1.3) account for about 460 pcm and the fast spectrum of a rodded assembly among
    unrodded ones (Σa1 3–5 %, Σ12 3–6 % higher than in the lattice) for about 130; about 350 are
    unexplained. The deficit is 9 to 12 % at the hot states and 16 to 19 % at 293 K. NUREG Table 3-8
    shows the same against the plant: PARCS with 238-group data gives the seven banks 5647 pcm
    against 6042, bank A 374 against 548 and bank SE 342 against 461; the exercise above gave 5451,
    394 and 300. Unit factors are not a remedy, only a cancellation. If the worths fail, the options
    go to the Captain; one is rodded compositions from a model of a rodded assembly among unrodded
    ones, which needs new OpenMC runs.
  - Run time. A coupled BEAVRS run spent nearly all its time in the coolant channels, on one thread.
    Since 2026-12-25 they are solved on the run's threads, one channel per work block, results and
    errors taken in channel order. Laptop, release, hybrid kernel, hot full power / hot zero power,
    solve time: 29.5 / 19.5 s before; 8.0 / 5.4 s on 4 threads, 4.9 / 3.4 s on 8, 3.8 / 2.7 s on 20.
    Every output dataset outside the provenance is bit-identical to the run before the change at
    1, 4, 8 and 20 threads.

  - First run on real reflector data, 2026-12-26: the interim library (DM1 plan §6 DM1.6), a check that
    the code works and not a validation. All 26 runs converged with no clamped state.

    | Quantity | Computed | Plant | Difference | Tolerance |
    |---|---|---|---|---|
    | Critical boron, bank D at step 213 (ppm) | 1003.8 | 975 | 28.8 | 50 |
    | Critical boron, seven banks in (ppm) | 564.4 | 508 | 56.4 | 50 |
    | Critical boron, hot full power (ppm) | 638.2 | 598 | 40.2 | 90 |
    | Bank D (pcm) | 762 | 788 | −26 | 118 |
    | Bank C (pcm) | 1054 | 1203 | −149 | 180 |
    | Bank B (pcm) | 1319 | 1171 | 148 | 176 |
    | Bank A (pcm) | 240 | 548 | −308 | 100 |
    | Bank SE (pcm) | 228 | 461 | −233 | 100 |
    | Bank SD (pcm) | 685 | 772 | −87 | 116 |
    | Bank SC (pcm) | 937 | 1099 | −162 | 165 |
    | All seven banks (pcm) | 5225 | 6042 | −817 | 604 |
    | Temperature coefficient, rods out (pcm/F) | −3.82 | −1.75 | −2.07 | 2 |
    | Temperature coefficient, D in (pcm/F) | −5.23 | −2.75 | −2.48 | 2 |

    The fast diffusion coefficient matters most: uncorrected, boron is 91 to 202 ppm high and bank A
    58 pcm. A more leaking edge raises banks A and SE and lowers boron [measured by raising only the
    reflector's fast coefficient, an inconsistent change]; the same direction as the k excess of the DM1
    slab cases with the corrected coefficient. The reflector data hold at one state, so the temperature
    coefficients lack the reflector's part. The full-core references (DM2) separate power shape from
    rodded data.

  - **CORRECTION, 2026-12-27: the edge results of that night are wrong.** The reflector runs have fuel at 900 K; the
    trial scripts divided their cross sections by lattice data at 600 K, so the "leakage" ratios also held a
    Doppler change. The trial also applied the ratios twice to assemblies with two reflector sides, where the change
    is in fact smaller. This voids, in the items below: the edge and leakage-law rows, the law's coefficients (all
    fits that used reflector runs), the slab's "890 to 1,150 pcm", the trial against the plant (16 of 18 rows) and
    the variants of the critique, which reused the ratios. The rows without an edge correction stand. With both
    sides at 900 K, from the reflector grid:

    | Check | No correction | Edge data, clean | The night's trial |
    |---|---|---|---|
    | Full core, all rods out: k (pcm) | +293 | +196 | −77 |
    | Centre assembly | −19.3 % | −14.8 % | −0.9 % |
    | Assembly power rms | 8.8 % | 6.5 % | 1.9 % |

    (Thermal diffusion coefficient × 1.198, the grid's value at this state, in every column.)
    In the flat-face slab, five states from 0.6 to 0.9 g/cm³ and both fuels: k is 170 to 670 pcm high with lattice
    data, −121 to +85 pcm with the assembly's own data and the matrix. The leakage effect is real but about a third
    of the size claimed, and **the larger part of the core's tilt has no known cause.** At the state of the
    references the ratios of C31 are, for one and two reflector sides: Σ12 0.976 and 0.986, Σa1 0.986 and 0.993,
    Σa2 0.998 and 0.997, νΣf1 0.992 and 0.994, νΣf2 0.998 and 0.996.
  - **Search for the rest of the tilt, 2026-12-27** (prototype scripts, unreviewed; both sides of every ratio at one
    fuel temperature; all rods out; thermal diffusion coefficient × 1.198 throughout). Changes are added one after another:

    | Data in the core | k (pcm) | Centre | Assembly power rms |
    |---|---|---|---|
    | Lattice data | +293 | −19.3 % | 8.8 % |
    | Edge assemblies' own change (reflector grid) | +196 | −14.8 % | 6.5 % |
    | Inner assemblies' change beside their neighbours, factors too (rodded study's unrodded runs, 600 K) | +231 | −15.2 % | 6.9 % |
    | Two-sided edge assemblies changed until the corner model closes | +184 to +193 | −13 % | 5.6 to 5.9 % |

    Neighbours: A16 loses 120 to 240 pcm of its infinite multiplication, the absorber assemblies gain 95 to 345 pcm.
    It does not explain the tilt. The corner model, solved by the engine as a 2 × 2 fuel corner with its
    reflectors, is 166 (C31) and 295 pcm (A16) too high in k with the assemblies' own data, where the flat face
    closes to −74 and −85: the corner's reflector data let too little out. About two thirds of the tilt
    has no known cause.
  - **Bayesian adjustment of the data to the references, 2026-12-27** (the Captain's idea; a diagnosis, never a source of
    library data; prototype `build/interim/adjust2.py`, unreviewed). Gauss-Newton with 118 multipliers: cross sections,
    diffusion coefficients and factors per assembly class, and per reflector position. Start: lattice data with the
    measured edge and neighbour changes. Assumed prior deviations: measured cross sections 0.2 to 0.5 %, diffusion coefficients
    3 %, reflector cross sections 2 to 3 %, matrix 3 to 10 %. Fitted to k, assembly power and both fluxes, all rods out.
    - Fitted: k 0 pcm, power rms 8.1 → 0.4 %. The rodded core, not fitted: k +238 → +1 pcm, centre −19.4 → −4.7 %,
      power rms 8.9 → 1.5 %.
    - Inner assemblies alone cannot do it: k stays +253 pcm.
    - The solution is not unique: edge assemblies alone, or the reflector alone, also bring power to about 1 %. With one data set
      for all flat and one for all corner positions the reflector fluxes stay 4 % off; by position they fit to about 1 %.
    - The largest shifts agree with geometry the adjustment does not know. The reflector models stand at (8,0) and (6,6),
      in pitches from the centre:

      | Position | Barrel steel in the node | In the model used | Adjustment of Σ12 | of Σa2 |
      |---|---|---|---|---|
      | (8,3) flat, last | 24 % | 0 | −6 % | +6 % |
      | (7,5) step | 25 % | 0 | −11 % | +4 % |
      | (7,4) corner beside the flat | 0 | 17 % | +8 % | −8 % |

      So one flat-face and one corner set cannot serve every position (hole H11).
    - Which adjustment moves the tilt (centre −15.2 % at the start, each applied alone): two-sided edge assemblies −7.9 %,
      inner assemblies −11.5 %, one-sided edge assemblies −13.1 %, the whole radial reflector −14.0 %, its cross
      sections alone −15.4 %. The reflector positions are a real error but not the main cause of the tilt.
  - **Literature on the tilt, 2026-12-27.** Read in full where marked F, otherwise abstract or search excerpt only (A).

    | Source | What it says | Bears on |
    |---|---|---|
    | Tahara, Kanagawa, Sekimoto, J. Nucl. Sci. Technol. 37 (2000) 986 (F, in `Resources/`) | One flat and one corner set from one-dimensional models: up to 3.8 % at a corner assembly without boron, 1.0 % at 1,000 ppm. Data by position from the two-dimensional geometry: at most 0.64 %, and nearly independent of the loading. Single out the inner corners (twice the baffle) and the flat position that holds barrel (its node 3) | Corner reflector data; the positions our adjustment found |
    | Bahadir, ANFM 2015 (F, in `Resources/`) | **SIMULATE-5 on BEAVRS itself**, hot zero power, against CASMO5: one-dimensional reflector data −25 pcm, power rms 1.1 %, largest 2.3 %; data by position from a two-dimensional core on a submesh 6 pcm, 0.4 %, 1.0 %. Its tilt is the opposite of ours: centre too high (+1.2 %), edge too low | The crude reflector model costs about 1 %, not 8 % |
    | Choi, Jeong, Kim, KNS Spring Meeting 2025 (F) | Serpent data, flat and L-shaped reflector models against a two-dimensional quarter core: the simple models give a higher reactivity, with thermal flux too high and fast flux too low at the L-shaped interface | Same method and same sign as ours |
    | Park, Park, Energies 18 (2025) 5065 (F to section 2) | Radial reflector data for two established code systems come from a two-dimensional core calculation | Practice |
    | Machach, Hébert, Nucl. Sci. Eng. (2026), in `Resources/` (introduction) | The reflector changes with the azimuthal position; data by position are more accurate, at the cost of simplicity | Our matrix's source |
    | Heo, Kim, Trans. Am. Nucl. Soc. 114 (2016) 761 (A) | Two-group constants of a PWR assembly depend clearly on its position in the core, most when rodded | Edge assemblies |
    | Dall'Osso, J. Nucl. Eng. 6 (2025) 14 (F to section 2.1) | Review of corrections for the assembly's surroundings (rehomogenization, leakage). Lattice data are usually made at a critical spectrum by a buckling search | Edge assemblies; hole H17: ours are not |
    | Serpent 2 and KIKO3DMG, VVER-1200, Nucl. Eng. Des. (2026), S0029549326003560 (A) | Now read (F for the relevant parts, in `Resources/`). The same direction of tilt, mean error 1.7 %, in a uniform core with a homogeneous reflector and no discontinuity factors; the authors name the missing factors | Little: we have the factors |

  - **Mesh test, 2026-12-27** (prototype `build/interim/refine.py`; matrix and side factors only at the assembly
    faces, 1 inside). Rods out, measured edge and neighbour data:

    | Nodes per assembly | Core: k (pcm) | Centre | Power rms | Corner model with own data, A16 / C31 (pcm) | Flat model |
    |---|---|---|---|---|---|
    | 1 × 1 | +231 | −15.2 % | 8.1 % | +295 / +166 | −74 / −85 |
    | 2 × 2 | +187 | −13.3 % | 6.9 % | +57 / +19 | −74 / −85 |
    | 3 × 3 | +184 | −13.1 % | 6.9 % | +52 / +18 | −74 / −85 |

    Without any factor or matrix the solver at 1 × 1 is within 20 pcm and 0.6 % rms of 4 × 4. So the corner's error is
    neither the solver nor the corner's data but the use of the matrix in one large corner node: the writer fits it with a flat
    transverse leakage, the engine uses it with the quadratic one [INFERENCE: this is the mechanism; the error's
    disappearance at 2 × 2 is measured]. It is worth 45 pcm and 2 % at the centre. **About −13 % at the centre and
    +185 pcm stay unexplained**, and the literature says they are ours: SIMULATE-5 has 1 % on this core.
  - **Setup check, 2026-12-27** (`build/interim/setup.py`): at 1,160 points in each of the 193 assemblies, at 225 cm, the DM2 core
    and the lattice model of the composition the engine uses there have the same material, nuclide densities and temperature.
    Loading, orientation, materials, temperatures and dimensions of the fuel are right. Not covered: other heights, the reflector,
    and the step from the runs to the library.
  - **Diffusion coefficients measured in the fuel, 2026-12-27** (`build/interim/dmeas.py`, unreviewed). In the corner runs two
    equal assemblies share a face; the tallied current and the two average fluxes give the coefficient for which the homogeneous
    flux is continuous there. Over the in-scatter P1 value (contract 7.6), six cases, A16 and C31, 0.6 to 1.01 g/cm³:
    fast 1.019 to 1.024 (1.037 at 1.01 g/cm³ and 294 K), σ about 0.005; thermal 1.13 to 1.16, σ 0.03 to 0.05. In the core, all rods
    out, 2 × 2 nodes, measured edge and neighbour data:

    | Fuel diffusion coefficients | k (pcm) | Centre | Power rms |
    |---|---|---|---|
    | In-scatter P1 | +187 | −13.3 % | 6.9 % |
    | Fast × 1.022 | +129 | −9.9 % | 5.3 % |
    | Thermal × 1.14 | +150 | −11.3 % | 5.9 % |
    | Both, as measured | +94 | −8.0 % | 4.3 % |
    | Fast × 1.10, a fit | −58 | +1.4 % | 1.2 % |

    Over all 428 corner runs finished by then (`dmeas_all.py`; none failed): fast 1.0187 ± 0.0003 (A16) and 1.0215 ± 0.0003
    (C31), rising from 1.014 at 0.5 g/cm³ to 1.029 at 1.01, no trend with moderator temperature, 1.022 to 1.018 with boron;
    thermal 1.171 ± 0.002 and 1.160 ± 0.003, 1.19 at 0.5 g/cm³ and 1.15 to 1.17 above. The deviations count the current's tally only;
    the method's own error (one-dimensional solution, quadratic leakage in one node of the pair) is not yet bounded.
    With bank D in, both as measured: +95 pcm, −11.3 %, 4.9 %. The core reacts strongly: 1 % of the fast coefficient moves
    the centre by about 1.5 %. The fitted 9 to 10 % is not measured anywhere and is not to be used; it shows how small the missing
    piece is. Why the P1 value is low is open.
  - **The same coefficient measured along z, 2026-12-27** (`build/interim/daxial.py`, unreviewed): **the fast in-scatter P1 value
    is right there, so the 2 % above is not a general error of it.** In the top-reflector runs two fuel nodes of one
    composition share the face at 382.6 cm. The fuel is uniform along z, so no face factor and no sideways leakage enter. Each
    node takes its own tallied cross sections, the fission source from its balance. 148 finished grid runs (138 A16, 10 C31), none failed:

    | Over in-scatter P1 | Along z | Radially, corner runs |
    |---|---|---|
    | Fast, A16 | 1.0007 ± 0.0008 | 1.0187 ± 0.0003 |
    | Fast, C31 | 1.0025 ± 0.0028 | 1.0215 ± 0.0003 |
    | Fast, 0.5 → 1.01 g/cm³ | 1.007 → 0.989 | 1.014 → 1.029 |
    | Thermal, A16 | 1.086 ± 0.006 | 1.171 ± 0.002 |

    The ± are tally noise. The method's own error is larger: each node alone, against the flux tallied at the face, gives 0.984 (lower) and
    1.011 (upper), so about 1.5 % for the fast value; 1.19 and 1.01 for the thermal one, so 10 %. The lower node holds 2 cm of spacer grid
    and its cross sections drift along z. With lattice cross sections in place of the nodes' own the result was 0.977: the method needs the
    nodes' own data. On an exact made-up slab it returns the coefficient put in.
    Meaning: the corner runs' excess belongs to the radial direction or to their assumption that two equal
    assemblies in different spectra have equal face factors. With the P1 values the fast homogeneous flux jumps by 1.8 % (A16) and 1.7 % (C31) of the
    node average at that face, so a factor difference of that size would do the same as the raised coefficient. The two cannot be
    told apart in the corner runs; the full-core runs, with currents at every face, can test them. **The × 1.022 is
    therefore not proposed as a library correction yet.**
    **Repeated with all 864 axial runs, night of 2026-12-27**, none failed; the bottom runs have no grid at their fuel face. Over
    in-scatter P1, fast: top 1.0018 (A16) and 1.0053 (C31), bottom 1.0056 and 1.0049, each ± 0.0007 from the tallies, 1.010 at 0.5 g/cm³
    to 0.998 at 1.01; thermal 1.083, 1.061, 1.042, 1.025, each ± 0.005. **The × 1.022 is dropped:** it belongs to the face factors, not to the coefficient.
  - **The spectrum's answer to leakage, 2026-12-27** (hole H17; `build/interim/critspec.py`, `leakspec.py`, `lawtest.py`, `lawfuel.py`,
    unreviewed). **The edge ratios of the reflector grid are too small for the core, because the runs leak less than the
    core's edge.** From the fine-group lattice runs, without any fit to a core or reflector run: per unit of fast leakage per
    removal the down-scatter falls by 0.23 and the fast absorption by 0.12, nearly the same in every unrodded assembly.
    - Against cross sections tallied elsewhere (mean change in %):

      | Where | Σ12 tallied | Σ12 predicted | Σa1 tallied | Σa1 predicted |
      |---|---|---|---|---|
      | One assembly in from the reflector, A16, 216 runs | −3.12 | −3.15 | −1.70 | −1.61 |
      | The same, C31, 212 runs | −3.03 | −3.19 | −1.74 | −1.68 |
      | Beside a flat reflector, C31, 216 runs | −2.87 | −3.61 | −1.60 | −1.90 |
      | Beside a corner reflector, C31, 424 nodes | −1.67 | −2.97 | −0.85 | −1.57 |
      | A16 among B24-12 (600 K) | +0.26 | +1.32 | +0.50 | +0.67 |

      It holds one assembly in from the reflector. Beside the reflector the level is off, since neutrons coming back change the spectrum,
      but the change from state to state is followed (correlation 0.99). Between unlike assemblies it overstates Σ12, so it is not used there.
    - At the state of the references the runs leak 0.135 (one reflector side) and 0.108 (two), the core's edge 0.18 in both. Moving
      the tallied ratios by the slope gives Σ12 0.965 and 0.969 in place of 0.976 and 0.986.
    - In the core, 2 × 2 nodes, thermal diffusion coefficient × 1.198, no other change of a coefficient; every run converged:

      | Data | k, rods out (pcm) | Centre | Power rms | k, D in (pcm) | Centre | Power rms |
      |---|---|---|---|---|---|---|
      | Lattice data | +247 | −17.4 % | 9.4 % | +283 | −22.6 % | 10.7 % |
      | Edge as tallied | +152 | −12.8 % | 6.7 % | +171 | −17.7 % | 7.6 % |
      | Edge moved to the core's leakage | +103 | −10.2 % | 5.2 % | +109 | −14.7 % | 5.8 % |
      | And inner assemblies as tallied beside unlike ones, factors too | +137 | −10.7 % | 5.5 % | +138 | −15.0 % | 5.9 % |
      | And D raised by the same spectra | +122 | −10.0 % | 5.1 % | +121 | −14.3 % | 5.5 % |

      With the law in the inner assemblies in place of the tallied data the centre would be −8.4 %; not credited, see above.
    - **About −10 % at the centre and +120 pcm stay unexplained, without the × 1.022 and × 1.14 on the diffusion coefficients.**
    - Proposal 6 option A needs this shift: the edge compositions must be made for the core's leakage, not the
      grid's. The full-core runs hold the edge assemblies at their true leakage and will test the 0.965 and 0.969 directly.
  - **The core from data tallied in place, 2026-12-28: cause of the tilt found** (`build/interim/fullplace.py`, `swap.py`, `swap2.py`,
    `indep.py`, `spectral.py`, `budget.py`, unreviewed). The library's cross sections and side factors come from infinite
    lattices, where nothing leaks and the flux is even; in the core neither holds. Source: the eight full-core radial runs
    (banyan, none failed, k 1.00316 ± 0.00001), averaged and folded over the core's eight symmetries; standard deviation of the centre power 0.13 %, of a node's 0.07 % rms. All engine runs converged
    (eigenvalue 1e-8, fission source 1e-7); one node per assembly, two-dimensional, no feedback. The deviations are against this same run.
    - **The method is right.** With every assembly's and reflector node's data as tallied in its own place, the engine returns the run: k −1 pcm, centre
      −0.30 %, power rms 0.13 %; with each node's balance closed on its currents 0 pcm, −0.02 %, 0.01 %.
    - Library data put in for one kind at a time:

      | Library data used for | k (pcm) | Centre | Power rms |
      |---|---|---|---|
      | Everything | +281 | −19.4 % | 10.0 % |
      | Fuel cross sections | +149 | −13.7 % | 7.0 % |
      | Fuel side factors | +104 | −5.7 % | 2.8 % |
      | of these, at the faces to the reflector only | +88 | −4.9 % | 2.6 % |
      | Fuel diffusion coefficients (thermal × 1.198) | +14 | −0.7 % | 0.3 % |
      | Reflectors | +4 | −0.2 % | 0.3 % |

    - **Three causes, removed one after the other.** Slopes from models outside the core, leakage from the engine's own solution; "in place" means tallied in this core,
      so those rows show what a correction can gain, not one we have.

      | Data | k (pcm) | Centre | Power rms |
      |---|---|---|---|
      | Library | +281 | −19.4 % | 10.0 % |
      | 1. Fuel cross sections follow the assembly's leakage (independent slopes) | +203 | −13.1 % | 6.5 % |
      | 2. Side factors of the fuel at the reflector in place | +113 | −8.5 % | 4.1 % |
      | 3. Cross sections of the assemblies with one-sided absorbers (C31-06, C31-15) in place | +5 | −3.1 % | 1.5 % |
      | All other cross sections in place too | +34 | −1.7 % | 1.0 % |

      1. *Leakage.* Each cross section times 1 + a L1/φ1 + b L2/φ2, L the node's net leakage per volume, the same a and b for every assembly. The slopes come from the rodded
         study's unrodded models (three 3 × 3 groups of unlike assemblies) and the four reflector models at this state, each against library data at its own
         fuel temperature:

         | a, b (cm) | Independent | Fitted to this core |
         |---|---|---|
         | Σa1 | −3.25, +0.13 | −2.99, −0.18 |
         | Σa2 | −0.11, −1.14 | +0.32, −1.09 |
         | Σ12 | −5.43, −0.87 | −5.62, −1.25 |
         | νΣf1 | −1.18, −0.85 | −1.42, −0.98 |
         | νΣf2 | −0.05, −1.65 | −0.04, −1.68 |

         Σ12 at the edge is 0.968 (one side) and 0.971 (two sides) of the library's; 0.965 and 0.969 were predicted.
      2. *Factors at the reflector.* 1.024 fast and 1.087 thermal over the library's (one side), 1.063 and 1.129 (two sides). A form linear in the face
         currents, fitted to the models outside the core, misses the core's factors by 1.5 % and 2.8 %: not usable.
      3. *One-sided absorbers.* More flux falls on the absorber side than in the lattice: Σa2 is 1.2 % (C31-06) and 0.5 % (C31-15) above the leakage form, Σ12 0.8 and 0.5 % below.
         The others lie within 0.4 %. A term in the flux gradient across the assembly is the natural form [INFERENCE, not tried].
    - The thermal-to-fast flux ratio as a third term, as in the later published versions, gains nothing: the thermal balance ties it to Σ12, and with the
      ratio from the engine's own solution the result is the same (−6.9 % with and without, other data in place).
    - References. SIMULATE-5 recomputes the homogenized cross sections and side factors in the core from a two-dimensional multigroup submesh solution, because the
      lattice values "are based on zero net current boundary conditions" (Bahadir et al., ANFM 2009, §2.3 step 2). The leakage form is the published
      albedo-corrected parameterized equivalence constants method (Dall'Osso, J. Nucl. Eng. 6 (2025) 14, §2.1.2, eq. 11, after Kim, Heo, Kim 2017). PARCS has
      no such step in its theory manual [search by keyword].
    - **Proposal 7 (decided by the Captain, 2026-12-28: A; it replaces the approved Proposal 6, option A, never built).** Edge compositions would mend part of causes 1 and 2 and leave the inner assemblies and cause 3.
      A: keep two groups and add the leakage terms, a gradient term for one-sided absorbers and factors for the fuel's faces to the reflector; needs OpenMC runs of
      unlike neighbours over the states. B: the SIMULATE-5 route, a submesh solution in the core. The leakage effect on Σ12 is one of spectrum, so it needs more than two
      groups [INFERENCE], and our lattice runs hold no absorption or scattering by pin: new lattice runs and a new library. Recommended: A.
      A departs from both reference codes: SIMULATE-5 does B, and the PARCS theory manual describes no such correction, its data coming from single-assembly
      calculations (§5.1.2.3). First step: the gradient term and the reflector-face factors, both unproven, are tested on the runs
      at hand, before any engine code or new OpenMC run.
    - Limit of the self-test: the factors tallied in place also absorb the error of diffusion theory. It shows that two-group nodal diffusion with the right data
      returns the run, not that diffusion alone would; cause 2 may hold part of that error.
  - **Option A tested on the runs at hand, 2026-12-28** (`build/interim/parta.py`, `tlshape.py`, `parta2.py`, `parta3.py`, `parta4.py`, unreviewed). Same reference (the
    eight full-core runs), one state, rods out, radial slice. Leakage from the engine's own solution; reflector nodes as tallied in place (library ones move the
    centre by 0.2 %). The runs in the table converged (eigenvalue 1e-8, fission source 1e-7, leakage 1e-7 per cm).

    | Data | 1 × 1: k, centre, rms | 2 × 2: k, centre, rms |
    |---|---|---|
    | Library | +278 pcm, −19.4 %, 10.0 % | +234 pcm, −17.5 %, 9.0 % |
    | Leakage term | +205 pcm, −13.2 %, 6.6 % | not converged |
    | And absorber term | +105 pcm, −8.5 %, 4.1 % | +79 pcm, −7.1 %, 3.3 % |
    | And reflector-face factors from the reflector models | +19 pcm, −4.0 %, 1.8 % | **−13 pcm, −2.2 %, 1.0 %** |
    | Instead each reflector-face factor as tallied in this core | +13 pcm, −3.6 %, 1.6 % | −23 pcm, −1.7 %, 0.8 % |

    - *Absorber term.* Nothing fitted: the change of a cross section is (1 − Σ of C31 / Σ of the assembly) × the distance of the absorbers' centroid from the assembly's
      centre × the relative flux slope of the group; centroids 0.273 (C31-06) and 0.090 per axis (C31-15) of the assembly's width. Misfit of Σa2 from +1.13 to +1.21 %
      down to −0.14 % (C31-06), +0.52 to +0.04 % (C31-15); of Σ12 −0.85 to −0.36 %, −0.50 to −0.30 %. The slope came from the run at 1 × 1 and from the engine at 2 × 2.
    - *Reflector faces.* One factor over the library's on every fuel face to the reflector, 1.035 fast and 1.074 thermal: the mean at the outer faces beside the corner in the
      two corner models. **Chosen after seeing the core's result:** the straight-face models give 0.990 and 1.024, and using those on assemblies with one such face leaves −5.1 %
      and 2.4 % at 2 × 2. In the core the factor runs from 1.006 to 1.119 fast and 1.046 to 1.219 thermal with the place on the stepped edge. Flat or
      extrapolated transverse leakage in the edge nodes makes that spread larger, so the quadratic form stays.
    - *Mesh.* 2 × 2 is worth about 2 % at the centre, 4 × 4 only 0.2 % more. Corrected data need the 2 × 2 mesh.
    - Still to show: other states (rods in, boron, density, burnup) and another loading, a reflector model with a stepped edge to settle the face factor without this core, review.
    - **The two stalled solves explained, 2026-12-28** (`build/interim/stall.py`, `stall2.py`). The hybrid kernel uses NEM in a node whose |1 − k∞/k| is below 0.01, ANM otherwise
      (TM Eq. (5.27)), and chooses again at each nodal update. In both problems eight or more nodes lie within 4e-7 of that limit (0.01), so the
      small change of k from one update moves them to the other kernel, which moves k back: the coupling corrections keep changing by 3.6e-4 and 1.1e-4 at every
      update period tried (1 to 20). With NEM alone, ANM alone, or the limit at 0.001, 0.005, 0.009, 0.011 or 0.02 both converge, in 77 and 60 iterations; k differs
      by at most 1.1 pcm between the two kernels. No wrong result was reported: the engine said "not converged". **Fixed, approved by the Captain 2026-12-28:** a node that enters NEM for the third time in one
      eigenvalue solve keeps it until the solve ends (TM §5.8, departure from PARCS). Proposed was "from the first time"; that would let the poor k of the first iterations fix
      nodes and make the result depend on the path. Both problems converge at every update period, in 78 and 61 iterations at the default one, with k equal within 0.0001 pcm between the periods. Six
      BEAVRS problems are bit-identical with the engine before. A transient takes over the kernels its steady state kept; the review found that without it a null
      transient moved the power (2e-8 in the test slab).
    - **Leakage and absorber terms settled on the short runs, 2026-12-28** (`build/interim/settle.py`, `rodfit.py`, `rodform.py`; now `dm1_sizing/neighbour_coefficients.py`; reviewed; R2, R3, R4: 17 of 17 runs pass every check).
      No core run enters. Fitted: one pair of slopes per cross section for unrodded nodes, from the three 3 × 3 groups of the rodded study at the reference state (27 nodes), and one pair for
      rodded nodes, from the nine rodded middle assemblies (Ag-In-Cd and B4C at the reference state, Ag-In-Cd hot).

      | a, b (cm) | Unrodded | Rodded |
      |---|---|---|
      | Σa1 | −3.52, −0.17 | −3.49, −1.25 |
      | Σa2 | +0.08, −0.98 | +0.60, +0.87 |
      | Σ12 | −5.53, −1.16 | −7.61, −4.84 |
      | νΣf1 | −1.05, −0.85 | 0, −4.18 |
      | νΣf2 | +0.03, −1.61 | +0.02, −1.44 |

      | Largest rms misfit of a cross section | Library | Corrected with these slopes | With slopes of that state's own |
      |---|---|---|---|
      | Unrodded groups, reference state (fitted) | 0.77 % | 0.10 % | — |
      | The same at 0 ppm, 2,000 ppm, cold, hot (not fitted) | 0.78 to 0.90 % | 0.14, 0.14, 0.16, 0.13 % | 0.10, 0.13, 0.09, 0.10 % |
      | Unrodded nodes beside rodded ones (not fitted) | 0.4 to 1.3 % | 0.13 to 0.27 % | — |
      | Rodded nodes (fitted) | up to 9.5 % | 0.42 % | 0.33 % Ag-In-Cd, 0.30 % B4C |
      | A whole fuel left out of the fit, unrodded (largest node) | up to 2.1 % | up to 0.33 % | — |
      | A whole fuel left out of the fit, rodded (largest node) | up to 9.5 % (Σ12), 2.1 % (νΣf1), 4.0 % (Σa1) | up to 1.25, 0.74, 0.56 % | — |

      - *What the data cover.* The 27 unrodded nodes are nine settings, the rest copies by symmetry; |L/φ| up to about 3e-3 per cm. The nine rodded nodes are three fuels, each with nearly one leakage:
        L1/φ1 from −4.6e-3 to −10.8e-3, L2/φ2 from −1.0e-3 to −4.1e-3 per cm, beyond which the form is extrapolated. The first test left out one node, not its fuel, and hid that νΣf1 with both slopes misses
        a fuel it has not seen by 3.3 %, more than the library's 2.1 %; with the thermal slope alone 0.74 %. That form was chosen after seeing this, by the review of 2026-12-28. The rodded Σ12 slopes are known to
        ±0.37 and ±0.92 cm.
      - *One set of slopes serves all states:* those of a state's own gain at most 0.08 %. Rodded nodes need their own pair; with the unrodded one Σ12 stays 1.4 to 3.6 % off.
      - *Absorber term, itself not fitted, beside the fitted leakage slopes, outside the core:* Σa2 needs +1.16 % (C31-06) and +2.11 % (C31-15) in groups made to be steep; leakage and absorber term together
        predict +1.26 and +2.31 %. Σa1 +0.60 and +1.34 % against +0.68 and +1.49 %; Σ12 −0.51 and −0.05 % against −0.42 and −0.36 %, its largest miss 0.31 %; νΣf1 0.00 and +0.17 % against −0.01 and +0.05 %.
      - Not covered: burnt fuel, and leakage along the core's axis, which these radial models do not have.
      - Open: the reflector-face factor, from the quarter cores (R1).
    - **Reflector-face factor, first of four quarter cores, 2026-12-28** (`build/interim/quarteredge.py`, unreviewed; C31, cold, k 1.18929 ± 0.00005). The factor the engine's node solution needs, over the
      library's: mean over the 16 fuel faces at the edge 1.036 fast, 1.081 thermal, against 1.035 and 1.074 chosen before after seeing BEAVRS. It depends on the place: 1.002 to 1.031 and 1.041 to 1.057 on straight
      faces and in inward corners, 1.070 and 1.135, 1.114 and 1.218 on the two faces that end at an outward corner. Faces between fuel assemblies: 1.000 ± 0.004 and ± 0.005. The rule (one mean, or one by place) is chosen
      from all four cores before any BEAVRS run is made with it.
      Second, C31 hot (k 1.19151 ± 0.00006): mean 1.030 and 1.058; straight faces 1.016 to 1.022 and 1.041 to 1.044; outward corners 1.046 and 1.092, 1.072 and 1.124. The straight faces hardly change with the state, the outward corners do.
    - **Rule for the reflector-face factor, chosen 2026-12-28 from the quarter cores alone, before any BEAVRS run with it** (`build/interim/edgerule.py`, unreviewed; four of four runs pass every check). A fuel face to the
      reflector is at an *outward corner* when the outline turns away at one of its ends and goes straight on at the other; every other face (straight, or with an inward corner at an end) is the second class.
      Means over the faces, times the library's factor:

      | Quarter core | Outward corner: fast, thermal (4 faces) | Other: fast, thermal (12 faces) |
      |---|---|---|
      | C31, reference | **1.058, 1.128** | **1.020, 1.047** |
      | A16, reference | 1.073, 1.175 | 1.018, 1.059 |
      | C31, cold | 1.092, 1.177 | 1.018, 1.049 |
      | C31, hot | 1.059, 1.108 | 1.020, 1.042 |

      The bold pair is taken, at every state: the edge of BEAVRS is C31 and C31-06. Its spread within a class is up to 0.017 and 0.034 between faces. Known limits: cold cores (outward corners 0.03 and 0.05 higher) and
      an edge of 1.6 % fuel (0.015 and 0.05 higher). The exam's other loading has 2.4 % fuel at the edge, for which no quarter core ran.
    - **The whole correction on the known core, 2026-12-28** (`build/interim/edgetest.py`; the engine's own correction, radial slice, rods out, reference state, 2 × 2, against the eight full-core runs; converged). With the rule
      as fixed above: k +7 pcm, centre −3.27 %, power rms 1.50 %, largest 3.49 %. Without a factor at the reflector +79 pcm, −7.14 %, 3.29 %, 7.41 %; library data on 1 × 1 +281 pcm, −19.4 %, 10.0 %. One mean of the same
      quarter core would give −1 pcm, −2.91 %, 1.26 %, 2.95 %, the A16 pair −3 pcm, −2.71 %, 1.34 %, 3.54 %: the rule was fixed first and stays. This core was seen while the method was made; only the exam's other loading judges it.
    - **Exam setup, fixed 2026-12-28 before any exam result was compared with the engine** (`build/interim/examengine.py`, the engine at `cab135e`). Everything from the library, nothing from the core it is judged on: fuel and reflector
      compositions of `interim_reference_state.h5` at 600 K, 550 K, 0.8 g/cm³, 975 ppm; thermal diffusion coefficient of the fuel × 1.198 as in every trial since 2026-12-27; the coefficients settled on the short runs, the pair of face
      factors of the rule; the engine's own correction, hybrid kernel, 2 × 2; stepped edge with library reflectors. Judged: k in reactivity, and the logarithm of the assembly powers over the reference's, both normalized to mean 1, its
      standard deviation and largest size over the 193 assemblies. In this setup the known core gives +5 pcm, centre −3.17 %, rms 1.37 %, largest 3.22 % (library data alone on 1 × 1: +281 pcm, −19.45 %, 9.99 %, 21.69 %).
      *The references* (four runs of 500 active batches, submodule `4777b32`): every run passes its checks, the campaign fails one, entropy drift z rms 2.04 against 1.2. It is no trend: fifths of the active batches scatter by one batch sd, the two
      seeds lean opposite ways (correlation of their asymmetries −0.75 and −0.43), and the lean cancels in the mean over the core's eight symmetries. Seeds agree within 7 pcm; σ of the folded power of both seeds 0.20 % (loading) and 0.06 %
      (bank D) rms, of k 3 pcm. Taken as usable for limits of 150 pcm and 2 %.
      **Found on the way:** `production_neighbours.h5` and `beavrs_neighbours_interim.h5` hold the fast diffusion coefficient of `production.h5`, 23 to 25 % too low: they lack the diffusion correction factor. No slice result used them. The full-power
      runs of the acceptance above (668.13 ppm, 674.04 without) did: void as predictions, valid as a check that two starts agree. The final library must carry the corrected fast and thermal coefficients.
    - **Exam result, 2026-12-28: passed on both cores, opened once** (`build/interim/exam.py`; every engine run converged, residuals below 1e-8; limits of the Captain, 150 pcm, 2 % and 5 %, met also without the 2σ):

      | Core | | k (pcm) | Centre | Power rms | Largest |
      |---|---|---|---|---|---|
      | Other loading (2.4 % fuel at the edge) | library data, 1 × 1 | −77 | −6.1 % | 6.56 % | 15.28 % |
      | | **corrected, 2 × 2** | **−40** | **−0.9 %** | **1.22 %** | **3.86 %** |
      | BEAVRS with bank D in | library data, 1 × 1 | +319 | −24.5 % | 10.98 % | 28.03 % |
      | | **corrected, 2 × 2** | **+19** | **−4.5 %** | **1.50 %** | **4.63 %** |
      | | limit with 2σ | 155 and 156 | — | 2.41 and 2.13 % | 5.78 and 5.68 % |

      Bank D's worth 750 pcm against 764. What is left has one shape in all three cores: too little power in the centre, 2 to 4 % too much in the edge assemblies on the flat side. Only the other loading judges the face factor on an unseen edge.
      One radial slice at one state: no burnup, no axial shape, no other temperature or boron.
    - **Finished library, 2026-12-29** (`libraries/beavrs.h5`, submodule `db6ff98`, `dm1_sizing/finish_library.py`; first written from `e0c35e2`, whose file lacked the record of the reflector runs). The lattice set with the neighbour correction, the reflector set, the factors at the reflector, and D1, D2 times the ratio of the
      in-scatter value from fine-group tallies to the two-group average, now at every density, temperature and boron: from the fuel nodes of 864 reflector runs, all 216 states beside both fuels. Fast 1.265 to 1.332, thermal 1.142 to 1.297; largest spread of the two runs
      of a fuel and state 0.3 %. In place of one number for the fast coefficient and none for the thermal. The two libraries without it are in `libraries/superseded/`. On the three slices it repeats the exam: −2, −42, +13 pcm; rms 1.30, 1.20, 1.45 %.
      The four factors at the reflector stand in the tool as numbers; the scripts that made them (`build/interim/quarteredge.py`, `edgerule.py`) are not in the repository.
    - **Full core in 3D against Monte Carlo, 2026-12-29** (DM2 `reference.h5`, uniform state, 2 × 2, engine `cab135e`; both runs converged):

      | Core | k (pcm) | Assembly power rms | Largest | Node power rms (σ of the reference) |
      |---|---|---|---|---|
      | All rods out | +2 | 1.17 % | 3.16 % | 2.50 % (0.73 %) |
      | Bank D in | +11 | 1.37 % | −3.72 % | 2.49 % (0.71 %) |

      Within every proposed tolerance, but the tool judges none: the reference misses its own statistics target (assembly power σ 0.49 and 0.51 % against 0.30 %), a point of DM2 for the Captain.
    - **Plant, 2026-12-29** (`tools/comparisons/beavrs_plant.py`, 26 runs, all converged, no clamp; not yet a validation: the burnup bias is missing and the library unreviewed): 16 of 18 rows pass.
      Critical boron +7, +20, +17, +6, −2 ppm (tolerance 50); worths of D −10, C 0, B +129, A **−146 (fails, 100)**, SE **−114 (fails, 100)**, SD +1, SC −12, all seven −151 pcm; temperature coefficients −0.45, −0.69, −0.11 pcm/F; full power boron +30 ppm.
      B too large and A too small by nearly the same amount: the four banks to A together are 27 pcm low. SE stays low alone. Cause open. Not the mesh (4 × 4: A +2, SE +2 pcm) and not the rodded coefficients of the neighbour correction (the unrodded ones in their place: A +3, SE +2); without the correction A is 290 and SE 270 pcm, so both follow the power shape (`build/interim/worths.py`). No tolerance or datum is touched for it. Proposal to the Captain: the radial slice with D, C, B in, then A, then SE, by Monte Carlo; it separates the engine from the measurement.
    - **Burnup bias, 2026-12-29** (`dm1_sizing/burnup_bias.py`, all 19 depletion runs complete): core average −61.2 ± 15.7 pcm at 25 EFPD, about 6 ppm; from −767 pcm (2.4 %, no absorber rods) to +885 pcm (2.4 %, 16 absorber rods). Zones per pin instead of per ring in C31-20: −32 ± 36 pcm.
    - **Plant with the finished library and the bias, 2026-12-29** (`beavrs.h5`, 26 runs, all converged, no clamp): 16 of 18 rows pass. Full power boron +24.9 ppm (tolerance 52.6), boron swing −18.3 ppm (52.6). Banks A (−146 pcm) and SE (−114 pcm) fail as before; every other row within 0.5 ppm or pcm of the first run.
    - **Banks A and SE in other codes, 2026-12-29** (each with the banks before it in, pcm): the measurement stands, the engine is low.

      | Bank | Measured | Eight Monte Carlo codes (Forget, IAEA event 302) | nTRACER (Ryu 2015) | VERA | Polaris-PARCS (OSTI 2583839) | PARCS, 238 groups (NUREG/IA-0529) | urus |
      |---|---|---|---|---|---|---|---|
      | B | 1171 | 1148 to 1230 | 1230 | — | 1213 | 1302 | 1300 |
      | A | 548 | 496 to 578 | 535 | 579 | 615 | 374 | 402 |
      | SE | 461 | 473 to 544 | 455 | 488 | 526 | 342 | 347 |

      One published nodal solution has our pattern almost exactly, another does not. **The Captain, 2026-12-29:** Monte Carlo slices with D, C, B in, then A, then SE, are approved, on banyan after the burnup runs. The 0.5 % statistics of the full-core reference suffice: its rows may be judged.
    - **Cause of the misses of A and SE found, 2026-12-29: the boron of the comparison, not the engine.** `beavrs_plant.py` takes every bank at 975 ppm, as NUREG/IA-0529 does (its Table 3-8 says so, and misses the same two banks). In the plant boron falls from 975 to 508 ppm as the banks go in (BEAVRS Table 22). In 3D at hot zero power, each bank at the mean of the engine's critical borons before and after it (one-off, `build/interim/worthdil.py`; every run converged):

      | Bank | Measured (pcm) | At 975 ppm | At the mean critical boron | Off | At the boron before, after |
      |---|---|---|---|---|---|
      | D | 788 | 778 | 774 | −14 | 779, 770 |
      | C | 1203 | 1203 | 1230 | +27 | 1217, 1243 |
      | B | 1171 | 1300 | 1219 | +48 | 1240, 1197 |
      | A | 548 | 402 | 550 | +2 | 538, 563 |
      | SE | 461 | 347 | 466 | +5 | 458, 474 |
      | SD | 772 | 773 | 776 | +4 | 776, 775 |
      | SC | 1099 | 1087 | 1095 | −4 | 1098, 1092 |

      All seven 6110 against 6042 pcm. That the plant measured by dilution is an [INFERENCE] from Table 22; the specification does not say how. **Decided by the Captain, 2026-12-29:** the comparison takes the mean critical boron from now on; found after the result, tolerances unchanged (§5).
    - **Monte Carlo slices with the banks in, 2026-12-29** (campaign `banks`, two seeds each; 600 K, 550 K, 0.8 g/cm³, 975 ppm; `build/interim/banks.py`): worths of C, B, A, SE 1016, 1308, 204, 181 (± 4) pcm, engine 1029, 1325, 197, 193; k within 22 pcm, assembly power rms 0.9 to 1.1 %, largest 3.5 %. The rodded data and the neighbour correction hold with four and five banks in, at this state. A and SE depend strongly on the state: in the engine A goes from 197 to 407 pcm between 0.80 and 0.74 g/cm³, and to 524 at 743 kg/m³ and 750 ppm.
      Every run passes its checks, the campaign fails one, entropy drift z rms 1.70 against 1.2, as the exam did: the check takes batches as independent, and here they are correlated over 14 to 117 batches. With that counted the largest drift is 1.2 σ (`build/interim/bankent.py`); the seeds agree within 5.4 pcm in k and 0.34 % rms in assembly power (centre with A in: 1.2 %). The runs are used on that evidence.
    - **Contract of the correction, second part, frozen 2026-12-28.** TM §7.7; library: the optional dataset `reflector_face_factor` of a lattice set, `[2, 2]` (outward corner, other; fast, thermal), with the neighbour correction's
      setting switching both. *Acceptance of the build:* the classes of the BEAVRS outline (16 outward corners, 44 other faces in a layer) and of a layout with every kind of end, against a list by hand; the slice above reproduced
      within 1 pcm and 0.02 %; bit-identical without the dataset; a face between fuel nodes, the axial faces and the inner faces of a divided assembly unchanged.
      *Built 2026-12-28.* The engine's own classes and factors give the slice above with no difference in k or in any assembly's power (`build/interim/edgeengine.py`, one-off); BEAVRS problems bit-identical without the dataset.
      **Changed after the freeze** (2026-12-28, found while the tests were written): at a reflective bounding face the outline goes on as its mirror image; as frozen, a quarter core between mirrors would have got other classes
      than the whole core. Stated with it: no factor on the outside of the map (already implied), a mirror through the middle of an assembly not recognized, the set a rodded node takes $e$ from. BEAVRS is solved whole here.
      The review of `cfb3994` found no fault in the engine and did not approve: this change was not named as one, and no committed test went through the cross-section evaluation. Now one does, with every factor of a small core against
      a list by hand, in assemblies and in 2 × 2 solve nodes. **Accepted by the Captain, 2026-12-28:** the slice of the acceptance as a one-off check. *Caveat:* no committed test repeats the engine against the prototype on the BEAVRS slice (within 1 pcm and 0.02 %), nor the BEAVRS problems bit-identical without the dataset; a later change that breaks only these would show in no gate. The scripts are not kept in git.
    - **Contract of the correction, first part, frozen 2026-12-28.** TM §7.6 (7.6), departure D7; library contract §3.3 (two optional quantities); problem input §8 (on when the library holds the
      data, needs two nodes per assembly side); output §6 (its change is tested for convergence). The coefficients are written for all states alike; a rodded composition carries the rodded pair. Leakage
      along the axis counts like any other, though the models behind the coefficients leak sideways only [INFERENCE: the effect is one of the neutrons' spectrum, not of direction; DM2 will show it].
      Fixed fuel temperature, density and boron do not enter the coefficients. The reflector-face factor is the second part, frozen after R1 and before the exam is opened.
      *Acceptance of the build:* bit-identical results without the data; a uniform infinite core (no leakage, even flux) unchanged by the data within the solve's tolerance; with invented coefficients on
      a small core, the brackets recomputed from the output's own fluxes and k by an independent script within ten times the tolerance; k and powers independent of the update period and of the start within
      1 pcm and 1e-4; the prototype's core (radial slice, 2 × 2) reproduced within 5 pcm and 0.1 % in every assembly.
      *Built 2026-12-28.* Nine BEAVRS problems bit-identical without the data. The equation is checked in a test that works out leakage, flux rise, coefficients and rodded shares by itself, for 2 and 3 nodes a side; it fails
      for a wrong rise, mixing or group. **Changed after the freeze:** the acceptance asked for a script reading the output, which does not hold the corrected cross sections; the test takes its place. The result does
      not depend on the update period, on the start of a boron search (also from an end of its range) or of a coupled solve. Full power with xenon and boron search on the interim library: two starts agree within
      1e-7 in every node's power and 3e-5 ppm; 84 outer iterations instead of 74. The prototype's core is a one-off check, not a committed test (`build/interim/protoengine.py`): every printed digit equal, +79 pcm, centre −7.14 %,
      rms 3.29 % with the library's factors at the reflector; −13 pcm, −2.24 %, 0.99 % with 1.035 and 1.074.
      Approved on `0b640a5` and submodule `4777b32`. **Accepted by the Captain, 2026-12-28:** the test in place of the script, and the prototype's core as a one-off check. *Caveat:* as for the second part, the committed tests cover the equation on a small core with invented coefficients, not the BEAVRS slice.
      Two reviewers on `e708367` did not approve: acceptance not covered by tests, a boron search that could stop at a range end before the correction had acted, a rodded coefficient that did not carry over; all corrected.
      The reflector library is rewritten: `reflector-final` links the 1,726 runs that passed and the two repeats with 240 warm-up batches, not the two that failed; the file names the repeats.
    - **New OpenMC runs, approved by the Captain 2026-12-28.** Radial slices, ENDF/B-VII.1. Reference state: 600 K, 550 K, 0.8 g/cm³, 975 ppm.

      | Set | Runs | Settles | Cost |
      |---|---|---|---|
      | R1 Quarter core filled with one assembly type: A16 and C31 at the reference state, C31 also cold and hot | 4 | The reflector-face factor on the stepped edge, without this core's loading | 4 × 7 h on 32 threads [INFERENCE from the full-core rate] |
      | R2 The three unrodded 3 × 3 groups of the rodded study at 0 ppm, 2,000 ppm, cold and hot | 12 | Whether the leakage slopes change with the state | 12 × 1 h on 16 threads |
      | R3 The three groups with Ag-In-Cd rods, hot; at the reference state they exist | 3 | The same for rodded assemblies | 3 × 1 h on 16 threads |
      | R4 3 × 3 groups with C31-06 and with C31-15 in the middle, rodded assemblies opposite the absorbers | 2 | The absorber term, outside the core | 2 × 1 h on 16 threads |
      | R5 Two test cores never used for fitting: another loading of the same assemblies, and BEAVRS with bank D in; two seeds each | 4 | Whether the finished correction holds | 4 × 12 h on 32 threads |
      | R6 The two reflector-grid runs over the entropy limit, with a longer warm-up | 2 | Closes DM1.6's two failures | below 1 h |

      Cold: 294 K, 1.01 g/cm³, 975 ppm. Hot: fuel 1,200 K, water 600 K at 0.71187 g/cm³, 975 ppm; a point of the production grid, not a physical full-power state.
      **Started 2026-12-28, 08:48 EST** on banyan (`/home/aurja/dm1-neighbours`, submodule `f57ae8f`; campaigns `quarter`, `neighbours`, `reflector-repeat`, `exam`):
      R1 to R4 first with the ten long burnup runs paused, then those resumed beside R1 and R6, R5 after R1. Models reviewed; blocker: R1 had 6e7 active histories, too
      few for a face factor to 0.3 %, now 3e8. **Only the other loading judges the reflector-face factor unseen**: BEAVRS with bank D in has the edge of the core the factor was
      chosen on. No burnup runs in this list: the library holds fresh fuel only. R5 is judged once, with everything fixed before it is opened; its tolerance is to be frozen with the contract.
  - **Nodes per assembly in the engine, 2026-12-27.** Built (`c0d47ad`, `e1810b9`), reviewed: approved without
    blockers, five notes, all corrected (counts in the output contract, DBC rows, missing tests, the poison
    rule in TM §10.2, a needless copy). With one node per assembly six BEAVRS cases (hot zero power, hot full
    power with xenon, with finite differences too, the uniform state, with the adjoint too, the lattice) are bit-identical with the engine at `b7aeee8`
    outside the provenance and the new dataset. Hot full power with xenon converges: 638.21, 636.58 and 636.51 ppm with 1, 2 and 3.
    The adjoint of the uniform core on the interim library is not positive (1,344 entries, exit status 3), before the change as after it: open.

    Interim reflector library, all 26 runs converged on both meshes, uncorrected data, not a validation: 14 of 18 rows pass with 2 × 2, 12 with 1 × 1.
    Still failing: bank A 262 (548 pcm), bank SE 248 (461), all banks 5,352 (6,042), temperature coefficient with D in −5.08 (−2.75 pcm/°F).
    Against DM2 (not judged, the reference misses its own precision check): k +345 → +298 pcm and +377 → +334 with D in; assembly
    power rms relative to each assembly 11.0 → 10.0 % and 12.2 → 11.2 %.
  - **Against the full-core references, night of 2026-12-26 to 27.** Library `interim_reference_state.h5` (no
    interpolation: assemblies and reflectors at the state of the references). Every engine run converged.

    | Case | k (pcm) | Assembly power rms | Centre assembly | Bank D worth (751 pcm) |
    |---|---|---|---|---|
    | As predicted before the references were known | +344 | 9.9 % | −21.8 % | 714 |
    | Thermal diffusion coefficient corrected too | +300 | 8.9 % | −19.7 % | — |
    | Edge assemblies with the cross sections of the slab runs | −71 | 1.9 % | −1.2 % | — |
    | Leakage law in every fuel node (prototype) | −14 | 2.0 % | −3.2 % | 758 |

    With bank D in the law gives −21 pcm and 2.4 % against +377 and 11.5 %. Differences are in reactivity and
    against the octant mean of the reference. The axial shape agrees within about 1 % but in the 5 cm bottom layer
    (−9 to −11 %) and the topmost layer (+2 % with the law).
    In the measure of §5 (differences relative to each assembly's own power): rms 11.0 and 12.2 % as predicted, 2.1
    and 2.3 % with the law, against the proposed 3.0 %; largest 22.5 and 27.3 %, then 6.2 and 6.3 %, against 5.4
    and 5.2 %, still outside.
  - **Cause of the tilt.** Assembly cross sections come from an infinite lattice. Where fast neutrons leak out they
    leave before slowing down, and the effective down-scatter falls: 3 % in an assembly beside the reflector.
    In the flat-face slabs the engine's data are 890 to 1,150 pcm too high in k, and 30 pcm with the edge
    assembly's own cross sections. In 33 assembly positions (flat-face and corner runs, rodded assembly
    study) the change of each cross section is linear in the node's leakage per removal,
    $\ell_1=L_1/(\Sigma_{r1}\phi_1)$ and $\ell_2=L_2/(\Sigma_{a2}\phi_2)$:

    | Per unit of | $\Sigma_{12}$ | $\Sigma_{a1}$ | $\Sigma_{a2}$ | $\nu\Sigma_{f1}$ | $\nu\Sigma_{f2}$ |
    |---|---|---|---|---|---|
    | $\ell_1$, unrodded | −0.195 | −0.011 | −0.019 | −0.039 | −0.020 |
    | $\ell_2$, unrodded | −0.113 | 0.082 | −0.100 | −0.072 | −0.144 |
    | $\ell_1$, rodded | −0.212 | −0.097 | 0.018 | −0.001 | 0.003 |
    | $\ell_2$, rodded | −0.599 | −0.162 | 0.089 | −0.441 | −0.177 |

    The rms change of $\Sigma_{12}$ in the 27 unrodded positions is 1.5 % before and 0.28 % after the fit; in the six
    rodded ones 7.1 % and 0.56 %, where two numbers per quantity fit six points, so the split between
    $\ell_1$ and $\ell_2$ is uncertain there.
  - **Plant comparison** with the edge assemblies' cross sections shifted by the slab's ratios (interim nominal
    library, thermal coefficient × 1.17; a trial, not a validation): 16 of 18 rows pass, 12 before. Critical boron
    within 14 ppm in all five configurations; seven banks 5,756 of 6,042 pcm; temperature coefficients within 1.3
    pcm/°F. Bank A 406 (548) and SE 348 (461) still fail; NUREG's PARCS gives 374 and 342. The ratios were taken at
    0.8 g/cm³ and used at every state, so part of the agreement may be luck.
  - **Status.** Prototype scripts outside the engine (`build/interim/`, not kept in git), unreviewed. The
    numbers are to be made again by reviewed code before anything rests on them.

  - **Critique, 2026-12-27** (an independent critic; he reproduced every number and ran variants). The cause stands at the
    core's edge: the slabs close with the edge assembly's own cross sections, the edge assemblies' thermal to fast
    flux ratio is 3.3 % off the reference without the correction and 0.3 % with it, and no plausible diffusion
    coefficient gives the tilt. The law as a general relation does not stand:

    | Variant, all rods out | k (pcm) | Assembly power rms |
    |---|---|---|
    | The law in every node | −14 | 2.0 % |
    | In the 56 assemblies touching the reflector only | +10 | 2.5 % |
    | In all other assemblies only | +283 | 8.4 % |
    | Coefficients from the rodded study's positions alone | +184 | 5.9 % |
    | Coefficients from the reflector runs alone | −124 | 2.5 % |
    | Leakage limited to the range of the runs | +19 | 3.7 % |

    Core edge nodes leak more (0.16 to 0.18 per removal) than the slab runs that measured the effect (0.13),
    because those are not critical. The fast absorption changes in opposite directions beside a reflector and
    beside fuel. Fuel data were never tallied in the axial models.

#### Proposal 6: how the leakage effect enters (option A approved by the Captain, 2026-12-27)

**The approval rests on the trial voided above; it goes back to the Captain with the clean numbers.**
Approved as a temporary measure: the holes stay logged (DM1 plan §12) and the runs are made again once the code is
fully built.

PARCS's manual has no such correction in its two-group kernel. SIMULATE-5 computes each node's cross sections again
with its actual leakage, on a finer mesh inside the assembly (Studsvik paper, section 2.3), and its results change little
with the number of groups. (Corrected 2026-12-27; the first version said it sees the effect through many groups, and
recommended B.)

| Option | What | For | Against |
|---|---|---|---|
| A (recommended, for 2.8) | Extra compositions for the assemblies at the reflector: the library's data times the change measured in the reflector grid that is running, at all 216 states, one and two reflector sides apart | What the evidence supports: −71 pcm and 1.8 % relative rms in the trial with constant ratios. No engine change, no departure, no new method to verify | The core's edge only. The grid's slabs leak less than a critical core's edge; the size of that is to be checked with a few runs near k = 1 |
| B | The law in the engine, every fuel node by its own leakage | Would act everywhere and in transients | Not proven outside the edge, see the critique; a departure from PARCS [OURS] |
| C | Cross sections recomputed in the engine from a finer solution with the actual leakage, as SIMULATE-5 | The reference method; no fitted law | A large piece of work, milestone 5 at the earliest; whether two groups suffice for the slowing-down spectrum is open |

With A, the edge assemblies of BEAVRS are C31 and C31-06, and the grid has C31 beside the reflector. The ratios are taken
at 900 K fuel and assumed the same at other fuel temperatures. The axial ends stay uncorrected.

### 2.8 BEAVRS at the beginning of cycle 1, milestone gate

**Result, 2026-12-29** (`tools/comparisons/beavrs_plant.py` and engine at `cb73d90`, clean, `--validation`, library `beavrs.h5`
sha256 `148521e6…`, 2 × 2 nodes per assembly, burnup bias −61.2 ± 15.7 pcm; 50 runs, all converged at the production
tolerances, no clamp): **18 of 18 plant rows and 6 of 6 full-core rows pass**, the
six on a reference whose failed statistics check the Captain accepted (assembly power σ 0.49 and 0.51 %, target 0.30 %).
Last column: PARCS with 238- and 44-group data (NUREG/IA-0529 Tables 3-4, 3-6 to 3-8), listed and not compared; its bank
worths are at 975 ppm, and their total is our sum of its table.

| Quantity | Computed | Reference | Off | Tolerance | PARCS 238, 44 groups |
|---|---|---|---|---|---|
| Critical boron, D at step 213 (ppm) | 981.6 | 975 | +6.6 | 50 | 958, 915 |
| D in | 922.0 | 902 | +20.0 | 50 | 896, 849 |
| D, C in | 826.9 | 810 | +16.9 | 50 | 798, 739 |
| D, C, B, A in | 692.1 | 686 | +6.1 | 50 | 657, 585 |
| All seven in | 506.3 | 508 | −1.7 | 50 | 472, 379 |
| Worth of D (pcm) | 774 | 788 | −14 | 118 | 762, 822 |
| C | 1230 | 1203 | +27 | 180 | 1149, 1295 |
| B | 1219 | 1171 | +48 | 176 | 1302, 1399 |
| A | 550 | 548 | +2 | 100 | 374, 451 |
| SE | 466 | 461 | +5 | 100 | 342, 386 |
| SD | 776 | 772 | +4 | 116 | 745, 816 |
| SC | 1095 | 1099 | −4 | 165 | 973, 1103 |
| All seven | 6110 | 6042 | +68 | 604 | 5647, 6272 |
| Temperature coefficient, rods out (pcm/°F) | −2.20 | −1.75 | −0.45 | 2 | — |
| D in | −3.44 | −2.75 | −0.69 | 2 | — |
| D, C in | −8.12 | −8.01 | −0.11 | 2 | — |
| Full power boron, 25 EFPD (ppm) | 622.9 | 598 | +24.9 | 52.6 | — |
| Boron swing, zero to full power (ppm) | 358.7 | 377 | −18.3 | 52.6 | — |

| Full core in 3D against OpenMC | k (pcm; limit 153) | Assembly power rms (limit) | Largest (limit) | Node power rms, reported |
|---|---|---|---|---|
| All rods out | +2 | 1.17 % (2.98) | 3.16 % (6.37) | 2.50 % |
| Bank D in | +11 | 1.37 % (3.01) | −3.72 % (5.22) | 2.49 % |

Power defect, reported: moderator 248, Doppler 918, xenon 2858, samarium 565 pcm. *Known limits of the evidence:*
(1) the bank-worth rule was changed after the result at 975 ppm was known; at 975 ppm, A misses by −146 and SE by
−114 pcm and the count is 16 of 18. (2) The neighbour correction and the reflector-face factors were developed with
both cores of DM2 in view (corrected 2026-12-29; was: the rods-out core only), so neither is an independent test; the two exam cores are, in a radial slice at one state, and only the other loading for the reflector-face factors. (3) Partial
insertions carry the uncorrected cusping error (Proposal 3). (4) The beginning of the cycle only. (5) The full-core
reference misses its own statistics target, as above; its σ widens the limits. (6) The full-core cases are at one uniform
state, without spacer grids.

*Run time (P8), 2026-12-29:* hot full power with search, xenon and samarium, 2 × 2 nodes per assembly, `release-gcc`,
i7-1370P laptop, engine `cb73d90`, one run at a time, two of each (`build/interim/p8/`): solve time 20.8 s with 1 thread,
4.5 s with 8, 3.8 s with 20 (5.6 s in the campaign, two runs side by side); k = 1.0006124, equal in every printed digit at
the three thread counts; 56 outer iterations, 19 coupled passes, dk 3.2e-9, dL∞ 3.7e-6, residual 8.3e-9.

*DM1:* the closing checks C1 to C4 hold on `beavrs.h5` (DM1 plan, DM1.7); only the Zenodo record is open, the
Captain's. She ordered 2.8 closed on 2026-12-29 knowing the bank-worth result; 2.8 does not wait for that record.

**State.** Done 2026-12-29 on `milestone-3`, with the milestone 2 gate on snapshot `240c29c`; results above, gate record in `CURRENT_PROJECT_STATE.md` §3. The Captain, 2026-12-26: it
closes on the corrected DM1 library, without waiting for the second production library (DM3, Project
plan §4). A §5 row that still fails goes to her as an exception with its cause shown; no tolerance is
loosened.

**Builds.** The BEAVRS inputs on the production library with the reflector models, on the
BEAVRS axial mesh (DEFINITIONS; the Captain's decision of 2026-12-23): a bottom reflector layer
of 21.50364 cm from 15.24436 cm in the BEAVRS frame, the `z_minus` face of the input; heated
layers of 5.08 cm, 5 × 20.32 cm and 13 × 19.92923 cm over the active fuel 36.748–402.508 cm; a
top reflector layer of 21.50364 cm. The fully inserted tip (41.828 cm) and the Ag-In-Cd/B₄C
interface at full insertion (143.428 cm) lie on layer boundaries, so the fully inserted bank
worths of §5 carry no cusping error; in the input frame the tip at step 0 is at 26.58364 cm,
with 1.58193 cm per step, 228 steps and absorber zones of 101.6 cm (Ag-In-Cd) and 259.08 cm
(B₄C). Partial insertions are not on boundaries: bank D at step 213 (hot zero power) puts the
tip at 0.19 and at step 207 (hot full power) at 0.67 of layer 18 from its bottom, with the
cusping error of Proposal 3. Grid 8 (centre 413.485 cm) lies above the fuel and drops out of
the heated layers. The 5.08 cm layer carries the noisiest DM2 node references. Hot zero power
at 25 MWth, inlet 560 °F, 61.5e6 kg/h with 5 % bypass (BEAVRS
Table 21), xenon and samarium none (TM §10.5); hot full power at the Table 25 point of
Proposal 1. The core map uses the library frame (library contract §7.5): BEAVRS row 1 at y+
(north), column R at x− (west); each 6- and 15-absorber position names the rotated
composition of its BEAVRS pattern (C31-06S at K-1, C31-15SE at N-3). The runs of §5's
validation rows, the DM2 comparisons and the run time.

**Acceptance.** §5 and §6.

## 4. Contract freeze and status flips

As in milestone 1 plan §4. When a sub-milestone's session starts its contract freezes and its
nodes become `partial` in the same commit; when it closes they become `implemented`, or
`planned` if deferred. A node this milestone builds only in part stays `partial` until the rest
is built: `XenonSamarium` (time integration, milestone 3), `ControlRods` (cusping correction,
milestone 5), `CoreThermalHydraulics` and `Closures` (transient and two-phase parts, milestones
3 and 5), `Coupling` (transient step, milestone 3), `BalanceChecks` (loop energy, milestone 4).
A contract change after freeze needs a new format version unless it is additive.

## 5. Benchmarks, references and tolerances

Verification cases run at the verification tolerances of §2.1, validation cases at the
production ones; every result carries its convergence state.

| Case | Reference | Tolerance | Justification |
|---|---|---|---|
| IAPWS-IF97 verification tables | The release's tables (regions 1, 2, 4, backward equations) and those of the transport releases | Every printed digit: half a unit in the last printed place | The tables are computed values rounded to 9 significant digits; a correct double-precision evaluation reproduces them |
| Backward consistency | h(p, T(p, h)) | 1e-12 max(\|h\|, R T) after the Newton steps | TM §16.1: energy balances close to round-off. The floor R T (h/(RT) = τγ_τ is IF97's own scale) keeps the test meaningful where h passes through zero near 273.15 K |
| Round trip T → h → T | T(p, h(p, T)) over the envelope, liquid and vapour, including the states on the saturation line | 1e-8 K | The stop test bounds the error by 1e-12 × 3.2e6 J kg⁻¹ / c_p ≥ 1.8e3 J kg⁻¹ K⁻¹, 1.8e-9 K; Newton converges quadratically, so the observed error is round-off |
| Round trip p → T_sat → p | p_sat(T_sat(p)) from p_sat(273.15 K) to 16.5 MPa | 1e-12 relative | Eqs. (30) and (31) solve the same quadratic (IF97 §8.1); only round-off remains |
| (∂ρ/∂p)_T against a central difference of ρ(p) | IF97 region 1 at (3 MPa, 500 K) and region 2 at (3.5 kPa, 700 K), Table 5 and 15 states | 1e-6 relative | Supplementary: the binding check is R15-11 Tables 7 and 8 at printed digits. Step 1e-3 p: truncation about (Δp/p)²/6 times a dimensionless third derivative, ~1e-7; round-off below 1e-9 for ρ correct to an ulp, about 5e-9 for 100 ulp |
| Eq. (26) column j = 3 of R15-11 (400–600 kg m⁻³, no printed value) | ζ(T_R, ρ) 1e-6 relative on both sides of ρ̄ = 1.242236025 and 1.863354037 | Relative jump below 1% | The release's piecewise fit jumps 0.17% and 0.12% there; a wrong exponent or sign of a Table 6 coefficient gives a jump above 1% (a digit error of 0.01 moves it 0.15–1.5%, so small errors pass). The coefficients were checked entry by entry in review |
| Subregion 2b backward equation below the B2bc line | T₂b(p, h(p, T)) at 4.1, 4.3, 4.5 MPa, T_sat + 1 K to 800 K | 10 mK | IF97 Table 23: the tolerated \|ΔT\| of Eq. (23); the release's maximum over its test states is 9.6 mK. The envelope's T(p, h) adds Newton steps to 1e-12 |
| Channel energy balance | Σ Q_k against W (h_out − h_in), per channel and core | 1e-12 relative | (15.8) is a telescoping sum; only round-off remains |
| Enthalpy rise | h_out = h_in + P/W for any axial power shape | 1e-12 relative | Same |
| Pressure-drop terms | Reference script: acceleration, gravity, friction and form loss of (15.9), the inlet and outlet losses, the edge pressures and the cell states, evaluated independently on one heated channel (BEAVRS lattice, non-uniform cells, a grid on a cell edge) | 1e-10 relative per term and in total | Same formulas, independent code; the margin covers the converged pressure sweep (1e-12) |
| Flow split | The reference script's root of (15.15) by Newton with a forward-difference Jacobian, stopped at a max-norm residual of 1e-13 (Δp_i − Δp_c over Δp_c, mass balance over W_core/n; amended at the 2.2 review from "1e-14 (scipy)": 1e-14 is below the round-off of the channel Δp and the iteration does not reach it; finding CC-3/F6), four channels with different loss coefficients, isothermal and heated; the reference's own Δp_i agree to 1e-12 (pytest) | 1e-10 relative per channel flow and in Δp_c | 100 times the verification flow-split tolerance, 1000 times the reference's residual |
| Flow split, identical channels | Equal flows | 1e-14 relative | Identical channels go through identical arithmetic; only the sum's round-off remains |
| Flow split, form losses only | W_i ∝ K_i^(−1/2): isothermal, one cell 1 mm high, total loss coefficients 2 to 10 | 1e-3 relative (plausibility, not verification) | Changed at the 2.2 freeze from 1e-10: the density changes with the pressure, Δρ/ρ about 1e-4 between channels, and friction, f Δz/D_h ≈ 1e-3 against K ≥ 2, shifts the ratio by up to 3e-4, so the law holds only to that order |
| Node moderator temperature, axial refinement | Cosine power shape, 4 to 32 cells, the exact T at the exact cell-mean enthalpy, error in the cell-height-weighted root mean square over cells | Observed order 2 ± 0.1 | TM §15.6: the box scheme is second order. Changed at the 2.2 freeze from an unstated norm: in the maximum norm the cell nearest the end moves towards the end as the mesh is refined, and the order from 4 to 8 cells is 1.90 for the enthalpy alone; in the root mean square it is 1.98 |
| Closures | Friction factor, Dittus–Boelter (16.1), Thom (16.2), the wall temperature and the onset heat flux at stated states, by hand in the reference script; range flags just inside and outside each range bound | 1e-12 relative; the onset of nucleate boiling at the predicted heat flux within 1e-10; flags exact | Closed forms |
| Fuel rod, constant conductivity | Closed form, Kolev Eqs. (2.6), (2.18), (2.31), (2.35); TM §19.1 row 5 | T_cl, T_fs, T_ci, T̄_f and T_D within 1e-9 K for N_f = 1, 2, 5, 10 and N_c = 1, 3 | The discretization is exact for constant k (TM §19.1 row 5); 1e-9 K is the rod tolerance, and with constant properties the second iterate repeats the first |
| Fuel rod, Fink conductivity | Conductivity integral (Kirchhoff transform) solved at 1e-13 in the reference script; zero porosity; constant cladding conductivity and gap conductance, whose parts are exact | Observed order 2 ± 0.1 of the T_cl error over N_f = 5, 10, 20, 40; T_cl error ≤ 0.01 K at 20 rings; T_fs within 1e-9 K | TM §19.1 row 5: 0.0075 K at 20 rings, order 2. Freeze-time prototype at 17.6 kW m⁻¹, BEAVRS radii, P = 0: 0.103, 0.0258, 0.0065, 0.0016 K, orders 2.0006, 2.0001, 2.0000; T_fs within 3e-12 K. Zero porosity stated at the 2.3 verification: a reference table built with the BEAVRS porosity 0.0600 lowers k by 15 % and gives 0.181, 0.0453, 0.0113, 0.0028 K (order 2; engine and prototype agree to 4e-12 K), above the bound the prototype justified. The porosity factor is checked by the fuel materials row |
| Fuel rod, MATPRO cladding | Kirchhoff transform over the cladding in the reference script; constant pellet conductivity | Observed order 2 ± 0.1 of the T_ci error over N_c = 2, 4, 8, 16 | Added at the 2.3 freeze: the log form (14.6) with ring conductivities is second order [INFERENCE]; prototype: 3.0e-3, 7.6e-4, 1.9e-4, 4.7e-5 K, orders 1.995, 1.999, 2.000 |
| Gas-gap model | Reference script: λ of helium and of a helium–xenon mixture (Mason–Saxena) and h_gap at stated temperatures, including T_fs = T_ci; the rod's fixed point with constant conductivities for helium, helium–xenon and xenon fills, a scalar root in T_fs at 1e-13 | Hand values 1e-12 relative; fixed point 1e-7 K | Added at the 2.3 freeze. Closed forms; the fixed point is 100 times the rod tolerance, since the iteration stops on the change, not the error. Xenon fill added at the 2.3 review (FR-P1): the lagged gap conductance cycled on it |
| Fuel rod heat balance | q′_w against q′ (TM §14.5); N_fr h_z q′ + Q_γ against P_T | 1e-12 relative | Steady state: an identity up to round-off, since both sides of every face use the same conductance |
| Fuel materials | UO₂ and Zircaloy conductivities, porosity from density for the three BEAVRS fuels, by hand in the reference script; flags just inside and outside 300, 1800 and 2670 K | 1e-12 relative; flags exact | Added at the 2.3 freeze. Closed forms |
| Zero-power limit | Verification core at P_th = 1e-6 W: every node's T_D against its T_m, every heated cell's T_m against T(p_cell, h_in); then k and node flux against a fixed-state solve (`feedback` 0) with the coupled run's node states stated | T_D − T_m and T_m − T(p_cell, h_in) within 1e-9 K; 1e-10 in k; 1e-9 relative per node flux | At 1e-6 W the rod's temperature rise is about 2e-11 K and the coolant's enthalpy rise about 1e-8 J kg⁻¹, so the thermal state is the inlet state at the local pressure. Changed at the 2.4 freeze from "the inlet state": ρ varies by about 1.5e-4 relative with the cell pressure, so a uniform inlet state is not the zero-power state. 100 × ε_k |
| Consistency at power | The verification core at power, converged at the verification tolerances: a fixed-state solve with the coupled run's output node states stated | 1e-10 in k; 1e-8 relative per node flux | Added at the 2.4 freeze: the returned states belong to the returned flux. The fields are converged to 1e-10 relative, which moves the cross sections, so k, by about that much; 100 × ε_k |
| Coupled state independent of iteration | The verification core with N_upd 2, 5, 10, relaxation off and 0.5, flat and cosine start, the hybrid and the finite-difference kernels each against its own runs | 1e-10 in k; 1e-8 relative in node power, T_D, ρ_m | Fixed point unchanged (TM §18.2); 100 × the verification tolerances |
| Core energy balance | Σ node thermal power against Σ channel heat plus bypass heat (output `energy_balance`), verification core, second core and both BEAVRS states | 1e-12 relative | TM §14.5 and (15.8): the cells receive (1 − η_c)P_T + η_c P_T, and (15.8) telescopes |
| Mirror symmetry, second core | The mirrored solution, verification tolerances | 1e-10 relative per node field (power, T_D, T_m, ρ_m, rod temperatures) and per channel flow; 1e-10 in k | As milestone 1 |
| Feedback off | The end-to-end problems of milestone 1 (IAEA 3D finite difference and hybrid, BEAVRS on the present library) written as version 3 with `feedback` 0, against the outputs of the engine at `5c6d678` from version 2 inputs | Bit-identical k, fluxes, powers and convergence state | Added at the 2.4 freeze: no code path of a stated-state run changes. Checked once on the closing snapshot, recorded in the State |
| Thread count, coupled | The verification core with `feedback` 1 at 1, 2, 4 and 8 threads | Bit-identical k, fields, channel results and convergence state | Added at the 2.4 freeze: coding standards §6, deterministic reductions |
| Reflector states and initial shapes | The field exchange on a hand layout: axial reflector nodes below and above, radial reflector nodes with and without a bypass; the flat and cosine shapes against their closed forms | States equal (bit for bit) to the edge or cell state the rule names; shapes 1e-14 relative, their sums P_th within 1e-14 | Added at the 2.4 freeze: copies, and closed-form integrals of a cosine |
| Rodded fraction | (8.1) by hand: tip on a node boundary, inside a node, two zones in one node, withdrawn above the core, a zone reaching below the `z_minus` face; tip elevation z_tip(0) + s Δz_step | Exact (1e-15 absolute) | Arithmetic on the input elevations |
| Rodded mixing limits | ζ = 0 and 1 against the unrodded and rodded compositions (bit for bit, TM §8.2); flat flux at half insertion against half ΔΣ (TM Appendix C item 5); α ≠ 1 at ζ = 1/2 against w = α/2 by hand, two zones in one node, every quantity of TM §8.2 including the six faces' discontinuity factors | 1e-14 relative; the limits bit for bit | One multiply-add per entry; the limits copy one composition |
| Fully inserted bank | Second core, bank `AIC` at step 0, against `second_core_rodded_map` (the rodded composition in the map) | Bit-identical k, fluxes, node states and convergence state | Same cross sections, same solve. Added at the 2.5 freeze: bit identity holds at any tolerances, so the production ones are used |
| Withdrawn banks | Second core with both banks at step 200 against the same core without banks (`--no-rod-banks`) | Bit-identical k, fluxes, node states and convergence state | Added at the 2.5 freeze: a withdrawn bank leaves every fuel node unrodded, and the rods change no other code path |
| k against bank position | Second core at the production tolerances, bank `AIC` from step 100 to 60 in steps of 5 (tip 170 to 110 cm, through layers 5 and 6), `B4C` at 200 | k non-increasing with insertion; the cusp note present exactly at the positions with the tip inside a node (not steps 60, 80, 100), no tolerance on its size | P4: the cusping error is known and uncorrected until milestone 5. Successive positions differ by tens of pcm [INFERENCE], far above ε_k = 5e-6 |
| Critical boron, infinite medium | Closed form: k∞ linear in Σ_a(C_B), library data linear in boron | 1e-9 ppm | Multilinear tables reproduce linear data exactly (milestone 1 §5); the test data make the worth ≥ 1e-2 per ppm at a root inside the axis, so ε_k = 1e-12 bounds the boron error near 1e-10 ppm (ε_B = 1e-8 ppm bounds the last step, not the error); a root below or above the axis must stop exactly at that end (added 2026-12-17) |
| Critical boron, consistency | A fixed-boron run at the found concentration | |k − k_target| ≤ 1e-10; the found C_B independent of start and worth estimate within 1e-6 ppm | 100 × ε_k and 100 × ε_B |
| Equilibrium xenon and samarium, closed form | (10.3) by hand in the reference script `tools/references/xenon_equilibrium.py` from stated fluxes, Σ_f, yields, decay constants and microscopic absorption: nodes with fission at several flux levels, a node without fission, an undefined node (a flux entry ≤ 0, and a_Sm = 0) | 1e-12 relative per node; the node without fission exactly 0; the undefined node keeps its densities and is counted | Closed form, a few operations per node. Changed at the 2.7 freeze from "(10.3) from the run's node fluxes and data": the run's densities belong to the flux of the last update, which the final flux differs from by up to the convergence change, so 1e-12 against the output flux cannot hold; the run is checked by the consistency row |
| Xenon feedback, infinite medium | Scalar root of k∞(N_Xe(φ(P))) at a given power density, reference script at 1e-14; `feedback` 0; finite differences, NEM, hybrid (pure ANM is singular there by construction, TM §5.8) | 1e-10 in k; densities 1e-9 relative | 100 × ε_k. The densities depend on φ₂/φ₁, converged to ε_L∞ = 1e-10, and on the flux level, fixed by P; 10 × ε_L∞ |
| Xenon with the critical boron search, infinite medium | The nested root: boron at which k∞(C_B, N_Xe(φ(P, C_B))) = k_target, reference script at 1e-14 | 1e-9 ppm | As the critical boron infinite-medium row |
| Equilibrium xenon, consistency | A run with input densities, the equilibrium run's output N_Xe and N_Sm stated: verification core with `feedback` 0 and 1, second core with `feedback` 1 and the search | 1e-10 in k; 1e-8 relative per node flux; with the search the found boron within 1e-6 ppm | Added at the 2.7 freeze: the output densities belong to the output flux. They come from the flux of the last update, which the final flux differs from by up to ε_L∞; 100 × the verification tolerances, as the consistency-at-power row |
| Input densities | Verification core with `feedback` 0: stated N_Xe, N_Sm against a fixture library whose Σ_ag holds σ^Xe_ag N_Xe + σ^Sm_ag N_Sm already | 1e-10 in k; 1e-8 relative per node flux | Added at the 2.7 freeze: the same absorption summed in another order; only round-off differs |
| Poison option none | The 2.6 end-to-end problems (verification core, second core, BEAVRS hot zero power on the development library) against the outputs of the engine at `14eaea9` | Bit-identical k, fluxes, node states and convergence state | Added at the 2.7 freeze: no code path of a run without poisons changes. Checked once on the closing snapshot, recorded in the State |
| Thread count, poisons | The verification core with equilibrium xenon and samarium, `feedback` 1, at 1, 2, 4 and 8 threads | Bit-identical k, fields, densities and convergence state | Added at the 2.7 freeze: coding standards §6 |
| BEAVRS hot zero power critical boron (validation) | BEAVRS Table 21 and Table 22: 975 ppm at bank D step 213; 902, 810, 686 and 508 ppm in the rodded configurations | ±50 ppm each | The industry acceptance criterion NUREG §3.3.1 cites (its reference [25]); the same in ML030700584 and BAW-10242(NP). The production library's statistical part is about 3 ppm [INFERENCE: about 30 pcm on k, √10 below the development library's 95 pcm, at 10.8 pcm/ppm]. Bank D at step 213 is partly inserted in the top node; NUREG Tables 3-4 and 3-5 show 2–3 ppm between it and all rods out, so the uncorrected cusping is small against 50 ppm |
| BEAVRS bank worths (validation) | BEAVRS Table 22: seven banks in the insertion sequence, 461 to 1203 pcm. **Changed 2026-12-29 by the Captain, after the result at 975 ppm was known (A and SE outside; §3, cause of the misses):** each bank is computed with the boron at the mean of the engine's critical borons before and after its insertion, everything else equal; the total is the sum of the seven. Boron falls from 975 to 508 ppm in Table 22 as the banks go in; that the plant measured by dilution is an [INFERENCE]. Until then: at 975 ppm as NUREG Table 3-8 does; these worths stay in the report, listed and not judged. The tolerances are unchanged | Each bank ±15 % or ±100 pcm, the larger; the total of all seven ±10 % | The criteria U.S. plants apply between measured and predicted worths: each bank within 15 % or 100 pcm, whichever is greater (ML030700584, ML030420421), the total within 10 % (ML020020227; at least 90 % of predicted in the first two). Fully inserted tips sit on node boundaries, so no cusping error |
| BEAVRS isothermal temperature coefficients (validation) | BEAVRS Table 22: −1.75, −2.75 and −8.01 pcm/°F (all rods out; D in; C and D in) | ±2 pcm/°F | The criterion of ML030700584, ML030420421 and BAW-10242(NP), ±2 pcm/°F; North Anna Unit 1 (ML020020227) allows ±3. Central difference over ±2.5 °F about 560 °F at constant boron; its truncation error is second order and far below the tolerance [INFERENCE] |
| BEAVRS hot full power boron (validation, Proposal 1) | BEAVRS Table 25, 25 EFPD: 598 ppm at 98.5 % power, bank D step 207, inlet 561.5 °F | The computed burnup bias subtracted, ±(50 ppm + 2σ of the bias estimate) (Proposal 1). Without the depletion runs: ±90 ppm, labelled indicative | 50 ppm as above. The burnup bias: samarium at roughly 85–90 % of equilibrium at 25 EFPD (about 10 ppm [INFERENCE]) and 25 EFPD of absorber and fuel depletion; Table 24 rises 39 ppm between 4 and 31 EFPD, which sets the 40 ppm scale of the bias without depletion runs [INFERENCE: a data-derived scale, not a bound] |
| BEAVRS power defect (validation) | The boron swing between hot zero power (975 ppm, Table 22) and hot full power (598 ppm, Table 25): 377 ppm. The computed power defect is reported split into Doppler, moderator, xenon and samarium parts | The computed swing within the hot full power tolerance above | The swing is the measurable form of the power defect plus xenon and samarium. Systematic library and reflector errors common to both states cancel in part [INFERENCE], so the 50 ppm criterion applies once, plus the burnup bias |
| NUREG PARCS results | NUREG Tables 3-4 to 3-8 (PARCS with 238- and 44-group SCALE data) | Listed beside the plant comparison, not compared | A different library; the plant is the reference |
| DM2 node references | DM2 full-core OpenMC solutions at uniform states, node powers and eigenvalue with their standard deviations | Proposed: k within 300 pcm; assembly power RMS ≤ 2 % and largest ≤ 5 %, each widened by 2σ of the reference. Frozen with the 2.8 contract, before any run, once DM2's statistics are known | [INFERENCE] the size of nodal-method errors with single-assembly data and no pin-power reconstruction; the Captain fixes the values at the 2.8 freeze. **Frozen for the exam by the Captain, 2026-12-28 ("fine for now"), before any exam result was opened:** k within 150 pcm, assembly power rms ≤ 2 % and largest ≤ 5 %, each widened by 2σ of the reference. She holds 150 pcm to be a wide margin still; to be looked at again with the exam's results, for later comparisons only, never for this exam. The values were set knowing the known core (+7 pcm, 1.50 %, 3.49 %). Read in the papers, 2026-12-28. Nodal code against Monte Carlo on BEAVRS: PARCS and Serpent at most 3 ppm of boron (some 30 pcm [INFERENCE, 10.8 pcm/ppm]) and 2.5 % rms; the scales of its three power maps end between 4.4 and 6.5 %, the best one at −5.0 and +4.4 % (Suk, Nuclear Days 2026, poster, p. 45; the best of over 320 reflector models or all of them: not said). ARES and Serpent largest mid-plane error 1.6 % with data made with 2.5 assembly widths of neighbours; about 3 % with half a width for the edge types, too low in the centre and too high at the edge as here; failed with single-assembly data for all (Leppänen and Mattila, doi 10.1080/00223131.2015.1027516, §3, Fig. 1); no k given. Against plants, nuclear data included: mean −100 pcm, standard deviation 219 pcm, 95/95 limit ±440 pcm or ±41 ppm; BEAVRS at hot zero power −17, −6, −15, −31 and −44 ppm (Polaris and PARCS, doi 10.3390/jne5030017, Tables 3 and 4) **For the DM2 cases, 2026-12-29:** the same frozen limits, 150 pcm instead of the proposed 300 (tightened; the results, +2 and +11 pcm, were known). Their one failed reference check, assembly power σ 0.49 and 0.51 % against a target of 0.30 %, was accepted by the Captain the same day; the comparison names it as accepted on its command line and in the report. |
| BEAVRS hot full power run time (P8) | None | Recorded, no target | P8: the target is set before milestone 6 |

## 6. Gate

On one verified snapshot: every preset builds and its tests pass; the whole physics suite
(`ctest --preset physics`) passes, then the local CI passes; every
§5 case passes, or is reported as not run with its missing reference (Project plan §2 item 2;
a skipped case is never counted as passed); every capability ran on the second core; the
BEAVRS hot full power run time is recorded with the machine, preset, thread count and the
convergence state; reviewers approve the snapshot (AGENTS.md Review), with one gate reviewer
who checks that every "Closes on" item and every §5 case has passing evidence on the final
snapshot and that this plan, `CURRENT_PROJECT_STATE.md` and the DBC agree; DBC statuses
flipped (§4), `CODE.md`, `TESTS.md`, `BENCHMARKS.md` and `DEFINITIONS.md` current and the
checker passing; `CURRENT_PROJECT_STATE.md` and Project plan §3 marked; throwaway scripts
removed.

## 7. Workflow per sub-milestone

As in milestone 1 plan §7, with `milestone-2` branched from `main` when this plan is approved
and sub-milestone branches `milestone-2.<k>` from `milestone-2`, merged with `git merge
--no-ff`. At each sub-milestone close the orchestrator reasons which physics tests the
sub-milestone's changes can plausibly affect, records why, runs exactly those (`ctest --preset
physics -R <regex>`), then the local CI on the snapshot that wraps it up; 2.8, the last, runs
the whole physics suite instead (Coding standards §8; the Captain's decision, 2026-12-07).
Usage guard at every batch boundary.

## 8. Risks

| Risk | Consequence | Mitigation |
|---|---|---|
| DM1 production campaign or reflector models late | 2.8 waits | Proposal 2 (adopted 2026-12-17): 2.1–2.7 proceed on verification problems and the development library |
| DM2 not started in time | The DM2 rows of §5 not run at the gate | DM2's Start items presented when 2.4 closes (§1.3) |
| A source cannot be obtained (IAPWS, friction, MATPRO, loss coefficients) | The sub-milestone that needs it stops, never a guessed value (Project plan §5) | Alternatives named in §1.3 (Rehme from Kolev; constant cladding conductivity in verification); reported with the item |
| Burnup bias larger than the 40 ppm scale | Hot full power comparison inconclusive | The depletion runs to about 30 EFPD compute it; until then the comparison is labelled indicative |
| Rod cusping at partial insertion | k and power at bank D steps 213 and 207 carry an uncorrected error | Reported on every such result; bank worths on node-boundary tips; correction in milestone 5 |
| Local boiling at the wall of hot assemblies | Wall and fuel temperatures change regime | Thom (16.2) above saturation and the onset reported; bulk saturation switches the cell to the homogeneous equilibrium model and is reported |
| Picard iteration slow or oscillating at full power | Long or non-converged runs | The node-power under-relaxation (Dem Eq. (6.26)), off by default; a non-converged run is reported as such |
| Fuel or moderator states beyond the branch grid (centreline above 2500 K is not a T_D; T_D and ρ_m of BEAVRS sit inside the grid) | Clamps | Counted and reported (TM §7.2); `allow_table_clamps` must be set for a clamped run |
| Present library only for code paths | No claim before 2.8 | Every pre-2.8 BEAVRS result is labelled a code-path exercise |

### 8.1 Model choices to revisit

The Captain asked (2026-12-05) that these choices be recorded, so that they are the first
places to look if the simulated results disagree with published data. BEAVRS conditions: Re
about 4.5e5 at full flow, 15.5 MPa.

| Id | Choice | Alternative | Size at BEAVRS conditions | Source |
|---|---|---|---|---|
| MC-1 | Grid loss coefficients from the VERA Watts Bar Unit 1 inputs: end grids 0.9070, mid grids 0.9065 | PSBT Table 18 (1.0 for mixing-vane spacers of a 5×5 bundle); a vendor value | Provenance undocumented; sets the form part of the core pressure drop | TM §16.2, O12 |
| MC-2 | Friction law a = 0.204, b = 0.2 in the BEAVRS input (CTF, VERA's default) | a = 0.184 (McAdams 1942 Eq. (9a), the code default); Koo's law | f 11 % above (9a) and 13 % above Koo at Re 4.5e5 | TM §16.2 |
| MC-3 | Turbulent friction law evaluated beyond its range (Re 5000–2e5) | Koo's law, fitted to 3e6 | (9a) 2 % above Koo at Re 4.5e5 | TM §16.2, §16.3 |
| MC-4 | Thom evaluated above its range (5.17–13.79 MPa) | Clamping at 13.79 MPa; Chen (stage 5) | Clamped, the boiling heat flux at a given wall superheat falls to 0.67 of its value, the superheat at a given flux rises 22 % | TM §16.3 |
| MC-5 | Thom constants 1942 and 4.35e6 Pa (Kolev Eq. (3.77)) | CTF Eq. (511) in SI: 1971.6 and 4.3437e6 Pa; Collier 1949 | Constants 1.5–2 % apart, the wall superheat about 1 % | TM §16.3 |
| MC-6 | No laminar floor on Dittus–Boelter | CTF: max(DB, 7.86 k/D_h); RELAP5: max(DB, 4.36 k/D, free convection) | None at BEAVRS flow; matters at low flow (milestones 3 and 4) | TM §16.3 |
| MC-7 | Hydraulic diameter in Dittus–Boelter | Heated diameter (RELAP5, Kolev Eq. (3.73)) | Heated diameter 12 % larger, h_w 2.4 % lower | TM §16.3 |
| MC-8 | Nozzle loss coefficients 0 | A vendor or published value | Raises the core pressure drop only; identical nozzles leave the flow split of a core of one assembly type unchanged [INFERENCE] | TM §16.2, O12 |
| MC-9 | Gap conductance 1e4 W m⁻² K⁻¹, constant (NUREG Table 2-10, marked "(default)": the PARCS default, not a BEAVRS value) | The gas-gap model of TM §14.8: an open helium gap of 78.7 µm (BEAVRS Fig. 2) gives 3.1e3–3.8e3 W m⁻² K⁻¹ (Kolev Table 2.5 helium at 600–800 K), before thermal expansion | Gap drop 71 K at the BEAVRS average pellet linear power 17.6 kW m⁻¹, about 200 K with the open gap; the Doppler temperature moves by over 100 K, roughly 200–300 pcm [INFERENCE] | TM §14.8; NUREG Table 2-10 |

## 9. Changes

| Date | Change |
|---|---|
| 2026-12-01 | First version, a draft with the Start decisions P3, P4, P5, P8 and Proposals 1–4 and the coupled convergence test (§1.2) for the Captain's approval. |
| 2026-12-01 | §1.2 restructured at the Captain's request: Proposals 1–5 (the coupled convergence test is Proposal 5) stay open after approval, each with its due point and state. |
| 2026-12-01 | Approved by the Captain, with Proposals 1–5 open. Branch `milestone-2` created from `main`; 2.1 starts in its own session. |
| 2026-12-01 | 2.1 started on `milestone-2.1` (from `milestone-2`); IAPWS releases obtained; contract frozen (§3 2.1). Freeze-time change: the Newton stop test on h(p, T) is 1e-12 max(\|h\|, R T) instead of 1e-12 \|h\|, which cannot be met where h is near zero at 273.15 K; two round-trip rows added to §5. `WaterProperties` and `CoreThermalHydraulics` partial. |
| 2026-12-01 | 2.1 review (two reviewers, one verified snapshot): no blocker; the findings and their corrections are in the 2.1 review ledger below. Contract amended: the (p, h) phase bounds carry the Newton tolerance (WP-2); p_sat(T) is refused above T_sat(16.5 MPa) (WP-1). Three §5 rows added: the (∂ρ/∂p)_T central difference, the Eq. (26) column j = 3 continuity and the subregion 2b backward equation below the B2bc line. Re-review of the corrected snapshot: both reviewers approve; their four documentation notes were applied as they specified them (comments, a test name, a §5 row), a mechanical change with no review of its own. |
| 2026-12-01 | 2.1 closed: local CI passed (14 steps, 940.3 s), State recorded in §3 2.1; merged into `milestone-2`. `WaterProperties` and its five L3 nodes implemented; `CoreThermalHydraulics` implemented by the status rule (its highest child) until 2.2's freeze marks it partial again. The prerequisites due at the start of 2.2 and 2.3 presented (§1.3). |
| 2026-12-05 | The 2.2 Start items settled by the Captain: Dittus–Boelter with the hydraulic diameter; the VERA grid loss coefficients and nozzles 0 approved for now; the BEAVRS input to use friction a = 0.204 (set at 2.4); the flow correlations evaluated as written outside their range and counted (§2, replacing clamping for them). The choices to look at first if results disagree with published data recorded in §8.1. |
| 2026-12-05 | 2.2 started on `milestone-2.2` (from `milestone-2`); contract frozen (§3 2.2). Freeze-time changes to §5: the flow split is verified against the reference script's root of (15.15) for isothermal and heated channels and by identical channels; W ∝ K^−1/2 becomes a 1e-3 plausibility check (the density changes with pressure by about 1e-4, friction adds up to 3e-4); the node moderator temperature order is measured in the cell-height-weighted root mean square (the maximum norm gives 1.90 from 4 to 8 cells); the closures row adds the friction factor, the wall temperature and the range flags. `CoolantChannel` gains an L3 diagram (five nodes partial, the channel transient planned); `CoolantChannel`, `FlowDistribution`, `Closures`, `WallHeatTransfer`, `WallFriction` and `CoreThermalHydraulics` partial. |
| 2026-12-06 | 2.2 review (two reviewers, one verified snapshot): one approval, one request for changes (blockers F1, F2); findings and corrections in the 2.2 review ledger below. §5 flow-split row amended: the reference root stops at 1e-13, not 1e-14 (CC-3/F6). No contract change. Re-review of the corrected snapshot: both reviewers approve, no new findings. |
| 2026-12-06 | 2.2 closed: merged into `milestone-2`. `CoolantChannel`, `FlowDistribution`, five of the six L3 nodes under `CoolantChannel`, `WallHeatTransfer` and `WallFriction` implemented; `Closures` and `CoreThermalHydraulics` implemented by the parent rule (their remaining children are planned, none partial); `ChannelTransient`, `DriftFluxParameters` and `DnbMonitor` stay planned. |
| 2026-12-06 | DM1.2 closed: the Doppler weight default ω_D = 0.42 for 2.3 (§1.3, §3 2.3). The branch grid of the production library gains the fuel node 1800 K; no change to this plan's scope. |
| 2026-12-06 | The BEAVRS fuel rod data approved by the Captain (§1.3), the gap conductance recorded as MC-9 (§8.1). 2.3 started on `milestone-2.3` (from `milestone-2`); contract frozen (§3 2.3). Freeze-time changes to §5: the constant-conductivity row adds T_ci, T_D and N_c; the Fink row fixes the cladding and gap to constant parts so the pellet order is measured alone; rows added for the MATPRO cladding order, the gas-gap model and the material functions; the heat balance row adds the power split. A Python prototype of (14.3)–(14.9) confirmed the orders before the freeze. `FuelRod` gains an L3 diagram (six nodes partial, the rod transient planned); `FuelRod` and `CoreThermalHydraulics` partial. |
| 2026-12-06 | 2.3 review (two reviewers, snapshot `e9a288c`): one approval, one request for changes (blocker FR-T1); findings and corrections in the 2.3 review ledger below. Contract amended (FR-P1): the gas-gap conductance of an iterate is the gas-gap root with T_ci from the wall and cladding, not the model at the previous iterate, which cycled for xenon- or krypton-rich fills; TM §14.8 gains the rationale. §5 gas-gap row gains the xenon rod. Unset ring counts, rod count and node height are now input errors (FR-T6). |
| 2026-12-06 | 2.3 re-review of `4a5e504`: both approved, with FR-P5/FR-T11 (the gas-gap bisection did not end above 2¹⁹ K) and FR-P6 fixed in `73805f5`, which both approved. 2.3 closed: local CI passed (14 steps, 1381.4 s), State recorded in §3 2.3; merged into `milestone-2`. `FuelRod` and its six steady L3 nodes implemented; `CoreThermalHydraulics` implemented by the parent rule (its remaining children are planned, none partial); `RodTransient` stays planned. |
| 2026-12-06 | Proposal 5 adopted by the Captain: the coupled convergence test also tests the Doppler temperature with the relative test of §2.1 (a departure from PARCS §10.1, rationale in TM §18.2 at the 2.4 freeze). Proposal 4 still open. |
| 2026-12-06 | Proposal 4 adopted by the Captain with the data source of §1.2: a committed subset of the DM1 development library and a made-up reflector until DM1.6 closes, then a production-library subset and the DM1.6 reflectors. |
| 2026-12-06 | 2.4 started on `milestone-2.4` (from `milestone-2`); contract frozen (§3 2.4): problem input and output contracts format version 3; TM §18 amended (reflector-node states, one rod pass per coupled pass, the Doppler test, the relaxation formula, the adjoint as step 6). Freeze-time changes to §5: the zero-power row compares against the coupled run's own node states at 1e-6 W, not the inlet state; rows added for consistency at power, feedback off, thread count and the reflector states and initial shapes; the second-core library is committed in the submodule (`second_core_library.hdf5`), not in `tests/data/`. `FieldExchange`, `SteadyCoupledSolve`, `ConvergenceTest` and `Coupling`; `ReactorDescription`, `OperatingState`, `SolverOptions`, `InputValidation`, `InputWriter`, `InputDocuments` and `ProblemInput`; `FieldOutput`, `RunRecord`, `BalanceChecks` and `Results` partial. `CoreThermalHydraulics` stays implemented: 2.4 builds none of its children. |
| 2026-12-06 | 2.4 implementation-time changes. §3 2.4: the made-up reflector's Σ_a1 is 1e-6 cm⁻¹, not 0 (the library contract requires Σ_a > 0). The verification core's heated layers are 25, 35, 30 and 30 cm: with a 45 cm layer among 30 cm ones the nodal iteration of the hybrid, NEM and ANM kernels diverges on it already with feedback off (fission source not positive after 60–90 outer iterations, 190 dominance-loss faces; finite differences converge; a 40 cm layer converges in 788 outer iterations, uniform fuel or equal layers converge), so the case stays inside what the milestone-1 nodal iteration solves; the observation goes to the Captain at the 2.4 report. The BEAVRS coupled problems set power relaxation 0.5 [OURS]: without relaxation hot full power oscillates (after 200 passes the moderator density changes by 8 % and the Doppler temperature by 24 % per pass); with 0.5 it converges in 13 passes. §5 zero-power row: the core energy balance is not checked at 1e-6 W, where the coolant heat is round-off (about 1e-7 W). |
| 2026-12-06 | 2.4 review round 1 (two reviewers, snapshot `be42565`): both request changes (blockers B1, T-1); findings and corrections in the 2.4 review ledger below. Problem input contract §6 clarified, format version 3 kept: z_t adds each heated layer's height in metres in layer order, the edges of the channel's cells (B1). The second-core library's made-up reflector carries inv_v1 5e-8 and inv_v2 2.5e-6 s cm⁻¹ [OURS] (not read by a steady solve); the library was regenerated from the committed writer so its `generator_commit` names `f60949c` (it named `c062778…-dirty`), every dataset unchanged. |
| 2026-12-06 | 2.4 re-review of `acd6465`: both approved, no new blocker; two text slips noted and fixed (TESTS row 25 cited §10 item 8 for item 9; a verification-test comment cited problem input contract §7 for the settings, now §8). 2.4 closed: local CI passed (14 steps, 1844.9 s), State recorded in §3 2.4; merged into `milestone-2`. `FieldExchange`, `SteadyCoupledSolve`, `ConvergenceTest`, the nine coupled-pass steps they need (`ScStart` … `ScFinish`; `ScXenon`, `ScBoron`, `ScLoopInit` stay planned) and `BalanceChecks`, `FieldOutput`, `RunRecord`, the problem-input nodes, `LatticeGeneration`, `CrossSectionModel`, `EigenvalueSolve` and its four changed steps, `CoolantChannel` and `NodeCoolantState` implemented; `Coupling` implemented by the parent rule (`TransientStep`, `TimeStepControl` planned). |
| 2026-12-07 | Proposal 3 adopted by the Captain with one constant α per absorber zone and group, no α(ζ) table (§1.2). 2.5 started on `milestone-2.5` (from `milestone-2`); contract frozen (§3 2.5): problem input contract §6a and §9 (rod banks, constant positions; validation items renumbered 10–13), output contract §5a; TM §8.1 and §8.2 amended (evaluation of the elevations, constant α, the convex form, the quantities mixed and their group weights). Freeze-time changes: α sits with each bank's absorber zones in the reactor document instead of the settings (§3 2.5); §5 rod rows made concrete for the second core, the row "Withdrawn banks" added. |
| 2026-12-07 | 2.5 review round 1 (two reviewers, snapshot `a6f7695`): one approves the physics with one test-evidence blocker (RM-1), one requests changes (B1–B5); findings and corrections in the 2.5 review ledger below. No contract change: every correction implements the frozen text. TM §8.1 and §8.2 gain the floating-point limits of the exact-edge and taking-part rules (RM-6, RM-3). |
| 2026-12-07 | 2.5 re-reviews: round 2 of `d1c1f2b`, the physics reviewer approves (one TM §8.1 wording nit, N-R2-1), the I/O reviewer finds N8–N11 (none a blocker); round 3 of `693b8cd` finds the nit N12; round 4 approves `23dbf4e`. All fixed (ledger below). |
| 2026-12-07 | 2.5 closed: the first closing local CI run (`ea804d1`) failed at clang-tidy on the rod tests, fixed mechanically in `d95dc90`; the local CI then passed all 14 steps in 2240.6 s. State recorded in §3 2.5; merged into `milestone-2`. `RodBanks`, `RoddedMixing`, `RodKnob` and the nodes 2.5 changed `implemented`; `CuspingCorrection` `planned`. The Captain directed the local CI to test code, not physics: the full-core cases move to release-gcc only, a separate change on `milestone-2`. |
| 2026-12-07 | Local CI scope (the Captain's decision): the CI tests code, not physics. The Debug test presets exclude the full-core solves by name, as they did the IAEA 3D tests: `BeavrsEndToEnd.*`, the four solving `SecondCoreEndToEnd` cases (the rod sweep included) and `CoupledSteadyStateVerification.SecondCoreMirrorSymmetry`; the second core's exit-status cases and the verification-core coupled cases stay in every preset. `release-gcc` runs every test, so every §5 case still runs in each closing CI. Mechanical configuration change on `milestone-2`; no review. |
| 2026-12-07 | Code tests and physics tests separated (the Captain's decision; contract frozen). (1) A physics test judges the method or the physics against a reference: order of convergence, agreement with a benchmark, a physical limit, independence of the iteration, a full-core result. Every other test is a code test. Physics tests carry the CTest label `physics`; the five CI test presets exclude the label and the `physics` test preset runs exactly the labelled tests on the `release-gcc` build. Labelled: `BareHomogeneous.*`, `FundamentalMode.*` (its mode-check and bracket logic stays covered by `UrusEndToEnd.HarmonicParcsRunIsRejectedAsNotTheFundamentalMode`, `UrusEndToEnd.SafeguardedShiftReachesTheFundamentalModeWithAProvenBracket` and `NodalUpdateBracket`), `IaeaTwoDimensional.HybridMatchesMediumTwoNodalSolution/*` and `.FlatLeakageDifferenceFromQuadraticIsReported/*`, `IaeaThreeDimensional.*`, `CoupledSteadyStateVerification` `ZeroPowerLimit`, `ConsistencyAtPower`, `StateIndependentOfIterationHybrid`, `StateIndependentOfIterationFiniteDifference` and `SecondCoreMirrorSymmetry`, `SecondCoreEndToEnd.ConvergesAtProductionTolerances`, `SecondCoreEndToEnd.EigenvalueFallsAsAbsorberIsInsertedAndCuspingNoteFollowsPartlyRodded` and `BeavrsEndToEnd.*`. (2) Code checks that ran on physics-sized problems move to small ones: the two second-core rod bit-identity tests are retired and replaced by verification-core tests with one rod bank at the central A16 position (withdrawn equals no bank, and step 0 equals A16-AIC mapped into the heated layers, each bit for bit). (3) `Kernels/ThreadInvariance` solves a core of 9 node blocks (513 to 576 nodes, so the 2-group vectors span 2 vector blocks) instead of 17, with the mixed faces, excluded columns and non-uniform widths kept. (4) The rule from now (§7): at each sub-milestone close the orchestrator reasons which physics tests the sub-milestone's changes can plausibly affect, runs only those, then the local CI; at the close of a milestone's last sub-milestone, the whole physics suite and the local CI. Acceptance: every preset builds; no CI test preset runs a physics test; `ctest --preset physics` runs the labelled tests and they pass; the new rod tests pass; the local CI passes. One reviewer (configuration and test changes). |
| 2026-12-07 | Code and physics test split done. One reviewer: no code or configuration blocker; B1 (the `InputWriter` row of `CODE.md` missing the two verification-core rod cases) fixed; notes N1 (rejected: `PhysicsSuite` is cited on all six rows with physics tests), N2 (README fixed: the `physics` preset documented), N3 (the 2026-12-07 scope record superseded by this receipt), N4 (`CoupledSteadyStateVerification.ThreadCountDoesNotChangeTheResult` now declares 8 threads). Physics suite (`ctest --preset physics`, release-gcc): 23/23 passed in 33.5 s wall. Local CI: 14 steps passed in 696.8 s, 1665 code tests in each preset (was 1258.1 s). `LocalCi`, `PhysicsSuite`, `Tooling` implemented. |
| 2026-12-15 | 2.8 Builds: the BEAVRS core map uses the library frame and names the rotated compositions of C31-06 and C31-15 (DM1 decision of 2026-12-15, library contract §7.5). |
| 2026-12-17 | Proposal 2 adopted by the Captain: 2.6 and 2.7 are built and verified on verification problems, the second core and the development library of DM1.3 before DM1 closes; their BEAVRS runs are code-path exercises on that library; only 2.8 waits for DM1 closed and the DM2 node references. Project plan §3 Milestone 2 Prerequisites changed and recorded in its §7. |
| 2026-12-17 | 2.6 started on `milestone-2.6` (from `milestone-2`); contract frozen (§3 2.6), TM §6.3 amended. Freeze-time changes: a critical boron beyond the library's boron range stops the solve not converged at the range end (exit status 3) instead of being reported as a clamped result; ε_B joins the settings; §5 infinite-medium row: the tolerance rests on the worth of the test data, not on ε_B. |
| 2026-12-17 | 2.6 review round 1 (three reviewers, snapshot `108cb55`): engine and input/output approve with notes, tests request changes (blocker F1); findings and corrections in the 2.6 review ledger below. Problem input contract §10 items 11 and 14 and output contract §6 `coupled_convergence/` clarified, text only (IO-N1, IO-N2, EN-N1). §5 infinite-medium row gains a critical boron above the axis (upper range-end stop). |
| 2026-12-17 | 2.6 re-review of `ae2297c`: all three reviewers approve; two notes (IO-R2-1, T-R2-1) fixed, the first by contract text (problem input §10 item 14) and a test. |
| 2026-12-17 | 2.6 implementation-time change, awaiting the Captain: pure ANM is left out of the infinite-medium case (§3 2.6 Acceptance says every kernel). In the infinite medium every node is exactly critical at convergence (λk∞ = 1), where the ANM response is singular (TM §5.8), and a nodal update there amplifies round-off into D̂; the hybrid kernel, which takes NEM near criticality, is the production treatment and runs the case; ANM runs the heterogeneous case. The `urus` search without feedback runs on a fixture library whose Σ_a2 alone depends on boron, target 0.85 (k 0.8784 at 0 ppm, 0.8465 at 500 ppm measured). |
| 2026-12-17 | 2.6 closed: three reviewers approved `ae2297c` and the input/output reviewer the item-14 delta `14eaea9`; physics suite 25/25 on `ae2297c` (engine unchanged since); `python3 -m tools.ci.local_ci --changed-since febaa0b` on `14eaea9` passed all 14 steps in 833.4 s. State recorded in §3 2.6; merged into `milestone-2`. The nodes 2.6 built or changed `implemented`. |
| 2026-12-18 | The Captain accepted the 2.6 implementation-time change of 2026-12-17: pure ANM stays out of the infinite-medium cases, being singular there by construction (TM §5.8); §3 2.6 State amended. The same holds for the 2.7 infinite-medium cases (§3 2.7 Acceptance, §5). |
| 2026-12-18 | The Captain chose Option A for the second core's xenon data: the library writer's subset in `external/BEAVRS_minimal` gains Σ_f, the yields, the microscopic xenon and samarium absorption and `decay_chains` (the made-up reflector 0), and the second-core library is regenerated from the same source with every existing quantity bit-identical (§3 2.7 Contract). Proposal 1 stays Open until the close of 2.7 (§1.2). |
| 2026-12-18 | 2.7 started on `milestone-2.7`; contract frozen (§3 2.7): problem input and output contracts additive in version 3; TM §8.2, §10.2 and §10.5 amended. Freeze-time changes: the §5 equilibrium row checks the closed form on stated fluxes, and the run is checked by the new consistency row (the densities belong to the flux of the last update); new §5 rows for xenon with the search, input densities, the poison option none and thread count; the stated-states driver of 2.6 generalised to the poison update (clean cutover). |
| 2026-12-18 | 2.7 review round 1 (two reviewers, snapshot `01566b7`): physics and engine approve with two minor findings (P-1, P-2), input/output and tests request changes (IO-1, IO-2 major; IO-3 to IO-8 minor); findings and corrections in the 2.7 review ledger below. Engine: at a range-end stop of the boron search the poison update of the stopping point is counted but not applied (TM §10.2 amended, [OURS]); a flux entry is tested finite before positive, so a NaN flux is skipped and not trapped in the debug builds. Contract text: problem input §10 item 15 (rodded compositions always checked), output §5 (input densities at every node; the stop's densities). |
| 2026-12-18 | 2.7 re-review of `f9dba9a`: both reviewers approve, no new finding. |
| 2026-12-18 | 2.7 implementation-time finding, reported to the Captain: in an exactly critical multi-node medium with reflective faces, NEM and the hybrid kernel converge to a neutral flux tilt (2 × 2 × 2 nodes: about 3 % linear, k unchanged within 4.5e-11; with poison option none and with the boron search alone as well; finite differences flat). It predates 2.7 and is the root of the ANM exclusion of 2026-12-17; the 2.7 infinite medium is one node, which has no such mode (BENCHMARKS, Equilibrium xenon and samarium). No tolerance changed; a finite core has no neutral mode, so no core result is affected [INFERENCE]. |
| 2026-12-18 | 2.7 closed: both reviewers approved `f9dba9a`; physics suite 32/32 on `f9dba9a` (the coupled and stated drivers and the cross sections changed, which every physics case runs, so the whole label); local CI change selection since `14eaea9` passed all 14 steps (`CURRENT_PROJECT_STATE.md` §3). Contract text amended at close: §3 2.7 Contract, the order of the boron step and the poison update and `classify_run` unchanged; TM §10.2 *When* states the order. Proposal 1 and the §1.3 rows due at the 2.7 close presented to the Captain. |
| 2026-12-23 | The Captain decides the BEAVRS axial mesh (mesh A, DEFINITIONS): reflector layers one assembly pitch high and 19 heated layers with the fully inserted tip and the absorber interface on layer boundaries (§3 2.8 Builds). It is also the DM2 tally mesh and fixes the DM1.6 top and bottom reflector node heights. |
| 2026-12-25 | The Captain adopts Proposal 1 with the computed burnup bias and extends its depletion runs to the end of cycle 1, the early step of Project plan §6 P11 (§1.2, §1.3, §8). |
| 2026-12-25 | The Captain defers Project plan §6 P11, the extension of the depletion runs to the end of cycle 1 included, until the core simulator is finished; the runs to about 30 EFPD stay in this plan and give the computed bias (§1.2, §1.3, §5, §8). She uses no paywalled documents: the acceptance criteria come from NRC startup reports in place of ANSI/ANS-19.6.1, their values unchanged (§1.3, §5). Correction: the smallest bank worth of BEAVRS Table 22 is 461 pcm, not 788 (§5). |
| 2026-12-25 | The second-core xenon consistency test, a full-core solve at the verification tolerances, gets the `physics` label it lacked since 2.7: it took 558 s of the 749 s of `dev-gcc` in the local CI and up to 725 s under the sanitizers. |
| 2026-12-28 | §5, DM2 node references: the limits frozen by the Captain for the exam before any exam result, k 150 pcm, assembly power rms 2 % and largest 5 %, each widened by 2σ; taken for the DM2 cases as well on 2026-12-29 (proposed until then: 300 pcm). |
| 2026-12-29 | §5, bank worths: each at the mean of the critical borons before and after the bank, no longer at 975 ppm; decided by the Captain after the result at 975 ppm (16 of 18 rows) was known; tolerances unchanged. The statistics of the full-core reference (σ 0.49 and 0.51 %, target 0.30 %) accepted by her the same day. 2.8 closes with DM1 open on its Zenodo record only. |
| 2026-12-29 | VERA (OSTI 1658018) also takes each bank's worth at one boron, interpolated along the insertion where the plant gives none: support for the falling boron, found after the rule was adopted. Results of other codes and the basis of every limit gathered in `Planning/CODE_COMPARISONS.md`, open weaknesses in `Planning/CLEANUP_LIST.md`. |
| 2026-12-29 | 2.8 closed and the milestone 2 gate passed on `240c29c`: physics suite 59 of 59, full local CI 14 of 14, gate reviewer approved. The work of 2.8 and of milestone 3 share the branch `milestone-3`, which merges into `main` for both. |

**2.1 review ledger** (first review all new; re-review notes new, R2-a recurring from the R2 fix; none a scope expansion).

| Id | Rule | Evidence | Correction | Regression test | Status |
|---|---|---|---|---|---|
| R1 | Review rule 5 (table bounds); IF97 §6.3 | Subregion 2b between 4 and 6.5467 MPa, where Eq. (21) is undefined below 4.5258 MPa, was reached by no test | None in code; header states the domain (R2) | 2b round trip at 4.1, 4.3, 4.5 MPa within the IF97 Table 23 tolerance; 4.3 MPa in the envelope round trips | Fixed |
| R2 | Coding standards §5 (accurate documentation) | The header omitted the rule that every region-2 state below 6.5467 MPa is 2b, and the B2bc domain | Header comments | R1's test | Fixed |
| R3 | Coding standards §7 (tolerances justified in the plan) | The 1e-6 relative tolerance of the (∂ρ/∂p)_T difference test had no §5 row | §5 row | — | Fixed |
| WP-1 | §3 2.1 Contract (out-of-envelope state → error) | p_sat(623.1 K) ≈ 16.52 MPa returned with no error | Error `pressure_out_of_range` above T_sat(16.5 MPa) | p_sat(623.1 K) refused; p_sat 1e-9 K below T_sat(16.5 MPa) accepted | Fixed |
| WP-2 | §5 round trip over the envelope | (p_sat(T), T) liquid by (p, T) came back two-phase by (p, h) for 38% of sampled T; same on the vapour side | Phase bounds h_f + δ_f, h_g − δ_g (contract amended) | (p, T) → h → (p, h) on 2000 saturation-line states, both phases | Fixed |
| TT-1 | §5 (half a unit in the last place) | The λ̄₁ test bounded λ̄₀λ̄₁, admitting 1.45 half-units of λ̄₁ | Test λ̄₁ as the ratio of the background at ρ and at 0 | The test itself | Fixed |
| TT-2 | Review rule 5 (table bounds) | Eq. (26) columns j = 2, 3, the Δχ̄ < 0 clamp and the Z = 0 cutoff untested | Tests | R15-11 Table 9 ζ_R at 222 and 322 kg m⁻³; j = 3 continuity; subcooled λ₂ = 0 | Fixed |
| N-1 | §3 2.1 Acceptance | Saturated states not checked at 16.5 MPa and the lowest pressure | Add both | The test itself | Fixed |
| N-2 | Coding standards §5 (citations accurate) | The comment on the (p, T) state cited backward equations it does not use | Cite IF97 Eqs. (7), (15), (30) | — | Fixed |
| N-3 | — (note) | The footnote-2 limit of 1e13 on ζ and c̄_p is reached by no test; no envelope state comes near the critical point | None: accepted as a note | — | Accepted |
| R2-a | Coding standards §5 | The R2 header text claimed s > 5.85 kJ kg⁻¹ K⁻¹ for every region-2 state below 6.5467 MPa; false just above saturation between 6.52 and 6.5467 MPa | Parenthesis removed | — | Fixed |
| R3-b | Coding standards §7 | The 10 mK tolerance of the 2b test had no §5 row | §5 row (IF97 Table 23) | The test itself | Fixed |
| N-4 | Coding standards §7 | The margin comment of the 16.5 MPa saturation helper gave dp_sat/dT ≈ 2.3e5 Pa/K; Eq. (30) gives 2.03e5 | Comment: 2.0e5 Pa/K, margin about 12 times the round-off | — | Fixed |
| N-5 | Coding standards §5 | The j = 3 test's name and comment called ζ_R continuous; Eq. (26) jumps 0.17% and 0.12% | Test renamed `ReferenceCompressibilityJumpAcrossTable6RangesIsSmall`; comment and §5 row state the jumps and what the 1% catches | — | Fixed |
| N-6 | Coding standards §5; §3 2.1 Contract as amended | The envelope header's file comment still made every (p, h) state between h_f and h_g an error | Comment names the bounds h_f + δ_f, h_g − δ_g | `SaturationLineIsSinglePhaseOnBothSides` | Fixed |

**2.2 review ledger** (first review, all new; none a scope expansion).

| Id | Rule | Evidence | Correction | Regression test | Status |
|---|---|---|---|---|---|
| F1 | §5 Closures row (1e-12 relative; onset within 1e-10) | The verification test compared the onset heat flux at 1e-10, and no test showed the regime switching at q''_ONB | Onset flux at 1e-12; switch test | `CoolantChannelClosures.WallTemperatureSwitchesRegimeAtOnset`; `OnsetOfNucleateBoiling.WallTemperatureSwitchesRegimeAtOnset` (subcooling 0, 5, 20, 50 K) | Fixed |
| F2 | Coding standards (`std::expected` for input errors); review rule 5 (all inputs) | `check_geometry` formed D_h = 4A/P_w before checking A and P_w: a default bypass geometry with bypass fraction > 0 trapped on 0/0 (SIGFPE in debug) | D_h formed only after A, P_w, P_h pass | `CoolantChannelBoundary.InvalidDirectGeometryIsInvalidInput`; `FlowDistributionTest.DefaultBypassGeometryIsRejected` | Fixed |
| CC-1/F3 | Coding standards (`NTS_ASSERT` only for invariants) | `wall_temperature` asserted T_w > T_b and divided q'' by T_w − T_b: a valid flux below half an ulp of T_b aborted or trapped | Effective coefficient h_DB when T_w = T_c or T_w − T_b ≤ 0 at round-off; assert removed | `WallTemperature.TinyFluxGivesBulkWallAndConvectiveCoefficient`; `CoolantChannelBoundary.TinyWallHeatSolves` | Fixed |
| CC-2 | §5 Closures row | No test of the switch between convective and boiling walls | As F1 | As F1 | Fixed |
| F4 | §5 identical-channels row (1e-14) and core energy balance | Identical channels ran at the default tolerances with the mean flow at 1e-6; no core energy balance with a bypass | Verification tolerances; mean flow at 1e-12; balance Σ W_i Δh_i + W_b Δh_b = Σ Q at 1e-12 | `FlowDistributionTest.IdenticalChannelsCarryEqualFlows`; `FlowDistributionTest.CoreFlowIsConservedAndBypassIsExact` | Fixed |
| F5 | §3 2.2 Contract (homogeneous equilibrium terms) | Two-phase friction and form terms on v̄, μ = μ_f(sat) and the Thom count untested | Test of each two-phase cell at 1e-12, with a grid in every cell; Thom count equals the cells whose convective wall exceeds T_sat | `CoolantChannelTwoPhase.EquilibriumCellsMatchSaturationMixture` | Fixed |
| CC-3/F6 | §5 flow-split row ("1e-14 (scipy)") | The reference Newton is not scipy and stops at 1e-13; at 1e-14 it does not converge (round-off of Δp, tried) | §5 row amended to the method used; the reference's Δp spread asserted at 1e-12 | `test_flow_split_balances_mass_and_channel_drops` | Fixed |
| N-1 | — (note) | `distribute_flow` paths `flow_reversal` and d ≤ 0 `not_converged` reached by no test | None | — | Accepted |
| CI-1 | Coding standards (clang-tidy warnings as errors) | The local CI's clang-tidy step, run on the approved snapshot, failed on the three 2.2 test files: non-const locals, missing parentheses, include-cleaner, optional access after `ASSERT_TRUE` | Mechanical: `const`, parentheses, includes, and the existing `checked()` test helper; no assertion or tolerance changed, so no re-review (AGENTS: mechanical changes skip review) | The clang-tidy step | Fixed |

**2.3 review ledger** (first review and re-review of `4a5e504`, all new; FR-P5/FR-T11 from the FR-P1 correction; none a scope expansion).

| Id | Rule | Evidence | Correction | Regression test | Status |
|---|---|---|---|---|---|
| FR-T1/FR-P2 | §3 2.3 Contract (message naming the quantity, the ring and the value) | Every `invalid_input` message was a fixed string: a NaN start temperature named neither the ring nor NaN, porosity 0.45 was not quoted | Every message formats the quantity, the value and, for the start profile, the ring | `FuelRodTest.SolveRejectsInputsOutsideTheContractWithTheOffendingValue`, `MeshRejectsGeometryAndRingCountsWithTheOffendingValue`, `GasGapRejectsInvalidWidthAndEmissivitiesWithTheOffendingValue`, `NodePowerRejectsValuesOutsideTheContract`; `FuelMaterialsTest.UO2RejectsPorosityOutsideItsRange`, `DensityOutsideTheValidRangeIsRejected`, `GasMixtureRejectsInvalidMoleFractions` | Fixed |
| FR-T2 | §3 2.3 Acceptance (the input errors exercised) | Start-profile values, cladding k ≤ 0, NaN and Inf inputs, R_co ≤ R_ci, N_c = 0, h_z ≤ 0, η_c < 0, ε = 0, NaN mole fractions and densities reached by no test; kinds unchecked | Table-driven tests of every rejection branch asserting kind and message | As FR-T1 | Fixed |
| FR-T3 | §3 2.3 Contract (rings clamped per correlation) | Clamp tests asserted ≥ 1 or clamped every ring: a count of N_f or "any → 1" passed | Count equal to the rings outside the range and strictly between 0 and N; a partly clamped cladding case | `FuelRodTest.FinkFuelAboveItsRangeIsClampedAndCounted`, `PartlyClampedCladdingCountsOnlyTheRingsBelowItsRange` | Fixed |
| FR-T4 | §3 2.3 Contract (cladding nodes at r_j = √s_j) | No test read the cladding node radii; constant-k cases cannot see them | r_j² equal to the ring's mid-area | `FuelRodTest.CladNodeRadiusIsTheMidAreaRadiusOfItsRing` | Fixed |
| FR-T5 | DBC accuracy; tests must be able to fail | `test_constant_rod_is_independent_of_ring_count` compared a continuum reference that never reads the ring counts | Test deleted; engine ring independence is the `const_f*_c*` family | — | Fixed |
| FR-T6 | Repo convention: unset physical inputs fail (no C++ default for h_gap) | `NodePower` defaulted N_fr = 1 and h_z = 1 m, `FuelRodDescription` N_f = N_c = 1: an omitted input gave a result | Defaults 0, so an omission is `invalid_input` | `FuelRodTest.NodePowerRejectsValuesOutsideTheContract` (unset rod count and height) | Fixed |
| FR-T7/FR-P3/FR-T8 | Source attribution; Coding standards §5 | `[OURS]` on choices the contract fixes (emissivities, iteration defaults, start profile, m = 1 gap); the Mason–Saxena comment still called the form unresolved; gas gap and σ cited TM §14.7 | Contract clauses and MATPRO Eq. (13.2-7), Kolev §2.1 item (g) cited; TM §14.8 | — (comments) | Fixed |
| FR-T9 | §5 Fuel rod heat balance row | N_fr h_z q′ + Q_γ against P_T checked in one unit case only; BENCHMARKS Tolerance omitted it | Asserted at 1e-12 in every `split_` case; BENCHMARKS Tolerance completed | `FuelRodReference.NodePowerSplitMatchesReference` | Fixed |
| FR-T10 | — (note) | The Mason–Saxena mixture compared two transcriptions of one formula | Hand-worked He 0.7/Xe 0.3 at 700 K: 0.10969027 W m⁻¹ K⁻¹ | `test_mason_saxena_he_xe_mixture_at_700k_matches_hand_value` | Fixed |
| FR-P1 | §3 2.3 Builds (the gas-gap model as an option); review rule 5 (first and later iterations, full power) | h_gap lagged one iterate: the T_fs update contracts only while ΔT_gap ∂h/∂T_fs < h. Pure Xe at 17.6 kW m⁻¹ cycled between h 238 and 2804 W m⁻² K⁻¹; pure Kr, Ar at 30 kW m⁻¹ and He 0.3/Xe 0.7 failed to converge | Contract amended: T_ci from wall and cladding (the gap carries q′), h_gap from the bisected root of (T_fs − T_ci) h − q′/(2π R_f); the bisection count reported | `FuelRodReference.GasGapRodsMatchTheReference` (`gasrod_xe_f3_c2`), `FuelRodTest.PureXenonGapConvergesWithTheSteadyFilmBalance`, `FinkAndMatproWithArgonConvergeFromTheDefaultOptions` | Fixed |
| FR-P1-b | — (note) | A single Fink ring at 80–100 kW m⁻¹ oscillates (k rises with T above about 1800 K) | None: far above any BEAVRS linear power; the cap returns `not_converged` | — | Accepted |
| FR-P4 | §5 Gas-gap model row (fixed point) | The reference bracketed the gap root by a fixed 1000 K; pure Xe has ΔT_gap 1169 K and the root failed | Bracket from T_ci with the upper end doubled until the sign changes | `test_gas_gap_fixed_point_residual_is_tiny` (He–Xe, Xe) | Fixed |
| FR-P5/FR-T11 | §3 2.3 Contract (every call returns a solution or an error); AGENTS (convergence state) | Re-review of `4a5e504`, both reviewers: the gas-gap bisection stops only at width ≤ 1e-10 K; above 2¹⁹ K adjacent doubles are 1.16e-10 K or more apart, the midpoint rounds to an end and the loop never ends (h_w = 0.5 W m⁻² K⁻¹, or T_b = 6e5 K). New, from the FR-P1 correction | The bisection also stops when the midpoint is not strictly inside the bracket; contract and CODE.md say "or adjacent doubles" | `FuelRodTest.GasGapRootEndsWhereDoublesAreCoarserThanItsWidth` | Fixed |
| FR-P6 | §3 2.3 Contract (message names the value) | The mole-fraction sum was printed with 9 digits: a sum 1 + 1e-11 read "sum to 1" | 17 digits | `FuelMaterialsTest.GasMixtureRejectsInvalidMoleFractions` (sum 1 + 1e-11) | Fixed |
| FR-T12 | — (note) | The Mason–Saxena pytest never compared the hand number; the pure-Xe unit film balance holds by construction of `gap_state` (its value is convergence and bisections; the Xe check is `gasrod_xe_f3_c2`) | Hand value 0.10969027 asserted at 1e-7; the unit test kept for convergence | `test_mason_saxena_he_xe_mixture_at_700k_matches_hand_value` | Fixed |

**2.4 review ledger** (first review of `be42565`, all new; none a scope expansion).

| Id | Rule | Evidence | Correction | Regression test | Status |
|---|---|---|---|---|---|
| B1 | Problem input contract §6 (heated length), §10 (a valid input does not fail the run); output contract §2 status 5 | The reader summed the layer widths in cm and converted once; the channel adds each cell height in m. Layers 10, 35 cm and a grid at 0.45 m passed validation, the channel's top was 0.44999999999999996 m and the run exited 5 | The reader forms z_t as the channel does, z_b plus each heated layer's height in m in layer order; contract §6 states the order | `CoupledSteadyStateTest.GridAtTheTopOfTheHeatedLengthLiesInTheChannel` (layers 10, 25, 30, 15 cm: the channel-sum top starts, the once-converted top is refused; fails on the old reader) | Fixed |
| T-1 | §3 2.4 Acceptance (contract §10 items 8–10 exercised) | Layer order, grid-array lengths and shape, no assembly type, unknown models, channel-map range, fuel density range, mole fractions not finite, guide-tube count and the feedback-1 inlet temperature and core flow had no test | Two tables, one case per rule broken alone, location, entry and message asserted | `ThermalHydraulicsTest.RejectsEachInvalidThermalHydraulicMember`, `ThermalHydraulicsTest.RejectsEachInvalidOperatingStateMember` | Fixed |
| T-2 | §5 Coupled state independent of iteration | Period 5 and the cosine start are the base run's defaults, so two variants compared the base with itself | Variants period 2, 10, relaxation 0.5 and the flat start; the comment names the base's defaults | `StateIndependentOfIterationHybrid`, `StateIndependentOfIterationFiniteDifference` | Fixed |
| T-3 | — (note) | The layout test did not check the cell of a radial reflector node in a heated layer | Asserted cell k − first | `FieldExchangeTest.LayoutGivesRolesChannelsAndRods` | Fixed |
| T-4 | §5 Thread count, coupled (bit-identical convergence state) | Only k, flux, power, the channel results and four counters were compared | Every convergence-state member compared bit for bit | `CoupledSteadyStateVerification.ThreadCountDoesNotChangeTheResult` | Fixed |
| T-5 | — (note) | The BEAVRS relaxation 0.5 of §9 was not asserted | Asserted | `test_coupled_settings_turn_the_feedback_on_with_the_friction_law` | Fixed |
| T-6 | Output contract §2 status 5 (the failure names the position) | The unit failure tests checked only the prefix | The channel position asserted | `CoupledSteadyStateTest.ThermalHydraulicFailureAtTheStartIsReturned`, `…InAPassIsReturned` | Fixed |
| T-7 | AGENTS (provenance) | The subset library's `generator_commit` named `c062778…-dirty` | Regenerated from the committed writer (`f60949c`), every dataset unchanged (h5diff: only that attribute); submodule `045d069` | — | Fixed |
| T-8 | — (note) | The made-up reflector's inv_v1 and inv_v2 were not recorded | §9 row of the review | — | Fixed |
| T-9 | §5 rows (BENCHMARKS agrees with the plan) | The BENCHMARKS tolerance line gave 1e-12 and 1e-10 where §5 and the test use 1e-10 and 1e-8, and named the verification core "the second-core map" | Tolerance and comment rewritten from §5 | — | Fixed |
| T-10 | — (note) | A test comment said the grids sit at 0.15 m steps | Comment states 0.15 m, then 0.6 m apart | — | Fixed |
| N1 | — (note) | With `feedback` 1, a Wielandt shift below the floor and a start that fails the thermal hydraulics exit 5, not 2: the settings check runs after the start, which needs the cross sections | None: two independent errors in one input; output §2 does not order them and the run still stops without output naming a real error. Revisit if the solvability check is split | — | Accepted |

**2.5 review ledger** (review of `a6f7695` and re-reviews of `d1c1f2b`, `693b8cd`, `23dbf4e`; all new; none a scope expansion).

| Id | Rule | Evidence | Correction | Regression test | Status |
|---|---|---|---|---|---|
| RM-1 | §5 rows "Fully inserted bank" and "Withdrawn banks" (bit-identical k, fluxes, node states and convergence state) | The two end-to-end cases compared k, flux and power, the withdrawn one three convergence values; no node state and no coupled convergence state | Both compare k, every node field, every convergence and coupled-convergence member bit for bit | `SecondCoreEndToEnd.WithdrawnRodBanksLeaveTheSolutionBitIdentical`, `RodBankAtZeroStepsMatchesTheRoddedMapBitForBit` | Fixed |
| B1 | §10 item 10 (checks needing the compositions skipped when unusable); no out-of-bounds read | With `library_set` missing, K is unknown, a `rodded_composition` of any column count passed and `rod_weights` read `rodded_composition[a][input]` past the row (heap overread during validation) | Rods formed only when K is known; `rod_weights` asserts the index | `RodTest.DoesNotCheckARoddedCompositionWithoutTheInputCompositionCount` | Fixed |
| B2 | §10 (item-10 entries written `rod bank <b>` before the element entry) | Entries read `index n`, `zone a`, … without the bank | Prefix on every item-10 entry | Seven tests updated; `RodTest.RejectsANonPositiveZoneLengthOfABankOtherThanTheFirst` (bank 1) | Fixed |
| B3 | §10 ("all of them on every run"; item 10 skips only what needs the map or the compositions; item 12) | Unusable widths dropped every bank check and the positions check; unknown B (bank names with a gap) silenced a missing `rod_bank_position` | Banks read without the widths (positions: type and shape only); positions required, typed, in units and finite when B is unknown | `RodTest.ChecksTheBankWhenTheWidthsAreUnusable`, `RequiresThePositionsOfBanksWithGapsInTheirNames` | Fixed |
| B4 | §10 (the file is the file that holds the object) | With no control signals document, the missing-positions diagnostic had an empty file | The problem input file | `RodTest.RejectsRodBanksWithoutTheControlSignalsDocument` asserts the file | Fixed |
| B5 | §3 2.5 Acceptance (every error of items 10 and 12 exercised) | Positions of the wrong shape or type or repeated in one bank, a rodded composition at K, positions of the wrong type or units, an external link, a leading-zero group name, a name not a scalar string, the units of every bank dataset untested | One test each, location, entry and message | The `RodTest` tests added 2026-12-07 (TESTS) | Fixed |
| N1 | §10 item 12 (type, shape, units, values) | The shape was checked before the type | Type first | `RodTest.RejectsRodBankPositionsThatAreNotFloat64BeforeTheirShape` | Fixed |
| N2 | §10 item 10 | α went unchecked when `zone_length` was unusable | α read always; its shape against [Z][2] only when Z is known | `RodTest.ChecksTheFluxWeightingWhileTheZoneLengthIsUnusable` | Fixed |
| RM-2/N3 | Contract §6a (a node's clamp is the first among the compositions taking part, unrodded first) | Correct in code; no set in the tests had a state axis, so no order was pinned | — | Four `RoddedMixingClamps` tests | Fixed |
| RM-3 | TM §8.2 Evaluation (weight > 0) | Two zones covering a node can sum to 1 − 2⁻⁵³, so the unrodded composition takes part with u_g ≈ 1.1e-16 (its clamp, coverage, Σ_f); the copy rule is unaffected | TM §8.2 states the floating-point reading; no code change | `ControlRodsUnroddedWeight.IsTheExactResidueOfTheZoneSumInZoneOrder` | Fixed |
| RM-4 | — (note) | A non-acting zone reports ζ with w = 0: as output §5a specifies | None | `ActingZonesCarryAlphaTimesFractionAndNonActingZonesReportOnly` | Accepted |
| RM-5 | — (note) | Both bounds skipped with an unusable maximum: §10 item 12 as written; finiteness always checked | None | `RodTest.ReportsANotANumberPositionOfABankWithoutAUsableMaximum`, `DoesNotBoundANegativePositionOfABankWithoutAUsableMaximum` (N6) | Accepted |
| RM-6 | TM §8.1 Evaluation | A zone edge from zone 2 on, or a tip not exactly representable, can miss an equal node edge by one rounding and mark the next node partly rodded; the 2.5 inputs (half-integer cm) are exact | TM §8.1 states the limit; 2.8 builds BEAVRS tips (1.58193 cm steps) to coincide bit for bit | — | Accepted for 2.8 |
| RM-7 | Coding standards (one rule, one place) | The taking-part rule was written in the mixing and in the coverage check | `unrodded_weight` in the rods module, used by both | As RM-3 | Fixed |
| RM-8 | — (note) | `rod_weights` recomputed each coupled pass; O(nodes), negligible | None; milestone 3 needs it per time step | — | Accepted |
| N4 | — (note) | The raw-layout pytest did not check `name` as a scalar string | Asserted | `test_rod_banks_raw_layout_matches_contract_section_6a` | Fixed |
| N5 | — (note) | No output test of a node reached only by a non-acting zone | Test | `CountsNoPartlyRoddedNodeOfANonActingZone` | Fixed |
| N-R2-1 | TM §8.1 Evaluation (re-review of `d1c1f2b`, new, from the RM-6 text) | The RM-6 sentence named only zone edges from zone 2 and inexact tips; zone 0's top with tip 0, length 0.3 cm and layers 0.1, 0.2 cm misses the node edge 0.30000000000000004 | Any tip, zone edge or node edge formed from values or sums not exact in binary | — (text) | Fixed |
| N8 | §10 ("all of them on every run"; item 10 unique positions) (re-review, new, from the B3 correction) | With unusable widths, a negative index and a repeated position went unreported | Negative indices (new message "has a negative index") and repeats checked without the widths; upper bounds and node holding behind widths and map | `RodTest.RejectsANegativeAssemblyIndexWithoutTheWidths`, `RejectsAPositionRepeatedWithinABankWithoutTheWidths`, `RejectsAPositionSharedByTwoBanksWithoutTheWidths` | Fixed |
| N9 | §10 items 10, 12 (shapes) (re-review, new) | With Z or B unknown, α or the positions of the wrong rank went unreported | Rank checked when the extent is unknown ("is not [n][2]", "is not [n]") | `RodTest.RejectsAFluxWeightingFactorOfTheWrongShapeWithoutZones`, `RejectsRodBankPositionsOfTheWrongRankWithoutTheBankCount` | Fixed |
| N10 | §10 item 12 (units) (re-review, new) | A wrongly shaped `rod_bank_position` did not report its units | Units checked before the shape return | `RodTest.ReportsTheUnitsAndTheShapeOfRodBankPositions` | Fixed |
| N11 | §3 2.5 Acceptance (re-review, new) | A bank group as an external link, a dataset named `0`, a missing bank dataset, a non-integer `rodded_composition` and `rod_banks` as a dataset untested | One test each | `RodTest.RejectsARodBankGroupThatIsAnExternalLink`, `RejectsADatasetNamedAsABankGroup`, `RejectsABankWithoutItsStepLength`, `RejectsARoddedCompositionThatIsNotAnIntegerDataset`, `RejectsRodBanksThatAreADataset` | Fixed |
| N12 | §6a (Z, B ≥ 1), §10 items 10, 12 (re-review of `693b8cd`, new, nit) | With Z or B unknown, α of shape [0][2] or positions of shape [0] passed the rank check | First extent ≥ 1 required ("with n >= 1") | `RodTest.RejectsAnEmptyFluxWeightingFactorWithoutZones`, `RejectsEmptyRodBankPositionsWithoutTheBankCount` | Fixed |

**2.6 review ledger** (review of `108cb55` and re-review of `ae2297c`; all new; none a scope expansion).

| Id | Rule | Evidence | Correction | Regression test | Status |
|---|---|---|---|---|---|
| F1 | §3 2.6 Acceptance (consistency case on the verification core with `feedback` 0 and 1) | `feedback` 0 consistency ran only on a made-up 2×2×2 core; the `feedback` 0 branch of `urus` (found boron written to the node states) never ran | `feedback` 0 consistency on the verification core at the coupled node states; a `urus` run of the search without feedback on a fixture library whose boron acts through Σ_a2 only (the default fixture scales every quantity alike, so k does not depend on boron) | `CriticalBoronFeedback.StatedStatesWithoutFeedbackFindTheBoronOfTheTarget`, `UrusEndToEnd.CriticalBoronWithoutFeedbackRecordsTheFoundBoron` | Fixed |
| F2 | TM §6.3 (boron test strict) | Both boundaries were met in one step, so one `<` turned `<=` survived | One boundary at a time | `CriticalBoronSearch.PassesOnlyWhenTheEigenvalueAndTheBoronStepAreWithinTolerance` | Fixed |
| F3 | TM §6.3 (a clamp fails the boron test) | The clamp cases had \|Δk\| far above ε_k | Clamp with k and ΔC inside their tolerances | `CriticalBoronSearch.ClampActingFailsTheBoronTestEvenWithinTolerances` | Fixed |
| F4 | §3 2.6 Acceptance (the range-end stop); ground rule (table bounds) | Only the lower-end stop ran | Upper-end stop in the unit test and an `above_range` reference row (C* 250.2 ppm on [0, 200]) | `CriticalBoronSearch.UpperRangeEndStopsWhenTheStepPointsBeyondIt`, `CriticalBoronReference.EveryRowAndKernelFindsTheAnalyticBoronOrStopsAtTheRangeEnd` | Fixed |
| F5 | Problem input §7 (the boron never clamped by the tables) | The second-core boron runs accepted exit 4 | Exit 0 exactly | `SecondCoreEndToEnd.CriticalBoron*` | Fixed |
| F6 | Coding standards (one rule, one place) | `beavrs_lattice.py` copied the core-module loader, the heated grids and the hydraulics builder of `beavrs.py` | Shared `core_module`, `heated_grids_between`, `thermal_hydraulics_of`; both writers' problems h5diff-identical before and after | `test_beavrs.py`, `test_beavrs_lattice.py` | Fixed |
| F7 | — (note) | A failing feedback verification test left its temporary directory | Fixture with `TearDown` | — | Fixed |
| F8 | §5 consistency row (independent of the start and the worth estimate) | With `feedback` 1 only the start was varied | Worth estimates 1e-4 and 5e-4 | `CriticalBoronFeedback.FoundBoronDoesNotDependOnTheWorthEstimate` | Fixed |
| IO-N1 | Problem input §10 item 14 (skipped only on the library, a composition or `boron`) | With an unusable map the start was not checked | The start read independent of the map | `BoronSearchTest.ChecksTheStartingBoronWhileTheMapIsUnusable` | Fixed |
| IO-N2 | Problem input §10 item 14 | A non-scalar `boron` is reported at item 11, as the reader meets it | Contract text: item 11 reports it | `RequiresAScalarStartingBoronWhileTheSearchIsOn` | Fixed (text) |
| IO-T1–T4 | Ground rules (`feedback` 0 and 1; `allow_table_clamps`); §7, §8 | Feedback-1 start, clamps allowed, a set without a boron axis among others, the option members untested | One test each | `BoronSearchTest.ChecksTheInletBoronOfAFeedbackProblemAgainstTheRange`, `ChecksTheStartingBoronWhileTableClampsAreAllowed`, `TakesTheRangeFromTheSetsThatHaveABoronAxis`, `ReadsTheCriticalBoronSearchMembers` | Fixed |
| EN-N1 | Output §6 `coupled_convergence/` (per-pass quantities of the last pass) | On a coupled range-end stop the stopping pass gives the field changes while the kept thermal-hydraulic state and D̂ are the previous pass's | Contract text states which pass each quantity describes | `SecondCoreEndToEnd.CriticalBoronBelowTheLibraryRangeStopsAtTheRangeEnd` (passes = nodal updates + 1) | Fixed (text) |
| EN-N2 | Engineering (no needless copies) | `with_boron` copied the node states at every step | Boron set in place; `with_boron` removed. The one repeated cross-section evaluation at the start stays (one of about ten per search) | Existing boron tests | Fixed |
| IO-R2-1 | Problem input §10 item 14 (re-review of `ae2297c`, new, note) | The text skipped all of item 14 on an unusable `boron`; the code skips only the start check, so a missing boron axis is still reported | Contract text: the start is checked only when `boron` is usable | `BoronSearchTest.ReportsAMissingBoronAxisWhileTheStartingBoronIsUnusable` | Fixed (text) |
| T-R2-1 | — (re-review of `ae2297c`, new, note) | The worth-floor test skipped only `above_range` by name | Skips every root outside the axis | `test_boron_worth_at_in_range_critical_boron_is_at_least_one_hundredth_per_ppm` | Fixed |

**2.7 review ledger** (review of `01566b7`; all new; none a scope expansion).

| Id | Rule | Evidence | Correction | Regression test | Status |
|---|---|---|---|---|---|
| P-1 | Output contract §5 (the densities are those in the final cross sections); TM §6.3 (on the stop the previous state is kept) | On a range-end stop, stated and coupled, the poison update ran before the boron step and was applied, so the returned densities were one update newer than the returned cross sections | [OURS]: the boron step, which reads only k, the tests and the field test, is taken first; on the stop the update runs on a copy and is counted, not applied. TM §10.2 and output §5 state it. Runs without a stop bit-identical (five `h5diff` cases) | `XenonEquilibriumVerification.RangeEndStopAbsorptionIsThatOfTheReturnedDensities`, `XenonEquilibriumCore.RangeEndStopAbsorptionIsThatOfTheReturnedDensities` (both fail on the `01566b7` engine) | Fixed |
| P-2 | Plan §5 closed-form row (an undefined node with a flux entry ≤ 0); TM §10.2 (undefined nodes) | The reference script skipped only on a_Sm ≤ 0, so a node with φ1 < 0 and a_Sm > 0 got densities the engine keeps; no flux ≤ 0 row | Script rule: a flux entry or a_Sm not positive and finite, as the engine; a `thermal_zero` row | `XenonEquilibriumVerification.ClosedFormNodesMatchTheEquation`, `test_undefined_nodes_are_the_only_skipped_ones` | Fixed |
| IO-1 | Plan §5 thread-count row (bit-identical k, fields, densities and convergence state) | The test compared k, flux and densities only | Whole coupled result compared bit for bit: every convergence-state member, power, thermal-hydraulic state, search, densities, absorption | `XenonEquilibriumCore.ThreadCountDoesNotChangeTheResult` | Fixed |
| IO-2 | Plan §3 2.7 Acceptance (every error of items 11 and 15 exercised) | Only some missing quantities, no dedup, no rodded-only set | Each quantity of each option; a set bound twice reported once; a set bound only through a rodded composition | `PoisonQuantities/MissingPoisonQuantityTest.*`, `PoisonDataTest.ReportsASetOnceWhenTwoCompositionsBindIt`, `RoddedPoisonDataTest.ReportsASetBoundOnlyThroughARoddedComposition` | Fixed |
| IO-3 | Plan §3 2.7 Acceptance; problem input §7, item 11 | Each missing density alone and the rejection with `feedback` 1 untested | One test each | `PoisonStateTest.RequiresEachInputDensityWithTheInputOption`, `RejectsInputDensitiesWithoutTheInputOptionWithFeedbackOne` | Fixed |
| IO-4 | Problem input §10 item 15 | The text skipped rodded compositions on unusable rod banks; the code always checks them | Contract text: rodded compositions are input compositions, always checked | `RoddedPoisonDataTest.ReportsARoddedSetWhateverTheRodBanksAre` | Fixed (text) |
| IO-5 | Output contract §5 | The text said a node without fission holds 0; with `input` it holds the stated density | Contract text: 0 with `equilibrium` only | `PoisonOutput.InputHoldsTheStatedDensityAtANodeWithoutFission` | Fixed (text) |
| IO-6 | Plan §5 closed-form row; BENCHMARKS (1) | No flux ≤ 0 node in the reference; a bad flux tested in group 1 only. The fix found a debug-build defect: `value > 0.0` on a NaN flux raised FE_INVALID, trapped as SIGFPE in dev-gcc | As P-2; the unit test covers 0, −10¹², NaN and +∞ in each group; finiteness tested before the sign, the samarium rate formed from finite fluxes only | `PoisonsTest.UndefinedNodesKeepTheirDensitiesAndAreCounted` (dev-gcc) | Fixed |
| IO-7 | `.omp/AGENTS.md` DBC (rows match the code and tests) | CODE `RunRecord` named `xenon_samarium/`, `XsData` claimed the decay-chain check; TESTS xenon row claimed checks the second-core test runs | Rows rewritten; new tests listed | `check_dbc.py` | Fixed |
| IO-8 | Plan §5 consistency row (a run with input densities) | On the verification core consistency was checked by a fixed-state solve only | With `feedback` 1, a coupled run with the option input and the equilibrium densities: k within 1e-10, flux within 1e-8 | `XenonEquilibriumCore.ConsistencyWithFeedbackOn` | Fixed |
