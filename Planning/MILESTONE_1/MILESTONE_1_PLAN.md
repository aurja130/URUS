# Milestone 1 Plan · Core engine: steady-state nodal neutronics

**Status.** Approved by the Captain, 2026-11-17, as a working plan: problems found during
implementation are corrected through §9. Each sub-milestone's contract freezes when its
session starts (§4). Done 2026-11-30: every sub-milestone closed and the §6 gate passed on
`67877c0`; merged into `main`. Reopened the same day for sub-milestones 1.8 and 1.9 (§3), the
Captain's decisions on the local CI and on E1; milestone 2 starts after them.

**Outcome** (Project plan §3). The engine reads a problem input and a nodal library, solves
the steady-state two-group eigenvalue problem with CMFD and the ANM/NEM hybrid, computes the
adjoint flux, and writes the node fluxes, powers and the run record. BEAVRS runs end to end
on the present library as a code-path exercise.

**Closes on** (Project plan §2, §3). Bare homogeneous slab and cuboid; one-dimensional fuel
and reflector slab; two-region slab with discontinuity factors; cross-section table
interpolation; IAEA two- and three-dimensional PWR benchmarks; forward and adjoint
eigenvalues equal; a converged BEAVRS run on the present library. IAEA 3D is the non-BEAVRS
core of Project plan §2 item 3.

**Sub-milestones** (§3 gives each one's contract, acceptance and state):

| Sub-milestone | The Captain can then | Concept nodes it builds |
|---|---|---|
| 1.1 Foundations | Build, test and check every change with one command, on two compilers, with sanitizers and in release, with invariant checks and floating-point traps on | `ToolchainPin`, `BuildPresets`, `LocalCi`, `RuntimeChecks` |
| 1.2 Library contract and the present library | Hand the engine the present BEAVRS library, re-extracted from its statepoints into the versioned library format and checked against every library rule when it is read | `LibraryContract`, `FullCoreReference` (the writer), `LibraryReader` |
| 1.3 Problem input and cross-section model | Describe a core in a problem input written from Python, have it checked before anything is solved, and get the cross sections of every node at its state | `ReactorDescription`, `OperatingState`, `SolverOptions`, `LibraryBinding`, `InputValidation`, `InputWriter`, `CrossSectionModel` |
| 1.3a Input documents | Write a reactor once and run it from any initial state its library covers, under any control signals and settings, from one file or from four linked ones | `InputDocuments`; `ProblemInput`, `OperatingState`, `SolverOptions`, `InputValidation` and `InputWriter` change |
| 1.4 CMFD with zero coupling corrections, eigenvalue, output | Run `urus` on a problem and get k_eff, node fluxes and powers and a run record from the finite-difference (CMFD) solution | `CmfdSolve`, `EigenvalueSolve`, `FieldOutput`, `RunRecord` |
| 1.5 Nodal kernels and the interface solve | Solve one-dimensional problems with the nodal expansion method (NEM), the analytic nodal method (ANM) or the hybrid of both, with discontinuity factors | `NodalKernels`, `NemKernel`, `AnmKernel`, `KernelSwitch`, `DiscontinuityFactors`, `InterfaceSolve` |
| 1.6 Transverse leakage and the three-dimensional nodal solution | Solve two- and three-dimensional cores with the nodal method, checked on the IAEA 2D and 3D benchmarks | `TransverseLeakage`; `NodalKernels` and `CmfdSolve` change |
| PostM1.6-x1 Parallel processing architecture | Run any solve on every core of the machine with `urus --threads`, the results bit-for-bit identical for every thread count, and the inner iteration on PARCS's BILU3D preconditioner | `Parallelism`, `ThreadCount`, `ThreadPool`, `WorkBlocks`, `DeterministicReduction`, `ThreadInvariance`, `CmfdAssembly`, `InnerIteration`, `Bilu3d`; `EigenvalueSolve`, `RunRecord`, `BuildPresets` and `LocalCi` change |
| 1.7 Adjoint, BEAVRS on the present library, milestone gate | Get the adjoint flux, and run BEAVRS end to end on the present library | Adjoint flux part of `AdjointEdits` |
| 1.8 Parallel local CI | Run the local CI with each preset's tests in parallel on every core, the results unchanged, and install the toolchain Python from the project's own dependency list | `LocalCi` changes; `ToolchainPin` if its check names `openmc` |
| 1.9 Safeguarded eigenvalue iteration | Trust that a converged eigenvalue is the fundamental one for any Wielandt shift and start: the shift stays above a proven upper bound on k, the run record reports the bracket around k, and a converged flux that changes sign is rejected | `EigenvalueSolve` (its rule diagram gains the bracket and the fundamental-mode check), `AdjointFlux`, `SolverOptions`, `RunRecord` change |

## 1. Decisions and prerequisites

### 1.1 Decided at the start, 2026-11-17

| Item | Decision | Consequence for this plan |
|---|---|---|
| P6 | C++23 | `std::expected` carries input and data errors, `std::mdspan` indexes node arrays, `std::print` formats output; no `fmt` dependency. Both pinned compilers build all three, with Eigen 5.0.1 and the HDF5 C++ API, under `-Wall -Wextra -Wpedantic -Werror` (probe run 2026-11-17). Students need GCC ≥ 14 or Clang ≥ 18 (milestone 6). |
| P1 | Data milestones DM1 and DM2 beside the engine milestones | DM1's Start items are presented when the library contract freezes (end of 1.2), not before. |
| Library route | The submodule re-extracts the present library from its 72 statepoints and writes it under the contract | Replaces Project plan §3 scope item 2's "converter". One library writer, which DM1 extends. No transport run: statepoints are only read. |
| Library file | The contract file replaces `beavrs_kinetics_library.hdf5` in the submodule | One library format; the old layout is not read by anything. |
| Test framework | GoogleTest 1.17 (`gtest-devel`) | CTest discovers each test; value-parameterized tests carry the sweeps of AGENTS.md Review rule 5; tests check that a violated invariant check stops the program. |

### 1.2 Prerequisites and when they are presented

| Category | Item | Due | Presented |
|---|---|---|---|
| Obtain | Install GoogleTest: `sudo dnf install gtest-devel` (1.17.0, BSD-3-Clause) | Start of 1.1 | Done 2026-11-17 (`gtest-devel-1.17.0-2.fc44`) |
| Obtain | IAEA 2D and 3D PWR specifications, reference eigenvalues and assembly powers (ANL-7416 Suppl. 2, TM Appendix D) | Start of 1.5 (scope item 5) | Done 2026-11-27: ANL-7416 Supplement 2 (1977), open access from IAEA INIS, in `Resources/benchmarks/` (gitignored); references and tolerances in §5 |
| Obtain | Statepoint archive published on Zenodo | Before 1.2 starts | Waived 2026-11-18 by the Captain: risk accepted for milestone 1; the upload moved to DM1's close (Project plan §5.2) |
| Decide | Scope proposal: shared-memory parallelism in the engine, asked for by the Captain on 2026-11-28 so that it is built in before the code grows. The orchestrator brings a proposal with the options, their costs and an order of work; the Captain decides whether it is added to milestone 1 and where. Measured starting point: the IAEA 3D case at verification tolerances takes 8 min 54 s in `dev-gcc` (Debug) and 22 s in `release-gcc`, on one thread. Candidates: the nodal update, whose node responses are independent and can keep results bit-for-bit identical; the CMFD solve, where a parallel sum changes round-off with the thread count; independent runs side by side. The thread sanitizer preset of 1.1 is already in place | Close of 1.6, before 1.7 is frozen | Presented and decided 2026-11-29: sub-milestone PostM1.6-x1 between 1.6 and 1.7 (§3), with the execution layer, the engine's own BiCGSTAB and BILU3D in place of Eigen's incomplete LU (the profile showed 79 of 79 samples in its factorization), the parallel nodal update and assembly; OpenMP with Clang, libomp and Archer for the thread sanitizer; results bit-for-bit identical for every thread count; `urus --threads`, default every hardware thread; the IAEA 3D debug-preset check and timings at 1, 2, 4, 8 and 14 threads |
| Decide | Scope proposal (R2-N2 of the 1.10 review): the bracket written after a positivity stop right after a nodal update. Under the safeguarded rule, a solve whose first outer iteration after an update loses the fission source now writes `eigenvalue_lower_bound` and `eigenvalue_upper_bound` of the rebuilt matrix at the flux of the iteration before (the bracket its nodal report carries, proven only if that matrix has a bound vector), where 1.9 wrote 0 and +∞; the frozen 1.10 contract named only the outer-limit case as a change. Options: (a) accept it, as built and documented in `docs/contracts/output.md` and guarded by `PositivityStopRightAfterANodalUpdateKeepsTheBracketOfTheRebuiltMatrix`; (b) restore 0 and +∞ in that case, a small solver change and a reversed test. Either way the solve is reported not converged | Before milestone 2 is frozen | Presented 2026-12-01 in the 1.10 report; decided 2026-12-01: (a) accepted |
| Decide | Scope proposal (found in 1.10, outside its scope): at nodal update period 1 (a nodal update after every outer iteration), the hybrid solves of the vacuum and albedo adjoint verification grids under the safeguarded rule lose the fission source at outer iteration 2 and stop not converged; the 1.9 code does the same, so 1.10 did not cause it. No gate runs at period 1 (the default is 5). Cause open. Options: (a) a diagnosis of the step after an update at period 1, then a fix within D6 (TM §4.7); (b) record period 1 as unsupported under the safeguarded rule and reject it on input; (c) leave it as a known limitation | Before milestone 2 is frozen | Presented 2026-12-01 in the 1.10 report; decided 2026-12-01: diagnose it before milestone 2; the fix, if any, is proposed from the diagnosis. Diagnosed 2026-12-01 (throwaway probe, dense eigen-decomposition of every rebuilt matrix, dev-clang, removed after): the stop is correct. The rebuilt matrix at the stop has a fundamental mode whose fission source is not positive in 2 (vacuum) and 3 (albedo) fission rows, so no shift can give a positive flux; the exact unshifted step from the current flux is already non-positive, and the stop comes after the unshifted retry, so the shift and the 1.10 bracket play no part. Cause: the nodal update taken at the flux of one power iteration from the flat start gives coupling corrections far from converged (largest change 0.80 against 0.23 at period 5), 18 and 21 dominance-loss faces and 8 and 9 positive off-diagonal entries. Period 2 stops the same way at outer iteration 9 on both grids; ω_D = 0.7 and 0.5 (TM §6.2) only delay it (outer 15 to 33); period 3 and 5 converge (vacuum k 0.2846985822, FD 0.2488; albedo 0.3161160910); the zero-flux grid converges at every period. The converged operators are near the edge themselves: 11 to 21 dominance-loss faces, up to 3 positive off-diagonal entries, positive fundamental mode. Fix options: (a) keep the stop, which is correct and reported, and document in the input contract that a short period can stop not converged where the coupling corrections are large (no code); (b) a minimum period of 3 on input (holds on these grids, proven nowhere else); (c) on a positivity stop right after an update, restore the previous coupling corrections and double the period, a departure from PARCS needing a rationale; the converged answer is unchanged, since convergence is still tested on the first solve after an update. Recommended: (a). Decided 2026-12-01: (a), built in PostM1.10-x1 (§3) |
| Decide | Scope proposal (found 2026-12-01 in the period-1 diagnosis, outside any scope): under PARCS's Wielandt shift rule at nodal update period 1, the hybrid solve of the vacuum verification grid diverges (coupling-correction change 18.4 at the fourth update, k between 0.15 and 0.33) and the process aborts on the invariant check that the Wielandt eigenvalue is positive (`solve_eigenvalue`, TM Eq. (4.8)) instead of stopping not converged. Valid input reaches an invariant check, so it is a defect; the PARCS path is unchanged since 1.9 [INFERENCE: not run on the 1.9 code]. Options: (a) stop the solve not converged with a reported reason when γ ≤ 0 or 1/k' ≤ 0, with a regression test on that grid; (b) the same plus a minimum nodal update period on input | Before milestone 2 is frozen | Presented 2026-12-01 with the diagnosis; decided 2026-12-01: (a), built in PostM1.10-x1 (§3) |
| Decide | Scope proposal (found 2026-12-01 in PostM1.10-x1, outside its scope): two invariant checks after an eigenvalue solve could abort the process on a result that stopped not converged, instead of reporting it. (1) The adjoint normalization in `solve_adjoint` asserts Σ V S > 0 and a positive adjoint fission weight; the adjoint runs only after a converged forward solve, but an adjoint solve that stops (positivity stop or eigenvalue stop) leaves an adjoint flux whose weight is not proven positive. (2) The power scaling in `solve_steady_state` (TM Eq. (3.10)) asserts a positive total fission power. The returned flux has a non-negative total fission source (the sign normalization at the end of the solve), but the power weights κΣ_f are not the source weights νΣ_f; after an eigenvalue stop the kept flux is that of a completed iteration, while after a positivity stop it is the last iterate, not positive at every fissile node, so a total power ≤ 0 is not excluded. Both predate PostM1.10-x1; no input is known to reach them. Options when taken up: stop not converged with a reported reason, as the eigenvalue stop does, with a regression test for each | When the code generally works and is tested by trying to break it | Presented 2026-12-01 in the PostM1.10-x1 report; the Captain's decision 2026-12-01: added, not addressed now |

The statepoints in `~/Programming/OpenMC_inputs/BEAVRS_minimal/beavrs_parameter_sweep/`
(610 MB) are in no repository. If they are lost, the present library can only be rebuilt
with 72 new OpenMC runs (8.3 h). The library writer records the SHA-256 of each one it reads.
**Risk accepted (2026-11-18):** the Captain keeps no backup during milestone 1; losing the
files costs the 72 runs, or turns the bit-identical re-extraction benchmark into a
statistical one. They go to Zenodo together with the DM1 statepoints when DM1 closes. The
README, `SHA256SUMS` of the present files and the BEAVRS MIT notice stay in
`~/Programming/OpenMC_inputs/zenodo_beavrs_parameter_sweep/`; the README needs a limitations
section first (low statistics, boron fixed at 975 ppm, rods all in or all out, code exercise
only). This plan does not commit them.

## 2. Engineering baseline (all sub-milestones)

Fixed in `CODING_STANDARDS.md` in 1.1. Listed here so that the Captain approves them with
the plan.

- **Language and build.** C++23, extensions off; CMake ≥ 3.28 with presets (the presets need
  CMake ≥ 4.3 from 1.8); Ninja.
  Dependencies, all GPL-3.0-compatible: HDF5 C++ API 1.14.6 (BSD-style), Eigen 5.0.1
  (MPL-2.0, sparse matrices; its BiCGSTAB and incomplete LU until PostM1.6-x1), GoogleTest 1.17
  (BSD-3-Clause), OpenMP from PostM1.6-x1 (the GCC presets use GCC's libgomp, GPL with the
  runtime exception; the Clang presets use LLVM's libomp, with Archer in `tsan-clang`,
  Apache-2.0 with the LLVM exception). Third-party
  headers are included as system headers so that warnings-as-errors applies to our code only.
- **Names** (approved 2026-11-17). Library target `nts_core` and namespace `nts` ("nodal
  thermal-hydraulic simulator"); executable `urus` (Uppsala universitets reaktorsimulator).
  Types `PascalCase`; functions and variables `snake_case`; members end in `_`. Physics
  symbols follow TM §2. Every variable with a unit names it where the type does not
  (`width_cm`, `power_w`).
- **Units.** Inside the engine: cm, s, K, kg m⁻³, ppm, W, J. Conversions happen only when
  reading input files; the contracts name one accepted unit per quantity and reject the rest.
- **Layout.** `src/nts/<area>/` (`common`, `io`, `xs`, `cmfd`, `nodal`, `solve`); `app/`
  (the `urus` main); `tests/unit/`, `tests/verification/`, `tests/end_to_end/`;
  `tools/inputs/` (Python problem-input writer); `tools/references/` (reference scripts);
  `tools/ci/` (local CI); `docs/contracts/` (problem input, nodal library, output).
- **Errors.** Input and data errors are collected as diagnostics in `std::expected` and
  reported together, each naming the file, dataset and entry. HDF5 exceptions are caught at
  the I/O boundary. Internal invariants use the invariant check `NTS_ASSERT`, which is on in
  every build including release and aborts with file, line and message. No raw
  `new`/`delete`, no mutable globals, `double` throughout, never `-ffast-math`.
- **Floating point.** Debug and sanitizer builds trap invalid operations, division by zero
  and overflow in the executable and the tests (glibc `feenableexcept`), so a NaN stops the
  run where it is made.
- **Node ordering.** x fastest, then y, then z, as in the present library. Group index 0 is
  fast and 1 is thermal; delayed groups are 0–7.
- **Equations.** Every function that implements a TM equation cites it, for example
  `// TM Eq. (5.23)`. A departure from PARCS or SIMULATE-5 needs the Captain's approval
  before code (AGENTS.md).
- **Tests.** Unit tests build their HDF5 fixtures in C++, so they need no Python. End-to-end
  tests run `urus` on inputs written by `tools/inputs/`. Benchmark references come from
  committed reference scripts that share no code with the engine.

### 2.1 Iteration tolerances

| Set | ε_k | ε_L2 | ε_L∞ | Inner ε_erf | Used for |
|---|---|---|---|---|---|
| Production (PARCS defaults, TM §4.6, §4.5) | 5e-6 | 5e-5 | 5e-4 | 0.01 | BEAVRS run; solver option defaults |
| Verification | 1e-12 | 1e-11 | 1e-10 | 0.01 | Every benchmark of §5 except BEAVRS and the TM §19.1 script comparison |

Justification: each verification tolerance of §5 must exceed the iteration error by at least
100×, so that an iteration error can never pass for agreement. The inner tolerance does not
change the converged solution (TM §4.5). Every run also reports the residual
‖Mφ − λFφ‖₂/‖λFφ‖₂ and the largest change of D̂ in the last nodal update (TM §4.6).

## 3. Sub-milestones

Ordered so that each can be tested against the ones before it (TM §22). One session each.
Each sub-milestone lists the DBC nodes it builds or changes; at contract freeze those nodes
become `partial`.

### 1.1 Foundations

**State.** Done 2026-11-17 (reviewed and merged into `milestone-1`; gate results in
`CURRENT_PROJECT_STATE.md` §3).

**Builds.** `CODING_STANDARDS.md` (§2 above, plus clang-format and clang-tidy settings:
100 columns as in ruff, 4-space indent; tidy families bugprone, performance, modernize,
readability, misc and clang-analyzer, warnings as errors). `CURRENT_PROJECT_STATE.md`
(milestone and sub-milestone state; every prerequisite with its state; last gate results).
`CMakeLists.txt` and `CMakePresets.json`. `.clang-format`, `.clang-tidy`. The local CI
script `tools/ci/local_ci.py`. The toolchain manifest extended with GoogleTest and Eigen
(`pkg-config --modversion`). `NTS_ASSERT` and the floating-point trap.

**Presets** (configure, build and test each):

| Preset | Compiler | Build | Purpose |
|---|---|---|---|
| `dev-gcc` | GCC | Debug | Default development; warnings as errors |
| `dev-clang` | Clang | Debug | Writes `build/dev-clang/compile_commands.json` for clangd and clang-tidy |
| `asan-ubsan-clang` | Clang | Debug | Address and undefined-behaviour sanitizers, no recovery |
| `tsan-clang` | Clang, libomp and Archer | Debug | Thread sanitizer (separate build, LOCAL_ENVIRONMENT); `tsan-gcc` until PostM1.6-x1 |
| `release-gcc` | GCC | Release, `-O3` | Invariant checks stay on |

**Local CI**, cheapest step first; a failed step is a failed run: toolchain check, license
header check, `clang-format --dry-run -Werror`, `ruff check`, `ruff format --check`,
`basedpyright`, `pytest`, `check_dbc.py`, every preset (configure, build, `ctest`), and
`clang-tidy` on the `dev-clang` database. Prints one pass/fail line per step.

**DBC.** `dbc.toml` `test_globs` gains `tests/**/*_test.cpp` so that engine tests count; this
is a configuration change the Captain approves with this plan. Nodes: `BuildPresets`,
`LocalCi`, `ToolchainPin`, and `RuntimeChecks` (added in review: the invariant check and the
floating-point trap fitted no node).

**Acceptance.** All presets build and pass; the local CI passes; a test shows that
`NTS_ASSERT` aborts with its message; another shows that a floating-point trap stops the
program in debug builds.

### 1.2 Library contract and the present library

**State.** Done 2026-11-19 (reviewed and merged into `milestone-1`; gate results in
`CURRENT_PROJECT_STATE.md` §3).

**Contract** (`docs/contracts/nodal_library.md`, format version 1, frozen at the end of 1.2
because DM1 writes to it):

- Root attributes: format version, energy groups = 2, delayed groups = 8, group boundary
  0.625 eV, generator name and commit.
- Composition sets `/composition_sets/<set>/`: each set has its own axes, drawn from the
  vocabulary fuel temperature (K), moderator density (kg m⁻³), moderator temperature (K) and
  boron (ppm). Each axis is strictly ascending, with length ≥ 1. A length-1 axis is a fixed
  value, and any other state on that axis is a clamp. `names[N]` lists the compositions.
- Quantities shaped `[N, axes…]` (`[N, axes…, 8]` for β and λ), each with `value`,
  `std_dev` and a `units` attribute: D₁, D₂ (cm); Σ_a1, Σ_a2, Σ₁₂ as the effective
  down-scatter (TM Eq. (3.5)), Σ₂₁, νΣ_f1, νΣ_f2 (cm⁻¹); κΣ_f1, κΣ_f2 (J cm⁻¹); 1/v₁, 1/v₂
  (s cm⁻¹); β (1); λ (s⁻¹). Optional, all absent from the present library: Σ_f (L3) and
  discontinuity factors (6 faces × 2 groups; L10). Composition sets and optional quantities
  are additive; a later milestone (rod linkage, milestone 2) adds them without changing
  what version 1 means.
- `valid[N, axes…]` (uint8): 0 marks an entry that holds no physical value (L14). The writer
  sets 0 where any quantity breaks its entry rule (`docs/contracts/nodal_library.md` §3.3:
  non-finite, D ≤ 0, Σ_a ≤ 0, Σ₁₂ ≤ 0, 1/v ≤ 0, a negative σ, β or λ, …).
- Provenance group: per entry the statepoint SHA-256 and the full-core k ± σ of the run it
  came from; OpenMC version, nuclear data library, batches, inactive batches, particles.

**Submodule** (commits in `external/BEAVRS_minimal`, pushed to `origin`, then a pointer
update here):
- `run_model.py` and `sweep.py` share one extraction function (`openmc.mgxs` from a
  statepoint: mean and standard deviation of every quantity, Σ₂₁, flux).
- A library writer re-extracts all 72 states from a statepoint directory given as an
  argument and writes the contract file. Rodded and unrodded data become separate
  compositions (TM §7.1); the moderator-density axis is sorted ascending; κ is converted
  from eV to J. β's standard deviation is propagated to first order without correlations,
  and the attribute says so.
- **Reproduction check** before replacement: every re-extracted raw quantity (Σ₁₂ before
  the Eq. (3.5) correction) equals the present file's value bit for bit, with NaN at the
  same entries (same `openmc.mgxs` code path). A difference stops the replacement and is
  reported.

**Engine.** Reads the library into memory and validates it: format version; group counts
(any other count is rejected, O2); units; axes ascending and finite; shapes consistent;
every quantity and standard deviation present; a zero delayed abundance is allowed (P7).
Validity is checked per composition actually used (1.3): a used composition with any
invalid entry is rejected, naming the entry.

**DBC.** Nodes: `LibraryContract`, `FullCoreReference` (the writer), `LibraryReader` (the
library's rules); `InputValidation` redefined, planned until 1.3 (§9, 2026-11-18).

**Acceptance.** Every rule has a rejection test naming composition, quantity and entry,
swept over both energy groups and all eight delayed groups, NaN, ±Inf, a length-1 axis and a
non-ascending axis. An end-to-end test reads the replaced library and finds 7650
compositions with the same invalid-entry counts per quantity as TM §19.3, all in the 32
corner columns.

### 1.3 Problem input and cross-section model

**State.** Done 2026-11-19 (reviewed and merged into `milestone-1`; gate results in
`CURRENT_PROJECT_STATE.md` §3).

**Contract** (`docs/contracts/problem_input.md`, format version 1, neutronics part; later
milestones add rods, channels, loop and knobs):
- Geometry: node widths along x, y and z (cm, non-uniform allowed); a composition map
  `int32[z][y][x]` indexing the input's composition list, with −1 marking an excluded
  position outside the domain.
- Boundary conditions per group on each of the six bounding faces, plus one for exterior
  faces (faces next to an excluded position), as the albedo α_b of TM Eq. (4.4),
  J_out = α_b φ_s: reflective (0), vacuum (Marshak, 1/2), zero flux (10³⁰), or an input
  albedo per group.
- Library binding: library path (relative to the input) and the library composition name
  of each input composition.
- Operating state: thermal power (W, > 0); node state as uniform values or `[z][y][x]`
  arrays of Doppler temperature, moderator density, moderator temperature and boron.
- Solver options with the defaults of §2.1 and TM: kernel ∈ {finite difference (D̂ = 0),
  NEM, ANM, hybrid}, default hybrid; switch threshold 0.01 (O8); Wielandt δk = 0.04 (TM
  §4.4); nodal update controls (TM §6.1); outer and inner iteration limits; adjoint on/off.

**Input validation**: positive finite widths; map shape matching the widths; at least one
included position; every index resolves to a library composition; per-node states finite
and physical; input albedos finite and ≥ 0 (TM §4.2); the validity of used compositions
(1.2). All errors are reported together.

**Python input writer** (`tools/inputs/`): dataclasses written to the contract with h5py;
pytest round trip. It does not validate; the engine is the authority.

**Cross-section model** (TM §7.1–§7.5, steps 1 and 4 of §7.4 only; rods and poisons are
later milestones): multilinear interpolation of Eq. (7.2) in (√T_D, ρ_m, C_B, and T_m when
the set has that axis), interpolating 1/(3D_g) and recovering D_g. Clamps are counted per
node, axis and side. For the present library the moderator states are one coupled axis
entered with ρ_m (TM §7.3).

**DBC.** Nodes: `ReactorDescription`, `OperatingState`, `SolverOptions`, `LibraryBinding`,
`InputValidation`, `CrossSectionModel`.

**Acceptance.** Cross-section table interpolation benchmark (§5); validation rejection tests
for every rule above, for interior, edge and corner nodes and for every face.

### 1.3a Input documents

**State.** Done 2026-11-20 on `milestone-1.3a`, merged into `milestone-1`; contract version 2
frozen 2026-11-20. Added 2026-11-20 by the Captain's decision (§9; Project plan §7).

**Why.** A reactor and its nodal library are written once; initial states, control signals
and settings vary from run to run. Version 1 puts all of them in one file, so every new
combination copies the reactor. Version 2 splits the problem input into four input
documents, one responsibility each, that combine freely. It comes before 1.4 because 1.4 to
1.7 write the benchmark inputs; only the 1.3 tests and the input writer use version 1.

**Contract** (`docs/contracts/problem_input.md`, format version 2; the engine stops reading
version 1):
- The problem input has the root groups `reactor`, `initial_state`, `control_signals` and
  `settings`, plus `format_version` = 2. Each root group is either the document itself or an
  HDF5 external link to the root group of a document file. Both forms read the same. The four
  root members are the only external links the engine follows; an external link anywhere
  else is rejected.
- Every document's root carries `document` (its kind: `reactor`, `initial_state`,
  `control_signals` or `settings`) and its own `format_version` = 2. A document of the wrong
  kind or an unsupported version is rejected, naming its file.
- External links resolve against the directory of the problem input, never the working
  directory (the engine resolves the link's file name itself and opens the file, so a missing
  file is a diagnostic naming it). Diagnostics name the file as well as the path inside it.
- **Reactor** (required): the geometry, boundary conditions, library binding and composition
  list of version 1 (later rod banks, channels and loop). The library path resolves against
  the directory of the file that holds the reactor document.
- **Initial state** (required): the thermal power and node state of version 1 (later
  pressure, inlet conditions and rod positions). Attribute `source` = `stated`, the only value
  version 2 accepts; starting from an earlier output is added once the output contract exists
  (1.4 or later), as an additive change. Node-state arrays must have the reactor's shape.
- **Control signals** (optional): the knob schedules of milestones 3 and 4. Version 2 accepts
  only an empty document.
- **Settings** (optional; absent means all defaults): the solver options of version 1 with
  their names and defaults, and `allow_table_clamps` (integer 0 or 1, default 0). Later the
  run length and time-step controls (milestone 3).

**Input validation**, added to 1.3's:
- **Library coverage.** Every node state lies within the first and last point of each state
  axis its composition's set has. A value outside is rejected, naming node, axis and side,
  unless `allow_table_clamps` = 1; then the cross-section model clamps and counts it as in
  1.3. This replaces version 1 §6, where a state outside the table was not an input error.
- A required document missing; a linked file missing or unreadable; a wrong document kind; an
  unsupported version; an external link outside the four root members; a non-empty control
  signals document; an unknown `source`.

**Python input writer**: one dataclass per document; writes the four documents into one
problem input, or each into its own document file plus a problem input that links them by
relative path. It still does not validate.

**Not in 1.3a.** Starting from an earlier output; knob schedules; run length and time steps.
The cross-section model is unchanged.

**DBC.** New node `InputDocuments`. Changed: `ProblemInput` (four documents),
`OperatingState` (the initial state document), `SolverOptions` (the settings document),
`InputValidation` (library coverage, document checks), `InputWriter` (both forms).

**Acceptance.** Every 1.3 test passes on version 2 inputs. One file and four linked files
give the same problem, compared field by field. Rejection tests for every rule above,
including: each document missing, of the wrong kind and of an unsupported version, and
linked to a missing file; a link resolved against the problem input's directory when the
working directory differs; the library path resolved against the reactor document's
directory when that differs from the problem input's; node-state arrays of the wrong shape.
Library coverage: a state below and above each of the four axes, at interior, edge and
corner nodes, rejected by default and clamped and counted when allowed; a one-point axis;
an axis the set lacks is not checked. Writer round trip in both forms. The cross-section
table interpolation benchmark (§5) still passes.

### 1.4 CMFD with zero coupling corrections, eigenvalue, output

**State.** Done 2026-11-27 on `milestone-1.4`, merged into `milestone-1` (gate results in
`CURRENT_PROJECT_STATE.md` §3); output contract version 1 frozen 2026-11-26, version 2 since
2026-11-27 (`docs/contracts/output.md`, §9).

**Builds.** TM §3.3 normalization; §4.1–§4.3 assembly with Eq. (4.6) in the corrected form of
TM Appendix C item 1; boundary conditions Eq. (4.4) on bounding and exterior faces;
Wielandt-shifted outer iteration Eqs. (4.8)–(4.9); BiCGSTAB with Eigen's incomplete-LU
preconditioner (TM §4.5 permits a simpler preconditioner than BILU3D). The inner iteration
stops when the residual has fallen by ε_erf relative to its starting value, or after N_in
iterations. Eigen 5's BiCGSTAB stops on an absolute residual, so each call passes ε_erf times
its starting residual (corrected at close; the frozen text said Eigen's criterion was relative
to the right-hand side). Convergence by Eq. (4.10) plus the residual.

**Output contract** (`docs/contracts/output.md`): k_eff; flux `[2][z][y][x]`; node power (W)
and power density; the run record: convergence state (outer and inner iterations, nodal
updates, δ_k, δ_L2, δ_L∞, residual, largest D̂ change), clamp counts by axis and side, methods
and every solver option as used, SHA-256 of the problem input, of every linked document file
and of the library, engine version and commit, preset, wall time; a valid/invalid flag with
the reason. `urus <input> -o <output>`. Exit status: 0 valid result; 2 input or library
rejected; 3 not converged; 4 converged with clamps.
The output is written in the cases 0, 3 and 4.

**DBC.** Nodes: `CmfdSolve`, `EigenvalueSolve`, `FieldOutput`, `RunRecord`. An L3 rule
diagram of the eigenvalue solve is added if the batch makes its steps real (depth
discipline).

**Acceptance.** Bare homogeneous slab and cuboid benchmark (§5); infinite medium; mirror
symmetry; neutron balance; exit status per case.

**Settled at freeze (2026-11-26).**

- The engine of this sub-milestone provides the finite-difference kernel only. A problem whose
  settings ask for another kernel or for the adjoint is rejected with exit status 2 and a
  diagnostic naming the setting, never run with a substitute; so is a problem with no
  fission production or no fission energy, which has no eigenvalue or no power to scale to.
- Exit status 1 is added for a usage error or an output that cannot be written. The output
  is written to a temporary file and renamed, so a failed run never leaves a partial file.
- M and F are the per-volume rows of TM Eq. (4.7), with the group fluxes of a node adjacent;
  ψ = Fφ in Eqs. (4.8)–(4.10) as written. The flux starts at 1 in both groups with k = 1, and
  is not rescaled between outer iterations: the shifted iteration (4.8)–(4.9) leaves the
  eigenvector's amplitude fixed at convergence. δ_L∞ runs over nodes with νΣ_f > 0.
- The preconditioner is Eigen's incomplete LU with dual threshold, refactored at every outer
  iteration because the shifted matrix changes with k_s (TM §4.5 permits a simpler
  preconditioner than BILU3D). The inner stopping rule is TM §4.5's: residual reduced by
  ε_erf from its value at the start of the call, or N_in iterations.
- Every coupling correction D̂ is stored per node face and is 0 here; the assembly implements
  Eq. (4.6) with D̂, and a unit test checks it with non-zero D̂ against the currents of
  Eqs. (4.1) and (4.5), so 1.5 only fills the values.
- The bare homogeneous reference cases: for each axis, a slab with the same kind (vacuum,
  zero flux, albedo with per-group values) on both of its faces, whose exact solution is the
  root of the 2×2 determinant of the symmetric two-group slab; for each of the six faces, a
  slab reflective on that face and zero-flux on the opposite one (closed form); and cuboids
  with zero-flux and reflective faces (closed form). Transverse faces of a slab are
  reflective. The reference script writes the cases and their eigenvalues to a committed
  table that the verification test reads, so case data are written once.
- End-to-end tests write the library with the C++ library fixture and the problem inputs
  with the input writer, run `urus` and read its output.

### 1.5 Nodal kernels and the interface solve

**State.** Done 2026-11-28 on `milestone-1.5`, merged into `milestone-1` (gate results in
`CURRENT_PROJECT_STATE.md` §3); output contract format version 2 kept, two datasets added
(§9).

**Builds.** NEM (TM Eqs. (5.8)–(5.15)); ANM (5.16)–(5.22) with the implementation notes of
TM §5.5 (series of sin w/w and sinh w/w near w = 0; harmonic mode scaled by cosh w₁); the
two-node solve (5.23)–(5.24) with
discontinuity factors (one when the library carries none); the one-node boundary solve
(5.25)–(5.26); the kernel switch (5.27); D̂ from the interface current; the nonlinear
iteration of TM §6.1 and the safeguards of §6.2 (faces with non-positive flux sums are
skipped and counted; D̂ is never clipped; faces with |D̂| > D̃ are counted and reported).
Transverse leakage comes in 1.6. Until then, input validation rejects a nodal kernel on a
problem with more than one node across any transverse direction.

**DBC.** Nodes: `NodalKernels`, `NemKernel`, `AnmKernel`, `KernelSwitch`,
`DiscontinuityFactors`, `InterfaceSolve`.

**Acceptance.** One-dimensional fuel and reflector slab; two-region slab with discontinuity
factors (§5). Unit tests: ANM equals NEM in the fine-mesh limit; the node pair is symmetric
under reflection; switch thresholds 0 (ANM everywhere) and above 1 (NEM everywhere); the
decoupled branch Σ₁₂ = 0; no overflow at a large node buckling; the series branch continuous
with the closed form at its threshold; both groups and every boundary kind on both sides.

**Settled at freeze (2026-11-27).**

- Kernels `nem`, `anm` and `hybrid` are accepted; `finite_difference` keeps D̂ = 0 and does
  no nodal update, and its iteration is the one of 1.4 unchanged. The adjoint stays rejected.
- The 1.5 restriction: a nodal kernel on a reactor with more than one position along more
  than one axis is rejected with exit status 2, the diagnostic at the `kernel` setting. A
  one-dimensional problem may lie along x, y or z.
- Transverse leakage until 1.6 is flat: ℓ̄ of TM Eq. (5.4) from the CMFD currents by
  Eq. (3.9), ρ₁ = ρ₂ = 0 (the flat-leakage option of TM §5.2). It is zero when the transverse
  faces are reflective, and then the analytic kernel is exact.
- A nodal update covers all three directions: the two-node solve on every interior face and
  the one-node solve on every face without neighbour whose albedo is non-zero in some group
  (bounding faces and faces toward excluded positions alike). A face with zero albedo in both
  groups keeps D̂ = 0. Zero-flux faces use α = 10³⁰ in Eq. (5.25) as in Eq. (4.4).
- The kernel of each node is chosen at every nodal update: `nem` and `anm` everywhere as
  named, `hybrid` by Eq. (5.27) with k∞ of Eq. (5.3) (0 for a node without production) and
  the current k_eff.
- Safeguards (TM §6.2, extended [OURS]): a face-group update is skipped, D̂ kept, and counted
  when the flux sum of Eq. (4.3) or the node flux of Eq. (5.26) is not positive, or when a
  system of the kernels or of Eqs. (5.23), (5.25) is singular (for ANM, det A = 0 with a
  non-zero leakage source; with ℓ̄ = ρ = 0 the particular solution is zero and A is not
  inverted). Counted per face and group, an interior face once.
- Iteration (TM §6.1): D̂ = 0 at start; a nodal update after every N_upd outer iterations
  counted from the start or the last update, and after any outer iteration whose tests (4.10)
  hold unless it directly follows a nodal update; converged when the tests hold on the outer
  iteration directly after a nodal update. D̂ ← ω_D D̂_new + (1 − ω_D) D̂_old;
  `coupling_correction_change` is the largest |D̂ change| of the last update.
- Output (additive, format version 2 kept): `convergence/skipped_face_updates` (summed over
  the run) and `convergence/dominance_loss_faces` (|D̂_g| > D̃_g after the last update);
  `methods/kernel` names the kernel setting.
- The one-dimensional slab cases: fuel IAEA material 2 (D 1.5, 0.4 cm; Σ_a 0.01, 0.085;
  Σ₁₂ 0.02; νΣ_f 0, 0.135 cm⁻¹) and reflector IAEA material 4 (D 2.0, 0.3; Σ_a 0, 0.01;
  Σ₁₂ 0.04), no axial buckling; 120 cm fuel reflective at x = 0, 30 cm reflector vacuum at
  the other end. Recovered from the TM §19.1 script; finite differences at 0.5 and 0.25 cm
  reproduce 1.0507041, 1.0507060 and the extrapolated 1.0507067. The discontinuity-factor
  case is the same slab with f = (1.05, 0.92) on every face of the fuel and (0.97, 1.15) on
  every face of the reflector. The reference script writes k and the node-average fluxes,
  normalized to unit total fission production per unit transverse area, to a committed table.

### 1.6 Transverse leakage and the three-dimensional nodal solution

**State.** Done 2026-11-29 on `milestone-1.6`, merged into `milestone-1` (gate results in
`CURRENT_PROJECT_STATE.md` §3); problem input and output contracts format version 2 kept,
one setting and two datasets added (§9).

**Builds.** Quadratic transverse leakage (TM Eqs. (5.4)–(5.6)) with the ghost node of O7 at
boundaries and next to excluded positions; the nonlinear iteration in two and three
dimensions; the 1.5 restriction removed.

**DBC.** Node: `TransverseLeakage`; `NodalKernels` and `CmfdSolve` change.

**Acceptance.** IAEA 2D and 3D benchmarks (§5); the 1D cases of 1.5 unchanged when run as
thin 3D problems with reflective transverse faces.

**Settled at freeze (2026-11-28).**

- The quadratic of TM Eq. (5.4) is built for every node and direction u at each nodal update:
  ℓ̄ of the node and of its two neighbours along u, each the sum over the other two directions
  of L of TM Eq. (3.9) from the CMFD currents on the D̂ before the update (step 4.1); ρ₁ and ρ₂
  by Eqs. (5.5)–(5.6) with the neighbours' widths along u.
- A missing neighbour (bounding face or face toward an excluded position) follows O7 group by
  group: where the face's albedo is zero in group g, the mirror image (ℓ̄±_g = ℓ̄_g, r± = 1);
  otherwise the zero-leakage ghost node (ℓ̄±_g = 0, r± = 1). Zero-flux, vacuum and non-zero
  albedo faces all take the ghost [OURS, O7].
- The flat-leakage option of TM §5.2 becomes a setting: `transverse_leakage` in the settings
  document, `quadratic` (default) or `flat` (ρ₁ = ρ₂ = 0, the 1.5 behaviour); additive, problem
  input format version 2 kept. `methods/transverse_leakage` in the output names it (additive,
  output format version 2 kept). Ignored by the finite-difference kernel.
- The 1.5 restriction is removed: a nodal kernel is accepted on any reactor.
- IAEA cases, in memory like the slab cases. Data, geometry and maps from ANL-7416
  Supplement 2, ID.11-A2 (2D) and ID.11-A1 (3D), transcribed into a committed table with page
  citations and checked against the page images. Quarter core, reflective at the symmetry
  faces. External faces: albedo 0.4692 in both groups, the specification's equivalent of no
  incoming current, as in TM §19.1 item 1 (its 10 cm result, 1.029609 with NEM, is 0.2 pcm from
  MEDIUM-2's own 10 cm value 1.029611, ID.11-A2-3). 2D:
  one axial layer with reflective z faces, the axial buckling 0.8 × 10⁻⁴ cm⁻² entered as
  D_g B_z² added to Σ_ag (the specification's equation). Assembly power: the volume integral of
  νΣ_f φ (κΣ_f ∝ νΣ_f in the fixture) over each fuel assembly, normalized to a fuel-assembly
  average of 1, compared on the octant numbering of the specification's Fig. 1.
- IAEA runs at the verification tolerances of §2.1. 2D: finite difference, `nem`, `anm` and
  `hybrid` against the TM §19.1 row 1 values (0.1 pcm), and `hybrid` against MEDIUM-2 (3 pcm,
  0.003); flat against quadratic leakage reported. 3D (changed by the Captain 2026-11-28,
  §5): `hybrid` on a 5 cm × 5 cm × 10 cm mesh against NESTLE NEM on that mesh (5 pcm, 0.005);
  the difference from VENTURE extrapolated on the 10 cm mesh reported. Both 3D runs only in
  `release-gcc`. Until 2026-11-28: `hybrid` against VENTURE extrapolated (5 pcm, 0.005).
- Thin 3D slab cases: the 1.5 slabs with two positions along each transverse axis and
  reflective transverse faces give the 1.5 results within the 1.5 tolerances.

### PostM1.6-x1 Parallel processing architecture

**State.** Contract frozen 2026-11-29 on `milestone-1.6-x1` (the Captain's decision of §1.2);
closed 2026-11-30 and merged into `milestone-1`.

**Builds.** The engine's execution layer for shared-memory parallelism, with results
bit-for-bit identical for every thread count; the engine's own BiCGSTAB (PARCS §3.2.1) with the
BILU3D preconditioner (PARCS §3.2.3–3.2.6, TM §4.5), replacing Eigen's BiCGSTAB and incomplete
LU; the nodal update, the CMFD assembly and the vector operations of the eigenvalue iteration on
that layer; `urus --threads`.

**DBC.** New L1 node `Parallelism` with its L2 diagram (`ThreadCount`, `ThreadPool`,
`WorkBlocks`, `DeterministicReduction`, `ThreadInvariance`); `CmfdSolve` gains an L3 diagram
(`CmfdCouplings`, `CmfdAssembly`, `InnerIteration`, `Bilu3d`); `EsInner`, `EsUpdate`,
`EsNodalUpdate`, `EsFinish`, `RunRecord`, `BuildPresets` and `LocalCi` change.

**Why.** Profile of the IAEA 3D case on the NESTLE mesh (34 × 34 × 38 nodes, `hybrid`,
release build with debug information, 593 s, gdb samples every 2 s): 79 of 79 samples in the
factorization of Eigen's incomplete LU, refactored every outer iteration; the nodal kernels,
the assembly and BiCGSTAB itself each below about 4 %. A parallel nodal update alone would
leave that time in place, so BILU3D comes with the execution layer.

**Acceptance.**

- Every result is bit-for-bit identical at 1, 2, 3 and 8 threads: k_eff, every flux and node
  power, every D̂ and the whole convergence state, checked by exact equality on a
  three-dimensional core with excluded positions, non-uniform widths and mixed boundary
  conditions, with finite differences and with the `hybrid` kernel, and end to end through
  `urus --threads`.
- Every verification case of §5 passes with its reference and tolerance unchanged. Results
  change once by round-off (preconditioner and order of summation); iteration counts may change.
- BILU3D is the exact LU factorization for a problem of one x-row (PARCS Eq. (3.15)), and in
  small three-dimensional problems with excluded positions it equals the factor of Eq. (3.27)
  built from dense matrices in the test.
- `tsan-clang` runs the unit, verification and end-to-end tests without a report; a NaN made
  in a worker thread stops the program in the debug and sanitizer presets.
- The inner-solve tests of 1.4 hold on CMFD-patterned matrices with their assertions unchanged.

**Settled at freeze (2026-11-29).**

- **Threading model** (the Captain's choice): OpenMP. GCC presets link GCC's runtime
  (libgomp), `dev-clang` LLVM's (libomp). The thread sanitizer preset becomes `tsan-clang`:
  Clang, libomp and its Archer tool, which tells the sanitizer about OpenMP's synchronization,
  with `TSAN_OPTIONS=halt_on_error=1:ignore_noninstrumented_modules=1` (accesses inside
  uninstrumented libraries such as HDF5 and the OpenMP runtime are not checked; our code is).
  Measured 2026-11-29: plain OpenMP gives false race reports under the thread sanitizer with
  both runtimes; Clang with Archer reports none on a correct loop and one on a real race.
  `asan-ubsan-clang` links libgomp (`-fopenmp=libgomp`), because libomp leaves a 176-byte
  allocation at exit that the leak checker reports and that would otherwise need a
  suppression. The runtime is a cache variable, `NTS_OPENMP_RUNTIME` (`default` or
  `libgomp`). Nothing needs installing; both runtimes are GPL-3.0-compatible (libgomp GPL with
  the runtime exception, libomp Apache-2.0 with the LLVM exception).
- **Isolation.** OpenMP directives appear in one engine source file, the execution layer; the
  rest of the engine calls its loop and reduction functions. OpenMP is linked privately to the
  engine library. `EIGEN_DONT_PARALLELIZE` is defined so that Eigen never starts threads.
- **Thread count.** An explicit value passed down the solver API from `urus`, never a global
  and never `omp_set_num_threads`; each parallel loop asks for that many threads. `urus
  <input> -o <output> [--threads N]`, default every hardware thread
  (`std::thread::hardware_concurrency()`, 1 when it reports 0), N from 1 to 4096 [OURS]; any
  other value is a usage error (exit status 1). Recorded as `provenance/threads`. It is not a
  solver option and is not in the settings document. Output contract format version 2 kept
  (additive, contract §7).
- **Determinism** (the Captain's choice: invariant). Work is cut into work blocks whose size
  is a fixed number of items (nodes, matrix rows or vector entries), never derived from the
  thread count. A loop whose blocks write disjoint data needs nothing more. Every sum, maximum
  or count over blocks is a deterministic reduction: one partial per block, each computed in
  item order, combined in block order. OpenMP `reduction` clauses and floating-point atomics
  are not used. Blocks are handed out dynamically (`schedule(dynamic, 1)`), which cannot change
  a result.
- **Floating-point traps.** Worker threads inherit the floating-point environment of the
  thread that creates them (pthread_create(3)); every main configures it first, so a NaN made
  in a worker thread traps. A death test checks it.
- **BiCGSTAB** as listed in PARCS §3.2.1, with the stopping rule of TM §4.5 unchanged: stop
  when the recurrence residual r_i has fallen to ε_erf times ‖b − A x₀‖, or after N_in
  iterations; the reported final residual is ‖b − A x‖ recomputed. Zero denominators: s = 0
  (so (t, t) = 0) means x_{i−1} + αy is the solution, and the solve ends converged; ρ_i = 0 or
  (r₀, v_i) = 0 with r ≠ 0 is a breakdown, and the solve ends at the current iterate, flagged;
  the outer iteration continues and its own tests decide. Inner products and norms are
  deterministic reductions; matrix-vector products are parallel over rows.
- **BILU3D**, no departure from PARCS. Planes are z, rows y and columns x, matching the node
  order (x fastest, then y, then z). Each node's diagonal block is a full 2 × 2 (the two groups
  coupled exactly); couplings between nodes are diagonal (same group only, PARCS §3.2.4). An
  excluded position holds no unknown: a row may be empty or split into segments, and the
  coupling across a face toward it is zero. Each plane's blockwise incomplete LU
  (Eqs. (3.19)–(3.26)) keeps the three main diagonal blocks of Δ_{j−1}⁻¹ by the recursions of
  Eqs. (3.24)–(3.25). The planes are factorized in parallel, one work block per plane; the
  substitutions of Eqs. (3.28)–(3.33) sweep the planes in order, as in PARCS. The factorization
  is rebuilt for every inner solve, since A = M − F/k_s changes each outer iteration (as
  before). The inner solve asserts that the matrix has no entry outside this pattern.
- **API.** The CMFD system carries its layout (planes, rows, the nodes of each row and every
  node's neighbour across each face), built from the reactor. The inner solve takes the layout,
  the matrix and the thread count; the steady state, the eigenvalue solve, the nodal update and
  the assembly take the thread count. The inner solve moves to its own source file.
- **Parallel loops.** The nodal update: the leakages and transverse shapes of step 4.1 and the
  responses of step 4.2 per node, the candidates of steps 4.3–4.4 per node (an interior face
  from its plus side), the relaxed application of step 5 and the dominance count per block
  (TM §6.1). The assembly of M and F per row. In the eigenvalue iteration: Fφ, the inner
  products of TM Eq. (4.9), the changes of Eq. (4.10) and the residual of TM §4.6. In the
  steady state: the power sum of TM Eq. (3.10) and the scaling. The cross-section model stays
  serial.
- **IAEA 3D in the debug presets** (the Captain's request): the IAEA 3D tests return to the
  debug test presets if the two of them run in 2 min or less in `dev-gcc`; otherwise they stay
  release-only and the time is reported.
- **Timings** (the Captain's request): IAEA 3D, NESTLE mesh, `release-gcc`, at 1, 2, 4, 8 and
  14 threads, each with its convergence state. No speed target; P8 stays open. The machine has
  6 performance and 8 efficiency cores (20 hardware threads), so the times are indicative.

**Settled during the work (2026-11-29).**

- **N_in** (the Captain's decision): the default inner iteration limit, in the engine, the
  problem input contract §7 and the verification options, is 5 instead of 1. With BILU3D and
  N_in = 1 the outer iteration diverged: the inner residual grew from one outer iteration to the
  next until the Wielandt eigenvalue turned negative. Cases: IAEA 3D on the NESTLE mesh (k
  1.02913 by outer iteration 19, then divergent, aborted at 572), the bare homogeneous cuboids,
  and the 2×2×2 infinite medium with k∞ > k_s. The incomplete LU had hidden it by solving these
  systems almost exactly in one step. PARCS §10.1.7 sets N_in = 1 for most practical
  calculations and recommends 3 or 5 for irregular convergence, so this is no departure.
  Release, all tests: N_in = 3 and 5 both pass; IAEA 3D NESTLE takes 111 and 112 outer
  iterations, and the hardest axial slab (160 nodes) 827 and 404, against 3211 with N_in = 1.
  BILU3D was checked first: it agrees with an independent dense build of Eq. (3.27) to 4e-16,
  with symmetric and non-symmetric couplings and with excluded positions.
- **Axial slabs.** A pure z-line on a fine axial mesh converges slowly (160 nodes: 8 outer
  iterations before, 377–505 now). Between planes BILU3D is block symmetric Gauss–Seidel
  (Eq. (3.16)), which PARCS §3.2.5 justifies only for axial coupling weaker than radial. The
  references and tolerances are met; no change is made.
- **Inner-solve exits** beyond the freeze text: ω_{i−1} = 0 and (t, t) = 0 with s ≠ 0 are also
  breakdowns; a right-hand side b with every entry 0 and a non-zero residual gives x = 0 (the
  solution), with 0 iterations. The test is entry by entry, because b · b underflows to 0 for a
  tiny non-zero b.
- **Address sanitizer runtime.** The freeze's `-fopenmp=libgomp` for `asan-ubsan-clang` does not
  work: Clang then ignores every OpenMP directive (`_OPENMP` undefined), so that preset ran
  serially. It uses libomp like `dev-clang`; its tests set `KMP_AFFINITY=disabled`, which turns
  off libomp's affinity detection, the source of the 176-byte allocation, so no leak
  suppression is needed. `NTS_OPENMP_RUNTIME` is removed, and the execution layer refuses to
  compile without OpenMP.
- **Exceptions in loop bodies** (review, 2026-11-30): a work block that throws ends the program
  through `std::terminate` at every thread count, the serial path included, so a failure ends a
  run the same way whatever the thread count. The engine's invariant checks abort and never
  throw. A BiCGSTAB breakdown stays flagged in the inner-solve result only, and the outer
  iteration goes on, as frozen.

**Tests.** The execution layer: block ranges; every block run once; reductions at 1, 2, 3 and
8 threads equal to the serial fold bit for bit; the trap in a worker thread; a thread count of 0
rejected. BILU3D: exact on one x-row; equal to the dense factor of Eq. (3.27) on small
three-dimensional problems with excluded positions, non-symmetric couplings and both groups; a
matrix outside the pattern rejected. The inner solve: the 1.4 inner tests rewritten on
CMFD-patterned matrices with their assertions; equal results at 1, 2, 3 and 8 threads.
Invariance of the nodal update, the steady state and `urus --threads`; `--threads` usage errors;
`provenance/threads` and the new method strings in the output.

**Work order.** (1) Freeze; the build integration and preset rename by the orchestrator. (2)
One batch of workers, one owner per file: the execution layer; BiCGSTAB and BILU3D; the
parallel engine loops and the API change with every caller; `urus`, the output and the
end-to-end tests. (3) Every preset and the local CI; the timings. (4) Review, blocker ledger,
close.

### 1.7 Adjoint, BEAVRS on the present library, milestone gate

**State.** Done 2026-11-30 on `milestone-1.7`, merged into `milestone-1`; output contract
format version 2 kept, additive (§9).

**Builds.** The adjoint of the final CMFD operator with D̂ frozen (TM §9.1, Eq. (9.1)), with
volume weighting applied once, to the transposed volume-integrated system; adjoint flux and
eigenvalue in the output. `tools/inputs/` gains the BEAVRS writer for the present library:
15 × 15 × 17 nodes, radial pitch and axial layers from the library's mesh; the 32 corner
columns excluded using the core map in the submodule's `beavrs` package; vacuum (Marshak) on
every exterior face; unrodded compositions; T_D = 750 K and ρ_m = 740 kg m⁻³ (both between
grid values, so interpolation is exercised without clamps); 975 ppm (the only boron value);
thermal power from the BEAVRS specification, cited. Both BEAVRS runs (hybrid kernel and finite
difference) also compute the adjoint flux (the Captain, 2026-11-30).

**DBC.** `AdjointEdits` splits into an L3 diagram (adjoint flux, dynamic reactivity,
point-kinetics parameters); the adjoint flux becomes `implemented`, the rest stays
`planned`. `FieldOutput`, `RunRecord` and `InputWriter` change.

**Acceptance.** The forward–adjoint and volume-weighting rows of §5, for finite differences
and for frozen nodal D̂, both groups, every boundary kind; the adjoint bit-for-bit identical at
1, 2, 3 and 8 threads; the BEAVRS row of §5 with both kernels; every earlier §5 case unchanged.

**Settled at freeze (2026-11-30).**

- **Method** (TM §9.1, PARCS §9.4, no departure): after a converged forward solve, the
  per-volume matrices M and F of the final CMFD system (the one the forward residual is taken
  on; for a nodal kernel the system of the last nodal update, D̂ frozen) are transposed, and
  Mᵀw = λFᵀw is solved by the same Wielandt-shifted inverse iteration, BiCGSTAB and BILU3D,
  with the same solver options, from w = 1 and k = 1, without nodal updates. The adjoint flux
  is φ*_g^m = w_g^m / V^m. This solves the transposed volume-integrated system
  (VM)ᵀφ* = λ(VF)ᵀφ*, since V is diagonal, and weights the volume once (TM §9.1's warning).
  Mᵀ and Mᵀ − Fᵀ/k_s keep the CMFD pattern (the node's 2×2 block and same-group neighbours), so
  the inner solve and its preconditioner apply unchanged.
- **Fission-source change of the adjoint.** Fᵀw has both groups' rows at a fissile node
  (νΣ_fg w_1 in row g), while Fφ has only the fast one. δ_L∞ of TM Eq. (4.10) is taken over
  both group rows of the fissile nodes, a row whose source is zero before and after counting 0;
  this leaves every forward result bit for bit unchanged.
- **Normalization** [OURS; PARCS fixes none, the TM §9.2–9.3 edits are ratios]: the adjoint
  flux is dimensionless, scaled so that its fast-group mean weighted by the forward fission
  source is 1: Σ_m V^m φ*_1^m S^m = Σ_m V^m S^m with S^m = νΣ_f1 φ_1 + νΣ_f2 φ_2 of the forward
  solution. Its sign follows.
- **When it runs.** Only when the setting `adjoint` is 1 and the forward solve converged; a
  forward solve that did not converge leaves no adjoint (exit status 3 for the forward).
  `adjoint` = 1 is no longer rejected.
- **Validity.** A run is valid only if every solve it asked for converged. An adjoint that
  reaches the outer iteration limit gives exit status 3 with the reason
  `not converged: adjoint outer iteration limit <n> reached`.
- **Output** (format version 2 kept, additive): `eigenvalue/adjoint_k_eff` and
  `eigenvalue/adjoint_eigenvalue_difference` (adjoint minus forward k_eff, reported in every
  run, checked only by the benchmarks), `fields/adjoint_flux` `[2][nz][ny][nx]` with units `1`,
  `run_record/adjoint_convergence/` with the datasets of `convergence/`, and
  `methods/adjoint_iteration`, all present exactly when an adjoint was solved. `urus` prints the
  adjoint k_eff, the difference and the adjoint convergence state.
- **Verification.** Forward and adjoint k within 1e-10 at the verification tolerances
  (finite differences, and frozen D̂ from the hybrid kernel; reflective, vacuum, zero-flux and
  albedo faces and an excluded-position exterior; non-uniform widths); the volume-weighting
  case of §5 (Σ₁₂ = 0, νΣ_f2 = 0, non-uniform widths), fast adjoint ∝ fast forward within 1e-9
  per node, and a transposed-matrix residual check; bit-for-bit thread invariance at 1, 2, 3
  and 8 threads with both kernels.
- **BEAVRS writer** (`tools/inputs/`): widths from the library's `provenance/tally_mesh`
  (15 × 15 × 17; 21.50364 cm radially, 365.76/17 cm axially); node (x, y, z) made of
  `unrodded_x<x>_y<y>_z<z>` of set `beavrs_full_core`; the fuel positions from
  `Core.core_lattice_template` of the submodule's `beavrs` package, imported from
  `external/BEAVRS_minimal` explicitly (a plain `import beavrs` resolves to another
  checkout) and without writing bytecode into the submodule; P_th = 3411 MWth (BEAVRS 2.0.2
  specification, Table 1, "Core Power"); T_m = 575 K, unread by this composition set, whose
  moderator temperature is provenance only. Production tolerances (the defaults).
- **BEAVRS runs** end to end in every preset: hybrid and finite differences, adjoint on, each
  exit status 0 (converged, forward and adjoint, no clamps), every forward and adjoint flux
  finite and positive at every node; k_eff, the eigenvalue difference, the residuals and the
  convergence states recorded in `CURRENT_PROJECT_STATE.md`.

**Gate.** §6.

### 1.8 Parallel local CI

**State.** Done 2026-11-30 on `milestone-1.8`, merged into `main` (gate results in
`CURRENT_PROJECT_STATE.md` §3). Proposed 2026-11-30; the Captain decided the same day that
the local CI's tests run in parallel after milestone 1, on their own branch, and that this
comes before 1.9 so that 1.9's gate runs on the faster CI. Started 2026-11-30 on
`milestone-1.8` from `main`; contract frozen with the details settled below. The local CI
took 751.3 s (2447.1 s at the milestone 1 gate).

**Why.** The milestone 1 gate's local CI took about 40 minutes (presets `dev-gcc` 281.8 s,
`dev-clang` 232.5 s, `asan-ubsan-clang` 801.0 s, `tsan-clang` 922.3 s, `release-gcc` 83.2 s,
clang-tidy 109.7 s; `CURRENT_PROJECT_STATE.md` §3). Each preset's `ctest` runs one test at
a time on a 20-thread machine. Every later gate runs the local CI at least once per review
round.

**Builds.**
- **Parallel tests in every preset.** `ctest` runs each preset's tests in parallel, as many
  jobs as the machine has hardware threads unless set otherwise.
- **Unique temporary paths.** Every test that writes files does so under a path unique to
  that test and run, and removes it afterwards, so two tests running at once never share a
  file.
- **No oversubscription.** Each test that starts worker threads declares how many it uses,
  so `ctest` counts them against its job limit. The thread-invariance tests run up to 8
  threads.
- **The toolchain Python's dependency list (note N2).** `pyproject.toml` lists `openmc`,
  which the BEAVRS input writer imports through the submodule's `beavrs` package.

**Settled at freeze.**
- **Job count.** Every test preset runs `ctest` in parallel (`execution.jobs` empty, preset
  schema version 11): as many jobs as the machine has hardware threads, at least 2
  (ctest(1), `--parallel`). `ctest --preset P -j N` sets another count by hand; the local CI
  takes `--jobs N` and passes it on. Preset schema 11 needs CMake ≥ 4.3, so the toolchain
  check's CMake minimum rises from 4.0 to 4.3 (the pinned 4.3.0 already meets it); the
  project files keep `cmake_minimum_required(VERSION 3.28)`.
- **Thread declarations.** CTest's `PROCESSORS` property, set per group of tests by one
  helper in `tests/CMakeLists.txt` from GoogleTest filters. Two fixed counts, never the
  machine's: 8 for the thread-count sweeps (tests whose name contains `ThreadCount`, and the
  execution layer's own `ParallelTest` suite), and 4 (`NTS_TEST_THREADS`, compiled into the
  test executables) for every other test that solves on several threads. The verification
  tests that solved on every hardware thread solve on 4; the end-to-end runs of a problem
  with more than two work blocks pass `--threads 4`. One run keeps urus's default on purpose
  (`UrusEndToEnd.RecordsTheThreadCountOfTheRun`, a two-plane case: at most 2 threads).
- **Temporary paths.** The existing pattern stays: a directory under the system temporary
  directory named for the test and the process id, removed when the test ends. The two tests
  that broke it (the output tests' shared directory, never removed; the SHA-256 tests'
  shared directory without a process id) follow it.
- **`openmc`.** A required dependency, `openmc>=0.15` (the installed minor, as for the other
  dependencies): every preset's end-to-end tests run the BEAVRS writer, so no gate passes
  without it. OpenMC is not on PyPI; it is installed with OpenMC's own instructions, and the
  toolchain check already requires the `openmc` executable (≥ 0.15).
- **Presets build one after another**, as before; the builds already use every core.

**DBC.** `LocalCi` changes (its tests run in parallel, each declaring its threads);
`ToolchainPin` changes (CMake ≥ 4.3 for the presets). No new node.

**Acceptance.**
- **Same results.** The local CI passes all its steps, with the same tests passing and
  skipped in every preset as at the milestone 1 gate (1304 per debug preset; 1305 of 1306 in
  release, one skipped).
- **Not flaky.** Every preset's tests pass three times in a row in parallel, the sanitizer
  presets included.
- **Threads.** The thread-invariance tests stay bit-for-bit identical.
- **Timing.** Every step's wall time is recorded beside the milestone 1 gate's.
- **Python.** `python3 -m tools.toolchain.check_toolchain` passes.

**Not in scope.**
- Changes to any test's assertions or tolerances.
- A CI service outside this machine.

**Gate.** §6 for this sub-milestone: its acceptance, the local CI, and one reviewer (tooling)
on one verified snapshot.

### 1.9 Safeguarded eigenvalue iteration

**State.** Done 2026-12-01 on `milestone-1.9`, merged into `main` (gate results in
`CURRENT_PROJECT_STATE.md` §3). Proposed 2026-11-30; method approved by the Captain the same
day (departure D6, TM §4.7); contract frozen with the details settled below; bracket amended
2026-11-30 with the Captain's approval (see "Amended" below). N2 of the review (§9) decided
2026-12-01 by the Captain: sub-milestone 1.10.

**Why (E1).** With a small Wielandt shift and a distant start, the shifted inverse iteration of
TM §4.4 can converge to a higher harmonic and report it as converged: the large grid with
finite differences, production tolerances and shift 0.01 gave k 1.1148782200 instead of
1.18157193, with 1116 non-positive forward and 1116 non-positive adjoint flux entries, exit
status 0 and a valid record. PARCS sets k_s = k_eff + δk (PARCS §2.1), which falls below the
fundamental eigenvalue when the estimate starts far below it; neither PARCS nor its theory
manual has a guard. Present since 1.4; the default shift 0.04 was not affected in any case
run.

**Builds** (TM §4.7, Eqs. (4.11)–(4.12)).

- **Eigenvalue bracket.** After each outer iteration, the two sides of Eq. (4.11) at the new
  flux bound the fundamental eigenvalue when the coarse-mesh matrix is an M-matrix. The bracket
  restarts when the matrix changes: at the start and after each nodal update.
- **Safeguarded Wielandt shift** (Eq. (4.12)). The first outer iteration after a matrix change
  is unshifted; every later one uses k_s = k_hi + δk, with δk the setting `wielandt_shift`
  (default 0.04, floor 1e-6 unchanged).
- **Positivity of every iterate.** After each inner solve the fission source must be positive
  at every fissile node. If it is not, the inner solve continues; how far is settled at freeze.
- **Fundamental-mode check** at the end of each forward and adjoint solve: every flux in the
  domain positive. For finite differences, and wherever the bracket is proven, a failure makes
  the record invalid with the reason "not the fundamental mode", naming the count of
  non-positive entries. A non-positive nodal adjoint gets its own reason (TM §4.7).
- **Adjoint.** The same rule on the transposed system, with the fast-group adjoint at the
  fissile nodes as the iterate.
- **The PARCS rule kept** as a value of a new setting that selects the shift rule, for
  code-to-code comparison. The safeguarded rule is the default. The problem input contract
  stays at format version 2 under its §10 rule, with the rule recorded under `methods/`.
- **Run record.** The convergence state gains, forward and adjoint, the final bracket, whether
  it is proven (an M-matrix test passed on every matrix it was taken on) and the
  fundamental-mode check's count. Additive to output contract format version 2.

**Settled at freeze (2026-11-30).**
- **Setting.** `wielandt_shift_rule` (settings document, string): `safeguarded` (default,
  Eq. (4.12)) or `parcs` (k_s = k_eff + δk, PARCS §2.1). Recorded under `options/` and in
  `methods/eigenvalue_iteration` and `methods/adjoint_iteration`.
- **Output members**, in `convergence/` and `adjoint_convergence/`:
  `eigenvalue_lower_bound` and `eigenvalue_upper_bound` (float64, units `1`; the bracket of the
  last outer iteration, 0 and +∞ when it gave none), `eigenvalue_bracket_proven` (integer 0/1)
  and `non_positive_flux_entries` (integer).
- **The bracket.** Eq. (4.11) as amended below; without a bound vector (PARCS rule, or no
  M-matrix), the node estimates 1/k^m = 1/k_s + (1/k_eff − 1/k_s) ψ^m/ψ'^m over the fissile
  nodes, with ψ of a node the sum over its two rows, as an estimate. An iteration with an
  undefined row or node gives no bracket. The bracket is proven when the shift rule is
  `safeguarded` and the matrix it was taken on has a bound vector.
- **M-matrix test.** The assembled migration matrix has no positive off-diagonal entry
  (equivalent to the proposal: no dominance-loss face and non-negative boundary
  coefficients). Run on the initial matrix and after every nodal update.
- **Shift guard.** With inexact inner solves the estimate k_eff can exceed k_hi; then
  k_s = max(k_hi, k_eff) + δk keeps the right side of Eq. (4.8) positive. With exact solves
  k_eff ≤ k_hi and the guard never applies. TM §4.7 gains this sentence.
- **Positivity continuation** (safeguarded rule only). A non-positive fission source at a
  fissile node after a shifted inner solve redoes the outer iteration unshifted (A = M; added
  by the amendment); still non-positive, the same linear solve continues from its iterate, up
  to 20 further calls of N_in BiCGSTAB iterations each with the reduction ε_erf (counted as
  inner iterations). Still non-positive: the solve stops as not converged, exit status 3, reason
  `not converged: fission source not positive at outer iteration <i>` (adjoint:
  `not converged: adjoint fission source not positive at outer iteration <i>`).
- **Fundamental-mode check.** Counts the entries (both groups, every node) of the returned
  flux, or of w for the adjoint, that are not positive. Any count above 0 makes the record
  invalid with exit status 3. Reasons: on a matrix that passed the M-matrix test,
  `not the fundamental mode: <n> non-positive flux entries` (adjoint:
  `not the fundamental mode: <n> non-positive adjoint flux entries`); otherwise
  `non-positive flux under coupling corrections: <n> non-positive flux entries` (adjoint:
  `non-positive nodal adjoint: <n> non-positive adjoint flux entries`). Order: forward not
  converged, forward check, adjoint not converged, adjoint check, table clamps. Exit status 3
  keeps its meaning "invalid record"; the reasons are additive under output contract §7.
- **Per-iteration bracket** is exposed to tests through an optional observer of
  `solve_eigenvalue` and `solve_adjoint`, not written to the output.

**Amended (2026-11-30, the Captain's approval, after a literature review of Jia, Lin and Liu,
arXiv:1309.3926; C.-S. Liu, arXiv:1504.02197; Ma, Ding and Wei, arXiv:2303.01327).** The frozen
bracket, the running intersection of the node estimates, is a bound only for exact inner solves.
With the solves of §4.5 it was not: on E1 with one inner iteration the running upper bound stayed
at 1.18154958, below k₀ = 1.18157193, the final bracket came out inverted yet proven, and the
slab_z refinement cases of 1.3 stopped as fission source not positive once k_s fell below k₀.
Replaced by:
- **Eq. (4.11), residual-corrected Collatz–Wielandt bracket.** With z = Mφ' at the new flux,
  over the rows R where F is non-zero and with the other rows N:
  min_R ((Fφ')_i − ‖z_N⁺‖∞ (Fw)_i)/z_i ≤ k₀ ≤ max_R ((Fφ')_i + ‖z_N⁻‖∞ (Fw)_i)/z_i, valid for
  any φ' with z_R > 0. The bracket is that of the last outer iteration, not a running one.
- **Bound vector** w > 0 with Mw ≥ 1, found once per matrix by solves of Mw = 1 from the
  previous w (at most 20, counted as inner iterations) and scaled to min(Mw) = 1. It completes
  the M-matrix test (a Z-matrix with such a w is a nonsingular M-matrix). No bound vector:
  the bracket is the node estimate and not proven.
- **Unshifted redo** of a shifted step that loses positivity, before the continuation.
- Acceptance unchanged.

**DBC.** In the rule diagram of `EigenvalueSolve`:
- `EsShift` changes meaning;
- `EsUpdate` gains the bracket;
- new nodes for the eigenvalue bracket and the fundamental-mode check.

`AdjointFlux`, `SolverOptions` and `RunRecord` change. Terms defined 2026-11-30:
safeguarded Wielandt shift, eigenvalue bracket, fundamental-mode check, M-matrix.

**Acceptance.**

- **The E1 case** (large grid, finite differences), safeguarded rule, shifts 1e-6, 0.001, 0.01,
  0.04 and 0.1, forward and adjoint, at the verification tolerances:
  - k equals the fundamental eigenvalue of an independent reference script (dominant
    eigenpair, identified by its positive eigenvector) within 1e-10;
  - every flux is positive;
  - at every outer iteration the bracket contains the reference within 1e-10.
- **The same case with the PARCS rule and shift 0.01** (production tolerances, as found)
  reproduces E1's k 1.1148782200 and is now rejected by the fundamental-mode check, naming
  1116 non-positive forward entries.
- **The bracket at every outer iteration** contains the converged k within ε_k, with
  finite differences, on:
  - every boundary kind;
  - excluded positions;
  - non-uniform widths;
  - k far below and above 1 (the volume-weighting case, k 0.113; the vacuum-exterior adjoint
    case, k 0.249; the large grid, k 1.18);
  - inner iteration limits 1 and 5.
- **Every §5 case passes** with its reference and tolerance unchanged, with the safeguarded
  rule and with the PARCS rule. Iteration counts are reported, since the first unshifted
  iterations change them.
- **BEAVRS on the present library**, hybrid and finite differences, forward and adjoint,
  converges as in 1.7. The bracket is reported, and whether it is proven: the hybrid run has
  715 dominance-loss faces.
- **Thread invariance.** Results are bit-for-bit identical at 1, 2, 3 and 8 threads, with both
  kernels.
- **The `adjoint_not_converged` case** (outer iteration limit 11) is re-tuned to the new
  iteration counts, with a wider forward margin than its present 8 % (1.7 review note R1).

**Not in scope.**
- Space-dependent Wielandt shifts (Yee, Kochunas, Larsen and Xu, *Nucl. Sci. Eng.* 188, 2017).
  Their aggressive variant takes the smaller of two shifts, which voids the bound.
- Partial-current CMFD.
- A coupling-correction form that keeps the M-matrix sign pattern under nodal corrections.
  It would change the nodal adjoint (Oh and Kim 2022) and is kept in reserve.
- Krylov and Newton eigensolvers. None guarantees the fundamental mode.

**Gate.** §6 for this sub-milestone: its acceptance, the local CI, and reviewers on one
verified snapshot (numerics and output).

### 1.10 Eigenvalue bracket after a nodal update

**State.** Done 2026-12-01 on `milestone-1.10`, merged into `main` (gate results in
`CURRENT_PROJECT_STATE.md` §3). Proposed 2026-12-01; method approved by the Captain the same
day (option 2 of the 1.9 numerics review's N2; an amendment of departure D6, TM §4.7).
Contract frozen 2026-12-01 at the start of its session on `milestone-1.10` from `main`, with
the Captain's decisions at freeze below. Milestone 2 starts after it.

**Why (N2).** The convergence test of TM §4.6, step 5, runs on the first CMFD solution after a
nodal update (PARCS §10.1.16). Under PARCS's rule (PARCS §2.1) that solution is a shifted step;
under Eq. (4.12) it is unshifted, because the upper end of the bracket on the old matrix says
nothing about the new one. The changes of an unshifted step understate the remaining error by
about 1/(1 − dominance ratio): about 17.7 on the E1 grid, against about 1.55 for a step shifted
by 0.04. So under the safeguarded rule the test PARCS intends is weaker than PARCS's.

**Measured before the freeze** (release-gcc, 8 threads, `main` at `67b45b0`). Hybrid BEAVRS on
the present library, tight tolerances (ε_k 1e-12, ε_L2 1e-11, ε_L∞ 1e-10): k = 0.9921596278
under both rules (safeguarded 171 outer, 304 inner, 34 updates, δ_k 6.1e-13, residual 9.5e-12;
PARCS 173/335/37, δ_k 9.5e-14, residual 3.6e-13). At production tolerances: PARCS's rule
0.9921605704 (45/89/10, error +0.94e-6), safeguarded 0.9921631426 (41/71/8, error +3.51e-6,
0.70 ε_k). A prototype of the approved method left BEAVRS hybrid bit-for-bit unchanged: its
matrices have dominance-loss faces (715), so no bound vector. Of 607 nodal updates in the
safeguarded nodal verification runs (slabs, IAEA 2D, adjoint grids) only 63 left a bound vector
(the three hybrid adjoint grids and the first update of each IAEA 2D run); every slab and IAEA
run after its first update has dominance-loss faces. The extension chosen at freeze (below)
gave BEAVRS hybrid 0.9921605679 (45/87/10, error +0.94e-6), passed all 18 nodal and
fundamental-mode verification tests with references and tolerances unchanged, and changed 24 of
77 iteration counts (4077 → 4036 outer iterations in total). Evaluating (4.11) at the flat start
as well defined a bracket in 10 of 120 runs and added 66 outer iterations net over 134 runs.

**Builds** (TM §4.7, Eqs. (4.11)–(4.12)).
- **Bracket on the new matrix.** Under the safeguarded rule, right after each nodal update,
  once the bound vector of the new matrix is sought, Eq. (4.11) is evaluated at the current flux
  on the new matrix. (4.11) holds for any flux whose migration-matrix product is positive on the
  fission rows (Ma, Ding and Wei, arXiv:2303.01327, Cor. 2.1; Varga, *Matrix Iterative
  Analysis*, Thm 2.2), so it needs no extra solve. With a bound vector it is a bound. Without
  one (sign test failed, or no bound vector found) it is (4.11) without the correction terms,
  min and max over the fission rows of (Fφ)ᵢ/(Mφ)ᵢ, an estimate (the Captain's decision at
  freeze, below).
- **Shift of the first step after an update.** Eq. (4.12)'s second case with that bracket's
  upper end whenever the bracket is defined; unshifted only when it is not (a fission row with
  (Mφ)ᵢ ≤ 0 or a value not finite), as in 1.9. The bracket of every later outer iteration is
  unchanged from 1.9.
- **The initial matrix unchanged:** the first outer iteration of a solve stays unshifted.
- **The convergence test unchanged** (TM §4.6 step 5, PARCS §10.1.16), now on a shifted step
  wherever the bracket on the new matrix is defined.
- **Observer.** After each nodal update the observer gets one more report, marked as a
  nodal-update report, with the iteration number of the outer iteration it follows, k
  unchanged, the bracket on the new matrix, and the shifted eigenvalue the next outer iteration
  will use. Every report says whether its bracket is proven. Output files unchanged, except
  the two cases below.
- An outer iteration limit reached right after an update reports the bracket on the new matrix
  (the matrix the residual is taken on), instead of none.
- A solve stopped by the positivity check on the first outer iteration after an update
  reports the bracket of the new matrix at the flux of the iteration before, the one its
  nodal report carries, instead of 0 and +∞ (found in review round 1 as B1; the code kept and
  the output contract amended; accepted by the Captain on 2026-12-01, §1.2).
- TM §4.7 and the D6 row of TM §20.2 amended; `EsShift` and `EsBracket` change meaning.

**Settled at freeze (the Captain, 2026-12-01).**
- **Matrices without a bound vector:** the first step after an update is shifted from the
  uncorrected estimate on the new matrix (above), not left unshifted. Every later outer
  iteration on such a matrix already shifts from an unproven estimate in 1.9, and
  k_s = max(k_hi, k) + δk is never below PARCS's k + δk. An amendment of D6.
- **Initial matrix:** not applied (measured above); finite-difference results stay bit-for-bit
  those of 1.9.
- **Proven bracket width as a convergence test for k:** not added; the Captain wants no extra
  convergence tests that make the tool slower or more cumbersome.
- **Observer:** as above (the orchestrator's choice, unopposed).

**Acceptance.**
- At every nodal update that leaves a bound vector (56 of the 150 updates of the three hybrid
  adjoint grids in the prototype), the bracket on the new matrix is proven and contains that
  matrix's fundamental eigenvalue (dense reference with the coupling corrections frozen), and
  the first step after the update is shifted by Eq. (4.12)'s second case.
- On a matrix without a bound vector, the first step after an update is shifted from the
  uncorrected estimate on the new matrix, the bracket reported as not proven.
- Every §5 case passes with its reference and tolerance unchanged, under both shift rules;
  iteration counts reported against 1.9's.
- BEAVRS on the present library, hybrid and finite differences, forward and adjoint,
  converges; k reported against 1.9 (hybrid 0.9921631426), 1.7 (0.9921605704) and the tight
  reference above (0.9921596278); finite differences bit-for-bit 1.9 (0.9975953268).
- Thread invariance at 1, 2, 3 and 8 threads with both kernels and both rules.

**Measured at close** (snapshot `6b3014d`; every run converged unless stated).
- `NodalUpdateBracket` (verification tolerances): zero-flux, vacuum and albedo grids with 53,
  51 and 51 nodal updates, 0, 51 and 5 brackets proven (56 of 155), each proven bracket
  containing the dense reference within 1e-12 and proven exactly where the rebuilt matrix has
  no positive off-diagonal entry; k 0.387139787979797 (223 outer, 315 inner, δ_k 3.4e-13,
  residual 2.2e-13), 0.284698582188844 (212/213, residual 4.7e-14), 0.316116091031834
  (207/208, residual 2.2e-14).
- The 18 safeguarded nodal and fundamental-mode verification tests pass with references and
  tolerances unchanged; 4077 outer iterations in 1.9, 4036 now.
- BEAVRS, 8 threads, production tolerances (ε_k 5e-6, ε_L2 5e-5, ε_L∞ 5e-4, shift 0.04):
  hybrid safeguarded k 0.992160567891 (45 outer, 87 inner, 10 updates, δ_k 8.0e-7, residual
  1.58e-6, bracket [0.99215394, 0.99216290] not proven; adjoint 0.992160534404, 33/63), error
  +0.94e-6 against the tight reference, where 1.9 gave +3.51e-6; hybrid PARCS 0.992160570413
  (45/89/10, residual 1.53e-6; adjoint 0.992160536925, 31/61); finite differences safeguarded
  0.997595326816 (52/102, δ_k 8.2e-11, residual 1.89e-6, proven; adjoint 0.997595328954,
  52/101), bit-for-bit 1.9; finite differences PARCS 0.997595326751 (50/99).
- Eigenvalue, fields and convergence datasets byte-identical at 1, 2, 3 and 8 threads for
  both kernels under both rules.

**Gate.** §6 for this sub-milestone: its acceptance, the local CI, and reviewers on one
verified snapshot (numerics and output).

### PostM1.10-x1 Stop on a non-positive eigenvalue and the short nodal update period

**State.** Decided by the Captain 2026-12-01 (option (a) of both §1.2 proposals from the
period-1 diagnosis). Contract frozen 2026-12-01 at the start of its session on
`milestone-1.10-x1` from `main`. Done 2026-12-01; merged into `main`. Milestone 2 starts after
it.

**Why.** Under PARCS's rule, a hybrid solve that diverges can reach an outer iteration whose
(4.9) gives 1/k' ≤ 0: the new fission source points against the old one. The engine then
aborts on an invariant check (`solve_eigenvalue`, "the Wielandt eigenvalue must be positive")
although the input is valid (§1.2: vacuum verification grid, hybrid, period 1). Under the
safeguarded rule a short period can stop the solve on a non-positive fission source; the
diagnosis (§1.2) found that stop correct, but the input contract does not say it can happen.

**Builds** (TM §4.4, §6.1).
- **Stop on a non-positive eigenvalue [OURS].** When (4.9) gives a new eigenvalue that is not
  positive and finite (γ from ⟨ψ', ψ'⟩ = 0, 1/k' ≤ 0, or a value not finite), the solve stops
  after that outer iteration: not converged, k and the flux of the iteration before kept (the
  flux added in the build, so that k, flux and residual stay a pair), δ_k = +∞, no observer
  report or nodal update for it, a new convergence flag `eigenvalue_not_positive` set. Under
  the safeguarded rule the positivity check makes ⟨ψ', ψ⟩ > 0, so the stop is reached only
  under PARCS's rule; the code does not depend on that. Forward and adjoint alike (the adjoint
  uses the same solve).
- **Run classification.** Exit status 3, run invalid, reasons `not converged: eigenvalue not
  positive at outer iteration <i>` and `not converged: adjoint eigenvalue not positive at outer
  iteration <i>`, placed after the positivity stop and before the fundamental-mode check. No
  dataset added; output format version 2 kept (additive reason strings).
- **Input contract.** The `nodal_update_period` row and the §7 paragraph below the settings
  table say that a short period can stop the solve not converged where the coupling corrections
  are large (§1.2: periods 1 and 2 on the vacuum and albedo verification grids; 3 and more
  converge there).
- TM §4.4 gains the stop; `EsUpdate` changes meaning. Converged results unchanged.

**Acceptance.**
- The vacuum verification grid, hybrid kernel, PARCS's rule, period 1, verification options:
  the solve returns not converged with `eigenvalue_not_positive` set, the positivity flag not
  set, k positive and finite, δ_k = +∞, before the outer iteration limit; no abort.
- The classification gives exit status 3 and the new reasons, forward and adjoint, and keeps
  the order of the existing reasons.
- Every converged result bit-for-bit unchanged: the targeted unit, verification and
  thread-invariance tests pass with references and tolerances unchanged.

**Gate.** §6 for this sub-milestone: its acceptance, the local CI once at wrap-up, and one
reviewer (numerics and output) on one verified snapshot.

**Measured at close** (2026-12-01). The orchestrator built it (disclosed to the Captain). The
vacuum grid, hybrid, PARCS's rule, period 1, verification options: the solve ends on the
eigenvalue stop before the outer limit, not converged, δ_k = +∞, k positive and finite, the node
powers summing to the core power within 1e-9 relative; no abort. One reviewer (numerics and
output) approved the snapshot with no blocker and two non-blocking findings, both fixed: the
`RunClassification` comment named neither the eigenvalue stop nor its reasons; the
`nodal_update_period` row did not point to the §7 paragraph. Its optional note (the test did not
check the power scaling) was taken as the power-sum check; the same reviewer approved the fixes.
Targeted unit tests on dev-clang (eigenvalue, run record, thread invariance, steady state,
adjoint) 76 of 76 passed. Local CI once
at wrap-up: all 14 steps passed in 998.1 s; 1356 of 1356 tests on each debug and sanitizer
preset; `release-gcc` 1359 of 1360 passed, 1 disabled (the worker floating-point trap test);
clang-tidy no finding.

## 4. Contract freeze and status flips

When a sub-milestone's session starts, its contract (the "Builds" and "Contract" parts
above, with any change the Captain makes) freezes, and its nodes become `partial` in the same
commit. When it closes, they become `implemented`, or `planned` if deferred. The problem
input, library and output contracts are versioned documents. A change after freeze needs a
new format version, unless the change is additive.

## 5. Benchmarks, references and tolerances

Every engine run is converged to the verification tolerances of §2.1 unless stated
otherwise, and every reported result carries its convergence state.

| Case | Reference | Tolerance | Justification |
|---|---|---|---|
| Bare homogeneous slab and cuboid, finite difference | Analytic two-group eigenvalue: closed form for zero-flux and reflective faces; for vacuum (Marshak) and albedo faces, the root of the 2×2 determinant of the exact two-group slab solution (reference script, scipy root finder at 1e-14) | Observed order 2 ± 0.1 from the three finest of ≥ 4 uniform meshes, each boundary kind on each of the six faces (1D slabs rotated to x, y, z) and the cuboid | Node-centred finite differences are second order (TM §4.1). The finest-mesh error must exceed 1e3 × ε_k, so the observed order is not polluted by iteration error |
| Infinite medium (all faces reflective) | k_∞ of the two-group data, closed form | 1e-11 absolute in k | Iteration error ≤ 1e-12; 10× margin for round-off |
| Mirror symmetry | The mirrored solution | 1e-10 relative per node flux; 1e-10 absolute in k (added 2026-11-26) | Equal to ε_L∞; 100× ε_k for two independently iterated runs |
| Neutron balance (added 2026-11-26) | Production, in-scatter, removal and the net boundary leakage of the converged solution, the face currents from TM Eqs. (4.1) and (4.5) evaluated independently of the matrix | Per group, the core balance within 1e-9 relative to its source term; the node-wise balance ‖r‖₂/‖λFφ‖₂ within 1e-9 | Interior currents cancel exactly, so the balance error is the residual of the converged iteration, bounded by the change tolerances: 100× ε_L2 |
| One-dimensional fuel and reflector slab | Analytic transfer-matrix solution (reference script). It must reproduce the TM §19.1 value k = 1.0507067 to its 7 printed digits, or the discrepancy is resolved first | ANM: 1e-9 relative in k and in node fluxes, on 30 cm and 15 cm nodes. NEM: error −8.9 and −1.0 pcm (TM §19.1) within 0.1 pcm | ANM is exact in 1D without transverse leakage (TM §5.5), so only iteration and round-off remain: 1000× ε_k. NEM's error is its truncation; the script values carry 0.1 pcm resolution |
| Two-region slab with discontinuity factors | Analytic transfer-matrix solution with the imposed flux jump (reference script) | 1e-10 relative in k, 1e-9 in node fluxes | ANM is exact in 1D; 100× ε_k |
| Cross-section table interpolation | The table; data linear in each axis (linear in 1/(3D) for D) | 1e-14 relative at table points and for linear data; clamp counts exact per node, axis and side; length-1 axes clamp every other value | A multilinear evaluation of 2³–2⁴ corners rounds within a few machine epsilons (2.2e-16); 1e-14 leaves margin and still catches any wrong weight |
| IAEA 2D, code against script | TM §19.1 row 1: finite difference 1.029650, NEM 1.029609, ANM 1.029608, at 10 cm nodes with that run's options (albedo 0.4692, Wielandt 0.04, k and fission-source changes below 1e-9) | 0.1 pcm | Same equations and options; the script printed six decimals (0.1 pcm); its iteration error is far below that |
| IAEA 2D and 3D, against the published reference (set 2026-11-27, before any engine run; 3D reference changed by the Captain 2026-11-28) | 2D: ANL-7416 Supplement 2, ID.11-A2-3, MEDIUM-2 nodal expansion at h = 3⅓ cm, k = 1.029585 and its Table 3 assembly powers; engine mesh 10 cm nodes. 3D: NESTLE NEM on a 5 cm × 5 cm × 10 cm mesh (R. D. Mosteller, LA-UR-97-871, 1997, Table I k = 1.02907, Fig. 2 assembly powers); engine mesh the same, 5 cm radially and 10 cm axially throughout. Reported, not checked: the difference from VENTURE extrapolated (ID.11-A1-1 Table 3, k = 1.02903) on the 10 cm radial, 20 cm axial core, 10 cm reflector mesh. Until 2026-11-28 the checked 3D reference was that VENTURE solution on that mesh | 2D: 3 pcm in k, 0.003 absolute in assembly power (core average 1). 3D: 5 pcm, 0.005 | The Captain's option A. Spread of the published solutions: 2D MEDIUM-2 at 10 cm against 3⅓ cm +2.6 pcm and at most 0.002 in power, VENTURE extrapolated +0.5 pcm; 3D IQSBOX at 10/20 cm against VENTURE +1 pcm and at most 0.004 in power, IQSBOX with 20 cm cubes +8 pcm. The TM §19.1 script's 2D result is +2.3 pcm. The 3D change (2026-11-28): the engine's finite difference reproduced VENTURE on its 17×17×19 and 34×34×38 meshes (1.0291339 against 1.02913, 1.0286448 against 1.02864), so the model is VENTURE's; the converged hybrid result on the 10 cm mesh was +6.7 pcm and 0.0073 (assembly 11) from VENTURE extrapolated, and refining to 5 cm moved it −2.2 pcm; NESTLE's NEM at 5 cm is itself +4 pcm and up to 0.006 from VENTURE extrapolated, whose mesh series is not in its asymptotic range. Runs only in `release-gcc` (about ten minutes, one thread) |
| Forward and adjoint eigenvalues | The forward eigenvalue | 1e-10 absolute, for finite difference and for frozen nodal D̂, both groups, every boundary kind | The two are eigenvalues of transposed matrices, equal in exact arithmetic; each is converged to ε_k = 1e-12 |
| Adjoint volume weighting | The forward flux of a problem with Σ₁₂ = 0 and νΣ_f2 = 0 on a non-uniform mesh, whose fast-group operator is self-adjoint | Fast adjoint ∝ fast forward within 1e-9 relative per node | Catches the double volume weighting TM §9.1 warns of |
| Present-library reproduction | The present library file | Bit-identical means, identical NaN positions | Same extraction code on the same statepoints |
| BEAVRS on the present library, code-path exercise | None: no accuracy claim | Converged at production tolerances with the hybrid kernel and with finite difference, forward and adjoint; zero clamps; run record valid; every flux finite and positive in the domain; residual and the forward–adjoint eigenvalue difference reported | The present library lacks reflectors and carries 2–6 % tally noise (TM §19.3); a comparison would measure the data, not the code |

## 6. Gate

On one verified snapshot: every preset builds and its tests pass; the local CI passes; every
§5 case passes or, for the published IAEA comparison, has its reference and tolerance
recorded before the run; reviewers approve the snapshot (AGENTS.md Review): the 1.7 reviewers,
and one gate reviewer who checks that every "Closes on" item and every §5 case has passing
evidence on the final snapshot and that this plan, `CURRENT_PROJECT_STATE.md` and the DBC agree
(the Captain, 2026-11-30); DBC statuses
flipped, `CODE.md`, `TESTS.md`, `BENCHMARKS.md` and `DEFINITIONS.md` current and the checker
passing; `CURRENT_PROJECT_STATE.md` and Project plan §3 marked; throwaway scripts removed. A
skipped case is reported as skipped, never as passed.

## 7. Workflow per sub-milestone

1. Create the sub-milestone branch `milestone-1.<k>` from `milestone-1` (`milestone-1.6-x1`
   for PostM1.6-x1); freeze the contract; flip nodes to `partial`; run the usage guard.
2. Workers (`task`; `sonic` for mechanical edits) get their target files, the cited and
   restated equations, the standards, interfaces with units, non-goals, the tests that must
   pass and their node IDs. One owner per file. Workers do not build or test.
3. The orchestrator builds each change and runs the tests that exercise the changed code
   (one preset); the local CI runs once, on the snapshot that wraps up the sub-milestone, not
   after every change (the Captain, 2026-12-01).
4. Reviewers (`reviewer`, read-only, same acceptance criteria) review the verified
   snapshot; one blocker ledger per sub-milestone (AGENTS.md Review).
5. DBC update, `CURRENT_PROJECT_STATE.md`, commit; merge `milestone-1.<k>` into
   `milestone-1` with `git merge --no-ff`; stop and report with the convergence state of
   every result. `milestone-1` merges into `main` the same way when the gate of §6 passes.

## 8. Risks

| Risk | Consequence | Mitigation |
|---|---|---|
| Statepoints outside any repository | Library not rebuildable without 72 runs | SHA-256 recorded; risk accepted by the Captain until DM1's Zenodo record (§1.2) |
| Library about 130 MB with standard deviations | Submodule history grows | gzip with shuffle filter in HDF5; the written file is 85 MB |
| ANM overflow or cancellation | NaN or lost digits at large or small node buckling | Scaled hyperbolics and the series of TM §5.5; floating-point traps; unit tests at both ends |
| Eigen's stopping criterion differs from PARCS's | Inner iterations stop at the wrong residual | Until PostM1.6-x1, Eigen 5's absolute tolerance was passed as ε_erf times each call's starting residual, behind a check of the Eigen version; from PostM1.6-x1 the engine's own BiCGSTAB tests the reduction itself; a test checks the reduction |
| Eigen's incomplete LU is refactored every outer iteration and its cost grows faster than the node count | Large cores run slowly (release build: 12³ nodes 1.2 s, 24³ nodes 92 s) | Verification meshes kept small (1.4); replaced by PARCS's BILU3D in PostM1.6-x1, factorized plane by plane in parallel |
| Thread sanitizer with uninstrumented HDF5 and OpenMP runtimes | False reports | `tsan-clang` with Archer, which models OpenMP's ordering; `TSAN_OPTIONS=ignore_noninstrumented_modules=1` is set explicitly in the preset and recorded here, so accesses inside uninstrumented libraries (HDF5, the OpenMP runtime) go unchecked while all our code is checked; any other report is triaged, never suppressed silently |
| A data race or an order-dependent sum in a parallel loop | Results change with the thread count or by run | Work blocks of fixed size, partials folded in block order, no reduction clauses or floating-point atomics; exact-equality tests at 1, 2, 3 and 8 threads; `tsan-clang` in every gate |
| Verification tolerances too tight for 3D runs | Long runs | Only on small problems; IAEA 3D at verification tolerances runs once per gate |
| HDF5 resolves external links against the working directory by default | A run reads another document file than the one beside its problem input | The engine resolves each document link's file name against the problem input's directory and opens that file itself; a test runs from another working directory (1.3a) |

## 9. Changes

| Date | Change |
|---|---|
| 2026-11-17 | First version, with P1, P6 and the three start decisions of §1.1. |
| 2026-11-17 | The Captain named the executable `urus` (Uppsala universitets reaktorsimulator); library `nts_core` and namespace `nts` approved. |
| 2026-11-17 | Approved by the Captain as a working plan; GoogleTest installed. |
| 2026-11-17 | The Captain set the branch workflow: one branch per milestone (`milestone-1`, from `main`) and one per sub-milestone (`milestone-1.<k>`, from `milestone-1`); each merges into its parent when it closes (§7). Sub-milestone 1.1 started; its contract frozen as written. |
| 2026-11-17 | 1.1 review: the local CI order follows its own rule, cheapest step first (the Python checks and the concept-map check now run before the preset builds, clang-tidy last on the database the `dev-clang` step writes); the floating-point trap follows the build type (`NDEBUG`) instead of a separate CMake option. |
| 2026-11-17 | 1.1 closed: both reviews approved after two rounds; nodes `ToolchainPin`, `BuildPresets`, `LocalCi`, `RuntimeChecks` and `Tooling` implemented; merged into `milestone-1`. |
| 2026-11-18 | The Captain chose a public Zenodo record as the statepoints' backup (§1.2); the archive is staged and its upload is hers. |
| 2026-11-18 | Reversed the same day: the present library serves only as a code-path exercise, so the Captain accepted the risk for milestone 1; the statepoints go to Zenodo with the DM1 data (Project plan §5.2). |
| 2026-11-18 | 1.2 started on `milestone-1.2`; contract frozen as `docs/contracts/nodal_library.md`. Details the plan left open: one composition set `beavrs_full_core` (7650 compositions); quantity groups holding `value` and `std_dev`; every quantity has an entry rule (§3.3 of the contract), extending the writer rule above to Σ₁₂ ≤ 0 (an exact zero is an empty tally, TM §19.3), 1/v, β, λ and σ; the writer restores the ±1.8 × 10³⁰⁸ that `openmc.mgxs` substitutes for ±∞; the water density is read from each run's materials, not from its directory name; provenance per entry through a run index. |
| 2026-11-18 | 1.2 DBC: the library's own rules are checked when it is read, by the new node `LibraryReader` (under `NodalLibrary`); `InputValidation` keeps only the check of the compositions a problem uses and stays planned until 1.3. The plan's 1.2 DBC line named `InputValidation`; corrected. |
| 2026-11-18 | 1.2 contract wording after the freeze, behaviour unchanged: items 3–5 of §4 are checked only for format version 1 with 2 energy and 8 delayed groups; in §5 the entry part is left out with its separator where none applies; at most 20 diagnostics per dataset (the check of used compositions included), then the number not listed. |
| 2026-11-18 | 1.2 results: the writer (run with 16 parallel jobs at the Captain's request) reproduced all 13 raw datasets of the old library bit for bit (7 435 800 values, NaN at the same entries) and replaced it (85 MB). Invalid entries per quantity: D₁ 46, D₂ 79, Σ_a1 41, Σ_a2 77, effective Σ₁₂ 222, 1/v₁ 41, 1/v₂ 77, others 0; 227 invalid entries, all in corner columns. The acceptance's "same counts as TM §19.3" holds for every quantity TM §19.3 counts; the effective Σ₁₂ has 222 against the raw 220 because Eq. (3.5) makes two corner entries slightly negative (−3.4 × 10⁻⁴ ± 9.1 × 10⁻³ and −4.0 × 10⁻⁴ ± 1.4 × 10⁻² cm⁻¹, within one σ of zero); no rule changed. |
| 2026-11-19 | 1.2 review: the writer approved in round 1 after four fixes (water density units, −∞ in the rule tests, quotes, the DBC line above); the reader and its tests needed changes in round 1 (no overflow in the delayed-fraction sum, the cap per dataset, float64 checks, an HDF5 failure on one dataset reported there, entry rules beside structural problems, space-padded strings; tests from the contract rather than the code, every §4 rule with its location and message, all four axes). Round 2, reviewers run one at a time: the reader needed entry rules beside validity flags other than 0 and 1; the tests gained a flag named in the fuel, a uint16 flag case, the broken rule asserted in every sweep case and the sets left unchecked after a bad version; the writer's tests gained +∞ through the delayed-fraction and decay-constant rules; all three approved in round 2. The C++ reader and tests were written by the orchestrator after the delegated worker failed. 1.2 closed: nodes `LibraryContract`, `FullCoreReference` and `LibraryReader` implemented, and with them `NodalLibrary`; merged into `milestone-1`. |
| 2026-11-19 | 1.3 started on `milestone-1.3`; contract frozen as `docs/contracts/problem_input.md`. Details the plan left open: every input composition names its composition set as well as its composition; the map may be any HDF5 integer type (the writer uses int64); unknown members are rejected so that a misspelled option cannot fall back to its default; scalars or `[z][y][x]` arrays for each of the four node-state fields, values at excluded positions unread; `exterior` required only when the map excludes a position; solver-option names and defaults as contract §7, with N_upd = 5 and an outer limit of 1000 [OURS] (PARCS gives neither), N_in = 1 (PARCS §10.1.7), ω_D = 1 (TM §6.2); λ_k interpolated like β_k (TM §7.2 lists β_k only; λ_k is the same in every fuel node, TM §7.5); a one-point axis clamps every other value. New DBC node `InputWriter` under `ProblemInput` for the Python writer. |
| 2026-11-19 | 1.3 details settled during the work: an empty or unusable `library_set` leaves the number of input compositions K unknown, so the map's upper bound is not checked (contract §8; accepted in review); TM Eq. (7.1) now lists the four coordinates (√T_D, ρ_m, T_m, C_B) restricted to the axes the set has, matching §1.3 above (the TM listed only √T_D, ρ_m and C_B); a NaN node state is an invariant violation of the cross-section model, since the reader rejects non-finite states. Contract §8 items 3 and 7 reworded after review, behaviour unchanged (contract §9). Tests at an interior node, a face centre, an edge and two corners of a 3×3×3 grid added for the acceptance's interior, edge and corner nodes. |
| 2026-11-19 | 1.3 review, reviewers run one at a time. Problem input reader, round 1: changes required, five blockers (a used composition that resolves left unchecked while another did not; array shapes and units left unchecked while the geometry was unusable; the exterior face missing from the per-face tests; a missing root group reported after the sections that need it; untested rules: 64-bit overflow of the map and the integer options, a group stored as a dataset and the reverse, an extra member of an albedo face) and three notes; round 2 approved. Cross-section model: approved in round 1; its three notes acted on (the NaN guard; benchmark weights that repeated every five components, now every thirteen with a self-check; the benchmark entry), then a fourth (the new death test left temporary files; its sets are now built in memory). Input writer: approved in round 1; its five notes acted on (float64 storage of integer and float32 inputs, values checked under their own names, exact group members, two docstrings). |
| 2026-11-19 | 1.3 closed after all three re-reviews approved the final snapshot; local CI passed all 14 steps (1044 tests per preset). Nodes `ReactorDescription`, `OperatingState`, `SolverOptions`, `LibraryBinding`, `InputValidation`, `InputWriter` and `CrossSectionModel` implemented, and with them `ProblemInput` and `Neutronics` by the parent rule. Not yet built under them: rod banks, channel and loop geometry (`ReactorDescription`), rodded mixing and xenon and samarium (`CrossSectionModel`); each node becomes `partial` again when the sub-milestone that builds them starts. Merged into `milestone-1`. |
| 2026-11-20 | At the Captain's request: a sub-milestone overview table added after "Closes on"; the plan moved to `Planning/MILESTONE_1/`, the folder for every milestone 1 document (Project plan §7, 2026-11-20). |
| 2026-11-20 | The Captain's decision: the problem input becomes four input documents (reactor, initial state, control signals, settings), each a group of the problem input or a linked document file. Sub-milestone 1.3a added before 1.4. Settled with it: the library path resolves against the reactor document's directory; the solver options go to the settings document; an initial state outside the library's coverage is rejected unless the settings allow table clamps; starting from an earlier output waits for the output contract. Project plan §7 and Vision §1 amended. |
| 2026-11-26 | 1.4 started on `milestone-1.4`; contract frozen as `docs/contracts/output.md` (format version 1). Details the plan left open, settled in §3 1.4: only the finite-difference kernel, other kernels and the adjoint rejected with exit status 2; exit status 1 for usage and output-write errors; the atomic output write; per-volume M and F, the starting flux and no rescaling between outer iterations; the preconditioner refactored each outer iteration; D̂ stored per node face; the reference cases and their committed table. §5: the mirror-symmetry eigenvalue tolerance and the neutron-balance row added. |
| 2026-11-27 | 1.4 details settled during the work: Eigen 5's BiCGSTAB tolerance is absolute, so each inner call passes ε_erf times its starting residual (§3 1.4 text corrected, §8); the returned flux has a positive total fission source; the bare homogeneous meshes are 20, 40, 80 and 160 nodes for the slabs and 3, 6, 9 and 12 per side for the cuboids (≥ 4 uniform meshes as §5 asks; the albedo slabs are not yet in the asymptotic range at 10 nodes, and 24³ takes 92 s in a release build because the incomplete LU is refactored every outer iteration, §8); Eigen's `setFromTriplets` replaced by a row-by-row build, since clang-analyzer reports false memory findings inside Eigen that no suppression in our code reaches; `.clang-tidy` ignores Eigen headers for include-cleaner and excludes them from header analysis. |
| 2026-11-27 | 1.4 review round 1 on snapshot `bbc9801`. Numerics had four findings: Eq. (4.4) evaluated in a form finite for every finite albedo; a Wielandt shift below 1e-6 rejected with exit status 2 (k_s rounds to k once the shift falls to about 1e-16·k and the source of Eq. (4.8) vanishes; the run aborted on an invariant before; the floor keeps a wide margin); a test of δ_k, δ_L2, δ_L∞ against two successive iterates; the matrix reserve. Output had one major finding (an HDF5 close error was swallowed by the destructor and the incomplete file renamed onto the output; now closed explicitly before the rename) and minor ones: the unit of `coupling_correction_change` was `cm` in the frozen contract, D̂ is dimensionless, so by the Captain's decision the output format becomes version 2 (version 1 never written); settings diagnostics name the settings document's file and the setting's location there; an unreadable input file is exit status 2; the `unspecified` build type documented; a test of every member of the file against the contract, a failed-rename test and malformed command lines. |
| 2026-11-27 | 1.4 closed. Round 2: every round-1 finding fixed at its invariant; Numerics noted that the stated reason for the 1e-6 floor was wrong (rounding sets in near 1e-16·k, not at 1e-6) and the comment and contract were reworded; Output found a test helper reading the contract's UTF-8 strings with an ASCII memory type, restored. Round 3: both approved the final snapshot. Local CI passed all 14 steps on it (1191 tests per preset; `CURRENT_PROJECT_STATE.md` §3). Nodes `CmfdSolve`, `EigenvalueSolve` and its rule, `FieldOutput`, `RunRecord`, and the parents `Neutronics` and `Results` implemented; `NodalLibrary` stays partial. |
| 2026-11-27 | 1.5 started on `milestone-1.5`. The IAEA prerequisite obtained (ANL-7416 Supplement 2 from IAEA INIS); the Captain set the published IAEA references and tolerances (option A, §5) before any engine comparison. Her directive on meshes: node sizes are never built into the engine; the reactor document's widths and map define the mesh, matching them to the data is the user's responsibility, and the verification inputs carry the meshes of §5. Details the plan left open, settled in §3 1.5: the 1.5 restriction, flat transverse leakage, the faces a nodal update covers, the safeguards extended to singular systems, the iteration's update and stopping points, two additive output datasets, and the slab data recovered from the TM §19.1 script. |
| 2026-11-28 | 1.5 details settled during the work: the analytic kernel returns no response for a node whose two-group operator is defective (repeated eigenvalue), so the face update is skipped and counted; a leaky node near k∞ = k loses accuracy as round-off over the determinant of the operator (accepted; the hybrid switch avoids it). The ill-conditioned large-width interface case (h = 3000 cm, k = 1; 400- and 800-digit arithmetic give currents differing in the third digit) is checked for finiteness only, and continuity in width is checked on a well-conditioned case. Albedos above 1 enter Eq. (5.25) with the row divided by α, as in Eq. (4.4), so no product α·f overflows up to the largest double. |
| 2026-11-28 | 1.5 review. Round 1 on the working snapshot: Kernels approved with one minor finding (no oracle for the expansion kernel's leakage terms: a moment-equation test and a node-balance test added) and notes (TM section citations, wrong comments, branches only checked for finiteness: tests added); Iteration requested tests only (no test exercised the transverse leakage, the update and stopping rules, or the sign of the flux handed to the update: three tests added and zero skipped updates asserted in every verification run), and notes (`check_solvable` took the reactor twice, now read from the input; the `converged` row of the output contract reworded for nodal kernels; the end-to-end line case described as such). The orchestrator's blocker B1: the boundary solve overflowed for an albedo near the largest double; fixed by the row scaling above with a regression test. Round 2: both approved. clang-tidy findings (includes, parentheses, optional access in tests) fixed; round 3: both approved the final snapshot. Local CI passed all 14 steps on it (1237 tests per preset, 250 pytest). Nodes `NodalKernels`, `AnmKernel`, `NemKernel`, `KernelSwitch`, `DiscontinuityFactors`, `InterfaceSolve`, `EigenvalueSolve` and `EsConverged`, `EsNodalDue`, `EsNodalUpdate`, `EsLimit`, `RunRecord`, and the parents `Neutronics` and `Results` implemented; `TransverseLeakage` stays planned for 1.6. |
| 2026-11-28 | 1.6 started on `milestone-1.6`; no decision was due from the Captain. Details the plan left open, settled in §3 1.6: the neighbours' leakage, the missing-neighbour rule of O7 applied group by group, the flat-leakage option as the setting `transverse_leakage`, the 1.5 restriction removed, the IAEA cases (in memory, albedo 0.4692 on the external faces as in TM §19.1, the 2D axial buckling in Σ_a, assembly power from νΣ_f φ) and which kernels run against which reference, the thin 3D slab cases. |
| 2026-11-28 | The Captain asked for a scope proposal on shared-memory parallelism in the engine, to be brought to her when 1.6 closes (§1.2); it is not part of 1.6. |
| 2026-11-28 | 1.6, the Captain's decision on the IAEA 3D reference (§5): the hybrid result on the 10 cm mesh, converged (k change 1.6e-14, fission source 4.4e-12), was +6.7 pcm and 0.0073 in power from VENTURE extrapolated; the engine's finite difference reproduced VENTURE's own meshes within 0.5 pcm and NESTLE's NEM at 5 cm lies +4 pcm and up to 0.006 from VENTURE extrapolated, so the checked 3D reference became NESTLE NEM on its 5 cm × 5 cm × 10 cm mesh with the tolerances unchanged, and the VENTURE difference is reported. Both 3D tests run only in `release-gcc` (test preset filter; `CODING_STANDARDS.md` §1.1). |
| 2026-11-29 | 1.6 review and close. Round 1 on the verified snapshot: Engine leakage approved (Eqs. (5.4)–(5.6) derived independently) with one minor finding (R1: the quadratic shape inside the update was checked only on a line; a 3×3×1 plane test with non-uniform widths, an excluded corner and mixed per-group albedos added, against responses built by hand, and shown to fail when the width ratio is inverted) and comment notes. Settings, input and output requested changes: M1, the problem input contract §10 rule says a new setting is additive only when its default reproduces version-2 behaviour, but the default `quadratic` changes k for a one-dimensional nodal line with non-reflective transverse faces that 1.5 accepted; the §10 log row now states this change openly and keeps format version 2, on the ground that the input keeps its meaning and the method is engine-versioned (output contract, `methods/`), **for the Captain to confirm or overrule with a version bump**; notes N1–N3 (stale docstring, convergence asserted in the end-to-end 3D case, an array `transverse_leakage` rejected, the full unknown-kernel message). IAEA benchmarks approved with citation fixes (map source ID.11-A1 Fig. 1, MEDIUM-2 k on p. 456, region constants p. 437, the reported 10 cm mesh not called VENTURE's) and an explicit 3600 s ctest timeout on the verification tests (the NESTLE case took 1258 s under load against the 1500 s default); BENCHMARKS updated. Round 2: all approved. clang-tidy findings in the new tests (complexity, optional access, parentheses) and one parenthesisation in `transverse_shape` fixed; rounds 3 and 4: approved. Local CI passed all 14 steps on the final snapshot (1253 tests in the debug presets, 1255 in release-gcc, 253 pytest). Nodes `TransverseLeakage`, `NodalKernels`, `CmfdSolve`, `SolverOptions`, `InputWriter`, `RunRecord` and the parents `ProblemInput`, `Neutronics` and `Results` implemented. |
| 2026-11-29 | The Captain's decision on the 1.6 review question: format version 2 is kept and the problem input contract §10 rule is reworded, so a new setting is additive when its default selects a changed engine method recorded under `methods/` and a value of the setting reproduces the earlier method. |
| 2026-11-29 | The Captain's decision on the parallelism proposal (§1.2): sub-milestone PostM1.6-x1, Parallel processing architecture, between 1.6 and 1.7, on `milestone-1.6-x1` from `milestone-1`. Contract frozen in §3: OpenMP behind one execution layer; work blocks of fixed size and deterministic reductions, so every result is bit-for-bit identical for every thread count; the engine's own BiCGSTAB (PARCS §3.2.1) with BILU3D (PARCS §3.2.3–3.2.6, no departure) replacing Eigen's BiCGSTAB and incomplete LU; the parallel nodal update, assembly and vector operations; `urus --threads` and `provenance/threads` (output contract format version 2 kept, additive); `tsan-gcc` replaced by `tsan-clang` (Clang, libomp, Archer) and `asan-ubsan-clang` on libgomp (§2, §8). Results change once by round-off; references and tolerances unchanged. DBC: new L1 node `Parallelism` and its L2, the L3 of `CmfdSolve`; the nodes the sub-milestone builds or changes set to partial. |
| 2026-11-29 | PostM1.6-x1 details settled during the work (§3): the default inner iteration limit 5 (the Captain's decision; with BILU3D and a limit of 1 the outer iteration diverged on IAEA 3D, PARCS §10.1.7 allows 3 or 5), recorded in the problem input contract §10 with format version 2 kept pending the Captain's confirmation; the axial-slab iteration counts accepted; the inner-solve exits; `asan-ubsan-clang` on LLVM's OpenMP runtime, because `-fopenmp=libgomp` under Clang had silently disabled OpenMP. Timings: IAEA 3D NESTLE in release 7.4 s on one thread and 5.7 s on four, against about 9 min 20 s for the 1.6 engine. |
| 2026-11-30 | PostM1.6-x1 review and close. Round 1 on `3c23500`: execution layer approved with findings (the floating-point trap test could pass with the trap off in worker threads: the calling thread now never divides, and the test was shown to fail with the trap disabled in the workers; a throwing loop body ended the program at several threads but not at one: every block now runs through a `noexcept` wrapper that calls `std::terminate`, tested at 1 and 4 threads; `bool` partials rejected at compile time); BiCGSTAB and BILU3D approve after one blocker (no dense check of Eq. (3.27) in three dimensions with excluded positions: two tests against an independent dense factor, split and empty rows included) and two minor findings (a const rvalue layout accepted: deleted; equation citations of the backward sweeps corrected); one finding rejected (report a breakdown beyond the inner result: the frozen contract keeps it there); engine and API approved with findings (the invariance tests ran on a uniform core with one kernel: now a 10×10×11 core with excluded columns, mixed faces and widths, both kernel choices and every coupling correction compared; an end-to-end `urus --threads` test at 1, 2, 3 and 8 threads on a 1136-node case; the contract and README entries). Round 2 on `45c92c5`: all three approved, no new finding; two comment nits fixed after. Local CI passed all 14 steps in 918.9 s. |
| 2026-11-30 | The Captain's decisions before the 1.7 freeze (no Project plan §5.1 item was due): format version 2 confirmed for the `inner_iteration_limit` default change (problem input contract §10); the gate is reviewed by the 1.7 reviewers plus one gate reviewer (§6); both BEAVRS runs also compute the adjoint flux, its eigenvalue difference reported (§3 1.7, §5). |
| 2026-11-30 | 1.7 started on `milestone-1.7`; contract frozen in §3 1.7 with the details settled there: the adjoint on the transposed final system with w = Vφ* (no departure from TM §9.1 or PARCS §9.4), δ_L∞ over both group rows of the fissile nodes, the normalization to a fission-source-weighted mean fast importance of 1 [OURS], the adjoint only after a converged forward, exit status 3 for an adjoint that does not converge, five additive output members, the BEAVRS writer's data sources (P_th = 3411 MWth from the BEAVRS 2.0.2 specification Table 1) and its runs in every preset. |
| 2026-11-30 | 1.7 review and milestone 1 gate. Round 1 on `fdd01fc` (local CI passed all 14 steps): Adjoint approved with two findings (A1: no end-to-end test of exit status 3 for an adjoint that stops at its outer iteration limit; the case `adjoint_not_converged` added, large grid, finite differences, production tolerances, limit 11, forward converged in 10 outer iterations, adjoint stopped at 11, the same in four builds; A2: the precondition in the adjoint header worded as its assertion); BEAVRS requested changes (B1: the adjoint flux not checked finite; N1: the run record's kernel, adjoint and tolerance options and `methods/kernel` not checked; both added to the BEAVRS test; N2: the BEAVRS writer imports `openmc` through the submodule, not listed in `pyproject.toml`, kept as a note); the gate reviewer approved with findings G1–G6 (G4 as B1; G3: the BEAVRS test prints every convergence member; G6: the terms "production tolerances" and "present library" defined; G1, G2 and G5 recorded at the close). Round 2 on `67877c0`: all three approved; local CI passed all 14 steps (`CURRENT_PROJECT_STATE.md` §3). Found during the work and logged for the Captain (E1, not a 1.7 rule): with a small Wielandt shift and a distant start the shifted inverse iteration can converge to a higher harmonic and report it converged; TM §2.1 and PARCS have no guard; the default shift is not affected in any case run. The Captain's decision, 2026-11-30: the local CI's tests run in parallel after milestone 1, on their own branch. Closed: nodes `AdjointFlux`, `FieldOutput`, `RunRecord` and `InputWriter` implemented, and with them `AdjointEdits`, `ProblemInput`, `Neutronics` and `Results` by the parent rule; `NodalLibrary` stays partial (DM1). Milestone 1 merged into `main`. |
| 2026-11-30 | The Captain's decision on E1, after a literature review (MPACT Theory Manual §7.7.2; Noda 1971; Elsner 1976; Jia, Lin and Liu, arXiv:1309.3926; Oh and Kim 2022): the safeguarded Wielandt shift, a relaxed Noda iteration, approved as departure D6 (TM §4.7, §20.2). Milestone 1 reopened for it as sub-milestone 1.8 (§3), proposed and not yet frozen; milestone 2 starts after it. |
| 2026-11-30 | The Captain's decision: the parallel local CI and note N2 (`openmc` in `pyproject.toml`) become sub-milestone 1.8, and the safeguarded eigenvalue iteration moves to 1.9, so that 1.9's gate runs on the faster CI and its new tests use the parallel-safe test helpers from the start. |
| 2026-11-30 | 1.8 started on `milestone-1.8` from `main`; contract frozen in §3 1.8 with the details settled there: every test preset runs in parallel at the machine's hardware-thread count (preset schema 11, so the toolchain check's CMake minimum rises to 4.3), the local CI's `--jobs` sets another count; each test that starts worker threads declares a fixed count to CTest (8 for thread-count sweeps, 4 for other threaded solves); the two tests with shared temporary directories get unique ones; `openmc>=0.15` a required dependency; presets still build one after another. |
| 2026-11-30 | 1.8 review and close. One tooling reviewer approved `dae9c3f` with no blocker and six non-blocking findings, all taken: N1 the README still gave CMake ≥ 3.28 for the presets (now ≥ 4.3, and the Python packages of `pyproject.toml` with `openmc`); N2 the open item about `openmc` closed in `CURRENT_PROJECT_STATE.md`; N3 a THREADS filter with `-` would have split into a wrong exclusion silently (now a configure error); N4 `--jobs` accepted `+3`, ` 3` and `1_6` (now plain ASCII digits only, tested); N5 the standards did not name the `ParallelTest` suite as a sweep nor the job count's minimum of 2; N6 `TestDirectory` documented as one per test. Re-review approved `0893d4c`. Acceptance on `0893d4c`: local CI 14 steps in 751.3 s; 1304 tests per debug preset, 1305 of 1306 in release with 1 skipped; each preset's tests passed three times in a row in parallel (on `dae9c3f`, whose test code differs from `0893d4c` in one comment); thread-invariance tests bit-identical; toolchain check passed. `LocalCi`, `ToolchainPin` and `Tooling` implemented. |
| 2026-11-30 | 1.9 started on `milestone-1.9` from `main`; contract frozen in §3 1.9 with the details settled there: setting `wielandt_shift_rule` (`safeguarded` default, `parcs`); output members `eigenvalue_lower_bound`, `eigenvalue_upper_bound`, `eigenvalue_bracket_proven` and `non_positive_flux_entries` in both convergence groups; M-matrix test on the assembled migration matrix (no positive off-diagonal entry); shift guard k_s = max(k_hi, k_eff) + δk; positivity continuation of up to 20 further inner calls, then not converged; fundamental-mode check with exit status 3 and its own reasons. Nodes `EigenvalueSolve`, `EsShift`, `EsUpdate`, `AdjointFlux`, `SolverOptions` and `RunRecord` partial; new nodes `EsBracket` and `EsModeCheck`. |
| 2026-11-30 | 1.9 amended with the Captain's approval (§3 1.9 "Amended"): the residual-corrected Collatz–Wielandt bracket of Eq. (4.11) with a bound vector replaces the running intersection of the node estimates, which was a bound only for exact inner solves (on E1 with one inner iteration it stayed below k₀ and came out inverted yet proven); unshifted redo of a shifted step that loses positivity. Acceptance unchanged. |
| 2026-12-01 | 1.9 review and close. Round 1 on `4147934` (local CI passed): output and tests reviewer approved with seven non-blocking findings (N1 adjoint thread invariance compared only k and flux; N2 stale `ConvergenceState` comments; N3 includes; N4 adjoint half of the E1 sweep unasserted; N5 TESTS and BENCHMARKS figures; N6 test-name comment; N7 bracket after a positivity stop undocumented); numerics reviewer requested changes: B1 the positivity continuation solved A φ = c ψ′ with the new, non-positive source instead of continuing the same linear solve, so it could not restore positivity and broke Eq. (4.9) (fixed: the step's right-hand side (1/k − 1/k_s) ψ kept; regression tests `PositivityContinuationContinuesTheSameLinearSolve` and `FissionSourceThatStaysNonPositiveStopsTheSolve`, both failing with the old right-hand side), non-blocking N1 continuation and stop untested (tests above; the unshifted redo still has no direct test, accepted), N2 plan level (open, the Captain's decision: the convergence test runs on the unshifted outer iteration after a nodal update and understates the error by about 1/(1 − dominance ratio)), N3 containment could pass on an empty bracket (finite bracket asserted after the first iteration, adjoint proven and positive), N4 comments, N5 include. All others taken; the unbacked "18" adjoint iterations dropped from the `adjoint_not_converged` comments. Re-review approved `27a80f7` (both) with one new P3 finding (the right-hand side built on every outer iteration), fixed in `99bfa0a` and approved by both. Acceptance on `99bfa0a`: local CI 14 steps in 802.5 s; 1350 tests per debug preset, 1353 of 1354 in release with 1 skipped; E1 safeguarded at every shift k 1.181571934410, proven, positive, forward and adjoint; PARCS rule k 1.114878220046 rejected with 1116 non-positive entries; BEAVRS converged (hybrid bracket not proven, 715 dominance-loss faces; finite differences proven). The 1.9 nodes implemented. |
| 2026-12-01 | The Captain's decision on N2 of the 1.9 review, after a literature check (PARCS §10.1.16, §10.2.3; Ma, Ding and Wei, arXiv:2303.01327; Jia, Lin and Liu, arXiv:1309.3926; C.-S. Liu, arXiv:1504.02197; Varga, *Matrix Iterative Analysis*, Thm 2.2): option 2, the eigenvalue bracket evaluated on the new matrix right after each nodal update, so that the first step after an update is shifted where a bound vector exists. Option 1 (one shifted outer iteration required before convergence) rejected: a heuristic on changes between iterations, with no support found. Recorded as sub-milestone 1.10 (§3), proposed, to be started in its own session; milestone 2 starts after it. |
| 2026-12-01 | 1.10 contract frozen at the start of its session (§3 1.10). Measured first: BEAVRS hybrid at production tolerances is off a tight reference (0.9921596278) by +3.51e-6 under the safeguarded rule against +0.94e-6 under PARCS's; the approved method alone left it unchanged, since only matrices with a bound vector were covered and every slab, IAEA and BEAVRS matrix after the first updates has dominance-loss faces (63 of 607 verification updates kept a bound vector). The Captain's decisions at freeze: the first step after an update is shifted from the uncorrected estimate of Eq. (4.11) on the new matrix where no bound vector exists (an amendment of D6; prototype: BEAVRS hybrid +0.94e-6, all nodal verification tests pass); the initial matrix unchanged; no bracket-width convergence test. Nodes `EsShift` and `EsBracket` `partial`. |
| 2026-12-01 | 1.10 review round 1 on `76a934f` (local CI passed all steps in 1301 s). Numerics reviewer approved with two non-blocking wording findings, both taken: N1 the nodal report's shift is the one the next outer iteration starts with (a step failing the positivity check is redone unshifted; none follows at the outer limit), now in the `OuterIterationReport` comment; N2 the `ConvergenceState` bracket comment after a positivity stop. Output and tests reviewer requested changes. Blocker ledger: **B1** (new; rule §3 1.10 "Output files unchanged" except the outer-limit case; evidence: a solve that loses the fission source at the first outer iteration after an update now reports the bracket of the rebuilt matrix, where 1.9 wrote 0 and +∞, and `docs/contracts/output.md` still said "the bracket of iteration i − 1"; correction: code kept, the contract row and its 2026-12-01 change row name the case; regression test `PositivityStopRightAfterANodalUpdateKeepsTheBracketOfTheRebuiltMatrix`; fixed). **B2** (new; rule AGENTS.md DBC, a commit that changes a node's meaning updates `CONCEPTS.md` and `DEFINITIONS.md`; evidence: `EsShift`, `EsBracket`, "eigenvalue bracket" and "safeguarded Wielandt shift" still gave the 1.9 rule; correction: rewritten in place with "Changed 2026-12-01; was …"; no regression test, the checker does not read meanings; fixed). Non-blocking, all taken: N1 the outer-limit case now asserts the proven bracket of the rebuilt matrix; N2 the estimate test starts on the slab's M-matrix and every update returns the modified matrix, so a bracket on the old matrix or a stale bound vector fails it; N3 the verification test asserts that a nodal report is proven exactly when the rebuilt matrix has no positive off-diagonal entry (it held at all 155 updates); N4 the nodal report's iteration and k asserted equal to those of the outer iteration it follows; N5 TM §4.7 "the only one unshifted by the first case of (4.12)"; N6 "a few dozen rows" (22, 22 and 34), not "a few hundred"; N7 the sign remark dropped (the duplicate loop of `PositiveOffDiagonalOfMFailsTheMMatrixTest` left as it is). |
| 2026-12-01 | The Captain's decision: the local CI runs once per sub-milestone, on the snapshot that wraps it up; each change is checked by building it and running the tests that exercise the changed code (§7 step 3). |
| 2026-12-01 | 1.10 review round 2 and close, on `6b3014d` (round 1 fixes; the changed tests passed on dev-clang, the thread-invariance runs byte-identical; local CI passed all 14 steps in 1284.7 s). Numerics reviewer approved (N1, N2 closed; no new findings). Output and tests reviewer approved (B1, B2 and N1–N6 fixed, N7 accepted) with two new non-blocking findings: R2-N1 the `TESTS.md` clause for the positivity stop after an update said "stops the same way" (taken: now names the stop on the non-positive fission source after two outer iterations); R2-N2 the B1 output change was named only in the §9 ledger (taken: §3 1.10 Builds names it as the second exception to "Output files unchanged", put to the Captain at close as a scope change). Nodes `EsShift`, `EsBracket`, `EigenvalueSolve` and `Neutronics` implemented. Measurements in §3 1.10 and `CURRENT_PROJECT_STATE.md` §3. Found outside scope: at nodal update period 1 the vacuum and albedo adjoint grids lose the fission source at outer iteration 2, under 1.9 as well. |
| 2026-12-01 | Two scope proposals added to §1.2 for the Captain's decision before milestone 2 is frozen: R2-N2 of the 1.10 review (the bracket written after a positivity stop right after a nodal update) and the loss of the fission source at nodal update period 1 on two adjoint verification grids. The local CI rule of §7 step 3 also recorded in `.omp/AGENTS.md`. |
| 2026-12-01 | The Captain's decisions on the §1.2 proposals: R2-N2 accepted as built (option a); the period-1 loss of the fission source diagnosed before milestone 2. Diagnosis recorded in §1.2: the stop is correct, since the rebuilt matrix has no positive fundamental mode; the cause is a nodal update at a far-from-converged flux, also at period 2; fix options put to the Captain. New §1.2 proposal: the abort on the invariant check of TM Eq. (4.8) under PARCS's rule at period 1. |
| 2026-12-01 | The Captain's decisions on the period-1 diagnosis: option (a) for the safeguarded stop (kept and documented) and option (a) for the abort under PARCS's rule (a reported stop). Sub-milestone PostM1.10-x1 added to §3 and frozen on `milestone-1.10-x1`; `EsUpdate`, `EigenvalueSolve` and `Neutronics` partial. |
| 2026-12-01 | PostM1.10-x1 done and merged into `main`: the eigenvalue stop (TM §4.4 [OURS]) and its run classification, the input contract note on short nodal update periods; `EsUpdate`, `EigenvalueSolve` and `Neutronics` back to implemented. Builds wording refined: the flux of the iteration before is kept with k. One reviewer approved with no blocker; local CI passed (§3 PostM1.10-x1, Measured at close). |
| 2026-12-01 | §1.2: new scope proposal, the invariant checks of the adjoint normalization and the power scaling that a stopped solve could reach; the Captain's decision: recorded, not addressed now, taken up when the code generally works and is tested by trying to break it. |
