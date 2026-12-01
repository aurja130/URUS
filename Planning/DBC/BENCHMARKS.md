# Benchmarks

Verification and validation cases, mapped to [CONCEPTS](CONCEPTS.md), [CODE](CODE.md),
[DEFINITIONS](DEFINITIONS.md) and [TESTS](TESTS.md). Each section is one case family from the
theory manual's matrix (TM §19.2). "Equations checked" means a throwaway script on 2026-11-16
tested the printed equations (TM §19.1); it is not a test of the engine, and every case must
become a real test or run when its concept is built. A case is run on engine code where its
Comments say so; the others have not been run.

## Bare homogeneous slab and cuboid
**Concepts:** `CmfdSolve`, `EigenvalueSolve`
**Comments:** 2026-11-16, orchestrator: from TM §19.2, row "CMFD assembly, boundary conditions". Not run. 2026-11-17, orchestrator: reference and tolerances set in the milestone 1 plan §5; infinite medium and mirror symmetry added. 2026-11-26, orchestrator: case set settled at the freeze of sub-milestone 1.4 (plan §3): per axis, slabs with one kind on both faces (vacuum, zero flux, per-group albedo); per face, reflective against zero flux; cuboids with zero-flux and reflective faces. Mirror symmetry gains 1e-10 absolute in k; a neutron balance of 1e-9 is added (plan §5). Not yet run. 2026-11-27, orchestrator: run on engine code as `tests/verification/bare_homogeneous_test.cpp` (17 cases of `tests/verification/bare_homogeneous_reference.csv`, from `tools/references/bare_homogeneous.py`) and `tests/verification/cmfd_properties_test.cpp`; all pass. Slabs on 20, 40, 80 and 160 nodes along their axis (60 × 50 × 40 cm), cuboids (24 × 20 × 16 cm) on 3³, 6³, 9³ and 12³. Meshes changed from the first choice: the albedo slabs are pre-asymptotic at 10 nodes (observed order 1.84 for x from 10-20-40), and 24³ takes minutes per run in Debug because the incomplete-LU preconditioner is refactored every outer iteration. Observed orders from the three finest meshes all within 2 ± 0.1 (e.g. slab_x_albedo errors 4.968e-4, 1.384e-4, 3.576e-5, 9.019e-6; cuboid_zero_flux 1.577e-2, 3.818e-3, 1.687e-3, 9.469e-4). Finest-mesh errors 3.1e-7 to 1.0e-3. Every run converged at the verification tolerances (ε_k 1e-12, ε_L2 1e-11, ε_L∞ 1e-10, ε_erf 0.01, N_in 1, Wielandt shift 0.04): slabs 8–12 outer iterations, cuboids 14–38, one inner iteration each; final δ_k ≤ 2.9e-13, δ_L2 ≤ 9.7e-12, δ_L∞ ≤ 2.9e-11, residual ≤ 1.9e-12. Infinite medium: k = 1.087962962963 against k_∞ = 0.029375/0.027 within 1e-11; converged in 4 outer and 4 inner iterations, δ_k 2.3e-14, δ_L2 5.9e-13, δ_L∞ 6.0e-13, residual 1.3e-15. Mirror symmetry in x, y and z and the neutron balance: k = 0.211884839501, mirrored k and node fluxes and the balance within their tolerances; converged in 20 outer and 20 inner iterations, δ_k 2.8e-15, δ_L2 3.1e-12, δ_L∞ 4.4e-12, residual 4.9e-13. All results from the dev-gcc preset. 2026-11-29, orchestrator: rerun in sub-milestone PostM1.6-x1 with the engine's BiCGSTAB and BILU3D and N_in 5 (plan §3), `release-gcc` at 20 threads, other tolerances unchanged; every case passes. Against the incomplete-LU build, every k agrees to the printed 12 digits except the z cases on 40, 80 and 160 nodes, which move by at most 3.0e-11; every printed error |k − k_ref| (4 digits) is unchanged, so the errors and observed orders above stand. Every run converged: x and y slabs and faces 8–12 outer iterations, one inner each; z slabs and faces 11–15 outer at 20 nodes, 29–40 at 40, 119–166 at 80 and 377–505 at 160, five inner iterations per outer (BILU3D couples planes by block Gauss–Seidel, PARCS §3.2.5, which converges slowly on fine axial meshes); cuboids 11–18 outer, 21–59 inner; δ_k ≤ 3.2e-13, δ_L∞ ≤ 5.6e-11, residual ≤ 3.3e-11. Infinite medium 6 outer, 11 inner, δ_k 6.9e-15, residual 1.4e-15. Mirror symmetry k = 0.211884839501, 20 outer, 33–36 inner, residual ≤ 5.9e-13.
**Reference:** Analytic two-group eigenvalue: closed form for zero-flux and reflective faces; for vacuum and albedo faces the root of the 2×2 determinant of the exact two-group slab solution, computed by a reference script; k_∞ for an infinite medium.
**Tolerance:** Finite differences with zero coupling corrections converge at order 2; the observed order must be 2 within 0.1 from the three finest of at least four meshes, for every boundary kind on every face, with the finest-mesh error above 1e3 times the eigenvalue tolerance. Infinite medium within 1e-11 in k; mirrored problems equal within 1e-10 per node flux; verification tolerances throughout.

Tests the coarse-mesh assembly and every boundary condition without the kernels.

## One-dimensional fuel and reflector slab
**Concepts:** `NodalKernels`, `AnmKernel`, `NemKernel`, `InterfaceSolve`, `TransverseLeakage`
**Comments:** 2026-11-16, orchestrator: TM §19.1 row 2, equations checked. Engine test not written. 2026-11-17, orchestrator: reference changed to the analytic solution, which must reproduce 1.0507067; analytic-kernel tolerance tightened (milestone 1 plan §5). 2026-11-27, orchestrator: the slab data recovered from the TM §19.1 script and checked by finite differences (0.5 cm 1.0507041, 0.25 cm 1.0507060, extrapolated 1.05070665): fuel IAEA material 2 without axial buckling (D 1.5, 0.4 cm; Σ_a 0.01, 0.085; Σ₁₂ 0.02; νΣ_f 0, 0.135 cm⁻¹), reflector IAEA material 4 (D 2.0, 0.3 cm; Σ_a 0, 0.01; Σ₁₂ 0.04); reflective at x = 0, vacuum with Marshak α = ½ at 150 cm; nodes 4 + 1 at 30 cm and 8 + 2 at 15 cm. Script values: expansion kernel −8.91 pcm at 30 cm and −1.03 pcm at 15 cm; zero coupling corrections +32.9 and −17.6 pcm. 2026-11-28, orchestrator: run in sub-milestone 1.5 as `tests/verification/nodal_slab_test.cpp` against `tests/verification/nodal_slab_reference.csv` (reference script k 1.0507066586811504, independently cross-checked by finite differences in its own test). Engine, verification tolerances ε_k 1e-12, ε_L2 1e-11, ε_L∞ 1e-10, every run converged with no skipped face update: analytic kernel 30 cm +4.0e-9 pcm (77 outer iterations, 16 nodal updates, residual 3.1e-13, last coupling-correction change 4.6e-12), 15 cm −2.4e-9 pcm (80, 17, 1.4e-13); expansion kernel −8.9106 pcm (76, 16) and −1.0269 pcm (80, 17); finite difference +32.903 and −17.613 pcm (27 and 25 outer iterations); node fluxes within tolerance. The slab along y and z and the mirrored slab give the same k to the last digit. One dominance-loss face in every nodal run. 2026-11-28, orchestrator: sub-milestone 1.6 adds the thin three-dimensional slab (each axial layer split into 7 and 13 cm nodes along both transverse axes, reflective transverse faces), which runs the three-dimensional nodal update with quadratic transverse leakage on a problem whose transverse leakage is zero. dev-gcc, same tolerances, every run converged with no skipped face update: analytic kernel 30 cm +4.1e-9 pcm (77 outer, 16 updates, δ_k 1.5e-13, residual 3.2e-13), 15 cm −2.4e-9 pcm (80, 17); with factors +3.8e-9 (82, 17) and −2.1e-9 pcm (83, 18) against 1.0507347593; node fluxes within 1e-9; expansion kernel −8.9106 (76, 16) and −1.0269 pcm (80, 17); finite difference +32.903 and −17.613 pcm (27 and 25). Same values as the one-dimensional slab. 2026-11-29, orchestrator: rerun in sub-milestone PostM1.6-x1 (engine BiCGSTAB with BILU3D, N_in 5), `release-gcc` at 20 threads, same tolerances; every run converged with no skipped face update. One-dimensional slab: analytic kernel +4.0e-9 and −2.4e-9 pcm (77, 16 and 80, 17), with factors +3.7e-9 and −2.1e-9 pcm (82, 17 and 83, 18), expansion kernel −8.9106 and −1.0269 pcm (76, 16 and 80, 17), finite difference +32.903 and −17.613 pcm (27 and 25), as before; y, z and mirrored slabs equal to the last digit. Thin three-dimensional slab: analytic kernel +8.8e-9 and −3.2e-9 pcm (77, 16 and 80, 17), with factors +3.9e-9 and −2.7e-9 pcm, expansion kernel −8.9106 (75, 16) and −1.0269 pcm (80, 17), finite difference as the one-dimensional slab; the analytic values stay far inside 1e-9 relative (about 1.05e-4 pcm).
**Reference:** Analytic transfer-matrix solution from a reference script; it must reproduce the fine-mesh finite-difference value k = 1.0507067 (0.5 and 0.25 cm, Richardson-extrapolated) to its seven printed digits.
**Tolerance:** Analytic kernel within 1e-9 relative in k and in node fluxes on 30 cm and 15 cm nodes (an exact kernel differs only by iteration error and round-off; 1000 times the verification eigenvalue tolerance); expansion kernel within the script values, −8.9 and −1.0 pcm, to 0.1 pcm.

120 cm fuel and 30 cm reflector, reflective and vacuum ends, no transverse leakage (the thin three-dimensional form has zero transverse leakage). Also: the analytic and expansion kernels agree in the fine-mesh limit, and the node pair is symmetric under reflection.

## IAEA two- and three-dimensional PWR benchmarks
**Concepts:** `NodalKernels`, `TransverseLeakage`, `KernelSwitch`, `CmfdSolve`, `EigenvalueSolve`
**Comments:** 2026-11-16, orchestrator: TM §19.1 row 1 checked the 2D eigenvalue only (analytic kernel +2.3 pcm, expansion kernel +2.4 pcm at 10 cm nodes; Wielandt shift 0.04; fission source and k changes below 1e-9; 11 nodal updates, 203 outer iterations). 2026-11-17, orchestrator: the engine must first reproduce those script values within 0.1 pcm with the same options (milestone 1 plan §5). 2026-11-28, orchestrator: run in sub-milestone 1.6 as `tests/verification/iaea_test.cpp` with `iaea_region_map.csv` and `iaea_reference.csv`; reactors built in memory (quarter core, reflective symmetry planes, albedo 0.4692 on outer faces and faces toward excluded positions, 2D axial buckling 0.8e-4 cm⁻² as D_g B², assembly power from νΣ_f φ normalised to a full-core fuel average of 1). Results from `release-gcc`, verification tolerances (ε_k 1e-12, ε_L2 1e-11, ε_L∞ 1e-10), every run converged with no skipped face update, quadratic transverse leakage unless stated. 2D, 10 cm nodes, against the script: finite difference 1.0296497164 (−0.028 pcm; 32 outer, δ_k 4.7e-15, δ_L2 8.2e-12, δ_L∞ 2.4e-11, residual 3.1e-13), expansion 1.0296092360 (+0.024 pcm), analytic and hybrid 1.0296078774 (−0.012 pcm; 114 outer, 26 nodal updates, δ_k 5.5e-14, δ_L2 6.8e-12, δ_L∞ 4.2e-11, residual 2.5e-13, last coupling-correction change 1.6e-9, 22 dominance-loss faces). Hybrid against MEDIUM-2: +2.288 pcm, largest power error 0.0023 at assembly 2 (1.3077 against 1.310). Diagonal symmetry within 1e-8. Flat transverse leakage 1.0297099422 (125 outer, 28 updates), +10.21 pcm above quadratic. 3D, hybrid, 10 cm radial mesh with 20 cm core layers: 1.0290968816 (120 outer, 28 updates, δ_k 1.6e-14, δ_L2 4.4e-12, δ_L∞ 7.0e-11, residual 1.7e-13, 722 dominance-loss faces), +6.69 pcm and at most 0.0073 in power (assembly 11) from VENTURE extrapolated, outside 5 pcm and 0.005. The engine's finite difference on VENTURE's own meshes gave 1.0291339 (17×17×19, VENTURE 1.02913) and 1.0286448 (34×34×38, VENTURE 1.02864), so the model is VENTURE's; VENTURE's mesh series (1.02913, 1.02864, 1.02887, 1.02896) is not asymptotic, and NESTLE's NEM at 5 × 5 × 10 cm lies +4 pcm and up to 0.006 from the extrapolated value (Mosteller, LA-UR-97-871, Table I and Fig. 2). The Captain's decision of 2026-11-28 replaced the asserted 3D reference (below). Hybrid on the NESTLE mesh (34 × 34 nodes of 5 cm, 38 layers of 10 cm): 1.0290746604, +0.47 pcm; 124 outer, 30 updates, δ_k 2.7e-15, δ_L2 2.0e-12, δ_L∞ 7.5e-11, residual 2.1e-13, last coupling-correction change 5.0e-9, 1322 dominance-loss faces; largest power error 0.0022 at assembly 2 (1.2758 against 1.278), mean 0.0004. Runtime 9 min 20 s on one thread when the machine is otherwise idle, so both 3D tests run only in `release-gcc`. 2026-11-29, orchestrator: rerun in sub-milestone PostM1.6-x1 (engine BiCGSTAB with BILU3D, N_in 5, plan §3), `release-gcc`, same tolerances; every run converged with no skipped face update and every k and power agrees with the values above to their printed digits. 2D: finite difference 1.0296497164 (−0.028 pcm; 36 outer, δ_k 8.9e-16, δ_L2 8.5e-12, δ_L∞ 2.1e-11, residual 3.2e-13); expansion 1.0296092360; analytic and hybrid 1.0296078774 (115 outer, 26 updates, δ_k 3.9e-14, δ_L2 6.7e-12, δ_L∞ 4.1e-11, residual 2.5e-13); against MEDIUM-2 +2.288 pcm, 0.0023 at assembly 2; flat leakage 1.0297099422 (126 outer, 28 updates), +10.21 pcm. 3D, 10/20 cm mesh: 1.0290968816 (119 outer, 27 updates, δ_k 2.1e-14, δ_L2 7.2e-12, δ_L∞ 9.9e-11, residual 2.7e-13, 722 dominance-loss faces), +6.69 pcm and 0.0073 at assembly 11. NESTLE mesh: 1.0290746604324896, +0.47 pcm (112 outer, 27 updates, δ_k 1.1e-15, δ_L2 2.3e-12, δ_L∞ 8.7e-11, residual 9.0e-14, last coupling-correction change 2.6e-9, 1322 dominance-loss faces), 0.0022 at assembly 2. NESTLE-mesh wall times, machine otherwise idle (i7-1370P, 6 performance and 8 efficiency cores, 20 hardware threads), identical results bit for bit at every count: 1 thread 7.4 s, 2 threads 6.2 s, 4 threads 5.7 s, 8 threads 6.2 s, 14 threads 6.0 s, 20 threads 7.0 s (9 min 20 s before, with the incomplete LU). In `dev-gcc` the two 3D tests take 487 s (448 s and 39 s, same k and convergence state to every printed digit), above the 2 min the Captain set, so they stay in `release-gcc` only.
**Reference:** ANL-7416 Supplement 2 (1977). 2D: problem ID.11-A2-3, MEDIUM-2 nodal expansion at h = 3⅓ cm, k = 1.029585 (printed p. 456) and its Table 3 assembly powers. 3D (changed 2026-11-28 by the Captain; was "problem ID.11-A1-1, VENTURE finite difference extrapolated, k = 1.02903 and its Table 3 'Extrapolated' assembly powers", now reported only): R. D. Mosteller, "Static Benchmarking of the NESTLE Advanced Nodal Code", LA-UR-97-871 (M&C 1997), NESTLE NEM on the 5 cm × 5 cm × 10 cm mesh, k = 1.02907 (Table I) and the Fig. 2 assembly powers, the engine on the same mesh. Engine meshes: 2D 10 cm nodes; the VENTURE difference is reported on the plan §5 mesh, 10 cm radially, 20 cm axially in the core and 10 cm in the axial reflector (not VENTURE's own mesh). Code against script: TM §19.1 row 1, finite difference 1.029650, expansion kernel 1.029609, analytic kernel 1.029608.
**Tolerance:** Code against script: 0.1 pcm, the script's printed resolution. Against the published reference (set 2026-11-27 by the Captain, before any engine run): 2D 3 pcm in k and 0.003 absolute in assembly power normalized to core average 1; 3D 5 pcm and 0.005, against NESTLE since 2026-11-28. Spread of the published solutions: 2D MEDIUM-2 at 10 cm against 3⅓ cm +2.6 pcm and at most 0.002 in power; 3D IQSBOX at 10/20 cm against VENTURE +1 pcm and at most 0.004; NESTLE NEM 5 cm against VENTURE extrapolated +4 pcm and at most 0.006.

Run in sub-milestone 1.6, with quadratic transverse leakage; the 3D cases only in `release-gcc`.

## Two-region slab with discontinuity factors
**Concepts:** `DiscontinuityFactors`, `InterfaceSolve`
**Comments:** 2026-11-16, orchestrator: from TM §19.2. Not run. 2026-11-17, orchestrator: tolerance made explicit (milestone 1 plan §5). 2026-11-27, orchestrator: defined as the fuel and reflector slab above, on the same two meshes, with discontinuity factors f = (1.05, 0.92) on every fuel face and (0.97, 1.15) on every reflector face, so the fuel-reflector interface jumps and the vacuum face carries a factor. 2026-11-28, orchestrator: run in sub-milestone 1.5 in `tests/verification/nodal_slab_test.cpp` (reference script k 1.0507347593021112). Analytic kernel, verification tolerances, converged with no skipped face update: 30 cm +3.7e-9 pcm (82 outer iterations, 17 nodal updates, residual 2.5e-13, last coupling-correction change 3.9e-12, 2 dominance-loss faces), 15 cm −2.1e-9 pcm (83, 18, 1.2e-13, 2.1e-12, 1); node fluxes within tolerance.
**Reference:** Analytic two-region transfer-matrix solution with the imposed flux jump, from a reference script; k and node-average fluxes normalized to unit total fission production per unit transverse area.
**Tolerance:** 1e-10 relative in k and 1e-9 in node fluxes: the analytic kernel is exact in one dimension, so only iteration error and round-off remain, at 100 times the verification eigenvalue tolerance.

## Cross-section table interpolation
**Concepts:** `CrossSectionModel`, `BranchGrid`
**Comments:** 2026-11-16, orchestrator: from TM §19.2. Not run. 2026-11-17, orchestrator: round-off quantified (milestone 1 plan §5). 2026-11-19, orchestrator: run on engine code as `tests/verification/cross_section_interpolation_test.cpp`, in every preset. The reference is a four-axis non-uniform table (√T_D, ρ_m, T_m, C_B; 4×3×2×3 points) of designed multilinear functions with cross terms, different for every component of a family within a composition; 1/(3D) is the designed quantity for D. All 72 table points and 200 seeded interior states within 1e-14 relative; clamps exact per node, axis and side, end points never clamped, a missing axis never clamps, a length-one axis clamps every other value. 16 of 16 pass. No iteration is involved. Review fix: the designed weights first repeated every five components (a swap of components k and k+5 would have passed); the reference now has a self-check that they differ. 2026-11-20, orchestrator: the problem input is now format version 2; the whole-problem clamp cases set `allow_table_clamps` = 1 in the settings document, since states outside the table are otherwise rejected by input validation. Reference and tolerance unchanged; 16 of 16 pass in every preset.
**Reference:** The table itself, and data linear in every axis (linear in 1/(3D) for the diffusion coefficients).
**Tolerance:** Every table point and linear data within 1e-14 relative (a multilinear evaluation rounds within a few machine epsilons); every state outside the table counted as a clamp, exactly, per node, axis and side; an axis of length one clamps every other value.

## Rod cusping
**Concepts:** `ControlRods`, `CuspingCorrection`, `RoddedMixing`
**Comments:** 2026-11-16, orchestrator: the two tests that decide whether the kernel form of the three-node problem replaces fine-mesh finite differences (D5, TM §8.3). Not run.
**Reference:** Verification: k against tip position across one node, compared with a run whose node is split at the tip. Validation: BEAVRS rod bank worths (BEAVRS §3.2; NUREG §3.3.1).
**Tolerance:** k smooth in tip position (no change of sign of the second difference beyond the iteration tolerance) and equal to the split-node run within the eigenvalue tolerance. Bank worths: **Open:** tolerance set from the measurement uncertainty when the comparison is planned.

## Critical boron search
**Concepts:** `CriticalBoron`, `SteadyCoupledSolve`
**Comments:** 2026-11-16, orchestrator: from TM §19.2. Not run.
**Reference:** Verification: a fixed-boron run at the found concentration. Validation: BEAVRS hot zero power, 975 ppm with bank D at step 213 (BEAVRS Table 21; NUREG §3.3.1).
**Tolerance:** Same converged state within the steady-state tolerances. Measured boron: **Open:** set from the measurement and data uncertainty when the comparison is planned.

## Adjoint and reactivity edits
**Concepts:** `AdjointEdits`, `AdjointFlux`
**Comments:** 2026-11-16, orchestrator: from TM §19.2. Not run. 2026-11-17, orchestrator: adjoint tolerances set (milestone 1 plan §5); the reactivity parts wait for their milestone. 2026-11-30, orchestrator: the adjoint parts run in sub-milestone 1.7 as `tests/verification/adjoint_test.cpp`; the reactivity parts are not run. Three 3 × 2 × 2 or 3 × 3 × 2 problems with non-uniform widths, fuel and a reflector column and one excluded position (an edge notch, a corner, an interior hole), each with reflective, vacuum, zero-flux and albedo bounding faces and a zero-flux, vacuum or albedo exterior, solved with finite differences and with the hybrid kernel (adjoint on the system of the last nodal update) at the verification tolerances (ε_k 1e-12, ε_L2 1e-11, ε_L∞ 1e-10). A dense oracle, the eigenvalue of largest real part of (VM)^{-T}(VF)ᵀ and its eigenvector with the adjoint normalization, is the second reference. dev-clang, every solve converged: adjoint − forward k between −8.9e-16 and +4.3e-14, oracle − forward k between −1.4e-14 and +2.3e-14, every adjoint unknown within 1.1e-11 relative of the oracle; forward finite difference 11–15 outer iterations, hybrid 207–223 outer with 51–53 nodal updates, residual ≤ 8.4e-13; adjoint 11–16 outer, no nodal updates, δ_k ≤ 3.5e-13, δ_L∞ ≤ 5.3e-11, residual ≤ 6.7e-13. Volume weighting: a 3 × 2 × 2 problem with widths 3–12, 4–9 and 5–20 cm, one excluded position, Σ₁₂ = 0 and νΣ_f2 = 0, finite differences: k = 0.112880328678, adjoint − forward 6.1e-15, the fast φ*/φ within 1.1e-12 of its mean at every node; forward 15 outer, δ_k 1.1e-13, δ_L∞ 6.4e-12, residual 3.2e-13; adjoint 16 outer, δ_k 1.4e-13, δ_L∞ 9.7e-12, residual 3.7e-13. A first dense oracle took the smallest eigenvalue of (VM)^{-T}(VF)ᵀ as 1/k instead of the largest as k and disagreed with the converged engine (9.65 against 0.416); fixed before any result was recorded.
**Reference:** The forward eigenvalue; the static reactivity 1 − 1/k. For volume weighting: the fast forward flux of a problem with no group transfer and no thermal fission on a non-uniform mesh, whose fast-group operator is self-adjoint.
**Tolerance:** Forward and adjoint eigenvalues within 1e-10 at verification tolerances (eigenvalues of transposed matrices); fast adjoint proportional to the fast forward flux within 1e-9 per node in the self-adjoint problem; unexplained reactivity near zero; dynamic reactivity equals the static difference for small uniform changes, to second order in the change.

## Fundamental mode under small Wielandt shifts
**Concepts:** `EigenvalueSolve`, `EsShift`, `EsBracket`, `EsInner`, `EsModeCheck`, `AdjointFlux`
**Comments:** 2026-11-30, orchestrator: run in the safeguarded eigenvalue iteration sub-milestone as `tests/verification/fundamental_mode_test.cpp`, with the independent reference script `tools/references/fundamental_mode.py` and its committed table `tests/verification/fundamental_mode_reference.csv` (modes 0 to 5 by ARPACK on M⁻¹F with a sparse LU of M; mode 0 refined by power iteration with the same LU). The large grid: 12 × 12 × 8 nodes of finite differences on the fixture library, fuel and reflector, widths 10, 10 and 15 cm along x, y and z, excluded positions. Safeguarded rule, shift inputs 1e-6, 0.001, 0.01, 0.04 and 0.1, forward and adjoint, verification tolerances: every run reaches k = 1.181571934410 with a proven bracket, a finite bracket with a positive lower end at every outer iteration after the first, and no non-positive flux entry (shift input 1e-6: 28 outer and 134 inner iterations forward, dev-gcc). PARCS's rule at shift input 0.01 converges to the harmonic 1.1148782200 (mode 1) and is rejected with 1116 non-positive entries. The eigenvalue bracket contains the eigenvalue at every outer iteration with one and with five inner iterations, on the large grid and on four small grids with zero-flux, vacuum, albedo and reflective faces, one of them self-adjoint.
**Reference:** The dominant eigenvalue of M⁻¹F of the same finite-difference problem, k = 1.181571934409857, and its harmonic 1.1148782200, from the reference script (ARPACK with a sparse LU of M, mode 0 refined by power iteration with the same LU); on the small grids the converged eigenvalue of the run itself.
**Tolerance:** k within 1e-10 of the reference (verification tolerances, ε_k 1e-12); every bracket contains the reference within 1e-10 and the converged k within ε_k; zero non-positive flux entries forward and adjoint; exactly 1116 non-positive flux entries for the harmonic under PARCS's rule.

## Eigenvalue bracket after a nodal update
**Concepts:** `EigenvalueSolve`, `EsShift`, `EsBracket`, `EsNodalUpdate`
**Comments:** 2026-12-01, orchestrator: run in the eigenvalue bracket after a nodal update sub-milestone as `tests/verification/nodal_update_bracket_test.cpp`. The three heterogeneous grids of the adjoint benchmark (zero-flux, vacuum and albedo exteriors), hybrid kernel, safeguarded rule, default nodal update period 5, verification tolerances (ε_k 1e-12, ε_L2 1e-11, ε_L∞ 1e-10). Each nodal update is reported with the iteration number and k of the outer iteration it follows, the bracket of the rebuilt matrix at the current flux and the shift the next outer iteration uses; that iteration takes it. The rebuilt matrices have 22, 22 and 34 rows. Measured: 53, 51 and 51 nodal updates with 0, 51 and 5 proven brackets; all three converged (223, 212 and 207 outer iterations, δ_k ≤ 3.4e-13, residual ≤ 2.3e-13).
**Reference:** The dominant eigenvalue of M⁻¹F of each rebuilt matrix, by a dense LU and a dense eigenvalue solve in the test (real, Perron–Frobenius).
**Tolerance:** Every proven bracket contains the reference within 1e-12 relative (TM Eq. (4.11) is a bound in exact arithmetic; the dense eigenvalue of a few dozen rows is accurate near 1e-14); a bracket is proven exactly when the rebuilt matrix has no positive off-diagonal entry; the shift equals max(k_hi, k) + δk exactly, and the next outer iteration uses it exactly; at least one proven bracket over the three grids.

## Xenon and samarium
**Concepts:** `XenonSamarium`
**Comments:** 2026-11-16, orchestrator: TM §19.1 row 6, equations checked (one step of 3e4 s, relative difference below 3e-13).
**Reference:** Stiff ODE integration at tolerance 1e-12; the analytic two-nuclide solution for the shutdown peak time; equilibrium.
**Tolerance:** 1e-10 relative for the exact step (round-off with margin); equilibrium reached from zero.

## Precursor integration weights
**Concepts:** `PrecursorIntegration`
**Comments:** 2026-11-16, orchestrator: TM §19.1 row 3, equations checked (largest relative difference 3e-12; weights sum to 1 − κ within 4e-17).
**Reference:** Numerical quadrature of the convolution integral with a quadratic fission source, unequal steps, the eight library decay constants.
**Tolerance:** 1e-10 relative.

## Infinite-medium kinetics ramps
**Concepts:** `Kinetics`, `ThetaMethod`, `ExponentialTransform`
**Comments:** 2026-11-16, orchestrator: TM §19.1 row 4, equations checked: θ = 1/2 order 2.0 over 20 to 320 steps, also with the transform; θ = 1 order 1; a step change drops θ = 1/2 to order 1.
**Reference:** Stiff ODE integration (Radau, relative tolerance 1e-11) of the two-group, eight-precursor infinite medium with the central library node's data; ramps to 0.56 dollars of reactivity in 0.5 s and 1.2 dollars in 0.1 s.
**Tolerance:** Observed order within 0.1 of the theoretical order.

## Point-kinetics equivalence
**Concepts:** `Kinetics`, `AdjointEdits`
**Comments:** 2026-11-16, orchestrator: from TM §19.2. Not run.
**Reference:** Point kinetics with the edited parameters, for a spatially uniform problem.
**Tolerance:** Agreement to the time-integration error, shown by refining the step.

## Null transient
**Concepts:** `TransientStep`, `SteadyCoupledSolve`, `Kinetics`, `FuelRod`, `PrimaryLoop`
**Comments:** 2026-11-16, orchestrator: TM §18.6; the first test of every transient capability. Not run.
**Reference:** The converged steady state.
**Tolerance:** Power, temperatures, flows and precursor densities held within the steady-state tolerances for an arbitrary number of steps.

## LMW and NEACRP transient benchmarks
**Concepts:** `Kinetics`, `ControlRods`, `TransientStep`
**Comments:** 2026-11-16, orchestrator: PARCS §10.2.1 uses NEACRP case C1.
**Reference:** **Open:** the specifications and reference solutions are not in Resources and must be obtained.
**Tolerance:** **Open:** set from the published spread of nodal solutions once obtained.

## Decay heat
**Concepts:** `DecayHeat`
**Comments:** 2026-11-16, orchestrator: TM §19.1 row 6, equations checked (one step with linearly varying power, relative difference below 3e-13).
**Reference:** ODE integration at tolerance 1e-12; the stored decay-heat energy before shutdown.
**Tolerance:** 1e-10 relative for the step; energy released after shutdown equals the stored energy to round-off.

## Pin power reconstruction
**Concepts:** `PinPower`
**Comments:** 2026-11-16, orchestrator: from TM §19.2. Detector response (TM §13.7) is part of this concept. Not run.
**Reference:** Verification: a homogeneous node with the analytic 2D mode. Validation: full-core OpenMC pin fission rates at a library state; BEAVRS flux maps (BEAVRS §3.1–3.3; the hot-zero-power map uncertainty is 3.7 %).
**Tolerance:** Analytic mode reproduced to round-off; pin powers sum to the node power to round-off. Against OpenMC and flux maps: **Open:** set from the tally and measurement uncertainty when planned.

## Fuel rod conduction
**Concepts:** `FuelRod`
**Comments:** 2026-11-16, orchestrator: TM §19.1 row 5, equations checked: constant conductivity exact for 1 to 10 rings; Fink conductivity centreline error 0.75, 0.12, 0.030, 0.0075 K for 2, 5, 10, 20 rings.
**Reference:** Closed form for constant conductivity (Kolev Eqs. (2.6), (2.18), (2.31), (2.35)); the conductivity integral for temperature-dependent conductivity; the analytic response of a lumped rod for the transient.
**Tolerance:** Constant conductivity to round-off; temperature-dependent conductivity converging at order 2 in the ring count; energy balance to round-off.

## Coolant channels
**Concepts:** `CoolantChannel`, `FlowDistribution`, `Closures`
**Comments:** 2026-11-16, orchestrator: from TM §19.2. Not run.
**Reference:** Enthalpy rise P/W; hand calculation of each pressure-drop term.
**Tolerance:** Energy balance to round-off; enthalpy rise exact; pressure-drop terms to round-off; mesh refinement at the scheme's order.

## Water properties
**Concepts:** `WaterProperties`
**Comments:** 2026-11-16, orchestrator: from TM §19.2. Not run.
**Reference:** The verification tables printed in the IAPWS-IF97 release (**not in Resources**).
**Tolerance:** The digits printed in those tables.

## Primary loop checks
**Concepts:** `PrimaryLoop`, `LoopClosure`, `SteamGenerator`, `Pump`
**Comments:** 2026-11-16, orchestrator: the checks of TM §17.9. Not run.
**Reference:** Loop energy, mass and boron balances; transport delays against pipe volume over flow.
**Tolerance:** Balances to round-off; delays exact on the transport mesh.

## Coupled steady state
**Concepts:** `SteadyCoupledSolve`, `FieldExchange`, `ConvergenceTest`
**Comments:** 2026-11-16, orchestrator: from TM §19.2. Not run.
**Reference:** Verification: the same state for different nodal update counts, relaxation factors and initial guesses. Validation: BEAVRS hot zero power and hot full power states, power defect (NUREG §3.3).
**Tolerance:** Verification within the steady-state tolerances. Validation: **Open:** set from the measurement uncertainty when the comparison is planned.

## Coupled transients
**Concepts:** `TransientStep`, `TimeStepControl`, `BalanceChecks`
**Comments:** 2026-11-16, orchestrator: from TM §19.2. Includes the PARCS-sequence option against the converged iteration (D1).
**Reference:** Time-step and mesh refinement; energy balance; published PARCS and SIMULATE results for BEAVRS (Vision §6) as they become available.
**Tolerance:** Observed order matching the scheme; energy balance to round-off. Code-to-code: **Open:** set when the published results are obtained.

## Full-core OpenMC reference at library states
**Concepts:** `FullCoreReference`, `CrossSectionModel`, `NodalKernels`
**Comments:** 2026-11-16, orchestrator: the present library comes from these runs (TM §19.3); the nodal solution at a library state must reproduce their node powers and eigenvalue.
**Reference:** Full-core OpenMC eigenvalue and node-wise tallies at the same state.
**Tolerance:** **Open:** set from the tally standard deviations and the homogenization error once lattice data exist; with full-core data both errors are small, so this checks the solver more than the method.

## Present-library reproduction
**Concepts:** `LibraryContract`, `FullCoreReference`
**Comments:** 2026-11-17, orchestrator: the library writer re-extracts the present library from its 72 statepoints before its contract file replaces the old one (milestone 1 plan §3, 1.2). 2026-11-18, orchestrator: run; passed. 72 runs, 13 raw datasets (D, Σa, raw Σ12, νΣf, κΣf in eV, 1/v per group; β and λ over eight delayed groups), 7 435 800 values bit-identical with NaN at the same entries; the result is stored in the library's provenance. The replaced library holds 227 invalid entries of 275 400, all in corner columns; per quantity D1 46, D2 79, Σa1 41, Σa2 77 (TM §19.3), effective Σ12 222 (the 220 raw zeros plus 2 corner entries made negative by Eq. (3.5), each within its standard deviation), 1/v 41 and 77.
**Reference:** The present library file.
**Tolerance:** Every raw quantity bit-identical, with NaN at the same entries: the same extraction code reads the same statepoints.

## BEAVRS on the present library
**Concepts:** `ProblemInput`, `InputWriter`, `CrossSectionModel`, `EigenvalueSolve`, `AdjointFlux`, `RunRecord`, `AdjointEdits`
**Comments:** 2026-11-17, orchestrator: a code-path exercise, not a validation; the present library has no reflectors and 2–6 % tally noise (TM §19.3). Not run. 2026-11-30, orchestrator: both runs also compute the adjoint flux (the Captain's decision, milestone 1 plan §9). 2026-11-30, orchestrator: run in sub-milestone 1.7 as `tests/end_to_end/beavrs_test.cpp` through `urus`, on the problem the BEAVRS writer makes (15 × 15 × 17 nodes, 193 fuel positions, 3281 nodes, vacuum on every face, 3411 MW, 975 ppm, no rods), production tolerances (ε_k 5e-6, ε_L2 5e-5, ε_L∞ 5e-4). Identical to the printed digits in dev-gcc, dev-clang and release-gcc; every solve converged, zero clamps, run record valid, exit status 0. Hybrid: k = 0.9921605704, forward 45 outer, 89 inner, 10 nodal updates, δ_k 8.0e-7, δ_L2 4.5e-5, δ_L∞ 1.75e-4, residual 1.5e-6; adjoint k = 0.9921605369, 31 outer, 61 inner, δ_k 4.0e-10, residual 1.8e-6; eigenvalue difference −3.3e-8. Finite differences: k = 0.9975953268, forward 50 outer, 99 inner, δ_k 8.8e-11, δ_L2 4.6e-5, δ_L∞ 8.1e-5, residual 1.8e-6; adjoint k = 0.9975953288, 50 outer, 99 inner, δ_k 2.8e-10, residual 1.8e-6; eigenvalue difference 2.1e-9. Both differences are below ε_k, as two solutions each converged to ε_k should be. 2026-11-30, orchestrator: milestone 1 gate on snapshot `67877c0`: passed in all five presets (dev-gcc, dev-clang, asan-ubsan-clang, tsan-clang, release-gcc), the printed convergence states identical to the last digit in all five and equal to the values above. The test now also checks the run record's kernel, adjoint and tolerance options and that every adjoint flux in the domain is finite. Added digits: hybrid forward last coupling-correction change 3.407e-5, no skipped face update, 715 dominance-loss faces, adjoint δ_L2 4.723e-5 and δ_L∞ 8.789e-5; finite differences coupling-correction change 0, no skipped face update, no dominance-loss face, adjoint δ_L2 4.767e-5 and δ_L∞ 8.269e-5.
**Reference:** None; no accuracy claim is made.
**Tolerance:** Converged at the production tolerances with the hybrid kernel and with finite differences, forward and adjoint; no clamps; a valid run record; every flux finite and positive in the domain; residual and the forward–adjoint eigenvalue difference reported.
