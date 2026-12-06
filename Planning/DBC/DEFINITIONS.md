# Definitions

The glossary of the concept map. It links to [CONCEPTS](CONCEPTS.md), [CODE](CODE.md),
[TESTS](TESTS.md) and [BENCHMARKS](BENCHMARKS.md). "TM §n" is a section of
[the theory manual](../THEORY_MANUAL.md), where every equation behind a term is stated and
cited; "Vision §n" is a section of [the vision](../VISION.md). D1–D5 are the departures and
O1–O14 the decisions recorded in TM §20.2 and §21. The notation of the equations is TM §2.
"Project plan §n" is a section of [the project plan](../PROJECT_PLAN.md).

## Neutronics

| Term | Meaning | Decision |
| --- | --- | --- |
| node | A box of the 3D Cartesian mesh with one composition and one average flux per energy group; radially one assembly or a part of one, axially the layers shared with the coolant channels. | Vision §2.1; TM §3.2 |
| energy group, group structure | The engine has exactly two energy groups (fast and thermal, every fission neutron born fast) and eight delayed-neutron groups. Any other structure is rejected. | O2, 2026-11-16; Vision §2.1, §5; TM §0.1 |
| two-group nodal diffusion | Neutron diffusion in two energy groups, solved per node with node-average fluxes and face currents. | TM §3 |
| delayed-neutron precursor | A fission product that emits a neutron after a delay; eight groups with fixed half-lives from 55.6 s to 0.195 s, abundances from the library. | TM §3.1, §7.5 |
| effective delayed-neutron fraction | The delayed fraction weighted by neutron importance; about 3 % smaller than the physical fraction for a PWR. The single-assembly library tallies it (decided 2026-11-19); the present library holds the physical fraction. (2026-11-19; before: "The model gives the physical fraction, about 3 % larger for a PWR. **Open:** whether to tally the effective fractions into the library is deferred to the data generation plan.") | O5; TM §9.3 |
| eigenvalue | The multiplication factor k_eff of the steady state and its fundamental-mode flux. | TM §4.4 |
| Wielandt shift | A shift of the eigenvalue problem that speeds up the power iteration. | TM §4.4 |
| CMFD | Coarse-mesh finite difference: the global problem in node-average fluxes, with face currents from finite differences plus a correction. | TM §4 |
| outer iteration | One update of the fission source and the eigenvalue in the shifted power iteration. | TM §4.4 |
| dominance ratio | The second-largest eigenvalue of the coarse-mesh problem over the fundamental one; the error of the unshifted power iteration falls by about this factor per outer iteration, so a change between two iterations understates the remaining error by about 1/(1 − dominance ratio). | TM §4.4, §4.7 |
| higher harmonic | An eigenvector of the steady-state eigenvalue problem other than the fundamental mode; its flux changes sign in the domain and its eigenvalue is below the fundamental one. | TM §4.7 |
| M-matrix | A matrix with no positive off-diagonal entry whose inverse has no negative entry. When the coarse-mesh matrix is one, the fundamental eigenvalue is the largest and its flux is positive everywhere. Finite differences always give one; coupling corrections can break it only at a dominance-loss face or a boundary face with a negative coefficient. | TM §4.7; milestone 1 plan §3 1.9, 2026-11-30 |
| eigenvalue bracket | A lower and an upper bound on the fundamental eigenvalue after each outer iteration, from the new flux: the fission rate over the migration-matrix product at each fissile row (smallest and largest), corrected by how far the inner solve left the other rows from solving exactly, using the bound vector. A proven bound when the coarse-mesh matrix is an M-matrix with a bound vector, however early the inner solves stop; otherwise (PARCS's rule, or no bound vector) the uncorrected node estimates, an estimate only. Right after each nodal update it is taken on the rebuilt matrix at the current flux. Changed 2026-12-01 in 1.10; was "… It restarts when the matrix changes." Changed 2026-11-30 within 1.9; was "… from the eigenvalue estimate at each fissile node (smallest and largest); the running bracket keeps the tightest bounds since the matrix last changed. A proven bound when the coarse-mesh matrix is an M-matrix and the inner solves are exact …". | TM §4.7, Eq. (4.11), D6; milestone 1 plan §3 1.9, amended 2026-11-30; §3 1.10 |
| bound vector | A positive vector whose product with the coarse-mesh matrix is at least 1 in every row, found once per matrix by a few loose linear solves. It proves the matrix an M-matrix and bounds what the inexact inner solves leave out of the eigenvalue bracket. | TM §4.7; milestone 1 plan §3 1.9, amended 2026-11-30 |
| safeguarded Wielandt shift | The Wielandt shift kept above the upper end of the eigenvalue bracket, or above the current eigenvalue estimate when inexact inner solves put the estimate higher, by the shift input, so the iteration cannot settle on a higher harmonic; unshifted only while the bracket is undefined, as on the first outer iteration of the solve; after a nodal update the bracket is the one taken on the rebuilt matrix, proven where that matrix has a bound vector and otherwise the uncorrected estimate. In the literature a relaxed Noda iteration. Replaces PARCS's shift of the current eigenvalue estimate plus the shift input, which stays selectable. Changed 2026-12-01 in 1.10 (the Captain's choice, 1.9 numerics review N2: with the first outer iteration after an update unshifted, the convergence test after a nodal update understated the remaining error by about 1/(1 − d), d the dominance ratio); was "…, with the first outer iteration after each matrix change unshifted, …". Changed 2026-11-30 at the 1.9 freeze; was "kept above the upper end of the eigenvalue bracket by the shift input, …" without the estimate. | TM §4.7, Eq. (4.12), D6; milestone 1 plan §3 1.9, approved 2026-11-30; §3 1.10, frozen 2026-12-01 |
| Wielandt shift rule | The setting that chooses how the shifted eigenvalue is set: the safeguarded Wielandt shift (default) or PARCS's rule, the current estimate plus the shift input, kept for code-to-code comparison. Under PARCS's rule the eigenvalue bracket is reported but never proven. | TM §4.4, §4.7; milestone 1 plan §3 1.9, 2026-11-30 |
| positivity continuation | Under the safeguarded Wielandt shift, an outer iteration whose new fission source is not positive at every fissile node is redone unshifted; a source still not positive continues the same linear solve (same matrix and right-hand side) from its iterate for a bounded number of further inner solves, and one still not positive stops the solve as not converged. Changed 2026-11-30 within 1.9; was without the unshifted redo. | TM §4.7; milestone 1 plan §3 1.9, amended 2026-11-30 |
| eigenvalue stop | The end of a solve whose outer iteration gives a new eigenvalue estimate that is not positive and finite, as a diverging iteration under PARCS's rule can (the safeguarded Wielandt shift with its positivity continuation never reaches it): the solve is reported not converged, keeping the eigenvalue and flux of the iteration before. Before, the engine aborted on such input. | TM §4.4 [OURS]; milestone 1 plan §3 PostM1.10-x1, 2026-12-01 |
| fundamental-mode check | The check at the end of every forward and adjoint solve that every flux in the domain is positive, counting the entries that are not. A failure makes the result invalid: "not the fundamental mode" when the coarse-mesh matrix is an M-matrix, otherwise a reason naming the coupling corrections (for the adjoint, a non-positive nodal adjoint). Changed 2026-11-30 at the 1.9 freeze; was "The check after a converged forward or adjoint solve that every flux in the domain is positive; a failure marks the result as not the fundamental mode, with its own reason for a nodal adjoint." | TM §4.7, D6; milestone 1 plan §3 1.9, 2026-11-30 |
| inner iteration | The iterative linear solve inside an outer iteration: BiCGSTAB with the BILU3D preconditioner, stopped when its residual has fallen by a set factor or after a set number of iterations. Changed 2026-11-29; was "BiCGSTAB with a preconditioner (incomplete LU first; PARCS's BILU3D is a later performance item), stopped when its residual has fallen by a set factor." | TM §4.5; PARCS §3.2.1 |
| BiCGSTAB | The biconjugate gradient stabilized method: a Krylov iteration for non-symmetric linear systems, each step needing two matrix-vector products, two preconditioner solves and four inner products. | PARCS §3.2.1 |
| BILU3D preconditioner | PARCS's preconditioner for the inner iteration: an incomplete LU factorization of each axial plane on its own, whose 2×2 blocks couple the two groups exactly, joined by block Gauss–Seidel sweeps between the planes. The factorization of each plane is independent of the others; applying it sweeps the planes in order. | TM §4.5; PARCS §3.2.3–3.2.6 |
| incomplete LU with dual threshold (ILUT) | The general-purpose sparse preconditioner of the linear algebra library (Eigen `IncompleteLUT`) the inner iteration used from its first version until the BILU3D preconditioner replaced it: it keeps the largest fill entries of each row, factorizes the whole matrix at once and has no parallel form. Changed 2026-11-29; was "… the inner iteration has used since its first version …". | TM §4.5 |
| boundary condition | The relation at an outer face of the domain between outward current and surface flux, given as an albedo: reflective (0), vacuum, also called Marshak or zero incoming current (1/2), zero flux (10³⁰), or an input value per group. | TM §4.2 |
| effective down-scatter | The fast-to-thermal transfer cross section with the small thermal-to-fast transfer folded in at the generating flux, so that the data carry no up-scatter. | TM §3.1, Eq. (3.5) |
| coupling correction | The term added to the finite-difference face current so that it equals the accurate current from a two-node problem (PARCS's D-hat). Never clipped. | TM §4.1, §6.2 |
| nodal kernel | A method that solves the one-dimensional problem inside a node to higher accuracy than finite differences. | TM §5 |
| analytic nodal method | The kernel that solves the transverse-integrated two-group equation exactly with exponential and trigonometric functions (ANM). | TM §5.5 |
| nodal expansion method | The kernel that expands the flux in fourth-order polynomials and determines the coefficients by weighted residuals (NEM). | TM §5.4 |
| node response | The common form both kernels deliver: the relation between a node's face fluxes, currents and average flux. | TM §5.3 |
| kernel switch | The rule that uses the expansion method where the analytic kernel would divide by a near-zero quantity; its threshold is an input, default 0.01. | O8; TM §5.8 |
| transverse leakage | Leakage in the two directions a transverse-integrated problem leaves out, entering the node's one-dimensional problem as a node average with a shape across the node, quadratic or flat. Changed 2026-11-28; was "Leakage in the two directions a transverse-integrated problem leaves out, approximated by a quadratic through three neighbouring nodes." | TM §5.2; O7 |
| discontinuity factor | The ratio of heterogeneous to homogeneous surface flux of an assembly; lets the homogeneous flux jump at interfaces. Equal to one until the library carries them. | TM §5.6, §5.9 |
| nodal update | One recomputation of the coupling corrections from the current fluxes. | TM §6.1, §11.7 |
| skipped face update | A face and group whose coupling correction a nodal update leaves unchanged because the flux it divides by is not positive or a kernel or interface system is singular; counted in the run record. | TM §6.2; milestone 1 plan §3 1.5, 2026-11-27 |
| dominance-loss face | A face and group whose coupling correction exceeds its finite-difference coupling in magnitude after a nodal update, so the coarse-mesh matrix may lose diagonal dominance there; counted, never clipped. | TM §6.2; milestone 1 plan §3 1.5, 2026-11-27 |
| flat transverse leakage | The transverse leakage taken as constant across a node at its node average from the coarse-mesh currents (shape coefficients zero); the setting `transverse_leakage` = `flat`, kept to measure the effect of the quadratic shape. Changed 2026-11-28; was "The transverse leakage taken as constant across a node at its node average from the coarse-mesh currents; used until the quadratic fit is built." | TM §5.2; milestone 1 plan §3 1.5, 2026-11-27, and §3 1.6, 2026-11-28 |
| quadratic transverse leakage | The transverse leakage as the quadratic over a node whose averages over the node and its two neighbours along the direction equal their node averages, for any width ratio of the neighbours; the default of the setting `transverse_leakage`. | TM §5.2, Eqs. (5.4)–(5.6); milestone 1 plan §3 1.6, 2026-11-28 |
| missing neighbour | The neighbour of a node across a bounding face or a face toward an excluded position, which the quadratic transverse leakage still needs; in each group it is the mirror image of the node (same leakage, same width) where that face's albedo is zero, and otherwise a ghost node of the same width with zero leakage. | O7; TM §5.2; milestone 1 plan §3 1.6, 2026-11-28 |
| cross section | A macroscopic reaction rate per unit flux of a node and group, interpolated at the node's state. | TM §7 |
| multilinear interpolation | Interpolation that is linear in each table axis at once, keeping cross terms between axes; reproduces every table point. | D2, 2026-11-16; TM §7.2 |
| table clamp | A node state outside the library table, set to the nearest edge and counted per node, state axis and side (below the first point or above the last). A clamped converged state is not a valid result. An initial node state is clamped only when the settings allow table clamps; otherwise it is an input error (library coverage). Changed 2026-11-20; was "A node state outside the library table, set to the nearest edge and counted per node, state axis and side (below the first point or above the last). A clamped converged state is not a valid result." | TM §7.2; Milestone 1 plan §3; Problem input contract §6–§7, 2026-11-20 |
| critical boron | The uniform boron concentration that makes the core exactly critical, found by a search. | TM §6.3 |
| boron | Soluble boron in the coolant, in ppm by mass. | TM §0.5, §7.1 |
| rod bank | A group of control rods moving together, its position given in steps; each rod is a stack of absorber zones. | TM §8.1 |
| rodded fraction | The fraction of a node's height occupied by an absorber zone. | TM §8.2 |
| flux weight | The share of a partly rodded node's reaction rates in its rodded part, from the axial flux shape. | TM §8.2 |
| flux-weighting factor | α in the flux weight w = α ζ: the ratio of the rodded part's average flux to the node's, per absorber zone and group; 1 is volume weighting. In milestone 2 from the input, one value or a table in ζ, default 1. | PARCS Eq. (9.4); TM §8.2; Milestone 2 plan §1.2 Proposal 3 (draft, 2026-12-01) |
| absorber zone | One axial section of a control rod with one absorber material, such as the Ag-In-Cd tip below the B₄C of a BEAVRS rod. | TM §8.1; BEAVRS §2.3.5 |
| rod cusping | The artificial bump in reactivity against tip position that comes from volume-weighting a partly rodded node. | TM §8.3 |
| three-node problem | The axial problem across a partly rodded node and its two neighbours that removes rod cusping. Fine-mesh finite differences first, at 40 meshes per node by default; the kernel form is adopted only after it passes its two tests. | D5 conditional, 2026-11-16; TM §8.3 |
| adjoint flux | The solution of the transposed steady problem; the importance of a neutron at a place and energy. | TM §9.1 |
| adjoint normalization | The scale of the adjoint flux: dimensionless, its fast-group mean weighted by the forward fission source equal to one, Σ_m V^m φ*_1 S^m = Σ_m V^m S^m. | [OURS]; PARCS fixes none; Milestone 1 plan §3 1.7, 2026-11-30 |
| eigenvalue difference | The adjoint eigenvalue minus the forward one; zero in exact arithmetic, since the two are eigenvalues of transposed matrices; reported in every run with an adjoint, checked only by the benchmarks. | TM §9.1; Milestone 1 plan §3 1.7, 2026-11-30 |
| reactivity | The departure from criticality, (k − 1)/k statically; dynamically the adjoint-weighted net production, split by cause. | TM §9.2 |
| point kinetics | The single-node model of reactor kinetics with adjoint-weighted parameters; used here for edits and checks. | TM §9.3 |
| xenon | Xenon-135 and its parent iodine-135, tracked per node. | TM §10; D3 |
| samarium | Samarium-149 and its parent promethium-149, tracked per node. | TM §10; D3 |
| equilibrium xenon and samarium | The xenon and samarium densities at which production equals loss at the present flux, re-evaluated during the steady-state iteration. | TM §10.2 |
| boron worth | The reactivity change per ppm of boron; at BEAVRS hot zero power about 10.8 pcm/ppm (Table 22: 788 pcm for 73 ppm). | TM §6.3; Milestone 2 plan §2.1 |
| theta method | Time differencing that weights the start and the end of a step by 1 − θ and θ. | TM §11.1, §11.8 |
| exponential transform | Writing the flux as an exponential in time times a slowly varying part, so that differencing errors shrink. | TM §11.2 |
| inverse period | The growth rate of the exponential transform, per node and group. | TM §11.2 |
| transient fixed-source problem | The coarse-mesh problem a time step reduces to; it has a source instead of an eigenvalue. | TM §11.4 |
| decay heat | Heat released by fission products after the fissions that made them. | TM §12 |
| decay-heat group | One of the exponential groups that carry the decay heat; integrated with the power linear over the step. | D4, 2026-11-16; TM §12 |
| decay-heat curve | The decay heat after shutdown as a function of time, per fission or as a fraction of the operating power, from a standard or a summation calculation; the decay-heat groups are a fit to it. | TM §12.3; PARCS §9.5 |
| energy per fission | The energy released per fission that ends up as heat in the reactor (κ). It includes the fission-product decay energy released later. OpenMC's `kappa-fission` takes it from the evaluated file, without the energy of the neutrinos. | TM §12.1 |
| energy fraction | The share of the fission power that a decay-heat group carries at equilibrium, written α_i. It is a decay-heat curve's group amplitude divided by its decay constant and by the energy per fission. | TM §12.1; TRACE V5 Theory Manual Eq. (9-20) |
| equilibrium start | Starting the decay-heat groups as if the reactor had run at the present power forever (PARCS Eq. (9.17)). | TM §12.1 |
| capture correction | The factor in ANSI/ANS-5.1-1979 that raises the decay heat for neutron capture in fission products. It depends on the operating time and on the fissions per initial fissile atom. | ANSI/ANS-5.1-1979 (Schrock 1979, Eq. (1)) |
| fission yield | The number of atoms of a nuclide made per fission of a given nuclide at a given incident energy: independent when made directly, cumulative when also counting what its short-lived parents decay into. The xenon and samarium chains use the cumulative yields of I-135 and Pm-149 and the independent yields of Xe-135 and its 15-minute isomer Xe-135m. | TM §10.1; ENDF-102 MT 454, 459 |
| effective yield | A fission yield of one composition and branch state: the yields of the fissioning isotopes weighted by their fission shares. | TM §10.1; DM1 plan §4.1 |
| fission share | The fraction of a lattice calculation's fissions in one fissioning isotope, from its fission tally; U-234 and U-236 (about 1e-4 of the fissions) are counted with U-235. It mixes the effective yields and the energy fractions of the decay-heat groups. | Library contract §7.5, 2026-12-06 |
| pin power | The power of one fuel pin, from the intranodal flux shape times the form function. | TM §13 |
| form function | Per energy group, the power density of one pin cell over the assembly-average power density of that group, from the lattice calculation's pin kappa-fission tally; its area-weighted mean over the assembly is one and it is zero at pin cells without fuel. Changed 2026-12-06 (library contract version 2); was "The ratio of pin to assembly-average power from the lattice calculation." | TM §13.1; library contract §7.5 |
| corner discontinuity factor | The discontinuity factor at an assembly corner: the flux of the small corner square over the assembly-average flux, per energy group; it closes the corner-point balance of pin power reconstruction. | TM §13.5; library contract §7.5, 2026-12-06 |
| detector cross section | The microscopic fission cross section of the detector nuclide (U-235) at the in-core detector position, per energy group, from the lattice calculation. | TM §13.7; library contract §7.5, 2026-12-06 |
| detector form function | The flux at the in-core detector position over the assembly-average flux, per energy group, from the lattice calculation. | TM §13.7; library contract §7.5, 2026-12-06 |
| node-effective cross section | A microscopic cross section scaled so that, multiplied by a node-average density and the node-average flux, it gives the reaction rate in the part of the node the nuclide sits in; the library's xenon and samarium absorption is of this kind, the poisons sitting in the fuel. | TM §10.4; library contract §7.5, 2026-12-06 |

## Thermal-hydraulics and loop

| Term | Meaning | Decision |
| --- | --- | --- |
| fuel rod | The average pin of a node: fuel pellet, gas gap and cladding, with radial conduction only. | TM §14.1 |
| gap conductance | The heat transfer coefficient across the pellet–cladding gap, referred to the pellet surface: a constant by default, or the gas-gap model. BEAVRS: 1e4 W m⁻² K⁻¹, the PARCS default (NUREG Table 2-10), a model choice to revisit (MC-9). (2026-12-06; before: "The heat transfer coefficient across the pellet–cladding gap.") | TM §14.8; Captain, 2026-12-06 |
| gas-gap model | The gap conductance computed from the gap gas: the conductivity of the gas mixture divided by the effective gap width, plus radiation between pellet and cladding surfaces. Gas conductivities from Kolev Table 2.5, the mixture by Mason and Saxena; the gas at the mean of the two surface temperatures. | TM §14.8; Kolev §2.1 items (e)–(g); milestone 2 plan §3 2.3 |
| equal-area ring | One of the rings a fuel pellet or cladding is divided into, all of the same cross-section, uniform in r²; its temperature node sits at the radius halving its area. | TM §14.3 Eq. (14.3) |
| pellet linear power | q′, the heat a fuel rod's pellet produces per unit length: the node's thermal power less the direct heat, divided by the rod count and the node height. | TM §14.2 Eq. (14.2) |
| property iteration | The repeated steady fuel rod solve, each with the conductivities and gap conductance at the previous ring temperatures, until the largest ring temperature change is at most the rod tolerance (1e-3 K production, 1e-9 K verification). | TM §14.5; milestone 2 plan §2.1, §3 2.3 |
| property clamp | A fuel or cladding material correlation evaluated at the nearest bound of its stated range when the temperature lies outside it, and counted per correlation with the result. Unlike an out-of-range count, the value is not extrapolated. | TM §14.7; milestone 2 plan §3 2.3 |
| theoretical density | The density of a fully dense solid, without pores; for UO₂ 10.97 g/cm³ at room temperature (Fink et al., ±1 %). | Kolev Eq. (17.2.30); TM §14.7 |
| porosity | P, the void volume fraction of the fuel pellet, 1 − ρ/ρ_TD; it lowers the UO₂ conductivity by the factor 1 − 2.5 P. | Kolev Eq. (17.2.36); TM §14.7 |
| Doppler temperature | The effective fuel temperature the cross sections are interpolated at, a weighted mix of centreline and surface temperatures; the weight is set with the lattice calculations. | O9; TM §14.6 |
| Doppler weight | ω_D, the weight of the centreline temperature in the Doppler temperature, T_D = (1 − ω_D) T_surface + ω_D T_centre; the engine's default is 0.42, from the DM1 profile runs (0.4225 ± 0.0106 over centre-to-surface rises of 300–900 K, A16 and C31-20, fresh fuel). For comparison: Rowlands' value for a cylinder 4/9, the NEACRP benchmark's 0.3. (2026-12-06; before: the value open, to come from DM1 lattice runs with a radial pellet temperature profile and windowed multipole data, decided 2026-12-01.) | O9; TM §14.6 Eq. 14.10; Marguet §6.8; Captain, 2026-12-06 |
| direct heating fraction | η_c, the fraction of the reactor power deposited outside the fuel pellets, in the coolant and the cladding, by neutrons slowing down, photons and the electrons and positrons they set moving; the engine puts it into the coolant directly. 0.038 from an OpenMC heating tally with photon transport. (2026-12-01; before: the fraction deposited directly in the coolant, the cladding share left in the pellet source.) | O10; TM §14.2, §21; Captain, 2026-11-20 and 2026-12-01 |
| moderator density | The density of the coolant in a node, the moderator axis of the library table. | TM §7.1, §7.3 |
| coolant channel | One flow path per assembly with the axial layers of the neutronic nodes, solving mass, energy and momentum. | Vision §2.2; TM §15.1 |
| drift-flux model | The two-phase model in which vapour and liquid share one momentum equation and the vapour moves with a drift velocity. No slip until a correlation valid at PWR pressure is chosen. **Open:** the correlation is chosen when fidelity work starts. | O13; TM §15.3, §16.4 |
| enthalpy | Specific enthalpy of the coolant, the energy variable of channels and loop. | TM §15.2 |
| flow distribution | The division of the core flow among the channels so that all have the same pressure drop. | TM §15.8 |
| enthalpy march | The steady energy balance of a channel: starting from the inlet enthalpy, each cell's outlet enthalpy is its inlet enthalpy plus the cell's heat over the flow. | TM §15.4 Eq. (15.8) |
| pressure sweep | The steady momentum balance of a channel: starting from the outlet pressure, each cell's inlet pressure is its outlet pressure plus its acceleration, gravity, friction and form loss; repeated, with the properties at the previous pressures, until the pressures stop changing. | TM §15.4 Eq. (15.9); milestone 2 plan §3 2.2 |
| node coolant state | The coolant temperature, density and properties a node receives: the state at the cell's pressure and the mean of its inlet and outlet enthalpy, which makes the steady scheme second order. | TM §15.6 Eq. (15.13) |
| pressure drop | The pressure difference along a channel or a loop component from friction, form losses, gravity and acceleration. | TM §15.2, §16.2 |
| form loss | The pressure loss of a local obstacle such as a spacer grid or a nozzle. Values for BEAVRS: the grid coefficients of the VERA Watts Bar Unit 1 inputs, nozzles 0, revisited if results disagree with published data. (2026-12-05; before: "Values for BEAVRS come from a generic referenced data set.") | O12; TM §16.2; Captain, 2026-12-05 |
| hydraulic diameter | D_h = 4A/P_w, four times the flow area over the wetted perimeter; the length in the friction and heat-transfer correlations. | TM §15.1 |
| heated diameter | D_e = 4A/P_h, four times the flow area over the heated perimeter (the fuel rods only, not the guide tubes); 12 % larger than the hydraulic diameter in a BEAVRS assembly. Not used: Dittus–Boelter takes the hydraulic diameter (decided 2026-12-05; before: "The alternative length in Dittus–Boelter."). | TM §16.3; McAdams (1942) p. 200; Captain, 2026-12-05 |
| loss coefficient | K, the pressure loss of a form loss divided by ½ρv²; one per spacer grid and per nozzle. | TM §16.2 |
| bypass | The part of the core flow that does not pass the heated channels (BEAVRS Table 1: 5 %), modelled as one unheated channel. | TM §15.1 |
| onset of nucleate boiling | The point where the wall exceeds saturation enough for bubbles to form while the bulk coolant stays subcooled; the wall heat transfer switches from Dittus–Boelter to Thom there. | TM §16.3 |
| homogeneous equilibrium model | Two-phase flow with both phases at saturation and at one velocity; the fallback when the bulk coolant of a cell reaches saturation. | TM §15.3 |
| cross flow | Lateral flow between neighbouring assemblies; optional. | TM §15.9 |
| IAPWS-IF97 | The industrial formulation of water and steam properties the engine uses. | Vision §2.2; TM §16.1 |
| water property envelope | The states at which the engine evaluates water properties: 273.15 K ≤ T ≤ 623.15 K and p_sat(273.15 K) ≤ p ≤ 16.5 MPa, liquid (IAPWS-IF97 region 1) or vapour (region 2); a state outside it, or a (p, h) state inside the two-phase dome, is an error that names the state. | TM §16.1; milestone 2 plan §3 2.1, 2026-12-01 |
| backward equation | An IAPWS-IF97 equation that gives T directly from (p, h); it agrees with the basic equation only to its stated consistency, so the engine follows it with Newton steps on h(p, T). | IAPWS R7-97(2012) §5.2, §6.3; TM §16.1 |
| critical enhancement | The part of the viscosity (μ₂) or thermal conductivity (λ₂) that grows near the critical point; the engine sets μ₂ = 1 and computes λ₂ by the industrial recipe of IAPWS R15-11 §3.1. | IAPWS R12-08 §3; R15-11 §3.1 |
| saturation | The state where liquid and vapour coexist: at a pressure p the saturation temperature T_sat(p), at a temperature T the saturation pressure p_sat(T), with the saturated liquid enthalpy h_f and vapour enthalpy h_g. | IAPWS R7-97(2012) §8; TM §16.1 |
| transport property | Viscosity or thermal conductivity of water or steam; the engine uses the IAPWS industrial formulations with density, heat capacities and compressibility from IAPWS-IF97. | IAPWS R12-08 §3; R15-11 §3; TM §16.1 |
| closure correlation | An empirical relation that closes the balance equations: heat transfer, friction, drift-flux parameters, critical heat flux. | TM §16 |
| heat transfer coefficient | The ratio of wall heat flux to the difference between wall and coolant temperature. | TM §16.3 |
| out-of-range count | The number of evaluations of a flow correlation (friction, Dittus–Boelter, Thom) outside the range its source states, counted per correlation and reported with the result. These correlations are evaluated as written outside their range, not clamped. | Captain, 2026-12-05; TM §16.3; milestone 2 plan §2 |
| model choice to revisit | A modelling choice no source settles, recorded with its alternative and its size at BEAVRS conditions, so that it is checked first if the results disagree with published data. | Captain, 2026-12-05; milestone 2 plan §8.1 |
| DNB ratio | The ratio of the critical heat flux to the actual heat flux, reported as a margin and never fed back. **Open:** the critical heat flux correlation is chosen when fidelity work starts. | O13; TM §16.5 |
| BWR | Boiling water reactor: the coolant boils in bulk inside the core, so void is the main feedback and control is by blades and recirculation flow. Not in scope; proposed for later, **Open:** decision P9. | Project plan §6 P9, 2026-11-26 |
| critical power ratio | The BWR thermal margin: the assembly power at which dryout would begin, over the actual power; plays the role the DNB ratio plays for a PWR. | Project plan §6 P9, 2026-11-26 |
| void history | The void fraction a BWR node's fuel was depleted at; a library axis beside the instantaneous void. | Project plan §6 P9, 2026-11-26 |
| boron transport | Boron carried with the coolant through channels and loop, so that a change reaches each place after its transit time. | O6; TM §15.7, §17.7 |
| primary loop | The coolant path outside the core in one equivalent loop: plena, hot leg, steam generator, pump, cold leg. Not in PARCS or SIMULATE-5. | Vision §2.2; TM §17 |
| plenum | A mixing volume below or above the core. | TM §17.1 |
| hot leg | The pipe from the upper plenum to the steam generator. | TM §17.1 |
| cold leg | The pipe from the pump to the lower plenum. | TM §17.1 |
| transport delay | The time coolant takes to travel through a pipe, which delays every change it carries. | TM §17.2 |
| steam generator | The heat exchanger to the secondary side; only its primary side is modelled. | TM §17.5 |
| heat load | The total heat the steam generator removes from the primary coolant, imposed as a knob and shared among the tube cells by conductance. | Vision §3; O14; TM §17.5 |
| secondary temperature | The single secondary-side temperature solved so that the tube cells remove exactly the heat load. | TM §17.5 |
| pump | The reactor coolant pump of the equivalent loop. | TM §17.4 |
| homologous curve | Pump head and torque as functions of speed and flow ratios, in two branches covering forward and reversed flow. | TM §17.4 |
| pump speed | The rotational speed of the pump, the meaning of the flow knob; imposed flow comes first. | O3; TM §17.4 |
| loop closure | The secant iteration on the core inlet enthalpy that makes loop and core agree inside each coupled pass. | TM §17.8 |
| system pressure | The primary pressure, imposed; no pressurizer model. | O4; TM §17.3 |

## Coupling and results

| Term | Meaning | Decision |
| --- | --- | --- |
| Picard iteration | Fixed-point iteration between neutronics and thermal-hydraulics, converged at steady state and in every time step. | D1, 2026-11-16; Vision §2.3; TM §18 |
| field exchange | The mapping of fields between solvers: power to fuel and channels; Doppler temperature, moderator density and boron to the cross sections. | TM §18.1 |
| node power | The fission power of a node plus its decay heat. | TM §3.3, §12.1 |
| step-mean heat | The heat delivered to fuel and coolant averaged over a step, so that generated and delivered energy balance. | TM §18.3, Eq. (18.1) |
| time step | One interval of a transient, from its start to its end. | TM §11, §18.3 |
| time-step control | The choice of each step: schedule discontinuities, input limits, optional halving on an error estimate. | TM §18.5 |
| tolerance | A convergence limit on a change or residual, given in the solver options. | TM §4.6, §11.5, §18.3 |
| convergence state | Iteration counts, final changes and residuals with their tolerances; every reported result carries it. | TM §18.4 |
| production tolerances | The default iteration tolerances, PARCS's: ε_k 5e-6 on the eigenvalue change, ε_L2 5e-5 and ε_L∞ 5e-4 on the fission-source change; used whenever the settings give none. | TM §4.6; Problem input contract §7 |
| verification tolerances | Iteration tolerances far tighter than the production ones (PARCS's defaults), used in benchmarks so that iteration error never passes for agreement. | Milestone 1 plan §2.1 |
| run record | What a result is stamped with: convergence state, table clamp counts, out-of-range counts, methods used, the input. (2026-12-05; before: without the out-of-range counts.) | TM §18.4; milestone 2 plan §2.1 |
| output, output contract | The HDF5 file a run writes: the eigenvalue, the solution fields and the run record; its layout, units and versions are fixed by the output contract. | Vision §1; Output contract, 2026-11-26 |
| exit status | The number a run ends with, saying what its output is: 0 a valid result, 1 a usage or write error, 2 a rejected input, 3 not converged, 4 converged with table clamps. Only 0, 3 and 4 write an output. | Output contract §2, 2026-11-26 |
| residual | How far the converged flux and eigenvalue miss the coarse-mesh equations: ‖Mφ − λFφ‖₂ / ‖λFφ‖₂; reported in the convergence state, not used as a stopping test. | TM §4.6; Output contract §6, 2026-11-26 |
| fission source | The neutrons born from fission per unit volume and time in each node, νΣ_f1 φ_1 + νΣ_f2 φ_2; its change between outer iterations is one of the convergence tests. | TM §4.4, Eq. (4.10) |
| balance check | A neutron, energy or mass balance evaluated and reported with its residual. | TM §17.9, §18.3 |
| solution field | A quantity defined on nodes or pins at one time. | Vision §1 |
| time history | A quantity sampled over a transient. | Vision §1 |
| second core | A core other than BEAVRS, with its own size, layout and axial zoning, on which every new capability also runs verification checks (Project plan §2 item 3). | Milestone 2 plan §1.2 Proposal 4 (draft, 2026-12-01) |

## Input, knobs and data

| Term | Meaning | Decision |
| --- | --- | --- |
| problem input | The HDF5 file a run is started from: it holds the four input documents, each written in it or in a document file it links to. Changed 2026-11-20; was "The single HDF5 file that defines a run." | Vision §1; Problem input contract §2, 2026-11-20 |
| reactor description | Geometry, composition map, boundary conditions, rod banks, channels and loop of the reactor; nothing about BEAVRS is built into the engine. Changed 2026-11-19; was "Geometry, composition map, rod banks, channels and loop of the reactor; nothing about BEAVRS is built into the engine." | Vision §5; Problem input contract §3–§4, 2026-11-19 |
| composition map | The node-by-node assignment of compositions. A position may be excluded, outside the domain, so a core need not be rectangular. | Vision §5; Milestone 1 plan §3 |
| excluded position | A position of the composition map that lies outside the domain: it has no node, no node state and no data. | Problem input contract §3, 2026-11-19 |
| bounding face | One of the six faces of the box the composition map fills; a node face lying on it takes its boundary condition. | Problem input contract §4, 2026-11-19 |
| exterior face | A node face next to an excluded position; all exterior faces take one boundary condition given in the input. | Milestone 1 plan §3; Problem input contract §4, 2026-11-19 |
| input composition | One entry of the problem input's composition list, naming a composition set of the library and a composition in it; the composition map points into this list. Several entries may name the same library composition. | Problem input contract §5, 2026-11-19 |
| node state | The Doppler temperature, moderator density, moderator temperature and boron of one node, at which its cross sections are interpolated; given in the input until the thermal-hydraulics computes it. | TM §7.1; Problem input contract §6, 2026-11-19 |
| operating state | The power, pressure, inlet conditions, boron and rod positions a run starts from; without thermal-hydraulics, the power and the node state of every node. Changed 2026-11-19; was "The power, pressure, inlet conditions, boron and rod positions a run starts from." | Vision §1; Problem input contract §6, 2026-11-19 |
| solver options | Tolerances, iteration limits and method choices, given in the settings document. Changed 2026-11-20; was "Tolerances, iteration limits and method choices given in the input." | Vision §1; Problem input contract §7, 2026-11-20 |
| input validation | The checks an input must pass before anything is solved. | Vision §5 |
| problem input contract | The documented layout, units, defaults and validation rules of the problem input, versioned like the library contract. | Milestone 1 plan §3, 2026-11-19 |
| input writer | The Python program that writes a problem input from a description in code, one description per input document, as one file or as document files linked from the problem input; it does not validate, the engine does. Changed 2026-11-20; was "The Python program that writes a problem input from a description in code; it does not validate, the engine does." | Milestone 1 plan §3, 2026-11-19 and (1.3a) 2026-11-20 |
| input document | One of the four parts of a problem input, one responsibility each: the reactor document, the initial state document, the control signals document and the settings document. Each carries its kind and its own format version, and is stored either as a group of the problem input or as a document file linked from it. | Vision §1; Captain, 2026-11-20; Milestone 1 plan §3 (1.3a) |
| reactor document | The input document of the reactor as built: its reactor description and its library binding. Written once and used by every run of that reactor. | Captain, 2026-11-20; Milestone 1 plan §3 (1.3a) |
| initial state document | The input document of the operating state a run starts from, stated value by value; starting from an earlier output comes later. | Captain, 2026-11-20; Milestone 1 plan §3 (1.3a) |
| control signals document | The input document of the knob schedules applied during a run. | Captain, 2026-11-20; Milestone 1 plan §3 (1.3a) |
| settings document | The input document of how a run is computed: the solver options, whether table clamps are allowed, and later the run length and time-step controls. It does not change what is simulated. | Captain, 2026-11-20; Milestone 1 plan §3 (1.3a) |
| document file | An HDF5 file holding one input document at its root, linked from a problem input. | Milestone 1 plan §3 (1.3a), 2026-11-20 |
| external link | An HDF5 link in one file to an object in another. The engine follows only the four document links of a problem input and resolves them against the problem input's directory, never the working directory. | Milestone 1 plan §3 (1.3a), 2026-11-20 |
| library coverage | The range a composition set's table spans: from the first to the last point of each of its state axes. An initial node state outside it is rejected unless the settings allow table clamps. | Captain, 2026-11-20; Milestone 1 plan §3 (1.3a) |
| knob | One of the four student controls: rods, boron, primary flow, heat load. | Vision §3 |
| knob schedule | The value of a knob over time, a constant or a table; a jump is a discontinuity a step must land on. | Vision §3; TM §11.8 |
| nodal library | The HDF5 file of nodal data the engine reads. | Vision §4 |
| library contract | The documented layout, units and validity rules of the nodal library. | Vision §4; TM §19.3 |
| present library | The BEAVRS full-core nodal library the data submodule re-extracts from its 72 full-core statepoints and writes under library contract format version 1: one composition set of 7650 compositions, named by rod state and mesh position, on fuel temperature, moderator density and boron axes (36 branch states); no reflector compositions. The library DM1 replaces. | Milestone 1 plan §1 (library route), §3 1.2 |
| composition | A material description of a node that has its own set of library data, such as an assembly type with or without rods, or a reflector. | TM §7.4 |
| branch state | One combination of fuel temperature, moderator state, boron and rod state at which data are generated. | TM §7.1, §19.3 |
| branch grid | The full tensor of branch states the production library is generated on, per assembly composition, rodded or unrodded: fuel temperature 294, 600, 1200, 1800, 2500 K; moderator temperature 294, 400, 500, 550, 600, 650 K; moderator density 0.5, 0.6, 0.71187, 0.8, 0.9, 1.01 g/cm³; boron 0, 500, 975, 1500, 2000, 2500 ppm; 1,080 states. A state below 0.5 g/cm³ (about 19 % steam at 15.5 MPa) is off the table. The reflector compositions get their own states. (2026-12-06: the fuel node 1800 K added; before: fuel temperature 294, 600, 1200, 2500 K, 864 states.) | TM §7.2; Captain, 2026-12-01 and 2026-12-06 |
| production library | The library from lattice calculations at the statistics target (1e7 active histories) on the branch grid, with effective delayed fractions in every run; the library DM1 delivers, as opposed to the development library. | Captain, 2026-12-01 |
| rod state | Whether the control rods of a branch state are out or in; the present library has all banks out or all in, and its rodded and unrodded data are separate compositions. | TM §7.1; Library contract §7.2, 2026-11-18 |
| tensor grid | Branch states forming every combination of the values on each axis. | D2; TM §7.2 |
| lattice calculation | A single-assembly calculation with reflective boundaries that produces the nodal data of one assembly type at one branch state. | O1, 2026-11-16; TM §19.3 |
| sizing campaign | Lattice calculations run before the DM1 plan is approved, at the nominal state and along one- and two-dimensional scans of the branch-state axes, that give the statistics target, the compute estimate and the branch-grid spacing, plus one with photon transport that gives the direct heating fraction. They produce no library data. (2026-11-20: the photon-transport calculation added; before, the campaign had none.) | Project plan §4, DM1 scope 1; Captain, 2026-11-20 |
| statistics target | The number of histories per lattice calculation that brings the tallies the library needs within their required uncertainty. | Project plan §4, DM1 scope 1 |
| active histories | The neutron histories of the active batches, the ones that score the tallies; the statistics target counts them. Inactive batches before them only converge the fission source. | Project plan §4, DM1 scope 1 |
| replica | A repeat of a lattice calculation at the same state with another random-number seed; the spread of replicas measures the true statistical uncertainty. | Sizing campaign, 2026-11-23 |
| deviation ratio | The replica spread of a quantity over the standard deviation OpenMC reports for it; below one for cross sections, because OpenMC treats the reaction rate and flux of a ratio as independent. | Sizing campaign, 2026-11-23 |
| data temperature | A temperature at which the nuclear data library holds data; between two of them OpenMC samples the neighbours with probabilities linear in temperature, which is not the physical Doppler dependence. For moderator scattering the eigenvalue bends at each of them, so moderator grid nodes sit on them. | Sizing campaign, 2026-11-23 |
| windowed multipole | Nuclear data from which OpenMC Doppler-broadens resolved resonances at any temperature from a fitted pole representation (about 0.1 % on cross sections), removing the mixing between data temperatures there; the unresolved range and thermal scattering stay mixed. Used for the fuel uranium in the DM1 profile runs and their uniform-temperature references only; the library runs stay pointwise. (2026-12-06; before: available, not yet used.) | Sizing campaign, 2026-11-23; DM1 plan §5.1 |
| interpolation error | The relative eigenvalue error of two-group data interpolated between branch states, 1e5 (k_interp/k_state − 1) in pcm, where both eigenvalues are infinite-medium values from the two-group data; leave-one-out when a scan point is interpolated from its two scan neighbours. An interval's error is measured when scan points fall inside it, otherwise predicted from the leave-one-out errors scaled by the squared interval width. | TM §7.2; sizing campaign, 2026-11-23 |
| mixed difference | k(a₂,b₂) − k(a₁,b₂) − k(a₂,b₁) + k(a₁,b₁) over one cell of two state axes; zero if the axes act additively, so it measures the cross term the tensor grid keeps. | TM §7.2; sizing campaign, 2026-11-23 |
| off-nominal factor | How much the leave-one-out interpolation error along one axis grows away from the nominal state: the largest error along the edges of a two-dimensional patch over the same error interpolated to the nominal value of the other axis; it scales the per-axis interpolation error into the error bound. | Sizing campaign, 2026-11-23 |
| fast-fission share | The fraction of fission neutrons produced by fast fission in an infinite medium, s_f = νΣf1 / (νΣf1 + νΣf2 Σ12/(Σa2 + Σ21)); the delayed-fraction ratio is linear in it within each composition. | O5; sizing campaign, 2026-11-23 |
| isothermal temperature coefficient | The change of reactivity per degree when fuel and moderator temperature change together, with the moderator density following the temperature; measured at hot zero power in BEAVRS. | BEAVRS 2.0.2 Table 22; sizing campaign, 2026-11-23 |
| delayed-fraction ratio | The effective delayed fraction over the physical one at a branch state, from iterated fission probability; about 0.95 unrodded and 0.90 rodded in the sizing campaign. | O5; sizing campaign, 2026-11-23 |
| iterated fission probability | The OpenMC method that weights each neutron by the fission progeny it has some generations later, giving adjoint-weighted kinetics parameters (effective delayed fraction, generation time). | O5; TM §9.3 |
| runner-hour | One hour of one campaign runner (one OpenMC process with 16 threads); the unit of the compute estimate. | Sizing campaign, 2026-11-23 |
| accuracy criterion of the branch grid | The largest interpolation error the branch grid may leave: 50 pcm per axis, judged at the curvature measured along the one-dimensional scans through the nominal state, about twice the noise of one error estimate. (Decided 2026-12-01; before: open, proposed, and open whether per axis or summed over the axes.) | DM1 scope 1; sizing campaign, 2026-11-23; Captain, 2026-12-01 |
| shard | One of N runners that share a campaign's run list, each taking every N-th run, so that they run side by side on one machine without taking the same run. | Captain, 2026-11-20 |
| development library | Lattice calculations at 1e6 active histories (25,000 per batch, 40 inactive and 40 active batches) on the proposed 4 × 6 × 8 × 6 branch grid of all 15 compositions, 17,280 runs, with the library tallies; they give the data from which the generator, the library writer and the engine's library input are built and tested end to end. Its statistical uncertainty is √10 times that at the proposed statistics target of 1e7 (95 pcm on k in its first run, cold and at 0.3 g/cm³), so it is not the production library. | Captain, 2026-11-23 |
| coarse tier | The first 4,800 runs of the development library: a 4 × 4 × 5 × 4 subset of its grid for all 15 compositions, run first so that a campaign stopped early still leaves a complete coarser library. | Captain, 2026-11-23 |
| library tallies | Tallies a lattice calculation adds for library items beyond the cross sections: the microscopic absorption of Xe-135 and Sm-149 and the fission rate of each uranium isotope in the fuel (xenon and samarium chains, TM §19.3 L7), and the flux and microscopic U-235 fission at a detector position (detector response, L10), plus the source entropy on the pin mesh. Xe-135 and Sm-149 enter the fuel at 1e-12 of its atoms so that their data load; the detector is water in the central guide tube of the lattice, not the BEAVRS instrument thimble. | TM §10.1–10.4, §13.7–13.8, §19.3; 2026-11-23 |
| OpenMC | The Monte Carlo transport code that generates the nodal data. | Vision §4 |
| nuclear data library | The evaluated cross-section data, processed for OpenMC, that the lattice calculations read: ENDF/B-VII.1, the official OpenMC library (until 2026-11-20 the campaign was set up with JEFF-4.0). | Project plan §4, DM1 scope 1; Captain, 2026-11-20 |
| tally | An OpenMC estimate of a reaction rate or flux, with a statistical uncertainty. | TM §19.3 |
| statepoint | The output file of an OpenMC run, holding each tally's sum and sum of squares, from which its mean and standard deviation follow. | TM §19.3 |
| library writer | The program in the BEAVRS data submodule that turns OpenMC output into a nodal library under the library contract. | Project plan §3, 2026-11-17 |
| full-core reference | Full-core OpenMC solutions at library states, the reference the nodal results must reproduce. | O1, 2026-11-16; TM §19.3 |
| validity flag | The mark of a library entry that holds no physical value, such as an empty tally. | TM §19.3, item L14 |
| composition set | Compositions of a nodal library that share one table of branch states, with their own state axes. | Library contract §3, 2026-11-18 |
| state axis | One table dimension of a composition set: fuel temperature, moderator density, moderator temperature or boron, with strictly ascending points. A one-point axis is a fixed value. | Library contract §3.1, 2026-11-18; TM §7.2 |
| library entry | One composition at one branch state, the unit a validity flag marks. | Library contract §3.4, 2026-11-18 |
| entry rule | The physical bound a library quantity must meet in a valid entry, such as a positive diffusion coefficient; a broken rule makes the writer mark the entry invalid. | Library contract §3.3, 2026-11-18 |
| provenance | The record of where library data came from: the run of every entry, its statepoint checksum and eigenvalue, and the code and settings that produced it. | Library contract §6, 2026-11-18 |
| format version | The integer at the root of a contract file that says which edition of its contract the file follows; a reader refuses a version it does not know. The nodal library has versions 1 (the present library) and 2 (lattice libraries); the engine reads both. | Library contract §2, §8; 2026-12-06 |
| net absorption | The absorption cross section minus the neutrons (n,xn) reactions add, so that the two-group balance stays exact when the ν-scatter matrix carries those neutrons; the library's absorption from format version 2 on. | Library contract §3.3, 2026-12-06; DM1 sizing analysis §1 |
| lattice library | A nodal library written from single-assembly lattice calculations, one composition per assembly type and the branch states as axes, at library contract format version 2. | Library contract §7.5, 2026-12-06 |
| eight-fold symmetry | An assembly layout that maps onto itself under the four rotations and four reflections of the square. A lattice library stores one discontinuity factor per group for all four faces, the mean over them, which is exact only for such an assembly. Of the 15 BEAVRS compositions, C31-06 and C31-15 (burnable poison on part of the assembly) lack it: their thermal discontinuity factors differ between faces by up to ±9 %. **Open:** face-dependent factors with the assembly's orientation in the core, or the face mean accepted as an approximation. | TM §19.3; library contract §7.5, 2026-12-06 |
| reproduction check | The library writer's comparison of what it extracts with the library it replaces: every raw value bit for bit, at the same branch state. | Library contract §7.4, 2026-11-18 |
| reflector | Non-fuel material around the core whose data come from fuel-and-reflector models. | TM §5.9, §19.3 |
| reflector model | An OpenMC model of fuel next to reflector, out to the vessel with a vacuum boundary, that gives the reflector data at the reflector's states: **flat-face** (a C31 assembly with the radial reflector on one face; serves the positions next to one fuel face and those touching fuel only at a corner), **inner-corner** (a C31 assembly with the reflector on two faces; serves the positions at an inner corner of the core outline), **top** and **bottom** (a three-dimensional B24 assembly with the structure above or below the active fuel). | DM1 plan §3; Captain, 2026-12-01 (R1, R2) |
| generalized equivalence theory | The rule that gives a node discontinuity factors so that its homogeneous diffusion solution reproduces the reference face currents and node-average flux; the factor of a face is the reference surface flux over the homogeneous surface flux there. | TM §5.9 Eq. 5.28; Dem §3.9 |
| profile run | A lattice calculation with the pellet split into rings at the temperatures of a radial pellet temperature profile, whose eigenvalue, placed on uniform-temperature runs with the same data, gives the effective fuel temperature and the Doppler weight. | O9; DM1 plan §5.1 |
| pilot | One assembly composition at one branch state taken through the whole chain at production settings: OpenMC run, library writer, library file, the engine's validation and the infinite-medium check; it also measures the run time. | Project plan §4, DM1 scope 3 |
| reproducibility pin | The recorded set every run of a library shares: OpenMC build, nuclear data files by checksum, model code commit, statistics and tallies; runs added later must match it. | DM1 plan §2.4; Captain, 2026-12-01 |

## Plant states and measurements

| Term | Meaning | Decision |
| --- | --- | --- |
| hot zero power | The reactor critical at operating temperature and pressure with negligible fission power, so no fuel or coolant feedback; the state of the BEAVRS startup physics tests. | BEAVRS §3; TM §19.2 |
| hot full power | The reactor at rated power with its operating temperatures and flows. | TM §19.2 |
| power defect | The reactivity lost between hot zero power and hot full power, from the fuel and coolant temperature rise. | TM §19.2 |
| bank worth | The reactivity a rod bank removes when inserted, measured at hot zero power. | BEAVRS §3.2; TM §19.2 |
| flux map | A set of in-core detector signals measured across the core at one time. | BEAVRS §3.1–3.3; TM §13.7 |
| scram | Insertion of all rod banks at once to shut the reactor down. | TM §12 |
| depletion | The change of fuel composition with burnup over a cycle. Out of scope. | TM §0.1 |
| beginning of cycle | The fresh core of a cycle, before depletion matters; the only part of a cycle this simulator models. | TM §0.1 |
| all rods out | The state with every rod bank fully withdrawn. | BEAVRS §3.2 |
| effective full power day | EFPD: the energy of one day at rated power; the exposure axis of the BEAVRS boron measurements. | BEAVRS Nomenclature, §3.3.3 |
| boron letdown curve | The measured critical boron concentration against exposure over a cycle. | BEAVRS §3.3.3, Tables 24–25 |
| burnup bias | The difference between a measurement after some exposure and what a fresh-fuel model can compute for it, from absorber and fuel depletion and samarium build-up. **Open:** estimated or computed, Milestone 2 plan Proposal 1. | Milestone 2 plan §1.2, §5 (draft, 2026-12-01) |

## Tooling and working words

| Term | Meaning | Decision |
| --- | --- | --- |
| toolchain pin | The recorded minimum versions of compilers and tools, and the check against the machine. | AGENTS.md |
| usage guard | The check of the model provider's cached usage that agents run at batch boundaries. | AGENTS.md, Usage limits |
| build preset | A named build configuration of the engine. | AGENTS.md |
| sanitizer | A compiler instrumentation that detects memory errors, undefined behaviour or data races at run time. | `.omp/LOCAL_ENVIRONMENT.md` |
| local CI | The one local script that runs every gate. | AGENTS.md |
| test job | One test that CTest runs as its own process. A test preset starts test jobs while the declared threads of the running ones add up to no more than the machine's hardware threads (at least 2). | Milestone 1 plan §1.8, 2026-11-30 |
| declared threads | The number of threads a test tells CTest it uses (`PROCESSORS`), so that parallel test jobs never use more threads than the machine has. Set by test name, never by the machine: 8 for a thread-count sweep, 4 for any other threaded test, 1 for a test outside those name filters (a serial test inside a declared suite keeps the suite's count). | Milestone 1 plan §1.8, 2026-11-30 |
| urus | The engine's executable, Uppsala universitets reaktorsimulator; it reads a problem input and writes the results. | Captain, 2026-11-17 |
| test framework | The library the engine's C++ tests are written with: GoogleTest. | Project plan §5.1, 2026-11-17 |
| license header | The three-line GPL-3.0-or-later notice every code file of ours starts with. | AGENTS.md, License |
| invariant check | A check of a condition the code itself guarantees; on in every build, it stops the program with its location and message when violated. | Milestone 1 plan §2 |
| floating-point trap | A hardware exception, switched on at program start in debug and sanitizer builds, that stops the program with SIGFPE at the operation that makes a NaN (invalid operation), divides by zero or overflows. Underflow and inexact results are not trapped. | Milestone 1 plan §2 |
| runtime checks | The invariant checks and floating-point traps together. | Coding standards §4, 2026-11-17 |
| milestone | One large step of the project plan with its own milestone plan; engine milestones 1–6 carry the numbers of the vision's stages. | Project plan §1 |
| data milestone | A milestone that produces nodal data or reference solutions with OpenMC, beside the engine milestones: DM1 and DM2. | Project plan §4 |
| node reference | A full-core OpenMC solution at a uniform branch state, node powers and eigenvalue with their standard deviations, against which the engine is compared. | Project plan §4, DM2 |
| sub-milestone | The part of a milestone one session delivers; its contract freezes when it starts. | AGENTS.md |
| milestone branch, sub-milestone branch | The git branch a milestone (`milestone-<n>`, from `main`) or sub-milestone (`milestone-<n>.<k>`, from its milestone branch) is built on; each merges into its parent when it closes. | Captain, 2026-11-17 |
| gate | The checks a snapshot must pass before a milestone or sub-milestone closes. | AGENTS.md; Project plan §2 |
| prerequisite | Something the Captain does so that a milestone can proceed: decide, obtain a document, approve and give machine time to OpenMC runs, or approve an assembled data set. Each is presented to her only when it is due. | Project plan §5 |
| departure | A method that differs from PARCS or SIMULATE-5 and needs the Captain's approval; D1–D5. | TM §20.2 |
| verification | Showing that the code solves its equations correctly. | TM §19.2 |
| validation | Showing that the equations describe the reactor. | TM §19.2 |
| benchmark | A reference problem with a published or computed solution that results are compared with, within a stated tolerance. | AGENTS.md; TM §19.2 |
| reference script | A committed program, sharing no code with the engine, that computes a benchmark's reference values. | Milestone 1 plan §2 |
| observed order | The rate at which an error falls under mesh or step refinement, measured from successive refinements. | Milestone 1 plan §5 |
| code-path exercise | A run that shows the code works end to end on real data and makes no accuracy claim. | Project plan §3 |
| pcm | Per cent mille, 10⁻⁵ in reactivity or relative eigenvalue. | TM §0.5 |
| thread | One stream of instructions of a running program; the threads of a program share its memory and run at the same time on different processor cores. | Milestone 1 plan §1.2, 2026-11-29 |
| thread count | The number of threads a run computes with; 1 is a serial run. | Milestone 1 plan §1.2, 2026-11-29 |
| thread pool | Threads started once by a run and reused for every parallel loop, so a loop does not pay for starting threads. | Milestone 1 plan §1.2, 2026-11-29 |
| work block | A fixed piece of a parallel loop, for example a range of nodes or one axial plane, that one thread computes whole. Its size is set by the problem, never by the thread count. | Milestone 1 plan §1.2, 2026-11-29 |
| deterministic reduction | A sum, maximum or count over a parallel loop formed from one partial result per work block, combined in the fixed order of the blocks, so its value does not depend on which threads computed which blocks. | Milestone 1 plan §1.2, 2026-11-29 |
| bit-for-bit identical | Equal in every bit of every floating-point number, not merely within a tolerance. | Milestone 1 plan §1.2, 2026-11-29 |
| thread-count invariance | The property that a run gives bit-for-bit identical results for every thread count. | Milestone 1 plan §1.2, 2026-11-29 |
| data race | Two threads touching the same memory at the same time, at least one of them writing, without an order between them; its result is undefined. | Milestone 1 plan §1.2, 2026-11-29 |
| OpenMP | A standard set of compiler directives and a runtime library (GCC's libgomp, LLVM's libomp) that run marked loops on several threads. | Milestone 1 plan §1.2, 2026-11-29 |
| execution layer | The part of the engine that runs work blocks on the thread pool and forms deterministic reductions; the only place that uses OpenMP. | Milestone 1 plan §3 PostM1.6-x1, 2026-11-29 |
| Archer | LLVM's OpenMP tool for the thread sanitizer: it tells the sanitizer how OpenMP orders the threads' memory accesses, so that only real data races are reported. | Milestone 1 plan §3 PostM1.6-x1, 2026-11-29 |
