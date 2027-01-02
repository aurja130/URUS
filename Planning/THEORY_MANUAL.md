# Theory Manual

Coupled 3D nodal neutronics and thermal-hydraulics simulator with a primary loop.

This manual states every equation the engine solves, where it comes from, and how it is
discretized. It is the specification the milestones turn into code: a worker implementing a
section should need this manual, the cited reference pages and the coding standards, nothing
else. `Planning/VISION.md` wins where the two disagree.

## 0. How to read this manual

### 0.1 Scope fixed by the Captain

- **Two neutron energy groups** (g = 1 fast, g = 2 thermal) and **eight delayed-neutron
  precursor groups** (k = 1…8). All equations are written for exactly this structure.
  (Captain's directive of 2026-11-16, written into `VISION.md` §2.1 and §5 the same day,
  decision O2. A library with another structure is rejected when it is read.)
- 3D Cartesian node mesh, PWR, BEAVRS as the development reactor, nothing about BEAVRS in
  the equations.
- Out of scope here, as in `VISION.md` §8: depletion, hexagonal geometry, SP3.

### 0.2 Provenance tags

Every method carries one tag:

| Tag | Meaning |
|---|---|
| **[PARCS]** | The method of the PARCS theory manual, restated in this manual's notation. |
| **[S5]** | The method named in the SIMULATE-5 paper. The paper names models but prints almost no equations, so the equations come from the cited textbook or are derived here. |
| **[OURS]** | Needed here and present in neither reference (primary loop, HDF5 contract, our data path). |
| **[DEPARTURE Dn]** | Differs from what PARCS or SIMULATE-5 does. Has a rationale in §20 and needs the Captain's approval before it is coded; §20.2 records her decision. |
| **[OPEN On]** | A decision for the Captain; §21 lists it with her choice once made. |

### 0.3 Citations

| Short form | Document in `Resources/` |
|---|---|
| PARCS | `PARCS_theory_manual.pdf` (Downar, Xu, Seker; PARCS v3.0 theory manual, 2010) |
| S5 | `Studsvik_next-generation_nodal_code_SIMULATE-5.pdf` (Bahadir, Lindahl, ANFM 2009) |
| Dem | `Demaziere_modelling_of_nuclear_reactor_multiphysics.pdf` (Demazière, 2020) |
| Kolev | `Kolev_nuclear_thermal_hydraulics.pdf` (Kolev, Multiphase Flow Dynamics 5) |
| Grossman | `Grossman_nodal_diffusion-methods_for_space-time_neutron_kinetics.pdf` |
| Kobayashi | `Kobayashi_rigorous_derivation_of_nodal_equations.pdf` |
| Oka | `Oka_nuclear_reactor_kinetics_and_plant_control.pdf` |
| Marguet | `Marguet_physics_of_nuclear_reactors.pdf` |
| Spriggs | `Spriggs_Campbell_8-group_delayed_neutron_model.pdf` |
| BEAVRS | `BEAVRS_2.0.2_spec.pdf` |
| NUREG | `BEAVRS simulation with SCALE and PARCS.pdf` (NUREG/IA-0529) |

A citation gives document, section and equation, for example "PARCS §4.1.1, Eq. (4.45)".
Material quoted from memory of a document that is **not** in `Resources/` is marked
**(not in Resources; verify before coding)**. Nothing so marked may be coded from this manual
alone.

### 0.4 Equation labels and evidence

Equations are labelled (section.number) and the labels are stable: later edits add labels,
they never renumber. The central algorithms were checked numerically while this manual was
written; §19.1 records the cases, references, tolerances and convergence states. Appendix C
lists the places where the PARCS manual's printed equations disagree with their own
derivation; this manual follows the derivation.

### 0.5 Units

SI inside the thermal-hydraulics (m, kg, s, K, Pa, J, W). The neutronics keeps the reactor
physics convention: lengths in cm, macroscopic cross sections in cm⁻¹, flux in cm⁻² s⁻¹,
number densities in cm⁻³, power density in W cm⁻³. The nodal library stores energy per fission
in eV (OpenMC `kappa-fission`); it is converted once, on input, with
1 eV = 1.602176634×10⁻¹⁹ J. Boron concentration is in ppm by mass of natural boron in the
coolant. Temperatures are in kelvin everywhere, including inside correlations that were
published in other units (the conversion is part of the correlation's implementation).

## 1. System overview

```mermaid
flowchart LR
    LIB[Nodal data library] --> XS[Cross-section model]
    KNOB[Knob schedules: rods, boron, flow, SG load] --> XS
    KNOB --> LOOP[Primary loop]
    XS --> NEU[Nodal neutronics: CMFD + two-node kernels]
    NEU -->|power density| FUEL[Fuel rod conduction]
    NEU -->|fission rate| FP[Xe/Sm and decay heat]
    FP --> XS
    FP -->|decay power| FUEL
    FUEL -->|wall heat flux| CHAN[Core channels]
    CHAN -->|coolant state, boron| XS
    FUEL -->|Doppler temperature| XS
    LOOP -->|inlet flow, enthalpy, boron| CHAN
    CHAN -->|outlet enthalpy, pressure drop| LOOP
```

| Block | Solves | Sections |
|---|---|---|
| Cross-section model | Node cross sections from the library and the local state | §7, §8 |
| Nodal neutronics | Two-group diffusion: eigenvalue and transient fixed-source problems | §3–§6, §11 |
| Xe/Sm and decay heat | Fission-product chains, decay-heat precursors | §10, §12 |
| Fuel rod conduction | Radial temperature field of the average rod of each node | §14 |
| Core channels | Coolant mass, energy, momentum and boron in each channel | §15, §16 |
| Primary loop | Plena, legs, steam generator primary side, pump | §17 |
| Coupling | The iteration that makes all of the above consistent | §18 |

The neutronics follows PARCS almost equation for equation, because PARCS documents its
equations and SIMULATE-5 does not. Where the two codes differ in kind, §20 says which one this
manual follows and why:

| Topic | PARCS | SIMULATE-5 | Here |
|---|---|---|---|
| Global solve | CMFD, nonlinear iteration | (not stated in S5) | CMFD, nonlinear iteration |
| Two-node kernel | ANM with NEM for near-critical nodes | ANM | ANM/NEM hybrid |
| Transverse leakage | Quadratic fit over three nodes | Shape from 2D submesh solution | Quadratic fit |
| Axial heterogeneity | Rod-cusping three-node problem | Axially homogeneous subnodes, 1D solve | Three-node problem |
| Cross sections | Macroscopic, branch derivatives | Hybrid micro/macro, ~50 nuclides | Macroscopic branch table, Xe/Sm microscopic |
| Kinetics | Theta method, exponential transform, analytic precursors | (not in S5) | As PARCS |
| Core thermal-hydraulics | Not in the theory manual | Four-equation drift-flux channels, COBRA-IIIC cross flow | As SIMULATE-5 |
| Water properties | — | NIST/ASME | IAPWS-IF97 (`VISION.md` §2.2) |
| Primary loop | Boundary condition | Boundary condition (PWR) | Modelled |

## 2. Notation

Indices: `m` node; `g` energy group (1 fast, 2 thermal); `k` delayed group (1…8);
`u ∈ {x, y, z}` direction; `u+`, `u−` the faces of a node at larger and smaller `u`;
`n` time level; `l`, `r` the left (smaller `u`) and right node of an interface.

| Symbol | Meaning | Unit |
|---|---|---|
| $h_u^m$ | Width of node m along u | cm |
| $V^m$ | Node volume $h_x h_y h_z$ | cm³ |
| $\bar\phi_g^m$ | Node-average scalar flux | cm⁻² s⁻¹ |
| $J_{g,u\pm}^m$ | Face-average net current along $+u$ at face $u\pm$ | cm⁻² s⁻¹ |
| $D_g$ | Diffusion coefficient | cm |
| $\Sigma_{ag}$, $\Sigma_{rg}$ | Absorption and removal cross sections | cm⁻¹ |
| $\Sigma_{12}$ | Fast-to-thermal scattering cross section | cm⁻¹ |
| $\nu\Sigma_{fg}$, $\Sigma_{fg}$, $\kappa\Sigma_{fg}$ | Production, fission and energy-release cross sections | cm⁻¹, cm⁻¹, J cm⁻¹ |
| $v_g$ | Group neutron speed | cm s⁻¹ |
| $\beta_k$, $\beta=\sum_k\beta_k$ | Delayed-neutron fractions | – |
| $\lambda_k$ | Precursor decay constant | s⁻¹ |
| $C_k^m$ | Node-average precursor concentration | cm⁻³ |
| $k_\text{eff}$ | Effective multiplication factor; $\lambda \equiv 1/k_\text{eff}$ | – |
| $\psi^m$ | Fission source $\lambda(\nu\Sigma_{f1}\bar\phi_1+\nu\Sigma_{f2}\bar\phi_2)$ | cm⁻³ s⁻¹ |
| $\tilde D$, $\hat D$ | Finite-difference and corrective nodal coupling coefficients | cm |
| $f_{g,u\pm}^m$ | Discontinuity factor of node m on face $u\pm$ | – |
| $L_{g,u}^m$ | Net leakage of node m along u per unit volume | cm⁻³ s⁻¹ |
| $\xi$ | Normalized coordinate $u/h_u\in[-\tfrac12,\tfrac12]$, origin at the node centre | – |
| $\theta$, $\Theta=1/\theta-1$ | Theta-method weight | – |
| $\alpha_g^m$ | Inverse period of the exponential transform | s⁻¹ |
| $T_D$ | Doppler (effective fuel) temperature | K |
| $\rho_m$, $T_m$ | Coolant (moderator) density and temperature | kg m⁻³, K |
| $C_B$ | Boron concentration | ppm |
| $\zeta$ | Rodded volume fraction of a node | – |
| $q'''$, $q''$, $q'$ | Volumetric, surface and linear heat rates | W m⁻³, W m⁻², W m⁻¹ |
| $G$, $W$ | Mass flux and mass flow rate | kg m⁻² s⁻¹, kg s⁻¹ |
| $p$, $h$ | Pressure and specific enthalpy | Pa, J kg⁻¹ |

Two-vectors over the groups are written without the index, $\boldsymbol\phi=(\phi_1,\phi_2)^T$,
and 2×2 matrices in bold capitals. The symbol $\rho$ means reactivity in §11, density in
§14–§17 and a transverse-leakage coefficient ($\rho_1,\rho_2$) in §5; the section makes the
meaning unambiguous. PARCS writes the rodded fraction as ξ; this manual uses ζ because ξ is
the nodal coordinate.

## 3. Neutronics: governing equations

### 3.1 Two-group diffusion with delayed neutrons [PARCS]

Inside a homogenized node the scalar fluxes obey (PARCS §2.1–2.2, Eqs. (2.1), (2.2), (2.15)–(2.18); Dem §4.4, Eqs. (4.233)–(4.234)):

$$
\frac{1}{v_1}\frac{\partial\phi_1}{\partial t}
 = \nabla\!\cdot\! D_1\nabla\phi_1-\Sigma_{r1}\phi_1+(1-\beta)\,\psi+\sum_{k=1}^{8}\lambda_k C_k ,
\tag{3.1}
$$

$$
\frac{1}{v_2}\frac{\partial\phi_2}{\partial t}
 = \nabla\!\cdot\! D_2\nabla\phi_2-\Sigma_{r2}\phi_2+\Sigma_{12}\phi_1 ,
\tag{3.2}
$$

$$
\frac{\partial C_k}{\partial t}=\beta_k\,\psi-\lambda_k C_k ,\qquad k=1,\dots,8,
\tag{3.3}
$$

$$
\psi \equiv \lambda\left(\nu\Sigma_{f1}\phi_1+\nu\Sigma_{f2}\phi_2\right),\qquad \lambda\equiv\frac{1}{k_\text{eff}} .
\tag{3.4}
$$

The assumptions are PARCS's four (PARCS §2.2):

1. All fission neutrons, prompt and delayed, are born in group 1.
2. $\beta_k$ does not depend on the energy of the neutron causing fission.
3. $\nu_{d,k}\Sigma_{fg}=\beta_k\,\nu\Sigma_{fg}$.
4. No up-scattering: $\Sigma_{21}=0$.

So $\Sigma_{r1}=\Sigma_{a1}+\Sigma_{12}$ and $\Sigma_{r2}=\Sigma_{a2}$.

$k_\text{eff}$ in (3.4) is the eigenvalue of the initial steady state. It is computed once, kept
for the whole transient, and makes the initial state exactly stationary when the initial core
is not exactly critical (PARCS §2.1).

**Up-scattering in the data.** A Monte Carlo tally with the 0.625 eV cut gives a small non-zero
$\Sigma_{21}$. Assumption 4 is kept and the data generator removes $\Sigma_{21}$ by the
effective down-scatter correction, which preserves the net group transfer rate at the
generating flux:

$$
\Sigma_{12}^\text{eff}=\Sigma_{12}-\Sigma_{21}\,\frac{\bar\phi_2}{\bar\phi_1},\qquad
\Sigma_{r1}=\Sigma_{a1}+\Sigma_{12}^\text{eff},\qquad \Sigma_{r2}=\Sigma_{a2}.
\tag{3.5}
$$

The current library stores the raw `Sigma_s12` and drops $\Sigma_{21}$ (§19.3, data item L2).

### 3.2 Nodal balance [PARCS]

Integrating (3.1)–(3.3) over node m gives the exact balance for node averages and face-average
net currents (PARCS Eqs. (2.15)–(2.18); Dem Eq. (4.145)):

$$
\frac{1}{v_1^m}\frac{d\bar\phi_1^m}{dt}=R_1^m\equiv(1-\beta^m)\psi^m+S_d^m-L_1^m-\Sigma_{r1}^m\bar\phi_1^m ,
\tag{3.6}
$$

$$
\frac{1}{v_2^m}\frac{d\bar\phi_2^m}{dt}=R_2^m\equiv\Sigma_{12}^m\bar\phi_1^m-L_2^m-\Sigma_{r2}^m\bar\phi_2^m ,
\tag{3.7}
$$

$$
\frac{dC_k^m}{dt}=\beta_k^m\psi^m-\lambda_k^m C_k^m,\qquad S_d^m\equiv\sum_k\lambda_k^m C_k^m ,
\tag{3.8}
$$

$$
L_g^m\equiv\sum_{u=x,y,z}L_{g,u}^m,\qquad L_{g,u}^m\equiv\frac{J_{g,u+}^m-J_{g,u-}^m}{h_u^m}.
\tag{3.9}
$$

Sign convention, used everywhere: a current is positive along $+u$. At face $u+$ a positive
current leaves the node; at face $u-$ a positive current enters it.

The balance is exact. All the approximation is in the relation between the face currents and
the node-average fluxes, which §4 and §5 supply.

**Nodal mesh [OURS].** The equations hold for any box-shaped node. The engine takes a node of the
input, one assembly wide, whole or divided into $m\times m$ equal nodes in x and y (problem input
contract §3). The parts share the cross sections, the coolant channel and the fuel rod of the
assembly. The discontinuity factors (5.28) and the factor matrix (5.29) belong to the assembly's
faces, so they act on its outline only; between its parts the homogeneous flux is continuous,
$f=1$ and $F_{21}=0$. In one dimension the analytic kernel (§5.5) is exact and the division changes
nothing; in the core it reduces the error of the quadratic transverse leakage (§5.2).

### 3.3 Power and flux normalization [PARCS]

The fission power of a node is

$$
P_f^m=V^m\left(\kappa\Sigma_{f1}^m\bar\phi_1^m+\kappa\Sigma_{f2}^m\bar\phi_2^m\right).
\tag{3.10}
$$

An eigenvalue solution has an arbitrary amplitude. It is scaled so that the thermal power of
the core equals the input power $P_\text{th}$. At steady state decay heat is in equilibrium
(§12), so the thermal power equals the fission power and $\sum_m P_f^m=P_\text{th}$. In a
transient the amplitude follows from the initial condition and the power is a result.

The absolute flux matters in three places: the xenon and samarium absorption rates (§10), the
decay-heat source (§12) and the power sent to the thermal-hydraulics (§18.1).

### 3.4 What a node needs from the data library

Per node and per state point (§7): $D_1, D_2, \Sigma_{a1}, \Sigma_{a2}, \Sigma_{12},
\nu\Sigma_{f1}, \nu\Sigma_{f2}, \kappa\Sigma_{f1}, \kappa\Sigma_{f2}, \Sigma_{f1}, \Sigma_{f2},
1/v_1, 1/v_2, \beta_{1\dots8}, \lambda_{1\dots8}$, the discontinuity factors $f_{g,u\pm}$, and
the xenon, samarium, decay-heat and pin-power data of §10, §12, §13. §19.3 compares this list
with what `beavrs_kinetics_library.hdf5` holds today.

## 4. Steady state: the CMFD eigenvalue problem

### 4.1 Interface current relation [PARCS]

The nonlinear nodal method writes the net current at the interface between a left node `l`
and a right node `r` as (PARCS §3.1, Eq. (3.1); PARCS §4.2, Eq. (4.100)):

$$
J_g=-\tilde D_g\left(\bar\phi_g^{\,r}-\bar\phi_g^{\,l}\right)-\hat D_g\left(\bar\phi_g^{\,r}+\bar\phi_g^{\,l}\right).
\tag{4.1}
$$

$\tilde D_g$ is the finite-difference coupling coefficient (PARCS Eq. (3.2); Dem §4.2,
Eqs. (4.149)–(4.157)):

$$
\tilde D_g=\frac{2D_g^lD_g^r}{D_g^l h^r+D_g^r h^l},
\tag{4.2}
$$

with $h^l$, $h^r$ the widths of the two nodes normal to the interface. $\hat D_g$ is the
corrective coupling coefficient. It is whatever number makes (4.1) return the current
computed by the two-node kernel of §5 for the same node-average fluxes (PARCS Eq. (4.60)):

$$
\hat D_g=-\frac{J_g^\text{nodal}+\tilde D_g\left(\bar\phi_g^{\,r}-\bar\phi_g^{\,l}\right)}{\bar\phi_g^{\,r}+\bar\phi_g^{\,l}} .
\tag{4.3}
$$

$\hat D=0$ everywhere is plain coarse-mesh finite difference; the code offers that as an
option for testing (PARCS §4.2). The sum in the second term of (4.1), rather than a difference,
is what keeps the nonlinear iteration stable (PARCS §4.2, text after Eq. (4.101)).

(4.2) contains no discontinuity factors. They enter only through the two-node kernel, and
$\hat D$ carries their effect into the global system. This is PARCS's arrangement.

### 4.2 External boundaries [PARCS]

At an external face the node has no neighbour. The boundary condition is an albedo relation
between the outward current and the surface flux, $J_\text{out}=\alpha_b\,\phi_s$. Combined
with a finite-difference half node this gives (PARCS §10.1.2, Eqs. (10.1)–(10.2)):

$$
\tilde D_g^{\,b}=\frac{2\alpha_b D_g}{2D_g+\alpha_b h},
\tag{4.4}
$$

| Condition | $\alpha_b$ |
|---|---|
| Zero net current (reflective symmetry) | 0 |
| Zero incoming current (vacuum, Marshak) | 1/2 |
| Zero flux | $10^{30}$ |
| Reflector represented by an albedo | input, per group; or per node from the library |

(4.1) is applied with the missing neighbour's flux set to zero:

$$
J_{g,u+}=(\tilde D_g^{\,b}-\hat D_g^{\,b})\,\bar\phi_g,\qquad
J_{g,u-}=-(\tilde D_g^{\,b}+\hat D_g^{\,b})\,\bar\phi_g .
\tag{4.5}
$$

$\hat D^b$ comes from the one-node problem of §5.7. A reflective face has $J=0$ exactly, so
$\tilde D^b=\hat D^b=0$ and no nodal calculation is done there.

The zero-incoming-current value follows from the P1 partial currents
$J^\pm=\tfrac14\phi\pm\tfrac12 J$ (PARCS Eq. (4.62)).

**Albedo from the library [OURS].** PARCS takes $\alpha_b$ as input. Here a face may instead take
the albedo $\alpha_g$ that a library gives for the composition of the node
behind it, interpolated at the node state by (7.2) like every other quantity, linearly in
$\alpha_g$. (4.4), (4.5) and (5.25) are unchanged; only $\alpha_b$ depends on the node and follows
its state: with feedback, and with the boron search, it is evaluated again with the node's cross
sections (§7.4). Two approximations:

- One value per group serves every outer face of the node, while the reflector model gave it for
  the face opposite the fuel. It is used as well on the axial outer faces of the radial reflector
  nodes and on the outer faces beside a corner of the core outline.
- A rod in the node leaves its albedo unchanged: the reflector models hold no rods, and the albedo
  describes what lies beyond the outer face.

### 4.3 The CMFD system [PARCS]

Inserting (4.1) into (3.9), with superscripts `+`/`−` for the two faces of node m along u and
$m\pm$ for the neighbours:

$$
h_u^m L_{g,u}^m=-\left(\tilde D_g^{+}+\hat D_g^{+}\right)\bar\phi_g^{\,m+}
+\left(\tilde D_g^{+}-\hat D_g^{+}+\tilde D_g^{-}+\hat D_g^{-}\right)\bar\phi_g^{\,m}
-\left(\tilde D_g^{-}-\hat D_g^{-}\right)\bar\phi_g^{\,m-} .
\tag{4.6}
$$

This is the literal consequence of (4.1) and (3.9). PARCS's printed Eq. (3.4) has the opposite
sign on $\hat D^+$ in the coefficient of the upper neighbour (Appendix C, item 1).

The steady-state balance, (3.6)–(3.7) with zero time derivatives and (3.8) in equilibrium, is

$$
\begin{aligned}
L_1^m+\Sigma_{r1}^m\bar\phi_1^m &=\lambda\left(\nu\Sigma_{f1}^m\bar\phi_1^m+\nu\Sigma_{f2}^m\bar\phi_2^m\right),\\
L_2^m+\Sigma_{r2}^m\bar\phi_2^m-\Sigma_{12}^m\bar\phi_1^m&=0 ,
\end{aligned}
\tag{4.7}
$$

or $\mathbf M\boldsymbol\phi=\lambda\,\mathbf F\boldsymbol\phi$ (PARCS Eq. (2.3)). With the two
group fluxes of a node stored next to each other, $\mathbf M$ is a seven-stripe matrix of 2×2
blocks: diagonal off-diagonal blocks from (4.6) and a full diagonal block that holds the
removal terms and $-\Sigma_{12}$. $\mathbf F$ has one 2×2 block per node whose only non-zero
row is the first.

### 4.4 Outer iteration with Wielandt shift [PARCS]

PARCS §2.1, Eqs. (2.5)–(2.14). With outer index `i`, shifted eigenvalue
$k_s^{(i)}=k_\text{eff}^{(i)}+\delta k$ and fission-source vector
$\boldsymbol\psi^{(i)}=\mathbf F\boldsymbol\phi^{(i)}$:

$$
\left(\mathbf M-\frac{1}{k_s^{(i)}}\mathbf F\right)\boldsymbol\phi^{(i+1)}
=\left(\frac{1}{k_\text{eff}^{(i)}}-\frac{1}{k_s^{(i)}}\right)\boldsymbol\psi^{(i)} ,
\tag{4.8}
$$

$$
\gamma=\frac{\langle\boldsymbol\psi^{(i+1)},\boldsymbol\psi^{(i)}\rangle}{\langle\boldsymbol\psi^{(i+1)},\boldsymbol\psi^{(i+1)}\rangle},\qquad
\frac{1}{k_\text{eff}^{(i+1)}}=\frac{1}{k_s^{(i)}}+\gamma\left(\frac{1}{k_\text{eff}^{(i)}}-\frac{1}{k_s^{(i)}}\right).
\tag{4.9}
$$

PARCS recommends $\delta k=0.04$ for LWR problems: a smaller shift converges the outer
iteration faster but makes the linear system (4.8) less diagonally dominant (PARCS §2.1). The
shift is an input. $\delta k\to\infty$ recovers the unshifted power iteration. From milestone 1
sub-milestone 1.9 the shifted eigenvalue follows §4.7 [DEPARTURE D6]; the rule above stays
selectable.

**Eigenvalue stop [OURS].** (4.9) needs $\langle\boldsymbol\psi^{(i+1)},\boldsymbol\psi^{(i+1)}\rangle>0$
and gives a positive $k_\text{eff}^{(i+1)}$ only while $\gamma$ is not too negative. A diverging
iteration can violate both: under PARCS's rule with a nodal update after every outer iteration,
the hybrid solve of a small vacuum-bounded grid reaches $\gamma<0$ with
$1/k_\text{eff}^{(i+1)}\le0$ (milestone 1 plan §1.2). The rule for that case is ours. When
$1/k_\text{eff}^{(i+1)}$ is not positive or $k_\text{eff}^{(i+1)}$ not finite, the solve stops
after iteration $i+1$, not converged, with $k_\text{eff}^{(i)}$ and $\boldsymbol\phi^{(i)}$ kept
and $\delta_k=\infty$, and the run is reported invalid. Under §4.7 the positivity check gives
$\gamma>0$ and $1/k_s<1/k_\text{eff}$, so $1/k_\text{eff}^{(i+1)}>0$ and the stop is not reached
there. A converged result is unchanged.

### 4.5 Linear solver [PARCS]

(4.8) is non-symmetric. PARCS solves it with preconditioned BiCGSTAB, or GMRES as a more
robust alternative (PARCS §3.2.1–3.2.2). The preconditioner is BILU3D (PARCS §3.2.3–3.2.6):
block Gauss–Seidel between axial planes, justified by the weak axial coupling of
a mesh that is coarser axially than radially, with a blockwise incomplete LU factorization in
each plane whose 2×2 blocks couple the two groups exactly. One BiCGSTAB iteration per outer
iteration is usually enough (PARCS §10.1.7). The inner iteration stops when the residual has
dropped by the factor $\varepsilon_\text{erf}$ (PARCS Eq. (10.4), typical value 0.01) or after
$N_\text{in}$ iterations.

The converged solution does not depend on the linear solver or the preconditioner; BILU3D is a
performance item, not a physics item. The engine's first versions used a general incomplete LU
factorization with the same residual-based stopping rule; BiCGSTAB with BILU3D replaced it in
milestone 1 (sub-milestone PostM1.6-x1). The planes are factorized independently, so their
factorizations run in parallel; the substitutions sweep the planes in axial order.

### 4.6 Convergence of the steady state [PARCS]

All four must hold, checked on the first CMFD solution after a nodal update (PARCS §10.1.16,
Eq. (10.8)):

$$
\begin{aligned}
\delta_k&=\left|k_\text{eff}^{(i+1)}-k_\text{eff}^{(i)}\right|<\varepsilon_k, &
\delta_{L2}&=\frac{\lVert\boldsymbol\psi^{(i+1)}-\boldsymbol\psi^{(i)}\rVert_2}{\langle\boldsymbol\psi^{(i+1)},\boldsymbol\psi^{(i)}\rangle^{1/2}}<\varepsilon_{L2},\\
\delta_{L\infty}&=\max_m\left|\frac{\psi^{m,(i+1)}-\psi^{m,(i)}}{\psi^{m,(i+1)}}\right|<\varepsilon_{L\infty}, &
\delta_\text{Dop}&=\max_m\left|\frac{T_D^{m,(t+1)}-T_D^{m,(t)}}{T_D^{m,(t+1)}}\right|<\varepsilon_\text{Dop}.
\end{aligned}
\tag{4.10}
$$

PARCS's recommended values are $\varepsilon_k=5\times10^{-6}$,
$\varepsilon_{L2}=5\times10^{-5}$, $\varepsilon_{L\infty}=5\times10^{-4}$,
$\varepsilon_\text{Dop}=10^{-3}$. The $L_\infty$ test runs over fuel nodes only, since $\psi=0$
in reflector nodes. The fourth test is on the thermal-hydraulic update index `t`; §18.2 adds
tests on the coolant state and on the loop.

These are differences between successive iterates, not errors. Every reported result also
states the final residual $\lVert\mathbf M\boldsymbol\phi-\lambda\mathbf F\boldsymbol\phi\rVert_2/\lVert\lambda\mathbf F\boldsymbol\phi\rVert_2$ and the largest change of
$\hat D$ in the last nodal update.

### 4.7 Safeguarded Wielandt shift [DEPARTURE D6]

**Why.** With $k_s^{(i)}=k_\text{eff}^{(i)}+\delta k$ the shifted operator of (4.8) stays
positive only while $k_s^{(i)}$ exceeds the fundamental eigenvalue $k_0$. Started far below
$k_0$ with a small $\delta k$, the iteration can converge to a higher harmonic, a flux that
changes sign, and report it as converged (E1: large grid, finite differences, $\delta k=0.01$,
$k=1.1148782$ against $k_0=1.1815719$, 1116 non-positive flux entries; milestone 1 plan §3
1.9). The MPACT Theory Manual (CASL-U-2019-1874-001, §7.7.2) states the failure; PARCS §2.1
has no guard. The rule below places $k_s$ above a proven upper bound on $k_0$. It is the Noda
iteration (T. Noda, *Numer. Math.* 17, 382–386, 1971) relaxed by the margin $\delta k$.

**Bound.** Let $\mathbf G=\mathbf F\mathbf M^{-1}$; its non-zero eigenvalues are those of
$\mathbf M^{-1}\mathbf F$, so $k_0=\rho(\mathbf G)$. If $\mathbf M$ is a nonsingular M-matrix
(non-positive off-diagonal entries and $\mathbf M^{-1}\ge0$), $\mathbf G\ge0$ and $k_0$ has a
non-negative eigenvector (Perron; Birkhoff and Varga, *J. SIAM* 6, 1958). $\mathbf G$ is zero
outside the fission rows $R$ (the rows of $\mathbf F$ with a non-zero entry), so $k_0$ is the
spectral radius of its block on $R$. For any flux $\mathbf x$ let $\mathbf z=\mathbf M\mathbf x$,
split into $\mathbf z_R$ and the rest $\mathbf z_N$. The Collatz–Wielandt inequalities (Collatz,
*Math. Z.* 48, 1942; Wielandt, *Math. Z.* 52, 1950; for a matrix pair, Ma, Ding and Wei,
arXiv:2303.01327, Corollary 2.1) applied to $\mathbf u=\mathbf z_R>0$, with
$\mathbf G\mathbf u=\mathbf F\mathbf x-\mathbf F\mathbf M^{-1}\mathbf z_N$, give

$$
\min_{i\in R}\frac{(\mathbf F\mathbf x)_i-\lVert\mathbf z_N^+\rVert_\infty(\mathbf F\mathbf w)_i}{z_i}
\;\le\;k_0\;\le\;
\max_{i\in R}\frac{(\mathbf F\mathbf x)_i+\lVert\mathbf z_N^-\rVert_\infty(\mathbf F\mathbf w)_i}{z_i},
\tag{4.11}
$$

where $\mathbf z_N^\pm$ are the positive and negative parts of $\mathbf z_N$ and $\mathbf w$ is a
bound vector: $\mathbf w>0$ with $\mathbf M\mathbf w\ge\mathbf 1$. Then
$\mathbf M^{-1}\mathbf 1\le\mathbf w$, so $-\lVert\mathbf z_N^-\rVert_\infty\mathbf w\le
\mathbf M^{-1}\mathbf z_N\le\lVert\mathbf z_N^+\rVert_\infty\mathbf w$. A Z-matrix with such a
$\mathbf w$ is a nonsingular M-matrix, so the bound vector also completes the M-matrix test. It is
found once per matrix by solving $\mathbf M\mathbf w=\mathbf 1$ from the previous $\mathbf w$
until $\mathbf w>0$ and $\mathbf M\mathbf w>0$ (at most 20 solves of §4.5), then scaled to
$\min\mathbf M\mathbf w=1$. (4.11) is evaluated at the new flux $\mathbf x=\boldsymbol\phi^{(i+1)}$
of every outer iteration, with $k_\text{lo}^{(i)}$, $k_\text{hi}^{(i)}$ its two sides and
$k_\text{lo}\ge0$. It needs nothing from the inner solve: with an exact solve of (4.8)
$\mathbf z_N=\mathbf 0$, and (4.11) becomes the node ratio
$1/k^{m}=1/k_s+(1/k_\text{eff}-1/k_s)\,\psi^{m,(i)}/\psi^{m,(i+1)}$ of the Noda iteration; an
inner solve stopped by §4.5 leaves $\mathbf z_N\ne\mathbf 0$, and the correction terms keep the
bound. (Changed 2026-11-30 within milestone 1 plan §3 1.9. Previously (4.11) was the node ratio
itself and the bracket its running intersection since the last matrix change; the ratio is a
bound only for exact inner solves (Jia, Lin and Liu, arXiv:1309.3926, Lemma 3; C.-S. Liu,
arXiv:1504.02197, §2.2), and on E1 with one inner iteration the running upper bound stayed at
1.18154958, below $k_0=1.18157193$.) A fission row with $z_i\le0$ leaves the iteration without
a bracket ($k_\text{lo}=0$, $k_\text{hi}=\infty$).

**Shift.**

$$
k_s^{(i)}=\begin{cases}\infty, & \text{first outer iteration of a solve, or after a matrix change whose bracket is undefined},\\
\max\big(k_\text{hi}^{(i)},\,k_\text{eff}^{(i)}\big)+\delta k, & \text{otherwise.}\end{cases}
\tag{4.12}
$$

After a nodal update the matrix changes and $k_\text{hi}^{(i)}$ of the outer iteration just
finished belongs to the old one. (4.11) is then evaluated once more, at the same flux
$\boldsymbol\phi^{(i+1)}$ on the new matrix: with its bound vector when one is found, a proven
bracket; otherwise without the correction terms, $\min_{i\in R}$ and $\max_{i\in R}$ of
$(\mathbf F\mathbf x)_i/z_i$, an estimate (the node ratio needs a step on the same matrix, so
it is not available here). The first outer iteration after the update is shifted from that
bracket; it is unshifted only when the bracket is undefined. (Changed 2026-12-01 in milestone 1
plan §3 1.10; previously the first outer iteration after every matrix change was unshifted.
That step converges at the unshifted dominance ratio, about 0.94 on the large E1 grid against
0.35 shifted by 0.04, yet the convergence test of §4.6 runs on it, so its changes understated the
remaining error: BEAVRS with the hybrid kernel converged $3.5\times10^{-6}$ above a tightly
converged reference, against $0.9\times10^{-6}$ under the rule of §4.4.)

$k_s=\infty$ is (4.8) with $1/k_s=0$, the power iteration, whose bound needs no condition on
$k_s$. $\delta k$ is the input of §4.4 with its floor. Since $k_\text{hi}$ and
$k_\text{eff}$ both tend to $k_0$, the asymptotic convergence rate is PARCS's for the same
$\delta k$. $\delta k=0$ would be the Noda iteration itself, quadratically convergent (L.
Elsner, *Linear Algebra Appl.* 15, 235–242, 1976), but it leaves (4.8) near singular, which
inner iterations stopped early do not survive (MPACT Theory Manual §7.7.2.3).

$k_s$ above $k_0$ makes $\mathbf A^{-1}\ge0$, so the exact solution of (4.8) is positive.
Inner solves stopped by §4.5 can leave $k_\text{eff}$ above $k_\text{hi}$; the maximum in (4.12)
then keeps $k_s>k_\text{eff}$, so the right side of (4.8) stays positive. (Added 2026-11-30 at the
freeze of milestone 1 plan §3 1.9.) The PARCS rule $k_s=k_\text{eff}+\delta k$ of §4.4 stays
available as a setting for code-to-code comparison; under it the bracket is the node-ratio
estimate below and is not a bound, since $k_s$ can fall below $k_0$.

**Positivity.** Every $\boldsymbol\psi^{(i+1)}$ is checked positive at every fissile node before
it is used. A shifted step that fails is redone unshifted ($k_s=\infty$, $\mathbf A=\mathbf M$),
whose exact solution is positive for an M-matrix; if that one fails too, up to 20 further solves
continue from the current flux (positivity continuation), and the solve stops when they do not
restore positivity. (The unshifted redo added 2026-11-30 within 1.9.)

**Where the guarantee holds.** For finite differences the matrix of §4.3 is an M-matrix, so
(4.11) is a bound however early the inner solves stop, and it never changes, so the first outer
iteration of the solve is the only one unshifted by the first case of (4.12). Coupling
corrections leave the column sums of the volume-integrated matrix unchanged, since the current
leaving one node enters its neighbour; they break the M-matrix only by making an off-diagonal
entry positive, at a dominance-loss face (§6.2) or a boundary face with a negative coefficient.
Without the M-matrix (sign test failed, or no bound vector found) the bracket is an estimate,
not a bound: the uncorrected (4.11) right after a nodal update, the node-ratio estimate above
after every other outer iteration. A shift from an estimate is the rule of §4.4 with the
estimate in place of $k_\text{eff}$; no shift guarantees positivity on such a matrix, and the
positivity check above guards every step.

**Adjoint.** On the transposed system of §9.1, (4.11)–(4.12) apply with $\mathbf M^\mathsf T$
and $\mathbf F^\mathsf T$ in place of $\mathbf M$ and $\mathbf F$: the fission rows are those of
$\mathbf F^\mathsf T$ and the bound vector satisfies $\mathbf M^\mathsf T\mathbf w\ge\mathbf 1$.

**Fundamental-mode check.** After convergence every forward and adjoint flux in the domain
must be positive, since only the fundamental eigenvector is (Perron). For finite differences a
failure means a harmonic was found, and the result is invalid. For nodal kernels the converged
adjoint itself can be negative where coupling corrections break the sign pattern of the
matrix, which conventional CMFD cannot prevent (T. Oh and Y. Kim, *Front. Energy Res.* 10,
873731, 2022), so that failure carries its own reason.

**Adjoint in nodes without fission** (the Captain, 2026-12-28). A converged adjoint is valid when it is positive in every node with fission. Coupling corrections at the faces of
reflector nodes much wider than the diffusion length can make its thermal group negative there; it is still the exact adjoint of its operator, and what it weights with it is right,
but the single value in such a node has no meaning. These entries are counted and reported with the smallest value over the largest. The forward flux must be positive everywhere.

## 5. Two-node kernels

The two-node problem takes the node-average fluxes, the eigenvalue and the leakages of the
last CMFD solution as given and returns a higher-order estimate of the current at one
interface. It is solved for every interface, direction by direction (PARCS §4, introduction).

### 5.1 Transverse-integrated equation [PARCS]

Integrate the steady diffusion equation over the two directions transverse to u. Inside node
m, with $\xi=u/h$, $h=h_u^m$, the transverse-averaged flux
$\boldsymbol\phi(\xi)=(\phi_1,\phi_2)^T$ obeys (PARCS Eqs. (4.1)–(4.3), (4.82); Dem
Eq. (4.169)):

$$
-\frac{1}{h^2}\,\mathbf D\,\frac{d^2\boldsymbol\phi}{d\xi^2}+\mathbf A\,\boldsymbol\phi(\xi)=-\boldsymbol\ell(\xi),
\tag{5.1}
$$

$$
\mathbf D=\begin{pmatrix}D_1&0\\0&D_2\end{pmatrix},\qquad
\mathbf A=\begin{pmatrix}\Sigma_{r1}-\lambda\nu\Sigma_{f1}&-\lambda\nu\Sigma_{f2}\\-\Sigma_{12}&\Sigma_{r2}\end{pmatrix},
\tag{5.2}
$$

where $\boldsymbol\ell(\xi)$ is the transverse leakage: the leakage per unit volume through the
faces normal to the other two directions, as a function of position along u. The net current
along u is $\mathbf J(\xi)=-(1/h)\,\mathbf D\,d\boldsymbol\phi/d\xi$. (5.1) is exact within
diffusion theory (Grossman §4.1.3 reviews transverse integration and the analytic nodal
methods built on it). $\mathbf A$ is PARCS's $\mathbf A_\infty$ (Eq. (4.10) at zero buckling) and
its determinant vanishes when the node's

$$
k_\infty=\frac{\nu\Sigma_{f1}}{\Sigma_{r1}}+\frac{\Sigma_{12}}{\Sigma_{r1}}\frac{\nu\Sigma_{f2}}{\Sigma_{r2}}
\tag{5.3}
$$

equals $k_\text{eff}$ (PARCS Eqs. (4.13), (4.15)).

### 5.2 Transverse-leakage approximation [PARCS]

The only approximation of the transverse-integrated nodal methods is the shape of
$\boldsymbol\ell(\xi)$. It is taken quadratic (PARCS Eqs. (4.4)–(4.6), (4.90)):

$$
\boldsymbol\ell(\xi)=\bar{\boldsymbol\ell}+\boldsymbol\rho_1 f_1(\xi)+\boldsymbol\rho_2 f_2(\xi),\qquad
f_1=\xi,\quad f_2=3\xi^2-\tfrac14 .
\tag{5.4}
$$

$\bar{\boldsymbol\ell}^m=\sum_{u'\ne u}\mathbf L_{u'}^m$ is the node-average transverse leakage,
from (3.9) with the CMFD currents (4.1), (4.5). The coefficients make the quadratic reproduce
the average transverse leakages of the two neighbours along u, $\bar{\boldsymbol\ell}^-$ and
$\bar{\boldsymbol\ell}^+$, over their own widths $h^-$ and $h^+$. With $r_\pm=h^\pm/h$ and

$$
\mathbf d_\pm=\frac{2\left(\bar{\boldsymbol\ell}^\pm-\bar{\boldsymbol\ell}\right)}{1+r_\pm},
\tag{5.5}
$$

$$
\boldsymbol\rho_2=\frac{\mathbf d_++\mathbf d_-}{2\,(1+r_++r_-)},\qquad
\boldsymbol\rho_1=\frac{(1+2r_-)\,\mathbf d_+-(1+2r_+)\,\mathbf d_-}{2\,(1+r_++r_-)} .
\tag{5.6}
$$

(5.6) is algebraically PARCS Eqs. (4.91)–(4.93). On a uniform mesh it reduces to
$\boldsymbol\rho_1=\tfrac12(\bar{\boldsymbol\ell}^+-\bar{\boldsymbol\ell}^-)$,
$\boldsymbol\rho_2=\tfrac16(\bar{\boldsymbol\ell}^++\bar{\boldsymbol\ell}^--2\bar{\boldsymbol\ell})$.

**Missing neighbour.** The PARCS manual does not say what replaces a neighbour that does not
exist. This manual uses [OURS, O7]:

- reflective face: a mirror image, $\bar{\boldsymbol\ell}^\pm=\bar{\boldsymbol\ell}$, $r_\pm=1$;
- any other external face: a ghost node of the same width with zero leakage,
  $\bar{\boldsymbol\ell}^\pm=\mathbf 0$, $r_\pm=1$.

A flat-leakage option ($\boldsymbol\rho_1=\boldsymbol\rho_2=\mathbf 0$) is kept for testing: with
it the kernels are exact in 1D and the size of the quadratic correction can be measured.

SIMULATE-5 takes the leakage shape from its 2D submesh solution instead (S5 §2.3, item 3).
That needs the submesh machinery and its data; it is not adopted (§20.1).

### 5.3 Node response: the common form of both kernels

For a given node, direction, $\bar{\boldsymbol\phi}$, $\lambda$ and leakage coefficients, both
kernels reduce the 1D solution to two free numbers per node, the odd coefficients
$\mathbf x\in\mathbb R^2$. The even part is fixed by the node itself. Flux and current at the
two faces are then affine in $\mathbf x$:

$$
\boldsymbol\phi(\pm\tfrac12)=\mathbf p^\pm+\mathbf P^\pm\mathbf x,\qquad
\mathbf J(\pm\tfrac12)=\mathbf j^\pm+\mathbf Q^\pm\mathbf x .
\tag{5.7}
$$

A kernel is a rule that produces the eight objects
$(\mathbf p^\pm,\mathbf P^\pm,\mathbf j^\pm,\mathbf Q^\pm)$ for one node. The two-node and
one-node solves of §5.6 and §5.7 use only (5.7), so the two nodes of an interface may use
different kernels. PARCS chooses the kernel node by node in the same way (PARCS §10.1.10).

### 5.4 Nodal expansion method (NEM) [PARCS]

PARCS §4.2. The flux is a quartic polynomial around the node average:

$$
\boldsymbol\phi(\xi)=\bar{\boldsymbol\phi}+\sum_{n=1}^{4}\mathbf a_n f_n(\xi),\qquad
f_3=\xi^3-\tfrac14\xi,\quad f_4=\xi^4-\tfrac{3}{10}\xi^2+\tfrac{1}{80},
\tag{5.8}
$$

with $f_1$, $f_2$ of (5.4). Each $f_n$ has zero node average; $f_3$ and $f_4$ vanish at
both faces (PARCS Eqs. (4.85)–(4.87)). The face values and derivatives that are needed are

| | $f_1$ | $f_2$ | $f_3$ | $f_4$ |
|---|---|---|---|---|
| $f_n(\pm\tfrac12)$ | $\pm\tfrac12$ | $\tfrac12$ | 0 | 0 |
| $f_n'(\pm\tfrac12)$ | 1 | $\pm3$ | $\tfrac12$ | $\pm\tfrac15$ |

so that (PARCS Eq. (4.94))

$$
\boldsymbol\phi(\pm\tfrac12)=\bar{\boldsymbol\phi}\pm\tfrac12\mathbf a_1+\tfrac12\mathbf a_2,\qquad
\mathbf J(\pm\tfrac12)=-\frac{1}{h}\mathbf D\left(\mathbf a_1\pm3\mathbf a_2+\tfrac12\mathbf a_3\pm\tfrac15\mathbf a_4\right).
\tag{5.9}
$$

Weighting (5.1) with 1, $f_1$ and $f_2$ (moment weighting; Appendix A gives the integrals)
yields the nodal balance and the two moment equations (PARCS Eqs. (4.95)–(4.97)):

$$
\frac{1}{h^2}\mathbf D\left(6\mathbf a_2+\tfrac25\mathbf a_4\right)=\mathbf A\bar{\boldsymbol\phi}+\bar{\boldsymbol\ell},
\tag{5.10}
$$

$$
\left(\frac{60}{h^2}\mathbf D+\mathbf A\right)\mathbf a_3-10\,\mathbf A\,\mathbf a_1=10\,\boldsymbol\rho_1,
\tag{5.11}
$$

$$
\left(\frac{140}{h^2}\mathbf D+\mathbf A\right)\mathbf a_4-35\,\mathbf A\,\mathbf a_2=35\,\boldsymbol\rho_2 .
\tag{5.12}
$$

**Even coefficients.** (5.10) and (5.12) involve only this node. Eliminating $\mathbf a_2$:

$$
\left(\frac{140}{h^2}\mathbf D+\frac{10}{3}\mathbf A\right)\mathbf a_4
=35\,\boldsymbol\rho_2+\frac{35}{6}h^2\,\mathbf A\mathbf D^{-1}\left(\mathbf A\bar{\boldsymbol\phi}+\bar{\boldsymbol\ell}\right),\qquad
\mathbf a_2=\frac{h^2}{6}\mathbf D^{-1}\left(\mathbf A\bar{\boldsymbol\phi}+\bar{\boldsymbol\ell}\right)-\frac{1}{15}\mathbf a_4 .
\tag{5.13}
$$

**Odd coefficients.** (5.11) gives $\mathbf a_3$ in terms of $\mathbf a_1$:

$$
\mathbf a_3=\mathbf T\mathbf a_1+\mathbf t,\qquad
\mathbf T=10\left(\frac{60}{h^2}\mathbf D+\mathbf A\right)^{-1}\mathbf A,\quad
\mathbf t=10\left(\frac{60}{h^2}\mathbf D+\mathbf A\right)^{-1}\boldsymbol\rho_1 .
\tag{5.14}
$$

**Node response.** With $\mathbf x=\mathbf a_1$, (5.9) and (5.14) give

$$
\begin{aligned}
\mathbf p^\pm&=\bar{\boldsymbol\phi}+\tfrac12\mathbf a_2, &\mathbf P^\pm&=\pm\tfrac12\mathbf I,\\
\mathbf j^\pm&=-\frac1h\mathbf D\left(\pm3\mathbf a_2+\tfrac12\mathbf t\pm\tfrac15\mathbf a_4\right), &
\mathbf Q^\pm&=-\frac1h\mathbf D\left(\mathbf I+\tfrac12\mathbf T\right).
\end{aligned}
\tag{5.15}
$$

NEM has no singularity at $k_\infty=k_\text{eff}$: the matrices inverted in (5.13) and (5.14)
are dominated by the $\mathbf D/h^2$ terms.

### 5.5 Analytic nodal method (ANM) [PARCS]

PARCS §4.1.1. (5.1) is solved exactly for the quadratic right-hand side (5.4).

**Particular solution** (PARCS Eqs. (4.31)–(4.39)), valid when $\det\mathbf A\ne0$:

$$
\boldsymbol\phi^P(\xi)=\mathbf c_0+\mathbf c_1 f_1(\xi)+\mathbf c_2 f_2(\xi),\qquad
\mathbf c_1=-\mathbf A^{-1}\boldsymbol\rho_1,\quad
\mathbf c_2=-\mathbf A^{-1}\boldsymbol\rho_2,\quad
\mathbf c_0=-\mathbf A^{-1}\left(\bar{\boldsymbol\ell}-\frac{6}{h^2}\mathbf D\mathbf c_2\right).
\tag{5.16}
$$

**Homogeneous solution** (PARCS Eqs. (4.7)–(4.30)). Solutions of
$\mathbf D\boldsymbol\phi''=h^2\mathbf A\boldsymbol\phi$ are built from the eigenpairs of
$\mathbf D^{-1}\mathbf A$:

$$
\mathbf D^{-1}\mathbf A\,\mathbf s_i=-B_i^2\,\mathbf s_i,\qquad i=0,1 .
\tag{5.17}
$$

The two bucklings are the roots of $\det(\mathbf A+B^2\mathbf D)=0$ (PARCS Eqs. (4.11)–(4.21)):

$$
B^2_{0,1}=-b\pm\sqrt{b^2-c},\qquad
b=\frac12\left(\frac{\Sigma_{r1}-\lambda\nu\Sigma_{f1}}{D_1}+\frac{\Sigma_{r2}}{D_2}\right),\quad
c=\left(1-\lambda k_\infty\right)\frac{\Sigma_{r1}\Sigma_{r2}}{D_1D_2}.
\tag{5.18}
$$

Both roots are real (PARCS Eq. (4.18)). The harmonic root $B_1^2$ (minus sign) is always
negative. The fundamental root $B_0^2$ (plus sign) has the sign of $k_\infty-k_\text{eff}$
(PARCS Eq. (4.22)). The eigenvectors are the fast-to-thermal ratios of the two modes (PARCS
Eqs. (4.28)–(4.29)):

$$
\mathbf s_i=\begin{pmatrix}r_i\\1\end{pmatrix},\qquad r_i=\frac{D_2B_i^2+\Sigma_{r2}}{\Sigma_{12}} .
\tag{5.19}
$$

In a node with $\Sigma_{12}=0$ the groups decouple; (5.17) is then solved directly and the
ratio form (5.19) is not used. With $\kappa_i=\sqrt{|B_i^2|}$ and $w_i=\kappa_ih/2$, the even
and odd basis functions of mode i, as functions of $u=h\xi$, and their values at the face
$u=h/2$ are

| | $B_i^2>0$ | $B_i^2<0$ |
|---|---|---|
| even $c_i(u)$ | $\cos\kappa_iu$ | $\cosh\kappa_iu$ |
| odd $s_i(u)$ | $\sin\kappa_iu$ | $\sinh\kappa_iu$ |
| $c_i'(h/2)$ | $-\kappa_i\sin w_i$ | $\kappa_i\sinh w_i$ |
| $s_i'(h/2)$ | $\kappa_i\cos w_i$ | $\kappa_i\cosh w_i$ |
| node average of $c_i$ | $\sin w_i/w_i$ | $\sinh w_i/w_i$ |

(PARCS Eqs. (4.24)–(4.25), (4.42), (4.51)–(4.52)). The general solution is (PARCS Eq. (4.40))

$$
\boldsymbol\phi(u)=\sum_{i=0}^{1}\mathbf s_i\left[e_i\,c_i(u)+x_i\,s_i(u)\right]+\boldsymbol\phi^P(u/h).
\tag{5.20}
$$

**Even coefficients** from the node-average constraint (PARCS Eqs. (4.41)–(4.45)). The odd
functions and $f_1$, $f_2$ average to zero, so

$$
\sum_{i}\mathbf s_i\,\bar c_i\,e_i=\bar{\boldsymbol\phi}-\mathbf c_0,
\tag{5.21}
$$

a 2×2 system for $(e_0,e_1)$ in each node, with $\bar c_i$ the node average of $c_i$.

**Node response.** With $\mathbf x=(x_0,x_1)^T$, $\mathbf S=(\mathbf s_0\ \mathbf s_1)$ and
diagonal matrices of the face values:

$$
\begin{aligned}
\mathbf p^\pm&=\mathbf S\,\mathrm{diag}\!\left(c_i(\tfrac h2)\right)\mathbf e+\mathbf c_0\pm\tfrac12\mathbf c_1+\tfrac12\mathbf c_2, &
\mathbf P^\pm&=\pm\,\mathbf S\,\mathrm{diag}\!\left(s_i(\tfrac h2)\right),\\
\mathbf j^\pm&=-\mathbf D\left[\pm\,\mathbf S\,\mathrm{diag}\!\left(c_i'(\tfrac h2)\right)\mathbf e+\frac1h\left(\mathbf c_1\pm3\mathbf c_2\right)\right], &
\mathbf Q^\pm&=-\mathbf D\,\mathbf S\,\mathrm{diag}\!\left(s_i'(\tfrac h2)\right).
\end{aligned}
\tag{5.22}
$$

The signs use the parity of the basis: $c_i$ and $s_i'$ are even, $s_i$ and $c_i'$ odd (PARCS
Eqs. (4.48)–(4.56)).

**Implementation notes.**

- $\sin w/w$ and $\sinh w/w$ need their series near $w=0$.
- The hyperbolic functions of the harmonic mode grow like $e^{w_1}$ with $w_1$ of order 4 to
  6 for assembly-size nodes. Divide $c_1$ and $s_1$ by $\cosh w_1$ and absorb the factor
  in $e_1$, $x_1$; the response (5.22) is unchanged and its entries stay of order one.
- Without transverse leakage ANM is exact in 1D. §19.1 uses this as a test of (5.16)–(5.22).

### 5.6 Two-node solve with discontinuity factors [PARCS]

At the interface the net current is continuous and the heterogeneous surface flux is
continuous. The homogeneous flux of each node is multiplied by that node's discontinuity
factor on that face (PARCS Eqs. (4.46)–(4.47), (4.98)–(4.99); Dem Eq. (3.584)). With
$\mathbf f=\mathrm{diag}(f_1,f_2)$ (a reflector's may be the full matrix of (5.29)), the `+` face of the left node meeting the `−` face of
the right node:

$$
\begin{pmatrix}\mathbf Q^{+}_l&-\mathbf Q^{-}_r\\[2pt]\mathbf f_l^{+}\mathbf P^{+}_l&-\mathbf f_r^{-}\mathbf P^{-}_r\end{pmatrix}
\begin{pmatrix}\mathbf x_l\\\mathbf x_r\end{pmatrix}
=\begin{pmatrix}\mathbf j^{-}_r-\mathbf j^{+}_l\\[2pt]\mathbf f_r^{-}\mathbf p^{-}_r-\mathbf f_l^{+}\mathbf p^{+}_l\end{pmatrix},
\tag{5.23}
$$

a 4×4 system solved directly. Then

$$
\mathbf J^\text{nodal}=\mathbf j^{+}_l+\mathbf Q^{+}_l\mathbf x_l ,
\tag{5.24}
$$

and (4.3) gives $\hat D_1$, $\hat D_2$ for that interface. No continuity condition is imposed
on the outer faces of the two nodes; the two-node problem is deliberately decoupled from the
rest of the core and the CMFD system provides the global coupling (PARCS §4.2).

### 5.7 One-node problem at an external boundary [PARCS]

PARCS §4.1.1, "Incorporation of Boundary Conditions", Eqs. (4.61)–(4.65). At an external
face with albedo $\alpha_b$ (§4.2) and outward-normal sign $s=+1$ for a `+` face, $s=-1$ for
a `−` face, the condition $s\,\mathbf J=\boldsymbol\alpha_b\,\mathbf f\boldsymbol\phi$ at the
face gives the 2×2 system

$$
\left(s\,\mathbf Q^{\pm}-\boldsymbol\alpha_b\mathbf f^\pm\mathbf P^{\pm}\right)\mathbf x
=\boldsymbol\alpha_b\mathbf f^\pm\mathbf p^{\pm}-s\,\mathbf j^{\pm},
\tag{5.25}
$$

with $\boldsymbol\alpha_b$ diagonal (or a full 2×2 albedo matrix when a reflector is
represented by albedos). The boundary current is $\mathbf J=\mathbf j^\pm+\mathbf Q^\pm\mathbf x$
and, from (4.5),

$$
\hat D_g^{\,b}=\tilde D_g^{\,b}-\frac{J_g}{\bar\phi_g}\ \ (\text{face }u+),\qquad
\hat D_g^{\,b}=-\frac{J_g}{\bar\phi_g}-\tilde D_g^{\,b}\ \ (\text{face }u-).
\tag{5.26}
$$

### 5.8 Kernel selection: the ANM/NEM hybrid [PARCS]

ANM's particular solution (5.16) does not exist when $\det\mathbf A=0$ and is ill-conditioned
nearby. PARCS switches such nodes to NEM (PARCS §4.1.2 and §10.1.10, Eq. (10.6)):

$$
\text{use NEM in node } m\ \text{ if }\ \left|1-\frac{k_\infty^m}{k_\text{eff}}\right|<\varepsilon_k,\ \text{ otherwise ANM}.
\tag{5.27}
$$

$\varepsilon_k>1$ makes every node NEM; $\varepsilon_k=0$ makes every node ANM.
$\varepsilon_k$ is an input. The PARCS manual leaves its value to its Reference [16], which is
not in `Resources/`; §19.1 used 0.01 [O8]. $k_\infty$ and $k_\text{eff}$ both change during the
iteration, so a node may change kernel between nodal updates.

**Settling the choice [OURS, 2026-12-28].** The two kernels give slightly different
$k_\text{eff}$, up to about 1 pcm in the BEAVRS core. In a node within that distance of the limit
each update can therefore move $k_\text{eff}$ across it and reverse the choice, without end: two
BEAVRS problems with nodes $4\times10^{-7}$ and less from the limit stalled at
$\hat D$ changes of $4\times10^{-4}$ and $1\times10^{-4}$. A node that (5.27) puts on NEM for the third
time in one eigenvalue solve therefore keeps NEM until the solve ends. Entries are counted whatever
causes them: the iteration of $k_\text{eff}$, feedback, poisons or a boron step. Two are free, so that a
passing value of the first iterations fixes nothing; a solve in which no node enters NEM
three times follows PARCS exactly. NEM and not ANM, because it is well conditioned on both sides.

In a time step $k_\text{eff}$ and the cross sections stand still, and with them the choice. A transient
starts from the kernels of its steady state: a node kept on NEM there keeps it, or the first nodal
update would change its kernel and move the power although nothing had changed (§18.6); every other
node follows (5.27).
(This text said until 2026-12-28 that the change of kernel is harmless.)

### 5.9 What the discontinuity factors are [PARCS, S5]

A node is homogenized; the real assembly is not. Flux-volume weighted cross sections preserve
reaction rates for the flux they were weighted with, but the homogeneous diffusion solution
with those cross sections does not reproduce the heterogeneous surface fluxes and so cannot
reproduce the leakage. Generalized equivalence theory restores the degree of freedom by
letting the homogeneous flux be discontinuous at node faces (Dem §3.9, Eqs. (3.574)–(3.584);
Marguet §14.5.5):

$$
f_{g,u\pm}=\frac{\phi^\text{het}_{g}\ \text{averaged over the face}}{\phi^\text{hom}_{g}\ \text{at the face}} .
\tag{5.28}
$$

Both reference codes take assembly discontinuity factors from single-assembly lattice
calculations with zero net current on the boundary, where the homogeneous flux is flat and
$f=\phi^\text{het}_\text{face}/\bar\phi^\text{het}$ (PARCS §9.2; S5 §2.3). The same
calculation gives the cross sections and the form functions of §13. Reflector nodes get their
cross sections and discontinuity factors from a fuel-plus-reflector calculation (NUREG §2.2.4).

**Factor matrix of a reflector node [OURS].** A factor per group taken beside one fuel does not
hold beside another: the thermal surface flux depends on the fast flux that slows down in the
reflector as well. A matrix keeps both (after the matrix discontinuity factors of Machach and
Hébert, Eq. (7), who take the full matrix in one dimension):

$$
\begin{pmatrix}\phi_1^{*}\\\phi_2^{*}\end{pmatrix}
=\begin{pmatrix}F_{11}&0\\F_{21}&F_{22}\end{pmatrix}
\begin{pmatrix}\phi_1\\\phi_2\end{pmatrix}\quad\text{at the face},
\tag{5.29}
$$

$\phi^{*}$ the heterogeneous surface flux that is continuous. $F_{12}=0$: thermal neutrons do not
feed the fast surface flux, since effective down-scatter already holds the up-scatter. $\mathbf F$
stands in (5.23) and (5.25) where $\mathbf f$ does; for fuel it is $\mathrm{diag}(f_1,f_2)$. Runs
of the same reflector beside two fuels fix it. For each the homogeneous flux at the fuel face is
the one-dimensional two-group solution across the reflector node with the tallied current at the
fuel face and no incoming current at the outer face, so the domain's outer face must be `vacuum`:
what truly lies beyond is contained in $\mathbf F$. The matrix reproduces the tallied current and
surface flux beside both fuels by construction; a third fuel tests it (DM1 plan §6 DM1.6). It
corrects the reflector's side only: errors of the fuel's diffusion solution at the interface stay.
In a partly rodded node $F_{21}$ is mixed as a thermal factor (§8.2).

The present library comes from full-core Monte Carlo tallies and holds no discontinuity
factors. §19.3 and decision O1 deal with this. Until they exist the code runs with $f=1$,
which is a homogenization error, not a solver error, and has to be reported as such.

## 6. Nonlinear iteration and steady-state searches

### 6.1 Algorithm [PARCS]

PARCS §10.1, Figure 10.1. Without feedback:

1. Initialize: $k_\text{eff}=1$, $\hat D=0$, a flat or cosine flux (PARCS §10.1.1).
2. Compute $\tilde D$ from (4.2), (4.4). Assemble $\mathbf M$, $\mathbf F$ (§4.3).
3. Outer iteration (4.8)–(4.9), each with a few inner iterations (§4.5).
4. Every $N_\text{upd}$ outer iterations, and once more when the tests (4.10) are met, do a
   **nodal update**:
   1. compute all face currents from (4.1), (4.5) and the directional leakages (3.9);
   2. for each direction u: transverse-leakage coefficients (5.4)–(5.6) for every node; node
      responses by the kernel chosen with (5.27); the two-node solve (5.23) on every interior
      interface and the one-node solve (5.25) on every non-reflective boundary face; new
      $\hat D$ from (4.3), (5.26);
   3. reassemble $\mathbf M$ and rebuild the preconditioner.
5. Stop when (4.10) holds on the first CMFD solution after a nodal update.

All three directions of step 4.2 use the currents of step 4.1, so the result does not depend
on the order of the directions or of the interfaces. Step 4.2 is the natural unit of
parallelism.

With feedback, the thermal-hydraulic update, the equilibrium xenon update and the critical
boron update happen at the same points as the nodal update (PARCS §10.1.9–10.1.15). §18.2
gives the full coupled loop.

### 6.2 Safeguards [OURS]

The PARCS manual lists none. These do not change a converged solution:

- (4.3) divides by $\bar\phi^r+\bar\phi^l$. If the sum is not positive the update of that
  face is skipped and the event is counted and reported.
- An optional under-relaxation $\hat D\leftarrow\omega_D\hat D^\text{new}+(1-\omega_D)\hat D^\text{old}$,
  off by default ($\omega_D=1$).
- The number of faces with $|\hat D_g|>\tilde D_g$ is reported after each nodal update. Such
  faces remove the diagonal dominance of $\mathbf M$ and are the usual precursor of a
  diverging iteration. $\hat D$ is **not** clipped: clipping changes the converged answer.

### 6.3 Critical boron search [PARCS]

PARCS §9.1, Eq. (9.1) and §10.1.11. The boron concentration that makes
$k_\text{eff}=k_\text{target}$ (default 1) is found by a secant step on the two most recent
pairs of boron concentration and eigenvalue:

$$
C_B^\text{new}=C_B^{(2)}+\frac{k_\text{target}-k_\text{eff}^{(2)}}{k_\text{eff}^{(1)}-k_\text{eff}^{(2)}}\left(C_B^{(1)}-C_B^{(2)}\right).
\tag{6.1}
$$

The eigenvalues are the partially converged ones available at each nodal or thermal-hydraulic
update; the search is synchronized with those updates and adds no outer iterations of its own.
The boron concentration is uniform in the core at steady state.

Details the PARCS manual leaves open [OURS], frozen at milestone 2 sub-milestone 2.6
(2026-12-17; the text before said only: a second start point moved by a worth estimate, a step
limit, a clamped result an error, and the two added tests):

- **Unknown and range.** One boron concentration $C_B$, the same at every node. The search
  range is $[C_\text{lo},C_\text{hi}]$: $C_\text{lo}$ the largest first point and
  $C_\text{hi}$ the smallest last point of the boron axes of the composition sets the input
  compositions bind (a set without a boron axis does not depend on boron and does not
  restrict). No such axis, or $C_\text{lo}>C_\text{hi}$, is an input error. The start
  $C_B^{(0)}$ is the stated boron and must lie in the range.
- **Steps.** The search steps at the update points of §6.1, with every kernel, finite
  differences included. At step $n=1,2,\dots$ the boron in effect is $C_B^{(n-1)}$ and the
  eigenvalue of the current outer iteration is $k_n$; the pair $(C_B^{(n-1)},k_n)$ is
  recorded. The slope is $s=-w$ at $n=1$, with $w>0$ the input **boron worth estimate** (the
  decrease of $k_\text{eff}$ per ppm); at $n\ge 2$ it is the secant of the two latest pairs,
  $s=(k_n-k_{n-1})/(C_B^{(n-1)}-C_B^{(n-2)})$, used when it is finite and negative, else
  $-w$. The step $\Delta C=(k_\text{target}-k_n)/s$, which is (6.1) when the secant is used,
  is limited to $|\Delta C|\le\Delta C_\text{max}$ (the input **boron step limit**), and
  $C_B^{(n)}$ is $C_B^{(n-1)}+\Delta C$ clamped to the range.
- **Boron test.** A step passes when $|k_n-k_\text{target}|<\varepsilon_k$,
  $|C_B^{(n)}-C_B^{(n-1)}|<\varepsilon_B$ and the range clamp did not act; $\varepsilon_k$ is
  the eigenvalue tolerance of (4.10). With the search active, (4.10) ends the solve only at the
  outer iteration directly after an update whose step passed and, in a coupled steady state,
  whose coupled pass met the field test of §18.2 step 4.
- **Range-end stop.** When $C_B^{(n-1)}$ is a range end, the unclamped $C_B^{(n)}$ lies beyond
  that same end, the tests (4.10) held at the outer iteration of step $n$ and, in a coupled
  steady state, the coupled pass of this update met the field test, the critical boron lies
  outside the library's range: the solve stops not converged at that end.
- **Node states.** In a coupled steady state the step is item 5 of §18.2 step 3: the boron of
  every node, which (15.14) makes the inlet boron, becomes $C_B^{(n)}$. Without feedback the search
  sets the boron of every stated node state and keeps their other fields; each update runs the
  nodal update when a nodal kernel is chosen, then the step, then the cross sections and
  $\tilde D$ at the new boron with $\hat D$ kept, and reassembles.

### 6.4 Other steady-state searches [OURS]

The same secant logic serves a critical rod-bank position (the unknown is the bank
position, §8). Only one search variable is active at a time.

## 7. Cross-section model

### 7.1 State variables [PARCS]

The few-group data of a node depend on its composition and on the local state. PARCS uses
five instantaneous variables: control-rod insertion, fuel temperature, moderator temperature,
moderator density and boron concentration (PARCS §9.2; Dem §3.9, Eq. (3.585) and §6.2). The
history variables of PARCS and SIMULATE-5 (burnup, spectral history) are out of scope with
depletion.

| Variable | Symbol | Comes from |
|---|---|---|
| Doppler temperature | $T_D$ | Fuel rod model, §14.6 |
| Moderator density | $\rho_m$ | Channel model, §15.6 |
| Moderator temperature | $T_m$ | Channel model, §15.6 |
| Boron concentration | $C_B$ | Boron transport, §15.7, or the critical search §6.3 |
| Rodded fraction | $\zeta$ | Rod positions, §8 |
| Xenon and samarium densities | $N_\text{Xe}$, $N_\text{Sm}$ | §10 |

Every node refers to one **composition**: the unit for which the library holds a table. In a
library made the way PARCS and SIMULATE-5 make theirs, a composition is an assembly type in an
axial zone, in its unrodded and rodded variants, plus the reflector types. In the present
library every node is its own composition (§19.3).

### 7.2 Table interpolation [PARCS, DEPARTURE D2]

PARCS's original model is a first-order expansion around a reference state, linear in
$\sqrt{T_f}$, $T_m$ and $C_B$ and quadratic in $\rho_m$ (PARCS Eq. (9.2)). Its current model
takes the derivatives by finite differences between the branch states of the PMAXS file
(PARCS §9.2), which is a piecewise-linear table. This manual uses the table form directly.

The library gives each quantity $X$ of a composition on a tensor-product grid of the
interpolation coordinates

$$
\mathbf s=\left(\sqrt{T_D},\ \rho_m,\ T_m,\ C_B\right),
\tag{7.1}
$$

restricted to the axes the composition set has; an axis the set lacks is not interpolated and
never clamps. (Changed 2026-11-19 to match the milestone 1 plan §1.3; was
$\mathbf s=(\sqrt{T_D},\rho_m,C_B)$ with three axes.)

Between grid points $X$ is multilinear over the $n$ axes of the set:

$$
X(\mathbf s)=\sum_{c\in\text{corners}}\Big[\prod_{a=1}^{n}w_a^{c}\Big]X_c,\qquad
w_a^{c}=\begin{cases}1-t_a&\text{lower corner}\\t_a&\text{upper corner}\end{cases},\quad
t_a=\frac{s_a-s_a^\text{lo}}{s_a^\text{hi}-s_a^\text{lo}} .
\tag{7.2}
$$

$\sqrt{T_D}$ is the coordinate because resonance absorption is close to linear in it (PARCS
Eq. (9.2); Marguet ch. 6). Interpolated: $1/(3D_g)$, $\Sigma_{ag}$, $\Sigma_{12}$,
$\nu\Sigma_{fg}$, $\Sigma_{fg}$, $\kappa\Sigma_{fg}$, $1/v_g$, $\beta_k$, the discontinuity
factors, the microscopic xenon and samarium data and the form functions. $D_g$ is recovered
from the interpolated $1/(3D_g)$, the transport cross section, because that is the quantity
additive in the material.

A state outside the grid is clamped to the nearest edge and counted. The counts per axis are
part of every result; a run whose converged state is clamped is not a valid result. The code
never extrapolates silently.

The difference from PARCS's Eq. (9.2) is the quadratic density term, replaced by more density
points. D2 in §20 records this. **Approved 2026-11-16.** The number of points on each axis
is fixed in the generation plan of O1. If the full tensor grid is too expensive in OpenMC
runs, the fallbacks are a coarser grid set by a sensitivity check, then the derivative form
of PARCS Eq. (9.2); the library format serves both.

### 7.3 The moderator axis of the present library [OURS]

`generate_models.py` builds the moderator states on the 15.5 MPa isobar: each state is a
temperature with the IAPWS density at that temperature. $T_m$ and $\rho_m$ are therefore one
axis, not two. The table is entered with $\rho_m$, the variable with the larger reactivity
effect, and the spectral effect of $T_m$ rides along with it. This is exact on the isobar and
approximate whenever the pressure or the boron content moves the density at a given
temperature. Separating the two effects needs branch states off the isobar (data item L5).

The last grid point (645 K, 77 kg m⁻³) is superheated steam; the point before it (617.9 K,
595 kg m⁻³) is close to saturated liquid. Linear interpolation across that interval stands in
for all two-phase mixture densities. It is a guard against leaving the table, not a voided-core
model.

### 7.4 Assembling the cross sections of a node [PARCS]

In this order (PARCS §9.2, Eqs. (9.2)–(9.4); §9.6, Eq. (9.31); §10.1.2):

1. Interpolate the unrodded composition at the node's $(T_D,\rho_m,T_m,C_B)$ with (7.2).
2. If $\zeta>0$, interpolate the rodded composition the same way and mix with (8.2).
3. Correct for the neighbours with (7.6), when the library holds the data (§7.6).
4. Add xenon and samarium absorption with (10.9).
5. Form $\Sigma_{r1}=\Sigma_{a1}+\Sigma_{12}$, $\Sigma_{r2}=\Sigma_{a2}$, $D_g$, and recompute
   $\tilde D$ of every face of the node from (4.2), (4.4).

### 7.5 Kinetics data [PARCS]

$\beta_k$, $\lambda_k$ and $1/v_g$ come from the library per composition (PARCS §9.2 lists
them among the PMAXS data). The engine carries eight delayed groups.

**Present library.** The eight decay constants are the fixed half-life set of the
eight-group model, the same for every fissioning nuclide (Spriggs): half-lives 55.6, 24.5,
16.3, 5.21, 2.37, 1.04, 0.424 and 0.195 s. The library reproduces these in every fuel node.
Only the abundances $\beta_k$ depend on composition and state. Its fuel-node average at 900 K
fuel, 585 K moderator, rods out is $\beta=0.00740$. (Both statements are data-derived from
`beavrs_kinetics_library.hdf5`, restricted to nodes with $\nu\Sigma_f>0$.)

**Lattice libraries (ENDF/B-VII.1; B8, DM1.3).** ENDF/B-VII.1 gives six delayed groups,
with decay constants that differ between the fissioning nuclides. The lattice calculation
condenses them per run: $\lambda_k$ is the delayed-neutron-weighted mean decay constant of
group k over the nuclides that fission, so it varies slightly between compositions and
states. Groups 7 and 8 are written with $\beta_k=\beta_{\text{eff},k}=\lambda_k=0$ (contract
§7.5, §8). Such a group carries no precursors: $C_k=0$ at the steady state and in every step,
and (11.4)–(11.6) skip it, since $\beta_k/\lambda_k$ would be 0/0 [OURS]. In the development
library (17,280 entries, 1e6 active histories) the
six decay constants span 0.01335–0.01341, 0.03225–0.03265, 0.1210–0.1218, 0.3048–0.3124,
0.8577–0.8820 and 2.881–2.964 s⁻¹ (data-derived).

The library's $\beta_k$ are physical fractions: delayed production over total production,
weighted with the forward flux. Lattice libraries also store $\beta_{\text{eff},k}$ from
iterated fission probability. §9.3 explains why that matters.

### 7.6 Neighbour correction [OURS, DEPARTURE D7]

The data of a lattice calculation hold for an assembly among its like: nothing leaks and the flux is even. In a core neither is so. The neutrons that leak from an
assembly are mostly fast ones that have not slowed down, so that its two-group cross sections change with the leakage; and an assembly whose absorbers stand on one side
absorbs more when the flux rises towards that side. SIMULATE-5 recomputes the cross sections in the core on a submesh; PARCS has no such step in its manual.
Here the change is linear in the node's own state (Dall'Osso, J. Nucl. Eng. 6 (2025) 14, Eq. (11), for the leakage; the second term is [OURS]). For
$x\in\{\Sigma_{a1},\Sigma_{a2},\Sigma_{12},\nu\Sigma_{f1},\nu\Sigma_{f2}\}$ of a composition:

$$
x=x^\text{lat}\left[1+\sum_{g=1}^{2}a_{x,g}\,\ell_g+\sum_{u\in\{x,y\}}c_{x,u}\,s_{u,g(x)}\right],\qquad
\ell_g=\frac{L_g}{\phi_g},\qquad s_{u,g}=\frac{\phi_g(u^+)-\phi_g(u^-)}{\bar\phi_g} .
\tag{7.6}
$$

$L_g$ is the net leakage of the assembly's node per volume, all six faces; $s_{u,g}$ the relative rise of the homogeneous flux across it; g(x) the group of the cross section (fast for
$\Sigma_{12}$). $a$ (cm) and $c$ are library data (`leakage_coefficient`, `flux_slope_coefficient`), so that a rodded composition has its own. $\kappa\Sigma_{fg}$ and $\Sigma_{fg}$ change in
the proportion of $\nu\Sigma_{fg}$; diffusion coefficients, discontinuity factors, $1/v$, $\beta_k$ and poison data do not.

- **Leakage** from the node's own balance, with its present cross sections, poison absorption included, and eigenvalue:
  $\ell_1=(\nu\Sigma_{f1}\phi_1+\nu\Sigma_{f2}\phi_2)/(k\phi_1)-\Sigma_{r1}$, $\ell_2=\Sigma_{12}\phi_1/\phi_2-\Sigma_{r2}$. At convergence this is the leakage of the coupled faces.
- **Flux rise** from the solve nodes of the assembly, m ≥ 2 on a side: the slope of the straight line with the same first moment,
  $s_u=\dfrac{12}{1-m^{-2}}\,\overline{\,\xi_u\,\phi\,}/\bar\phi$, $\xi_u\in(-\tfrac12,\tfrac12)$ the solve node's centre across the assembly. A partial first moment needs two nodes on a side, and so do
  the corrected data themselves: with one, the centre of BEAVRS moves by 2 % (milestone 2 plan §3 2.8).
- **A rodded node** mixes the corrected data: each composition with its own coefficients and the node's $\ell$, $s$, weighted as in (8.2).
- **Iteration.** $\ell$ and $s$ start at 0 and are renewed at every nodal-update point, before the poisons, $\ell\leftarrow\ell+\omega(\ell_\text{new}-\ell)$ with ω = 0.6 [OURS]. A node whose flux is
  not positive and finite, or whose new values would leave a cross section that is not positive, keeps its values and is counted as skipped. The solve converges only when the largest change of a bracket of (7.6) is within the setting's tolerance and no node was skipped;
  the critical boron search stops at a range end (§6.3) only then too, since k still moves with the correction before.
- **In time** (§11) $\ell$ and $s$ keep the values of the steady state [OURS, until 3.6]: the null transient stays exact, the correction follows the state through $x^\text{lat}$ but not a leakage that
  changes.

### 7.7 Factors at the reflector [OURS, part of D7]

A lattice calculation gives a discontinuity factor for a face between like assemblies. At the edge of the core the flux falls steeply towards the reflector, and the factor that
the two-group nodal problem needs is larger. For a radial face u of a fuel node whose neighbour is a reflector node,

$$
f_{g,u}=f_{g,u}^\text{lat}\,e_g(\text{class of }u),
\tag{7.7}
$$

with $e$ from the library (`reflector_face_factor`), taken from quarter cores of one assembly type. Fuel nodes are those of the sets that hold $e$; a node of another set, or no
node, is not fuel here. The class follows from the outline of the fuel in the node's layer. Stand on the face and look at its two ends, along the face: at each, the *side* node beside the fuel
node and the *far* node beside the reflector node. An end turns *inward* when the far node is fuel, goes *straight on* when only the side node is, and turns *outward* when neither is. The face is
at an **outward corner** when one end turns outward and the other goes straight on, else it is of the class **other**.
The factors act on the outline faces of an assembly, not between its solve nodes. They do not change with the state or in time. Axial faces keep the lattice's factor,
and so does a face on the outside of the map; at a reflective bounding face the outline goes on as its mirror image. The mirror is taken
to lie between assemblies; one through the middle of an assembly, whose half is then a node, is not recognized, and a face beside it can get the wrong class. A rodded node takes $e$ from the
set of its unrodded composition. An off-diagonal factor is not changed.

## 8. Control rods

### 8.1 Geometry [PARCS]

Rods move in banks. A bank is a set of assemblies and a position in steps. Input gives the
elevation of the absorber tip at step 0, the step length, and the axial zoning of the
absorber. BEAVRS rods have a B₄C section above an Ag-In-Cd section (BEAVRS §2.3.5), so a rod
is a stack of absorber zones, each with its own rodded composition.

For a node between elevations $z_b$ and $z_t$ in a rodded assembly, with the tip of absorber
zone `a` at $z_a^\text{lo}$ and its top at $z_a^\text{hi}$, the rodded fraction of that zone is

$$
\zeta_a=\frac{\max\!\big(0,\ \min(z_t,z_a^\text{hi})-\max(z_b,z_a^\text{lo})\big)}{z_t-z_b} .
\tag{8.1}
$$

**Evaluation [OURS].** The tip of a bank at position $s$ steps is
$z_\text{tip}=z_\text{tip}(0)+s\,\Delta z_\text{step}$, $z$ measured from the `z_minus` face.
Zone 0 is the tip zone, the lowest; zone `a` runs from
$z_a^\text{lo}=z_\text{tip}+\sum_{b<a}L_b$, summed in zone order, to
$z_a^\text{hi}=z_a^\text{lo}+L_a$. The node edges are the cumulative sums of the layer heights
in layer order from the `z_minus` face, and the denominator of (8.1) is formed from the same
edges as the numerator, so a zone that covers the node gives $\zeta_a=1$ exactly and a tip on a
node edge gives 0 or 1 exactly. These are floating-point sums: any tip, zone edge or node edge
formed from values or sums that are not exact in binary can miss an edge it equals in exact
arithmetic by one rounding, and the next node is then partly rodded at round-off (and counted
as such). Elevations in integer or half-integer cm, as in the second core, are exact; an input
whose tips must sit on node edges (BEAVRS, step 1.58193 cm) is built so the sums coincide
bit for bit (2.5 review, RM-6).

### 8.2 Homogenization of a partially rodded node [PARCS]

PARCS Eq. (9.4), written per absorber zone:

$$
\Sigma_g=\Sigma_g^{U}+\sum_a w_{a,g}\left(\Sigma_g^{R_a}-\Sigma_g^{U}\right),
\tag{8.2}
$$

with $\Sigma^U$ the unrodded and $\Sigma^{R_a}$ the rodded composition at the node's state.
$w_{a,g}$ is the share of the node's flux integral that lies in the part rodded by zone `a`:

$$
w_{a,g}=\frac{\int_{\text{rodded by }a}\phi_g(z)\,dz}{\int_{z_b}^{z_t}\phi_g(z)\,dz} .
\tag{8.3}
$$

Volume weighting sets $w_{a,g}=\zeta_a$. The flux-weighting factor of PARCS Eq. (9.4) is
$\alpha_{a,g}=w_{a,g}/\zeta_a$. (8.2) applies to every reaction cross section and to
$1/(3D_g)$. The radial discontinuity factors of the node are mixed with the same weights;
neither reference says how they treat them [OURS].

**Between two solutions of the rod problem** the stored quantity is $\alpha_{a,g}$, not
$w_{a,g}$: the cross sections of a node always use the current rodded fraction,
$w_{a,g}=\alpha_{a,g}\,\zeta_a(t_n)$, with $\alpha_{a,g}=1$ for a node or absorber zone the
tip has just entered (PARCS Eq. (9.4): the fraction is current, the factor lagged). A stored
$w$ would freeze the rod between nodal updates.

**Constant factor (milestone 2; Proposal 3 adopted 2026-12-07).** Until the three-node
problem (§8.3) computes $\alpha$, each absorber zone of a bank carries one input value
$\alpha_{a,g}$ per energy group, $0<\alpha\le1$, default 1 (volume weighting); there is no
table in $\zeta$. The weight is $w_{a,g}=\alpha_{a,g}\zeta_a$ for $0<\zeta_a<1$ and
$w_{a,g}=\zeta_a$ for $\zeta_a\in\{0,1\}$: a fully rodded or unrodded node is never
weighted. With $\alpha\ne1$, $w$ therefore jumps where the tip enters and leaves a node; with
$\alpha=1$ it is continuous in the tip position. $\alpha\le1$ keeps $\sum_a w_{a,g}\le1$.

**Evaluation [OURS].** (8.2) is evaluated in the convex form
$X=u_g X^U+\sum_a w_{a,g}X^{R_a}$ with $u_g=\max\!\big(0,\,1-\sum_a w_{a,g}\big)$, equal to
(8.2) in exact arithmetic, over the compositions with weight $>0$ (the unrodded one, then the
zones in zone order). The weight is the floating-point one: in a node covered by two zones
whose weights sum to 1 in exact arithmetic, the sum can round below 1 and the unrodded
composition then takes part with $u_g$ of the order of $10^{-16}$; its data move the result
only at round-off, but it counts as taking part for the clamps, the library coverage and
$\Sigma_f$ (2.5 review, RM-3). A node in which one composition takes part keeps that composition's
interpolated data unchanged, so that $w=1$ reproduces the rodded data and $w=0$ the unrodded
data bit for bit. $X$ runs over $\Sigma_a$,
$\Sigma_{12}$, $\nu\Sigma_f$, $\kappa\Sigma_f$, $\Sigma_f$, $1/(3D)$ (before $D$ is formed),
$1/v$, the discontinuity factors of all six faces, $\beta_k$ and $\lambda_k$, and the poison
data $\sigma^\text{Xe}_{ag}$, $\sigma^\text{Sm}_{ag}$ and $\gamma_I$, $\gamma_\text{Xe}$,
$\gamma_\text{Pm}$ of §10 (added at the 2.7 freeze, 2026-12-18); the removal
cross section is formed after mixing, and the absorption of the poisons (10.9) is added
before it. The axial faces carry 1 in every library of this
project (library contract §7.3: no factors; §7.5: 1 on z±). The kinetics data $\beta_k$,
$\lambda_k$ are mixed with the
same weights so that the rule is one rule; the steady state does not use them, and
milestone 3 settles their weighting. A quantity of energy group $g$ takes $w_{a,g}$;
$\Sigma_{12}$, a fast-group reaction, takes $w_{a,1}$; $\beta_k$, $\lambda_k$ and the
yields $\gamma$, which belong to no group, take the thermal weights $w_{a,2}$, thermal fission
producing most of the delayed neutrons and most of the fissions of a PWR. A zone acts on a node only where the input names a
rodded composition for the node's own composition; elsewhere (a reflector without rodded
data) the zone leaves the node unchanged and its weight is 0. The model does not change the
thermal-hydraulic channel of a rodded assembly (the guide tubes are already in its flow area).

Volume weighting ignores that the flux is depressed in the rodded part, so it overstates the
absorption of a partially rodded node. The error grows and shrinks again each time
the tip crosses a node, which makes $k_\text{eff}$ against rod position a row of cusps and
puts ripples on the power during slow rod motion: the **rod cusping effect** (PARCS §9.3).

### 8.3 Cusping correction: the three-node problem [PARCS]

PARCS §9.3.1–9.3.2. For each partially rodded node P, take the node below (U) and the node
above (R). Solve the axial transverse-integrated equation (5.1) on a fine mesh across the
three nodes, with the transverse leakage of each coarse node given by its quadratic (5.4) and
$\lambda$ fixed at the CMFD value.

- **Mesh.** $N_\text{fine}$ meshes in each of U and R, uniform. In P, a mesh boundary is
  placed at every material boundary (rod tip, absorber-zone change) and each material
  segment is divided uniformly, $N_\text{fine}$ meshes in all (PARCS §9.3.1; Figure 9.1).
- **Equations.** For fine mesh `i` of width $\delta_i$, with mesh-average flux
  $\boldsymbol\phi_i$ and mesh-average transverse leakage $\boldsymbol\ell_i$ (the integral of
  (5.4) over the mesh):

$$
\frac{\mathbf J_{i+1/2}-\mathbf J_{i-1/2}}{\delta_i}+\mathbf A_i\boldsymbol\phi_i=-\boldsymbol\ell_i,\qquad
J_{g,i+1/2}=-\frac{2D_{g,i}D_{g,i+1}}{D_{g,i}\delta_{i+1}+D_{g,i+1}\delta_i}\left(\phi_{g,i+1}-\phi_{g,i}\right).
\tag{8.4}
$$

- **Closure.** (8.4) is written for every mesh except the first and the last. The two
  missing equations are the constraints that the mesh fluxes of U and of R average to the
  CMFD node-average fluxes of U and R (PARCS §9.3.1). PARCS prefers these to current
  boundary conditions because they keep the fine solution consistent with the coarse one.
- **Solution.** Block-tridiagonal with 2×2 blocks plus two full rows; PARCS reorders the
  first mesh to the end to limit fill-in (PARCS §9.3.2, Figure 9.2).
- **Results.** The weights (8.3) for P from the mesh fluxes (PARCS Eq. (9.5)), and the
  currents at the two faces of P, which give $\hat D$ on those faces through (4.3) in place
  of the two-node result.

The three-node problem is solved at every nodal update, and in a transient also in every
time step for every node whose rodded fraction changed in that step, whether or not the
nodal flag of §11.7 is set. The new weights change the cross sections of P, so $\tilde D$ of
its faces is recomputed before (4.3) is applied.

**Resolution.** (8.4) is second order in the mesh width and is not converged at the
$N_\text{fine}=10$ of PARCS's Figure 9.2: in a 1D rodded-column test the thermal current at
the P/R face was 6.1 % off at 10, 1.7 % at 20 and 0.45 % at 40 meshes per node, against a
reference that the ANM kernel reproduces (critique `01-neutronics.md`, N-4). As the tip
reaches a node boundary the interface also switches from this finite-difference current to
the kernel current of §5, and $\hat D$ steps by that truncation error. $N_\text{fine}$ is
therefore an input with a required convergence demonstration, default 40 (as built 80 in every material: 0.3 pcm of 2,246 left in a rodded column, against 1.2 with 40).

**Kernel form [DEPARTURE D5].** The step disappears if the three-node problem is solved with
the kernels of §5 instead of finite differences. Split P at its material boundaries into
segments. Every segment and U and R is a homogeneous sub-node with a response (5.7); the
quadratic leakage (5.4) of P is re-expanded exactly on each segment. Unknowns: the odd
coefficients of every sub-node and the average fluxes of the segments of P. Equations: the
interface conditions (5.23) at every internal interface. With s segments that is
$4(s+1)$ equations for $2(s+2)+2s$ unknowns, a square system; the averages of U and R are
the CMFD values, as in PARCS's closure. The node balance of each segment holds identically,
because $\mathbf Q^+=\mathbf Q^-$ in (5.15) and (5.22). The weights (8.3) are then
$h_\text{seg}\bar\phi_\text{seg}$ over their sum. With ANM this is exact in 1D and reduces
to the two-node result as a segment vanishes. **Approved conditionally 2026-11-16.** The
code implements (8.4) first; it is also the reference for D5. The kernel form is then
prototyped and adopted only if it passes both of these tests on the 1D rodded-column
problem: (i) the face currents of P agree with a Richardson-extrapolated sequence of (8.4)
solutions within that reference's own estimated error, which must be below 0.05 %, a tenth
of what (8.4) leaves at $N_\text{fine}=40$; (ii) as a tip approaches a node boundary,
$\hat D$ on the faces of P tends to the two-node value of §5, checked at segment lengths
down to 10⁻⁶ of the node height. Until it passes, the code implements (8.4).

Cases the PARCS text does not spell out, treated by the same construction [OURS]: P at the
top or bottom of the core (the neighbour is a reflector node, or absent, in which case the
boundary condition (4.4) closes that end); tips in two adjacent nodes (each is the P of its
own problem, with the other treated as heterogeneous too, on a five-node problem); the
node-average flux of P that the fine solution implies is compared with the CMFD value and
the difference is reported.

**As built [OURS, 5.6, frozen 2027-01-02].**

- *Mesh.* $N_\text{fine}$ meshes in every material segment of P, in U and in R, in the place of $N_\text{fine}$ in all of P: the number of meshes then does not jump while a tip moves. A neighbour that is itself partly rodded keeps its own segments; the correction on the face between two such nodes is the mean of both problems'. This replaces the five-node problem named above.
- *Outer ends.* The fluxes on the outer faces of U and R are the four unknowns that the closure fixes: the banded system of all meshes is solved once for the leakage and once per outer flux, and the averages of U and R give the four. Where U or R is missing, the end of P takes (4.4) and there is no average to meet.
- *Factors.* An interface with discontinuity factors, which P has only on its own two faces, takes (5.23) and, with a factor matrix, (5.29); inside P they are 1.
- *Fixed source.* In time the leakage of every mesh includes what the step adds to it (11.10), the node's value in all meshes.
- *Corrections on the faces.* $\hat D$ follows from the fine current and the fine mean flux of P in (4.3), not the node's: before the solve has converged the two differ, and a current beside another flux gives a correction that throws the solve off. Converged they are equal.
- *One set of weights.* After an update every mixed quantity of the node has the new weights, in a time step the velocities and delayed data too. $\tilde D$ of the faces follows with them while $\hat D$ was formed with the old one: a lag of one update, gone once the weights hold.
- *What is kept.* Of every partly rodded node of the input, per segment and group, the mean flux over that of the node, $r=\bar\phi_\text{seg}/\bar\phi_P$, averaged with the flux over the solve nodes of one assembly node. The weights are $w_{a,g}=\zeta_a r_{a,g}/\sum\zeta r$, the unrodded part counting as one segment with its own $\zeta$. A rod that moves changes $\zeta$ at once and $r$ at the next nodal update; a node the tip has just entered starts with $r=1$. Without the correction $w=\alpha\zeta$ as before.
- *When.* At every nodal update of a steady solve, after which the cross sections of the partly rodded nodes are mixed again; the solve ends only when no weight changed by more than $10^{-5}$. In a time step that changed the rodded fraction of a node, the nodal update of §11.7 is made whatever its threshold says.
- *Refused nodes.* If a mesh flux of P is not positive or the fine equations are not met to $10^{-8}$, the node keeps its weights and the two-node currents, is counted, and bars convergence.
- *What it leaves.* Sideways the leakage jumps at the tip, since the rodded part draws more from its neighbours; the quadratic (5.4) does not follow. What is left falls with the height of the nodes and with the size of the core: below 1 pcm on BEAVRS (bank D, 20 cm), 7 of 25 pcm with a rod in every ninth assembly on 20 cm, 1.5 of 13 on 10 cm; but 113 of 278 pcm in the verification core of nine assemblies on 35 cm, and more than without correction in a bare core of that size. A leakage that flows out with the local flux was tried: better in the small cores, worse on BEAVRS (2 pcm) and LMW (1.0 % against 0.2 %), not taken.
- It needs a nodal kernel: with finite differences on the coarse mesh the nodes are as coarse as the error.

SIMULATE-5 removes the problem at its root: its axial subnodes are materially homogeneous by
construction and a 1D axial solve per assembly supplies the flux weights (S5 §2.1, §2.3
step 1). The three-node problem is the same idea applied only where a rod tip is.

## 9. Adjoint flux, reactivity and point-kinetics edits

### 9.1 Adjoint problem [PARCS]

PARCS §9.4. After the forward steady state has converged, the adjoint flux
$\boldsymbol\phi_0^*$ solves the transposed CMFD problem with the converged $\hat D$ frozen.
$\mathbf M$ and $\mathbf F$ of §4.3 are written per unit volume, and the inner products of
§9.2 are volume-weighted. The adjoint that belongs to that inner product is the transpose of
the volume-integrated system, with $\mathbf V$ the diagonal matrix of node volumes:

$$
\left(\mathbf V\mathbf M\right)^T\boldsymbol\phi_0^*=\lambda_0\left(\mathbf V\mathbf F\right)^T\boldsymbol\phi_0^* .
\tag{9.1}
$$

Transposing the per-unit-volume matrices instead returns $V^m\phi_0^{*m}$; on a non-uniform
mesh that puts the volume into (9.2)–(9.4) twice. No nodal or thermal-hydraulic update is
involved, and the same Wielandt and Krylov machinery is used. The eigenvalue must equal the
forward one; the difference is a reported check.

### 9.2 Dynamic reactivity and its components [PARCS]

With $\mathbf A_\text{net}(t)=\lambda_0\mathbf F(t)-\mathbf M(t)$ the net production
operator at time t and $\langle\cdot,\cdot\rangle$ the volume-weighted inner product over
nodes and groups (PARCS Eq. (9.6)):

$$
\rho(t)=\frac{\langle\boldsymbol\phi_0^*,\mathbf A_\text{net}(t)\,\boldsymbol\phi(t)\rangle}{\langle\boldsymbol\phi_0^*,\lambda_0\mathbf F(t)\,\boldsymbol\phi(t)\rangle} .
\tag{9.2}
$$

The reactivity is split by cause. For each cause X, $\mathbf A_X$ is the operator with only
that cause changed from the initial state (PARCS Eqs. (9.7)–(9.11)):

$$
\rho_X=\frac{\langle\boldsymbol\phi_0^*,(\mathbf A_X-\mathbf A_0)\boldsymbol\phi\rangle}{\langle\boldsymbol\phi_0^*,\lambda_0\mathbf F\boldsymbol\phi\rangle},\qquad
\rho=\sum_X\rho_X+\rho_\text{NULL},\qquad
\rho_\text{NULL}=\frac{\langle\boldsymbol\phi_0^*,\mathbf A_0\boldsymbol\phi\rangle}{\langle\boldsymbol\phi_0^*,\lambda_0\mathbf F\boldsymbol\phi\rangle} .
\tag{9.3}
$$

The causes are control rods, boron, Doppler temperature, moderator density (with the
moderator temperature, §7.3), xenon and samarium, and the change of $\hat D$ (PARCS's "nodal
leakage" component). $\rho_\text{NULL}$ is zero when $\boldsymbol\phi_0^*$ is the exact adjoint
and is kept as a diagnostic. $\hat D$ enters $\mathbf M$ by terms of its own (4.1), so its component has no cross term with the others. The sum in (9.3) equals $\rho$ exactly when the operator change
is the sum of the single-cause changes, as PARCS Eq. (9.8) assumes. The cross terms of the
table (7.2) make it a first-order statement here; the remainder is reported.

### 9.3 Point-kinetics parameters [PARCS]

PARCS §9.8.1, Eqs. (9.63)–(9.79), specialized to the assumptions of §3.1. Because every
fission neutron is born in group 1, the adjoint weight of the fission source is
$\phi_{0,1}^*$ alone:

$$
F(t)=\sum_m V^m\phi_{0,1}^{*m}\,\psi^m(t),\qquad
\Lambda(t)=\frac{\sum_m V^m\sum_g\phi_{0,g}^{*m}\,\bar\phi_g^m/v_g^m}{F(t)},\qquad
\beta_k^\text{eff}(t)=\frac{\sum_m V^m\phi_{0,1}^{*m}\,\beta_k^m\psi^m}{F(t)} .
\tag{9.4}
$$

**Fractions used [OURS]** (the Captain, 2026-12-27; milestone 3 plan §1.2 Proposal 1). The kinetics equations take
$\beta_k^m=r\,\beta_k$ with the physical $\beta_k$ of the node state and one ratio $r=\overline{\sum_k\beta_{\text{eff},k}/\sum_k\beta_k}$ per
library composition, averaged over its states. In the production library (1,080 states each) $r$ is 0.948 to 0.965 for unrodded and
0.902 to 0.939 for rodded compositions and the same for all six groups within about 1 %, while one group's ratio scatters by 2 to 12 % from state to
state, mostly noise. The average leaves out a trend with boron (A16: 0.965 at 0 to 0.932 at 2500 ppm). The physical fractions are an option;
benchmarks use them.

The parameters (9.4) are edits. They also drive a point-kinetics solver used for verification: a problem
whose flux shape does not change must give the same power history from the spatial solver
and from point kinetics with (9.2) and (9.4) (PARCS §9.8.1, last paragraph before §9.8.2).
Kobayashi derives nodal kinetics equations and their point-reactor limit from the transport
equation; it is background for these definitions and is not used by the method.

**The equivalence is exact for any shape [OURS, 2026-12-28].** Weighting the kinetics equations with
$V\boldsymbol\phi_0^*$ and summing over nodes and groups gives, with the time-dependent (9.2) and (9.4) of the flux itself,

$$
\frac{d}{dt}\left(\Lambda F\right)=\left(\rho-\sum_k\beta_k^\text{eff}\right)F+\sum_k\lambda_k\tilde C_k,\qquad
\frac{d\tilde C_k}{dt}=\beta_k^\text{eff}F-\lambda_k\tilde C_k,\qquad \tilde C_k=\sum_m V^m\phi_{0,1}^{*m}C_k^m ,
\tag{9.5}
$$

where $\lambda_k$ is taken the same in all nodes and $1/v_g$ of a node constant in time; a constant shape is not needed. The theta method without the exponential
transform and the precursor formula (11.4) are linear in the flux and the sources, so the same holds step by step when no node's
$\beta_k$ or $1/v_g$ changes: a check of the time integration, the reactivity and the parameters against each other. It holds for any weight; that the weight is the adjoint shows in $\rho_\text{NULL}=0$ at every flux. The *amplitude* reported is $F(t)/F(0)$.

**A limit of the model.** With a single emission group, a delayed neutron and a prompt
neutron born at the same place have the same importance. (9.4) then gives
$\beta^\text{eff}=\beta$ wherever $\beta$ is uniform. In reality delayed neutrons are emitted
near 400 keV instead of 2 MeV and have a different importance; Marguet §17.10 gives a
relative weight of 0.97 for a PWR, so that $\beta^\text{eff}$ is smaller than $\beta$ by
about 3 %. That difference is absent here. This is PARCS's assumption 1, not an error of
this manual. If the effect is wanted, it has to be put into the library by tallying
adjoint-weighted (effective) delayed fractions (data item L9, decision O5).

## 10. Xenon and samarium

### 10.1 Chains [PARCS]

PARCS §9.6, Eqs. (9.18)–(9.22); Dem §3.9, Figure 3.28. Per node, with the fission rate
density $\mathcal F=\Sigma_{f1}\bar\phi_1+\Sigma_{f2}\bar\phi_2$ (fissions cm⁻³ s⁻¹, absolute
flux from §3.3) and the microscopic absorption rates
$a_X=\sigma_{a1}^{X}\bar\phi_1+\sigma_{a2}^{X}\bar\phi_2$ (s⁻¹):

$$
\frac{dN_I}{dt}=\gamma_I\mathcal F-\lambda_IN_I,\qquad
\frac{dN_\text{Xe}}{dt}=\gamma_\text{Xe}\mathcal F+\lambda_IN_I-\left(\lambda_\text{Xe}+a_\text{Xe}\right)N_\text{Xe},
\tag{10.1}
$$

$$
\frac{dN_\text{Pm}}{dt}=\gamma_\text{Pm}\mathcal F-\lambda_\text{Pm}N_\text{Pm},\qquad
\frac{dN_\text{Sm}}{dt}=\lambda_\text{Pm}N_\text{Pm}-a_\text{Sm}N_\text{Sm} .
\tag{10.2}
$$

The short-lived parents (Te-135, Nd-149) are folded into the yields of I-135 and Pm-149.
Yields, decay constants and microscopic cross sections come from the library (data item L7);
$\mathcal F$ needs $\Sigma_{fg}$, which is not $\nu\Sigma_{fg}$ (data item L3).

**Library data [OURS] (contract version 2, 2026-12-06).** The yields are effective per
fission of the node: $\gamma=s_5\gamma^{(5)}+s_8\gamma^{(8)}$ with the lattice calculation's
fission shares of U-235 (U-234 and U-236 counted with it) and U-238, and the ENDF/B-VII.1
yields of U-235 at 0.0253 eV and U-238 at 500 keV: cumulative I-135 and Pm-149; for
Xe-135 the independent yields of Xe-135 plus 0.997 times those of Xe-135m, whose isomeric
transition is that fraction. I-135 feeds Xe-135 fully: the 0.05 % of its decays that pass
through Xe-135m and beta-decay past Xe-135 are neglected. Decay constants from the
ENDF/B-VII.1 decay sublibrary (I-135 23,652 s, Xe-135 32,904 s, Pm-149 191,088 s half-lives).

### 10.2 Equilibrium [PARCS]

PARCS Eqs. (9.23)–(9.26):

$$
N_I^\infty=\frac{\gamma_I\mathcal F}{\lambda_I},\qquad
N_\text{Xe}^\infty=\frac{(\gamma_I+\gamma_\text{Xe})\mathcal F}{\lambda_\text{Xe}+a_\text{Xe}},\qquad
N_\text{Pm}^\infty=\frac{\gamma_\text{Pm}\mathcal F}{\lambda_\text{Pm}},\qquad
N_\text{Sm}^\infty=\frac{\gamma_\text{Pm}\mathcal F}{a_\text{Sm}} .
\tag{10.3}
$$

In the steady-state iteration these are re-evaluated at every nodal or thermal-hydraulic
update (PARCS §10.1.14). Equilibrium samarium does not depend on the flux level; at zero
flux it is undefined and the input value is kept.

**Steady-state evaluation [OURS] (2.7 freeze, 2026-12-18).** PARCS §10.1.14 says when, not
how; this project fixes the rest.

- *When.* A **poison update** evaluates (10.3) at every nodal-update point (§6.1), with every
  kernel and with stated or coupled node states alike; in a coupled pass it is item 4 of §18.2
  step 3, after the thermal-hydraulic solve. Items 4 and 5 read the same outer iteration and
  neither reads the other's result (the boron step reads only $k$, the tests and the field
  test), so their order changes no result; the boron step is evaluated first, so that on its
  range-end stop (§6.3) the update of the stopping point is counted but not applied: the solve
  keeps the densities with the rest of the previous state, and the densities reported are those
  of the final cross sections (changed 2026-12-18 at the 2.7 review; was: the update before the
  boron step, applied also on the stop). Otherwise the cross sections are then re-evaluated
  with the new densities by (10.9). The densities start at 0, so the outer iterations before
  the first update run without poisons. (10.9) changes no $\nu\Sigma_f$, so a poison update
  alone does not refresh the fission source.
- *Flux and data.* $\bar\phi_g$ is the flux of the outer iteration at the update, scaled to
  the thermal power by (3.10) with the cross sections it was computed with; $\Sigma_{fg}$,
  $\sigma^X_{ag}$ and $\gamma$ are those same cross sections' (interpolated at the node state
  and mixed in a rodded node, §8.2); the decay constants are the library's.
- *Divided nodes.* With $m\times m$ nodes per assembly (§3.2) (10.3) is evaluated once per assembly
  node, at its volume-averaged flux; it is not the mean of the densities of the parts.
- *Nodes without fission.* Where $\Sigma_{f1}=\Sigma_{f2}=0$ (a reflector) every density is
  0: $\mathcal F=0$ gives $N_I=N_\text{Xe}=N_\text{Pm}=0$, and $N_\text{Sm}$, which (10.3)
  leaves at $0/a_\text{Sm}$ or $0/0$, is set to the limit of a node no promethium reaches.
- *Undefined nodes.* A node with fission whose (10.3) is undefined or unphysical, with a flux
  entry not positive or not finite or with $a_\text{Sm}\le0$, keeps its previous densities,
  as "the input value is kept" above, and is counted as a **skipped poison node**. The tests
  (4.10) end the solve only directly after an update that skipped no node, so a skip that
  persists ends the solve at the outer limit, not converged. A converged fundamental mode has a
  positive flux (§4.7) and skips none.
- *No density test.* The densities are closed-form functions of the flux, which (4.10)
  converges; like PARCS no test is added on them. The largest relative change of
  $N_\text{Xe}$ over the nodes with fission at the last update is reported.

With input densities (§10.5) (10.9) applies the stated $N_\text{Xe}$, $N_\text{Sm}$ from the
start and no update runs.

### 10.3 Time integration [PARCS, DEPARTURE D3]

PARCS advances (10.1)–(10.2) with one explicit Euler step per neutronic time step, using the
fluxes at the start of the step (PARCS Eqs. (9.27)–(9.30)), and updates the densities at the
beginning of each step (PARCS §9.6, last paragraph):

$$
N_X(t+\Delta t)=N_X(t)+\Delta t\left.\frac{dN_X}{dt}\right|_{t} .
\tag{10.4}
$$

That is accurate for the millisecond-to-second steps of a reactivity transient. It is first
order, and it is unstable for $\Delta t>2/(\lambda_\text{Xe}+a_\text{Xe})$, a few hours at
full power. A xenon transient lasts days and is the natural use of long steps in a teaching
tool. D3 therefore proposes the exact solution of (10.1)–(10.2) for $\mathcal F$, $a_\text{Xe}$,
$a_\text{Sm}$ constant over the step at the values $(1-\theta)r^{n-1}+\theta r^{n}$ of the step's θ
(2026-12-29; was: always the mean of both ends, which rings in long steps as the power does), the end
values from the coupled iteration of §18.3. With
$\lambda^*=\lambda_\text{Xe}+a_\text{Xe}$:

$$
N_I(t+\Delta t)=N_I\,e^{-\lambda_I\Delta t}+\frac{\gamma_I\mathcal F}{\lambda_I}\left(1-e^{-\lambda_I\Delta t}\right),
\tag{10.5}
$$

$$
N_\text{Xe}(t+\Delta t)=N_\text{Xe}\,e^{-\lambda^*\Delta t}
+\frac{(\gamma_I+\gamma_\text{Xe})\mathcal F}{\lambda^*}\left(1-e^{-\lambda^*\Delta t}\right)
+\frac{\lambda_IN_I-\gamma_I\mathcal F}{\lambda^*-\lambda_I}\left(e^{-\lambda_I\Delta t}-e^{-\lambda^*\Delta t}\right),
\tag{10.6}
$$

$$
N_\text{Pm}(t+\Delta t)=N_\text{Pm}\,e^{-\lambda_\text{Pm}\Delta t}+\frac{\gamma_\text{Pm}\mathcal F}{\lambda_\text{Pm}}\left(1-e^{-\lambda_\text{Pm}\Delta t}\right),
\tag{10.7}
$$

$$
N_\text{Sm}(t+\Delta t)=N_\text{Sm}\,e^{-a_\text{Sm}\Delta t}
+\frac{\gamma_\text{Pm}\mathcal F}{a_\text{Sm}}\left(1-e^{-a_\text{Sm}\Delta t}\right)
+\frac{\lambda_\text{Pm}N_\text{Pm}-\gamma_\text{Pm}\mathcal F}{a_\text{Sm}-\lambda_\text{Pm}}\left(e^{-\lambda_\text{Pm}\Delta t}-e^{-a_\text{Sm}\Delta t}\right).
\tag{10.8}
$$

$N_I$, $N_\text{Pm}$ on the right are the values at t. The quotients are evaluated with
`expm1`-type functions (with $E(a)=(1-e^{-a\Delta t})/a$ and the symmetric $\Phi(a,b)=(e^{-a\Delta t}-e^{-b\Delta t})/(b-a)$) so that the limits $a_\text{Sm}\to0$ (shutdown: samarium only grows
from promethium decay), $a_\text{Sm}\to\lambda_\text{Pm}$ and $\lambda^*\to\lambda_I$ are
finite. (10.5)–(10.8) reproduce (10.3) as $\Delta t\to\infty$ and (10.4) as
$\Delta t\to0$. **D3 approved 2026-11-16:** the code implements (10.5)–(10.8); (10.4) is
recorded as the PARCS form only.

### 10.4 Effect on the cross sections [PARCS]

PARCS Eqs. (9.31)–(9.32):

$$
\Sigma_{ag}\leftarrow\Sigma_{ag}+\sigma_{ag}^\text{Xe}N_\text{Xe}+\sigma_{ag}^\text{Sm}N_\text{Sm} .
\tag{10.9}
$$

The library cross sections must then be free of xenon and samarium, which holds for a fresh
core. The microscopic cross sections are interpolated in the state like everything else
(§7.2).

The microscopic cross sections are node-effective [OURS]: the lattice calculation tallies
$R^X_g$, the integral over the fuel of $\sigma^X_{ag}\phi_g$ for a trace of the poison, and
the library stores $\sigma^X_{ag}=(R^X_g/V_f)/\bar\phi_g$ with $V_f$ the fuel volume of the
node and $\bar\phi_g$ its average flux (contract §7.5). Then $\sigma^X_{ag}N_X\bar\phi_g$ with
the node-average density $N_X$ is the node's absorption by the poison in its fuel, and
(10.1)–(10.3) with the node-average fission rate density give node-average densities,
consistently.

### 10.5 Options [PARCS]

None; equilibrium (10.3) at the steady state and frozen in the transient; equilibrium at the
steady state and transient afterwards (PARCS §10.1.14). A fourth, input densities, serves
restarts and xenon-free physics tests such as BEAVRS hot zero power. Milestone 2 (2.7) builds
none, equilibrium at the steady state and input densities (stated $N_\text{Xe}$,
$N_\text{Sm}$, held fixed); the two transient behaviours come with time integration in
milestone 3.

## 11. Kinetics: the transient fixed-source problem

The node balance (3.6)–(3.8) is advanced from time level n−1 to n over
$\Delta t_n=t_n-t_{n-1}$. Three devices are combined (PARCS §1, §2.2): the theta method for
the flux, an exponential transform that carries the fast part of the flux variation, and
analytic integration of the precursors. The result at each step is a fixed-source problem
with the same structure as the eigenvalue problem's linear system.

### 11.1 Theta method [PARCS]

PARCS Eq. (2.19). With $\Theta\equiv1/\theta-1$, $0<\theta\le1$:

$$
\frac{\bar\phi_g^{\,n}-\bar\phi_g^{\,n-1}}{v_g\Delta t_n}=\theta R_g^{\,n}+(1-\theta)R_g^{\,n-1}
\quad\Longleftrightarrow\quad
\frac{\bar\phi_g^{\,n}}{\theta v_g\Delta t_n}-R_g^{\,n}=\frac{\bar\phi_g^{\,n-1}}{\theta v_g\Delta t_n}+\Theta R_g^{\,n-1}.
\tag{11.1}
$$

$\theta=1$ is fully implicit and first order; $\theta=\tfrac12$ is Crank–Nicolson and second
order (Grossman §5.2 reviews the family and the stiffness of the kinetics equations). The
node index m is omitted in this section.

### 11.2 Exponential transform [PARCS]

PARCS Eqs. (2.20)–(2.22); Dem §4.4, Eqs. (4.238)–(4.242). On the step, write
$\bar\phi_g(t)=e^{\alpha_g(t-t_{n-1})}\tilde\phi_g(t)$ and apply (11.1) to the slowly varying
$\tilde\phi_g$:

$$
\left(\frac{1}{\theta v_g\Delta t_n}+\frac{\alpha_g}{v_g}\right)\bar\phi_g^{\,n}-R_g^{\,n}
=e^{\alpha_g\Delta t_n}\left[\left(\frac{1}{\theta v_g\Delta t_n}-\frac{\Theta\alpha_g}{v_g}\right)\bar\phi_g^{\,n-1}+\Theta R_g^{\,n-1}\right]\equiv S_g^{\,n}.
\tag{11.2}
$$

$\alpha_g=0$ recovers (11.1). The inverse period is estimated per node and group from the
two previous solutions (PARCS §10.2.4):

$$
\alpha_g^{\,n}=\frac{1}{\Delta t_{n-1}}\ln\frac{\bar\phi_g^{\,n-1}}{\bar\phi_g^{\,n-2}} .
\tag{11.3}
$$

Rules the PARCS manual does not state [OURS]: $\alpha=0$ on the first step, in any node where
either flux in (11.3) is not positive, and on the step after a time-step-size change by more
than an input ratio; $|\alpha\Delta t_n|$ is limited to an input maximum. The transform is
optional (limits, defaults $|\alpha\Delta t_n|\le1$ and a step ratio of 2, milestone 3 plan §3 3.1); when it is off, $\alpha$ from (11.3) is still used for the initial guess
$\bar\phi^{\,n}\approx\bar\phi^{\,n-1}e^{\alpha\Delta t_n}$ of the linear solve (PARCS §10.2.4).

### 11.3 Precursors: second-order analytic integration [PARCS]

PARCS Eqs. (2.23)–(2.27); Dem §4.4.c, Eqs. (4.285)–(4.290). (3.8) is integrated exactly for a
fission source that is the parabola through $\psi^{n-2}$, $\psi^{n-1}$, $\psi^{n}$:

$$
C_k^{\,n}=\kappa_kC_k^{\,n-1}+\frac{\beta_k}{\lambda_k}\left(\Omega_k^{\,n-2}\psi^{n-2}+\Omega_k^{\,n-1}\psi^{n-1}+\Omega_k^{\,n}\psi^{n}\right),\qquad
\kappa_k=e^{-\lambda_k\Delta t_n}.
\tag{11.4}
$$

With $x_k=\lambda_k\Delta t_n$, $\gamma=\Delta t_n/\Delta t_{n-1}$ and the functions $E_0$,
$E_1$, $E_2$ of Appendix B:

$$
\Omega_k^{\,n-2}=\frac{x_k\gamma^2\left[E_2(x_k)-E_1(x_k)\right]}{1+\gamma},\qquad
\Omega_k^{\,n}=\frac{x_k\left[\gamma E_2(x_k)+E_1(x_k)\right]}{1+\gamma},\qquad
\Omega_k^{\,n-1}=x_kE_0(x_k)-\Omega_k^{\,n-2}-\Omega_k^{\,n}.
\tag{11.5}
$$

The three weights sum to $1-\kappa_k$, so a constant source keeps $C_k=\beta_k\psi/\lambda_k$
exactly. On the first step there is no $\psi^{n-2}$ and the source is taken linear:
$\Omega_k^{\,n-2}=0$, $\Omega_k^{\,n}=x_kE_1(x_k)$, $\Omega_k^{\,n-1}=x_k[E_0(x_k)-E_1(x_k)]$,
which is the $\gamma\to0$ limit of (11.5). The same linear source is taken on a step longer than the one before by more
than the step-ratio limit of §11.2 [OURS, the Captain 2026-12-27]: the parabola would extrapolate
the slope of the short step far beyond it. In a test core after a sharp kink of the boron the error of the power one second later falls from 1.1 % to 0.26 % (2026-12-27). One such step keeps second order overall. A step with θ = 1 takes it too [OURS, 2026-12-29]: such steps are first order anyway, and where the power falls by thousands in one long step the parabola
through the next one dips below 0 and makes a negative source. (11.5) is the same quadrature as PARCS's
Eq. (2.24), written with functions that stay accurate for small $x_k$ (§19.1 item 3 checks it
against numerical integration).

The delayed source at level n splits into a known part and a part proportional to the
unknown $\psi^n$ (PARCS Eqs. (2.25)–(2.27)):

$$
S_d^{\,n}=\tilde S_d+\omega\,\psi^{n},\qquad
\tilde S_d=\sum_k\left[\kappa_k\lambda_kC_k^{\,n-1}+\beta_k\left(\Omega_k^{\,n-2}\psi^{n-2}+\Omega_k^{\,n-1}\psi^{n-1}\right)\right],\qquad
\omega=\sum_k\beta_k\Omega_k^{\,n}.
\tag{11.6}
$$

$\omega$ rises from 0 to $\beta$ as $\Delta t_n$ goes from 0 to infinity. $\beta_k$ in (11.4)
and (11.6) is the value at level n.

### 11.4 The fixed-source problem [PARCS]

Insert (11.6) into (3.6) and the result into (11.2). With the effective prompt fraction
$\beta_p\equiv1-\beta+\omega$ and
$\tilde\Sigma_{rg}\equiv\Sigma_{rg}+\dfrac{1}{\theta v_g\Delta t_n}+\dfrac{\alpha_g}{v_g}$
(PARCS Eqs. (2.28)–(2.32)):

$$
\begin{aligned}
\left(\tilde\Sigma_{r1}-\beta_p\lambda_0\nu\Sigma_{f1}\right)\bar\phi_1^{\,n}-\beta_p\lambda_0\nu\Sigma_{f2}\,\bar\phi_2^{\,n}+L_1^{\,n}&=S_1^{\,n}+\tilde S_d,\\
-\Sigma_{12}\bar\phi_1^{\,n}+\tilde\Sigma_{r2}\bar\phi_2^{\,n}+L_2^{\,n}&=S_2^{\,n}.
\end{aligned}
\tag{11.7}
$$

All cross sections are those of level n, so they need the thermal-hydraulic state of level n
(§18.3). With the leakage from (4.6) this is a linear system
$\mathbf A^n\boldsymbol\phi^n=\mathbf s^n$ with the sparsity of §4.3 (PARCS Eqs. (3.5)–(3.10)).
It is solved with the same Krylov solver and preconditioner.

After the step the residual needed by the next step is recovered from (11.2) without
recomputing leakages, and the precursors are updated with (11.4):

$$
R_g^{\,n}=\left(\frac{1}{\theta v_g\Delta t_n}+\frac{\alpha_g}{v_g}\right)\bar\phi_g^{\,n}-S_g^{\,n}.
\tag{11.8}
$$

The engine adds the defect of the linear solve, $(\mathbf s^n-\mathbf A^n\boldsymbol\phi^n)_g$, to (11.8) [OURS, 2026-12-27]. Both forms are the same for an exact
solution; with the defect $R_g^{\,n}$ is the balance of the computed flux itself, while (11.8) alone hands the next step a fraction
$\varepsilon_{r2}$ of a source that grows as $1/\Delta t_n$: at $\varepsilon_{r2}=10^{-6}$ a step of $10^{-7}$ s moved the power of the next one by 1.8 %.

**Initial conditions.** From the converged steady state: $R_g^{\,0}=0$,
$C_k^{\,0}=\beta_k\psi^0/\lambda_k$, $\lambda_0=1/k_\text{eff}$.

**Limits.** On the first step from the steady state, $\Delta t\to\infty$ (or $v\to\infty$)
with $\theta=1$ turns (11.7) into the steady-state equations (4.7): $\beta_p\to1$,
$\tilde S_d\to0$, $S_g\to0$ (PARCS §2.1). A transient with nothing changed must stay at the
initial state to solver tolerance. Both are tests.

**Discontinuous changes** [OURS]. $R^{n-1}$ in (11.2) is the balance at the end of the
previous step, with the previous cross sections. If a cross section jumps at $t_{n-1}$, the
Crank–Nicolson step that follows uses a stale $R^{n-1}$ and is only first order (seen in
§19.1 item 4). Knob schedules are therefore piecewise linear in time, and the step after a
jump is taken with $\theta=1$, $\alpha=0$ and the linear source of a first step in (11.5). Until
the steps resolve the prompt response the error after a jump still falls only at first order, with any θ
(prototype of 2026-12-27: a jump of 0.5 \$ observed at the end of 1 s, order 0.96 for θ = 1 and 1.2 rising to 1.8 for θ = ½ over 20 to 640 steps).

### 11.5 Convergence of a time step [PARCS]

The right-hand side of (11.7) is fixed during the linear solve, so the residual is a true
error measure (PARCS §10.2.3, Eqs. (10.11)–(10.13)):

$$
\delta_2=\frac{\lVert\mathbf s-\mathbf A\boldsymbol\phi\rVert_2}{\lVert\mathbf s\rVert_2}<\varepsilon_{r2},\qquad
\delta_\infty=\max_{m,g}\left|\frac{(\mathbf s-\mathbf A\boldsymbol\phi)_g^m}{s_g^m}\right| .
\tag{11.9}
$$

PARCS's default is $\varepsilon_{r2}=10^{-3}$ on the global measure. When cross sections or
$\hat D$ change inside the step (§18.3), the residual is re-evaluated with the updated
matrix before the step is accepted.

### 11.6 Two-node problems in a transient [PARCS]

PARCS §4.1.1, "Transient Two-Node Problem", Eqs. (4.66)–(4.70). Rather than carry the
intranodal shapes of the sources through time, every term of (11.7) that is absent from the
steady equation is moved to the right-hand side and the whole right-hand side is fitted by
one quadratic. The kernels of §5 are then used unchanged, with $\mathbf A$ of (5.2) built
from the level-n cross sections and $\lambda_0$, and with the transverse leakage replaced by
an effective one whose node average is

$$
\begin{aligned}
\bar\ell_1^\text{eff}&=\bar\ell_1+\left(\frac{1}{\theta v_1\Delta t_n}+\frac{\alpha_1}{v_1}\right)\bar\phi_1+(\beta-\omega)\,\psi-S_1-\tilde S_d,\\
\bar\ell_2^\text{eff}&=\bar\ell_2+\left(\frac{1}{\theta v_2\Delta t_n}+\frac{\alpha_2}{v_2}\right)\bar\phi_2-S_2 ,
\end{aligned}
\tag{11.10}
$$

evaluated with the latest iterates of level n. $\boldsymbol\rho_1$, $\boldsymbol\rho_2$ follow
from (5.5)–(5.6) applied to $\bar{\boldsymbol\ell}^\text{eff}$ of the three nodes. The sign of
the $(\beta-\omega)\psi$ term follows from $\beta_p-1=-(\beta-\omega)$; PARCS's printed
Eq. (4.70) has it reversed (Appendix C, item 2).

### 11.7 Conditional nodal update [PARCS]

$\hat D$ changes little during most of a transient, so the two-node problems are not solved
at every step (PARCS §10.2.1):

1. After the cross sections of level n are estimated, compute the largest relative change
   of a removal cross section since the last nodal update,
   $\Delta\Sigma_\text{max}=\max_{m,g}\left|\Sigma_{rg}^m-\hat\Sigma_{rg}^m\right|/\hat\Sigma_{rg}^m$
   (PARCS Eq. (10.9)).
2. If $\Delta\Sigma_\text{max}>\varepsilon_\text{Xsec}$, set the nodal flag.
3. With the flag set, do at least one nodal update in this step. Without it, do one only if
   the CMFD solution has not converged within an input number of iterations.
4. At every nodal update store the current $\Sigma_{rg}^m$ as $\hat\Sigma_{rg}^m$.

**Our form** [OURS, milestone 3 plan §3 3.2]. The flag is set by $\Delta\Sigma_\text{max}\ge\varepsilon_\text{Xsec}$, so that 0
updates in every step, and $\hat\Sigma$ starts from the steady state, whose $\hat D$ the transient takes over. A flagged step solves
(11.7) to its tolerance, forms (11.10) from that flux, updates $\hat D$ and solves (11.7) again, until no node's power changes by more
than an input tolerance ($10^{-5}$); a step in which it still does after a limit of updates is not accepted. A step without the flag makes no update,
whatever its iteration count. One update is not enough in general: on a one-dimensional slab it gives the settled power within
1e-5, but in a small three-dimensional core with a rod bank it left the power 2.2 % off after a boron jump, and 1.3 % off to
the end, since the steps after it raise no flag (2026-12-27). Each update there takes off 20 to 40 % of the change. $\bar\ell^\text{eff}$ takes the defect of the
linear solve as $R^n$ does (§11.4). $\varepsilon_\text{Xsec}=10^{-3}$ made updates in 6 of 80 steps of the slab and moved its power by at most 4e-4.

The three-node rod problems (§8.3) are part of every nodal update, and those of moving tips
are solved in every step regardless of the flag. The cross sections of step 1 use the
current rodded fractions with the stored factors $\alpha_{a,g}$ (§8.2), so a moving rod
changes $\Sigma_{rg}$ at every step and raises the flag once the accumulated change exceeds
$\varepsilon_\text{Xsec}$.

### 11.8 Choice of θ and of the step [PARCS, OURS]

θ, the transform switch and the step sequence are inputs. The numerical check of §19.1
item 4 supports $\theta=\tfrac12$ with the transform as the default: second order, and for a
super-prompt-critical ramp about fifteen times more accurate than Crank–Nicolson alone at
the same step. The PARCS manual describes no automatic step-size control; §18.5 defines
ours.

## 12. Decay heat

### 12.1 Model [PARCS]

PARCS §9.5, Eqs. (9.12)–(9.13). A fraction of the fission energy is released later by
fission-product decay. It is lumped into I decay-heat groups with energy fractions
$\alpha_i$ and decay constants $\zeta_i$, $\alpha_T=\sum_i\alpha_i$. With the fission power
density $q_f=\kappa\Sigma_{f1}\bar\phi_1+\kappa\Sigma_{f2}\bar\phi_2$ and $D_i$ the stored
decay energy density of group i (J cm⁻³):

$$
q_T=(1-\alpha_T)\,q_f+\sum_{i=1}^{I}\zeta_iD_i,\qquad
\frac{dD_i}{dt}=\alpha_i\,q_f-\zeta_iD_i .
\tag{12.1}
$$

$q_T$ is the heat source of the thermal-hydraulics. At the initial steady state every group
is in equilibrium (PARCS Eq. (9.17)), $D_i^\infty=\alpha_iq_f/\zeta_i$, and $q_T=q_f$. A start
from a shut-down state needs $D_i$ as input.

For (12.1) to conserve energy, $\kappa$ must be the total recoverable energy per fission,
delayed part included. Whether OpenMC's `kappa-fission` with the nuclear data library in use
satisfies that is a check of the data generation, not an assumption of the engine (data item L8).

### 12.2 Time integration [PARCS, DEPARTURE D4]

PARCS holds the fission power at its start-of-step value (PARCS Eqs. (9.14)–(9.16)):

$$
D_i^{\,n}=D_i^{\,n-1}e^{-\zeta_i\Delta t_n}+\frac{\alpha_i}{\zeta_i}\left(1-e^{-\zeta_i\Delta t_n}\right)q_f^{\,n-1}.
\tag{12.2}
$$

This is first order and lags the power by one step. D4 proposes the fission power linear
over the step, the direct analogue of §11.3 and second order. With $x_i=\zeta_i\Delta t_n$:

$$
D_i^{\,n}=D_i^{\,n-1}e^{-x_i}+\alpha_i\Delta t_n\left\{\left[E_0(x_i)-E_1(x_i)\right]q_f^{\,n-1}+E_1(x_i)\,q_f^{\,n}\right\}.
\tag{12.3}
$$

Both keep the equilibrium exactly. **D4 approved 2026-11-16:** the code implements (12.3);
(12.2) is recorded as the PARCS form only. The decay heat precursors are updated together
with the delayed-neutron precursors, after the step has converged (PARCS §10.2.4).

### 12.3 Data

**L8 approved by the Captain 2026-12-06.** ANSI/ANS-5.1-1979, 23 groups each for U-235
(thermal fission) and U-238 (fast fission), I = 46: the amplitudes $a_{k,i}$ (MeV per fission
per second) and decay constants $\lambda_{k,i}$ of Schrock 1979, Table 1 (INIS 10455380; the
same as JAERI-M 8998, Table 1). PARCS's own reference (§9.5, its Reference [24]) is not in
`Resources/`. With the lattice calculation's fission shares $s_k$ (§10.1) and the
ENDF/B-VII.1 recoverable energies per fission $\kappa_5$ = 193.405 MeV (0.0253 eV) and
$\kappa_8$ = 197.266 MeV (500 keV), $\bar\kappa=\sum_ks_k\kappa_k$:

$$
\zeta_{(k,i)}=\lambda_{k,i},\qquad
\alpha_{(k,i)}=\frac{s_k\,a_{k,i}}{\lambda_{k,i}\,\bar\kappa} .
\tag{12.4}
$$

At equilibrium group (k, i) releases $s_ka_{k,i}/\lambda_{k,i}$ MeV per fission of the node, the
infinite-operation limit of the standard's curve; dividing by $\bar\kappa$ makes it a
fraction of the fission energy of (12.1). The source constants are checked by summing them to
Schrock's Table 2:
$F(t,T)=\sum_ia_i\lambda_i^{-1}e^{-\lambda_it}(1-e^{-\lambda_iT})$ with Table 2's infinite
operating time $T=10^{13}$ s reproduces it within 0.018 % (U-235) and 0.048 % (U-238), the
rounding of its four digits. The groups start at equilibrium (§12.1, PARCS Eq. (9.17)); no
capture correction (the standard's G factor for neutron capture in fission products) is
applied. They are library data, not constants of the code. Marguet §15.6.4 describes the
underlying decay-heat physics.

## 13. Pin power reconstruction and detector response

### 13.1 Principle [PARCS]

PARCS §5.1; Dem §4.2 (list of reconstruction approaches). The nodal solution describes
homogenized nodes. The power of a fuel pin is recovered by modulation: a smooth intranodal
flux of the homogenized node times a form function that carries the heterogeneity of the
assembly (PARCS Eqs. (5.35)–(5.36)):

$$
p(x,y)=\sum_{g=1}^{2}\kappa\Sigma_{fg}\,\phi_g^\text{hom}(x,y)\,f_g(x,y),\qquad
f_g(x,y)=\frac{\kappa\Sigma_{fg}(x,y)\,\phi_g^\text{het}(x,y)}{\overline{\kappa\Sigma_{fg}}\ \overline{\phi_g}}\bigg|_\text{single assembly} .
\tag{13.1}
$$

The form functions are per pin and per group, from a single-assembly calculation with
reflective boundaries, where the homogeneous flux is flat. The assumption is that they hold
in the core (PARCS §5.1.5). SIMULATE-5 synthesizes its 1D, 2D submesh and 3D solutions with
CASMO form functions (S5 §2.4); this manual follows PARCS.

Reconstruction is a post-processing edit. It does not feed back on the nodal solution.

### 13.2 Intranodal flux equation [PARCS]

PARCS §5.1.2, Eqs. (5.1)–(5.6). Integrate the diffusion equation over the height of the
node. The axial leakage and, in a transient, the fixed source are assumed to have the radial
shape of the flux itself and become a pseudo-absorption:

$$
-\mathbf D\left(\frac{\partial^2}{\partial x^2}+\frac{\partial^2}{\partial y^2}\right)\boldsymbol\Phi(x,y)+\mathbf A'\boldsymbol\Phi(x,y)=\mathbf 0,\qquad
\mathbf A'=\mathbf A+\mathrm{diag}\!\left(\Sigma_{ps,g}\right),\quad
\Sigma_{ps,g}=\frac{\bar L_{g,z}-\bar S_g}{\bar\phi_g} .
\tag{13.2}
$$

$\bar L_{g,z}$ is the node-average axial leakage. $\bar S_g$ is zero at steady state; in a
transient it is whatever (11.10) adds to the leakage, with the opposite sign:
$\bar S_g\equiv\bar\ell_g-\bar\ell_g^\text{eff}$. With that definition the node balance with
$\mathbf A'$ holds for the node-average flux and the four radial face currents of the nodal
solution (PARCS Eq. (5.1) defines its source through the same balance).

### 13.3 Analytic expansion [PARCS]

PARCS §5.1.2.1, Eqs. (5.7)–(5.12). Diagonalize as in (5.17), now with $\mathbf A'$:
$\boldsymbol\Phi=\mathbf S\boldsymbol\Psi$ with modal fluxes $\Psi_0$, $\Psi_1$, each obeying
$\nabla^2\Psi_i=-B_i^2\Psi_i$. With $c$, $s$ the even and odd functions of §5.5 for the sign
of $B_i^2$, $\kappa=\sqrt{|B_i^2|}$ and $\tilde\kappa=\kappa/\sqrt2$, each mode is expanded
in eight functions that all satisfy its equation exactly:

$$
\begin{aligned}
\Psi(x,y)={}&a_1\,s(\kappa x)+a_2\,c(\kappa x)+a_3\,s(\kappa y)+a_4\,c(\kappa y)\\
&+a_5\,s(\tilde\kappa x)c(\tilde\kappa y)+a_6\,s(\tilde\kappa x)s(\tilde\kappa y)+a_7\,c(\tilde\kappa x)s(\tilde\kappa y)+a_8\,c(\tilde\kappa x)c(\tilde\kappa y).
\end{aligned}
\tag{13.3}
$$

The origin is the node centre. PARCS applies a lower bound to $\kappa$ in the even functions
to avoid the degenerate basis at $B^2\to0$ (PARCS text after Eq. (5.12)).

### 13.4 Constraints [PARCS]

Eight per mode, sixteen per node (PARCS §5.1.2.2, Eqs. (5.13)–(5.21)):

- the modal flux at the four corners, from the corner fluxes of §13.5 with the corner
  discontinuity factors $\boldsymbol\Gamma$ of the node (PARCS Eqs. (5.13), (5.22)):
  $\boldsymbol\Psi_c=\mathbf S^{-1}\boldsymbol\Gamma^{-1}\boldsymbol\Phi_c^\text{het}$;
- the face-average normal derivative of the modal flux on the four faces, from the nodal
  face currents (PARCS Eq. (5.14)):
  $\overline{\partial\boldsymbol\Psi/\partial u}=-\mathbf S^{-1}\mathbf D^{-1}\mathbf J_u$.

Currents, not surface fluxes, are imposed because they are what the node balance contains:
with them the reconstructed flux has the node-average flux of the nodal solution without a
further constraint (PARCS §5.1.1, §5.1.2.1). The 8×8 system separates by parity in x and y
into blocks of size 3 (even-even: $a_2,a_4,a_8$), 2 (odd in x: $a_1,a_5$), 2 (odd in y:
$a_3,a_7$) and 1 (odd-odd: $a_6$). PARCS gives the closed-form solution (PARCS Eq. (5.19)).
This manual specifies the system; the first implementation solves the small blocks
numerically, which is the same mathematics.

### 13.5 Corner fluxes: corner-point balance [PARCS]

PARCS §5.1.3, Eqs. (5.23)–(5.34). The corner fluxes are not nodal unknowns. They are
determined by requiring no net neutron source at each corner point: shrink a box around the
corner; the volume terms vanish with the box and the currents of the four surrounding nodes
must cancel. With $(\sigma_x,\sigma_y)$ the signs of the direction from the centre of node q
to the corner, the condition is (PARCS Eq. (5.24))

$$
\sum_{q=1}^{4}\left(\sigma_x^{q}\,\mathbf J_x^{q}+\sigma_y^{q}\,\mathbf J_y^{q}\right)\Big|_\text{corner}=\mathbf 0 .
\tag{13.4}
$$

Each term is the gradient of (13.3) at that corner, which through §13.4 is linear in the four
corner fluxes of node q and in its four face currents (PARCS Eqs. (5.25)–(5.33)). (13.4)
written for every corner of a radial plane is a sparse linear system for the heterogeneous
corner fluxes, each coupled to its eight neighbours, strongly diagonally dominant, solved by
Gauss–Seidel (PARCS Eq. (5.34), §5.1.3.2). Corners on the core boundary use the nodes that
exist, with the boundary condition of §4.2 supplying the missing relation [OURS; the PARCS
text treats interior corners only].

### 13.6 Sequence [PARCS]

PARCS §5.1.4. Per radial plane: (a) the modal parameters of every node; (b) the corner
balance system; (c) Gauss–Seidel for the corner fluxes; (d) the expansion coefficients of
every node; (e) the homogeneous flux averaged over each pin cell, then (13.1). Pin powers are
normalized so that their sum in a node equals the node power.

### 13.7 Detector response [PARCS]

PARCS §5.2, Eqs. (5.37)–(5.40). A detector in the instrument tube of assembly `l` responds as

$$
R=\sum_{g=1}^{2}\Sigma_{g}^{d}\,\phi_g^\text{hom}(x_d,y_d)\,f_g^{d},
\tag{13.5}
$$

with the reconstructed homogeneous flux at the detector position, a detector form function
(heterogeneous over homogeneous flux at that position) and a detector cross section, both
from the single-assembly calculation. The BEAVRS flux maps are U-235 fission-chamber signals
(BEAVRS §3.1), so $\Sigma^d$ is the U-235 fission cross section in the instrument thimble.
This edit is what the measured maps are compared with (§19.2).

### 13.8 Data

Form functions, corner discontinuity factors and detector data (data item L10). All of them
presuppose single-assembly calculations (decision O1).

## 14. Fuel rod heat conduction

### 14.1 Model [S5, PARCS]

Both codes solve the radial heat conduction equation for the average fuel rod of each node
(S5 §2.5; PARCS §10.1.13, §10.2.2). Axial conduction is neglected against radial conduction
(Dem §5.5; Kolev §2.2). With temperature-dependent properties (Dem Eq. (5.253); Kolev
Eq. (2.38)):

$$
\rho c_p(T)\,\frac{\partial T}{\partial t}=\frac1r\frac{\partial}{\partial r}\left(r\,k(T)\,\frac{\partial T}{\partial r}\right)+q'''(r,t).
\tag{14.1}
$$

One rod is solved per fuel node. Its regions are the pellet (radius $R_f$), the gap, and the
cladding ($R_{ci}$ to $R_{co}$).

### 14.2 Heat source [OURS]

The thermal power of node m is $P_T^m=V^mq_T^m$ with $q_T$ from (12.1). A fraction $\eta_c$
is deposited outside the pellets, in the coolant and the cladding, by gamma rays, the
electrons they set moving, and neutron slowing down; it enters the coolant directly. The rest
is released in the pellets of the $N_{fr}$ fuel rods of the node, uniformly over the pellet
cross section:

$$
q'^{\,m}=\frac{(1-\eta_c)\,P_T^m}{N_{fr}\,h_z^m},\qquad q'''^{\,m}=\frac{q'^{\,m}}{\pi R_f^2},\qquad
Q_\gamma^m=\eta_c\,P_T^m .
\tag{14.2}
$$

$\eta_c$ is an input. Neither reference document states its value [O10]. The DM1 sizing
campaign's photon run (A16 at the nominal state, ENDF/B-VII.1) gives 0.038: 0.028 in the
borated water and 0.010 in the Zircaloy, of the total heating. The cladding share is counted
in $\eta_c$ because it leaves the pellet; at steady state it reaches the coolant through the
cladding anyway, and putting it in the coolant directly keeps it out of the pellet
temperatures (about 6 K at the centreline). (Changed 2026-12-01, the Captain's decision; was:
deposited directly in the coolant, of the order of 0.02 to 0.03.) A radially uniform source
is adequate for fresh fuel; the rim peaking of burnt fuel belongs with depletion.

### 14.3 Radial mesh [OURS]

Kolev §2.2, Eqs. (2.39)–(2.41) and Dem §5.5, Figure 5.6 both use rings of equal volume with
the temperature located at the radius that splits a ring into equal areas. This manual keeps
that mesh and writes it in the variable $s=r^2$, in which it is uniform:

$$
s_{i+1/2}=\frac{i}{N_f}R_f^2\ \ (i=0,\dots,N_f),\qquad s_i=\tfrac12\left(s_{i-1/2}+s_{i+1/2}\right),\qquad A_i=\pi\left(s_{i+1/2}-s_{i-1/2}\right).
\tag{14.3}
$$

The cladding has $N_c$ rings of equal area between $R_{ci}^2$ and $R_{co}^2$ with nodes
defined the same way. The gap stores no heat (Kolev §2.2, list of assumptions).

### 14.4 Discrete equations [OURS]

In the variable s, (14.1) is
$\rho c_p\,\partial_tT=4\,\partial_s\!\left(s\,k\,\partial_sT\right)+q'''$ and the heat flow
per unit length through radius r is $-4\pi ks\,\partial_sT$. Integrating over ring i:

$$
(\rho c_p)_iA_i\frac{dT_i}{dt}=q'''_iA_i+K_{i-1/2}\left(T_{i-1}-T_i\right)-K_{i+1/2}\left(T_i-T_{i+1}\right),\qquad K_{1/2}=0 .
\tag{14.4}
$$

Between two pellet rings:

$$
K_{i+1/2}=\frac{4\pi\,k_{i+1/2}\,s_{i+1/2}}{s_{i+1}-s_i},\qquad
k_{i+1/2}=\frac{s_{i+1}-s_i}{\dfrac{s_{i+1/2}-s_i}{k_i}+\dfrac{s_{i+1}-s_{i+1/2}}{k_{i+1}}} .
\tag{14.5}
$$

With constant conductivity and uniform source the steady solution is linear in s, so (14.5)
reproduces it exactly for any $N_f$; with $k(T)$ the scheme is second order (§19.1 item 5).
The logarithmic resistance form, which is exact for a source-free shell (Kolev
Eqs. (2.20)–(2.24)), is used where there is no source. Between two cladding rings at radii
$r_j=\sqrt{s_j}$:

$$
K_{j+1/2}=2\pi\left[\frac{\ln(r_{j+1/2}/r_j)}{k_j}+\frac{\ln(r_{j+1}/r_{j+1/2})}{k_{j+1}}\right]^{-1}.
\tag{14.6}
$$

From the outermost pellet ring $N_f$ across the gap to the first cladding ring, with the gap
conductance $h_\text{gap}$ referred to the pellet surface:

$$
\frac{1}{K_\text{gap}}=\frac{R_f^2-s_{N_f}}{4\pi k_{N_f}R_f^2}+\frac{1}{2\pi R_fh_\text{gap}}+\frac{\ln(r_{c,1}/R_{ci})}{2\pi k_{c,1}} .
\tag{14.7}
$$

From the outermost cladding ring to the coolant at bulk temperature $T_b$ with wall heat
transfer coefficient $h_w$ (§16.3):

$$
\frac{1}{K_w}=\frac{\ln(R_{co}/r_{c,N_c})}{2\pi k_{c,N_c}}+\frac{1}{2\pi R_{co}h_w},\qquad
q'_w=K_w\left(T_{c,N_c}-T_b\right),\qquad q''_w=\frac{q'_w}{2\pi R_{co}} .
\tag{14.8}
$$

Derived temperatures:

$$
T_{cl}=T_1+\frac{K_{3/2}\left(T_1-T_2\right)s_1}{4k_1A_1},\qquad
T_{fs}=T_{N_f}-\frac{q'_\text{gap}\left(R_f^2-s_{N_f}\right)}{4\pi k_{N_f}R_f^2},\qquad
T_w=T_b+\frac{q''_w}{h_w},\qquad
\bar T_f=\frac{1}{N_f}\sum_{i=1}^{N_f}T_i ,
\tag{14.9}
$$

with $q'_\text{gap}=K_\text{gap}(T_{N_f}-T_{c,1})$: centreline, pellet surface, cladding outer
surface and pellet average. The centreline value continues the profile of the first ring,
linear in s, with the slope set by the heat actually leaving that ring. At steady state
that heat is $q'''_1A_1$ and the expression is Kolev's Eq. (2.5); for a flat profile it
gives $T_{cl}=T_1$. Writing it with the source $q'''_1$ instead would add a term
proportional to the instantaneous power to the Doppler temperature in a transient (critique
`02-thermal-hydraulics-loop-coupling.md`, T-1). With $N_f=1$ the heat leaving is
$q'_\text{gap}$. The cladding inner surface temperature, needed by the gas-gap model of §14.8,
continues the profile of the first cladding ring in the same way [OURS]:
$T_{ci}=T_{c,1}+q'_\text{gap}\ln(r_{c,1}/R_{ci})/(2\pi k_{c,1})$.

### 14.5 Time integration [OURS]

(14.4) is a tridiagonal system. Steady state: time derivative zero. Transient: theta method
with the same θ convention as (11.1), default fully implicit, which is unconditionally
stable (Dem §5.5, Eqs. (5.276)–(5.293)). Properties are evaluated at the latest temperatures
and the solve is repeated until the largest temperature change is below a tolerance.

**Heat storage [OURS, 2026-12-28].** With $H(T)=\int\rho c_p\,dT$ the step of ring i reads

$$
A_i\,\frac{H(T_i^n)-H(T_i^{n-1})}{\Delta t_n}=\theta R_i^{\,n}+(1-\theta)R_i^{\,n-1},
\tag{14.11}
$$

with $R_i$ the right-hand side of (14.4). Summed over rings and steps the left side is the change of stored heat itself, so energy balances
with temperature-dependent heat capacities; $(\rho c_p)^n(T^n-T^{n-1})$ would not. Solved with the secant capacity
$[H(T^p)-H(T^{n-1})]/(T^p-T^{n-1})$ of the last iterate, or, when the two are closer than 0.1 K, with the mean of $\rho c_p$ between them by Simpson's rule (relative error below $10^{-13}$ where $\rho c_p$ is smooth, up to $2\times10^{-5}$ of the step's stored heat in a ring that crosses a bound of its correlation in such a step).
The mass of a ring is constant: $\rho$ is the cold density, the pellet's $(1-P)\rho_\text{TD}$.
The conductance of a gas gap is taken at the surface temperatures that the ring temperatures and the gap's own heat flow give; the steady root of §14.8 uses the rod's power, which in time is not the heat that crosses the gap.

At steady state the heat reaching the coolant equals the heat generated regardless of the
conduction solution: $q'_w=q'$. The channel solution therefore does not depend on the fuel
model at steady state, and the fuel model only sets the temperatures.

### 14.6 Doppler temperature [PARCS]

PARCS Eq. (9.3):

$$
T_D=\omega_D\,T_{cl}+(1-\omega_D)\,T_{fs} .
\tag{14.10}
$$

$\omega_D$ is an input; the PARCS manual gives no value. The purpose is one temperature that,
put uniformly into the lattice calculation, gives the resonance absorption of the real
profile (Marguet §6.8). Two candidates are offered: (14.10), and the volume average
$\bar T_f$ of (14.9). For a parabolic profile $\bar T_f$ equals (14.10) with
$\omega_D=\tfrac12$. Decision O9 fixes the default: $\omega_D=0.42$, from lattice calculations
with a ring-wise steady pellet profile and windowed multipole data matched on uniform-temperature
runs, $0.4225\pm0.0106$ over centre-to-surface rises of 300–900 K for two enrichments, fresh
fuel (DM1 plan §6 DM1.2; data submodule `dm1_sizing/SIZING_ANALYSIS.md` §9).

### 14.7 Material properties

Properties are selectable correlations of temperature. Defaults, all from `Resources/`:

| Property | Correlation | Source |
|---|---|---|
| UO₂ conductivity | $k=\left(6.8337\times10^{-2}+1.6693\times10^{-4}T+3.1886\times10^{-8}T^2\right)^{-1}+1.2783\times10^{-1}\,T\,\exp\!\left[-1.1608/(8.6144\times10^{-5}T)\right]$ W m⁻¹ K⁻¹, T < 2670 K, times the porosity factor $1-2.5\,P$ | Kolev Eqs. (17.2.34), (17.2.36); Fink et al. (1981) |
| UO₂ of the NEACRP benchmark, conductivity and specific heat; for that benchmark only | $k=1.05+2150/(T-73.15)$ W m⁻¹ K⁻¹, no porosity factor; $c_p=162.3+0.3038\,T-2.391\times10^{-4}T^2+6.404\times10^{-8}T^3$ J kg⁻¹ K⁻¹; taken from 300 to 3113 K [OURS: no range is given] | NEACRP-L-335 (Rev. 1) §2.7 |
| UO₂ specific heat | $c_p=\dfrac{K_1\theta^2e^{\theta/T}}{T^2(e^{\theta/T}-1)^2}+K_2T+\dfrac{Y}{2}\dfrac{K_3E_D}{RT^2}e^{-E_D/RT}$, $K_1$ = 296.7 J kg⁻¹ K⁻¹, $K_2$ = 2.43×10⁻² J kg⁻¹ K⁻², $K_3$ = 8.745×10⁷ J kg⁻¹, θ = 535.285 K, $E_D$ = 1.577×10⁵ J mol⁻¹, R = 8.3143 J mol⁻¹ K⁻¹, Y = 2, from 300 K to melting | MATPRO-11 (NUREG/CR-0497) Eq. (A-1.1), Table A-1.I; Kolev Eq. (17.2.6), Table 17.2.1 (misprinted θ) |
| Zircaloy volumetric heat capacity | $\rho c_p=1.673\times10^{6}+721.6\,T$ J m⁻³ K⁻¹, 300 < T < 1090 K | Kolev §17.5.1.1; Kelly et al. (1981) |
| Zircaloy conductivity | $k=7.51+c_1T-1.45\times10^{-5}T^2+7.67\times10^{-9}T^3$ W m⁻¹ K⁻¹, 300 < T < 1800 K | MATPRO-11 (NUREG/CR-0497, 1979) §B-2.1.1 Eq. (B-2.1); Kolev §17.5.1.6 (misprinted $c_1$); Kelly et al. (1981) |

Kolev prints $c_1=9.09\times10^{-2}$ in the zircaloy conductivity. That gives 58 W m⁻¹ K⁻¹ at
600 K, three times Kolev's own value for zirconium at that temperature (Eq. (17.5.23): about
19). The MATPRO value is $c_1=2.09\times10^{-2}$, which gives 16.5 W m⁻¹ K⁻¹; it is confirmed in
MATPRO-11 (NUREG/CR-0497, 1979, §B-2.1.1, Eq. (B-2.1)) and in the SCDAP/RELAP5/MOD2 MATPRO
(NUREG/CR-5273 Vol. 4, 1990, §4.4.1, Eq. (4.4-1)), both stating the fit for T < 2098 K on
data up to about 1800 K with a standard deviation of 1.01 W m⁻¹ K⁻¹ [O11]. Each correlation carries its validity range; a
temperature outside it is evaluated at the nearest bound and counted (a property clamp; §7.2
clamps the same way). Pellet density is an input (BEAVRS §2.4 gives the fuel densities); the
porosity is $P=1-\rho/\rho_\text{TD}$ with the theoretical density of Kolev Eq. (17.2.30) at
293.15 K, $\rho_\text{TD}=10\,971$ kg m⁻³. For the BEAVRS fuels of 1.6, 2.4 and 3.1 % this gives
$P=0.0600$, $0.0614$, $0.0610$ (milestone 2 plan §1.3). Appendix D lists the property set of the
NEACRP benchmarks, needed to reproduce published PARCS results.

### 14.8 Gap conductance

Default: a constant $h_\text{gap}$ from input. Optional model (Kolev §2.1, items (e)–(g)):
conduction through the fill gas over an effective gap width plus radiation between the two
surfaces,
$h_\text{gap}=k_\text{gas}/\delta_\text{eff}+\sigma\left(T_{fs}^4-T_{ci}^4\right)/\left[\left(1/\varepsilon_f+1/\varepsilon_c-1\right)\left(T_{fs}-T_{ci}\right)\right]$,
with the gas-mixture conductivity of Kolev's item (g): the pure-gas conductivities
$\lambda_i=\lambda_{0,i}T_g^{m_i}$ of Kolev Table 2.5 for helium, argon, nitrogen, xenon and
krypton, combined by Mason and Saxena. The radiation term is evaluated as
$\sigma(T_{fs}^2+T_{ci}^2)(T_{fs}+T_{ci})/(1/\varepsilon_f+1/\varepsilon_c-1)$, which is the
same quantity without the division by $T_{fs}-T_{ci}$; σ is the CODATA value (Kolev rounds it
to $5.7\times10^{-8}$); $\varepsilon_f=0.8$ and $\varepsilon_c=0.9$ are Kolev's values and the
defaults. The gas conductivity is taken at $T_g=\tfrac12(T_{fs}+T_{ci})$ [OURS]; Kolev does not
say. $\delta_\text{eff}$ is an input. Gap closure, thermal expansion, fission-gas release and
the other burnup effects on the gap (Dem §5.6) are out of scope. BEAVRS uses the constant
$10^4$ W m⁻² K⁻¹, the PARCS default; the open helium gap of the gas-gap model gives about a
third of it (milestone 2 plan §8.1, MC-9).

In the steady iteration the gas-gap $h_\text{gap}$ is not lagged [OURS]. The gap carries $q'$ at
steady state, so $T_{ci}$ follows from the wall and cladding conductances alone, and
$h_\text{gap}$ is the root in $T_{fs}$ of $(T_{fs}-T_{ci})\,h_\text{gap}(T_{fs},T_{ci})=q'/(2\pi R_f)$,
found by bisection on a bracket starting at $T_{ci}$. With $h_\text{gap}$ taken from the previous
iterate instead, the update of $T_{fs}$ is a contraction only while
$\Delta T_\text{gap}\,\partial h_\text{gap}/\partial T_{fs}<h_\text{gap}$; xenon- or krypton-rich
fills at nominal power violate it, and the iteration cycles (milestone 2 plan, 2.3 review
ledger, FR-P1).

## 15. Core coolant channels

### 15.1 Channels [S5]

One channel per fuel assembly, with the axial cells of the neutronic nodes (`VISION.md`
§2.2; S5 §2.5; Dem §5.6). A channel is described by its flow area $A$, wetted perimeter
$P_w$, heated perimeter $P_h$, hydraulic diameter $D_h=4A/P_w$ and loss coefficients. For a
17×17 assembly these follow from the pitch, the rod and tube radii and the counts. As an
illustration with BEAVRS dimensions (BEAVRS §2.2: assembly pitch 21.50364 cm, 264 fuel rods of
outer radius 0.45720 cm, 25 tubes of outer radius 0.60198 cm): $A\approx261$ cm².

A fraction of the core flow bypasses the heated channels (BEAVRS Table 1: 5 %). The bypass is
one unheated channel that receives its share of $Q_\gamma$ only if the input says so.

### 15.2 Conservation equations [S5]

SIMULATE-5 solves four equations per axial node: total mixture mass, steam mass, mixture
enthalpy and mixture momentum, with a drift-flux model for the void fraction (S5 §2.5). The
paper prints none of them. They are written here in the form of Dem §5.3.b,
Eqs. (5.161)–(5.175), for one-dimensional upward flow (Dem §5.4, Eqs. (5.206)–(5.208)).

Definitions, with subscripts f for liquid and g for vapour, void fraction α, phase
velocities $v_f$, $v_g$:

$$
\rho_m=\alpha\rho_g+(1-\alpha)\rho_f,\qquad
G=\alpha\rho_gv_g+(1-\alpha)\rho_fv_f,\qquad
x=\frac{\alpha\rho_gv_g}{G},
\tag{15.1}
$$

$$
h_m=\frac{\alpha\rho_gh_g+(1-\alpha)\rho_fh_f}{\rho_m},\qquad
h^{+}=x\,h_g+(1-x)\,h_f,\qquad
\frac{1}{\rho^{+}}=\frac{x^2}{\alpha\rho_g}+\frac{(1-x)^2}{(1-\alpha)\rho_f} .
\tag{15.2}
$$

$h_m$ is the enthalpy stored in a volume, $h^+$ the enthalpy carried by the flow, $\rho^+$ the
momentum density. In single-phase flow $\alpha=x=0$ and $\rho_m=\rho^+=\rho$,
$h_m=h^+=h$. For a channel of constant area, z upward:

$$
\frac{\partial\rho_m}{\partial t}+\frac{\partial G}{\partial z}=-\frac1A\sum_jw_{ij},
\tag{15.3}
$$

$$
\frac{\partial(\alpha\rho_g)}{\partial t}+\frac{\partial(\alpha\rho_gv_g)}{\partial z}=\Gamma_g ,
\tag{15.4}
$$

$$
\frac{\partial(\rho_mh_m)}{\partial t}+\frac{\partial(Gh^{+})}{\partial z}=\frac{q'_\text{ch}}{A}+\frac{\partial p}{\partial t}-\frac1A\sum_j\left[w_{ij}h^{*}+w'_{ij}\left(h_i-h_j\right)\right],
\tag{15.5}
$$

$$
\frac{\partial G}{\partial t}+\frac{\partial}{\partial z}\!\left(\frac{G^2}{\rho^{+}}\right)=-\frac{\partial p}{\partial z}-\rho_mg-\left[\frac{f}{D_h}+\sum_sK_s\,\delta(z-z_s)\right]\Phi_{lo}^2\,\frac{G|G|}{2\rho_f}-\frac1A\sum_j\left[w_{ij}u^{*}+f_Tw'_{ij}\left(u_i-u_j\right)\right].
\tag{15.6}
$$

$q'_\text{ch}$ is the heat entering the coolant per unit length of channel: $N_{fr}q'_w$ from
(14.8) plus the direct deposition $Q_\gamma/h_z$ of (14.2). $\Gamma_g$ is the vapour
generation rate per unit volume. $f$ is the Darcy friction factor, $\Phi^2_{lo}$ the two-phase
multiplier, $K_s$ the loss coefficient of the spacer grid or nozzle at $z_s$. The sums over j
are the cross-flow terms of §15.9; they vanish for closed channels. Kinetic and potential
energy and viscous dissipation are neglected in (15.5), as in Dem §5.3.b.

### 15.3 Void fraction and vapour generation [S5]

**Drift flux** (Dem Eqs. (5.178)–(5.192); Kolev §3.5; Zuber and Findlay). With the volumetric
flux $j=G\left[x/\rho_g+(1-x)/\rho_f\right]$, distribution parameter $C_0$ and drift velocity
$V_{gj}$:

$$
v_g=C_0\,j+V_{gj}\quad\Longrightarrow\quad
\alpha=\frac{x/\rho_g}{C_0\left[x/\rho_g+(1-x)/\rho_f\right]+V_{gj}/G} .
\tag{15.7}
$$

$C_0=1$, $V_{gj}=0$ is the homogeneous model. $C_0$ and $V_{gj}$ come from a selectable
correlation (§16.4).

**Vapour generation.** Two levels:

- *Equilibrium.* The phases are saturated at the local pressure, the flow quality equals the
  thermodynamic quality $x_e=(h^+-h_f^\text{sat})/h_{fg}$ limited to [0, 1], and (15.4) is not
  solved. With (15.7) this is a three-equation mixture model; with $C_0=1$, $V_{gj}=0$ it is
  the homogeneous equilibrium model of Dem §5.3.c.
- *Subcooled boiling.* Vapour exists while the bulk liquid is still subcooled. The point of
  net vapour generation and the flow quality beyond it come from the closure of §16.4, and
  (15.4) is solved in a transient. This is SIMULATE-5's four-equation level.

A PWR at power operates single-phase with at most local subcooled boiling. The first
implementation (stage 2 of `VISION.md` §7) is the single-phase limit with the equilibrium
model as the fallback; the subcooled-boiling level comes with stage 6.

### 15.4 Steady state of a closed channel [OURS]

Cells k = 1…K from the bottom, edges $k\pm\tfrac12$, inlet edge $\tfrac12$. With $W=GA$
constant along the channel and $Q_k$ the heat entering the coolant of cell k:

$$
W\left(h^{+}_{k+1/2}-h^{+}_{k-1/2}\right)=Q_k,\qquad Q_k=N_{fr}\,q'_{w,k}\,\Delta z_k+Q_{\gamma,k} .
\tag{15.8}
$$

$$
p_{k-1/2}-p_{k+1/2}=G^2\left(\frac{1}{\rho^{+}_{k+1/2}}-\frac{1}{\rho^{+}_{k-1/2}}\right)+\bar\rho_{m,k}\,g\,\Delta z_k+\left[\frac{f_k\,\Delta z_k}{D_h}+\sum_{s\in k}K_s\right]\Phi^2_{lo,k}\,\frac{G|G|}{2\bar\rho_{f,k}} .
\tag{15.9}
$$

The four terms are acceleration, gravity, friction and form loss. Barred quantities are
evaluated at the cell-average state (§15.6). (15.8) is marched upward from the inlet
enthalpy; (15.9) then gives the pressure profile from the outlet pressure downward. The
properties in (15.8) depend weakly on the pressure, so the two sweeps are repeated until the
pressure profile stops changing.

### 15.5 Transient of a closed channel [OURS]

Finite volumes with donor-cell (upwind) advection, implicit in time (Dem §5.4,
Eqs. (5.217)–(5.233): the upwind implicit scheme is unconditionally stable). Cell k carries
its mean state $\bar h_k$, $\bar\rho_k$; what leaves it follows from (15.11a). For upward flow:

$$
A\,\Delta z_k\,\frac{\bar\rho_k^{\,n}-\bar\rho_k^{\,n-1}}{\Delta t}+W_{k+1/2}^{\,n}-W_{k-1/2}^{\,n}=0,
\tag{15.10}
$$

$$
A\,\Delta z_k\,\frac{(\bar\rho\bar h)_k^{\,n}-(\bar\rho\bar h)_k^{\,n-1}}{\Delta t}+W_{k+1/2}^{\,n}h_{k+1/2}^{+,n}-W_{k-1/2}^{\,n}h_{k-1/2}^{+,n}=Q_k^{\,n}+A\,\Delta z_k\frac{p^{\,n}-p^{\,n-1}}{\Delta t},
\tag{15.11}
$$

with $h^+_{k+1/2}$ the enthalpy that crosses the upper edge.

**What leaves a cell [OURS, 2026-12-28].** With $h^+_{k+1/2}=\bar h_k$, the plain donor cell, the steady state of (15.11) differs from (15.8) with (15.13) by half a cell's
heat rise, and a transient would drift from its start. The heat of a cell raises the enthalpy linearly along it, so half of the rise lies downstream of its mean:

$$
W_{k+1/2}h^{+}_{k+1/2}=W_{k+1/2}\bar h_k+\tfrac12Q_k,\qquad h^{+}_{1/2}=h_\text{in}.
\tag{15.11a}
$$

The steady state of (15.10), (15.11) and (15.11a) is then exactly (15.8) with the mean (15.13). Without heat this is the donor cell. The sum over the cells still
telescopes. Subtracting $\bar h_k^n$ times (15.10) from (15.11) leaves one linear equation, solved from the inlet upward:

$$
\bar h_k^{\,n}=\frac{\dfrac{A\Delta z_k\bar\rho_k^{\,n-1}}{\Delta t}\bar h_k^{\,n-1}+W_{k-1/2}^{\,n}h^{+,n}_{k-1/2}+\tfrac12Q_k^{\,n}+A\Delta z_k\dfrac{p^{\,n}-p^{\,n-1}}{\Delta t}}{\dfrac{A\Delta z_k\bar\rho_k^{\,n-1}}{\Delta t}+W_{k-1/2}^{\,n}},
\tag{15.11b}
$$

after which $\bar\rho_k^n=\rho(p_k^n,\bar h_k^n)$ and (15.10) gives $W_{k+1/2}^n$. The weights are positive and add up to one: no step size oscillates or grows. Upward flow only;
a flow that is not positive stops the solve (§15.10).

**Pressure.** Density and enthalpy are evaluated at a pressure that varies in space only
through the steady profile and in time only through the system pressure $p_\text{sys}(t)$
(§17.3). Sound waves are thereby filtered out, and the time step is not limited by the
sonic Courant number (Dem §5.4 discusses that limit). The choice is recorded in §20.3.

**Momentum.** (15.6) is integrated over the channel height. With
$G_k=(W_{k-1/2}+W_{k+1/2})/(2A)$:

$$
\Delta p_i\equiv p_\text{in}-p_\text{out}=\sum_k\Delta z_k\frac{G_k^{\,n}-G_k^{\,n-1}}{\Delta t}+\left[\frac{G^2}{\rho^{+}}\right]_\text{out}-\left[\frac{G^2}{\rho^{+}}\right]_\text{in}+\sum_k\left(\text{gravity}+\text{friction}+\text{form}\right)_k ,
\tag{15.12}
$$

with the last sum as in (15.9). (15.12) relates the pressure drop of channel i to its inlet
flow and feeds the flow distribution of §15.8.

### 15.6 What the neutronics and the fuel rod receive [OURS]

The mean state of a cell, not the one that leaves it. The outlet state used directly as the node
state would bias the moderator temperature by half the temperature rise of a node, about
1 K for BEAVRS at full power, which is not negligible against a moderator coefficient of
tens of pcm per kelvin. The node-average state is therefore taken at the mean of the inlet
and outlet enthalpies of the cell:

$$
\bar h_k=\tfrac12\left(h^{+}_{k-1/2}+h^{+}_{k+1/2}\right),\qquad T_{m,k}=T(p_k,\bar h_k),\qquad \rho_{m,k}=\rho(p_k,\bar h_k),
\tag{15.13}
$$

in single-phase flow, and correspondingly with (15.1) and the void fraction at $\bar h_k$ in
two-phase flow. If the flow in a cell is downward, $h^{+}_{k-1/2}$ is replaced by the state of
the cell above, the donor. $T_b$ in (14.8) and the properties in the correlations of §16
use the same state. At steady state this is the box (edge-centred) scheme and is second
order in the axial mesh. In a transient $\bar h_k$ is that of (15.11b), of which (15.13) is the steady value.

### 15.7 Boron transport [OURS]

Boron is a passive scalar carried by the liquid. With $C$ the boron mass fraction in ppm:

$$
\frac{\partial(\rho_mC)}{\partial t}+\frac{\partial(GC)}{\partial z}=0,
\qquad
A\,\Delta z_k\frac{(\rho_mC)_k^{\,n}-(\rho_mC)_k^{\,n-1}}{\Delta t}+W_{k+1/2}^{\,n}C_k^{\,n}-W_{k-1/2}^{\,n}C_{k-1}^{\,n}=0 .
\tag{15.14}
$$

The node value for the cross sections is $C_k$, the boron of the water in the cell, as the enthalpy of an unheated cell is what leaves it (15.11). Changed 2026-12-30, when built (4.7); was $\tfrac12(C_{k-1}+C_k)$, which is not what the balance puts into the cell. With the mass balance (15.10) taken out,
$C_k^n=C_k^{n-1}+W_{k-1/2}\,(C_{k-1}^n-C_k^{n-1})/(M_k^{n-1}/\Delta t+W_{k-1/2})$ with $M_k=A\Delta z_k\rho_k$: uniform boron stays uniform to round-off whatever the flows do. In a cell with steam $C$ counts the mass of water and steam together. At a reflector node the boron is that of the coolant next to it (§18.1). The upwind scheme
smears a boron front over a growing number of cells; this is numerical diffusion, not mixing,
and its size has to be shown by axial and time-step refinement for every boron transient
that is reported. Neither reference code transports boron; both take it as input.

### 15.8 Flow distribution between channels [OURS]

All channels connect the same lower and upper plenum, so they share one pressure drop. Given
the total flow through the heated channels and the bypass:

$$
\Delta p_i\left(W_{\text{in},i}\right)=\Delta p_\text{core}\ \ \forall i,\qquad\sum_iW_{\text{in},i}=W_\text{core} ,
\tag{15.15}
$$

with $\Delta p_i$ from (15.9) at steady state and (15.12) in a transient, including the inlet
and outlet loss coefficients of each channel. The unknowns are the inlet flows and
$\Delta p_\text{core}$; Newton's method with a bordered diagonal Jacobian. A uniform inlet
flow distribution is available as an option for comparison with codes that assume it.

### 15.9 Cross flow between assemblies [S5]

Optional (`VISION.md` §2.2). SIMULATE-5 treats assembly cross flow "by solving the axial and
lateral momentum equations as in COBRA IIIC" (S5 §2.5; its reference 6, Rowe, BNWL-1695, is
not in `Resources/`). The structure, for the gap between channels i and j of width $s_{ij}$
and centroid distance $l_{ij}$:

- a diversion cross flow $w_{ij}$ (kg m⁻¹ s⁻¹, positive from i to j), which carries mass,
  the donor enthalpy $h^*$ and the donor axial velocity $u^*$ in (15.3), (15.5), (15.6);
- a turbulent mixing flow $w'_{ij}=\beta_\text{mix}\,s_{ij}\,\bar G$, which exchanges energy
  and momentum but no net mass;
- a lateral momentum equation that drives $w_{ij}$ by the pressure difference of the two
  channels against a gap resistance:

$$
\frac{\partial w_{ij}}{\partial t}+\frac{\partial(u^{*}w_{ij})}{\partial z}=\frac{s_{ij}}{l_{ij}}\left(p_i-p_j\right)-K_G\,\frac{|w_{ij}|\,w_{ij}}{2\,\rho^{*}s_{ij}\,l_{ij}} .
\tag{15.16}
$$

(15.16) is written from memory of the COBRA-IIIC formulation **(not in Resources; verify
before coding)**. With cross flow the channels can no longer be marched one at a time: all
channels of an axial level are coupled through (15.16) and the level is solved as one system.
The mixing coefficient $\beta_\text{mix}$, the gap resistance $K_G$ and $f_T$ are inputs.
This is stage 6 of `VISION.md` §7.

### 15.10 Validity [OURS]

The channel model covers single-phase liquid and low-quality two-phase flow below the
critical heat flux. It has no post-CHF heat transfer, no flow reversal beyond the donor
switch, no counter-current flow. A run that leaves this envelope must stop with a clear
message; §16.5 provides the monitor.

## 16. Water properties and closure correlations

### 16.1 Water and steam properties [OURS]

IAPWS-IF97 (`VISION.md` §2.2; SIMULATE-5 uses the NIST/ASME library, S5 §2.5). The
formulation and its coefficient tables are not in `Resources/`; they are taken from the
IAPWS release itself. Needed:

| Function | Region | Use |
|---|---|---|
| $\rho$, $h$, $c_p$ from $(p,T)$ | 1 (liquid), 2 (vapour) | Initialization, correlations |
| $T(p,h)$ backward equation, then $\rho(p,T)$ | 1, 2 | The channel and loop equations carry $(p,h)$ |
| $T_\text{sat}(p)$, $p_\text{sat}(T)$ | 4 | Saturation, boiling tests |
| Saturated $h_f$, $h_g$, $\rho_f$, $\rho_g$ | 1 and 2 at saturation | Two-phase closure |
| Viscosity, thermal conductivity, surface tension | IAPWS transport releases | Reynolds and Prandtl numbers, drift flux |

Regions 1, 2 and 4 cover a PWR primary system up to 16.5 MPa and 623 K. Since 4.6 region 3 is
included: above 623.15 K, on the high-pressure side of the border B23 (IF97 Eqs. (5), (6)), the basic
equation (28) gives pressure and enthalpy from density and temperature and is solved for the density
by Newton's method, liquid or vapour by $p_\text{sat}(T)$. The limits are 20 MPa and 673.15 K; beyond them
the code reports an error. The backward equation $T(p,h)$ is not exactly consistent with the forward
equations; the residual is removed by one Newton step on $h(p,T)$ so that energy balances
close to round-off.

### 16.2 Wall friction and form losses

Single-phase Darcy friction factor: $f=64/\mathrm{Re}$ in laminar flow and
$f=a\,\mathrm{Re}^{-b}$ in turbulent flow, the larger of the two, with
$\mathrm{Re}=GD_h/\mu$. The defaults $a=0.184$, $b=0.2$ are four times McAdams' Fanning factor
$0.046\,\mathrm{Re}^{-0.2}$ (McAdams, *Heat Transmission*, 2nd ed., 1942, Ch. V, Eq. (9a),
p. 119), which he states for $5000<\mathrm{Re}<200\,000$; for non-circular sections he uses
the equivalent diameter $4r_h$ (p. 123). The BEAVRS channel at full flow runs at about
$\mathrm{Re}=4.5\times10^5$, where (9a) lies 2 % above Koo's smooth-tube law, McAdams
Eq. (9), $f/4=0.00140+0.125\,\mathrm{Re}^{-0.32}$, fitted for $3000<\mathrm{Re}<3\times10^6$.
Kolev §5.2 gives Rehme's bundle friction law as the alternative for rod bundles. CTF, the
subchannel code of VERA, offers the same form with $a=0.204$, $b=0.2$, citing McAdams' first
edition of 1933 (CTF Theory Manual 4.4, Table 4), and VERA's default selects it; at
$\mathrm{Re}=4.5\times10^5$ it gives $f=0.0151$ against 0.0136 from (9a), 11 % more. The
BEAVRS input uses $a=0.204$ because the VERA loss coefficients below were used with it
(decided 2026-12-05); the code default stays (9a). Spacer-grid and nozzle loss coefficients
$K_s$ are inputs;
BEAVRS specifies the grid geometry (BEAVRS §2.2.2) but no loss coefficients [O12]. Open
sources found (2026-12-05): the public VERA Watts Bar Unit 1 inputs (CASL VERAin, progression
problems 6 and 7) give 0.9070 for the Inconel end grids and 0.9065 for the Zircaloy mixing-vane
grids, of undocumented provenance (the VERA specification CASL-U-2012-0131-004 gives the grid
geometry only); the PSBT specification (NEA/NSC/DOC(2012)1, Table 18) gives 0.4, 0.7 and 1.0
for simple, non-mixing-vane and mixing-vane spacers of its 5×5 test bundle. No open source
gives assembly nozzle coefficients; VERA's PWR inputs leave them at their default 0. The VERA
values and nozzle coefficients of 0 are adopted for BEAVRS (approved 2026-12-05) and revisited
if the results disagree with published data.

Two-phase multiplier: homogeneous by default,
$\Phi^2_{lo}=1+x\left(\rho_f/\rho_g-1\right)$, consistent with the equilibrium model; the
Friedel and Martinelli–Nelson multipliers discussed in Kolev §3.2 and §5.3 are stage-6
options.

### 16.3 Wall heat transfer

Single-phase forced convection, Dittus–Boelter (Kolev Eq. (3.73)). The form with 0.023 and
$\mathrm{Pr}^{0.4}$ is McAdams' (1942, Ch. VII, Eq. (4c), p. 168), not Dittus and Boelter's
own 1930 coefficients (Winterton, Int. J. Heat Mass Transfer 41 (1998) 809). For annuli
McAdams recommends the equivalent diameter from the total wetted perimeter, his Eq. (24),
over the heated-perimeter one, Eq. (23), which he calls Nusselt's conservative procedure
(p. 200). At fixed mass flux $h_w\propto D^{-0.2}$, so the heated diameter, 12 % larger in
BEAVRS, lowers $h_w$ by 2.4 %:

$$
h_w=0.023\,\mathrm{Re}^{0.8}\,\mathrm{Pr}^{0.4}\,\frac{k_l}{D_h} .
\tag{16.1}
$$

Nucleate boiling, Thom (Kolev Eq. (3.77)), with $p$ in Pa, $q''$ in W m⁻² and temperatures
in K, from data at 750–2000 psi, 5.17–13.79 MPa (Thom et al. 1965, as cited in CTF Theory
Manual 4.4, §12.8):

$$
q''_w=1942\,\exp\!\left(\frac{p}{4.35\times10^{6}}\right)\left(T_w-T_\text{sat}\right)^2 .
\tag{16.2}
$$

The wall temperature is the lower of the two that carry the heat flux: the convective one
from (16.1) and, once it exceeds $T_\text{sat}$, the boiling one from (16.2). The switch
between them marks the onset of nucleate boiling. The Chen correlation (Kolev §3.10,
Eqs. (3.94)–(3.96)) is the stage-6 alternative that blends both mechanisms. In the fuel rod
model the result enters as an effective $h_w=q''_w/(T_w-T_b)$ in (14.8). (16.1) is written
with the hydraulic diameter, the usual convention; Kolev's Eq. (3.73) is printed with the
heated diameter, and RELAP5 uses the heated one (RELAP5/MOD3 code manual, NUREG/CR-5535
Vol. 4, §4.2.3.1). The two differ by the ratio of heated to wetted perimeter, which the
guide tubes make about 0.89 for the BEAVRS assembly; hydraulic, decided 2026-12-05. The
SI constants of (16.2) differ between sources by 1.5–2 %: Kolev 1942 and $4.35\times10^6$ Pa,
CTF Eq. (511) converted from British units 1971.6 and $4.3437\times10^6$ Pa, Collier 1949.

**Ranges of the flow correlations.** The turbulent friction law (9a) is stated for
$5000<\mathrm{Re}<2\times10^5$, (16.1) for $\mathrm{Re}>2100$ (McAdams p. 168), (16.2) for
5.17–13.79 MPa; a BEAVRS channel runs at $\mathrm{Re}\approx4.5\times10^5$ and 15.5 MPa. These
three are evaluated as written outside their ranges, as CTF (§12.6, §12.8) and RELAP5
(§4.2.3.1) do, and every evaluation outside is counted per correlation and reported (decided
2026-12-05). Material properties are clamped and counted instead (§14.7), and water states
outside IAPWS-IF97 regions 1, 2 and 4 are errors (§16.1). Clamping (16.2) at 13.79 MPa would
lower the boiling heat flux of BEAVRS by a third.

**Slow flow in a rod bundle [OURS, 5.4, frozen 2027-01-02].** In slow flow (16.1) has no meaning: it falls below the laminar limit, and water in bundles was measured to carry more heat. For an assembly type whose rod pitch $P$ is given, with $D$ the outer diameter of its rods,

$$
h_w=\frac{k_l}{D_h}\max\left\{\mathrm{Nu}_\text{DB},\ A\,\mathrm{Re}^{B}\mathrm{Pr}^{0.33},\ \mathrm{Nu}_0\right\},\qquad
A=2.97-1.76\frac PD,\quad B=0.56\frac PD-0.30,\quad
\mathrm{Nu}_0=-5.6605\left(\frac PD\right)^2+31.061\frac PD-24.473 .
\tag{16.1a}
$$

The second is El-Genk, Su and Guo's fit to water in square bundles at $P/D$ 1.25, 1.38 and 1.50, Re 250 to 30,000 and Pr 3 to 9; the third a fit to Kim and Li's exact laminar values (both as in the TRACE V5.0 Theory Manual, Eqs. (6-32) to (6-38)). TRACE takes El-Genk's turbulent formula in the place of (16.1); here (16.1) stays, so that nothing changes in fast flow. The maximum has no jump. BEAVRS has $P/D=1.378$: $\mathrm{Nu}_0=7.58$, and (16.1) passes the second at Re some 15,000. An evaluation of the second outside its range is counted. Natural convection at the rods, which TRACE also compares, is left out: it would only raise $h_w$. Without a rod pitch (16.1) stands alone.

### 16.4 Subcooled boiling and drift-flux parameters

Net vapour generation starts where the bulk subcooling falls to the Saha–Zuber value (Kolev
Eqs. (3.56)–(3.57)); with the Péclet number $\mathrm{Pe}=GD_hc_{pl}/k_l$ the equilibrium
quality at that point is

$$
x_d=\begin{cases}-0.0022\,\dfrac{q''_wD_hc_{pl}}{k_l\,h_{fg}}&\mathrm{Pe}<70\,000,\\[2mm]-154\,\dfrac{q''_w}{G\,h_{fg}}&\mathrm{Pe}>70\,000 .\end{cases}
\tag{16.3}
$$

Beyond that point the steady flow quality follows the profile fit

$$
x=\frac{x_e-x_d\exp\left(x_e/x_d-1\right)}{1-x_d\exp\left(x_e/x_d-1\right)}
\tag{16.4}
$$

(Kolev Eqs. (3.63)–(3.64), given there for $x_e<0$), which tends to $x_e$ in bulk boiling.
In a transient the same relation defines the equilibrium flow quality towards which
$\Gamma_g$ in (15.4) relaxes; the relaxation form is fixed at stage 6 (Kolev §3.6–§3.7
treats it).

Drift-flux parameters are a selectable correlation with a stated validity range. No default
is fixed yet. The pair that Kolev gives as an example, Maier and Coddington (Kolev
Eqs. (3.45)–(3.46)), with $p$ in Pa and $G$ in kg m⁻² s⁻¹, is

$$
C_0=1.0062+2.57\times10^{-9}p,\qquad
V_{gj}=0.8-1.23\times10^{-7}p+5.63\times10^{-15}p^2+G\left(1.05\times10^{-3}-8.81\times10^{-11}p+6.73\times10^{-19}p^2\right).
\tag{16.5}
$$

Kolev states no range for it. At 15.5 MPa the coefficient of $G$ is negative and (16.5)
gives $V_{gj}=-0.25$ m s⁻¹ at the BEAVRS mass flux of about 3200 kg m⁻² s⁻¹, a vapour
drifting downward in upflow. It must not be used at PWR conditions without the range from
its primary source (critique `02-thermal-hydraulics-loop-coupling.md`, T-6). Until stage 6
chooses a correlation [O13], two-phase states use $C_0=1$, $V_{gj}=0$. Kolev §4.4 lists
further drift-flux correlations.

### 16.5 Departure from nucleate boiling: a monitor, not a model [OURS]

The channel and rod models are valid only below the critical heat flux. A departure from
nucleate boiling ratio, critical heat flux of a correlation divided by the local heat flux,
is evaluated per node as an edit and as the envelope check of §15.10. Kolev §5.5 reviews
critical heat flux prediction for bundles. The correlation is chosen and transcribed from
its primary source at stage 6 [O13]. With one channel per assembly and the average rod, the
ratio is an assembly-average indicator; it is not a hot-channel safety margin and must not
be presented as one.

## 17. Primary loop [OURS]

PARCS and SIMULATE-5 stop at the core boundary and take inlet temperature, flow and boron
as input (S5 §2.5 for the PWR). `VISION.md` §2.2 asks for a closed loop so that two of the
four knobs act where they act in a plant. In the terms of Dem §6.1 this is an external
coupling: a loop model and a core model that exchange conditions at the core inlet and
outlet. Nothing in this section has a counterpart in the two reference codes; the equations
are the standard lumped balances, written out so that they can be verified term by term.

### 17.1 Layout

*Rewritten 2026-12-29 (milestone 4 plan §2.1, approved 2026-12-29); was one ring of volumes standing for all loops.*

The loop is a network of components joined by connections, both listed in the plant document (problem input contract §9a). For the balances it is divided into
**cells**, each with one enthalpy $h$, one boron concentration $C$ and one pressure $p$, and **junctions**, each with one mass flow $W$ from one cell to another:

| Component | Cells | Elevation of the cells |
|---|---|---|
| Pipe | N equal ones in series | the middle of each, the height being linear along the pipe |
| Plenum | one, perfectly mixed | the middle between bottom and top |
| Steam generator | inlet plenum, N equal tube cells, outlet plenum | plena: the middle between nozzle and tube sheet; tubes: the middle of each, linear up over the first half and down over the second |
| Pump | one | that of the pump |
| Core | one, the state at the core's outlet | the pressure is that of the core's inlet, elevation 0 |

The junctions are the connections of the document and the $N-1$, for a steam generator $N+1$, borders between the cells of one component. A connection at the side of a pipe
belongs to the cell that contains its place, at the end of the pipe to the last one. A component of count n stands for n equal ones in parallel; $W$ is the flow of all of them together, and each carries $W/n$.
The pressure boundary is not a cell: its pressure is the system pressure, at the elevation of its connection.

### 17.2 Mass, energy and boron in a control volume

Volume j with state $(h_j,C_j)$, density $\rho_j=\rho(p_j,h_j)$, inflow $W_{j-1/2}$ carrying
the upstream state, outflow $W_{j+1/2}$ carrying the volume's own state:

$$
V_j\frac{d\rho_j}{dt}=W_{j-1/2}-W_{j+1/2}-\delta_{js}W_\text{surge},
\tag{17.1}
$$

$$
V_j\frac{d(\rho_jh_j)}{dt}=W_{j-1/2}h_{j-1}-W_{j+1/2}h_j-\delta_{js}W_\text{surge}h_j+Q_j+V_j\frac{dp_\text{sys}}{dt},
\tag{17.2}
$$

$$
V_j\frac{d(\rho_jC_j)}{dt}=W_{j-1/2}C_{j-1}-W_{j+1/2}C_j-\delta_{js}W_\text{surge}C_j+S_{B,j} .
\tag{17.3}
$$

$Q_j$ is the heat added to the volume: negative in the steam generator tubes (§17.5), the
pump heat in the pump volume, zero elsewhere. The pump heat is the shaft power (§17.4); its
dissipation along the loop is what (15.5) and (17.2) leave out. Heat losses are neglected. A component may carry metal (4.5, frozen 2026-12-30; was neglected), whose heat (17.2b) adds to $Q_j$. $S_{B,j}$
is the boron source of §17.7. The surge term acts only in the volume `s` where the pressure
boundary is attached.

The core stands for the channels and the bypass. The upper plenum
receives the sum of the channel outflows with their enthalpies and boron concentrations and
the bypass flow; the lower plenum state is the inlet state of every channel, unless the plena have sectors (§17.2a).

*Metal* [OURS, 4.5]. A wall is a slab of area $A$ and thickness $s$ in $m$ equal layers, touched by the water of its component on one side and insulated on the other. With $T_1$ the layer at the water, layer thickness $d=s/m$, conductivity $\lambda$ and volumetric heat capacity $c$ at the layer temperatures of the start of the step:

$$
Ad\,c_i\frac{T_i^n-T_i^{n-1}}{\Delta t}=G_{i-1/2}\left(T_{i-1}^n-T_i^n\right)-G_{i+1/2}\left(T_i^n-T_{i+1}^n\right),\qquad
G_{1/2}=\frac{A}{1/\alpha+d/2\lambda_1},\quad G_{i+1/2}=\frac{2A/d}{1/\lambda_i+1/\lambda_{i+1}},\quad G_{m+1/2}=0,\quad T_0=T_\text{water}.
\tag{17.2b}
$$

The layers are eliminated from the inside outwards, so that the heat to the water, $-G_{1/2}(T_0^n-T_1^n)$, is linear in the water's temperature and adds no unknown to Newton's system. The heat stored is counted with the same $c_i$, so the balance of a step closes to round-off. In a pipe or in tubes the area is divided equally among the cells. At steady state every layer has the temperature of its water. The layers are at most 5 mm thick: with 3 cm the heat after a minute misses the series solution of a slab by about 20 %, with 5 mm by less than 2 % from half a minute on. Before that the innermost layer still answers too slowly.

*Steel around the core.* Baffle and core barrel touch the water of the bypass, so their walls belong to the core's component and their area is divided over the bypass cells by height. In (15.10) the bypass cell then gains the wall's heat, linear in the cell's temperature at the end of the step; the cell's enthalpy follows from a one-dimensional root. The heat is counted in the energy balance of the core's step.

### 17.2a Mixing in the vessel [OURS, 4.5, frozen 2026-12-30]

Tests on a 1:5 model of a four-loop vessel (ROCOM, FLOMIX-R D10 §B.1.3) show that each loop's water reaches the core in a sector as wide as its share of the flow; when two loops change, only their common border moves. DYN3D/ATHLET shares the loops' water in this way (V1000CT-2 Vol. 4, Appendix G).

A plenum with sectors has for every loop $l$ named there a part of the same fixed volume, with its own enthalpy and boron; the pressure is common. Between the parts and the core lies the **mixing plane**, which holds no water. Streams $i$ enter it and streams $j$ leave it: below the core the loops enter and the channels and the bypass leave; above, the other way round; a loop that runs backwards changes sides, and any other connection of the plenum takes part on the side its flow puts it. The flow $T_{ij}\ge0$ from $i$ to $j$ is

$$
T_{ij}=u_iv_j\exp\!\left(\frac{\mathbf e_i\cdot\mathbf e_j}{\delta}\right),\qquad \sum_jT_{ij}=W_i,\qquad \sum_iT_{ij}=W_j ,
\tag{17.3a}
$$

with $\mathbf e$ the unit vector of a loop's direction in the plane of the core, the position of a channel over the core radius $R=\sqrt{N_\text{ch}p^2/\pi}$, and 0 for the bypass and any connection without a direction. $\delta$ is the **mixing width**. The factors $u,v>0$ are fixed by the two sums but for one common factor, and exist whenever the inflows equal the outflows. Each leaving stream has

$$
h_j=\frac{1}{W_j}\sum_iT_{ij}h_i ,\qquad C_j\ \text{likewise.}
\tag{17.3b}
$$

So flow, enthalpy and boron balance exactly at every width. For $\delta\to\infty$ every stream leaves with the mean: one mixed plenum. For $\delta\to0$ the assemblies divide into sectors with straight borders, that between loops $k$ and $l$ perpendicular to $\mathbf e_k-\mathbf e_l$ and shifted until the flows are met. A loop whose flow goes to zero has a sector that closes without a jump. Among all ways of meeting the two sums (17.3a) is the one that carries water the shortest way, blurred by $\delta$ (entropic optimal transport); it is solved for the factors of the few loops by Newton's method on their logarithms.

*In the network's equations* the shares are those of the last iterate's flows and of the channel flows of the last core solve; the matrix leaves their change out. The energy balance of the mixing plane with the present flows is part of the residual, so a converged step has consistent shares. The core answers with the outlet enthalpy and flow of every channel; its derivatives by the inlet enthalpy are taken with one common change of all inlets, channel by channel, so that sectors cost no more core solves for them than one mixed plenum.

*Limits.* The width is fitted to one test with four equal loops. With fewer loops the tests mix more, and with two opposite loops the pattern is turned by an angle that does not follow from the nozzles (milestone 4 plan §3 4.5). Sinking cold water at low flow and swirl are not modelled.

### 17.3 Pressure and the surge flow

The system pressure $p_\text{sys}(t)$ is imposed at the surge connection, constant by
default. As the coolant heats and expands, mass leaves the ring through the surge line.
Summing (17.1) around the ring, where the junction flows cancel:

$$
W_\text{surge}=-\sum_jV_j\frac{d\rho_j}{dt}-\left.\frac{dM}{dt}\right|_\text{core},
\tag{17.4}
$$

with the last term the rate of change of the coolant mass in the core channels from (15.10).
With (17.4) and one reference flow, the pump flow $W_p$, (17.1) gives every junction flow in
turn. Insurge ($W_\text{surge}<0$) brings fluid at an input enthalpy and the boron
concentration of the surge volume.

*Pressurizer* [OURS, 4.6, frozen 2026-12-30; was left out, O4]. With a pressurizer in the place of the pressure boundary $p_\text{sys}$ is a result. The vessel of volume $V$ holds water ($M_w,h_w$) and steam ($M_s,h_s$) at one pressure $p=p_\text{sys}$; the weight of its water is left out. Over a step, with $W_\text{surge}$ into the vessel, all rates at the end of the step and $\Delta p=p^n-p^{n-1}$:

$$
\begin{aligned}
M_w^n&=M_w^{n-1}+\Delta t\,(W_\text{surge}+W_\text{sp}+W_\text{co})-M_b+M_c, & M_s^n&=M_s^{n-1}-\Delta t\,(W_\text{co}+W_v)+M_b-M_c,\\
(M_wh_w)^n&=(M_wh_w)^{n-1}+\Delta t\left[W_\text{surge}h^\text{donor}+(W_\text{sp}+W_\text{co})h_f+Q_h-Q_l\right]-M_bh_g+M_ch_f+V_w^n\Delta p,\\
(M_sh_s)^n&=(M_sh_s)^{n-1}-\Delta t\,(W_\text{co}\,h_s^n+W_vh_s^n)+M_bh_g-M_ch_f+V_s^n\Delta p .
\end{aligned}
\tag{17.4a}
$$

$W_\text{sp}$ is the spray, of enthalpy $h_\text{sp}$ of the cold leg, and $W_\text{co}$ the steam it condenses to become saturated,

$$
W_\text{co}\,(h_s-h_f)=W_\text{sp}\,(h_f-h_\text{sp}) .
\tag{17.4b}
$$

$M_b\ge0$ boils off when the water would pass $h_f(p)$, just so much that $h_w=h_f$; $M_c\ge0$ condenses when the steam would fall below $h_g(p)$, so that $h_s=h_g$. $Q_h$ is the power of the heaters, $Q_l$ the constant loss, $W_v$ the flow through relief and safety valves. The pressure is the one at which the volumes fill the vessel,

$$
V_w^n+V_s^n=\frac{M_w^n}{\rho(p,h_w^n)}+\frac{M_s^n}{\rho(p,h_s^n)}=V .
\tag{17.4c}
$$

The sum of the two energy balances then contains $V\Delta p$ exactly, so energy closes to round-off, as in (17.10). Each device is a ramp of $p$: 0 at one set pressure, its capacity at the other, linear between.

*With the loop.* $W_\text{surge}(p)$ comes from the loop solved at $p$ (§17.8), where the pressurizer's junction holds $p$ and water that leaves the vessel has $\min(h_w^{n-1},h_f(p))$: what the falling pressure boils stays there as steam. The spray is taken out of the last cell of its $n$ cold legs, from leg $l$ with the flow $W_l$ at the end of the step

$$
W_{\text{sp},l}=\frac{W_\text{sp}^\text{full}(p)}n\,\min\!\left(1,\max\!\left(0,\frac{W_l}{W_{l,\text{steady}}}\right)\right).
$$

A higher pressure pushes water back into the loop, shrinks the steam and lessens the heating, so (17.4c) has a solution, and one only but for the small jumps where the regions of IAPWS-IF97 meet (1e-4 of the volume, above 16.5 MPa). A leg without a flow at the steady state has the largest one of a running pump for $W_{l,\text{steady}}$. Changed 2026-12-30, when built; was a secant iteration on $p$. After a solve of the loop at $p_k$ its answer is taken as linear, $W_\text{surge}(p)=W_\text{surge}(p_k)-c\,(p-p_k)/\Delta t$ less what more is sprayed, and (17.4c) is solved with it for the next pressure, at most 0.5 MPa away, with the vessel's balances, kinks and all, exact. $c$ comes from the last two solves and is kept from step to step. This ends when the volumes of a true solve fill the vessel within $\varepsilon\,(1+W_\text{core}\Delta t/M)$, $\varepsilon$ the tolerance of the loop and $M$ the vessel's mass, since the error of the loop's mass balance collects in the vessel.

*Without steam* [OURS, 5.3, frozen 2027-01-01; before, a vessel without steam stopped the run]. The vessel may hold water alone. Then one balance takes the place of the two in (17.4a). With $r_s$ and $r_w$ what the valves let off as steam and as water over the step, $r_s+r_w=\Delta t\,W_v$, and all that is in the vessel taken together,

$$
M'=M_w^{n-1}+M_s^{n-1}+\Delta t\,(W_\text{surge}+W_\text{sp})-r_s,\qquad
H'=(Mh)_w^{n-1}+(Mh)_s^{n-1}+\Delta t\,(W_\text{surge}h^\text{donor}+W_\text{sp}h_\text{sp}+Q_h-Q_l)+V\Delta p-r_sh_s .
\tag{17.4e}
$$

If $H'/M'\le h_f(p)$ the vessel holds water of $h_w^n=H'/M'$ and mass $M'-r_w$, $r_w$ leaving with that enthalpy. Else the *first steam* forms, $M_b=(H'-M'h_f)/(h_g-h_f)$, both regions saturated; the valves take it first and then water. (17.4c) stays the condition for the pressure: for water alone it is $M_w^n=V\rho(p,h_w^n)$, stiff, some $10^{-9}$ of the volume per pascal, and with the first steam soft again. Nothing else tells the two apart, so the pressure passes from one to the other without a jump.

A step takes this way when the vessel holds no steam at its start, or less than $10^{-9}$ of its volume, whose collapse moves the pressure by 1 Pa; or when (17.4a) leaves none: the spray can condense no more than is there, $\Delta t\,W_\text{co}\le M_s$, what is sprayed beyond it joins the water as cold as it is, and $r_s$ is the steam that is left. At the change both ways give the same mass and energy of the water. Steam that is gone at the end has no volume there, $V_s^n=0$: all of $V\Delta p$ is work on the water, and $r_s$ leaves with the enthalpy the steam had, at least $h_g$. $M'$ and $H'$ are without $r_s$, so $M_b$ is what boils after it. A large valve on a nearly full vessel may allow more than one pressure within a long step; the one nearest the start is taken.

Valves pass as many kilograms of water as of steam [OURS]; in truth more, so that the pressure of a full vessel falls too slowly through them. A vessel that is full at the steady state has water of a given temperature, no heat loss, and its heaters off: what the heaters give there would else count as a loss, at any temperature.

*Steam in the loop* [OURS, 2026-12-30]. Saturated water on its way through the surge line boils as the pressure falls further: a few seconds at 0.05 MPa/s put it some 9 kJ/kg above saturation, 1 % of steam. A deep loss of pressure does the same to a hot leg or the upper head. Every cell of the loop therefore may hold water and steam in equilibrium, moving together, as a core channel does (§15.2): $1/\rho=v_f+(v_g-v_f)(h-h_f)/(h_g-h_f)$, $T=T_\text{sat}$. Not right in it: steam would collect as a bubble in the upper head and rise back into the vessel through the surge line, a pump loses head in steam, and steam moves faster than the water beside it. The friction and form losses keep their coefficients, with the density of the mixture. A run with steam outside the core and the surge line says so. Changed the same day (4.6-x1, the Captain); was: in the surge line only, everywhere else steam stopped the run.

*Relief tank.* Mass $M_t$ of water with internal energy $u$ and nitrogen, $N$ in mol, share the volume $V_t$ and the temperature $T_t$:

$$
M_tu_f(T_t)+N c_{v,N}T_t=\text{(start)}+\int W_vh_s\,dt,\qquad p_t=\frac{N\mathcal R T_t}{V_t-M_tv_f(T_t)}+p_\text{sat}(T_t).
\tag{17.4d}
$$

The vapour's own mass is left out. When $p_t$ reaches the set pressure of the rupture disks, the tank stays as it is.

### 17.4 Loop momentum and the pump

*Rewritten 2026-12-29; was one equation for the whole ring.* Along junction $J$ from cell i to cell j, at elevation $z_J$ (for a connection that of the ends it joins):

$$
\left[\frac{\ell_i}{A_i}+\frac{\ell_j}{A_j}\right]\frac{dW_J}{dt}=p_i-p_j+\Delta p_{\text{pump},i}-R_iW_J|W_J|-R_jW_J|W_J|-\rho_ig(z_J-z_i)-\rho_jg(z_j-z_J),
\qquad R_i=\frac{\kappa_i}{2\rho_iA_i^2n_i^2}.
\tag{17.5}
$$

Each side brings half a cell: $\kappa$ is half of the component's loss coefficient divided by its number of cells (of tube cells, on the tubes' flow area, for a steam generator),
and $\ell/A$ half a cell's length over its area and $n$. Plena, the plena of a steam generator, pumps, the pressure boundary and the side of a pipe bring none [OURS]: a side connection
sees the pressure of its cell, corrected for the height alone. The pump's pressure rise belongs to the junction at its outlet. The core is one element: the junction at its inlet
ends at the pressure $p_\text{core}$ and the one at its outlet starts from $p_\text{core}-\Delta p_\text{core}$, with $\Delta p_\text{core}$ the plenum-to-plenum pressure drop of §15.8,
which contains the core's own inertia, friction and gravity head. The gravity terms of the hot and the cold side do not cancel when their densities
differ; that difference is the natural-circulation head.

Loss coefficients count all that a component loses, so $p$ is the static pressure plus $\tfrac12\rho v^2$; the acceleration between components of different area does not appear.
Densities are those at the system pressure (milestone 4 plan §1.1). Summed around a single ring, (17.5) gives one equation for the pump flow, in which the pressures cancel.

The pump is described by its head as a function of volumetric flow $\dot V=W_p/\rho$ and
speed N, in homologous form with rated values $H_R$, $\dot V_R$, $N_R$:

$$
\Delta p_\text{pump}=\rho\,g\,H_R\left(\frac{N}{N_R}\right)^2f_H(\nu),\qquad \nu=\frac{\dot V/\dot V_R}{N/N_R},
\tag{17.6}
$$

with $f_H$ a tabulated curve from input, linear between its points. A coastdown ends with the rotor at rest and a finite natural-circulation
flow, where $\nu\to\infty$ and (17.6) is useless. The curve is therefore given in two
branches, as in BEMUSE Tables A.41 and A.42: $f_H(\nu)$ for $|\nu|\le1$ and $g_H(1/\nu)=f_H/\nu^2$ beyond, with one table for forward and one for reversed flow, so that
$\Delta p_\text{pump}=\rho gH_R(\dot V/\dot V_R)^2g_H(1/\nu)$. The limit $g_H(0)$ is the
locked-rotor loss coefficient, and the hand-over to a stopped pump is continuous. The speed
is either prescribed or follows from the angular momentum balance of the rotor with inertia
$I_p$, $I_p\,d\omega/dt=\tau_\text{motor}-\tau_\text{hyd}-\tau_\text{fr}$, with the
hydraulic torque in the same two-branch homologous form; it goes with the density, as the pressure
rise (17.6) does: $\tau_\text{hyd}=\tau_R\,(\rho/\rho_R)\,(N/N_R)^2f_\tau(\nu)$, with $\rho_R$ the density at the rated torque $\tau_R$
(added 2026-12-29; the form of RELAP5, whose curves the Zion data use). Pump curves, inertia and friction
torque are input. $W_p$ and $\rho$ are the flow at the pump's outlet and the density of its cell. The power $\tau_\text{hyd}\,\omega$ of each pump heats the water of its cell (2026-12-29): the losses
of the whole loop turn the head back into heat, and enthalpy carries the pressure's work, so the shaft power is what the coolant gains.

*Over a time step* (4.4, 2026-12-30) a pump's relative speed $a=\omega/\omega_R$ is imposed while its motor runs. After a trip $\tau_\text{motor}=0$, no friction is assumed (milestone 4 plan, Proposal 7), and the ratchet lets the rotor stand but not turn backwards:

$$
a^n=\max\!\left(0,\;a^{n-1}-\frac{\Delta t\,\tau_\text{hyd}^n}{I_p\,\omega_R}\right),\qquad \tau_\text{hyd}^n\ \text{at}\ W_p^n,\rho^n,a^n .
\tag{17.6a}
$$

The balance is part of Newton's system, one equation and one unknown per pump. A negative hydraulic torque, water that drives the pump, turns the rotor; so a coastdown ends with a rotor turned slowly by the flow. A pump whose speed is scheduled to 0 stands whatever the water does.

**The flow knob.** `VISION.md` §3 names the primary coolant flow rate. Two readings are
supported and O3 chooses the default:

- *Imposed flow.* $W_p(t)$ is the schedule; (17.5) is not integrated. Simple, and exactly
  what the knob says, but the flow has no inertia and natural circulation cannot appear.
- *Pump speed.* The schedule is the pump speed (or a trip time followed by coastdown) and
  the flow follows from (17.5)–(17.6). The initial speed is the one that gives the requested
  initial flow.

Without a flow schedule the pumps hold their speed, but for those with a schedule or a trip (the Captain, 2026-12-30; was: the core flow stayed imposed unless a pump had one). A pump may stand still from the start; the running ones then give the initial flow, and a speed schedule counts from their speed.

### 17.5 Steam generator primary side

`VISION.md` §2.2 asks for an imposed heat removal: the knob is the total heat load
$Q_\text{SG}(t)$. It has to be distributed over the tube cells. A uniform distribution can
cool the last cells below any secondary temperature. The distribution is therefore taken
proportional to a conductance times a temperature difference, with the secondary
temperature $T_\text{sec}$ not an input but the one unknown that makes the total equal the
knob:

$$
Q_c=-U\!A_c\,\max\!\left(T_c-T_\text{sec},\,0\right),\qquad
\sum_cU\!A_c\,\max\!\left(T_c-T_\text{sec},\,0\right)=Q_\text{SG} .
\tag{17.7}
$$

The second relation defines $T_\text{sec}$. Its left side decreases monotonically in
$T_\text{sec}$, so the solution is unique for $Q_\text{SG}>0$; when no cell is clamped it is
$T_\text{sec}=\left(\sum_cU\!A_cT_c-Q_\text{SG}\right)/\sum_cU\!A_c$. The clamp matters: at
a low load the outlet cells would otherwise be colder than $T_\text{sec}$ and be heated by
it. The total removed is exactly $Q_\text{SG}$ at every instant. $U\!A_c$ is the input
overall conductance of tube cell c. $T_\text{sec}$ is reported: a value far from a plausible
secondary saturation temperature says the requested load is not one a steam generator
could carry at the present primary temperature. O14 adopted this shaping over a uniform
distribution (2026-11-16).

### 17.6 Steady state and what fixes the temperature level

A stationary loop needs

$$
Q_\text{SG}=P_\text{th}+Q_\text{pump} .
\tag{17.8}
$$

(17.8) fixes the heat load, not the temperature: with an imposed heat removal, a loop that
is uniformly warmer satisfies the same balance. The level is set by the initial condition.
The steady-state input therefore gives the core inlet temperature, as it does for PARCS and
SIMULATE-5, and the code sets $Q_\text{SG}(0)$ from (17.8) and reports it. If the knob
schedule starts at a different value the run starts with a transient, by design.

In a transient the level is free. A heat load above the core power cools the loop, the
denser and colder moderator adds reactivity, and the power rises until it meets the load;
the fuel temperature feedback opposes the rise. The reactor follows the load without any
rod motion. This is the behaviour the heat-load knob is there to show, and it comes out of
the equations above with no controller in the model (Oka ch. 3 and §8.4 describe the
feedback and the plant response).

### 17.7 Boron knob

At steady state the boron concentration is uniform: the input value or the result of the
critical search (§6.3). In a transient two modes are offered and O6 chooses the default:

- *Uniform.* $C_B(t)$ is imposed in every volume and every node. No transport. This is how
  PARCS takes boron (PARCS §10.2.4, "external perturbations").
- *Charging.* The boron of the charged water $C_\text{ch}(t)$ is given. Boron is then transported
  by (17.3) and (15.14), and the core sees the change after the transit delay and at the
  dilution rate of the whole inventory.

*Charging, seal water and letdown* [OURS, 4.7, frozen 2026-12-30; before: an equal letdown out of the same volume]. A plant may have a charging flow $W_\text{ch}(t)$ into the last cell of a pipe, seal water $W_\text{seal}$, constant, into every pump, and a letdown out of the first cell of a pipe, equal to all that comes in, so that the water level needs no control. What comes in has a fixed enthalpy, that of its temperature at the steady pressure, and all of it the boron $C_\text{ch}$; the letdown has the state of its cell. In (17.1) and (17.2) of these cells stand

$$
+W_\text{in},\qquad +W_\text{in}h_\text{in},\qquad -W_\text{let},\qquad -W_\text{let}h_j ,\qquad W_\text{let}=W_\text{ch}+\sum_\text{pumps}W_\text{seal},
$$

also at the steady state, where the steam generators then remove less by $W_\text{let}h_\text{let}-\sum W_\text{in}h_\text{in}$. In (17.3) $S_{B,j}=W_\text{in}C_\text{ch}-W_\text{let}C_j$. At the steady state $C_\text{ch}$ is the boron of the loop.

*Letdown by itself, auxiliary spray* [OURS, 5.3, frozen 2027-01-01]. In a transient $W_\text{let}$ need not equal what comes in; the rest stays in the plant, and the pressurizer takes it up. From a time on the operator chooses one of three:

- a flow $W_\text{let}(t)$;
- a pressure $p_\text{set}(t)$: $W_\text{let}$ is the flow with which the step ends at $p^n=p_\text{set}$;
- a water volume $V_\text{set}(t)$ of the pressurizer: the flow with which it ends at $V_w^n=V_\text{set}$;

the last two within $0\le W_\text{let}\le W_\text{let,max}$; at a bound the flow stays there and pressure and volume follow. Before that time $W_\text{let}$ is all that comes into the loop. This is a controller without delay; real ones come close, since a full plant answers within seconds and the letdown valve too.

Of the charging flow a part $\varphi_\text{aux}(t)$ goes into the pressurizer as *auxiliary spray*, $W_\text{aux}=\varphi_\text{aux}W_\text{ch}$ with the enthalpy of its own temperature; only the rest enters the loop. It joins the spray of (17.4a), whatever the pumps do, and brings the boron $C_\text{ch}$ into the vessel's water.

*Solution.* The loop is solved with a pressure and a letdown; its answer, linear as in §17.3 with what more is let down leaving the surge one to one, goes with the vessel's exact balances into the next pair: for a pressure, $W_\text{let}$ from (17.4c) at $p_\text{set}$; for a volume, at every $p$ the $W_\text{let}$ that gives $V_\text{set}$, and $p$ from (17.4c); where $W_\text{let}$ would pass a bound, it is that bound and $p$ alone is sought.

More than one $W_\text{let}$ may end the step at $p_\text{set}$. Water that leaves the pressurizer empties it, but cold water that enters boiling water keeps back more steam than it has volume; so at a given pressure what the vessel would hold is largest where nothing surges, $W_\text{surge}=0$. The flow is sought from there upwards to $W_\text{let,max}$, where the water runs out of the pressurizer, and only if none is there, below. If both ends below lie on the same side and nothing above fills the vessel, the letdown stays at a bound: the largest when the pressure would be too high with it, else 0.

*The boron of a step.* The flows of a step depend on the boron only through the core's power, so (17.3) is solved after them, in every coupled pass, one linear equation per cell, implicit and upwind. With (17.1) taken out it reads, for a cell with the mass $M_j$,

$$
\frac{M_j^{n-1}}{\Delta t}\left(C_j^n-C_j^{n-1}\right)=\sum_\text{in}W\left(C_\text{up}^n-C_j^n\right).
$$

A stream of the core answers linearly, $C_\text{out}=a+b\,C_\text{in}$, from (15.14); the mixing planes share boron as they share enthalpy, (17.3b). The pressurizer's water is one cell of its own: surge and spray bring boron and the outsurge takes it, steam that boils off or condenses carries none,
$M_w^nC_w^n=M_w^{n-1}C_w^{n-1}+\Delta t\,(\sum_\text{in}WC_\text{up}-W_\text{out}C_w^n)$, where $W_\text{out}$ holds the water through the valves too. Water that enters at an imposed pressure has the boron of the steady state.

### 17.8 The network solver

*Rewritten 2026-12-29 (milestone 4 plan §2.1); was a secant iteration on the core inlet enthalpy around one ring.*

**Steady state (4.2).** In every cell, with $W_J$ counted positive into it, the donor $h$ that of the cell the flow comes from, and $Q$ of §17.4 and (17.7):

$$
\sum_JW_J=0,\qquad\sum_JW_Jh_J^\text{donor}+Q=0,
\tag{17.9}
$$

and (17.5) with $dW/dt=0$ along every junction. The core's cell has $W$ in $=W$ out and $h=h_\text{core,out}$. Unknown are $h$ and $p$ of every cell, $W$ of every junction, the secondary temperature
$T_\text{sec}$, common to all steam generators, and the relative speed $a=N/N_R$, common to all running pumps. A pump may stand still instead (4.4); when all do, the flow through the core is a result, driven by the weights alone, and no longer imposed. The two conditions that close the system are the ones the operating state imposes: the enthalpy
that enters the core and the core flow. The heat load is a result, (17.7) summed, and so equals (17.8).

The core gives its answers from the converged coupled solve: $h_\text{core,out}=h_\text{in}+Q_\text{coolant}/W_\text{core}$ and $\Delta p_\text{core}$. Since the inlet is imposed the loop does not
act back on it, and one solve after the coupled iteration is enough. With sectors (§17.2a) it does: each channel's inlet comes from the loops. The loop is then solved in every coupled pass, and the pass counts as converged only when the inlets have settled as well: the largest relative change of a channel's inlet enthalpy must meet the tolerance of the fields.

*Water at rest.* A branch that joins the rest at one place only, such as the surge line, carries no flow at steady state, and (17.9) leaves its enthalpy open. Its cells take the enthalpy and the boron of the
cell they hang on [OURS]: the water that left the loop last. Such a branch must not contain a closed path of its own, which would have no temperature level, nor a pump or a steam generator, whose heat would change the standing water without end; the run stops and names it.

*Solution.* Newton's method on all unknowns, with a sparse direct solver, donors by the sign of the current flow, and steps halved while the residual does not fall. The start: the
flows of (17.5) with every loss linear in $W$ about the last iterate, all pumps giving one relative pressure rise, repeated until they settle; $h_\text{in}$ in every cell but the core's,
and the secondary temperature that then removes the core's heat and the rated power of the pumps. The residuals are taken relative to the core flow, to the core's heat plus the rated power of the pumps, and to the largest rated pressure rise of a pump; the largest must fall below the network tolerance (milestone 4 plan §2.2).
A cell whose water passes saturation holds water and steam in equilibrium at one speed (§17.3), and $dT/dh=0$ there. A cell with steam alone stops the run with its name. Changed 2026-12-30 (4.6-x1); was: any steam stops the run but in the surge line.

**Over a time step (4.3).** Implicit Euler with donor states, as in the channels (§15.5), for the same cells and junctions. With $V_j$ the volume of cell j in all parallel components and $\rho_j=\rho(p_\text{sys}^n,h_j)$:

$$
\frac{V_j}{\Delta t}\left(\rho_j^n-\rho_j^{n-1}\right)=\sum_JW_J^n,\qquad
\frac{V_j}{\Delta t}\left(\rho_j^nh_j^n-\rho_j^{n-1}h_j^{n-1}\right)=\sum_JW_J^nh_J^{\text{donor},n}+Q_j^n+V_j\frac{p_\text{sys}^n-p_\text{sys}^{n-1}}{\Delta t},
\tag{17.10}
$$

and (17.5) with $dW/dt=(W^n-W^{n-1})/\Delta t$ and every other term at the end of the step. The pressure boundary has no mass balance; water that comes in there has the insurge enthalpy of the input, at most that of saturated water at $p_\text{sys}^n$ [OURS]: what is above would come as steam. Water at rest needs no rule in time.

The core has no balance of its own here. It answers to the flow and the enthalpy that enter it with the outlet flow, the mixed outlet enthalpy and $\Delta p_\text{core}$ of (15.10) to (15.12), the heat of the step being that of the pass:

$$
\left(W_\text{out},h_\text{out},\Delta p_\text{core}\right)^n=\mathcal C\left(W_\text{in}^n,h_\text{in}^n;p_\text{sys}^n\right),\qquad
h_\text{out}=\frac{\sum_iW_{\text{out},i}h_{\text{out},i}}{\sum_iW_{\text{out},i}}\quad\text{over the channels and the bypass.}
\tag{17.11}
$$

Two conditions close the system: the heat load $\sum Q=-Q_\text{SG}(t_n)$, for $T_\text{sec}$, and one per pump for its speed. With imposed flow all running pumps have the same relative speed, the one at which $W_\text{in}=W_\text{core}(t_n)$, and a pump at rest stays at 0; else each speed is imposed or follows (17.6a), and the flow through the core from (17.5). Without a heat load no tube gives heat and $T_\text{sec}$ has no meaning; it is set to 623.15 K, above all water in the tubes. With imposed flow the pumps turn as fast as it asks for [OURS], without inertia.

*Solution.* Newton's method as at steady state. The residuals hold the core's true answers, one solve of all channels per iterate; the matrix holds their derivatives, by differences from two more solves, kept from step to step and renewed
when an iteration lowers the residual by less than a factor of 10. The loop is so closed in every pass, at every step length. The iterates depend on what was kept from the last accepted step and on the step alone, so that a step taken again gives the same numbers.

A step of the iteration, a fraction λ of it, is halved until the largest residual, or the step the same matrix asks for next, has shrunk by the factor $1-\lambda/2$ [OURS]. Each has its blind spot: over a long step the temperature level of the loop hangs only on its storage, and small residuals hide a large error of that level; where a flow turns round, as in the surge line, the matrix is that of the other side.
Where the iteration finds no way from the start, the storage terms (17.10) are first taken over 10 s, then over four times as long and so on up to $\Delta t$, each solution starting the next.

*Order in a pass.* Rods with the coolant of the pass before, as in §18.3; then loop and channels together with the heat the rods release. The sequence of PARCS (§18.3) advances them once, at the end of the step.

*Balance.* Over a step the enthalpy content of the loop, $\sum_jV_j\rho_jh_j$ over all cells but the core's, changes by what the core gives it, plus the pump power, less the heat load and the surge flow with its enthalpy, plus $V\,\Delta p_\text{sys}$.

The series cells of a pipe diffuse a front numerically, like the channel cells (§15.7); the
number of cells per pipe is an input and its effect is shown by refinement.

### 17.9 Checks that belong to this model

- Energy: over any interval, core heat plus pump heat minus steam generator heat, plus
  $\sum_jV_j\,\Delta p_\text{sys}$, equals the change of the enthalpy content of loop and
  core plus the surge enthalpy flow.
- Transit: a step of inlet temperature at a pipe arrives after $\rho V/W$, smeared by the
  known numerical diffusion of N cells in series.
- Coastdown with the pump head removed and no rotor inertia: (17.5) with a single loss
  coefficient has the solution $W(t)=W_0/(1+t/t_h)$, $t_h=\left(\sum L/A\right)W_0/\Delta p_0$,
  with $\Delta p_0$ the initial friction pressure drop.
- Natural circulation: with the pump stopped, the steady flow balances the gravity head of
  (17.5) against the losses.

### 17.10 Several circuits, heat paths, valves [OURS, 5.1, frozen 2026-12-31]

The equations of §17.8 hold in every *circuit* c, a set of components joined by coolant connections, with its own pressure: $\rho_j=\rho(p_c,h_j)$ for the cells of c, and $p_c$ at its pressure boundary. The residuals of a circuit are taken relative to its own flow, heat and pressure rise. All circuits are one system for Newton's method.

**Heat path.** Between cell i of one pipe and cell j of another, with the conductance $K_{ij}$ of the pair,

$$
Q_i=K_{ij}\left(T_j-T_i\right)=-Q_j .
\tag{17.12}
$$

In counterflow cell k of the first of N meets cell N+1−k of the second. $K_{ij}=UA/N$ is constant, or $UA$ follows the flow $W$ of the first pipe, $UA=UA_R\left[(W^2+\epsilon^2)/(W_R^2+\epsilon^2)\right]^{m/2}$ with $\epsilon=10^{-3}W_R$, so that it has a slope at rest.
With metal between the waters, area A in layers of thickness d and the heat transfer coefficients $\alpha_1$, $\alpha_2$, the layers have the balances of (17.2b), the last one passing heat to the second water in place of none. Eliminated layer by layer from the far side they give over a step

$$
Q_i=G_i\left(r_i+s_iT_j-T_i\right),\qquad Q_j=G_j\left(r_j+s_jT_i-T_j\right),
\tag{17.13}
$$

with $G$, $r$, $s$ from the layers' temperatures at its start; at steady state $1/K=\left[1/\alpha_1+\sum_n d/\lambda(T_n)+1/\alpha_2\right]/A$ with every layer at its own temperature. The two agree when nothing changes.

**Heat of a pipe** is divided over its cells in equal parts.

**Valve.** A cell like that of a pump; at its outlet the pressure $K_VW|W|/(2\rho A_V^2\varphi^2)$ is lost, $\varphi$ the opening. For $\varphi=0$ the equation of that junction is $W=0$. The cells that open junctions do not join to the pressure boundary of their circuit cannot expand; there is then no solution, and the run stops with their name. At steady state the water behind a closed valve is water at rest (§17.8).

**Water source.** A given flow of given enthalpy into the first cell of a pipe. What it brings leaves by the pressure boundary.

**Steady state with a core.** The pumps of other circuits turn at their rated speed or stand still. The start of the other circuits is found by marching them alone, as below, the pipes of the core's circuit across a heat path held at the temperature of the core's inlet.

**Steady state without a core.** From rest, every circuit at the enthalpy of its pressure boundary, the equations of a time step are solved for steps of 1 s, then each twice as long as the last, up to $10^{8}$ s; a step without a solution is halved. Newton's method on the steady equations then starts from the last state. So a circuit driven by weight alone finds its direction from its own heat.
Residuals: a circuit's flow is measured by the rated flow of its pumps or by its water sources; without either by $W=\left(\rho\,|\partial\rho/\partial h|\,gHQ/R\right)^{1/3}$, with H the difference of its heights, R the sum of the losses of its pipes, $\Delta p=RW^2/\rho$, and Q its heat: the largest of its heaters, the rated power of its pumps, 10 K over its heat paths and 1 kW.

### 17.11 Secondary side of the steam generators [OURS, 5.2, frozen 2027-01-01]

Neither PARCS nor SIMULATE-5 has a steam generator; the equations are the lumped balances of one boiling volume, written out so that they can be verified term by term.

**One boiling volume per steam generator.** The shell of steam generator i, volume $V$, holds the mass $M$ and the internal energy $U$ of water and steam in equilibrium: both saturated at one temperature $T_i$, with $p_i=p_\text{sat}(T_i)$. With $M_w$ the mass of the water and the saturated properties $v$, $u$, $h$ at $T_i$ (f water, g steam)

$$
M=M_w+\frac{V-M_wv_f}{v_g},\qquad U=M_wu_f+\frac{V-M_wv_f}{v_g}\,u_g .
\tag{17.14}
$$

The volume does not change, so the balances over a step, implicit Euler, are those of mass and internal energy with flows that carry enthalpy:

$$
\frac{M^n-M^{n-1}}{\Delta t}=W_\text{fw}-W-W_v,\qquad
\frac{U^n-U^{n-1}}{\Delta t}=W_\text{fw}h_\text{fw}-\left(W+W_v\right)h_g+\sum_cU\!A_c\left(T_c-T_i\right)+Q_\text{shell},
\tag{17.15}
$$

with $W$ the steam to the common line, $W_v$ that through valves at the steam generator, and $Q_\text{shell}$ what the metal of the shell gives, (17.2b) with the steam's temperature in the place of the water's. The sum over the tube cells takes the place of (17.7): heat goes either way, cell by cell, and the primary side gets its negative.

Colder water below hotter steam does not occur: steam comes only from the boiling water itself, since a check valve in every steam line lets none back (Westinghouse manual §7.1.3.8), and feedwater is taken as mixed at once.

**Feedwater** holds the water volume on a programme, $V^*=V_0+(V_1-V_0)\min(d,1)$ with the steam demand $d$ over the full steam flow and the volumes $V_0$ without load and $V_1$ at full load:

$$
W_\text{fw}=\min\left\{\max\left[W+W_v+\frac{V^*/v_f-M_w}{\tau},\,0\right],\,W_\text{max}\right\}.
\tag{17.16}
$$

The manual's controller adds the integral of the level error with a time constant of two minutes to the difference of steam and feedwater flow (§11.1.2.1); here $\tau$ is that constant and there is no level. $h_\text{fw}$ is the enthalpy of water at the feedwater temperature, a table over $d$ or a schedule, at the pressure the steam generator has at the start of the step, at least that of saturation.

**Common line.** The line has one pressure and no volume or loss. With $T_L$ its saturation temperature, the steam generators divide into those that give steam and have its pressure, and those below it, shut off by their check valves:

$$
T_i=T_L,\ W_i\ge0\quad\text{or}\quad T_i<T_L,\ W_i=0;\qquad \sum_iW_i=d\,W_\text{full}+\sum W_{v,L}(p_L).
\tag{17.17}
$$

$W_\text{full}$ is the full steam flow of all of them together. Without demand and with the valves of the line shut nothing flows, and the line has the highest pressure.

**Steam valve.** A valve at a steam generator or at the line passes

$$
W_v=C\,\varphi\,\frac{p}{p_C},\qquad \varphi=\frac{p-p_\text{shut}}{p_\text{open}-p_\text{shut}}\ \text{within 0 and 1, or given by hand},
\tag{17.18}
$$

with $C$ its flow when open at the pressure $p_C$: choked steam flows nearly in proportion to the pressure. Steam dump, relief valves and safety valves are such valves with their own numbers.

**Solution.** For given tube temperatures and one temperature $T_i$, (17.14) to (17.16) are linear in $W_i$ within each branch of (17.16): $W_i=F_i(T_i)$ in closed form, falling with $T_i$. So (17.17) is one root: $\sum\max(F_i(T_L),0)$ falls with $T_L$ and the right side rises; a steam generator with $F_i(T_L)<0$ has the temperature where $F_i=0$. It is found anew for every iterate of the network, and the matrix holds $T_L$ and the $T_i$ as unknowns with the slopes of $F_i$, in the place of $T_\text{sec}$. No iteration between the sides remains.

**Steady state.** The operating state imposes what enters the core (§17.8); $T_L$ takes the place of $T_\text{sec}$, and a steam generator that would take up heat at $T_L$ has the temperature at which its cells give as much as they take. The demand is a result,

$$
d\,W_\text{full}+\sum W_v=\sum_i\frac{Q_i}{h_g(T_L)-h_\text{fw}(d)},
\tag{17.19}
$$

one root in $d$ unless the feedwater table is so steep that more demand with warmer feedwater needs less heat; then the engine takes one of them. Zion's table gives one. A valve at a steam generator that would take more than boils there at $T_L$ is refused, though (17.17) would allow that steam generator to stand below the line. With equal loops the primary side is that of (17.7) in every number. The shell's metal has the temperature of the steam.

### 17.12 Residual heat removal, pumps at rest, the bypass as a pipe [OURS, 5.4, frozen 2027-01-02]

No new balance is needed: the circuit of residual heat removal is made of pipes, pumps and valves of the core's circuit (§17.1, §17.10), and heat connections (17.12) lead to an open circuit of cooling water.

**Pumps beside the coolant pumps.** A pump of the core's circuit may be marked as not driving the core flow. It turns at its rated speed at the steady state, or stands still, whatever the core flow; in time by its own schedule or trip. Only the others have the common speed of §17.8, get seal water, and measure the spray.

**Steady state with every coolant pump at rest.** Then the core flow is a result, as in natural circulation (§17.8): $W_\text{core}$ follows from (17.5) with the core's own pressure drop at that flow. The mean enthalpy that enters the core stays imposed. In the coupled solve (§18.2) the loop is solved in every pass with the channels answering at any flow for the heat of that pass, and gives the flow and the inlets of the next; the pass has converged only when the flow, like the inlets, changes by less than the tolerance of the fields. The flow of the operating state is the first guess.

**Water that stands.** Without coolant pumps some branches lie near balance: the bypass, the upper head, a loop whose water weighs the same on both sides. Carried by the flow alone, the enthalpy of a cell there is undetermined at $W=0$ and jumps with the sign of $W$, so that no steady solution need exist. Two cells joined with the flow $W$ therefore also exchange water [OURS]: with $\hat W=\sqrt{W^2+W_0^2}$ the energy $\tfrac12(\hat W-|W|)(h_a-h_b)$ passes beside $W h_\text{up}$, and the loss of (17.5) is taken with $W\hat W$. $W_0=10^{-3}$ kg/s carries about 4 W/K, of the size of conduction through a square metre of water 0.3 m thick, 2 W/K. It acts only at a steady state without coolant pumps but with a pump beside them or valves that hold the temperature, and in the transient that starts from it; above 1 kg/s it changes nothing that can be seen. A steady state like this need not be the only one: a loop may also stand with cold water in it. The one found is the one that the start below leads to.

**The start.** Newton's method needs a start on the right side of every such branch. It is found with a simple core, whose loss goes as $W^{1.8}$ and whose weight is that of water of its mean enthalpy, both set from the real core at the flow last found, until that flow changes by less than $10^{-3}$. With it the balances are followed in time, implicitly, in steps that grow from 0.1 to above $10^4$ s, from water at the inlet enthalpy everywhere. Valves that hold the temperature are moved after each step: in short steps so that they remove the heat of core and pumps, in long ones so that the core gets its inlet enthalpy. This leaves no trace in the solution, which meets the balances themselves.

**What holds the temperature.** At a steady state something takes what core and pumps give. So far these are the steam generators, and $T_\text{sec}$ is the unknown that closes the balance. Valves may be marked to hold the temperature instead. Then their common opening $\varphi$ is the unknown, and the steam generators give and take nothing: no cell of the tubes passes heat to an imposed $T_\text{sec}$, and with a secondary side every boiling volume has the temperature at which its tubes give as much as they take, without steam demand. $W\propto\varphi$ nearly, so Newton's method finds it. An opening above 1 means that the exchangers cannot carry the heat: the run is refused and says so. A transient starts with the opening found, and a schedule of such a valve is a fraction of it.

**The bypass as a pipe.** The bypass of §15.1 gets a fixed part of the core flow, upwards. Instead a pipe of the loop may join the lower to the upper plenum beside the core, whose channels then get the whole core flow. Its flow follows from (17.5), in either direction; its walls are those of a pipe; in a plenum with sectors it has no direction (§17.2a). Its loss coefficient is the one with which it takes the bypass fraction at full flow. Radial reflector nodes then see the water that enters the core, as in a core without a bypass.

## 18. Coupling and calculation control

### 18.1 Exchanged fields and mapping [PARCS, S5]

| From | To | Field |
|---|---|---|
| Neutronics and decay heat | Fuel rods, channels | Node thermal power $P_T^m$ (12.1), split by (14.2) |
| Fuel rods | Cross sections | $T_D^m$ (14.10) |
| Fuel rods | Channels | Wall heat per unit length $q'_w$ (14.8) |
| Channels | Fuel rods | $T_b$, $h_w$ |
| Channels | Cross sections | $\rho_m^m$, $T_m^m$ (15.13), $C_B^m$ (15.14) |
| Loop | Channels | Inlet enthalpy, total flow, inlet boron, system pressure |
| Channels | Loop | Outlet flows with their enthalpy and boron, $\Delta p_\text{core}$ |

One channel per assembly with the neutronic axial mesh makes the mapping one to one, so no
weighting coefficients of the kind Dem §6.3 discusses are needed. Reflector nodes have no
fuel rod. Their coolant state is that of the bypass channel at the same elevation for
radial reflector nodes, the channel inlet state for the bottom reflector and the channel
outlet state for the top reflector. In detail [OURS] (milestone 2 plan §3 2.4): a node of a
channel position below the heated layers takes the channel's inlet edge state
$(p_{1/2},h_{1/2})$, one above them its outlet edge state; a node of a position without a
channel takes the bypass cell of its layer, or the bypass inlet or outlet edge state below or
above the heated layers; without a bypass it takes the inlet enthalpy at the system pressure.
A node without a rod has $T_D=T_m$, the temperature its moderator and structure are at. Its
$C_B$ is the inlet boron at steady state, as (15.14) carries it unchanged. A reflector node
with fission power would deposit heat no channel receives, so a problem with $\kappa\Sigma_f>0$
at a reflector node is rejected.

### 18.2 Steady state [PARCS]

PARCS §10.1, Figure 10.1, with the loop added. The coupling is a fixed-point (Picard)
iteration nested in the outer iteration (`VISION.md` §2.3; Dem §6.4.b):

1. Initialize the thermal-hydraulic state with a flat or cosine power shape at the input
   power; interpolate the cross sections; $\hat D=0$; $k_\text{eff}=1$ (PARCS §10.1.1).
2. Outer iterations (§4.4).
3. Every $N_\text{upd}$ outer iterations, and again when all tests pass:
   1. nodal update (§6.1 step 4), including the rod three-node problems (§8.3);
   2. normalize the flux to the input power (§3.3); node powers;
   3. channels with flow distribution (§15.4, §15.8), then fuel rods (§14). One pass is
      exact at steady state: the fuel temperatures do not affect the steady coolant state
      (§14.5), the rod's wall heat equals $(1-\eta_c)P_T$ whatever $h_w$ is, so the
      channels see their final heat on the first pass, and the rods then take the final
      $T_b$ and $h_w$. (Changed 2026-12-06, milestone 2 plan §3 2.4; was: two or three
      passes, because $h_w$ depends on the coolant state.)
   4. equilibrium xenon and samarium (§10.2), if selected;
   5. critical boron step (§6.3), if selected;
   6. cross sections (§7.4) and $\tilde D$ (4.2), (4.4); reassemble.
4. Converged when (4.10) holds together with the same relative test on $\rho_m$ and, if
   the search is active, the boron tests of §6.3. [OURS, Proposal 5, approved 2026-12-06]
   The same relative test is also applied to $T_D$: PARCS §10.1 tests $\rho_m$ only, but
   $T_D$ converges more slowly than $\rho_m$ under power changes (the fuel's temperature
   rise per unit power is tens of times the coolant's), and a converged $\rho_m$ with an
   unconverged $T_D$ would report a Doppler state that does not belong to the returned flux.
   The test is taken on the change produced by the last coupled pass, max over nodes of
   $|\Delta x|/x_\text{new}$, and holds at the outer iteration directly after a pass whose
   field changes were within the tolerance.
5. Loop initialization (§17.6, §17.8): with a plant and a converged solve, the steady state of
   the loop network from the core pressure drop and outlet state; it gives the heat load, the
   pump speed and the state of every cell.
6. Adjoint solution (§9.1) and the initial values of §11.4. Milestone 2 builds the adjoint
   at the coupled state; the initial values of §11.4 belong with the transient, milestone 3.

An under-relaxation of the node powers passed to step 3.3 (Dem Eq. (6.26),
$u^{n+1}\leftarrow\omega u^{n+1}+(1-\omega)u^n$, applied to the node powers normalized to the
input power) is available and off by default; PARCS's description has none.

### 18.3 A transient time step [PARCS, DEPARTURE D1]

PARCS §10.2.2 and §10.2.4, Figure 10.3. PARCS iterates the neutronics with the fuel
conduction inside a step, because the Doppler feedback is prompt, and advances the coolant
once at the end of the step; the coolant state used for the cross sections of step n is
then the one computed at the end of step n−1. `VISION.md` §2.3 requires the fixed-point
iteration between neutronics and thermal-hydraulics to be converged in every time step.
The step below does that; D1 records the difference and was approved on 2026-11-16, with
the PARCS sequence kept as an option (end of this section).

1. Set the knobs at $t_n$: rod positions and rodded fractions, boron mode data, flow or
   pump speed, heat load, system pressure.
2. Xenon and samarium: nothing here. With D3 they are advanced inside the coupled
   iteration (step 5.4). The PARCS form (10.4) would advance them at this point.
3. Predict the node powers at $t_n$ by extrapolating the last two solutions (PARCS §10.2.2).
4. Time-discretization data: $\alpha_g$ (11.3), $\Omega_k$ (11.5), $\tilde S_d$ and $\omega$
   (11.6), $S_g$ (11.2).
5. Coupled iteration, index p:
   1. advance fuel rods (§14.5), loop and channels (§17.8, §15.5, §15.8) from $t_{n-1}$
      to $t_n$ with the current estimate of the step-mean heat (18.1);
   2. cross sections at $t_n$ (§7.4), with D3 including the xenon and samarium densities
      of the previous pass; the test of §11.7 sets the nodal flag;
   3. solve the fixed-source problem (11.7), with nodal updates as §11.7 prescribes;
   4. new decay-heat groups from (12.2) or (12.3), new node powers from (12.1), new
      step-mean heat from (18.1), and with D3 new xenon and samarium densities from
      (10.5)–(10.8) with the rates of the current iterate; none of these is committed yet;
   5. compare with the previous iterate: largest relative change of node power, of $T_D$
      (PARCS Eq. (10.10)) and of $\rho_m$, and the residual (11.9) evaluated with the
      current matrix. Leave the loop when all are below their tolerances.
6. Accept the step: advance fuel rods and coolant once more from $t_{n-1}$ with the final powers [OURS], so that the energy handed over is that of the step; commit the precursors (11.4), the decay-heat groups, $R_g^n$ (11.8),
   the stored fission sources, and the xenon and samarium densities.

Every pass of step 5.1 starts again from the state at $t_{n-1}$; the thermal-hydraulic
state at $t_n$ is a function of the power estimate, not an accumulation over the passes.

**Energy handed to the thermal-hydraulics.** The implicit thermal-hydraulic schemes take
one heat rate for the whole step. For the energy to balance, that rate must be the mean
over the step, not the value at its end. Integrating (12.1) over the step with the fission
power linear in time:

$$
\bar q_T^{\,n}=\tfrac12\left(q_f^{\,n-1}+q_f^{\,n}\right)-\frac{1}{\Delta t_n}\sum_i\left(D_i^{\,n}-D_i^{\,n-1}\right).
\tag{18.1}
$$

Generated energy equals delivered energy plus the change of the stored decay energy, for
either (12.2) or (12.3). $\bar q_T^{\,n}$ replaces $q_T$ in (14.2) for the step, whatever
θ the rod uses. The channel receives the wall heat the rod scheme releases over the step,
$\theta q'^{\,n}_w+(1-\theta)q'^{\,n-1}_w$. The power reported at $t_n$ remains (12.1).
After a scram with (12.2) and end-of-step values instead, the fraction
$x e^{-x}/(1-e^{-x})$ of a group's stored energy would be delivered, 95 % at
$x=\zeta_i\Delta t=0.1$ (critique `02-thermal-hydraulics-loop-coupling.md`, T-3).

**Long steps [OURS] (3.7, 2026-12-29).** (18.1) holds for θ = 1/2. In general the fission power goes linearly from
$2(1-\theta)q_f^{\,n-1}+(2\theta-1)q_f^{\,n}$ to $q_f^{\,n}$, so that its mean is $(1-\theta)q_f^{\,n-1}+\theta q_f^{\,n}$, the weights the
neutronics gives the two ends; the first bracket of (18.1) becomes this mean. With θ = 1/2 a step much longer than the precursors' lives reaches a power whose *mean* with the start is the steady one, and the
power rings; long steps take θ = 1.

The passes then need care: with the sources known at the start small, the core power a solve of (11.7) gives back has a pole near the solution, and handing it on diverges. Every pass therefore solves (11.7) with the fission source times a multiplier μ, moved until the
core power is the one the pass was given. Summed over the nodes that solution gives two numbers, both relative to the fission source: the drive ε, the known sources, and the deficit b, what losses exceed the fission by; μ = 1 + b − ε. The step is solved where μ = 1.
The next power is A x with $c x^2+(b-c)x=\varepsilon$, a deficit that grows by $c=10^{-2}$ per relative power (it only sets the speed); Anderson's method over the last eight passes corrects ln A and the shape of the node powers together. In a pass rods and
coolant are repeated until the node states belong to the powers alone. A step is long when ε < 10⁻³ in its first pass, about a minute or more. It is accepted when the powers tried next differ from those tried by the pass tolerance at most, the node states likewise, and
|μ − 1| ≤ 10⁻⁸. In a short step μ = 1 exactly and the powers found are compared, as before.

*With a plant [OURS] (4.3, 2026-12-30).* The heat load being given, power that exceeds what the loop gives away heats its water by $\Delta T=\theta\,\Delta t\,\Delta P/\sum_jV_j\rho_jc_{p,j}$: for BEAVRS some 90 K for each per cent over an hour. The passes use this. The first power tried is the predicted one if it heats or cools
the water by less than 10 K, else the one that keeps its temperature, decay heat and pump power included; no later pass moves the power by more than 10 K's worth. The coefficient c grows by 10⁻⁴ per K of $\Delta T$ per relative power; the power of a pass is met closer than the pass tolerance by the factor $10^{-2}/c$; and the
limit on |μ − 1| grows by 0.03 of the pass tolerance times what the plant adds to c. In short steps none of this acts.

**Source level [OURS] (3.7).** (11.1) has no external source; a shut-down core would decay without end. When the core power of a step falls below $10^{-12}$ of the steady state's, flux, precursors, fission sources, residual, the node powers and the poison rates at the start of the next step are
multiplied by one factor that restores that level. The equations are linear in them, so the shape and the ratios stay a solution.

The energy fractions $\alpha_i$ of a node are those of its unrodded composition at its steady state and stay through the transient [OURS]: so the decay heat of the steady state is
in equilibrium at every node, whatever a rod does later. In pass p the rods come first, with the coolant of pass p − 1 and fully implicit, then the channels with the wall heat these rods release.

The PARCS sequence remains available as an option for code-to-code comparison: step 5.1
advances only the fuel rods, and loop and channels are advanced once after step 5.

### 18.4 What every result states

Following the ground rule on convergence states: iteration counts (outer, inner, nodal
updates, coupled passes, and the largest sweep and iteration counts of the channels, the flow
split and the fuel rods), the final values of every tested quantity against its tolerance,
the final residual, the clamp counts of §7.2 and §14.7, the counts of cells outside the
ranges of the friction and heat-transfer correlations (§16.2, §16.3), the largest
$|\hat D|/\tilde D$, and in a transient the smallest and largest step with the number of
rejected steps.

### 18.5 Time-step control [OURS]

The PARCS manual describes none. Baseline: the input gives the step size as a piecewise
constant function of time, and the steps are cut so that every breakpoint of every knob
schedule is a time level (§11.4, "Discontinuous changes").

Optional adaptive control on top of the schedule: the step is halved and repeated when the
coupled iteration does not converge in an input number of passes, when $|\alpha_g\Delta t|$
exceeds its limit (§11.2), or when the relative power change over the step exceeds an input
limit; it is doubled, up to the scheduled size, after an input number of easy steps. Because
(11.5) and (11.3) carry the ratio of successive steps explicitly, changing the step needs
no restart.

The halves stay on the grid of the schedule's step: a step of size $\Delta t/2^k$ begins at a multiple of its size, so that a doubling never crosses a time level.
The core power, relative to that at the start of the step, is the measure of the power change. A step is rejected before anything is committed and taken again from the same state.


### 18.6 Null transient

A transient started from the converged steady state with constant knobs must hold power,
temperatures, flows and precursor densities to within the steady-state tolerances for an
arbitrary number of steps. It is the first test of every transient capability, because it
fails if any initial condition of §11.4, §12.1, §17.6 or any time-level assignment of §18.3
is inconsistent.

### 18.7 A transient whose power is held by boron [OURS, after KOMODO]

For hours and days of operation (2026-12-29; KOMODO manual, `%XENO` `TRANSIENT`). The thermal power is given over time, as a fraction of the steady state's, and so are the rod positions. In such a run the neutronics is
nearly steady at every moment, so at every time level the coupled steady state of §18.2 is solved at that power with the critical boron search of §6.3, its target the eigenvalue of the initial state. In place of the equilibrium (10.3), the poison
update of the pass sets the densities to (10.5)–(10.8) over the step, from those at its start, with the rates $(1-\theta)r^{n-1}+\theta r^n$; $r^n$ are those of the flux of the pass, so that the converged level solves the step implicitly, without KOMODO's
predictor and corrector. The step after a jump of the power or a rod takes θ = 1. Decay heat, precursors and the time derivative of the flux are left out: the power given is the power the coolant receives. A power of 0 is taken as $10^{-12}$ of the steady one, so that the flux has a shape.

## 19. Verification, validation and data

### 19.1 Checks made on the equations of this manual

These were run with throwaway Python scripts while the manual was written, on 2026-11-16.
They test the equations as printed here. They are not tests of the engine, the scripts are
not in the repository, and each must be repeated as a real test when its section is coded.

| # | Equations | Case | Reference | Result |
|---|---|---|---|---|
| 1 | (4.1)–(4.9), (5.4)–(5.27), §6.1 | IAEA 2D PWR benchmark, quarter core, 10 cm nodes, albedo 0.4692 on the outer boundary, zero-leakage ghost node for the transverse leakage at that boundary | Published reference $k_\text{eff}=1.029585$ (**not in Resources**) | NEM 1.029609 (+2.4 pcm); ANM 1.029608 (+2.3 pcm); hybrid with $\varepsilon_k=0.01$ 1.029608; $\hat D=0$ 1.029650. Wielandt shift 0.04; stopped at fission-source and $k$ changes below $10^{-9}$; 11 nodal updates, 203 outer iterations, each linear system solved directly |
| 2 | (5.16)–(5.24), (5.25) | 1D slab, 120 cm fuel and 30 cm reflector, reflective and vacuum ends, no transverse leakage | Fine-mesh finite difference at 0.5 and 0.25 cm, Richardson-extrapolated: 1.0507067 | ANM 1.0507067 on 30 cm and on 15 cm nodes (difference below 0.01 pcm, as expected of an exact kernel); NEM −8.9 and −1.0 pcm; $\hat D=0$ +32.9 and −17.6 pcm |
| 3 | (11.4)–(11.5), Appendix B | Quadratic fission source, unequal steps, the eight library decay constants | Numerical quadrature of the convolution integral | Largest relative difference $3\times10^{-12}$; weights sum to $1-\kappa_k$ within $4\times10^{-17}$ |
| 4 | (11.1)–(11.8) | Infinite medium, two groups, eight precursor groups, data of the central library node; linear ramp of $\Sigma_{a2}$ to 0.56 \$ in 0.5 s and to 1.2 \$ in 0.1 s | Stiff ODE integration (Radau, relative tolerance $10^{-11}$) | $\theta=\tfrac12$: observed order 2.0 over 20 to 320 steps; with the exponential transform also order 2, and 12 to 16 times smaller error on the 1.2 \$ ramp. $\theta=1$: order 1. With a step change instead of a ramp, $\theta=\tfrac12$ drops to order 1 |
| 5 | (14.3)–(14.9) | One rod, 18.3 kW m⁻¹, BEAVRS radii | Constant $k$: closed form (Kolev Eqs. (2.6), (2.18), (2.31), (2.35)). Fink $k(T)$: conductivity integral | Constant $k$: centreline, surface and average temperatures exact for 1, 2, 5, 10 rings. Fink $k$: centreline error 0.75, 0.12, 0.030, 0.0075 K for 2, 5, 10, 20 rings (order 2) |
| 6 | (10.5)–(10.8), (12.3) | One step of $3\times10^{4}$ s; one decay-heat step with linearly varying power | ODE integration at tolerance $10^{-12}$ | Relative differences below $3\times10^{-13}$ |

Item 1 tests the eigenvalue only. A few pcm at 10 cm is what published nodal solutions of
this problem show; power-distribution errors were not evaluated and the published reference
powers have to be obtained before item 1 becomes an acceptance test. The small eigenvalue
error of the $\hat D=0$ run is not evidence that finite differences suffice.

Two independent critiques of the committed manual were then written by reviewers who did
not write it: `Planning/critiques/2026-11-16/01-neutronics.md` and
`02-thermal-hydraulics-loop-coupling.md`. Their thirteen findings were each checked before
being accepted: by re-derivation (N-1, N-2, N-5, T-1 to T-4, T-7), against the cited page
(N-3, N-6, T-6) or against the library (T-5). All were accepted and this version carries
the corrections. The numbers quoted from N-4 and T-3 are the critics' own and were not
recomputed. The critiques also list what they re-derived and found sound.

### 19.2 Verification and validation matrix

Verification: does the code solve these equations. Validation: do these equations describe
the reactor (Dem §6.1 uses the same two words). Each row becomes one or more entries of
`Planning/DBC/BENCHMARKS.md` when the DBC is set up.

| Capability | Verification | Benchmark or measurement |
|---|---|---|
| CMFD assembly, boundary conditions | Homogeneous bare slab and cuboid against the analytic buckling eigenvalue; mesh refinement order 2 with $\hat D=0$ | — |
| Two-node kernels | Row 2 of §19.1; ANM equals NEM in the fine-mesh limit; symmetry under reflection of the node pair | IAEA 2D and 3D PWR benchmarks (**not in Resources**) |
| Discontinuity factors | Two-region slab with imposed factors against the analytic solution with a flux jump | Full-core OpenMC solution at a library state |
| Cross-section interpolation | Reproduces every table point; linear data reproduced exactly; clamp counting | — |
| Rod cusping | $k_\text{eff}$ against tip position across one node: smooth, and matching a run with the node split at the tip | BEAVRS rod bank worths (BEAVRS §3.2; NUREG §3.3.1) |
| Critical boron search | Converges to the same state as a fixed-boron run at the found concentration | BEAVRS hot zero power: 975 ppm with bank D at step 213 (BEAVRS Table 21); NUREG §3.3.1 |
| Adjoint, reactivity | Forward and adjoint eigenvalues equal; $\rho_\text{NULL}\approx0$; $\rho$ from (9.2) equals the static $1-1/k$ difference for small uniform changes | — |
| Xenon and samarium | Row 6; equilibrium reached from zero; shutdown peak time against the analytic two-nuclide solution | — |
| Kinetics | Rows 3 and 4; null transient (§18.6); spatially uniform problem equals point kinetics with (9.4) | LMW 3D transient and NEACRP rod-ejection benchmarks (PARCS §10.2.1 uses NEACRP case C1; specifications **not in Resources**) |
| Decay heat | Row 6; energy released after shutdown equals the stored $\sum_iD_i$ | — |
| Pin power | Homogeneous node with the analytic 2D mode is reproduced exactly; pin powers sum to the node power | Full-core OpenMC pin fission rates at a library state |
| Detector response | — | BEAVRS flux maps (BEAVRS §3.1–3.3; the specification puts the hot-zero-power map uncertainty at 3.7 %) |
| Fuel rod | Row 5; transient against the analytic response of a lumped rod; energy balance | — |
| Channels | Energy balance to round-off; enthalpy rise against $P/W$; pressure-drop terms against hand calculation; mesh refinement | — |
| Water properties | IAPWS-IF97 verification tables of the release | — |
| Loop | §17.9 | — |
| Coupled steady state | Converged state independent of $N_\text{upd}$, relaxation and initial guess | BEAVRS hot zero power and hot full power states (NUREG §3.3); power defect |
| Coupled transients | Time-step and mesh refinement; energy balance; PARCS-sequence option against the converged iteration | Published PARCS and SIMULATE results for BEAVRS (`VISION.md` §6), as they become available |

A comparison counts only with its reference named, its tolerance justified beforehand and
the convergence state of §18.4 attached. Agreement obtained by adjusting an input that has
no independent basis is a defect, not a validation.

### 19.3 The nodal data library: present and required

Read from `external/BEAVRS_minimal` on 2026-11-16 (`run_model.py`, `generate_models.py`,
`sweep.py`, `beavrs/constants.py`, and the HDF5 file itself).

**How the present library was made.** Full-core OpenMC runs of BEAVRS, one per state, with
mesh tallies on a 15×15×17 mesh covering exactly the active fuel (assembly pitch radially,
21.515 cm axially). States: 6 fuel temperatures × 6 moderator states on the 15.5 MPa isobar ×
2 rod states (all banks out, all banks fully in). Boron fixed at 975 ppm. 250 batches of
25 000 particles, 50 inactive, which the script itself labels low statistics.

**What that implies.**

- Every node is its own composition, and its data carry the environment it had in that one
  core state: its neighbours, and all rods in or all rods out everywhere.
- No discontinuity factors, no form functions, no reflector outside the mesh. The 32 corner
  positions of each plane that lie outside the core are in the mesh; assemblies on the flat
  faces of the core have no reflector node beside them.
- Those corner positions are not usable reflector data. Over the 72 states, $D_1$ is
  $1.8\times10^{308}$ or negative in 46 entries and $D_2$ in 79; $\Sigma_{a1}$, $\Sigma_{a2}$
  and $\Sigma_{12}$ are zero in 41, 77 and 220 entries. All of them are in corner
  positions, none in the 3281 fuel nodes: tallies that scored nothing. A reader must reject
  non-finite or non-positive $D$ and zero removal instead of computing with them.
- Statistical noise is large. Comparing each fuel node with its mirror image across the
  core diagonal at the 900 K, 585 K, rods-out state gives root-mean-square relative
  differences of 2.7 % in $\nu\Sigma_{f2}$, 2.2 % in $\Sigma_{a2}$, 3.6 % in $D_1$, 3.1 % in
  $D_2$, 6.1 % in $\Sigma_{12}$ and 5.0 % in $\Sigma_{a1}$; with the corner positions
  included the last five become 5.2, 5.6, 4.1, 11 and 11 % (data-derived; the instrument
  tubes break that symmetry only slightly). The library serves to exercise the code path.
  It cannot support a validation claim.
- `kappa_Sigma_f` is in eV cm⁻¹. Node order is x fastest, then y, then z.

| Item | Quantity | Present | Required by |
|---|---|---|---|
| L1 | Discontinuity factors per face and group | absent | §5.6, §5.9 |
| L2 | Effective down-scatter (3.5) | raw $\Sigma_{12}$, $\Sigma_{21}$ dropped | §3.1 |
| L3 | $\Sigma_{fg}$ (fission, without ν) | absent | §10.1 |
| L4 | Boron axis | absent (975 ppm only) | §6.3, §7.2, §15.7 |
| L5 | Moderator temperature and density as separate axes | one coupled axis | §7.3 |
| L6 | Rodded data per composition and per absorber type | core-wide all-in state | §8 |
| L7 | Xenon and samarium: yields, decay constants, microscopic absorption per group | absent | §10 |
| L8 | Decay-heat group constants; confirmation of what `kappa-fission` contains | absent | §12 |
| L9 | Effective delayed fractions, if wanted | physical fractions only | §9.3 |
| L10 | Form functions, corner discontinuity factors, detector data | absent | §13 |
| L11 | Reflector compositions: radial ring, top, bottom | corner positions only | §4.2, §5.9 |
| L12 | Statistical uncertainty of every tallied quantity | not stored | §19.2 |
| L13 | Units and conventions recorded in the file | none | §0.5 |
| L14 | Validity of every entry; empty tallies marked, not stored as numbers | 46 to 220 unphysical entries per quantity | §7.2 |

**Replaced library (2026-11-18).** The present data now sit in the library contract's format
version 1 (`docs/contracts/nodal_library.md`), re-extracted from the same 72 statepoints after
a bit-for-bit reproduction check of every raw quantity. That closes L2 ($\Sigma_{12}$ is the
effective down-scatter (3.5); $\Sigma_{21}$ stored), L12 (every quantity with its standard
deviation), L13 (units on every quantity and axis, provenance per entry) and L14 (a validity
flag per entry). Rod states are separate compositions (7650 = 2 × 3825), and κΣ_f is in J cm⁻¹.
Counted against the entry rules, $D_1$ breaks in 46 entries, $D_2$ in 79, $\Sigma_{a1}$ and
$1/v_1$ in 41, $\Sigma_{a2}$ and $1/v_2$ in 77, and the effective $\Sigma_{12}$ in 222: the
220 entries where the raw $\Sigma_{12}$ is zero (179 stay zero; 41, where the fast flux is
also zero, become NaN) plus two corner entries that (3.5) makes slightly negative, each within
one standard deviation of zero. All 227 invalid entries lie in the 32 corner positions; none
is in a fuel node.

**Lattice library (DM1.3, 2026-12-06).** The library writer turns a campaign of
single-assembly lattice runs into a library of contract format version 2 (contract §7.5),
which the engine reads beside version 1. It carries L1 (side factors, the mean over the four
side strips, the same on every face), L3, L4 and L5 (boron, moderator temperature and density
as separate axes), L6 (rodded assemblies as their own compositions), L7 (Xe-135 and Sm-149
node-effective microscopic absorption, effective yields, `/decay_chains`), L8 (`/decay_heat`
and the decay-heat fractions, §12.3), L9 ($\beta_\text{eff}$ from iterated fission
probability), L10 (pin and detector form functions, detector cross section, corner factors),
and L12–L14 as in version 1. L11 (reflector) follows in DM1.6. The development library
(15 compositions × 1152 states, 1e6 active histories, ENDF/B-VII.1) gives, data-derived:

- no invalid entry;
- $k_\infty$ of the stored two-group data against each run's Monte Carlo k: z mean −0.013,
  rms 0.974, largest |z| 4.31 (accepted: |mean| ≤ 0.1, rms ≤ 1.2, |z| ≤ 5);
- $\nu=\nu\Sigma_f/\Sigma_f$ 2.536–2.615 (fast) and 2.4367 (thermal: fresh fuel, U-235 only);
- the side and corner factors at the sizing nominal state (900 K, 580 K, 0.71187 g/cm³,
  975 ppm, interpolated in √T_fuel and T_mod) within 1.3σ of the sizing runs for A16, C31-20,
  C31-16, A16-AIC and A16-B4C; the rod worth $1/k_\text{U}-1/k_\text{R}$ of A16-AIC and
  A16-B4C within 0.3 % of the sizing runs;
- the four side strips agree within σ (rms z 0.98–1.06 per composition, largest |z| 3.7–5.3
  over its 9216 strip values) in 13 of the 15 compositions. C31-06 and C31-15 are not
  eight-fold symmetric (their burnable-poison patterns): their thermal strip factors differ
  between faces by up to ±9 % (rms z 10.8 and 13.4, largest 38.5 and 32.0), and their form
  functions break the symmetry by up to 33σ and 37σ. The face mean of the frozen contract
  loses that difference. **Decided 2026-12-15** (the Captain): each face and corner keeps
  its own factor, averaged only over the faces and corners the assembly's layout symmetry
  makes equal (for C31-06, west with east; for C31-15, west with north and east with south),
  and the writer derives one rotated composition per BEAVRS orientation, with the factors and
  form functions moved by the rotation (library contract §7.5). This is the face-dependent
  factor of the PARCS theory manual, Eq. (4.99), and leaves the 13 symmetric compositions
  unchanged;
- effective yields within their isotope values, and the summed decay-heat fractions
  0.0687–0.0716, between the U-235 (0.0682) and U-238 (0.0823) values;
- $\sum\beta_\text{eff}/\sum\beta$ per composition, mean over the states, 0.882 (A16-B4C) to
  0.961 (C31), relative scatter over the states 4–8 %, the order of the IFP noise at 1e6
  histories; at the sizing nominal state A16 0.958, C31-20 0.943, C31-16 0.965, A16-AIC
  0.920, A16-B4C 0.906 (sizing runs: 0.950, 0.952, 0.957, 0.906, 0.900);
- form functions averaging to one within 3e-15; in the 13 symmetric compositions the largest
  deviation from eight-fold symmetry is 5.2–6.9σ over 289 pins, two groups and 1152 states
  each; the corner factors agree within σ (rms z 0.89–0.91) there.

**The decision behind most of these rows (O1).** PARCS and SIMULATE-5 are fed by
single-assembly lattice calculations with reflective boundaries, one per assembly type and
branch state (PARCS §9.2; S5 §2.3; NUREG §2.2). Such a calculation gives the cross sections,
the assembly discontinuity factors (5.28), the form functions (13.1), and separate rodded
and unrodded data, in one run, with all histories spent on one assembly. BEAVRS cycle 1 has
nine assembly types (NUREG Table 2-3). Reflector data come from a fuel-and-reflector model
(NUREG §2.2.4). The method of §5, §8 and §13 assumes data of this kind.

The present full-core route can be kept for what it is good at: a reference solution. A
full-core OpenMC run at a library state gives the node powers, pin powers and eigenvalue
that the nodal solution with single-assembly data should reproduce, and it does so without
any plant measurement uncertainty. The Captain decided on 2026-11-16 (O1): single-assembly
generation for the library, full-core runs for verification. OpenMC runs happen only when
the Captain asks.

## 20. Choices and departures

### 20.1 Where PARCS and SIMULATE-5 differ

| Topic | Followed | Reason |
|---|---|---|
| Transverse leakage shape | PARCS, quadratic (§5.2) | SIMULATE-5's shape needs its 2D submesh solver and submesh data. Documented only as a sentence in S5. |
| Axial heterogeneity | PARCS, three-node problem at rod tips (§8.3) | Same reason: the subnode scheme is a different code architecture. |
| Kernel | PARCS, ANM with NEM for near-critical nodes (§5.8) | S5 names ANM without saying how the critical-node singularity is handled. |
| Cross sections | PARCS, macroscopic tables (§7) | SIMULATE-5's microscopic model exists for depletion, which is out of scope. |
| Pin power | PARCS (§13) | SIMULATE-5's synthesis depends on the submesh solution. |
| Core thermal-hydraulics | SIMULATE-5 (§15) | The PARCS theory manual has no thermal-hydraulic model. |

### 20.2 Departures and the Captain's decisions

| ID | Departure | From | Rationale | Fallback | Decision (2026-11-16) |
|---|---|---|---|---|---|
| D1 | Neutronics, fuel, channels and loop iterated to convergence in every time step (§18.3) | PARCS §10.2.2, which advances the coolant once per step with a one-step lag | Required by `VISION.md` §2.3. With a loop in the model the lag would also separate the core inlet state from the core power by one step. | The PARCS sequence, already an option. | Approved as the default; the PARCS sequence stays an option for code-to-code comparison |
| D2 | Multilinear interpolation in a tensor table, with cross terms, in place of a sum of one-variable derivatives with a quadratic density term (§7.2) | PARCS Eq. (9.2) | The library is a tensor grid already; multilinear interpolation reproduces every table point and needs no reference state. Cross terms between fuel temperature and moderator density are real. | Coarser grid set by a sensitivity check; then the derivative form built from the same table. | Approved; grid size fixed in the O1 generation plan, fallbacks only if the run count is too expensive |
| D3 | Exact integration of the xenon and samarium chains over a step (10.5)–(10.8) | PARCS Eqs. (9.27)–(9.30), explicit Euler | Xenon transients last days. Explicit Euler is first order and unstable for steps of several hours; the exact form costs the same. | (10.4), with a step limit. | Approved |
| D4 | Decay-heat groups integrated with the power linear over the step (12.3) | PARCS Eq. (9.16), power frozen at the start of the step | Second order, consistent with the precursor treatment (11.4); same cost. | (12.2). | Approved |
| D5 | Rod three-node problem solved with the kernels of §5 on material segments (§8.3) | PARCS §9.3, fine-mesh finite differences | The finite-difference current is 6 % off at PARCS's 10 meshes per node and steps as a tip crosses a node boundary; the kernel form is exact in 1D and continuous with the two-node result. | (8.4) with a demonstrated $N_\text{fine}$. | Approved on condition: (8.4) first, D5 adopted only after passing the two tests of §8.3 |
| D6 | Safeguarded Wielandt shift: $k_s$ above a proven upper bound on $k_0$, the first outer iteration of a solve unshifted, and a fundamental-mode check (§4.7) | PARCS §2.1 Eqs. (2.5)–(2.14), $k_s=k_\text{eff}+\delta k$ | E1: the PARCS rule can converge to a harmonic and report it as converged; the bound rule cannot for finite differences (Noda 1971), for one unshifted iteration per solve. | The PARCS rule, kept as a setting. | Approved 2026-11-30; built in milestone 1 sub-milestone 1.9. Amendment approved 2026-12-01 (1.9 review N2), extended by the Captain at the 1.10 freeze: the bracket evaluated on the new matrix right after each nodal update, proven with a bound vector and an estimate otherwise, shifts the first iteration after it; being built in sub-milestone 1.10 |
| D7 | The node's two-group cross sections corrected for its leakage and for a flux that rises towards one-sided absorbers, with coefficients from groups of unlike assemblies (§7.6) | PARCS: none described, data from single assemblies (its §5.1.2.3); SIMULATE-5: recomputed in the core on a submesh | The lattice data alone miss the centre of BEAVRS by 19 %; approved by the Captain 2026-12-28 (milestone 2 plan, Proposal 7, option A) |

### 20.3 Choices where both references are silent

These are [OURS]. They are listed so that nobody mistakes them for reference methods.

| Choice | Section |
|---|---|
| Transverse leakage beyond an external face | §5.2 |
| Per-node kernel response (5.7) as the software boundary between kernels and interface solves | §5.3 |
| Safeguards of the nonlinear iteration; $\hat D$ never clipped | §6.2 |
| Start-up and limits of the critical boron search | §6.3 |
| Rules for the inverse period $\alpha$ | §11.2 |
| $\theta=1$ on steps with a discontinuous change | §11.4 |
| Fuel rod discretization in $r^2$ | §14.3–14.4 |
| Direct heating fraction, uniform radial source | §14.2 |
| Sound-wave filtering: one reference pressure per channel, momentum integrated over the channel | §15.5 |
| Node state at the mean of inlet and outlet enthalpy | §15.6 |
| Boron transport in channels and loop | §15.7, §17.7 |
| Equal pressure drop flow distribution | §15.8 |
| Entire primary loop | §17 |
| Time-step control | §18.5 |

## 21. Decisions for the Captain

On 2026-11-16 the Captain adopted the recommendation of every row below. O3–O14 are
working decisions: they stand until experience shows that one needs revisiting. O5 and O13
are deferred, as their recommendations say.

| ID | Decision | Options | Recommendation or decision |
|---|---|---|---|
| O1 | How the nodal library is generated | (a) single-assembly OpenMC calculations per assembly type and branch, plus reflector models; (b) full-core tallies per node as now | **Decided 2026-11-16:** (a) for the library, (b) kept as the verification reference (§19.3) |
| O2 | `VISION.md` §2.1 and §5 said the group count and the delayed-group count are not hard-coded | Edit the vision to two and eight; or keep the sentence as a long-term aim | **Decided 2026-11-16:** vision edited to two energy groups and eight delayed groups, fixed |
| O3 | Meaning of the flow knob | Imposed flow; pump speed with loop momentum (§17.4) | **Adopted 2026-11-16:** pump speed, with imposed flow as the first implementation step |
| O4 | System pressure | Imposed (§17.3); pressurizer model | **Adopted 2026-11-16:** imposed. **Changed 2026-12-29 by the Captain:** a pressurizer model, in milestone 4; §17.3 is rewritten when it is built, and imposed pressure stays as an option |
| O5 | Effective delayed-neutron fractions | Physical $\beta_k$ as now; adjoint-weighted $\beta_k$ tallied into the library | **Deferred 2026-11-16** to the O1 generation plan; the difference is a few percent of β. **Decided 2026-11-19:** adjoint-weighted $\beta_k$ tallied into the library (DM1) |
| O6 | Meaning of the boron knob in a transient | Uniform imposed concentration; injection with transport (§17.7) | **Adopted 2026-11-16:** injection, with uniform as the first step |
| O7 | Transverse leakage beyond a non-reflective external face | Zero-leakage ghost node; flat extension | **Adopted 2026-11-16:** ghost node (used in §19.1 item 1) |
| O8 | Threshold $\varepsilon_k$ of the ANM/NEM switch | Input; default to be fixed by a scan on IAEA 3D and BEAVRS | **Adopted 2026-11-16:** input, default 0.01 until the scan |
| O9 | Default Doppler temperature | (14.10) with an input weight; pellet volume average | **Adopted 2026-11-16:** (14.10); the weight to be set together with the lattice calculations of O1. **Decided 2026-12-01:** the weight from DM1 lattice runs with a radial pellet temperature profile and windowed multipole data, matched on uniform-temperature runs with the same data. **Decided 2026-12-06:** $\omega_D=0.42$ (measured $0.4225\pm0.0106$, §14.6) |
| O10 | Fraction of power deposited directly in the coolant | Input value | **Adopted 2026-11-16:** input, taken from an OpenMC heating tally when O1 is run. **Decided 2026-12-01:** 0.038, the power deposited outside the pellets (water and cladding), §14.2 |
| O11 | Zircaloy conductivity coefficient $c_1$ (§14.7) | 2.09×10⁻² (MATPRO, to be verified); the zirconium correlation Kolev Eq. (17.5.23) | **Adopted 2026-11-16:** verify MATPRO before coding; never code Kolev's printed 9.09×10⁻². **Verified 2026-12-05:** MATPRO-11 Eq. (B-2.1) and NUREG/CR-5273 Vol. 4 Eq. (4.4-1) give 2.09×10⁻² |
| O12 | Hydraulic data BEAVRS does not give: grid and nozzle loss coefficients, every loop parameter, pump curves | A documented generic four-loop data set | **Adopted 2026-11-16:** assemble it as a referenced input file before stage 4. **Amended 2026-12-01** (Project plan §6 P3): the core part, the grid and nozzle loss coefficients, before milestone 2 scope 2; the loop part stays before stage 4. **Core part approved 2026-12-05:** the VERA Watts Bar Unit 1 grid values (end 0.9070, mid 0.9065), nozzles 0, with the friction law $a=0.204$ VERA uses (§16.2); revisited if results disagree with published data |
| O13 | Critical heat flux correlation for the monitor of §16.5, and drift-flux correlation valid at PWR pressure (§16.4) | To be chosen at stage 6 | **Deferred 2026-11-16** to the fidelity stage, since 2026-12-31 stage 6; until then $C_0=1$, $V_{gj}=0$ (§16.4) |
| O14 | Distribution of the steam generator heat load over the tube cells | Conductance-weighted (17.7); uniform | **Adopted 2026-11-16:** (17.7) |

## 22. From this manual to the milestones

The stages are those of `VISION.md` §7. The order inside a stage is the order in which a
later item can be tested against an earlier one.

| Stage | Sections | First test of the stage |
|---|---|---|
| 1 Core engine | §3, §4 with $\hat D=0$, then §5–§6, §7.2, §7.4, §9.1 | Bare homogeneous reactor against the analytic eigenvalue; then §19.1 rows 1 and 2 |
| 2 Coupling | §16.1, §15.4, §15.6, §15.8, §14 (steady), §16.2–16.3 single-phase, §18.2, §6.3, §10.2 | Channel energy balance; coupled state independent of iteration parameters |
| 3 Kinetics | §11, §9.2–9.3, §12, §10.3, §14.5 and §15.5 (transient), §18.3, §18.5–18.6 | Null transient; §19.1 rows 3 and 4; point-kinetics equivalence |
| 4 Primary loop | §17, §15.7, knob schedules | §17.9 |
| 5 Plant and roundtrip | §8.3; sections for the plant's parts, secondary side, residual heat removal, neutron source and operator, written at the freezes of milestone 5 | Rod-position smoothness; plants of stage 4 unchanged |
| 6 Fidelity | §5.9 with data, §13, §15.3 and §16.4 two-phase, §15.9, §16.5 | Pin power exactness test |
| 7 Polishing | — | — |

Data work runs beside the stages: O1 before any validation claim of stage 1; L4 before
§6.3; L7 before §10; L8 before §12; L6 before stage 5; L1, L10, L11 before stage 6.

## Appendix A. Integrals behind the NEM moment equations

All integrals over $\xi\in[-\tfrac12,\tfrac12]$; $\int\xi^2=\tfrac1{12}$,
$\int\xi^4=\tfrac1{80}$, $\int\xi^6=\tfrac1{448}$. With
$\boldsymbol\phi''=6\mathbf a_2+6\xi\,\mathbf a_3+\left(12\xi^2-\tfrac35\right)\mathbf a_4$:

| Weight | $\int w\,\boldsymbol\phi''\,d\xi$ | $\int w\left(\boldsymbol\phi-\bar{\boldsymbol\phi}\right)d\xi$ | $\int w\left(\boldsymbol\ell-\bar{\boldsymbol\ell}\right)d\xi$ |
|---|---|---|---|
| 1 | $6\mathbf a_2+\tfrac25\mathbf a_4$ | 0 | 0 |
| $f_1$ | $\tfrac12\mathbf a_3$ | $\tfrac1{12}\mathbf a_1-\tfrac1{120}\mathbf a_3$ | $\tfrac1{12}\boldsymbol\rho_1$ |
| $f_2$ | $\tfrac15\mathbf a_4$ | $\tfrac1{20}\mathbf a_2-\tfrac1{700}\mathbf a_4$ | $\tfrac1{20}\boldsymbol\rho_2$ |

Inserting the rows into the weighted form of (5.1),
$-h^{-2}\mathbf D\int w\boldsymbol\phi''+\mathbf A\int w\boldsymbol\phi=-\int w\boldsymbol\ell$,
and multiplying the second row by −120 and the third by −700 gives (5.10)–(5.12).

## Appendix B. The functions $E_0$, $E_1$, $E_2$

$$
E_0(x)=\frac{1-e^{-x}}{x},\qquad E_1(x)=\frac{1-E_0(x)}{x},\qquad E_2(x)=\frac{1-2E_1(x)}{x} .
\tag{B.1}
$$

They are the normalized moments
$\int_0^{\Delta t}\tau^je^{-\lambda(\Delta t-\tau)}d\tau=\Delta t^{\,j+1}E_j(\lambda\Delta t)$
for j = 0, 1, 2. The recurrences in (B.1) cancel for small x, losing a factor $x^{-2}$ in $E_2$; below
$x=0.5$ (changed 2026-12-27, was $10^{-2}$) use the series

$$
E_0=1-\frac x2+\frac{x^2}{6}-\frac{x^3}{24}+\dots,\qquad
E_1=\frac12-\frac x6+\frac{x^2}{24}-\frac{x^3}{120}+\dots,\qquad
E_2=\frac13-\frac x{12}+\frac{x^2}{60}-\frac{x^3}{360}+\dots
\tag{B.2}
$$

carried to the term that reaches round-off, and `expm1` for $E_0$ above it.

## Appendix C. Discrepancies noted in the references

| # | Place | Printed | Used here | Basis |
|---|---|---|---|---|
| 1 | PARCS Eq. (3.4) | $a^{m+}=-(\tilde D^{m+}-\hat D^{m+})/h$ | (4.6): $-(\tilde D^{+}+\hat D^{+})/h$ for the upper neighbour; the printed diagonal and lower-neighbour coefficients agree with (4.6) | Direct substitution of PARCS Eq. (3.1) into Eq. (2.18); consistent with PARCS Eq. (4.60); confirmed by §19.1 rows 1 and 2 |
| 2 | PARCS Eq. (4.70) | $+(\beta-\omega)\lambda\sum\nu\Sigma_f\phi$ in the group-1 effective source; $L_1$ in the group-2 line | (11.10): the term enters the effective leakage with a plus sign, that is the effective source with a minus sign; $L_2$ in group 2 | Subtracting PARCS Eq. (4.69) from Eq. (4.66) with $\beta_p=1-\beta+\omega$ |
| 3 | PARCS Eq. (4.2) | Group-2 source written with $\Sigma_{fg'}\phi_{g'}$ | $\Sigma_{12}\phi_1$ | PARCS Eq. (4.7) |
| 4 | Kolev §17.5.1.6 | Zircaloy conductivity coefficient $c_1=9.09\times10^{-2}$ | Not used; see §14.7 and O11 | Gives 58 W m⁻¹ K⁻¹ at 600 K against about 19 from Kolev Eq. (17.5.23) |
| 6 | Kolev Table 17.2.1 | Einstein temperature of UO₂ 535.825 K | 535.285 K (§14.7) | MATPRO-11 Table A-1.I and the listing of its subcode FCP; the digits are transposed |
| 5 | PARCS Eqs. (9.4), (9.5) | (9.5) defines $\alpha_g$ as the rodded share of the node's flux integral; (9.4) multiplies $\alpha$ by the rodded fraction again | (8.2)–(8.3): the share $w$ multiplies $\Delta\Sigma$ once; $\alpha=w/\zeta$ | A flat flux at half insertion must give half of $\Delta\Sigma_c$; (9.4) with (9.5) gives a quarter |

## Appendix D. Material from outside `Resources/`

Everything here is from memory of documents that are not in `Resources/`. None of it may be
coded without the primary source in hand.

**Documents the manual leans on.** IAPWS-IF97 release and the IAPWS viscosity, thermal
conductivity and surface tension releases (§16.1). Rowe, COBRA-IIIC, BNWL-1695 (§15.9).
The Argonne Benchmark Problem Book, ANL-7416 Supplement 2, for the IAEA 2D and 3D PWR
problems (§19.1, §19.2). Finnemann and Galati, NEACRP 3-D LWR core transient benchmark
(§19.2). Langenbuch, Maurer and Werner for the LMW transient (§19.2). Homologous pump curves
(§17.4). MATPRO, McAdams and the loss-coefficient sources were obtained on 2026-12-05, the CTF
Theory Manual 4.4 and the RELAP5/MOD3 code manual (NUREG/CR-5535 Vol. 4) were added by the
Captain the same day; all are cited where used (§14.7, §16.2, §16.3).

**Property set of the NEACRP benchmark**, as used for published PARCS results, T in K:

| Property | Expression |
|---|---|
| Fuel conductivity, W m⁻¹ K⁻¹ | $1.05+2150/(T-73.15)$ |
| Cladding conductivity, W m⁻¹ K⁻¹ | $7.51+2.09\times10^{-2}T-1.45\times10^{-5}T^2+7.67\times10^{-9}T^3$ |
| Fuel specific heat, J kg⁻¹ K⁻¹ | $162.3+0.3038\,T-2.391\times10^{-4}T^2+6.404\times10^{-8}T^3$ |
| Cladding specific heat, J kg⁻¹ K⁻¹ | $252.54+0.11474\,T$ |
| Doppler temperature | (14.10) with $\omega_D=0.3$ |
| Gap conductance | $10^4$ W m⁻² K⁻¹ |
