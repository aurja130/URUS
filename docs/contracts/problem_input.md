# Problem input contract · format version 3

The layout, units and validation rules of the problem input: the HDF5 file a run is started
from (Vision §1). It holds up to five **input documents**, each with one responsibility: the
**reactor**, the **operating state**, the **control signals**, the **settings** and the **plant**. A document
is written inside the problem input or in a **document file** of its own that the problem
input links to, so one reactor serves many operating states and settings. Version 1 (one file,
written in sub-milestone 1.3) and version 2 (frozen at the start of sub-milestone 1.3a,
milestone 1 plan §3) are no longer read; version 3 was frozen at the start of sub-milestone
2.4 (milestone 2 plan §3 2.4). Sub-milestone 2.5 adds the rod banks (§6a) and their constant
positions (§9), sub-milestone 4.1 the plant (§9a), as additive changes (§11).
Terms: `Planning/DBC/DEFINITIONS.md`.

The Python problem input writer in `tools/inputs/` writes it and does not validate; the
engine reads and validates it (`src/nts/io/problem.hpp`) and is the authority.

## 1. Conventions

- **Units.** Every float64 dataset of a physical quantity carries a string attribute `units`
  with exactly the value tabled below; the engine rejects any other string. The units are the
  internal units of the engine part that uses the quantity, so the engine converts nothing on
  reading: the neutronic quantities in cm, K, kg m⁻³, ppm and W; the thermal-hydraulic ones
  (§6, §9a and the thermal-hydraulic members of §7) in SI (m, m², Pa, kg s⁻¹, K, W m⁻¹ K⁻¹,
  W m⁻² K⁻¹, kg m⁻³). The one conversion between them, cm to m, happens at the field exchange
  (TM §18.1). A dimensionless physical quantity has `units` = `1`. Settings (§8) are pure
  numbers and carry no `units`.
- **Types.** Floating-point datasets are IEEE 754 binary64 (`float64`). Integer datasets and
  attributes are any HDF5 integer type; the engine reads them as signed 64-bit and checks
  their range. Strings, datasets and attributes, are variable-length UTF-8 (h5py's `str`); the
  engine also reads fixed-length strings, NUL- or space-padded.
- **Scalars.** A single number is a scalar dataset (rank 0, h5py `create_dataset(name,
  data=x)` with a Python number). A one-element array is not a scalar.
- **Positions.** The geometry is a box of `nx × ny × nz` positions. Arrays over positions are
  row-major `[z][y][x]` (x fastest), as the node ordering of the engine (coding standards §3).
  Position `(i, j, k)` has x index i, y index j and z index k, zero-based.
- **Groups.** Energy group index 0 is fast and 1 is thermal.
- **Members.** Every group and dataset this contract names is listed in its section. A link
  (group or dataset) that the contract does not name, at a root or inside a group it names,
  is rejected, so that a misspelled member never falls back to a default unnoticed. Attributes
  the contract does not name are ignored.
- **External links.** The document members of the problem input's root (§2) are the only
  HDF5 external links the engine follows. An external link anywhere else, in the problem input
  or in a document file, is rejected without being followed.
- **Paths.** A path below is relative to the root of the document that holds it: `/geometry`
  is the `geometry` group of the reactor document. Inside the problem input that is
  `/reactor/geometry`; in a document file it is `/geometry`.

## 2. Problem input and documents

The root of the problem input:

| Member | Kind | Value |
|---|---|---|
| `format_version` | integer attribute | `3` |
| `reactor` | document, required | §3–§6 |
| `operating_state` | document, required | §7 |
| `control_signals` | document, optional | §9 |
| `settings` | document, optional; absent means every setting at its default | §8 |
| `plant` | document, optional; absent means an imposed core inlet | §9a |

When `format_version` is missing, not an integer or not 3, nothing else is checked: every
other rule depends on the layout it names.

A document member is either

- a **group** of the problem input: the document is written in place; or
- an **external link** to the root group `/` of a document file. A relative file name is
  resolved against the directory that holds the problem input, never against the working
  directory; an absolute one is used as written. The link must name the object `/`. The file
  must exist and open as HDF5.

Both forms define the same problem. The root group of every document, in place or in a
document file, carries:

| Attribute | Value |
|---|---|
| `document` | string, the member name it is read as: `reactor`, `operating_state`, `control_signals`, `settings` or `plant` |
| `format_version` | integer, `3` |

A document whose `document` or `format_version` is missing or wrong is not read further.

## 3. Reactor: geometry

The reactor document holds the groups `geometry` (§3), `boundary_conditions` (§4), `library`
and `compositions` (§5), all required, the groups `thermal_hydraulics` (§6) and `rod_banks`
(§6a), optional, and nothing else.

`/geometry/`:

| Dataset | Type and shape | Units | Rule |
|---|---|---|---|
| `width_x`, `width_y`, `width_z` | float64 `[n]`, n ≥ 1 | `cm` | every width finite and > 0; non-uniform widths allowed |
| `composition_map` | integer `[nz][ny][nx]` | — | nx, ny, nz are the lengths of the three width datasets; every value −1 or an input composition index 0 … K − 1 (§5) |

The node widths along x are `width_x[i]`, and so on. A position whose map value is −1 is an
**excluded position**: outside the domain, with no node, no state and no data. Every other
position is a **node** of the problem, made of input composition `composition_map[k][j][i]`.
At least one position is a node. The engine numbers the nodes in position order, x fastest,
skipping excluded positions.

`/geometry/` may also hold the integer scalar `nodes_per_assembly` m, 1 ≤ m ≤ 8, 1 when absent
(added 2026-12-27; additive, the format version stays 3). It sets the **nodal mesh** the neutronics are
solved on: every node of the input, a coarse node, is divided into m × m equal nodes in x and y; the axial mesh is
unchanged. Everything else in this contract and in the output contract stays on the input's positions:

- Cross sections are evaluated once per coarse node, at its state, composition and rods, and hold in each of its parts.
- The discontinuity factors and the factor matrix (library contract §3.3) of a face act on the parts of that face on
  the coarse node's outline. On the faces between parts of one coarse node the flux is continuous: factor 1, no matrix.
- Channels, fuel rods, stated node fields, rod positions and poisons are per coarse node; equilibrium poisons come from
  the flux averaged over the coarse node (TM §10.2). A channel cell and its fuel rod
  take the power summed over the parts.
- Every reported node field is per coarse node: powers and rates summed, fluxes averaged over its volume.
  Iteration counts, residuals and the counts of non-positive fluxes and of faces are those of the nodal mesh.
- With m = 1 every result is bit for bit that of an input without the dataset.

## 4. Reactor: boundary conditions

The six **bounding faces** of the box are named `x_minus`, `x_plus`, `y_minus`, `y_plus`,
`z_minus`, `z_plus` (`u_minus` at the smaller u). A node face that lies on a bounding face
takes that face's condition. A node face next to an excluded position is an **exterior face**
and takes the condition named `exterior`.

`/boundary_conditions/<face>/` is a group per face, with the string attribute `kind`:

| `kind` | Albedo α_b of TM Eq. (4.4), J_out = α_b φ_s, both groups | Members |
|---|---|---|
| `reflective` | 0 (zero net current) | none |
| `vacuum` | 1/2 (zero incoming current, Marshak) | none |
| `zero_flux` | 10³⁰ | none |
| `albedo` | `albedo[g]` per energy group | dataset `albedo`: float64 `[2]`, `units` = `1`, each finite and ≥ 0 (TM §4.2) |
| `library` | per node: the `albedo` of the node's own composition in the library, at the node's state | none |

- The six bounding-face groups are required.
- `exterior` is required when the map holds an excluded position; otherwise it may be present
  and is unused.
- A face group with any member other than the `albedo` its kind requires is rejected; so is a
  missing `albedo` for kind `albedo`.
- With `library`, each node with a face that takes the condition uses
  $\alpha_g$ = `albedo[g]` (library contract §3.3) of the library composition its map value binds,
  interpolated at the node state as every quantity is (TM §7.2) and evaluated again whenever the
  node's cross sections are. Every such face of a node takes the same value. A rod bank does not
  change it: the value is that of the node's composition in the map, not mixed (TM §4.2). The
  composition's set must hold `albedo` (§10 item 16). That composition's axes count for the
  library coverage (§10 item 13) and the table clamps of the node also when a rod keeps it from
  taking part in the node's cross sections (§6a).

## 5. Reactor: library binding

`/library/` carries the string attribute `path`: the nodal library file, non-empty. A relative
path is resolved against the directory of the file that holds the reactor document: the
problem input when the reactor is written in place, its document file when linked. An
absolute path is used as written. The library must read and pass every check of the library
contract (`docs/contracts/nodal_library.md` §4); its diagnostics are reported with the
input's.

`/compositions/` lists the K **input compositions** the map indexes:

| Dataset | Type and shape | Rule |
|---|---|---|
| `library_set` | string `[K]`, K ≥ 1 | each names a composition set of the library |
| `library_composition` | string `[K]` | each names a composition of that set |

Input composition c is composition `library_composition[c]` of set `library_set[c]`. Several
input compositions may name the same library composition. An input composition is **used**
when some node is made of it or some rod bank names it as a rodded composition (§6a). Every
input composition must resolve; a used one must also have every entry valid (library contract
§4, per composition in use). An unused one is not checked for validity.

## 6. Reactor: thermal-hydraulic description

`/thermal_hydraulics/` describes the coolant channels and fuel rods of the core (TM §14,
§15). It is required when the setting `feedback` is 1 (§8); when `feedback` is 0 it may be
present, is validated, and is unused. One **channel** per channel position, on the neutronic
axial mesh (TM §18.1):

| Dataset | Type and shape | Units | Rule |
|---|---|---|---|
| `channel_map` | integer `[ny][nx]` | — | every value −1 (no channel) or an assembly type index 0 … T − 1; at least one value ≥ 0 |
| `first_heated_layer`, `last_heated_layer` | integer scalars | — | 0 ≤ first ≤ last < nz |
| `bypass_fraction` | float64 scalar | `1` | finite, 0 ≤ f_b < 1: the fraction of the core flow through the bypass (TM §15.8) |
| `bypass_flow_area` | float64 scalar | `m^2` | finite, > 0; required when f_b > 0, rejected when f_b = 0 |
| `bypass_wetted_perimeter` | float64 scalar | `m` | finite, > 0; required and rejected as `bypass_flow_area` |
| `assembly_types` | group | — | T ≥ 1 groups named `0`, `1`, … `T−1` (decimal, no leading zeros), and nothing else |

A **channel position** (i, j) is one whose `channel_map[j][i]` ≥ 0. The **heated layers** are
k = first … last; the **heated length** runs from z_b, the sum of `width_z` below the first
heated layer converted to m, to z_t = z_b plus the widths of the heated layers, each converted
to m and added in layer order (the edges of the channel's cells, so a grid at z_t lies in the
top cell), z measured from the `z_minus` bounding face. A node at a channel position in a heated
layer is a **heated node**: it holds the fuel rods of its assembly and is cell k − first of its
channel. Every
other node is a **reflector node**: a radial reflector node when its position holds no
channel, an axial reflector node below or above the heated layers of a channel position.
Rules on the geometry: at every channel position every heated layer is a node (not
excluded), and the node is square, |`width_x[i]` − `width_y[j]`| ≤ 1e-12 `width_x[i]`; the
assembly pitch of the channel is that width, converted to m. The bypass is one unheated
channel over the heated length, with the heated layers as cells, no grids and no inlet or
outlet loss (TM §15.8).

`/thermal_hydraulics/assembly_types/<t>/`, one group per assembly type: the lattice and the
average fuel rod of every assembly of that type (TM §14.1, §15.2).

| Dataset | Type and shape | Units | Rule |
|---|---|---|---|
| `fuel_rod_count` | integer scalar | — | N_fr ≥ 1 |
| `rod_pitch` | float64 scalar | `m` | optional: the distance between neighbouring rods, 1.25 to 1.50 times their diameter. With it the heat transfer in slow flow is that of a rod bundle (TM §16.3); without it (16.1) holds at any flow |
| `guide_tube_count` | integer scalar | — | ≥ 0 |
| `guide_tube_outer_radius` | float64 scalar | `m` | finite, > 0 |
| `pellet_radius`, `clad_inner_radius`, `clad_outer_radius` | float64 scalars | `m` | finite, 0 < R_f ≤ R_ci < R_co |
| `grid_elevation` | float64 `[G]`, G ≥ 0 | `m` | each finite and within the heated length, z_b ≤ z ≤ z_t |
| `grid_loss_coefficient` | float64 `[G]` | `1` | each finite, ≥ 0; the same length as `grid_elevation` |
| `inlet_loss_coefficient`, `outlet_loss_coefficient` | float64 scalars | `1` | finite, ≥ 0 |
| `fuel_conductivity_model` | string scalar | — | `fink` (Kolev Eq. (17.2.34) with the porosity factor, TM §14.7), `neacrp` (the NEACRP benchmark's, TM §14.7) or `constant` |
| `fuel_conductivity` | float64 scalar | `W m^-1 K^-1` | finite, > 0; required with `constant`, rejected otherwise |
| `fuel_density` | float64 scalar | `kg m^-3` | finite, in (0.6 ρ_TD, ρ_TD] with ρ_TD = 10 971.14 kg m⁻³ (TM §14.7); the porosity is 1 − ρ/ρ_TD; required with `fink` and `neacrp`, rejected with `constant` |
| `clad_conductivity_model` | string scalar | — | `matpro` (MATPRO-11 Eq. (B-2.1), TM §14.7) or `constant` |
| `clad_conductivity` | float64 scalar | `W m^-1 K^-1` | finite, > 0; required with `constant`, rejected with `matpro` |
| `gap_model` | string scalar | — | `constant` or `gas` (TM §14.8) |
| `gap_conductance` | float64 scalar | `W m^-2 K^-1` | finite, > 0; required with `constant`, rejected with `gas` |
| `gap_width` | float64 scalar | `m` | finite, > 0; required with `gas`, rejected with `constant` |
| `gap_gas_mole_fractions` | float64 `[5]` | `1` | helium, argon, nitrogen, xenon, krypton; each finite, ≥ 0, summing to 1 within 1e-12; required and rejected as `gap_width` |
| `fuel_emissivity`, `clad_emissivity` | float64 scalars | `1` | finite, 0 < ε ≤ 1; required and rejected as `gap_width` |

The channel flow area A = p² − N_fr π R_co² − N_gt π R_gt², with p the assembly pitch of every
channel position of the type, must be > 0 (TM §15.2); the hydraulic diameter is 4A over the
wetted perimeter of all rods and tubes, the heated perimeter that of the fuel rods. Every
assembly type is used by some channel position; an unused type is an error.

## 6a. Reactor: rod banks

`/rod_banks/` describes the control rods (TM §8.1, §8.2). It is optional; without it the core
has no rods. It holds B ≥ 1 groups named `0`, `1`, … `B−1` (decimal, no leading zeros), one per
**rod bank**, and nothing else. A bank is a set of assembly positions whose rods move together;
each rod is a stack of Z **absorber zones**, zone 0 the lowest, the tip.

`/rod_banks/<b>/`:

| Dataset | Type and shape | Units | Rule |
|---|---|---|---|
| `name` | string scalar | — | non-empty; no two banks share a name |
| `assembly_positions` | integer `[n][2]`, n ≥ 1 | — | each row (i, j) with 0 ≤ i < nx, 0 ≤ j < ny, holding a node in at least one layer; no position twice in one bank or in two banks |
| `step_length` | float64 scalar | `cm` | finite, > 0: Δz_step, the tip's travel per step |
| `tip_elevation_at_step_zero` | float64 scalar | `cm` | finite: z_tip(0), measured from the `z_minus` bounding face |
| `maximum_step` | float64 scalar | `1` | finite, > 0: the largest bank position, fully withdrawn |
| `zone_length` | float64 `[Z]`, Z ≥ 1 | `cm` | each finite, > 0: L_a |
| `rodded_composition` | integer `[Z][K]` | — | entry [a][c]: the input composition a node made of input composition c becomes where zone a fills it, or −1: zone a leaves composition c unchanged |
| `flux_weighting_factor` | float64 `[Z][2]` | `1` | optional: α_{a,g}, each finite, 0 < α ≤ 1; absent means 1 everywhere (volume weighting). With the cusping correction (§8) the weights come from the flux around the tip, and the factors may not be given |

**Geometry (TM §8.1).** At position s steps (§9) the tip is at z_tip = z_tip(0) + s Δz_step;
zone a runs from z_a^lo = z_tip + Σ_{b<a} L_b (summed in zone order) to z_a^hi = z_a^lo + L_a.
A node's edges are the cumulative sums of `width_z` in layer order from the `z_minus` face, and
its **rodded fraction** ζ_a is TM Eq. (8.1) with numerator and denominator formed from those
edges. A zone may reach below the `z_minus` face or above the `z_plus` face; the part outside
fills nothing.

**Mixing (TM §8.2, constant α).** At a node of a bank position made of composition c, zone a
**acts** when `rodded_composition[a][c]` ≥ 0. The **flux weight** of an acting zone is
w_{a,g} = α_{a,g} ζ_a for 0 < ζ_a < 1 and ζ_a for ζ_a ∈ {0, 1}; that of a zone that does not
act is 0. The node's data are u_g X^U + Σ_a w_{a,g} X^{R_a} over the zones with w > 0, with
u_g = max(0, 1 − Σ_a w_{a,g}), X^U composition c and X^{R_a} the rodded composition, each
interpolated at the node's state (TM §7.1), for every quantity TM §8.2 names, with the weights
of the quantity's energy group: Σ_12 takes the fast group's, β_k and λ_k the thermal group's
(TM §8.2). A composition
**takes part** in the node when its weight u_g or w_{a,g} is > 0 in either group. A node is
**partly rodded** when an acting zone has 0 < ζ_a < 1; without the cusping correction (§8)
its result carries the rod cusping error, reported in the output (output contract §5a). Σ_f is present at a node only when every
composition taking part has it. A node's clamp on a state axis (TM §7.2) is the first clamp
among the compositions taking part, in the order unrodded, zone 0, zone 1, …. A node in which
one composition takes part keeps that composition's interpolated data unchanged, bit for bit.

Mapping a composition to itself (`rodded_composition[a][c]` = c) is allowed and mixes it with
itself. A reflector with no rodded data takes −1.

## 7. Operating state

The operating state document's root carries the string attribute `source`, which says where
the state comes from. Version 3 accepts only `stated`: the state is the datasets below.
(Starting from an earlier run's output is a later, additive value.) Which datasets it holds
depends on the setting `feedback` (§8):

| Dataset | Symbol (TM §2) | Shape | Units | Rule | `feedback` 0 | `feedback` 1 |
|---|---|---|---|---|---|---|
| `thermal_power` | P_th (TM §3.3) | scalar | `W` | finite, > 0 | required | required |
| `boron` | C_B | scalar or `[nz][ny][nx]`; scalar with `feedback` 1, `critical_boron_search` 1 or the power held by boron (§8.1) | `ppm` | finite, ≥ 0 | required | required: the inlet boron |
| `doppler_temperature` | T_D | scalar or `[nz][ny][nx]` | `K` | finite, > 0 | required | rejected |
| `moderator_density` | ρ_m | scalar or `[nz][ny][nx]` | `kg m^-3` | finite, > 0 | required | rejected |
| `moderator_temperature` | T_m | scalar or `[nz][ny][nx]` | `K` | finite, > 0 | required | rejected |
| `system_pressure` | p, the upper-plenum pressure (TM §15.8) | scalar | `Pa` | finite, p_sat(273.15 K) ≤ p ≤ 20e6 (TM §16.1) | rejected | required |
| `inlet_temperature` | T_in, core inlet | scalar | `K` | finite, ≥ 273.15 and below T_sat(p) | rejected | required |
| `core_flow` | W_core, core mass flow including the bypass | scalar | `kg s^-1` | finite, > 0 | rejected | required |
| `xenon_density` | N_Xe, Xe-135 node-average density (TM §10) | scalar or `[nz][ny][nx]` | `cm^-3` | finite, ≥ 0 | required when `xenon_samarium` is `input`, else rejected | as with `feedback` 0 |
| `samarium_density` | N_Sm, Sm-149 node-average density (TM §10) | scalar or `[nz][ny][nx]` | `cm^-3` | finite, ≥ 0 | as `xenon_density` | as with `feedback` 0 |
| `iodine_density` | N_I, I-135 node-average density (TM §10) | scalar or `[nz][ny][nx]` | `cm^-3` | finite, ≥ 0 | required when `xenon_samarium` is `input` and the transient moves the poisons (§8.1), else rejected | as with `feedback` 0 |
| `promethium_density` | N_Pm, Pm-149 node-average density (TM §10) | scalar or `[nz][ny][nx]` | `cm^-3` | finite, ≥ 0 | as `iodine_density` | as with `feedback` 0 |

A member the table marks rejected is an error naming the setting that rejects it (`feedback`,
or `xenon_samarium` for the two densities), so that a value that would be unused is never given
silently.

**`feedback` 0: stated node states.** The four node-state fields give the **node state** each
node's cross sections are interpolated at (TM §7.1). A scalar applies to every node. An array
has the shape of the reactor's map; the values at excluded positions are not read and may be
anything (NaN included); the rule applies at every node. The bounds match the state-axis
bounds of the library contract §3.1.

**`feedback` 1: coupled node states.** The node states are computed by the steady coupled
solve (TM §18.2): T_D from the fuel rods, ρ_m and T_m from the channels, C_B equal to `boron`
at every node (at steady state (15.14) carries the inlet boron unchanged), with the reflector
rules of TM §18.1. The inlet enthalpy is h(p, T_in) of IAPWS-IF97 region 1: the inlet
temperature is taken at the system pressure [OURS: the core pressure drop of about 0.2 MPa
moves h by v(1 − βT)Δp, about 200 J kg⁻¹ or 0.04 K].

**Library coverage.** Every stated node state lies within the tables of its composition: on
each state axis the node's composition set has, the value is at least the axis's first point
and at most its last (library contract §3.1). At a node with rods, every composition taking
part (§6a) at the bank positions of §9 is checked the same way. A field is not checked against
an axis the set does not have. A value outside is an input error unless the setting
`allow_table_clamps` is 1 (§8); then the cross-section model clamps it to the nearest end
point and counts it, once per node and axis (TM §7.2). With `feedback` 1 only `boron` is
stated and checked; the computed T_D, ρ_m and T_m are clamped and counted whatever the setting,
and a converged result with a clamp in its final state is reported as clamped (output
contract §2).

**Critical boron search.** With the setting `critical_boron_search` 1 (§8) the boron is the
unknown of the search (TM §6.3) and `boron` is its start point, with `feedback` 0 and 1 alike.
The **boron search range** is [C_lo, C_hi]: C_lo the largest first point and C_hi the smallest
last point of the `boron` axes of the composition sets the input compositions bind (§5); a set
without a `boron` axis does not restrict it. The search needs at least one such axis and
C_lo ≤ C_hi, and the start must lie in the range, whatever `allow_table_clamps` is; the search
keeps every boron it sets inside the range, so the boron is never clamped by the tables.

**Xenon and samarium.** With the setting `xenon_samarium` `input` (§8) `xenon_density` and
`samarium_density` are the **input densities**: each node's Xe-135 and Sm-149 density in atoms
per cm³, node averages (TM §10.4), held fixed and added to the absorption cross sections by
TM Eq. (10.9) from the start, with `feedback` 0 and 1 alike. A scalar applies to every node; an
array has the shape of the reactor's map, its values at excluded positions are not read, and
the rule applies at every node. A node whose compositions carry no fission (a reflector) adds
σN with the densities given, which are normally 0. I-135 and Pm-149 are not stated: the steady
state does not use them.

## 8. Settings

The settings document is optional, and so is each member; an absent member takes its
default. Every member is a scalar dataset.

| Dataset | Symbol | Type | Rule | Default | Source of the default |
|---|---|---|---|---|---|
| `kernel` | — | string | `finite_difference` (D̂ = 0), `nem`, `anm` or `hybrid` | `hybrid` | TM §5.8, also for when a node of `hybrid` keeps `nem` |
| `kernel_switch_threshold` | ε_k of TM Eq. (5.27) | float64 | finite, ≥ 0 | 0.01 | O8 |
| `transverse_leakage` | — | string | `quadratic` (TM Eqs. (5.4)–(5.6)) or `flat` (ρ1 = ρ2 = 0) | `quadratic` | TM §5.2 |
| `wielandt_shift_rule` | — | string | `safeguarded` (k_s = max(k_hi, k) + δk, TM Eq. (4.12), where k_hi is the upper end of the bracket held: unshifted (+inf) until a bracket exists, and after each nodal update the bracket of the rebuilt matrix) or `parcs` (k_s = k + δk every iteration) | `safeguarded` | TM §4.7 |
| `wielandt_shift` | δk of TM Eq. (4.8) | float64 | finite, > 0 | 0.04 | TM §4.4 |
| `eigenvalue_tolerance` | ε_k of TM Eq. (4.10) | float64 | finite, > 0 | 5e-6 | TM §4.6 |
| `fission_source_l2_tolerance` | ε_L2 | float64 | finite, > 0 | 5e-5 | TM §4.6 |
| `fission_source_linf_tolerance` | ε_L∞ | float64 | finite, > 0 | 5e-4 | TM §4.6 |
| `inner_reduction` | ε_erf of TM §4.5 | float64 | finite, 0 < ε < 1 | 0.01 | TM §4.5 |
| `inner_iteration_limit` | N_in | integer | ≥ 1 | 5 | PARCS §10.1.7 (N_in = 1 "in most practical calculations", 3 or 5 for irregular convergence; 5 since PostM1.6-x1, when N_in = 1 with BILU3D diverged on IAEA 3D) |
| `outer_iteration_limit` | — | integer | ≥ 1 | 1000 | [OURS] |
| `nodal_update_period` | N_upd of TM §6.1; a short period can stop the solve not converged (see below) | integer | ≥ 1 | 5 | [OURS] |
| `coupling_relaxation` | ω_D of TM §6.2 | float64 | finite, 0 < ω ≤ 1 | 1 | TM §6.2 |
| `adjoint` | — | integer | 0 (off) or 1 (on) | 0 | — |
| `allow_table_clamps` | — | integer | 0 (a stated node state outside its tables is an input error) or 1 (clamped and counted) | 0 | [OURS] (§7) |
| `feedback` | — | integer | 0 (node states stated, §7) or 1 (computed by the steady coupled solve, TM §18.2) | 0 | — (version 2 behaviour) |
| `field_tolerance` | ε_F, the relative L∞ change of ρ_m and of T_D between coupled passes (TM §18.2 step 4) | float64 | finite, > 0 | 5e-4 | milestone 2 plan §2.1 |
| `fuel_rod_tolerance` | ε_T, the largest ring temperature change of the rod iteration (TM §14.4) | float64 | finite, > 0 | 1e-3 | milestone 2 plan §2.1 |
| `channel_tolerance` | the relative stop test of the channel pressure sweep and of the flow split (TM §15.8) | float64 | finite, > 0 | 1e-10 | milestone 2 plan §2.1 |
| `initial_power_shape` | — | string | `cosine` or `flat` (TM §18.2 step 1) | `cosine` | [OURS] |
| `power_relaxation` | ω_P, the under-relaxation of node powers (Dem Eq. (6.26)) | float64 | finite, 0 < ω ≤ 1; 1 is off | 1 | TM §18.2 |
| `inlet_flow_split` | — | string | `equal_pressure_drop` (TM (15.15)) or `uniform_mass_flux` (W_i ∝ A_i, no iteration) | `equal_pressure_drop` | TM §15.8 |
| `friction_coefficient` | a of f = a Re^−b (TM §16.2) | float64 | finite, > 0 | 0.184 | McAdams (milestone 2 plan §3 2.2) |
| `friction_exponent` | b | float64 | finite, ≥ 0 | 0.2 | McAdams |
| `direct_heating_fraction` | η_c of TM (14.2) | float64 | finite, 0 ≤ η < 1 | 0.038 | O10, TM §14.2 |
| `doppler_weight` | ω of TM Eq. (14.10) | float64 | finite, 0 ≤ ω ≤ 1 | 0.42 | DM1.2, TM §14.6 |
| `pellet_rings` | N_f of TM §14.3 | integer | ≥ 1 | 20 | [OURS] |
| `clad_rings` | N_c of TM §14.3 | integer | ≥ 1 | 4 | [OURS] |
| `critical_boron_search` | — | integer | 0 (off) or 1 (the critical boron search of TM §6.3) | 0 | — (version 3 behaviour) |
| `target_eigenvalue` | k_target of TM Eq. (6.1) | float64 | finite, > 0 | 1 | TM §6.3 |
| `boron_worth_estimate` | w of TM §6.3, the decrease of k_eff per ppm | float64 | finite, > 0 | 1e-4 | BEAVRS hot zero power, about 10.8 pcm/ppm (milestone 2 plan §2.1) |
| `boron_step_limit` | ΔC_max of TM §6.3, in ppm | float64 | finite, > 0 | 500 | [OURS]: about 5000 pcm at the default worth |
| `boron_tolerance` | ε_B of TM §6.3, in ppm | float64 | finite, > 0 | 0.05 | milestone 2 plan §2.1 |
| `xenon_samarium` | the poison option of TM §10.5 | string | `none`, `equilibrium` (TM Eq. (10.3) at every nodal-update point) or `input` (the input densities of §7) | `none` | — (version 3 behaviour) |
| `neighbour_correction` | the correction of TM §7.6 | integer | 0 (off) or 1 (on); 1 needs `leakage_coefficient` in the library set of some composition of the map and `/geometry/nodes_per_assembly` ≥ 2 | 1 when the library holds that data for the map, else 0 | milestone 2 plan §3 2.8 |
| `cusping_correction` | the three-node problem around a rod tip inside a node, TM §8.3 | integer | 0 (off) or 1 (on); 1 needs rod banks, a nodal `kernel` and no `flux_weighting_factor` in a bank | 1 where that is so, else 0 | milestone 5 plan §3 5.6 |
| `cusping_meshes` | N_fine, the meshes of every material in the three-node problem | integer | ≥ 1 | 80 | 80 leave 0.3 pcm in a column with one rod, 40 leave 1.2; the error falls with the square |
| `neighbour_correction_tolerance` | largest change of a bracket of TM Eq. (7.6) from one update to the next | float64 | 0 < ε < 1 | 1e-5 | 1e-5 of a cross section is about 1 pcm |

The first fourteen are the **solver options**; `feedback` and the twelve after it are the
**coupling options**, used only when `feedback` is 1 and checked whatever its value; the next
five are the **critical boron options**, used only when `critical_boron_search` is 1 and checked
whatever its value; the last, `xenon_samarium`, is the **poison option**. The two
ε_k are different quantities: the kernel switch threshold compares k∞ with k_eff in a node;
the eigenvalue tolerance bounds the change of k_eff between outer iterations. The tolerance
defaults are PARCS's production values (milestone 1 plan §2.1); verification runs set the
tighter ones explicitly. PARCS
gives no default for N_upd (ΔN₀, "somewhat arbitrary but can be optimized", PARCS §4.2) or
for the outer iteration limit. N_upd changes the path, not the fixed point: the tests (4.10)
are checked on the first CMFD solution after a nodal update (TM §6.1). An iteration that
reaches the outer limit is reported as not converged. A short N_upd can stop the solve not
converged where the coupling corrections are large: a nodal update taken far from the
converged flux can leave a matrix without a positive fundamental mode, so the fission source
stays non-positive (TM §4.7; periods 1 and 2 on two of the verification grids), or, under
`parcs`, make the iteration diverge until the eigenvalue estimate is no longer positive
(TM §4.4). Both are reported (output contract §6). `allow_table_clamps` defaults to 0 so
that a run never extrapolates its tables silently; a clamped state is a modelling choice the
input must state.

The coupling options' tolerance defaults are the production values of milestone 2 plan
§2.1; verification runs set the verification values explicitly. With `feedback` 1 the
coupled pass (TM §18.2 step 3) rides on the nodal update: it runs every N_upd outer
iterations and again when the tests pass, with every kernel; under `finite_difference` it is
a coupled pass without a nodal update. The fixed point does not depend on N_upd,
`power_relaxation` or `initial_power_shape` (TM §18.2), only the path. The sub-solves' own
iteration caps (50 pressure sweeps per channel, 50 flow-split iterations, 50 rod iterations)
are not settings; reaching one stops the run (output contract §2). Ring counts: at the
defaults the discretization errors of T_cl and T_ci are 0.0065 K and 7.6e-4 K at 17.6 kW m⁻¹
with BEAVRS radii (milestone 2 plan §5, fuel rod rows); 0.42 × 0.0065 K of T_D moves k by
about 1e-3 pcm at a Doppler coefficient of a few pcm per kelvin [INFERENCE].

The critical boron options' default ε_B is the production value of milestone 2 plan §2.1
(0.05 ppm, about 0.5 pcm at the worth of BEAVRS hot zero power); verification runs set 1e-8.
The search (TM §6.3) steps at the nodal-update points, with every kernel: under
`finite_difference` every N_upd outer iterations and again when the tests pass, as the coupled
pass does. With `feedback` 1 the step follows the coupled pass of the same point. The found
boron does not depend on `boron`, `boron_worth_estimate` or `boron_step_limit` within the
tolerances, only the path.

The poison option (TM §10.2, §10.5): with `equilibrium` the xenon and samarium densities start
at 0 and are re-evaluated by TM Eq. (10.3) at every nodal-update point, with every kernel and
`feedback` 0 and 1 alike, as the boron step is; with `feedback` 1 after the coupled pass and
before the boron step (TM §18.2 step 3). The densities follow the flux scaled to
`thermal_power`. With `input` they are the stated ones; with `none` there are none, and every
run gives what it gave before this setting existed, bit for bit. Equilibrium then transient
is milestone 3.

### 8.1 Transient

The optional group `transient` of the settings makes the run a **transient**: from the converged steady state at
time 0 the engine advances the core in time (TM §11). It holds, times in s and, as every setting, without `units`:

| Dataset | Symbol | Type | Rule | Default | Source of the default |
|---|---|---|---|---|---|
| `step_end_time` | — | float64 `[n]`, n ≥ 1 | finite, > 0, strictly increasing; the last is the end of the transient | required | — |
| `step_size` | Δt | float64 `[n]` | finite, > 0; the largest step until `step_end_time[i]`; at most 10⁷ steps in an interval | required | — |
| `field_time` | — | float64 `[m]`, m ≥ 1 | finite, > 0, strictly increasing, not after the end; the times whose fields the output holds | none | — |
| `theta` | θ of TM Eq. (11.1); an array gives it per interval of `step_end_time`. Steps much longer than a second need 1: with less the power rings (TM §18.3). The heat of a step weighs its two ends by θ as well, and with θ = 1 the fission source is linear in time (TM §11.3) | float64, scalar or `[n]` | 0.5 ≤ θ ≤ 1 | 0.5 | TM §11.8 |
| `exponential_transform` | — | integer | 0 (off) or 1 (on, TM §11.2) | 1 | TM §11.8 |
| `transform_exponent_limit` | the largest \|α Δt\| of TM §11.2 | float64 | finite, > 0 | 1 | [OURS] (milestone 3 plan §3 3.1) |
| `transform_step_ratio_limit` | the largest ratio of successive steps, either way, with α ≠ 0; a step longer than its predecessor by more also takes the fission source linear (TM §11.3) | float64 | finite, ≥ 1 | 2 | [OURS]; the Captain, 2026-12-27 |
| `step_residual_tolerance` | ε_r2 of TM Eq. (11.9) | float64 | 0 < ε < 1 | 1e-6 | milestone 3 plan §2.1 |
| `step_iteration_limit` | linear iterations of one solve of a step's system; a step with nodal updates solves it once more after each | integer | ≥ 1 | 500 | [OURS] |
| `nodal_update_threshold` | ε_Xsec of TM §11.7 | float64 | finite, ≥ 0 | 1e-3 | [OURS] (milestone 3 plan §3 3.2) |
| `nodal_update_tolerance` | the largest relative change of a node's power from one nodal update of a step to the next | float64 | 0 < ε < 1 | 1e-5 | milestone 3 plan §2.1 |
| `nodal_update_limit` | nodal updates of one step | integer | ≥ 1 | 50 | [OURS] |
| `delayed_fractions` | — | string | `effective` or `physical` | `effective` | the Captain, 2026-12-27 (TM §9.3) |
| `power_control` | what holds the power (TM §18.7): `boron`, the power follows the schedule `power` (§9) and every level finds its critical boron, a sequence of steady states with xenon in time; `none`, the core is free | string | `boron` needs moving xenon | `boron` with moving xenon, else `none` | the Captain, 2026-12-29 |

- **Time levels.** Every `step_end_time`, `field_time` and schedule time (§9) up to the end is a time level. Between two such
  neighbours the steps are equal, as few as `step_size` allows.
- **Delayed fractions.** `physical` takes the library's β_k. `effective` takes β_k of the node state times one ratio per
  library composition: Σ_k β_eff,k / Σ_k β_k averaged over the composition's valid states with Σβ > 0; 1 for a composition without
  delayed neutrons.
- **Nodal kernels.** Every `kernel` of §8 runs in time, with the coupling corrections of the steady state at the start. A step whose
  removal cross sections have changed since the last nodal update by `nodal_update_threshold` or more, relative, in some node
  and group, updates the corrections from its own flux and is solved again, until no node's power changes by more than
  `nodal_update_tolerance` (TM §11.6, §11.7); the others keep them. A threshold of 0 updates in every step. A step whose powers still
  change after `nodal_update_limit` updates is not accepted. With `finite_difference` these settings have no effect.
- **Xenon and samarium** follow the setting `xenon_samarium` of this group (string): `frozen` (default) keeps the densities of the steady state, `transient` moves them in time (TM §10.3) and
  needs `xenon_samarium` `equilibrium` or `input` in §8. Every step is then iterated as with feedback, also with `feedback` 0, and the change of N_Xe takes part in `coupled_tolerance`.
- **Power held by boron** (`power_control` `boron`). Every level is a steady solve: §7 and §8 with their tolerances and limits hold (`field_tolerance`, `outer_iteration_limit`, `boron_tolerance` and so on), and of this group the times, `theta`,
  `field_time` and `xenon_samarium`. The other members are checked but have no effect. `decay_heat` is 0 by default, and 1 is rejected, as is `step_control` 1.
- **Feedback.** With `feedback` 1 every step is iterated between neutronics and thermal hydraulics (TM §18.3), from the coupled steady state. Core flow, inlet
  temperature and system pressure stay those of §7. These settings act with `feedback` 1 only, the first two also with moving xenon, and are checked whatever its value:

| Dataset | Symbol | Type | Rule | Default | Source of the default |
|---|---|---|---|---|---|
| `coupled_tolerance` | the largest relative change of a node's power, of T_D, of ρ_m and with moving xenon of N_Xe from one pass of a step to the next | float64 | 0 < ε < 1 | 1e-4 | milestone 3 plan §3 3.6: 9e-6 in power on BEAVRS |
| `coupled_pass_limit` | passes of one step; a step that needs more is not accepted. The first pass has none to compare with, so a step takes two at least | integer | ≥ 2 | 50 | [OURS] |
| `coupling_sequence` | — | string | `converged`, or `parcs`: the coolant advances once, after the passes (TM §18.3) | `converged` | VISION §2.3 |
| `decay_heat` | — | integer | 0 or 1; 1 needs the library's `/decay_heat` and `decay_heat_fraction` in every set of a composition the map holds at a heated node (one that only a rod brings in needs none) | 1 with `feedback` 1 when the library has them, else 0 | [OURS] |
| `step_control` | — | integer | 0, or 1: steps are halved and doubled by TM §18.5; also with `feedback` 0 | 0 | milestone 3 plan, Proposal 4 |
| `step_power_change_limit` | the largest change of the core power over a step relative to the power at its start, with `step_control` | float64 | finite, > 0 | 0.1 | [OURS] |
| `step_halving_limit` | halvings of a step of the schedule, with `step_control`; a step cut that often is accepted when it converges | integer | 0 to 30 | 10 | [OURS] |
| `step_easy_count` | successive steps of at most half the power change limit after which the step is doubled, up to that of the schedule | integer | ≥ 1 | 3 | [OURS] |


## 9. Control signals

The control signals document holds the knobs: the positions of the rod banks, and for a transient (§8.1) their schedules.

| Dataset | Type and shape | Units | Rule |
|---|---|---|---|
| `rod_bank_position` | float64 `[B]` | `1` | s_b, the position of bank b in steps (§6a); each finite, 0 ≤ s_b ≤ `maximum_step` of its bank; required when the reactor has rod banks, rejected otherwise |
| `pumps_at_rest` | string `[n]` | — | optional, with a plant (§9a): pumps of the plant that stand still at the start, each named once, not all of them. The others then give the core its `core_flow`; when none that `drives_core_flow` is left, the core flow is a result of the pumps beside them and of the buoyancy, and `core_flow` is a first guess (TM §17.12) |

A reactor with rod banks therefore needs the control signals document. Without rod banks the
document may be absent or empty.

The optional group `schedules`, only with a transient (§8.1), holds one group per knob that changes:

| Group | Dataset | Type and shape | Units | Rule |
|---|---|---|---|---|
| `schedules/rod_banks/<b>` | `time` | float64 `[n]`, n ≥ 1 | `s` | below |
|  | `position` | float64 `[n]` | `1` | steps, the bounds of `rod_bank_position`; the first equals `rod_bank_position[b]` |
| `schedules/boron` | `time` | float64 `[n]`, n ≥ 1 | `s` | below |
|  | `change` | float64 `[n]` | `ppm` | finite; the change of the boron of every node against the steady state; the first is 0 |
| `schedules/power` | `time` | float64 `[n]`, n ≥ 1 | `s` | below; only with `power_control` `boron`, which in turn rejects `schedules/boron` |
|  | `fraction` | float64 `[n]` | `1` | finite, ≥ 0; the thermal power over that of the steady state; the first is 1 |
| `schedules/heat_load` | `time` | float64 `[n]`, n ≥ 1 | `s` | below; only with a plant (§9a), as `flow` and `pressure` |
|  | `fraction` | float64 `[n]` | `1` | finite, ≥ 0; the heat load of all steam generators over that of the steady state; the first is 1. Rejected with a secondary side (§9a), whose steam demand decides the heat |
| `schedules/steam_demand` | `time` | float64 `[n]`, n ≥ 1 | `s` | the first is ≥ 0 and may lie after the start; else below; only with a secondary side (§9a), as the next five rows |
|  | `fraction` | float64 `[n]` | `1` | finite, ≥ 0: the steam demand over the full steam flow of all steam generators. Without this schedule the demand of the steady state stays |
|  | `hold_until` | float64 scalar | `s` | optional, ≥ 0 and not after the first time, 0 when absent: until then the demand is that of the steady state, a result (TM (17.19)), and goes from there in a straight line to the first point; equal times are a jump |
| `schedules/steam_valves/<name>` | `time` | float64 `[n]`, n ≥ 1 | `s` | the first is ≥ 0 and may lie after the start; else below; `<name>` is a valve of `steam_side` |
|  | `opening` | float64 `[n]` | `1` | in [0, 1]: of all valves of this name, at any pressure. Up to the first time, and at the steady state, they follow the pressure |
| `schedules/feedwater_temperature` | `time`, `temperature` | float64 `[n]`, n ≥ 1 | `s`, `K` | the first time is ≥ 0 and may lie after the start; else below; in [273.16, 638]. Up to the first time the feedwater has the temperature of its table |
| `schedules/flow` | `time` | float64 `[n]`, n ≥ 1 | `s` | below |
|  | `fraction` | float64 `[n]` | `1` | finite, > 0; the flow into the core over `core_flow`; the first is 1. With this schedule, also a constant one, the core flow is imposed; without it the pumps hold their speeds and the flow follows. Needs a pump that drives the core flow and runs at the start |
| `schedules/pumps/<name>` | `time` | float64 `[n]`, n ≥ 1 | `s` | below; `<name>` is a pump of the plant; one that drives the core flow is rejected together with `schedules/flow` |
|  | `speed` | float64 `[n]` | `1` | finite, ≥ 0; its speed over the steady state's of the running pumps, which is one, and over the rated speed of a pump that does not drive the core flow or when no coolant pump runs at the start; the first is 1, for a pump at rest 0 |
|  | `trip_time` | float64 scalar | `s` | in the place of the other two: ≥ 0; from then on the pump has no motor; rejected for a pump at rest |
| `schedules/pressure` | `time` | float64 `[n]`, n ≥ 1 | `s` | below |
|  | `change` | float64 `[n]` | `Pa` | finite; the change of the system pressure against `system_pressure`; the first is 0. Rejected with a pressurizer, which decides the pressure |
| `schedules/pressurizer/heaters` | `time` | float64 `[n]`, n ≥ 1 | `s` | below; only with a pressurizer (§9a) that has the device, as the next two; from the start on the device is worked by hand and no longer follows the pressure |
|  | `fraction` | float64 `[n]` | `1` | in [0, 1]: of the capacity of proportional and backup heaters together. The first gives the heat loss of the steady state; 0 for a pressurizer full of water, which needs this schedule when it has heaters |
| `schedules/pressurizer/spray` | `time` | float64 `[n]`, n ≥ 1 | `s` | below |
|  | `fraction` | float64 `[n]` | `1` | in [0, 1]: of its capacity; the first is 0 |
| `schedules/pressurizer/relief_valves` | `time` | float64 `[n]`, n ≥ 1 | `s` | below |
|  | `fraction` | float64 `[n]` | `1` | in [0, 1]: of their capacity, at any pressure; the first is 0 |
| `schedules/charging/flow` | `time` | float64 `[n]`, n ≥ 1 | `s` | below; only for a plant with charging (§9a), as the next one |
|  | `flow` | float64 `[n]` | `kg s^-1` | finite, ≥ 0, at most `largest_flow` of the charging where given: the charging flow; the first is the `flow` of the plant. The seal water stays |
| `schedules/charging/auxiliary_spray` | `time` | float64 `[n]`, n ≥ 1 | `s` | the first is ≥ 0 and may lie after the start; else below; needs a pressurizer and `auxiliary_spray_temperature` of the charging |
|  | `fraction` | float64 `[n]` | `1` | in [0, 1]: of the charging flow, led into the pressurizer in the place of the loop (TM §17.7); none up to the first time |
| `schedules/charging/boron` | `time` | float64 `[n]`, n ≥ 1 | `s` | the first is ≥ 0 and may lie after the start; else below |
|  | `boron` | float64 `[n]` | `ppm` | finite, ≥ 0: of all water that comes in from outside. Up to the first time it has the boron of the steady state. With this schedule the boron moves with the water (TM §17.7); rejected together with `schedules/boron`, which changes it everywhere at once |
| `schedules/letdown/flow`, `pressure`, `water_volume` | `time` | float64 `[n]`, n ≥ 1 | `s` | the first is ≥ 0 and may lie after the start; else below; only for a plant with charging, the last two with a pressurizer and `largest_letdown` of the charging. The one that began last holds; no two begin at the same time. Until the first begins the letdown is what comes into the loop |
| the same, in the order of the names | `flow`, `pressure` or `water_volume` | float64 `[n]` | `kg s^-1`, `Pa`, `m^3` | the letdown itself, ≥ 0 and at most `largest_letdown` where given; the pressure, from that of saturation at 273.15 K (§7) and below 20 MPa; the water in the pressurizer, > 0 and below its `volume`. The letdown that reaches the last two at the end of each step, between 0 and `largest_letdown` (TM §17.7) |
| `schedules/valves/<name>`, `heaters/<name>`, `water_sources/<name>` | `time` | float64 `[n]`, n ≥ 1 | `s` | below; `<name>` a valve, a pipe with `heat` or a water source of the plant (§9a) |
| the same | `opening` of a valve, else `fraction` | float64 `[n]` | `1` | 0 to 1, the first that of the plant; of a valve with `holds_temperature` over the opening found at the steady state, the first 1, and never more than fully open; ≥ 0 of the steady heat or flow, the first 1 |

`<b>` is the index of a rod bank, written as in §6a. Times are finite, the first is 0 (but for those of `schedules/letdown`, `schedules/charging/boron` and `auxiliary_spray`, and the three of the secondary side), and none is smaller than the one before.
Between two points a knob is linear in time; after the last it keeps its value. **Two points at one time are a jump**: the knob has the
first value up to and at that time and the second one after it. Three points at one time are rejected. A knob without a
schedule is constant. The boron is given as a change, so that it also applies to the boron a critical boron search finds.

## 9a. Plant

The plant document describes the primary loop: its **loop components** and the **coolant connections** between them. It is
optional; without it the core inlet is the one of §7, in a transient too. It needs `feedback` 1. All quantities are in SI
units. **Elevations** are heights in m above the bottom of the core's heated length (§6), positive upwards.

A steady run solves the loop around the converged core (TM §17.8): §7 still gives the core inlet, so the core's results are those without the
plant, and the loop adds the pump speed, the heat load and the state of every component (output contract §5d). In a transient (§8.1) the
loop feeds the core: heat load, flow and system pressure are knobs (§9), and the enthalpy that enters the core is that of the water the loop brings. The pumps hold the speeds of the steady state, but for those with a schedule, and the core flow follows from them; it may run backwards in a loop, not in the core. Only `schedules/flow` imposes the core flow: the running pumps then turn as fast as it asks for, one at rest stays at rest, and a flow below what passes them at rest has no solution, so that the run stops with that reason. Without a schedule
the heat load of the steady state stays. A transient that holds its power by boron (§8.1) with a plant is rejected.

`/components/` holds one group per component. The group's name is the component's name, any text without a `.`; its string
attribute `kind` is one of those below, and its members are those of its kind and no other. A quantity called *finite* may be
negative.

`count`, an integer ≥ 1, 1 when absent, lets a component of any kind but `core`, `pressure_boundary` and `pressurizer` stand for that many
identical ones in parallel; its data are those of one.

| `kind` | Member | Type | Units | Rule |
|---|---|---|---|---|
| `pipe` | `length` | float64 | `m` | > 0, and not less than the difference of its two elevations |
| | `flow_area` | float64 | `m^2` | > 0 |
| | `loss_coefficient` | float64 | `1` | ≥ 0, on the pipe's flow area; all losses, friction included |
| | `inlet_elevation`, `outlet_elevation` | float64 | `m` | finite |
| | `cells` | integer | — | ≥ 1: equal cells in series |
| | `side_position` | float64 | `1` | in [0, 1]: where the end `side` sits, as a fraction of the length from the inlet; required when a connection uses that end, rejected otherwise |
| `plenum` | `volume` | float64 | `m^3` | > 0; one mixed volume |
| | `bottom_elevation`, `top_elevation` | float64 | `m` | finite, bottom < top |
| | `sectors` | group | — | optional (4.5), only for a plenum that is connected to the core: one part of the plenum per loop, below |
| `steam_generator` | `tube_count` | integer | — | ≥ 1 |
| | `tube_inner_diameter` | float64 | `m` | > 0 |
| | `tube_length` | float64 | `m` | > 0: the mean tube, up and down; not less than twice the height from the tube sheet to the top |
| | `tube_cells` | integer | — | ≥ 2, even |
| | `inlet_plenum_volume`, `outlet_plenum_volume` | float64 | `m^3` | > 0 |
| | `loss_coefficient` | float64 | `1` | ≥ 0: the whole steam generator, on the flow area of its tubes |
| | `conductance` | float64 | `W K^-1` | > 0: UA of all tubes (TM §17.5) |
| | `nozzle_elevation`, `tube_sheet_elevation`, `tube_top_elevation` | float64 | `m` | finite, nozzle ≤ tube sheet < top; inlet and outlet are both at the nozzle elevation |
| | `shell` | group | — | optional (5.2): its secondary side, below |
| `pump` | `elevation` | float64 | `m` | finite; of inlet and outlet |
| | `volume` | float64 | `m^3` | > 0 |
| | `rated_head` | float64 | `m` | > 0 |
| | `rated_flow` | float64 | `m^3 s^-1` | > 0 |
| | `rated_speed` | float64 | `rad s^-1` | > 0 |
| | `rated_torque` | float64 | `N m` | > 0: hydraulic, at the rated point and the rated density |
| | `rated_density` | float64 | `kg m^-3` | > 0: the torque goes with the density of the water over this one; the head in m does not depend on it |
| | `inertia` | float64 | `kg m^2` | > 0: the rotor with its motor |
| | `head_curve`, `torque_curve` | groups | — | the homologous curves, below |
| | `drives_core_flow` | integer | — | 0 or 1, 1 when absent. 0: a pump beside the coolant pumps, which turns at its rated speed at the steady state unless it is in `pumps_at_rest`, whatever `core_flow` or `schedules/flow` says, and takes no seal water (TM §17.12). One pump of the circuit of the core has 1. In other circuits it means nothing |
| `core` | `inlet_loss_coefficient` | float64 | `1` | optional, ≥ 0, on `inlet_flow_area`: a loss of the whole core flow at its inlet; default 0 |
| | `inlet_flow_area` | float64 | `m^2` | > 0; given exactly with a loss coefficient. The core is the channels and the bypass of §6; its inlet is at elevation 0, its outlet at the heated length |
| `pressure_boundary` | `insurge_enthalpy` | float64 | `J kg^-1` | > 0: of the water that enters the loop there, taken at most as that of saturated water. The pressure is `system_pressure` (§7) |
| `pressurizer` | `volume` | float64 | `m^3` | > 0: of water and steam together |
| | `water_volume` | float64 | `m^3` | > 0, at most `volume`: at the steady state; equal to it, the pressurizer is full of water |
| | `water_temperature` | float64 | `K` | given exactly when it is full: liquid water at `system_pressure`; it then has no heat loss, and its heaters are off at the steady state |
| | `proportional_heaters`, `backup_heaters`, `spray`, `relief_valves`, `safety_valves` | groups | — | optional, below |
| | `relief_tank` | group | — | optional, only with valves, below |

**Pressurizer** (TM §17.3). It stands in the place of the pressure boundary: water below steam, or water alone, in one vessel, whose pressure is that of the loop and at the steady state `system_pressure` (§7). Each device is a group:

| Dataset | Type | Units | Rule |
|---|---|---|---|
| `capacity` | float64 | `W` for heaters, else `kg s^-1` | > 0: of all of its kind together |
| `none_at` | float64 | `Pa` | > 0: at this pressure the device gives nothing |
| `full_at` | float64 | `Pa` | > 0: from this pressure on its capacity, linear between; below `none_at` for heaters, above it for spray and valves |
| `from` | string `[n]`, n ≥ 1 | — | `spray` only: the pipes from whose outlet ends the water comes, each named once, in equal parts. Each gives its part times its flow towards the outlet over that at the steady state, 0 to 1; a pipe without such a flow at the steady state, or with less than a thousandth of it, is compared with the largest flow through a running pump |

At `system_pressure` spray and valves are shut. What the heaters give there is the vessel's heat loss, constant from then on; a vessel full of water has none and its heaters are off.

The `relief_tank` takes the steam of both kinds of valves:

| Dataset | Type | Units | Rule |
|---|---|---|---|
| `volume` | float64 | `m^3` | > 0 |
| `water_volume` | float64 | `m^3` | > 0, below `volume`: at the start; nitrogen and vapour have the rest |
| `temperature` | float64 | `K` | > 0, at the start, within the water properties (TM §16.1) |
| `pressure` | float64 | `Pa` | > 0, at the start, above the pressure of the vapour |
| `rupture_pressure` | float64 | `Pa` | above `pressure`: here the rupture disks break, and the tank keeps its state from then on |

**Secondary side** (TM §17.11). Either every steam generator has the optional group `shell` and the plant document the group `/steam_side/`, or none has and there is no such group. Without them the heat load is a knob (§9); with them the steam demand is. The `shell` of a `steam_generator` is that of one:

| Dataset | Type | Units | Rule |
|---|---|---|---|
| `volume` | float64 | `m^3` | > 0: of water and steam together, outside the tubes |
| `full_load_water_volume`, `no_load_water_volume` | float64 | `m^3` | > 0, below `volume`: the water content that the feedwater holds, linear in the steam demand between 0 and 1 and constant above |
| `full_steam_flow` | float64 | `kg s^-1` | > 0: the steam demand is given over the sum of it |
| `walls` | group | | optional, as below: metal that its water and steam touch |

`/steam_side/feedwater/` is required:

| Dataset | Type | Units | Rule |
|---|---|---|---|
| `steam_demand` | float64 `[n]`, n ≥ 1 | `1` | finite, ≥ 0, rising |
| `temperature` | float64 `[n]` | `K` | in [273.16, 638]: at each of them, linear between, constant beyond the ends |
| `control_time` | float64 | `s` | > 0: τ of TM (17.16) |
| `largest_flow` | float64 | `1` | > 0: over `full_steam_flow`, of each steam generator |

`/steam_side/valves/` is optional and holds one group per steam valve (TM (17.18)), of any name:

| Dataset | Type | Units | Rule |
|---|---|---|---|
| `at` | string `[n]`, n ≥ 1 | — | the steam generators that have it, each named once; when absent it stands at the common line |
| `count` | integer | — | ≥ 1, 1 when absent: equal ones at each place; a steam generator with a `count` has them at each of its parallel ones |
| `capacity` | float64 | `kg s^-1` | > 0: of one, open, at the next |
| `capacity_pressure` | float64 | `Pa` | > 0 |
| `shut_at`, `open_at` | float64 | `Pa` | > 0, `open_at` the higher: shut up to the one pressure, open from the other on, linear between |

At the steady state the valves follow the pressure that results. A plant whose steam valves would take more than boils there, at the line or at one steam generator, has no steady state for the engine (exit status 5).

**Sectors of a plenum** (TM §17.2a). The optional group `sectors` holds:

| Dataset | Type and shape | Units | Rule |
|---|---|---|---|
| `component` | string `[n]`, n ≥ 1 | — | the loops: names of components connected to this plenum, each once, not the core; one may stand for several (`count`) only when it is the only one |
| `direction` | float64 `[n]` | `degree` | finite: where the loop enters, seen from the core's centre in the core map, from the direction of rising i towards that of rising j |
| `mixing_width` | float64 scalar | `1` | finite, > 0: over the core radius |

The volume of the plenum is divided equally among the loops. Its other connections, the core's apart, have no direction. A plenum without the group is one mixed volume.

**Metal** (TM §17.2). Every kind but `pressure_boundary` and `pressurizer` takes an optional group `walls` with one group per wall, of any name. Those of the `core` touch the water of the bypass (§6), which must then have a flow; their area is divided over its cells by height:

| Dataset | Type | Units | Rule |
|---|---|---|---|
| `area` | float64 | `m^2` | > 0: touched by the water, of one component of `count`; a steam generator's walls touch the water of its tubes |
| `thickness` | float64 | `m` | > 0: up to the insulated side; a wall wetted on both sides is given as two of half its thickness |
| `material` | string | — | `stainless_steel` or `inconel` (NEA/CSNI/R(2008)6/VOL2 Tables A.7 to A.10, linear between the points) |
| `layers` | integer | — | ≥ 1: equal layers |
| `heat_transfer_coefficient` | float64 | `W m^-2 K^-1` | > 0, constant |

**Homologous curves** (TM §17.4), with ν = flow over rated flow divided by speed over rated speed. Each curve holds three branches, float64 `[n][2]`,
n ≥ 2, `units` = `1`, every value finite; a row is an argument and a value, linear between rows. The arguments rise strictly from the first to the
last of the table.

| Branch | Argument | From, to | Value: head over the rated head, or torque over the rated torque times density / rated density; divided by |
|---|---|---|---|
| `by_speed` | ν | −1, 1 | (speed / rated speed)² |
| `by_forward_flow` | 1/ν, flow forward | 0, 1 | (flow / rated flow)² |
| `by_reversed_flow` | 1/ν, flow reversed | −1, 0 | (flow / rated flow)² |

At the rated point, argument 1 of `by_speed`, the value is 1. The branches meet: `by_forward_flow` has the same value as `by_speed` at 1, and `by_reversed_flow` at −1.

**Heights between the ends.** Along a pipe the height goes linearly from inlet to outlet, so a `side` lies at inlet + `side_position` × (outlet − inlet). In the tubes of a steam
generator it rises linearly from the tube sheet to the top over the first half of `tube_length` and falls back over the second.

`/connections/` holds `from` and `to`, each string `[M]`; connection n joins `from[n]` to `to[n]`, and positive flow goes that way. An **end** is written
`<component>.inlet` or `<component>.outlet`, for a pipe also `<component>.side`; a plenum, a pressure boundary and a pressurizer have no ends and are written with their name alone.

**Charging** (TM §17.7, 4.7). The optional group `/charging/` of the plant document lets water in, and as much out:

| Dataset | Type | Units | Rule |
|---|---|---|---|
| `into` | string | — | a pipe with flow at the steady state: the charging flow enters its last cell |
| `letdown_from` | string | — | such a pipe, which may be the same: the letdown leaves its first cell with the state of the water there |
| `flow` | float64 | `kg s^-1` | ≥ 0: the charging flow at the steady state |
| `temperature` | float64 | `K` | liquid water at `system_pressure` (§7) |
| `seal_flow` | float64 | `kg s^-1` | optional, ≥ 0: into every single pump, one at rest too, constant and on top of `flow` |
| `seal_temperature` | float64 | `K` | given exactly with `seal_flow`; as `temperature` |
| `largest_flow` | float64 | `kg s^-1` | optional, > 0, not below `flow`: the most the charging flow may be; without it there is no limit |
| `largest_letdown` | float64 | `kg s^-1` | optional, > 0: the most the letdown by itself may be |
| `auxiliary_spray_temperature` | float64 | `K` | optional; as `temperature`: of charging water sprayed into the pressurizer |

At the steady state, and in a transient without `schedules/letdown`, the letdown is the sum of all that comes into the loop. The heat this takes out of the loop counts at the steady state too. Without a schedule for its boron the charged water has that of the loop.

Rules of the network:

- `from` names an outlet, `to` an inlet; a side, a plenum, a pressure boundary or a pressurizer may stand in either.
- Every inlet and outlet is connected once, a pressure boundary or a pressurizer once, a plenum and a side any number of times.
- One of the two components is a pipe, a steam generator or the core: the connection takes its inertia and its losses from them.
- Components of different `count` meet only at a plenum or a side, where the parallel ones share the flow equally.
- The two ends lie at the same height within 1e-6 m. A plenum takes a connection at any height between its bottom and its top; the end across gives the height. Elevations
  being absolute, the height differences around every closed path then add up to zero.
- There is one `core`, one `pressure_boundary` or `pressurizer`, and at least one `steam_generator` and one `pump`.
- A path leads along the connections from the core's outlet back to its inlet, and every component is joined to the core by some path, in either direction. A branch that ends in a
  plenum, at the pressure boundary or at the pressurizer is therefore allowed.

**Circuits** (TM §17.10). Components joined by connections form a circuit; a plant may have any number. The circuit of the core
follows all rules above and has the system pressure. Every other circuit has exactly one `pressure_boundary`, whose member
`pressure` (float64, `Pa`, > 0) is required there and rejected in the circuit of the core; it has a closed path or a
`water_source`, and neither a steam generator, a pressurizer nor charging. Its pumps turn at rated speed at the steady state
unless they are in `pumps_at_rest`, and carry its water whatever `schedules/flow` says. Its water carries no boron.

| Kind or member | Members | Type | Units | Rules |
| --- | --- | --- | --- | --- |
| `valve` | `elevation`, `volume`, `flow_area`, `loss_coefficient` | float64 | `m`, `m^3`, `m^2`, `1` | finite; the others > 0. The loss coefficient holds fully open, on the flow area |
| `valve` | `opening` | float64 | `1` | 0 to 1, 1 when absent: at the steady state. The loss grows as 1 / opening²; at 0 no water passes |
| `valve` | `holds_temperature` | integer | — | 0 or 1, 0 when absent; only in the circuit of the core. With 1 the valves so marked get the one opening at which `inlet_temperature` holds with steam generators that take no heat (TM §17.12); `opening`, > 0, is then a first guess. The run is refused when more than fully open would be needed |
| `water_source` | `flow`, `temperature` | float64 | `kg s^-1`, `K` | > 0; liquid at the pressure of its circuit. Joined to the inlet of a pipe, outside the circuit of the core |
| `pipe` | `heat` | float64 | `W` | ≥ 0, 0 when absent: into the water of one pipe, in equal parts to its cells |

Closed valves must leave every cell a way to the place that sets the pressure of its circuit. `valve` takes `count` and `walls`,
`water_source` takes `count`.
From every circuit but that of the core and those with a `water_source` heat connections must lead, directly or through other
circuits, to one of these: its pumps and heaters could otherwise not give off their heat. The circuit of the core has a `pump` of
its own.

`/heat_connections/` is optional and holds one group per heat connection, of any name: heat between the waters of two pipes with
the same number of cells and the same `count`.

| Member | Type | Units | Rules |
| --- | --- | --- | --- |
| `from`, `to` | string | | two different pipes |
| `arrangement` | string | | `counterflow` or `parallel`: which cells face each other |
| `conductance` | float64 | `W K^-1` | > 0, of one pair of pipes; exactly one of this and `wall` |
| `reference_flow`, `flow_exponent` | float64 | `kg s^-1`, `1` | together, beside `conductance`: it holds at this flow of one pipe `from` and follows the flow to this power (TM (17.12)); > 0, the exponent at most 1 |
| `wall` | group | | `area` (`m^2`, of one pair), `thickness` (`m`), `material`, `layers` as in `walls`; `heat_transfer_coefficient_from` and `heat_transfer_coefficient_to` (`W m^-2 K^-1`), all > 0 (TM (17.13)) |

## 9b. Plant without a reactor

A problem input with `plant` and without `reactor` is a plant by itself (TM §17.10). It has no `operating_state`. All rules of
§9a hold but those on the core and its circuit: every circuit follows the rules of the others. `control_signals` may hold
`pumps_at_rest` and, with a transient, `schedules` with `pumps`, `valves`, `heaters` and `water_sources`. `settings` may hold
`transient` with `step_end_time` and `step_size` (§8.1) and nothing else.

## 10. Validation and diagnostics

The engine checks every rule of §1–§9a before it solves anything, collects every failure and
reports them together. A diagnostic reads `<file>: <dataset or attribute>: <entry>: <message>`
(library contract §5); the entry part is left out with its separator where none applies. The
file is the file that holds the object: the problem input, a document file, or the library
for the library's own problems. The location is the object's path inside that file: in the
problem input a document's members are under `/<document>/`, in a document file under `/`. An
attribute is written `<object>@<name>`, the root `/` as `/@<name>`. Entries are written:

- a position: `position (i, j, k)`; a channel position: `position (i, j)`;
- an element of a 1-D dataset: `index <n>`, plus ` group <g>` for an albedo (g = 1, 2);
- an input composition: `input composition <c> ('<set>', '<composition>')`;
- an assembly type: `assembly type <t>`, written before the element entry of its datasets.

At most 20 entry diagnostics are listed per dataset, then one diagnostic giving the number
not listed. The rules checked, in this order, all of them on every run:

1. The problem input exists and opens as HDF5.
2. `format_version` of the problem input (§2); on failure nothing else.
3. Root members (§2): unknown members, missing required documents. Each document present:
   a group or an external link; for a link, its object `/` and its file, which must exist and
   open as HDF5; then the document's `document` and `format_version`. A document that fails
   here is not read further, and checks that need it are skipped. Unknown members and external
   links of a document's root are reported here; those of a named group, with its section.
4. Geometry (§3): types, shapes, units, widths, map shape and values, at least one node.
5. Boundary conditions (§4), the `exterior` face when the map excludes a position.
6. Library path (§5); the library itself (library contract §4).
7. Input compositions (§5): types, lengths, resolution against the library, validity of every
   used one. Resolution and validity are skipped when the library could not be read; types,
   lengths and unknown members are still checked. An unresolved composition is not checked
   for validity; every used one that resolves is, whatever happens to the others.
8. Settings (§8).
9. Thermal-hydraulic description (§6): missing when `feedback` is 1; when present, types,
   shapes, units, values, the model-dependent members, the geometry rules, the flow area and
   the grid elevations, and unused assembly types. Checks that need the widths or the map
   are skipped when those are unusable.
10. Rod banks (§6a): group names, types, shapes, units, values; positions against the map,
    unique names and positions; `rodded_composition` against K. Checks that need the map or
    the compositions are skipped when those are unusable.
11. Operating state (§7): `source`; the datasets `feedback` requires, at every node for a
    node-state array; a dataset `feedback` rejects; the inlet temperature against T_sat(p)
    only when the pressure is valid; with `critical_boron_search` 1, a `boron` that is not a
    scalar; the densities `xenon_samarium` requires (at every node for an array) or rejects.
12. Control signals (§9): unknown members of its root are reported at item 3;
    `rod_bank_position` missing with rod banks, present without them, its type, shape, units
    and values. The bounds are skipped for a bank whose `maximum_step` is unusable.
13. Library coverage (§7), unless `allow_table_clamps` is 1: per stated node-state field, at
    every node whose compositions taking part resolve, each value outside an axis of their
    sets, naming the node position, the axis, the side, the end point and, for a rodded
    composition, the input composition. Skipped when the library, the map or that field is
    unusable; the rodded compositions are skipped when the rod banks or their positions are;
    `boron` is skipped when `critical_boron_search` is 1 or boron holds the power (item 14 checks it).
14. Critical boron search (§7), when `critical_boron_search` is 1 or a transient holds its power by boron (§8.1; then at
    `/settings/transient/power_control`, and `boron` is a scalar): at `/settings/critical_boron_search` no `boron` axis among
    the sets the input compositions bind, or C_lo > C_hi, naming both; at
    `/operating_state/boron` a start outside [C_lo, C_hi], naming the side and the end. Skipped
    when the library or an input composition does not resolve; the start is checked only when
    `boron` is usable, whether or not the map is.
15. Xenon and samarium data (§8), when `xenon_samarium` is not `none`: at
    `/settings/xenon_samarium`, each composition set bound by an input composition (a rodded
    composition is an input composition, §6a, so its set is checked whatever the rod banks are)
    that lacks `sigma_a_Xe135` or `sigma_a_Sm149`, or, with `equilibrium`, `Sigma_f1`,
    `Sigma_f2` or `fission_yield`, one diagnostic per set and quantity naming both (the library
    contract requires `decay_chains` when a set holds them). Reflector sets need the quantities
    too, with zeros where they have no fission or poison. Skipped when the library or an input
    composition does not resolve.
16. Library albedo (§4): at `/reactor/boundary_conditions/<face>@kind`, for each face group of
    kind `library`, `exterior` included, each composition set that lacks `albedo` and is bound by
    a node with a face taking that condition, one diagnostic per face group and set naming both
    the set and the quantity. An `exterior` group no node uses is not checked. Skipped when the
    library or an input composition does not resolve, or the map is unusable.

17. Transient (§8.1): the members of the group, `step_size` of another length than `step_end_time`; at `/settings/transient/decay_heat`,
    1 without the library's data; 1 for it or `step_control` with the power held; at `/settings/transient/delayed_fractions`, with `effective`, each
    composition set bound by an input composition that has `beta` > 0 somewhere and lacks `beta_effective`, naming the set. The last is
    skipped when the library or an input composition does not resolve.
19. Neighbour correction (§8): on, by the setting or by default, without `leakage_coefficient` in any set of the map, or with fewer than
    two nodes per assembly side. Skipped when the library or an input composition does not resolve.
19a. Cusping correction (§8): on by the setting without rod banks, with `finite_difference`, or with a bank that has `flux_weighting_factor`. Skipped when the rod banks are unusable.
18. Schedules (§9): `schedules` without a transient; `heat_load`, `flow`, `pressure`, `pumps`, `pressurizer` or `charging` without a plant; `charging` without one in the plant, its boron beside `boron`, a flow above the largest, auxiliary spray without a pressurizer or its temperature; `letdown` without a plant with charging, a pressure or water content to hold without a pressurizer or `largest_letdown` or out of range, two tables that begin at once; heaters of a full pressurizer without a schedule; `pressurizer` without one in the plant or for a device it does not have, `pressure` beside one, both skipped when the plant is unusable; `steam_demand`, `steam_valves` or `feedwater_temperature` without a secondary side, `heat_load` with one, a name that is no steam valve; a pump group whose name is no pump, without either of its two forms or with both, or beside `flow`, or a trip of a pump at rest, all of it skipped when the plant or `pumps_at_rest` is unusable; `pumps_at_rest` without a plant, no list of strings, and, skipped when the plant is unusable, a name that is no pump or comes twice, all pumps; unknown members, a bank index without a bank; lengths, times, values. The bounds and
    the first position are skipped for a bank whose `maximum_step` or position is unusable. Without
    `critical_boron_search` and with `allow_table_clamps` 0, each boron change other than 0 that takes a node's stated boron below 0 or outside
    the boron axis of the set of its own composition, naming the point, the node farthest outside, its boron and the bound. What
    this cannot foresee, the boron after a search and a rodded composition with a shorter axis, is clamped and counted in the time
    step (output contract §5c).

20. Plant (§9a): at the document's root, `feedback` 0 or `power_control` `boron`; the group names, kinds, members and values of the
    components; the lists of the connections, each end that names no component or no end of it as `index <n>`, unless the
    kind of a component is unknown. When all of that holds, the rules of the network: a component's own geometry and its ends
    at `/plant/components/<name>`, for a pressurizer the first broken rule of its volumes, set points and relief tank and the first pipe of its spray that is none or comes twice, a connection at `/plant/connections` as `index <n>` with the first rule it breaks (its heights only when the
    geometry of both components is in order), the
    number of components of a kind at `/plant/components`; and when every connection and end is in order, the paths; last, when nothing else is wrong and `system_pressure` is usable, spray or valves open at that pressure, at the device. A steam generator without a shell beside `/steam_side/`, or with one without it, and a water content not below the volume, at its component; a steam valve's `at` at its dataset. `/charging/`, once the components and connections are read without fault: its members and values, a name that is no pipe of the plant, a temperature that is not that of liquid water at `system_pressure`, skipped when that is unusable, one of `seal_flow` and `seal_temperature` without the other, and a `flow` above `largest_flow`. A `water_temperature` of the pressurizer that is not that of liquid water at `system_pressure`, or one without a full vessel, or a full vessel without one. That one of its pipes lies on a branch without flow is found when the loop is first solved, as for a pump or a steam generator there. The height
    of the core's outlet is not compared, nor the bypass asked for that walls of the core need, when §6 is unusable.

Entries of item 10 are written `rod bank <b>` before the element entry, an element of
`assembly_positions` as `index <n>`, of `rodded_composition` as `zone <a> input composition
<c>`, of `zone_length` as `zone <a>`, of `flux_weighting_factor` as `zone <a> group <g>`
(g = 1, 2); an element of `rod_bank_position` as `rod bank <b>`.

Shape checks that need the map dimensions are skipped when the widths are unusable, and
per-node checks when the map is; the failures that caused the skip are reported. An
`allow_table_clamps`, a `feedback` or a `critical_boron_search` that breaks its rule is reported
and counts as 0; a `xenon_samarium` that breaks its rule is reported and counts as `none`.

## 11. Changes and versions

Additive changes keep format version 3: a new optional group or dataset, a new setting, a new
boundary `kind`, a new value of `source`. A new setting's default may select a changed engine
method, so an earlier input then gives a different result, provided the input keeps its
meaning, the output records the method used under `methods/`, and a value of the setting
reproduces the earlier method. The engine of the same commit knows every member it accepts;
an older engine rejects a newer member (§1). Anything else (a changed unit, shape, rule,
default or meaning, or a new required member) needs a new format version of the document it
changes and of the problem input.

| Date | Change |
|---|---|
| 2026-11-19 | Version 1, written at the start of sub-milestone 1.3. |
| 2026-11-19 | §8 item 7 wording after review, behaviour unchanged: only resolution and validity are skipped when the library could not be read; a used composition that resolves is checked even when another does not. |
| 2026-11-19 | §8 item 3 wording after review, behaviour unchanged: item 3 names the unknown root members; unknown members of a named group are reported with that group's section. |
| 2026-11-20 | Version 2, frozen at the start of sub-milestone 1.3a (the Captain's decision, milestone 1 plan §9): four input documents in place or in linked document files (§2); the library path resolves against the reactor document's file (§5); the initial state's `source` (§6); library coverage is an input error unless `allow_table_clamps` is 1, replacing version 1 §6, where a state outside the table was clamped and counted without error (§6, §7); the settings document holds the solver options of version 1 §7 under the same names and defaults; control signals must be empty (§8). Version 1 is no longer read. |
| 2026-11-20 | §9 items 3 and 10 wording before delivery, from the first implementation: unknown members and external links of a document's root are reported at item 3, so a member of the control signals document is reported there. |
| 2026-11-28 | Additive, format version 2 kept: the setting `transverse_leakage` (§7), `quadratic` (default) or `flat`. Every version-2 input keeps its meaning; the engine's nodal method changes: a nodal kernel now uses the quadratic transverse leakage of TM §5.2 by default, where the engine of sub-milestone 1.5 used flat leakage, so a one-dimensional nodal line with non-reflective transverse faces gives a different k; `flat` reproduces the earlier result. The method used is recorded in the output's `methods/transverse_leakage` and provenance. |
| 2026-11-29 | Rule wording above, the Captain's decision: a new setting is additive when its default selects a changed engine method recorded under `methods/` and a value of the setting reproduces the earlier method; it was "a new setting with a default that reproduces the version-2 behaviour". No input changes meaning. |
| 2026-11-29 | Default of `inner_iteration_limit` (§7) changed from 1 to 5, the Captain's decision (milestone 1 plan §3 PostM1.6-x1): with the BILU3D preconditioner, N_in = 1 diverged on the three-dimensional IAEA benchmark (PARCS §10.1.7 allows 3 or 5). Format version 2 kept, by the orchestrator's reading pending the Captain's confirmation, because the setting limits iteration effort only: the converged solution is the same within the input's tolerances (TM §4.5), only round-off and iteration counts change, the value used is recorded in the output's `run_record/options/inner_iteration_limit`, and an input that sets 1 reproduces the earlier inner iteration. |
| 2026-11-30 | The Captain confirmed format version 2 for the `inner_iteration_limit` default change of 2026-11-29. |
| 2026-11-30 | Additive, format version 2 kept: the setting `wielandt_shift_rule` (§7), `safeguarded` (default) or `parcs`. The default changes the engine's eigenvalue method (TM §4.7, departure D6): the outer iteration takes the safeguarded shift of TM Eq. (4.12) and a positivity continuation, where the engine before sub-milestone 1.9 took k + δk every iteration; `parcs` reproduces that earlier method bit for bit. The method used is recorded in the output's `methods/eigenvalue_iteration` and `options/wielandt_shift_rule`. |
| 2026-12-01 | Format version 2 kept, no new setting: the method of `safeguarded` (§7) changes with nodal kernels. After each nodal update the eigenvalue bracket is evaluated on the rebuilt matrix, proven with a bound vector and an estimate otherwise, and the first outer iteration after the update is shifted by it instead of unshifted (TM §4.7, Eq. (4.12)); the first iteration of a solve stays unshifted. Nodal results change within the convergence tolerances (TM §4.6); finite-difference results and `parcs` are unchanged bit for bit (milestone 1 plan §3 1.10). |
| 2026-12-01 | Text only, format version 2 kept: §7 states that a short `nodal_update_period` can stop the solve not converged where the coupling corrections are large (milestone 1 plan §3 PostM1.10-x1). No input changes meaning. |
| 2026-12-06 | Version 3, frozen at the start of milestone 2 sub-milestone 2.4 (milestone 2 plan §3 2.4): the `initial_state` document becomes the `operating_state` document (§7), whose members depend on the new setting `feedback`: with 0 the node states are stated as in version 2; with 1 the system pressure, inlet temperature, core flow and inlet boron are given and the node states are computed by the steady coupled solve (TM §18.2); the reactor gains the optional `thermal_hydraulics` group (§6); the coupling options join the settings (§8); validation reads the settings before the thermal-hydraulic description and the operating state (§10); sections from §6 on are renumbered. Version 2 is no longer read: every input writer and test input is migrated in the same commit. |
| 2026-12-06 | Text only, format version 3 kept, from the first implementation: §8 says the coupling options are checked whatever `feedback` is (they were "read only when `feedback` is 1", which left open whether an invalid one is an error with `feedback` 0; it is). |
| 2026-12-06 | Text only, format version 3 kept, from the 2.4 review: §6 states how z_t is evaluated, z_b plus each heated layer's height converted to m and added in layer order, the sum that forms the channel's cell edges (milestone 2 plan §9, blocker B1). "z_b plus the widths, converted to m" left the order open; summing in cm and converting once can exceed the channel's top by one rounding, so a grid at that z_t passed validation and failed the run. |
| 2026-12-07 | Additive, format version 3 kept, frozen at the start of milestone 2 sub-milestone 2.5 (milestone 2 plan §3 2.5): the reactor's optional group `rod_banks` (§6a), with one constant flux-weighting factor per absorber zone and group (Proposal 3 adopted); the control signals document holds `rod_bank_position` (§9), required exactly when the reactor has rod banks; an input composition named as a rodded composition is used (§5); library coverage checks the compositions taking part in a rodded node (§7); validation gains the rod banks as item 10, and the operating state, control signals and library coverage become items 11–13 (§10). An input without rod banks keeps its meaning and its result bit for bit. |
| 2026-12-17 | Additive, format version 3 kept, frozen at the start of milestone 2 sub-milestone 2.6 (milestone 2 plan §3 2.6): the critical boron options `critical_boron_search`, `target_eigenvalue`, `boron_worth_estimate`, `boron_step_limit` and `boron_tolerance` (§8); with the search on, `boron` is a scalar start point with `feedback` 0 and 1 alike, inside the boron search range of the bound sets whatever `allow_table_clamps` is (§7); validation item 14 (§10), and item 13 leaves `boron` to it when the search is on. An input without the search keeps its meaning and its result bit for bit. |
| 2026-12-17 | Text only, at the 2.6 review: a non-scalar `boron` with the search on is reported at item 11, where the reader meets it, not at item 14; item 14 checks the start only when `boron` is usable, whether or not the map is, and its other checks whatever `boron` is. No input changes meaning. |
| 2026-12-18 | Additive, format version 3 kept, frozen at the start of milestone 2 sub-milestone 2.7 (milestone 2 plan §3 2.7): the poison option `xenon_samarium` (§8), `none` (default, every earlier input unchanged bit for bit), `equilibrium` or `input`; the operating-state datasets `xenon_density` and `samarium_density` (§7), required with `input` and rejected otherwise; validation item 15 and the density checks of item 11. |
| 2026-12-18 | Text only, at the 2.7 review: item 15 checks the set of every input composition, rodded ones included, whatever the rod banks are; it said the rodded compositions were skipped when the rod banks were unusable, which the implementation never did. The result of an input is unchanged; only the diagnostics of an input already rejected for its rod banks can differ from that text. |
| 2026-12-25 | Additive, format version 3 kept, milestone 2 sub-milestone 2.8 (milestone 2 plan §3, 2.8 groundwork): the boundary `kind` `library` (§4), the albedo of each node's own composition from the library at the node state; validation item 16 (§10). An input without it keeps its meaning and its result bit for bit. |
| 2026-12-27 | Additive, format version 3 kept, milestone 2 sub-milestone 2.8 (milestone 2 plan §3, 2.8 groundwork; 2 × 2 nodes approved by the Captain): `/geometry/nodes_per_assembly` (§3), the nodal mesh. An input without it keeps its meaning and its result bit for bit. |
| 2026-12-28 | Additive, format version 3 kept, milestone 2 sub-milestone 2.8: the settings `neighbour_correction` and `neighbour_correction_tolerance` (§8). A library without the data keeps its meaning and its result bit for bit. |
| 2026-12-27 | Additive, format version 3 kept, frozen at the start of milestone 3 sub-milestone 3.1 (milestone 3 plan §3 3.1): the settings group `transient` (§8.1), whose presence makes the run a transient; the control signals group `schedules` (§9); validation items 17 and 18. An input without them keeps its meaning and its result bit for bit. |
| 2026-12-27 | Limits and text, format version 3 kept, while 3.1 was built and at its review: the times and step sizes of `transient` carry no `units`, as every setting; at most 10⁷ steps in an interval (§8.1); the delayed-fraction ratio averages the valid states; item 18 checks the boron changes other than 0 against the axis of each node's own composition. No input of an earlier engine is affected. |
| 2026-12-27 | Additive, format version 3 kept, frozen at the start of milestone 3 sub-milestone 3.2 (milestone 3 plan §3 3.2): a transient runs with every kernel; `nodal_update_threshold` and `nodal_updates_per_step` (§8.1); the linear fission source after a much shorter step (milestone 3 Proposal 6). An input with equal steps and `finite_difference` keeps its result bit for bit. |
| 2026-12-27 | Result, format version 3 kept, while 3.2 was built: the last sentence of the row above does not hold. The balance handed from step to step is now that of the computed flux (TM §11.4), which corrects an error of the solver that a very short step multiplied; a transient of an earlier engine changes by about its step tolerance (3.6e-7 in the power of the second core's transient), and by more only after a much shorter step. |
| 2026-12-27 | Changed before 3.2 was delivered: `nodal_updates_per_step` (default 1) is replaced by `nodal_update_tolerance` and `nodal_update_limit` (§8.1). A fixed number leaves the corrections behind the flux: with one update a boron jump in a small core left the power up to 2.2 % off. No delivered engine read the old name. `step_iteration_limit` counts for each solve of a step; without nodal updates a step has one, as before. |
| 2026-12-28 | Additive, format version 3 kept, frozen at the start of milestone 3 sub-milestone 3.6 (milestone 3 plan §3 3.6): a transient with `feedback` 1, no longer rejected; `coupled_tolerance`, `coupled_pass_limit`, `coupling_sequence`, `decay_heat`, `step_control`, `step_power_change_limit`, `step_halving_limit`, `step_easy_count` (§8.1). |
| 2026-12-29 | Additive, format version 3 kept, frozen at the start of milestone 3 sub-milestone 3.7 (milestone 3 plan §3 3.7): `transient/xenon_samarium`, `iodine_density` and `promethium_density`; `theta` per interval. **Changed rules** for earlier inputs: with `feedback` 1 the heat follows θ in every step with θ ≠ 1/2, those after a jump included (was: the mean of both ends); a step with θ = 1 takes the fission source linear (was: parabolic in equal steps); with `feedback` 1 the passes are searched differently, which moves results within `coupled_tolerance`. |
| 2026-12-29 | Format version 3 kept, frozen at the start of milestone 3 sub-milestone 3.7b (milestone 3 plan §3 3.7b): `transient/power_control` and `schedules/power`. A transient with moving xenon now holds its power by default. |
| 2026-12-29 | Additive, format version 3 kept, frozen at the start of milestone 3 sub-milestone 3.8 (milestone 3 plan §3 3.8): the fuel conductivity model `neacrp`. |
| 2026-12-29 | Additive, format version 3 kept, frozen at the start of milestone 4 sub-milestone 4.1 (milestone 4 plan §3 4.1): the optional document `plant` (§9a) and validation item 20. An input without it keeps its meaning and its result bit for bit; the diagnostic for a misplaced external link says "only the documents" where it said "only the four documents". The pressurizer, the metal and the mixing in the vessel follow in 4.5 and 4.6 as new kinds and optional members. |
| 2026-12-29 | Text only, milestone 4 sub-milestone 4.2: a steady run solves the plant (§9a). |
| 2026-12-30 | Format version 3 kept, frozen at the start of milestone 4 sub-milestone 4.3 (milestone 4 plan §3 4.3): `schedules/heat_load`, `schedules/flow`, `schedules/pressure`; a transient with a plant is accepted, except with the power held by boron. |
| 2026-12-30 | Additive, format version 3 kept, frozen at the start of milestone 4 sub-milestone 4.4 (milestone 4 plan §3 4.4): `schedules/pumps`. |
| 2026-12-30 | Format version 3 kept, the Captain's decisions (milestone 4 plan §3 4.4-x1): `pumps_at_rest`; without `schedules/flow` the pumps hold their speeds and the core flow follows (was: the core flow stayed imposed unless a pump had a schedule); a pump's `speed` is a fraction of the running pumps' steady speed. |
| 2026-12-30 | Additive, format version 3 kept, frozen at the start of milestone 4 sub-milestone 4.5 and built there (milestone 4 plan §3 4.5): `sectors` of a plenum, `walls` of a component, the core's `inlet_loss_coefficient` and `inlet_flow_area` (§9a). Changed after the freeze by the Captain: the core takes `walls` too, those that touch the water of the bypass. A plant without them keeps its meaning and its result bit for bit. |
| 2026-12-30 | Format version 3 kept, frozen at the start of milestone 4 sub-milestone 4.6 (milestone 4 plan §3 4.6): `system_pressure` up to 20 MPa (was 16.5 MPa), as the water properties now reach it; the component `pressurizer` with its devices and relief tank (§9a); `schedules/pressurizer`, and `schedules/pressure` rejected beside a pressurizer (§9). A plant with a pressure boundary keeps its meaning and its result bit for bit. |
| 2026-12-30 | Additive, format version 3 kept, milestone 4 sub-milestone 4.7 (milestone 4 plan §3 4.7): `/charging/` of the plant document (§9a), `schedules/charging/flow` and `boron` (§9). |
| 2026-12-31 | Additive, format version 3 kept, milestone 5 sub-milestone 5.1 (milestone 5 plan §3 5.1): kinds `valve` and `water_source`, pipe `heat`, `pressure` of a pressure boundary, `/heat_connections/`, circuits (§9a); `schedules/valves`, `heaters` and `water_sources` (§9); a plant without a reactor (§9b). |
| 2027-01-01 | Additive, format version 3 kept, milestone 5 sub-milestone 5.2 (milestone 5 plan §3 5.2): the secondary side, `shell` of a steam generator and `/steam_side/` (§9a); `schedules/steam_demand`, `steam_valves` and `feedwater_temperature` (§9). A plant without them keeps its meaning and its result bit for bit. |
| 2027-01-02 | Format version 3 kept, milestone 5 sub-milestone 5.6 (milestone 5 plan §3 5.6): the settings `cusping_correction` and `cusping_meshes` (§8). Changed: with rod banks, a nodal kernel and no `flux_weighting_factor` the correction is on, so that a core with a tip inside a node gives another k; `cusping_correction` 0 gives the old one. Every other input keeps its result. |
| 2027-01-02 | Additive, format version 3 kept, milestone 5 sub-milestone 5.4 (milestone 5 plan §3 5.4): `rod_pitch` of an assembly type (§6); `drives_core_flow` of a pump and `holds_temperature` of a valve (§9a); `pumps_at_rest` may name every coolant pump when another pump runs (§7); the schedule of a valve that holds the temperature (§9). A plant without them keeps its meaning. |
| 2027-01-01 | Additive, format version 3 kept, milestone 5 sub-milestone 5.3 (milestone 5 plan §3 5.3): `water_temperature` of a pressurizer, whose `water_volume` may now be all of its `volume`; `largest_flow`, `largest_letdown` and `auxiliary_spray_temperature` of the charging (§9a); `schedules/letdown` and `schedules/charging/auxiliary_spray` (§9). A plant without them keeps its meaning. |
