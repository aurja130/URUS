# Nodal library contract · format version 2

The layout, units and validity rules of the nodal library: the HDF5 file of nodal data the
engine reads (TM §3.4, §7, §19.3). Version 1 was written in sub-milestone 1.2 (milestone 1
plan §3) and froze when 1.2 closed. Version 2 was frozen at the start of DM1.3 (DM1 plan §4.1,
§6), 2026-12-06, for libraries from single-assembly lattice calculations. A change needs a new
format version unless it is additive (§8). Terms: `Planning/DBC/DEFINITIONS.md`.

The library writer in `external/BEAVRS_minimal` produces it; the engine reads and validates
it (`src/nts/io/nodal_library.hpp`). The engine reads versions 1 and 2. The present library
(§7.3) stays at version 1; lattice libraries (§7.5) are version 2.

**Version 2 against version 1:**

- `Sigma_a1`, `Sigma_a2` are absorption net of the (n,xn) gain (§3.3). In a version-1 file
  they are the gross absorption, and the engine uses them as stored.
- New optional quantities: effective delayed fractions, corner discontinuity factors, form
  functions, detector data, microscopic xenon and samarium absorption, effective fission
  yields, energy fractions of the decay-heat groups (§3.3).
- File-level constants: the decay-heat groups (§3.5) and the xenon and samarium chains (§3.6).
- The `std_dev` attribute `method` gains the value `tally, reported upper bound` (§3.3).

## 1. Conventions

- **Units.** One accepted unit per quantity, written in its `units` attribute exactly as in
  the tables below. The engine rejects any other unit string. The units are the engine's
  internal units (cm, s, K, kg m⁻³, ppm, J), so the engine converts nothing. Microscopic
  cross sections are in cm².
- **Types.** Floating-point datasets are IEEE 754 binary64 (`float64`). Integer attributes
  are any HDF5 integer type. Strings, both datasets and attributes, are variable-length UTF-8
  (h5py's `str`); the engine also reads fixed-length strings.
- **Compression.** Datasets may be chunked and compressed with HDF5's built-in gzip and shuffle
  filters only.
- **Groups.** Energy group 1 (index 0) is fast, group 2 (index 1) is thermal, split at
  0.625 eV. Delayed groups are indexed 0–7. Exactly two energy groups and eight delayed groups
  (O2); a file stating any other count is rejected. The number of decay-heat groups G is the
  length of `/decay_heat/decay_constant` (§3.5).
- **Order.** Multi-dimensional datasets are row-major (C order), the last index fastest.

## 2. Root attributes

| Attribute | Type | Value |
|---|---|---|
| `format_version` | integer | `1` or `2` |
| `energy_groups` | integer | `2` |
| `delayed_groups` | integer | `8` |
| `group_boundary_eV` | float64 | Boundary between groups 1 and 2, eV; finite and > 0 (`0.625`) |
| `generator` | string | Name of the program that wrote the file, non-empty |
| `generator_commit` | string | Git commit of that program, with `-dirty` appended when its working tree had changes, non-empty |

The root holds the group `composition_sets` and may hold the groups `provenance` (§6),
`decay_heat` (§3.5) and `decay_chains` (§3.6). Other root members are ignored. In a version-1
file the engine ignores `decay_heat` and `decay_chains` too.

## 3. Composition sets

`/composition_sets/<set>/` holds compositions that share one table of branch states. A file
has at least one set. Set names are unique HDF5 link names.

### 3.1 Axes

`/composition_sets/<set>/axes/<axis>`: one 1-D float64 dataset per axis of the set, drawn
from this vocabulary:

| Axis | Units | Points |
|---|---|---|
| `fuel_temperature` | `K` | > 0 |
| `moderator_density` | `kg m^-3` | > 0 |
| `moderator_temperature` | `K` | > 0 |
| `boron` | `ppm` | ≥ 0 |

- A set has zero to four axes; a name outside the vocabulary is rejected.
- The dimension order of every table in the set is the vocabulary order above, restricted to
  the axes present. The set's state count S is the product of the axis lengths (1 with no
  axes); a branch state of the set is one point of each axis.
- Each axis has length ≥ 1; its points are finite, within the bounds above and strictly
  ascending; its `units` attribute is the unit of the table.
- A length-1 axis is a fixed value: the interpolation (1.3, TM §7.2) clamps any other state
  on it.

### 3.2 Compositions

`/composition_sets/<set>/names`: 1-D string dataset of length N ≥ 1, the composition names,
each non-empty and unique within the set. Composition c of the set is `names[c]`.

### 3.3 Quantities

`/composition_sets/<set>/<quantity>/` is a group holding two float64 datasets, `value` and
`std_dev` (one standard deviation, same units), of identical shape `[N, axes…, extra…]`. The
group carries the `units` attribute. The `std_dev` dataset carries the string attribute
`method`, one of:

- `tally`: the standard deviation openmc.mgxs computes for the quantity (version 1);
- `tally, reported upper bound`: the standard deviation OpenMC reports for a lattice
  calculation, which overstates the true spread of the result (decision B6; DM1 sizing
  analysis, replica check);
- `first-order propagation without correlations`: propagated by the writer (§7);
- `least-squares fit`: the standard error of a fitted coefficient (`leakage_coefficient`, 2026-12-28).

The engine does not interpret `method`.

| Quantity | Symbol (TM §2) | Units | Extra dimensions | Required | Entry rule |
|---|---|---|---|---|---|
| `D1`, `D2` | $D_1$, $D_2$ | `cm` | — | yes | > 0 |
| `Sigma_a1`, `Sigma_a2` | $\Sigma_{a1}$, $\Sigma_{a2}$; version 2: absorption minus the (n,xn) gain, $\Sigma_{ag}-\sum_{g'}(\nu_s\Sigma_{s,gg'}-\Sigma_{s,gg'})$ | `cm^-1` | — | yes | > 0 |
| `Sigma_s12` | $\Sigma_{12}$, the effective down-scatter of TM Eq. (3.5) | `cm^-1` | — | yes | > 0 |
| `Sigma_s21` | $\Sigma_{21}$, the tallied up-scatter, kept for traceability; the engine assumes none (TM §3.1, assumption 4) | `cm^-1` | — | yes | ≥ 0 |
| `nu_Sigma_f1`, `nu_Sigma_f2` | $\nu\Sigma_{f1}$, $\nu\Sigma_{f2}$ | `cm^-1` | — | yes | ≥ 0 |
| `kappa_Sigma_f1`, `kappa_Sigma_f2` | $\kappa\Sigma_{f1}$, $\kappa\Sigma_{f2}$ | `J cm^-1` | — | yes | ≥ 0 |
| `inv_v1`, `inv_v2` | $1/v_1$, $1/v_2$ | `s cm^-1` | — | yes | > 0 |
| `beta` | $\beta_k$, physical delayed fractions | `1` | `[8]` delayed group | yes | each ≥ 0; their sum < 1 |
| `lambda` | $\lambda_k$ | `s^-1` | `[8]` delayed group | yes | each ≥ 0, and > 0 where $\beta_k$ > 0 or (version 2) the entry's $\beta_{\text{eff},k}$ > 0 |
| `Sigma_f1`, `Sigma_f2` | $\Sigma_{f1}$, $\Sigma_{f2}$ (data item L3) | `cm^-1` | — | no | ≥ 0 |
| `discontinuity_factor` | $f_{g,u\pm}$ (TM §5.6, §5.9; data item L1) | `1` | `[6, 2]` face (x−, x+, y−, y+, z−, z+), energy group | no | > 0 |
| `discontinuity_matrix` | $F$, the factor matrix of a reflector face: the surface flux is $F\phi$ (TM Eq. (5.29); data item L11); version 2; a set holds this or `discontinuity_factor`, not both | `1` | `[6, 2, 2]` face (x−, x+, y−, y+, z−, z+), energy group of the surface flux, energy group of the homogeneous flux | no | $F_{11}$, $F_{22}$ > 0; $F_{12}$ = 0 |
| `beta_effective` | $\beta_{\text{eff},k}$, effective delayed fractions (data item L9); version 2 | `1` | `[8]` delayed group | no | each ≥ 0; their sum < 1 |
| `corner_discontinuity_factor` | Corner discontinuity factors (TM §13.5; data item L10); version 2 | `1` | `[4, 2]` corner (x−y−, x+y−, x−y+, x+y+), energy group | no | > 0 |
| `form_function` | $f_g(x,y)$ per pin (TM Eq. (13.1); data item L10); version 2 | `1` | `[P, P, 2]` pin row (y− first), pin column (x− first), energy group; P ≥ 1 read from the shape | no | ≥ 0 |
| `detector_cross_section` | $\sigma^d_g$, microscopic fission cross section of the detector nuclide at the detector (TM Eq. (13.5); data item L10); version 2 | `cm^2` | `[2]` energy group | no | > 0 |
| `detector_form_function` | $f^d_g$, detector flux over the node-average flux (TM Eq. (13.5)); version 2 | `1` | `[2]` energy group | no | > 0 |
| `sigma_a_Xe135`, `sigma_a_Sm149` | $\sigma^\text{Xe}_{ag}$, $\sigma^\text{Sm}_{ag}$, node-effective microscopic absorption (TM §10.4; data item L7); version 2 | `cm^2` | `[2]` energy group | no | ≥ 0 |
| `fission_yield` | $\gamma_I$, $\gamma_\text{Xe}$, $\gamma_\text{Pm}$, effective yields per fission (TM §10.1; data item L7); version 2 | `1` | `[3]` nuclide (I-135, Xe-135, Pm-149) | no | ≥ 0 |
| `decay_heat_fraction` | $\alpha_i$, energy fractions of the decay-heat groups (TM §12.1; data item L8); version 2 | `1` | `[G]` decay-heat group (§3.5) | no | each ≥ 0; their sum < 1 |
| `albedo` | $\alpha_g$, the outward net current over the homogeneous surface flux at a reflector composition's outer faces, $J_g=\alpha_g\phi_g$ (TM Eq. (4.4); data item L11); version 2 | `1` | `[2]` energy group | no | ≥ 0 |

| `leakage_coefficient` | $a_{x,g}$ of TM Eq. (7.6), the relative change of a cross section per leakage over flux; version 2 | `cm` | `[5, 2]` cross section ($\Sigma_{a1}$, $\Sigma_{a2}$, $\Sigma_{12}$, $\nu\Sigma_{f1}$, $\nu\Sigma_{f2}$), energy group of the leakage | no | any |
| `flux_slope_coefficient` | $c_{x,u}$ of TM Eq. (7.6), the relative change per relative rise of the flux of the cross section's group across the assembly; version 2; only with `leakage_coefficient` | `1` | `[5, 2]` cross section as above, direction (x, y) | no | any |

Every value in an entry rule is also finite. A zero delayed abundance is allowed (P7). A
present optional quantity follows every rule of a required one; an absent one means the
engine's default (no $\Sigma_f$ data; discontinuity factors equal to one; no effective
fractions, corner factors, form functions, detector, xenon, samarium, decay-heat, albedo or
neighbour-correction data).
The quantities marked version 2 are read only from a version-2 file; in a version-1 file
they are unknown members (§8).

**Why $\Sigma_{12}$ > 0 and not ≥ 0.** Every material in a light-water core down-scatters; an
exact zero arises only from a tally that scored nothing (TM §19.3), and an effective value
≤ 0 means the up-scatter correction (3.5) overshoots on noisy tallies. Neither is usable.

**Why $\Sigma_a$ net of (n,xn).** The two-group balance counts an (n,xn) reaction as one
neutron lost and its x neutrons scattered (the ν-scatter matrix carries them). Without the
gain the infinite-medium eigenvalue misses the Monte Carlo one by −119 to −204 pcm (DM1 sizing
analysis §1).

**Factors at the reflector (version 2, optional).** `/composition_sets/<set>/reflector_face_factor`: float64 `[2, 2]`, units `1`, each finite and > 0: $e_g$ of TM Eq. (7.7), class (outward corner, other) by
energy group (fast, thermal). Only in a set with `leakage_coefficient`; it is used with the neighbour correction.

### 3.4 Entries and the validity flag

An **entry** is one composition at one branch state: index `[c, i₁, …]` of the leading
dimensions. `/composition_sets/<set>/valid` is a uint8 dataset of shape `[N, axes…]`:

- `1`: the entry holds physical values. Every quantity present satisfies its entry rule in
  every component, and every standard deviation is finite and ≥ 0.
- `0`: the entry holds no physical value (data item L14). Its values are undefined and may be
  NaN, infinite or of any sign; nothing may compute with them.

The writer sets `0` exactly where some quantity breaks its entry rule or some standard
deviation is non-finite or negative.

### 3.5 Decay-heat groups (version 2)

`/decay_heat/` holds the file-level constants of the decay-heat groups (TM §12; data item L8):

| Member | Type | Meaning |
|---|---|---|
| `decay_constant` | float64 `[G]`, attribute `units` = `s^-1` | $\zeta_i$; G ≥ 1; each finite and > 0 |
| `amplitude` | float64 `[G]`, attribute `units` = `MeV s^-1` | The group amplitude per fission of the source curve; provenance |
| `nuclide` | string `[G]` | The fissioning nuclide of the group; provenance |
| attribute `source` | string | The source of the constants |

Required when some set holds `decay_heat_fraction`, whose last dimension is then G. The
engine reads `decay_constant`; `amplitude`, `nuclide` and `source` are provenance.

### 3.6 Xenon and samarium chains (version 2)

`/decay_chains/` holds the decay constants of TM Eqs. (10.1)–(10.2):

| Member | Type | Meaning |
|---|---|---|
| `decay_constant` | float64 `[3]`, attribute `units` = `s^-1` | $\lambda_I$, $\lambda_\text{Xe}$, $\lambda_\text{Pm}$ in that order; each finite and > 0 |
| attribute `source` | string | The source of the constants |

Required when some set holds `fission_yield`, `sigma_a_Xe135` or `sigma_a_Sm149`.

## 4. What the engine checks when it reads a library

All failures are collected and reported together; each diagnostic names the file, the
dataset or attribute, the entry where there is one, and the rule. At most 20 entry
diagnostics are listed per dataset, followed by one diagnostic giving the number not listed.
Items 3 to 6 are checked only when item 2 finds format version 1 or 2, 2 energy groups and 8
delayed groups, because every set's layout depends on them.

1. The file opens as HDF5.
2. Root attributes of §2: present, of the stated type, with the stated value or bound.
3. `composition_sets` exists and holds at least one set.
4. Per set: the axis rules of §3.1; `names` per §3.2; every required quantity present; for
   every present quantity, both datasets float64 with the shape of §3.3 and the `units`
   attribute exactly as tabled; `valid` uint8 of shape `[N, axes…]` holding only 0 and 1.
5. Per set, every entry with `valid = 1` satisfies §3.4. A violation means the writer is
   wrong; the file is rejected, naming composition, quantity, component and branch state.
6. Version 2: `decay_heat` (§3.5) and `decay_chains` (§3.6) present where required, with the
   stated types, shapes, units and bounds; `decay_heat_fraction`'s last dimension equal to G.

Members the engine does not know are ignored (§8), except that an unknown axis is rejected
because it changes every shape.

**Per composition in use.** A problem input (1.3) uses some compositions; the engine rejects
a used composition with any entry of `valid = 0`, naming the composition and the entry. An
unused composition may hold invalid entries.

## 5. Diagnostic naming

A diagnostic reads `<file>: <dataset or attribute>: <entry>: <message>`; where no entry
applies, the entry part is left out with its separator. An entry is written as
`composition <c> '<name>', <axis>[<i>] = <point> <units>, …` followed, for a quantity with
extra dimensions, by its component: `delayed group <k>`, `face <face>, group <g>`,
`corner <corner>, group <g>` (corner `x-y-`, `x+y-`, `x-y+`, `x+y+`),
`pin row <i>, column <j>, group <g>`, `group <g>`, `nuclide <name>` (`I-135`, `Xe-135`,
`Pm-149`) or `decay-heat group <i>`. Energy groups are named 1 and 2, as in the quantity
names; every other index in a diagnostic is zero-based as in the file.

## 6. Provenance

`/provenance` records where every entry came from. The engine does not read it.

Attributes: `openmc_version` (string), `nuclear_data` (string; declared by whoever runs the
writer, because a statepoint does not record its nuclear data library), `batches`,
`inactive_batches`, `particles` (integers; identical in every run, else the writer stops).

`/provenance/runs/`: parallel 1-D datasets over the R runs read:

| Dataset | Type | Meaning |
|---|---|---|
| `directory` | string | Name of the run's directory |
| `statepoint_sha256` | string | SHA-256 of the statepoint file, hexadecimal |
| `k_eff`, `k_eff_std_dev` | float64 | The run's combined k-effective and its standard deviation |
| `seed` | integer | The run's random-number seed |

`/provenance/composition_sets/<set>/run_index`: int32 `[N, axes…]`, the run each entry was
extracted from (row of `/provenance/runs`); in the reflector set `[N, axes…, 2]`, the runs beside
the two fuels in the order of `fuels`.

`/provenance/tally_mesh` (present library): attributes `dimension` (3 integers, x, y, z),
`lower_left` and `upper_right` (3 float64, cm) of the mesh the tallies were scored on.

`/provenance/lattice` (lattice library, §7.5): float64 attributes `assembly_pitch_cm`,
`pin_pitch_cm`, `slice_height_cm`, `edge_strip_cm`, `detector_half_width_cm`,
`pellet_radius_cm`; integer attributes `pins_per_side`, `fuel_pins`; string attributes
`detector_nuclide`, `fission_yield_source`, `model_commit` (the submodule commit the runs
recorded, or `unrecorded` for runs that did not record it). Runs that recorded the
reproducibility pin (DM1 plan §2.4) add string attributes `openmc_package` (the OpenMC conda
package as `name version build channel`), `environment_sha256` (SHA-256 over the campaign
environment's package list) and `nuclear_data_sha256` (SHA-256 of the nuclear data's
`manifest.json`); every run of the library recorded the same values, else the writer stops.

`/provenance/reflectors` (reflector library, §7.6): float64 attributes `assembly_pitch_cm`,
`slice_height_cm`, `reflector_node_height_cm`, `strip_width_cm`, `water_extension_cm`,
`fuel_temperature_K`; for each state axis the set lacks (§7.6) `fixed_<axis>`, the runs' value;
string attributes `fuels` (the two fuels of the matrix), `diffusion_coefficient` (how `D1` and `D2`
were formed, §7.6), `longer_warm_up` (only when some runs, repeats of others, had more inactive
batches than §6's `inactive_batches`: their directories with the number; their active batches are
the same), `model_commit` (as for
the lattice: `unrecorded` for runs that did not record it). Runs that recorded the
reproducibility pin add `openmc_package`, `environment_sha256` and `nuclear_data_sha256` as for
`/provenance/lattice`; every run of the set recorded the same values, else the writer stops
(two model commits that hold the same reflector model files count as equal; the first is written).
In a file that also holds a lattice set the package and the two SHA-256 equal those of
`/provenance/lattice` (both absent counts as equal), else the writer stops; the two
`model_commit` may differ. The reflector runs are rows of `/provenance/runs` after the lattice
runs. (Clarified 2026-12-23, before any run: the pin attributes were listed as always present.)

The writer may add further provenance (§7.4).

## 7. The library writer

`external/BEAVRS_minimal/library_writer.py` re-extracts every quantity from the statepoints
of a directory given as an argument; it runs no transport calculation. Extraction uses
openmc.mgxs (`nodal_extraction.py`, shared with `run_model.py`). One writer serves the present
library (§7.3, version 1), lattice libraries (§7.5, version 2) and reflector libraries (§7.6,
version 2), the last two alone or together in one file.

### 7.1 Per run

- Mean and standard deviation of $D_g$, $\Sigma_{ag}$, the ν-scatter matrix (giving
  $\Sigma_{12}$ and $\Sigma_{21}$), $\nu\Sigma_{fg}$, $\kappa\Sigma_{fg}$, $1/v_g$, the
  delayed ν-fission per delayed group, the decay rates, and the node flux $\bar\phi_g$.
- openmc.mgxs replaces NaN by 0 and ±∞ by ±1.797 693 134 862 315 7 × 10³⁰⁸ (`np.nan_to_num`).
  The writer turns ±that value back into ±∞ in every value and standard deviation, so an
  infinite diffusion coefficient from an empty tally breaks the finiteness rule instead of
  passing as a huge number. A 0 that was NaN stays 0 and breaks the > 0 rules.
- **Effective down-scatter**, TM Eq. (3.5):
  $\Sigma_{12}^\text{eff}=\Sigma_{12}-\Sigma_{21}\,\bar\phi_2/\bar\phi_1$ with the node's tallied
  flux. Standard deviation propagated to first order without correlations:
  $\sigma^2=\sigma_{\Sigma_{12}}^2+r^2\sigma_{\Sigma_{21}}^2+(\Sigma_{21}/\bar\phi_1)^2\sigma_{\phi_2}^2+(\Sigma_{21}r/\bar\phi_1)^2\sigma_{\phi_1}^2$,
  $r=\bar\phi_2/\bar\phi_1$. Where $\bar\phi_1 = 0$ the value is NaN and the entry invalid.
- **Delayed fractions**, as `run_model.py` defined them (TM §7.5): with
  $P_k=\sum_g\nu_{d,k}\Sigma_{fg}\bar\phi_g$ and $P=\sum_g\nu\Sigma_{fg}\bar\phi_g$,
  $\beta_k=P_k/P$ where $P>0$, else 0. Standard deviation to first order without
  correlations:
  $\sigma_{\beta_k}^2=\sum_g\big[(\bar\phi_g/P)^2\sigma_{\nu_{d,k}\Sigma_{fg}}^2+(\beta_k\bar\phi_g/P)^2\sigma_{\nu\Sigma_{fg}}^2+((\nu_{d,k}\Sigma_{fg}-\beta_k\nu\Sigma_{fg})/P)^2\sigma_{\phi_g}^2\big]$;
  0 where $P\le 0$.
- $\kappa\Sigma_{fg}$ is converted from eV cm⁻¹ to J cm⁻¹ with 1 eV = 1.602 176 634 × 10⁻¹⁹ J
  (exact, SI 2019), value and standard deviation.

### 7.2 Branch states of a run

Read from the run's `materials.xml` (present library) or `model.xml` (lattice runs), never
from its directory name: the fuel temperature is the temperature of the materials whose name
starts with `Fuel ` (all equal, else the writer stops); the moderator temperature is that of
`Borated Water`; boron is the mass fraction of boron in `Borated Water` × 10⁶ (rounded to
1e-6 ppm for the present library, as it was first written; unrounded for lattice runs); the moderator
density is the water density $\rho_\text{solution}(1 - C_B\times10^{-6})$, which inverts
`openmc.model.borated_water`, in kg m⁻³. The rod state of the present library comes from the
directory name (`CR_0` all banks out, `CR_1` all in).

### 7.3 The present library

The 72 statepoints of `~/Programming/OpenMC_inputs/BEAVRS_minimal/beavrs_parameter_sweep/`
(6 fuel temperatures × 6 moderator states × 2 rod states, TM §19.3) give one set,
`beavrs_full_core`, written at format version 1:

- Axes `fuel_temperature` (6), `moderator_density` (6, sorted ascending), `boron` (1:
  975 ppm). The moderator temperature rides on the density (TM §7.3) and is no axis; it is
  recorded in `/provenance/composition_sets/beavrs_full_core/moderator_temperature`, aligned
  with the density axis.
- N = 7650 compositions: each of the 15 × 15 × 17 tally-mesh nodes unrodded and rodded
  (TM §7.1). Composition `c = r·3825 + x + 15y + 225z` with r = 0 unrodded, 1 rodded and
  x, y, z the mesh indices, x fastest; its name is `unrodded_xXX_yYY_zZZ` or
  `rodded_xXX_yYY_zZZ`, indices zero-based and two digits.
- The file replaces `beavrs_kinetics_library.hdf5` at the same path in the submodule.

### 7.4 Reproduction check

Before it writes the present library over the previous file, the writer compares every raw
quantity it extracted ($D_g$, $\Sigma_{ag}$, the raw $\Sigma_{12}$ before Eq. (3.5),
$\nu\Sigma_{fg}$, $\kappa\Sigma_{fg}$ in eV cm⁻¹, $1/v_g$, $\beta_k$, $\lambda_k$) with the
previous file, entry by entry, matched by branch state. Every value must be bit-identical,
with NaN at the same entries. Any difference stops the writer and is reported. The check's
result is recorded as the provenance attribute `reproduction_check`.

### 7.5 Lattice libraries

The runs of a lattice campaign (`dm1_sizing/lattice_model.py`: one assembly in a reflective
box on a slice of height $H$, assembly pitch $a$, pin pitch $p$, $P$ pins per side) give one
set, `beavrs_assemblies`, written at format version 2.

**Runs read.** Every run directory holding `done.json`, `model.xml`, `summary.h5` and one
statepoint. A run without the library tallies or iterated fission probability stops the
writer. The composition is `done.json`'s `composition.name`; the branch state is read per §7.2
and must match `done.json`'s `state` (fuel and moderator temperature within 1e-9 K, density
and boron within 1e-9 relative, 1e-9 ppm absolute at zero boron), else the writer stops.

**Set.** Axes `fuel_temperature`, `moderator_density`, `moderator_temperature`, `boron`, each
the sorted distinct values of the runs. Every run composition must have exactly one run at
every branch state of the tensor, else the writer stops and names the missing and the repeated
entries. The set's compositions are the run compositions and their rotated compositions (below),
in sorted name order.

**Layout symmetry and rotated compositions** (the Captain's decision of 2026-12-15). Frame: x+
is east and y+ north, the frame of the lattice model and of the BEAVRS core map (row 1 north,
column R west); a problem input that places a rotated composition uses the same frame. The
layout $L$ of a run composition is the 17×17 map of the positions holding a burnable-absorber
rod in the BEAVRS assembly definition (`beavrs/assemblies.py`) of its `done.json`
`composition.pattern`; a pattern without absorber rods (rodded patterns included) has the empty
layout. Its layout symmetry $S$ is the set of the eight symmetries of the square about its
centre, in this order: rotations by 0°, 90°, 180° and 270° counterclockwise seen from +z, then
the reflections x → −x, y → −y, in the south-west–north-east diagonal and in the
north-west–south-east diagonal, that map $L$ onto itself. An eight-fold symmetric layout has all
eight; `6N` has two (identity and x → −x), `15NW` two (identity and the north-west–south-east
diagonal).

- The side and corner factors are averaged over the faces and corners that $S$ maps onto each
  other (table below).
- A layout with fewer than eight symmetries gives one composition per distinct image $T(L)$
  under the eight symmetries; every image must equal the layout of exactly one BEAVRS pattern,
  else the writer stops. The composition is named the run composition's name followed by the
  image pattern's orientation letters (the BEAVRS pattern name after its absorber count); the
  unrotated run composition is not written under its own name. The runs of C31-06 (`6N`) give
  C31-06N, C31-06W, C31-06S and C31-06E; those of C31-15 (`15NW`) give C31-15NW, C31-15SW,
  C31-15SE and C31-15NE. An eight-fold symmetric composition is written once, under its name.
- A rotated composition is obtained by $T$, the first of the eight symmetries in the order above
  that maps $L$ onto its layout. It carries every quantity of the run composition's entry at the
  same branch state, with the face, corner and pin quantities moved by $T$: its value at face
  $T(u)$ (x±, y±; z± unchanged), corner $T(c)$ and pin cell $T(i,j)$ is the run composition's
  value at $u$, $c$ and $(i,j)$; `std_dev` and `valid` alike. Node-average quantities, detector
  data and file-level data are copied unchanged.

The 15 run compositions of BEAVRS cycle 1 thus give 21 library compositions; the runs are the
same.

**Tallies** (names as in `lattice_model.py`). The root-cell openmc.mgxs library gives §7.1.
With $V=a^2H$ the node volume, the node flux is $\bar\phi_g=\Phi_g/V$, $\Phi_g$ the root-cell
flux tally. Mesh tallies are reordered to group 1 first.

| Quantity | Definition | `std_dev` |
|---|---|---|
| `Sigma_a1`, `Sigma_a2` | $\Sigma_{ag}-\sum_{g'}(\nu_s\Sigma_{s,gg'}-\Sigma_{s,gg'})$ from the mgxs `absorption`, `nu-scatter matrix` and `scatter matrix` (P0) | The standard deviation of the mgxs `absorption`, `tally, reported upper bound`. The (n,xn) term is the difference of two estimates scored by the same collisions; the statepoint does not keep their correlation, and propagating them as independent gives a spread 20 times the term itself (at C31-20, 1200 K, 550 K, 0.71187 g/cm³, 975 ppm: term 3.5e-5 cm⁻¹ in group 1 and 0 in group 2, independent-propagation spread 6.9e-4 and 5.9e-3 cm⁻¹). The term is 0.35 % of $\Sigma_{a1}$ there; its own noise is neglected |
| `Sigma_s12`, `Sigma_s21` | From the `nu-scatter matrix`, §7.1 | `Sigma_s12` §7.1; `Sigma_s21` `tally, reported upper bound` |
| `D1`, `D2`, `nu_Sigma_f`, `kappa_Sigma_f`, `inv_v`, `Sigma_f` | As §7.1, from the mgxs `diffusion-coefficient`, `nu-fission`, `kappa-fission`, `inverse-velocity`, `fission` | `tally, reported upper bound` |
| `beta`, `lambda` | §7.1 for k = 1…6. ENDF/B-VII.1 has six delayed groups (B8). OpenMC's delayed-group bins 7 and 8 hold values that are not delayed-neutron data (at C31-20, 1200 K, 550 K, 0.71187 g/cm³, 975 ppm: $\beta_7=2.86$, $\beta_8=0.00717$, $\lambda_7=0.0143$ s⁻¹), so the writer stores $\beta_{7,8}=0$ and $\lambda_{7,8}=0$ with standard deviation 0 | §7.1; `lambda` `tally, reported upper bound` |
| `beta_effective` | OpenMC's iterated-fission-probability kinetics parameters, $\beta_{\text{eff},k}$ for k = 1…8 | `tally, reported upper bound` |
| `discontinuity_factor` | Faces x±, y±: $f_{g,u}=\big(\tfrac{1}{\lvert O_u\rvert}\sum_{s\in O_u}\Phi^\text{strip}_{g,s}/V_s\big)/\bar\phi_g$, $O_u$ the faces $S$ maps face $u$ onto (u included), over the side strips of the `edges` mesh, $V_s=w(a-2w)H$, $w$ the strip width. An eight-fold symmetric layout averages all four faces, the same value on every face; `6N` averages x− with x+ and keeps y− and y+ apart; `15NW` averages x− with y+ and x+ with y−. Faces z±: 1 with standard deviation 0 (the slice has reflective planes). Changed 2026-12-15; was the mean over the four side strips on every face | First-order propagation without correlations |
| `corner_discontinuity_factor` | The same over the corner squares, $V_c=w^2H$, averaged over the corners $S$ maps onto each other: all four for an eight-fold symmetric layout; `6N` x−y− with x+y− and x−y+ with x+y+; `15NW` x−y− with x+y+, x−y+ and x+y− each alone. Changed 2026-12-15; was the mean over the four corners at every corner | First-order propagation without correlations |
| `form_function` | $f_g(i,j)=\big(K_g(i,j)/p^2\big)\big/\big(\sum_{i',j'}K_g(i',j')/a^2\big)$, $K_g$ the `pins` mesh tally `kappa-fission` per pin cell; 0 where a pin cell holds no fuel. The area-weighted mean $\sum f_g p^2/a^2$ is 1 | First-order propagation without correlations, numerator and denominator |
| `detector_cross_section` | $\sigma^d_g=10^{-24}\,R^d_g/\Phi^d_g$ cm², $R^d$ the `detector micro` tally (the detector nuclide's `(n,fission)` per atom, barn), $\Phi^d$ the `detector flux` tally | First-order propagation without correlations |
| `detector_form_function` | $f^d_g=(\Phi^d_g/V_d)/\bar\phi_g$, $V_d=(2h_d)^2H$, $h_d$ the detector half-width | First-order propagation without correlations |
| `sigma_a_Xe135`, `sigma_a_Sm149` | $\sigma^X_{ag}=10^{-24}\,(R^X_g/V_f)/\bar\phi_g$ cm², $R^X$ the `fuel poison micro` tally (absorption per atom, barn), $V_f=n_f\pi r_p^2H$ the fuel volume, $n_f$ the fuel pins and $r_p$ the pellet radius. With these, a node-average density $N_X$ in the node's absorption $\sigma^X_{ag}N_X\bar\phi_g$ gives the absorption of the fuel's poison (TM §10.4) | First-order propagation without correlations |
| `fission_yield` | $\gamma=s_5\gamma^{(5)}+s_8\gamma^{(8)}$ per nuclide, with the fission shares $s_5=(F_{234}+F_{235}+F_{236})/F$, $s_8=F_{238}/F$ from the `fuel fission` tally summed over groups ($F$ the sum over the four uranium isotopes), and the isotope yields of the table below | First-order propagation of the shares without correlations |
| `decay_heat_fraction` | $\alpha_{k,i}=s_k\,a_{k,i}/(\lambda_{k,i}\,\bar\kappa)$, $\bar\kappa=s_5\kappa_5+s_8\kappa_8$, for k = U-235 (i = 0…22) then U-238 (i = 23…45); constants in §3.5 | First-order propagation of the shares without correlations |

U-234 and U-236 (1.2e-4 of the fissions at C31-20, 1200 K, 550 K, 0.71187 g/cm³, 975 ppm)
are counted with U-235.

**Isotope yields** (ENDF/B-VII.1 fission-yield sublibrary, U-235 at 0.0253 eV, U-238 at
500 keV; decided 2026-12-06):

| Nuclide | U-235 | U-238 | From |
|---|---|---|---|
| I-135 | 0.0628187 | 0.0694072 | Cumulative yield (Te-135 folded in, TM §10.1) |
| Xe-135 | 0.000785125 + 0.997 × 0.00178122 | 0.000111541 + 0.997 × 0.000157101 | Independent yields of Xe-135 and Xe-135m; 0.997 is the isomeric-transition branch of Xe-135m |
| Pm-149 | 0.0108163 | 0.0162529 | Cumulative yield (Nd-149 folded in) |

The independent Sm-149 yield (below 2e-12) is not stored. I-135 decays to Xe-135 directly or
through Xe-135m (16.5 %, half-life 917.4 s, 99.7 % to Xe-135); the 0.05 % lost to Cs-135 is
neglected.

**`/decay_chains`** (§3.6): $\lambda_I=\ln2/23\,652$ s, $\lambda_\text{Xe}=\ln2/32\,904$ s,
$\lambda_\text{Pm}=\ln2/191\,088$ s (ENDF/B-VII.1 decay sublibrary).

**`/decay_heat`** (§3.5): G = 46: the 23 groups of ANSI/ANS-5.1-1979 for U-235 (thermal)
followed by the 23 for U-238 (fast), amplitudes $a_{k,i}$ (MeV fission⁻¹ s⁻¹) and decay
constants $\lambda_{k,i}$ from Schrock 1979, Table 1 (INIS 10455380; the same as JAERI-M
8998, Table 1); energies per fission $\kappa_5$ = 193.405 MeV and $\kappa_8$ = 197.266 MeV
(ENDF/B-VII.1 recoverable fission energy at 0.0253 eV and 500 keV) as attributes
`energy_per_fission_MeV` = [193.405, 197.266]. No capture correction; the engine starts the
groups at equilibrium (TM §12.1). Decided by the Captain 2026-12-06 (L8).

**Finished library** (2026-12-29; `dm1_sizing/finish_library.py` of the submodule). The lattice runs tally the two-group transport cross section only, whose inverse average is too low for a diffusion coefficient. The finished file holds `D1`, `D2` and their
`std_dev` times the ratio of the P1 value with in-scatter from fine-group tallies (§7.6) to the two-group average, read in the fuel nodes of the reflector runs: a table over moderator density, moderator temperature and boron for A16 and for C31, their mean for the
compositions of B24, the same at every fuel temperature. Against lattice runs with fine-group tallies it holds within 0.7 %; this is not part of `std_dev`. `/provenance/diffusion_ratio`: the tables `A16`, `C31` `[density, temperature, boron, group]`, `largest_spread` `[2]` between the runs
of one fuel and state, `runs`, the attributes `method`, `generator_commit` and `reflector_library_commit`. A file without this group holds the two-group averages, times `fast_diffusion_factor` where `/provenance/lattice` has it. The finished file also holds the reflector set, its runs after those of the lattice set, and
`reflector_face_factor`.

**Writer report.** For the lattice set the writer prints, besides the invalid entries:

- **C2** (DM1 plan §7): per entry $k_\text{lib}=(\nu\Sigma_{f1}+\nu\Sigma_{f2}\Sigma_{12}/\Sigma_{a2})/(\Sigma_{a1}+\Sigma_{12})$
  from the stored $\Sigma_a$ and effective $\Sigma_{12}$, and $z=(k_\text{lib}-k_\text{MC})/\sigma_k$
  with the run's k and its standard deviation: mean, rms, max |z| and the count above 3;
- each side strip and corner against the mean over the faces or corners $S$ maps onto each
  other, per run composition: per entry, group and strip $s$ of a set $O$ of $n\ge2$ strips,
  $z_s=(\Phi_s-\bar\Phi_O)/\sqrt{\sigma_s^2(1-2/n)+\sum_{t\in O}\sigma_t^2/n^2}$ with $\Phi$
  the strip's tally and $\sigma$ its standard deviation, the strips taken as independent
  (the node flux common to them cancels); the rms over all entries and groups and max |z|,
  side strips and corners apart. A face or corner alone under $S$ is not compared;
- $\nu=\nu\Sigma_f/\Sigma_f$ per group, range;
- every effective yield between its two isotope values;
- $\sum\beta_\text{eff}/\sum\beta$, range;
- the form functions' area-weighted mean minus one, and their largest deviation from the
  layout symmetry $S$ in units of σ;
- each rotated composition with its run composition and the symmetry $T$.

### 7.6 Reflector libraries

The runs of the reflector campaigns (`dm1_sizing/reflector_model.py`; DM1 plan §3, §6 DM1.6)
give one set, `beavrs_reflectors`, written at format version 2. A reflector model has a
reflector node of width $h$ (cm) across its fuel face, volume $V$, beside fuel; its tallies
are named in the DM1 plan (§6 DM1.6, Tallies) and read on the run's own `nodes` and `strips`
meshes.

**Runs read.** Every run directory holding `done.json`, `model.xml`, `summary.h5` and one
statepoint whose `done.json` has `model` one of `face`, `corner`, `top`, `bottom`. The writer
takes each model's runs beside A16 and beside C31 (`done.json` `composition.name`) and ignores
runs beside other fuel (the test fuel) and repeats (`purpose` `reflector repeat`). The branch state is read per §7.2 and must match `done.json`'s `state` as in §7.5; the
fuel temperature is the same in every run, else the writer stops.

**Set.** Axes `moderator_density`, `moderator_temperature`, `boron`, each the sorted distinct
values of the runs. An axis with one value is left out: the set then has no such axis, its data
serve every value of it, and the provenance names the runs' value. Each of the four models must
have exactly one run beside each of the two fuels at every branch state of the tensor, else the writer stops and names the missing and the repeated entries. The eleven
compositions, in sorted name order, are named after the faces they share with fuel (`REFLECTOR-CORNER-ONLY`, with the unit matrix
on every face, shares none); each is
its model's entry moved by the symmetry $T$ of §7.5 (face and corner quantities moved,
node-average quantities copied):

| Composition | Model | Fuel faces | $T$ |
|---|---|---|---|
| `REFLECTOR-BOTTOM` | `bottom` | z+ | identity |
| `REFLECTOR-CORNER-ONLY` | `face` | none: the unit matrix on every face | — |
| `REFLECTOR-CORNER-XMYM` | `corner` | x−, y− | identity |
| `REFLECTOR-CORNER-XMYP` | `corner` | x−, y+ | reflection y → −y |
| `REFLECTOR-CORNER-XPYM` | `corner` | x+, y− | reflection x → −x |
| `REFLECTOR-CORNER-XPYP` | `corner` | x+, y+ | rotation by 180° |
| `REFLECTOR-FACE-XM` | `face` | x− | identity |
| `REFLECTOR-FACE-XP` | `face` | x+ | reflection x → −x |
| `REFLECTOR-FACE-YM` | `face` | y− | rotation by 90° (x− to y−) |
| `REFLECTOR-FACE-YP` | `face` | y+ | rotation by 270° (x− to y+) |
| `REFLECTOR-TOP` | `top` | z− | identity |

**Inner corner.** Before anything else, every tally of the `corner` model's reflector node is
averaged with its image under the diagonal reflection x ↔ y (the model is symmetric under
it): the fuel faces x− with y−, the outer faces x+ with y+, the strips likewise. The averaged
node is then solved once, as a node with one fuel face.

**Node data.** `D1`, `D2`, `Sigma_a1`, `Sigma_a2`, `Sigma_s12`, `Sigma_s21`, `inv_v1`,
`inv_v2` as the rows of §7.5, from the mesh-domain openmc.mgxs library at the reflector node,
$\bar\phi_g$ the `node flux` tally over $V$. The library's domain is the regular mesh
`mgxs nodes` (OpenMC's mesh domain takes only regular meshes): the `nodes` bins for the radial
and full-core models, the reflector node alone for the axial models (amended 2026-12-23,
before any run; was "the `nodes` mesh"). `nu_Sigma_f1`, `nu_Sigma_f2`, `kappa_Sigma_f1`,
`kappa_Sigma_f2`, `Sigma_f1`, `Sigma_f2` are 0 with standard deviation 0. The node holds no
fissile material: the writer stops unless the node's `nu-fission` and `fission` cross sections
are, in each group, at most $10^{-12}$ times the node's largest $\Sigma_a$, and `kappa-fission`
at most $3\times10^{8}$ eV times that bound; tracks that score on the fuel plane the node
shares leave round-off of order $10^{-19}$ cm⁻¹ (amended 2026-12-23, before any run; was "the
tallies, which must be exactly 0"). `beta`, `lambda`, `sigma_a_Xe135`,
`sigma_a_Sm149` and `fission_yield` are 0 with standard deviation 0: a reflector holds no
poison and makes no fission product, and a problem with the equilibrium-poison option
requires these quantities of every set it binds (problem input contract, check 15). Each
`std_dev` carries the method of the same quantity in §7.5. No `beta_effective`,
`corner_discontinuity_factor`, form functions, detector data or `decay_heat_fraction`.

**Diffusion coefficients.** Where the run holds the fine-group tallies `fine flux`, `fine total` and
`fine scatter` (172 groups $g$ of XMAS on the `nodes` mesh), `D1` and `D2` are the P1 coefficients
with in-scatter, $D_G=\sum_{g\in G}x_g\phi_g/\sum_{g\in G}\phi_g$ with
$\Sigma_{t,g}\phi_gx_g-\sum_{g'}\Sigma_{s1,g'\to g}\phi_{g'}x_{g'}=\phi_g/3$: one gradient length common
to all groups. Fine groups without a collision are left out; above $10^{-3}$ of a group's flux the
entry is invalid. Their `std_dev` is propagated to first order with the rates taken as
uncorrelated. Runs without these tallies give OpenMC's coarse-group average, as §7.5; one set never
mixes the two, and the provenance says which it holds.

**Factor matrix** (DM1 plan §6 DM1.6; TM §5.9, Eq. (5.29)). At each branch state the entry's
node data are the means of the model's two runs, beside A16 and beside C31, with their standard
deviations combined as independent. With these data, $x\in[0,h]$ from the fuel face, the current
$J=-D\,d\phi/dx$ positive away from the fuel, $\Sigma_{r1}=\Sigma_{a1}+\Sigma_{12}$ (stored
$\Sigma_a$ and effective $\Sigma_{12}$), $\kappa_1^2=\Sigma_{r1}/D_1$,
$\kappa_2^2=\Sigma_{a2}/D_2$:

- Inputs, of each run $r$: $J_{0,g}$, the tallied net current per unit area across the fuel face
  from the fuel into the node; the flat transverse leakage $L_g=\sum_u J_{u,g}A_u/V$ over the
  node's faces $u$ other than the fuel face and the opposite face, $J_{u,g}$ the tallied outward
  net current per unit area and $A_u$ the face area (0 where those faces are reflective); the
  reflector-side strip flux $\phi^\text{s}_g=\Phi^\text{strip}_g/V_s$ along the fuel face.
- Solution: $\phi_1=A\cosh\kappa_1x+B\sinh\kappa_1x+c_1$;
  $\phi_2=C\cosh\kappa_2x+E\sinh\kappa_2x+s\,(A\cosh\kappa_1x+B\sinh\kappa_1x)+(\Sigma_{12}c_1-L_2)/\Sigma_{a2}$,
  $s=\Sigma_{12}/(D_2(\kappa_2^2-\kappa_1^2))$, $c_1=-L_1/\Sigma_{r1}$. The constants solve
  $-D_g\phi_g'(0)=J_{0,g}$ and, at the outer face, $J_g(h)=\tfrac12\phi_g(h)$: no incoming current
  (TM §4.2). It gives the homogeneous surface flux $\phi^r=\phi(0)$. Where
  $|\kappa_1^2-\kappa_2^2|\le10^{-6}\kappa_2^2$ the matrix is NaN and the entry invalid.
- Result: `discontinuity_matrix` $F$ on the fuel face(s), with $\phi^{\text{s},r}=F\phi^r$ and
  $F_{12}=0$. $F_{21}$ and $F_{22}$ solve the thermal row for both runs. $F_{11}$ is the
  least-squares fit of the fast row, each run divided by its $\phi^\text{s}_1$. Both fuel faces of
  a corner composition carry the same matrix; every other face carries the unit matrix with
  standard deviation 0. A problem on this set uses `vacuum` at the outer faces.
- Standard deviations: first-order propagation without correlations over the inputs of both runs,
  their node data included.

**C4** (DM1 plan §7). Per valid entry, $F\phi^r$ must give each run's $\phi^\text{s}_2$ to 1e-10
relative, else the writer stops.

**Writer report.** For the reflector set, per model, besides the invalid entries: the largest
C4 residuals; the balance z, $z_g=(J^\text{tally}_g(h)-J_g(h))/\sqrt{\sigma_\text{tally}^2+\sigma^2}$
with the tallied outer-face net current (mean, rms, max |z|); the strip flux across the fuel
face, reflector side over fuel side minus one (range); the difference of the two runs' own fast
factors over its standard deviation (rms, max |z|; above 5 the writer stops); the range of every
quantity. $J_g(h)$ is here the outer current of the integrated node balance with the tallied
$\bar\phi_g$.

## 8. Changes and versions

Additive changes keep the format version: a new composition set, a new optional quantity, a
new provenance member, a new root attribute or root group. A reader ignores members it does
not know. Anything else (a new axis, a changed unit, shape, rule or meaning) needs a new
format version.

| Date | Change |
|---|---|
| 2026-11-18 | First version, written at the start of sub-milestone 1.2. |
| 2026-12-06 | Format version 2, frozen at the start of DM1.3: $\Sigma_a$ net of the (n,xn) gain; the optional quantities `beta_effective`, `corner_discontinuity_factor`, `form_function`, `detector_cross_section`, `detector_form_function`, `sigma_a_Xe135`, `sigma_a_Sm149`, `fission_yield`, `decay_heat_fraction`; the root groups `decay_heat` and `decay_chains`; the `method` value `tally, reported upper bound`; the lattice writer (§7.5). The reflector albedo is added by DM1.6 as an additive change. |
| 2026-12-06 | Clarified in DM1.3 before any version-2 file existed (no format change): delayed-group bins 7 and 8 of a lattice run hold non-delayed data and are written as zero (§7.5; the frozen text said they score nothing); `Sigma_s21` of a lattice set carries the method `tally, reported upper bound`; energy groups in diagnostics are named 1 and 2, as the engine has done since version 1 (§5; the frozen text called every index zero-based); the standard deviation of a lattice $\Sigma_a$ is that of the absorption tally (§7.5; the frozen text propagated the (n,xn) term's two estimates as independent, which overstated it twentyfold); the present library's boron is rounded to 1e-6 ppm, as its writer has always done, and a lattice run's is not (§7.2; the text was silent). |
| 2026-12-07 | Additive, in DM1.4 (no format change): `/provenance/lattice` records the reproducibility pin of runs that recorded it (§6): `model_commit` from the runs, and `openmc_package`, `environment_sha256`, `nuclear_data_sha256`. |
| 2026-12-15 | Writer change decided by the Captain before any production file (no format change: shapes, units and entry rules unchanged): the side and corner factors are averaged over the faces and corners the layout symmetry makes equal instead of over all four, which leaves eight-fold symmetric compositions unchanged; a layout without eight-fold symmetry is written as one rotated composition per BEAVRS orientation, its face, corner and pin data moved by the symmetry (§7.5). The development library was written before the change. |
| 2026-12-15 | Clarified at the start of DM1.5 (no format change): the writer report's side-strip and corner comparison is defined on the strip tallies, with the standard deviation of the strip's difference from its set's mean (§7.5); the text said only "in units of their standard deviations". |
| 2026-12-23 | Additive, frozen at the start of DM1.6 (no format change): the optional quantity `albedo` (§3.3); the provenance group `/provenance/reflectors` (§6); the reflector library and its set `beavrs_reflectors` (§7.6); the writer writes a lattice and a reflector set into one file. |
| 2026-12-26 | Additive, approved by the Captain (no format change): the optional quantity `discontinuity_matrix` (§3.3). The reflector set carries it, from runs beside A16 and C31, in place of `discontinuity_factor` and `albedo` (§7.6), and leaves out an axis with one value; its `run_index` names both runs of an entry; the composition `REFLECTOR-CORNER-ONLY` has no fuel face; provenance `fuels` and `fixed_<axis>` replace `radial_fuel` and `axial_fuel`; the lattice provenance states `fast_diffusion_factor`. `albedo` stays an optional quantity. |
| 2026-12-26 | Reflector sets: `D1` and `D2` from fine-group tallies with in-scatter where the runs hold them (§7.6), item 8 of the approved matrix contract; provenance `diffusion_coefficient`. No format change. |
| 2026-12-28 | Additive, frozen for milestone 2 sub-milestone 2.8 (no format change): the optional quantities `leakage_coefficient` and `flux_slope_coefficient` (§3.3, TM §7.6); provenance `longer_warm_up` of the reflector set (§6). |
| 2026-12-28 | Additive, second part of the neighbour correction (no format change): the optional dataset `reflector_face_factor` of a set (§3.3, TM §7.7). |
| 2026-12-29 | Finished lattice library (no format change): `D1`, `D2` from fine-group tallies through a ratio per state, `/provenance/diffusion_ratio` (§7.5). |
