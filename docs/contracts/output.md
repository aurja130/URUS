# Output contract · format version 3

The layout and units of the output: the HDF5 file `urus` writes for a run (Vision §1). It
holds the eigenvalue, the solution fields, the thermal-hydraulic results and the run record
that says whether the result is valid. Version 1 was frozen at the start of sub-milestone 1.4
(milestone 1 plan §3), version 3 at the start of sub-milestone 2.4 (milestone 2 plan §3 2.4).
Later sub-milestones add the rods, the transient and the loop as additive changes (§7). Terms:
`Planning/DBC/DEFINITIONS.md`.

The engine writes it (`src/nts/io/output.hpp`); nothing in the engine reads it yet.

## 1. Conventions

- **Units.** Every float64 dataset carries a string attribute `units` with exactly the value
  tabled below; a dimensionless quantity has `units` = `1`. The units are the internal units
  of the engine part that computed the quantity: cm, s, W, J, K, kg m⁻³ and ppm for the
  eigenvalue, the fields and the run record; SI (kg s⁻¹, J kg⁻¹, Pa, W) for the
  thermal-hydraulic group (§5).
- **Types.** Floating-point datasets are IEEE 754 binary64 (`float64`); integer datasets and
  attributes are signed 64-bit (`int64`); strings, datasets and attributes, are
  variable-length UTF-8 (h5py's `str`).
- **Scalars.** A single number or string is a scalar dataset (rank 0).
- **Positions.** Arrays over positions have the shape of the reactor's composition map,
  `[nz][ny][nx]`, row-major with x fastest (problem input contract §1, §3). A position that
  holds no node (an excluded position) holds NaN in every field.
- **Groups.** Energy group index 0 is fast and 1 is thermal.

## 2. Command and exit status

```text
urus <problem input> -o <output> [--threads <n>] [--progress <file>]
```

The problem input and `-o <output>` are required, in this form; `--threads <n>` may follow
them, as may `--progress <file>` (§2a), in either order and each once. `<n>` is the number of threads the solve uses, a decimal integer from 1 to 4096 written
with digits only; without the option the solve uses every hardware thread of the machine
(`std::thread::hardware_concurrency()`, or 1 where it reports none). The results do not depend
on the thread count: k_eff, the fields and the convergence state are bit-for-bit the same for
every `<n>` (milestone 1 plan §3 PostM1.6-x1). `urus` reads and validates the problem input
(problem input contract §10), solves the steady state, writes the output and prints the
eigenvalue and the convergence state to standard output. Diagnostics go to standard error.

| Exit status | Meaning | Output written |
|---|---|---|
| 0 | Valid result: converged, no table clamp | yes |
| 1 | Usage error (also a missing, repeated or malformed `--threads` value, or one outside 1–4096), or the output or the progress file could not be written | no |
| 2 | Problem input or library rejected, or an input file could not be read (for its SHA-256), or the problem asks for a method this engine version does not provide (§6) | no |
| 3 | Not converged: the outer iteration limit was reached, the fission source stayed non-positive (TM §4.7), or the eigenvalue estimate was not positive (TM §4.4), in the forward or the adjoint solve; or the fundamental-mode check failed (§6); or the critical boron search stopped at an end of its range (§5b) | yes |
| 4 | Converged with table clamps | yes |
| 5 | Thermal-hydraulic failure: with the setting `feedback` 1, a sub-solve of the coupled solve (flow split, coolant channel or fuel rod, TM §14–§16) failed: a water state outside the IAPWS-IF97 envelope (TM §16.1), a closure outside its domain, a flow that does not stay positive, or a sub-solve iteration cap reached (problem input contract §8); or the primary loop of a plant has no steady state or none was found (TM §17.8). Standard error carries `thermal-hydraulic failure: <message>`, naming the channel, the node or the loop component. Only in the steady state: in a time step the same failure gives status 3 and the output holds the steps before it (§6) | no |

When both 3 and 4 apply, the status is 3. Status 5 stops the run at once. The output is written
to a temporary file in the output's directory and renamed onto `<output>` when complete, so
`<output>` is either the whole previous file, the whole new one, or absent. With status 1, 2
or 5 an existing `<output>` is left untouched.

## 2a. Progress file

With `--progress <file>` a run also writes its transient to a text file while it goes on, for plots in real time: one line per
accepted time level, handed to the operating system as soon as the level is accepted, after a first line with the names of the columns.
Columns are separated by tabs, numbers have nine significant digits. The first entry is the steady state, so the file starts when that has
converged; a run without a transient, or whose steady state fails, leaves the file empty. The names are those of the datasets below
`/transient/history/` (§5c), with the same meaning and units: `time`, `power`, `axial_offset`, `boron_change`; with `feedback` 1 `thermal_power`,
`doppler_temperature`, `fuel_centre_temperature`; with a plant `heat_load`, `core_flow`, `core_inlet_enthalpy`, `core_outlet_enthalpy`,
`system_pressure`, `secondary_temperature`, `steam/demand_fraction`, `steam/line_pressure`, `pressurizer/water_volume`, `charging/letdown_flow`, `boron/charged`, `boron/core_inlet`, `boron/core` and `pumps/<name>/flow`, each where §5c
has it; `xenon_density` with moving xenon; `rod_bank_position/<bank>`, the column of each rod bank in that dataset, by its name. An existing file is replaced. When writing fails later on, the run goes on without it and says so on standard error. It is a view, not a result: the
output holds every value in full, with the convergence state, and is the same bit for bit with and without it.

## 3. Root

| Member | Kind | Value |
|---|---|---|
| `format_version` | integer attribute | `3` |
| `eigenvalue` | group | §4 |
| `fields` | group | §5 |
| `thermal_hydraulics` | group, present exactly when the setting `feedback` is 1 | §5 |
| `rods` | group, present exactly when the reactor has rod banks | §5a |
| `critical_boron` | group, present exactly when the setting `critical_boron_search` is 1 | §5b |
| `primary_loop` | group, present exactly when the input has a plant and the steady state converged | §5d |
| `run_record` | group | §6 |

## 4. Eigenvalue

`/eigenvalue/`:

| Dataset | Symbol (TM §2) | Shape | Units |
|---|---|---|---|
| `k_eff` | k_eff, the eigenvalue of the last outer iteration (TM Eq. (4.9)) | scalar | `1` |
| `adjoint_k_eff` | the eigenvalue of the last outer iteration of the adjoint solve (TM Eq. (9.1)) | scalar | `1` |
| `adjoint_eigenvalue_difference` | `adjoint_k_eff` − `k_eff` | scalar | `1` |

The two adjoint datasets are present exactly when an adjoint was solved: the setting `adjoint`
is 1 and the forward solve converged. In exact arithmetic the difference is zero (the two are
eigenvalues of transposed matrices); the run reports it and does not check it.

## 5. Fields and thermal hydraulics

`/fields/`, the solution fields of the steady state, scaled so that the fission power of the
core equals the thermal power of the operating state (TM §3.3):

| Dataset | Symbol (TM §2) | Shape | Units |
|---|---|---|---|
| `flux` | $\bar\phi_g$, node-average scalar flux | `[2][nz][ny][nx]` | `cm^-2 s^-1` |
| `power` | $P_f^m$, node fission power (TM Eq. (3.10)) | `[nz][ny][nx]` | `W` |
| `power_density` | $P_f^m / V^m$ | `[nz][ny][nx]` | `W cm^-3` |
| `adjoint_flux` | $\bar\phi^*_g$, node-average adjoint flux (TM §9.1), present exactly when an adjoint was solved (§4) | `[2][nz][ny][nx]` | `1` |
| `doppler_temperature` | T_D, node Doppler temperature (TM Eq. (14.10)) | `[nz][ny][nx]` | `K` |
| `moderator_temperature` | T_m (TM Eq. (15.13)) | `[nz][ny][nx]` | `K` |
| `moderator_density` | ρ_m (TM Eq. (15.13)) | `[nz][ny][nx]` | `kg m^-3` |
| `boron` | C_B | `[nz][ny][nx]` | `ppm` |
| `fuel_centreline_temperature` | T_cl, pellet centre (TM §14.3), present exactly when `feedback` is 1 | `[nz][ny][nx]` | `K` |
| `fuel_surface_temperature` | T_fs, pellet surface (TM §14.3), likewise | `[nz][ny][nx]` | `K` |
| `clad_surface_temperature` | T_co, cladding outer surface (TM §14.3), likewise | `[nz][ny][nx]` | `K` |
| `xenon_density` | N_Xe, Xe-135 node-average density (TM §10) | `[nz][ny][nx]` | `cm^-3` |
| `samarium_density` | N_Sm, Sm-149 node-average density (TM §10) | `[nz][ny][nx]` | `cm^-3` |
| `iodine_density` | N_I, I-135 (TM Eq. (10.3)) | `[nz][ny][nx]` | `cm^-3` |
| `promethium_density` | N_Pm, Pm-149 (TM Eq. (10.3)) | `[nz][ny][nx]` | `cm^-3` |

With exit status 3 the fields are those of the last outer iteration, scaled the same way.

The four node-state fields (`doppler_temperature` to `boron`) are the node states the final
cross sections were evaluated at: with `feedback` 0 the stated ones, their boron replaced by
the search's when `critical_boron_search` is 1 (§5b), with `feedback` 1 those of
the last coupled pass (TM §18.2), computed from the node powers of the outer iteration that
started that pass; at convergence they agree with `power` within the field and fission-source
tolerances. The three rod temperatures hold NaN at reflector nodes (problem input contract
§6), which have no rod, and at excluded positions. A reflector node's T_D is its T_m
(TM §18.1).

The **poison densities** (`xenon_density` to `promethium_density`) are present exactly when
the setting `xenon_samarium` (problem input contract §8) is not `none`, `iodine_density` and
`promethium_density` only when it is `equilibrium`. They are the densities in the final cross
sections (TM Eq. (10.9)): with `input` the stated ones, at every node, reflector nodes
included; with `equilibrium` those of the last poison update applied (TM §10.2), computed from
the flux of the outer iteration at that update scaled to the thermal power, so at convergence
they agree with `flux` within the fission-source tolerance. On the range-end stop of the
critical boron search (§5b) the update of the stopping point is counted in the convergence
state (§6) but not applied, so the densities stay those of the cross sections the solve keeps.
With `equilibrium` a node without fission (Σ_f1 = Σ_f2 = 0) holds 0. Excluded positions hold
NaN.

`/thermal_hydraulics/`, the channel results of the last coupled pass, present exactly when
`feedback` is 1. The C channels are listed in position order, x fastest.

| Dataset | Type and shape | Units | Value |
|---|---|---|---|
| `channel_position` | integer `[C][2]` | — | (i, j) of each channel |
| `channel_inlet_flow` | float64 `[C]` | `kg s^-1` | W_c, the channel mass flow (TM §15.8) |
| `channel_outlet_enthalpy` | float64 `[C]` | `J kg^-1` | the enthalpy at the channel's top edge |
| `channel_inlet_enthalpy` | float64 `[C]` | `J kg^-1` | what enters each channel; present when the plenum below the core has sectors (problem input contract §9a) |
| `channel_pressure_drop` | float64 `[C]` | `Pa` | inlet pressure − outlet pressure, losses and gravity included |
| `core_pressure_drop` | float64 scalar | `Pa` | Δp_core of TM (15.15) under `equal_pressure_drop`; the flow-weighted mean of the channel drops under `uniform_mass_flux` |
| `bypass_flow` | float64 scalar | `kg s^-1` | f_b W_core; 0 without a bypass |
| `inlet_enthalpy` | float64 scalar | `J kg^-1` | h_in = h(p, T_in) (problem input contract §7) |
| `energy_balance/node_power` | float64 scalar | `W` | Σ P_T over the heated nodes, the power given to the channels in the last pass (TM (14.2)) |
| `energy_balance/coolant_heat` | float64 scalar | `W` | Σ_c W_c (h_out,c − h_in) + W_b (h_out,b − h_in) |
| `energy_balance/relative_imbalance` | float64 scalar | `1` | (coolant_heat − node_power) / node_power |

The adjoint flux solves the transpose of the volume-integrated CMFD system of the final
forward iteration, D̂ frozen: (VM)ᵀφ* = λ(VF)ᵀφ* (TM Eq. (9.1), PARCS §9.4), with M and F of
TM Eq. (4.7) and V the diagonal of node volumes. It is dimensionless, scaled so that its
fast-group mean weighted by the forward fission source is 1:
Σ_m V^m φ*_1^m S^m = Σ_m V^m S^m, with S^m = νΣ_f1 φ_1^m + νΣ_f2 φ_2^m. With more than one node per
assembly (problem input contract §3) the system and these sums are over the nodes of the nodal mesh, and
`adjoint_flux` holds the volume averages of φ* over each position, so the sums formed from the written
fields differ slightly.

## 5a. Rods

`/rods/`, present exactly when the reactor has rod banks (problem input contract §6a): the
banks as used and the rodded fraction and flux weight of every node. Z_max is the largest
number of absorber zones of a bank. At a node, entry a belongs to zone a of the bank at the
node's assembly position.

| Dataset | Type and shape | Units | Value |
|---|---|---|---|
| `bank_name` | string `[B]` | — | the banks' names, in bank order |
| `bank_position` | float64 `[B]` | `1` | s_b, the bank positions in steps (problem input contract §9) |
| `tip_elevation` | float64 `[B]` | `cm` | z_tip = z_tip(0) + s_b Δz_step, from the `z_minus` face |
| `rodded_fraction` | float64 `[Z_max][nz][ny][nx]` | `1` | ζ_a, TM Eq. (8.1); 0 at a node without a bank and for a zone the bank does not have; NaN at excluded positions |
| `flux_weight` | float64 `[Z_max][2][nz][ny][nx]` | `1` | w_{a,g} as applied (problem input contract §6a, with the cusping correction TM §8.3): 0 for a zone that does not act on the node; 0 and NaN as for `rodded_fraction` |
| `partly_rodded_nodes` | integer scalar | — | nodes with an acting zone of 0 < ζ_a < 1 |
| `cusping_note` | string scalar, present exactly when `partly_rodded_nodes` > 0 and the setting `cusping_correction` is 0 | — | `rod cusping uncorrected: <n> partly rodded nodes mixed with w = alpha zeta and input alpha (TM §8.2); the cusping correction (TM §8.3) is off` |

`urus` also prints the cusping note, when there is one, on standard output after the
eigenvalue.

## 5b. Critical boron

`/critical_boron/`, present exactly when the setting `critical_boron_search` is 1: the result
and the history of the critical boron search (TM §6.3). Step n runs at the n-th nodal-update
point; S is the number of steps.

| Dataset | Type and shape | Units | Value |
|---|---|---|---|
| `boron` | float64 scalar | `ppm` | C_B of the final cross sections: the last step's new boron C_B^(S), the stated start when no step ran; the critical boron when the run converged |
| `target_eigenvalue` | float64 scalar | `1` | k_target as used |
| `eigenvalue_deviation` | float64 scalar | `1` | k_S − k_target at the last step; NaN when no step ran |
| `boron_change` | float64 scalar | `ppm` | C_B^(S) − C_B^(S−1); NaN when no step ran |
| `boron_converged` | integer scalar | — | 1 when the last step passed the boron test (TM §6.3), else 0 |
| `search_range` | float64 `[2]` | `ppm` | C_lo and C_hi (problem input contract §7) |
| `search_steps` | integer scalar | — | S |
| `stopped_at_range_end` | integer scalar | — | 1 when the search stopped at a range end (TM §6.3), else 0 |
| `history/boron` | float64 `[S]` | `ppm` | C_B^(n−1), the boron in effect at step n |
| `history/k_eff` | float64 `[S]` | `1` | k_n, the eigenvalue of the outer iteration of step n |
| `history/next_boron` | float64 `[S]` | `ppm` | C_B^(n), after the step limit and the range clamp |
| `history/rule` | string `[S]` | — | `worth estimate` or `secant`: the slope the step used |
| `history/step_limited` | integer `[S]` | — | 1 when the step limit acted |
| `history/range_clamp` | integer `[S]` | — | −1 when C_B^(n) was clamped to C_lo, 1 to C_hi, 0 when not clamped |

`urus` prints `critical boron: <boron> ppm` with the steps, the last boron change and the
eigenvalue deviation on standard output after the eigenvalue.

## 5c. Transient

`/transient/`, present exactly when the settings hold the group `transient` (problem input contract §8.1) and the steady state
converged. Everything else in this file describes that steady state, time 0. S is the number of accepted time steps; entry 0 of a history is
the steady state, entry n the end of step n. At the time of a jump a knob has its value before the jump. The groups `reactivity` and
`point_kinetics` are present exactly when the setting `adjoint` is 1 and the adjoint converged, and not with the power held by boron.
With the power held (problem input contract §8.1) every level is a steady solve: `residual`, `linear_iterations`, `nodal_updates` and `coupled_passes` are those of its eigenvalue solve, `pass_power_change` is δ_L∞ of its
last outer iteration, `pass_state_change` as below; the heats are those of the level, and the stored energies and `energy_defect` are 0. Levels at power 0 count as `source_level_steps`; `failure` says why a level was not accepted.

| Dataset | Type and shape | Units | Value |
|---|---|---|---|
| `history/time` | float64 `[S+1]` | `s` | t_n |
| `history/power` | float64 `[S+1]` | `W` | the core's fission power (TM Eq. (3.10)) |
| `history/step_size` | float64 `[S+1]` | `s` | Δt_n; 0 at entry 0 |
| `history/theta` | float64 `[S+1]` | `1` | θ of the step, 1 after a jump (TM §11.4); 0 at entry 0 |
| `history/residual` | float64 `[S+1]` | `1` | δ_2 of TM Eq. (11.9) at the end of the step; 0 at entry 0 |
| `history/linear_iterations` | integer `[S+1]` | — | linear iterations of the step, over all its passes |
| `history/nodal_updates` | integer `[S+1]` | — | nodal updates of the step (TM §11.7), over all its passes; 0 with `finite_difference` |
| `history/clamped_nodes` | integer `[S+1]` | — | node-axis clamps at the node states of t_n |
| `history/axial_offset` | float64 `[S+1]` | `1` | fission power of the upper half less that of the lower over their sum; the halves of the height between the lowest and the highest node with fission, a node across the middle shared by length |
| `history/boron_change` | float64 `[S+1]` | `ppm` | the boron against the steady state: the knob, or with the power held the critical one found |
| `history/rod_bank_position` | float64 `[S+1][B]` | `1` | the bank positions in steps; present with rod banks |
| `history/reactivity/total` | float64 `[S+1]` | `1` | ρ of TM Eq. (9.2), weighted with the steady state's adjoint flux |
| `history/reactivity/rods` | float64 `[S+1]` | `1` | ρ_X of TM Eq. (9.3), the rod banks alone at their positions of t_n; 0 without banks |
| `history/reactivity/boron` | float64 `[S+1]` | `1` | the same for the boron: the knob, or what the water carries to each node |
| `history/reactivity/coupling_corrections` | float64 `[S+1]` | `1` | the same for D̂; 0 with `finite_difference` |
| `history/reactivity/doppler`, `history/reactivity/moderator` | float64 `[S+1]` | `1` | the same for T_D alone, and for T_m and ρ_m together; with `feedback` 1 |
| `history/reactivity/xenon_samarium` | float64 `[S+1]` | `1` | the same for the xenon and samarium densities; with moving xenon (problem input contract §8.1) |
| `history/reactivity/initial_operator` | float64 `[S+1]` | `1` | ρ_NULL of TM Eq. (9.3) |
| `history/reactivity/remainder` | float64 `[S+1]` | `1` | the total less the others: the causes' cross terms |
| `history/point_kinetics/effective_delayed_fraction` | float64 `[S+1][8]` | `1` | β_k^eff of TM Eq. (9.4), with the delayed fractions the transient uses |
| `history/point_kinetics/generation_time` | float64 `[S+1]` | `s` | Λ of TM Eq. (9.4) |
| `history/point_kinetics/amplitude` | float64 `[S+1]` | `1` | F(t_n)/F(0) of TM Eq. (9.4); where it is 0 the other edits of the level are NaN |
| `history/coupled_passes` | integer `[S+1]` | — | passes of the step (TM §18.3); this and the rows down to `fuel_centre_temperature` are present with `feedback` 1, `coupled_passes` and the two changes also with moving xenon; 0 at entry 0 |
| `history/pass_power_change` | float64 `[S+1]` | `1` | the largest relative change of a node's power by the last pass, in a long step (TM §18.3) between the powers it tried and those tried next; 0 at entry 0 |
| `history/pass_state_change` | float64 `[S+1]` | `1` | the same of T_D and ρ_m, and of N_Xe with moving xenon |
| `history/thermal_power` | float64 `[S+1]` | `W` | q_T of TM Eq. (12.1) at t_n; the fission power with decay heat off |
| `history/coolant_heat` | float64 `[S+1]` | `W` | the heat the coolant received, mean over the step: from the rods and direct; at entry 0 that of the steady state |
| `history/coolant_outflow` | float64 `[S+1]` | `W` | the heat the coolant carried out of the core, mean over the step: outlet less inlet enthalpy flow |
| `history/fuel_energy` | float64 `[S+1]` | `J` | heat stored in the rods, against the steady state |
| `history/coolant_energy` | float64 `[S+1]` | `J` | the same of the coolant in the channels and the bypass |
| `history/decay_energy` | float64 `[S+1]` | `J` | Σ D_i of the core, against the steady state; 0 with decay heat off |
| `history/energy_defect` | float64 `[S+1]` | `1` | fission energy of the step and what a change of the pressure does on the core's coolant, less the coolant's outflow and the changes of the three stored energies, over the fission energy of the step at the steady power |
| `history/doppler_temperature` | float64 `[S+1]` | `K` | the largest T_D |
| `history/fuel_centre_temperature` | float64 `[S+1]` | `K` | the largest pellet centre temperature of an average rod |
| `history/heat_load`, `history/pump_power` | float64 `[S+1]` | `W` | heat to the secondary sides, and the shaft power of the pumps that goes into the water, of all loops; this and the rows down to `loop_core_solves` are present with a plant (TM §17.8) |
| `history/core_flow` | float64 `[S+1]` | `kg s^-1` | into the core, bypass included |
| `history/core_inlet_enthalpy`, `history/core_outlet_enthalpy` | float64 `[S+1]` | `J kg^-1` | of the water that enters the core, with sectors its mean over the flow, and the mean of what leaves channels and bypass |
| `history/lowest_inlet_enthalpy`, `history/highest_inlet_enthalpy` | float64 `[S+1]` | `J kg^-1` | of the channels; present when the plenum below the core has sectors |
| `history/system_pressure` | float64 `[S+1]` | `Pa` | at the pressure boundary, or of the pressurizer |
| `history/pumps/<name>/relative_speed`, `history/pumps/<name>/flow` | float64 `[S+1]` | `1`, `kg s^-1` | per pump of the plant: its speed over the rated one, and the flow through it, of all it stands for, negative when it runs backwards |
| `history/secondary_temperature` | float64 `[S+1]` | `K` | common to all steam generators; 623.15 at a heat load of 0, where it has no meaning. With a secondary side the temperature of the common line, which a steam generator that is shut off does not have |
| `history/steam/demand`, `demand_fraction` | float64 `[S+1]` | `kg s^-1`, `1` | the steam demand, and over the full steam flow of all steam generators; this group is present for a plant with a secondary side (TM §17.11), all flows at the end of the step |
| `history/steam/line_pressure`, `feedwater_temperature` | float64 `[S+1]` | `Pa`, `K` | of the common line, and of the feedwater |
| `history/steam/steam_generators/<name>/temperature`, `pressure`, `water_volume`, `mass` | float64 `[S+1]` | `K`, `Pa`, `m^3`, `kg` | the water and steam in the shells of all steam generators the component stands for, together: the volume of the water, the mass of both |
| `history/steam/steam_generators/<name>/heat`, `steam_flow`, `valve_flow`, `feedwater_flow` | float64 `[S+1]` | `W`, `kg s^-1` | likewise of all together: heat from the tubes, negative where it runs backwards; steam to the common line; steam through the valves at it; feedwater |
| `history/steam/valves/<name>/flow` | float64 `[S+1]` | `kg s^-1` | through all valves of this name, at all their places |
| `history/steam/mass_defect`, `energy_defect` | float64 `[S+1]` | `1` | the change of mass and energy of all secondary sides, metal included, over the step less what came in; over the step times the full steam flow, and over the step times the steady heat of the core plus the rated power of the pumps |
| `history/surge_flow` | float64 `[S+1]` | `kg s^-1` | out of the loop through the pressure boundary, or into the pressurizer |
| `history/pressurizer/water_volume`, `water_mass`, `steam_mass` | float64 `[S+1]` | `m^3`, `kg`, `kg` | content of the pressurizer; this group is present for a plant that has one (TM §17.3). `steam_mass` is 0 while it is full of water |
| `history/pressurizer/water_enthalpy`, `steam_enthalpy` | float64 `[S+1]` | `J kg^-1` | of its two regions; without steam the latter is that of saturated steam at the pressure |
| `history/pressurizer/heater_power` | float64 `[S+1]` | `W` | of all heaters; at entry 0 it makes up the heat loss |
| `history/pressurizer/spray_flow`, `relief_valve_flow`, `safety_valve_flow` | float64 `[S+1]` | `kg s^-1` | out of the cold legs into the steam, and out of the vessel: steam, or water when it is full |
| `history/pressurizer/volume_defect` | float64 `[S+1]` | `1` | the volumes of water and steam over that of the vessel, less 1 (TM (17.4c)); at most 1e-10 times 1 + the core flow times the step over the vessel's mass |
| `history/pressurizer/relief_tank/temperature`, `pressure`, `broken` | float64, float64, integer `[S+1]` | `K`, `Pa`, — | of the relief tank, present with one; `broken` 1 once its rupture disks are, after which it keeps its state |
| `history/charging/flow`, `seal_flow`, `heat_loss` | float64 `[S+1]` | `kg s^-1`, `kg s^-1`, `W` | the charging flow, the seal water of all pumps, and the enthalpy the letdown carries away beyond what comes into the loop, the auxiliary spray thus not counted; present for a plant with charging (TM §17.7) |
| `history/charging/letdown_flow`, `auxiliary_spray_flow` | float64 `[S+1]` | `kg s^-1` | out of the loop, and the part of the charging flow that goes into the pressurizer in its place; of the step that ends there |
| `history/boron/charged` | float64 `[S+1]` | `ppm` | of the water that comes in; this group is present with `schedules/charging/boron`, when the boron moves with the water |
| `history/boron/core_inlet`, `lowest_inlet`, `highest_inlet` | float64 `[S+1]` | `ppm` | the mean of what enters the core over the flow, and the extremes of the channels |
| `history/boron/core`, `loop`, `pressurizer` | float64 `[S+1]` | `ppm` | means over the water of core and loop, and the pressurizer's water, the last with one |
| `history/boron/mass`, `defect` | float64 `[S+1]` | `kg`, `1` | the boron in core, loop and pressurizer; its change over the step less what came in and plus what left, over the larger of the two contents |
| `history/loop_steam_cells` | integer `[S+1]` | — | cells of the loop with steam in the water, without the core and the branch to the pressurizer or the pressure boundary (TM §17.3) |
| `history/loop_steam_quality`, `history/loop_steam_component` | float64, string `[S+1]` | `1`, — | the largest part of the mass that is steam in those cells, and the component it is in (the first of equals); 0 and empty without |
| `history/loop_energy`, `history/loop_mass` | float64 `[S+1]` | `J`, `kg` | enthalpy and mass of the water of the loop outside the core's channels and bypass, against the steady state |
| `history/metal_energy` | float64 `[S+1]` | `J` | the heat in all walls against the steady state, those at the core's bypass among them, those of a `shell` not; present with walls |
| `history/loop_energy_defect`, `history/loop_mass_defect` | float64 `[S+1]` | `1` | the change of the two over the step less what the flows, the pumps, the heat load and the change of the pressure account for; over the step times the steady heat of the core plus the rated power of the pumps, and over the step times the core flow |
| `history/loop_residual` | float64 `[S+1]` | `1` | the largest scaled residual of the loop's equations at the end of the step (tolerance 1e-10) |
| `history/loop_iterations`, `history/loop_core_solves` | integer `[S+1]` | — | Newton steps of the loop, and solves of the core's channels they took, over all passes of the step |
| `history/iodine_density`, `history/xenon_density`, `history/promethium_density`, `history/samarium_density` | float64 `[S+1]` | `cm^-3` | volume mean of the density over the nodes with fission; with moving xenon |
| `fields/doppler_temperature`, `fields/moderator_temperature`, `fields/moderator_density` | float64 `[M][nz][ny][nx]` | `K`, `K`, `kg m^-3` | the node states, with `feedback` 1 |
| `fields/boron` | float64 `[M][nz][ny][nx]` | `ppm` | the boron at each node, when it moves with the water |
| `fields/iodine_density`, `fields/xenon_density`, `fields/promethium_density`, `fields/samarium_density` | float64 `[M][nz][ny][nx]` | `cm^-3` | the densities, with moving xenon |
| `fields/time` | float64 `[M]` | `s` | the `field_time` values reached; the group `fields` is present when the input gives any |
| `fields/power` | float64 `[M][nz][ny][nx]` | `W` | node fission power |
| `fields/flux` | float64 `[M][2][nz][ny][nx]` | `cm^-2 s^-1` | node-average flux |

## 5d. Primary loop

`/primary_loop/`, the steady loop around the converged core (TM §17.8). The operating state imposes what enters the core, so every other result is that of the run without a plant. All in SI units.

| Dataset | Type and shape | Units | Value |
|---|---|---|---|
| `heat_load` | float64 scalar | `W` | what all steam generators remove: the core's `coolant_heat` and `pump_power` (TM (17.8)), less the `charging/heat_loss` of a plant with charging |
| `pump_power` | float64 scalar | `W` | shaft power of all pumps, all of it heat of the coolant (TM §17.4) |
| `relative_pump_speed` | float64 scalar | `1` | the speed of every running pump that drives the core flow over its rated speed, such that the core gets its flow, 0 when none runs; pumps at rest (problem input contract §9) have 0 in `components/<pump>/speed` |
| `secondary_temperature` | float64 scalar | `K` | T_sec of TM (17.7), common to all steam generators; with a secondary side the temperature of the common line |
| `steam/…` | float64 scalar | | with a secondary side the members of `transient/history/steam/` but for the two defects; the demand is the one that takes up the heat load (TM (17.19)) |
| `charging/flow`, `seal_flow`, `heat_loss` | float64 scalar | `kg s^-1`, `kg s^-1`, `W` | as in `transient/history/charging/`; present for a plant with charging |
| `components/<name>/enthalpy`, `temperature`, `density`, `pressure`, `quality`, `boron` | float64 `[N]` | `J kg^-1`, `K`, `kg m^-3`, `Pa`, `1`, `ppm` | the cells of a component in flow order (TM §17.1): a pipe's, a plenum's one, a steam generator's inlet plenum, tubes and outlet plenum, a pump's one; `quality` is the part of the mass that is steam; for `core` the state at its outlet and the pressure at its inlet; no group for the pressure boundary |
| `components/<pressurizer>/pressure`, `water_mass`, `steam_mass`, `water_enthalpy`, `steam_enthalpy`, `heat_loss` | float64 scalar | `Pa`, `kg`, `kg`, `J kg^-1`, `J kg^-1`, `W` | the pressurizer, both regions saturated, or water alone at its `water_temperature` with `steam_mass` and `heat_loss` 0 (TM §17.3); else the heat loss is what its heaters give |
| `components/<pump>/speed` | float64 scalar | `rad s^-1` | the pump's speed |
| `components/<valve>/opening` | float64 scalar | `1` | at the steady state; of a valve with `holds_temperature` the one found (TM §17.12) |
| `connections/from`, `connections/to` | string `[M]` | — | the ends each connection of the plant document joins, in its order |
| `connections/flow` | float64 `[M]` | `kg s^-1` | the flow, positive from `from` to `to`, of all parallel ones together |
| `sectors/<plenum>/share` | float64 `[C, n]` | `1` | per channel the part of its water that comes from, or goes to, each loop of the plenum's `component` list; other streams, among them loops on the side of the channels, make up the rest to 1 (TM (17.3a)) |

The pressure is the static pressure and ½ρv² together, at the middle of the cell; the density is that at the system pressure (TM §17.4).

With heat connections (problem input contract §9a) `primary_loop/heat_connections/<name>/` holds `from` and `to` (strings) and
`heat` (float64, `W`, into the water of `to`). Water outside the circuit of the core has boron 0.

A plant with a valve, a water source, a heated pipe, a heat connection or more than one circuit adds to `transient/history/`
(§5c), with one entry per level: `connection_flow` (`[levels, connections]`, `kg s^-1`, in the order of `connections/`),
`heater_power` (`W`), `components/<name>/temperature` (`K`, at the end of its flow; of the core at its outlet), of a valve
`components/<name>/opening`, and `heat_connections/<name>/heat` (`W`). `loop_energy` and `loop_mass` are those of the circuit of
the core; `loop_mass_defect` and `loop_energy_defect` those of the circuit, or for energy of the wall between two waters, where
they are largest.

## 5e. Plant without a reactor

The output of a problem input of §9b there: `plant/` with `pump_power` (`W`), `components/`, `connections/` and
`heat_connections/` as in §5d; with a transient `transient/history/` with `time`, `pump_power`, `mass_defect`, `energy_defect`,
`residual`, `iterations`, `pumps/<name>/relative_speed` and `flow`, and the members of §5d above; and of `run_record/` the
attributes, `loop_convergence/` and `provenance/` (§6). A step of the transient that finds no end in 2⁻¹² of its length stops the
run with exit status 3, the history up to it kept; no steady state gives exit status 5 and no output. `--progress` is rejected.

## 6. Run record

`/run_record/` carries the attributes

| Attribute | Type | Value |
|---|---|---|
| `valid` | integer | 1 for exit status 0, else 0 |
| `exit_status` | integer | the exit status of §2: 0, 3 or 4 |
| `reason` | string | `converged`; `not converged: outer iteration limit <n> reached`; `not converged: fission source not positive at outer iteration <i>`; `not converged: eigenvalue not positive at outer iteration <i>`; `not converged: adjoint outer iteration limit <n> reached`; `not converged: adjoint fission source not positive at outer iteration <i>`; `not converged: adjoint eigenvalue not positive at outer iteration <i>`; `not converged: critical boron outside the library boron range, stopped at <C_B> ppm` (§5b); `not the fundamental mode: <n> non-positive flux entries` or `non-positive flux under coupling corrections: <n> non-positive flux entries` (the first when `m_matrix` holds, else the second); `not the fundamental mode: <n> non-positive adjoint flux entries` or `non-positive nodal adjoint: <n> non-positive adjoint flux entries` (the same, for the adjoint); or `converged with table clamps: <n> node-axis clamps` |

and the groups below.

**`convergence/`**, the convergence state of the eigenvalue solve (TM §4.4–§4.6), over the nodes and faces of the
nodal mesh (problem input contract §3):

| Dataset | Type | Units | Value |
|---|---|---|---|
| `converged` | integer | — | 1 when the tests of TM Eq. (4.10) held at an outer iteration within the limit, with a nodal kernel at the outer iteration directly after a nodal update, and with `feedback` 1 at the outer iteration directly after a coupled pass whose field test (TM §18.2 step 4) held, and with `critical_boron_search` 1 directly after a nodal-update point whose boron step passed the boron test (TM §6.3), and with `xenon_samarium` `equilibrium` directly after a poison update that skipped no node (TM §10.2); else 0 |
| `outer_iterations` | integer | — | outer iterations done |
| `inner_iterations` | integer | — | linear-solver iterations, summed over all outer iterations |
| `nodal_updates` | integer | — | nodal updates done; 0 for the finite-difference kernel |
| `eigenvalue_change` | float64 | `1` | δ_k of the last outer iteration; +∞ when the solve stopped on a non-positive fission source or eigenvalue. After an eigenvalue stop at iteration i (TM §4.4), the eigenvalue and the fluxes are those of iteration i − 1 |
| `fission_source_l2_change` | float64 | `1` | δ_L2 of the last outer iteration |
| `fission_source_linf_change` | float64 | `1` | δ_L∞ of the last outer iteration, over nodes with fission production |
| `residual` | float64 | `1` | ‖Mφ − λFφ‖₂ / ‖λFφ‖₂ at the final flux and eigenvalue (TM §4.6), M and F of TM Eq. (4.7) |
| `coupling_correction_change` | float64 | `1` | the largest change of a coupling correction D̂ (dimensionless, TM Eq. (4.1)) in the last nodal update; 0 when no nodal update was done |
| `skipped_face_updates` | integer | — | face-group updates of D̂ skipped by the safeguards (milestone 1 plan §3 1.5: a non-positive flux in TM Eq. (4.3) or (5.26), or a singular kernel or interface system), summed over all nodal updates, an interior face counted once; 0 for the finite-difference kernel |
| `dominance_loss_faces` | integer | — | face-group pairs with \|D̂_g\| > D̃_g after the last nodal update (TM §6.2), an interior face counted once; 0 when no nodal update was done |
| `eigenvalue_lower_bound` | float64 | `1` | the lower end of the eigenvalue bracket of the last completed outer iteration (TM Eq. (4.11)), or, when the outer iteration limit stopped the solve right after a nodal update, that of the rebuilt matrix at the returned flux (TM §4.7); when the solve stopped because the fission source stayed not positive or the eigenvalue was not positive (reasons `… not positive at outer iteration <i>`), the bracket held before it: that of iteration i − 1, or, when iteration i was the first after a nodal update, that of the rebuilt matrix at the flux of iteration i − 1; 0 when it gave none, and at least 0 |
| `eigenvalue_upper_bound` | float64 | `1` | the upper end of the same bracket; +∞ when it gave none |
| `eigenvalue_bracket_proven` | integer | — | 1 when the shift rule is `safeguarded`, the final matrix has no positive off-diagonal entry and a bound vector w > 0 with Mw ≥ 1 (TM §4.7, so it is an M-matrix and Eq. (4.11) a bound), and the bracket is finite; else 0 |
| `non_positive_flux_entries` | integer | — | entries of the returned flux (both groups, every node) that are ≤ 0 or not finite, after the sign normalisation (TM §4.7); 0 for a fundamental mode |
| `largest_coupling_correction_ratio` | float64 | `1` | max over faces and groups of \|D̂_g\| / D̃_g after the last nodal update (TM §18.4); 0 when no nodal update was done |
| `poison_updates` | integer | — | poison updates done (TM §10.2); present exactly when `xenon_samarium` is `equilibrium` |
| `poison_skipped_nodes` | integer | — | fissile nodes whose densities the last poison update kept because TM Eq. (10.3) was undefined there (a flux entry ≤ 0 or not finite, or a_Sm ≤ 0); 0 when no update was done; present as `poison_updates` |
| `xenon_density_change` | float64 | `1` | max over fissile nodes of \|ΔN_Xe\| / N_Xe,new at the last poison update, nodes with N_Xe,new = 0 left out; +∞ when no update was done; reported, not tested (TM §10.2); present as `poison_updates` |
| `neighbour_correction_updates` | integer | — | updates of the neighbour correction done (TM §7.6); present exactly when `neighbour_correction` is 1 |
| `neighbour_correction_change` | float64 | `1` | the largest change of a bracket of TM Eq. (7.6) in the last update; +∞ when none was done; tested against `neighbour_correction_tolerance`; present as `neighbour_correction_updates` |
| `neighbour_correction_skipped_nodes` | integer | — | nodes that kept their values at the last update because a flux entry was not positive and finite or a corrected cross section would not have been positive; a solve with any is not converged; present as `neighbour_correction_updates` |
| `cusping_updates` | integer | — | nodal updates with a partly rodded node (TM §8.3); present, like the next three, exactly when `cusping_correction` is 1 |
| `cusping_refused_nodes` | integer | — | partly rodded nodes that kept their weights at the last update because the three-node problem had no solution with positive fluxes; a solve with any is not converged |
| `cusping_weight_change` | float64 | `1` | the largest change of a weight w_{a,g} in the last update; +∞ when none was done; tested against 1e-5 |
| `cusping_flux_miss` | float64 | `1` | the largest relative difference between the mean flux of a partly rodded solve node in the three-node problem and in the solution, at the last update |

**`adjoint_convergence/`**, present exactly when an adjoint was solved (§4): the datasets of
`convergence/` for the adjoint solve, with M, F and φ replaced by Mᵀ, Fᵀ and w = Vφ* (so
`residual` is ‖Mᵀw − λFᵀw‖₂ / ‖λFᵀw‖₂), δ_L∞ taken over both group rows of Fᵀw at nodes with
fission production, and `nodal_updates`, `skipped_face_updates`, `dominance_loss_faces` and
`coupling_correction_change` 0 (D̂ is frozen); the three poison datasets are not repeated there. It holds besides `non_positive_fission_entries` (integer), those of
`non_positive_flux_entries` that lie in nodes with fission: only these make the adjoint invalid, and `<n>` of the reason counts them (TM §4.7); and `smallest_flux_ratio` (float64, `1`),
the smallest entry of the adjoint flux over the largest on the nodal mesh, negative when any is.

**`coupled_convergence/`**, present exactly when `feedback` is 1: the convergence state of the
coupled solve (TM §18.2, §18.4; milestone 2 plan §2.1). Per-pass quantities are those of the
last coupled pass; a maximum is over its channels or rods. On the range-end stop of the critical
boron search (§5b) the stopping pass counts in `coupled_passes` and gives the field changes and
`fields_converged`, while the solve keeps the thermal-hydraulic state and the cross sections of
the pass before: the thermal-hydraulic quantities below are those of that kept state, and the
stopping pass's coupling-correction update is not counted, so with a nodal kernel
`coupled_passes` exceeds `convergence/nodal_updates` by one.

| Dataset | Type | Units | Value |
|---|---|---|---|
| `coupled_passes` | integer | — | coupled passes done (TM §18.2 step 3), the initial thermal-hydraulic solve of step 1 not counted |
| `moderator_density_change` | float64 | `1` | δ_ρ = max over nodes of \|Δρ_m\| / ρ_m,new in the last pass |
| `doppler_temperature_change` | float64 | `1` | δ_TD = max over nodes of \|ΔT_D\| / T_D,new in the last pass |
| `fields_converged` | integer | — | 1 when both changes were ≤ `field_tolerance` in the last pass |
| `flow_iterations` | integer | — | iterations of the flow split (TM §15.8) |
| `flow_change` | float64 | `1` | its last relative flow change |
| `pressure_drop_spread` | float64 | `1` | max over channels of \|Δp_i − Δp_core\| / \|Δp_core\| |
| `channel_sweeps` | integer | — | largest number of pressure sweeps of a channel |
| `channel_pressure_change` | float64 | `Pa` | largest last pressure change of a channel sweep |
| `fuel_rod_iterations` | integer | — | largest number of rod iterations (TM §14.4) |
| `fuel_rod_temperature_change` | float64 | `K` | largest last ring temperature change of a rod |
| `uo2_clamped_rings` | integer | — | rings whose UO₂ conductivity was evaluated at a clamped temperature (TM §14.7), summed over rods |
| `zircaloy_clamped_rings` | integer | — | the same for Zircaloy |
| `friction_out_of_range` | integer | — | cells whose Reynolds number lies outside the friction law's range (TM §16.2) |
| `dittus_boelter_out_of_range` | integer | — | cells outside the Dittus–Boelter range where that law decides (TM §16.3); changed 2027-01-02: with `rod_pitch` the heat transfer in slow flow may decide instead |
| `rod_bundle_out_of_range` | integer | — | cells outside the range of the heat transfer in slow flow (TM §16.3), where the largest of its laws is taken; 0 without `rod_pitch` |
| `thom_out_of_range` | integer | — | cells outside Thom's range (TM §16.3) |
| `two_phase_cells` | integer | — | cells with a mixture quality above 0 (TM §15.3) |
| `nucleate_boiling_cells` | integer | — | cells whose wall is in nucleate boiling (TM §16.3) |

**`loop_convergence/`**, present as `/primary_loop/` (§5d): `iterations` (integer), the Newton steps of the network solver; `mass_residual`, `energy_residual` and `momentum_residual` (float64, `1`), the largest
residuals of TM (17.9) and (17.5) over the core flow, the core's heat plus the rated power of the pumps, and the largest rated pressure rise of a pump; `tolerance` (float64, `1`), which all three meet.

**`transient_convergence/`**, present as `/transient/` (§5c):

| Dataset | Type | Units | Value |
|---|---|---|---|
| `converged` | integer | — | 1 when every step up to the end was accepted |
| `steps` | integer | — | S |
| `linear_iterations` | integer | — | summed over all steps |
| `largest_residual` | float64 | `1` | the largest δ_2 of an accepted step |
| `smallest_step`, `largest_step` | float64 | `s` | over the accepted steps; 0 without any |
| `nodal_updates` | integer | — | summed over the accepted steps |
| `skipped_face_updates` | integer | — | face-group updates left out in them, an interior face once, as in `convergence/` |
| `largest_coupling_correction_ratio` | float64 | `1` | the largest \|D̂\|/D̃ after any of them (TM §18.4); 0 without any |
| `largest_nodal_power_change` | float64 | `1` | the largest relative change of a node's power by the last nodal update of an accepted step, at most `nodal_update_tolerance`; 0 without any |
| `non_positive_flux_steps` | integer | — | accepted steps with a flux entry ≤ 0 on the nodal mesh |
| `rejected_steps` | integer | — | steps taken again in halves (TM §18.5); 0 without `step_control` |
| `source_level_steps` | integer | — | steps whose core power fell below 1e-12 of the steady state's and was held there (TM §18.3) |
| `decay_heat` | integer | — | 1 when the transient followed the decay heat, 0 when the thermal power is the fission power; with `feedback` 1 only |
| `failure` | string | — | the message of the sub-solve that ended the transient; present only then |
| `delayed_fraction_ratio` | float64 `[K]` | `1` | the ratio each input composition's β_k are multiplied by; 1 with `physical` |

In a long step (TM §18.3) with feedback or moving xenon the linear system holds the fission source times a multiplier within 1e-8 of 1. A step is accepted when δ_2 of its linear system, taken from the returned flux, is at most `step_residual_tolerance`, every flux
entry is finite and, in a step with nodal updates, the last of them changed no node's power by more than `nodal_update_tolerance`. The first step that is not ends the run: exit status 3 with the reason `not converged: time step <n> at <t> s`,
`<t>` the time the step would have ended at; when a sub-solve of the thermal hydraulics failed in it, `: ` and its message follow. The steady state's reasons come first. A clamp in any step gives exit status 4, with the reason `converged with table clamps: <n>
node-axis clamps in a time step`, `<n>` the largest `clamped_nodes`, unless the steady state clamps already.

**`table_clamps/`**:

| Dataset | Type | Value |
|---|---|---|
| `counts` | integer `[4][2]` | nodes clamped per state axis (rows in the library contract's vocabulary order: `fuel_temperature`, `moderator_density`, `moderator_temperature`, `boron`) and side (column 0 below the first point, 1 above the last), at the node states of the final cross sections (§5) |

**`options/`**: every setting as used, one scalar dataset per setting of problem input
contract §8 under the same name and type (`kernel`, `transverse_leakage`, `wielandt_shift_rule`,
`initial_power_shape`, `inlet_flow_split` and `xenon_samarium` strings; `adjoint`,
`allow_table_clamps`, `feedback` and `critical_boron_search` integers 0 or 1), whether it was
given or defaulted, the coupling options included when `feedback` is 0 and the critical boron
options when `critical_boron_search` is 0. Settings carry no `units`. With a transient the group `options/transient/` holds the
members of problem input contract §8.1, defaults included.

**`methods/`**: scalar strings naming the methods used.

| Dataset | Value |
|---|---|
| `kernel` | the `kernel` setting as used: `finite_difference`, `nem`, `anm` or `hybrid` |
| `transverse_leakage` | the `transverse_leakage` setting as used: `quadratic` or `flat`; the finite-difference kernel does not use it |
| `eigenvalue_iteration` | `Wielandt-shifted inverse iteration with the safeguarded shift (TM Eqs. (4.8)-(4.12))` under the `safeguarded` rule; `Wielandt-shifted inverse iteration (TM Eqs. (4.8)-(4.9))` under `parcs` |
| `linear_solver` | `BiCGSTAB (PARCS §3.2.1)` |
| `preconditioner` | `BILU3D (PARCS §3.2.3-3.2.6)` |
| `adjoint_iteration` | `Wielandt-shifted inverse iteration with the safeguarded shift on the transposed final CMFD system (TM Eqs. (4.12), (9.1), PARCS §9.4)` under the `safeguarded` rule; `Wielandt-shifted inverse iteration on the transposed final CMFD system (TM Eq. (9.1), PARCS §9.4)` under `parcs`; present exactly when an adjoint was solved (§4) |
| `coupling` | `stated node states` with `feedback` 0; `Picard iteration of node powers and node states (TM §18.2)` with `feedback` 1 |
| `inlet_flow_split` | the `inlet_flow_split` setting as used, present exactly when `feedback` is 1 |
| `rod_mixing` | `rodded and unrodded data mixed per absorber zone with w = alpha zeta and constant input alpha (TM Eqs. (8.1)-(8.2), PARCS Eq. (9.4)); no cusping correction`, with the setting `cusping_correction` 1 `rodded and unrodded data mixed per absorber zone with the fluxes of the three-node problem around the tip (TM §8.3, PARCS §9.3)`; present exactly when the reactor has rod banks |
| `loop_steam` | `steam in the primary loop at <n> of <m> time levels, first at <t> s in <component>, at most <x> of the mass, in <component>: water and steam in equilibrium at one speed (TM §17.3); no bubble collects, no pump loses head and no steam rises through the water`, present exactly when the loop holds steam outside the core and the branch to the pressurizer or the pressure boundary; `urus` prints it too |
| `boron_search` | `critical boron by the secant step on the latest two (boron, k_eff) pairs, the first step from the worth estimate, limited and kept in the library boron range (TM Eq. (6.1), §6.3)`, present exactly when `critical_boron_search` is 1 |
| `poisons` | `none`; `equilibrium xenon and samarium (TM Eq. (10.3)) at every nodal-update point, absorption by TM Eq. (10.9)`; or `input xenon and samarium densities, absorption by TM Eq. (10.9)`, after the setting `xenon_samarium` |
| `nodes_per_assembly` | integer, not a string: m of problem input contract §3, the nodal mesh the neutronics were solved on; 1 when the input has none |

**`provenance/`**:

| Dataset | Type | Value |
|---|---|---|
| `problem_input` | string | the problem input's path, absolute |
| `problem_input_sha256` | string | SHA-256 of the problem input file, 64 lower-case hexadecimal digits |
| `document_files` | string `[4]` | the file holding each input document (`reactor`, `operating_state`, `control_signals`, `settings`), absolute; empty for an absent optional document |
| `document_sha256` | string `[4]` | SHA-256 of each of those files; empty for an absent document |
| `plant_file`, `plant_sha256` | string | the file holding the plant document (problem input contract §9a), absolute, and its SHA-256; present exactly when the input has a plant |
| `library` | string | the nodal library's path, absolute |
| `library_sha256` | string | SHA-256 of the nodal library file |
| `engine_version` | string | the engine's version (CMake project version) |
| `engine_commit` | string | the git commit the engine was built from, with `-dirty` appended when its working tree had changes to tracked files; `unknown` without git |
| `build_preset` | string | the CMake preset of the build; `none` when configured without one |
| `build_type` | string | the CMake build type; `unspecified` when no build type was set |
| `wall_time` | float64, `units` = `s` | wall time from the start of `urus` to the end of the solve |
| `solve_wall_time` | float64, `units` = `s` | wall time of the solve alone: from the end of input validation to the end of the solve (Vision P8) |
| `threads` | integer | the number of threads the solve used (§2) |

**Methods this engine version provides.** All four kernels, on any reactor. A nodal kernel (`nem`,
`anm`, `hybrid`) uses the quadratic transverse leakage of TM §5.2, or flat leakage (ρ₁ = ρ₂ = 0)
when the `transverse_leakage` setting is `flat`. The adjoint flux when the setting `adjoint` is 1
(§4, §5). A problem whose `wielandt_shift` is below 1e-6 is rejected with exit status 2 and a
diagnostic naming the setting, a floor far above the
shift of about 1e-16·k at which k + δk rounds to k and the shifted source of TM Eq. (4.8)
vanishes. So is a problem in which no node has νΣ_f > 0 or no node has
κΣ_f > 0, since it has no eigenvalue or no power to scale to, and, with `feedback` 1, one in
which a reflector node has κΣ_f > 0 at its initial state, since its power would reach no
channel (TM §18.1); the diagnostic names the problem input (and the first such node). A
diagnostic about a setting names the file that holds the settings document (the problem
input, or the linked settings file) and the setting's location in that file (problem input
contract §10).

## 7. Changes and versions

Additive changes keep the format version: a new group, dataset or attribute, a new value of a
string that names a method. Anything else (a changed unit, shape, layout or meaning, or a
removed member) needs a new format version.

| Date | Change |
|---|---|
| 2026-11-26 | Version 1, frozen at the start of sub-milestone 1.4. |
| 2026-11-27 | Version 2: `coupling_correction_change` units `cm` -> `1` (D̂ is dimensionless, TM Eqs. (4.1)-(4.2)); plus the clarifications of §2 and §6 (`unspecified` build type; unreadable input and `wielandt_shift` give exit status 2; diagnostics name the settings file and location). Version 1 was frozen on 2026-11-26 and never written. |
| 2026-11-27 | Format version 2 kept (additive): `convergence/skipped_face_updates` and `convergence/dominance_loss_faces`; `methods/kernel` takes the four kernel names; the nodal kernels provided for one-dimensional problems (§6). |
| 2026-11-28 | Format version 2 kept (additive): `options/transverse_leakage` and `methods/transverse_leakage`; the nodal kernels are provided on any reactor, with the quadratic transverse leakage of TM §5.2 (flat when set) in place of the one-dimensional restriction (§6). |
| 2026-11-29 | Format version 2 kept (additive): the `--threads` option of §2 and `provenance/threads`; `methods/linear_solver` and `methods/preconditioner` take the values of the engine's own BiCGSTAB and BILU3D preconditioner (milestone 1 plan §3 PostM1.6-x1), which replace Eigen's BiCGSTAB and incomplete LU. The converged solution does not depend on the linear solver or the preconditioner (TM §4.5); round-off changes once. |
| 2026-11-30 | Format version 2 kept (additive): `eigenvalue/adjoint_k_eff`, `eigenvalue/adjoint_eigenvalue_difference`, `fields/adjoint_flux`, `run_record/adjoint_convergence/` and `methods/adjoint_iteration`, present when the setting `adjoint` is 1 and the forward solve converged; the reason `not converged: adjoint outer iteration limit <n> reached` with exit status 3; `adjoint` = 1 no longer rejected (milestone 1 plan §3 1.7). |
| 2026-11-30 | Format version 2 kept (additive): `convergence/eigenvalue_lower_bound`, `eigenvalue_upper_bound`, `eigenvalue_bracket_proven`, `non_positive_flux_entries` and `options/wielandt_shift_rule`, in `convergence/` and `adjoint_convergence/` alike; `methods/eigenvalue_iteration` and `methods/adjoint_iteration` name the shift rule used (milestone 1 plan §3 1.9); the reasons `not converged: fission source not positive at outer iteration <i>`, `not converged: adjoint fission source not positive at outer iteration <i>`, `not the fundamental mode: <n> non-positive flux entries`, `non-positive flux under coupling corrections: <n> non-positive flux entries`, `not the fundamental mode: <n> non-positive adjoint flux entries` and `non-positive nodal adjoint: <n> non-positive adjoint flux entries`, with exit status 3. |
| 2026-12-01 | Format version 2 kept, no dataset added: `convergence/eigenvalue_lower_bound` and `eigenvalue_upper_bound` of a solve the outer iteration limit stopped right after a nodal update are the bracket of the rebuilt matrix at the returned flux, the matrix the residual is taken on; of a solve stopped because the fission source stayed not positive at the first outer iteration after a nodal update, the bracket of the rebuilt matrix at the flux of the iteration before (both were 0 and +inf); `eigenvalue_bracket_proven` refers to that matrix (TM §4.7; milestone 1 plan §3 1.10). |
| 2026-12-01 | Format version 2 kept, no dataset added (additive reason strings): `run_record` reasons `not converged: eigenvalue not positive at outer iteration <i>` and `not converged: adjoint eigenvalue not positive at outer iteration <i>`, exit status 3, for a solve stopped because TM Eq. (4.9) gave an eigenvalue that is not positive, which aborted the engine before (TM §4.4; milestone 1 plan §3 PostM1.10-x1). |
| 2026-12-06 | Version 3, frozen at the start of milestone 2 sub-milestone 2.4 (milestone 2 plan §3 2.4): exit status 5 (thermal-hydraulic failure, no output); `fields/` gains the node states always and the rod temperatures with `feedback` 1; the root group `thermal_hydraulics/` and `run_record/coupled_convergence/` with `feedback` 1; `convergence/converged` also requires the field test with `feedback` 1; `convergence/largest_coupling_correction_ratio`; `options/` holds every setting of problem input contract version 3; `methods/coupling` and `methods/inlet_flow_split`; `provenance/solve_wall_time`; `provenance/document_files` names the `operating_state` document; a reflector node with κΣ_f > 0 under `feedback` 1 is rejected with status 2. |
| 2026-12-07 | Additive, format version 3 kept, frozen at the start of milestone 2 sub-milestone 2.5 (milestone 2 plan §3 2.5): the root group `rods/` (§5a), present exactly when the reactor has rod banks, with the bank positions, the rodded fractions, the flux weights and, when a node is partly rodded, the rod cusping note, which `urus` also prints; `methods/rod_mixing`. |
| 2026-12-17 | Additive, format version 3 kept, frozen at the start of milestone 2 sub-milestone 2.6 (milestone 2 plan §3 2.6): the root group `critical_boron/` (§5b), present exactly when the setting `critical_boron_search` is 1, with the critical boron, the boron test, the search range and the search history, which `urus` prints in short; `methods/boron_search`; the critical boron options under `options/`; with the search on, `convergence/converged` also needs a boron step that passed, and the reason `not converged: critical boron outside the library boron range, stopped at <C_B> ppm` with exit status 3; with `feedback` 0 the `boron` field is the search's. A run without the search keeps its output bit for bit. |
| 2026-12-17 | Text only, at the 2.6 review: on the range-end stop of the critical boron search, which pass each `coupled_convergence/` quantity describes (§6). |
| 2026-12-18 | Additive, format version 3 kept, frozen at the start of milestone 2 sub-milestone 2.7 (milestone 2 plan §3 2.7): the poison densities `fields/xenon_density` and `fields/samarium_density`, present when the setting `xenon_samarium` is not `none`, and `fields/iodine_density` and `fields/promethium_density` with `equilibrium` (§5); `convergence/poison_updates`, `poison_skipped_nodes` and `xenon_density_change` with `equilibrium`; with `equilibrium`, `convergence/converged` also needs a poison update that skipped no node; `options/xenon_samarium` and `methods/poisons`. A run with `none` keeps its output bit for bit except the two new string datasets. |
| 2026-12-18 | At the 2.7 review, format version 3 kept: with `input` the poison densities are the stated ones at every node, reflector nodes included (the text said a node without fission holds 0, which holds with `equilibrium` only); on the range-end stop of the critical boron search the poison update of the stopping point is counted but not applied, so the densities are those of the final cross sections (§5). The engine of the 2.7 freeze applied that update, leaving the densities one update newer than the cross sections. |
| 2026-12-27 | Additive, format version 3 kept, milestone 2 sub-milestone 2.8: `methods/nodes_per_assembly`, the nodal mesh of problem input contract §3; with more than one node per assembly every field stays per position of the input, and §5 says what the adjoint's normalization refers to. |
| 2026-12-27 | Additive, format version 3 kept, frozen at the start of milestone 3 sub-milestone 3.1 (milestone 3 plan §3 3.1): the root group `transient/` (§5c) and `run_record/transient_convergence/`; the reason `not converged: time step <n> at <t> s`; the settings of problem input contract §8.1 under `options/transient/`. A run without a transient keeps its output bit for bit. |
| 2026-12-27 | Additive, format version 3 kept, frozen at the start of milestone 3 sub-milestone 3.2 (milestone 3 plan §3 3.2): `history/nodal_updates` (§5c); `nodal_updates`, `skipped_face_updates` and `largest_coupling_correction_ratio` in `run_record/transient_convergence/` (§6). |
| 2026-12-27 | Additive, format version 3 kept, before 3.2 was delivered: `largest_nodal_power_change` in `run_record/transient_convergence/`, and the acceptance of a step with nodal updates (§6). |
| 2026-12-28 | Additive, format version 3 kept, milestone 2 sub-milestone 2.8: `convergence/neighbour_correction_updates`, `neighbour_correction_change`, `neighbour_correction_skipped_nodes`; with the correction the cross sections of the output are the corrected ones. |
| 2026-12-28 | Additive, format version 3 kept, frozen at the start of milestone 3 sub-milestone 3.6 (milestone 3 plan §3 3.6): the histories and fields of a transient with `feedback` 1 (§5c); in `run_record/transient_convergence/` `decay_heat` (0 or 1, whether it was on), `rejected_steps`, `smallest_step`, and `failure`, the message of the sub-solve that ended the transient, present only then. |
| 2026-12-28 | Changed rule, format version 3 kept (milestone 3 plan, Proposal 3, the Captain): an adjoint that is not positive only in nodes without fission no longer gives exit status 3; `adjoint_convergence/non_positive_fission_entries` and `smallest_flux_ratio` added (§6). |
| 2026-12-29 | Additive, format version 3 kept, frozen at the start of milestone 3 sub-milestone 3.7 (milestone 3 plan §3 3.7): with moving xenon the densities in `history/` and `fields/`, `history/reactivity/xenon_samarium`, and the pass datasets also with `feedback` 0; `source_level_steps`; `options/transient/theta` is an array when the input gives one, `options/transient/xenon_samarium`. |
| 2026-12-29 | Additive, format version 3 kept, frozen at the start of milestone 3 sub-milestone 3.7b (milestone 3 plan §3 3.7b): `history/axial_offset`, `options/transient/power_control`. With the power held (problem input contract §8.1) `residual` is the residual of the eigenvalue solve, `linear_iterations` its inner iterations, `nodal_updates` and `coupled_passes` those of the level; no `reactivity`, no `point_kinetics`; the energies and `energy_defect` are 0. |
| 2026-12-29 | Additive, format version 3 kept, milestone 4 sub-milestone 4.1: `provenance/plant_file` and `plant_sha256`, present exactly with a plant document. The loop is not solved yet and has no results. |
| 2026-12-29 | Additive, format version 3 kept, frozen at the start of milestone 4 sub-milestone 4.2 (milestone 4 plan §3 4.2): the root group `primary_loop/` (§5d) and `run_record/loop_convergence/`; exit status 5 also when the loop has no steady state. |
| 2026-12-30 | Additive, format version 3 kept, milestone 4 sub-milestone 4.3 (milestone 4 plan §3 4.3): the loop in `transient/history/` (§5c), present with a plant. |
| 2026-12-30 | Format version 3 kept, milestone 4 sub-milestone 4.4 (milestone 4 plan §3 4.4): `transient/history/pumps/` replaces `history/relative_pump_speed` of 4.3, which no release had. |
| 2026-12-30 | Additive, format version 3 kept, milestone 4 sub-milestone 4.5 (milestone 4 plan §3 4.5): `thermal_hydraulics/channel_inlet_enthalpy` (§5), `primary_loop/sectors/` (§5d), `history/lowest_inlet_enthalpy`, `highest_inlet_enthalpy` and `metal_energy` (§5c); a plenum with sectors has one cell per loop, in the order of its `component` list. |
| 2026-12-30 | Additive, format version 3 kept, milestone 4 sub-milestone 4.6 (milestone 4 plan §3 4.6): `history/pressurizer/` (§5c) and the pressurizer's group in `primary_loop/components/` (§5d); `history/system_pressure` and `surge_flow` are then those of the pressurizer. |
| 2026-12-30 | Additive, format version 3 kept, milestone 4 sub-milestone 4.6-x1 (milestone 4 plan §3): `history/loop_steam_cells`, `loop_steam_quality`, `loop_steam_component` (§5c), `quality` of the loop's cells (§5d), `methods/loop_steam` (§6). |
| 2026-12-30 | Additive, format version 3 kept, milestone 4 sub-milestone 4.7 (milestone 4 plan §3 4.7): `history/charging/`, `history/boron/` and `fields/boron` (§5c), `primary_loop/charging/` (§5d). |
| 2026-12-30 | Additive, format version 3 kept, milestone 4 sub-milestone 4.8: the option `--progress` and the progress file (§2, §2a). |
| 2026-12-31 | Additive, format version 3 kept, milestone 5 sub-milestone 5.1 (milestone 5 plan §3 5.1): heat connections and the histories of the parts of a plant (§5d), a plant without a reactor (§5e). |
| 2027-01-01 | Additive, format version 3 kept, milestone 5 sub-milestone 5.2 (milestone 5 plan §3 5.2): `history/steam/` (§5c), `primary_loop/steam/` (§5d) and two columns of the progress file (§2a), present with a secondary side; `secondary_temperature` is then that of the common line. |
| 2027-01-02 | Format version 3 kept, milestone 5 sub-milestone 5.6 (milestone 5 plan §3 5.6). Added: `options/cusping_correction` and `cusping_meshes`, `convergence/cusping_updates`, `cusping_refused_nodes`, `cusping_weight_change`, `cusping_flux_miss` (§6); changed: `rods/cusping_note` is written only without the correction, and says that it is off (§5a); `rods/flux_weight` and `methods/rod_mixing` are then those of the three-node problem. |
| 2027-01-02 | Additive, format version 3 kept, milestone 5 sub-milestone 5.4 (milestone 5 plan §3 5.4): `components/<valve>/opening` of the steady loop (§5d), `rod_bundle_out_of_range` (§6). |
| 2027-01-01 | Additive, format version 3 kept, milestone 5 sub-milestone 5.3 (milestone 5 plan §3 5.3): `history/charging/letdown_flow` and `auxiliary_spray_flow` (§5c), a column of the progress file (§2a). |
