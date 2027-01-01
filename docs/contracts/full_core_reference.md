# Full-core reference contract · format version 1

The layout, units and normalization of the full-core reference file: the OpenMC solutions of the
BEAVRS core at uniform branch states against which the engine's node powers, pin powers and
eigenvalue are compared (DM2 plan). `external/BEAVRS_minimal/dm1_sizing/reference_writer.py`
writes it. Terms: `Planning/DBC/DEFINITIONS.md`.

## 1. Conventions

- Every float64 dataset carries a string attribute `units`; a dimensionless quantity has `1`.
- Array order is `[z, y, x]`, each axis ascending, x fastest: y ascends to the north (BEAVRS
  row 1), x to the east (BEAVRS column A), as in library contract §7.5.
- Lengths are in the BEAVRS frame, x and y from the core centre.
- Energy group index 0 is fast and 1 is thermal, divided at 0.625 eV.
- NaN marks a power or fission rate where there is no fuel.
- Every quantity `q` has a `q_std_dev` of the same shape and units: the standard deviation of the
  mean over the runs, from the spread between the runs. Divide no further.

## 2. Root

| Member | Kind | Value |
|---|---|---|
| `format`, `format_version` | attributes | `full-core reference`, 1 |
| `campaign` | attribute | The campaign of the runs |
| `smoke` | attribute, int64 | 1 for a file of smoke runs, which is not data; else 0 |
| `openmc_version`, `openmc_package`, `environment_sha256`, `nuclear_data_sha256`, `model_commit` | attributes | The version and the reproducibility pin; a smoke file has the version alone |
| `mesh/node_xy_edges` | float64 `[18]`, cm | Node edges in x and in y |
| `mesh/node_z_edges` | float64 `[22]`, cm | The BEAVRS axial mesh, reflector layers first and last |
| `mesh/pin_xy_edges` | float64 `[256]`, cm | Pin cell edges in x and in y; the outermost cells of an assembly reach its edge |
| `cases/<case>` | group | One per case |

## 3. Case

| Member | Shape | Units | Meaning |
|---|---|---|---|
| `description`, `bank_D_steps_withdrawn`, `spacer_grids_over_fuel`, `problems` | attributes | | `problems` lists the failed checks, empty when all pass |
| `banks_in`, `multipole` | attributes | | The rod banks fully inserted, separated by blanks, all others fully withdrawn; 1 when the uranium took multipole data, else 0. Absent in files written before 2027-01-01 |
| `state/fuel_temperature`, `state/moderator_temperature`, `state/moderator_density`, `state/boron` | scalar | K, K, g cm^-3, ppm | The branch state |
| `k_eff` | scalar | 1 | Mean over the runs |
| `node_power`, `node_fission_rate` | `[19, 17, 17]` | 1 | Density in a heated node over the core average density |
| `assembly_power`, `assembly_fission_rate` | `[17, 17]` | 1 | Over the core height |
| `axial_power`, `axial_fission_rate` | `[19]` | 1 | Core-average density per heated layer |
| `pin_power`, `pin_fission_rate` | `[19, 255, 255]` | 1 | Per unit length of a fuel rod over the core average |
| `node_flux` | `[21, 17, 17, 2]` | cm^-2 J^-1 | Volume-average flux per joule of fission energy released in the active fuel; times the core's fission power in W it is the flux in cm^-2 s^-1 |
| `axial_offset` | scalar | 1 | (Top − bottom) / (top + bottom) power about the middle of the active fuel |
| `nu` | scalar | 1 | Neutrons per fission, core average |
| `runs/run_id`, `runs/seed`, `runs/k_eff`, `runs/k_eff_std_dev` | `[runs]` | | Per run; this standard deviation is OpenMC's own, within the run |
| `runs` attributes `particles`, `inactive`, `batches` | int64 | | Statistics of each run |
| `checks/std_dev/*`, `checks/drift_t/*`, `checks/symmetry_p` | scalar | 1 | The values the checks judged (DM2 plan §4); a drift that cannot be evaluated is NaN |

Power is the `kappa-fission` score: recoverable fission energy, as the library's κΣf. Layers have
unequal heights, so a core average weights a layer with its height.

## 4. Changes

| Date | Change |
|---|---|
| 2026-12-25 | Format version 1, written with DM2.1. |
| 2027-01-01 | Additive, format version 1 kept: the attributes `banks_in` and `multipole` of a case, for the campaign `reference-cold` (milestone 5 plan §1.4). |
