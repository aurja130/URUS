# Project Vision

A coupled 3D nodal neutronics and thermal-hydraulics reactor simulator. It is
built around the MIT BEAVRS PWR benchmark, and students use it to explore
reactor behavior through a small set of operator controls.

## 1. Product shape

| Layer | Form | When |
|---|---|---|
| Simulation engine | C++ library + executable | From the start |
| Interface | Command line; HDF5 input, HDF5 output | From the start |
| Python package | Thin wrapper that writes input HDF5, runs the engine, reads output HDF5 | Polishing stage only |

- The engine is a command-line program until the polishing stage. No GUI, no
  embedded scripting, and no Python bindings into the engine internals.
- HDF5 is the only input and output format. An input consists of four documents,
  one responsibility each: the reactor (its description and nodal library), the
  initial state, the control signals (knob settings or schedules) and the
  settings (solver options). They are one file or separate files linked from it,
  so a reactor is described once and combined with any initial state, control
  signals and settings. An output file contains the solution fields and time
  histories.
- The future Python package depends only on the HDF5 file contract. The C++ side
  must not need changes to support it.

## 2. Physics scope

The internal physics must be equivalent to **PARCS** and **SIMULATE-5**
(references: `Resources/PARCS_theory_manual.pdf`,
`Resources/Studsvik_next-generation_nodal_code_SIMULATE-5.pdf`). It must be
comprehensive, fully 3D, and fully coupled.

### 2.1 Neutronics

- Few-group nodal diffusion on a 3D Cartesian node mesh with exactly two
  neutron energy groups (fast and thermal). The count is fixed by design.
- Nonlinear nodal method: coarse-mesh finite difference (CMFD) global solve
  with two-node corrections from the analytic nodal method (ANM) and/or the
  nodal expansion method (NEM), as in PARCS.
- Assembly discontinuity factors, plus a transverse-leakage approximation.
- Steady-state eigenvalue solve (k-eff) and critical boron search.
- Time-dependent spatial kinetics with exactly eight delayed-neutron precursor
  groups, as in the existing data library. Time integration is theta-method with
  exponential transformation, as in PARCS.
- Xenon and samarium dynamics, and decay heat.
- Partial control-rod insertion within a node, with rod cusping correction.
- Pin power reconstruction from nodal solutions and form functions.
- Cross-section feedback: per-node interpolation in fuel temperature, moderator
  temperature/density, boron concentration, and control-rod state.

### 2.2 Thermal-hydraulics

- Core: one flow channel per assembly (or finer), with the same axial nodes as
  the neutronics. Each channel solves mass, energy, and momentum balances.
  Optional assembly-to-assembly cross flow, as in SIMULATE-5's COBRA-type
  PWR model.
- Fuel rod: radial heat conduction through fuel, gap, and cladding for the
  average pin of each node. Gap conductance and temperature-dependent material
  properties.
- Water and steam properties: IAPWS-IF97.
- **Primary loop (beyond PARCS and SIMULATE-5):** both codes model only the
  core region and take inlet conditions as boundary conditions. The two TH
  knobs require a closed primary loop: lower/upper plenum, hot leg, steam
  generator primary side with an imposed heat removal, cold leg, and pump.
  Core inlet temperature and flow then come from this loop model.

### 2.3 Coupling

- Neutronics supplies power density per node to TH. TH supplies fuel
  temperature, moderator temperature/density, and boron per node back to
  neutronics.
- Fixed-point (Picard) iteration between the two to convergence, at steady
  state and in every transient time step.

## 3. Student-facing knobs

The full physics runs internally. Only four controls are exposed to students.
Everything else comes from the input file and is not a student control.

| Domain | Knob | Primary physical path |
|---|---|---|
| Neutronics | Control rod insertion / withdrawal | Per-node rodded fraction → cross sections |
| Neutronics | Soluble poison (boron) concentration | Boron → cross sections; transported with the coolant |
| Thermal-hydraulics | Primary coolant flow rate | Pump → loop flow → channel flow, heat transfer, moderator temperature |
| Thermal-hydraulics | Heat load on the primary-to-secondary heat exchanger | SG heat removal → cold-leg temperature → core inlet temperature |

Each knob can be a constant or a time schedule in the input file, so one run
can model a transient (rod withdrawal, boration, pump coastdown, load change).

## 4. Nodal data generation

- Nodal cross sections and kinetics parameters are generated with **OpenMC**.
- Third-party repositories live as git submodules under `external/`. The first
  is `external/BEAVRS_minimal` (OpenMC BEAVRS model builder plus the current
  nodal-data sweep scripts).
- The data library is an HDF5 file indexed by branch state. The engine reads
  any library that follows the documented layout. Nothing about BEAVRS is
  compiled in.

### 4.1 Current library (`beavrs_kinetics_library.hdf5`) vs. required

| Aspect | Present | Needed |
|---|---|---|
| Groups | 2 | 2 (fixed) |
| Spatial mesh | 15×15×17 full core, 1 node per assembly radially, ~21.5 cm axially | Plus axial reflector nodes and radial reflector treatment |
| Branch axes | T_fuel (6) × moderator state (6) × rod state (2, all-in / all-out) | Add a boron axis; rod state per node rather than core-wide |
| Kinetics | β, λ for 8 delayed groups, 1/v | Same |
| Equivalence data | none | Discontinuity factors |
| Pin power | none | Form functions for reconstruction |
| Xe/Sm | none | Microscopic Xe-135/Sm-149 absorption and fission yields |
| Decay heat | none | Decay-heat group data |

## 5. Generality

BEAVRS is the reference reactor for development and validation, not a built-in
assumption. Any reactor that has a matching input file and nodal data library
must run without code changes. This means core size and layout, assembly
pitch, axial zoning, branch axes, and loop parameters all come from input.
The group structure is the exception: two energy groups and eight
delayed-neutron groups are fixed, and a library with any other structure is
rejected when it is read.

## 6. Validation

- Compare against PARCS and SIMULATE-5 results for BEAVRS as each capability
  lands: eigenvalue, critical boron, rod worths, radial/axial power
  distributions, and transient responses.
- Where applicable, compare against BEAVRS measured plant data from the
  beginning of cycle 1: hot zero power physics tests, hot full power critical
  boron and the beginning-of-cycle flux maps. The boron letdown needs
  depletion, which is out of scope (§8). (Narrowed 2026-12-01, Project plan
  §6 P5; before: also the cycle 1 boron letdown.)

## 7. Development stages

1. **Core engine:** HDF5 input/output, steady-state nodal neutronics, cross-section interpolation.
2. **Coupling:** core TH, fuel conduction, steady-state coupled solve, critical boron.
3. **Kinetics:** transient neutronics, Xe/Sm, decay heat, coupled transients.
4. **Primary loop:** loop model driving the two TH knobs; time-scheduled knobs.
5. **Plant and roundtrip:** a plant built from parts, taken from cold shutdown to full power and back by an operator following a procedure, faster than real time; rod cusping.
6. **Fidelity:** discontinuity factors, pin power reconstruction, two-phase channels, cross flow.
7. **Polishing:** Python package, documentation, student-facing examples.

Version 0.1 is released at the end of stage 7. It needs, by the Captain's decision of 2026-12-31:

- the primary loop and its phenomena complete enough for the roundtrip from cold shutdown to full power and back;
- a generic four-loop Westinghouse plant defined in a modular way;
- that roundtrip in real time or faster on the Captain's laptop (Project plan §6 P8).

(2026-12-31: stage 5 added, the former 5 and 6 moved up by one.)

## 8. Open questions

- **Answered:** fuel depletion and multi-cycle analysis are out of scope
  (Theory manual §0.1).
- **Answered:** Cartesian geometry only, no hexagonal (Theory manual §0.1).
- **Answered:** diffusion only, no SP3 (Theory manual §0.1).
- **Answered:** C++23 (decided 2026-11-17, Project plan §6 P6), CMake and the
  HDF5 C++ API.
- BWR cores, once the core components are built and PWRs are handled properly
  (proposal recorded 2026-11-26, Project plan §6 P9): in scope later or not?
- Plant systems around the core (Project plan §6 P10). **Answered in part:** pressurizer and separate
  loops are built; the steam generators' secondary side and an operator come in stage 5 (2026-12-31).
  Turbine, condenser, feedwater train and automatic trips: in scope later or not?
- Fuel depletion over cycle 1, once the core simulator is finished (proposal recorded
  2026-12-25, Project plan §6 P11): in scope later or not? Until decided the answer above stands.
