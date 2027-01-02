# Concepts

The concept map of the simulator. It links to [CODE](CODE.md), [DEFINITIONS](DEFINITIONS.md),
[TESTS](TESTS.md) and [BENCHMARKS](BENCHMARKS.md).

## How to read the diagrams

L1 is the whole project. Each L1 node opens one L2 diagram; a deeper level exists only where
a node splits into at least three parts the Captain could want to point at, or where a node
is a rule whose steps are worth seeing. Structure diagrams use solid arrows labelled with what
flows and dotted arrows for one node checking, driving or limiting another. Rule diagrams are
terminal flowcharts: diamonds ask a question and arrows carry the answer. Colours give the
status: green `implemented` (built), yellow `partial` (in the current work unit), uncoloured
with a dashed border `planned` (not started), grey and dotted `external` (owned by another
diagram, shown for context). A parent takes the highest status of its children, in the order
planned < implemented < partial. Node IDs are stable references; every term in a Terms cell is
defined in [DEFINITIONS](DEFINITIONS.md). Check the map with `python3 Planning/DBC/check_dbc.py`.

## L1 · Coupled nodal neutronics and thermal-hydraulics PWR simulator
```mermaid
flowchart LR
classDef implemented fill:#c8e6c9,stroke:#2e7d32,color:#1b5e20
classDef partial fill:#fff3b0,stroke:#b58900,color:#5c4400
classDef planned stroke-dasharray:6 4
classDef external fill:#eeeeee,stroke:#9e9e9e,stroke-dasharray:1 3,color:#616161
ProblemInput["Problem input"] -->|knob schedules| Knobs["Operator knobs"]
ProblemInput -->|reactor description, solver options| Coupling["Coupled solution"]
Knobs -->|pump speed, heat load, boron injection| PrimaryLoop["Primary loop"]
Knobs -->|rod positions| Neutronics["Nodal neutronics"]
NodalLibrary["Nodal data"] -->|cross sections, kinetics data| Neutronics
PrimaryLoop -->|core inlet temperature, flow, boron| CoreThermalHydraulics["Core thermal-hydraulics"]
CoreThermalHydraulics -->|core outlet enthalpy, core pressure drop| PrimaryLoop
Neutronics -->|node power, decay heat| CoreThermalHydraulics
CoreThermalHydraulics -->|Doppler temperature, moderator density, boron| Neutronics
Coupling -.->|iterates to convergence| Neutronics
Coupling -.->|iterates to convergence| CoreThermalHydraulics
Coupling -.->|iterates to convergence| PrimaryLoop
Coupling -->|converged state| Results["Results"]
Tooling["Development tooling"]
Parallelism["Parallel execution"] -.->|runs independent work of| Neutronics
class Parallelism,Tooling implemented
class CoreThermalHydraulics implemented
class NodalLibrary implemented
class Neutronics partial
class Results implemented
class ProblemInput implemented
class Knobs implemented
class PrimaryLoop implemented
class Coupling implemented
```

| Node | Meaning | Terms | Status |
| --- | --- | --- | --- |
| `ProblemInput` | Everything a run is given: the reactor description, the operating state, the knob settings or schedules and the solver options, read from the input documents (reactor, operating state, control signals, settings and, for a primary loop, the plant), in one input file or in document files linked from it, and checked before anything is solved. Changed 2026-12-29; was without the plant. Changed 2026-12-06; was "… four input documents (reactor, initial state, control signals, settings), …". | problem input, reactor description, operating state, solver options, input document | implemented |
| `Knobs` | The controls a student may change: control rod insertion, boron, primary coolant flow, and steam generator heat load or steam demand, each a constant or a schedule in time. | knob, knob schedule | implemented |
| `NodalLibrary` | Homogenized cross sections and kinetics data for every composition and branch state, how they are generated with OpenMC, and the full-core reference solutions that check the nodal results. | nodal library, branch state, composition, OpenMC | implemented |
| `Neutronics` | Two-group nodal diffusion with eight delayed-neutron precursor groups: eigenvalue and critical boron, transient kinetics, xenon and samarium, decay heat, control rods, edits and pin powers. | two-group nodal diffusion, delayed-neutron precursor, eigenvalue | partial |
| `CoreThermalHydraulics` | Fuel rod conduction and one coolant channel per assembly on the neutronic axial mesh, giving the Doppler temperature, moderator density and boron of every node. | fuel rod, coolant channel, Doppler temperature, moderator density | implemented |
| `PrimaryLoop` | The closed coolant path outside the core: plena, hot and cold legs, steam generator primary side and pump. It sets the core inlet temperature, flow and boron. Solved with the core at steady state (2026-12-29) and in time (2026-12-30). | primary loop, heat load | implemented |
| `Coupling` | The fixed-point iteration that brings neutronics, core thermal-hydraulics and loop to one consistent state, at steady state and in every time step, and the choice of the time steps. | Picard iteration, time step | implemented |
| `Results` | What a run returns: solution fields, time histories, edits, and the record of convergence, table clamps and balances that every result carries. | run record, convergence state, output | implemented |
| `Tooling` | The repository's own tools and the development safety nets built into the engine: the pinned toolchain, build presets, local checks, runtime checks and the agents' usage guard. Changed 2026-11-17; was "The repository's own tools: the pinned toolchain, build presets, local checks and the agents' usage guard." | toolchain pin, usage guard, runtime checks | implemented |
| `Parallelism` | How the engine spreads independent work over the threads of one machine: the thread count of a run, the work blocks a loop is cut into, the thread pool that runs them and the deterministic reductions that combine them, so that every result is bit-for-bit identical for every thread count. | thread, execution layer, thread-count invariance | implemented |

### L2 · Problem input (`ProblemInput`)
```mermaid
flowchart LR
classDef implemented fill:#c8e6c9,stroke:#2e7d32,color:#1b5e20
classDef partial fill:#fff3b0,stroke:#b58900,color:#5c4400
classDef planned stroke-dasharray:6 4
classDef external fill:#eeeeee,stroke:#9e9e9e,stroke-dasharray:1 3,color:#616161
ReactorDescription["Reactor description"] -->|geometry, maps, banks| InputValidation["Input validation"]
OperatingState["Operating state"] -->|initial conditions| InputValidation
SolverOptions["Solver options"] -->|tolerances, method choices| InputValidation
LibraryBinding["Library binding"] -->|compositions, group structure| InputValidation
InputDocuments["Input documents"] -->|reactor, operating state, control signals, settings, plant| InputValidation
InputWriter["Input writer"] -.->|writes the problem input and document files| InputValidation
class LibraryBinding,SolverOptions implemented
class ReactorDescription,OperatingState,InputDocuments,InputValidation implemented
class InputWriter implemented
```

| Node | Meaning | Terms | Status |
| --- | --- | --- | --- |
| `ReactorDescription` | The reactor as built: core layout, node mesh, composition map with its excluded positions, the boundary conditions of the bounding and exterior faces, rod banks and their absorber zones, and the thermal-hydraulic description (channel positions, heated layers, bypass and assembly types). Changed 2026-12-29: the loop has a document of its own (`LoopNetwork`); was "…, the thermal-hydraulic description (…) and loop geometry." Changed 2026-12-06; was "…, rod banks and their absorber zones, channel geometry and loop geometry." | reactor description, node, composition, rod bank, excluded position, boundary condition, bounding face, exterior face, thermal-hydraulic description, channel position, heated layer, assembly type | implemented |
| `OperatingState` | The state a run starts from: power level, boron and rod positions; with feedback the system pressure and the core inlet temperature and flow, without it the node state of every node; with the critical boron search the boron is the search's start point. Given by the operating state document, stated value by value. With a primary loop these are the start of the loop, which sets them afterwards. Changed 2026-12-29; was without the loop. Changed 2026-12-17; was without the start point. Changed 2026-12-06; was "The state a run starts from: power level, system pressure, core inlet temperature and flow, boron and rod positions; without thermal-hydraulics, the node state of every node. Given by the initial state document, stated value by value." | operating state, system pressure, node state, operating state document, feedback | implemented |
| `SolverOptions` | Tolerances, iteration limits and method choices, such as the nodal kernel, the kernel switch threshold, the fine-mesh resolution of the cusping correction, the coupling options and the critical boron options, given in the settings document together with whether table clamps are allowed. Changed 2026-12-17; was without the critical boron options. Changed 2026-12-06; was "… the cusping correction and the coupling sequence, given in …". | solver options, tolerance, settings document, table clamp, coupling options, feedback, critical boron options | implemented |
| `LibraryBinding` | Which nodal library the run uses and which composition of which composition set each input composition refers to. Changed 2026-11-19; was "Which nodal library the run uses and which library composition each node of the composition map refers to." | nodal library, composition, input composition, composition set | implemented |
| `InputValidation` | Rejects an inconsistent input before solving, including a problem that uses a library composition with an invalid entry at some branch state, a missing, misnamed or unreadable input document, a stated node state outside its library coverage unless the settings allow table clamps, a thermal-hydraulic description or operating state that does not fit the feedback setting, a critical boron search without a boron search range or with its start outside it, and a plant whose loop network is not closed: an open end, heights that do not meet, no path through the core. The library's own rules, its group structure among them, are checked when it is read (`LibraryReader`). Changed 2026-12-29; was without the plant. Changed 2026-12-17; was without the critical boron search. Changed 2026-12-06; was "…, and an initial node state outside its library coverage unless the settings allow table clamps. …". | input validation, library entry, validity flag, problem input contract, library coverage, boron search range | implemented |
| `InputWriter` | The tool that writes a problem input from a description in code, one description per input document, either as one file or as document files linked from the problem input, without validating it; the engine is the authority on what is valid. Changed 2026-11-20; was "The tool that writes a problem input from a description in code, without validating it; the engine is the authority on what is valid." It also holds the data of the generic four-loop plant, each value with what its source prints. Changed 2026-12-29; was without the plant data. | input writer, generic four-loop plant, problem input contract, document file | implemented |
| `InputDocuments` | The parts a problem input is made of, one responsibility each: reactor, operating state, control signals, settings and plant. Each is a group of the problem input or its own file linked from it, with its own kind and format version, so a reactor is written once and combined with any operating state, control signals, settings and plant. Changed 2026-12-29; was without the plant. Changed 2026-12-06; was "… reactor, initial state, control signals and settings. … combined with any initial state, …". | input document, reactor document, operating state document, control signals document, settings document, plant document, document file, external link | implemented |

### L2 · Operator knobs (`Knobs`)
```mermaid
flowchart LR
classDef implemented fill:#c8e6c9,stroke:#2e7d32,color:#1b5e20
classDef partial fill:#fff3b0,stroke:#b58900,color:#5c4400
classDef planned stroke-dasharray:6 4
classDef external fill:#eeeeee,stroke:#9e9e9e,stroke-dasharray:1 3,color:#616161
KnobSchedule["Knob schedule"] -->|bank positions| RodKnob["Rod knob"]
KnobSchedule -->|boron concentration or injection| BoronKnob["Boron knob"]
KnobSchedule -->|pump speed| FlowKnob["Flow knob"]
KnobSchedule -->|total heat removal| HeatLoadKnob["Heat load knob"]
KnobSchedule -->|steam flow| SteamDemandKnob["Steam demand knob"]
KnobSchedule -->|letdown, auxiliary spray| ContentKnob["Water content knob"]
class FlowKnob implemented
class HeatLoadKnob,SteamDemandKnob implemented
class RodKnob implemented
class BoronKnob implemented
class ContentKnob implemented
class KnobSchedule implemented
```

| Node | Meaning | Terms | Status |
| --- | --- | --- | --- |
| `KnobSchedule` | The value of each knob over time: a constant or a table. An instant where a knob jumps is a discontinuity the time stepping must land on. | knob schedule, time step | implemented |
| `RodKnob` | Positions of the rod banks, which become the rodded fraction of every node. | knob, rod bank, rodded fraction | implemented |
| `BoronKnob` | Boron as an operator control: imposed uniform concentration, or boron injected into the loop and carried with the coolant. The second is worked by the charging flow and the boron of the charged water. Changed 2026-12-30; was "… Injection is the target; uniform concentration comes first." | knob, boron, boron transport, charging flow | implemented |
| `FlowKnob` | Primary coolant flow as an operator control, given as the speed or the trip of each pump, or as an imposed flow. Without either the pumps hold their speed and the flow follows; a pump may stand still from the start. Changed 2026-12-30; was an imposed constant flow without a knob. | knob, pump speed, pump at rest | implemented |
| `HeatLoadKnob` | Total heat removed by the steam generator, for a plant without a secondary side. Changed 2027-01-01; was without the condition. | knob, heat load | implemented |
| `SteamDemandKnob` | The steam flow the turbine asks for, for a plant with a secondary side: the operator's load. The heat taken from the coolant is then a result. Added 2027-01-01. | knob, steam demand, full steam flow | implemented |
| `ContentKnob` | How much water the plant holds: the letdown by a flow, or as much as keeps a pressure or the water in the pressurizer, and how much of the charging is sprayed into the pressurizer. Added 2027-01-01. | knob, letdown, auxiliary spray | implemented |

### L2 · Nodal data (`NodalLibrary`)
```mermaid
flowchart LR
classDef implemented fill:#c8e6c9,stroke:#2e7d32,color:#1b5e20
classDef partial fill:#fff3b0,stroke:#b58900,color:#5c4400
classDef planned stroke-dasharray:6 4
classDef external fill:#eeeeee,stroke:#9e9e9e,stroke-dasharray:1 3,color:#616161
BranchGrid["Branch grid"] -->|branch states| LatticeGeneration["Lattice generation"]
BranchGrid -->|branch states| FullCoreReference["Full-core reference"]
LatticeGeneration -->|assembly data| LibraryContract["Library contract"]
LatticeGeneration -->|one orientation per layout| AssemblyOrientation["Assembly orientation"]
AssemblyOrientation -->|rotated compositions| LibraryContract
ReflectorData["Reflector data"] -->|reflector data| LibraryContract
FullCoreReference -->|present library| LibraryContract
FullCoreReference -.->|reference powers and eigenvalues| LibraryContract
LibraryContract -->|library file| LibraryReader["Library reader"]
class BranchGrid,FullCoreReference,LatticeGeneration,AssemblyOrientation,ReflectorData,LibraryContract,LibraryReader implemented
```

| Node | Meaning | Terms | Status |
| --- | --- | --- | --- |
| `BranchGrid` | The set of branch states data are generated at: a tensor grid in fuel temperature, moderator state, boron and rod state. The present grid has no boron axis; the four-axis production grid with the rod state is confirmed against the accuracy criterion and replaces the present grid when the production library is built. (2026-12-06; before: "DM1 confirms and builds the four-axis grid with the rod state.") | branch state, tensor grid, branch grid, accuracy criterion of the branch grid | implemented |
| `LatticeGeneration` | Single-assembly OpenMC calculations with reflective boundaries, one per assembly type and branch state, giving cross sections, kinetics data, discontinuity factors and form functions. The sizing campaign runs the same lattice model at the nominal state and along scans of the branch-state axes first, to set the statistics target and the branch-grid spacing, and once with photon transport for the direct heating fraction. The development library then runs it on the whole proposed grid at low statistics, with the library tallies, to build and test the chain from lattice calculation to engine. Profile runs with windowed multipole data set the Doppler weight and measure the fuel-temperature axis. The library writer turns the lattice statepoints into a lattice library: net absorption, effective delayed fractions, side and corner discontinuity factors, form functions, detector data, node-effective xenon and samarium cross sections, and effective yields and decay-heat energy fractions mixed by the fission shares. The pilot takes one composition at one state through the whole chain at production settings, under the reproducibility pin that every pinned run and its library record, and checks it with the source entropy and the one-node check. The production campaign runs every composition on the branch grid at the statistics target with the pilot's model, coarse tier first, and every finished run passes the per-run check before its data enter the production library. Burnup runs burn each unrodded assembly over the first month of the cycle and compare it with fresh fuel holding equilibrium xenon and samarium, which gives the burnup bias. (2026-12-06: the sentence on the writer added; 2026-12-07: the sentence on the pilot added; 2026-12-15: the sentence on the production campaign added; 2026-12-25: the sentence on the burnup runs added.) | lattice calculation, OpenMC, nuclear data library, discontinuity factor, form function, sizing campaign, statistics target, direct heating fraction, development library, coarse tier, library tallies, profile run, windowed multipole, Doppler weight, lattice library, corner discontinuity factor, detector cross section, detector form function, node-effective cross section, fission share, pilot, reproducibility pin, source entropy, one-node check, production campaign, per-run check, production library, burnup run, burnup bias | implemented |
| `ReflectorData` | Cross sections and factor matrices of the radial, top and bottom reflectors, from reflector models beside two fuels run at the reflector's states and turned into reflector compositions by the reflector equivalence. (2026-12-26; before: fuel-face discontinuity factors and outer-face albedos beside one fuel.) | reflector, composition, reflector model, reflector equivalence, factor matrix | implemented |
| `AssemblyOrientation` | How an assembly whose burnable-absorber layout lacks eight-fold symmetry enters the library: each face and corner keeps its own discontinuity factor, averaged only over the faces and corners its layout symmetry makes equal, and the library writer derives one rotated composition per orientation the assembly takes in the core, with its face, corner and pin data moved by the rotation. No extra lattice calculation, no engine change. The orientation check tests the averaging on the library. (Added 2026-12-15, the Captain's decision; the sentence on the orientation check added at the DM1.5 freeze the same day.) | assembly orientation, layout symmetry, rotated composition, eight-fold symmetry, orientation check | implemented |
| `FullCoreReference` | Full-core OpenMC solutions at library states. Two sets: the runs with node-wise tallies that the library writer re-extracts into the present library, after a reproduction check against the library it replaces; and the reference cases, several runs per case that differ only in their seed, at one state of the branch grid with all rods out and with bank D inserted, whose node powers, pin powers and eigenvalue the nodal results must reproduce. The reference cases share the library's approximations (no instrument tubes, no spacer grids over the active fuel), so a difference comes from the nodal method. A case is accepted on its standard deviations between runs, its source convergence and its octant symmetry. (2026-12-25; before: "Full-core OpenMC runs at library states with node-wise tallies. Their library writer re-extracts the statepoints into the present library under the library contract, after a reproduction check against the library it replaces; the runs are kept as the reference solution the nodal results must reproduce.") | full-core reference, reference case, reference file, source convergence check, octant symmetry test, OpenMC, tally, statepoint, library writer, reproduction check | implemented |
| `LibraryContract` | The file layout the engine reads: quantities per composition and branch state, units, statistical uncertainties and validity flags for empty tallies; format version 1 for the present library, format version 2 for lattice libraries, which adds net absorption, pin-power, detector, xenon, samarium and decay-heat data and the file-level decay constants, and for the reflector set, which adds a factor matrix per face. (2026-12-26: the factor matrix added; 2026-12-23: the albedo and the reflector set added; 2026-12-06 before that: "The file layout the engine reads: quantities per composition and branch state, units, statistical uncertainties and validity flags for empty tallies.") | nodal library, library contract, validity flag, format version, net absorption, reflector set, albedo | implemented |
| `LibraryReader` | Reads a nodal library of format version 1 or 2 into memory and rejects it when it breaks the library contract: format, group structure, units, state axes, shapes, file-level constants, and every entry marked valid against its entry rules, the albedo and the factor matrix included; a set that holds both a factor matrix and discontinuity factors is rejected. All problems are reported together, each naming the file, the dataset and the entry. It also tells which of the compositions a problem uses hold an invalid entry. (2026-12-23: the albedo added; 2026-12-06 before that: format version 1 only, without file-level constants.) | nodal library, library contract, entry rule, validity flag, format version | implemented |

#### L3 · Reflector data (`ReflectorData`)
```mermaid
flowchart LR
classDef implemented fill:#c8e6c9,stroke:#2e7d32,color:#1b5e20
classDef partial fill:#fff3b0,stroke:#b58900,color:#5c4400
classDef planned stroke-dasharray:6 4
classDef external fill:#eeeeee,stroke:#9e9e9e,stroke-dasharray:1 3,color:#616161
FlatFaceModel["Flat-face model"] -->|model| ReflectorCampaigns["Reflector campaigns"]
InnerCornerModel["Inner-corner model"] -->|model| ReflectorCampaigns
AxialReflectorModels["Top and bottom models"] -->|model| ReflectorCampaigns
ReflectorCampaigns -->|node tallies| ReflectorEquivalence["Reflector equivalence"]
ReflectorEquivalence -->|one entry per model| ReflectorCompositions["Reflector compositions"]
ReflectorCampaigns -->|full-core tallies| FullCoreRadialCheck["Full-core radial check"]
ReflectorEquivalence -->|equivalence per position| FullCoreRadialCheck
ReflectorCompositions -->|reflector set| LibraryContract["Library contract"]
class FlatFaceModel,InnerCornerModel,AxialReflectorModels,ReflectorCampaigns,ReflectorEquivalence,ReflectorCompositions,FullCoreRadialCheck implemented
class LibraryContract external
```

| Node | Meaning | Terms | Status |
| --- | --- | --- | --- |
| `FlatFaceModel` | A window of the BEAVRS core on its middle row: one C31 assembly beside a one-face reflector position, then baffle, water, barrel, liner and vessel to vacuum, reflective on the window's other sides; no neutron shield. Serves the one-face and corner-only positions. | flat-face model, reflector position | implemented |
| `InnerCornerModel` | A window of the BEAVRS core around an inner corner of the core outline: three C31 assemblies around a two-face reflector position, out to the vessel; symmetric about the diagonal. Serves the two-face positions. | inner-corner model, reflector position | implemented |
| `AxialReflectorModels` | A B24 column with reflective sides, three fuel layers and the active-fuel end, the reflector node one assembly pitch high, then 60 cm of water to vacuum; one model upwards, one downwards. | top model / bottom model, sensitivity run | implemented |
| `ReflectorCampaigns` | The pinned runs of the models: the nominal runs beside three fuels, the grid runs beside two over moderator temperature, density and boron with the fuel at 900 K, and one full-core run; each run passes the per-run check. | reflector campaigns, reproducibility pin, per-run check, smoke run | implemented |
| `ReflectorEquivalence` | The one-dimensional two-group diffusion solution across a reflector node with a black outer face, fixed by its tallied fuel-face current, with the flat transverse leakage of its other faces; from the runs beside two fuels it gives the factor matrix of the fuel face with first-order standard deviations. Solved back, it reproduces the thermal surface flux beside both; the test fuel tests it. (2026-12-26; before: fixed by the node-average flux, giving a discontinuity factor and an albedo.) | reflector equivalence, factor matrix, test fuel, balance z | implemented |
| `ReflectorCompositions` | The eleven reflector compositions of the reflector set: each model's entry moved by the square's symmetries onto the faces it shares with fuel (four flat-face, four inner-corner, top, bottom), and one for the corner-only positions, which has no factor matrix (added 2026-12-26). | reflector composition, reflector set | implemented |
| `FullCoreRadialCheck` | Every reflector position of the full-core run compared with the nominal data of the model that serves it, cross sections and the current by the factor matrix, the diagonal corners apart from the other two-face positions; reported, not pass or fail. | full-core radial check, diagonal corner | implemented |
| `LibraryContract` | The file layout the engine reads; the reflector set enters it. | library contract | external |

### L2 · Nodal neutronics (`Neutronics`)
```mermaid
flowchart LR
classDef implemented fill:#c8e6c9,stroke:#2e7d32,color:#1b5e20
classDef partial fill:#fff3b0,stroke:#b58900,color:#5c4400
classDef planned stroke-dasharray:6 4
classDef external fill:#eeeeee,stroke:#9e9e9e,stroke-dasharray:1 3,color:#616161
ControlRods["Control rods"] -->|rodded fractions, flux weights| CrossSectionModel["Cross-section model"]
XenonSamarium["Xenon and samarium"] -->|poison densities| CrossSectionModel
NeighbourCorrection["Neighbour correction"] -->|corrected cross sections| CrossSectionModel
CmfdSolve -->|leakage, flux slope| NeighbourCorrection
CrossSectionModel -->|node cross sections| CmfdSolve["Coarse-mesh solve"]
NodalKernels["Nodal kernels"] -->|coupling corrections| CmfdSolve
CmfdSolve -->|node fluxes| NodalKernels
ControlRods -->|tip-face currents| CmfdSolve
CmfdSolve -->|coarse-mesh system| EigenvalueSolve["Eigenvalue solve"]
EigenvalueSolve -->|eigenvalue| CriticalBoron["Critical boron"]
CriticalBoron -.->|adjusts boron| CrossSectionModel
EigenvalueSolve -->|forward flux, eigenvalue| AdjointEdits["Adjoint and reactivity edits"]
Kinetics["Kinetics"] -->|transient source and terms| CmfdSolve
CmfdSolve -->|node fluxes| XenonSamarium
CmfdSolve -->|fission power| DecayHeat["Decay heat"]
CmfdSolve -->|node fluxes, face currents| PinPower["Pin power"]
class PinPower planned
class DecayHeat implemented
class EigenvalueSolve,NeighbourCorrection implemented
class Kinetics,AdjointEdits implemented
class NodalKernels,CmfdSolve,CriticalBoron,CrossSectionModel implemented
class ControlRods partial
class XenonSamarium implemented
```

| Node | Meaning | Terms | Status |
| --- | --- | --- | --- |
| `CrossSectionModel` | The cross sections of every node at its state: multilinear interpolation in the library table, rodded mixing and the xenon and samarium absorption. A state outside the table is clamped and counted. The node states are the stated ones, or in a coupled steady state those of the last coupled pass, whose clamps are counted whether or not the input allows clamps (added 2026-12-06). | cross section, multilinear interpolation, table clamp, node state | implemented |
| `NeighbourCorrection` | The change of an assembly's cross sections because it stands among unlike neighbours: with its own net leakage, and with a flux that rises towards absorbers on one side. The library data hold for an assembly among its like. | neighbour correction | implemented |
| `ControlRods` | Rod banks inside the core: where the tips are, how a partly rodded node is homogenized, and the correction that removes rod cusping. | rod bank, rodded fraction, rod cusping | partial |
| `CmfdSolve` | The global coarse-mesh finite-difference problem over all nodes, made exact by the coupling corrections from the nodal kernels, and the linear solver of its inner iterations. Changed 2026-11-29; was "The global coarse-mesh finite-difference problem over all nodes, made exact by the coupling corrections from the nodal kernels." | CMFD, coupling correction, inner iteration | implemented |
| `NodalKernels` | Two-node problems across every interface that give the accurate face currents, and from them the coupling corrections. | nodal kernel, transverse leakage, coupling correction | implemented |
| `EigenvalueSolve` | The steady-state eigenvalue and fundamental-mode flux, by shifted inverse iteration on the coarse-mesh system, with nodal updates of the coupling corrections between outer iterations when a nodal kernel is chosen; in a coupled steady state, with every kernel, a coupled pass at each nodal-update point; with the critical boron search, with every kernel, a boron step at each nodal-update point. Changed 2026-12-17; was without the boron step. Changed 2026-12-06; was "… when a nodal kernel is chosen." Changed 2026-11-27; was "The steady-state eigenvalue and fundamental-mode flux, by shifted inverse iteration on the coarse-mesh system." | eigenvalue, Wielandt shift, nodal update, coupled pass, boron step | implemented |
| `CriticalBoron` | The search for the uniform boron concentration that makes the core critical: one secant step per nodal-update point, kept in the library's boron range, with or without feedback. Changed 2026-12-17; was without the second clause. | critical boron, boron, boron search range, boron step | implemented |
| `AdjointEdits` | The adjoint flux, the dynamic reactivity split by cause, and the point-kinetics parameters, used as edits and for point-kinetics checks. | adjoint flux, reactivity, point kinetics | implemented |
| `XenonSamarium` | Iodine, xenon, promethium and samarium densities per node: equilibrium and their exact change over a time step. | xenon, samarium | implemented |
| `Kinetics` | Time-dependent neutronics: the theta method with exponential transform and second-order precursor integration, turning each time step into a fixed-source problem. | theta method, exponential transform, delayed-neutron precursor | implemented |
| `DecayHeat` | Heat released by fission products after fission, carried as decay-heat groups with the power linear over a step. | decay heat, decay-heat group | implemented |
| `PinPower` | The power of each pin, reconstructed from the nodal solution and the form functions. | pin power, form function | planned |

#### L3 · Coarse-mesh solve (`CmfdSolve`)
```mermaid
flowchart LR
classDef implemented fill:#c8e6c9,stroke:#2e7d32,color:#1b5e20
classDef partial fill:#fff3b0,stroke:#b58900,color:#5c4400
classDef planned stroke-dasharray:6 4
classDef external fill:#eeeeee,stroke:#9e9e9e,stroke-dasharray:1 3,color:#616161
CmfdCouplings["Face couplings"] -->|"D̃, D̂ per face and group"| CmfdAssembly["Matrix assembly"]
CmfdAssembly -->|"migration and production matrices, mesh structure"| InnerIteration["Inner iteration"]
CmfdAssembly -->|"shifted matrix, mesh structure"| Bilu3d["BILU3D preconditioner"]
Bilu3d -->|preconditioner solves| InnerIteration
class CmfdCouplings,CmfdAssembly,InnerIteration,Bilu3d implemented
```

| Node | Meaning | Terms | Status |
| --- | --- | --- | --- |
| `CmfdCouplings` | The finite-difference coupling of every node face and group, from the diffusion coefficients and widths or from the boundary condition of a face without neighbour, and the coupling correction held beside it; the face current they give. The boundary condition may be the library albedo of the node itself (added 2026-12-25). | CMFD, coupling correction, boundary condition, library albedo | implemented |
| `CmfdAssembly` | The migration and production matrices of the coarse-mesh equations, two unknowns per node with the groups adjacent, assembled row by row in parallel, together with the mesh structure the preconditioner sweeps: planes, rows, and the node across each face. | CMFD, work block | implemented |
| `InnerIteration` | BiCGSTAB from the last flux, stopped when its residual has fallen by the set factor or after the set number of iterations; its inner products are deterministic reductions and its matrix products run in parallel. | inner iteration, BiCGSTAB, deterministic reduction | implemented |
| `Bilu3d` | The preconditioner of the inner iteration: an incomplete LU factorization of each axial plane whose 2×2 blocks couple the two groups exactly, the planes factorized in parallel, joined by block Gauss–Seidel sweeps between the planes in axial order. | BILU3D preconditioner | implemented |

#### L3 rule · Eigenvalue solve (`EigenvalueSolve`)
```mermaid
flowchart TD
classDef implemented fill:#c8e6c9,stroke:#2e7d32,color:#1b5e20
classDef partial fill:#fff3b0,stroke:#b58900,color:#5c4400
classDef planned stroke-dasharray:6 4
classDef external fill:#eeeeee,stroke:#9e9e9e,stroke-dasharray:1 3,color:#616161
EsStart["Start from a flat flux, k = 1 and zero coupling corrections"] --> EsShift["Shift the eigenvalue estimate"]
EsShift --> EsInner["Solve the shifted system"]
EsInner --> EsUpdate["Update the eigenvalue and the fission source"]
EsUpdate --> EsBracket["Narrow the eigenvalue bracket"]
EsBracket --> EsConverged{"All changes below tolerance?"}
EsInner -->|"source still not positive"| EsFinish
EsUpdate -->|"eigenvalue not positive"| EsFinish
EsConverged -->|"yes, finite differences without feedback or search, or just after a nodal update whose coupled pass met the field test and whose boron step passed"| EsFinish["Scale to the core power and record the convergence state"]
EsConverged -->|"yes, otherwise"| EsNodalUpdate["Update the coupling corrections"]
EsConverged -->|no| EsNodalDue{"Nodal update due?"}
EsNodalDue -->|yes| EsNodalUpdate
EsNodalDue -->|no| EsLimit{"Outer iteration limit reached?"}
EsNodalUpdate -->|"critical boron beyond the range end"| EsFinish
EsNodalUpdate --> EsLimit
EsLimit -->|no| EsShift
EsLimit -->|yes| EsFinish
EsFinish --> EsModeCheck["Check the flux is the fundamental mode"]
class EsStart,EsShift,EsLimit,EsInner,EsUpdate,EsModeCheck,EsFinish,EsBracket implemented
class EsConverged,EsNodalUpdate,EsNodalDue implemented
```

| Node | Meaning | Terms | Status |
| --- | --- | --- | --- |
| `EsStart` | Every node starts with flux 1 in both groups and the eigenvalue estimate 1; every coupling correction starts at zero. Changed 2026-11-27; was "Every node starts with flux 1 in both groups and the eigenvalue estimate 1." | eigenvalue, coupling correction | implemented |
| `EsShift` | The shifted eigenvalue by the Wielandt shift rule. Safeguarded: the upper end of the eigenvalue bracket, or the current estimate if higher, plus the shift input; none (the plain power iteration) when the bracket is undefined, as on the first outer iteration of the solve; after a nodal update, the bracket taken on the rebuilt matrix. PARCS's rule: the current estimate plus the shift input. The coarse-mesh matrix is shifted by the fission term divided by it. Changed 2026-12-01; was "… Safeguarded: none (the plain power iteration) on the first outer iteration after the matrix changed, otherwise the upper end of the eigenvalue bracket, or the current estimate if higher, plus the shift input. …". Changed 2026-11-30; was "The shifted eigenvalue is the current estimate plus the Wielandt shift; the coarse-mesh matrix is shifted by the fission term divided by it." | Wielandt shift, safeguarded Wielandt shift, Wielandt shift rule, CMFD | implemented |
| `EsInner` | The shifted system, with the fission source scaled by the difference of the inverse eigenvalues on the right, is solved by inner iterations from the last flux; under the safeguarded rule a new fission source not positive at every fissile node gets the positivity continuation, first an unshifted redo of the outer iteration, and one still not positive ends the solve as not converged. Changed 2026-11-30; was without the positivity continuation, then without the unshifted redo. | inner iteration, fission source, positivity continuation | implemented |
| `EsUpdate` | The new fission source gives the new eigenvalue through the Rayleigh-quotient form of the shifted iteration; the flux is not rescaled. A new eigenvalue that is not positive and finite ends the solve as not converged, keeping the eigenvalue and flux of the iteration before (the eigenvalue stop). Changed 2026-12-01 (PostM1.10-x1); was without the stop, which the engine met as an abort. | outer iteration, eigenvalue, fission source, eigenvalue stop | implemented |
| `EsBracket` | After each outer iteration, the eigenvalue bracket at the new flux: the fission rate over the migration-matrix product at each fissile row, corrected with the bound vector for what the inner solve left unsolved; after each nodal update it is taken anew on the rebuilt matrix at the current flux, with its bound vector found anew. Proven when the safeguarded rule is chosen and the coarse-mesh matrix has a bound vector; otherwise the node estimates (right after a nodal update, the uncorrected ratios on the rebuilt matrix), an estimate only. After a coupled pass or a boron step the fission source is taken anew with the new cross sections, the fissile nodes unchanged (added 2026-12-06; the boron step added 2026-12-17). Changed 2026-12-01; was "…; it restarts at the start and after each nodal update, where the bound vector is found anew. … otherwise the node estimates, an estimate only." Changed 2026-11-30; was "The eigenvalue estimate at each fissile node from the old and new fission sources; the smallest and largest narrow the running eigenvalue bracket, which restarts at the start and after each nodal update. Proven when the safeguarded rule is chosen and the coarse-mesh matrix passed the M-matrix test." | eigenvalue bracket, bound vector, M-matrix, boron step | implemented |
| `EsConverged` | Asks whether the change of the eigenvalue and the root-mean-square and largest changes of the fission source over fissile nodes are below their tolerances. With a nodal kernel the answer ends the solve only on the outer iteration just after a nodal update; otherwise it triggers one. In a coupled steady state, with every kernel, it ends the solve only on the outer iteration just after a coupled pass that met the field test; with the critical boron search, with every kernel, only just after a nodal-update point whose boron step passed the boron test; otherwise it triggers another update. Changed 2026-12-17; was without the boron test. Changed 2026-12-06; was without the coupled steady state. Changed 2026-11-27; was the question alone, which ended every solve. | tolerance, convergence state, nodal update, field test, boron test | implemented |
| `EsNodalDue` | Asks whether a nodal kernel is chosen, a coupled steady state is solved or the critical boron search is on, and the nodal update period of outer iterations has passed since the start or the last nodal-update point. Changed 2026-12-17; was without the critical boron search. Changed 2026-12-06; was "Asks whether a nodal kernel is chosen and the nodal update period of outer iterations has passed since the start or the last nodal update." | nodal update, outer iteration, nodal-update point | implemented |
| `EsNodalUpdate` | New coupling corrections from the nodal kernels at the current fluxes and eigenvalue, under-relaxed, with the skipped face updates and the faces that lose diagonal dominance counted; the coarse-mesh matrix is reassembled. In a coupled steady state the same point runs a coupled pass, the new coupling corrections only with a nodal kernel; a thermal-hydraulic failure in the pass ends the solve. With the critical boron search the point runs a boron step, after the coupled pass when there is one; the range-end stop ends the solve. Changed 2026-12-17; was without the boron step. Changed 2026-12-06; was without the coupled pass. | nodal update, coupling correction, skipped face update, dominance-loss face, coupled pass, thermal-hydraulic failure, boron step, range-end stop | implemented |
| `EsLimit` | Asks whether the outer iteration limit of the solver options is reached; a result at the limit is reported as not converged. Reached also after a nodal update. | outer iteration, exit status | implemented |
| `EsFinish` | The flux is scaled so that the node powers sum to the core power, the residual is evaluated, and the iteration counts, final changes and residual are recorded. | node power, residual, convergence state | implemented |
| `EsModeCheck` | Counts the flux entries in the domain that are not positive; any makes the result invalid, as not the fundamental mode on an M-matrix, otherwise with a reason naming the coupling corrections. | fundamental-mode check, higher harmonic, M-matrix | implemented |

#### L3 rule · Critical boron (`CriticalBoron`)
```mermaid
flowchart TD
classDef implemented fill:#c8e6c9,stroke:#2e7d32,color:#1b5e20
classDef partial fill:#fff3b0,stroke:#b58900,color:#5c4400
classDef planned stroke-dasharray:6 4
classDef external fill:#eeeeee,stroke:#9e9e9e,stroke-dasharray:1 3,color:#616161
CbRange["Search range from the boron axes of the bound composition sets"] --> CbStart["Start at the stated boron, inside the range"]
CbStart --> CbSlope["At each nodal-update point: slope from the secant of the two latest boron and eigenvalue pairs, else the worth estimate"]
CbSlope --> CbLimit["Step to the target eigenvalue, limited by the boron step limit"]
CbLimit --> CbClamp["Clamp the new boron into the range"]
CbClamp --> CbRangeEnd{"Already at a range end, the step beyond it, the tests held?"}
CbRangeEnd -->|yes| CbStop["Stop not converged at the range end"]
CbRangeEnd -->|no| CbTest{"Boron test: eigenvalue at the target, boron change small, no clamp?"}
CbTest -->|"passed or not, recorded"| CbApply["New boron at every node; cross sections at the new node states; reassemble"]
CbApply --> CbSlope
class CbRange,CbStart,CbSlope,CbLimit,CbClamp,CbRangeEnd,CbStop,CbTest,CbApply implemented
```

| Node | Meaning | Terms | Status |
| --- | --- | --- | --- |
| `CbRange` | The boron search range: from the largest first point to the smallest last point of the boron axes of the composition sets the input compositions bind; a set without a boron axis does not restrict it; no axis, or an empty range, rejects the problem. | boron search range | implemented |
| `CbStart` | The search starts at the stated boron, which must lie in the range whether or not the input allows table clamps. | boron search range | implemented |
| `CbSlope` | The slope of the eigenvalue in boron: the secant of the two latest pairs of boron in effect and eigenvalue, when it is finite and negative; otherwise, and at the first step, minus the boron worth estimate. | boron worth estimate, boron step | implemented |
| `CbLimit` | The boron change that brings the eigenvalue to the target eigenvalue along that slope, its size limited by the boron step limit. | target eigenvalue, boron step limit | implemented |
| `CbClamp` | The new boron is clamped into the search range, so the tables never clamp the boron. | boron search range | implemented |
| `CbRangeEnd` | Asks whether the boron in effect is a range end, the unclamped step points beyond that same end and the eigenvalue tests held at this point, with the field test of the coupled pass when there is one. | range-end stop | implemented |
| `CbStop` | The critical boron lies outside the library's boron range: the solve stops not converged at the range end, and the output names it. | range-end stop, exit status | implemented |
| `CbTest` | Asks whether the eigenvalue is within the eigenvalue tolerance of the target, the boron change within the boron tolerance, and the clamp did not act; the answer goes to the convergence test of the eigenvalue solve. | boron test, boron tolerance | implemented |
| `CbApply` | Every node takes the new boron, with feedback as the inlet boron, without feedback in the stated node states; the cross sections and finite-difference couplings are taken at the new states with the coupling corrections kept, the system reassembled, and the step joins the search history. | search history, node state | implemented |

#### L3 rule · Xenon and samarium (`XenonSamarium`)
```mermaid
flowchart TD
classDef implemented fill:#c8e6c9,stroke:#2e7d32,color:#1b5e20
classDef partial fill:#fff3b0,stroke:#b58900,color:#5c4400
classDef planned stroke-dasharray:6 4
classDef external fill:#eeeeee,stroke:#9e9e9e,stroke-dasharray:1 3,color:#616161
XsOption{"Poison option?"} -->|none| XsNone["No poison data and no poison absorption"]
XsOption -->|"input densities"| XsInput["Stated xenon and samarium densities at every node, held fixed"]
XsOption -->|"equilibrium, densities from zero"| XsData["Poison data at each node's state, mixed in rodded nodes"]
XsInput --> XsData
XsData --> XsAbsorption["Add the poison absorption to the absorption cross sections"]
XsAbsorption -->|"equilibrium, at each nodal-update point"| XsFlux["The flux scaled to the core power"]
XsFlux --> XsFissile{"Node has fission?"}
XsFissile -->|no| XsZero["Zero densities"]
XsFissile -->|yes| XsDefined{"Flux positive and samarium absorbing?"}
XsDefined -->|no| XsKeep["Keep the previous densities; count a skipped poison node"]
XsDefined -->|yes| XsEquilibrium["Equilibrium iodine, xenon, promethium and samarium densities"]
XsZero --> XsData
XsKeep --> XsData
XsEquilibrium --> XsData
XsAbsorption -->|"in a transient"| XsStep["Exact change of the densities over a time step"]
class XsOption,XsNone,XsInput,XsData,XsAbsorption,XsFlux,XsFissile,XsZero,XsDefined,XsKeep,XsEquilibrium implemented
class XsStep implemented
```

| Node | Meaning | Terms | Status |
| --- | --- | --- | --- |
| `XsOption` | Asks which poison option the settings choose: none, equilibrium or input densities. | poison option | implemented |
| `XsNone` | Without poisons the nodes carry no poison data and the absorption is the library's; the results are those of a run made before the option existed, bit for bit. | poison option | implemented |
| `XsInput` | The input densities of xenon and samarium, one per node or one for all, are applied from the start and never updated. | input densities, poison density | implemented |
| `XsData` | The poison data of every node at its node state: the microscopic absorption of xenon and samarium per group and the fission yields, interpolated like every cross section and mixed in a partly rodded node, the yields with the thermal flux weights; the decay constants are the library's. | poison data, node-effective cross section, flux weight | implemented |
| `XsAbsorption` | Each node's absorption cross section of each group gains the microscopic absorption times the density of xenon and of samarium, before the removal cross section is formed. | poison density, cross section | implemented |
| `XsFlux` | At each nodal-update point the poison update takes the flux of the current outer iteration scaled to the core power, and the fission and poison data of the cross sections it was computed with. | poison update, nodal-update point | implemented |
| `XsFissile` | Asks whether the node has fission, that is a fission cross section above zero in either group. | poison update | implemented |
| `XsZero` | A node without fission, a reflector, carries zero densities: nothing produces iodine or promethium there. | poison density | implemented |
| `XsDefined` | Asks whether both group fluxes are positive and finite and samarium absorbs at the node, so that the equilibrium is defined. | skipped poison node | implemented |
| `XsKeep` | Where the equilibrium is undefined the node keeps its densities and is counted; the eigenvalue solve ends converged only just after an update with no such node. | skipped poison node | implemented |
| `XsEquilibrium` | The densities at which production equals loss at that flux; the largest relative change of the xenon density is recorded, not tested. | equilibrium xenon and samarium, xenon density change | implemented |
| `XsStep` | The exact change of the four densities over a time step with the fission rate and absorption held at the values the step's weighting gives its two ends (2026-12-29; was: always the middle). | xenon, samarium, time step | implemented |

#### L3 · Control rods (`ControlRods`)
```mermaid
flowchart LR
classDef implemented fill:#c8e6c9,stroke:#2e7d32,color:#1b5e20
classDef partial fill:#fff3b0,stroke:#b58900,color:#5c4400
classDef planned stroke-dasharray:6 4
classDef external fill:#eeeeee,stroke:#9e9e9e,stroke-dasharray:1 3,color:#616161
RodBanks["Rod banks"] -->|tip positions, absorber zones| RoddedMixing["Rodded mixing"]
RodBanks -->|tip positions| CuspingCorrection["Cusping correction"]
CuspingCorrection -->|flux weights| RoddedMixing
class CuspingCorrection partial
class RodBanks,RoddedMixing implemented
```

| Node | Meaning | Terms | Status |
| --- | --- | --- | --- |
| `RodBanks` | Banks of rods moving in steps, each rod a stack of absorber zones, giving the rodded fraction of every node. | rod bank, rodded fraction | implemented |
| `RoddedMixing` | Cross sections of a partly rodded node as a mix of its rodded and unrodded compositions, weighted by volume and by the axial flux in each part, which the cusping correction finds or the input gives. | rodded fraction, flux weight | implemented |
| `CuspingCorrection` | The three-node axial problem around a tip, on a fine mesh, that gives the flux weights and the face currents of a partly rodded node. Changed 2027-01-02: the kernel form is not needed. | rod cusping, three-node problem, tip shape, cusping correction | partial |

#### L3 · Nodal kernels (`NodalKernels`)
```mermaid
flowchart LR
classDef implemented fill:#c8e6c9,stroke:#2e7d32,color:#1b5e20
classDef partial fill:#fff3b0,stroke:#b58900,color:#5c4400
classDef planned stroke-dasharray:6 4
classDef external fill:#eeeeee,stroke:#9e9e9e,stroke-dasharray:1 3,color:#616161
TransverseLeakage["Transverse leakage"] -->|leakage shapes| AnmKernel["Analytic nodal kernel"]
TransverseLeakage -->|leakage shapes| NemKernel["Expansion kernel"]
KernelSwitch["Kernel switch"] -.->|chooses per node| AnmKernel
KernelSwitch -.->|chooses per node| NemKernel
AnmKernel -->|node response| InterfaceSolve["Interface solve"]
NemKernel -->|node response| InterfaceSolve
DiscontinuityFactors["Discontinuity factors"] -->|flux jump| InterfaceSolve
class TransverseLeakage,AnmKernel,NemKernel,KernelSwitch,DiscontinuityFactors,InterfaceSolve implemented
```

| Node | Meaning | Terms | Status |
| --- | --- | --- | --- |
| `TransverseLeakage` | The leakage in the two directions a one-dimensional problem leaves out, approximated by a quadratic over three neighbouring nodes, a missing neighbour standing in at the core edge; the flat shape is selectable for comparison. Changed 2026-11-28; was "The leakage in the two directions a one-dimensional problem leaves out, approximated by a quadratic over three neighbouring nodes." | transverse leakage, quadratic transverse leakage, flat transverse leakage, missing neighbour | implemented |
| `AnmKernel` | The analytic nodal method: the exact solution of the two-group one-dimensional equation inside a node. | analytic nodal method, node response | implemented |
| `NemKernel` | The nodal expansion method: a fourth-order polynomial flux with weighted-residual moments. | nodal expansion method, node response | implemented |
| `KernelSwitch` | The rule that uses the expansion method in nodes too close to critical for the analytic kernel to be well conditioned; a node that enters it for the third time in one solve keeps it, so that the choice settles (2026-12-28; before, it could change without end). | kernel switch, analytic nodal method | implemented |
| `DiscontinuityFactors` | Factors that let the homogeneous flux jump at an interface so that the nodal model keeps the heterogeneous reaction rates and leakage: one per group for an assembly, a factor matrix for a reflector face (added 2026-12-26). | discontinuity factor, factor matrix | implemented |
| `InterfaceSolve` | Flux and current continuity at an interface, or the boundary condition at a face without neighbour, solved for the face current and turned into the coupling correction. Changed 2026-11-27; was "Flux and current continuity at an interface, solved for the face current and turned into the coupling correction." | coupling correction, node response | implemented |

#### L3 · Kinetics (`Kinetics`)
```mermaid
flowchart LR
classDef implemented fill:#c8e6c9,stroke:#2e7d32,color:#1b5e20
classDef partial fill:#fff3b0,stroke:#b58900,color:#5c4400
classDef planned stroke-dasharray:6 4
classDef external fill:#eeeeee,stroke:#9e9e9e,stroke-dasharray:1 3,color:#616161
ExponentialTransform["Exponential transform"] -->|inverse period| ThetaMethod["Theta method"]
PrecursorIntegration["Precursor integration"] -->|delayed source| TransientFixedSource["Transient fixed-source problem"]
ThetaMethod -->|time-discretized terms| TransientFixedSource
NodalUpdateTest["Nodal update test"] -.->|requests kernel updates| TransientFixedSource
class NodalUpdateTest implemented
class PrecursorIntegration,ExponentialTransform,ThetaMethod implemented
class TransientFixedSource implemented
```

| Node | Meaning | Terms | Status |
| --- | --- | --- | --- |
| `ThetaMethod` | Time differencing of the flux equation that weights the two ends of a step by theta; one half for second order, one on steps with a discontinuity. | theta method, time step | implemented |
| `ExponentialTransform` | Factoring out an exponential with the current inverse period so that the theta method differences only the slowly varying part. | exponential transform, inverse period | implemented |
| `PrecursorIntegration` | Exact integration of the eight precursor groups over a step with the fission source quadratic in time. | delayed-neutron precursor | implemented |
| `TransientFixedSource` | The coarse-mesh problem a time step reduces to, with the transient terms in the removal and the source. | transient fixed-source problem, CMFD | implemented |
| `NodalUpdateTest` | The test that decides when the coupling corrections must be recomputed inside a step: when a removal cross section has moved by the nodal update threshold since the last time. | coupling correction, nodal update, nodal update threshold | implemented |

#### L3 · Adjoint and reactivity edits (`AdjointEdits`)
```mermaid
flowchart LR
classDef implemented fill:#c8e6c9,stroke:#2e7d32,color:#1b5e20
classDef partial fill:#fff3b0,stroke:#b58900,color:#5c4400
classDef planned stroke-dasharray:6 4
classDef external fill:#eeeeee,stroke:#9e9e9e,stroke-dasharray:1 3,color:#616161
AdjointFlux["Adjoint flux"] -->|importance weights| DynamicReactivity["Dynamic reactivity"]
AdjointFlux -->|importance weights| PointKineticsParameters["Point-kinetics parameters"]
class AdjointFlux implemented
class DynamicReactivity,PointKineticsParameters implemented
```

| Node | Meaning | Terms | Status |
| --- | --- | --- | --- |
| `AdjointFlux` | The solution of the transposed coarse-mesh eigenvalue problem of the final forward iteration, coupling corrections frozen and node volumes weighted once, by the same shifted inverse iteration; normalized so that its fast-group mean weighted by the forward fission source is one; its eigenvalue differs from the forward one only by iteration error. | adjoint flux, CMFD, coupling correction, adjoint normalization, eigenvalue difference | implemented |
| `DynamicReactivity` | The adjoint-weighted reactivity of a changed state, split by cause, with the unexplained remainder that checks the split. | reactivity, adjoint flux | implemented |
| `PointKineticsParameters` | The adjoint-weighted delayed-neutron fractions and generation time of the whole core, used as edits and to check the kinetics against point kinetics. | point kinetics, delayed-neutron precursor, adjoint flux | implemented |

### L2 · Core thermal-hydraulics (`CoreThermalHydraulics`)
```mermaid
flowchart LR
classDef implemented fill:#c8e6c9,stroke:#2e7d32,color:#1b5e20
classDef partial fill:#fff3b0,stroke:#b58900,color:#5c4400
classDef planned stroke-dasharray:6 4
classDef external fill:#eeeeee,stroke:#9e9e9e,stroke-dasharray:1 3,color:#616161
FuelRod["Fuel rod"] -->|wall heat| CoolantChannel["Coolant channel"]
CoolantChannel -->|coolant temperature| FuelRod
FlowDistribution["Flow distribution"] -->|channel inlet flows| CoolantChannel
CrossFlow["Cross flow"] -->|lateral flows| CoolantChannel
WaterProperties["Water properties"] -->|properties| CoolantChannel
Closures["Closure correlations"] -->|heat transfer, friction, slip| CoolantChannel
Closures -->|heat transfer coefficient| FuelRod
CoolantChannel -->|mass flux| BoronTransport["Boron transport"]
class CrossFlow planned
class BoronTransport implemented
class WaterProperties implemented
class Closures implemented
class FlowDistribution implemented
class CoolantChannel implemented
class FuelRod implemented
```

| Node | Meaning | Terms | Status |
| --- | --- | --- | --- |
| `FuelRod` | Radial heat conduction through fuel, gap and cladding of the average pin of a node, steady and transient, giving the Doppler temperature. | fuel rod, gap conductance, Doppler temperature | implemented |
| `CoolantChannel` | One flow channel per assembly solving mass, energy and momentum on the neutronic axial mesh, with the drift-flux model for two-phase states. | coolant channel, drift-flux model, enthalpy | implemented |
| `FlowDistribution` | Division of the core flow among the channels so that every channel has the same pressure drop. | flow distribution, pressure drop | implemented |
| `CrossFlow` | Optional lateral flow between neighbouring assemblies. | cross flow | planned |
| `WaterProperties` | Water and steam properties from IAPWS-IF97. | IAPWS-IF97 | implemented |
| `Closures` | The empirical relations the balances need: wall heat transfer, friction and form losses, drift-flux parameters and the departure-from-nucleate-boiling monitor. | closure correlation | implemented |
| `BoronTransport` | Boron carried with the coolant through the channels, so that a change of inlet boron reaches each node after its transit time. The loop and the pressurizer carry it in the same way. | boron transport, boron | implemented |

#### L3 · Fuel rod (`FuelRod`)
```mermaid
flowchart LR
classDef implemented fill:#c8e6c9,stroke:#2e7d32,color:#1b5e20
classDef partial fill:#fff3b0,stroke:#b58900,color:#5c4400
classDef planned stroke-dasharray:6 4
classDef external fill:#eeeeee,stroke:#9e9e9e,stroke-dasharray:1 3,color:#616161
RodMesh["Radial mesh"] -->|"ring areas, node radii"| SteadyConduction["Steady conduction"]
PelletHeatSource["Pellet heat source"] -->|pellet linear power| SteadyConduction
FuelMaterialProperties["Fuel and cladding properties"] -->|ring conductivities| SteadyConduction
GapConductance["Gap conductance"] -->|gap conductance| SteadyConduction
SteadyConduction -->|"cladding inner temperature, gap heat"| GapConductance
SteadyConduction -->|"ring temperatures, conductances"| RodTemperatures["Rod temperatures"]
RodTransient["Rod transient"] -.->|replaces the steady solve| SteadyConduction
class RodMesh,PelletHeatSource,FuelMaterialProperties,GapConductance,SteadyConduction,RodTemperatures implemented
class RodTransient implemented
```

| Node | Meaning | Terms | Status |
| --- | --- | --- | --- |
| `RodMesh` | The pellet and the cladding each divided into rings of equal area, with a temperature node at the mid-area radius of every ring; pellet, gap and cladding radii and the ring counts are inputs. | equal-area ring, fuel rod | implemented |
| `PelletHeatSource` | The thermal power of a node split into the direct heat that goes to the coolant and the linear power of each fuel rod, spread uniformly over the pellet. | pellet linear power, direct heating fraction | implemented |
| `FuelMaterialProperties` | The conductivity of UO₂, lowered by the pellet porosity, and of Zircaloy as functions of temperature, or constants; a temperature outside a correlation's range is held at the bound and counted. | porosity, theoretical density, property clamp | implemented |
| `GapConductance` | The heat transfer coefficient across the pellet–cladding gap: a constant, or the gas-gap model from the gas mixture, the gap width and the two surface temperatures, found in every iterate as the gas-gap root. (2026-12-06; before: without the last clause, the gas-gap model at the surface temperatures of the previous iterate.) | gap conductance, gas-gap model, gas-gap root | implemented |
| `SteadyConduction` | The steady heat balance of every ring, solved with the conductivities of the previous temperatures and the gap conductance of the current iterate, and repeated until the ring temperatures stop changing. (2026-12-06; before: "solved with the conductivities and the gap conductance of the previous temperatures".) | property iteration, fuel rod | implemented |
| `RodTemperatures` | The temperatures the rest of the engine reads: centreline, pellet surface, pellet average, cladding surfaces and the Doppler temperature, with the heat crossing the gap and the wall, from the last solve. | Doppler temperature, Doppler weight | implemented |
| `RodTransient` | The time-dependent rod: ring heat capacities and the conduction solved implicitly in every time step. | fuel rod, time step | implemented |

#### L3 · Coolant channel (`CoolantChannel`)
```mermaid
flowchart LR
classDef implemented fill:#c8e6c9,stroke:#2e7d32,color:#1b5e20
classDef partial fill:#fff3b0,stroke:#b58900,color:#5c4400
classDef planned stroke-dasharray:6 4
classDef external fill:#eeeeee,stroke:#9e9e9e,stroke-dasharray:1 3,color:#616161
ChannelGeometry["Channel geometry"] -->|"flow area, heated perimeter"| EnthalpyMarch["Enthalpy march"]
ChannelGeometry -->|"hydraulic diameter, loss coefficients"| PressureSweep["Pressure sweep"]
EnthalpyMarch -->|edge enthalpies| NodeCoolantState["Node coolant state"]
PressureSweep -->|cell pressures| NodeCoolantState
NodeCoolantState -->|"density, viscosity"| PressureSweep
EquilibriumTwoPhase["Equilibrium two-phase state"] -->|saturated mixture| NodeCoolantState
ChannelTransient["Channel transient"] -.->|replaces the steady march| EnthalpyMarch
class ChannelGeometry,EnthalpyMarch,PressureSweep,EquilibriumTwoPhase,NodeCoolantState implemented
class ChannelTransient implemented
```

| Node | Meaning | Terms | Status |
| --- | --- | --- | --- |
| `ChannelGeometry` | Flow area, wetted and heated perimeter and hydraulic diameter of an assembly's channel from its pitch, rod and tube radii and counts; the axial cells, and the spacer grids placed in the cells that hold them. | coolant channel, hydraulic diameter, form loss | implemented |
| `EnthalpyMarch` | The steady energy balance marched upward from the inlet enthalpy, cell by cell, with the heat each cell receives from the wall and directly. | enthalpy march, enthalpy | implemented |
| `PressureSweep` | The steady momentum balance integrated downward from the outlet pressure: acceleration, gravity, friction and form loss of every cell, and the inlet and outlet losses, repeated until the pressures stop changing. | pressure sweep, pressure drop | implemented |
| `NodeCoolantState` | The coolant state a node receives, taken at the mean of its cell's inlet and outlet enthalpy, with its temperature, density, the wall temperature and the boiling regime at the wall. The same temperature and density are taken at any pressure and enthalpy for the coolant next to a reflector node (added 2026-12-06). | node coolant state, moderator density, onset of nucleate boiling | implemented |
| `EquilibriumTwoPhase` | The saturated mixture of a cell whose bulk enthalpy lies between the saturated liquid and vapour: quality, homogeneous density and void; a cell beyond saturated vapour stops the solve. | homogeneous equilibrium model, saturation | implemented |
| `ChannelTransient` | The time-dependent channel: donor-cell energy and mass balances solved implicitly in every time step, and the channel pressure drop with the inertia of the flow. | coolant channel, time step | implemented |

#### L3 · Water properties (`WaterProperties`)
```mermaid
flowchart LR
classDef implemented fill:#c8e6c9,stroke:#2e7d32,color:#1b5e20
classDef partial fill:#fff3b0,stroke:#b58900,color:#5c4400
classDef planned stroke-dasharray:6 4
classDef external fill:#eeeeee,stroke:#9e9e9e,stroke-dasharray:1 3,color:#616161
PropertyEnvelope["Property envelope"] -->|"(p, T): phase"| LiquidVapourEquations["Liquid and vapour equations"]
PropertyEnvelope -->|"(p, h)"| BackwardTemperature["Temperature from enthalpy"]
BackwardTemperature -->|"h(p, T), c_p"| LiquidVapourEquations
PropertyEnvelope -->|"p or T"| SaturationLine["Saturation line"]
SaturationLine -->|"T_sat"| LiquidVapourEquations
LiquidVapourEquations -->|"ρ, c_p, c_v, (∂ρ/∂p)_T"| TransportProperties["Transport properties"]
class PropertyEnvelope,LiquidVapourEquations,BackwardTemperature,SaturationLine,TransportProperties implemented
```

| Node | Meaning | Terms | Status |
| --- | --- | --- | --- |
| `PropertyEnvelope` | The states the engine accepts, the choice of liquid or vapour, and the error that names a refused state. | water property envelope | implemented |
| `LiquidVapourEquations` | The basic IAPWS-IF97 equations of liquid (region 1) and vapour (region 2): every thermodynamic property from pressure and temperature. | IAPWS-IF97, enthalpy | implemented |
| `BackwardTemperature` | Temperature from pressure and enthalpy: the backward equation of the phase's region, then Newton steps on its enthalpy until the residual is at round-off. | backward equation | implemented |
| `SaturationLine` | Saturation pressure from temperature and saturation temperature from pressure (IAPWS-IF97 region 4), with the saturated liquid and vapour states at a pressure. | saturation | implemented |
| `TransportProperties` | Viscosity and thermal conductivity of a liquid or vapour state, in their industrial form, the thermal conductivity with its critical enhancement. | transport property, critical enhancement | implemented |

#### L3 · Closure correlations (`Closures`)
```mermaid
flowchart LR
classDef implemented fill:#c8e6c9,stroke:#2e7d32,color:#1b5e20
classDef partial fill:#fff3b0,stroke:#b58900,color:#5c4400
classDef planned stroke-dasharray:6 4
classDef external fill:#eeeeee,stroke:#9e9e9e,stroke-dasharray:1 3,color:#616161
WallHeatTransfer["Wall heat transfer"]
WallFriction["Friction and form losses"]
DriftFluxParameters["Drift-flux parameters"]
DnbMonitor["DNB monitor"]
WallHeatTransfer -->|wall heat flux| DnbMonitor
class DriftFluxParameters,DnbMonitor planned
class WallFriction implemented
class WallHeatTransfer implemented
```

| Node | Meaning | Terms | Status |
| --- | --- | --- | --- |
| `WallHeatTransfer` | The heat transfer coefficient between cladding and coolant in single-phase and subcooled boiling flow, in slow flow that of a rod bundle. Changed 2027-01-02: slow flow added. | heat transfer coefficient, onset of nucleate boiling, out-of-range count | implemented |
| `WallFriction` | Wall friction and the form losses of grids and nozzles. | pressure drop, form loss, out-of-range count | implemented |
| `DriftFluxParameters` | The distribution parameter and drift velocity of the drift-flux model; no slip until a correlation valid at PWR pressure is chosen. | drift-flux model | planned |
| `DnbMonitor` | The ratio of critical to actual heat flux, reported as a margin; it does not change the solution. | DNB ratio | planned |

### L2 · Primary loop (`PrimaryLoop`)
What is modelled of each part, from which data, and what is left out: [the plant model](PLANT_MODEL.md).

```mermaid
flowchart LR
classDef implemented fill:#c8e6c9,stroke:#2e7d32,color:#1b5e20
classDef partial fill:#fff3b0,stroke:#b58900,color:#5c4400
classDef planned stroke-dasharray:6 4
classDef external fill:#eeeeee,stroke:#9e9e9e,stroke-dasharray:1 3,color:#616161
Plena["Plena"] -->|mixed core outlet| LoopLegs["Hot and cold legs"]
LoopLegs -->|hot-leg coolant| SteamGenerator["Steam generator"]
SteamGenerator -->|cooled coolant| Pump["Pump"]
Pump -->|loop flow| Plena
PlantParts["Parts"] -->|make up every component| LoopNetwork["Loop network"]
LoopNetwork -->|components and connections| LoopClosure["Loop closure"]
LoopClosure -.->|flows, pressures, enthalpies| Plena
Pressurizer["Pressurizer"] -->|pressure| SystemPressure["System pressure"]
SystemPressure -.->|fixes pressure| LoopClosure
Plena -->|water of each loop| VesselMixing["Vessel mixing"]
AuxiliarySystems["Systems beside the loop"] -->|water, heat, boron| LoopLegs
class PlantParts,LoopNetwork,LoopClosure,SystemPressure implemented
class Plena,LoopLegs,Pump,VesselMixing implemented
class Pressurizer implemented
class AuxiliarySystems implemented
class SteamGenerator implemented
```

| Node | Meaning | Terms | Status |
| --- | --- | --- | --- |
| `Plena` | Lower and upper plenum and the upper head: mixing volumes between the loops and the core channels. Changed 2026-12-29; was without the upper head. | plenum, upper head | implemented |
| `LoopLegs` | Hot and cold legs: pipes that carry energy and boron with a transport delay. | hot leg, cold leg, transport delay | implemented |
| `SteamGenerator` | Primary side of the steam generator: tube cells that give their heat to the secondary side, or without one remove the imposed heat load, shared by conductance against a solved secondary temperature. Changed 2027-01-01; was the heat load alone. | steam generator, heat load, secondary temperature, secondary side | implemented |
| `Pump` | The reactor coolant pump: head and torque from a two-branch homologous curve, and the loop flow that results. | pump, homologous curve, pump speed | implemented |
| `PlantParts` | The few pieces every component is an arrangement of. A user sees components and chooses among their physics; the balances see only parts. Added 2026-12-31 on the Captain's decision. | part, loop component | implemented |
| `LoopNetwork` | What the loop is made of and how it hangs together: loop components, each with its own equations and data, joined by the coolant connections that the plant document lists. The heat connection of a steam generator ends at the heat load and is not listed; it is when a secondary side takes that end. The core is one of the components. Its rules are checked before anything is solved: every end connected, heights that meet, a closed path through the core. Added 2026-12-29 on the Captain's decision. Changed 2026-12-31: components may form several circuits, joined by heat connections that the plant document lists, and a plant may have no core; was one circuit through the core. | loop component, component end, coolant connection, heat connection, loop network, plant document, circuit | implemented |
| `LoopClosure` | Making the loop and the core agree inside each coupled pass: the balances of all components and connections are solved together, for whatever network the input describes. Changed 2026-12-29 on the Captain's decision; was "…: the core inlet enthalpy is iterated until the loop returns the same value." Added 2026-12-30: a cell may hold water and steam in equilibrium, moving together; steam alone stops the run. Since 2026-12-31 all circuits together, with a core or without. | loop closure, network solver, enthalpy, quality, circuit | implemented |
| `SystemPressure` | The pressure of the primary coolant: a result of the pressurizer, or imposed by the input. Changed 2026-12-29 on the Captain's decision; was "The primary pressure, imposed rather than modelled with a pressurizer." Since 2026-12-31 every other circuit has a pressure of its own. | system pressure | implemented |
| `Pressurizer` | The vessel of water and steam that takes up the loop's expansion and holds its pressure with heaters, spray, relief valves and safety valves; their steam goes to a relief tank. It may be full of water, when a little water more or less moves the pressure much. Added 2026-12-29 on the Captain's decision; safety valves and relief tank 2026-12-30; full of water 2027-01-01. | pressurizer, surge flow, surge line, relief valve, safety valve, relief tank, full pressurizer, first steam | implemented |
| `VesselMixing` | How the water of the loops is shared among the assemblies at the core's inlet, and theirs among the hot legs: each loop has a sector as wide as its share of the flow, which widens, narrows and closes with it, and a mixing width blurs the borders, so that each assembly gets its own inlet temperature and boron. Changed 2026-12-30 on the Captain's decision; was "… the vessel in quarters, one per loop, and a mixing fraction …". | sector, mixing plane, mixing width | implemented |
| `AuxiliarySystems` | What is joined to the loop and works on it from the side: charging and letdown, the secondary side, residual heat removal. Added 2026-12-31. | charging flow, residual heat removal, secondary side | implemented |

#### L3 · Parts (`PlantParts`)
```mermaid
flowchart LR
classDef implemented fill:#c8e6c9,stroke:#2e7d32,color:#1b5e20
classDef partial fill:#fff3b0,stroke:#b58900,color:#5c4400
classDef planned stroke-dasharray:6 4
classDef external fill:#eeeeee,stroke:#9e9e9e,stroke-dasharray:1 3,color:#616161
FlowPath["Flow path"] -->|mass, enthalpy, boron| WaterVolume["Water volume"]
WaterVolume -.->|pressure, weight| FlowPath
HeatPath["Heat path"] -->|heat| WaterVolume
MetalHeat["Heat in the metal"] -.->|slows temperature changes| WaterVolume
Controller["Controller"] -.->|opens valves, sets heaters| FlowPath
Controller -.->|sets heat| HeatPath
class WaterVolume,FlowPath,HeatPath implemented
class MetalHeat,Controller implemented
```

| Node | Meaning | Terms | Status |
| --- | --- | --- | --- |
| `WaterVolume` | The water in one space: its mass, energy and boron at one pressure. It may be the water of another system, whose state is given. Added 2026-12-31. | water volume, loop cell, water source | implemented |
| `FlowPath` | The way of the water from one volume to the next: what drives it, weight and pumps, and what holds it back, losses, valves and its own inertia. Added 2026-12-31. | flow path, loop junction, valve | implemented |
| `HeatPath` | Heat that passes between two volumes without water passing, through a given conductance, one that follows the flow, or metal; or heat put into a volume from outside. Added 2026-12-31. | heat path, heat connection | implemented |
| `MetalHeat` | The heat stored in the metal that touches the coolant, which slows every temperature change of the loop. Added 2026-12-29. | heat in the metal, wall | implemented |
| `Controller` | What reads the plant and moves a device by it. Today the heaters, spray and valves of the pressurizer, each a ramp between two set points of the pressure. Added 2026-12-31. | controller | implemented |

#### L3 · Systems beside the loop (`AuxiliarySystems`)
```mermaid
flowchart LR
classDef implemented fill:#c8e6c9,stroke:#2e7d32,color:#1b5e20
classDef partial fill:#fff3b0,stroke:#b58900,color:#5c4400
classDef planned stroke-dasharray:6 4
classDef external fill:#eeeeee,stroke:#9e9e9e,stroke-dasharray:1 3,color:#616161
Charging["Charging"] -->|water, heat, boron| LoopLegs["Hot and cold legs"]
LoopLegs -->|water| Letdown["Letdown"]
Charging -->|part of its flow| AuxiliarySpray["Auxiliary spray"]
ResidualHeatRemoval["Residual heat removal"] -->|cooled water| LoopLegs
SecondarySide["Secondary side"] -->|takes heat, or gives it back| SteamGenerator["Steam generator"]
class Charging,Letdown,AuxiliarySpray implemented
class ResidualHeatRemoval implemented
class SecondarySide implemented
class LoopLegs,SteamGenerator external
```

| Node | Meaning | Terms | Status |
| --- | --- | --- | --- |
| `Charging` | Water that comes into the loop from outside, the charging flow into one cold leg and seal water into the pumps: it carries the boron of the operator and cools the loop a little. Added 2026-12-30. Changed 2027-01-01: the letdown has a node of its own. | charging flow, seal water, charged water, boron | implemented |
| `Letdown` | Water taken out of the loop: as much as comes in, a flow by hand, or what holds a pressure or a water content, up to its largest. Added 2027-01-01; was part of `Charging` and always as much as comes in. | letdown | implemented |
| `AuxiliarySpray` | Charging water led into the pressurizer's steam in the place of the loop, colder than the charging and free of the pumps. Added 2027-01-01. | auxiliary spray | implemented |
| `ResidualHeatRemoval` | Two trains of pump, heat exchanger and valves that move and cool the coolant when the plant is too cold for its steam generators. At the steady state their valves find the opening that holds the temperature, also with every coolant pump at rest. Added 2026-12-31. | residual heat removal, train, coolant pump, still exchange | implemented |
| `SecondarySide` | The boiling water and steam around the tubes of each steam generator, with steam demand, steam dump and feedwater. Added 2026-12-31. | secondary side, steam demand, steam dump, feedwater | implemented |
| `LoopLegs` | Where the water of these systems enters and leaves. | hot leg, cold leg | external |
| `SteamGenerator` | Whose tubes the secondary side surrounds. | steam generator | external |

##### L4 · Secondary side (`SecondarySide`)
```mermaid
flowchart LR
classDef implemented fill:#c8e6c9,stroke:#2e7d32,color:#1b5e20
classDef partial fill:#fff3b0,stroke:#b58900,color:#5c4400
classDef planned stroke-dasharray:6 4
classDef external fill:#eeeeee,stroke:#9e9e9e,stroke-dasharray:1 3,color:#616161
Feedwater["Feedwater"] -->|water| BoilingVolume["Boiling volume"]
BoilingVolume -->|steam| SteamLine["Common line"]
SteamLine -.->|pressure| BoilingVolume
SteamValve["Steam valve"] -->|lets steam off| SteamLine
SteamValve -->|lets steam off| BoilingVolume
SteamGenerator["Steam generator"] -->|heat, either way| BoilingVolume
SteamDemandKnob["Steam demand knob"] -->|asks for steam| SteamLine
SteamDemandKnob -.->|programme| Feedwater
class BoilingVolume,Feedwater,SteamLine,SteamValve implemented
class SteamGenerator,SteamDemandKnob external
```

| Node | Meaning | Terms | Status |
| --- | --- | --- | --- |
| `BoilingVolume` | The water and steam of one steam generator, both saturated: what it holds of mass and energy gives the pressure, and the metal of its shell slows it. Added 2027-01-01. | boiling volume, secondary side, wall | implemented |
| `Feedwater` | The water that comes in for the steam that leaves, more or less of it so that the water content follows its programme, as cold as the load makes it. Added 2027-01-01. | feedwater, water content programme | implemented |
| `SteamLine` | Where the steam of all steam generators meets: one pressure, and the demand shared among those that have it. Added 2027-01-01. | common line, steam demand | implemented |
| `SteamValve` | A device that lets steam off by its pressure or by hand, defined as often as a plant needs: steam dump, relief and safety valves. Added 2027-01-01 on the Captain's decision. | steam valve, steam dump, relief valve, safety valve | implemented |
| `SteamGenerator` | Whose tube cells give the heat. | steam generator | external |
| `SteamDemandKnob` | What the turbine asks for. | steam demand | external |

### L2 · Coupled solution (`Coupling`)
```mermaid
flowchart LR
classDef implemented fill:#c8e6c9,stroke:#2e7d32,color:#1b5e20
classDef partial fill:#fff3b0,stroke:#b58900,color:#5c4400
classDef planned stroke-dasharray:6 4
classDef external fill:#eeeeee,stroke:#9e9e9e,stroke-dasharray:1 3,color:#616161
FieldExchange["Field exchange"] -->|mapped fields| SteadyCoupledSolve["Steady coupled solve"]
FieldExchange -->|step-mean heat, node states| TransientStep["Transient step"]
SteadyCoupledSolve -->|initial state| TransientStep
TimeStepControl["Time-step control"] -->|step size| TransientStep
SteadyCoupledSolve -->|one solve per time level| PowerHeld["Power held by boron"]
ConvergenceTest["Convergence test"] -.->|ends the passes| SteadyCoupledSolve
ConvergenceTest -.->|ends the passes| TransientStep
class TransientStep implemented
class TimeStepControl,PowerHeld implemented
class FieldExchange implemented
class ConvergenceTest implemented
class SteadyCoupledSolve implemented
```

| Node | Meaning | Terms | Status |
| --- | --- | --- | --- |
| `FieldExchange` | What the solvers hand each other: node power and the step-mean heat to the fuel and channels; Doppler temperature, moderator density and boron to the cross sections, at reflector nodes from the coolant next to them. Changed 2026-12-06; was "… boron to the cross sections." | field exchange, node power, step-mean heat, heated node, reflector node | implemented |
| `SteadyCoupledSolve` | Outer iteration to the coupled steady state, with the critical boron search when requested: coupled passes at the nodal-update points of the eigenvalue iteration, each followed by a boron step when the search is on. Changed 2026-12-17; was without the second clause. Changed 2026-12-06; was "Outer iteration to the coupled steady state, with the critical boron search when requested." | Picard iteration, critical boron, coupled pass, thermal-hydraulic failure, boron step | implemented |
| `TransientStep` | One time step with neutronics, fuel, channels and loop iterated to convergence, then committed. | time step, Picard iteration | implemented |
| `PowerHeld` | A long transient at a given power: every time level is a steady state with its critical boron, and only xenon, samarium and their parents remember the time before. Added 2026-12-29. | power held by boron, critical boron, moving xenon | implemented |
| `TimeStepControl` | The size of each step: the schedule's discontinuities, and optional halving when a step does not converge or changes the core power too much, with doubling after easy steps. Changed 2026-12-28; was "… optional halving when a step's error estimate is too large". | time-step control, time step | implemented |
| `ConvergenceTest` | The criteria that end a coupled iteration: changes of node power, Doppler temperature and moderator density, and the neutronic residual, each below its tolerance; at steady state the field test after a coupled pass, then the eigenvalue tests, and with the critical boron search the boron test. Changed 2026-12-17; was without the boron test. Changed 2026-12-06; was "… each below its tolerance." | convergence state, tolerance, field test, boron test | implemented |

#### L3 rule · Steady coupled solve (`SteadyCoupledSolve`)
```mermaid
flowchart TD
classDef implemented fill:#c8e6c9,stroke:#2e7d32,color:#1b5e20
classDef partial fill:#fff3b0,stroke:#b58900,color:#5c4400
classDef planned stroke-dasharray:6 4
classDef external fill:#eeeeee,stroke:#9e9e9e,stroke-dasharray:1 3,color:#616161
ScStart["Thermal-hydraulics at the initial power shape; cross sections at its node states"] --> ScOuter["Outer iteration"]
ScOuter --> ScFieldTest{"Eigenvalue tests hold just after a coupled pass that met the field test?"}
ScFieldTest -->|"yes, or outer iteration limit"| ScFinish["Scale to the core power, record the convergence state; adjoint at the coupled state"]
ScFieldTest -->|"no, nodal-update point, nodal kernel"| EsNodalUpdate["Update the coupling corrections"]
ScFieldTest -->|"no, nodal-update point, finite differences"| ScPower["Node powers at the core power, relaxed"]
ScFieldTest -->|"no, otherwise"| ScOuter
EsNodalUpdate --> ScPower
ScPower --> ScThermal["Channels with the flow distribution, then fuel rods"]
ScThermal -->|"a sub-solve fails"| ScStop["Stop with a thermal-hydraulic failure, no result"]
ScThermal --> ScFieldChange["Largest relative changes of moderator density and Doppler temperature"]
ScFieldChange --> ScXenon["Equilibrium xenon and samarium"]
ScXenon --> ScBoron["Critical boron step"]
ScBoron --> ScCrossSections["Cross sections and finite-difference couplings at the new node states; reassemble"]
ScBoron -->|"critical boron beyond the range end"| ScFinish
ScCrossSections --> ScOuter
ScFinish --> ScLoopInit["Loop initialization"]
class ScStart,ScOuter,ScPower,ScStop,ScFieldChange,ScFinish,ScThermal,ScBoron,ScCrossSections,ScXenon implemented
class ScFieldTest implemented
class ScLoopInit implemented
class EsNodalUpdate external
```

| Node | Meaning | Terms | Status |
| --- | --- | --- | --- |
| `ScStart` | The thermal-hydraulics at the initial power shape scaled to the core power, the cross sections at the node states it gives, zero coupling corrections and k = 1; a reflector node that would produce fission energy at that state rejects the problem. | initial power shape, node state, reflector node | implemented |
| `ScOuter` | One outer iteration of the eigenvalue solve on the coarse-mesh system of the last coupled pass. | outer iteration | implemented |
| `ScFieldTest` | The eigenvalue tests together with the field test: converged only at the outer iteration just after a coupled pass whose field changes were within the field tolerance and, with the critical boron search, whose boron step passed the boron test; eigenvalue tests that hold otherwise trigger another pass. Changed 2026-12-17; was without the boron test. | field test, nodal-update point, boron test | implemented |
| `EsNodalUpdate` | The nodal update of the eigenvalue solve, run first in a coupled pass when a nodal kernel is chosen. | nodal update | external |
| `ScPower` | The node powers of the current flux normalized to the core power, then under-relaxed against those of the previous pass when power relaxation is chosen. | node power, power relaxation | implemented |
| `ScThermal` | One pass of the coolant channels with the flow distribution, then the fuel rods, from the previous pass's state, giving the node states: the cell's moderator temperature and density and the rod's Doppler temperature at heated nodes, the coolant next to them at reflector nodes, the inlet boron everywhere, which with the critical boron search is the search's boron. Changed 2026-12-17; was without the search's boron. | coupled pass, flow distribution, fuel rod, node state | implemented |
| `ScStop` | A channel, the flow split or a fuel rod returned an error: the run ends with the thermal-hydraulic failure and writes no output. | thermal-hydraulic failure, exit status | implemented |
| `ScFieldChange` | The largest relative changes of moderator density and of Doppler temperature over all nodes between this pass and the one before, kept for the field test. | field test, moderator density, Doppler temperature | implemented |
| `ScXenon` | The equilibrium xenon and samarium densities at the pass's fluxes, when selected; on a range-end stop of the boron search they are not applied, so the previous state is kept whole (added 2026-12-18 at the 2.7 review). | equilibrium xenon and samarium | implemented |
| `ScBoron` | One step of the critical boron search, when selected: the boron of every node becomes the search's new boron; the range-end stop ends the solve. | critical boron, boron step, range-end stop | implemented |
| `ScCrossSections` | The cross sections at the new node states, the finite-difference couplings from them with the coupling corrections kept, and the coarse-mesh system reassembled. | cross section, coupling correction, coupled pass | implemented |
| `ScFinish` | The converged or stopped flux scaled to the core power with the convergence state of the passes and the core energy balance; the adjoint, when asked for, on the final coarse-mesh system. | convergence state, core energy balance, adjoint flux | implemented |
| `ScLoopInit` | The primary loop filled from the converged core pressure drop and outlet state, with the steam-generator heat and pump speed of a steady loop. | loop initialization | implemented |

#### L3 rule · Transient step (`TransientStep`)
```mermaid
flowchart TD
classDef implemented fill:#c8e6c9,stroke:#2e7d32,color:#1b5e20
classDef partial fill:#fff3b0,stroke:#b58900,color:#5c4400
classDef planned stroke-dasharray:6 4
classDef external fill:#eeeeee,stroke:#9e9e9e,stroke-dasharray:1 3,color:#616161
TsSetKnobs["Set knobs at the step end"] --> TsPredict["Predict node powers"]
TsPredict --> TsTimeData["Prepare time-discretization data"]
TsTimeData --> TsAdvanceThermal["Advance fuel, loop and channels from the step start"]
TsAdvanceThermal --> TsCrossSections["Cross sections at the step end"]
TsCrossSections --> TsSolveNeutronics["Solve the transient fixed-source problem"]
TsSolveNeutronics --> TsUpdate["Update decay heat, step-mean heat, xenon and samarium"]
TsUpdate --> TsConverged{"All changes below tolerance?"}
TsConverged -->|no| TsNextPowers["Choose the powers to try next"]
TsNextPowers --> TsAdvanceThermal
TsConverged -->|yes| TsCommit["Commit the step"]
class TsPredict,TsTimeData,TsCrossSections,TsSolveNeutronics,TsConverged implemented
class TsUpdate,TsCommit,TsNextPowers implemented
class TsSetKnobs implemented
class TsAdvanceThermal implemented
```

| Node | Meaning | Terms | Status |
| --- | --- | --- | --- |
| `TsSetKnobs` | Rod positions, boron, pump speed or flow, heat load and pressure are set to their values at the end of the step. | knob, time step | implemented |
| `TsPredict` | Node powers at the step end are first estimated by extrapolating the last two steps. | node power | implemented |
| `TsTimeData` | Inverse periods, precursor weights and transient source terms are prepared for the step. | exponential transform, delayed-neutron precursor | implemented |
| `TsAdvanceThermal` | Every pass restarts fuel rods, loop and channels from the state at the step start and advances them with the current step-mean heat. | step-mean heat, Picard iteration | implemented |
| `TsCrossSections` | Node cross sections are rebuilt from the new thermal state and poison densities; the nodal update test runs. | cross section, nodal update | implemented |
| `TsSolveNeutronics` | The transient fixed-source problem is solved, with kernel updates when requested. | transient fixed-source problem | implemented |
| `TsUpdate` | Decay heat, node powers, the step-mean heat and the xenon and samarium densities are recomputed from the new flux, without being committed. | decay heat, step-mean heat, xenon | implemented |
| `TsConverged` | Asks whether node power, Doppler temperature, moderator density, moving xenon and the residual all changed less than their tolerances. | convergence state, tolerance | implemented |
| `TsNextPowers` | The core power and the shape of the node powers to try in the next pass, from how far the core was from holding the power tried in the last ones. | long step, node power | implemented |
| `TsCommit` | Precursors, decay-heat groups, stored sources and poison densities become the state at the step end; a core that has nearly died out is held at its source level (added 2026-12-29). | delayed-neutron precursor, decay-heat group | implemented |

### L2 · Results (`Results`)
```mermaid
flowchart LR
classDef implemented fill:#c8e6c9,stroke:#2e7d32,color:#1b5e20
classDef partial fill:#fff3b0,stroke:#b58900,color:#5c4400
classDef planned stroke-dasharray:6 4
classDef external fill:#eeeeee,stroke:#9e9e9e,stroke-dasharray:1 3,color:#616161
BalanceChecks["Balance checks"] -->|balance residuals| RunRecord["Run record"]
RunRecord -.->|qualifies| FieldOutput["Field output"]
RunRecord -.->|qualifies| HistoryOutput["History output"]
class RunRecord implemented
class HistoryOutput implemented
class FieldOutput implemented
class BalanceChecks implemented
```

| Node | Meaning | Terms | Status |
| --- | --- | --- | --- |
| `FieldOutput` | Node and pin fields at the requested times: forward and adjoint fluxes, powers, node states, rod temperatures, densities, flows and boron. Changed 2026-12-06; was "… adjoint fluxes, powers, temperatures, densities, …". | solution field, adjoint flux, output | implemented |
| `HistoryOutput` | Quantities over time: power, reactivity by cause, temperatures, flows, knob values. | time history, reactivity | implemented |
| `RunRecord` | The record that makes a result a valid one: convergence state of every solve, table clamp counts, the methods used, the input, how the result was computed (engine build and thread count) and, with the critical boron search, the critical boron and the search history. A run whose converged state is clamped is not valid. Changed 2026-12-17; was without the critical boron search. Changed 2026-11-29; was "… table clamp counts, the methods used, and the input. …". | run record, convergence state, table clamp, exit status, thread count, search history | implemented |
| `BalanceChecks` | Neutron, energy and mass balances evaluated and reported, including the energy of the loop and the steam generator. | balance check, core energy balance | implemented |

### L2 · Development tooling (`Tooling`)
```mermaid
flowchart LR
classDef implemented fill:#c8e6c9,stroke:#2e7d32,color:#1b5e20
classDef partial fill:#fff3b0,stroke:#b58900,color:#5c4400
classDef planned stroke-dasharray:6 4
classDef external fill:#eeeeee,stroke:#9e9e9e,stroke-dasharray:1 3,color:#616161
ToolchainPin["Toolchain pin"] -.->|pins compilers and tools for| BuildPresets["Build presets"]
BuildPresets -->|configured builds| LocalCi["Local CI"]
BuildPresets -->|release build| PhysicsSuite["Physics suite"]
PhysicsSuite -->|runs before| LocalCi
UsageGuard["Usage guard"]
BuildPresets -.->|switches floating-point traps in| RuntimeChecks["Runtime checks"]
class UsageGuard,RuntimeChecks,BuildPresets,ToolchainPin,LocalCi,PhysicsSuite implemented
```

| Node | Meaning | Terms | Status |
| --- | --- | --- | --- |
| `ToolchainPin` | The recorded versions of every compiler and tool the project relies on, and the check that the machine still has them. | toolchain pin | implemented |
| `UsageGuard` | The check agents run at batch boundaries that reads the cached usage of the model provider and says whether to continue, wait or stop. | usage guard | implemented |
| `BuildPresets` | Named build configurations: compilers, OpenMP runtimes, warnings as errors, sanitizers (the thread sanitizer with Archer), release and debug. Changed 2026-11-29; was "Named build configurations: compilers, warnings as errors, sanitizers, release and debug." | build preset, sanitizer, OpenMP, Archer | implemented |
| `LocalCi` | One local script that builds the presets, runs the code tests of every preset in parallel test jobs (threaded tests with their declared threads, each test writing its own scratch files), the formatters, linters, the module borders and the concept-map check, and reports pass or fail. It runs no physics test. It runs every step, or only the change selection: the steps the files changed since a given commit concern. The change selection leaves out the sanitizer builds, which only the full run has. Changed 2026-12-30, the Captain's decision; was without the last sentence. Changed 2026-12-29; was without the module borders. Changed 2026-12-15 (third change; the Captain's decision): the change selection added; was the same without its last sentence. Changed 2026-12-07 (second change); was "… runs the tests in parallel test jobs (…), the formatters, linters and the concept-map check, and reports pass or fail. The debug and sanitizer presets test the code; the full-core cases (the three-dimensional IAEA benchmark, the second core, BEAVRS) run only in the release preset." (changed 2026-12-07 from the same without its last sentence; changed 2026-11-30 from "One local script that builds the presets, runs the tests, formatters, linters and the concept-map check, and reports pass or fail."). | local CI, change selection, code test, test job, declared threads | implemented |
| `PhysicsSuite` | The physics tests, kept out of the local CI and run on the release build before it: at each stage's close the ones the stage's changes can plausibly affect, at the close of the last stage of a project phase all of them. | physics test, physics suite | implemented |
| `RuntimeChecks` | The checks inside the engine that stop a run where it goes wrong: invariant checks in every build, and floating-point traps in debug and sanitizer builds so that a NaN or an infinity stops the program where it is made. | invariant check, floating-point trap | implemented |

### L2 · Parallel execution (`Parallelism`)
```mermaid
flowchart LR
classDef implemented fill:#c8e6c9,stroke:#2e7d32,color:#1b5e20
classDef partial fill:#fff3b0,stroke:#b58900,color:#5c4400
classDef planned stroke-dasharray:6 4
classDef external fill:#eeeeee,stroke:#9e9e9e,stroke-dasharray:1 3,color:#616161
ThreadCount["Thread count"] -->|threads per loop| ThreadPool["Thread pool"]
WorkBlocks["Work blocks"] -->|blocks of nodes, rows, planes or vector entries| ThreadPool
ThreadPool -->|one partial per block| DeterministicReduction["Deterministic reduction"]
ThreadInvariance["Thread-count invariance"] -.->|checks| DeterministicReduction
ThreadInvariance -.->|checks| WorkBlocks
class ThreadCount,ThreadPool,WorkBlocks,DeterministicReduction,ThreadInvariance implemented
```

| Node | Meaning | Terms | Status |
| --- | --- | --- | --- |
| `ThreadCount` | The number of threads a run uses: given on the command line, by default every hardware thread of the machine, passed down to every parallel loop and recorded in the run record. Not a solver option. | thread count, thread, run record | implemented |
| `ThreadPool` | The threads that compute the work blocks of a loop, started once and reused, through OpenMP in the execution layer alone; each inherits the floating-point traps of the thread that started it. | thread pool, OpenMP, execution layer, floating-point trap | implemented |
| `WorkBlocks` | How a loop is cut: ranges of a fixed number of nodes, matrix rows or vector entries, or one axial plane each, the size set by the problem and never by the thread count; blocks of one loop write disjoint data. | work block | implemented |
| `DeterministicReduction` | Every sum, maximum or count over a loop formed from one partial per work block, each computed in item order, combined in block order; never an atomic or an unordered combination. | deterministic reduction | implemented |
| `ThreadInvariance` | The property that every result is bit-for-bit identical for every thread count, checked by exact equality at 1, 2, 3 and 8 threads, and the absence of data races, checked by the thread sanitizer with Archer on every code test that uses several threads. Changed 2026-12-30; was on every code test. | thread-count invariance, bit-for-bit identical, data race, sanitizer, Archer | implemented |
