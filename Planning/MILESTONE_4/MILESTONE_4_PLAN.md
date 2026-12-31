# Milestone 4 Plan · Primary loop

**Status.** Closed 2026-12-31; gate in `CURRENT_PROJECT_STATE.md` §3. Approved by the Captain 2026-12-29, with the Zion data set (§8), Proposals 1 to 5 and IAPWS-IF97 region 3 up to 20 MPa (4.6). Proposals 6 to 8 decided the same day (§1.2).
Each sub-milestone's contract freezes when its session starts (§4).

**Outcome** (Project plan §3). The closed loop sets the core inlet temperature, flow, pressure and boron, so that all four knobs act
where they act in a plant: load changes, pump speed changes and coastdown, one pump of four tripped, boron injection with its delay, rod moves with
the loop's answer. The loop is built from loop components joined by connections that the input lists, so that a component's model can be
replaced, and another arrangement of the same components run, without touching the rest of the code.

**Closes on** (Project plan §2, §3, made precise in §5). The checks of TM §17.9, natural circulation included; the null
transient with the loop; coupled transients with the loop (step refinement; energy, mass and boron balances); four loops
equal to one merged loop; the pressurizer against closed forms; one scenario per knob against a hand estimate. Every capability also runs on the second core with
another loop. Neither PARCS nor SIMULATE-5 has a loop to compare with, and no plant transient is compared: the evidence is
balances, refinement, limiting cases and closed forms.

**Sub-milestones** (§3 gives each one's scope and acceptance):

| Sub-milestone | The Captain can then | Concept nodes it builds |
|---|---|---|
| 4.1 Module borders and plant data | Describe a loop in the input as components and connections, in SI units, and have it checked | `LoopNetwork`; `ReactorDescription`, `InputValidation`, `InputWriter`, `OperatingState` change |
| 4.2 Components and the steady loop | See a whole plant with four loops at steady state: temperatures, pressures and flows, the pump speed and heat load it needs | `Plena`, `LoopLegs`, `SteamGenerator`, `SystemPressure`, `LoopClosure`, `ScLoopInit`, `Pump` (steady part) |
| 4.3 Loop in time | Change the heat load or the imposed flow and watch the reactor follow | `HeatLoadKnob`, `FlowKnob` (imposed flow), `LoopClosure` (in time), `TsSetKnobs`, `TsAdvanceThermal`, `KnobSchedule`; `BalanceChecks` changes |
| 4.4 Pumps and reversed flow | Change the pump speed, trip one pump or all, and see natural circulation take over | `Pump`, `FlowKnob` |
| 4.5 Vessel mixing and metal | See loops at different temperatures reach different parts of the core, and the metal slow the plant down | `VesselMixing`, `MetalHeat`; `CoreThermalHydraulics` changes |
| 4.6 Pressurizer | See the pressure move with the water's expansion, and heaters, spray, relief and safety valves hold it, up to 20 MPa | `Pressurizer`, `SystemPressure`; `WaterProperties` changes |
| 4.7 Boron through the loop | Inject boron or clean water and see it reach the core after its delay | `BoronKnob`; `CoreThermalHydraulics` changes |
| 4.8 Scenarios and milestone gate | Run one scenario per knob on BEAVRS with the Zion loops | `PrimaryLoop`; every node above `implemented` |

```mermaid
flowchart LR
    A["4.1 Module borders, plant data"] --> B["4.2 Steady loop"]
    B --> C["4.3 Loop in time"]
    C --> D["4.4 Pumps, reversed flow"]
    D --> E["4.5 Vessel mixing, metal"]
    C --> P["4.6 Pressurizer"]
    E --> G["4.7 Boron"]
    G --> F["4.8 Scenarios, gate"]
    P --> F
```

4.6 can be done any time after 4.3.

## 1. Decisions and prerequisites

### 1.1 Decided at the start, 2026-12-29

| Item | Decision | Consequence |
|---|---|---|
| Plant | Zion, a four-loop Westinghouse plant of 3250 MW, is the generic four-loop plant (loop part of O12) | §8 |
| Units | Plant data enter the repository and the input in SI units; the value a source prints is kept only in its source note | §2, §8. The neutronics keeps cm |
| Structure | Loop components and a general solver, not one fixed ring | §2.1 replaces the solution method of TM §17.8 |
| Pressurizer | A component of this milestone (the Captain, 2026-12-29) | Replaces O4, the imposed pressure. Imposed pressure stays as an input option, for tests and comparisons |
| Heat load | A knob in the first version; a secondary side replaces it later, step by step (the Captain, 2026-12-29) | The heat connection of §2.1 is where it will attach |
| Local pressure differences | Left out of the loop's densities for now, to be looked at again if accidents are modelled (the Captain, 2026-12-29) | Densities at the system pressure and the local enthalpy. The pump's 0.63 MPa would change them by 0.15 % at the inlet and 0.33 % at the outlet temperature (computed, IAPWS-IF97). No sound waves, so no limit on the time step. The core channels keep their own pressures |
| Reversed flow | Through the loops, not through the core (the Captain, 2026-12-29) | Proposal 3. Legs, pumps, steam generators, surge line, downcomer and plena may turn; a core channel or the bypass that turns stops the run with its name |
| Water properties | IAPWS-IF97 region 3 added, the limit raised from 16.5 to 20 MPa (the Captain, 2026-12-29) | First part of 4.6 |

Decided earlier and used here: D1 (every step converged), O3 (the flow knob is the pump speed, imposed flow first), O6 (boron injection,
uniform boron first), O14 (heat load shared by conductance).

### 1.2 Proposed in this plan

| Item | Proposal | Alternative | Due |
|---|---|---|---|
| Proposal 1: how many loops. **Approved 2026-12-29** | BEAVRS runs with four loops; the input may merge equal loops into one | One merged loop: the same answer while all loops are equal, but no single pump can trip | Approval |
| Proposal 2: the water of the upper head. **Approved 2026-12-29** | A volume of its own between the top of the downcomer and the upper plenum, with the 22.2 kg/s of the Zion benchmark (Table A.5) at full flow. Its size, 42.5 m³, is all vessel water outside the flow path, so it also stands for corners such as the space behind the baffle [OURS] | Leave it out: temperature and boron then change some 16 % too fast over times beyond half an hour | Approval |
| Proposal 3: reversed flow. **Decided 2026-12-29 by the Captain: in the loops, not in the core** | Allowed everywhere in the loop: each connection carries the water of the side it comes from, and the pump curve covers a stopped rotor with flow from either side (Table A.41, octants 2 and 4). A ratchet keeps the rotor from turning backwards (UFSAR §5.4.1.8). In the core channels flow stays upward (§2.3) | Forward only: a run with one pump tripped stops just when it gets interesting | Approval |
| Proposal 4: mixing in the vessel. **Approved 2026-12-29; changed 2026-12-30 by the Captain: sectors that follow the loop flows** (§3 4.5) | Each loop has its own part of the lower and the upper plenum. At the core's inlet and outlet the loops share the assemblies in *sectors* as wide as their flows, with borders blurred by a *mixing width*. Was: four fixed quarters and a mixing fraction of 0.1 below and 0.44 above the core. Each result with unequal loops is run at two widths, 0.2 and 0.5, so that its dependence is known | Perfect mixing: one inlet temperature for the whole core. The tests say the opposite is nearer the truth. A resolved flow field needs a CFD code | Approval |
| Proposal 5: heat in the metal. **Approved 2026-12-29** | Each component carries the metal that touches its water: one temperature for thin parts, a few layers for the vessel wall. Rough size (§8.3): 500 MJ/K against the water's 1106. Changes TM §17.2, which neglects it. No heat loss to the outside | Neglect: slow heating and cooling is then some 45 % too fast | Approval |
| Proposal 6: pressurizer model. **Decided 2026-12-29 by the Captain: two regions** | Two regions, water and steam, each with its own temperature, at one pressure; boiling and condensation as soon as a region passes saturation; spray condenses steam until it is saturated itself; heaters in the water; relief valves. Heaters, spray and valves follow the pressure set points of §8.2, or a schedule | One region at saturation: too soft when water surges in. Several water layers: later, behind the same connections | Start of 4.6 |
| Proposal 7: pump friction. **Decided 2026-12-29 by the Captain: none** | No friction torque beyond the hydraulic one, since no source gives it; the NEA steam line break benchmark also takes 0. The end of a coastdown is then a rotor turned slowly by the flow. A friction torque can be given in the input | A made-up value | Start of 4.4 |
| Proposal 8: loss coefficients of the vessel. **Decided 2026-12-29 by the Captain: from BEMUSE** | The pressures along the loop in BEMUSE Table A.2, a RELAP5 model of Zion, less what height and speed do to them, give the loss of each part: 103 kPa from the cold leg to the lower plenum, 35 from there to the fuel, 39 from the fuel to the hot leg (§8.3). The core's own losses are the engine's | The first proposal: 359 kPa of the UFSAR less 108 kPa of the core, all in the downcomer. It said that no source gives the parts, which was wrong; it also took off the weight of the water in the core, some 26 of the 108 kPa, as if it were a loss | Done |

### 1.3 Prerequisites

| Category | Item | Due | State |
|---|---|---|---|
| Obtain | Sources for a generic four-loop plant | Start | Done 2026-12-29 (§8.1) |
| Approve data | The Zion data set (§8.2, §8.3) | With this plan | Done 2026-12-29: approved by the Captain. The values marked rough or missing in §8.3 and §8.5 come to her when found |
| Obtain | The Zion safety report and NUREG/CR-2401 as PDF, to check the values first read from extracted text | Close of 4.1 | Done 2026-12-29: downloaded by the Captain (`Resources/`); the pages of every table used in §8 compared by eye, all values equal |

## 2. Engineering baseline (all sub-milestones)

As milestone 3 plan §2. Additions:

- **Layout.** `src/nts/plant/`: components, connections, the network and its solver.
- **Module borders.** `plant` may use `th` and `common`; `th` uses `common` alone, as today; only `couple`, `io` and the program use `plant`.
  A step of the local CI checks these include rules and fails on a new wrong edge. `plant` and `th` become library targets of their own.
  The neutronics keeps its present structure: changing it gains this milestone nothing.
- **Units.** SI in every name, input dataset and report of the plant. A conversion appears only in the source notes of the data file.
- **No plugin system.** Component kinds are a closed list in the code; the input chooses among them. A new kind is a new class, its tests and one input reader.
- **Runs without a loop stay as they are**, bit for bit, new datasets aside; checked at every close.
- **References.** `tools/references/primary_loop.py`, which shares no code with the engine.

### 2.1 The method (replaces the solution method of TM §17.8; the theory manual is rewritten at the freeze of 4.2)

**Components.** Each has its own data, state, equations and tests:

| Component | State | Equations |
|---|---|---|
| Pipe (legs, downcomer), in N cells | enthalpy and boron per cell | TM (17.1)–(17.3) |
| Plenum, one mixed volume (also the upper head) | enthalpy and boron | the same |
| Plenum with sectors | one enthalpy and boron per loop, one pressure | the same, and the shares of the *mixing plane* between it and the core (TM §17.2a) |
| Steam generator, primary side: inlet plenum, tube cells, outlet plenum | the same, and the secondary temperature | (17.7), with one secondary temperature for all steam generators, as on a common steam line: together they remove the heat load, and one with little flow removes little |
| Pump | speed | (17.6) and the rotor balance; its heat goes to its own water |
| Pressurizer | masses and enthalpies of water and steam, pressure | mass and energy of each region; the two volumes fill the vessel |
| Core | that of the channels, bypass and rods | the present core thermal-hydraulics, with inlet enthalpy and boron per channel |

Metal belongs to the component whose water it touches. A component may stand for n identical ones in parallel.

**Connections.** A *coolant connection* joins an outlet to an inlet and carries flow, pressure, enthalpy and boron. A *heat
connection* carries heat out of the tube cells; in this milestone the heat load sits at its other end. A secondary side would attach there.
Boiling and steam on that side will probably need the connections extended [INFERENCE]; that is not designed now.

**Equations of the network** at the end of a step, implicit Euler, upstream values carried by the flow:
- mass and energy in every cell, density from the system pressure and the cell's enthalpy (§1.1);
- momentum along every coolant connection:
$$\frac{L}{A}\frac{dW}{dt}=p_i-p_j+\Delta p_\text{pump}-K\frac{W|W|}{2\rho A^2}-\rho g\,\Delta z ;$$
- the surge line joins the pressurizer to the hot leg of one loop. The pressurizer's balances give the pressure, or the input imposes it; everywhere else the pressure differs from it by what makes the masses balance;
- rotor speeds and secondary temperatures as above.

Summed around a single ring they give TM (17.4) and (17.5) exactly. With parallel loops they also divide the flow.

**Solution.** Newton's method on all unknowns together with a sparse direct solver. The core enters through its answers: outlet enthalpy, outlet flow and
pressure drop as functions of its inlet flow and enthalpy, with their derivatives from repeated core solves, renewed only when
convergence slows. The loop is thereby closed in every coupled pass and at every step length, which was the purpose of the ring iteration of TM §17.8
(critique T-2). Boron is linear and solved after the flows. The stop test is on the equations' residuals, not on changes between iterations.

**Starting point.** The input gives the core inlet temperature, flow and pressure, as today. The steady solve finds the heat load from TM (17.8), the pump
speed that gives this flow, and the state of every component. With the set points of §8.2 the heaters are half on at the operating pressure; a small steady
spray, which the safety report mentions without a number, is set so that it balances them [OURS].

### 2.2 Tolerances (proposed)

| Set | Network residual, relative to the core's flow, power and pump head | Used for |
|---|---|---|
| Production | 1e-8 | Solver default |
| Verification | 1e-12 | Every verification case of §5 |

The network is small, and Newton's method gains these digits in one or two more iterations; the production value stays far below the coupled pass tolerance of 1e-5.

### 2.3 Why the flow in the core stays upward

Pumped flow and natural circulation both go upward. With one pump tripped the core still gets about 73 % of its flow, upward (§5.1). In natural circulation
at 3 % power, friction over the core is only some 0.5 kPa, less than the 0.7 kPa by which a channel without any heat would outweigh its neighbours; such a channel
would sink. Every fuel assembly has heat: one at a tenth of the mean power still rises, at 23 % of the mean flow [our estimate, equal pressure drops, 2026-12-29].
Downward flow in the core belongs to a large break of a cold leg, that is, to accident modelling. A channel that turns stops the run with its name, as today.

## 3. Sub-milestones

### 4.1 Module borders and plant data

**Builds.**
- *Core border.* Core flow, inlet enthalpy, inlet boron and system pressure become arguments of the core thermal-hydraulics; today it reads them
  from the problem, constant in time. Runs stay bit-identical.
- *Module borders* of §2, with the CI step.
- *Input.* An optional plant document: a list of components, each with its kind, name and data, and a list of connections by name. Without it a run is as today.
  Checks: every end connected once, one core, one pressurizer or one place with imposed pressure, every component on a closed path through the core or attached to one, heights that add up to zero around every closed path.
- *Data.* `tools/inputs/zion_plant.py`: the approved values of §8 with source, printed value and conversion; a small second plant for the second core, made up, with two loops.
**Acceptance.** §5 rows: unchanged runs, module borders, plant input, heights. No loop is solved yet.

*Contract, frozen 2026-12-29* ([problem input contract](../../docs/contracts/problem_input.md) §9a, §10 item 20):
- Heights are absolute, so the sum around a closed path is zero when both sides of every connection lie at the same height. That is what is checked, since it names the
  connection at fault; a sum would only say that some path does not close.
- An end is connected once. What needs more (surge line, upper head) uses the *side* of a pipe, whose place is a fraction of its length and does not move when the
  pipe is divided more finely. Plena take any number of connections.
- The one place with imposed pressure is a component, the *pressure boundary*. The pressurizer becomes a kind of its own in 4.6, attached the same way: its data depend on Proposal 6.
  Metal, sectors and the core's inlet loss come in 4.5 as optional members, so a plant without them keeps its meaning; their form is that of §3 4.5, frozen 2026-12-30. (Was: a plenum in quarters with ends of its own and a map from channel to sector.)
- Data that only a later sub-milestone uses, but that no plant can do without there, are required now: the pump's torque curve, its rated density and its inertia, the enthalpy of water that enters at the pressure boundary.
- A plant needs feedback. A steady run with a plant gives the result without it and says that the loop is not solved: the operating state gives the core inlet of a steady plant anyway (§2.1).
  A transient with a plant is rejected until 4.3, since its result would be wrong in silence.
- The checks add to the list above: at least one steam generator and one pump; components in different numbers in parallel meet only at a plenum or a side; a connection has a pipe, a steam generator or the core on at least one side.

*Result, 2026-12-29.* Built as frozen. Eleven problems without a plant are bit-identical with the engine at the milestone's start (`d5c07c9`), every dataset outside the provenance and
the printed lines alike: BEAVRS at hot zero and hot full power, with finite differences, at the uniform state and in the reference transient (steps of 0.5 s); the second core steady, without bypass,
with the boron search and poisons, in time with and without feedback, and with its power held by boron. The Zion plant is accepted with four loops (39 components, 46 connections) and
merged (15, 16), the second plant with 16 and 17; since Proposal 8 was decided Zion has one component and one connection more. Not solved, so no number of a loop exists yet.

| Id | Rule | Finding | Correction and test | State |
|---|---|---|---|---|
| E1 | Plant input, one diagnostic | A plenum with its heights swapped also gave a fault at each of its connections | Heights are compared only between components whose own geometry is in order; three cases in `loop_network_test.cpp` | Closed |
| E2 | Module borders | The neutronics see the loop network through the problem input, without an include | The step also refuses the names `plant::` and `loop_network` there. A `using namespace` would still pass; accepted | Closed |
| E3 | Core border | No test passed a border unlike the operating state | `TheBoundaryDecidesNotTheOperatingState` | Closed |
| D1 | Frozen contract | It did not say how the vessel's quarters can be added | Said in the contract above; the reviewer finds it additive | Closed |
| D2 | Frozen contract | The pump torque had no density to refer to | Required member `rated_density`; equation in TM §17.4 | Closed |
| D3 | Frozen contract | Heights along a pipe and along the tubes were not defined | Problem input contract §9a | Closed |
| D4, D5 | DBC | `reactor description` and `LoopNetwork` said more than was built | Reworded | Closed |

One reviewer did not approve `67c45e6` for E1; both approved `939154a`.

### 4.2 Components and the steady loop

**Builds.** The components at steady state, four loops and the upper head among them, the network, its solver, the steady start; the theory manual's §17.1, §17.4, §17.8 and §18.2 rewritten; the loop's part of the output:
flow, pressure, enthalpy, temperature and boron per cell, secondary temperature, pump speed, heat load, residuals. Plena mix perfectly and the pressure is imposed until 4.5 and 4.6.
**Acceptance.** §5 rows: steady loop, pump curve, steam generator, four loops, Zion check, second core.

*Contract, frozen 2026-12-29* (TM §17.1, §17.4, §17.8, §18.2; output contract §5d):
- The operating state fixes what enters the core, so the steady loop cannot act on the core. It is solved once, after the coupled solve has converged; a run that did not converge has no loop, and says so.
- Unknown are all enthalpies, pressures and flows, one relative speed for all pumps and one secondary temperature for all steam generators. Pump speed and heat load are results.
- The shaft power of a pump, torque times speed, heats its water. The torque curve is therefore used from now on.
- The surge line stands still at steady state and holds the hot leg's water.
- A loop without solution ends the run with exit status 5, as every thermal-hydraulic sub-solve, and names what failed.
- The network tolerance is 1e-8, not an input setting. The verification cases ask the solver for 1e-12 directly.
- The cut-off of a tube cell cannot occur in a steady loop, where all water in the tubes is warmer than the secondary side. The function is built and tested here on given temperatures, and used in a solution from 4.3 on.
- `src/nts/plant` links Eigen for its sparse solver, already a dependency.

*Result, 2026-12-29.* Built as frozen. Engine and reference agree within 1e-9 in every temperature, density, pressure and flow, for the merged Zion loop with its upper head and for two unequal loops (2628 and 2172 kg/s);
four Zion loops equal the merged one within 1e-9. BEAVRS at hot full power (3359.8 MW to the coolant, 17,083 kg/s) with four Zion loops: pump speed 0.9889 of the rated one, heat load 3376.2 MW, of it 16.4 MW from
the pumps, secondary temperature 552.1 K, in 4 Newton steps with residuals of 1e-16 (mass), 4e-15 (energy) and 2e-10 (momentum). At hot zero power the pumps give 15.9 MW of the 40.9 MW removed.

**Zion check.** At Zion's own flow and power, with BEMUSE's losses in vessel and core, the pumps need 0.9408 of their rated speed. That missed the 5 % set before Proposal 8 was decided; the Captain widened it to 10 % (§5),
knowing the result. With UFSAR's vessel loss in the same loop the reference gives 1.0002: the two sources span 0.941 to 1.000. At rated speed the loop would carry about 6 % more flow than UFSAR's.

| Id | Rule | Finding | Correction and test | State |
|---|---|---|---|---|
| S1 (both reviewers) | TM §17.8, output contract §5d | A pump or steam generator on a branch without flow still gave or took heat there; the run counted as solved, with a heat load that did not add up | Such a branch has no steady state and stops the run by name; `APumpOrASteamGeneratorOnABranchAtRestIsNamed` | Closed |
| S2 | Residual test | A loop solved in the 50th and last Newton step was reported as not found | The residual decides first | Closed |
| S3 | Reason named | A plant whose only pump or steam generator is on such a branch failed without a reason | As S1 | Closed |
| Q1 | §5, four loops as one | The test compared neither densities nor flows | Compared | Closed |
| Q2 | Reference | Its own check left out the imposed flow and enthalpy | Added | Closed |
| Q3 | Texts | TM §17.2 and `PrimaryLoop` were behind | Corrected | Closed |

### 4.3 Loop in time

**Builds.** The network over a time step inside every coupled pass; schedules for heat load, imposed flow and system pressure; the surge flow; the balances with the loop.
Core solves are the cost: the number per pass is measured on BEAVRS and reported.
**Acceptance.** §5 rows: null transient, transit, mixing, inertia, energy and mass, step refinement, long steps, repeated step, thread count, four loops in time.

*Contract, frozen 2026-12-29* (TM §17.8; problem input contract §8.1, §9, §10; output contract §5c, §6):
- Knobs of a transient with a plant: `schedules/heat_load` and `schedules/flow`, fractions of the steady heat load and of the operating state's core flow, and `schedules/pressure`, a change of the system pressure in Pa. All need a plant. A knob without a
  schedule stays constant, so a transient with a plant and no schedule holds the steady heat load, not the core inlet.
- The flow is imposed at the core's inlet; the pump speed follows without inertia until 4.4.
- The core's thermal hydraulics still receive one border: with a plant the loop writes its inlet enthalpy, flow and pressure. Boron stays uniform until 4.7.
- A run that holds its power by boron does not take a plant: its levels are steady states at the imposed inlet, in which the loop has no part. It is rejected with the reason.
- The history gains what the loop did at every level: the knobs, inlet enthalpy, pump speed, pump power, secondary temperature, surge flow, stored energy, energy and mass defect, iterations and core solves.
- The Zion plant's surge line moves to loop 4 with the length of §8.3.

*As built, 2026-12-30.* The freeze and the code came in one commit; the freeze was written first. Beyond the contract, found on the way:
- *Water that comes in at the pressure boundary* enters at most as saturated water at the system pressure. Without this a pressure a little below the input's made it boil at the border.
- *Long steps.* A power 1 % off the heat load heats BEAVRS's loop by some 90 K in an hour, so the predicted power boiled the water and the run stopped. The passes now use the plant's heat balance (TM §18.3), Newton's method another measure of progress and a continuation in the step (TM §17.8). A load drop of 10 % over an hour,
  followed for four hours: 3018.41 MW with steps of 1 h, 3018.40 with 900 s, 3018.43 with 60 s.
- *Where no solution exists* the run stops with its reason: the second core answers so little to its coolant that 5 % less load heats it to boiling. Rods do not move by themselves.
- *Cost on BEAVRS* (two by two nodes, four loops, steps of 1 s through a load drop, first version): 12 to 14 solves of the core's channels per step, 3.5 to 4 per pass, against one without a plant; with the derivatives kept from step to step and a looser tolerance within passes, 3.3 per pass at steps of 60 s.
- *Xenon* (clean-up list C18): at constant heat load the swing of the free core is gone.
- The four loops equal the merged one in time only when the surge line hangs on a part they share; on one hot leg its flow makes that loop differ, which is right. The test puts it on the upper plenum.
- *An imposed flow below what passes pumps at rest* has no solution, since the cold side's weight alone drives more; the run stops and says so.

*Blockers, 4.3* (two reviewers on `09489ba`): B1, new, found by both (the code reviewer as a remark): with a plant, a predicted power below a tenth of the one that balances the heat load was replaced by the latter at every step length, against TM §18.3; after a shutdown with the heat load held every step began at full power, two passes more per step.
Corrected: only the reach of 10 K decides, and the first power is above 0. Test `WithAPlantAShutdownIsNotHeldAtTheHeatLoad`, which fails on the old code (6 passes against 4).

### 4.4 Pumps and reversed flow

**Builds.** Head and torque for forward and reversed flow, the rotor balance with its ratchet, the speed schedule and the trip, each pump by itself; natural circulation.
**Acceptance.** §5 rows: rotor coastdown, stopped pump, reversed loop, natural circulation.

*Contract, frozen 2026-12-30* (TM §17.4, §17.8; problem input contract §9, §10; output contract §5c):
- Knobs per pump, by the name of its component: `schedules/pumps/<name>` holds either `time` and `speed`, a fraction of the pump's steady speed (first value 1), or `trip_time`. A tripped pump has no motor: its rotor follows its own balance, with a ratchet and without friction (Proposal 7). A merged pump trips as one.
- With a knob for any pump the core flow is no longer imposed: it follows from the pumps, the losses and the weights. A pump without a knob keeps its steady speed. Pump knobs and `schedules/flow` exclude each other. Without pump knobs a transient still imposes the core flow, as in 4.3; **the Captain decides otherwise, 2026-12-30: 4.4-x1.**
- Flow may run backwards through loops; the core's stays upward (Proposal 3). A core channel that turns stops the run with its name.
- The loops still meet in one lower plenum: with unequal loops every assembly gets the mixed water until 4.5.
- The steady solver takes pumps at rest, for the reference cases and as a start; the input has no way to ask for them yet (**it gets one, the Captain, 2026-12-30: 4.4-x1**).
- The history holds speed and flow of every pump in the place of 4.3's one speed.

*As built, 2026-12-30.*
- *Pump at rest* (reference): Zion at full core flow with one of four pumps standing, 1,239 kg/s backwards through it, the other three at 1.308 of the rated speed. *Natural circulation* (reference): 711, 821 and 986 kg/s at 2, 3 and 5 % of full power, within 2.2 % of the cube root, with *locked* rotors. The scenario's estimate of 960 kg/s at 3 % (§5) has rotors that the water turns, which resist about a quarter as much; the reviewer's estimate for that is 970 kg/s.
  These three cases have no upper head: without pumps its water stands still, at a temperature that no balance settles.
- *BEAVRS on four loops*, steps of 0.25 s, then 2 s; trips at 1 s, shutdown by rods from 2 s. One pump tripped: half its speed 12 s later, its loop turns round some 40 s after the trip, the core keeps 71 % of its flow after a minute. All four: half the flow after 13 s, 6.0 % after 10 minutes at 2.2 % decay heat.
  A demonstration with a boundary of ours (a heat load falling to 4 %), no comparison with data.
- Largest defects of the loop in these runs: energy 6e-10, mass 6e-11 per step. The core's energy defect reached 2.4e-9 at the default tolerance of the fuel rods.
- *Review* (two reviewers on `1bcc901`): no blocker. Remarks taken up: a trip between two steps tested, no second diagnostic of a group already diagnosed, the steady part of TM §17.8, and a wrong comparison in this paragraph (locked against free rotors).
- Without a pump knob nothing changed: 4.3's runs keep their results.

### 4.4-x1 Pumps that hold their speed, pumps at rest, fewer thread checks

The Captain's three decisions of 2026-12-30, on branch `milestone-4.4-x1`:
- **Pumps hold their speed** in a transient; the core flow follows. `schedules/flow` alone imposes the core flow. This changes every transient with a plant and without pump knobs; those with a flow schedule keep their results.
- **The input can start a run with pumps at rest** (`pumps_at_rest`), not with all of them: the operating state gives the core flow, and some pump has to make it. Natural circulation is reached by tripping them all. A speed schedule counts from the steady speed of the running pumps, so a pump at rest starts from 0 and can be started; it cannot trip.
- **The thread sanitizer runs only the tests that use several threads**, by CTest label. A test that starts threads without being declared now fails in the other presets, so none can fall out of the check unseen. That found 15 undeclared tests.

**Acceptance.** The null transient again, also with a pump at rest; a pump at rest started; runs without a plant bit-identical. **Met 2026-12-30.** The thread check became some 40 % shorter, not most of its 19 minutes as estimated: the threaded tests are the long ones.

### 4.5 Vessel mixing and metal

**Decided by the Captain, 2026-12-30: B,** sectors that widen and narrow with the loops' flows, after a review of other codes and of the ROCOM tests (FLOMIX-R D10, a 1:5 model of a four-loop vessel). DYN3D/ATHLET shares the
loops' water this way (OECD/NEA V1000CT-2 Vol. 4, Appendix G). Dropped: A, the average of a fixed quarter for its assemblies; C, A with the water sorted by where it came from.
**Builds.** Plena with sectors and their mixing planes; inlet enthalpy per core channel; where the loops enter, as an input; metal in every component; TM §17.1, §17.2 and §17.2a.
**Acceptance.** §5 rows: sector balance, limits, reference, ROCOM maps, vanishing loop, metal; null transient, energy, repeated step and thread count again, with sectors and a pump at rest.

*Contract, frozen 2026-12-30* (TM §17.2, §17.2a; problem input contract §9a, §10 item 20; output contract §5c, §5d):
- *Sectors* are an optional part of a plenum that borders the core. Each loop named there has its own part of the plenum, an equal share of its volume with its own enthalpy; the pressure is common. Volumes are fixed, so that nothing is lost or made when borders move.
- *The mixing plane* between those parts and the core holds no water. It shares every loop's water among the assemblies so that each loop gives exactly its flow and each assembly gets exactly its own (TM (17.3a)). One number per plenum, the mixing width, blurs the borders. Above the core the same rule shares the assemblies' water among the hot legs.
- *A loop that runs backwards* takes water from the mixing plane below the core and gives it back above; one without flow has no sector. Both are the same equation.
- *Default widths for Zion: 0.2 below and above the core.* Below: the fit to ROCOM's run with four equal loops. Above: chosen equal; with one colder loop the hot legs then differ by 0.46 of what the cold legs do, against 0.5 in the tests the old mixing fractions came from (§8.3).
- *Steady state.* The operating state still gives the mean enthalpy that enters the core; the differences between assemblies come from the loops. The loop is therefore solved in every coupled pass when a plenum has sectors, no longer once at the end. This also holds for equal loops: a core whose quadrants differ in power sends different water to the hot legs.
- *Core's inlet loss* becomes a member of the core, since a common pipe would mix the sectors again. The Zion plant loses its pipe `core_inlet`; its 0.2 m of water returns to the lower plenum.
- *Metal* is a list of walls per component, each a slab in contact with the component's water on one side, insulated on the other, divided into layers; its heat goes to the water in the same step (TM (17.2b)). At steady state it has the temperature of its water, so steady results do not change. A wall wetted on both sides is two walls of half the metal. *Changed 2026-12-30 by the Captain:* the core takes walls too, baffle and core barrel, which touch the water of its bypass (was: every component but the core).
- *Heat transfer from water to metal* is a constant coefficient per wall, from Dittus-Boelter at full flow [OURS]. At a twentieth of the flow it would be 11 times smaller: a 6 cm pipe then follows its water in some 90 s instead of 8, still fast beside the minutes over which such a loop cools; a vessel wall is slowed by its own conduction either way.
- *Where the loops enter* is input, as the direction of each loop in the core map. For BEAVRS we take the directions usual for a four-loop Westinghouse vessel, cold legs at 67, 113, 247 and 293°, hot legs at 22, 158, 202 and 338° [OURS], approved by the Captain 2026-12-30 (§8.3).
- A plant without sectors and metal keeps its results bit for bit; so does a run without a plant.

*Trial before the freeze* (scratch script; loop 1's share at all 193 positions read from FLOMIX-R D10 Figs. 1-9, 1-11, 1-12, 1-14). Width 0.201 fitted to run 01 alone; the other runs are predicted. Root mean square miss in percentage points:

| ROCOM run | Loops | Width 0.2 | Width 0.5 | Perfect mixing | Highest share at 0.2, model / measured |
|---|---|---|---|---|---|
| 01 | four, equal (the fit) | 9.6 | 15.5 | 29.0 | 94.6 / 94.4 % |
| 08 | four, two of them ±10 % | 11.6 | 12.5 | 30.8 | 95.9 / 95.0 % |
| 09 | four, two of them ±20 % | 15.7 | 11.8 | 30.1 | 97.0 / 92.2 % |
| 07 | two, 135° apart | 16.0 | 8.9 | 30.1 | 100 / 91.2 % |
| 06 | two, 45° apart | 17.6 | 9.7 | 20.6 | 96.8 / 82.5 % |
| 05 | two, opposite | 33.4 | 24.9 | 29.1 | 100 / 92.0 % |

- *What the form cannot do.* With two opposite loops (05) the measured pattern is turned by some 43° from where the nozzles would put it, and at width 0.2 the model is worse than perfect mixing. With width and direction free every run is met within 6 to 9.4 points, so the shape holds and the direction does not follow from the nozzles.
- *The mixing is wider with fewer loops:* fitted run by run, 0.21 with four equal loops, 0.46 to 0.63 with two. Hence the second width of 0.5 for every result with unequal loops.
- *Three running loops* (added 2026-12-30, after the close; the map was overlooked before): run 04, one pump of four at rest, is in FLOMIX-R D10 Fig. 3.2-4. Width 0.2, chosen without it, misses it by 14.5 points, width 0.5 by 18.0, perfect mixing by 30.7. The report does not print how much water ran back through loop 4; with up to 45 % of a loop's flow the misses are 14.5 to 12.2 and 18.0 to 16.2. The CFD of the same report (FLUENT, 1.5 million cells, not independent of its mesh) misses by 12.3. The measured pattern is turned by 9 to 17° against ours.
- *Not covered:* natural circulation with cold water from one loop is outside the form as well.
- Fixed wedges around the core's centre in place of straight borders missed every run by 0.5 to 2.2 points more.

**Result.** The review gave two blockers, both corrected: a false message about the bypass beside an unusable description of the core, and the missing test of equal loops. The reference is met within 1e-9 with one loop 8 to 12 K colder and with a pump at rest, in each of 193 channels. The ROCOM misses are those of the trial. 1,000 steps keep the steady state within 2.2e-11 on both cores, also with a pump at rest.
A plant without sectors and metal, and every run without a plant, give the same bits as before.

BEAVRS on four Zion loops, 2 × 2 nodes per assembly (scratch script `build/interim/beavrs45.py`). Every run converged; Newton residuals of the loop below 1e-10, energy defects of a step below 2.4e-9 (core, as in 4.4) and 3.6e-10 (loop), 2.2 to 2.4 coupled passes per step.
Temperatures from enthalpy differences at 5.4 kJ/(kg K) at the inlet, 5.9 at the outlet.

*Pump of loop 1 at rest, steady,* 70 % power, 73 % flow. The resting loop brings 553 K water back above the core, where most of it goes into the hot leg beside it.

| Quantity | Width 0.2 | Width 0.5 |
|---|---|---|
| Hot legs 2, 3, 4 (K) | 599.8, 599.4, 591.4 | 599.0, 599.2, 592.4 |
| Cold legs 2, 3, 4 (K) | 568.4, 568.3, 565.5 | 568.1, 568.2, 565.8 |
| Coldest to hottest assembly inlet (K) | 2.8 | 1.7 |
| Power, half towards rising i over the other | −0.8 % | −0.5 % |
| Power, half towards rising j over the other | +1.4 % | +0.7 % |
| Critical boron (ppm) | 663.77 | 663.81 |

*One of four pumps trips at 1 s.* The loop turns round after some 40 s.

| Quantity | Scram, 0.2 | Scram, 0.5 | At power, 0.2 | At power, 0.5 |
|---|---|---|---|---|
| Largest spread of the assembly inlets (K) | 9.6 | 5.5 | 4.7 | 2.1 |
| Core flow after 60 s, over the start's | 0.712 | 0.712 | 0.740 | 0.741 |
| Flow of the tripped loop after 60 s | −0.142 | −0.142 | −0.159 | −0.159 |
| Power after 60 s | 0.039 | 0.039 | 0.944 | 0.945 |

*Heat load down by 10 % in 10 s,* pumps running. The metal takes up 2.2 GJ and slows the warming; the end is the same.

| Time (s) | Inlet, with metal (K) | Inlet, without (K) | Power, with | Power, without |
|---|---|---|---|---|
| 11 | +0.93 | +1.09 | 0.985 | 0.982 |
| 30 | +4.73 | +5.18 | 0.934 | 0.928 |
| 60 | +6.59 | +6.94 | 0.908 | 0.903 |
| 600 | +6.93 | +6.95 | 0.900 | 0.900 |

*All four pumps trip, scram, heat load down to 4 %:* natural circulation at 5.9 % of the flow after 600 s at 2.2 % of the power; by then the metal has given back 4.3 GJ, since more heat leaves than the core makes.
- *Channel heads* of the steam generators (§8.3) were added after these runs. The load change run again with them (converged, balances as above): the metal takes up 2.32 GJ instead of 2.24, and the inlet differs by less than 0.01 K at every time of the table.
- *Cost.* 210 to 270 s for 240 steps with sectors at 6 threads and three runs side by side, against 127 to 142 s alone at 8 threads in 4.4; not a like comparison.
- The spread at one tripped pump depends on the width by a factor of about two. ROCOM's run with three loops favours 0.2 (above; corrected 2026-12-30, was: no measured map exists).

### 4.6 Pressurizer

**Builds.** First the water properties, then the two regions, heaters, spray, relief valves, safety valves and relief tank (both added by the Captain, 2026-12-30), surge line, set points and schedules; the pressure as an unknown of the network; TM §16.1 and §17.3 rewritten.
- *Water properties.* The limit of 16.5 MPa came from the regions built so far: from 623.15 K and 16.53 MPa on, saturated water and steam belong to region 3 of IAPWS-IF97, whose equation gives
  pressure and enthalpy from density and temperature (release §7, Eq. (28), Table 30; border to region 2 by Eqs. (5), (6)); it is solved for density. The new limit is 20 MPa, for liquid, steam and
  saturation: above the reactor trip (16.55 MPa) and the safety valves (17.23 MPa), and below the critical point at 22.06 MPa, near which the properties change too steeply for a robust solver.
  States accepted today give the same result bit for bit. A run that passes 20 MPa stops and says so.
**Acceptance.** §5 rows: pressurizer rows, null transient again.

*Contract, frozen 2026-12-30* (TM §16.1, §17.3; problem input contract §9, §9a; output contract §5c, §5d):
- *A component of its own,* `pressurizer`, in the place of the pressure boundary, which stays for imposed pressure. A network has exactly one of the two.
- *Two regions,* water below and steam above, each with one enthalpy, at one pressure. Water that passes saturation boils off its excess, steam that passes it condenses its excess, at once. No heat passes between the regions otherwise, and the vessel's wall stores none [OURS]: so a compression is as stiff as it can be, and the slow return after it is missing.
- *Pressure.* Within a coupled pass the loop is solved at a trial pressure, the pressurizer takes the surge that comes out, and the two volumes must fill the vessel; the pressure is found by a secant iteration. Was: an unknown of the network's Newton system (§2.1). The core would then have to answer with derivatives by the pressure; the scalar iteration needs none, and with the slope kept from the last pass it takes two or three solves of the loop.
- *Heaters, spray and valves* are ramps between two pressures, taken at the end of the step: no jumps, no memory, one solution at any step length. The relief valves are shut at their set point and full at the pressure of their rated flow; the safety valves full 3 % above theirs; the backup heaters, on at 2185 psig, are off 7 psi above, the dead band of the Westinghouse manual (§10.2.5.5). Left out: the integral and rate parts of the pressure controller, the closing of the safety valves 5 % below their set point, the cut-off of the heaters at low level, back-pressure on the valves.
- *Spray* is water of the cold legs named in the input, as much as their pump drives: the flow at full opening times the leg's flow over its steady one, 0 to 1. It condenses steam until it is saturated itself, and joins the water with it.
- *Steady state.* Both regions are saturated at the operating pressure. What the heaters give there leaves as heat loss, constant from then on. The small steady spray (§8.3) is part of that loss and moves no water [OURS]: 17 of 208 kW.
- *Relief tank.* Water and nitrogen in a closed volume at one temperature; the steam condenses in the water. Its pressure is that of the nitrogen and of the water's vapour. At the set pressure the rupture disks break: from then on what comes in leaves, and the tank keeps its state.
- *Stops with a message:* the vessel full of water or without water, 20 MPa passed.
- *Knobs.* `schedules/pressurizer`: heaters, spray and relief valves by hand, as fractions of their capacity, each in the place of its set points.
- *Data.* 1080 ft³ of water and 720 of steam at full power (the Captain, 2026-12-30; were 624 and 1176, which belong to Zion's cooler water). Tank: 1800 ft³, three quarters water, at most 120 °F, disks at 100 psig (UFSAR Table 5.4-22; Westinghouse manual §3.2), nitrogen at 3 psig, the normal back-pressure.
- A run with a pressure boundary or without a plant keeps its results bit for bit.

*Changed while building, 2026-12-30.* (1) Water that leaves the vessel boils in the surge line as the pressure falls on: the surge line may hold water and steam in equilibrium, moving together, the model the core channels have; elsewhere in the loop steam still stops the run (TM §17.3). Decided by the Captain the same day, with 4.6-x1 for the rest of the loop. (2) The pressure is found with the vessel's own balances, exact, and a linear answer of the loop, in place of a secant iteration. (3) The spray follows the flow of its legs at the end of the step; it leaves the cold legs of loops 1 and 2, as at the SNUPPS plant (OSTI 6980402), since no source gives Zion's [OURS].

**Result** (2026-12-30). BEAVRS at hot full power on four Zion loops with sectors, metal and the pressurizer; every step converged unless said, energy defects at most 2.4e-9 (core, at the production fuel rod tolerance) and 2.1e-10 (loop), volumes within 1.6e-10.

| Run | Pressure (MPa) | Water in the vessel (m³) | What happens |
|---|---|---|---|
| Load +10 % in 10 s | 14.78 to 15.51, steepest −0.031 per s (hand bound 0.17) | 30.6 to 23.3 | Backup heaters on; power settles at 1.102 |
| Load −10 % in 10 s | up to 16.22 | to 37.2 | Spray full; relief valves open slightly for 15 s, at most 8.6 kg/s |
| One pump trips, scram | 15.02 to 16.23 | | Relief valves at most 12.2 kg/s |
| Whole load lost in 0.5 s, no scram | past 20 after 8.5 s: the run stops by name | 44.7 | Relief and safety valves fully open |
| The same with a scram after 1 s | peak 17.48, then held at the relief valves | full after 91 s: the run stops by name | Safety valves take the peak; without a heat sink the water swells until the vessel is full |

The Westinghouse manual (§10.2) expects the spray alone to hold a load drop of 10 %. Ours opens the relief valves a little: its plant has rods on automatic control and a steam dump, we have neither (P10). With the pressure imposed the core does nearly the same (+10 %); the pressurizer about doubles the run time, by the extra solves of the core.

### 4.6-x1 Steam in the loop

Decided by the Captain, 2026-12-30: the loop refused steam by choice ("boiling only inside the pressurizer", §7), not for want of a model. It gets that of the core channels, water and steam in equilibrium at one speed, in every cell; the output counts the cells with steam at every level and names the place with most steam, and the run says so and names where it first appeared. Not right in it, and said where it is reported: a bubble that collects in the upper head, the head a pump loses in steam, steam that rises faster than the water.
**Acceptance.** Without steam every result keeps its bits. The balances of a step hold with steam, 1e-9; the density of the mixture against its closed form; steam in a hot leg, the upper head and a pump each end a run neither by an error nor in silence; steam alone, without water, still stops the run.

**Result** (2026-12-30). Under falling pressure hot legs, upper plenum and then the pump boil on the small network, down to 5.5 MPa in three to four Newton steps each; back at 0.25 MPa/s the steam is gone, all balances within 1e-9. A return at 0.5 MPa/s from a loop that boils nearly everywhere finds no solution and ends the run with that reason. Without steam six runs of the second core with its plant are bit-identical with 4.6.

### 4.7 Boron through the loop

*Decided by the Captain, 2026-12-30:* the knob is the charging flow and the boron of the charged water, both over time; the uniform boron change stays as a second choice, not both in one run. The heat of charging and seal water counts, also at the steady state. The pressurizer's water has its own boron: surge and spray bring it, steam carries none. Runs to show: 30 minutes of clean water at constant heat load, and the same with borated water. Data approved: charging 55 gal/min (3.47 kg/s) at 533 K (500 °F), seal water 5 gal/min (0.32 kg/s) into each pump at 328 K (130 °F), letdown at the temperature of its cold leg; borated water 7000 ppm (4 % boric acid by weight); Westinghouse manual §4.1 (ML11223A214). Input and output in SI.

**Builds.** TM (15.14) in the core channels, with boron per channel at the inlet, and (17.3) in the loop; charging and letdown of TM §17.7, equal flows, so that the pressurizer level is not controlled; boron per node in the cross sections.
Uniform boron stays available. The boron of a run that holds the power by boron stays uniform.
**Acceptance.** §5 rows: boron front, boron mass, dilution, uniform boron unchanged.

*Changed while building, 2026-12-30.* (1) The schedule of the charged boron may start later than the run: until then the charged water has the loop's own boron, which a boron search only finds. (2) A node takes the boron of its cell's water, not the mean with the cell below, so that what the core sees is what the balance holds (TM §15.7).

**Result** (2026-12-30). BEAVRS at hot full power, critical at 627.7 ppm, on four Zion loops with sectors, metal, pressurizer and charging; heat load constant, no operator acting. The charging takes 1.94 MW from the steam generators at the steady state. Core, loop and pressurizer hold 156.3 kg of boron in 249 t of water; boron balances within 4e-12 per step, loop energy within 1.4e-10.

| Clean water, after | 2 s | 1 min | 10 min | 30 min |
|---|---|---|---|---|
| Boron entering the core, mean (ppm) | 627.68 | 626.80 | 618.98 | 602.51 |
| lowest and highest assembly inlet (ppm) | 627.54, 627.73 | 626.15, 627.14 | 618.31, 619.33 | 601.84, 602.86 |
| Boron in the pressurizer (ppm) | 627.75 | 627.59 | 609.94 | 585.36 |
| Core inlet enthalpy (kJ/kg) | 1306.2 | 1308.4 | 1334.2 | 1380.4 |
| Water in the pressurizer (m³) | 30.6 | 30.8 | 36.7 | 48.5 |

- *Clean water.* First sign at the core after 2 s (hand estimate 3 s); 0.84 ppm per minute over 30 minutes, against 0.91 by the estimate of §5.1 taken at 628 ppm, which leaves out part of the water. The power rises by 0.4 % only: the heat load holds it, and the core gets hotter until its temperature takes back the reactivity. The pressurizer is 95 % full at the end; the spray holds 15.71 MPa and thins the water there with condensed steam.
- *Borated water, 7000 ppm.* The boron rises by 9 ppm per minute. The core cools at constant load, the water shrinks, and after 270 s, at 11.4 MPa and 0.91 of the power, the pressurizer is empty: the run stops there by name and not after 30 minutes. An operator would lower the load or pull rods.
- *Mixing width 0.5* in the place of 0.2, after 1 min: lowest and highest inlet 626.52 and 626.96 instead of 626.15 and 627.14; the mean is the same.
- *Refinement.* With steps half as long the first minute changes by at most 0.02 ppm, at the lowest inlet when the front arrives; with steps twice as long by at most 0.033 ppm there, and by 0.009 ppm after 30 minutes. No refinement in space was run: the front is smeared by the cells of leg and downcomer (TM §15.7).

### 4.8 Scenarios and milestone gate

**Builds.** The scenarios of §5.1 on BEAVRS with the Zion loops, and each knob on the second core with its own loops; run times; the gate. Added by the Captain, 2026-12-30: from hot zero power to full power in one run, all knobs following schedules written beforehand, as the sixth scenario of §5.1; its estimates are written there before the first run. It is the part of project plan P15 that needs no new engine code. As the seventh scenario (the Captain, the same day): borated water with the heat load lowered along with it, for the full 30 minutes that the run of 4.7 did not reach; its estimates too are written before the run. The step of bank D in the rod scenario is chosen to be worth about 100 pcm, from its computed worth, and its estimate is written before the run.
**Acceptance.** §5.1, §5.2 and §6.

*Contract, frozen 2026-12-30, before any run of 4.8:*
- No engine code changes but one, asked for by the Captain on 2026-12-31 to follow the runs in real time: `urus --progress <file>` writes a line per accepted step (output contract §2a), and `tools/comparisons/live_view.py` draws it in a browser. No result changes by it. (Was: none.) The scenarios are `tools/comparisons/plant_scenarios.py`, the startup tests `tools/comparisons/plant_tests.py`, both in the repository with tests, so that every number can be repeated.
- The estimates are those of §5.1, made precise there. The states they rest on (rod worth, coefficients, critical boron against power and along the rise) are solved first, without a plant, by the command `basis`.
- *Startup tests* (§5.2), added on the Captain's question whether nothing measured exists for such simple exercises. It does: Salem 2, McGuire and Catawba, four-loop plants of the same maker, and three points of Zion's own test. The limits were proposed to her before any run and before the curves were read; she supplied the documents.
- Runs with unequal loops also at mixing width 0.5: one pump tripped, clean water. The rise to full power has unequal loops only in its first eleven minutes and is run at 0.2 alone.
- `PrimaryLoop` changes nothing and keeps its status; `Knobs` and `KnobSchedule` are finished here.

*Changed after first results, 2026-12-31, estimates untouched.* (1) The input of the rise asked by default for power held by boron, which a plant refuses; corrected before it had run. (2) The four runs of the second core were first made at its critical boron, 1300 ppm, then at 600 ppm; the pump trip with the load at 60 % there gave way to a pump slowed to 80 % with the load at 90 %. (3) At the review: the tool had judged the least water in the pressurizer of the borated run by a range of 5 to 25 m³ that this plan never set; by its rule of 30 % the row is missed, and the tool now judges it so. Both results are below.

**Result, startup tests** (§5.2; every run converged, energy defects of a step below 6e-10).

| Pumps tripped | Plant | Largest miss in 10 s, of the starting flow | Limit 5 % | The same with 10 % less inertia, not adopted |
|---|---|---|---|---|
| 4 of 4 | Salem 2 | +3.7 % | met | +1.5 % |
| 4 of 4 | McGuire, Catawba | +4.6 % | met | +2.1 % |
| 3 of 3 | Salem 2 | +3.7 % | met | |
| 3 of 3 | McGuire | +4.1 % | met | |
| 1 of 4 | McGuire, Catawba | +2.5 % | met | |
| 1 of 3 | McGuire | +2.5 % | met | |
| 2 of 4 | Salem 2 | +5.9 % | **missed** | +4.7 % |
| 2 of 3 | Salem 2 | +5.8 % | **missed** | +4.2 % |

- *Coastdown:* 6 of 8 met. Every miss has the same sign: our flow falls too slowly. RETRAN's authors found the same and lowered the pump's inertia by 10 %; that would halve our miss with all pumps tripped and bring the two failed tests inside the limit, 4.7 and 4.2 %. A friction torque, which we leave out (Proposal 7), would act the same way [INFERENCE]. With all four pumps the pass against McGuire is narrow: 0.4 points, less than the ±1 of reading the curve. **Open, for the Captain:** whether to change either.
- *Natural circulation:* rise 34.8 °F at 2.89 %, against about 40 (limit 20 %): met. Flow in per cent of nominal: 5.12, 6.28 and 6.63 against Zion's own 5.00, 5.99 and 6.65; 5.38 against Salem's 5.22 at 2.89 %; 0.1 to 0.6 above Salem's other points. McGuire and Catawba at about 3 %: 35.6 °F against 26 and 29.3. Our water settled some 15 °F colder than Salem's.

**Result, scenarios** (every BEAVRS run converged; energy defects at most 2.3e-9 in the core, 3.0e-10 in the loop, boron 3.9e-12; no table clamped).

| Scenario | Quantity | Engine | Estimate | |
|---|---|---|---|---|
| Load +10 % | Heat missing per kelvin after 1 min (MJ/K) | 1589 | 1106 to 2000 | met |
| | Delay from the tubes to the core (s) | 7.5 | 6.8 | met |
| | Steepest fall of the pressure (MPa/s) | 0.031 | at most 0.17 | met |
| | Power over load; inlet at the end (K) | 1.000; −7.3 | 1; −8.6 | met |
| All pumps tripped | Half the flow after (s) | 13.0 | 12.6 | met |
| | Natural circulation after 15 min (kg/s); rise over the core (K) | 913; 13.9 | 838; 15.2 | met |
| One pump tripped | Core flow; flow of a running loop | 0.692; 0.992 | 0.73; 1.11 | met |
| | Flow of the stopped loop | −0.208 | −0.41 | **missed** |
| | Power over load | 1.001 | 1 | met |
| Clean water | Fall of the boron (ppm/min); half the front (s) | 0.841; 2.3 | 0.757; 2.0 | met |
| Bank D to step 170 | Lowest power; power over load at the end | 0.942; 1.000 | a dip; 1 | met |
| | Inlet at the end (K) | −5.3 | −6.0 | met |
| | Power with the inlet held | −7.1 % | −7.4 % | met |
| Zero to full power | Power over load; flow over the full one at the end | 1.000; 0.995 | 1; 1 | met |
| | Largest distance of power and load on the way (% of full power) | 0.9, after 0.55 h | not estimated | listed |
| | Inlet over 48 h (K) | −3.3 to +4.3 | within 10 | met |
| | Boron off the programme (ppm); xenon over the programme's | at most 2.2; 1.001 | 10; 1 | met |
| | Water into the pressurizer (m³) | 11.7 | 14.7 | met |
| Borated water, load lowered | Boron after 30 min (ppm); fission below 5 % after (s) | +247; 594 | +226; 585 | met |
| | Inlet at the end (K) | +9.5 | within 6 | **missed** |
| | Least water in the pressurizer (m³) | 23.7 | 16 | **missed** |

- *Stopped loop:* the estimate was wrong. The pressure over the core, some 56 kPa, drives water back through the loop (414 kPa at full flow) and the standing pump (1.40 of 608 kPa, Table A.41): 21 %. Without the pump, 37 to 39 %: it had been left out. The steady loop of 4.5 with a pump at rest gives 21.8 % (931 of 4271 kg/s, read from its output 2026-12-31).
- *Borated water:* the core shut down as expected, but the load written beforehand reached the decay heat some two minutes before the core's heat did: after 10 min 4.5 % against 7.0 %, of which 4.4 points fission that delayed neutrons still carried. The inlet rose by 17 K at 12 min and came back to +9.5 K. The warmer water also keeps the pressurizer fuller: 23.7 m³ at the least, 28.0 at the end, against 16. The run reaches its 30 minutes, the pressurizer neither full nor empty.
- *Mixing width 0.5:* the numbers above change by less than 0.1 %. The assemblies' inlets differ by at most 3.1 K with one pump tripped, against 7.3 K at 0.2; at the end 1.9 against 3.1 K.
- *Second core at 600 ppm:* 7 of 8 signs as expected. Load −2 %: inlet +1.8 K, power −1.3 %. Pump a to 80 %, load −10 %: core flow −11.8 %; the other pump gains 0.6 % at first and ends 1.6 % *below* its start in mass, since its water warms and thins: **missed**, the estimate had forgotten the density. Clean water −1.1 ppm, power +0.6 %. Bank AIC 12 steps in: power −0.25 % at the lowest, inlet −0.18 K.
- *Second core at 1300 ppm, first runs:* with so much boron warmer water *adds* reactivity, +11 pcm/K (steady states 10 K apart; −10 at 600 ppm). A load 2 % lower raised the power by 2.9 % in a minute, against the expected sign: **missed**. With one pump tripped and the load at 60 % the power rose to 1.19 until the pressurizer was full and the run stopped by name after 22 s. The same trip at 600 ppm was stopped by hand at 33 s: as the hottest channels boil, a step takes 10 s and more (clean-up list C31). So no pump trip has run to its end on the second core; on the smaller verification core one does, in `tests/end_to_end/second_core_test.cpp`, and the second core's pump knob is shown by the pump slowed down.
- *Run times* at 4 to 6 threads, three runs side by side: 14 to 32 min for 520 steps with a loop, 4 min without; the rise 48 min for 830 steps at 12 threads.
- No refinement of the scenarios in time or space was run; the orders of convergence rest on the verification cases.


## 4. Contract freeze and status flips

As milestone 2 plan §4. The plant document and the output are additive in format version 3 if they can be; otherwise a new version. This milestone finishes
`Knobs`, `KnobSchedule`, `Coupling` and the loop part of `BalanceChecks`. `CoreThermalHydraulics` stays open for two-phase flow (milestone 5).

## 5. Benchmarks, references and tolerances (proposed)

Verification cases run at the verification tolerance. A tolerance marked (freeze) is fixed at its sub-milestone's freeze, from the reference script, before the engine's result is known.

| Case | Sub | Reference | Tolerance | Justification |
|---|---|---|---|---|
| Runs without a loop | each | The engine at the milestone's start | Bit-identical but for new datasets | §2 |
| Module borders | 4.1 | A wrong include added in a test tree | The CI step fails and names it | §2 |
| Plant input | 4.1 | Each rule of the plant document broken once | One diagnostic naming the place | Coding standards §4 |
| Steady loop | 4.2 | `primary_loop.py`: the ring solved as TM §17.8 writes it, by another method | 1e-9 relative in every temperature, flow and pressure | Two solutions of one set of equations, each to 1e-12 |
| Pump curve | 4.2, 4.4 | Rated point; the two branches where they meet; tabled points | Exact at the points; no jump at the meeting point | Linear interpolation |
| Steam generator | 4.2 | (17.7) by bisection, with a cell cut off at low load | 1e-10 relative; the heat removed equals the heat load to round-off | One monotone equation |
| Four loops as one | 4.2, 4.3 | Four equal loops against one merged loop, steady and through a load change | 1e-9 relative | The same equations, four times |
| Zion check | 4.2 | Zion's own flow, temperatures and power (§8.2) with a plain heated channel as its core | Pump speed within 10 % of the rated speed. Changed 2026-12-29 by the Captain, after the result (0.941) was known; was 5 % | The two sources for the vessel's losses, 251 kPa (BEMUSE) and 359 kPa (UFSAR), differ by 108 of some 600 kPa in the whole loop, 9 % in speed; the 5 % came from UFSAR's losses alone (+4 % against the rated head, §8.4) |
| Null transient | 4.3 | The steady plant after 1,000 steps, verification core and second core | 1e-9 relative in power, inlet temperature and flow | As milestone 3 plan §5 |
| Transit through a pipe | 4.3 | A step of the inlet temperature: ρV/W | Mean delay 1e-3 relative; spread that of N mixed cells in series; order 1 ± 0.2 in cells | TM §17.9; small step, so that the density is nearly constant |
| Mixing in a plenum | 4.3 | An exponential with ρV/W | Order 1 ± 0.1 in the step | Closed form |
| Fluid inertia | 4.3 | Pump head removed, one loss coefficient, constant density: W₀/(1 + t/t_h), TM §17.9 | Order 1 ± 0.1 in the step | Closed form |
| Loop energy and mass | 4.3 | TM §17.9: heat in and out, surge flow, change of the content | 1e-9 relative, each step and over the run | Sums that telescope |
| Step refinement | 4.3 | Second core, load change, steps halved four times | Order 1 ± 0.2 | Implicit Euler |
| Long steps | 4.3 | Steps of 1 h, some 300 loop transits | Converged, in at most twice the Newton iterations of a 1 s step | The failure of critique T-2 |
| Repeated step; thread count | 4.3 | A step rejected and taken again; 1, 2, 4 and 8 threads | Bit-identical | Milestone 3 plan §2 |
| Rotor coastdown | 4.4 | Hydraulic torque proportional to speed squared, no fluid inertia: N₀/(1 + t/τ) | Order 1 ± 0.1 in the step | Closed form |
| Stopped pump | 4.4 | Speed to zero at a given flow, forward and reversed | Head continuous; limits at rated flow −0.96 and +1.40 of the rated head (Table A.41) | TM §17.4, critique T-7 |
| Reversed loop | 4.4 | `primary_loop.py`: one of four pumps held at rest, steady | 1e-9 relative in every flow | As the steady loop |
| Natural circulation | 4.4 | `primary_loop.py`: gravity head against losses at 2, 3 and 5 % of full power, pumps stopped | 1e-8 relative; the flow rises as the cube root of the power within 5 % | The balance; the cube root holds when losses go with the flow squared and densities change little |
| Sector balance | 4.5 | Every loop gives its flow and every assembly gets its own: random flows, some reversed, some zero, one to six loops | 1e-12 of the core flow; the energy carried across likewise | Both conditions define the shares |
| Sector limits | 4.5 | Equal cold legs; width 1e6; four loops 90° apart at width 0.01 | Same water everywhere, 1e-12; perfect mixing, 1e-5 of the difference; each assembly off a border by 0.1 core radii holds more than 0.999 of its own loop's water | Closed forms |
| Sector reference | 4.5 | `primary_loop.py`: Zion with one loop 10 K colder and with one pump at rest, shares by another method, core channels of given heat | 1e-9 relative in every temperature and flow | As the steady loop |
| Vanishing loop | 4.5 | One loop's flow through zero from 1e-3 to −1e-3 of the core's | Every assembly's inlet enthalpy changes by less than 2 % of the loops' difference | No jump when a sector closes |
| ROCOM maps | 4.5 | Loop 1's share at 193 positions, FLOMIX-R D10, runs 01, 04, 06, 07, 08, 09 at width 0.2 | Root mean square 18 points at most; run 05 reported, not judged | **Set with the trial's results known** (§3 4.5), so it guards the code and proves nothing new |
| Metal | 4.5 | A thin wall: the exponential of two heat capacities; a thick wall: the series solution of a slab | Order 1 ± 0.1 in the step; 2 % in the wall's heat from 30 s on, with layers of 5 mm (3 cm was planned: 20 % off after a minute) | Closed forms |
| Region 3 of the water properties | 4.6 | The release's verification values, Table 33 and those of Eqs. (5), (6) | All printed digits | IAPWS R7-97(2012) |
| Saturation above 16.53 MPa | 4.6 | Pressure and Gibbs energy of water and steam at the saturation line, Eq. (30), up to 20 MPa; both sides of the borders between regions | Within the inconsistencies the release states for its regions (freeze) | The release's equations meet at their borders only to a stated tolerance |
| Water below the old limit | 4.6 | The properties before the change, over the old range | Bit-identical | Earlier results must not move |
| Pressurizer at saturation | 4.6 | Steam let off with no surge: total mass, energy and volume of a saturated mixture with IAPWS-IF97, solved by another path | 1e-8 relative in pressure | As the pressure falls water boils and steam condenses, so both stay saturated and the three totals decide the state. Heating would not do: rising pressure superheats the steam |
| Steam compressed | 4.6 | Water surges in, no condensation, no spray: the isentrope of the steam | Order 1 ± 0.1 in the step | Closed form through the steam's entropy |
| Pressurizer mass and energy | 4.6 | In and out against the change of the content, spray, heaters and valves at work | 1e-10 relative | Sums that telescope |
| Spray into saturated steam | 4.6 | The condensate against the heat the droplets need | 1e-12 relative | Closed form |
| Relief tank | 4.6 | Steam into water and nitrogen against the total energy and the gas law; the disks | 1e-10 relative | Closed form |
| Pressure and loop together | 4.6 | Heat load change with the pressurizer: energy and mass of loop, core and pressurizer together | 1e-9 per step | Sums that telescope |
| Set points | 4.6 | Heater power, spray and valve flow at pressures below, at, between and above each set point | Exact | Arithmetic |
| Loop with steam | 4.6-x1 | Pressure let down until hot legs, plena and pump boil, and back: mass and energy per step; density against $1/\rho=v_f+x(v_g-v_f)$ | 1e-9; 1e-12 | Sums that telescope; closed form |
| Loop without steam | 4.6-x1 | Every result of 4.6 | Bit-identical | Nothing may move where nothing boils |
| Boron front | 4.7 | A step of boron through a pipe and a channel | As the transit row | TM §15.7 |
| Boron mass | 4.7 | Injected less removed less the change of the content | 1e-10 relative | Linear sums |
| Dilution | 4.7 | A well mixed loop without upper head: C₀ exp(−W t/M), W the letdown, all that comes in | 2 % after one tenth of M/W (freeze) | The loop turns over some 370 times in that time |

### 5.1 Scenarios and their hand estimates

BEAVRS core, hot full power, 3411 MW, 17,083 kg/s, Zion loop. The engine must show the stated sign; a number must agree within 30 % unless the plan is amended
before the run. The estimates use the data of §8 and the masses of §8.4.

*Made precise at the freeze of 4.8, 2026-12-30.* The first five knobs were already run in 4.4 to 4.7, so their results were known in outline when the lines marked † were written; they guard the code more than they test it. Scenarios six and seven, the rods and all of §5.2 had not been run.

| Knob | Scenario | Estimate |
|---|---|---|
| Heat load | +10 % in 10 s, rods still | At first 341 MW are missing from water that stores 1106 MJ/K: the mean coolant temperature falls by 0.31 K/s if the power stays, by 0.21 K/s if all the metal kept pace; the engine must lie between. The core sees the cold front after about 5 s (from the tubes' outlet). The power then rises until it equals the load, with no rod moved, at a lower temperature |
| the same, pressure | | The loop's water shrinks by 0.89 m³ per kelvin, so at most 0.28 m³/s leave the pressurizer and the pressure falls by at most 0.17 MPa/s; boiling in the pressurizer makes it less |
| Pump speed | All pumps tripped, reactor scrammed | The rotor holds the flow: Iω₀/T₀ = 12.0 s, so half the flow after about 12 s; the water's own inertia is worth 0.6 s only. At 3 % decay heat the end is natural circulation: 960 kg/s, 5.6 % of full flow, 20 K rise over the core |
| Pump speed | One pump of four tripped, the others at speed, power reduced by the heat load | Steady end: 73 % of the core flow; 111 % in each running loop; the stopped loop runs backwards at 41 %. The sectors of the running loops close over that of the stopped one |
| Boron | Clean water at 4.7 kg/s into the cold legs | M/W_ch = 11.5 h; at 900 ppm the boron falls by 1.3 ppm per minute. First sign at the core after about 3 s |
| Rods | Bank D from step 207 to 170 in 31 s, heat load constant | Worth −98 pcm (steady states, frozen xenon). The power dips and returns to the load within 1 %; the inlet settles 6.0 K colder, by the coefficient of −17 pcm/K for the inlet at constant power. With the inlet held the power stays 7.4 % low, by 13.3 pcm per per cent of power |
| All, rising | From hot zero power (25 MW, pump 1 at rest, bank D at step 100, pressurizer a quarter full) to full power: pump 1 started after 10 min, load up from 0.5 to 6.5 h, bank D to step 207 from 0.5 to 3.5 h, boron following the xenon until 48 h | The boron needed at an inlet of 560 °F is found beforehand with the power held by boron and no plant: 896 ppm at the start, 810 at full power, 647 after 48 h. The charged water that brings it there follows from one mixed volume of 240 to 231 t. Power within 1 % of the load, flow within 5 % of the full one, inlet within 10 K of its start at every time, boron within 10 ppm of the programme, xenon at the end within 3 %; 14.7 m³ enter the pressurizer (16.5 K of mean temperature) |
| Boron and heat load | Water of 7000 ppm from the start, the heat load lowered along with it, 30 minutes, xenon frozen | With full-power xenon the core needs only 87 ppm more to be critical at zero power, and 0.15 ppm/s come in: the fission power is below 5 % after 585 s, and what is left is decay heat. The load follows that power and the 36 GJ that fuel, water and metal give up. Boron +226 ppm after 30 min; inlet within 6 K of its start; the pressurizer falls to about 16 m³ and does not empty |

† *Heat load:* the metal is 746 MJ/K since 4.5, not 501, and hot water from the pressurizer adds some 150: the heat missing per kelvin after 60 s lies between 1106 and 2000 MJ/K. Delay from the tubes: 5.0 s of path and 1.8 s, half the time in the tubes, 6.8 s. End: inlet 8.6 K colder at +10 %.
† *All pumps:* half the flow 12.6 s after the trip; the end by the cube root of the heat carried, from 960 kg/s and 20 K at 3 %. † *Clean water:* 0.76 ppm per minute at 628 ppm with all water of loop and head (235 t); half of the front at the core after 2.0 s (downcomer, then the lower plenum as a mixed volume).
*Second core:* load, one pump, clean water and rods, each by its sign.

The charging flow of 4.7 kg/s (75 US gallons per minute) and where it enters: §8.3 (sourced 2026-12-29).

### 5.2 Startup tests of like plants

| Test | Measured | Limit | Justification |
|---|---|---|---|
| Pump coastdown at 556 °F, almost without power: 4 of 4, 2 of 4, 3 of 3, 2 of 3 pumps tripped (Salem 2); 4 of 4, 1 of 4, 3 of 3, 1 of 3 (McGuire 1, 2, Catawba 1) | Core flow over its start for 10 s, at every full second. Salem 2 startup report (ML18086A357), Figs. 3.3.1 to 3.3.4, corrected there for the delay of the sensors; ML010040120, Figs. 5.3.1-4, -7, -9, -11, mean of the units. Read by eye, about ±0.01 | 5 % of the starting flow | RETRAN, its pump's inertia lowered by 10 % to meet one of these tests, came within 2 to 2.5 % in core flow and 5 % in loop flow (§5.3.1 there). We tune nothing |
| Natural circulation at 2.89 % of 3411 MW, all pumps tripped | Rise of the loops' temperature about 40 °F (Salem 2, §6.1) | 20 % | The power by flux map and by the steam generators, 2.89 and 2.56 %, differ by 12 %; the rise is printed as "approximately" |
| The same, flow and rise at other powers | Salem 2 and Zion 1 (1973), Fig. 6.0.1; McGuire 1 and Catawba 1, ML010040120 Fig. 5.3.2-1 | Listed | Scatter of the points; powers there "very approximate" |

What they do not show: none is BEAVRS's plant, and Zion's own points are listed only. Pipe diameters are Zion's (Salem report Table 6.1); the pumps' inertia at Salem, McGuire and Catawba was not found and is taken as Zion's 82,000 lb ft², which D. C. Cook and Farley also print [INFERENCE]. No test of rods or boron in a running loop was found.

## 6. Gate

As milestone 3 plan §6, and the BEAVRS and NEACRP comparisons repeated and recorded (the Captain, 2026-12-30). Two measured exercises (§5.2) are set beside like plants; no other row rests on a comparison with a plant, and the record says so. (2026-12-30; was: no row does.)

## 7. Risks

| Risk | Consequence | Mitigation |
|---|---|---|
| Core solves dominate the time | Slow transients | Derivatives reused; cost measured in 4.3 before 4.4 starts |
| The core's answers make Newton's method stall near boiling or at low flow | Steps not converged | Damping; step halving (TM §18.5); reported, never accepted in silence |
| Natural circulation at low flow leaves the friction correlation's range | Flow off by some per cent | Counted and reported, as everywhere; most of the loss is form loss |
| The general solver grows beyond what the loop needs | Late milestone | §2: closed list of components; boiling only inside the pressurizer (lifted by the Captain, 2026-12-30: 4.6-x1) |
| Flow near zero while a loop turns round | Newton's method jumps between the two sides | The upstream side blended over a narrow band around zero flow, its width shown not to matter |
| Mixing widths come from another plant type, and mixing is wider with fewer loops | Wrong tilt with unequal loops | Every such result at widths 0.2 and 0.5; none claimed as Zion's or BEAVRS's |
| The milestone is larger than the first draft | Late | 4.1 to 4.4 are useful without 4.5 and 4.6; each closes by itself |
| Xenon swing (C18) changes with the loop | An old finding is revised | Repeated after 4.3, recorded in the clean-up list |

## 8. The Zion data set (for approval)

Reference point: Zion at full power, 3250 MW, 15.5 MPa. Heights are measured from the bottom of the heated fuel. "Per loop" values are for one of four.

### 8.1 Sources

| Short name | Document |
|---|---|
| UFSAR | Zion Station, Updated Final Safety Analysis Report, volume 3: <https://www.nrc.gov/docs/ML0813/ML081370016.pdf> (`Resources/ML081370016.pdf`) |
| BEMUSE | NEA/CSNI/R(2008)6/VOL2, large-break benchmark on Zion: <https://www.oecd-nea.org/upload/docs/application/pdf/2021-03/csni-r2008-6vol2.pdf> (`Resources/th/`) |
| FLECHT | NUREG/CR-2401, Tables 4-1 to 4-3: a Westinghouse four-loop plant (SNUPPS) of the 3411 to 3425 MW class, not Zion itself: <https://www.nrc.gov/docs/ML0707/ML070750043.pdf> (`Resources/ML070750043.pdf`) |
| MSLB | NEA/NSC/DOC(99)8, a Babcock & Wilcox plant; for the mixing in the vessel (§5.1 there), else for comparison only (`Resources/th/`) |

### 8.2 Values

| Quantity | SI value | Printed value | Source |
|---|---|---|---|
| Thermal power | 3250 MW | 3250 MW | BEMUSE A.1 |
| Total coolant flow | 17,010 kg/s | 135.0e6 lb/h | UFSAR 5.1-1 |
| Vessel inlet, outlet temperature | 549.93 K, 585.48 K | 530.2, 594.2 °F | UFSAR 5.1-1 |
| **Pipes, per loop** | | | |
| Hot leg inner diameter, length | 0.7366 m, 6.86 m | 29 in; 6.86 m | UFSAR 5.4-13; FLECHT 4-3 |
| Pump suction leg | 0.7874 m, 11.3 m | 31 in; 11.3 m | same |
| Cold leg | 0.6985 m, 8.39 m | 27.5 in; 7.47 m once, 8.69 m three times, the mean | same |
| **Heights** | | | |
| Hot and cold leg centre | 5.224 m | 5.224 m | FLECHT 4-3 |
| Lowest point of the suction leg, centre | 2.024 m | 2.024 m | same |
| Bottom of the steam generator plena; of the tube sheet | 5.694 m; 7.291 m | same | same |
| **Steam generator, each** | | | |
| Tubes; outer, inner diameter | 3388; 22.23 mm, 19.69 mm | 0.875 in, wall 0.050 in | UFSAR 5.4-2 |
| Heat transfer area, outside | 4784.5 m² | 51,500 ft² | same |
| Primary volume | 30.58 m³ | 1080 ft³ | same |
| Heat removed | 812.4 MW | 2772e6 Btu/h | same |
| Steam temperature | 536.65 K | 506.3 °F | same |
| **Pump, each** | | | |
| Rated head, flow | 81.38 m, 5.520 m³/s | 267 ft, 87,500 gal/min | UFSAR 5.4-1 |
| Rated speed | 124.62 rad/s | 1190 rpm | same |
| Inertia of pump and motor | 3455 kg m² | 82,000 lb ft² | same |
| Water volume | 1.586 m³ | 56 ft³ | same |
| Head and torque curves | dimensionless | Tables A.41, A.42, octants 1 to 4 | BEMUSE, from RELAP5's Westinghouse pump |
| **Vessel** | | | |
| Water below the core (lower plenum) | 29.73 m³ | 1050 ft³ | UFSAR 5.3-1 |
| Water in the active core (check only; the engine has its own core) | 18.83 m³ | 665 ft³ | same |
| Total water in the vessel | 140.0 m³ | 4945 ft³ | same |
| Downcomer flow area | 4.84 m² | 4.84 m² | FLECHT 4-2 |
| Upper plenum flow area, length | 11.10 m², 2.13 m | same | FLECHT 4-2, 4-3 |
| Flow through the upper head at full flow | 22.2 kg/s | 22.2 kg/s | BEMUSE A.5 |
| **Pressurizer** | | | |
| Water, steam volume at full power | 17.67 m³, 33.30 m³ | 624, 1176 ft³ | UFSAR 5.4-22 |
| Inner diameter | 2.134 m | 84 in | same |
| Heaters; largest spray | 1800 kW; 0.0505 m³/s | 1800 kW; 800 gal/min | same |
| Surge line inner diameter | 0.2842 m | 11.188 in | UFSAR 5.4-13 |
| Operating pressure | 15.51 MPa | 2235 psig | UFSAR 5.1-2 |
| Proportional heaters: begin, full; backup heaters on | 15.61, 15.41; 15.17 MPa | 2250, 2220; 2185 psig | same |
| Spray: begins, full | 15.68, 16.03 MPa | 2260, 2310 psig | same |
| Relief valves: two, open at; flow | 16.20 MPa; 26.5 kg/s | 2335 psig; 210,000 lb/h at 2350 psig | UFSAR 5.1-2, 5.4-23, per valve: both together 420,000 lb/h (UFSAR volume 4, from a search excerpt, 2026-12-30) |
| Safety valves: three, open at; flow each; full at 3 % above, closed again 5 % below (the last two: Westinghouse manual) | 17.24 MPa; 52.9 kg/s | 2485 psig; 420,000 lb/h | UFSAR 5.4-23; Westinghouse manual §3.2 Table 3.2-4 the same |
| **Pressure drops at full flow** (the report calls them estimated) | | | |
| Hot leg; steam generator; suction leg; pump discharge leg; vessel | 20.7; 207.5; 17.9; 26.2; 358.5 kPa | 3.0; 30.1; 2.6; 3.8; 52.0 psi | UFSAR 5.3-2 |
| **System volume** with pressurizer (check only) | 359.9 m³ | 12,710 ft³ | UFSAR 5.1-1 |

### 8.3 Derived by us [OURS]

| Quantity | Value | How |
|---|---|---|
| Mean tube length | 20.23 m | Heat transfer area over tubes and outer circumference. FLECHT prints a mean of 17.6 m and a longest tube of 20.2 m for its plant, whose steam generator is another model; Zion's area decides |
| Tube flow area; tube water | 1.0311 m²; 20.85 m³ | Tubes and inner diameter; times the length |
| Inlet and outlet plenum, each | 4.86 m³ | Half of the primary volume left after the tubes |
| Top of the tubes | 17.4 m | Tube sheet plus half the mean length; the bend counted as straight, so somewhat too high |
| Steam generator conductance UA | 29.8 MW/K each | Heat removed over the logarithmic mean of 27.3 K. It shapes the heat along the tubes and sets the reported secondary temperature, not the total heat |
| Rated pump torque | 35.9 kN m | The motor's nameplate, 6000 hp (4474 kW), at rated speed. No source prints the torque. The pump's efficiency then is 0.75; the MSLB pump has 0.76 |
| Loss coefficients on each part's own area | hot leg 0.29; steam generator 17.9 on the tube area; suction leg 0.36; cold leg 0.33 | The pressure drops above. FLECHT prints 0.308 for its hot leg |
| Losses in the vessel outside the fuel, at BEMUSE's flow (Proposal 8) | cold leg to lower plenum 103.0 kPa; to the bottom of the fuel 34.6; top of the fuel to hot leg 39.1; together 176.7 | Differences of p + ρgz + ½ρv² between the points of BEMUSE Table A.2: 15.77, 15.81, 15.75, 15.65, 15.53 MPa at 17,357 kg/s, 603 K above the core, 3250 MW. The table is printed to 10 kPa, so each is good to about ±10 kPa. The fuel itself loses 74.3 kPa there; not used, for comparison with the engine's core (added 2026-12-29) |
| Their loss coefficients | vessel inlet nozzle 0.88, on the cold leg's area and in the cold leg, which then has 1.21; downcomer 2.93; core inlet 4.46 on the core's 5.15 m²; outlet nozzle 0.49, on the hot leg's area and in the hot leg, which then has 0.78 | From the losses. BEMUSE does not divide the first one: three quarters at the nozzle, as at Doel 2 (0.372 and 0.124 bar, NUREG/IA-0008 Table 4.4). Plausible: 1.18 in all on the cold leg's area against 1 for a jet that loses all its speed, 0.49 against 0.5 for a sharp entrance (added 2026-12-29) |
| Core inlet | a loss of the core itself, on the total flow. Changed 2026-12-30; was a pipe of 0.2 m between lower plenum and core, which would mix the sectors again | §3 4.5 |
| Downcomer volume | 25.3 m³ | Flow area times the height from the fuel's bottom to the legs |
| Upper plenum volume | 23.6 m³ | Flow area times length |
| Upper head volume | 42.5 m³ | The rest of the vessel's water (Proposal 2) |
| Mixing width, lower and upper plenum. Changed 2026-12-30; was a mixing fraction of 0.1 and 0.44 | 0.2 and 0.2 core radii | Below: fit to ROCOM run 01 (§3 4.5). Above: the same; it gives a ratio of 0.46 between the differences of hot and cold legs, against 0.5 in MSLB §5.1, tests at the Oconee plant, chosen there on the cautious side. Approved by the Captain 2026-12-30; results with unequal loops also at 0.5 |
| Directions of the loops in the core map | cold legs 67, 113, 247, 293°; hot legs 22, 158, 202, 338°, loops 1 to 4 round the vessel, 0° along rising i | Nozzles at 22° and 67° from an axis of the core: Diablo Canyon 1, surveillance capsule B report (ML26180A296), Figs. 6-3 and 6-4, a four-loop vessel of the same maker. Which loop feeds which side of BEAVRS's core is our choice [OURS], approved by the Captain 2026-12-30 |
| Suction leg | two pipes that meet at the lowest point, 5.885 and 5.415 m, K 0.18 each | The horizontal length and the loss halved (added 2026-12-29, 4.1) |
| Lower plenum, depth | 2.69 m below the fuel | A hemisphere of the vessel's inner diameter (173 in, UFSAR 5.3-1) and a cylinder on it that hold its volume (added 2026-12-29) |
| Upper head, height | 5.22 to 8.03 m | From the legs up, its volume over the vessel's cross section (added 2026-12-29) |
| Paths of the upper head | from the top of each downcomer quarter, together 19.4 cm²; back into the upper plenum, 0.1 m², K 1.5 each | Openings; the first passes 22.2 kg/s at what downcomer, core inlet and core lose in BEMUSE, 134.6 kPa (added 2026-12-29; 11.6 cm² before Proposal 8 was decided) |
| Pump, density at the rated torque | 761.4 kg/m³ | Water at the rated suction temperature, 554.82 K (539 °F, UFSAR 5.4-1), and the operating pressure: the hydraulic torque goes with the density (added 2026-12-29, review of 4.1) |
| Surge line | from the middle of the hot leg, 20.2 m, K 1.5 | Length from the areas and radii of BEMUSE Table A.26: 18.53 m² at 0.146 m inside and 28.18 m² at 0.222 m outside both give 20.20 m. It leaves the hot leg of loop 4 (Zion system sourcebook, SAIC 89/1532, table of the RCS interfaces). Approved by the Captain 2026-12-29; was 20 m, estimated, on loop 1 |
| Pressurizer heaters | 18 proportional, 415 kW; 60 backup, 1385 kW | Division from the NRC's Westinghouse Technology Systems Manual §3.2 (78 heaters: 414 and 1380 kW); 1800 kW / 78 is the 23.08 kW per heater of the footnote to UFSAR 5.4-22. Approved 2026-12-29 |
| Steady spray | 1 gal/min, 0.05 kg/s | Same manual, §10.2: the bypass flow round the spray valves. It takes some 15 to 20 kW of the 208 kW that the proportional heaters give at the operating pressure. Approved 2026-12-29 |
| Charging and letdown | charging 55 gal/min (3.47 kg/s) into the cold leg of loop 3; 5 gal/min (0.32 kg/s) through the seals of each pump; letdown 75 gal/min (4.73 kg/s) from the cold leg of loop 3, before the charging [OURS] | Flows: same manual, §4.1. Places: Zion system sourcebook. Zion's seals: 8 gal/min in, 3 back, UFSAR 5.4-1. Gallons of cold water. Approved 2026-12-29 |
| Metal properties | conductivity and heat capacity of stainless steel 304 and Inconel 600 | BEMUSE Tables A.7 to A.10. Like BEMUSE all steel counts as stainless, also the vessel's wall, which is low-alloy steel. Approved 2026-12-29 |
| Water entering at the pressure boundary | 1.630 MJ/kg | Saturated at 15.51 MPa (added 2026-12-29) |
| Cells | hot leg 4, suction 3 + 3, cold leg 4, downcomer 4, tubes 20 | 0.1 to 0.3 s of flow each; refinement in 4.3 (added 2026-12-29) |
| Metal at 560 K, all loops. Changed 2026-12-30; was a rough sum of 501 MJ/K without tube sheets and pump casings | 746 MJ/K: downcomer 173, steam generators 218 (tubes 101, tube sheets 59, channel heads 57), pumps 112, lower plenum 64, upper head 63, suction legs 34, upper plenum 28, cold legs 20, hot legs 18, core 11, surge line 3 | Vessel and internals: BEMUSE Tables A.27 to A.40, the two heads from their radii. Pipes and tubes: UFSAR's dimensions. Tube sheet: 21.03 in thick, 135.00 in across, EPRI 1014982 Table 3-11, its heat spread along the tubes. Pump casing: 52 t, Doel 2, NUREG/IA-0008 Table 4.2; a model 93 casing has nearly the same inner radius, 1.237 m against 1.228 m (WCAP-15363 Fig. 2-1). Thickness of a wall: volume of its metal over the wetted area |
| Channel heads of the steam generators. Decided by the Captain 2026-12-30; were left out | 7.5 in thick [OURS], inner radius 1.5954 m, 57 MJ/K for four | **Our estimate.** The thickness is that of a model D5 (WCAP-17091); 5 in (model F) and 9.7 in (44F) would give 37 and 78 MJ/K. The reports on the series 51 blank it out (ML041970453 Fig. 4.3-1, ML042920319 Fig. 3-2). Radius: NUREG-1922. A half sphere, its heat spread along the tubes like that of the sheets |
| Heat transfer from metal to water | Dittus-Boelter at full flow; 1000 W/(m² K) in upper head and surge line | §3 4.5; the 1000 is an estimate [OURS] |
| How fast metal follows | tubes and thin internals: seconds; core barrel: minutes; vessel wall, 22 to 27 cm: half an hour to an hour | Thickness squared over thermal diffusivity |

### 8.4 Checks of the set against itself

| Check | Result |
|---|---|
| Heat from UFSAR's flow and temperatures, against the power | 3244 MW against 3250, −0.2 % |
| Heat of four steam generators, against the power | 3249.6 MW against 3250 |
| Four pumps at their rating, against the coolant flow | 16,999 kg/s against 17,010, −0.1 % |
| Sum of the five pressure drops, against the printed total | 91.5 psi (630.9 kPa), equal |
| That total, against the rated head at the pump's temperature | 630.9 against 607.6 kPa, +4 %: the losses are the designers' estimates |
| Loss over the vessel, UFSAR against BEMUSE | 358.5 against 250.9 kPa, of which 74.3 in the fuel: they disagree, and BEMUSE is used (Proposal 8) |
| Pump speed for UFSAR's flow with BEMUSE's vessel, our core (82 kPa without the water's weight) and UFSAR's other parts | 0.95 of the rated speed, or at rated speed some 5 % more flow than UFSAR's |
| Pump speed for BEMUSE's flow, with its core | 1.01 of the rated speed against BEMUSE's own 0.963 (120.06 rad/s): UFSAR's losses of the legs and steam generators are larger than BEMUSE's |
| Tubes per steam generator in UFSAR and in BEMUSE | 3388 in both |
| Steam generators, pumps, piping (43.75 m³), vessel and pressurizer (50.97 m³), against the system volume | 363.4 against 359.9 m³, +1.0 % |
| Our legs (UFSAR diameters, FLECHT lengths), against UFSAR's piping volume | 46.6 against 43.7 m³, +6 %, the surge line being in the smaller number: FLECHT's plant has somewhat longer pipes. 0.8 % of the system volume |

With this set and the BEAVRS core: ring volume 272.7 m³ (18.8 of it Zion's core), 194 t of water, one turn in 11.3 s at full flow, heat capacity 1106 MJ/K. BEAVRS needs
17,083 kg/s of water at 566.5 K, 4.6 % more volume per pump than rated and about 540 kPa; by the pump curve that is 0.99 times the rated speed (1.04 and 636 kPa before Proposal 8 was decided).

### 8.5 What the set does not give

- A plant at BEAVRS's own power and temperatures: Zion's pumps and steam generators are run 5 % above their power, with an inlet 16.6 K hotter.
- The secondary side and heat losses.
- The heat the pressurizer loses to its surroundings: set so that it balances the heaters at the operating pressure together with the steady spray, about 190 kW [OURS], approved by the Captain 2026-12-29 as an
  exception to Proposal 5's "no heat loss to the outside".
- Which loop feeds which quadrant of BEAVRS's core map: an input, chosen by us (§8.3).
- The pressurizer's water at BEAVRS's temperatures. UFSAR's 624 ft³ of water and 1176 of steam belong to Zion's mean coolant temperature of 562 °F. The level is set by that
  temperature: 25 % at 557 °F to 61.5 % at 584.7 °F (Westinghouse manual §10.3, from a search excerpt), 32 % at Zion's, against 35 % printed. BEAVRS on our loops runs at some 592 °F; the manual's volumes for full power, 1080 and
  720 ft³ (§3.2 Table 3.2-2), then fit, and BEMUSE's level of 8.8 m means the same. Less steam makes the pressure stiffer. **Decided by the Captain, 2026-12-30: 1080 and 720.**
- Mixing in a Westinghouse vessel: better data are welcome (`PAPER_WISHLIST.md`).
- Pump friction torque (Proposal 7).

## 9. Changes

| Date | Change |
|---|---|
| 2026-12-29 | First draft: one merged loop, forward flow only, standing water and metal left out, imposed pressure, perfect mixing. |
| 2026-12-29 | Second draft after the Captain's questions. Hers: a pressurizer; the heat load as a knob until a secondary side replaces it; local pressure differences left out for now; mixing in the lower plenum to be modelled if it can. Added on proposal: four loops, reversed flow, upper head, metal. The first draft said no source gives the upper head's flow path; the Zion benchmark does. All table values compared with the printed pages. |
| 2026-12-29 | Reversed flow in the loops but not in the core: the Captain's decision. IAPWS-IF97 region 3 and the limit of 20 MPa added on her question about the 16.5 MPa limit. **Plan and data set approved by the Captain.** |
| 2026-12-29 | 4.1 started; its contract frozen (§3 4.1). Derived values added to §8.3 for the plant document, marked there; for the Captain's approval, none is used in a solution before 4.2. |
| 2026-12-29 | Proposal 8 decided by the Captain: the losses in the vessel from BEMUSE, part by part, in place of one coefficient in the downcomer. §8.3 to §8.5 and the Zion plant changed. The pump's rated density (§8.3) approved by her. |
| 2026-12-29 | Derived values of §8.3 approved by the Captain. 4.2 started; its contract frozen (§3 4.2) with the theory manual's §17.1, §17.4 and §17.8. |
| 2026-12-29 | §5, Zion check: 10 % in place of 5 %, decided by the Captain after the result was known (§3 4.2). |
| 2026-12-29 | The Captain decides what 4.3 to 4.7 need: no pump friction, a pressurizer of two regions, the real steady spray with a constant heat loss of the pressurizer, and the data on heaters, metal, surge line and charging (§8.3), after a search for sources in place of our estimates. Open: 4.5, the water within the quarters. Sub-milestones 4.3 and 4.4 run in this session, each closed and merged as usual; then it stops for her decision on 4.5. A check that is not met keeps its tolerance and is reported. |
| 2026-12-29 | 4.3 started; its contract frozen (§3 4.3) with the theory manual's §17.8. |
| 2026-12-30 | 4.3 done; gate in `CURRENT_PROJECT_STATE.md` §3. |
| 2026-12-30 | 4.4 started; its contract frozen (§3 4.4) with the theory manual's §17.4 and §17.8. |
| 2026-12-30 | 4.4 done; gate in `CURRENT_PROJECT_STATE.md` §3. The work stops here for her decision on 4.5. |
| 2026-12-30 | The Captain decides after 4.4: pumps hold their speed without a schedule, the input can start with pumps at rest, the thread sanitizer runs only tests with several threads (§3 4.4-x1, done first); 4.5 with sectors that follow the loop flows (B), after a review of other codes and of the ROCOM tests. |
| 2026-12-30 | 4.5: contract frozen (§3 4.5) with the theory manual's §17.1, §17.2 and §17.2a, after a trial on the ROCOM maps. Proposal 4 changed from quarters to sectors. |
| 2026-12-30 | 4.4-x1 done; gate in `CURRENT_PROJECT_STATE.md` §3. |
| 2026-12-30 | 4.5: the Captain approves the loop directions and the mixing width 0.2, results with unequal loops also at 0.5; adds walls beside the core's bypass; asks for sources on heads, tube sheets and pump casings (§8.3); names the four runs of §3 4.5. |
| 2026-12-30 | 4.5 done; gate in `CURRENT_PROJECT_STATE.md` §3. |
| 2026-12-30 | The Captain adds the pressurizer's safety valves to 4.6. What the loop models and leaves out is listed in `DBC/PLANT_MODEL.md`. |
| 2026-12-30 | The Captain decides 4.7 and adds 4.6-x1 (§3); both are to be built unattended after 4.6. |
| 2026-12-30 | 4.6 started; its contract frozen (§3 4.6) with the theory manual's §16.1 and §17.3. The Captain adds the relief tank and decides the water content. |
| 2026-12-30 | 4.6 closed: results in §3; reviews and gate in `CURRENT_PROJECT_STATE.md` §3. |
| 2026-12-30 | 4.6-x1 built and closed (§3); records in `CURRENT_PROJECT_STATE.md` §3. |
| 2026-12-30 | 4.7 built and closed (§3); records in `CURRENT_PROJECT_STATE.md` §3. |
| 2026-12-30 | 4.8 started; its contract frozen (§3 4.8) with the estimates of §5.1 made precise. On the Captain's question whether published data exist for simple exercises: §5.2 added, coastdowns and natural circulation measured at like plants. |
| 2026-12-31 | 4.8: the Captain asks for plots in real time; the progress file and the live view added (§3 4.8). |
| 2026-12-31 | 4.8 and milestone 4 closed; records in `CURRENT_PROJECT_STATE.md` §3. |
