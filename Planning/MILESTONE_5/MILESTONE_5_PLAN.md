# Milestone 5 Plan · Plant and roundtrip

**Status.** Approved by the Captain 2026-12-31, with Proposals 1, 5 and 6 and the run list of the cold references (§1.4). 5.1 started the same day. Proposals 2, 3, 4 and 7 are decided at their sub-milestones. Each sub-milestone's contract freezes when its session starts (§4).

**Outcome** (Project plan §3). The plant is put together from verified parts, and one run takes it on the *roundtrip*: from cold shutdown through heating, first criticality and the rise to full power, and back to cold shutdown. An operator who follows a written procedure works the knobs. The run is faster than real time all the way.

**Closes on** (made precise in §5 and §6). The roundtrip on BEAVRS with the Zion plant, every step converged, its balances closed, against hand estimates written before the run; the speed target of §2.3; three plants nobody designed the parts for; partial rod insertion without cusping; every capability also on the second core with its own plant. Neither PARCS nor SIMULATE-5 models any of this plant, and no plant recorded such a trip for us: the evidence is balances, refinement, closed forms and independent references. Two measured things are set beside it: Salem 2's approach to criticality, and design numbers of Zion.

**Sub-milestones** (§3 gives each one's scope and acceptance). *New* marks a concept node that enters the concept map when the sub-milestone's contract freezes.

| Sub-milestone | The Captain can then | Concept nodes it builds |
|---|---|---|
| 5.1 Plant from parts | Build a plant with several circuits, valves and heat exchangers, choose the physics of each component, and run one without a core | `LoopNetwork`, `LoopClosure`, `InputWriter` change |
| 5.2 Steam generator secondary side | Draw steam in place of setting the heat load, and see the reactor follow | new `SecondarySide`, `SteamDemandKnob`; `SteamGenerator`, `HeatLoadKnob` change |
| 5.3 Water-full pressurizer | Start with the pressurizer full, draw the steam bubble, and let charging and letdown differ | `Pressurizer`, `SystemPressure`, `Charging` change |
| 5.4 Residual heat removal and low flow | Hold the plant cold with all pumps at rest, and cool it down | new `ResidualHeatRemoval`; `ScLoopInit`, `CoolantChannel`, `Closures` change |
| 5.5 Subcritical core | Start below critical with a neutron source and pass through criticality | new `NeutronSource`, `SubcriticalSolve`; `Kinetics`, `TransientStep` change |
| 5.6 Rod cusping | Move rods through a node without a false ripple in reactivity | `CuspingCorrection` |
| 5.7 Operator and long runs | Hand the plant to an operator with a procedure; store a run and continue it | new `PlantOperator`, `RunStore`; `TimeStepControl`, `KnobSchedule` change |
| 5.8 Speed | Run the roundtrip faster than real time | `LoopClosure`, `Coupling` change |
| 5.9 Roundtrip and milestone gate | Watch the whole trip | every node above `implemented` |

```mermaid
flowchart LR
    A["5.1 Plant from parts"] --> B["5.2 Secondary side"]
    A --> C["5.3 Water-full pressurizer"]
    A --> D["5.4 Residual heat removal"]
    C --> D
    E["5.5 Subcritical core"] --> G["5.7 Operator, long runs"]
    F["5.6 Rod cusping"] --> G
    B --> G
    D --> G
    G --> H["5.8 Speed"]
    H --> I["5.9 Roundtrip, gate"]
```

5.5 and 5.6 touch the neutronics alone and can be done at any time. The cold references (§1.4) run beside everything.

## 1. Decisions and prerequisites

### 1.1 Decided by the Captain, 2026-12-31

| Item | Decision |
|---|---|
| The split | Milestone 5 is the plant and its roundtrip, milestone 6 fidelity, milestone 7 polishing. Of the old milestone 5 only the cusping correction stays here |
| Version 0.1 | Released at the end of milestone 7. All versions 0.x are for her alone. The roundtrip, the four-loop plant from parts and the speed target must be met by then; this milestone meets them |
| Modular plant | Components are built from a few verified parts, and each offers the physics that make sense for it. Not every physics in every component; three-dimensional neutronics only in the core |
| Speed | §2.3, in her words agreed the same day |
| Which startup | The plant's first: fresh fuel, no xenon, no decay heat. Decay heat matters on the way down only |
| Secondary side | One volume of boiling water and steam per steam generator. The steam demand becomes the knob; the heat load stays as the other choice |
| Cold references | Two full-core OpenMC states at cold shutdown, rods in and rods out, beside the milestone and not holding it up. The run list is hers to approve (§1.4) |
| Operator | Follows a written procedure. Working the knobs by hand while a run goes on comes later, before version 0.1 [as understood from her answer] |
| Left out | §7 |

### 1.2 Proposed in this plan

| Item | Proposal | Alternative | Due |
|---|---|---|---|
| Proposal 1: the parts. **Approved 2026-12-31** | Five: *water volume*, *flow path*, *wall*, *heat path*, *controller* (§2.1). Every component of milestone 4 becomes a fixed arrangement of them, with its data as today | Add the new components to the present closed list, one by one: less work now, and no plant beyond the ones we foresee | Approval |
| Proposal 2: the neutron source | Zion's two primary source assemblies at their places (UFSAR Fig. 4.2-3), each with the californium of Salem 2: 7.5 × 10⁸ neutrons per second (startup report p. 5). The secondary sources give nothing in a fresh core, since they must first be activated. Zion's core has BEAVRS's 193 positions, but its burnable absorbers lie elsewhere, so only the places are taken over | A made-up source. The approach to criticality hardly depends on its strength, only the level does | Start of 5.5 |
| Proposal 3: departure D8, a steady state with an external source | The engine solves the source problem with the true multiplication, k not divided out. PARCS calls such a start possible but gives no equations (manual §2.1); SIMULATE-5's paper has none. Needed because nothing else describes a subcritical core | Start critical, as today: no roundtrip | Start of 5.5 |
| Proposal 4: the bypass may turn. **Approved 2027-01-02** | The core's bypass has no heat. When the last pump stops after shutdown, its water is heavier than the assemblies' and sinks (§2.4). It is allowed to flow downwards; the assemblies still may not. Changes the decision of 2026-12-29, "in the loops, not in the core" | Keep it upward and stop the run there: the trip could end only with a pump running | Start of 5.4 |
| Proposal 5: start and end state. **Approved 2026-12-31** | 333 K (140 °F), 2.5 MPa, pressurizer full, pumps at rest, residual heat removal running: inside the 320 to 400 psig of the Westinghouse manual §19 | Colder and without pressure: needs filling and venting, which are left out | Approval |
| Proposal 6: how long at full power. **Approved 2026-12-31** | Until 48 h after the load began to rise, as the rise of 4.8, so that xenon has built up. The whole trip then lasts about four days (§5.1) | Turn back at once: a shorter run, without the xenon peak after shutdown | Approval |
| Proposal 7: the operator's rules | A closed list of controllers (§3 5.7) with published set points where they exist. A procedure is an ordered list of phases, each with its set points and the condition that ends it. No programming language in the input | Schedules written beforehand: fails as in C32, where the load left heat over | Start of 5.7 |

### 1.3 Prerequisites

| Category | Item | Due | State |
|---|---|---|---|
| Decide | Proposals 1, 5 and 6 | Approval | Done 2026-12-31 |
| Decide | Proposals 2, 3, 4 and 7 | Their sub-milestones | 4 done 2027-01-02; 2, 3 and 7 open |
| Obtain | *Westinghouse Technology Systems Manual*, NRC, free of charge: §19.0 Plant Operations (ML11223A342), with the startup from cold shutdown as Appendix 19-1. The most important one | Start of 5.3 | Done 2026-12-31: `Resources/`, from the Captain |
| Obtain | The same, §5.1 Residual Heat Removal (ML11223A219), §8.1 Rod Control (ML11223A252), §11.2 Steam Dump (ML11223A294). The NRC's site refuses downloads by a program | Start of 5.4, 5.7, 5.2 | Done 2026-12-31: `Resources/`, from the Captain |
| Obtain | The whole Westinghouse manual, Surry's steam generator repair program, Turkey Point's safety report chapter 4 ([wishlist](../PAPER_WISHLIST.md)) | Start of 5.2 | Done 2027-01-01: `Resources/`, from the Captain |
| Obtain | Documents for 5.4: Wolf Creek chapter 5, Vogtle chapter 5, the TRACE theory manual ([wishlist](../PAPER_WISHLIST.md)) | Start of 5.4 | Open: found 2027-01-02, to be downloaded by the Captain |
| Approve data | Additions to the Zion data set (§8), those marked open once found. Those of 5.2, among them the feedwater at part load, the shell and the steam valves, and those of 5.3 approved by the Captain 2027-01-01 | Start of the sub-milestone that uses them | Open for 5.4 and later |
| Run | The cold references (§1.4) | Any time; wanted before 5.9 | Done 2027-01-01, accepted by the Captain 2027-01-02 with a caveat (§1.4, Result) |

### 1.4 The cold references: run list, approved 2027-01-01

An addition to DM2, with its model, checks and reference file; campaign `reference-cold`. All at 2000 ppm.

| Case | State | What it tests | Runs |
|---|---|---|---|
| A. Cold, rods out | Fuel and moderator 294 K, 1.01 g/cm³, all banks at 228 steps | The cold library data without rods | 8 |
| B. Cold, control banks in | The same, banks A to D at 0, shutdown banks at 228 | The same with the rods of the trip's cold shutdown | 8 |
| C. Halfway, control banks in | 450 K, 0.89 g/cm³, rods as B | Interpolation between the library's states, which the trip needs while it heats and cools | 8 |

Approved in place of the list of 2026-12-31, A and a case with all nine banks in: no state of the trip has those, and nothing was planned between 294 and 550 K. First criticality and full power are covered by DM2 and BEAVRS's measurements. Left out: xenon in the cooling core, which only makes it more subcritical, and burnup.

A and B are at a node of the library's grid, so that no interpolation enters. In C the fuel temperature is no temperature of the neutron data, where OpenMC would mix its neighbours, 294 and 600 K; its uranium takes multipole data instead, in the range of energies they cover; the rods, the steel and the oxygen still mix, a small effect not quantified. *Cost:* about 12 hours of banyan if all 24 run side by side with 16 threads each, as the runs of DM2; more when others share the processors. *Compared:* k and assembly powers, with the limits used for DM2, 150 pcm + 2σ, 2 % rms and 5 % at most + 2σ. A miss is reported and closes nothing: this milestone does not rest on it, since the core is critical only when hot. Closes hole H21.

*State.* Built and reviewed 2027-01-01: one reviewer approved `b1912dd` of the submodule without a blocker; the exported models of DM2's three cases are byte-identical before and after. 24 smoke runs on banyan finished and went through the writer; only their statistics and the drift, which needs two statepoints, failed, as they must at that size. Started 2027-01-01, 14:51 EST, on banyan (`/home/aurja/dm1-cold`, submodule `199f557`, 24 runners × 16 threads, nice 18). That checkout stays as it is until all runs are done.

**Result, 2027-01-02. Accepted by the Captain with the caveat below.** All 24 runs done on 2027-01-01 by 21:57 EST, none failed. Reference file `reference_cold.h5`; its checksum in the submodule's `dm1_sizing/README.md`. Source convergence and symmetry pass in every case: entropy drift t −1.40, −1.81, 0.76; axial offset drift t 0.44, 0.89, −0.10; octant symmetry p 0.77, 0.74, 0.25. The σ of k is at most 2.2 pcm (target 5).

*Caveat: the power statistics miss their targets in every case,* so the writer marks all three as failed. The σ of the assembly power is 3 to 5 times its target, and two to three times that of DM2:

| σ, rms (%) | Target | A | B | C |
|---|---|---|---|---|
| Assembly power | 0.30 | 0.94 | 1.41 | 1.28 |
| Node power | 1.0 | 1.21 | 1.71 | 1.46 |
| Pin power | 3.0 | 4.08 | 5.20 | 3.60 |

The engine against them, final library, 2 × 2 nodes, hybrid kernel, no feedback; every run converged (43 to 46 outer iterations, change of k at most 4.1e-8, of the fission source 4.5e-5, residual 6.3e-7), no table clamped:

| Case | k, OpenMC | Engine − OpenMC (pcm), limit 153 to 154 | Assembly power rms (limit) | Largest (limit) |
|---|---|---|---|---|
| A. Cold, rods out | 0.871813 | −42 | 1.31 % (3.89) | −3.54 % (6.74) |
| B. Cold, control banks in | 0.860757 | −91 | 2.10 % (4.83) | +4.10 % (7.96) |
| C. 450 K, control banks in | 0.863337 | −60 | 2.17 % (4.56) | −5.30 % (8.25) |

- k is confirmed: its σ is small against the differences.
- The powers are confirmed only loosely. They pass because 2σ widens the limits to about twice their size; without it the rms of B and C and the largest of C would miss 2 and 5 %. Averaged over the eight octants, which takes out part of the noise, the rms is 1.22, 1.91 and 1.51 % and the largest 3.1 %; this average was not the measure fixed beforehand.
- The target needs some 380 more runs, 4 to 5 days of banyan [estimate from σ and the time of these runs]. Hole H23, to be considered in DM3.
- The comparison was made by `build/interim/cold_ref/compare.py`, which git ignores (clean-up list C22).

## 2. Engineering baseline (all sub-milestones)

As milestone 4 plan §2. Additions:

- **Earlier results stay.** The scenarios and startup tests of 4.8 are the regression of the plant. A run without a plant stays bit-identical. A plant of milestone 4 gives the same numbers within 1e-9 relative after 5.1, whose reordering of equations changes round-off, and bit-identical after every later sub-milestone that it does not use.
- **Defining a plant** stays with the Python input writer (`tools/inputs/`), which gets readable building blocks: a loop, a steam generator, a four-loop Westinghouse plant with its numbers to change. The package for others is milestone 7.
- **References** share no code with the engine, as before.

### 2.1 The parts

| Part | What it is | Physics to choose from |
|---|---|---|
| Water volume | Mass and energy (and boron) of the water in one space at one pressure | Water alone or with steam at one temperature; water below steam, as in pressurizer and steam generator; imposed state, for the water of another system |
| Flow path | Momentum between two volumes | Loss coefficient; pump; valve with an opening; imposed flow |
| Wall | Metal in layers | As in 4.5; wetted on one side or on both |
| Heat path | Heat between two volumes, or from a source into one | Constant conductance; conductance that depends on flow; imposed heat, as of heaters |
| Controller | Reads the plant and moves one valve, heater, pump or knob | Ramp between two set points, as the pressurizer's devices today; hold a value; follow a ramp in time |

- A *component* is a named arrangement of parts with data of its own; the user sees components, not parts. The core stays what it is, a component with its own solver behind two flow connections.
- Parts are a closed list in the code, as component kinds were: no plugins. A new choice of physics is a new class, its tests and one input reader.
- *Rules that fall:* exactly one core, at least one steam generator and pump, one closed path. *Rules that take their place:* every circuit has one place that sets its pressure; every steady circuit can lose the heat it receives.
- One solver for all circuits together, as today: Newton's method on all unknowns.

### 2.2 Two trials before anything is built

Both with the engine as it is, at the start of 5.1, a few hours each; their results can change the plan and go to the Captain.
1. *Cold and slow.* The steady BEAVRS core at 333 K and 2.2 % flow, first without heat, then with 20 MW: do channels and rods converge, and how do the assemblies share the flow? Tests §2.4.
2. *Where the time goes.* A profile of one scenario of 4.8, alone on the machine: by solves of the channels, of the loop and of the neutronics. Decides what 5.8 does, and whether part of it comes first.

### 2.3 The speed target (the Captain, 2026-12-31; answers P8)

On this laptop (i7-1370P) with nothing else running:
1. every stretch of ten simulated minutes of the roundtrip runs at least in real time;
2. the whole roundtrip takes at most two hours;
3. with every step halved the result does not materially change. Proposed meaning [OURS]: at equal times within a phase, power within 1 % of full power, mean coolant temperature 1 K, pressure 0.1 MPa, boron 5 ppm; the phases end within ten minutes of the same time.

*Where we are,* 4.8: a step costs 1 to 4 s with the plant, most runs sharing the machine. The 48 h rise took 48 min in 830 steps, 60 times real time; a load change at steps of 0.25 and 3 s ran at 0.64, a pump trip at 0.1. Four days in two hours is 48 times real time, some 2000 to 7000 steps at that cost. The plant makes the same rod movement 3.3 times as slow (833 s against 251 s). Pump trips and other fast events are not part of the target.

### 2.4 What moves the water when only residual heat removal runs

Its two pumps give 373 kg/s, 2.2 % of full flow, Reynolds number some 1800 in the core. *Before the trip* there is no decay heat, all water is equally warm, and nothing pulls it down. *After shutdown,* with 20 MW the mean assembly warms its water by 13 K and is lighter by some 115 Pa than a channel without heat; friction and grids take only some 50 Pa. A channel without any heat, the bypass, therefore turns over; an assembly with 0.4 of the mean power still rises, at about half the mean flow [our estimate, equal pressure drops, 2026-12-31]. While one pump runs, as Zion's procedure asks down to 333 K (UFSAR §5.2.2.1.3), friction rules and none of this happens.

*Corrected 2027-01-02:* not all of the residual heat pumps' flow goes through the core, since water also runs through the resting loops beside it. Our lumped estimate, with Zion's losses, locked pumps, the bypass at 5 %, and steam generators that neither heat nor cool: of 372 kg/s the core gets 250 without heat (125 run backwards through the loops), 360 at 8 MW, 470 at 20 MW (95 forwards). With Wolf Creek's larger pumps, 471 kg/s: 320, 390 and 490.

**Result of the trials (2026-12-31, engine of milestone 4, unchanged).**
- *Cold and slow:* eight steady BEAVRS cores at 333 K, 2.5 MPa and 2000 ppm, 2 × 2 nodes, rods in and out, all converged. Without heat every assembly gets the same flow. With 20 MW at 373 kg/s all assemblies still rise, but the weakest at the edge, at 0.06 and 0.04 of the mean power, get only 14 % (rods out) and 9 % (rods in) of the mean flow, the strongest 1.8 and 2.2 times; with 8 MW 47 %; with one pump running all within 0.3 %. So an assembly comes near to standing still, and with more heat or less flow it may turn. Half and more of the heated cells lie outside the range of friction and heat transfer correlations. The power shape is that of a fission chain; the decay heat after a trip has the flatter shape of the power before it.
- *The bypass cannot turn today:* the engine gives it a fixed 5 % of the core flow, whatever the pressures say. 5.4 must first give it a pressure balance of its own; Proposal 4 stands.
- *Where the time goes:* the load change of 4.8, its first 30 s in 120 steps, alone on the machine: 88 s at 8 threads, 76 at 14 and at 20; 0.6 s a step against 2.7 when three runs shared the machine. Of 110 samples of the main thread at 14 threads 75 % lie in the thermal hydraulics, 67 % in the core's channels, asked for by the loop's solver; 54 % of all in the water properties, 16 % in those of steam, where there is none; 25 % in the neutronics and the rest. So 5.8 begins with the water properties and the number of channel solves; no part of it is needed earlier.
- *The startup procedure (Westinghouse manual §19)* expects some 50 °F/h with four pumps, against 31 to 36 °F/h by our estimate of §5.1, though its steam generators are drained during the heating. To be looked at in 5.9. It allows at most 120 gal/min of letdown.

## 3. Sub-milestones

### 5.1 Plant from parts

**Done 2026-12-31** (gate: [state](../CURRENT_PROJECT_STATE.md) §3). Against the contract: a plant without a reactor writes no progress file, so the live view does not show it; the physics of a component is chosen for heat connections and walls, as §2.1 was cut at the freeze.

**Builds.** The two trials (§2.2). The parts of §2.1 and the components of milestone 4 made of them; several circuits joined by heat paths; valves; volumes with an imposed state; the plant document in its new form; building blocks in the input writer.
**Acceptance.** The plants of milestone 4 within 1e-9; three plants nobody designed the parts for: (a) three loops on the second core, (b) a heated loop without a core, its natural circulation against the closed form, (c) two circuits that exchange heat, against the textbook exchanger. Each wrong plant is refused with one message that names the place.

*Contract, frozen 2026-12-31* (equations: TM §17.10):
- *Circuits.* Components joined by coolant connections form a circuit. Each circuit has one place that sets its pressure. That of the core keeps the rules of milestone 4 and holds all steam generators, the pressurizer and the charging. Any other circuit has a pressure boundary with a pressure of its own, and is either *closed*, with a path that returns, or *open*: a *water source* gives it water of known flow and temperature, which leaves by the pressure boundary.
- *Heat path.* The plant document lists *heat connections* by name between two pipes with the same number of cells, in one or in different circuits, in counterflow or in parallel flow. Physics to choose from: a constant conductance; one that follows the flow of the first pipe by a power; metal in layers between the two waters, which also stores heat. A pipe may have *heat* of its own, as from heaters.
- *Valve.* A component like the pump, with a loss that grows as its opening falls; closed it lets nothing through. Water that a closed valve cuts off from the place that sets the pressure could not expand: the run stops and names it.
- *Controllers* are those of the pressurizer; more come with 5.7. By schedule go: valve openings, heat of a pipe, flow of a water source, pumps of every circuit.
- *A plant without a core* is a problem of its own: a plant document, a transient or none, schedules; no reactor, no library. Its steady state is found by marching from rest (TM §17.10). Its output holds cells, flows, heat and histories.
- *Rule on heat:* at a steady state a circuit that receives heat gives it to an open circuit, directly or through others, or to the circuit of the core. Else it is refused.
- *Input writer:* `heat_exchanger` and `westinghouse_plant`, a plant of any number of loops from the numbers of one.
- *Format.* Additive in version 3 of input and output.
- *Changed at the freeze against §2.1:* a wall wetted on both sides is a choice of the heat path, not of the wall. The imposed flow of a flow path is the water source.
- *Not here:* pressurizer, steam generators or charging outside the core's circuit; boron outside it (it stays without); a water source in the core's circuit.

*Tolerances fixed at the freeze:* §5, and: steady state of a plant without a core 1e-10 in every residual; a pipe pair in N cells against its own discrete solution 1e-9; conductance of a wall between two waters at steady state against the sum of its resistances 1e-9.

### 5.2 Steam generator secondary side

**Builds.** Per steam generator one volume of water below steam at one pressure, both saturated or the water colder; heat paths from every tube cell, in either direction; feedwater with given temperature; steam to a common line with one demand; steam dump and safety valves; the metal of the shell if a source gives it. The *steam demand* as a knob, in per cent of full steam flow. Feedwater holds the water content on a programme over the load.
*Decided by the Captain, 2027-01-01:* the valves of the steam side are a component of their own, defined in the plant document as often as needed, each with its data. Zion's plant gets those of the Westinghouse manual's plant: BEAVRS stands at 560 °F at hot zero power, where steam has some 1118 psig, above the 1085 psig Zion's steam side is designed for.
**Not:** water level and its swell and shrink, circulation within the shell, moisture in the steam.
**Acceptance.** §5. At steady full power the same primary state as with the heat load of the same size. A step of the demand: pressure falls, primary cools, power rises, without a rod moved. Zion's steam pressure at full load, 4.96 MPa, is listed: the conductance was derived from its steam temperature.

*Contract, frozen 2027-01-01* (equations: TM §17.11):
- *Boiling volume.* One per steam generator: water and steam always saturated together. Changed against the text above, "both saturated or the water colder": colder water below hotter steam needs steam from elsewhere, and check valves in the steam lines let none back.
- *Either all steam generators of a plant have a secondary side or none.* Without it the heat load stays the knob, and every number of milestone 4 and 5.1 stays bit for bit.
- *Common line* without volume or loss. A steam generator below its pressure is shut off. Heat passes every tube cell in either direction.
- *Steam valve.* Listed in the plant document by name, at the line or at each of some steam generators: flow when open at a stated pressure, the two pressures between which it opens, a number of equal ones. It may be worked by hand from a stated time on.
- *Feedwater* follows the programme of the water content with a time constant and a largest flow; its temperature over the steam demand, or by schedule.
- *Steam demand* as a knob, over the full steam flow. The steady state decides its first value, which nobody knows beforehand: until a stated time it holds, then it goes to the first value of the schedule.
- *Output.* Steady state and history of every steam generator, the line and every valve; the balances of mass and energy of the secondary sides.
- *Not here:* what §5.2 leaves out; control of the coolant temperature by the steam dump (5.7).

*Numbers of Zion's plant set here [OURS]:* time constant of the feedwater 120 s, the manual's integral time (§11.1.2.1); largest feedwater flow 1.4 of the full steam flow, the manual's two pumps of 70 % (§7.2.2.2); a safety valve open 3 % above its set pressure, as the pressurizer's; the steam dump opens from the saturation pressure of BEAVRS's hot zero power, 560 °F, as the manual sets it to that of its own 557 °F.

*Tolerances fixed at the freeze:* §5, and: null transient with a secondary side 1e-9; mass and energy of the secondary sides 1e-9 per step over full steam flow and steady heat; the boiling volume against an independent reference (own saturated properties, own solution) 1e-8 in pressure; order 1 ± 0.1 in the step; the same with a valve by hand.

**Result, 2027-01-01. Done.** Zion's plant with its secondary side: `zion_plant.plant(..., secondary=True)`, or `--secondary` of `tools.inputs.beavrs_core`. Without it nothing changed: four problems of the second core, three of them with a plant, bit for bit those of the engine before 5.2.

| Check | Found | Tolerance |
|---|---|---|
| Eight transients against the independent reference, pressure | 3e-14 | 1e-8 |
| The same: water, mass, energy; flows and heat | 2e-14; 2e-13 | 1e-8; 1e-6 |
| BEAVRS at full power, every value of the primary loop: steam demand against heat load | 4e-15 | 1e-9 |
| Mass and energy of the secondary sides per step, step of the demand on BEAVRS | 1e-13 | 1e-9 |
| Two loops written out against one of count 2, in time: pressure, mass, heat; flow of a valve with a narrow band | below the tolerance | 1e-9; 1e-8 |

*Steam pressure.* BEAVRS at full power: 6.32 MPa, not Zion's 4.96, because BEAVRS's water enters the core at 558 °F and Zion's at 530 °F; the steam demand is 1.043. With Zion's own power, flow and inlet temperature around the same core: 4.915 MPa, 0.9 % below Zion's 4.96, and a demand of 1.0005. At hot zero power 7.77 MPa, just below the 7.81 at which the steam dump opens.

*A step of the demand* from 1.043 to 1.15 at 1 s, no rod moved (`tools.comparisons.plant_scenarios`, scenario `steam`, 520 steps, all converged, energy of core and loop within 1.2e-10). The estimates were written after a first run had shown the course, so they check the size and explain nothing new:

| Quantity | Computed | Estimate | Accepted |
|---|---|---|---|
| Fall of the steam temperature 7 s after the step (K) | 1.70 | 1.47 | 30 % |
| Heat load at the end over the heat of the steam drawn | 1.002 | 1 | 2 % |
| Power over the heat load at the end, both over the start's | 0.9999 | 1 | 1 % |
| Change of the inlet temperature at the end (K) | −7.9 | −9.4 | 30 % |
| Change of the steam temperature at the end (K) | −9.8 | −10.6 | 30 % |

The pressure falls to 5.43 MPa and the power settles 11 % higher. *Time:* as many iterations of the loop as with a change of the heat load, 5358 against 5312 over the 520 steps; no measurable cost.

*Limits:* one temperature for the tubes' whole outside; a steady state is refused when steam valves take more than boils; a feedwater table much steeper than Zion's may allow more than one steady demand (TM §17.11).

### 5.3 Water-full pressurizer

**Builds.** A pressurizer without steam, in which the loop's water expands against almost nothing; the first steam when the water reaches saturation, and its collapse; letdown apart from charging, by hand or holding pressure or level; auxiliary spray from the charging.
**Acceptance.** §5. *Hand estimates:* a full primary takes 6.4 MPa per tonne of water too much, so 1 kg/s of mismatch is 0.38 MPa per minute; 1800 kW warm the full pressurizer from 333 K to saturation in 5 to 6 h, at 54 °F/h. The 55 °F/h of the UFSAR (§5.3.2.3) are no check of this: they hold for the lowest water level and with a small spray flow.

*Contract, frozen 2027-01-01* (equations: TM §17.3 *Without steam*, §17.7 *Letdown by itself*):
- *Full vessel.* `water_volume` equal to `volume` starts the plant full, with a water temperature of its own. The first steam, its growth, its collapse and a full vessel again in one run, mass and energy exact through each change.
- *Letdown* in a transient by hand, holding the pressure, or holding the water volume of the pressurizer, each from a stated time on, one after the other; before that equal to what comes in, as today. Between 0 and the plant's largest.
- *Auxiliary spray* as a part of the charging flow, colder than it, in the place of the same flow into the loop.
- *Limits of Zion's plant:* the four values of §8, approved by the Captain 2027-01-01.
- A plant that starts with steam and uses none of this keeps every number of milestone 4, 5.1 and 5.2, bit for bit, unless a run emptied its steam on the way.
- *Heaters of a full vessel* follow the pressure like any, so at low pressure they would be on: a transient from a full vessel with heaters must say what they do by a schedule.
- *Not here:* heat loss that follows the temperature; nitrogen in the vessel; flow of water through the valves by its own law; letdown out of residual heat removal (5.4); the programme of the level over the load and controllers with delay (5.7).

*Tolerances fixed at the freeze:* vessel alone against an independent reference (own properties, own solution) through first steam, collapse, water let off and water added: 1e-8 relative in pressure, mass and energy. With the loop: mass and energy 1e-9 per step through every change; a pressure or volume held to 1e-9 of itself while the letdown is between its bounds; null transient of a full plant 1e-9 in the water's mass and 1e-7 in pressure, which answers a thousandth part of mass with some 6 MPa; order 1 ± 0.1 in the step while heating to first steam.

**Result, 2027-01-01. Done.** Zion's cold plant: `zion_plant.plant(..., full_at_k=333.0)`. Without any of it nothing changed: five transients of the second core, one without a pressurizer and one with the secondary side, bit for bit those of the engine before 5.3.

| Check | Found | Tolerance |
|---|---|---|
| The vessel alone in seven cases against the independent reference: pressure, mass, energy | 2e-11 | 1e-8 |
| Loop and vessel: mass and energy per step through first steam, collapse and a full vessel again | below the tolerance | 1e-9 |
| Null transient of a full plant; order in the step while heating to first steam | below the tolerance; 1 ± 0.1 | 1e-9 and 1e-7; 1 ± 0.1 |
| BEAVRS, nine hours: pressure held; water content held | 0; 3e-10 | 1e-9 |

*Drawing the bubble on BEAVRS* (`tools.comparisons.plant_scenarios`, scenario `bubble`: 333 K, 2.5 MPa, all pumps, 1 W, steps of 120 s, 293 steps, all converged, energy of the loop within 1.0e-10). The first two estimates are those of the contract; the third was written before the run:

| Quantity | Computed | Estimate | Accepted |
|---|---|---|---|
| Rise of the pressure in a minute by 1 kg/s too much (MPa) | 0.387 | 0.384 | 30 % |
| First steam, in hours of all heaters | 5.13 | 5 to 6 | 5 to 6 |
| Water driven out by the steam at 8 % of the heaters (kg/s) | 5.16 | 5.23 | 30 % |

*For the operator of 5.7:* each kilogram of steam at 2.5 MPa drives some 65 kg of water out. The largest letdown, with the charging off, follows 10 % of the heaters at most; with more the pressure rises. From first steam to the no-load water level takes some 1.7 h.

*Limits:*
- The engine takes the core as critical at the start, and has no neutron source yet. At 2000 ppm warmer water adds reactivity, so a first run ran up in power after eight hours; the scenario keeps the loop at its temperature through the heat load, its times set around the first steam seen in a run before. A core shut down with rods lost its flux after 36 minutes and the run stopped. Both belong to 5.5.
- A volume held by the letdown is met to 1e-9 in the runs above; in a long step it is known no better than the mass of the loop, and the engine then accepts 1e-10 times the flow through the core over the content of the vessel.
- The search of a step may try a pressure that would empty the steam and now goes on from there; such a plant of milestone 4 could differ in its last digits. None of the five runs did.
- Steam squeezed by much water added stays hotter than its saturation, since no heat passes to water or wall; a run stops when it passes 673 K.

### 5.4 Residual heat removal and low flow

**Builds.** The circuit of Zion: from one hot leg through pumps and heat exchangers to the four cold legs, with a bypass around the exchangers that sets the cooling at constant flow, cooled by water of given temperature. A steady state with all pumps at rest. Heat transfer in slow and laminar flow, joined to Dittus-Boelter without a jump. The bypass of the core may turn (Proposal 4).
**Acceptance.** §5. *Hand estimates:* at the design flow of their pumps both exchangers together carry some 0.9 MW per kelvin between coolant and cooling water, 23 MW at 333 K: enough for the decay heat of a day after shutdown, not for a coolant pump on top; so the last pump stops before the end.

*Prepared 2027-01-02, nothing frozen or approved as data yet.* The Captain wants data of generic Westinghouse parts in place of Zion's own and of our estimates. The Westinghouse manual §5.1 describes the circuit but prints no pump, exchanger or loss. Safety reports of later four-loop Westinghouse plants do. Values read through a web reader, to be compared with the pages once the Captain has the files:

| Plant | Pump, each | Conductance printed (MW/K) | Duty, each (MW) | In counterflow, from duty and temperatures (MW/K) [OURS] |
|---|---|---|---|---|
| Wolf Creek, Table 5.4-8 | 3800 gal/min, 350 ft | 1.21 | 11.4 | 1.08 |
| Vogtle, Table 5.4.7-2 | 3000 gal/min, 375 ft | 1.32 | 9.6 | 1.02 |
| Byron, Table 5.4-8 | 3000 gal/min, 375 ft | 1.14 | 8.4 | 0.94 |
| Seabrook, Table 5.4-8 | 3000 gal/min, 375 ft | 1.06 | 10.3 | 0.85 |
| Zion, UFSAR Table 5.4-20 | 3000 gal/min, 350 ft | none | 8.2 | 0.87 |

- *Proposed: Wolf Creek.* The only one found with pressure, temperature and flow at every point of the circuit (notes to Fig. 5.4-8), so its losses need no estimate: at 3800 gal/min and 140 °F the pump raises 149 psi, which is its 350 ft; the exchanger takes 20 psi, the rest the pipes and valves. Its exchanger is rated at the flow of its pump, which Zion's is not. Vogtle checks it.
- *Conductance.* The printed values are 13 to 29 % above what duty and temperatures give in counterflow; the exchangers have U-tubes, which are less effective [INFERENCE]. Our heat connection is counterflow, so it takes the last column.
- *Suction.* From the hot legs of two loops, one per pump, in the later plants; from one in Zion and in the manual's plant.
- *Flow.* A valve in the bypass around each exchanger holds the return flow constant (Wolf Creek §5.4.7.2), so the shape of the pump's curve hardly matters.
- *Checks.* Cooldown curves of Wolf Creek (Fig. 5.4-9, 5.4-10) and Vogtle (Fig. 5.4.7-3): calculated by the plants' designers, not measured.
- *Heat transfer at low flow.* First agreed: Nu = 7.86 of CTF. Found after it: TRACE takes the largest of Kim and Li's laminar value, 7.6 at BEAVRS's ratio of pitch to diameter, and El-Genk's fits to measurements in square bundles of water at Re 250 to 30,000 and Pr 3 to 9 (TRACE theory manual, Eqs. 6-32 to 6-38). Our core at 333 K has Re 1000 to 2300 and Pr 3, inside that range, and there Nu is 20 to 30. With 20 MW the fuel's surface is then some 2 to 3 K above the water, not 9.
- *Bypass.* The Westinghouse manual §3.1 divides its 6.5 %: guide thimbles 3.85, baffle 1.84, outlet nozzles 0.68, upper head 0.13. Our one channel stands for guide thimbles and baffle together; its loss follows from its flow at full power. No source found for the losses of each path.
- *Still ours:* the water volume of the circuit, no source found; 5 m³ proposed, 1.4 % of the primary's.

*The Captain, 2027-01-02:* Wolf Creek in the place of Zion for this system; TRACE's heat transfer at low flow. The files are in `Resources/`; the values taken were compared with their pages, all equal.

*Contract, frozen 2027-01-02* (equations: TM §16.3 *Slow flow in a rod bundle*, §17.12):
- *Circuit.* Two trains, each from the hot leg of a loop of its own through an isolation valve and a pump, then through the exchanger with its valve or past it through the bypass valve, and into two cold legs. As in Wolf Creek's Fig. 5.4-8: hot leg 1 to cold legs 1 and 2, hot leg 4 to cold legs 3 and 4. Cooling water of given flow and temperature in an open circuit per train. All of it from the parts of 5.1, built by the input writer.
- *Engine.* Pumps beside the coolant pumps; a steady state with every coolant pump at rest, its core flow a result; valves that hold the temperature at the steady state; slow flow in rod bundles.
- *Bypass* as a pipe beside the core, by choice of the input writer. The assemblies still may not turn.
- All of it by choice: a plant that uses none keeps every number of milestone 4, 5.1, 5.2 and 5.3 bit for bit. One exception, a fault found while writing this: seal water went into the pumps of every circuit, now only into coolant pumps.
- *Found while building:* without coolant pumps the bypass, the upper head and the loops stand almost still in some states, and there a steady state needs something that carries heat through still water: cells also exchange 1e-3 kg/s [OURS], about conduction (TM §17.12), only in such plants. The start is found in time with a simple core. Several steady states may exist, such as a loop with cold water standing in it; the run finds the one its start leads to.
- *Not here:* check valves, so a train with its isolation valve shut may still pass a little water between its two cold legs when the loops differ; the valves that close by pressure; letdown out of the circuit, which leaves the cold leg as before; controllers (5.7); decay heat of a core shut down by rods from the start (5.5).

*Data, each train:*

| Quantity | SI value | Printed | Source |
|---|---|---|---|
| Pump: flow; head | 0.2397 m³/s; 106.7 m | 3800 gal/min; 350 ft | Wolf Creek Table 5.4-8 |
| Pump: curve between no flow and 1.5 of the design flow, over the design head | 1.195, 1.110, 1.051, 1, 0.897, 0.820 at 0, 1/3, 2/3, 1, 4/3, 1.517 | read from the curve, ± 0.01 | Vogtle Fig. 5.4.7-2, minimum curve |
| Pump: curve elsewhere [OURS] | the coolant pump's | BEMUSE | hardly used |
| Pump: shaft power; speed | 372.8 kW; 1780 rpm | 500 hp, the motor's rating; 1780 rpm | Wolf Creek Table 5.4-8; NUREG/CR-2792 for McGuire's and Salem's |
| Pump: inertia [OURS] | 10 kg m² | no source; decides only how it runs down | — |
| Exchanger: coolant; cooling water; duty | 239.4 kg/s, 333.2 to 321.7 K; 478.8 kg/s, 313.7 to 319.4 K; 11.43 MW | 1.9 × 10⁶ lb/h, 140 to 119.4 °F; 3.8 × 10⁶ lb/h, 105 to 115.2 °F; 39.0 × 10⁶ Btu/h | Wolf Creek Table 5.4-8 |
| Conductance in 20 cells [OURS] | 1.120 MW/K | the one that gives the duty at these flows and temperatures; 1.075 without the error of the cells | — |
| Pressure lost at 236 kg/s, 140 °F: pump to exchanger; exchanger; its valve, open; after it, to the cold legs | 7, 20, 36, 84 psi | 156, 149, 129, 93, 75, 2 psig; what the suction line loses cannot be told from its height and counts with the return | Wolf Creek Fig. 5.4-8, notes |
| Bypass valve, open [OURS] | with the loss of exchanger and valve together | so that either way can carry the whole flow | — |
| Water volume [OURS] | 2.5 m³ | no source | — |

*Hand estimates, frozen before any run* (30 % unless stated): BEAVRS at 333 K with both trains, coolant pumps at rest: 471 kg/s through the trains; through the vessel, core and bypass together, 320 kg/s without heat, 390 at 8 MW, 490 at 20 MW; the bypass upwards without heat and downwards at 20 MW (direction only, the difference of two nearly equal pressures); largest heat carried from 333.2 K, both trains, 22.9 MW.

*Tolerances fixed at the freeze:* §5, and: heat transfer (16.1a) against its formulas evaluated independently 1e-12; flows of a loop with trains, a bypass pipe and pumps at rest against an independent solution of the same equations 1e-9 over the largest flow; opening found 1e-7 relative; null transient of such a plant over 1,000 steps 1e-7 in flow and temperature rise, because the start is converged only to the tolerance of the coupled fields; bypass at full power 5 % ± 0.25 %; mass and energy per step 1e-9. Design point of the exchanger 1 %, now Wolf Creek's in the place of Zion's.

*Results, 2027-01-02.* BEAVRS at 333.15 K, 2.5 MPa, 2000 ppm, both trains, every coolant pump at rest, the trains at full flow; coupled fields converged (12, 12 and 20 passes), loop balances below 1e-8:

| Quantity | 0 MW | 8 MW | 20 MW | Estimate | |
|---|---|---|---|---|---|
| Through the trains (kg/s) | 475 | 473 | 472 | 471 | met |
| Through the vessel, core and bypass (kg/s) | 313 | 370 | 493 | 320, 390, 490 | met |
| Bypass (kg/s, upwards positive) | 19 | 13 | 16 | up, –, down | **missed at 20 MW** |
| Loops, all four together (kg/s) | −162 | −104 | +22 | – | listed |
| Opening of the exchanger valves | 0.013 | 0.147 | 0.315 | – | listed |

- *The miss.* The estimate took the bypass's water as cold as the inlet whichever way it flows. Water that flows down comes from above the core, as warm as the core's outlet, and loses the weight that drove it down; so the bypass rises gently or stands. With the trains throttled to 272 kg/s it stands still at 20 MW.
- Bypass pipe at full power: 4.93 % (5 % ± 0.25 %). Exchanger at the design point: within 1 %. Independent solution: three cases within 1e-9; where water stands, its enthalpy within what the balances leave open. Null transient, 1000 steps on the second core: no change at all in flow. Balances per step below 1e-9 through a trip of the train and the start of a coolant pump.
- *Against Wolf Creek's cooldown curve (listed, not judged).* At its end the curve holds 140 °F with 75.2 × 10⁶ Btu/h = 22.0 MW of decay heat at 20 h; our two trains carry 22.9 MW from that temperature with cooling water 15 °F warmer than the curve's lake. The way there, at most 50 °F/h, needs the cooling rate controlled and a shut core: with 5.7, in the roundtrip (5.9).
- *Limits.* Cold runs take 25 to 80 s for the steady state. Water much hotter than residual heat removal is made for, with almost no heat (565 K, 0.2 MW on the second core), finds no steady state and says so.
- Repeated by `python3 -m tools.comparisons.cold_plant`.
- Plants that use nothing new: bit-identical with 5.3 at full power on BEAVRS and in three transients of the second core.

### 5.5 Subcritical core

**Builds.** A neutron source per assembly and layer; the steady flux of a subcritical core with it; from there every transient with the source in it, k never divided out; decay heat that starts from nothing; the source level of 3.7 replaced by the source where there is one. The *inverse count rate* at a chosen assembly in the output. Solver tolerances that hold over ten decades of power.
**Acceptance.** §5. *Hand estimate:* a source of 1.5 × 10⁹ neutrons per second in a core at k = 0.9 gives some 0.2 W. The approach by rods and by dilution is run at hot zero power as Salem 2 did it (startup report §4), its curves set beside ours: listed, not judged, since the core is another.
**Risk.** Library and method miss the plant's critical boron by some tens of ppm; without dividing by k this shows, as it should: the core turns critical where the engine says.

### 5.6 Rod cusping

**Builds.** The three-node problem on a fine mesh (TM §8.3, PARCS), steady and in time; the kernel form (D5) only if the first is too slow or its step at a node border shows.
**Acceptance.** §5; the LMW and NEACRP cases again; the BEAVRS bank worths where a bank stands inside a node. Closes C10.

*Contract, frozen 2027-01-02* (equations: TM §8.3, *As built*):
- *Setting* `cusping_correction`, 0 or 1. 1 needs rod banks, a nodal kernel and no `flux_weighting_factor` in a bank, which is a correction by hand. When absent it is on where it can be on.
- *So old inputs change* where a tip stands inside a node, the kernel is nodal and no factor is given: BEAVRS, NEACRP. Every other run stays bit-identical.
- *Engine:* the fine-mesh problem of PARCS; the weights it gives in every mixed cross section, poisons and neighbour correction included; its currents on the two faces. Steady and in time, with and without thermal hydraulics.
- *Output:* the weights as applied, the number of refused nodes, the largest change of a weight, and by how much the fine solution's mean flux misses the node's. The cusping note only without the correction.
- *Not here:* the kernel form (D5), unless the step at a node border or the time it takes shows; tips of two banks in one assembly, which the input cannot have.

*Tolerances fixed at the freeze.* One fine problem against an independent solution (Python, another method): 1e-9 on equal meshes; second order ± 0.2 towards the exact solution. k over the tip's position across one node against the same core with the node split at the tip: within 5 pcm at every position, where volume weighting misses by many times that (shown beside it); no second difference of k that changes sign by more than 1 pcm. In time: a rod drawn slowly through three nodes gives a power whose ripple against the split mesh is below a tenth of that without correction. A tip on a node border: bit-identical with the correction off. *Hand estimate:* volume weighting overstates the absorption of a half-rodded 15 to 30 cm node by some 10 to 30 %, 10 to 100 pcm for one bank.
*Time:* at most 10 % on a BEAVRS steady state with bank D inside a node.

*Results, 2027-01-02.* Every solve with the correction converged; largest miss of k against the same core with the node split at the tip, over several tip positions (a reference that did not converge is left out):

| Case | Without correction (pcm) | With (pcm) | Expected | |
|---|---|---|---|---|
| Rodded column, 35 cm node, seven heights | 2,246 | 0.3 | 5 | met |
| The same, a short strong absorber, both its borders in neighbouring nodes or in one | – | 0.2 | 5 | met |
| BEAVRS, bank D, eight heights; bank SB, two; 20 cm layers, one state | 14.0 | 0.8 | 5 | met |
| A rod in every ninth assembly, 20 cm layers | 24.9 | 7.2 | 5 | **missed** |
| The same, 10 cm layers | 12.7 | 1.5 | 5 | met |
| Verification core, nine assemblies, 35 cm node | 278 | 113 | 5 | **missed** |

- *The misses.* Sideways the leakage jumps at the tip; PARCS's quadratic does not follow (TM §8.3, *What it leaves*). It shows in small cores on high layers, not in BEAVRS. In a bare core of nine assemblies on 35 cm layers the correction even overshoots, by up to 280 pcm: there, thinner layers. A leakage that flows out with the local flux was tried and not taken: better in those cores, worse on BEAVRS and LMW.
- *Left out:* BEAVRS with bank D at 205 cm, where the reference with the split node stopped at its iteration limit (exit 3); the unsplit solves converged.
- *Smoothness, criterion not met as frozen.* It asked for no change of sign of the second difference of k above 1 pcm. The split node itself breaks it: in the column, in steps of 2.5 cm, its second difference goes from +52 to −35 pcm, a true bend. Measured instead, **for the Captain to accept**: the second differences with the correction equal those of the split node within 1 pcm at 27 positions over three and a half nodes; without correction they miss by over 500 at a node border.
- *In time.* LMW on 20 cm layers against 2.5 cm: power within 0.21 %, without correction 3.45 %: a sixteenth, a tenth was asked, **met**. On 10 cm 0.086 % against 0.935 %: an eleventh, **met**. One rod in every ninth assembly drawn 5 cm, power 1.530 on 2.5 cm layers: on 20 cm +0.017 with correction, −0.052 without, a third; on 10 cm −0.008 and +0.041, a fifth: **missed**, by the sideways leakage again.
- *NEACRP,* six cases on 10 cm layers: 37 of 39 judged numbers within tolerance, before 35. Left: power at 5 s of A2 (+0.118 %, 0.1 allowed) and C2 (+0.222 %, 0.2).
- *Three-node problem alone:* 1e-9 against the independent solution, second order towards the exact one in four cases.
- *Time.* BEAVRS at full power with bank D in a node: 9 to 10 % longer, one nodal update more. Critical boron +0.3 ppm.
- *Bit identity,* against the program before 5.6: a core without banks, tips on node borders steady and with boron moving in time, a tip in a node with weights given by hand steady and moving: every result equal; only the new records, texts and provenance differ.
- *Together with* xenon and critical boron, and with the plant while the rod moves: converged; the adjoint has the same k.
- The kernel form (D5) is not needed: neither a step at a node border nor the time shows.

### 5.7 Operator and long runs

**Builds.** Controllers: mean coolant temperature by steam dump, or cooling rate by residual heat removal; pressurizer level by letdown on the published programme (25 % at 557 °F to 61.5 % at 584.7 °F); pressure of the full system by letdown; boron towards a target by the water charged; rods in sequence with overlap, holding first the startup rate, then the coolant temperature. A procedure of phases. Steps that size themselves by how fast the plant changes, between given limits. A run stored at any step and continued bit for bit.
**Acceptance.** §5; each controller alone on a small plant against a closed form; each phase of the procedure run by itself.

### 5.8 Speed

**Builds.** What the profile of §2.2 asks for. Candidates: fewer solves of the core's channels per pass; the core's answers near saturation (C31); the threads' share of each part; longer steps by the control of 5.7. No physics is simplified and no tolerance loosened without the Captain's word.
**Acceptance.** §2.3 on every phase by itself.

### 5.9 Roundtrip and milestone gate

**Builds.** The procedure for BEAVRS with the Zion plant; the run; plots in the live view, with the vessel's limits of pressure over temperature as lines; a shorter trip of the second core with its own plant as a physics test. Before the first run the estimates of §5.1 are made precise and frozen.
**Acceptance.** §5.1, §2.3, §6.

## 4. Contract freeze and status flips

As milestone 4 plan §4. The plant document changes its form in 5.1; whether that is a new format version is settled at its freeze. The L2 diagram of `PrimaryLoop` holds 11 of at most 12 nodes: at the freeze of 5.1 it is divided, and the new nodes of the table above enter as `planned`. This milestone finishes `ControlRods`.

## 5. Benchmarks, references and tolerances (proposed)

A tolerance marked (freeze) is fixed at its sub-milestone's freeze, before the engine's result is known.

| Case | Sub | Reference | Tolerance | Justification |
|---|---|---|---|---|
| Runs without a plant | each | The engine at the milestone's start | Bit-identical but for new datasets | §2 |
| Plants of milestone 4 | 5.1 | The same engine: steady loops, load change, pump trip, dilution | 1e-9 relative | The same equations in another order; the solver stops at 1e-12 in these cases |
| Heated loop without a core | 5.1 | Weight against losses, the cube root of the heat | 1e-8 relative against an independent root; exponent 1/3 within 5 % | As natural circulation in 4.4 |
| Heat exchanger | 5.1 | Effectiveness and number of transfer units, counterflow | Order 1 ± 0.2 in cells | Closed form |
| Mass, energy, boron of every circuit | each | In and out against the change of the content | 1e-9 relative per step | Sums that telescope |
| Boiling volume | 5.2 | Heat at constant volume, and steam let off: total mass, energy and volume of saturated water by another path | 1e-8 relative in pressure | As the pressurizer at saturation in 4.6 |
| Heat backwards | 5.2 | Two volumes that come to one temperature | Energy 1e-10; order 1 ± 0.1 in the step | Closed form for constant heat capacities |
| Heat load and steam demand | 5.2 | The same steady state reached by either knob | 1e-9 relative | One set of equations, another unknown given |
| Full pressurizer | 5.3 | Water added to a closed volume, by its density | 1e-8 relative in pressure | IAPWS-IF97 alone |
| First steam and its collapse | 5.3 | Total mass, energy and volume through the change | 1e-9 per step; pressure without a jump | No water may appear or vanish |
| Residual heat exchangers | 5.4 | Design point, Wolf Creek Table 5.4-8: 11.43 MW each (was Zion's, 8.2 MW) | 1 % | The table's own flows and temperatures agree with it within 0.9 % |
| Heat transfer at low flow | 5.4 | TM (16.1a) evaluated by itself; no jump where its three parts meet | 1e-12 | Algebra |
| Core with a turned bypass | 5.4 | `primary_loop.py` extended | 1e-9 relative in every flow | As the reversed loop in 4.4 |
| Subcritical one-node core | 5.5 | Two groups with a source, closed form, k from 0.8 to 0.9999 | 1e-10 relative | Algebra |
| Subcritical slab | 5.5 | Fine-mesh solution of the source problem | (freeze) | Error of the nodal method |
| Source and eigenvalue | 5.5 | Flux times (1 − k) as k goes to 1: the fundamental mode, weighted with the adjoint flux | Order 1 ± 0.1 in 1 − k | Perturbation theory |
| Approach in time | 5.5 | Point kinetics with a source, a slow ramp through critical | (freeze) | Independent integration |
| Null transient with a source | 5.5 | The steady subcritical core after 1,000 steps | 1e-9 relative | As milestone 3 |
| Rod moving through nodes | 5.6 | The same rod on a mesh that follows its tip | (freeze) | TM §8.3: smoothness and the split node |
| Stored and continued | 5.7 | The same run in one piece | Bit-identical | Nothing may be forgotten |
| Controllers | 5.7 | First-order plant with a ramp: closed form | Order 1 ± 0.1 in the step | Closed form |
| Speed | 5.8 | §2.3 | §2.3 | The Captain, 2026-12-31 |

### 5.1 The roundtrip and its hand estimates

A number must agree within 30 %, as in milestone 4, unless the plan is amended before the run.

| Phase | What the operator does | Estimate |
|---|---|---|
| Cold shutdown | Holds 333 K and 2.5 MPa, 2000 ppm, shutdown banks out, control banks in | Core power below 1 W |
| Drawing the bubble | Heaters on; letdown keeps the pressure | Boiling at 497 K after 5 to 6 h; then some 75 % of the pressurizer's water leaves |
| Heating | Starts the four pumps, stops residual heat removal before 450 K, keeps the rate below 100 °F/h, brings the pressure to 15.5 MPa | 743 GJ to 559 K: primary water, metal and the 295 t in the steam generators. 11 to 13 h with pump heat alone, 7 to 8 without the secondary water. 72 t of water leave by the letdown |
| First criticality | Control banks to their place, then clean water | From 2000 to some 900 ppm at 4.7 kg/s in 11 h; critical where the engine's own search says, within 5 ppm |
| Rise to full power | As the sixth scenario of 4.8 | Its results |
| Full power | Boron follows the xenon until 48 h after the start of the rise | Boron and xenon as in 4.8 |
| Shutdown | Load down, rods in, boron up to its cold value before the water cools | Xenon peak some 8 to 10 h later; the core stays subcritical by at least 1 % throughout |
| Cooling by steam | Steam dump at 50 °F/h | 450 K after 4 h |
| Cooling by residual heat removal | At most the same rate; the last pump stopped near the end | 333 K after 4 h or more; Zion's design basis of 16 h is listed. 72 t of water charged on the way down |
| Cold shutdown | Pressurizer cooled by auxiliary spray and filled | The state of the start but for decay heat, xenon and boron |

About four days in all.

## 6. Gate

As milestone 4 plan §6. The Captain is asked whether to repeat the BEAVRS and NEACRP comparisons; the cusping correction can move the NEACRP ones, the rest of the milestone neither.

## 7. Left out

| Left out | What stands for it |
|---|---|
| Turbine, condenser, feedwater heaters, tertiary loop (P10, P14) | A steam demand and a feedwater temperature |
| Trips, safety injection, accidents | Nothing: a trip without a fault |
| Boric acid tanks, purification, gases | Charged water of chosen boron |
| Filling, venting, refuelling | The run begins with a closed plant full of water |
| Subcooled boiling, cross flow, DNB margin, pin powers, detector signals, assessment of the discontinuity factors | Milestone 6 |
| Burnup during the trip (P11) | Fresh fuel; some two days at power |
| Losses that change with the flow | Constant, as in 4.x; expected to matter by some per cent in cold water [INFERENCE] |
| Heat in the wall of the pressurizer | No source gives its thickness |

## 8. Additions to the Zion data set (for approval, as far as filled)

| Quantity | SI value | Printed value | Source |
|---|---|---|---|
| **Secondary side, each steam generator** | | | |
| Water volume, full load; no load; linear between [OURS] | 52.0 m³; 99.8 m³ | 1838; 3524 ft³ | UFSAR 5.4-2 |
| Steam volume, full load; no load | 114.1 m³; 66.4 m³ | 4030; 2344 ft³ | same |
| Steam flow at full load | 441 kg/s | 3.5e6 lb/h | same |
| Steam pressure at full load | 4.96 MPa | 705 psig | same |
| Feedwater temperature at full load | 493.5 K | 428.6 °F | same |
| Feedwater temperature at part load [OURS] | 427.6, 440.9, 472.0, 488.4 K at 24, 29.7, 66.5, 89 % power; 322 K at no load; linear between | 320, 344, 400, 429.5 °F, each less 10 °F, by which Zion's is lower at full load; 120 °F | McGuire and Catawba, measured: ML010040120 chapter 5; no load: condensate, Westinghouse manual §7.2.2.1 |
| Steam dump capacity | 176 kg/s per steam generator at 4.96 MPa | 40 % of full steam flow at full-load steam pressure | UFSAR vol. 4, §7.7.1.1.1.6.1 |
| Steam dump fully open above its set pressure by | 0.69 MPa | 100 psi, after integration | Westinghouse manual §11.2.2.1 |
| Steam safety valves, each steam line: five, set at | 8.17, 8.38, 8.44, 8.51, 8.58 MPa | 1170, 1200, 1210, 1220, 1230 psig | Westinghouse manual §7.1.3.4, another plant |
| Their flow, all 20 | 109 % of full steam flow | 16,467,380 lb/h of 15.07e6 | same |
| Steam relief valve, each steam line: one, set at; fully open at [OURS]; flow | 7.86 MPa; 8.17 MPa; 10 % of full steam flow | 1125 psig; 1170 psig, the first safety valve's; at no-load pressure, 1092 psig | same, §7.1.3.3 |
| Shell of the steam generator, lower part | 71.5 mm | 2.813 in | Surry, same type: ML19093A567 Table 4.2-1 |
| Shell, upper part [OURS] | 93 mm | 3.7 in: Turkey Point's 3.5 in at 166 in, in proportion to the diameter of 175.75 in | ML011130297 Table 4.1-4 |
| Mass and heat capacity of the shell, each [OURS] | 142 t; 78 MJ/K | from the two thicknesses, the outer diameters, the height and the volume of UFSAR 5.4-2; without separators and tube wrapper | — |
| **Pressurizer full, 5.3: approved by the Captain 2027-01-01** | | | |
| Largest letdown | 7.57 kg/s | 120 gal/min | Zion UFSAR §5.2.5.1: a leak of 10 gal/min is 0.083 of it; Westinghouse manual §19; Byron/Braidwood UFSAR Table 9.3-2 (ML19170A384) |
| Largest charging, seal water not counted | 6.31 kg/s | 100 gal/min | Zion UFSAR §5.2.5.1: the same leak is 0.100 of it; Byron/Braidwood, same table |
| Largest auxiliary spray [OURS] | 6.31 kg/s | the whole charging flow, which then no longer enters the loop | no source gives a limit of its own; Salem 2 sprayed 75 and 120 gal/min (ML18086A357 Figs. 6.5.1, 6.5.2) |
| Temperature of the auxiliary spray [OURS] | 327.6 K | 130 °F, charging water before the regenerative heat exchanger | Westinghouse manual §4.1.3.1 |
| **Residual heat removal** | | | |
| Pumps, heat exchangers, pressures lost, cooling water | §3 5.4, table of each train | Wolf Creek in the place of Zion (the Captain, 2027-01-02); Zion's 2 × 8.21 MW are no longer used | Wolf Creek Table 5.4-8, Fig. 5.4-8 |
| Put in service below | 450 K; 3.03 MPa | 350 °F; 425 psig | same; §5.4.7.1 |
| **Neutron source** | | | |
| Primary sources | two assemblies, second row from the edge on opposite sides, one place beside the axis | Fig. 4.2-3 | UFSAR |
| Strength each, at Salem 2 | 7.5e8 1/s | 0.15 Ci of Cf-252 | ML18086A357 p. 5 |
| **Operation** | | | |
| Heating and cooling rate: normal; design limit | 27.8 K/h; 55.6 K/h | 50 °F/h; 100 °F/h | UFSAR §5.3.2.3; §5.3.3.3.1 |
| Pressure with the pressurizer full | 2.31 to 2.86 MPa | 320 to 400 psig | Westinghouse manual §19, excerpt |
| Startup rate, at Salem 2 | at most 0.4 decades per minute | 0.4 DPM | ML18086A357 p. 73 |
| Dilution near critical, at Salem 2 | at most 100 pcm/h | same | same |
| Open: overlap of the control banks; programme of the coolant temperature; laminar heat transfer | | | the documents of §1.3 |

*A misprint in the source:* UFSAR Table 5.4-2 prints 5.627 × 10⁶ Btu for the heat content of the secondary side at rated load. Its own volumes give 5.2 × 10⁷; the no-load value beside it, 9.628 × 10⁷, agrees with its volumes within 1.2 %. The exponent must be 7. Not used.

*Another misprint:* the text of Salem 2's report (p. 148) gives 1200 gal/min of auxiliary spray; its two figures say 120, which also fits the rates of pressure fall beside it.

*Derived [OURS]:* water in the four secondary sides 295 t at no load, 162 t at full load; heat capacity at no load 1.60 GJ/K, against 1.11 of the primary water and 0.75 of the metal.

## 9. Risks

| Risk | Consequence | Mitigation |
|---|---|---|
| 5.1 rebuilds what works | Much work without visible gain, old results moved | The runs of 4.8 as regression; parts limited to §2.1 |
| Flow so slow that channels do not converge | No cold state | First trial (§2.2), before anything is built |
| A full system is stiff: pressure moves by MPa on kilograms | Small steps, slow phase | Pressure is an unknown of the same Newton system; letdown acts within the step |
| Passing criticality over ten decades | Steps too small or a pass that chases its own power | Steps sized by the period; the startup rate limited by the operator, as in a plant |
| Controllers and long steps swing against each other | A false oscillation | Controllers solved within the step, not from the last one |
| The two-hour target is missed | The target of version 0.1 is open | Profile first; each phase timed from 5.2 on; the miss reported with what it would take |
| Cold reactivity unproven | Boron margin in the cold state unknown | §1.4; the core is critical only when hot |
| The milestone is large | Late | 5.1 to 5.6 are useful each by itself |

## 10. Changes

| Date | Change |
|---|---|
| 2026-12-31 | First draft, after the Captain's decisions of the day (§1.1). |
| 2026-12-31 | Approved by the Captain with Proposals 1, 5, 6 and the run list of §1.4; she supplied the four documents of §1.3. Trials of §2.2 done; contract of 5.1 frozen. |
| 2027-01-01 | 5.2 prepared, not started: steam dump, steam valves and shell found and entered in §8, none approved yet; the steam valves become a component of their own (the Captain). |
| 2027-01-01 | The three documents for 5.2 read; feedwater temperature at part load added to §8. The Captain approves the data of 5.2; the relief valve of the steam side is fully open at 1170 psig. Contract of 5.2 frozen (§3). |
| 2027-01-01 | 5.2 done (§3, Result). Clarified after the freeze, in text only: more than one steady demand under a steep feedwater table, and steady states refused when steam valves take more than boils (TM §17.11, input contract §9a). |
| 2027-01-01 | §8: letdown, charging and auxiliary spray for 5.3 found and proposed; approved by the Captain the same day. Contract of 5.3 frozen (§3). |
| 2027-01-01 | 5.3 done (§3, Result). |
| 2027-01-02 | 5.4 done (§3, Results). |
| 2027-01-01 | §1.4: run list of the cold references changed and approved by the Captain: control banks in, cold and halfway to hot, in place of all banks in. |
| 2027-01-02 | Cold references done and compared (§1.4, Result): accepted by the Captain with the caveat that the power statistics miss their targets; hole H23 for DM3. Proposal 4 approved. §2.4 corrected: part of the residual heat pumps' flow goes round the core through the loops. |
| 2027-01-02 | The Captain prefers data of generic Westinghouse parts to Zion's own and to our estimates, and asks for a literature search before 5.4 freezes. Found and read through a web reader, to be downloaded by her: §3 5.4, *Prepared*. |
| 2027-01-02 | The Captain: Wolf Creek's residual heat removal and TRACE's heat transfer at low flow. Sources compared with their pages. Contract of 5.4 frozen (§3). |
