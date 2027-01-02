# Plant Model

What the simulator models of the plant outside the core, and what it leaves out. Asked for by the Captain, 2026-12-30. As of the close of milestone 4; updated in the commit that builds or drops something here. Part of the concept map since 2026-12-30: "Concept" is a node of [CONCEPTS](CONCEPTS.md), whose code [CODE](CODE.md) names.

Values and their sources: [milestone 4 plan](../MILESTONE_4/MILESTONE_4_PLAN.md) §8. Equations: [theory manual](../THEORY_MANUAL.md) §17. Papers still needed: [wishlist](../PAPER_WISHLIST.md). Terms: [DEFINITIONS](DEFINITIONS.md). The data are those of Zion, a four-loop Westinghouse plant, completed from like plants.

| Loop | State |
|---|---|
| 1 Primary loop | Built in milestone 4 |
| 2 Secondary loop | Scope proposal, P10 of the [project plan](../PROJECT_PLAN.md) §6 |
| 3 Tertiary loop | Scope proposal, P14 |

Any other plant can be put together from the same parts (5.1): circuits, valves, water sources, heated pipes and heat connections; none of the plants below uses these yet. Water outside the circuit of the core carries no boron.

## 1. Primary loop

### 1.1 Modelled components

"Weak" is what better data could replace.

| Component | Concept | How | Data from | Weak |
|---|---|---|---|---|
| Hot, suction and cold legs | `LoopLegs` | Pipes in cells, with metal | Zion UFSAR (diameters), FLECHT NUREG/CR-2401 (lengths, heights) | Lengths of a like plant, 6 % too much volume; pressure drops are the designers' estimates |
| Steam generators, primary side | `SteamGenerator` | Inlet and outlet plenum, tubes in 20 cells; metal of tubes, tube sheet and channel head | UFSAR; EPRI 1014982 (tube sheet); NUREG-1922 (radius of the head) | Thickness of the channel head is our estimate, 7.5 in; the bend of the tubes counted as straight |
| Coolant pumps | `Pump` | Head and torque over all flows, rotor that turns forward only, metal of the casing | UFSAR (rating, inertia); BEMUSE Table A.41 (curves); Doel 2, NUREG/IA-0008 (casing) | Rated torque derived from the motor; casing of another plant |
| Downcomer | `LoopLegs` | A quarter per loop, with vessel wall, thermal shield and core barrel | FLECHT; BEMUSE Tables A.27 to A.40 | No flow between the quarters |
| Lower and upper plenum | `Plena` | A part per loop, with vessel and internals | UFSAR, FLECHT, BEMUSE | Shape of the internals |
| Upper head | `Plena` | One mixed volume with metal, small flow in from the downcomers and out to the upper plenum | BEMUSE | Openings derived from one printed flow, 22.2 kg/s |
| Core bypass | `CoolantChannel` | One channel beside the assemblies, with baffle and core barrel | BEAVRS input (5 %); BEMUSE | One path for guide tubes, baffle and nozzle leakage together. By choice a pipe of the loop, whose flow may turn (5.4) |
| Residual heat removal | `ResidualHeatRemoval` | Two trains: pump, heat exchanger of 20 cells, two valves, pipes from hot legs 1 and 4 to the cold legs; cooling water of given flow and temperature | Wolf Creek Table 5.4-8, Fig. 5.4-8; pump curve of Vogtle | No check valves; water volume and inertia of the pump are ours; valves by schedule only |
| Surge line | `LoopLegs` | A pipe with metal on the hot leg of loop 4 | UFSAR; BEMUSE Table A.26; Zion system sourcebook | Its loss; its heights |
| Pressurizer | `Pressurizer` | Water and steam, each with one temperature, at one pressure; proportional and backup heaters, spray from two cold legs, relief and safety valves, each following the pressure between two set points or worked by hand. It may start full of water, and its valves then pass water | UFSAR; volumes, dead band and opening of the safety valves from the Westinghouse manual, §3.2 and §10.2 | Which loops give the spray is a like plant's (SNUPPS); constant heat loss set so that the plant stands still; no heat of the wall |
| Relief tank | `Pressurizer` | Water and nitrogen at one temperature that condense the steam, until the rupture disks break | UFSAR; nitrogen pressure from the manual | What leaves after the disks break is not followed |
| Charging, seal water and letdown | `Charging` | Charging flow into the end of the cold leg of loop 3, seal water into every pump, as much out of the start of that leg, unless the letdown follows a schedule or holds the pressure or the water in the pressurizer; part of the charging can be sprayed into the pressurizer. Flows and boron are knobs | Flows and temperatures from the Westinghouse manual §4.1; largest flows from the UFSAR and Byron/Braidwood | The letdown reaches what it holds within the step, without the delay of a controller; the tanks, heat exchangers and the delay of their pipes left out |
| Pressure boundary | `SystemPressure` | In the place of the pressurizer, by choice: the pressure imposed at the end of the surge line, constant or by a schedule | UFSAR | For tests and comparisons |

### 1.2 Modelled phenomena

| Phenomenon | Concept | How | Weak |
|---|---|---|---|
| Transport delay | `LoopLegs` | Water carries its enthalpy from cell to cell | A front is smeared over some cells |
| Friction and form losses | `LoopClosure` | Loss coefficients on the flow squared | Constant with the flow; the two sources differ by 43 % for the vessel |
| Weight and natural circulation | `LoopClosure` | Density differences over height drive the flow; with all pumps stopped they alone do | Flow within 5 % of Zion's own test of 1973; temperature rise 13 % below Salem 2, above McGuire and Catawba |
| Inertia of water and rotors, coastdown | `LoopClosure`, `Pump` | Momentum per connection, balance of each rotor | No friction torque, since no source gives one; against tests at Salem 2, McGuire and Catawba the flow falls too slowly, by 2.5 to 5.9 % of its start within 10 s |
| Reversed flow | `LoopClosure` | In every part but the core's channels, for instance through a stopped pump | A run stops when a core channel turns |
| Thermal expansion | `SystemPressure` | Water leaves or enters by the surge line as densities change; the pressurizer takes it up and the pressure follows | Densities at one system pressure |
| Heat to the steam generators | `SteamGenerator` | Per tube cell, by its conductance to one secondary temperature; the total is the heat load. With a secondary side (2027-01-01) to the steam of its own steam generator, in either direction | Conductance constant with flow and power |
| Boiling around the tubes | `SecondarySide` | One volume of water and steam per steam generator, both saturated, with its shell, feedwater, a common steam line and steam valves | No level, no circulation in the shell, dry steam, no loss in the steam line |
| Pump heat | `Pump` | The shaft power heats the pump's water | — |
| Heat stored in metal | `MetalHeat` | Walls in layers, conduction within, a constant heat transfer coefficient to the water | Coefficients of full flow; 1000 W/(m² K) estimated in upper head and surge line |
| Mixing of the loops at the core | `VesselMixing` | Sectors as wide as each loop's share of the flow, with blurred borders | The mixing width 0.2 is from a 1:5 model of a German vessel (ROCOM), and taken alike above the core, where nothing was measured |
| Core and loop together | `LoopClosure` | Flow, temperatures and pressure drop agree in every step | — |
| Boiling and condensation in the pressurizer | `Pressurizer` | At once, as soon as a region passes saturation; spray condenses steam until it is saturated itself | No heat passes between water and steam otherwise, nor to the wall: a compression is as stiff as it can be |
| Boiling in the loop, surge line included | `LoopClosure` | Water and steam in equilibrium at one speed, as in the core channels, where the pressure falls below saturation; the run says where and how much. Steam alone stops it | Real steam collects in the upper head, rises in the surge line, takes head from a pump and outruns the water |
| Boron moving with the water | `BoronTransport` | With the flow through core, loop and pressurizer, one value per cell; steam carries none out of the pressurizer | The cells blur a sharp front; no boron settles out |

### 1.3 Components not modelled

| Component | What it would change | When |
|---|---|---|
| Charging that follows the water level; cut-off of the heaters at low level | How the level settles; today the letdown can hold it at once | With automatic control, P10 |
| Integral and rate parts of the pressure controller; valves that close below the pressure they opened at | How the pressure settles after a disturbance | With automatic control, P10 |
| Heat of the pressurizer's wall | A slower return of the pressure | When a source gives its thickness |
| Automatic control and reactor trips | The plant acting by itself: rods on coolant temperature, trips on pressure, flow and power | P10 |
| Temperature sensors in bypass lines of the legs | What control and trips see, with its delay | P10 |
| Loop stop valves, two per loop; Zion has them, most such plants do not | Isolating a loop; a stopped loop without backflow; starting a cold loop | Not planned |
| Safety injection and accumulators | Loss of coolant, steam line break | Not planned |

### 1.4 Phenomena not modelled

| Phenomenon | What it would change | When |
|---|---|---|
| Cross flow between assemblies | Differences between neighbouring channels even out on the way up | Milestone 6, scope 4 |
| Steam that parts from the water: a bubble in the upper head, layers, pumps that lose head | Loss of coolant; natural circulation with steam | Not planned |
| Gas that does not condense | Nitrogen from accumulators, hydrogen | Not planned |
| Flow within a plenum or between downcomer quarters | The sectors as a result, swirl included | Not planned; CFD on ROCOM first, if ever |
| Layers of hot over cold water in legs and surge line; cold water sinking in the downcomer | Natural circulation with one cold loop | Not planned |
| Losses that change with the flow (Reynolds number) | Natural circulation, a few per cent | Not planned |
| Sound waves, local pressure in the densities | Water hammer; densities by up to 0.3 % | Not planned |
| Heat losses of pipes and vessels | Small, slow | Not planned; the pressurizer's is modelled |
| Friction torque of the pumps | The end of a coastdown | Can be added when a source is found |
| Breaks and leaks | Loss of coolant | Not planned |

## 2. Secondary loop (scope proposal, P10)

The water and steam that carry the heat from the steam generators to the turbine and come back as feedwater. **Today** (2027-01-01) a plant may have the steam generators' *secondary side*: per steam generator one *boiling volume* of water and steam with its shell, joined at a *common line*, with *feedwater* on a programme and *steam valves*. The *steam demand* is then the knob and the heat load a result. Without it the heat load stays a knob with one secondary temperature.

| Part | What it adds | Data at hand |
|---|---|---|
| Steam generators, secondary side | Water content, steam pressure and level; boiling around the tubes | Zion UFSAR Table 5.4-2; BEMUSE; Westinghouse manual §3.2 |
| Steam lines with isolation, relief and safety valves | One loop's steam shut off; steam line break | To be collected: Westinghouse manual §7.1 |
| Turbine with its valves | The load as the student's knob; turbine trip | To be collected |
| Steam dump to the condenser | A load drop without a reactor trip | To be collected: Westinghouse manual, Zion UFSAR volume 4 §7.7 |
| Condenser, steam side | Where the steam ends; its pressure from the tertiary loop | To be collected |
| Condensate, feedwater, heaters and pumps | Loss of feedwater; colder feedwater | To be collected: Westinghouse manual §7.2 |
| Auxiliary feedwater | Decay heat after a trip | To be collected |
| Control: level, steam dump, rods on coolant temperature | The plant acting by itself | Westinghouse manual §8.1, §11.1, §12.1 to be collected; §10.2 and §10.3 here |

Phenomena it needs: two-phase flow with natural recirculation, shrink and swell of the level, heat transfer that depends on flow and pressure, critical flow of steam. The first step, decided 2026-12-31 for milestone 5: the secondary side of the steam generators as one boiling volume each, with steam demand and feedwater, without shrink and swell. The rest of the table stays a proposal.

## 3. Tertiary loop (scope proposal, P14)

The cooling water that takes the condenser's heat to a lake, river or cooling tower. **Today** nothing of it exists, and nothing can until the secondary loop has a condenser.

| Part | What it adds | Data at hand |
|---|---|---|
| Condenser, cooling-water side | The condenser's pressure from the water's temperature and flow, and with it the turbine's power | To be collected |
| Circulating water pumps | Loss of condenser vacuum, turbine trip | To be collected |
| Heat sink: lake, river or cooling tower | Summer and winter; Zion took its water from Lake Michigan | To be collected |

It acts slowly and weakly on the reactor. Its use is to show the plant's efficiency and the loss of the heat sink. An imposed cooling-water temperature and flow would do for the first version.

## 4. From cold shutdown to full power and back (P15, milestone 5)

One run of a day or more through every state of the plant. **Today** a run starts critical, at one pressure, with at least one pump running; its pressurizer may be full of water. From hot zero power to full power and back it can be run with what is built, if every schedule is written beforehand.

| Phase | What happens | Missing in the engine | Missing data |
|---|---|---|---|
| Cold shutdown | Core subcritical by boron and rods, coolant cold, pressure low, pumps at rest | Subcritical core held up by a neutron source; residual heat removal, and a steady loop without a running pump; heat transfer in very slow flow. The last three built 2027-01-02 (5.4) | At hand 2026-12-31: places of the sources (Zion), their strength (Salem 2); 2027-01-02: residual heat removal (Wolf Creek) |
| Drawing the bubble | Pressurizer full of water; its heaters boil the first steam | Nothing since 2027-01-01 | Procedure and pressures at hand |
| Heating | Pumps heat plant and metal over hours | The water of the steam generators' secondary side, some 300 t, which takes part of the heat; losses that change with the Reynolds number are left out, expected to matter by some per cent | Limits of the heating rate at hand; pump torque in cold water |
| First criticality | Rods out, boron diluted, the count rate rises | The source, as above; steps that follow a core still below critical | Procedure |
| Rise to full power | Heat load, rods and boron together, while xenon builds | An operator | Programs of coolant temperature and pressurizer level over the load |
| Shutdown | Load down, rods in, xenon peaks after hours | An operator | — |
| Cooling | Steam generators first, then residual heat removal; boron up before the water cools | Residual heat removal (built 2027-01-02, by hand or at a steady state; no control of the rate); steam dump, for which the heat load stands today | Limits of the cooling rate |

- *Operator:* rules that read the plant and move the knobs. Today only the devices of the pressurizer react to what they measure; load, rods, boron, charging and pumps follow schedules fixed before the run.
- *Long runs:* storing a run and continuing it. Today every run begins at a steady state.
- *Fuel at low temperature:* gap and conductivity below operating temperature are to be checked against their ranges.
- *Boiling at low pressure* in core and loop is not expected on this way, and only the message about steam would show it.
