# Paper wishlist

Asked for by the Captain, 2026-12-29: what to read before building, so that nothing is guessed. Papers go to `Resources/`.

## Wanted

Found 2027-01-02 for sub-milestone 5.4 and later. The first three were opened and read in part through a web reader, the last two seen only as excerpts of a search. The NRC's site refuses downloads by a program. What the plant model still lacks: [PLANT_MODEL](DBC/PLANT_MODEL.md).

| Document | Link | For | What it holds |
|---|---|---|---|
| *Wolf Creek*, updated safety analysis report, chapter 5 | <https://www.nrc.gov/docs/ML2313/ML23135A170.pdf> | 5.4, first | Four-loop Westinghouse plant, 3579 MW with the heat of its pumps. Table 5.4-8: pumps and heat exchangers of the residual heat removal. Notes to Fig. 5.4-8: pressure, temperature and flow at every point of the circuit. Fig. 5.4-9 and 5.4-10: cooldown curves, calculated |
| *Vogtle 1 and 2*, updated safety analysis report, chapters 4 (part 2), 5 and 6 (part 1) | <https://www.nrc.gov/docs/ML2110/ML21102A228.pdf> | 5.4 | The like plant to check it by: Tables 5.4.7-1 and -2, pump curve Fig. 5.4.7-2, cooldown curves Fig. 5.4.7-3; the figures are pictures, which the web reader does not show |
| *TRACE V5.0 Theory Manual* | <https://www.nrc.gov/docs/ML1200/ML120060218.pdf> | 5.4 | Heat transfer in rod bundles at low flow: Kim and Li, El-Genk, pp. 260 to 263 |
| *Salem 2 startup test report, part 2* | <https://www.nrc.gov/docs/ML2004/ML20040E792.pdf> | 5.7, 5.9 | Measured: boron mixing and cooling in natural circulation, from 555 to 480 °F in 4 h (§2.11) |
| BNL-NUREG-41512, natural circulation cooldown tests at Diablo Canyon, San Onofre and Palo Verde | <https://inis.iaea.org/records/zs6s7-vcp02/files/20016448.pdf?download=1> | 5.9 | Measured: cooling at 20 and 50 °F/h, boron mixed within two hours |

Not needed, since TRACE gives its formulas: El-Genk, Su and Guo 1993, Int. J. Heat Mass Transfer 36 (paywalled).

## Open questions, no paper known

Nothing to fetch; a paper that answers one is welcome.

| Question | Why it matters |
|---|---|
| Do the cross sections of an unrodded assembly beside rodded ones need a term of their own in a nodal code? | Our neighbour correction may lack it with several banks in. To be asked only if the Monte Carlo slices point there; first read `jne-06-00014.pdf` in `Resources/` |
| How do the coolant loops mix in a Westinghouse vessel, for instance measured by core outlet thermocouples while one loop is cooler or its pump stands? | The mixing widths of the milestone 4 plan (§3 4.5) come from a model of a German vessel (ROCOM) |

## Looked for in vain

| Document | Result |
|---|---|
| Zion UFSAR, volume 5, with chapter 9 (charging, letdown and seal water of Zion itself) | Not in the NRC's database, neither by number nor by name (the Captain, 2026-12-30). A like plant's values are used in 4.7 |
| The thickness of the upper shell of Zion's own steam generators, and the set pressures of its steam safety valves | Not in volumes 3 and 4 of its safety report (searched 2027-01-01). Zion's system sourcebook (NRC ML17285A023) counts five safety valves and one relief valve per steam line, without set pressures. Like plants stand in, above |
| Water volume of the residual heat removal circuit of any Westinghouse plant | Not found 2027-01-02. Small against the primary's 360 m³ |

## Read

| Paper | Read | What it settled |
|---|---|---|
| *Westinghouse Technology Systems Manual*, all sections in one file (NRC ML20057E160, from the Captain), §1.2.7, §3.2, §7.1, §7.2, §11.1, §11.2 | 2027-01-01, in part | Safety valves: five per steam line, set at 1170, 1200, 1210, 1220 and 1230 psig, all 20 together 16,467,380 lb/h, 109 % of full steam flow. Relief valve: one per line, 1125 psig, 10 % of its steam generator's flow at no-load pressure; not how far above 1125 psig it is fully open. Feedwater 120 °F from the condenser, 440 °F at full load. Water level 33 % at no load to 44 % at 20 % load, constant above; heights of the parts of the steam generator (Fig. 11.1-4). Steam pressure falls from 1092 psig at no load to full load (Fig. 1.2-6). No weight or thickness of the shell |
| *Surry, steam generator repair program* (NRC ML19093A567, from the Captain), Table 4.2-1, answer 8.1, Fig. 2.3-1 | 2027-01-01 | The same type as Zion's: lower shell 2.813 in; water 2153.8 ft³ at full load, 3581.8 at no load, together with the steam 109,000 and 170,000 lb. The volumes of Table 4.2-1 are those at no load (answer 8.1). No dry weight |
| *Turkey Point, safety report, chapter 4* (NRC ML011130297, from the Captain), Table 4.1-4 | 2027-01-01 | Smaller steam generators for the same 1085 psig: shell 3.5 in above, 2.63 in below, outer diameters 166 and 127.5 in |
| *McGuire/Catawba RETRAN benchmark analyses* (NRC ML010040120), tables of initial conditions in chapter 5 | 2027-01-01 | Feedwater temperature measured at part load: 320 °F at 24 % power, 344 at 29.7, 400 at 66.5, 429.5 at 89, 438 to 440 at full power. At 24 % power the model feeds 3.1 of 15.1 million lb/h |
| *Salem 2 startup test report* (NRC ML18086A357, from the Captain), §3.3, §6.0, §6.1 | 2026-12-30 | Measured coastdowns and natural circulation of a four-loop plant of 3411 MW, with three points of Zion's own test: the comparisons of the milestone 4 plan §5.2. Also spray and heater tests of the pressurizer (Figs. 3.4.1, 3.4.2), not used yet |
| *McGuire/Catawba RETRAN benchmark analyses* (NRC ML010040120, from the Captain), §5.3.1, §5.3.2 | 2026-12-30, in part | Coastdowns with four and three pumps, natural circulation; the authors had to lower the pump's inertia by 10 %. Its other plant transients need a secondary side and automatic control (P10) |
| *Westinghouse Technology Systems Manual*, §4.1 (NRC ML11223A214, from the Captain) | 2026-12-30 | The data of 4.7: charging heated from 130 to 500 °F by the letdown, which goes from 550 to 290 °F; charging 55, seals 32 of which 20 reach the loop, letdown 75 gal/min; boric acid 4 % by weight, 7000 ppm |
| WCAP-14574-A, *Aging Management Evaluation for Pressurizers* (NRC ML010660292, from the Captain) | 2026-12-30, in part | Construction of the 84 in pressurizers, heater plates that guide the surge past the heaters, cold surge water stays below as a layer. No thickness of the vessel's wall |
| *Westinghouse Technology Systems Manual*, §10.2 and §10.3 (NRC ML11223A287, ML11223A290, from the Captain) | 2026-12-30 | Set points and dead band of heaters, spray and relief valves; the controller's integral and rate parts, without numbers; the water level over the coolant temperature, 25 % at 557 °F to 61.5 % at 584.7 °F |
| WCAP-16428-NP Rev. 1, series 84 pressurizer of D. C. Cook (NRC ML061240078, from the Captain) | 2026-12-30, in part | Only the safety nozzle; no thickness of the vessel's wall |
| Zion UFSAR, volume 4 (NRC ML081370017, from the Captain) | 2026-12-30, in part | §7.2.2: relief valves 420,000 lb/h together, safety valves 1,260,000 lb/h, so 210,000 and 420,000 each |
| *W\* tube plugging criteria for series 51 steam generators* (NRC ML041970453, from the Captain) | 2026-12-30 | Not the thickness of the channel head: Fig. 4.3-1 is blanked out as proprietary |
| *Beaver Valley 1 and 2, series 51 steam generator sleeving report* (NRC ML042920319, from the Captain) | 2026-12-30 | The same: Fig. 3-2 is blanked out |
| *Diablo Canyon Unit 1, surveillance capsule B* (NRC ML26180A296, from the Captain), Figs. 6-3 and 6-4 | 2026-12-30 | Nozzles at 22° (outlet) and 67° (inlet) from an axis of the core |
| *Westinghouse Technology Systems Manual*, §3.1, §3.2, §9.2 (NRC ML11223A212, ML11223A213, ML11223A264, from the Captain) | 2026-12-30, in part | Neither which loop feeds which side of the core map nor the weight of the pump casing |
| WCAP-15363-NP Rev. 1, *Primary loop pump casings of H. B. Robinson 2* (NRC ML031320389, from the Captain), Fig. 2-1 | 2026-12-30 | Casing of a model 93 pump: inner radius 1.237 m, wall 7.5 in; bears out the casing of Doel 2 |
| Rohde et al. 2005, Nuclear Engineering and Design 235, 421-443 (from the Captain) | 2026-12-30 | The run with three running loops (Table 4, stat04) without its map, which is in FLOMIX-R D10 Fig. 3.2-4, already here (corrected the same day). The loop flows of the ROCOM runs in m³/h |
| EPRI 1014982, *Divider plate cracking in steam generators*, Table 3-11 (free, fetched to `Resources/th/`) | 2026-12-30 | Tube sheet of the series 51: 21.03 in thick, 135.00 in across |
| NUREG/IA-0008, Doel 2, Table 4.2 and the input deck (already in `Resources/th/`) | 2026-12-30 | Pump casing: 52 t, a sphere of 1.228 m inner radius, 0.282 m thick |
| NUREG-1922, *CFD analysis of steam generator inlet plenum mixing* (free, fetched to `Resources/th/`) | 2026-12-30 | Inlet plenum radius of a model 51 steam generator: 1.5954 m |
| Ryu et al. 2015, nTRACER on BEAVRS (from the Captain) | 2026-12-29 | Table 4: banks B, A, SE at 1230, 535, 455 pcm; the measurement stands, urus is low in A and SE. It lists SE measured as 471, the specification 461 |
| Kastin et al. 2019, "Nonlinear stability and limit cycles in xenon-induced reactor oscillations" (from the Captain) | 2026-12-29 | With the power free the fastest growing mode is the uniform one, the total power; the power feedback coefficient decides |
| Obaidurrahman and Doshi 2011, "Spatial instability analysis in pressurized water reactors" (from the Captain) | 2026-12-29, in part | Spatial modes; without feedback unstable beyond a size of 50 migration lengths |
| Kruners et al. 2010, "PWR transient xenon modeling and analysis using studsvik CMS" (from the Captain) | 2026-12-29 | Says nothing of how the power is held. Measured load follows of Ringhals 2: a possible validation, without the core data |
| Oka and Suzuki, §6.3 | 2026-12-29 | The one-point reactor with xenon can be unstable; slow, the operator corrects it |
| Modal model of Ringhals (Chalmers 554246) | 2026-12-29 | Free total power decays by 0.001 per hour only; axial offset −0.05 per hour, period 28 h |
| KOMODO manual, `%XENO` (imronuke.github.io/KOMODO/xeno) | 2026-12-29 | How a nodal code holds the power: power level and rod positions are given over time, and every step of 1 to 2 h finds the critical boron, or reports k. The same exact chains as ours, rates at the mean of both ends |
| VERA (OSTI 1658018), Polaris-PARCS (OSTI 2583839), Forget (IAEA event 302), NUREG/IA-0529 | 2026-12-29 | Bank worths, boron and temperature coefficients: `CODE_COMPARISONS.md`. VERA interpolates the boron along the insertion, as we do now |

## Free, still to be read

| Paper | For |
|---|---|
| *Westinghouse Technology Systems Manual* §19.0, Plant Operations (in `Resources/`, from the Captain, 2026-12-31; read in part): <https://www.nrc.gov/docs/ML1122/ML11223A342.pdf> | Milestone 5: the order, set points and limits of a startup from cold shutdown (Appendix 19-1). First of the four |
| The same, §5.1, Residual Heat Removal (the same): <https://www.nrc.gov/docs/ML1122/ML11223A219.pdf> | 5.4, and pressure control with the pressurizer full |
| The same, §11.2, Steam Dump Control (the same): <https://www.nrc.gov/docs/ML1122/ML11223A294.pdf> | 5.2 and 5.7: capacity and set points |
| The same, §8.1, Rod Control (the same): <https://www.nrc.gov/docs/ML1122/ML11223A252.pdf> | 5.7: overlap of the banks, coolant temperature over the load |
| WCAP-7964, "Axial Xenon Transient Tests at the Rochester Gas and Electric Reactor" (NRC ML22325A280) | Measured period and damping of the axial swing: a validation case |
| NUREG/IA-0468 Rev. 1, *RELAP5 model of Ringhals 4 against a load step test* (NRC ML20156A309, from the Captain) | Load steps of ±10 % at a three-loop plant, measured in 2015: once the secondary side and automatic control exist (P10) |
