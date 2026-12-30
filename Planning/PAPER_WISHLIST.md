# Paper wishlist

Asked for by the Captain, 2026-12-29: what to read before building, so that nothing is guessed. Papers go to `Resources/`.

## Wanted

| Priority | Paper | What it must settle | Where |
|---|---|---|---|
| 1 | WCAP-14574-A, *License Renewal Evaluation: Aging Management Evaluation for Pressurizers* (Westinghouse Owners Group, non-proprietary, 180 pages) | For 4.6: the pressurizer's shell and head thickness, heaters, spray and surge nozzles, internals, and the transients it is designed for | <https://www.nrc.gov/docs/ML0106/ML010660292.pdf> |
| 1 | *Westinghouse Technology Systems Manual*, §10.2 and §10.3 (pressure control, level control) | For 4.6: the controller of heaters, spray and relief valves; the water level over the coolant temperature (25 % to 61.5 %, so far from a search excerpt) | <https://www.nrc.gov/docs/ML1122/ML11223A287.pdf>, <https://www.nrc.gov/docs/ML1122/ML11223A290.pdf> |
| 2 | WCAP-16428-NP Rev. 1, a series 84 pressurizer (D. C. Cook) | Dimensions of that series, 84 in inside as Zion's | <https://www.nrc.gov/docs/ML0612/ML061240078.pdf> |
| 2 | Zion UFSAR, volume 4 (chapters 6 and 7) | Relief and safety valve capacities as printed, reactor trips, control systems | <https://www.nrc.gov/docs/ML0813/ML081370017.pdf> |

## Open questions, no paper known

Nothing to fetch; a paper that answers one is welcome.

| Question | Why it matters |
|---|---|
| Do the cross sections of an unrodded assembly beside rodded ones need a term of their own in a nodal code? | Our neighbour correction may lack it with several banks in. To be asked only if the Monte Carlo slices point there; first read `jne-06-00014.pdf` in `Resources/` |
| How do the coolant loops mix in a Westinghouse vessel, for instance measured by core outlet thermocouples while one loop is cooler or its pump stands? | The mixing widths of the milestone 4 plan (§3 4.5) come from a model of a German vessel (ROCOM) |

## Read

| Paper | Read | What it settled |
|---|---|---|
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
| WCAP-7964, "Axial Xenon Transient Tests at the Rochester Gas and Electric Reactor" (NRC ML22325A280) | Measured period and damping of the axial swing: a validation case |
