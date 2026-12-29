# Paper wishlist

Asked for by the Captain, 2026-12-29: what to read before building, so that nothing is guessed. Papers go to `Resources/`.

## Wanted

| Priority | Paper | What it must settle | Where |
|---|---|---|---|
| 1 | "PWR transient xenon modeling and analysis using studsvik CMS" | How a production code holds the power in a xenon transient: boron search per step, rods, order of the updates | ResearchGate 266071212 |
| 2 | "Nonlinear stability and limit cycles in xenon-induced reactor oscillations" | When the total power itself is unstable with xenon, at which power coefficient. Largely answered on 2026-12-29 by Oka §6.3 and the Chalmers paper: possible, close to the edge in a real PWR; this one would give the limit as a formula | ScienceDirect S0149197019300885 |
| 1 | "Solution of the BEAVRS benchmark using the nTRACER direct whole core calculation code" (2015) | Bank worths and power shapes with banks in, against OpenMC: where our banks A and SE go wrong | doi 10.1080/00223131.2015.1038664 |
| 2 | "Spatial instability analysis in pressurized water reactors" | Stability of each xenon mode with its feedback; a check for the axial swing | ScienceDirect S0306454910003841 |
| 2 | A code manual with the input and output of a xenon transient at constant power (SIMULATE-3 or a newer PARCS than our 2009 draft) | The options users expect | the Captain's sources |
| 3 | A paper on cross sections of an unrodded assembly beside rodded ones in a nodal code | Whether our neighbour correction lacks a term with several banks in | no title yet; first read `jne-06-00014.pdf` in `Resources/` |

## Free, to be fetched and read by the Deputy

| Paper | For |
|---|---|
| WCAP-7964, "Axial Xenon Transient Tests at the Rochester Gas and Electric Reactor" (NRC ML22325A280) | Measured period and damping of the axial swing: a validation case |
| "Development of a modal reduced-order model of xenon oscillations in PWRs" (Chalmers 554246) | Read 2026-12-29: the total power of Ringhals decays by 0.001 per hour only, axial offset −0.05 per hour with a period of 28 h |
| "Simulation of the BEAVRS Benchmark using VERA" (OSTI 1658018) | Bank worths, looked up 2026-12-29 |
| "Benchmark Calculation for BEAVRS Cycles 1 and 2 Using the SCALE 6.3/Polaris-PARCS v3.4.2" (OSTI 2583839) | The same, looked up 2026-12-29 |
| B. Forget, "Lessons Learned from the BEAVRS Benchmark", IAEA event 302 | Bank worths of eight Monte Carlo codes, looked up 2026-12-29 |
