# Paper wishlist

Asked for by the Captain, 2026-12-29: what to read before building, so that nothing is guessed. Papers go to `Resources/`.

## Wanted

| Priority | Paper | What it must settle | Where |
|---|---|---|---|
| 2 | A paper on cross sections of an unrodded assembly beside rodded ones in a nodal code | Whether our neighbour correction lacks a term with several banks in; only if the Monte Carlo slices point there | no title yet; first read `jne-06-00014.pdf` in `Resources/` |
| 2 | Measurements of how the coolant loops mix in a Westinghouse reactor vessel, with all pumps running and with one stopped, and the directions of its nozzles against the core map | The mixing widths of the milestone 4 plan (§3 4.5), now taken from a model of a German vessel (ROCOM), whose report has no map for three running loops | no title yet |

## Read

| Paper | Read | What it settled |
|---|---|---|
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
