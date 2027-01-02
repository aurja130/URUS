# Comparisons with measurements and other codes, and the limits we judge by

Asked for by the Captain, 2026-12-29. What the engine (urus) gives beside measurements and published
results, every limit with what it rests on, and which limits were changed after a result was known.
The contracts are the milestone plans, §5 of each; this file gathers them. Terms:
[DEFINITIONS](DBC/DEFINITIONS.md). What is still weak: [CLEANUP_LIST](CLEANUP_LIST.md).

Rules for reading it: only the column "Reference" or "Plant" judges the engine; other codes are listed, not
compared, because each has its own nuclear data and model. All engine results come from converged runs.
[INFERENCE] marks our own reasoning, not a source.

## 1. BEAVRS, beginning of cycle 1

Engine: `beavrs.h5` (ENDF/B-VII.1), 2 × 2 nodes per assembly, hybrid kernel, 2026-12-29, engine and tool `cb73d90`;
50 runs. 18 of 18 judged plant rows pass. Full table with tolerances: milestone 2 plan, 2.8 Result.

### 1.1 Critical boron at hot zero power (ppm)

| Rods | Plant | urus | VERA | Polaris-PARCS | PARCS, 238 groups | PARCS, 44 groups |
|---|---|---|---|---|---|---|
| Rods out (urus: D at step 213) | 975 | 981.6 | 975.9 | 958 | 960 | 917 |
| D in | 902 | 922.0 | 914.8 | 896 | 896 | 849 |
| D, C in | 810 | 826.9 | 817.1 | 795 | 798 | 739 |
| D, C, B, A in | 686 | 692.1 | 680.7 | 655 | 657 | 585 |
| All seven in | 508 | 506.3 | 491.9 | 464 | 472 | 379 |

nTRACER and OpenMC give k at the plant's boron instead (nTRACER's Table 3), so their figures are k − 1 in pcm: rods out −11 and
−80, D in +147 and +80, D and C in +96 and +23. The two rows with more banks are left out here: the paper states other
conditions for them than the specification (656 ppm instead of 686; bank SC not named).

### 1.2 Bank worths at hot zero power (pcm), each with the banks above it in

| Bank | Plant | urus | nTRACER | VERA | Polaris-PARCS | PARCS 238, 44 groups | Monte Carlo, lowest to highest |
|---|---|---|---|---|---|---|---|
| D | 788 | 774 | 776 | 779 | 794 | 762, 822 | 770 to 798 (8 codes) |
| C | 1203 | 1230 | 1210 | 1253 | 1276 | 1149, 1295 | 1233 to 1266 (8) |
| B | 1171 | 1219 | 1230 | 1196 | 1213 | 1302, 1399 | 1148 to 1230 (7) |
| A | 548 | 550 | 535 | 579 | 615 | 374, 451 | 496 to 578 (8) |
| SE | 461 | 466 | 455 | 488 | 526 | 342, 386 | 473 to 544 (7) |
| SD | 772 | 776 | — | 779 | 756 | 745, 816 | 767 to 844 (7) |
| SC | 1099 | 1095 | — | 1098 | 1112 | 973, 1103 | 1049 to 1137 (8) |
| All seven | 6042 | 6110 | — | 6172 | 6292 (our sum) | 5647, 6272 (our sums) | — |

**At which boron.** It decides banks A and SE. urus at a fixed 975 ppm, as NUREG/IA-0529 does: 778, 1203, 1300, **402**,
**347**, 773, 1087 pcm, with the same two misses as that report. VERA holds the boron constant for each bank, and where the plant
gives no critical boron it interpolates it along the insertion by the measured worths; that is the same idea as our rule
(the mean of the critical borons before and after the bank), found in the paper only after the rule was adopted. For nTRACER,
Polaris-PARCS and the Monte Carlo codes we did not find the boron stated in what we read.

**Radial slices against our own Monte Carlo** (campaign `banks`, 600 K, 550 K, 0.8 g/cm³, 975 ppm; not plant conditions):
C, B, A, SE 1016, 1308, 204, 181 (± 4) pcm by OpenMC, 1029, 1325, 197, 193 by urus.

### 1.3 Isothermal temperature coefficients (pcm/°F)

| Rods | Plant | urus | nTRACER | VERA | Polaris-PARCS |
|---|---|---|---|---|---|
| Rods out | −1.75 | −2.20 | −1.83 | −2.56 | −2.03 |
| D in | −2.75 | −3.44 | −3.29 | −4.01 | −3.49 |
| D, C in | −8.01 | −8.12 | −7.99 | −8.80 | −8.27 |

All four codes are more negative than the plant with D in. The Polaris-PARCS report prints −4.65 as the measured value there,
the specification −2.75.

### 1.4 Hot full power

| Quantity | Plant | urus | nTRACER |
|---|---|---|---|
| Boron at 25 EFPD (ppm) | 598 | 622.9, burnup bias of −61.2 ± 15.7 pcm included | 606 to 646 at 170 MWd/t, for 100 and 75 % power in the depletion; plant 599 there |
| Boron swing from zero power (ppm) | 377 | 358.7 | — |

### 1.5 Our own full-core Monte Carlo (OpenMC)

| Core | k, urus − OpenMC (pcm) | Assembly power rms | Largest | Seen while the method was made? |
|---|---|---|---|---|
| 3D, rods out (DM2) | +2 | 1.17 % | 3.16 % | Yes |
| 3D, bank D in (DM2) | +11 | 1.37 % | −3.72 % | Yes: trial versions were compared with it, 2026-12-27 (milestone 2 plan §3 2.8) |
| Radial slice, other loading (exam) | −40 | 1.22 % | 3.86 % | No |
| Radial slice, bank D in (exam) | +19 | 1.50 % | 4.63 % | Its runs were not; its edge is the one the reflector-face factors were made for, so only the other loading tests those |
| Radial slices with C, B, A, SE in as well | within 22 | 0.9 to 1.1 % | 3.5 % | No, with the same edge |
| 3D, 294 K, 2000 ppm, rods out | −42 | 1.31 % | −3.54 % | No |
| 3D, 294 K, 2000 ppm, control banks in | −91 | 2.10 % | +4.10 % | No |
| 3D, 450 K, 2000 ppm, control banks in | −60 | 2.17 % | −5.30 % | No |

The exam rows are those of the exam itself; with the finished library they are −42 and +13 pcm, 1.20 and 1.45 % rms.

The three cold rows (2027-01-02, milestone 5 plan §1.4) carry a caveat: their reference is noisy, σ of the assembly power 0.94, 1.41 and 1.28 % against a target of 0.30. They pass only within limits widened by that noise, 2σ; k is not affected.

## 2. NEACRP rod ejections

Engine: 2 × 2 nodes, layers of at most 10 cm, steps of 5 ms, 2026-12-29, milestone 3 plan 3.8. 35 of 39 judged numbers pass.
The four misses, accepted by the Captain 2026-12-29 and still counted as misses: power at 5 s of A2 and C2, peak of B2, centre
temperature of A2.

The tables are of that run. With the cusping correction (2027-01-02, milestone 5 plan §3 5.6, now the default) 37 of 39 pass: the peak
of B2 is +0.24 and the centre temperature of A2 +17.8; the power at 5 s of A2, +0.118, and of C2, +0.222, remain misses.

**Critical boron (ppm) and ejected worth (pcm)** against the refined PANTHER solution:

| Case | Boron: reference | urus | Report of 1993 (coarser mesh) | Worth: reference | urus |
|---|---|---|---|---|---|
| A1 | 561.20 | 561.00 | 567.7 | 824.3 | 820.4 |
| A2 | 1156.63 | 1159.73 | 1160.6 | 91.6 | 89.9 |
| B1 | 1247.98 | 1247.97 | 1254.6 | 826.2 | 822.3 |
| B2 | 1183.83 | 1187.08 | 1189.4 | 99.5 | 100.9 |
| C1 | 1128.29 | 1128.28 | 1135.3 | 949.1 | 944.4 |
| C2 | 1156.63 | 1159.73 | 1160.6 | 79.2 | 80.4 |

**Transient, difference from the reference of 1993** (points of nominal power; kelvin):

| Quantity | Case | Reference | urus | PANBOX | SIMTRAN | PANTHER, standard mesh | QUABOX/CUBBOX | Limit |
|---|---|---|---|---|---|---|---|---|
| Peak power | A1 | 117.9 | +12.0 | −14.6 | −33.4 | −28.0 | +14.5 | 33.4 |
| | A2 | 108.0 | +0.26 | 0.0 | +0.3 | −0.3 | +0.9 | 0.3 |
| | B1 | 244.1 | −4.7 | −4.1 | −13.0 | +20.0 | +306.6 | 20.0 |
| | B2 | 106.3 | **+0.31** | +0.3 | +0.3 | +0.1 | +1.1 | 0.3 |
| | C1 | 477.3 | −14.7 | −5.5 | −36.6 | +79.9 | +621.7 | 79.9 |
| | C2 | 107.1 | +0.45 | +0.3 | +0.6 | +0.1 | +1.9 | 0.6 |
| Power at 5 s | A1 | 19.6 | +0.53 | +0.1 | +1.2 | −0.1 | −0.1 | 1.2 |
| | A2 | 103.5 | **+0.13** | +0.1 | +0.1 | −0.1 | +0.7 | 0.1 |
| | B1 | 32.0 | +0.78 | +0.5 | +1.5 | +0.5 | +1.2 | 1.5 |
| | B2 | 103.8 | +0.28 | +0.3 | +0.2 | +0.1 | +0.8 | 0.3 |
| | C1 | 14.6 | +0.50 | +0.4 | +0.9 | +0.4 | +0.6 | 0.9 |
| | C2 | 103.0 | **+0.24** | +0.2 | +0.2 | +0.1 | +1.1 | 0.2 |
| Largest centre temperature at 5 s | A1 | 673.3 | +21.1 | +6.5 | +25.6 | −8.3 | — | 25.6 |
| | A2 | 1691.8 | **+20.7** | +1.8 | +19.8 | −2.3 | — | 19.8 |
| | B1 | 559.8 | +10.7 | +8.6 | +16.9 | +4.9 | — | 16.9 |
| | B2 | 1588.1 | −1.1 | −0.4 | +10.9 | −2.6 | — | 10.9 |
| | C1 | 676.1 | +21.3 | +17.5 | +34.6 | +20.7 | — | 34.6 |
| | C2 | 1733.5 | +17.7 | +5.5 | +26.8 | −0.2 | — | 26.8 |

Times of the peaks and Doppler temperatures at 5 s are all inside; milestone 3 plan 3.8.

## 3. LMW, slow rod movement

Against Bandini's nodal solutions on the same layers at most 0.51 % in power (limit 1 %), against a fine-mesh CUBBOX solution
at most 1.98 %, at 30 s (limit 2 %); static k within 0.4 pcm (limit 10); milestone 3 plan §5. The reference frozen first, QUANDRY's, was missed: 2.45 % at 20 s against a limit of 2 %; it is very
probably a coarse solution [INFERENCE], and the Captain approved the better reference in its place on 2026-12-27.

## 3a. The primary loop against startup tests

BEAVRS on the loops of Zion, 2026-12-31, `tools/comparisons/plant_tests.py`; milestone 4 plan §3 4.8, §5.2. The plants are like ours, not the same;
only the three points of Zion 1 belong to the plant whose data we use, and they are listed, not judged.

**Pump coastdown,** core flow over its start 10 s after the trip, and the largest difference within the 10 s:

| Pumps tripped | Plant | Measured at 10 s | urus at 10 s | Largest difference | Limit |
|---|---|---|---|---|---|
| 4 of 4 | Salem 2 | 0.545 | 0.569 | +0.037 | 0.05 |
| 4 of 4 | McGuire, Catawba | 0.524 | 0.569 | +0.046 | 0.05 |
| 3 of 3 | Salem 2 | 0.547 | 0.571 | +0.037 | 0.05 |
| 3 of 3 | McGuire | 0.530 | 0.571 | +0.041 | 0.05 |
| 1 of 4 | McGuire, Catawba | 0.862 | 0.887 | +0.025 | 0.05 |
| 1 of 3 | McGuire | 0.837 | 0.854 | +0.025 | 0.05 |
| 2 of 4 | Salem 2 | 0.737 | 0.778 | **+0.059** | 0.05 |
| 2 of 3 | Salem 2 | 0.659 | 0.712 | **+0.058** | 0.05 |

RETRAN, in the report on McGuire, stays within 0.02 to 0.03 in core flow after its pump's inertia was lowered by 10 % to meet one of these tests.

**Natural circulation:** temperature rise at 2.89 % power 34.8 °F, Salem 2 about 40 (limit 8). Flow in per cent of nominal, listed:

| Plant | Power (%) | Measured | urus |
|---|---|---|---|
| Zion 1, 1973 | 2.51 | 5.00 | 5.12 |
| Zion 1, 1973 | 4.51 | 5.99 | 6.28 |
| Zion 1, 1973 | 5.27 | 6.65 | 6.63 |
| Salem 2 | 1.91 | 4.20 | 4.65 |
| Salem 2 | 2.89 | 5.22 | 5.38 |

## 4. The limits and what they rest on

"Before" and "after" say whether the limit was fixed before we knew the engine's result for that row.

| Quantity | Limit | Rests on | Fixed |
|---|---|---|---|
| BEAVRS critical boron, zero power | ±50 ppm | Industry criterion cited in NUREG/IA-0529 §3.3.1; the same in NRC startup reports ML030700584 (South Texas 2) and BAW-10242 (ML032260113) | Before |
| BEAVRS bank worth, each | ±15 % or ±100 pcm, the larger | Startup-test criterion in ML030700584 and ML030420421 (Comanche Peak 1) | Limit before; **the boron it is taken at was changed after**, 2026-12-29: at 975 ppm A and SE fail, 16 of 18 rows |
| BEAVRS bank worths, total | ±10 % | ML020020227 (North Anna 1); at least 90 % of predicted in the first two | Before |
| BEAVRS temperature coefficients | ±2 pcm/°F | ML030700584, ML030420421, BAW-10242; ML020020227 allows ±3 | Before |
| BEAVRS full power boron, and swing from zero power | ±(50 ppm + 2σ of the burnup bias), now 52.6 | As critical boron; the bias from our depletion runs. That one criterion covers the swing is an [INFERENCE] | Before |
| Full core against OpenMC, k | 150 pcm + 2σ | The Captain's judgement, 2026-12-28; she holds it to be a wide margin. No published criterion | Before the exam. For the DM2 cores tightened from the proposed 300 after |
| Full core against OpenMC, assembly power | rms 2 %, largest 5 %, + 2σ | Our estimate of what a nodal method with single-assembly data can do [INFERENCE], fixed by the Captain | Before the exam; proposed before the DM2 results |
| Statistics of the DM2 reference | Target 0.30 %, reached 0.49 and 0.51 % | Accepted by the Captain, small against 2 and 5 % | **After**, 2026-12-29; it widens those limits by its 2σ |
| Statistics of the cold references | Target 0.30 %, reached 0.94 to 1.41 % | Accepted by the Captain with the caveat that the powers are then confirmed only loosely; hole H23, considered in DM3 | **After**, 2027-01-02; it widens those limits to about twice their size |
| NEACRP critical boron | 5 ppm | Other codes against the refined PANTHER solution: KOMODO within 0.8, NODAL3 on its finest mesh within 5 | Before |
| NEACRP ejected worth | 6 pcm | RESTA-3D within 5.4 of the same solution | Before; **how the worth is read (temperatures settled) was fixed after a first result**. Read with temperatures held the full-power worths miss; the reference's own powers contradict that reading |
| NEACRP transient numbers | One per case, §2 | The largest deviation, in the 1993 report, of the three 3D nodal codes that gave every case (PANBOX, SIMTRAN, PANTHER on its standard mesh). At full power barely above the rounding of the reference | Before |
| LMW power | 1 % on the same layers, 2 % against the fine mesh; k 10 pcm | 1 %: what two codes of the Risø report differ by; 2 %: the limit frozen first, kept | **After** the engine's results were known, with the new reference; approved by the Captain 2026-12-27 |
| Pump coastdown | 5 % of the starting flow, 10 s | RETRAN's 2 to 5 % on the same tests after tuning (ML010040120 §5.3.1); reading the curves ±0.01 | Before the curves were read and any run of these cases; that our coastdown takes 13 s to half the flow was known |
| Natural circulation, temperature rise | 20 % | The two powers of the test, 2.89 and 2.56 %, differ by 12 % | Before |

The Captain uses no paywalled documents, so ANSI/ANS-19.6.1 itself was not read; the NRC startup reports stand in for it.
The limits of verification cases (exact solutions, conservation, refinement) are in §5 of each milestone plan.

## 5. Sources

| Short name | Source |
|---|---|
| Plant | BEAVRS specification 2.0.2, Tables 21, 22, 25 (`Resources/`) |
| PARCS, 238 and 44 groups | NUREG/IA-0529, Tables 3-5 to 3-8 (`Resources/`) |
| nTRACER, and OpenMC in it | Ryu et al., J. Nucl. Sci. Technol. 52, 2015, Tables 3 to 6 (`Resources/`). It prints SE as measured 471; the specification 461 |
| VERA | Collins et al., OSTI 1658018, Tables 1 to 3 |
| Polaris-PARCS | ORNL/TM-2023/2884, OSTI 2583839, Table 3.7 |
| Monte Carlo codes | Forget, IAEA event 302, slide "Rod Worths": OpenMC, MC21, JMCT, MVP, RMC, SuperMC, MCNP6, Serpent. The slide warns that these may not be the latest results and mostly, not all, use ENDF/B-VII.1 |
| NEACRP | Specification NEACRP-L-335 (Rev. 1); results NEA/NSC/DOC(93)25, Tables 3.1, 3.2, 5.1 to 5.10 (`Resources/benchmarks/`) |
| Refined PANTHER | Knight and Bryce 1997, as quoted by Cui 2025 (RESTA-3D), Table 3; the original was not obtained |
| LMW | Risø-R-496; Bandini, thesis, Pennsylvania State University 1990 |
| Salem 2, Zion 1 | Salem Unit 2 startup test report, 1980, §3.3 and §6 (NRC ML18086A357, `Resources/`) |
| McGuire, Catawba | McGuire/Catawba RETRAN benchmark analyses, §5.3 (NRC ML010040120, `Resources/`) |
