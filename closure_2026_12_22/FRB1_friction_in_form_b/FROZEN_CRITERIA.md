# FRB1 frozen criteria: what friction does form B itself give a star cluster in a faint galaxy?

2026-12-22. Committed alone, before any program or number of this lane.
Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings canonical (a0 9.3603e-11) and alt (1.1312e-10 m/s^2) are graded apart, never pooled. The cold component is cold dark energy, a gravitating field component.

## 1. Question

A star cluster (1e5 to 1e6 Msun) moves at 10 to 20 km/s through a faint galaxy whose pull is almost all "extra". SSC1 and MFG1 compare three worlds with real clusters: **L** (law on ordinary matter: only stars make a wake, the law strengthens it), **H** (cold halo of the same pull that moves and makes a wake), **S** (same pull, stiff: only stars make a wake, Newton's strength). Which of them, or which mixture, does form B predict?

## 2. Seen before this file (this lane is not blind)

- The six rules, PAPER72, the action (V3_FULL_PICTURE.md), SSC1's result, MFG1's criteria, MBF, CLF1 to CLF4, OPR5 with A1, SYN22, SYN23's criteria (not its numbers), MGP1, WGH1, LGF1, CFG560, L96, ZT11 (friction on disc stars from held charge, by a straight-line formula), NWT1N (a medium that supplies the extra pull must be dense enough to keep up).
- **By hand, while reading:** the record's dispersion law omega^2 = 4 pi G rho_tau (M - 1) with M - 1 between x and x(2 + x), x = g/a0, says that held charge answers in about 1/(Omega sqrt(x)), longer than a crossing time where the pull is weak. So I expect no L from the action. A straight-line path gives ordinary friction on a cold medium at rest, about twice that on H's hot halo. On a circle the charge is pushed at whole multiples of the orbit's frequency and may be out of tune, so the number is open.

## 3. Readings graded

- **R, the rules as adopted.** What the text of rules 1 to 6 and PAPER72 fix about how the cold component answers a moving cluster. Three candidate readings are written out: R-now (the cold component is the law's halo of the ordinary matter at every instant), R-fixed (it stays where the galaxy put it), R-mass (it is a real mass that moves as rule 3 and the conserved charge say).
- **A-soft, the action with a soft clock** (mu_K 0 to 3.5 per Mpc), the only range in which the action itself makes the law's halo. Held charge, first order in the cluster's mass.
- **A-stiff, the action at the adopted value** (P9, mu_K 1e9 per Mpc): what it says about the motion of a halo that rule 6 has put in place.
- For both: one single-valued clock (as written) and crossing streams (as the record's second reading) are told apart wherever they differ.

## 4. Cells and numbers

Galaxies: 1.2e8 Msun, effective radius 1.9 kpc, Sersic 0.61 (SSC1's); 1e8, 1.2 kpc, 0.8; 1e7, 0.7 kpc, 0.8. Radii 0.5, 1, 2 effective radii. Clusters 1e5 and 1e6 Msun. 18 cells per footing.
**Friction time** = spin / torque = r V_c / (V_c-averaged drag) at that radius, circular orbit. L, H, S from SSC1's own friction formula, rewritten here, with factor 1; SSC1's fitted factors (0.66, 1.07, 1.10) are shown beside.
**A-soft** = stars' part (Newton's strength, corrected by the charge's answer to the stars' wake) plus the charge's part, computed three ways: (i) straight line through a uniform medium with the local density; (ii) circular orbit in the whole round galaxy, cluster switched on over one orbit, mean over orbits 1 to 10 (main number); (iii) an orbit with farthest to nearest point 3 to 1, mean loss of energy over the same time.
**Keeping up** = in-step answer of the held charge at the cluster's own frequencies, over its static answer (the law's), weighted as the wake is.
**Taker** = share of the cluster's lost momentum or spin found in the stars, in the cold component, and nowhere.

## 5. Words, per reading and footing

Kind (what makes the wake), median over cells:
- **L kind:** cold wake takes less than 10 per cent of the loss AND keeping up is 0.75 or more. **S kind:** less than 10 per cent and keeping up below 0.25. **H kind:** the cold component takes half or more. Otherwise **MIXED KIND**.
Size: ratio of friction times to each world. A cell matches a world within 25 per cent (0.8 to 1.25). Cells where two worlds lie within 25 per cent of each other do not count for telling those two apart.
- **GIVES L / H / S:** that kind, and at least two thirds of the cells match that world.
- **H IN KIND, NOT IN SIZE** (or L, S): the kind holds, the size does not; the range of ratios is given.
- **MIXTURE:** mixed kind.
- **NO ANSWER:** the equations have no solution for the time needed (caustic, no equilibrium). Time and place are given. If the first-order answer exists but breaks near the cluster, both are said.
- **NOT DEFINED:** two readings that the text allows differ by more than 25 per cent in at least half of the cells and nothing in the text chooses.
- If (i), (ii), (iii) give different words, the word is that of (ii) with the mark DEPENDS ON THE ORBIT.
- **NO TAKER** is attached if more than 5 per cent of the lost momentum is found nowhere.

## 6. Known answers and checks (any failure: no word until repaired, and told)

- K1 Newton, stars only: linear response of hot stars gives Chandrasekhar's friction, 5 per cent. K2 ordinary hot halo: the same, 5 per cent. K3 static limit: the held charge returns the law's own kernel along and across the pull, 1 per cent. K4 whole galaxy: held charge gives the law's curve, 1 per cent; moving galaxy and charge together costs nothing (zero frequency), no growing mode. K5 total strength of the answer equals the charge's mass (sum rule), 1 per cent. K6 second route: stepping the equations in time against the modes, 5 per cent in the torque. K7 spin lost by the cluster equals spin gained by charge and stars, 2 per cent. K8 L, H, S here against SSC1's stored wake runs within its own scatter (factor 1.5).
- Symbolic: dispersion law, momentum balance and straight-line friction from the action's weak-field equations (sympy).
- Each program has a planted error that must break at least one named check; outputs `*_PLANTED.out`.

## 7. What the lanes say

Each lane's published word is used as it stands: allowed, strained, fails, cannot tell, not tested. For SSC1 a reading that is none of the three worlds is placed by its friction relative to S and L, using SSC1's own post hoc rows (S needs about 3 times to be allowed, 8 times to fit as well). Question at the end: **is there one behaviour of the cold part under motion that no lane fails?** YES (named), NO, or CANNOT TELL. "Strained" is allowed but printed. YES is not evidence for form B if an ordinary halo behaves the same; that is said if so.

## 8. Odds written beforehand

R NOT DEFINED 0.85. A-soft: L kind 0.03, S kind 0.07, GIVES H 0.15, H IN KIND NOT IN SIZE 0.55, mixture 0.2; mark DEPENDS ON THE ORBIT 0.6. A-stiff: H if streams may cross 0.9, NO ANSWER for one clock 0.8. One behaviour that no lane fails: YES 0.7, and it is that of an ordinary cold halo 0.65.
