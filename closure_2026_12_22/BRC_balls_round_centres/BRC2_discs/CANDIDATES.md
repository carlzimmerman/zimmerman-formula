# BRC2 plan: balls round the centre on discs, at the Sun, in the outer star clusters and in dwarfs
2026-12-22. Written and committed alone, before this lane's first number. Information only; adopts nothing; moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Canonical (a0 = 9.3603e-11 m/s^2) and alt (1.1312e-10), never pooled.

**Not blind.** `../FROZEN_CRITERIA.md`, `../quick_look/NOTE.md` and the quick look's programs and scores were read before this file. The five numbers set by hand (power 1/2, blur s = r^2/3, X = 100, sigma = 0.05, cut L) are taken as they are. No law code is imported from the quick look.

## The law as this lane reads it
- g_b = Newton's pull of ordinary matter, c = G C / r^2, everything about the galaxy's one centre p.
- **T1's pull on ordinary matter** at x: D_1(|x|) [H(Mb,|x|) - c]_+ toward p, plus the push from D_1: the slope of - Int_{r > L} dr V_1 dD_1/d rho_b(x).
  With A_ij = - s d_i d_j rho_s / rho_s at p, k = exp(-x^2/2s)/(rho_s (2 pi s)^(3/2)) and f = rho_s/(rho_s + X rho_mean):
  d ln D / d rho(x) = k { (1/2) [Sum_i (1 - x_i^2/s)/A_ii - 3] + (3/2)(1 - f) }. If any A_ii <= 0 the centre is no peak and D = 0 there.
- **T2's pull**, on all matter alike: the same with M = Mb + C, H2, X = 1 and the mean of all matter.
- **H** from: a lone point mass in an empty universe (f = 1) feels law(b) - b at every radius, the push from D counted. **H2** likewise with [law(sigma N) - N]_+. If the push alone is more than that target, H2's excess over Newton is set to 0 there and what is left over is reported.
- C and M are the body's own surplus over the cosmic mean, so nothing more is subtracted. rho_s is that of the same surplus.
- **Counted halos:** `blw6_lib.m200` and `coldin`, halo centre on the galaxy's centre, not answering to the galaxy. Beside it, as information, the halo answering by OVL1's formula to the cold part's own pull.
- Main member: Newton + halo + T1 + T2 (added). Beside it: only the larger of T1 and T2; T1 with halo without T2; T1 alone; halos alone; the hand rule max(law, Newton of all); the round law.

## Rows, lines, and how the word is made
| row | line | who judges |
|---|---|---|
| G10a | rms at most 0.0660 and median U 0.50 to 0.80, main member | SPD1's `grade_set`, read only |
| G10b | tilt within 0.15, main member | the same |
| the Sun | 66.4 +- 2.2 less than 3 errors outside the band of the four census rows | RKZ2's rule as PKW1 used it; the halo's own pull included |
| star clusters | least cut L (95 per cent, prior P1, Pal 14 in) at most 90 pc, T1 + T2, no halo of their own | D10's likelihood, read only |
| dwarfs | at that L no class word worse than in SYN17's table at its new L* | RB2's program, read only, as SYN20 ran it |
| G12 | not FAILS by MGR1's rule, Brooks et al. counted | `g12_rule.py`, read only |

**Word per footing:** ALL FIT if no row fails, else FAILS AT (names). G12 is not in the frozen table's list for this lane; the task asks for it. It is named with the others and the word without it is printed beside. NOT DECIDED at G12 is no fail. A pass within 10 per cent of its line is called FRAGILE.

## The questions
1. **SPARC** with all members above. QX8's mass arrays (doubled), full in radius and height; UGC02953's gas refitted by a bounded smooth fit; the row without it; points with no inward pull counted. Added pulls go on QX8's own Newton pull, as in PKW1; as a check, on SPARC's own.
   **Real three-dimensional disc.** (a) rings seen from the centre against the full (R, z) cells, all galaxies. (b) A separate program that knows no symmetry: cells in R, angle and height, peaks searched from many starting points, energy summed over all peaks, pull = slope of the energy for an added ring of specks. On NGC3198, NGC2403, DDO154 and two galaxies with a central gas hole: among galaxies with 12 or more points and more gas than stars (U 0.5), the two with the most negative inner V_gas |V_gas| over its largest value. (c) The same with 20 per cent two-armed and 20 per cent lopsided patterns, where rings of maxima break up. Line for (a) and (b): 0.02 dex in the median and 0.05 dex at 95 per cent of points; else the thin-ring reading is called unsafe and named.
2. **Is the law needed on SPARC?** Main member against halos alone, galaxy by galaxy, each at its own best star mass: share of galaxies that fit better, summed misfit, with and without the best three, bootstrap over galaxies. NEEDED if the misfit falls by 3 errors or more and still falls without the best three; HURTS if it rises by 3 errors or more; else NOT NEEDED.
3. **The Sun and the curve.** RKZ2's four rows with Newton's pull from its own table; each row's own halo; the curve on McMillan's stars times five scales plus gas, with halo, through MGR1's rule.
4. **Star clusters.** Plummer bodies, sharp balls from L up, with the push from D. T1 + T2 votes; T1 alone beside it; without Pal 14; the other priors. Also the pull inside L split into direct part and push.
5. **Dwarfs** at that L, and without a cut.

Information only, after the rows: how the scores move with each hand-set number (power 0.25 and 1; blur 1/5; X 1 and 10; sigma 0.03 and 0.08). None is changed.

## Checks
- Known scores first: the algebraic law and the stored AQUAL parts through the grader must give QX11's stored numbers to 1e-9.
- Point mass: law(b) - b within 0.1 per cent for g_N/a0 1e-6 to 1e4. Deep end: H = law exactly. High end: H = 1/(1 + 1.0854) a0, by hand.
- Pull against the slope of the energy: 1 per cent. Grid doubling on every 15th galaxy: 0.005 dex at 95 per cent of points.
- **MUTATE:** H's deep end times 2/3. The point-mass check must fail; exit 1.

## Odds before any number
| | canonical | alt |
|---|---|---|
| G10a passes | 0.85 | 0.85 |
| G10b passes | 0.15 | 0.8 |
| Sun passes | 0.8 | 0.8 |
| clusters at most 90 pc | 0.5 | 0.45 |
| dwarfs pass | 0.8 | 0.8 |
| G12 not failing | 0.5 | 0.4 |
| ALL FIT | 0.03 | 0.12 |

Law needed on SPARC beside halos: 0.07. Thin rings safe: 0.75; safe for the two galaxies with holes: 0.5. The leak from D decides the clusters, not the direct pull: 0.8.

Order: this file; programs with their checks; results. Every change goes to DEPARTURES.md.
