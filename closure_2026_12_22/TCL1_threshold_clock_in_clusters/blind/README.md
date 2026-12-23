# TCL1, blind second program

Written from FROZEN_CRITERIA.md alone, with own loaders. Program `tcl1b.py`, output `tcl1b.out`, sabotage `tcl1b_MUTATE.out` (exit 1).

**Word: canonical CANNOT TELL, FRAGILE. Alt CANNOT TELL, FRAGILE.**

| at 100 kpc | C | X-COP mean k, error | X-COP alone | CLASH mean k, error | CLASH alone | k above 2 errors |
|---|---|---|---|---|---|---|
| canonical | 4.81 | 0.520 +- 0.247 | 2.10 | 1.166 +- 0.248 | 4.70 | 9/12, 14/16 |
| alt | 3.73 | 0.331 +- 0.247 | 1.34 | 0.976 +- 0.248 | 3.94 | 7/12, 14/16 |

**Rows that change the word**
- Canonical: the 7 clusters with measured stars alone give SHUT (C 5.57). The law's pull on top gives WINDOW (2.31).
- Alt: WINDOW for stars twice as heavy (2.24), masses 20 per cent lower (2.09), common error 0.3 (2.56), one shared error (2.70), the law's pull on top (1.06). No row gives SHUT.

**K(r), median, and clusters above 1**

| kpc | canonical X-COP | canonical CLASH | alt X-COP | alt CLASH |
|---|---|---|---|---|
| 50 | 2.33, 10/12 | 3.55, 16/16 | 1.93, 9/12 | 2.94, 16/16 |
| 100 | 2.10, 10/12 | 3.43, 16/16 | 1.74, 10/12 | 2.84, 16/16 |
| 150 | 1.80, 10/12 | 3.04, 16/16 | 1.49, 10/12 | 2.52, 16/16 |
| 200 | 1.66, 10/12 | 2.77, 16/16 | 1.38, 10/12 | 2.30, 16/16 |
| 300 | 1.46, 10/12 | 2.34, 12/12 | 1.21, 8/12 | 1.94, 12/12 |
| 500 | 1.06, 8/12 | 1.74, 9/10 | 0.88, 4/12 | 1.44, 8/10 |
| 700 | 0.81, 4/12 | no points | 0.67, 2/12 | no points |
| 1000 | 0.60, 0/12 | no points | 0.49, 0/12 | no points |
| R500 | 0.45, 0/12 | no R500 | 0.37, 0/12 | no R500 |

- X-COP stands above the ceiling out to 536 kpc (canonical median), 402 kpc (alt). CLASH: 14 of 16 are still above it at their last point.
- Share something else must hold inside 100, 200, 300 kpc (medians). Canonical: X-COP 0.52, 0.40, 0.32; CLASH 0.71, 0.64, 0.57. Alt: X-COP 0.42, 0.27, 0.17; CLASH 0.65, 0.56, 0.48.
- SPARC, 175 galaxies, largest K: canonical median 0.51, 48 above 1; alt 0.42, 37 above 1. Most are inner points with poor errors (the highest is 188, UGC02953). Above 1 by 3 errors: 6 on canonical, 1 on alt (NGC5985). Distance and tilt errors are not in that count.
- Known answers: (a) worst error 0.04 per cent. (b) largest K 0.644 canonical, 0.611 alt. (c) WINDOW on both.
- Units: masses in Msun, radii in kpc, gas radii in R500. Mass at R500 over listed M500 is 0.87 to 1.08 (M_FORW), 0.99 to 1.04 (M_NFW). Good.

**What I chose where the page is open**
- k is from the listed values, its error is the spread of the draws. "9 of 12" and "12 of 16" become three quarters when clusters are left out.
- CLASH does not split off stars. Its stars row doubles all ordinary matter, an upper limit; its draws use the published errors.
- "20 per cent lower" acts on the total mass, not on gas and stars. Shared error: the two common errors add in line.
- The law's pull on top is the simple law made by all matter. Made by ordinary matter only: C 3.17 canonical, 1.98 alt (no vote).
- (a) uses M200 = 1e15. The Bullet lines use halo numbers recalled from Springel and Farrar 2007, not CXC2, which I may not open.

**What surprised me**
- X-COP does not reach 3 alone. A1644 and A2255 have K below 1, and both borrow the largest stellar profile, 3 to 4 times their gas at 100 kpc.
- The two methods differ by 0.65 in k, a factor 1.9. X-COP's scatter (0.50) is far above its own errors, and the page's error leaves scatter out.
- The common error of 0.2 rules everything. More clusters would not help.

**Is the ceiling argument right?**
- Yes for any state that solves the rule: D stays below 1, so K stays below 1, for any shape and motion. The mean density moves K by 2e-4 at most out to 1000 kpc.
- But it limits the equation, not the motion. A thin cold shell (what meets sticks) reaches K = 1 with finite energy: at 100 kpc a fall of 413 km/s (canonical) or 454 (alt) is enough. Let go at rest at 1000 kpc round A1795's gas and stars, it arrives still moving at about 780 or 760 km/s. There the rule has no answer. So "cannot be held" is right, "cannot happen" is not shown, and the rule is incomplete for sticking matter. This leaves out D0 and uses energy only.
- While D0 was above 1 more charge could gather. When D0 falls below 1 such a lump has no solution either. The page should say what happens then.
- The ceiling hangs on E/(1 + E) at strong push, where galaxies test it least. A small extra term growing with E would lift it.
- The page's "SHUT" sentence is not earned by these data under its own rule, although 26 of 28 clusters lie above the ceiling.

## Addendum A1

Program `tcl1b_a1.py`, output `tcl1b_a1.out`. For the import, `tcl1b.py` got a main guard; its two outputs are unchanged byte for byte.

**Word at 100 kpc: canonical SHUT, FRAGILE. Alt SHUT, FRAGILE.** This is the page's count. See the fault below before using its sentence.
- Canonical: C 9.37. X-COP mean k 1.434 +- 0.249 (5.76 alone, 10/12). CLASH 1.859 +- 0.248 (7.50, 16/16).
- Alt: C 8.69. X-COP 1.317 +- 0.249 (5.29, 10/12). CLASH 1.733 +- 0.248 (6.99, 15/16).
- One row turns each: radius 50 gives CANNOT TELL (C 7.59 and 7.00), since only 8 of 12 X-COP clusters pass their own errors. On alt X-COP alone also drops to 2.87.
- No vote, canonical / alt: C at 200 kpc 9.92 / 9.20, at 500 kpc 8.24 / 7.54. R500 (X-COP): k 0.596 +- 0.238 / 0.488 +- 0.238.
- Planted on the law: k = 0, WINDOW, both. Doubling time round A1795, canonical / alt: 0.19 / 0.17 Gyr from K = 0.9, 0.10 / 0.09 from 0.99.

**Is E <= K + b right?** For matter at rest, for rotation, and for equal motions in all directions with pressure not growing outward: yes.
- **For streams that pass: no, not at each radius.** Radial streams need r^2 P not to grow outward, which is stricter than P. Counterexample in the output: a resting core of 80 kpc with cold streams that fall in, stop and go out again. It is steady (stability not tested). K/K_law reaches 1.57 (canonical) or 1.55 (alt) where P falls outward, at 10,000 Msun a year each way.
- **What does hold for all lasting motion:** the push beats the pull wherever K > K_law. So matter that stays there all the time is driven out. It must spend time where K < K_law, or stop lasting.
- **What a cluster would need:** cold matter that keeps visiting radii where K < K_law. In 10 of 12 X-COP clusters K stays above K_law from 50 kpc to beyond R500, so it would have to travel past R500 and back. Even so K < 1 holds, and 26 of 28 clusters are above 1 at 100 kpc. Or ordinary matter 5.8 / 6.6 times heavier (X-COP / CLASH medians, canonical; 5.4 / 6.3 alt) at the same total.
- So SHUT is earned for halos at rest, turning, or with equal motions. For radial streams only the main word (CANNOT TELL) and the travel argument count.

Termination line: TCL1 blind; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
