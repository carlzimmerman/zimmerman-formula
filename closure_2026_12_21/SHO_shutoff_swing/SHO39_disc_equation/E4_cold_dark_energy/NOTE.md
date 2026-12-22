# E4: the action's field plus its own cold dark energy

**No. Added on top of the action's field, no cloud of cold dark energy on this list beats the round relation; the mass needed must first grow and then fall outward, and an enclosed mass cannot fall.**
**One lead, not a pass:** if the cold dark energy IS the law's extra pull, made round, it does better beyond two lengths with no constant, and in the clean sample with a density cap (FITTED). It fails rule 4 of the brief and has no equation.
Set A only, no set-B speeds. Information only: no gate word moves, kappa = 1/2 FITTED, footings never pooled. Gains are in -2 ln L. Scored on 57 galaxies with `s39_try.py`.
## 1. What is needed (round cloud, mass inside R over the galaxy's baryons)
(a) law reads baryons, cloud pulls as Newton says. (b) law reads baryons plus cloud. Ideal exponential disc, canonical a0, full solves:

| GM/(Rd^2 a0) | case | R/Rd 0.5 | 1 | 2 | 3 | 4 | 5 | 8 |
|---|---|---|---|---|---|---|---|---|
| 0.03 | (a) to A = 0 | .20 | .51 | .68 | .34 | -.11 | -.44 | -.68 |
| 0.3 | (a) to A = 0 | .06 | .16 | .22 | .11 | -.04 | -.14 | -.22 |
| 0.3 | (a) to A = -0.9 | .14 | .33 | .42 | .20 | -.07 | -.27 | -.41 |
| 0.3 | (b) to A = 0 | .03 | .07 | .08 | .04 | .00 | -.03 | -.03 |
| 3 | (a) to A = 0 | .02 | .05 | .07 | .03 | -.01 | -.05 | -.07 |
- Set-A mass models, (a) to A = 0: largest need per galaxy, median **0.11 M_b** canonical (16 to 84 per cent: 0.04 to 0.28) and 0.12 alt (0.04 to 0.30), near 2.2 lengths. Going on to A = -0.9 takes about twice as much, (b) about half where g_N < 0.1 a0.
- At 2 to 3 lengths, canonical: 0.23 for g_N < 0.1 a0, 0.05 for 0.1 to 1, 0.03 above 1. The need goes as sqrt(a0 Rd^2/(G M_b)): no universal share does it.
- It drops below half its peak by the last point in 53 of 57 galaxies (alt 54) and below zero in 41 (alt 48).
- **Why (Kuzmin disc, low acceleration, same a0).** M(<R)/M_b = (b/r_M) x^2 [x^(1/2)(1+x^2)^(-3/4) - x/(1+x^2)], x = R/b, r_M = sqrt(G M_b/a0). It peaks at 0.10 b/r_M near x = 1.5 and goes to zero as 1/(4x). A cloud of any shape pulls as its total mass far out, so the total is zero: only the empty cloud has no negative part. Not yet in Lean.
- **Hole.** Let the cloud carry part of the flat speed and lower the law's a0 to 0.85 (A = 0) or 0.75 (A = -0.9). Then the need never falls: 0.44, 0.64, 1.59 M_b inside 2, 5, 12 lengths at GM/(Rd^2 a0) = 0.3. The scores cover this hole, because a0 is free in them. By construction such a cloud only ties with the round relation.
## 2. What the record allows
| source | inside a disc | against the need |
|---|---|---|
| ZBS1: the action's own flow | about 0.5 M_b out to R_3, mass growing as r; a few per cent inside a disc (my scaling) | several times too little, wrong shape |
| DCS1 / NWT7 "DB", NFW of 5.41 M_b | median 1.25 M_b inside the last point | too much; G10a 0.0644 passes / 0.0720 fails (line 0.0660) |
| NWT7 capped at 30 rho_crit0 | almost none | no help; that cap was chosen for clusters |
| README, fact F2 | galaxies hold almost none | the need, 0.1 to 0.3 M_b, is not "almost none" |

G10a does not forbid the need: ZBS1 puts 0.5 M_b wholly inside the last point at 0.045 to 0.049 dex, which breaks the line. A few tenths was not graded.
## 3. Everything tried (gain over the round relation; all rows, with a0 and q, in `../parts/trials_E4.tsv`)
| added to the action's field | constant | clean | clean inside | beyond |
|---|---|---|---|---|
| isothermal, sigma^2 = (2/9) sqrt(G M a0) (deep-law virial) | .05 .1 .2 .4 .8 M_b | -62 -81 -118 -181 -305 | -12 to -237 | -43 -37 -31 -31 -64 |
| same, law reads it (first order) | .1 .2 M_b | -77 -114 | -31 -68 | -32 -21 |
| isothermal, k = 0.1 (two constants) | .05 .1 M_b | -109 -172 | -55 -132 | -37 -27 |
| singular isothermal, k | .02 .05 .1 .2 | -70 -122 -229 -423 | -29 to -352 | -38 -24 -11 -8 |
| one density for all | 1e4 to 1e6 rho_crit0 (5) | -249 to -1696 | -16 to -581 | -217 to -1191 |
| one column, pull c a0 | c .01 .02 .05 .1 | -56 -53 -47 -45 | -5 -3 0 +1 | -48 -46 -42 -41 |
| share of the law's extra | .1 | -64 | -7 | -52 |
| captured, follows the baryons | .2 | -62 | -10 | -46 |
| NFW 5.41 M_b (record) | none | **-13** (a0 0.62) | -10 | -3 |
| ceiling: exact need to A = 0, never falling | description | -12 | 0 | -12 |
| ceiling: need to A = -0.9, negative parts allowed | description | -23 | -20 | +16 |
The last line: the two zones ask for different things, so undoing T by a fixed multiple cannot win in both.

**Cold dark energy in place of the law's extra pull** (round; no double count): g = g_N(disc) + G M_c(<R)/R^2.
| M_c(<r) | constant | clean | clean inside | beyond | leftover T: clean, beyond |
|---|---|---|---|---|---|
| RM-v (r v_law^2/G - M_b) | none | -36 | -1 | -27 | -0.91, -1.29 |
| RM-phi (the law's own flux through the sphere) | none | -6 | -13 | **+14** | +0.32, -0.41 |
| RM-s (law on the baryons inside r) | none | -21 | -21 | **+18** | +0.61, **-0.11 +- 0.25** |
| part round, share .5 .7 .85 | FITTED | -8 -1 -1 | -1 -5 -9 | -8 +4 +10 | |
| **RM-phi, M_c <= (4 pi/3) rho_w r^3**, rho_w = 1, 2, 3, 5, 10 e5 rho_crit0 | FITTED | -1 **+43 +37** +23 +6 | +1 +21 +13 -4 -10 | -25 -4 +3 +13 +15 | at 3e5: -0.04, -0.51 |
| RM-s, same cap, 2, 3 e5 | FITTED | +47 +37 | +22 +10 | -1 +7 | at 3e5: +0.17, -0.22 |
| control: round relation with that cap, 2, 3 e5 | | +21 +21 | +19 +15 | -18 -11 | -0.48, -0.98 at 3e5 |
| control: action with that cap, 3e5 | | -60 | -3 | -60 | |

**How hard the lead is** (RM-phi, 3e5 rho_crit0 = 0.04 Msun/pc^3):
- Clean +29 / +35 at the two footings, +35 with no mass-to-light gradient, size if free 0.78 +- 0.20. No cap value gives +9 in both zones.
- **Fails rule 4:** without its three best galaxies +7 clean, -7 beyond; the uncapped RM-phi and RM-s keep +4 beyond. UGC00731 and CamB carry most of it. With the edge-on inner discs left in, the uncapped clouds lose badly (RM-phi -47, RM-s -84). The cap was picked from five values.
- The control shows two effects: the cap (+21) is a core in small galaxies and has nothing to do with discs; roundness adds about 16.
- The equation is missing. SHO24: the action leaves the cloud's shape as an input, and its standing clock gives the flattened shape, which is A = 1. The cap follows from nothing either.
- The cap breaks mu = x/(1+x) near a point mass. Draco holds 2.4e8 Msun/kpc^3 at 150 pc (arXiv:1805.06934), six times the cap of 4.1e7. The cosmic mean of the cold component passes the cap before z of about 104, so it is not dust-like at recombination (my estimate, NWT4's obstacle).
## 4. Elsewhere (`e4_other.out`; toy Milky Way of 5.8e10 Msun, not a fit; canonical / alt)
| | K_z/(2 pi G), 1.1 kpc up | flat speed at 27 kpc | dwarf (3e8, Rd 1.5 kpc) at 2 to 4 Rd | lensing mass at 30 kpc, 1 Mpc |
|---|---|---|---|---|
| action alone | 97.8 / 102.7 | +0.4 % | -3 to 0 % | 1.00, 1.00 |
| action + isothermal 0.2 M_b | 101.8 / 106.8 | +3 % | -1 to +1 % | 1.05, 1.00 |
| action + NFW 5.41 M_b | 101.6 / 106.6 | +14 % | +7 to +9 % | 1.35, 1.05 |
| RM-phi, capped or not | **73.4 / 74.6** | -1 % | -5 to -6 % | 1.00, 1.00 |

Measured: 66.4 +- 2.2 (SHO24; this record's fit to the 43 rows of Bovy & Rix 2013, who print 67; citation corrected 2026-12-22, KTG1). Any addition to the action's field pushes the vertical pull further off; a round cloud brings it close. Same direction as the outer discs, but baryon-dependent.
Solar System: the capped cloud gives below 1e-14 m/s^2 at 0.1 pc, so nothing there and Newton for wide binaries; uncapped, the cloud needs form B's screen like the law itself.
## 5. What would change the verdict
An equation that makes the cold dark energy round and fixes its amount, tested first beyond two lengths (RM-s has no constant and leaves T at -0.11 +- 0.25). Lane E7 (round medium) is the same question; compare before counting twice.
## 6. Limits and reruns
- Clouds in section 3 do not feel their own weight. Reading (b) is first order: right to about 20 per cent from two lengths on, up to 45 per cent low inside (`check_b.out`).
- The lead's fix of `s39_fit.py` (21:11) landed mid-lane: the action's clean control moved from -61.1 to -62.4. Rows before 21:15 use the old tool; the deciding rows were rerun and moved by 0.5 or less. Runs of the k = 0.1 family stopped after two amounts, and `ph` and `cap` were scored at one value each.
- `python3 -B e4_make.py 0 1` (ingredients), `e4_ideal.py`, `e4_need.py`, `e4_hole.py`, `check_b.py`, `e4_other.py`, `e4_score.py KEY` (no key lists them). Outputs beside them.
