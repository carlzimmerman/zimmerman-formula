# MFG2, second hand: blind result

2026-12-22. Written before the main lane's result, outputs or comparison programs were opened. Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings never pooled.

> **Correction, added after the blind commit:** column C below is wrong; my search grid was too coarse for it. Right values, L-S -7.0 / -6.6, E-S -5.4 / -4.3, L-H -3.5 / -3.9, E-H -1.9 / -1.6, H-S -3.4 / -2.7 (`refine2.txt`, `REVIEW.md`). B and Bc hold. Nothing else on this page was changed.

**The 59 radii look as if clusters have hardly sunk. The stiff field (S) is ahead of the law, alone (L) or with Perseus's pull (E), on both footings and in every reading. If L were true, a lead this large would come up in 1 of 200 made-up samples at most; if S is true, in 20 to 36 of 200.
Law against movable halo is not decided, but leans to the halo. The weak spot is the measurement: the real radii scatter less than my copy of the paper's fit makes them, so the lead is only as good as the published radii.**

L law on stars alone, E the same with Perseus's pull, H movable cold halo, S stiff. D is minus 2 ln likelihood; minus means the second world is ahead.

| pair | canonical: B / Bc / C | alt: B / Bc / C | my word |
|---|---|---|---|
| L against S | -12.4 / -11.2 / -13.3 | -14.7 / -12.7 / -15.8 | **S PREFERRED**, both footings |
| E against S | -15.0 / -12.2 / -9.4 | -17.0 / -13.1 / -10.1 | **S PREFERRED**, both footings |
| E against H | -7.7 / -6.8 / +0.1 | -9.0 / -7.6 / -1.4 | H PREFERRED, FRAGILE (gone in reading C) |
| L against H | -5.1 / -5.8 / -3.8 | -6.6 / -7.2 / -7.1 | **CANNOT TELL**, on the line; H ahead by 4 to 7 |
| H against S | -7.3 / -5.4 / -9.4 | -8.0 / -5.5 / -8.7 | no word: LOW POWER, and -2 to -6 once the noise is set right |

Same sign in 95 per cent or more of 1,000 redraws for L-S and E-S everywhere. A second draw of made-up skies moves D by 1 to 3; alt L-H then reads -4.4 / -5.4, so I do not call it.
**Each world alone: HOLDS** (with the noise that fits best, p 0.46 to 0.97). **L and E need far starts:** 5 to 10 R_e in the light galaxies by B and Bc, beyond the tidal radius; 2.2 by C. S starts them at 0.8 to 1.3, H at 1.3 to 6.

## Three readings

- **B**: orbits, then made-up skies, then the paper's own three-step fit; spread and chance to get a radius come from the skies. **Bc**: the same, with no radius under 0.55 kpc (the least of the 78 is 0.58). **C**: plain half-number radius on the sky, published errors, no bias.
- **A, the one my plan called main, is thrown out.** It takes the usual fitted radius from the skies but the published error as its noise. In made-up samples with L true and wide starts it prefers S in 0.85 / 0.88 and H in 0.78 / 0.87 of the cases (`cross2.txt`).
  For the record it says: L-S -14.2 / -17.8, L-H -13.3 / -15.5, L STRAINED (p 0.03 / 0.02), E FAILS (none of 200). I do not stand behind those.
- Found and mended on the way: an outlier floor of 18 per cent instead of 2 in B; too few made-up skies in the first two passes (D moved by up to ten). Reading A was dropped after I had seen its answer; its words are above so that anyone can judge.

## Data

- **R_GC is the half-number radius of an exponential, on the sky, in kpc** (the text's definition; the paper plots kpc; VizieR gives no unit). Rings of 1 kpc out to 10 kpc give a first radius; then 1,000 repeats inside three times that radius.
- **All 59 rows repeat the published values exactly** (difference 0). The table has 78 radii, not 77.
- **Entering clusters:** brighter than the turnover, about 1.3e5 Msun and up, half as many as N. Colour, roundness and point shape are cut. The nucleus is not mentioned as removed; 56 of the 59 have one.
- **A second cut that FROZEN_CRITERIA.md does not name:** only radii with errors under 2 kpc were kept.
- **Single radii are squeezed together.** From 3e7 to 1e9 Msun the paper's stacks go from 1.22 to 3.53 kpc, the single galaxies' medians only from 1.34 to 1.84. My copy of the fit does the same to wide systems (3 kpc read as 1.5 with N = 25). So the choice of galaxies and the fit push R_GC/R_e
  **down for wide systems, most in heavy galaxies**, and drop very small ones. Both hide the bend that L and E predict. For light galaxies the published ratio is about right or slightly high against the stacks.
- With the same cuts 19 of 51 light galaxies got a radius, 40 of 54 heavy ones. A light galaxy whose clusters had all sunk would get one in about a third of the cases.

## Power (reading B, 80 made-up samples a row, lead of 6 or more)

L true: over H 0.50 to 0.79, over S 0.96 to 1.00. E true: over H 0.86 to 0.99, over S 0.90 to 0.99. H true: over L 0.07 to 0.34, over E 0.21 to 0.64. S true: over L 0.07 to 0.55, over E 0.14 to 0.55, over H 0.25 at most. A wrong world leads by 6 in 0.04 at most.
So if the law were true it should have led over S nearly always, and it did not.

## What carries it

- **No galaxy does.** In B every galaxy gives a little (largest single part 2.5, and that one for L). Without the five that weigh most for S: L-S -9.2 / -9.8. In C it is EDwC-0537, 1056 and 0911 (wide systems, heavy galaxies); without them -8.8 / -9.8.
- **Graded where the noise fits** (Bc, spread of the skies x 0.8 or x 0.65, 200 samples a case, `fair2.txt`): L-S is -7.4 to -7.8. As far out: L true at most 0.005, E true 0.005 to 0.065, H true 0.015 to 0.065, S true 0.095 to 0.18. L-H is -4.5 to -5.8: L true 0.01 to 0.035, H true 0.035 to 0.12.
- **It is the small scatter.** The radii scatter by 0.51 in ln; samples from S scatter by 0.66, from L by 0.74. L and E turn small differences between light galaxies into large ones, and those are not seen. With the skies' spread cut to 0.8, which fits best, L-S is -7.5 to -10.9 and H-S -2.7 to -5.9.
- Light galaxies alone give L-S -6.6 / -6.9 (B), heavy ones alone -7.9 / -9.1 (B) but -1.4 / -2.0 (C).

## Would it move? L-S in reading B, canonical / alt

| change | L-S | direction |
|---|---|---|
| 8 billion years | -11.9 / -13.3 | none |
| stars' mass x 2 | -10.0 / -12.9 | slightly to L |
| stars' mass / 2 | -14.4 / -17.6 | away from L |
| friction x 0.67, x 1.5 | -13.2, -13.3 / -12.0, -14.9 | none |
| a nucleus counted in every world | -19.1 / -18.5 (Bc -10.3 / -8.9) | away or none |
| start rule with a bend | -13.4 / -15.4 | none |
| no usual start beyond 4 R_e | -25.1 / -26.9 (Bc -12.6 / -12.7) | away from L |
| true radii held near the paper's stacks | -45 / -47 (Bc -19 / -19) | away from L |

L-S keeps its word in every one of these rows, in B, Bc and C. L-H does not (canonical -0.4 to -31), hence no word.
Not in any row: **stars that spread after gas loss** make R_GC/R_e smaller in light galaxies without sinking, and **tides** take the outer clusters; both imitate L, so mending them would hurt L more. **Shaking by the galaxy cluster** pushes clusters outward and would help L and E.

## What would change my mind

The list of single clusters with positions, or a second fit of the same images. If the published radii are quiet because the fit pulls them together, S's lead is worth nothing.

Programs: `galaxy2.py`, `orbit2.c` (own orbits; 22 of 24 halving times within 25 per cent of the live runs, two at 0.62 and 0.64), `ring2.c` (the paper's fit), `predict2.py`, `compare2.py`, `cross2.py`, `rows2.py`, `quiet2.py`, `fair2.py`, `bias2.py`, `check_data.py`; outputs beside them as `.txt`.
