# SHO39, second brief (2026-12-21, after the held-back galaxies were opened)

Read this first. Older background: `BRIEF.md`, `../ADDENDUM_A12.md`, `../ADDENDUM_A13.md` (rules, frozen before the opening), outputs in `open/`.

## The rule that survived ("settling cloud")
In a disc's plane, at radius R:

- g_N = Newton's pull of the baryons. law(y) = nu(y) y with nu(y) = 1/2 + sqrt(1/4 + 1/y), y = pull / a0 (this is mu = x/(1+x)).
- g_act = the action's own static field in the plane: div[mu(|grad Phi|/a0) grad Phi] = 4 pi G rho_b, solved for the real disc.
- cloud (RM-s): the extra mass inside radius r is what the law gives if the same baryons inside r were round: g_cloud = [nu(g_s/a0) - 1] g_s with g_s = G M_b(<r)/r^2.
- share settled w = 1 / (1 + (t H0 / 0.02)^2), t = 2 pi R / V = time of one orbit (V from the round relation, never the observed speed). Half settled where one orbit takes 0.02/H0 = 290 Myr, that is about 48 orbits per Hubble time.
- **g = g_N + w (g_act - g_N) + (1 - w) g_cloud.** One constant, 0.02, FITTED on set A and frozen before set B was opened.

In words: where stars and gas have gone round often, the extra pull is the action's own static, flattened field; where they have gone round seldom, it is that of a round cloud.
Code: `s39_settle.py` (settle("s","sq",.02)), frozen copy in `s39_cand.py` (FIN). Ingredients: `E4_cold_dark_energy/e4_make.py` -> `cache/e4_GALAXY.npz`.

## Results, gain in -2 ln L (every law has the same freedom: a0, ripple factor q, four nuisances per galaxy)
"errors" = gain over its own scatter from galaxy to galaxy.

| clean sample | over the round relation | without its 3 best | over the action | leftover of the action's effect, inside / beyond |
|---|---|---|---|---|
| set A (56, searched) | +30.6 = 2.6 errors | +15.9 | +93 | +0.04 +- 0.36 / -0.60 +- 0.25 |
| **set B (55, held back)** | **+32.8 = 2.5 errors** | +14.4 | +60 | +0.34 +- 0.38 / -0.53 +- 0.33 |
| set X (39, no resolution statement, no beam correction, run after the opening) | +19.3 = 1.8 errors | | +19 | |
| A and B, all radii and inclinations (114) | +110.8 = 4.7 errors | +82.6 | +147 | |

Simulated set A, gain of the rule: true round relation -14 (-20 to -9), true action's field -22 (-40 to -6), true rule +14 (+5 to +23).
By A12's words: FITS, NOT A THEORY. It does not follow from an action, and it is written for one isolated disc only.

## Other verdicts of the opening
- H1 NOT CONFIRMED: the inner signal is not an edge-on effect (set B, up to 65 degrees: A = +0.87 +- 0.40; above: +0.91 +- 0.52). A = size of the action's disc effect, 0 = round relation, 1 = the action's field.
- H2 CONFIRMED, SOLID: the action's disc field at all radii is rejected in clean discs, A = +0.09 +- 0.31 (B), -0.09 +- 0.22 (A and B).
- H3 CONFIRMED, FRAGILE: beyond two disc lengths A = -0.80 +- 0.39 (B), -0.88 +- 0.20 (both); ordinary effects can make about half of it.
- H4 (dip at half a length) NOT CONFIRMED on B (-7 +- 5 per cent; both -10 +- 3). H5 CONFIRMED: from 0.8 to 11 disc lengths the round relation holds within about 3 per cent.
- Round cloud alone: loses inside (B: -23 = 3.7 errors). Hollow round cloud: gains +42 on B but only 1.3 errors.

## Weak points, known
- On set A orbital time is not special: a switch at a fixed 2 kpc (+40 clean, set A) or at one disc length (+26) does as well. Acceleration, speed and a constant half-and-half mix do NOT work (-16 to -47, -3).
- Ordinary effects of published size (thicker stars, half the beam left in, line of sight, dispersion, bars) could add up to an inner deficit of about 8 per cent in speed (lane D1), close to the 7 to 10 seen. That is the main rival explanation of the inner half.
- Beyond two lengths the gain is small (+18.5 on both halves, +5 without the best three), and -0.57 +- 0.19 of the outer lean is left over.

## Rules for every lane
- Information only: no gate word moves, nothing is adopted. kappa = 1/2, the share 5.41 and L* are FITTED. a0 footings canonical 9.3603e-11 and alternative 1.1312e-10 m/s^2 are never pooled.
- **Nothing new is fitted to the real speeds of set B.** Descriptions of the frozen rule's results on B are fine. New shapes or constants: set A only, or simulated speeds, or data that are not SPARC. Everything tried is logged, misses included.
- Say "cold dark energy" for the extra component, never cold dark matter and never a particle. Say "Carl's decision (date)", never quote chat. No home paths, personal names or e-mail addresses in any file.
- Plain English, short sentences, verdict first. Mark each claim PROVED, COMPUTED, or ARGUED. Attack your own result before you report it.
- The machine is busy: at most 3 processes, `nice -n 10`, Python with OMP_NUM_THREADS=1. Scripts should finish in about a minute unless a longer run is needed. Do not commit or push; the lead does.
- Lean: from the repository root, `cd fable_independent_2026/lean_2026 && lake env lean RELATIVE_PATH`. No sorry; add a mutated twin that must fail.
- Write `NOTE.md` (at most 80 lines, verdict on top) in your own folder. Do not edit files outside it, except to add rows to `parts/trials_NAME.tsv`.
