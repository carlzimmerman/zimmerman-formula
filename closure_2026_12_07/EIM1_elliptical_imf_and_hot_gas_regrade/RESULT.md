# EIM1 RESULT: NOT EVALUABLE on both footings (the frozen gas-subtraction twin does not bite on row G + gas); as INFORMATION, both graded rows read below the 0.15 line on both footings (G + gas +0.055 / +0.037, C + gas +0.111 / +0.091), and the outward growth remains in every row

kappa = 1/2 FITTED. Footings never pooled. Form B, rule 6 and P9 stay ADOPTED. Not theory closed. Adopts nothing.
**G10d's word is NOT changed: it stays FAILS (+0.210 / +0.189, Kroupa) until the owner decides.** NOT BLIND.
Criteria `EIM1_CRITERIA.md` (4b1d6e64e9), departure 1 `EIM1_DEPARTURE_1_NO_ALPHA_FOR_THREE.md` (1576464f15, pre-result),
inputs `EIM1_INPUTS.md` + `eim1_inputs.csv` (3772844873), each committed alone in that order. One run; no post-result
departure. Script `eim1.py` -> `eim1.out` / `eim1.json`; twin `eim1.py --mutate` -> `eim1_MUTATE.*` (exit 1).
Lean: `EIM1.lean` exit 0, `EIM1_MUTATE.lean` exit 1 (planted false comparison fails, as required).

## Why the word is NOT EVALUABLE

The frozen MUTATE rule: each mutation must change the graded row's word or move its D by more than the row's
galaxy-to-galaxy error. Inverting alpha bites everywhere (dD +0.11 to +0.22). Subtracting the gas instead of adding it
bites on row C + gas (by label: +0.111 PASS -> +0.183 FAIL; alt +0.091 -> +0.163) but NOT on row G + gas (dD +0.067 /
+0.065 against errors 0.091 / 0.089, both labels PASS). The criteria wrote this risk down before any number. Read
plainly: the measured hot gas is too small, against the galaxy-to-galaxy scatter, for that twin to bite on row G.
K0, K1, K2 all pass; own spectroscopic measurements 4 of 7 (the minimum).

## Rows (D in dex; information, since the word is NOT EVALUABLE)

| row | D canonical | D alt | can. 2 / 4 / 8 Re | growth 8-2 Re (can. / alt) |
|---|---|---|---|---|
| Kroupa (QX18) | +0.210 | +0.189 | +0.081 / +0.206 / +0.342 | +0.260 / +0.244 |
| Kroupa + gas | +0.173 | +0.153 | +0.068 / +0.177 / +0.274 | +0.205 / +0.190 |
| Salpeter (QX18) | +0.071 | +0.053 | -0.076 / +0.067 / +0.222 | +0.298 / +0.281 |
| Salpeter + gas | +0.045 | +0.027 | -0.085 / +0.047 / +0.173 | +0.258 / +0.242 |
| G | +0.084 | +0.065 | -0.061 / +0.079 / +0.233 | +0.294 / +0.277 |
| **G + gas (graded)** | **+0.055** | **+0.037** | -0.071 / +0.056 / +0.179 | +0.250 / +0.234 |
| C | +0.142 | +0.122 | -0.001 / +0.140 / +0.288 | +0.289 / +0.272 |
| **C + gas (graded)** | **+0.111** | **+0.091** | -0.012 / +0.115 / +0.228 | +0.241 / +0.224 |

Errors (galaxy-to-galaxy) 0.07-0.09 dex for every row; moving every alpha by its quoted 1 sigma shifts D by about
0.015. Brackets for the three galaxies with no IMF found (information, departure 1): with them at Salpeter, G + gas
+0.002 / -0.016 and C + gas +0.057 / +0.039; at the measured four's mean alpha (2.03), -0.038 / -0.055 and +0.017 /
+0.000. Every bracket reads below the line; alpha = 1 for the three is the highest-D choice of the three.

Per galaxy (canonical, C + gas): NGC 720 +0.445, 1407 +0.043, 4125 -0.050, 4261 -0.005, 4472 +0.240, 4649 +0.268,
6482 -0.168. NGC 720 carries the most and has no IMF measurement; NGC 4472's own gradient falls below Kroupa
(0.83) outside 4.5 kpc, so its row-C value is ABOVE its Kroupa value.

## Reading for and against, at equal strength

- For a pass on measured inputs: every printed graded number, both footings, is below 0.15, with gas lowering D by
  0.03 and measured alphas by 0.07-0.13; even the alpha = 1 choice for three galaxies leaves both rows under the line.
- Against: the lane's own power check failed on row G, so no word stands; row C + gas sits 0.04 / 0.06 below the line,
  inside one galaxy-to-galaxy error; three of seven galaxies have no IMF measurement; NGC 1407's row-C profile is read
  from a figure and its row-G value (3.29) is a 0.8 arcsec central aperture applied to all its stars; the alphas for
  NGC 4472 / 4649 / 6482 come from a 2026 preprint; and the outward growth (+0.22 to +0.25 dex from 2 to 8 Re) remains in
  every row, which no stellar mass function and no measured gas removes: the shortfall still grows outward.

## Not verified

- B18 beta-model integrals reproduce B18's own M_g within 5 r_e to 0.92-1.18 for six galaxies, but 1.80 for NGC 4125
  (flat beta 0.33): its gas may be overstated (that lowers its d). Whether each X-ray profile reaches 8 Re_H is not stated.
- M21 distances inferred from its Table 2 with M16's Re (NGC 4649 gives 12.95 Mpc, low for Virgo).
- The arXiv:2309.15911 dynamical counter-claim on vD17 was seen only in a search snippet (information only).
