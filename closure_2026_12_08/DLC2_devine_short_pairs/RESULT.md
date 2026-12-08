# DLC2: Devine's DR4 Tier 1 pairs below 2 kAU, through our estimator (RESULT)

Criteria: `FROZEN_CRITERIA.md`, committed alone in 2aba91b1be before any script or number. Post hoc, not blind; no new fetch
(the catalogue is DLC1's Zenodo 24903799 copy, sha256 ecd530b4...). Opened on Carl's words "test his pairs below 2 kAU too".
Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 FITTED. Footings never pooled.

## Word

**SHORT PAIRS DO NOT MOVE IT**, both footings. All controls pass.

| row | N | canonical | alt |
|---|---|---|---|
| E1 (primary: 0.2-30 kAU, extended model smin 0.2) | 10,739 | 1.1050 +- 0.0337 (kappa 1.0090) | 1.0900 +- 0.0300 (kappa 1.0135) |
| E0 (2-30 kAU, extended model) | 4,132 | 1.1525 +- 0.0475 | 1.1450 +- 0.0462 |
| E1f (0.2-30 kAU, frozen smin 2 model) | 10,739 | 1.1125 +- 0.0387 | 1.0875 +- 0.0350 |
| MUTATE (E1 refitted with the frozen model, as the twin) | 10,739 | 1.1075 +- 0.0375 | 1.0875 +- 0.0337 |

Word rule at 2 sigma_fit: E1 stays within 2 sigma of E0 (shift -0.0475 canonical, -0.055 alt) and stays more than 2 sigma
above 1 (+3.1 sigma canonical, +3.0 sigma alt). It is not within 2 sigma of 1, so the short pairs do not carry his reading.

## Controls

- C1: E0 reproduces DLC1 D1 (1.1700 / 1.1625) within 1 sigma. **PASS** both.
- C2: our 7,416 pairs under the extended model give 1.1325 +- 0.0425 / 1.1450 +- 0.0425; registered 1.1375 / 1.1575. **PASS** both.
- C3: injections at 1.00 and 1.1375 with E1's N on an independent extended population recover 0.9875 +- 0.0337 and
  1.1725 +- 0.0462, inside max(2 sigma, 0.02). **PASS**.
- C4: kappa 1.0090 / 1.0135, inside the 0.95-1.05 window.
- Lean: `DLC2.lean` exit 0; `DLC2_MUTATE.lean` exit 1.

## What the short pairs do

- 6,607 pairs lie at 0.2-2 kAU. Nearly all of them sit in the top anchor bin (log y 1.0-2.2: 4,386 canonical) or above the
  top edge, which the frozen pipeline drops. So they act on gamma-hat almost only through the nuisance kappa.
- E2: in that bin the short pairs' median v-tilde is **1.028 / 1.031 x the Newton model**, against 1.006 / 1.003 for
  the 2-30 kAU pairs in the same bin. Short pairs run about 2-3 % hot at high acceleration. That raises kappa and pulls
  gamma-hat down by about 0.05, toward his reading but inside 2 sigma.
- A hot core at high acceleration, where no modified-gravity boost is expected, is what unresolved companions would do.
  The frozen model population holds none; EBM1 (criteria da4962e05d) is the lane that tests that.
- The domain difference is not where his reading comes from: on his own pairs, our estimator still reads above Newton
  at 3 sigma with the short pairs in. DLC1's word stands: his estimator carries the difference.

## Files

`dlc2.py` (sha-checked import of the frozen pipeline), `dlc2.json` / `dlc2.out`, `dlc2_MUTATE.json` / `.out`,
`run_dlc2*.txt`, `dlc2_lean.py`, `DLC2.lean`, `DLC2_MUTATE.lean`. No departures from the frozen criteria.
