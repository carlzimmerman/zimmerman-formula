# DLC3: Devine's DR4 Tier 1 pairs at low Galactic latitude, through our estimator (RESULT)

Criteria: `FROZEN_CRITERIA.md`, committed alone in 336a88b9a0 before any DLC3 script or number. Post hoc, not blind; no
new fetch (DLC1's copy of Zenodo 24903799, sha256 ecd530b4...). Opened on Carl's words "test his low latitude pairs too".
Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 FITTED. Footings never pooled.

## Word

**LOW-LATITUDE PAIRS DO NOT MOVE IT**, both footings. K1 passes, kappa inside the window.

| row | N | canonical | alt |
|---|---|---|---|
| L1 (primary: 2-30 kAU, all \|b\|) | 5,670 | 1.1450 +- 0.0450 (kappa 0.9794) | 1.1200 +- 0.0450 (kappa 0.9893) |
| L0 (2-30 kAU, \|b\| > 15; reference) | 4,132 | 1.1625 +- 0.0537 | 1.1425 +- 0.0512 |
| L2 (\|b\| <= 15 alone, information) | 1,538 | 0.9825 +- 0.0775 (kappa 1.0450) | 0.9775 +- 0.0775 (kappa 1.0494) |
| L3 (all \|b\|, 0.2-30 kAU, DLC2's extended model) | 14,691 | 1.0900 +- 0.0275 | 1.0725 +- 0.0275 |
| MUTATE (L1, low-latitude v-tilde x 0.90) | 5,670 | 1.1250 +- 0.0450 | 1.0950 +- 0.0412 |

Word rule at 2 sigma_fit: L1 lies within 2 sigma of L0 (shift -0.0175 / -0.0225) and stays more than 2 sigma above 1
(+3.2 / +2.7 sigma). It is not within 2 sigma of 1.

## Controls

- K1: L0 reproduces DLC1 D1 (1.1700 / 1.1625) within 1 sigma. **PASS** both.
- K2: L1 kappa 0.9794 / 0.9893, inside 0.95-1.05.
- MUTATE: the planted 0.90 pull on the 1,538 low-latitude pairs moves L1 by only -0.020 / -0.025, and the word does not
  change. The plant touches 27 % of the pairs, and part of it goes into kappa (0.979 -> 0.959) because those pairs also
  fill the anchor bins. **The row is weakly sensitive to a pull confined to the new pairs.** The Lean twin below is the
  check that bites.
- Lean: `DLC3.lean` exit 0; `DLC3_MUTATE.lean` exit 1.

## What the low-latitude pairs do

- On their own (L2), the 1,538 low-latitude pairs read Newtonian, 0.98 +- 0.08. That is 1.9 sigma (combined) below L0,
  which is not significant.
- Their anchor bins run **hot against the Newton model: 1.039 / 1.026 canonical, 1.045 / 1.024 alt**, against
  1.006-1.013 at |b| > 15. Their kappa is 1.045 / 1.049, at the window's edge. These are the acceleration bins where no
  boost is expected.
- A hot high-acceleration core plus a Newtonian slope is the signature of contamination that inflates velocities
  everywhere: crowding, chance pairs, or unresolved companions. Our domain's |b| > 15 cut was frozen to keep such pairs
  out. EBM1 (criteria da4962e05d) tests the companion case.
- L3 is everything his catalogue holds inside d < 250 pc and G < 17 (0.2-30 kAU, all |b|; 14,691 pairs). It still reads
  1.0900 +- 0.0275 / 1.0725 +- 0.0275, which is 3.3 / 2.6 sigma above Newton with our estimator. So taking in his short
  and low-latitude pairs pulls gamma-hat down about 0.07-0.08, and the pull goes through kappa. It does not reach his
  Newtonian reading.
- With DLC1 and DLC2 this closes the domain question: neither his pair selection nor his extra pairs carry his result.
  **His estimator carries the difference** (DLC1's word stands).

## Files

`dlc3.py` (it imports DLC2's sha-checked helpers; L3 is gated on dlc2.json's controls), `dlc3.json` / `dlc3.out`,
`dlc3_MUTATE.json` / `.out`, `run_dlc3*.txt`, `dlc3_lean.py`, `DLC3.lean`, `DLC3_MUTATE.lean`. No departures from the frozen
criteria.
