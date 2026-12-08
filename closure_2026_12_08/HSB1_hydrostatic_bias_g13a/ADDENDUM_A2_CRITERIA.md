# HSB1 addendum A2 frozen criteria (2026-12-08): G13a's hydrostatic-free LCDM route on eRASS1's weak-lensing mass calibration

This file and `hsb1_a2.py` are committed alone, before any fetch and before any A2 number. Not blind: HSB1's result
(1ef1b47f19) is known. Its information row WLCAT read -2.34 / -2.23 FAILS (canonical, f* 0.034). Information only. It
adopts nothing and changes no gate word. Form B's own G13a word does not change. The record-only word (CANNOT BE
DECIDED WITH DATA IN HAND) and set D stay as they stand; A2's word goes beside them. kappa = 1/2 and 5.41 are FITTED.
Footings are never pooled. The cold component of form B is cold dark energy.

## Carl's GO (verbatim, relayed by the session that started this lane)
- **Carl's line:** "GO, fetch it".
- **When and how:** Carl typed it on 2026-12-08, in that session's chat.
- **The question it answered:** "GO to fetch eRASS1's weak-lensing mass calibration (text and tables only, nothing
  saved to disk) so HSB1 can grade G13a's hydrostatic-free route?"
- **Scope:** only eRASS1's weak-lensing mass calibration. Text and tables only, anonymous, nothing saved to disk, no
  other fetch.

## Sources (arXiv abstract pages and the papers' text and tables; nothing else)
- Ghirardini et al. 2024, the eRASS1 cosmology from cluster counts with the WL-calibrated scaling relation;
- Grandis et al. 2024, eRASS1 weak-lensing mass calibration with DES Y3;
- Kleinebreil et al. 2024, eRASS1 weak-lensing mass calibration with KiDS-1000 and HSC;
- Bulbul et al. 2024, the eRASS1 cluster catalogue, only for how its M500 and R500 were made.

## Exact quantities to take
- **Q1.** How the catalogue's M500 and R500 were made: from which scaling relation, whether that relation is
  WL-calibrated, and in which cosmology (h, Omega_m). The record already reads h 0.70, Omega_m 0.30 (GS3).
- **Q2.** sigma_M, the 1-sigma fractional uncertainty of the mean WL mass scale, meaning the WL mass bias or the
  normalisation of the mass calibration, at the sample's mass and redshift (M500 ~ 3e14, z ~ 0.3).
  - Take the largest combined statistical plus systematic value stated among the three WL papers. KiDS is preferred if
    stated, because G13a's shear is KiDS.
  - If only a parameter error is given, convert it to a fractional M500 error with the paper's own relation, and say so.
- **If Q1 shows the catalogue M500 are not from a WL-calibrated relation:** A2 reads NOT EVALUABLE. A2 then grades
  nothing.

## The route (hsb1_a2.py)
- **LCDM's halo.** M500 per cluster = eRASS1's catalogue M500, that is 500 rho_c (h, Omega_m 0.30, z) x 4/3 pi R500^3,
  carried into each h cell as the harness carries R500 (x qd, with rho_c at the cell's h), times q.
- **q.** q = 1 is central; q = 1 - sigma_M and 1 + sigma_M are the ends.
- **Everything else** is as LFX1 / HSB1: c-D, r_t = 2 R200c, both f*, both h cells, ZN4's s.
- **Form B** is the injection-off job. It has no hydrostatic and no catalogue-mass input.
- **Line:** |Z| <= 2 in both h cells at either f*.

## Words (both footings)
- **G13a LIKE FOR LIKE, hydrostatic-free route (A2, graded):**
  - If LCDM's word differs between q = 1 and either end: **CANNOT BE DECIDED WITH DATA IN HAND**.
  - Otherwise, with form B's FAILS: **SHARED FAIL** (LCDM FAILS) or **FORM B ONLY** (LCDM PASSES).
- **Beside it, unchanged:** the record-only word, set D's word, and form B's own word.

## Controls
- **K0.** Under A2's new text substitution, these must reproduce to 1e-9 on every key, cell and footing:
  - LFX1's PRI and OFF;
  - A1's CAT (the ZN1 rho_c convention).
- **PLANTED.** q = 1 - sigma_M / 2, with A := its LCDM pred. The scan over {1 - sigma_M, 1, 1 + sigma_M, planted}
  must recover the planted job (Z = 0), with every other job above 0.1.
- **MUTATE.** Drop the catalogue's rho_c convention, which gives A1's CAT. This must move Z in the h0686 cell by more
  than 0.3 in every f* and footing. The env HSB1_MUTATE=1 flips the printed word.
- **Lean.** `HSB1_A2.lean` exits 0; `HSB1_A2_MUTATE.lean` exits 1.

## By-hand expectation (written before the fetch)
- **Convention shift.** Going from A1's ZN1 rho_c (h 0.6758, Omega_m 0.2976) to the catalogue convention at the
  cell's h changes M500 by about -0.004 dex at h0672 and +0.013 dex at h0686. Z moves by about -41 per dex.
- **Central (q = 1):** about -2.18 / -2.76, FAILS.
- **To pass at h0672:** q must be at most about 0.99.
- **If sigma_M is about 5 % or more:** the low end passes (about -1.3 / -1.9). The word is then **CANNOT BE DECIDED
  WITH DATA IN HAND**, leaning SHARED FAIL.
- **SHARED FAIL** needs sigma_M below about 1 %. I don't expect that.
- **FORM B ONLY** is not expected at any sigma_M, because LCDM fails at central.

Cost: 7 configurations x 2 f*, at about 1.5 min each, about 20 minutes at nice 15.
