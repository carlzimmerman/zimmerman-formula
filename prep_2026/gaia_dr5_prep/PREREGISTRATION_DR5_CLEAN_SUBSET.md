# Gaia DR5 pre-registration: the clean-astrometry wide-binary subset (gamma = 1.0725 / 1.0900)

**A plain empirical prediction. It is not a prediction of the adopted theory (v3s / form B), whose sealed wide-binary
value is 1.000 (CQ2).** Filed 2026-12-02 on the owner's words in chat, "Yes, write both" (to: write the closure
statement and file the DR5 pre-registration as a plain empirical prediction, 1.07 / 1.09 for the clean subset).
Committed alone, before any Gaia DR5 byte exists (DR5 is expected around 2030). Never edited after commit; any change
goes in a new dated file. kappa = 1/2 FITTED; footings never pooled; not theory closed.

## 0. Why this exists (stated against interest)

On Gaia DR4 (2026-12-02) the registered primary fit gave gamma-hat 1.1375 / 1.1575 (canonical / alt), label UNDECIDED
(DOI 10.5281/zenodo.24763220). Post hoc lanes found the excess concentrated in pairs with poorer astrometry (DR4HC1,
DR4BT1). The pairs in the **lowest third of the larger component RUWE** gave 1.065 +- 0.065 / 1.0775 +- 0.059. That
subset was chosen **after** the DR4 data were seen, so DR4 is the **motivation** for this file, never evidence for it.
The numbers registered here equal the derivation chain's ceiling (Amendment 14 of PREREGISTRATION_DR4.md, printed by
`amdt14_distances.py`), a reading retired on 2026-11-15; they are re-registered here as an empirical statement only.

## 1. The prediction

- **Canonical footing (a0 = 9.36e-11 m/s^2): gamma = 1.0725. Alt footing (a0 = 1.13e-10 m/s^2): gamma = 1.0900.**
  Footings scored separately, never pooled.

## 2. The sample

- **Catalogue:** the frozen DR4 builder and pipeline run on DR5 with the same cuts; cut 12 by Amendment 17 (a)'s rule
  with the 2026-12-02 placements carried over (tables ESA adds in DR5 placed by the same rule and recorded before the
  data are opened); cut 13 cones-literal; cut 7 as coded. Renamed tables and columns go through a names-only spec.
- **Clean subset (primary):** pairs whose larger component RUWE, `max(ruwe1, ruwe2)`, lies in the **lowest third of the
  DR5 primary catalogue's own distribution** of that quantity (rank-based; ties at the edge go to the clean side).
- **Clean subset (reported variant, no weight):** the fixed DR4 edge, `max(ruwe1, ruwe2) < 1.0127`.
- **Fit:** the frozen `wide_binary_pipeline.py` on the subset, as step O9 of the DR4 chain.

## 3. Errors and decision rule

- sigma = sqrt(sigma_fit^2 + sigma_sys^2). sigma_sys by the D2 recipe's three entries (R_chance < 0.001, 3-20 kAU, the
  NSS-off entry as the K = 50 seed mean), **recomputed on the clean subset**, with the DR4 gates (0.048 / 0.058; at or
  above the gate the word is UNDECIDED_GATE).
- Per footing, in this order:
  1. **SUPPORTED:** |gamma-hat - prediction| < 2 sigma **and** gamma-hat - 1 >= 3 sigma (the subset must also separate from
     Newton, or it cannot favour 1.07 over 1.00).
  2. **EXCLUDED:** |gamma-hat - prediction| >= 3 sigma.
  3. **UNDECIDED:** otherwise.
- No cut, subset or threshold may be added after the DR5 data are opened. The full catalogue's registered result is
  reported beside this one.

## 4. Power, stated now

On DR4 the clean third (about 2,500 pairs) gave sigma_fit about 0.06. SUPPORTED needs sigma <= about 0.024, about
15,000-20,000 clean pairs with sigma_sys under control. If DR5 does not reach that under the frozen cuts, UNDECIDED is
the expected word, and it is said so here in advance.
