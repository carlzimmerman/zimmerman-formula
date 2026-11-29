# EUC22 (EUCLID DR1 PHZ TOTAL-LIGHT STELLAR MASSES ON THE ECLIPSE LENSES): FROZEN CRITERIA

Written 2026-11-19, before any per-lens PHZ value was fetched or read. κ = ½ FITTED. Footings 9.3603e-11
(canonical) / 1.132e-10 (alt) m/s², graded separately, never pooled. Not "theory closed". The lane re-grades two
committed rows on a different stellar-mass input; it adopts nothing and edits no ledger or scorecard.

## 0. Why

EUC17 / EUC17R showed that ECLIPSE's `eclipse_log_survived_mass_med` is a mass summed inside the circular lens-model
mask (an in-mask lower limit), so EUC1 under-counted stars inside R_E. Corrected (M★/f), EUC1's ceiling reads
CEILING HOLDS / CEILING HOLDS (post hoc, blind-confirmed) and EUC1-F reads NO VERDICT (b_med +0.192 / +0.174, N = 11).
The correction rests on extrapolating the Sérsic wings beyond the mask. The Euclid DR1 PHZ physical-parameter
catalogue (arXiv 2611.16444) gives an independent stellar mass from MER total (Kron) photometry, which does not
use the lens-model mask. Its weakness is the opposite one: a lensed arc merged into the lens's MER segment adds
flux (blue flux) to the lens.

## 1. Data (frozen route)

- Euclid Archive System public TAP, `https://eas.esac.esa.int/tap-server/tap/sync`, anonymous, ADQL, CSV.
  Tables: `dr1.phz_physical_parameters_wide` (columns `object_id`, `phz_pp_median_stellarmass`,
  `phz_pp_68_stellarmass`, `phz_pp_median_redshift`, `phys_param_flags`, `quality_flag`) and
  `dr1.mer_catalogue_wide_survey` (`object_id`, `right_ascension`, `declination`, `det_quality_flag`,
  `spurious_flag`, `blended_prob`, `deblended_flag`, `flux_vis_total`-type columns if present, `kron_radius`).
  If a needed table needs an account, the lane stops NOT EVALUABLE.
- Queried by `object_id IN (...)` in chunks; the id list is `MER_object_id` of `ECLIPSE_object_catalogue.csv`
  (hash-checked by EUC1's loader). Raw replies go to `_external_data/euc22/` with sha256 manifest.
- Paper facts used (WebFetch, provisional): flat ΛCDM H₀ = 67.74, Ω_m = 0.3089 (the same as ECLIPSE); Chabrier
  (2003) IMF; VIS and NIR total flux from Kron apertures, other bands colour-scaled from 2×FWHM apertures; the
  paper validates with `PHYS_PARAM_FLAGS = 0`. The paper does not say whether STELLARMASS is surviving or formed
  mass; the table has a separate MASSFORMED column, so STELLARMASS is taken as surviving (same as ECLIPSE).
- **Seen before freezing (disclosed):** the table schema; three unrelated non-lens rows (`SELECT TOP 3`) to learn
  units (log₁₀ M☉; `imf` column = −99, not populated); how many lenses of P carry a MER id (3,056 of 3,192). No
  lens's PHZ value.

## 2. Match (frozen)

Join on `MER_object_id` = `object_id`. Positional sanity: the MER position must lie within **0.5″** of the
ECLIPSE key catalogue's (ra, dec); pairs beyond are dropped and counted. Lenses of P without a MER id are not
cone-matched (they are counted as unmatched).

## 3. Sample and blending cuts (frozen)

**Q (primary)** = EUC1's sample P (3,192, `euc1_per_lens.csv`), matched, with `phys_param_flags == 0`,
`det_quality_flag < 4`, `spurious_flag == 0`, and a finite `phz_pp_median_stellarmass` > 0. Every removal is
counted. **Q_F** = the same cuts on EUC1-F's 11 certified lenses (EUC16 `in_P` & `class_TB == SECURE` & committed b).

**Blending brackets** (reported; enter the FRAGILE rule):
- BL1: drop the top third of Q in `eclipse_vis_ratio_ls_l` (source-to-lens VIS flux from the lens model; −99 →
  kept), i.e. the brightest arcs relative to the lens.
- BL2: keep only `blended_prob ≤ 0.5` (if the column is all null, BL2 is not run and that is said).
- BL3: drop lenses whose PHZ redshift and ECLIPSE redshift differ by more than 0.10 (1 + z_ECL).

## 4. Conversions (frozen)

- **IMF:** Chabrier → Salpeter **+0.24 dex** (primary). Brackets IMF1 +0.20, IMF2 +0.25 (ECLIPSE README:
  0.2–0.25).
- **h:** none (both catalogues H₀ = 67.74). Bracket H1: treat PHZ as h = 0.70 (COSMOS2020 convention):
  +2 log₁₀(70/67.74) = +0.0285 dex.
- **Redshift:** the PHZ mass is at the PHZ redshift; the geometry uses ECLIPSE's z_l (as in EUC1). Primary: rescale
  by [D_L(z_ECL) / D_L(z_PHZ)]² (EUC1's robustness-4 rule). Bracket Z0: no rescale.
- **Kron completeness:** primary takes the Kron mass as the total of the infinite Sérsic body. Bracket K1: total =
  Kron / 0.90 (+0.046 dex).
- **Mass inside R_E:** exactly EUC1: spherical Prugniel–Simien deprojection of the ECLIPSE Sérsic (n, R_e) with
  total M★ = PHZ Salpeter mass, law S / law B, line-of-sight projection to r_max = 10⁶ kpc, Σ_cr at z_s = 1100 for
  "source at infinity", EUC1's own code (`euc1.py` imported, functions `build`, `run_b`, `stats`, `word`).

## 5. Rows, statistics, lines (inherited, unchanged)

- **R1 (EUC1 ceiling)** on Q, law S, source at infinity: f₂₅ with 2,000 bootstrap, seed 20261112.
  CEILING BROKEN if lower 95 % bound ≥ 0.25; CEILING HOLDS if upper bound ≤ 0.10; else NO VERDICT. Law B reported.
- **R3 (EUC1-F)** on Q_F at the certified source redshifts, law S: b_med with 95 % bootstrap; N ≥ 10 else NOT
  EVALUABLE; LENS GATE HOLDS if upper ≤ 0.15; LENS GATE FAILS if lower ≥ 0.25; else NO VERDICT.
- Words per footing; the pair canonical / alt is the row's word.
- **FRAGILE rule:** a row is FRAGILE if any bracket of §3–§4 (BL1–3, IMF1–2, H1, Z0, K1) gives a different word
  from the primary; else ROBUST. Brackets never set the word.
- **Comparison labels** against the committed / EUC17 words: UNCHANGED or CHANGED vs EUC1 as committed, and vs
  EUC17-A2 (in-mask corrected).

## 6. Offsets (reported, no word)

On Q: Δ₁ = log M_PHZ,Salp − log M_ECL and Δ₂ = log M_PHZ,Salp − (log M_ECL − log₁₀ f) with f from
`euc17_per_lens.csv`. Median, 16–84 %, bootstrap 95 % on the median; in bins of θ_E (<1.0, 1.0–1.3, 1.3–1.7,
≥ 1.7″). Also the raw Chabrier offset (no IMF shift).

**Blending test (frozen):** Q split into terciles of `eclipse_vis_ratio_ls_l`; statistic = median Δ₁(top tercile)
− median Δ₁(bottom tercile), bootstrap 95 %. Also the same after matching each top-tercile lens to the nearest
bottom-tercile lens in (log M_ECL, z_ECL) (standardised distance, with replacement). A positive difference
significant at 95 % means arc light inflates the PHZ mass; it is then reported which way that biases b (it lowers
b, i.e. favours the law), so BL1 is the guard.

## 7. Checks (any failure → NOT EVALUABLE)

- **K0:** with M = ECLIPSE mass the imported code reproduces EUC1's committed R1 f₂₅ (both footings) to 1e-9.
- **K1:** shift identity: b(M_PHZ) = b(M_ECL) + log M_ECL − log M_PHZ to 1e-6 dex on all of Q (law S, both footings).
- **K2:** match: median MER–ECLIPSE separation printed; ≥ 90 % of the P lenses with a MER id are found in the PHZ
  table (before flag cuts), else the route is called incomplete and that is said (not a failure).
- **NEWTON twin** (`EUC22_MUTATE=newton`, a₀ → 1e-30): R1 f₂₅ must rise on both footings and the script exits 1.

## 8. Power against Newton (stated, not a word)

Print the median Newtonian baryonic acceleration g_N(R_E) and the required mean acceleration
g_req = G M_min / R_E² at R_E, in units of a₀ (each footing). If both are ≫ a₀, the cold pull is a small additive
term and the test has little power to tell the law from Newton plus stars; R1 / R3 then grade the IMF-amplitude
budget more than the law.

## 9. Not claimed

No measurement of a₀ or κ. A HOLDS is not a pass of the lensing gate. Nothing here edits CJ1 rows 39 / 40.
