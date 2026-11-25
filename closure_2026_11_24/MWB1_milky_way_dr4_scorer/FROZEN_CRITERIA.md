# MWB1 FROZEN CRITERIA: the scorer for form B's sealed Milky Way rows on Gaia DR4

Written 2026-11-24 and committed alone, before any MWB1 code exists. Commissioned by
`prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-11-24b_DR4_MILKY_WAY_SEAL.md` (local 8c5637703b, sha256 f060081b...). Gaia
DR4 data do not exist yet. Offline; nothing is downloaded. kappa = 1/2 FITTED; footings never pooled; not theory
closed. Nothing here says the data favour the framework. Every DR3 number this lane prints is a code-path rehearsal,
NON-SCORING.

## 1. What the scorer reads

- The sealed predictions `campaign_fresh_gravity/CFG553_sealed_gaia_dr4_predictions/cfg553_predictions.json`, refused
  unless its sha256 is f8bea44f44c8117ddd395c08e476315a774aabce7289a36c4e506c6f11ccf4b9; and the decision file, refused
  unless its sha256 is f060081b6fe77b3555539f178026cf4192040d917626525750e2fc86951da667.
- One measurement file per DR4 analysis (JSON, schema in the script's docstring): its id, its R0, and any of
  - scalars: name, value, sigma_stat, sigma_sys (its own stated systematic, added in quadrature);
  - a rotation curve: R, V, per-point sigma_stat, and stated correlated systematics as rank-1 terms (a fractional
    normalisation on V, an R stretch);
  - vertical vectors: K_z/(2 pi G) on (R, |z|) cells, sigma_z(R) per tracer, with the same error form.

## 2. Rules (the decision's sections 2 and 3, which point to CFG553 sections 4 and 5)

- **Bands.** For each model and footing, the census band of a scalar is [min, max] of its five tabulated values over
  s in [s-, s+] (CFG553's `at_s`). Vector models are interpolated linearly in s between the five tabulated s values
  (201-point s grid) and linearly in R inside the sealed grid; measured points outside the sealed R grid are dropped
  and counted.
- **In-plane rows (form B = RM-v; rival = NFW; PD printed as information):** P2 V_c(R) vector, V_c(R0), V(20 kpc),
  slope 15-22 and 15-27.5 kpc; P5 V_c(30, 40, 50, 60) and the 30-60 kpc mean. If an analysis gives a rotation curve,
  the scorer derives V(20), V_c(R0), the slopes (CFG532's weighted log-log estimator over each window) and the P5
  values from it, after rescaling radii R_model = R_meas x 8.122 / R0_used; published scalars are used where no curve
  is given.
- **Scalar label** (per row x footing, vs NFW): d(m, B) = 0 inside band B, else the distance to the nearest edge in
  units of sigma_m. SUPPORTED: d(m, F) <= 2 and d(m, R) >= 3. EXCLUDED: d(m, F) >= 3 and d(m, R) <= 2. BOTH EXCLUDED:
  both >= 3. NOT DIAGNOSTIC: otherwise.
- **Vector label:** chi^2 with the analysis's covariance (diagonal stat plus each stated systematic as a fully
  correlated rank-1 term) plus the model floor in quadrature (V_c 2 %, K_z 5 %, sigma_z 5 % of the model value),
  minimised over s; p = chi^2 survival at N points. Consistent p >= 0.0455, excluded p < 0.0027; labels as the scalar
  rule. Delta chi^2 = chi^2_NFW,min - chi^2_RMv,min printed; a preference is named only if |Delta chi^2| >= 9.
- **Vertical rows (kill-only):** the bracket is the union of RM-v, RM-phi and PD census bands at the footing. Scalars:
  EXCLUDED (vertical) if d >= 3 from every member band, else NO VERDICT FOR FORM B. Vectors: EXCLUDED (vertical) if all
  three are excluded (p < 0.0027), else NO VERDICT FOR FORM B. Never SUPPORTED.
- **R0 robustness:** every in-plane label is recomputed with R0_used in {the analysis's own, 8.122, 8.178, 8.275,
  8.34} kpc; if the labels differ the row reads NOT DIAGNOSTIC (R0 dependent).
- **Across analyses:** each qualifying analysis is scored separately; a row's overall label is the common label, else
  NOT DIAGNOSTIC (analysis dependent).

## 3. Checks (each printed PASS / FAIL; the script exits 1 if any fails)

- C1 hash gates: both sha256 above; a changed byte is refused.
- C2 sealed bands reproduced: the scorer's census band for RM-v and NFW V(20) and slope 15-27.5, both footings, equal
  CFG553's `bands` lo / hi to 1e-12.
- C3 injection, RM-v truth: a synthetic curve at RM-v's s = 1 values on the sealed P2 + P5 radii with 1 % errors reads
  P2 vector consistent for RM-v (p >= 0.0455) on that footing.
- C4 injection, NFW truth: a synthetic curve at the NFW's s = 1 values on the same radii with 1 % errors gives
  Delta chi^2 <= -9 (the NFW preferred) on both footings.
- C5 slope estimator: a Keplerian test curve returns -0.5 and a flat one 0 to 1e-6.
- C6 vertical bracket: a K_z(R0, 1.1) value at the midpoint of the gap between the round band and PD's band (if a gap
  exists) reads NO VERDICT unless it is >= 3 sigma from both, at the sigma given.
- C7 external field: with census-like baryons treated as a point mass at r >= 27 kpc and the 1-D external-field
  formula g = nu(|g_N + g_e| / a0) (g_N + g_e) - nu(g_e / a0) g_e, the actual-field e_N (0.000160 / 0.000110) changes V
  by less than 1 % at every P2 / P5 radius from 27 to 60 kpc on both footings. Reported with its maximum.

## 4. DR3 rehearsal (non-scoring)

Ou+24 (Gaia DR3, the curve CFG532 loads, R0 8.178, CFG532's error model as stat, a 3 % normalisation as the correlated
systematic) and Eilers+19 (as CFG532 loads it) are run through the scorer as if they were DR4 analyses. Every label is
printed with the word DR3 and NON-SCORING. Expectation from the record, not a criterion: the 15-27.5 kpc slope row
reads against RM-v (CFG532: Z -3.63 / -3.90 on Ou+Jiao).

## 5. MUTATE (`MWB1_MUTATE=1`, exit 1 = DETECTED)

The RM-v and NFW bands are swapped. DETECTED iff check C3 fails (an RM-v-truth curve no longer reads consistent for
"RM-v") or C4 flips sign. A second twin (`MWB1_MUTATE=2`) changes one byte of a copy of the sealed JSON and must be
refused by C1.

## 6. Outputs

`mwb1_score.py`, `mwb1_selftest.out`, `mwb1_dr3_rehearsal.out` / `.json`, the two MUTATE outputs, `README.md`. A Lean
file certifies the label rules (the scalar rule's four labels partition the plane of (d_F, d_R); vertical rows never
read SUPPORTED; the across-analyses rule). No file here is ever scored against DR3; nothing here edits CFG553.
