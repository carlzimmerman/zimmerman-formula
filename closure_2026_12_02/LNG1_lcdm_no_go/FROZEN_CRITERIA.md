# LNG1 FROZEN CRITERIA (2026-12-02): LCDM's own predicted RAR low-acceleration slope against SPARC

Frozen and committed ALONE before any LNG1 script exists and before any new number is computed. Owner's words: "lets
focus on a no-go for LCDM". Same rules of engagement for both sides (owner 11-19, 11-28). LCDM is scored on its
PREDICTION: published abundance-matching relations and published feedback recipes, fixed here, with no per-galaxy
freedom and nothing tuned to SPARC. kappa = 1/2 and 5.41 are FITTED. Rule 6 stays ADOPTED (not used here). Form B on
both footings, never pooled. Adopts nothing. No dark-matter particle is added by the framework. The LCDM halo is
LCDM's component.

Why this test: SURVEY.md ranks it as the strongest item that (a) separates form B from LCDM and (b) runs on raw data in
this checkout. El Gordo is larger but does not separate, and its inputs are one object's published parameters.

**Already known before freezing (declared):** the data slope is 0.605 at the primary settings (CFG476). DMO-NFW + Moster
gives a median of 0.401 (CFG476), and DC14 + Moster 0.754 with a mock 95 % range of 0.657-0.858 (CFG477). Not yet
computed: Behroozi13 rows, coreNFW rows, data-side errors, form B's slope, twins and variants.

## Data (raw)

SPARC rotmod files and Table 1 (`real_research/data/sparc_data/*_rotmod.dat`, `SPARC_Lelli2016c.mrt`), loaded with
`campaign_fresh_gravity/CFG4_common.load_sparc()`. The galaxy selection, baryons and weights are exactly CFG476's: Q <= 2,
Upsilon_disk 0.5, Upsilon_bul 0.7, points with g_bar > 0 and V_obs > 0, galaxies with >= 3 points, eV clipped at 1 km/s.
M* = L[3.6] (0.5 (1 - f_bul) + 0.7 f_bul).

## Statistic (identical for data, LCDM mocks and form-B mocks)

S = the OLS slope of log10 g_obs against log10 g_bar, pooled over all points with g_bar < 1e-11 m s^-2 (CFG476's
`stat`, third output). The rms about the RAR (a0 free) is reported alongside as R.

## LCDM prediction grid (frozen)

SHMR:
- M = Moster+13 at z = 0, with CFG476's constants and 0.15 dex scatter.
- B = Behroozi+13 at z = 0, with LCU1's constants and 0.218 dex scatter. It is defined for M_vir; this lane uses M200c =
  M_vir / 1.2 (a declared approximation).

Scatter propagates as in CFG476. Concentration is Dutton & Maccio 2014 (200c) with 0.11 dex scatter; h = 0.7.

Profiles:
- NFW: dark matter only (reported; see the escape rule below).
- DC14: Di Cintio+2014 alpha-beta-gamma, as in CFG477, X = log M* - log M_h clipped to [-4.1, -1.3], with the c boost.
- cNFW: coreNFW (Read+2016). M(<r) = M_NFW(<r) tanh(r/r_c)^n, with r_c = 1.75 R_eff (SPARC Reff), n = tanh(0.04 x 14 Gyr /
  t_dyn(r_s)), as in LCU1.

That gives six recipes {M, B} x {NFW, DC14, cNFW}. Each recipe has 200 mocks, the same per-point Gaussian noise
N(0, e_V) as CFG476, and frozen seeds 1201-1206 in that order. The prediction S_r is the median mock S. Its mock
spread sigma_mock,r is half the 16-84 % width.

**Escape rule (frozen).** An LCDM recipe counts as an available escape only if it has baryonic feedback (DC14 or cNFW)
AND its median mock rms R <= data R + 0.05 dex, so it does not fail CFG476's tightness clause. A recipe that fails the
RAR's scatter cannot be used to rescue its slope. NFW rows are reported, not used as escapes.

## Data-side errors (red team of the data)

- sigma_boot: the standard deviation of S over 1000 bootstrap resamples of galaxies (seed 1210).
- sigma_nuis: the standard deviation of S over 500 nuisance draws of the data (seed 1211). Each draw has:
  - a per-galaxy Upsilon_disk and Upsilon_bul, each lognormal 0.11 dex;
  - a coherent Upsilon zero-point shift for both, lognormal 0.10 dex, one per draw;
  - a per-galaxy distance D' ~ N(D, eD), floored at 0.3 D. R scales by D'/D and each V_bar^2 component by D'/D;
  - a per-galaxy inclination i' ~ N(Inc, eInc), clipped to [15, 90] deg. V_obs and e_V scale by sin(Inc)/sin(i').
  The mocks are NOT re-drawn for these, so the shifts widen the data's error only. This is conservative and favours
  whichever model is far from the data.
- sigma_r = sqrt(sigma_mock,r^2 + sigma_boot^2 + sigma_nuis^2). Bootstrap and mock spread overlap in part, so the sum
  in quadrature is again conservative.

## Scores and words

- z_r = (S_r - S_data) / sigma_r for each recipe. The local after-escape number is z_esc = the z_r of smallest |z_r|
  among the available escapes. If no recipe qualifies, it is the smallest |z_r| among DC14 / cNFW rows, flagged "no
  qualifying escape".
- **Look-elsewhere:** p_loc = two-sided Gaussian p of z_esc; p_glob = 1 - (1 - p_loc)^15, using the 15 LCDM
  tensions in SURVEY.md; z_glob = the two-sided z of p_glob.
- **Words on z_glob:**
  - **NO-GO** at >= 5;
  - **STRONG TENSION** at 3 to 5;
  - **TENSION** below 3, written "TENSION (consistent)" below 2.
- **Form B (same statistic, same noise, 200 mocks, seeds 1221 / 1222):** g_obs = nu_mono(g_bar / a0) g_bar, using the
  record's RAR kernel (CFG4_common.nu_mono, as CFG476's MUTATE), with a0 = 9.36e-11 (canonical) and 1.13e-10 (alt).
  - z_B = (S_B - S_data) / sigma_B, with sigma_B built as for LCDM.
  - Per footing: PASSES at |z_B| < 2, TENSION at 2 to 3, FAILS at >= 3.
  - Reported as a variant: kernel P2 (nu = sqrt(1 + 1/y)), seeds 1223 / 1224.
  - A no-go for LCDM is stated as helping the framework only on a footing where form B PASSES.

## Controls and twins (must pass before any word is written)

- **K1:** the data reproduces CFG476: S = 0.605 +- 0.002 and R = 0.0994 +- 0.001.
- **K2:** M + NFW median S within 0.01 of CFG476's 0.401.
- **K3:** M + DC14 median S within 0.01 of CFG477's 0.754.
- **K4:** cNFW with r_c -> 0 (n forced to 0) equals NFW to 1e-6 per point.
- **T1 (null twin):** one M + DC14 mock realisation (seed 1290) is scored as the data with the full pipeline, including
  bootstrap and nuisance. M + DC14 must read |z| < 2.
- **T2 (detection twin):** one form-B canonical mock (seed 1291) is scored as the data. Form B canonical must read
  |z_B| < 2, and the pipeline must recover that mock's own S to within sigma_boot.
- If any control or twin fails, no word is written. The run is reported as BROKEN, the fix is an amendment, and that
  amendment is labelled as such.

## Variants (reported; if any changes the word, the word is written FRAGILE)

- V1: Q <= 1.
- V2: threshold g_bar < 5e-12.
- V3: threshold g_bar < 2e-11.
- V4 / V5: coherent Upsilon_disk 0.4 / 0.6, with the data, LCDM's M* and form B's g_bar all moved together and the mocks
  re-drawn. These run for the M + DC14, M + cNFW and form-B rows only.

## Scope (declared)

- Adiabatic contraction, NIHAO, FIRE and EAGLE rotation curves are not modelled directly. Two published recipe families
  stand in for "LCDM with feedback".
- If either family reaches the data, LCDM has an escape built from a published, pre-data recipe, and that is reported
  as such.
- This lane deposits nothing and changes no scorecard.
