# LCDM / w0waCDM DATA — RNG SEQUENCES AUDIT (2026-12-14)

Information only; no gate word moves; footings never pooled; kappa = 1/2, 5.41 and L* FITTED.
Script `LCDM_RNG_SEQUENCES_AUDIT_2026_12_14.py`; capture `.out`.

## What was scanned

Every script of the record's LambdaCDM / w0waCDM / a0(z) data pipeline: `prep_2026/a0z_crossscale/`
(34 .py), `real_research/reviews/xu2026_w0wacdm_confront.py`, `fable_independent_2026/L273_desi_a0z_band.py`,
`hunt_2026/h104_w0wa_from_a0z.py`. Pattern: default_rng / np.random.seed / RandomState / seed=
arguments. 37 scripts, **34 RNG entry points**.

## What was found

- **Seed 0 is used 23 times** (every Cholesky Monte Carlo over the DESI DR2 (w0, wa) posterior:
  `desi_posterior_a0z.py`, `desi_posterior_a0z_fullband.py`, `a0z_prediction_band_2026.py`,
  `bao_killswitch_a0z*.py`, `bao_razor_desi_forecast.py`, `desitter_unruh_horizon_fork_2026.py`,
  `a0z_drift_nuisance_dilution_2026.py`, `discriminating_power_a0z.py`, `forecast_rubin_a0z.py`,
  `bigwheel_update.py`, `footing_honesty_audit.py`, `confront.py`, `galaxy_a0z.py`,
  `a0z_model_comparison_forecast_2026.py` (seed default 0 and the seed=1 sensitivity row),
  `a0z_fork_likelihood_2026.py`).
- Other seeds: 20260925 (a0z_deepmond_ifu_forecast), 20260725 twice (musedark2_z09_power,
  jeanneau_z09_dec_vs_rise), 1 (forecast_rubin second call), 273 (L273), 104 (h104).
- **Each script resets `default_rng(0)` per dataset**, so the same standard-normal stream is
  reused across datasets inside a script. Demonstrated: `default_rng(0).standard_normal((3,2))`
  twice -> identical ([0.125730221, -0.132104863, ...]). So e.g. `desi_posterior_a0z.py`'s
  three SNe combinations (Pantheon+ / DESY5 / Union3) are driven by the same normal draws after
  their different Cholesky transforms (comonotone MC noise).
- **Size of the effect.** Replicating the band with shared seed 0 vs independent seeds:
  a0(3)/a0(0) medians 0.7753/0.7372/0.7065 (shared) vs 0.7752/0.7369/0.7062 (independent);
  max median shift **0.0003** (N = 200,000). Negligible for the per-combo bands.
- The quoted DESI w0, wa marginals are hard-coded table values (w0 = -0.838 etc.), not RNG
  draws; the RNG only propagates them through a0(z)/a0(0) = sqrt(rho_DE(z)/rho_DE,0).
- The only place the reuse can bite: `desi_posterior_a0z.py`'s SUMMARY averages the three
  combos' decline significances ("~2.2 sigma") — an average of per-combo numbers, not a combined
  test; it is quoted in A0Z_CROSSSCALE_2026.md as approximate ("~2.2 sigma"). No gate row uses it.

## Reading

No fabricated "LambdaCDM data" was found: the data are the quoted DESI DR2 posteriors; the RNG
is Monte Carlo error propagation only. The only RNG-sequence finding is the re-used seed 0
(same normal stream across datasets, and across scripts) — harmless at N ~ 2e5-4e5 (median shifts
<= 3e-4), relevant only if a future number averages across datasets as if the MC errors were
independent. If any such combined number is ever quoted, reseed per dataset.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts
nothing; changes no gate word.
