# FROZEN — ERGO1 exact-BTFR kernel comparison (E1)

Written before reading any rotation-curve outcome data. Binding on this lane.

## Inputs

- Rotation curves: `closure_2026_11_06/HC1_hot_fermion_all_gates/cache_crg/inputs/sparc/rotmod/` (175 `*_rotmod.dat` files, SPARC Lelli et al. 2016 format).
- Galaxy properties: `closure_2026_11_06/HC1_hot_fermion_all_gates/cache_crg/inputs/sparc/SPARC_Lelli2016c.mrt`.
- No network, no replacement data. SHA-256 hashes of the metadata table and all rotmod files are recorded in `results.json`.
- Only rows/galaxies from these local files are used. Nothing outside `ergo_1_push/empirical_btfr/` is modified.

## Constants

- `G = 6.67430e-11 m^3 kg^-1 s^-2`
- `kpc = 3.0856775814913673e19 m`
- Canonical footing: `a0 = 9.3603e-11 m s^-2`
- Alternative footing: `a0 = 1.1312e-10 m s^-2`
- Footings are fit and reported separately; never pooled.

## Row parsing and sample cuts

rotmod columns: `R[kpc] Vobs[km/s] errV[km/s] Vgas[km/s] Vdisk[km/s] Vbul[km/s] SBdisk SBbul`.
Metadata `SPARC_Lelli2016c.mrt`: the CDS table header documents columns `Galaxy, T, D, e_D, f_D, Inc, e_Inc, L36, e_L36, Reff, SBeff, Rdisk, SBdisk, MHI, RHI, Vflat, e_Vflat, Q, Ref`. Data lines in this local file carry 19 whitespace-separated tokens in that order (the fixed-width byte header is offset by leading padding); parse by whitespace and take token 5 (`Inc`) and token 17 (`Q`).

Retained row condition (applied identically to every galaxy and model): all of `R, Vobs, errV, Vgas, Vdisk, Vbul` finite, `R > 0`, `errV > 0`.
Galaxy passes primary sample iff metadata `Q == 1` and `Inc >= 30` degrees and the number of retained rows is `>= 5`.
The same row set is used for both kernels and all variants; row counts (galaxies, points) are reported per footing (identical across footings) and per robustness row.

## Baryonic speed and models

`V_bar^2 = V_gas|V_gas| + Upsilon_d V_disk|V_disk| + Upsilon_b V_bul|V_bul|` (km^2/s^2).
If `V_bar^2 <= 0` for a row (possible where signed gas oversubtracts), clamp `V_bar^2 = 0` so `g_N = 0` and `V_pred = 0`; this rule is applied identically to both kernels and all variants.
`g_N = V_bar^2 / r` converted to m/s^2: `g_N = (V_bar_km_s^2 * 1e6) / (r_kpc * kpc)`.
Let `y = g_N/a0 > 0`.

Exact algebraic relations, solved for `g` from `g_N` (no weak-field expansion), with `V_pred^2 = r g`:

- **form B**: `g = (g_N + sqrt(g_N^2 + 4 a0 g_N))/2` (positive root of `g^2 - g_N g - a0 g_N = 0`).
- **a0-line**: `g = sqrt(g_N (a0 + g_N))` (positive branch of `g^2 = g_N(a0+g_N)`).

Equivalently `v^4 = G M a0 (1 + g/a0)` (form B) and `v^4 = G M a0 (1 + g_N/a0)` (a0-line) with `g_N = G M/r^2`.
Solver verification before any fit: 10,000 deterministic log-uniform random `y in [1e-6, 1e6]`, check form-B closed form against direct quadratic residual and against the exact `v^4` identity to relative tolerance `1e-10`; same check for a0-line. Any failure aborts the run.

## Error model and chi-square

Primary: `sigma_i^2 = errV_i^2 + 2^2` (quoted `e_V` with 2 km/s floor in quadrature).
`chi2 = sum_i (Vobs_i - Vpred_i)^2 / sigma_i^2`, where `Vpred_i = sqrt(r_i g_i) >= 0` and `Vobs` is used with its sign if reported (rotmod Vobs is positive; if non-positive it is retained as-is in the residual).

## Fitting

Primary nuisance treatment: one global `Upsilon_d` and one global `Upsilon_b` per model, same bounds `[0.01, 5.0]` for both kernels.
Deterministic optimizer: `scipy.optimize.minimize(method='L-BFGS-B')` with fixed multi-start grid
`(Upsilon_d, Upsilon_b) in {0.1,0.3,0.5,0.7,1.0,1.5,2.5,4.0}^2` (64 starts), `ftol=1e-14`, `gtol=1e-10`, `maxiter=2000`, analytic gradient.
Convergence checks (both models identical): (i) optimizer reports success; (ii) re-run from best point with tighter tolerances (`ftol=1e-15`, `gtol=1e-12`) and accept only if chi2 changes by `<1e-8` and parameters by `<1e-6`; (iii) dense deterministic 2-D grid scan (81x81 over bounds) never finds a chi2 lower than the optimizer best by more than `1e-6`; (iv) scaled projected gradient norm at optimum `<1e-6` (components pointing outward at an active bound are projected to zero; scale `max(|param|,0.01)/max(chi2,1)`). Any failure raises and aborts.
Boundary hit is recorded if a fitted parameter is within `1e-6` of a bound.
Degrees of freedom: `dof = N_rows - 2` for global fits.

## Frozen decision rule

`Delta = chi2_a0line - chi2_formB` on identical rows (best-fit values).
- `Delta > 9`: form B favoured (`PASS` for form-B kernel in this comparison).
- `Delta < -9`: a0-line favoured (`FAIL` for form-B kernel).
- otherwise: `NOT SEPARATED`.
Verdicts are reported separately for canonical and alternative footings.

## Frozen robustness rows (all on the same primary sample rows unless stated)

1. **no-floor**: `sigma^2 = errV^2`; refit global `Upsilon_d, Upsilon_b` per model, same bounds/optimizer; compute `Delta`.
2. **per-galaxy Upsilon**: for each galaxy independently fit its own `Upsilon_d, Upsilon_b` per model with the same bounds and identical Gaussian priors for both kernels: `Upsilon_d ~ N(0.5, 0.1^2)`, `Upsilon_b ~ N(0.7, 0.1^2)` added to chi2 as `((Upsilon-mu)/sigma)^2`. Galaxy contributes its total chi2; `Delta = sum_g chi2_a0line,g - sum_g chi2_formB,g`. Optimizer identical (64-start L-BFGS-B, same tolerances); same convergence checks. `dof` reported as `N_rows - 2*N_gal` (prior terms not counted).
3. **high-acceleration subset**: rows of the primary sample with observed acceleration `g_obs = Vobs^2/r >= a0` (footing-specific `a0`). Refit global `Upsilon_d, Upsilon_b` per model on this subset with same bounds/optimizer; compute `Delta` on the subset; report galaxy and row counts.

Fragility rule: if the primary `Delta` and any robustness-row `Delta` have opposite sign (or zero vs nonzero), the outcome is labelled `FRAGILE`, not a win. Per-row verdicts still reported.

## Outputs

Within `ergo_1_push/empirical_btfr/` only:
- `FROZEN.md` (this file),
- `ergo1_btfr.py` (executable),
- `results.json` (all fits, chi2, dof, Upsilons, boundary hits, counts, hashes, verdicts),
- `RESULT.md` (verdict, measured values, thresholds, limitations, exact command).

No commit. No other lane's results are read.
