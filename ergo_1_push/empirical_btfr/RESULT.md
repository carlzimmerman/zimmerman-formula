# RESULT — ERGO1 E1 exact-BTFR kernel comparison on local SPARC data

**Verdict (primary, both footings): `PASS` for the form-B kernel — `FORM_B_FAVOURED`.**
`Delta = chi2_a0line - chi2_formB` is large and positive on both footings, and stays large and
positive across all three frozen robustness rows. No fragility: the sign never changes.

## Exact command

From `<repo>`:

```
python3 -B ergo_1_push/empirical_btfr/ergo1_btfr.py
```

Runtime varies from 40.5 s to 421.0 s across reproductions (machine/load/BLAS
dependent); the current `results.json` records 39.5 s on its internal timer. Script:
`ergo_1_push/empirical_btfr/ergo1_btfr.py`; frozen spec:
`ergo_1_push/empirical_btfr/FROZEN.md`; full machine output: `ergo_1_push/empirical_btfr/results.json`.

## Data and sample

- Local SPARC rotmod files: `closure_2026_11_06/HC1_hot_fermion_all_gates/cache_crg/inputs/sparc/rotmod/`
  (175 files; combined sorted-line hash `7e2ed597d6dc4f01aa5555affa7c5897a12fc7b9cc4c82aa935644ef275712fd`).
- Metadata: `closure_2026_11_06/HC1_hot_fermion_all_gates/cache_crg/inputs/sparc/SPARC_Lelli2016c.mrt`
  (28259 bytes, sha256 `5aa0501f6b0d881fa579030e315e7b5b6ef561a5bd3a07472f9929c7e5728243`).
- Primary cuts: `Q=1`, inclination `>= 30 deg`, `>= 5` retained rows per galaxy, finite `R, Vobs, errV, Vgas, Vdisk, Vbul`, `R>0`, `errV>0`.
- **Retained primary sample: 93 galaxies, 2062 rows** (identical rows for both kernels and all variants).
- No network; only this lane's directory was written.

## Solver verification (before any fit)

10,000 deterministic log-uniform random points `y = g_N/a0 in [1e-6, 1e6]`, both footings:

| check | canonical | alternative |
|---|---:|---:|
| max rel. quadratic residual, form B | 2.33e-16 | 3.06e-16 |
| max rel. `v^4` identity error, form B | 8.86e-16 | 8.74e-16 |
| max rel. quadratic residual, a0-line | 1.11e-16 | 1.11e-16 |
| max rel. `v^4` identity error, a0-line | 7.21e-16 | 8.88e-16 |
| FALSIFIERS table known-answer max abs. err | 3.55e-15 | 0.0 |

The exact algebraic solvers pass well inside the frozen `1e-10` tolerance.

## Primary results (2 km/s floor, global `Upsilon_d, Upsilon_b`, bounds `[0.01, 5.0]`)

Thresholds: `Delta > 9` form B favoured; `Delta < -9` a0-line favoured; otherwise `NOT SEPARATED`.

### Canonical footing — `a0 = 9.3603e-11 m s^-2`

| model | chi2 | dof | Upsilon_d | Upsilon_b | boundary hits |
|---|---:|---:|---:|---:|---|
| form B | 42577.5850 | 2060 | 0.529884 | 0.835186 | none |
| a0-line | 46923.7147 | 2060 | 0.646600 | 0.867720 | none |

**`Delta = +4346.1298` → `PASS` (`FORM_B_FAVOURED`).**

### Alternative footing — `a0 = 1.1312e-10 m s^-2`

| model | chi2 | dof | Upsilon_d | Upsilon_b | boundary hits |
|---|---:|---:|---:|---:|---|
| form B | 41571.1908 | 2060 | 0.473526 | 0.821936 | none |
| a0-line | 43911.6044 | 2060 | 0.586149 | 0.866299 | none |

**`Delta = +2340.4136` → `PASS` (`FORM_B_FAVOURED`).**

Footings are reported separately and are never pooled.

## Robustness rows (same rows, same bounds, same optimizer)

| row | canonical Delta | canonical gate | alternative Delta | alternative gate |
|---|---:|---|---:|---|
| primary (2 km/s floor) | +4346.130 | PASS (form B) | +2340.414 | PASS (form B) |
| no error floor | +16340.822 | PASS (form B) | +9486.451 | PASS (form B) |
| per-galaxy Upsilon (same priors) | +1978.155 | PASS (form B) | +875.891 | PASS (form B) |
| high-acceleration subset (`g_obs >= a0`) | +3300.242 | PASS (form B) | +2281.376 | PASS (form B) |

- **Fragility:** `False` on both footings (all robustness Deltas share the primary sign).
- No-floor parameters: canonical form B `Ud=0.502399, Ub=0.884726`; a0-line `Ud=0.611285, Ub=0.943769`.
  Alternative form B `Ud=0.448592, Ub=0.857326`; a0-line `Ud=0.553920, Ub=0.926361`.
- Per-galaxy: 93 galaxies fitted independently per model with identical Gaussian priors
  `Upsilon_d ~ N(0.5, 0.1^2)`, `Upsilon_b ~ N(0.7, 0.1^2)` (dof `2062 - 2*93 = 1876`).
  Total chi2 canonical form B 11174.2457 vs a0-line 13152.4008; alternative 11500.9013 vs 12376.7927.
  Median `Upsilon_d`: canonical 0.5394 (form B) / 0.6575 (a0-line); alternative 0.4984 / 0.5914.
  Median `Upsilon_b` is 0.7000 in every case (most sample galaxies have no bulge term, so the prior pins it).
  Boundary hits (at `Upsilon_d=0.01`): canonical form B 3, a0-line 2; alternative form B 3, a0-line 3; `Upsilon_b` 0.
- High-acceleration counts: canonical 828 rows / 50 galaxies; alternative 704 rows / 44 galaxies
  (subset defined by observed `g_obs = Vobs^2/r >= a0`, DIFFERENT per footing as frozen).

## Convergence

Every fit used deterministic 64-start L-BFGS-B with analytic gradients, tight re-run, 81x81 grid
check and scaled projected gradient check. All global optimum fits converged:
optimizer success true; tighter re-run chi2 change `<= 1.46e-11`, parameter change `<= 6.31e-10`;
scaled projected gradient `<= 1.01e-8`; grid scan never found a lower chi2. All 93x2x2
per-galaxy fits also passed the same checks (max tighter chi2 change `9.1e-13`, max parameter
change `2.7e-9`, grid never lower).

## Limitations

- This is a kernel comparison on SPARC rotation curves with a fixed baryonic decomposition
  (`V_gas|V_gas| + Upsilon_d V_disk|V_disk| + Upsilon_b V_bul|V_bul|`), not a complete theory
  test; no gate word is moved.
- A few rows have signed gas oversubtracting the baryonic square speed; the frozen clamp
  `V_bar^2 = max(V_bar^2, 0)` is applied identically to both kernels.
- The 2 km/s error floor and `Q=1`, `Inc>=30 deg` cuts are frozen; robustness rows show the
  sign is stable, but absolute chi2 values remain sensitive to the SPARC error model.
- The per-galaxy `Upsilon_b` fits are prior-dominated for bulge-less galaxies; this affects
  absolute chi2, not the identical-prior Delta comparison.
- No shell/projection profile enters this BTFR comparison; only the two frozen kernels do.
