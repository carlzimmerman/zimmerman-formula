# FROZEN — W2-C full-record SPARC protocol (ERGO1 wave 2, lane `empirical_fullrecord`)

Written before any rotation-curve outcome is read or fitted. Binding on this lane.
Nothing in `ergo_1_push/wave2/empirical_fullrecord/` other than `FROZEN.md`, the code and
the non-graded test artefacts is written until the parent commits this file.

**Parent addendum before freeze (theory only; no SPARC outcome read).** W2-A proves that
the pointwise algebraic field is not the exact static AQUAL field for a non-spherical source:
an exact divergence-free vortex satisfies `mu g = g_N` but has nonzero curl, so it is not
`g = -grad Phi`. Accordingly, every phrase "full static law" in this protocol means the
record's **algebraic RAR prescription** with its full `D0`/`eps` branch structure. It does
not mean the exact static disc equation, and this lane cannot confirm the field theory. The
primary result is a rotation-curve kernel/RAR comparison with absolute-fit diagnostics.
This addendum does not change any cut, parameter, model, or decision rule below.

Termination line for every result file:
`Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.`

---

## 0. Question

Does the record's **full** static law — the `D0`/`eps` relation, not its outer-branch
truncation — fit the SPARC rotation curves better than its own `eps=0, D0=0` truncation,
than the published `a0`-line, than standard MOND, and than a baryon-only acceleration
baseline and a per-galaxy NFW (LCDM) baseline, on identical rows with identical nuisances?

It is a **relative** test of one interpolation kernel against its rivals, plus an
**absolute** adequacy report. A relative preference is not confirmation of the record, of a
covariant completion, or of any gate word. Both footings are fitted and reported separately
and are never pooled.

## 1. Premises

From `closure_2026_12_24/FTC2_the_whole_theory/THE_WHOLE_THEORY.md`:

```
D = g_c/a0,   g = a0 E(D),   g = g_N + g_c
E = 0                                   for D below D0
max(D0, E/(1+E)) + eps E = D            above it
D0 = 0.0741 H(z)/H0,   eps = 0.003
```

- `D0 = 0.0741` primary. The catalogue galaxies are local, so `H(z)/H0 = 1` to better
  than `1e-4`; `z` is not used. Two sensitivity bands `D0 = 0.05, 0.11` are reported.
- `eps = 0.003` primary. Sensitivity band `eps = 0.006`; `eps = 0` is the truncation row.
- `a0` canonical `9.3603e-11`, alternative `1.1312e-10` m/s^2. `kappa`, `5.41` and `L*` are
  FITTED quantities of the record and do not appear here.
- The action is the preferred-frame constraint push. Nothing here is Lorentz covariant.
- The record's own statement for a general body is the AQUAL-type PDE
  `div[mu(g/a0) g] = -4 pi G rho_ordinary`, `mu(x) = x/(1+x) - eps`. **This lane does not
  solve that PDE.** The pointwise algebraic inversion used below is the record's
  rotation-curve prescription (the RAR form); the separation between the spherical one-body
  reduction and the non-spherical disc equation is W2-A's, and if W2-A reports the spherical
  law as the disc equation, or reports that the algebraic prescription is invalid outside
  the domain stated in §2, that finding overrides this lane's interpretation and the primary
  table is read as a kernel comparison on the RAR relation only.

## 2. The full relation, and the calm-validity rule (frozen)

`E` and `D` are eliminated exactly; no weak-field expansion is used anywhere.

Let `u = g_N/a0` and `x = g/a0` (so `g = a0 x`, `g_c = a0 (x-u)`).

```
E0    = D0/(1-D0) = 0.080030240847        (where E/(1+E) falls to D0)
u_min = (1-eps) E0 - D0 = 5.690150124203e-03
```

The exact inverse of the record relation is the **three-branch** map

| branch | condition | `x = g/a0` | `D = g_c/a0` | physical |
|---|---|---|---|---|
| ZERO | `u < 0` (only after the `V_bar^2 <= 0` clamp) | `0` | `-u` | no static support |
| THRESHOLD | `0 <= u < u_min` | `(u + D0)/(1-eps)` | `D0 + eps x` | the record's "at `D0` any `E` from 0 to the value just above it" |
| OUTER | `u >= u_min` | positive root of `x^2 (1-eps) - x (eps+u) - u = 0` | `x/(1+x) + eps x` | the usual branch, `g_N = g^2/(a0+g) - eps g` |

Exactness checks that must hold on the frozen grid and are enforced by the selftest:

- the OUTER branch is a root of `x^2(1-eps) - x(eps+u) - u = 0` to `4e-16` relative;
- the branches join continuously at `u_min` (`|x(u_min) - E0| = 4e-17`);
- `eps = 0, D0 = 0` reproduces the wave-1 form-B branch `x = (u + sqrt(u^2+4u))/2`
  **exactly** (max relative difference `0.0`);
- on the OUTER branch `dx/du = 1/[x(2+x)/(1+x)^2 - eps] > 0` everywhere, i.e. the branch is
  invertible only where it is used. Below `u_min` the quadratic still has a positive root,
  but it gives `D < D0` and is therefore **not a solution of the record's relation**.

**Calm-validity rule (CVR), binding:**

1. No row is ever evaluated with the OUTER formula unless `u >= u_min`. Every row carries a
   branch label, and the run asserts the label against the independent branch condition.
2. Rows with `0 <= u < u_min` use the THRESHOLD branch, including the `eps` term
   (`D = D0 + eps x`). They are not dropped and not approximated.
3. The run reports, per footing and per model, the branch census (`ZERO/THRESHOLD/OUTER/
   VIOLATION`), the number of galaxies containing THRESHOLD rows, and `u_min`, `g_N,min`,
   `g_min`. Verdict `THRESHOLD_DOMINATED` is returned if more than half the rows sit on the
   THRESHOLD branch; the primary numbers are then still reported, with that label attached.
4. A `outer_only` mutation (`MUT-OUTER`) applies the OUTER quadratic everywhere. Its
   `VIOLATION` count (rows with `D < D0`) is reported, and so is `chi2(full) - chi2(MUT-OUTER)`.
   If that difference is below 1 the verdict `CALM_RULE_IMMATERIAL` is returned for this
   sample; if it is large the mutation is a failed pipeline, not a second model, and is never
   quoted as the theory's fit.

Consequences of the full relation that the lane states explicitly, because they are not
choices:

- the record law has a **floor**: as `u -> 0`, `x -> D0/(1-eps) = 0.074322968907`, i.e.
  `g >= 7.491e-12` (canonical) / `9.053e-12` (alternative) m s^-2. The deep-MOND limit
  `g = sqrt(a0 g_N)` is **never reached** by the full relation; the THRESHOLD branch replaces
  it.
- the `eps` term lifts `x` above the `eps=0` truncation by `+0.30%` at `u >= 10`, `+0.35%`
  at `u = 1`, `+0.64%` at `u = 0.1` and up to `+2.1%` at `u = 0.006` (relative to form B).
  This is the entire physical content of the difference between `full` and `eps0` on the
  OUTER branch; `D0` acts **only** through the validity boundary. `full` and `eps0` therefore
  agree on identical rows except through `eps` and the threshold window.
- the point-mass edge radius `r_e = sqrt(G M_b/a0 (1-D0)/D0^2)` is reported per galaxy as a
  diagnostic (fraction of rows beyond it). Rows are **not** cut on it: the algebraic branch
  keeps `D >= D0` by construction.

## 3. Data, samples and parser checks

Local files only, no network, nothing outside this directory modified:

- rotation curves `closure_2026_11_06/HC1_hot_fermion_all_gates/cache_crg/inputs/sparc/rotmod/*_rotmod.dat` (175 files);
- catalogue `…/sparc/SPARC_Lelli2016c.mrt`.

Row parsing: `R, Vobs, errV, Vgas, Vdisk, Vbul, SBdisk, SBbul`; a row is retained iff all six
of the first six are finite, `R > 0`, `errV > 0` (identical for every model and every row of
the protocol). Metadata: 19 whitespace tokens, token 17 is `Q`, token 5 `Inc`; the
fixed-width byte header of the file is offset and is **not** used. Rows are selected by
content, not by leading whitespace.

Three frozen samples and their required counts (asserted, not assumed):

| tag | cut | required |
|---|---|---|
| `baseline` (primary) | `Q != 3`, `Inc >= 30`, **no** minimum-point cut | **153 galaxies / 3168 rows** |
| `q1` (wave-1 comparability row) | `Q == 1`, `Inc >= 30` | **93 galaxies / 2062 rows** |
| `min5` (robustness) | `Q != 3`, `Inc >= 30`, `>= 5` points | 149 galaxies / 3152 rows |

The run aborts unless the counts are exactly 153/3168 and 93/2062. A **second parser**
(`verify_fullrecord.py`) re-reads both files with a manual line loop and asserts identical
galaxy names, identical row values and identical metadata to `1e-12` on all 3168 rows.
Hashes of the metadata table and of all 175 rotmod files are recorded in `results.json`.

The 93-galaxy `q1` sample is the wave-1 E1 row, kept as a **comparability** row (its
wave-1 chi^2 values used a different, global-M/L-only nuisance treatment and are not
re-fitted against this lane's numbers; only the sample and the kernel sign are comparable).

## 4. Baryons, distances, inclinations, gas, noise

`V_bar^2 = V_gas|V_gas| + Ups_d V_disk|V_disk| + Ups_b V_bul|V_bul|` (km^2/s^2), clamped to
`>= 0` (a clamped row gets `g_N = 0` and `V_pred = 0`).

Distance scaling `d = D/D_cat` and inclination `i` enter exactly as the reference recipe:

```
R' = d R ;  V_bar'^2 = d V_bar^2 ;  g_N = V_bar'^2 / R'   (so g_N is d-independent)
g    = kernel(g_N) ;  V_pred^2 = R' g ;  V_pred -> V_pred * sin i / sin i0
```

so `V_pred = 10^(t/2) sin(i)/sin(i0) * B(R, V_bar)`, `t = log10 d`. This identity is what
makes the independent profiled likelihood in `verify_fullrecord.py` exact.

Nuisances, identical for every model on the same rows:

- **distance** `t_g = log10(D/D_cat)` per galaxy, prior `N(0, log10(1+eD/D)^2)`,
  bounds `+-5 sigma`. (Galaxies with `eD = 0` get `sigma_t = 1e-6`, i.e. effectively fixed.)
- **inclination** `i_g` per galaxy, prior `N(Inc_cat, eInc^2)` truncated to `[5, 90]` deg.
- **stellar M/L**: one global `Ups_d` and one global `Ups_b` for the whole sample, with
  `log10 Ups_d ~ N(log10 0.5, 0.1)` and `log10 Ups_b ~ N(log10 0.7, 0.1)`
  (the reference recipe's priors), bounds `[0.01, 5]` for both. A `ml_flat_prior` robustness row
  restores wave-1's flat bounds with no prior.
- **gas**: one global `Ups_g` with `log10 Ups_g ~ N(0, 0.04)`.
- **noise (primary)**: one global floor in quadrature,
  `sigma_i^2 = errV_i^2 + s^2`, `log10 s` flat on `[log10 0.1, log10 100]` (s in km/s), and
  the Gaussian normalisation `sum ln sigma_i^2` **included** in the objective (without it
  `chi^2` alone drives `s` to its upper bound). Rows: `s = 2 km/s` fixed (the wave-1 floor)
  and `s = 0` (no floor). The correlated-noise variant of the reference recipe is **not**
  run: 153 galaxies x per-galaxy 2-parameter profiles already exhaust the runtime budget,
  and a correlated kernel would need `(A, ell)` in every likelihood evaluation. It is
  declared NOT RUN rather than dropped silently.

## 5. Models on identical rows

| id | kernel | parameters |
|---|---|---|
| `full` | record, `D0 = 0.0741`, `eps = 0.003`, three branches | `Ups_d, Ups_b, Ups_g, s` + `t_g, i_g` |
| `eps0` | record truncated `D0 = 0, eps = 0` (wave-1 form B = simple `mu`) | same |
| `a0line` | `g^2 = g_N (a0 + g_N)` | same |
| `mond_nu` | `g = nu(g_N/a0) g_N`, `nu(y) = 1/(1 - exp(-sqrt y))` (McGaugh) | same |
| `newton` | `g = g_N` — acceleration baseline, no dark component | same |
| `nfw` | baryons + one NFW halo per galaxy | + `log10 V200_g`, `log10 c_g` |

NFW conventions: `r200 = V200/(10 H0)`, `H0 = 67.4 km/s/Mpc`,
`V_NFW^2 = V200^2 (c/y) f(y)/f(c)` with `f(y) = ln(1+y) - y/(1+y)`, `y = c r/r200`, so that
`V^2 = G M(<r)/r` (verified to `8e-16`). Priors `log10 V200 ~ N(1.9, 0.4)`,
`log10 c ~ N(log10 c_mean(M200), 0.11)` with the Dutton & Macciò (2014) z=0 mean
`log10 c = 0.905 - 0.101 log10(M200/(1e12 h^-1 Msun))`, `h = 0.674`,
`log10 M200 = 3 log10 V200 - 3.4622` (Msun). Baryonic term keeps the same `d`-scaling.
This is a *feasible* LCDM baseline with a concentration prior, not a search over halo
profiles.

Mutations (diagnostic only, never quoted as the theory's fit): `outer_only` (OUTER quadratic
everywhere), `eps_only` (`D0 = 0, eps = 0.003`), `D0_only` (`D0 = 0.0741, eps = 0`).

Both footings run every model; footings are never pooled.

## 6. Likelihood, fitting, convergence

Objective per model: `-2 ln posterior = sum_rows (Vobs - V_pred)^2/sigma^2 + sum ln sigma^2
+ sum_nuisance (pull)^2`; priors enter as squared pulls. `chi2_data` (rows only),
`chi2_prior`, `chi2_total`, `dof = N_rows - n_parameters` (all free parameters counted;
`dof_total = N_residuals - n_parameters`), `chi2_data/dof`, `AIC = chi2_total + 2p`,
`BIC = chi2_total + p ln N_rows` are all reported — an absolute fit report, not only a
`Delta chi2`.

Primary optimizer: `scipy.optimize.minimize(method='L-BFGS-B')` on the full
`-2 ln posterior` with the **analytic** gradient, deterministic 32-start grid over
`(log10 Ups_d, log10 Ups_b, log10 s)` at `Ups_d in {0.3,0.5,0.7,1.0}`,
`Ups_b in {0.4,0.7,1.0,1.5}`, `s in {2,10} km/s`, nuisances started at the catalogue values.
Frozen convergence checks (any failure aborts the row):

1. optimizer reports success;
2. tighter rerun from the best point: `|Delta(-2 ln p)| < 1e-8` and `max |Delta p| < 1e-6`;
3. diagonal-scaled projected gradient `max_i |g_i| / sqrt(H_ii) < 1e-3` at the optimum
   (i.e. the solution is within `1e-3` of a stationary point in its own posterior width;
   `H_ii` by central differences of the analytic gradient; active bounds projected out;
   pinned parameters — fixed `s` — excluded);
4. a coarse 9x9x3 grid over the three global `log10` parameters applied to the converged
   solution must not lower the objective by more than `1e-6`.

Independent implementation (`verify_fullrecord.py`): a second parser, an independent
inversion of the record relation by vectorised bisection on the monotone branch, and an
independent optimizer that **profiles** the per-galaxy nuisances exactly — the prediction
depends on `(t_g, i_g)` only through the scalar `10^q = sqrt(d) sin i / sin i0`, so the data
term is exactly quadratic in `10^q` and the nuisance priors are pre-profiled on a
401-point `q` grid — and then runs `differential_evolution` + `Nelder-Mead` over the four
global parameters. It must reproduce `chi2_data` at the reported optimum to `<1e-3`
relative and the parameters to `<0.02` dex.

## 7. Absolute-fit diagnostics (all models, both footings)

`chi2_data/dof`, `chi2_total/dof_total`, AIC, BIC; residual mean, sd, RMS, weighted mean/sd,
median and maximum `|residual|`, fraction of rows beyond 3 and 5 sigma; per-galaxy reduced
`chi^2` (median, maximum, worst galaxy, count above 2); OLS slopes and standard errors of
the weighted residual against `log10 R` and `log10(g_bar/a0)`; fraction of galaxies with a
positive residual bias above 0.6; `chi^2` per row in four acceleration bins
(`g_bar/a0 < 0.03`, `0.03–0.32`, `0.32–1`, `>1`); nuisance pulls
(`mean` and `RMS` of `(t_g - 0)/sigma_t` and `(i_g - i0)/eInc`). Reported for every row of
the primary table and for the `q1` comparability row.

## 8. Frozen decision rules

Per footing, never pooled:

- **`full` vs `eps0`**: `Delta AIC = AIC(eps0) - AIC(full)`.
  `Delta AIC < -9` -> `FULL_PREFERRED`; `> +9` -> `EPS0_PREFERRED`; otherwise
  `NOT_SEPARATED`. The same comparison is given for `Delta chi2_data`, `Delta chi2_total`,
  `Delta BIC`, and for `a0line`, `mond_nu`, `newton`, `nfw`.
- **absolute adequacy**: `ADEQUATE` if *every* primary model has `chi2_data/dof <= 1.5`,
  else `POOR_ABSOLUTE_FIT`. The lane expects `POOR_ABSOLUTE_FIT` and will report it as the
  headline limitation.
- **calm validity**: `THRESHOLD_DOMINATED` if more than half the rows are on the THRESHOLD
  branch, else `MOSTLY_OUTER_BRANCH`.
- **mutation audit**: `CALM_RULE_MATTERS` if `|chi2_data(full) - chi2_data(outer_only)| >= 1`,
  else `CALM_RULE_IMMATERIAL`.
- **fragility**: if the sign of `chi2_data(eps0) - chi2_data(full)` differs between the
  primary row and any noise/threshold/eps sensitivity row, the outcome is `FRAGILE`, not a
  win.

No rule in this section is a gate word: `PREFERRED`, `SEPARATED`, `ADEQUATE` are statements
about this pipeline on this sample.

## 9. Pre-registered robustness rows (same rows and nuisances unless stated)

1. `no_floor` (`s = 0`), `floor_2kms` (`s = 2`), `ml_flat` (flat M/L bounds, no prior) for
   `full`, `eps0`, `mond_nu`.
2. `q1` sample (93/2062) for every primary model — the wave-1 comparability row.
3. `min5` sample (149/3152) for `full`, `eps0`.
4. **ARM-B** restricted calm domain: rows with `u < u_min` removed for every model, for every
   galaxy retaining at least 2 such rows; `full, eps0, a0line, mond_nu, newton` refitted.
   Diagnostic only; never the primary.
5. `D0 = 0.05` and `D0 = 0.11`; `eps = 0.0` and `eps = 0.006` for `full`.
6. The three mutation kernels (`eps_only`, `D0_only`, `outer_only`) are fitted on the
   baseline sample and reported, with their branch censuses, in a separate block.

## 10. Kill conditions (the run is not allowed to be reported if any fails)

- applying the OUTER branch at `u < u_min` without labelling (the `outer_only` mutation is
  the only place it appears, and it is labelled);
- tuning any constant, prior, cut or threshold on the outcome;
- omitting `chi2_data/dof` or the residual structure from the report;
- pooling the two footings;
- reporting a relative preference as confirmation of the record, of a covariant completion,
  or moving a gate word;
- a parser-count mismatch (153/3168, 93/2062) — the run aborts before fitting.

## 11. Expected failure modes (stated before the run)

1. `chi2_data/dof` large (order 5-20) for every model: the error model and the spherical/
   RAR approximation, not the kernel, dominate. Then the relative comparison is the only
   content and the absolute verdict is `POOR_ABSOLUTE_FIT`.
2. `full` and `eps0` nearly degenerate: they differ only by `eps` (`0.3–2%` in `x`) and by
   the narrow THRESHOLD window. `|Delta AIC| < 9` (`NOT_SEPARATED`) is a likely and
   acceptable outcome; the `eps` band `0`–`0.006` is reported so the size of that
   degeneracy is visible.
3. The THRESHOLD branch affects a minority of rows (the low-acceleration outskirts); if it
   affects many, the record law is being tested mostly on the branch whose static status is
   W2-A's to settle, and the label `THRESHOLD_DOMINATED` must be reported.
4. The NFW baseline will have a lower `chi2_total` per row at the cost of 2 parameters per
   galaxy; AIC/BIC are the honest comparison and both are reported.
5. Inclination and distance are partly degenerate per galaxy (both rescale `V_pred`), so
   `sigma(i_g)` will be prior-dominated for many galaxies; the nuisance pulls are reported.

## 12. Outputs and commands

In `ergo_1_push/wave2/empirical_fullrecord/` only:

- `FROZEN.md` (this file), `fullrecord.py`, `verify_fullrecord.py`, `test_protocol.py`;
- `selftest.json`, `parser_checks.json`, `dryrun.json` — non-graded test artefacts;
- after the freeze is committed: `results.json`, `RESULT.md`.

```
python3 -B ergo_1_push/wave2/empirical_fullrecord/test_protocol.py        # non-graded: 46/46
python3 -B ergo_1_push/wave2/empirical_fullrecord/fullrecord.py --counts  # parser check only
python3 -B ergo_1_push/wave2/empirical_fullrecord/fullrecord.py --run     # GRADED, after commit
python3 -B ergo_1_push/wave2/empirical_fullrecord/verify_fullrecord.py --run   # independent refit
```

Only `test_protocol.py` (`--counts`, `--selftest`, `--dryrun`) was executed before this
freeze. `--run` was not executed; no SPARC outcome has been read or fitted. Expected graded
runtime is 20-40 minutes on one core.
