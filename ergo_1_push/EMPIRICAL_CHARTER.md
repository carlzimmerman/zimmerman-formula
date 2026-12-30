# ERGO1 empirical wave 1 — frozen charter

Written before any wave-1 agent result. This charter is binding on every empirical lane in
this wave. Its purpose is to test the certificate, not to protect it.

## Common rules

1. **No post-hoc rescue.** `a0`, `D0`, the kernel, and the edge formula are frozen before the
   data are read. A different kernel or a retuned `D0` is a new model, not a repair.
2. **Same data, same nuisance treatment.** Competing kernels must be evaluated on identical
   rows, with the same baryonic decomposition, distances, inclinations, error model, and
   mass-to-light treatment. No comparing a fitted model to an unfitted rival.
3. **Footings stay separate.** Canonical (`a0=9.3603e-11`) and alternative
   (`a0=1.1312e-10`) are reported separately and never pooled.
4. **Verdicts are allowed to be negative.** Each executable check prints `PASS`, `FAIL`, or
   `UNDER-POWERED`, with measured value and threshold as separate fields. `UNDER-POWERED`
   is not evidence for the theory.
5. **No invented evidence.** If the local archive cannot test a prediction, the result is
   `NOT TESTABLE`; name the missing observable and stop. Do not substitute a simulation for a
   measurement.
6. **Provenance.** Record input paths, sizes, hashes where practical, row counts, cuts, and
   the exact command. Do not edit or overwrite any pre-existing data or result file.
7. **Independence.** Each lane writes only inside its own subdirectory of `ergo_1_push`.
   It does not read another wave-1 lane's results before writing its own verdict.
8. **Reproducibility.** Each lane supplies a script, a result JSON, and a short report.
   A claimed number without a runnable script is not a result.
9. **Scope.** A galaxy-law test is not a test of the vacuum-length law, and a static test is
   not a test of a covariant theory. No gate word is moved by any lane.

## E1 — exact BTFR kernel comparison on local SPARC data

**Primary question.** Does the exact form-B correction `v^4=GMa0(1+g/a0)` fit the same
rotation-curve rows better than the exact a0-line correction `v^4=GMa0(1+g_N/a0)`?

**Frozen data treatment.**

* Use the repository's local SPARC rotmod files or an existing documented cleaned derivative.
  Do not download replacements.
* Baryonic speed squared: `V_bar^2 = V_gas|V_gas| + Upsilon_d V_disk|V_disk| +
  Upsilon_b V_bul|V_bul|`.
* Primary sample: quality `Q=1`, inclination at least 30 degrees, at least five retained
  points per galaxy. Report the retained galaxy and point counts.
* For each model solve its own exact algebraic relation for `g` from `g_N`, then use
  `V_pred^2 = r g`. Do not use the weak-field approximation.
* Primary nuisance treatment: one global `Upsilon_d` and one global `Upsilon_b` per model,
  identical bounds for both models. `a0` is fixed separately on each footing.
* Primary error model: quoted `e_V` with a 2 km/s floor in quadrature. Report a no-floor
  variant as robustness, not as a replacement after seeing the result.
* Optimize with the same deterministic algorithm and convergence checks for both models.

**Frozen decision rule.** Compute `Delta = chi2_a0line - chi2_formB` on identical rows.

* `Delta > 9`: form B favoured;
* `Delta < -9`: a0-line favoured, an honest FAIL for the form-B kernel;
* otherwise: `NOT SEPARATED`.

This is a kernel comparison, not a claim that either model is a complete theory. Report the
best-fit mass-to-light ratios, total chi-square, degrees of freedom, and any boundary hits.
Robustness rows: no error floor; per-galaxy mass-to-light fits with the same priors for both
kernels; and a high-acceleration subset. A result that changes sign across these rows is
`FRAGILE`, not a win.

## E2 — exact edge arithmetic and available lensing evidence

**Frozen arithmetic test.** With `D0=0.0741`, `G=6.67430e-11`,
`M_sun=1.98847e30 kg`, `kpc=3.0856775814913673e19 m`, canonical
`a0=9.3603e-11`, and alternative `a0=1.1312e-10`, evaluate

```
r_e = sqrt(G M_b/a0 * (1-D0)/D0^2),   M_shell/M_b = (1-D0)/D0.
```

No parameter may be adjusted. Report the exact shell ratio and the four radii for
`M_b=1e10` and `1e11 M_sun`. Compare to the record's rounded `48/44` and `155/141 kpc`;
this is an arithmetic/known-answer check, not an empirical detection.

**Evidence test.** Inspect the local lensing products (including the WLS1/GWP16 lineage)
and decide whether they contain a calibrated observable that tests either the shell mass or
the projected thin-shell break. If they do, pre-register the exact statistic in the lane's
own `FROZEN.md` before computing it, use the same mass/observable convention as the source,
and report the measured value and uncertainty. If they do not, return `NOT TESTABLE` and
specify the required data product. Do not call a simulation a detection.

## Required wave outputs

Each lane writes:

* `FROZEN.md` (before its result),
* an executable script,
* `results.json`,
* `RESULT.md` with verdict, measured values, thresholds, limitations, and exact command.

The parent will independently rerun the decisive checks and will preserve negative or
under-powered outcomes.
