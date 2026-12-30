# ERGO1 wave-1 errata and corrections

Corrections are made in new commits; the earlier versions remain in history. Each item was
found by an independent lane or by the parent while strengthening the certificate.

| id | defect in the first commit | correction |
|---|---|---|
| E-01 | Projected shell profile omitted `1/r_e`, giving units M/L and total mass `M r_e` | Corrected in `FALSIFIERS.md`, `FIRST_PRINCIPLES.md`, and `premises.json` to `M/(2 pi r_e sqrt(r_e^2-R^2))`; added `ShellLensing.lean`, profile check N8, and normalization check N9 |
| E-02 | Claimed Lean proved mutual independence of P1–P4 | Removed. No such theorem exists; P2 depends on P1's root, P3 is a reading, and P4 is equivalent to `kappa=1/2` |
| E-03 | Novelty was overstated | Added `PRIOR_ART.md`; the `b=1` chain, edge algebra, vacuum length, and `a0=cH/Z` are prior work |
| E-04 | Edge radius (13) was used but had no Lean theorem | Added `edge_radius_sq`, explicitly conditional on `M_b = r_e^2 g_N/G` |
| E-05 | `exists_unique_calm_minimizer` formally gave global minimization but uniqueness only among stationary points | Added `global_minimizer_eq_calmRoot` and `exists_unique_global_minimizer`, proving uniqueness among all non-negative global minimizers |
| E-06 | `calmRoot_zero` was not axiom-captured, so "33-theorem certificate" was loose | Added it and the new theorems to the capture list; the count is now generated from `lean_build.json` |
| E-07 | F2's shell ratio/projection was presented too much like an established prediction | Explicitly made the thin shell an additional model; recorded the earlier no-surface-layer result; local lensing evidence is `NOT TESTABLE` |
| E-08 | P1 was described as not containing the galaxy law | Qualified: every `b` has the deep-MOND `g_c^2 ~ a0 g_N` BTFR limit; only the interpolation is selected |
| E-09 | P2 was described as not containing `b` | Corrected: no numerical value is hard-coded, but `b` is an explicit parameter through P1's root |
| E-10 | `H^2=8 pi G rho/3` was written with `rho_Lambda` in a way that could be read as `H0` | Clarified same-density footing: `rho_crit` gives `H0`; `rho_Lambda` gives `H_Lambda`, not `H0` |
| E-11 | N8 was a central-density tautology and did not test the printed profile | Replaced with profile/two-path and central checks, plus enclosed-mass normalization N9 |
| E-12 | FALSIFIERS `y=10` form-B entry was the float64 truncation `11.916079783099615` | Corrected to the properly rounded `11.916079783099616`; the frozen solver's known-answer literal now carries the same digits |
| E-13 | `12.4878` was called simply the wrong ratio | Retained the arithmetic correction but added the missing context: it is a profile-dependent total/floor from earlier work, not the sharp ratio |
| E-14 | "One-command reproduction" did not state prerequisites | README now states the required Lean `v4.34.0-rc2` toolchain and the repository's 9 GB Mathlib cache; a bare clone is not sufficient |
| E-15 | The static principle could be read as the record's full static sector | Scope now says threshold-less, `eps=0`, spherical one-body truncation; the record's `D0`, `eps`, and non-spherical AQUAL sector are outside it |
| E-16 | Static and vacuum chains were separate implications with no shared-`a0` master theorem | Added `certified_static_vacuum_chain`, still conditional on every physical input |
| E-17 | A global non-zero mutation exit could hide a false twin that became provable | `build.py` now maps compiler errors to every false theorem's source block and requires each one to fail |
| E-18 | `48/44` and `155/141 kpc` were used as unexplained "record" radii | Identified them as GRH3B outer-grid radii at its reported worst miss, not observational edge detections; relabelled the comparison everywhere |
| E-19 | `run_all.py` accepted any non-zero numeric mutation exit | It now requires exactly 15/16 with N3 as the sole failed check |
| E-20 | The enclosed mass divided by `pi R^2` was called a convergence although it has units of surface density | Renamed the Lean object and theorem to `shellMeanSurfaceDensity[_formula]`; all current documents now require a separate `Sigma_crit` before calling it a convergence |
| E-21 | N9 compared two algebraically identical closed forms rather than testing the printed profile | N9 now applies composite Simpson quadrature to `Sigma(R) 2 pi R`; the independent integral agrees with the closed form to `6.7e-16` |
| E-22 | Historical lane reports still described already-fixed defects in the present tense | Added superseded-snapshot notices to `empirical_edge/RESULT.md` and `redteam_lean/REPORT.md`; their original findings remain intact as history |
| E-23 | The wave-1 static law was only the `D0=0`, `eps=0` outer branch, and the canonical footing omitted an explicit `sqrt(Omega_Lambda)` factor | W2-A certifies the full threshold/outer branch structure, the validity boundary `g_N >= 0.005690150124 a0`, the non-spherical curl obstruction, and `a0_canonical = sqrt(Omega_Lambda) c H0/Z`; see `WAVE2_THEORY.md` |
| E-24 | The covariant question was left as an unformalized boundary | W2-B proves the scoped HFA1-class cone and energy-curvature obstructions in Lean and shows the charge/mass match is inserted; no universal no-go is claimed |
| E-25 | The first W2-C optimizer stopped on relative function reduction while nuisance directions still moved, and the acceleration trend omitted `Upsilon_g` | The fit now follows tight reruns to a fixed point under the same frozen tolerances; the residual diagnostic includes the gas M/L; no model, cut, prior, or threshold changed |
| E-26 | The frozen W2-C verdict prose attached `FULL_PREFERRED` to negative `AIC(eps0)-AIC(full)` although AIC is lower-is-better, and the frozen AIC omitted the fit's log-determinant | Raw AIC values and deltas are unchanged; `recompute_verdicts.py` preserves the as-frozen labels, writes corrected labels, evaluates fragility, and adds likelihood AIC/BIC as a separate cross-check |

## Empirical corrections and verdicts

* The SPARC comparison is a **restricted kernel comparison**, not an absolute success.
  Form B is strongly favoured over the a0-line, but the primary chi-square per degree of
  freedom is about 20, so unmodelled baryonic/distance/inclination systematics remain large.
* The local edge/lensing products cannot test the conditional shell prediction:
  `NOT TESTABLE`, with the missing data product named in `empirical_edge/RESULT.md`.
* No correction in this file is a gate-word movement or an adoption.

Termination: errata; information only; footings never pooled.
