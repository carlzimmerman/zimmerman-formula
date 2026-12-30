# ERGO1 wave 1 — empirical evidence and independent checks

Frozen before results: `EMPIRICAL_CHARTER.md` (commit `36644270e1`). No network was used.
Canonical and alternative footings are reported separately and never pooled. Information
only; no gate word moves.

## Verdicts

| test | verdict | meaning |
|---|---|---|
| E1 exact BTFR kernel comparison | **PASS — form B favoured** | On identical SPARC rows and nuisance treatment, form B has lower chi-square than the a0-line on both footings and all frozen robustness rows |
| E1 independent reproduction | **PASS** | Direct recomputation matches the reported chi-square; a different global optimizer reproduces both parameters and `Delta` |
| E2 exact edge arithmetic | **PASS** | Ratio, radii, and algebraic identities recompute; this is not a detection |
| E2 local lensing evidence | **NOT TESTABLE** | Local products lack per-lens baryonic mass, break resolution/scaling, and a clean surroundings-controlled sample |

## E1 — exact BTFR on SPARC

Command:

```
python3 -B ergo_1_push/empirical_btfr/ergo1_btfr.py
python3 -B ergo_1_push/empirical_btfr_check/check_btfr.py
```

Data: 175 local SPARC rotmod files and `SPARC_Lelli2016c.mrt` under
`closure_2026_11_06/HC1_hot_fermion_all_gates/cache_crg/inputs/sparc/`. Primary sample:
93 galaxies, 2062 rows, `Q=1`, inclination at least 30 degrees, at least five rows per
galaxy, quoted `e_V` with a 2 km/s floor. Both kernels use the same rows, the same
`V_gas|V_gas| + Upsilon_d V_disk|V_disk| + Upsilon_b V_bul|V_bul|` decomposition, and the
same two global mass-to-light parameters with identical bounds.

| footing | model | chi² | dof | Upsilon_d | Upsilon_b |
|---|---|---:|---:|---:|---:|
| canonical | form B | 42577.5850 | 2060 | 0.529884 | 0.835186 |
| canonical | a0-line | 46923.7147 | 2060 | 0.646600 | 0.867720 |
| alternative | form B | 41571.1908 | 2060 | 0.473526 | 0.821936 |
| alternative | a0-line | 43911.6044 | 2060 | 0.586149 | 0.866299 |

`Delta = chi2_a0line - chi2_formB`:

| row | canonical Delta | alternative Delta |
|---|---:|---:|
| primary | +4346.1298 | +2340.4136 |
| no error floor | +16340.822 | +9486.451 |
| per-galaxy Upsilon, identical priors | +1978.155 | +875.891 |
| high-acceleration subset | +3300.242 | +2281.376 |

The frozen threshold was `Delta > 9` for form B, `Delta < -9` for the a0-line, and
`NOT SEPARATED` otherwise. All four rows favour form B; the sign is stable.

**Independent implementation.** `empirical_btfr_check/check_btfr.py` parses the tables
again, computes chi-square at the reported parameters, and refits with differential
evolution plus a Nelder–Mead polish rather than the first lane's 64-start L-BFGS-B:

| footing | direct-recompute Delta | independent-optimizer Delta |
|---|---:|---:|
| canonical | +4346.129751768 | +4346.129751814 |
| alternative | +2340.413564461 | +2340.413564524 |

Direct chi-square values agree with the first lane to better than `1e-9`; all four
optimizer runs converged to the same parameters and chi-square.

**What this does not show.** The absolute fit is poor: primary chi²/dof is about 20.7
(canonical form B) and 20.2 (alternative form B), with the a0-line worse. Distance,
inclination, gas, and stellar-population systematics are not modelled. Both kernels are
the `eps=0`, `D0=0` truncations; the record's `eps=0.003` term shifts `v^4` at
`g_N=a0` by `+0.705947%` (independently recomputed), and an active threshold changes the
edge regime. This is evidence for one kernel over another under a frozen restricted
pipeline, not evidence that the full theory, its covariant completion, or its lensing
sector is correct.

## E2 — edge arithmetic and the lensing boundary

Command:

```
python3 -B ergo_1_push/empirical_edge/e2_edge.py
```

The exact ratio is `9259/741 = 12.495276653171390013...`, and the four radii are
`50.1107/45.5833 kpc` at `1e10 M_sun` and `158.4641/144.1471 kpc` at `1e11 M_sun`
(canonical/alt). The radius scaling is exactly `sqrt(10)`. The `48/44` and `155/141 kpc`
comparison values are GRH3B outer-grid radii at its reported worst miss, not measured edge
detections.
The old `12.4878` value is not this sharp ratio; it belongs to a profile-dependent
total/floor calculation.

The corrected profile is now checked against two path-length factors and normalized to
unit mass; `ShellLensing.lean` proves the profile, the enclosed projected mass, and the
mean surface density `M_shell(1-sqrt(r_e^2-R^2)/r_e)/(pi R^2)`; a convergence
requires the additional factor `1/Sigma_crit`. These are geometry identities, not detections.

The lensing test is **NOT TESTABLE** with the local products. The lane found:

* no per-lens baryonic mass `M_b = M_star + M_gas` in the WLS1 product;
* 99.4% of the conditional break weight spread over four broad radial rings, with the
  exact radii falling in rings whose resolution cannot test the `sqrt(M_b)` scaling;
* neighbour contamination, which the frozen falsifier excludes as a clean test;
* GWP16 files are simulation forecasts, not measurements.

Required data: calibrated excess-surface-density profiles in at least two measured
`M_b` bins, with gas masses, surroundings control, and radial bins fine enough to
resolve `r_e` over roughly 20–250 kpc.

## Wave-1 bottom line

The static form-B kernel passes the frozen head-to-head comparison against the a0-line
on this SPARC pipeline, and an independent implementation reproduces it. The shell/edge
claim has no local empirical test. Neither result establishes a covariant theory, and
the earlier no-surface-layer result means the literal thin shell must remain an extra
conditional model.

Termination: wave 1; information only; footings never pooled; no gate movement.
