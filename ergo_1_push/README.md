# ergo_1_push — ERGO1 static certificate, red-team, and empirical waves 1–2

30 December 2026. New work is confined to this folder. No gate word moves; `kappa=1/2`,
`5.41`, and `L*` remain FITTED; canonical and alternative footings are never pooled.

## What is actually proved

The Lean development captures **47 theorems**: 39 in the main static/vacuum certificate and
8 in two extensions (natural ceiling and thin-shell lensing). The build also checks 13
deliberately false twin statements.

The conditional static chain is

```
one-parameter calm free-energy family
  + one-scale ceiling (a0 is the strict, approachable calm-pull ceiling)
  + total pull g = g_N + g_c
  => b = 1
  => g_N = g^2/(a0+g)
  => exact BTFR v^4 = GM a0 (1+g/a0)
  => exact threshold data g_N,edge = a0 D0^2/(1-D0),
     and, with explicit spherical bookkeeping, r_e^2 and M_shell/M_b .
```

Important qualifications:

* Every `b>0` has a unique non-negative **global** minimizer; the new
  `exists_unique_global_minimizer` proves uniqueness among all global minimizers, not only
  stationary points.
* Every `b` has natural ceiling `a0/b`. Thus `CalmCeiling a0 b <-> b=1` fixes a
  normalization inside the chosen family; it is not empirical evidence for the family.
* The `b=1` free energy, form-B law, BTFR, edge algebra, and vacuum-length material are
  prior work in this repository. See [PRIOR_ART.md](PRIOR_ART.md).
* P4 is equivalent to `kappa=1/2`, not an independent number. The SdS negative control is
  proved. Static, vacuum, and edge premise groups have non-vacuity witnesses.
* The thin-shell profile is standard geometry with a corrected `1/r_e` normalization.
  It is an extra model, not a consequence of P1–P4; earlier exact static work found no
  surface layer.
* This is not a covariant theory, a derivation of `D0`/`eps`, a non-spherical static
  solution, or a theory of cosmological perturbations. See
  [FIRST_PRINCIPLES.md](FIRST_PRINCIPLES.md) and [ERRATA.md](ERRATA.md).

## Empirical wave 1

Frozen before results in [EMPIRICAL_CHARTER.md](EMPIRICAL_CHARTER.md); full report in
[WAVE1_EMPIRICAL.md](WAVE1_EMPIRICAL.md).

* **BTFR:** form B is favoured over the a0-line on the frozen 93-galaxy/2062-row SPARC
  sample. `Delta = chi2_a0line - chi2_formB` is `+4346.13` canonical and `+2340.41`
  alternative; all robustness rows keep the sign. An independently written parser and a
  different optimizer reproduce both values.
* **Absolute-fit caveat:** primary chi²/dof is about 20, so this is a kernel comparison,
  not a good absolute fit or a confirmation of the full theory.
* **Edge/lensing:** exact arithmetic passes; local lensing products are `NOT TESTABLE`
  because they lack per-lens baryonic masses, break resolution/scaling, and a clean
  surroundings-controlled sample.

## Reproduce

Core certificate (from the repository root):

```
python3 -B ergo_1_push/run_all.py
```

This runs 16 symbolic/numeric checks, requires the `b=1.2` mutation to fail 15/16 with N3
as the sole failure, compiles all Lean modules and checks every captured axiom list, requires
at least one error inside every false twin's own source block, and audits the 30-node
premise DAG. Expected final line: `ERGO1 RUN ALL: PASS`.

Empirical reproduction (the primary SPARC fit takes several minutes):

```
python3 -B ergo_1_push/run_empirical.py
```

Expected final line: `ERGO1 EMPIRICAL REPRODUCTION: PASS`.

Wave-2 theory and synthetic checks (no graded SPARC outcome):

```
python3 -B ergo_1_push/wave2/run_theory.py
```

Expected final line: `ALL_OK True`. The graded full-record SPARC run is
`python3 -B ergo_1_push/wave2/empirical_fullrecord/fullrecord.py --run`; its independent
algebraic-kernel refit is
`python3 -B ergo_1_push/wave2/empirical_fullrecord/verify_fullrecord.py --run`, and the
independent NFW per-galaxy profile is
`python3 -B ergo_1_push/wave2/empirical_fullrecord/verify_nfw.py`. These are long runs and
are not part of the one-command theory check.

**Prerequisites.** The Lean build uses `fable_independent_2026/lean_2026` with
`leanprover/lean4:v4.34.0-rc2` and its local Mathlib cache (about 9 GB, gitignored). A bare
clone without that cache or a compatible Mathlib build is not sufficient. Python checks need
`sympy`; the empirical lanes need `numpy` and `scipy`.

## File map

| file | purpose |
|---|---|
| `FIRST_PRINCIPLES.md` | principles, derivations, scope, non-vacuity, record arithmetic |
| `FALSIFIERS.md` | exact predictions and kill conditions |
| `PRIOR_ART.md` | what existed and what is new |
| `ERRATA.md` | defects found by review and their corrections |
| `NEXT_TARGETS.md` | highest-leverage theorems and data needed next |
| `EMPIRICAL_CHARTER.md` | frozen wave-1 data treatment and decision rules |
| `WAVE1_EMPIRICAL.md` | empirical results, independent reproduction, limitations |
| `WAVE2_THEORY.md` | full-record branch law, non-spherical boundary, covariant obstruction |
| `wave2/` | wave-2 lane sources, frozen protocols, builds, and status board |
| `premises.json` | 30-node premise/evidence DAG with explicit bookkeeping |
| `lean/GravityFirstPrinciples.lean` | 39 captured main theorems |
| `lean/CeilingGeneral.lean` | natural ceiling `a0/b` for every `b` |
| `lean/ShellLensing.lean` | normalized shell projection, enclosed mass, and mean surface density |
| `lean/*MUTATE.lean` | false twins that must not compile |
| `lean/build.py` | fresh compiler, axiom/source audit, mutation audit |
| `verify.py` | 16 independent sympy/math checks and mutation mode |
| `audit_premises.py` | DAG and evidence audit |
| `run_all.py` | one-command core reproduction |
| `run_empirical.py` | one-command empirical reproduction |
| `run/summary.json` | core machine-readable result |
| `run/empirical_summary.json` | empirical machine-readable result |
| `redteam_*/` | independent Lean, physics, and reproduction audits of the first commit; corrections are in `ERRATA.md` |
| `final_audit/` | final adversarial gate and post-audit disposition |
| `empirical_btfr*/`, `empirical_edge/` | frozen scripts, results, and provenance |

## Arithmetic corrections retained

* At `D0=0.0741`, `(1-D0)/D0 = 12.49527665317139`; `12.4878` is not that sharp ratio and
  belongs to a profile-dependent total/floor calculation.
* Exact edge radii are `50.1107/45.5833 kpc` and `158.4641/144.1471 kpc`
  (canonical/alt), with differences `+4.40%/+3.60%` and `+2.23%/+2.23%` from GRH3B's
  outer-grid radii at its reported worst miss, not from observed edge detections.
* The projected shell profile is `M/(2 pi r_e sqrt(r_e^2-R^2))`, not the earlier
  dimensionally wrong expression missing `1/r_e`.

Termination: ERGO1; local commits only; no push; no external adoption.