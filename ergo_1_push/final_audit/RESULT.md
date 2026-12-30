# ERGO1 wave-1 final audit — result

**Decision: COMMIT** (no scientific blocker). Target: current working tree of `ergo_1_push/`
(HEAD `69a46eb68d` plus uncommitted wave-1 work), not commit `e73f8b897f`. Frozen in
[FROZEN.md](FROZEN.md). All audit files are inside `ergo_1_push/final_audit/`; nothing else
was edited, nothing committed.

**One-line answer.** The certificate, the mutations, the premise DAG, and the wave-1 empirical
results all reproduce from the current tree on independent re-computation; no false claim or
stale count was found in the top-level documents. The remaining defects are terminology,
test-quality, historical-record, and commit-hygiene notes (F1–F7), none of which changes a
number or a verdict. The tree was being refreshed while this audit ran (core re-run at
15:30:01, empirical at 15:31:33); the statements below were re-checked against that final state.

## Severity-ranked findings

### F7 — MEDIUM — unrelated staged files would enter a plain commit
`git diff --cached --name-only` still lists seven `astra_63_push/framework_audit_2026_12_30/*`
files. After adding `ergo_1_push`, a bare `git commit` would include that unrelated lane and
make the ERGO1 message misstate its scope. Commit with an explicit pathspec
(`git commit -- ergo_1_push/...`) or unstage those seven files first. No content effect on ERGO1.

### F1 — LOW — "mean convergence" is a mean surface density, not a convergence
`FALSIFIERS.md:55-56`, `FIRST_PRINCIPLES.md:167`, `WAVE1_EMPIRICAL.md:89`, `NEXT_TARGETS.md:28`
and `lean/ShellLensing.lean:29-31` (docstring `:13`) define `M_encl(<R)/(pi R^2)`. That has
units mass/area; convergence `kappa = Sigma/Sigma_crit` is dimensionless and needs a
`1/Sigma_crit` factor that nowhere appears. The thin-shell normalisation itself is correct
(`FALSIFIERS.md:54`, `FIRST_PRINCIPLES.md:164`, `premises.json` P7,
`lean/ShellLensing.lean:22-23`, `verify.py:181`); the formula is printed, so no number is wrong.
Rename the quantity to mean surface density (or state `Sigma_crit = 1`) if a lensing referee is
expected to read it as convergence.

### F2 — LOW — N9's "normalization" check is algebraically tautological
`verify.py:192-198` compares `M*(1-s/r)` with `(M/r)*(r-s)` — the same expression — and its edge
limit is `M/r*r = M`. It never integrates the printed `shellSigma`, so it would pass for any
consistent closed form. The real content is proved in Lean (`integral_shellSigma`,
`lean/ShellLensing.lean:84-125`) and was independently integrated here (ratio
0.99999999999995). N8 (`verify.py:181-189`) does catch the old missing-`1/r_e` error. Either
make N9 a quadrature of the printed profile or stop calling it a normalization check.

### F3 — LOW — stale float64 literal in the known-answer table
`empirical_btfr/ergo1_btfr.py:369` still uses `11.916079783099615` for y=10 while
`FALSIFIERS.md:23` and `ERRATA.md:19` now carry the properly rounded `11.916079783099616`
(exact `6+sqrt(35) = 11.91607978309961604`). Recorded known-answer error is 3.55e-15; tolerance
is 1e-12, so no check fails. One-ulp consistency nit only.

### F5 — LOW — "GRH3B simulation-grid reference radii" is slightly loose
`README.md:112-114`, `FIRST_PRINCIPLES.md:263-267`, `WAVE1_EMPIRICAL.md:82-83`. The values
`48/44` and `155/141 kpc` are the outer grid radii `R` at which
`closure_2026_12_26/GRH3B_blind_second_program/grh3b_grade.out:4-5,17-18` reports its worst miss,
not an independently defined reference edge radius. Every occurrence calls them simulation-grid
values and explicitly "not measured edge detections", so this is wording, not a data overclaim.

### F6 — LOW — historical lane reports still state the pre-fix defects in the present tense
`empirical_edge/RESULT.md:1,47-52,67,114-115` says the projected profile "in the parent documents
is wrong" and asks the parent to fix `FALSIFIERS.md` F2; that fix is now in place (E-01).
`redteam_lean/REPORT.md:10-11,48,211-212` still says "33 captured theorems", "all 8 false twins",
and "Do not cite `ShellLensing` as proved." `README.md:106` now labels `redteam_*/` as "audits of
the first commit; corrections are in `ERRATA.md`", which largely resolves the redteam confusion;
the lane RESULT files themselves remain unmarked snapshots. A one-line superseded header would
finish it.

### F4 — INFO — empirical summary literal is now gated
During this audit `run_empirical.py` gained asserts on `claim_matches_exact_to_1e-15` and
`correct_integral_PASS` (`run_empirical.py:55-56`) before writing the summary, so the literal
`"arithmetic_verdict": "PASS"` at `run_empirical.py:69` is now backed by a hard gate. Earlier
this was ungated because `empirical_edge/e2_edge.py` records verdicts (`:100-118`) without
exiting non-zero; that gap is closed.

## What was verified from fresh artifacts

| item | result | basis |
|---|---|---|
| core `run_all.py` | **PASS** | `run/summary.json` 15:30:01; current `build.py` 15:25:50 |
| captured Lean theorems | **47** = 39 main + 2 ceiling + 6 shell | `run/lean_build.json`; all six source sha256 match |
| main false twins | **10**, each with its own compiler error; 10 error lines | `run/lean_mutate.out`, `mutants_without_errors: []` |
| extension mutants | 1/1 and 2/2 errors, PASS | `run/lean_ceiling_general_mutate.out`, `run/lean_shell_lensing_mutate.out` |
| numeric checks | **16/16**; `--mutate` **15/16**, only N3 | `run/verification.json`, `run/mutate_verification.json`, asserted at `run_all.py:38-41` |
| premise DAG | **30 nodes, acyclic**, 18 derived, 3 non-vacuity, all captured | independently re-sorted; matches `run/premise_audit.json` |
| SPARC sample | **93 galaxies / 2062 rows**, re-parsed independently | `final_audit/independent_checks.json` |
| chi2 at reported parameters | max abs diff **1.46e-11** | independent parser/formula |
| `Delta` canonical / alternative | **+4346.129751768 / +2340.413564461** | independent recompute and DE+NM reproduction |
| independent optimizer | no lower point; max improvement 2.9e-11 | Nelder–Mead from reported point; lane DE values match |
| edge arithmetic | PASS; ratio 12.49527665317139; four radii match | recomputed; shell integral 1.0000000 |
| edge evidence | **NOT TESTABLE** | `empirical_edge/results.json`, conditions 2,3,4 fail |
| `eps` shift at `g_N=a0` | +0.706 % (0.00705947) | `redteam_physics/results.json`; `NEXT_TARGETS.md:11-12` |
| freshness | core 15:30:01, empirical 15:31:33; both postdate their scripts/inputs; source hashes match | `run/summary.json`, `run/empirical_summary.json` |

## Claim audit (no overclaim found)

* **Selection is a normalization:** `README.md:30-31`, `FIRST_PRINCIPLES.md:115-120`,
  `PRIOR_ART.md:42-48`; `CeilingGeneral.lean` proves the natural ceiling `a0/b` for every `b`.
* **`eps=0`, `D0=0` truncation:** `FALSIFIERS.md:28-30`, `WAVE1_EMPIRICAL.md:65-70`,
  `FIRST_PRINCIPLES.md:210-216`, `NEXT_TARGETS.md:6-9,16-17`; the record's `eps=0.003` shift is
  quoted, not hidden.
* **No covariant claim:** `README.md:39-41`, `FIRST_PRINCIPLES.md:9-13`,
  `WAVE1_EMPIRICAL.md:68-70`, `NEXT_TARGETS.md:12-15`.
* **`kappa=1/2`, `5.41`, `L*` fitted:** `README.md:3-4`, `PRIOR_ART.md:14`,
  `FIRST_PRINCIPLES.md:58-69,207-218`.
* **GRH3B not data:** `WAVE1_EMPIRICAL.md:82-83`, `FIRST_PRINCIPLES.md:263-267`,
  `README.md:112-114`.
* **Thin-shell `1/r_e`:** corrected in every document and in `ShellLensing.lean`; no remaining
  normalisation error in the profile, enclosed mass, or radii.

## Bottom line

Commit. No result depends on an unreproducible number, no false statement was found in the
top-level package, and every core/empirical gate passes from the current tree. Address F7
(pathspec) when committing; F1–F6 are optional clean-up that does not change any verdict.

Termination: final adversarial gate; COMMIT; no gate word moves; footings never pooled.
