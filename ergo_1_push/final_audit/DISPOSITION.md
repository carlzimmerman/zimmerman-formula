# ERGO1 post-audit disposition

The independent final gate is `RESULT.md`: **COMMIT**, no scientific blocker. The parent then
closed the audit's low-severity presentation/test-quality items. This file records that
disposition; it does not replace or rewrite the independent report.

| finding | disposition |
|---|---|
| F1 — mean convergence had surface-density units | **Fixed.** Lean now defines `shellMeanSurfaceDensity` and proves `shellMeanSurfaceDensity_formula`. Current documents require a separate `Sigma_crit` before calling the quantity a convergence. |
| F2 — N9 compared equivalent closed forms | **Fixed.** N9 now integrates the printed `Sigma(R) 2 pi R` profile by composite Simpson quadrature. The independent numerical integral agrees with the closed form to `6.66e-16`; the edge limit is also checked. |
| F3 — stale `y=10` source literal | **Fixed in source text.** The frozen solver and `FALSIFIERS.md` now print the same digits. The two decimal spellings map to the same binary64 value, so this was never a numerical gate change. |
| F4 — summary literals | **Already gated.** `run_empirical.py` asserts the edge arithmetic fields before writing its PASS summary. |
| F5 — GRH3B radii wording | **Fixed.** Current documents call them outer-grid radii at the reported worst miss, not reference edge radii or observations. |
| F6 — historical reports in present tense | **Fixed.** Superseded-snapshot notices were added without deleting the original findings. |
| F7 — unrelated staged files | **Handled at commit.** The ERGO1 commit uses an explicit `ergo_1_push` pathspec; unrelated staged paths are not included. |

## Verification after cleanup

- `python3 -B ergo_1_push/run_all.py`: **PASS**.
  - 16/16 main checks; mutation 15/16 with N3 the sole failure.
  - 47 captured Lean theorems: 39 main + 2 ceiling + 6 shell.
  - All 13 false twins rejected; standard axioms only; no forbidden source tokens.
  - 30-node premise DAG, acyclic, 18 derived nodes, 3 nonvacuity witnesses.
- `python3 -B ergo_1_push/run_empirical.py`: **PASS**.
  - SPARC sample 93 galaxies / 2062 rows, footings separate.
  - Canonical `Delta = 4346.129751768094`; alternative
    `Delta = 2340.4135644611524`; both `FORM_B_FAVOURED`.
  - Independent optimizer deltas `4346.129751813831` and
    `2340.4135645242495`.
  - Edge arithmetic PASS; local lensing evidence **NOT TESTABLE**.
  - Runtime for this reproduction: 82.0 s BTFR, 1.2 s independent check,
    3.4 s edge lane.
- Independent `final_audit/independent_checks.py`: rerun after cleanup; sample,
  chi-square recomputation, stationary refits, edge arithmetic, shell integral,
  Lean hashes/counts, mutations, and premise acyclicity all pass.

The empirical meaning is unchanged: form B beats the a0-line in the frozen restricted
SPARC comparison, but the absolute chi-square is poor and the full record, covariant
completion, and edge/lensing sector are not empirically established. Information only;
no gate word moves; canonical and alternative footings are never pooled.
