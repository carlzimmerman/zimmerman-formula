# FROZEN — ERGO1 wave-1 final adversarial gate

30 December 2026. Audit of the **current working tree** of `ergo_1_push/`, not of commit
`e73f8b897f`. No file outside `ergo_1_push/final_audit/` is edited and nothing is committed.

## Mandate

Decide COMMIT or NO-COMMIT for ERGO1 wave 1. A defect blocks an honest commit if it is
(a) a false or unsupported scientific claim in the top-level package, (b) a reported number
that cannot be reproduced from the current code/data, (c) a test that does not test what it
claims, or (d) an artifact presented as fresh that the current script did not produce.
Cosmetic/historical lane records are noted but do not block.

## Frozen list of claims to test

Core (README, FIRST_PRINCIPLES, FALSIFIERS):
1. `run_all.py` -> 47 captured Lean theorems (39 main + 8 extensions), 39 + 2 + 6 = 47.
2. 10 main false twins, each with its own compiler error; 2 extension mutant files failing.
3. 16/16 numeric checks; `--mutate` gives 15/16.
4. 30-node acyclic premise DAG, 18 derived, 3 non-vacuity, every derived node's theorem captured.
5. No remaining thin-shell normalization error: profile `M/(2 pi r_e sqrt(r_e^2-R^2))`,
   enclosed `M(1-sqrt(r_e^2-R^2)/r_e)`, in docs, premises, Lean and verify.py.
6. No physical overclaim: selection is a normalization; `eps=0`, `D0=0` truncation stated;
   no covariant claim; `kappa=1/2` and `5.41` called fitted; GRH3B values called
   simulation-grid reference radii, not data.
7. `12.49527665317139`, radii 50.1107/45.5833 and 158.4641/144.1471 kpc; GRH3B differences
   +4.40/+3.60 and +2.23/+2.23 %.

Empirical (WAVE1_EMPIRICAL, EMPIRICAL_CHARTER, lane results):
8. SPARC primary sample 93 galaxies / 2062 rows; parser cuts Q=1, Inc>=30, >=5 rows.
9. chi2 at the reported parameters and `Delta = chi2_a0line - chi2_formB`:
   canonical 4346.129751768, alternative 2340.413564461.
10. Independent optimizer (DE + NM) reproduces both deltas.
11. E2 edge arithmetic and evidence verdict `NOT TESTABLE`.
12. Every reported result backed by an artifact produced by the current script versions.

## Frozen method

- Independent re-parse of the SPARC rotmod/MRT files (a separate implementation in
  `final_audit/independent_checks.py`, not importing the lanes), recompute chi2 at reported
  parameters, and locally re-optimize from the reported point to confirm a stationary minimum.
- Recompute all radii and the shell ratio from the frozen constants.
- Verify Lean source hashes against `run/lean_build.json`; count `theorem` vs `#print axioms`.
- Check `E1`/`E2` verdicts against their own `results.json` fields.
- Check mtimes and recorded build metadata for freshness of `run/summary.json`.
- Adversarial reading of every top-level claim for overreach, truncation, pooling, or a
  simulation presented as data.

Verdict vocabulary: `PASS`, `FAIL`, `NOTE` (non-blocking). Decision: one of COMMIT / NO-COMMIT.

Written before running the checks.
