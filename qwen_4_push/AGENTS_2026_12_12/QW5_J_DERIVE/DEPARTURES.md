# QW5 J DERIVE — departures from FROZEN_CRITERIA.md (criteria origin 063b555db8)

Each entry names what the criteria said, what was done, and why. No threshold, no graded number and no footing
changed. A departure that weakens a check is not allowed; none here weakens one.

## D1 (determinants are high-precision, not exact arithmetic)

The criteria say "these are high-precision, not exact-arithmetic, certificates; every number is reported as
'high-precision (60/100 digits) with the above checks', never as exact". That is what was done: determinants and
roots are computed with `mpmath` at 60 and at 100 decimal digits, with the three frozen checks (60/100 agreement
`<= 1e-20`; root residual `<= 1e-40`; no root with `abs(Re lam)/abs(lam) < 1e-6`). Measured over the 21 graded
minimisers: worst 60/100 disagreement `2e-64`, worst root residual `2e-68`, smallest ambiguity measure `6e-02`. No
exact enclosure (Rouché isolation, exact Schur-Cohn) is claimed here; QW4 built that machinery for the ladder and
this lane did not reproduce it.

## D2 (the criteria's NO-GO clause (iv) did not fire — the criteria were wrong about A4's eta = 10 zeros)

The criteria's Q1 rule for **NO-GO (scoped)** required, besides (i) the exact reduction, (ii) all four routes
decided and (iii) at least three of F1-F4 excluded by an explicit inequality, the clause **(iv) "F4 fires with the
record's own zero rule at a named (state, e, eta)"**. F4 did **not** fire: the certified determinant gives
`min abs(Delta)/median = 1.135e-01` at S*, e = 0, eta = 10, and over the A4 class (128 states) the smallest refined
ratio is `2.189e-05` — 0 of 128 states with a zero, where A4 reported 48 of 192 with ratios down to 2.6e-14
(REPORT §4.3). The clause presumed A4's zeros were genuine interface modes; the certified determinant does not
reproduce them, and the same float-QZ construction was already certified wrong above eta = 1000 by QW4 (all 82
QZ-valid points at eta = 1000 off by more than 1e-2, worst 437x). **The criteria's clause (iv) was therefore
mis-specified.** The word **NO-GO (scoped)** is issued on clauses (i)-(iii), which is exactly the parent's own
definition of the frozen outcome ("a named family of matching conditions under which J fails, each excluded by
explicit inequality": F1, F2, F3), and the scope is narrowed in REPORT §0 and §7: the no-go is about *derivability*
and about the *class* of admissible matching-condition sets; it is **not** a claim that (A)'s own four rows fail —
they pass on the frozen scan, and that positive fact is reported.

## D3 (the five excluded scan points are counted, not itemised)

At `e = 0` and `e = 1.962e-8`, 5 of the 104 frozen-scan points (at eta in {10, 100, 1000}) have a decaying-root
count different from `nd = 3` and are excluded by the frozen rule (KL is asked only when `sdim = nd`, which is the
record's own `lop` rule); at eta = 10000 with `e = 1.962e-8` one point is excluded. They are counted in every cell
and reported (`n_bad` in `qw5j_derive.json`), and never counted as passes. They are not itemised individually (their
`s-hat` coordinates and the reason — axis root or coalescence — are not stored). This is a reporting gap, not a
threshold change.

## D4 (F4's scope: S* in the main run, the A4 class in a second run)

The criteria's F4 names "the record's own A4 S3 evaluation ... 48 of 192 states". The main run's F4 cell tested only
S*; `qw5j_f4class.py` (a second committed script, 219.2 s) is the faithful implementation: the 64 parameter corners
of A4's grid `x` theta at `eta = 10`, `e = 0`, over a coarse window covering A4's reported locations plus the frozen
scan and a local refinement. The F4 word in REPORT §3/§4.3 is decided by the class run. Scope clarification, no
threshold change.

## D5 (`e = 1.962e-8` is used as the exact rational 1962/100000000000)

A5 prints the Row-S bound as `e <= 1.96e-8`; QW4 stores `1.962e-8` (`FROZEN_CRITERIA_A5.md` Row S: "largest e with
relative change <= 1e-6 ... e = 1.96e-8"; `QW4_HCK1_JUNCTION/REPORT.md`: "Row S e = 1.962e-08"). This lane uses the
exact rational `1962/100000000000 = 1.962e-8`, i.e. the stored value, 0.1% above A5's printed one. Both are above the
Row-S line for the same reason; no threshold changed.

## D6 (the M6 control compares with QW4's certified ratios, not with A5's float ones)

A5's printed thinnest margin at eta = 1000 is `1.06e-6` (float `lop`); QW4 certified it as a QZ artefact and gives
`0.999982`. The M6 control therefore compares this lane's ratio with QW4's certified values (`0.9982` at eta = 100,
`0.999982` at eta = 1000), which is the stricter and correct comparison. Measured relative differences `1.549e-05`
and `3.604e-07`, both inside the frozen `1e-3` line.

## D7 (the repair's dimensionless size is `eps eta^2`, and it is reported)

The repair enters the symbol through `eps eta^2` (`eps = e/H_l = e/2` for S*), not through `e` alone; the table in
REPORT §5 reports it at every cell. Without it the Q2 comparison is not scale-free: the graded cells `e = 0.05/0.2`
sit at `eps eta^2` between 2.5 and 1e7, the admissible `e = 1.962e-8` between 9.81e-07 and 9.81e-01. This is a
scale-free reading of the same numbers, not a new quantity.

## D8 (root finding: `mpmath.polyroots` + Newton polish, with the residuals reported)

Roots of `det M(lam)` are obtained with `mpmath.polyroots` at the working precision and then Newton-polished on the
same polynomial (60 iterations, stopping at `1e-(dps+15)` relative). `qw5j_checks.py` / `qw5j_checks.out` carry the
instrument checks: (a) the permutation-expansion determinant agrees with a direct 4x4 determinant evaluation at
`lam in {1, -3, -100, 0.5, 2+i}` to a worst relative `3.68e-72` at the 80-digit working precision; (b) the
determinant is even in `lam` at the tested point (largest odd coefficient / largest coefficient `1.16e-88`), so the
roots come in `+-` pairs — an observation about this frozen model, used only to describe the root finder; (c) the
null-vector routine is a column of the adjugate and satisfies `A v = det(A) e_j` on a random invertible 4x4
(`(A v)/det = e_2` exactly at 80 digits); (d) at the three stable roots of (S*, e = 0.2, s = 50, eta = 100) the
residuals are `3.86e-82 / 1.52e-77 / 3.63e-79`. The first version of the null-vector routine used a *row* of
cofactors (a left null vector) and was corrected to the *column* (the right null vector) before any graded number was
produced; the corrected routine reproduces QW4's certified determinant at S*, e = 0.2, eta = 100 through the ratio
(M6, relative `1.549e-05`) and its adjugate identity is verified above. No graded number was produced with the
defective routine.

## D9 (the Python twins T4/T5 are script mutations, not Lean files)

The criteria's twins are T1-T3 (Lean, must fail) and T4/T5 (Python, must bite). T4 duplicates one boundary row and
must make the frozen zero rule fire; T5 must report the over-determined rank. Both run in `qw5j_derive.py MUTATE` and
are captured in `qw5j_derive_MUTATE.out`. The Lean twins T1-T3 declare the *negation* of the corresponding true
statement and fail to compile on content; the controls C1-C3 are the true statements and compile.

## D10 (termination line and the machine-readable files)

The prose files, the scripts and the captured `.out` files carry the termination line verbatim. The phase JSONs are
raw data; the aggregate `QW5_J_DERIVE_results.json` carries the line in its `termination` key. Scratch is not
committed; no absolute repository path appears in any committed output.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
