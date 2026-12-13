# QW9_QNM_LEAVER — DEPARTURES

Every deviation from `FROZEN_CRITERIA.md` (committed alone first, `51f79d065b`).
No threshold, target, potential, ladder or word moved except where listed here.
No file outside this lane was edited; nothing was deleted.

**D1 — the Leaver continued fraction is 4-term, and its minimal-solution condition
is degenerate. C2 NOT MET.**
The recurrence was derived symbolically from the ODE exactly as frozen (§3.5). It
is **not** 3-term: with `A(x) = x(1-x)^3`, `B` of degree 3 and `C` of degree 2 (all
printed by `qw9qnm_run.py`), the coefficient relation is

    alpha_n a_{n+1} + beta_n a_n + gamma_n a_{n-1} + delta_n a_{n-2} = 0,
    alpha_n = (n+1)(n+1-4 i omega),

verified as an exact identity (control K1, `1.6e-16`). The leading characteristic
polynomial of the recurrence is `(r-1)^3`: a **triple** root at unit ratio, so the
three solutions behave as `n^s`, `n^s log n`, `n^s log^2 n` with one common `s` —
there is no isolated minimal branch for a scalar continued fraction to select. The
downward ratio recursion is strongly contracting and depth-independent
(`N = 50..800`: residual `1.176534, 1.176556, 1.176555, 1.176555, 1.176555`), and
its root is `0.3928500627 - 0.0958635112 i`, **5.31 % from the anchor** — a
spurious root of the truncated condition, not a Schwarzschild QNM. So the frozen
C2 line (`|omega(800)-omega(400)| <= 1e-10`) is *met* by the depth ladder but the
condition does not locate the anchor: the literal Leaver-CF leg is **NOT MET** and
is named OPEN (this is a property of the s = 2 recurrence in Leaver's variable, not
a coding failure). The anchor is delivered by S1 instead (C1, `4.71e-8`).

**D2 — the frozen second instrument (S2) is not delivered. C4's instrument leg
NOT MET.**
Two independent realisations were built and both fail:
(i) **Chebyshev collocation** (`qw9leaver_cheb_negative.py`): the row-equilibrated
collocation determinant is not an eigenvalue condition — `|det|` varies by a factor
`0.14 .. 3.49` across a `1e-2` box around the anchor and has no zero (scan printed
in `QW9_QNM_LEAVER_results.json`, `S2_negative`); the matrix is near-singular for
every `omega`.
(ii) **Outward shooting** (`qw9leaver_outward.py`): opposite integration direction,
residual `psi_w/psi - y_+(R_far)`; its noise floor is `~2e-7` and its root is
`0.370857 - 0.103909 i`, `3.96 %` from the anchor.
Therefore `c1` rests on **one** validated instrument (S1) with four independent
stability axes (R_far, WKB order, horizon offset, integrator tolerance) and two fit
windows, all agreeing to `3.1e-4`. C4 is recorded as PASS on stability and
**NOT MET** on instrument diversity. Whether this is acceptable is the parent's
call; the report prints it prominently.

**D3 — instrument parameters.** Frozen §3.5 named `N = 12`, `rtol = 1e-13`; the
primary run uses `N = 16`, `rtol = 1e-12`. Reason: at `N = 12` the WKB residual
(`7e-8`) is comparable to the finite-difference derivative noise and undamped
Newton is not robust (it can jump to the growing branch `Im omega > 0`). Both
settings are run (`fits.primary`, `fits.primary_N12`) and give `c1` agreeing to
`1.8e-6` relative; the WKB-order scan `N = 6..16` is printed. Thresholds unchanged.

**D4 — projection basis.** The horizon projection uses the exact local plane waves
`e^{+-i omega w}` rather than the two-term Frobenius form `(r-r_h)^{+-a}(1+g1 y)`.
The two are identical to `O(r-r_h) ~ 1e-10`, but the Frobenius form's coefficient
extraction suffers a `1e-7` cancellation (measured at the anchor: `3.58e3` versus
`1.4e-7` for the plane-wave form). No number is affected. Consequence for K2: the
frozen K2 row described a two-term Frobenius residual and contained a garbled
formula (`a_in + a_out = 1 - 2 f'(r_h)^{-1}...`); K2 is therefore stated and
evaluated as what the instrument actually uses — the plane-wave local solution's
`w`-ODE residual `-V(r_h+delta)`, printed as `3.75e-11` against the frozen `1e-8`.

**D5 — two self-caught instrument defects (both fixed before any reported number).**
(i) The projection derivative was taken with respect to `r` while the integrated
state carries `psi_w`: the residual at the anchor read `3.6e3` instead of `~1e-7`.
(ii) The projection point used the integrated `r` state instead of the analytic
`r_h + delta`; for `a < 0` a `1e-16` excursion below `r_h` makes `(r-r_h)^a`
explode. Both are recorded because they changed numbers during development; every
number in `REPORT.md` comes from the fixed instrument (`qw9qnm_run.out`).

**D6 — K8's line is mis-specified.** Frozen `<= 1e-9`; achieved `4.45e-9`
(`omega(1e-9) = 0.3736716961 - 0.0889623275 i` vs the anchor). That is 40x inside
the instrument's own anchor reproducibility (`1.64e-7`, C1b spread). The word is
recorded **FAIL as frozen**; the substance (the SdS branch reduces to
Schwarzschild as `Lambda -> 0`) holds at `4.5e-9`.

**D7 — T7's catch line is mis-specified; the twin PASSES.** T7 asserted that a
`c1` fitted on the large-`Lambda` ladder only (`3e-4, 1e-3`) would differ by more
than 50 %. Measured: `c1_stress = -4.4663 - 0.1632 i`, `0.31 %` from the primary
`-4.4525 - 0.1640 i`. The large-`Lambda` truncation floor moves the **intercept**
(which is why C3 uses the small-`Lambda` window), not the slope. Per §5 of the
frozen file, a twin that passes means that rule was wrong; it is recorded here and
in `REPORT.md`. Consequence: nothing is protected by T7, and the coefficient is in
fact robust over the whole ladder `1e-6 .. 1e-3` to `0.31 %`.

**D8 — T3's numerical catch is tighter than its frozen band.** Frozen text said
"differs by more than the C4 5 % band"; measured
`|c1 - (-4.5)|/|c1| = 3.83e-2` (`4.75e-2` in the real part, `0.171` in modulus) —
inside 5 % but `1.2e2` times the estimator spread (`1.4e-3`). The claim "c1(ell=2) = -4.5
exactly" is rejected on precision and on the rule that C5 is an `l -> infinity`
statement; the numerical leg of the frozen catch (`> 5 %`) did **not** fire.

**D9 — the mass-function potential is not a regular perturbation.** The frozen
form's sensitivity is printed for completeness: with `V_mf = V - Lambda f`,
`c1_mf = 664.78 + 570.22 i` (three-point linear fit over `1e-6..1e-4`). The shift is
not `O(Lambda)`: the `-Lambda` tail acts over the whole far zone out to
`r_c ~ 1/sqrt(Lambda)`, so the effect scales as `sqrt(Lambda)` and no regular `c1`
exists for that variant. This is a second reason (besides the massless-graviton
limit already frozen in `QW8_QNM_SOLVER` §3.2) that the frozen potential is
primary. Not used for any number of this lane.

**D10 — the `(b)` closure statement is a *reading*, not a gate word.** The lane
prints that the computed coefficient satisfies the frozen tier-(b) QNM line of
`QW8_STRONG_LAB` (`|d omega/omega| <= 1e-6` on every reported hole) and that the
`|c1| <= 45` bound of `QW8_QNM_SOLVER` §5 is confirmed (`|c1| = 4.456`). It writes
no gate word and adopts nothing; the tier word is the parent's.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
