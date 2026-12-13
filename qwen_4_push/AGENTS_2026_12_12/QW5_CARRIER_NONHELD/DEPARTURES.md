# QW5_CARRIER_NONHELD · DEPARTURES

Every departure from the frozen text (`FROZEN_CRITERIA.md`, commit `ffea781f25`), with the reason and the
measured consequence. **No frozen threshold and no frozen failure rule was weakened or changed. No twin passed.**
The frozen order (two-radius test FIRST) was kept: A2 is computed and printed before the six W1 CENTRAL rows
(A6) and before the held-equation audit (A7).

## D1 · The origin lemma's coefficient: corrected, and stronger

The frozen A1 text anticipated the balance `2 c2^2 + eta^2 c2 = eta^2` with `c2 = eta(sqrt(eta^2+8)-eta)/4`
and the density turn at `u* = sqrt(c2/(2|c4|))`. That balance belongs to the form `C'' - 2C'/u =
-eta^2 p/(1-|p|)`, i.e. it treats the source as `p` rather than `u^2 p`. The cleared form derived in this lane
(A0, literal zeros) is `C'' - 2C'/u = -eta^2 (Q-C)/(1-|p|) = -eta^2 u^2 p/(1-|p|)`, which is the form that
reduces to the held lane's (E5) `-eta^2 T` under the held lock. In that form the order-`u^0` balance reads
`-2 c2 = 0`: `c2 = 0`, `c3 = q3`, and `c4 = -eta^2 q2/(4(1-q2))`. For the record's `q2 = 1` the order-`u^0`
balance has NO finite root. The frozen check A1's threshold (positivity on `(0, x_ta]`) and its failure rule
(a member with `rho < 0` there is excluded; the family is empty when every member fails) are unchanged; the
conclusion is strictly stronger than the frozen text anticipated. This is a correction of a derivation detail,
not of a threshold.

## D2 · The (F-annulus) inner boundary is the record's own grid edge

The annulus member is defined on `[0.12 x_ta, 3.5 x_ta]` with `C = 0` at both faces. `0.12 x_ta` is the first
committed lensing shell edge (the record's projection folds everything below it into the first shell);
`3.5 x_ta` is the record's donor outer edge. `C(0.12 x_ta) = 0` is therefore a TRUNCATION of the carrier
problem at the record's own grid, not a dynamical statement, and nothing is claimed below `0.12 x_ta`. The
origin-regular extension is excluded by A1; the inner matching is the lane's first named open step (REPORT §9.1).

## D3 · The member's lensing prediction is the record's own charge, and the six rows are controls

In the non-held family the forward law is `T = 1 + Q`, so the apparent mass IS the input charge; with `Q` the
record's fitted charge by mass row, the member's per-body apparent-mass perturbation is exactly the record's
compensated table. A6b therefore reproduces the six ONE_SHOT.md scores (70.5911, 68.4094, 72.3518, 71.8533,
72.9159, 68.4512; all six MATCH to <= 5e-4 and PASS). This is a consistency check on the input, not a test of
the derived carrier, and it is labelled as such everywhere. It cannot fail unless the record's own fit fails.

## D4 · The frozen-node uniform projection is a diagnostic, not the member's prediction

The QW5_CARRIER_DYN frozen convention scored one frozen-node profile applied to every body (its D5). For this
member that procedure gives, as a charge perturbation, chi2 162.31-170.41 (max|z| 6.11-6.89) and, as the
carrier's own increments, chi2 953.35-1026.79 (max|z| 20.47-21.97) - both FAIL. It is reported in full in
`QW5NH_SCORE.out`, labelled NOT the prediction: it applies one mass row's weights to a population whose masses
span 9-12 in log10 M_b, and the record's own table varies strongly by row (row 0 weights `[0,0,0,0.5,0.5]`,
row 1 `[0.2,0.2,0.2,0,0.4]`, row 3 `[0,0.1,0.1,0.2,0.4]`). The member's own per-body prediction (D3) is the
physically correct one.

## D5 · The carrier is nearly the whole clock charge, and it is not "uniformly infalling"

`C/Q = 0.996629` at `0.8 x_ta` and `0.999388` at `x_ta` (canonical c), with `p = +4.70e-05` at `0.8 x_ta`,
`+3.9e-04` at `x_ta`, `+0.079` at the inner edge. `a_c` changes sign inside the annulus (outward at the inner
edge, inward at `0.8 x_ta`); the member is non-held everywhere (`|a_c|/a0 > 1e-6` at 100% of nodes, median
1.72e-02 .. 2.08e-02, maximum 6.66e-02 .. 8.06e-02), but it is not a uniformly infalling state. This is
reported because a reader may expect `f ~ 1` everywhere; the measured `f` is 0.99670 at `0.8 x_ta`, 0.99940 at
`x_ta` and 0.01615 at the donor edge.

## D6 · THEORY.md's certificate: its local premises hold on this member

THEORY.md's `f >= 99/100` bound is conditional on the snapshot premises (`q <= Q`, `C >= 0` at the inner face,
`rho >= 0` on the final 4%, `b >= 200`, `|p| < 1`, `T >= 119`, `x >= 112`, `q <= 120`, `T-1-q <= 1.04`). At the
outer node of this member every one of them holds: `q = Q(0.96 x_ta) = 117.954969 <= 120`,
`T = 119.972247 >= 119`, `T-1-q = 1.016854 <= 1.04`, `x_ta = 112.124742 >= 112`, `b = 203.18 >= 200`,
`rho > 0` on `[0.96 x_ta, x_ta]`, `|p| < 1`; and `C(x_ta) = 118.899446 > q`, so the shortfall branch is not
taken and the retention bound is trivial. The certificate's own algebra then reads
`(1-f) T (1-|p|) = T-1-C = 0.072801`, i.e. `f = 0.999397`, which is the measured `f(x_ta) = 0.99940`. So there
is no departure: the lane's member is CONSISTENT with the record's 99% bound at the frozen node. What is not
supplied here, and what the certificate needs for its full statement, is the moving solution (velocity, stress,
charge current, boundary conditions); the member is a fixed-time snapshot.

## D7 · Numerical method and its control

The Euler equation is solved as a two-point boundary-value problem (`scipy.solve_bvp`, collocation, tol 1e-10)
on `[0.12 x_ta, 3.5 x_ta]`. Residuals at the solution: 1.00e-10 relative (max `|rms|` / max `|C|`) on all six
cells. Robustness: four independent runs on the canonical c cell (600/1500/3000/5000 initial mesh points and
four different initial guesses, including deliberately bad ones) give `C(0.8 x_ta) = 113.069459` with spread
**0.0e+00** and `C(x_ta) = 118.899446`; the 40001-node dense evaluation is identical. The solver marks
`|p| >= 1` as NaN, so an inadmissible branch cannot be silently followed; no cell hit it.

## D8 · The Lean layer is the algebra; the reduction and existence are elsewhere

`QW5CarrierNonheld.lean` certifies the algebraic layer (Euler cleared form, forward law, held equivalence and
carrier, `q2` exclusion, the origin `c4` sign, the `q2 = 1` no-root, the density sign, the second variation,
the `f` law). The step from THEORY.md's local equations to (N1)-(N5) is analytic (A0, sympy literal zeros) and
the existence statements are numerical (A1/A2-A5). No Lean file claims either.

## D9 · Runtime, memory, and the machine-readable results

`scripts/qw5nh_solve.py`: 7.93 s wall, peak RSS **385.89 MB**; `scripts/qw5nh_score.py`: 32.8 s (including the
fresh `population.py` + `response.py` rebuild, which itself reproduces every committed number); the Lean driver:
peak RSS **15.27 MB**. No network. `_scratch/` (including any rebuilt `responses.npz`) is not committed; the
score run used a scratch directory outside the repository. The two `*_results.json` files are machine-readable
and carry no termination line, as the previous lanes' results JSON do; every `.md`, `.out` and `.lean`
deliverable ends with the mandated wave line.

## D10 · Reproducibility of the captures

`QW5NH_DERIVE.out` reproduces byte-identically on rerun (sympy deterministic). `QW5NH_SOLVE.out` and
`QW5NH_SCORE.out` reproduce with the same measured numbers; their last lines carry run-specific wall/RSS values
(and the score capture names the scratch directory only as `<scratch>/<name>`). Timing and memory lines are
run-specific; the numbers are not. The results JSONs carry `seconds` and `peak_rss_MB` fields for the same
reason.

## D11 · The `q2 = 1` no-solution argument is a statement about the named family, not about the physics

A1 excludes `C^2` solutions for the record's exact central cusp. It does not exclude a carrier whose central
charge density is different (`q2 != 1`): `q2 <= 0` admits a positive cusp, `0 < q2 < 1` does not. The record's
fitted `Mph` cusp fixes `q2 = 1`; changing it is a change of the charge data, which this lane does not make and
does not fit. This is the honest boundary of the no-go.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
