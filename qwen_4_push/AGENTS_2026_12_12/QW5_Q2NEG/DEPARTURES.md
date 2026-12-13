# QW5_Q2NEG · DEPARTURES

Every departure from the frozen text (`FROZEN_CRITERIA.md`, commit `80f3c76946`), with the reason and
the measured consequence. **No frozen threshold and no frozen failure rule was weakened or changed.
No twin passed.** The frozen order (Z3 before Z2, Z7 last) was kept in the battery.

## D1 · Z1b (the `Q_u >= 0` clause) is reported, never gated — and (N1) proves why

The frozen Z1b is logically incompatible with this lane's family: for every `C^1` charge profile with
a `q2 u^2` leading term, `Q_u(0+) = 2 q2 < 0`. The intersection `{q2 < 0} INTERSECT {Q_u >= 0 on
[0, u_m]}` is therefore EMPTY (N1, `QW5Q2_DERIVE.out` C0.3/C0.6). Z1b is printed for every member as
an audit and FAILS on every constructed member (witness: min `Q_u` = -2.03e-3 .. -2.71e-3 on the six
cells), which is the honest resolution of QW5_INNER_MATCH's `q2 = -1e-3` "sign clause" finding, not a
hidden failure. Carrying Z1b as a gate would make the frozen question vacuous.

## D2 · Z1a's four-term fit clause is kept exactly as frozen; its estimator limits are reported

The frozen Z1a gate is applied with all three clauses: `|q2_fit - q2_target| <= 1e-9` (the `u^2`
coefficient of the four-term `(u^2,u^3,u^4,u^5)` least-squares fit of `Q_in` on `u <= 1e-2 u_m`),
`|Q_in(0+)| <= 1e-15`, and `Q_u(0+) = 2 q2 < 0`. The exact class identity
`q2 = beta/(1+|beta|)`, `beta = -4 c4/eta^2` (O2), is printed BESIDE the fit as a diagnostic; it is
never substituted for the gate. Measured consequences:

- The witness (F2K34, `q2 = -0.02`) passes the fit clause on all six cells with
  `fit = 1.2e-10 .. 2.3e-10` (5-8x inside 1e-9), and the exact identity to `<= 1e-16`.
- The same family's deeper member at `q2 = -0.05` passes Z1a's `Q(0)` and sign clauses and the exact
  identity to `1.7e-17`, and fails ONLY the fit clause on all six cells: the fit returns
  `-0.05000000126 .. -0.05000000168`, i.e. `1.26e-9 .. 1.68e-9` from the target (threshold 1e-9).
  Its Z2-Z8 all pass (table beside the word in `QW5Q2_SOLVE.out`).
- The F0 control at `q2 = 0` — the prior lane's own member — also deviates `4.3e-9` (> 1e-9) in the
  same fit, although its `u^2` coefficient is exactly zero. The fit clause is therefore an estimator
  with an O(u^4) truncation bias, not an identity test; its rejections are not monotone in `|q2|`
  (e.g. F2K34's literal admissible grid set is `{-5e-3, -1e-2, -2e-2}` but not `-1e-3`).

Consequence for the threshold section: the frozen "bisection between the last admissible and the
first inadmissible grid point" presumes a monotone predicate. Under the literal battery it is not
monotone, because the fit clause fails in scattered places. The lane therefore prints, per cell and
per family, (a) the literal admissible grid set as frozen (non-monotone, printed in full) and (b)
`q2*_Z2`, the monotone bisection of the physical positivity boundary (Z2-Z8 with the exact identity).
No number was moved to make any member pass; the word is issued on (a) only.

## D3 · The numerical (I1) check now integrates the origin exactly

The frozen E1 asks for `3 c3 = psi(join) + eta^2 int p/(1-|p|) du` as a sympy literal zero AND
numerically to `<= 1e-13` relative on every member. The sympy zero is `QW5Q2_DERIVE.out` C0.4. The
earlier uniform-trapezoid evaluation started at `u_m/NIN`, omitting the origin; the omitted tail is
`O(eta^2 |q2| u_m/NIN)`, which produced residuals `1e-5 .. 2e-4` on the deep members. The integral is
now evaluated without truncation: analytically from the solved coefficients in `s` for the
polynomial families (K1 gives `a_0 = a_1 = a_2 = 0`, so the integrand
`(3k-k^2) a_k s^{k-4}/scale^4` has no `s^-2` term), and per knot interval for the B-splines with the
first interval (where `a_2 = 0` exactly) integrated as the exact linear function it is. Measured
residuals on the witness: `6.6e-16 .. 7.5e-15`; worst over all families and the exact-class deep
member: `1.4e-14`. No threshold changed; the statement is now met as frozen.

## D4 · F3's join data `C''(0.12 x_ta)` taken from (N4), not from a finite difference

The frozen F3 text requires `C_uu(u1) = (C_ann)_uu(u1)` and states that `Q(u1) = Q_rec(u1)`
automatically. A central difference of the annulus spline gives that derivative only to `~1e-7`, and
the resulting F3 member missed `Q_rec(0.12 x_ta)` by `8.7e-8`, failing Z7 for a numerical reason. The
derivative is now taken exactly from (N4) with `C(u1) = 0`, `Q(u1) = Q_rec(u1)`,
`C_uu = 2 C_u/u - eta^2 Q/(1-|p|)`; F3 then reproduces `Q_rec(0.12 x_ta)` to `3.3e-14` (`Z7` PASS,
control C5). No threshold changed; the construction is now the one the frozen text describes.

## D5 · The record's shell edges: 6 edges (5 increments), not 12

`astra_63_push/compensated.json` `shell_edges` = [0.12, 0.20, 0.30, 0.42, 0.60, 0.80] — six edges,
five increments; the donor edges are [1, 3.5]. The frozen Z7 text says "the record's 12 shell edges".
The battery and the scorer use the record's own six edges (the 12 refers to the record's full ledger
in ONE_SHOT.md, whose adopted layout carries 12 rows). The member's five increments equal the record's
compensated table to `1.4e-14 .. 3.2e-14`; the donor debit matches exactly. No threshold changed.

## D6 · The `|p| < 1` clause is a limit clause, and the critical cusp reaches it only in the limit

A member with `c2 = +0.01` (the record's critical-cusp class) has `p(0+) = +1` exactly, but every
finite node has `|p| < 1`: measured `|p|max = 0.999794` on the 20 001-node grid, so the frozen Z4
clause `|p| < 1` does NOT fire (this was tried as a twin and did not fire; it is reported here rather
than hidden). That member is nevertheless rejected by Z1a (`Q(0)`/fit/sign clauses all fail on it).
The twin set was therefore replaced by a nonzero-central-mass twin, which Z4 does catch. The reading:
Z4's `|p| < 1` is a statement about the limit, and the origin class is policed by Z1a, not by Z4.

## D7 · Z3 is evaluated before Z2 and Z7 last, as frozen

In `qw5q2_common.battery` the evaluation order is Z1 (fit/Q0/sign + the Z1b audit) -> **Z3** -> Z2 ->
Z4 -> Z5 -> Z6 -> Z8 -> **Z7**. The printed columns follow the same frozen order. This is a reporting
change from the rescued intermediate script (which printed Z2 before Z3 and Z7 before Z8) and matches
the frozen §4.

## D8 · The witness tie-break (the frozen text is silent)

At the deepest literal-admissible grid target `q2 = -0.02` four F2 knot sets tie: F2K16, F2K22, F2K28,
F2K34. The frozen rule names "the deepest admissible target" but gives no tie-break among knot sets.
The lane names the FINEST knot set (F2K34, 28 interior knots) as the witness and lists all four as
co-witnesses with identical pass rows. This is a naming convention, not a physics choice; every
co-witness's battery row is printed in the robustness table.

## D9 · F3 is excluded by (N2), not by a numerical accident

The join-at-0.12 family is EMPTY under `C_u >= 0` (N2): `C(0) = 0`, `C_u >= 0` gives `C <= 0`,
`C(u1) = 0` then forces `C == 0`, contradicting `(C_ann)_u(u1) = 27.52021312 != 0`. Every F3 member
therefore carries `rho < 0` in its core; measured `rho(0+) = -0.200 .. -0.298` and the frozen Z2
rejects every one of the nine grid targets on all six cells. This is a scoped no-go for `F3` alone,
independent of `eta`, footing and discretisation. It says nothing about F0/F1/F2.

## D10 · Footings are never pooled

Every member number is produced per cell, for canonical `a0 = 9.3603e-11 m/s^2` and alt
`a0 = 1.1312e-10 m/s^2` separately. The two footings agree in structure (same admissible sets, same
gates) with the usual `~2-3%` level differences in `rho0`, `Q_m` and the thresholds; no number in this
report is an average over footings.

## D11 · Compute, memory, reproducibility

`scripts/qw5q2_derive.py`: 0.2 s (sympy 1.13.1). `scripts/qw5q2_solve.py`: 96.5 s, peak RSS 887 MB
(six cells x the annulus BVP + the full 9-target scan of 12 families + thresholds + robustness).
`scripts/qw5q2_score.py`: 45.6 s including a fresh `population.py` + `response.py` rebuild into a
scratch directory OUTSIDE the repository. `scripts/qw5q2_twins.py`: 11.6 s. Python 3.13.9, numpy
1.26.4, scipy 1.14.2. No network. `_scratch/` is untracked and not committed; the rescued
`scripts/qw5q2_common.py.bak` is left in place and never staged.

## D12 · The six W1 rows are controls, not evidence

Because the member's charge at every record shell edge equals the record's fitted charge (Z7/b2:
`2.2e-16 .. 5.6e-16` in `dQ/X`), the member's per-body `delta T = delta Q` perturbation IS the
record's compensated table; the six rows reproduce ONE_SHOT.md exactly (70.5911 / 68.4094 / 72.3518 /
71.8533 / 72.9159 / 68.4512, all MATCH and PASS) and are CONTROLS on the record's input. The
uniform-projection diagnostic (one mass row applied to every body) passes too (69.85 / 67.67 / 71.60 /
71.11 / 72.19 / 67.73); it is printed, NOT gated. Nothing here is evidence for the derived carrier.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
