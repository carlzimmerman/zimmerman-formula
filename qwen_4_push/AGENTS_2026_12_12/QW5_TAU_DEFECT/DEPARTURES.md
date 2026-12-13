# QW5_TAU_DEFECT — DEPARTURES

Lane `qwen_4_push/AGENTS_2026_12_12/QW5_TAU_DEFECT`, wave 2026-12-12. Every departure from
the frozen criteria, every threshold that had to be corrected, and every check that was
added after freezing — stated here, none hidden. Information only; adopts nothing;
changes no gate word. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

## D1 — FROZEN_CRITERIA section 4's marginal-branch algebra was inverted (declared, not repaired)

The frozen criteria say: "a marginal zero (alpha = 1/2, or a caustic point moving as
sqrt(tau_f - tau), ...) means delta_tau ~ sqrt(delta_J) and p_def = 1/2". The algebra is
wrong. For J = c (tau_f - tau)^alpha + delta_J the shifted zero is

    delta_tau_f = (-delta_J/c)^(1/alpha),

so alpha = 1 gives delta_tau = -delta_J/c (p = order(delta_J)) while alpha = 1/2 gives
delta_tau = (delta_J/c)^2, i.e. p = 2*order(delta_J), NOT 1/2. p_def = 1/2 requires the
*other* premise: delta_J itself of order lambda_0^(1/2), i.e. a defect whose mass content at
the caustic is the square root of a first-order radius defect (the cusp's M - M_* ~
(r-r_*)^(1/2) relation in the inverse direction).

Consequence for the lane: none. The frozen test rules R1-R6, their thresholds, and the
words are unchanged; the alternative p = 1/2 is tested directly at R4 (and as TW4), and
the derivation prints the corrected algebra (`qw5_td_derive.out`, check S3). The p = 1/2
candidate is refuted empirically by R1's measured delta_J ratio 1.991 (a p = 1/2 defect
would give 1.414 at fixed D, a p = 2 defect 4.0), independently of the algebra.

## D2 — two control thresholds were mis-calibrated before the final run (declared)

- **C3 (chord identity).** The first form demanded the residual relative to
  `Dlam^2 X'''/24` be `<= 1e-6` at every N. The identity is exact to O(Dlam^2) with an
  O(Dlam^4) residual, so the relative residual is O(Dlam^2) and is 4.0e-4 at N = 120 by
  construction — the first threshold tested the wrong order. Corrected (before the final
  capture) to: the residual must fall by >= 8 per factor-4 in Dlam and >= 8 per factor-8
  (16 and 64 expected; measured 14-15 and 62-64), the finest relative residual `<= 1e-5`,
  in 50-digit arithmetic so the check is not roundoff-limited. No lane number changed.
- **C4 (matched-time arithmetic).** The first form demanded `|delta_J(cell)/delta_J(node) -
  1/2| <= 0.01`. R1's own frozen band is `[1.90, 2.10]` on the reciprocal ratio, whose
  exact mirror is `[1/2.10, 1/1.90] = [0.476, 0.526]`, i.e. `<= 0.026`. Corrected to the
  mirror of R1's frozen band; measured worst 0.0145 (N = 120). No lane number changed.

Both corrections are threshold calibrations; neither touches a measured value, the
derivation, or the word.

## D3 — the AUX defect sweep was declared and run after the criteria (allowed, not a gate)

FROZEN_CRITERIA section 8 allows a declared, cheap check that never enters a fit. The AUX
sweep (`qw5_td_aux.py`) is 14 runs at N = 480 (7 defect amplitudes x 2 footings), the
frozen engine with the label array `lambda_i = lambda_0 + i(100-lambda_0)/(N-1)`. It is a
CHECK: it enters no fit and no gate, and its numbers are reported separately in REPORT.md
section 6. Its endpoints reproduce the stored families bit-identically
(210.868523268386 = stored edge N=480; 154.53799944195873 = stored node N=480), which is
the control that the sweep implements the frozen families exactly at its limits.

## D4 — a read-only probe preceded the criteria commit (declared)

Before committing `FROZEN_CRITERIA.md`, a scratch probe (`_scratch/probe_fold.py`,
`probe_curve.py`, `probe_dj.py`, untracked) read the stored audit arrays to inspect the
fold-zero exponent and the inner-shell force decomposition. It found (i) alpha = 1.0000
over four decades of J, which is a record fact already published by QW5_FORMATION_CONT
T1(d) (alpha = 1.000, R^2 = 1.000), and (ii) the mass/carrier cancellation at the inner
boundary, which is a property of the frozen engine read directly from `formation_core.py`.
No lane result number (no T, no p_def, no family test) existed before the criteria commit;
no threshold was tuned to the probe; the probe is not committed. The criteria themselves
were written from the task, the predecessor's frozen definitions and the record's 5%/10%
rules.

## D5 — the "edge limit" is the published free-p L1 value, not a p = 1 value

The lane's frozen tests compare against `T_edge = 210.1824` (canonical) / `242.2951` (alt),
the predecessor's free-p L1 limit. The same six rungs fitted with p = 1 give
`210.2004` / `242.3157` (+0.0085%), so the choice is immaterial (both lie inside the tau*
spread set). The record's free-p fit reproduces exactly by its own rule (C1: T =
210.182385052 vs published 210.182385052, A = 2.439053, p = 0.8050, R^2 = 0.9995812).

## D6 — two alpha readings are reported, with their windows

The published window rule ("last 200 steps with dt > 1e-7") gives alpha = 0.999677 at node
N = 240 and `|alpha - 1| <= 6.21e-4` over all 36 (family x rung x footing) cells (C2). The
four-decade fit used for the derivation's geometry gives alpha = 0.9985 .. 0.9990; its
0.1% deficit is the O(J) curvature of the pre-grind approach, and the *local* exponent at
the finest decade (J 3e-5 -> 1e-5) is 0.9999 .. 1.0001 in every cell. Both numbers are
printed; the derivation uses the local exponent (alpha -> 1) and says so.

## D7 — the amplitude's value is measured, not derived

The derivation closes the exponent (p_def = 1) and the closed-form structure of the
amplitude (`A_def = c_0 (1/c)[J_{,lambda} + dynamical functional]`), but the dynamical
functional is not evaluated in closed form: it is a linear response of the Jacobi field to
the O(lambda_0) inner-boundary data, which has no closed form in this geometry. The lane
reports the measured amplitude `A_def(node) = 424.2`, `A_def(cell) = 435.9` at N = 3840 and
the measured chord share (1.61% / 1.57%; the dynamical channel is 98.4%). No claim of a
derived amplitude value is made.

## D8 — the coarse rungs are non-asymptotic; R6 is a diagnostic, not a gate

The all-rung p = 1 fit gives T_node = 187.5 (11% below the edge limit) and T_cell = 198.7;
the finest-rung law's per-rung residuals at N = 120 are +174 / +89 tau (R6). This is the
finite-D nonlinearity of the defect response (the defect at N = 120 is 83% of the baryon
mass), measured directly by the AUX sweep: the local exponent in lambda_0 falls from 0.967
at the smallest amplitude (lambda_0 = D/16) to 0.719 at the largest. The frozen R6 was
declared a diagnostic for exactly this reason; it does not move the word. The family test
(R3) is an extrapolation to D -> 0 from the three finest rungs, as frozen.

## D9 — R4's discrimination rests on the node family

With p = 1/2 the node family lands 6.745% above the edge limit on both footings (outside
the frozen 5%), while the cell family lands at 4.159% (inside). R4 as frozen requires
"outside 5% for at least one family on each footing", which the node family satisfies on
both. The cell family alone would not discriminate; this is printed in R4 and TW4, not
hidden. The independent discrimination is R1's delta_J ratio (1.991 vs 1.414 predicted by
p = 1/2), which separates the candidates by 41% at every rung.

## D10 — scope of the tau* claim

The word claims `tau*` per footing as the edge-family limit with the frozen uncertainty
(+-5.72 canonical, +-6.59 alt, 2.72%). The claim is an extrapolated continuum statement
under the derived p = 1 law, not a directly measured continuum value; the uncertainty
includes the node family's leave-one-out low value (204.47), which is the largest member of
the spread. Nothing about G0b, D_3, 5.41, L*, kappa or any gate word is claimed or moved.

## D11 — no Lean component in this lane

The lane's content is an analytic derivation plus numerical tests on the frozen engine;
there is no formal statement in this lane's scope to certify in Lean (the derivation's
closed form uses the engine's smooth acceleration and the measured simple zero; it is not
a theorem about a formal object). The deliverable therefore has no `.lean` file and no
Lean build. "Twins fail on content / controls compile" is implemented as: four twin
scripts that each exit 0 only when their mutated claim is refuted by the stored data
(4/4), and five control scripts that each exit 0 only when their reproduction passes
(5/5). The lane does not claim any Lean result, and nothing here is a `PROVED` word.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;
adopts nothing; changes no gate word.
