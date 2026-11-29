# PAY1 amendment A1 (2026-11-20): two known answers were wrong as written

kappa = 1/2 FITTED; not theory closed. Adopts nothing.

**Status: POST HOC.** Written by the lead after stage A, stage B and the lead's own quadrature had all been read.
It has no blind standing. **The frozen word of the lane is and stays NO VERDICT** (FROZEN_CRITERIA.md section 3:
"a known answer fails"). This file records why two known answers fail, replaces them with checks of what they were
meant to check, and says what section 3's rule gives with those two replacements. Both words are reported side by
side; neither replaces the other. No graded quantity, comparison, label threshold, bracket or mutation arm changes.
FROZEN_CRITERIA.md is not edited (its sha256 is in SEAL.md).

## A1.1 KA2: the premise was wrong (the lead's error)

Frozen text: "for X_s -> 0, E_W / |E_hhN| -> 1 and U_rep / X_s^2 stays finite."

A small held charge sits inside x_t ~ sqrt(X_s), where w = X(x) / x^2 -> 1. That is the strong end of the support
(g_h -> a0, the cap), not the weak end. The weak end is LARGE X_s, where most of the charge sits at w ~ 1/x.
Stage A measured the frozen ratio at 3.34, 5.63, 7.93, 10.24 for X_s = 1e-2 ... 1e-8 and recorded FAIL.

Replacement **KA2-A1**, two limits derived by hand from section 2's definitions (field form), before the script:

- Small charge. Inside x_t, 1 - w = 4 x^2 / (1 + s)^2 -> x^2, so the integrand of E_W is (-1 - 2 ln x) x^2;
  outside, w = X_s / x^2. With a = sqrt(X_s), x_t -> a (1 + X_s / 2):
  E_W -> X_s^(3/2) [ 2/9 + (2/3) ln 2 + (1/3) ln(1 / X_s) ] and |E_hhN| -> (2/3) X_s^(3/2). Hence

      E_W / |E_hhN| - (1/2) ln(1 / X_s)  ->  1/3 + ln 2 = 1.0264805...

  Pass: within 1e-3 of 1/3 + ln 2 at X_s = 1e-6 and at X_s = 1e-8.
- Weak field. For large X_s, E_W = X_s + 1/18 - (1/3) asinh(sqrt X_s) + O(1/X_s) and
  |E_hhN| = X_s + 1/2 - asinh(sqrt X_s) + O(1/X_s), so

      U_rep - (2/3) asinh(sqrt X_s)  ->  - 4/9,   and   E_W / |E_hhN| -> 1.

  Pass: U_rep - (2/3) asinh(sqrt X_s) within 1e-3 of - 4/9 at X_s = 1e4 and at X_s = 1e6, and
  |E_W / |E_hhN| - 1| < 1e-3 at both.

The script evaluates section 2's quadratures itself at those four X_s; it does not use a closed form of E_W.

## A1.2 KA4: the run it asks for does not exist for this force law

Frozen text: N >= 200 held shells released from rest at 1.2 x their radii, no crossing, at least 10 radial
periods of the outer shell, kinetic + E_bh + U_rep conserved to 1e-6; with the Newtonian self-energy in place of
U_rep, not conserved.

Two facts, both found by stage A and stage B, neither foreseen by the lead:
1. The held profile's inner part is at the cap (w -> 1 as x -> 0). The innermost discrete shell has no equilibrium
   inside the support's domain, and its outer face reaches g_h = a0 within t = 0.01 to 0.05 from 1.2 x, 1.1 x and
   1.0 x. The support diverges only logarithmically there, so the barrier is finite.
2. Shells of very different periods cross long before the outer shell completes one period (stage B: order broken
   by t = 0.52 with an outer period of 51.6; stage A with the inner charge held static: first crossing at
   t = 8.6 to 58.5).

This is recorded as a finding and is not repaired: the model of section 1 gives the held state's statics and its
energy; it gives no usable dynamics for the inner held charge.

What KA4 was for: check C2, that the conserved energy of held shells is kinetic + E_bh + U_rep and not the
Newtonian one. Replacement **KA4-A1**, three parts, all must hold:

- (a) Field form = sum of the shells' own potentials. E_W by direct quadrature of section 2's definition against
  Int_0^X_s mu_H dX - E_bh - E_hhN (the per-shell route), relative difference below 1e-12 at all nine X_s of
  stage A's table.
- (b) Force = - gradient. In every bookkeeping block of pay1_dynamics.json the section 1 force on discrete shells
  off equilibrium equals - grad (E_bh + U_rep) / m to 1e-4 relative (a finite-difference gradient).
- (c) Conserved while the motion is defined. In every run of pay1_dynamics.json (the three as-stated runs and the
  four static-core runs) the drift of kinetic + E_bh + U_rep up to the stop is below 1e-8 and at least 1e4 times
  smaller than the drift with the Newtonian self-energy in its place; and the same two conditions in stage B's run
  (100 shells with fixed labels, 5 linear periods of the outer shell).

Every threshold in A1.1 and A1.2 was chosen after the numbers were seen. They are stated so that the checks can be
re-run and broken, not as evidence of foresight.

## A1.3 The amended word

Section 3's rule, unchanged, with KA2 read as KA2-A1 and KA4 read as KA4-A1: reported as
"amended (A1, post hoc)" beside the frozen word NO VERDICT. The stage A against stage B comparison (1e-5 relative
on every number both computed) and the four mutation arms are the frozen ones.

The script `pay1_amend_A1.py` also carries its own self-test (`--mutate`): each replaced check, and the stage
comparison, is given a wrong target or a perturbed input and must fail.
