**ZBS2 verdict: Q1 PHANTOM IS THE CHARGE / Q1 PHANTOM IS THE CHARGE (canonical / alt); Q2 NOT EVALUABLE / NOT EVALUABLE (C-flow does not exist in MUT2's carrier). G0b-R falls back onto the 1-7 % supply wall; G0b stays FAILS / FAILS.**

# ZBS2 RESULT: the law's phantom and the khronon's conserved charge in MUT2's carrier

2026-12-09. Criteria `ZBS2_CRITERIA.md` committed alone before any script or number (local a518f62f3f). One run of
`zbs2_q1.py` (`zbs2_q1.out`, `zbs2_q1.json`), MUTATE twin (`zbs2_q1_MUTATE.*`), Lean `ZBS2.lean` exit 0,
`ZBS2_MUTATE.lean` exit 1. Sympy and stored numbers only; no fetch, no simulation. kappa = 1/2 and 5.41 FITTED. Footings
never pooled. Cold dark energy is a gravitating field component, never a particle. Not blind (see criteria). **Information
only. Adopts nothing. Changes no gate word.**

## 1. Q1: the derivation

MUT2's carrier is the record's khronon-QUMOND carrier (ASG1 row Q, C5), plus a screen S multiplying W_Q and a chameleon
that is a separate field. In the weak-field reduction the law term is |grad(psi - chi)|^2 / 2K with
psi = Phi - xi_t - |grad xi|^2/2, the clock's lapse combination. So the law enters through the clock.

Sympy, from the Euler-Lagrange operators (1+1, with the one identity also checked in 3+1):

- The khronon's shift xi -> xi + c gives N = dL/dxi_t - d_x dL/dxi_tx = Lap(psi - chi)/K - mu_K^2 psi/K (+ tilt terms).
  The xi equation is exactly d_t N + div J = 0 (residual 0).
- The Phi equation is **Lap Phi = K (rho_b + N)**, identically (X - N = 0 in 1+1 and in 3+1). The Poisson source is the
  baryons plus the conserved charge, and nothing else.
- (law part of N) - (screened phantom div[S (nu - 1) grad chi]/K) = the chi equation's Euler-Lagrange expression. So on
  shell, the law part of the conserved charge **is** the law's phantom. The mu_K part is form B's clock dust.
- The screen and the chameleon do not change this. S sits inside W_Q, and the chameleon has no xi and no Phi-xi mixing.
- a0 enters only W_Q, so the result is the same on both footings. Each footing was substituted and graded separately.

**Why JCL1 / FLH1 and G0B_DERIVE2 differ.** They do not use different carriers. MUT2's carrier is form B's khronon-QUMOND
carrier, and FLH1's v3s form gives the same identity (KJ below). They looked at different objects with different things
held fixed:
- G0B_DERIVE2 S2 tested the kinematic parts of the khronon's d u (twist, expansion, shear) and the kernel W_Q itself,
  with the baryons held fixed and the clock at rest (xi_t = 0, static). It is right that W_Q is not conserved and the twist
  vanishes. But it never formed the Noether current of the shift symmetry. That current picks up the law term because the
  term depends on xi_t through psi.
- On a static solution the charge is slaved to the baryons by the chi equation. So "the phantom is a functional of the
  baryons" and "the phantom is the conserved charge density" are both true at once. Conservation then turns that
  functional into a demand that the flow must supply.
- S2's evidence that C_law/M_b varies 16-33 x at fixed M_b is that same supply demand stated again. It does not show
  the phantom is outside the charge. The charge is a signed U(1) density, so S2's sign argument does not apply to it
  either: that argument is about the even dust |q| of S3.
- ZBS1 read S2 as "the phantom is not the charge". That reading was the error.

## 2. Q2

Not run, per the criteria. Q1 = IS THE CHARGE, so construction C-flow (phantom from W_Q, independent of the charge) does
not exist in MUT2's carrier. If the phantom is to hold, it must be delivered as charge. The record measures the delivered
fraction D_3 = 0.0095-0.0681 (canonical) / 0.0086-0.0616 (alt) at S-seed, with a maximum of 0.1208 anywhere: short by
8.28 x (G0B_DERIVE2 N1-N3; reproduced in K0). ZBS1's SPARC readings (a) 0.0488 / 0.0454 and (b) 0.0124 / 0.0114 dex
described dust added on top of a free phantom. That configuration is not a solution of this action, so its word
"INTERIOR DEPENDS ON THE DUST PROFILE" is withdrawn as a reading of MUT2.

## 3. Controls

| control | result |
|---|---|
| K0: ZBS1 re-derived from the stored inputs by ZBS1's own code (no ZBS1 file written) | R1(a) 0.0488 / 0.0454, R1(b) 0.0124 / 0.0114, D_3 0.0095-0.0681 / 0.0086-0.0616: PASS |
| KJ: FLH1's 1D v3s reduction (P.a on the clock) | N = (mu^2/K) Y - P_x, Lap Phi = K(rho_b - N): the phantom -P_x is in the charge (FLH1 L2 reproduced): PASS |
| 3+1 check | X - N = 0 in C5; consistent with 1+1 |
| MUTATE: law off the clock (|grad Phi - grad chi|^2) | bites. X - sigma N != 0 for both signs, and the law part is outside N: the word flips to IS NOT |
| Lean | `ZBS2.lean` exit 0 (Poisson source = baryons + charge; phantom in the charge; the 8.28 x wall). The planted-false twin (law off the clock) exits 1 |

Departure D1 (disclosed): the criteria wrote "X == N". The sign of N is fixed by the clock's time orientation (tau = t +
xi in C5; theta_t of the opposite sign in v3s). So the test accepts X = sigma N for one constant sigma = +1 or -1: C5
gives +1 and v3s gives -1. The MUTATE fails for both signs, so this choice cannot turn a fail into a pass.

## 4. What this means

- In MUT2's carrier, as in form B's, the law and the supply limit are one structure (JCL1 section 5.1 holds). The only
  way to free the phantom from the charge is to take the law off the clock. FLH1 L4 closes that route: from a smooth
  start the law never switches on.
- G0b's open item is again the supply. Either the clock flow delivers 8-100 x more charge inside R_3 than the record's
  flow solutions give, or the share (5.41, FITTED) is read as free (MUT2's second reading, unchanged here).
- No FLD1 / CSD1 profile was needed and none was computed.

Information only. Adopts nothing. Changes no gate word: G0b FAILS / FAILS stays until Carl's dated decision.


## ERRATUM 2026-12-10 (forward, append-only): the tilt sign of the C5 clock composite

Carl's decision (2026-12-10): `closure_2026_12_10/CARLS_DECISION_2026-12-10_ZBS2_TILT_SIGN_ERRATUM.md`. Nothing above is edited.

In this lane's section 1 and in `zbs2_q1.py`, the C5 composite is psi = -ln Q = Phi - xi_t + |grad xi|^2/2 (QX17's Q with tau = t + xi; FPC1 A6 Part A),
not Phi - xi_t - |grad xi|^2/2. The tilt term of ZBS2's own criteria, -(1/2) Pi |grad xi|^2, was folded into psi with
the wrong sign in `zbs2_q1.py` (line 67 and the 3+1 `psi3`). With the corrected composite the khronon charge moves with
v = -grad xi (the leaf normal), its conservation law reads d_t N + div(-grad xi N) = 0, and a positive charge falls into
wells (Jeans scale mu_K). With the slipped composite a positive charge would repel itself. Form B's own reductions
(FLH1, JSS1, SMF1: theta_t + theta_x^2/2 + Phi) already carry the correct sign, and every dust dispersion on the
record is the attractive one. Source: `closure_2026_12_10/FPC1_first_principles_chain/RESULT_A6.md`, `FPC1_A6.lean`
(`dust_euler`, `xi_conservation_covariant`, `jeans_iff_sq_plus`). No graded number found depends on the sign. Changes
no gate word; kappa = 1/2, 5.41 and L* stay FITTED.

What stands here: the Q1 identities (Lap Phi = K (rho_b + N); law part of N = the phantom on the chi equation) hold for either sign, so the Q1 word is unchanged. What changes: the composite and the flux as written (psi, and J = +grad xi N) are the slipped ones; the covariant ones are psi = Phi - xi_t + |grad xi|^2/2 and J = -grad xi N. The script is left as run.
