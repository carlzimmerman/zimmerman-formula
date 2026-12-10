# FPC1 addendum A6 — the clock composite's sign: does a positive charge fall into wells? (FROZEN CRITERIA)

Lane FPC1, addendum A6, 2026-12-10. Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate
word. kappa = 1/2, 5.41 and L* stay FITTED. Footings never pooled (no footing is used). The cold component is cold dark
energy. Committed alone, before any A6 script, number or Lean file exists.

## Question

An outside review asked about the composite A4 took from ZBS2 (`zbs2_q1.py` line 67):
psi = Phi - xi_t - |grad xi|^2/2 in L = (1/2K)(-|grad Phi|^2 + |grad(psi - chi)|^2 + S W_Q + mu_K^2 psi^2) - rho_b Phi.
A4's identity is not in doubt. Question: with that composite, does a positive charge N fall into wells or get pushed out?
Write psi = Phi + s_t xi_t + s_q xi_x^2/2 (s_t, s_q = +-1); Poisson source sigma N (sigma = +-1 by carrier).

## Steps

1. Trace the composite to its sources: C5 (khronon-QUMOND; TWA1, ASG1 row Q, MUT2) and action (A) (QX17, v3s), and the
   record's dust dispersion (FBR1 D2, W4c-b0, KD1, JCL1 result 2).
2. Sympy (`fpc1_a6_expand.py` + `.out`): weak-field expansion of each carrier's clock scalar with the record's own
   metric signature, Q and clock time orientation (second order in xi, first in Phi); the composite and sigma per carrier.
3. Sympy: dust-limit Euler equation and linear dispersion about a uniform positive physical density, per carrier;
   compare with the record's (Jeans-unstable below about mu_K).

## Words (per carrier if they differ)

- RECORD COMPOSITE ATTRACTIVE AS USED (state exactly which sign conventions make it so)
- TILT SIGN SLIP IN ZBS2 (give the corrected composite and what changes downstream)
- CARRIER GENUINELY REPELS ITS CHARGE (C5 and/or (A); a physical finding)
- NOT DECIDABLE FROM THE RECORD (name exactly the missing definition)

## Lean targets (`FPC1_A6.lean`, standalone, targeted Mathlib imports; each PROVED / PROVED (PARTIAL) / NOT PROVED)

- G1 `dust_euler`: smooth xi, Phi of (t, x); psi := Phi + s_t xi_t + s_q xi_x^2/2, v := s_t s_q xi_x, s_t, s_q in
  {1, -1}: v_t + v v_x = s_q (psi_x - Phi_x) pointwise. Corollaries: record composite (-1, -1) gives
  v_t + v v_x = Phi_x - psi_x; the two s_q = +1 composites give v_t + v v_x = psi_x - Phi_x.
- G2 conservation for the general composite: d_t(s_t N) + d_x(s_q xi_x N) + EL_xi = 0, EL_xi derived as in A4 (generic
  jet-slot derivatives, never defined as the target). Fallback, disclosed: the one corrected composite of step 4.
- G3 dispersion sign as algebra: for the linearised amplitude equations (stated explicitly), a non-trivial plane wave
  exists iff omega^2 (k^2 + mu^2) = -s_q sigma K N0 mu^2; for sigma N0 > 0, omega^2 < 0 iff s_q = +1.
- `#print axioms` for every theorem into `fpc1_a6_axioms.out`: only propext, Classical.choice, Quot.sound; sorryAx =
  NOT PROVED. No sorry, axiom, native_decide.
- MUTATE twins (must FAIL to compile): A6-M1 the attractive Euler equation claimed for the record composite with source
  +N; A6-M2 the corrected composite's conservation law with the uncorrected flux sign. Output `fpc1_a6_mutate.out`.

## Rules

If the word is a slip or a repulsion, no other lane's file is edited; forward text goes in RESULT_A6.md under
"ERRATUM CANDIDATE, awaits Carl's decision". CHAIN.md and DEPARTURES.md get an appended "Addendum A6" only.
