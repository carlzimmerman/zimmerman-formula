# FPC1 addendum A10 (FRW) — result

Lane FPC1, 2026-12-10. Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* stay FITTED. Footings never pooled. The cold component is cold dark energy.
Criteria: `FROZEN_CRITERIA_A10.md` (committed alone first). Lean: `FPC1_A10.lean` (namespace `FPC1A10`).

## The word

**CLOCK ON FRW DERIVED (minisuperspace).** F1, F2, F3, F5 hold (F4 and F6 too); 62 declarations, axioms propext /
Classical.choice / Quot.sound only, 0 sorryAx, no `sorry` / `axiom` / `native_decide`, 0 errors / warnings in the
build log (`fpc1_a10_axioms.out`); all three twins fail on their planted claims (`fpc1_a10_mutate.out`).
This is the HOMOGENEOUS REDUCED ACTION (minisuperspace), not a covariant derivation of the clock's stress tensor.
Einstein's equation stays a premise. Baryon conservation stays a premise. The reduction of the covariant action to
L = N a^3 f(tau'/N) is CITED. 5.41 is not derived: the share is shown to be constant in time; its value is the initial
condition N0/B0, and it stays FITTED.

## What is proved (c = 1; jet slots N, a, tau, tau'; every partial is a `deriv` along one slot, `pdF`)

- F1 `EL_tau_eq`: for f, f', f'' with f' = df/dq, f'' = df'/dq everywhere, a > 0 differentiable, tau with
  tau' = v and v differentiable, the tau equation of L = N a^3 f(tau'/N) at N = 1 is -d/dt[a^3 f'(Q)]
  (`EL_tau_explicit`: -(3 a^2 a' f'(Q) + a^3 f''(Q) Q')). The charge density, defined as the conjugate momentum per
  comoving volume n := (1/a^3) dL/dtau', equals f'(Q) (`nF_eq`). On shell at t, d(a^3 n)/dt = 0 at t
  (`charge_deriv_zero`); constant on [t0, t1] if the equation holds there (`charge_const_on`); and globally
  (`charge_const`).
- F2 `eps_eq`: eps := -(1/a^3) dL/dN at N = 1 equals Q f'(Q) - f(Q); `p_eq`: p := (1/(3 a^2)) dL/da equals f(Q).
  `continuity` / `continuity_deriv`: on shell at t, d eps/dt + 3 (a'/a)(eps + p) = 0 (same hypotheses as F1).
- F3 (f = mu^2 (Q - 1)^2/(2K), mu > 0, K > 0): `quad_n` n = mu^2 (Q - 1)/K; `quad_eps` eps = n + K n^2/(2 mu^2);
  `quad_p` p = K n^2/(2 mu^2); with a^3 n = N0: `quad_eps_scaling` eps = N0/a^3 + K N0^2/(2 mu^2 a^6),
  `quad_p_scaling` p = K N0^2/(2 mu^2 a^6), `quad_departure` |eps a^3 - N0| = K N0^2/(2 mu^2 a^3);
  `quad_w` w = K n/(2 mu^2 + K n) for n > 0; `quad_stiff_ratio` p/n = K n/(2 mu^2) = (Q - 1)/2.
  So the clock's cold sector is dust plus a stiff part (p = rho) falling as a^-6.
- F4 (law's F = DRV1 `F`; FPC1's F_q = F on s >= 0; A5's Fj = F/2): `F_zero` F(0) = 0; `F_right_deriv_zero`
  the ONE-SIDED derivative within [0, inf) at 0 is 0 (true statement); `F_left_deriv_one` and `F_not_two_sided`:
  no two-sided derivative exists, because Lean's F equals s for s < 0 (sqrt s = 0 there). `Fq_zero_deriv`: the same
  for every `FirstPrinciples`' F_q. `lawStress_zero`: c1 F(s) g_ij + c2 F'(s) g_ij + c3 F'(s) A_i A_j (s = g A A,
  F' the one-sided derivative) vanishes at A = 0. `comoving_accel_zero`: u = (1, 0, 0, 0) has zero acceleration on
  flat FRW with ELV1's connection (Gamma^mu_00 = 0). The FORM of the law sector's stress tensor is CITED.
- F5 `share_const`: n_b a^3 = B0 > 0 (PREMISE) and a^3 n = N0 give n/n_b = N0/B0 at every time;
  `share_const_action`: along a solution of the tau equation for the record's f, n/n_b at t equals its value at 0.
  `total_density`: n_b + eps = (1 + X) n_b + K N0^2/(2 mu^2 a^6) with X = N0/B0, and p = K N0^2/(2 mu^2 a^6).
  `dust_conserved`: A1's `matter_conserved` for content B0/a^3 + X B0/a^3, pressure 0 (ELV1 `divT` = 0).
  `stiff_conserved`: the stiff part alone is conserved. `clock_conserved_full`: baryons + the clock's eps with its
  p (stiff part KEPT) along the tau solution: divT = 0. `toEinsteinFRW`: an A1 `EinsteinFRW` built with the stiff
  remainder dropped. `exact_content_remainder`: the exact content differs from its right-hand side by exactly
  K N0^2/(2 mu^2)/a^6 in density and in pressure.
- F6 (1/Mpc^2, c = 1): bracket K n = 4 pi G rho_cold/c^2 = (3/2)(H0/c)^2 Omega_cold <= 1.1e-7 for any
  H0 <= 80 km/s/Mpc and Omega_cold <= 1 (`Kn_bracket`; a generous physical bound, not a record value of K n).
  mu from `FPC1_A5.lean` (`muP9`, `muBBN`, `muKiDS`) and CAN1 `RECORD_CHECK.md` (mu_K = 1e9/Mpc at P9).
  `stiff_ratio_P9`: K n/(2 mu^2) < 1e-20 at mu = 1e9/Mpc (bound 5.5e-26); `stiff_ratio_BBN`: < 1e-20 at
  8.89e6/Mpc (bound 7.0e-22); `stiff_ratio_KiDS_not_small`: at 0.063/Mpc the ratio EXCEEDS 1e-6 for K n = 1e-8.

## What this replaces in the premise ledger

- CITED STEP `EinsteinFRW.matter_conserved` (separate conservation of the non-Lambda sector): now a THEOREM for the
  dust content (`dust_conserved`, used as the field in `toEinsteinFRW`), and for the full non-Lambda sector with the
  stiff part (`clock_conserved_full`). It rests on the baryon premise and on the tau equation of the reduced action.
- CITED STEP "the clock sector's stress on FRW is dust" (folded into `efe`'s right-hand side): now DERIVED in
  minisuperspace as dust PLUS a stiff remainder K N0^2/(2 mu^2 a^6); the cold term's energy and pressure come from
  the action's N and a slots, the law sector's scalar part vanishes at zero acceleration (F4).
- `EinsteinFRW` fields now theorems via `toEinsteinFRW`: `n` (= B0/a^3), `n'`, `dn`, `matter_conserved`.
- NOT replaced: `efe` (Einstein's equation; and its right-hand side DROPS the stiff remainder, which is an
  approximation with the size of F6, not an identity); the baryon premise n_b a^3 = B0; the covariant-to-minisuperspace
  reduction L = N a^3 f(tau'/N); the form of the law sector's stress tensor; the identification of the clock's leaf
  normal with ELV1's comoving u; the background functions and their derivatives; G > 0, X >= 0, a(0) = 1; the value
  of X (5.41, FITTED).

## Departures

- n is defined as the conjugate momentum density (1/a^3) dL/dtau'; n = f'(Q) is a theorem (`nF_eq`), not the
  definition the brief wrote.
- F4: the two-sided derivative statement is FALSE for Lean's F (left derivative 1); the one-sided one is proved and
  used. F' in the stress template is `derivWithin F (Ici 0)`.
- F5: no `EinsteinFRW` with the EXACT content can be built, because A1's structure has zero non-Lambda pressure; the
  built one drops the stiff part and the dropped piece is stated as a theorem (`exact_content_remainder`).
- F6: the 1e-20 statement holds at P9 and at the BBN floor, NOT at the KiDS-host ceiling (ratio up to ~1.4e-5).
  Not in Lean, hand arithmetic: at mu = 1.72 H0/c (a value in the deepseek_push ONESHOT file) with
  Omega_cold = 0.265 the ratio is (3/4) Omega_cold/1.72^2 ~ 0.067, i.e. not small.
- `share_const_action` and `clock_conserved_full` do not need mu > 0, K > 0; those hypotheses were dropped.
- Only the tau and the N = 1 slot partials are used; the N equation (Hamiltonian constraint) is not used; Friedmann
  still comes from Einstein's equation (A1).

## Reproduction

`bash build_a10.sh <temp dir>`: builds FPC1, FPC1_A1, FPC1_A10 from source (LEAN_NUM_THREADS=2; lean binary called
directly, LEAN_PATH = temp dir + lake's path), writes `fpc1_a10_axioms.out`, runs the twins into
`fpc1_a10_mutate.out`. No ChainCert, no bare Mathlib import, `lakefile.toml` untouched.
