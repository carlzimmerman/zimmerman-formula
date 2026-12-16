# BHE1: the entropy of the black hole whose surface gravity is a0 (frozen criteria)

Committed alone, before any script or number in this folder.

## Question

The record's 32-pi puzzle (sonnet55_push/puzzle_32pi/README.md) shows that the Schwarzschild hole with surface gravity
kappa_s = a0, with a0 = (1/2) c sqrt(G rho_Lambda), has horizon area A with A Lambda = 32 pi^2. The audit QW5_STRONG_AUDIT
(qwen_4_push/AGENTS_2026_12_12/QW5_STRONG_AUDIT/REPORT.md) shows that no Schwarzschild-de Sitter (SdS) horizon reaches that
area, and that the SdS black hole with surface gravity a0 is a near-Nariai hole with A Lambda = 10.2973.

This lane states the entropy consequences, which the record does not yet carry, and certifies the algebra.

## What is computed (units G = c = hbar = k_B = 1 for the algebra; SI for the numbers)

E1. Bekenstein-Hawking entropy of the Schwarzschild a0 hole, S_a0 = A/4, against the de Sitter entropy S_dS = 3 pi/Lambda.
    Expected from the algebra: S_a0/S_dS = 8 pi/3 exactly on the canonical footing; 8 pi Omega_Lambda/3 on the alt footing
    (a0_alt = c H0/sqrt(32 pi/3)).
E2. Its radius against the de Sitter radius L = sqrt(3/Lambda) and the Nariai radius r_N = 1/sqrt(Lambda).
E3. Bounds over SdS (M >= 0): every horizon has A Lambda <= 12 pi; every black-hole horizon (f'(r) >= 0) has A Lambda <= 4 pi.
E4. The SdS black hole with surface gravity a0: x = r_b sqrt(Lambda) solves x^2 + 2 k x - 1 = 0 with k = a0/(c^2 sqrt(Lambda));
    its M/M_Nariai, A Lambda and S_b/S_dS = x^2/3. Must reproduce QW5's canonical numbers (x = 0.9052257, M/M_N = 0.9869524,
    A Lambda = 10.297306) to 1e-6, or the lane is VOID.
E5. SI values on both footings: Lambda, L, r_N, the Schwarzschild a0 hole's r_s, M and S, and S_dS.

## Words

- CERTIFIED if: E1-E4 hold on both footings, the Lean certificate (theorems for E1, E3, the Schwarzschild radius relation
  r_s^2 Lambda = 8 pi, the alt scaling, the near-Nariai root x < 1) compiles with no sorry, and the mutated twin (every
  theorem negated) fails to compile.
- VOID if: E4 does not reproduce QW5, or the Lean twin compiles.
- Otherwise FAILED, reported as such.

## Inputs

Planck 2018: H0 = 67.4 km/s/Mpc, Omega_Lambda = 0.6847; CODATA G, c, hbar. Canonical a0 = (1/2) c sqrt(G rho_Lambda);
alt a0 = c H0 / sqrt(32 pi/3). Footings never pooled.

## Status lines

Information only. The object is a bookkeeping device for the posit "the vacuum length c/sqrt(G rho_Lambda) is a horizon";
no claim that such a hole exists. kappa = 1/2 FITTED (the posit is equivalent to it, KFP1). Adopts nothing; changes no gate word.
