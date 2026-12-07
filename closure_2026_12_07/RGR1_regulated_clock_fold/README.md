# RGR1 RESULT: the Horava-type (div a)^2 regulator does not cure form B's clock. It does not disperse on Minkowski, no regulator stops the fold at its bound, and the count stays 3

A TEST lane covering the outside model's closure-plan steps 13-15. Adopts nothing. kappa = 1/2 and 5.41 FITTED.
Form B (RTS1), rule 6 and P9 stay ADOPTED. Footings never pooled: every word is scale-free in a0. Numbers that depend on
a0 are printed canonical / alt. Cold dark energy is a gravitating field component, never a particle.

## The three words

| step | word (as frozen) | one line |
|---|---|---|
| **(a)** C2 / +(alpha/2)(div a)^2 re-graded | **C2 FAILS (A-UV, A-STATIC)**; DISPERSION ON MINKOWSKI: **NONE**; the outside model's dispersion formula: **CLAIM HOLDS** | 3 DOF, no ghost, positive UV sign where rho0 > 0, and the static law is untouched at every galactic radius. On Minkowski omega^2 = 0 identically, so there is no dispersion. Both FAILS are weak (next section). |
| **(b)** GDS1's missing stage 3, 1+1D fold | **FOLDS** for (i) C1 at beta_max(P9), (ii) C2 at l = 38.6 um, (iii) both. Flux cap **not reached** | The fold time is unchanged to every printed digit on the zero-charge and the charged stream: 0.502976 and 0.502983 against X14's 0.5. All controls pass. |
| **(c)** unitary-gauge constraint count | **DONE AT DOF1's LEVEL: COUNT 3 HOLDS** (linear Dirac-Bergmann on Minkowski, both signs, with C1, with both); R3 nonlinear block (e2 > 0): **NO RANK CHANGE**. **Fully nonlinear constraint algebra: NOT DONE** | 18 or 16 primaries, 36 constraints, FC 12, SC 24 on every row, unchanged from DOF1. The lapse-velocity twin bites (count 4). |

Order on record:
1. Criteria and RECORD_CHECK alone: local 282acda9b1, origin 749c62bfba.
2. D1 alone: 6b0069f610 / b7288cfcf7.
3. D2 alone (code defect): 1b4b996159 / 6db0bde779.
4. This result.

Not blind: the hand guesses are in the criteria.

## (a) C2 inside GDS1's pipeline (`rgr1_symbolic.py`, `rgr1_symbolic.out`)

**Known answers:** KA1 (X3 B1-S), KA2 (X14 C1), KA3 (X14's own C2 omega^2 from its JSON, s = +1 and -1) and KA4 (GDS1's
product form) all reproduce with residual 0. The PN representative is X14's C2 with alpha = l^2, graded at s = +1:

    omega^2 = K rho0 [M alpha k^4 + (M - 1) k^2 - M mu_K^2] / [(k^2 + M mu_K^2)(1 + alpha k^2)]      (Theta 0)

| item | result |
|---|---|
| A-DOF | 1 omega^2 root + 2 tensor = **3**; no time derivative |
| A-GHOST | **NO GHOST**: 1 + alpha k^2 has no real zero (s = -1 has its pole at k = 1/l: the MUTATE) |
| A-CLAIM | **HOLDS**: at M = 1, omega^2 / rho0 = K (alpha k^4 - mu_K^2) / [(k^2 + mu_K^2)(1 + alpha k^2)] exactly; omega^2 -> rho0 K |
| (i) Minkowski, rho0 = 0, mu_K = 0 and P9 | **MARGINAL**: omega^2 = 0 at every k. rho0 multiplies everything, so the regulator cannot give the khronon a k^2 or k^4 branch. **No dispersion.** |
| (ii) FRW-like at P9, rho0 = 0.26 rho_crit | POSITIVE UV: omega^2 -> K rho0, a constant (zero group speed). IR band k < (mu_K^2/alpha)^(1/4) = 2.9e-5 /m (35 km); largest rate 0.6245 H0, equal to the baseline (Jeans-like). PASS |
| (iii) static MOND, rho0 > 0, M - 1 from 1e-6 to 10, mu_K = 0 and P9 | POSITIVE UV, rate = baseline on every row. PASS |
| (iii) static MOND, rho0 < 0 | NEGATIVE UV, bounded in k. C2 raises the band's supremum from K\|rho0\|(M - 1) to K\|rho0\| M. That is above max(H0, baseline) only at M - 1 = 10: 2.071 H0 against 1.975 H0. **FAILS as frozen on those 2 rows** |
| A-STATIC | Point-mass field g/g_N = 1 - (1 + r/l) e^{-r/l} (residual 0), a Yukawa with alpha_Y = -1 and lambda = l. The clock's static EL is untouched. **LAW MOVED as frozen**: 31 e^-30 = 2.9e-12 exceeds the frozen 1e-12 at r = 30 l |
| A-ISL | l <= 38.6 um (Lee et al. 2020, 95 %), alpha <= 1.49e-9 m^2. Kapner 2007: 56 um. The outside model's 50 um is 1.3 x looser |

**Reading the two FAILS, verified by hand.**
- **A-UV.** The supremum of C2's factor is M, approached as k -> oo. The numerator is below
  M (k^2 + M mu^2)(1 + alpha k^2) for every k, so the rate for rho0 < 0 is sqrt(K |rho0| M) and the baseline's is
  sqrt(K |rho0| (M - 1)). The fail is a bounded rate raised by sqrt(M / (M - 1)), not a Hadamard instability. It
  needs negative charge, which DOF1 says I0 >= 0 excludes; that does not change the word.
- **A-STATIC.** The threshold was mis-set in my criteria. The deviation is below 1e-12 for r >= 33 l, and at
  0.1 kpc r/l = 8.0e22, so the SPARC shift is 0 dex to e^-8e22.

So the frozen word is FAILS, but neither fail is a physics failure of the regulator. The physics answer is:
- C2 is healthy where the charge is non-negative.
- It does not disperse on Minkowski.
- It leaves the static law exact at every galactic radius.

**Information, the outside chain (C2 + GDS's D together).** omega^2 = (rho0 + D k^4/K) x [C2 factor], residual 0.
- On Minkowski at P9: omega^2 = D k^4 (alpha k^4 - mu_K^2) / [(k^2 + mu_K^2)(1 + alpha k^2)].
- This does disperse (omega^2 / k^4 -> D at large k), and GDS1's unbounded band becomes bounded below the 35 km edge.
- Keeping that band's rate <= H0 at l = 38.6 um needs D <= 14.0 m^4/s^2, i.e. l_xi = sqrt(D)/c <= 1.25e-8 m.

**MUTATE** (s -> -1, `rgr1_symbolic_MUTATE.out`): A-GHOST reads POLE, A-CLAIM WRONG, A-UV FAILS on the rho0 > 0 rows,
exit 1. It bites.

## (b) The 1+1D fold (`rgr1_fold.py`, `rgr1_fold.out`, `rgr1_fold.json`)

**Solver.** The record has no form-B 1+1D solver (RECORD_CHECK). X14's folds are closed forms; CQ6 is v3s's P(X) dust.
RGR1 integrates X14's own F1c planar label system (Theta = 0, mu_K = 0):

    x_tt = U(K P) - K P - K [Sigma_b(<x) - Sigma_b/2]
    D_t S = (B/K) v_zz        (C1)
    E_l kernel                (C2)

- Fold units: K = 1, g = 1, w = 1, a0 = 1.
- Slab thickness 2e-3. Labels on [-3, 3]. RK4 with dt = 2.5e-4.
- In physical units w = 68.75 km/s:
  - B_fold(P9) = 9.55e-19;
  - l_fold(38.6 um) = 7.6e-25 / 9.2e-25 (canonical / alt; the larger was used).
- mu_K = 0 is the case most favourable to regularisation (criteria; the P9 factor is <= the mu_K = 0 factor at every
  k). So a fold at mu_K = 0 is a fold at P9 in linear theory.

**Controls (all PASS):**

| control | result |
|---|---|
| K0 | the zero-charge control folds at 0.502976 against X14's tau_f = 0.5 (0.6 %) |
| K0c | the charged control (rho_tau0 = 1/6, \|K P\| up to 0.5 a0) folds at 0.502983 |
| K1 | charge is conserved exactly |
| K2 | ladder: N 3000 -> 6000 changes the times by 2.1e-6; dt -> dt/2 by 2.3e-5; words identical |
| PC | a planted 2w isothermal pressure stops the charged fold through t = 1.5, so the solver can see regularisation |
| MUTATE | the pressure sign flipped: PC fails (NONFINITE at 0.0035), exit 1 |

**Graded (N 6000):**

| run | zero-charge stream | charged stream | word |
|---|---|---|---|
| (i) C1 at beta_max(P9) = 1.005e-25 | FOLDS 0.502976 | FOLDS 0.502983 | **FOLDS** |
| (ii) C2 at l = 38.6 um | FOLDS (identical) | FOLDS (identical) | **FOLDS** |
| (iii) both | FOLDS (identical) | FOLDS (identical) | **FOLDS** |

**Saturation.** max |K P| / a0 stays at its initial 0.5 (charged) and 0 (zero charge): **the cap is not reached.** The
regulators at their bounds change nothing to the printed digits: C1 carries c_A^2 = B (M - 1) ~ 1e-18 w^2, and C2 acts
on 1e-24 of the fold length.

**Information rungs** (not graded, N 6000 only, no ladder):
- **C1, B = 1e-2 and B = 1: SATURATE.** At B = 1e-2 this happens at t = 0.56 / 0.55. At B = 1 it happens at
  t = 0.0046 / 0.0044.
  - Cause: the C1 flux D_t S = (B/K) v_zz is driven at the slab's edges, where v_zz ~ 1/h.
  - The generated column reaches the cap |K P| = a0 there.
  - This scales with the slab thickness and is not converged.
- **C1, B = 1e2 and X14's pre-P9 beta_max(0.1 per Mpc) (B_fold = 95.5): REGULARISED** through t = 1.5 on both streams,
  with max |K P| = 0.85 a0.
  - This is the X14 C1 window (c_A ~ 10 w), which X14B showed is empty at P9.
- **C2, l_fold = 1e-3, 1e-2, 1e-1: CROSSES LATE**, at 0.510, 0.558 and 0.805.
  - Even a regulator 10 % of the fold length only delays the fold, as X14 said ("sheet kick unchanged").

**D2.** The first run counted the clock's Newton self-force twice. Its output is kept as `rgr1_fold_run1_defect.out`.
D2's sentence "the early SATURATION of the C1 information rungs is that defect" is only half right:
- the fix moved B = 1e-2 from t = 0.32 to t = 0.56;
- B = 1 still saturates at t = 0.0046, for the slab-edge reason above.
The graded words are the same in both runs.

## (c) The constraint count (`rgr1_dof.py`, `rgr1_dof_lib.py` = DOF1's library + a marked block, `rgr1_dof.out`)

**Known answers (all PASS):**
- GR: 2.
- Khronometric (1/3, 1/5, 1/7): 3, with BPS c_s^2 = 75/92.
- Form B (a) mu_K = 0 and (c) P9: 3, with DOF1's constraint structure (18 prim, 36 cons, FC 12, SC 24).

**Graded rows** (k = 1, 2/3, 5/2; R1 Dirac = R2 determinant degree):

| row | count | constraints |
|---|---|---|
| +c2 e2 = +1: mu2 0 / 1, F'' 0 / 1 (4 rows) | **3** | 18 (16 at F'' > 0) prim, 36 cons, FC 12, SC 24 |
| +c2 e2 = -1: mu2 0 / 1 | 3 at the sampled k | as above |
| +c1 (lambda shift 1/3): mu2 0 / 1 | **3** | as above |
| +c2 + c1, P9 | **3** | as above |
| twin (d_t ln N)^2 | **4** (bites) | 16 prim, 32 cons, SC 20 |

Spectra at P9:
- e2 = +1 adds a non-propagating constraint factor (k^4 + 2k^2 + 2)^2 > 0.
- e2 = -1 gives (k^4 - 2k^2 - 2)^2, which vanishes at k^2 = 1 + sqrt 3. There the determinant is zero and the
  count jumps: the constraint-side twin of X14's s = -1 pole.
- The khronon stays omega = 0 (DOF1's Jordan pair) in every row. Neither regulator gives it a propagating branch on
  Minkowski, which agrees with (a).

**Sign identification.** The static Schur complement onto the lapse is V_eff(n) = -e2 k^4 / 2. The k^2 term vanishes on
form B's P = 0 Minkowski background (the alpha = 2 analogue, DOF1 KA3'). So the sign is identified through the
constraint factor instead:
- e2 > 0 in DOF1's convention, L = sqrt(-g)[R/(4K) + P.A - W + e2 (div a)^2 / (4K)], is the healthy sign;
- that is the outside model's literal +(alpha/2)(div a)^2 with alpha > 0.

**R3 (nonlinear frozen-coefficient (N, P) block).** The c2 term adds e2 |k|^4 / (2 K N0) to the N-N entry, so
S' = S + e2 k^4 / (2 K N0). For e2 > 0 every term is >= 0, so S' > 0 wherever DOF1's S > 0.
- **Run (D3).** `rgr1_dof.py`'s one symbolic simplify of the 4x4 identity ran past 2000 s. It was stopped by SIGTERM,
  and its handler wrote every finished Dirac row. `rgr1_r3.py` then checked the identity exactly at 200 rational
  points: worst residual 0.
- **Sweep, e2 > 0:** 20,000 points, S' <= 0 at 0, min 4.8e-8. **NO RANK CHANGE.**
- **Sweep, e2 < 0:** S' <= 0 at 7,575 of 20,000. That is the rank change of the wrong sign.
- The (c) word in `rgr1_r3.out` reads the Dirac rows as frozen.

**NOT DONE: the fully nonlinear constraint algebra on general backgrounds.** It would take:
1. The Hamiltonian of RTS1's full action with W(K|P|), the Pi^6 blend F and the regulator, in unitary gauge, on an
   arbitrary slice (not per Fourier mode).
2. The Poisson brackets of the lapse equation C_N, the P equation C_P and the n.P / lambda chain with each other and
   with H_i, with the regulator's fourth-order operator e2 Delta^2 inside C_N. That is a smeared-constraint
   calculation, the HKLG / BPS computation for non-projectable Horava gravity, adapted.
3. A proof that the (N, P) elliptic block stays invertible on every slice (its symbol is R3's S', but invertibility on
   a compact slice needs a global argument).
4. Checks at the switch surface and at |P| -> a0/K.

This is a paper-length calculation, not a sympy lane.

## Lean

`RGR1.lean`: 13 theorems, exit 0 (`RGR1_lean.out`). They cover:
- the C2 symbol signs and the s = -1 pole;
- the claimed factor below and above its edge;
- the rho0 < 0 supremum against the baseline;
- X14's tau_f = 1/2 and the charged criterion;
- the count 3;
- the R3 constraint factor, positive for e2 = +1 and changing sign for e2 = -1.

`RGR1_MUTATE.lean`: plants the s = -1 symbol as positive; exit 1.

## What this means for the outside model's plan

- **Step 13 (regulator):** +(alpha/2)(div a)^2 is X14's C2 at s = +1, and its formula is right. Because rho0
  multiplies the whole dispersion, it cannot give form B's khronon dispersion on Minkowski, and it cannot fix GDS1
  alone. It does bound GDS1's band when both are present, but only if the GDS length is <= 1.25e-8 m.
- **Step 14 (fold):** at their bounds neither C1 nor C2 nor both touch the fold or the cap. Only C1 at X14's pre-P9
  value regularises, and P9 closed that window (X14B).
- **Step 15 (count):** 3 holds with the regulators at DOF1's level.

## Open

- a P9 1+1D run with the screened hold;
- F4 spherical shells;
- PPN, GW speed and lensing with the regulators;
- the C1 slab-edge saturation at large B (resolution study);
- the full nonlinear constraint algebra.

kappa = 1/2 FITTED. Adopts nothing.
