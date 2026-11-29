# NDT1 RESULT: the negative-dust tail. Is the static truncated held halo admissible? (2026-11-23)

Scratch theory lane, untracked (commit freeze until Gaia DR4). Nothing committed or pushed. Nothing downloaded. No
existing file edited. Criteria `FROZEN_CRITERIA.md`, sha256
7cd5db4f579bf6210b47f58ba3472d0716bb42432eac68799cfb4ca66100d14d, frozen 2026-11-23T05:10:57Z (UTC), after INVENTORY.md
and before any script or number. Not blind (disclosed). One amendment, A1, POST HOC: the criteria named the wrong limit
for known answer KA6, so the stability words are NO VERDICT as frozen. Cold dark energy is a gravitating field component,
never a particle. Footings canonical a0 = 9.3603e-11 / alt 1.1312e-10 m/s^2, never pooled. Every word is the same on
both footings.

## 1. Words

| question | word (canonical = alt) |
|---|---|
| **Lane** | **NOT STATIC.** The tail is not a static solution of the action. It is static only with a tuned mu_K(r), which is a closed key. Its outer end is an HRE1 edge again |
| **MBS1 D2 regrade** | **ALREADY CLOSED, now by physics** (not static; the join is an HRE1 edge). The amount reason is much narrower with CLA2's supply, but it still stands at 100 kpc and at 300 kpc |
| N1 what gravitates | **GRAVITATES AS THE TOTAL CHARGE N.** The negative dust part cancels the phantom gravitationally |
| N1 meaning of "negative charge" | **NEGATIVE ENERGY DENSITY OF THE K SECTOR (Q < 1)**: both the sign of Q - 1 and the sign of the energy |
| N2 R-A (the action's mu_K) | **NOT STATIC (ACTION AS WRITTEN)**, in every cell |
| N2 R-T (tuned mu_K(r)) | EXISTS WITH TUNED mu_K. That profile is keyed on depth and own charge, both closed keys (MBS1 R1/R8) |
| N3a energy conditions | **TOTAL PASSES WEC AND NEC** (SEC too). DEC fails, by up to 11 %. The K sector alone violates WEC and NEC |
| N3b stability | **NO VERDICT** as frozen (A1). POST HOC: the rule-5 tail is NEUTRAL |
| N3d join to the background | **JOIN IS AN HRE1 EDGE** |
| N4 amount at 100 kpc (S1, KiDS cells) | **STANDS**: min 0.759 (canonical), 0.693 (alt); the line is 0.794 |
| N4 amount at 300 kpc | STANDS: min 0.260 / 0.237 |
| N4 KiDS P2 (T0, S1, z 0.3) | **FAIL**: 1.40-1.49 dex (canonical, 44-47 of 59 over); 1.44-1.53 dex (alt, 45-48 of 59) |
| MUTATE | MT1 BITES. MT2 DOES NOT BITE AS FROZEN (see section 6). MT3 BITES (POST HOC reading). Lean twin fails on both theorems |
| Known answers | KA1-KA5 PASS. KA6 as frozen FAILS (A1); the corrected limit passes |

## 2. N1: what gravitates (sympy residuals 0; Lean 9 theorems, exit 0)

- C1. A direct variation of the K(Q) term reproduces QX17's T^Q_mn on all 16 components, for a generic timelike clock.
- C2. rho_K = (mu_K^2/2K)(Q^2 - 1) = mu_K^2 (Q-1)/K + L_K, and p_K = L_K = mu_K^2 (Q-1)^2/(2K).
  - So rho_K < 0 exactly when Q < 1 (Lean K2).
  - rho_K + p_K = (mu_K^2/K) Q (Q-1) < 0 for 0 < Q < 1 (Lean K3).
  - On its own the K sector has c_s^2 = (Q-1)/Q, which is negative for Q < 1.
- C3. Summing T^Q + T^W + T^P in the static frame gives:
  - rho = N_tot + L_K + W
  - p_r = L_K - W
  - p_t = L_K - W + |P||A|
  - N_tot = mu_K^2 (Q-1)/K + div P. KA1 reproduces QX17 K5.
- So the Poisson source is rho_b + N_tot. It is not div P alone, and it is not the quadratic energy, which is 2.4e-7 to
  3.0e-7 of |N_dust| c^2 at R_s. Negative charge means Q < 1, and that is negative K-sector energy density.

## 3. N2: the tail (T0 = rule 5, supply S1 = CLA2 medians; 12 cells per footing)

| quantity | canonical | alt |
|---|---|---|
| R_s (law held inside) | 24-130 kpc | 22-118 kpc |
| tail dust charge, R_s to r_ta | -0.990 to -0.996 M_b | -0.992 to -0.996 M_b |
| N_dust / Nbar at R_s | -121 to -451 | -161 to -600 |
| N_dust / Nbar at r_ta | -5.4e-4 to -1.2e-3 | -4.4e-4 to -1.0e-3 |
| Q - 1 at R_s (mu_out) / background Qbar - 1 | -3.9e-20 to -2.0e-19 / +2.6e-22 to +5.6e-22 | -5.2e-20 to -2.6e-19 / same |
| M_eff at 100 kpc / law | 0.25-1.00 | 0.23-1.00 |
| M_eff at r_ta / law | 0.067-0.099 | 0.061-0.090 |

- The tail holds about -1 M_b of dust. That is the polarization charge the slaved field gains between S and 1 + S.
- At R_s the clock offset is tiny in absolute terms. But it has the opposite sign to the background's, and it is
  120-600 times larger. Locally the clock is not a small perturbation of the background.
- **R-A, the action.** A static region (v = 0) needs h = C - Phi, so N_dust = m (C - Phi), and therefore
  N_dust' = -m g < 0 for any constant m >= 0.
  - The rule-5 tail has N_dust rising outward in every cell, from about -2 M^2/(K r (r^2+M)^2) toward 0.
  - So no constant mu_K works: not mu_out, not mu_in, not any other value.
  - In a stiff region (mu_out) a slaved P would also need |N_dust'| = m_out g. The tail supplies at most 1.3e-9 of that.
- **R-T, a tuned profile.** mu_K(r) = sqrt(K |N_dust|/(Phi - C)) runs from 0.004 to 55 per Mpc.
  - That is 1e-10 to 6e-6 of mu_out, and above mu_in max (1.00 / 0.765) in the inner tail.
  - It depends on the local depth and the local own charge. Both are closed keys.
- Supply S2 (CLA2 P1 post hoc, 9.4: 0.66-0.81) and S3 (reference layout) give the same words. The tail charge is
  -0.990 to -0.996 M_b in every reading.

## 4. N3: physical admissibility

- **(a) Energy conditions.** The total dark sector satisfies WEC and NEC in every cell, both with m_out and with the tuned
  m. In T0, N_tot = 0, so rho = L_K + W > 0 and rho + p_r = 2 L_K >= 0. SEC also passes.
  - DEC fails: p_t exceeds rho by up to 11 %, because the field stress |P||A| is larger than 2W.
  - The K sector alone carries negative energy (WEC and NEC both fail), cancelled by div P.
- **(b) Stability.**
  - Exact (sympy, Lean S1): with N_tot held fixed, delta h = 0. So the dust part cannot be perturbed on its own. The
    linear modes are those of the total charge: omega^2 = -K N0 [mu^2 - s(2-s) k^2]/[mu^2 + (1-s)^2 k^2], with N0 = N_tot.
  - As frozen the stability word is NO VERDICT, because the stated KA6 limit was wrong (A1).
  - POST HOC readings:
    - The rule-5 tail has N_tot = 0, so omega^2 = 0 identically: NEUTRAL.
    - Outer reference dust held at rest (T1) is ordinary Jeans-unstable, t_grow 0.39-0.75 Gyr.
    - The dust alone (MT3, P decoupled) is gradient-unstable, t_grow 0.10-0.55 Gyr.
    - So the coupling to P is what removes the negative dust's own instability.
- **(c) Not static.** v = 0 does not solve the dust's Euler equation with any constant mu_K, as section 3 shows. It
  needs the tuned, closed-key profile.
- **(d) Join.** The background falls in with mu_K = mu_out, and there P is killed within 0.11 pc. So the tail's outer
  end is a surface where P -> 0 while M > 0, which is HRE1 T-S again.
  - A static join needs a total layer of -(1+S) = -6.9 to -19.1 M_b, which leaves zero exterior mass.
  - Otherwise the join falls (HRE2).
  - The tail does not remove the edge. It moves the edge out to the join.

## 5. N4: reopening MBS1 D2 with CLA2's supply

- **Which closure reason changes.** CPF1 A2's amount used the law-dominated clock's <= 1.727 M_b. With CLA2's supply
  (D 0.77-1.02 of the law's demand at R_k), the exterior at 100 kpc rises from CPF1's 0.226-0.281 to 0.76-1.00 of the
  law (canonical) and 0.69-1.00 (alt) in the KiDS cells (log M_b 10.7 / 10.9). KA4 reproduces CPF1's numbers.
- **It still stands under S1:**
  - 100 kpc: min 0.759 / 0.693, against 0.794.
  - 300 kpc: 0.260 / 0.237.
  - H9 radius form: R_s/R_fold = 0.54-0.67 / 0.49-0.61, against E4 = 1.004 / 1.050.
  - At log M_b 9.4 it is 0.25-0.37 at 100 kpc.
- **What lifts it, and only partly.** The reference supply S3 lifts it at 100 kpc (0.970 / 0.886). So does T1, with the
  outer reference dust counted: 0.995 / 0.910 at 100 kpc, and 0.819 / 0.746 at 300 kpc.
- **KiDS (PD1's line, 59 points).**
  - T0 fails by 1.40-1.53 dex. That matches rule 5's known P2 failure; PD1's basin share gave 1.34 / 1.39.
  - T1 fails by 0.66-0.70 dex.
  - The truncated profile is short at 1-3 Mpc in every reading.
- **So D2 is closed by physics** (sections 3-4), whatever the amount. The amount reason is weaker than CPF1 stated, but
  it is not lifted under the graded supply.

## 6. MUTATE, checks, hand estimates

- **MT1** (A+ forced): every T0 cell has min N_dust < 0. The A+ static tail is the law's own tail, M(r_ta) = 1 + X_law to
  5e-15, so no truncation exists. BITES.
- **MT2** (supply x 0.3): the 100 kpc ratio falls 0.759 -> 0.286 (canonical) and 0.693 -> 0.261 (alt), and S3 flips
  LIFTED -> STANDS. But the graded S1 word was already STANDS, so as frozen the word does not flip: DOES NOT BITE AS FROZEN.
- **MT3**: BITES (POST HOC reading).
- **Lean twin** (false K2 with Q > 1, false S2 with N0 < 0): fails, 2 errors.
- **Independent SI check** (ndt1_check.py, separate code): N_dust/Nbar at R_s, the tail charge and the 100 kpc ratio agree
  to 1e-5 in two cells.
- **Re-run**: identical JSON apart from timing.
- **Hand estimates.** Hits: N1, R-A, R-T, total WEC/NEC, DEC fails, T0 neutral, MT3, the join, 300 kpc stands, KiDS
  T0 fails, lane NOT STATIC, D2 closed. Misses: |N_dust|/Nbar at R_s (estimated 1-30; it is 120-600) and the amount at
  100 kpc (estimated LIFTED 65 %; it STANDS narrowly).

## 7. Limits and caveats

- Newtonian and spherical, with point-mass baryons. The gamma_L terms are dropped (gamma_L Pi_+ <= 1e-10, QX17).
- The stability analysis is local WKB about a uniform background.
- CLA2 is NO VERDICT as a lane. Its medians rest on 3-4 halos per mass. The KiDS masses use the 10.45 value held flat.
- T1 places the reference dust at rest, which is not the physical infall. It is reported, never graded.
- Compute: sympy 0.5 s; numbers 23 s per run; Lean 30 s; memory < 0.3 GB.

Files: INVENTORY.md, FROZEN_CRITERIA.md, FROZEN_SHA256.txt, AMENDMENTS.md, ndt1_derive.py/.out/.json,
ndt1_numbers.py/.out/.json (+ _MT2), ndt1_check.py/.out/.json, ndt1_grade.py/.out/.json, NDT1.lean, NDT1_MUTATE.lean,
compile.txt, compile_MUTATE.txt, run_commands.txt.

Adopts nothing. Nothing committed. The data are not said to favour the framework over LCDM. Cold dark energy is a
gravitating field component, never a particle. kappa = 1/2 FITTED; not theory closed.
