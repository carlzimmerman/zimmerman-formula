# TDK1 RESULT: a tidal (Weyl) keyed stiffness (2026-11-24)

Scratch theory lane, untracked (commit freeze until Gaia DR4). Nothing committed or pushed. Nothing downloaded. No
existing file edited. Criteria `FROZEN_CRITERIA.md`, sha256
9b1215544727332013fe1b3b58368de5fcae64f17069146ea0376e38817e1513, frozen 2026-11-24T13:48:42Z (UTC), after
INVENTORY.md and before any script or number. Not blind (disclosed). A0 is an implementation note written before the
numbers. A1 is POST HOC: two known answers failed (alt rho_DE; sigma8 0.845 against a line of 0.84). No word changes.
Cold dark energy is a gravitating field component, never a particle. Footings canonical a0 = 9.3603e-11 / alt
1.1312e-10 m/s^2, never pooled. Every word is the same on both footings.

## 1. Words

| test | canonical | alt |
|---|---|---|
| **Lane** | **FAILS COSMOLOGY**; also **FAILS AT THE SUPPLY WALL**; the covariant form is UNHEALTHY | same |
| Already closed? | **NO, not literally.** Unlike the closed density keys, E_ij vanishes on FRW. In spherical symmetry it is a key on rho_bar_enc - rho of the total field (FA2 C6 said so on paper) | same |
| T1 covariant form (C) | **UNHEALTHY** (Ostrogradsky ghost; complex frequencies for k > 1/(2 ell)) | same |
| T1 khronon-frame form (H) | **NO OSTROGRADSKY** (spatial higher derivatives only) | same |
| T1 GW170817 | **FAILS LINEAR, SELF-SCREENED (AMPLITUDE-DEPENDENT)** for n = 1. For n >= 2 the FRW tensor action is GR's | same |
| T1 Solar System / PPN | **PASS** / inherits v3s | same |
| T2 cosmology | **FAILS COSMOLOGY**: gap +3.92 dex at z 3400, +24.62 at BBN | +3.88 / +24.58 |
| T3 galaxies | UNSCREENED INSIDE only with steepness n = 3-6 (a NEW CONSTANT) | same |
| T4 supply wall | **FAILS AT THE SUPPLY WALL**, 12 / 12 cells; the end of the law-on region is an HRE1 edge | 12 / 12 |
| T5 double counting | **NOT COUNTED ONCE**: no conversion term. The charge DISPERSES; if kept beside the law it DOUBLE COUNTS | same |
| MUTATE | M1, M2, M3 BITE. The Lean twin fails (3 errors) | same |

Hand estimates (before any number): T2 FAILS 95 % (gap +3 to +5 dex at z 3400, +23 to +27 at BBN); T4 FAILS 92 %;
r_W 1.5-4 r_ta 75 %; n >~ 4 70 %. All came out as estimated.

## 2. The construction (T1)

- Action term (replaces v3s's 2 K(Q)): (c^3/16 pi G) Int sqrt(-g) 2 mu_0^2 f(q) (Q-1)^2.
  - q = sqrt(E_ab E^ab) / (4 pi G rho_DE), with E_ab = C_acbd n^c n^d in the khronon frame.
  - f = 1/(1 + q^(2n)); mu_0 = 8.89e6 per Mpc.
  - No new dimensional constant. The steepness n is new if n > 1.
- Sympy, 13 residuals, all 0 (`tdk1_derive.out`):
  - flat FRW Weyl = 0, and W_H = 0 on FRW;
  - point mass: W = 6 G^2 M^2 / r^6;
  - spherical: W = (2/3)(g' - g/r)^2 and g' - g/r = 4 pi G (rho - rho_bar_enc);
  - TT: E_xx = -h_tt/2; on shell c^2 R3_xx = E_xx.
- **Form (C), the covariant Weyl.** The TT Lagrangian a(h_t^2/c^2 - h_z^2) - (b/2) h_tt^2 has d2L/dh_tt^2 = -b != 0.
  - That is an Ostrogradsky mode: a branch with w^2 -> c^2/ell^2 as k -> 0.
  - w^2 turns complex for k > 1/(2 ell).
  - Here ell = sqrt(2) (rho_cold / rho_DE) / mu_0 = 0.062 pc (sympy closed form; same on both footings under A1).
    So the instability covers every scale below ~1 pc.
- **Form (H), the khronon-frame form.** W_H = |[R3_ij + K K_ij - K_ik K^k_j]^TF|^2 has no second time derivatives.
  - Its dispersion is w^2 = c^2 k^2 (1 + ell^2 k^2): superluminal, Lifshitz-type.
  - In the linear regime at 100 Hz, |c_T - 1| = 8e18 (n = 1).
  - A LIGO-amplitude wave switches the key itself: q_GW = 5.7e18 at the observer (h = 1e-22). So GW170817 is passed
    only through a nonlinear, amplitude-dependent self-screen, which is not computed here.
  - For n >= 2, f'(0) = 0, so the FRW tensor action is GR's. f' != 0 only in the q ~ 1 shells near r_W.
- **Solar System.** q = 2.3e19 at 9.58 AU (the Sun alone). The Galactic tide at the Sun gives q = 3e5.
  - mu_K <= 4e-13 per Mpc, against the Saturn line of 6.22e3: PASS.
  - The extra metric stress is at most n times the K term's own (|u f'/f| <= n), so PPN is v3s's.

## 3. T2: why it fails cosmology (decisive)

FRW has E = 0, but its perturbations do not. In linear theory |E| ~ 4 pi G rho_bar delta, and rho_bar / rho_DE grows as
(1+z)^3-4.

Lower bounds (radiation-era closed form, modes with k tau <= pi only, a tau = 2/H at z 3400 / 1100; 1 % volume quantile):

| epoch | rho_tot / rho_DE | q_rms | q_01 |
|---|---|---|---|
| BBN (z 4.3e8) | 4.6e30 | 2.8e26 | 9.2e25 |
| z 3400 | 3.6e10 | 5.4e5 | 1.8e5 |
| z 1100 | 8.1e8 | 1.2e4 | 4.1e3 |
| z 47 (reported) | 5.1e4 | 2.1e3 | 7.1e2 |
| z 2.5 forest (reported) | 19.8 | 30 | 9.9 |
| z 0, k < 1 h/Mpc (reported) | 0.46 | 0.73 | 0.24 |

Alt (A1) values agree to better than 0.2 %.

So at the threshold (4 pi G rho_DE)^2 the key is law-on (mu_K -> 0) in more than 99 % of the volume at recombination,
at z 3400 and at BBN. The forest at z 2.5 is law-on too. That is the opposite of W1.

**Window lemma.** Lean W1 and W2 prove it. Take any nonincreasing f and any threshold. Then "stiff at the early epoch"
and "law-on in galaxies" can both hold only if q_early < q_galaxies. The threshold scales out.

- The law-on set: KiDS at R_k, 100 and 300 kpc in every cell, both of which need mu_K <= 1.00 / 0.765.
  Its smallest q is 21.8 (canonical) / 24.0 (alt).
- Gap = log10(q_01 / q_law,min): **+3.92 / +3.88 dex at z 3400 and +24.62 / +24.58 dex at BBN**.
- Even against the largest galaxy q (generous): +1.80 / +1.76 and +22.5.
- No threshold and no monotone f opens it. A threshold keyed to the local background is either a density-contrast key
  (K3: FAILS AT H7 / H9) or a theta key (W / H^4: TK1, closed).

## 4. T3 and T4: galaxies and the supply wall

Per cell (law-S field of the baryons, RRG1 cells, log M_b 9.4 / 10.45 / 11.5, z 0 / 0.3, k 2 / 3; A1):

| | canonical | alt |
|---|---|---|
| x_W = r_W / r_M | 216-723 | 249-834 |
| r_W | 1.40-4.69 Mpc | 1.47-4.92 Mpc |
| r_W / R_k | 22-52 | 23-55 |
| r_W / r_ta | 2.08-3.84 | 2.18-4.03 |
| q at 300 kpc | 22-257 | 24-280 |
| mu_K at 300 kpc, n = 1 | 3.5e4-4.1e5 per Mpc (screened) | similar |
| least n with mu_K <= KiDS line | 3-6 | 3-6 |
| charge the law needs to min(r_W, r_ta) | 83.6-231.8 M_b | 91.9-254.9 M_b |
| charge the law needs to r_W | 216-723 M_b | 249-833 M_b |
| supply (fair share per kept baryon) | 59.49 | 59.50 |
| static P(r_W) / P(R_k) | 0.020-0.048 (not 0) | 0.019-0.045 |

- With n = 1 the KiDS region is screened. With n = 3-6 the key is unscreened inside, and the law-on region reaches
  2-4 r_ta. The threshold x 100 (M1) brings r_W to about r_ta, as the brief guessed.
- **Supply wall.** The law-on region needs more charge than the patch supplies in 12 / 12 cells on each footing:
  84-255 M_b even if it stopped at turnaround, and 216-833 M_b to r_W. Lean S2: x >= 60 implies the law's charge
  exceeds 59.5.
- **Edge.** The static held P obeys K P = a0 g/(a0 + |g|), and mu_K is absent (HRE1 (c); sympy d/d mu_K = 0). So
  restoring mu_K at r_W does not end the held region. P(r_W) is 2-5 % of P(R_k), not 0.
  - The region ends only through an HRE1 edge, which needs negative charge (closed, MBS1 D2), or it runs on as the
    law's tail, whose demand has no bound.
  - The Weyl key cannot make a static, edge-free solution. HRE1 E3 already proved this for any mu_K key; this lane
    computes the instance.

## 5. T5 and MUTATE

- **T5.** S_TDK only changes a coefficient. It has no term that moves the dust part (mu_K^2 h/K) into div P.
  - Inside r_W, mu_K -> 0. Either the offset h blows up and the charge disperses (CPF1 (b2), MBS1 (iii)), or the dust
    is held beside the law.
  - Held beside the law, it is D-a. DEC1 carried: SHP1 R1 0.263 / 0.310 dex against 0.10, FAIL.
- **M1 (threshold x 100).** x_W x 0.317 (deep prediction 0.316); window gap unchanged; q_01 down exactly 1 dex. BITES
  as predicted; the word is unchanged.
- **M2 (the closed density key).** ALREADY CLOSED (A.R33 / SLR2b K4 class); window gap +9.4 dex. BITES.
- **M3 (f flipped).** The early side is met, but the galaxies are screened (mu_K = 8.89e6 per Mpc at 300 kpc). BITES.
  It trades one wall for the other.
- **Lean.** `TDK1.lean` (window lemma, instance, spherical tidal identity, supply bound): exit 0. The twin fails with 3
  errors.

## 6. Known answers and limits

- **Known answers.** Sympy, 13 / 13 zero. KA3 Xlaw(x_ta) = 83.58-254.88 (the brief's 84-255).
  - KA4 Omega_DE = 0.6845 on canonical. Alt FAILS as frozen at 1.0000; the A1 fix gives 0.6845.
  - KA5 sigma8 = 0.845 against the line 0.84: FAILS AS FROZEN. It enters only reported rows.
  - KA7: the deep closed form x_W matches the bisection to 0.1 %.
- **Limits.**
  - Spherical, point-mass baryons, law-S field. Neighbours and the cosmic web's tide are ignored; at z 0 the web's q is
    already ~0.2-0.7.
  - The radiation-era q uses the radiation-era closed form and a horizon-only lower bound. Silk damping and
    free-streaming would only add modes below the k tau <= 1e3 value.
  - The GW self-screen and the nonlinear (H) dynamics are not computed.
  - New constants: n (3-6 needed). The threshold adds none.
- **Compute.** Each step under 5 s, plus about 30 s of Lean. Re-run commands are in `run_commands.txt`. A re-run of
  the graded numbers is identical apart from timing lines.

Adopts nothing. Nothing committed. kappa = 1/2 FITTED; not theory closed.
