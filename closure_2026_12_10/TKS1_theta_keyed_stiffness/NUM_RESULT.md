# TKS1 numbers result (N1-N5, known answers, MUTATE, beside rows)

Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.
Criteria: `FROZEN_CRITERIA.md` sections 1, 3, 4 (section 2 is the Lean agent's). Footings never pooled.

## Words (section 4, applied literally)

- `WORD: [canonical] NOT EVALUABLE (a known answer failed)`; `WORD: [alt] NOT EVALUABLE (a known answer failed)`.
- Only KA4 fails: 1.77e-8 relative against 1e-8, by eigensolver roundoff (absolute error 4.2e-7 = 1.6 eps ||A|| at the
  k = 0 mode, whose |rate^2| = W2 is 5e7 times smaller than ||A||_2 = 1.18e9 Gyr^-2). The same stencil applied to each
  grid Fourier mode reproduces the formula to 1.52e-9 (diagnostic added after the first run; tolerance unchanged).
- Every gate passes on both footings. Read with KA4 as the stencil check, the numbers support LAYOUT UNSTABLE, RATE
  GROWS WITH k on both footings (`CONDITIONAL` line in `tks1.out`, not a WORD line). The lane word is the lead's.

## N1 (sympy, `tks1_sympy.py` -> `tks1_sympy.out`, 34/34, every residual exactly 0)

- 1+1, arbitrary m and W, by the jet formula (also checked against sympy's `euler_equations`, which gives the same sign on all four):
  EL_rho = -S - K rho/m(theta_e); EL_P = S_x - W'(P); EL_Phi = Phi_xx/K - (rho_b + N);
  EL_theta = N_t + (N v)_x + Z_xx with Z = K rho^2 m'/(2 m^2), which equals m' S^2/(2K) on the lock.
- Constant m gives DJN1's forms (RESULT.md:30-31). The eom identity d_x(v_t + v v_x) = -K(rho_b + rho) + (W'' - K) P_x holds on shell.
- 3-D (theta_e = lap theta, vector P, arbitrary W(P1, P2, P3)): EL_theta = N_t + div(N grad theta + grad Z), so the flux is grad Z.
- (a) Exact linearisation about a uniform background (neutralising rho_b = -Nbar, W = K P^2/2, m''' kept and found to drop out):
  theta_e1,t = -K c N_1 with c = m0/(k^2 + m0), and N_1,t = -(Nbar - l2 k^2) theta_e1 with l2 = m2 Sbar^2/(2K).
- (b) Exact linear equations about a static held zone with general Sbar(x), Pbar(x) and W, then the WKB order count.
  Leading order is the frozen system. Dropped terms in the charge law are relative O(1/(kL)) (k^3: -2i m2 Sbar (A Sbar' + Sbar A')/K) and O(1/(kL)^2) or smaller.
  Dropped terms in the eom: -W'' R1, relative O(m0 W''^2/(K D k^2)) (the stiff limit), and W''' Pbar_x Q1, relative O(1/(kL)).
  D = W'' - K = K u(2-u)/(1-u)^2 > 0. The spherical reduction gives the N5 operator with W2 = (d acc/dq) q' = D Nbar.
- **No error found in the lead's derivation, signs included.** One reading note: section 1's "theta_1" in
  dN_t = -(Nbar - l2 k^2) theta_1 and in (a)/(b) is the divergence perturbation theta_e1. In terms of the phase
  perturbation T it reads dN_t = k^2 (Nbar - l2 k^2) T.

## Known answers

KA1 PASS (34/34 exactly 0). KA2 PASS: the point mass gives D Nbar = (2 g_N/r)(1 + g/a0) at 10/30/100 kpc, 3 masses, both
footings, by both routes, largest rel 2.0e-15. KA3 PASS: m2 = 0 gives rate^2 / max W2 = 0. KA4 FAIL 1.77e-8 (Words).

## N2 minimal family (m2 from m0 + m2 (3 H(z 2))^2/2 = 17.02^2 per Mpc^2, H without radiation; early rows cited, not regraded, with radiation in H)

| footing | m0 (m^-2) | m2 (s^2 m^-2) | m2 ((km/s)^-2) | mu mean z 0 / 0.5 / 1 / 2 (per Mpc) | z 3400 (>= 198.25) | BBN z 4.26e8 (>= 8.89e6) |
|---|---|---|---|---|---|---|
| canonical | 1.0503e-45 | 1.5683e-9 | 1.5683e-3 | 5.551 / 7.380 / 10.03 / 17.02 | 8.87e5 met | 9.86e15 met |
| alt | 6.1464e-46 | 1.5705e-9 | 1.5705e-3 | 5.518 / 7.357 / 10.01 / 17.02 | 8.88e5 met | 9.87e15 met |

## N3/N4 (edge of the charge at q = 59.5 M_b; k* per Mpc; e-folds per Gyr at lambda 0.1 / 1 / 10 kpc)

| foot, M_b | edge kpc | r 10: k* | r 10: e-folds | r 30: k* | r 30: e-folds |
|---|---|---|---|---|---|
| can 1e9 | 74.2 | 20.58 | 9.15e3 / 915 / 91.5 | 10.98 | 3.31e3 / 331 / 33.1 |
| can 6e10 | 570.1 | 4.029 | 4.20e5 / 4.20e4 / 4.20e3 | 1.944 | 1.57e5 / 1.57e4 / 1.57e3 |
| can 2e11 | 1040.3 | 2.382 | 1.36e6 / 1.36e5 / 1.36e4 | 1.225 | 4.78e5 / 4.78e4 / 4.78e3 |
| alt 1e9 | 67.6 | 20.17 | 9.29e3 / 929 / 92.9 | 10.92 | 3.32e3 / 332 / 33.2 |
| alt 6e10 | 518.8 | 3.915 | 4.20e5 / 4.20e4 / 4.20e3 | 1.871 | 1.61e5 / 1.61e4 / 1.61e3 |
| alt 2e11 | 946.8 | 2.336 | 1.33e6 / 1.33e5 / 1.33e4 | 1.180 | 4.86e5 / 4.86e4 / 4.86e3 |

No edge inside 30 kpc. G-INST passes for every mass on both footings (smallest 331, canonical 1e9 r 30). Sbar(30 kpc,
6e10) = -9.92e4 / -1.08e5 (km/s)^2 canonical / alt; per-row Nbar, D Nbar, u, l2 in `tks1.out` / `tks1.json`.

## N5 (6e10 Msun, 2-60 kpc, Dirichlet; n = grid points including both ends)

| footing | n 400 | n 800 | n 1600 | ratios | G-HAD |
|---|---|---|---|---|---|
| canonical | 3.172e5 | 6.727e5 | 1.397e6 per Gyr | 2.121, 2.076 | PASS |
| alt | 3.010e5 | 6.371e5 | 1.321e6 per Gyr | 2.117, 2.074 | PASS |

All eigenvalues real, every mode grows (398/398, 798/798, 1598/1598): the box's lowest wavenumber is far above k*.

## MUTATE (`tks1_num_MUTATE.out`, exit 0)

M-a m2 = 0: no growth in 36/36 N4 rows, PASS. M-b m2 reversed: oscillation only (largest e-folds 0), PASS.
M-c flux term dropped from N1's charge law: nonzero residual, PASS.

## Beside rows (not gates)

- (i) On the mean (Nbar = the omega_c 0.11958 cold share, Sbar = -K Nbar/m(3H)), modes oscillate above k*. Canonical:
  26.0 / 25.0 / 47.0 per Mpc at z 0 / 0.5 / 2 (2 pi/k* = 0.24 / 0.25 / 0.13 Mpc). Alt: 25.7 / 24.8 / 47.0.
- (ii) Flat key m0 + m4 theta^4/24, matched to the same floor (m4 = 4.87e25 s^4 m^-2). A background divergence of only
  theta_c = 2.6e-3 to 2.7e-3 H0 gives 10 e-folds per Gyr at 1 kpc (6e10 Msun, r 10 and 30, both footings).
- (iii) CTS1 A1's harness run read-only (its source to the step grid, stdout captured, no CTS1 file written), arm S,
  kernel n = 4, mu(z) = sqrt(m(3 H(z))) (mu(z 0) 5.55 / 5.52): dchi2 0.0022 (line 4.0) G-H5c PASS; amplitude shift
  +0.008 % G-H5a PASS; T^2(1 h/Mpc, z 0) 0.981 G-H6 PASS; both footings equal to the printed digits.

## Departures

1. KA4's test constants (6e10 canonical at 30 kpc, n 400) were not frozen; picked before the run. The roundoff diagnostic
   and the CONDITIONAL line were added after the first run showed the failure; the pass rule is unchanged.
2. N5: n counts grid points including both Dirichlet ends (n - 2 unknowns); conservative stencil (flux at half points).
3. m2 is fixed with the SHL1 background (no radiation); radiation (N_eff 3.046, T 2.7255 K) enters the early rows only;
   BBN z 4.26e8 from OSP2 RESULT.md T1.
4. Beside (i) ignores the m'(3H) != 0 terms and the expansion, and uses omega_c 0.11958 (not 5.41 x baryons). Beside (iii)
   uses this lane's H(z), not CTS1's CLASS H, capped at CTS1's DUST (1e8 per Mpc).
5. KA1 reads `tks1_sympy.out`; M-c runs `tks1_sympy.py --mutate` (tks1.py imports numpy and scipy only).
6. MUTATE outputs are `tks1_num_MUTATE.out/.json`, not `tks1_MUTATE.*`: on this case-insensitive disk my earlier runs
   overwrote the Lean twins file `tks1_mutate.out` (not restored; build_tks1.sh regenerates it); content moved.

## Flags and limits

- Linear, short-wave, stiff-limit: kr >= 63 and stiff ratio <= 3.6e-7 on gate rows; kr = 6.3 at lambda 10, r 10 (marginal).
- Rates scale as sqrt(m2), taken at its smallest allowed value. No covariant health, no nonlinear evolution, mean not
  graded; the lead's Sbar cross-check is pending. Flagged, not interpreted: the mean on this family has mu(z 0) = 5.5
  per Mpc, well above the held zones' 1.00 / 0.765; on the mean, modes below ~0.24 Mpc oscillate (beside (i)).
