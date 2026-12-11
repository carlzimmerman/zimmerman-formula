# FLK1 numbers result (N1-N4, known answers, MUTATE)

Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.
Criteria: `FROZEN_CRITERIA.md` sections 1, 3, 4 (section 2 is the Lean agent's). Footings never pooled. Cold dark energy.

## Words (section 4, applied literally)
- `WORD: [N1] ELLIPTIC BAND: SYMBOL EXACT` (KA1 holds).
- `WORD: [canonical] GROWTH AT GALAXY WAVELENGTHS`; `WORD: [alt] GROWTH AT GALAXY WAVELENGTHS` (G-FIN passes, 6/6 rows each).
- Numbers alone support CLASS CLOSED (twice-differentiable expansion-keyed stiffness, stiffer at rest; flat and plateau
  keys included) on the numbers side only; the lane word needs Lean F1 to F4 and is the lead's.

## N1 (`flk1_sympy.py` -> `flk1_sympy.out`, 22/22)
- EL forms re-derived by the jet formula (as TKS1). Linearised about an arbitrary background thb, rhob, Pb, Phib, rho_b
  (functions of t, x); delta rho from the linear lock R = rho m' theta_e1/m - (m/K) S1, substituted before freezing so
  every product-rule term survives as a symbol. Frozen symbols: v = thb_x, theta_e = thb_xx, rho; derivatives Pb_x, Pb_xx,
  rhob_t, rhob_x, rhob_xx, thb_tx, thb_txx, thb_xxx, thb_xxxx; m_0..m_4; W_2. Rows cleared by (1, K m_0, 2K m_0^4).
- Determinant: degree 2 in sigma, 6 in k. With sigma = -i k v + s k and the background lock rho = -m S/K (value only):
  LEADING (k^6) = -m_0^5 (2K s^2 + K S^2 m'' - S^2 W'' m'') = -2K m_0^5 [s^2 - (W'' - K) m'' S^2/(2K)].
  NEXT (k^5) = -2 m_0^4 [2K m_0 s theta_e + i X], X = -D [2K S m'' rho_x + S^2 theta_e_x (2 m' m'' - m_0 m''')]
  (expanded in the .out). Normalised to s^2 - D l_2: next = 2 s theta_e + i X/(K m_0); m' enters only beside theta_e_x.
- KA1: ratio leading/[s^2 - D l_2] = -2K m_0^5 (free of s, nonzero); no m'; no background-derivative symbol. An independent
  route (weighted principal part, w = (0, 1, 2), u = (2, 0, 1)) gives the same k^6 coefficient exactly.
- Second variation: -rho S - K rho^2/(2m) on the lock = m S^2/(2K); (delta theta_e)^2 part l_2/2, l_2 = m'' S^2/(2K);
  cross term m' S delta S delta theta_e / K; (delta S)^2 part m/(2K).
- 3-D (principal part, k along x, general symmetric Hessian H = W_ij, theta_e = laplacian): leading coefficient
  -(W_22 W_33 - W_23^2)/K x [s^2 - (1/(khat.H^-1.khat) - K) l_2], no m', no background derivative. Same form with k^2 = |k|^2
  and W'' replaced by the longitudinal stiffness 1/(khat.H^-1.khat); identical when khat is an eigenvector of H with W''.
- MUTATE b (flux term dropped): leading coefficient -K m_0^3 s^2: m'' gone.

**Lead's derivation: the leading coefficient survives exactly, signs included (D l_2 with D = W'' - K, no m', no gradient).**
Corrections, none affecting a gate:
1. "The cross term ... is a total derivative at frozen coefficients" holds only for the delta theta part of delta S
   (c T_t T_xx and c v T_x T_xx: both EL vanish). The c delta_Phi delta_theta_xx part is not: it adds c Phi1_xx to the
   theta equation and c theta1_xx to the Phi equation (two derivatives, below the l_2 term's four; enters at k^5 and lower).
2. Section 6's scratch next coefficient "-2 s theta_e": with theta_e = theta_xx = v_x, sigma = -i k v + s k and the leading
   normalised to s^2 - D l_2, I find +2 s theta_e (plus i X from rho_x and theta_e_x, absent from the scratch). The
   root then shifts by Re sigma -> s k - theta_e (expansion damps at this order). Sign may be a normalisation of the scratch; flagged.
3. 3-D is not literally "the same coefficient": W'' becomes 1/(khat.H^-1.khat) (direction-dependent for W(|P|)).

## Known answers (all PASS)
KA1 PASS (above). KA2: sqrt(D (l_2 k^2 - Nbar)) from tks1.json's Nbar, W2, Sbar, m2 reproduces its 36 N4 e-fold numbers,
largest rel 0 (<= 1e-9). Beside: this file's copy of the layout reproduces tks1.json N3 (Nbar, W2, Sbar, D, 12 points) to rel 0.
KA3: Q4 theta_c for 10 e-folds/Gyr at 1 kpc, 6e10: canonical 5.490925e-21 / 5.695749e-21 s^-1 (2.607e-3 / 2.704e-3 H0), alt
5.354509e-21 / 5.534529e-21 (2.542e-3 / 2.627e-3 H0), r 10 / 30, equal to tks1.json beside (ii) (rel < 1e-15; tol 1e-6).
KA4: m(0), m(theta_z) rel 0 (<= 1e-12), m'(0) = m''(0) = 0 numerically in all 6 families x 2 footings; symbolic (sympy,
exact): all six families, the PL joins and both SS joins have equal one-sided m, m', m''.

## N2 families (theta_z = 3 H(z 2) = 9.3347 H0; canonical, alt within 0.15 %)
| family | band (H0) | largest m'' on (0, theta_z] (s^2 m^-2) | at (H0) | J (m^-1) can / alt | J / sqrt(Dm) |
|---|---|---|---|---|---|
| Q4 | (0, inf) | 9.410e-9 / 9.423e-9 | 9.335 | 9.537e-22 / 9.544e-22 | 1.7321 = 2 sqrt(3/4) |
| Q6 | (0, inf) | 2.352e-8 / 2.356e-8 | 9.335 | 1.0053e-21 / 1.0060e-21 | 1.8257 |
| Q8 | (0, inf) | 4.391e-8 / 4.398e-8 | 9.335 | 1.0301e-21 / 1.0309e-21 | 1.8708 |
| PL1 | (1, inf) | 5.902e-9 / 5.910e-9 | 9.335 | 8.992e-22 / 8.998e-22 | 1.6330 = (2/3) sqrt 6 |
| PL3 | (3, inf) | 1.022e-8 / 1.023e-8 | 9.335 | 8.992e-22 / 8.998e-22 | 1.6330 |
| SS | (3, 4.5) | 4.383e-8 / 4.390e-8 | 3.634 | 5.110e-22 / 5.114e-22 | 0.9281 |
Grid scans (200001 points) agree with the exact band end points; J by quadrature agrees with the closed forms (Q, PL).

## N3 (full determinant, Q4, 6e10 Msun; largest Re sigma per Gyr at 1 / 0.5 / 0.25 kpc; formula sqrt(D (l_2 k^2 - Nbar)))
| r kpc | theta_c H0 | canonical: determinant (formula) | alt: determinant (formula) | ratios can; alt | G-FIN |
|---|---|---|---|---|---|
| 10 | 0.01 | 106.83 / 218.69 / 439.86 (same) | 107.10 / 218.96 / 440.27 (107.11 / 218.97 / 440.27) | 2.047, 2.011; 2.044, 2.011 | PASS |
| 10 | 0.1 | 1101.3 / 2203.2 / 4406.8 (1101.4 / 2203.3 / 4406.8) | 1102.3 / 2205.1 / 4410.4 (same) | 2.000, 2.000; 2.001, 2.000 | PASS |
| 10 | 1 | 1.1017e4 / 2.2034e4 / 4.4068e4 (same) | 1.1026e4 / 2.2052e4 / 4.4105e4 (same) | 2.000, 2.000 both | PASS |
| 30 | 0.01 | 40.810 / 82.052 / 164.32 (40.811 / 82.053 / 164.32) | 41.926 / 84.263 / 168.73 (41.927 / 84.263 / 168.73) | 2.011, 2.003; 2.010, 2.002 | PASS |
| 30 | 0.1 | 410.94 / 821.94 / 1643.9 (410.95 / ...) | 421.96 / 843.97 / 1688.0 (same) | 2.000, 2.000 both | PASS |
| 30 | 1 | 4109.7 / 8219.5 / 1.6439e4 (same) | 4219.9 / 8439.9 / 1.6880e4 (same) | 2.000, 2.000 both | PASS |

Two roots per row, one growing; polynomial residual <= 4.4e-16 (scaled). The lead's scratch values agree to 4 digits.

## N4 (information; no gate, no line). Full tables in `flk1.out` / `flk1.json`.
theta_tol (H0) at 0.1 / 1 / 10 kpc, canonical (alt within 4 %): Q4 1e9 r 10: 1.25e-3 / 1.25e-2 / 0.125; 6e10 r 10: 2.44e-4 /
2.44e-3 / 2.44e-2; 2e11 r 30: 7.43e-5 / 7.43e-4 / 7.43e-3. Q6 ranges 2.1e-2 to 0.86; Q8 0.14 to 1.71 (1e9 r 10 at 10 kpc).
eps_tol: Q4 6.2e-8 (2e11 r 10, 0.1 kpc) to 2.6e-3 (1e9 r 30, 10 kpc); Q6 1.3e-5 to 2.4e-2; Q8 7.7e-5 to 5.3e-2.
Scale (6e10, r 10, 1 kpc; largest sqrt(D l_2) k in the band on (0, theta_z]), can / alt: PL1 8.14e4 / 8.15e4, PL3 1.07e5 /
1.07e5, SS 2.22e5 / 2.22e5 per Gyr. E (illustrative), can / alt: Q4 5.14e4, Q6 5.42e4, Q8 5.55e4, PL1 = PL3 4.85e4, SS 2.76e4.

## MUTATE (`flk1_num_MUTATE.out`, exit 0)
M-a constant key: largest Re sigma at 0.25 kpc between -0.060 and 0.091 per Gyr (ratio to Q4 <= 2.1e-4), PASS.
M-b flux dropped: leading coefficient -K m_0^3 s^2, independent of m'', PASS. M-c Q4 with c reversed: 0.125 to 80 per Gyr,
ratio to Q4 7.6e-4 to 1.8e-3, PASS.

## Departures
1. N3 background choices: v = 0; theta_e = theta_c; all time derivatives 0; theta_e_x = theta_e_xx = 0 (no layout value);
   rho = -m Sbar/K, rho_x = -m g/K, rho_xx = -m g'/K (lock with S_x = g, S_xx = g'); P_x = Nbar - rho; P_xx = dNbar/dr - rho_x;
   W'' = D + K. dNbar/dr by a 5-point central difference (step 1e-3 r); g' analytic. Units kpc, Gyr, K = 1.
2. N1's background lock fixes rho's value only; its derivatives stay free symbols. 3-D by the weighted principal part
   (its determinant is the exact top coefficient) with W = g.P + P.H.P/2 (run log step 1).
3. KA4's exact parts run in flk1_sympy.py; flk1.py (numpy/scipy only) reads them and the DETCOEF lines from flk1_sympy.out.
4. "Largest m''" and the PL/SS scale are taken on (0, theta_z] (PL and Q bands are unbounded above). E uses 6e10 r 10 only.
5. Two bug fixes before the final runs (run_flk1.txt 1, 4); no tolerance, row, family or gate changed.

## Flags and limits
- M-c: the reversed key (m'' < 0, oscillatory at leading order) still has Re sigma up to 80 per Gyr; it is bounded in k
  (7.995 to 8.105 per Gyr from 4 to 0.0625 kpc at theta_c 0.1 H0) and scales as sqrt(|m''|): an O(k^0) term from the frozen
  background gradients (rho_x = -m g/K), same order as terms a frozen-coefficient analysis does not control. Not interpreted.
- The N3 point sets theta_e != 0 on a layout whose own clock is static (as frozen); frozen-coefficient, local, linear,
  weak field. Q4 is even in theta_e: contracting zones are in its band too. No nonlinear evolution, no regulator.
