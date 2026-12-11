# EGR1 numbers result (N1-N4, known answers, gates, MUTATE)

Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.
Criteria: `FROZEN_CRITERIA.md` sections 1, 3, 4. Footings never pooled. Cold dark energy. Logs: `run_egr1.txt`.

## Words (section 4, numbers side only; each also needs a Lean theorem, the lead's to check)
- `WORD: [constant] CONSTANT REGULATOR: MEAN ELLIPTIC` (KA3 and G-MEAN pass on both footings; needs E4).
- `WORD: [law-keyed] LAW-KEYED REGULATOR: BAND REMOVED (linear, static layout)` (KA5 and G-GLOBAL pass on both footings; needs E7).
- Numbers alone support REGULATOR FOUND IN ONE FORM ONLY (coefficient proportional to W'' - K; POSTULATE with one new
  constant; linear level). The FLAG below is outside the frozen gates and changes no word.

## N1 (sympy 1.13.1, 17/17 checks)
- EL of L_reg by the jet formula (copied from FLK1): EL_rho, EL_Phi unchanged; EL_P = S_x - W'(P) - (1/2) c'(P) theta_xxx^2;
  EL_theta = N_t + (N v)_x + Z_xx + d_x^3(c theta_xxx). KA1b: on the lock N_t + (N v)_x = -d_x^2[m' S^2/(2K)] - d_x^3(c theta_xxx),
  sign as section 1. KA1a: every added term is 0 on theta = alpha + beta x + gamma x^2/2. KA1c: with c(0) = 0, P = 0 and
  uniform expansion, the linearised equations equal those with c = 0 (difference 0 in all four rows).
- KA2: det = -4 K W'' k^2 m^5 (sigma^2 A + N_eff J) exactly; law off sigma^2 = K m N_eff/(m + k^2); short waves -D c k^4 / K m c k^2.
- KA3 (constant c, arbitrary moving background, 27 frozen symbols): (a) sigma = omega k^2: leading (k^8) = -4K m^5 [omega^2 +
  (W'' - K) c]; (b) W'' = K, sigma = -i k v + s k: leading (k^6) = -4K m^5 [s^2 - K m c]; no background-derivative symbol in either.
- Quadratic form (rho, P, Phi held): -(1/2)[N th_x^2 - l_2g th_xx^2 + c th_xxx^2] + d_x(P th_x^2/2), l_2g = m'' S^2/(2K) -
  m'^2 S^2/(K m) on the lock: the lead's form where m' = 0 (static layout at rest); corrected by -m'^2 S^2/(K m) elsewhere.
- **Lead's derivation: survives** (charge law, dispersion relation, both short-wave limits, quadratic form at m' = 0).
  Sharpening: the identity of section 1 needs the kinematic expansion v_x = theta_e = 0 (a velocity gradient; "no gradients");
  with it kept the determinant gains -4 k^2 m^5 theta_e (2K k^2 sigma + K k^2 theta_e + W'' m sigma), subleading (see departures).
- Next-to-leading (case (a), c(P)): -2i K m^5 [6 c_x (K - W'') + 6 c' omega theta_xxxx + 4 omega v + theta_xxx terms], c_x = c' P_x.
  sigma = omega0 k^2 + tau k: on the static layout at rest Re tau = +-(3/2) sqrt(D c) c_x/c, **exactly the lead's estimate**,
  Im tau = -v; with theta_xxx != 0 extra -+(3/4) c' theta_xxx (c'' P_x theta_xxx + 2c' theta_xxxx)/sqrt(D c) (and omega0 moves).
- **FLAG (not frozen, information): with c = c(P) the leading coefficient is NOT free of background derivatives.** Case (a):
  omega^2 = -(W'' - K) c + (c'^2 - c c''/2) theta_xxx^2, from the P equation's -(1/2) c'(P) theta_xxx^2 term (W'' -> W'' + c''
  theta_xxx^2/2 and a c' theta_xxx k^3 coupling). At W'' = K the s-scaling of KA3b is lost (leading k^8 term
  -2K m^5 theta_xxx^2 (c c'' - 2c'^2), free of s). For the law-keyed c = lam (W'' - K) on the record's W (u = K P/a0):
  omega^2 = -lam D^2 + lam^2 theta_xxx^2 K^4 [1 + 3(1-u)^2]/(a0^2 (1-u)^6) (sympy identity, True): growth ~ k^2 wherever
  |theta_xxx| exceeds a threshold, and at the law's edge (u -> 0+) for every theta_xxx != 0 (omega -> 2 lam K^2 |theta_xxx|/a0).
  Reference-row thresholds (can / alt, H0 per kpc): 0.271 / 0.218 (f 0.01), 0.0271 / 0.0218 (f 1), 0.00271 / 0.00218 (f 100).
  Static layouts and the mean have theta_xxx = 0, so no gate sees it; a zone whose expansion varies in space (crossing FLK1's
  band) does. Constant c (c' = 0) has no such term. KA3 graded on constant c; for c(P) its "no background symbol" claim fails.

## Known answers (all PASS)
KA1 (a, b, c), KA2, KA3 (a, b) PASS. KA4: c = 0, n 400: 316979 / 300729 per Gyr vs `tks1.json` N5 317228 / 300961 (rel 7.9e-4
/ 7.7e-4; tol 1 %). KA5: G <= E7's bound at all 200001 points, 108 row x f checks, largest max(G)/bound 0.9903.

## N2 (Q4, largest sqrt(max(G,0)) per Gyr @ wavelength kpc; units kpc, Gyr, K = 1)
Reference row (6e10, r 10, 1 H0): canonical D/K 3.1535, sqrt(K Nbar) 15.160, Omega 26.921, l2_ref 9.750e5 kpc^2 Gyr^-2,
lam_ref 2.261e11 kpc^4; alt 2.6687, 16.028, 26.183, 1.154e6, 5.047e11.
| 6e10 row | c = 0 (at k = 1e4/kpc, grid edge) | law-keyed f 0.01 / 1 / 100 | const ell 1 kpc | const ell 100 | sqrt(K Nbar) |
|---|---|---|---|---|---|
| can r10 0.01/0.1/1 H0 | 1.75e5 / 1.75e6 / 1.75e7 | 15.08-15.09 @ 6.28e4 (all f) | 15.08 / 15.08 / 876.3 @ 8.89 | 15.08-15.09 | 15.160 |
| can r30 | 6.54e4 / 6.54e5 / 6.54e6 | 5.495-5.496 @ 6.28e4 | 5.495 / 5.495 / 246.9 @ 11.8 | 5.495 | 5.523 |
| alt r10 | 1.76e5 / 1.76e6 / 1.76e7 | 15.89-15.90 @ 6.28e4 | 15.89 / 15.89 / 877.0 @ 8.89 | 15.89 | 16.028 |
| alt r30 | 6.72e4 / 6.72e5 / 6.72e6 | 5.751-5.754 @ 6.28e4 | 5.751 / 5.751 / 254.3 @ 11.7 | 5.751 | 5.801 |
Law-keyed maxima at the longest grid wavelength (G -> K Nbar as k -> 0). Info rows: 2e11 r 30 1 H0 f 0.01: 23.37 @ 349 kpc
(alt 17.92 @ 445) vs sqrt(K Nbar) 7.24, under the bound; 1e9 r 30 f 100: 2.45-2.53 (alt 2.15-2.28) vs 2.02.

## N3 (i) held layout 6e10, TKS1 quadratic key at rest, planar, Dirichlet (rate per Gyr; eigenvalues Gyr^-2)
lam_q = 3.409e12 (can) / 7.806e12 (alt) kpc^4.
| run | canonical n 100 / 200 / 400 | alt n 100 / 200 / 400 |
|---|---|---|
| c = 0 | 62551 / 1.4447e5 / 3.1698e5 (ratios 2.310, 2.194) | 59775 / 1.3744e5 / 3.0073e5 (2.299, 2.188) |
| f 1e-4 | 293.23 / 293.26 / 293.27 (3 neg.; bound 676 / 690 / 697) | 216.74 / 216.77 / 216.77 (2 neg.; bound 520 / 530 / 535) |
| f 0.01 | 0; eig min 1.266e5, max 9.72e14 / 2.54e16 / 5.57e17 | 0; min 2.424e5, max 1.37e15 / 3.51e16 / 7.65e17 |
| f 1 | 0; min 1.448e7, max up to 5.57e19 | 0; min 2.617e7, max up to 7.65e19 |
| f 100 | 0; min 1.450e9, max up to 5.57e21 | 0; min 2.619e9, max up to 7.65e21 |
G-GLOBAL: control PASS; f 1e-4 n 200/400 rel 2.7e-5 / 2.9e-5, under bound; f 0.01/1/100 min eigenvalue > 100 eps x max at every
n (smallest min/max 2.3e-13, f 0.01, n 400 canonical, vs 2.2e-14 needed). PASS both footings.

## N3 (ii) the mean, constant c = l2_ref (1 kpc)^2, full determinant (choice A); formula sqrt(K m c k^4/(m + k^2))
| | 1 / 0.5 / 0.25 kpc (formula) | ratios | rel |
|---|---|---|---|
| can z 0 | 12.332 / 24.863 / 49.924 (12.531 / 25.062 / 50.124) | 2.016, 2.008 | 1.6e-2 |
| can z 2 | 104.97 / 210.56 / 421.75 (105.59 / 211.18 / 422.37) | 2.006, 2.003 | 5.9e-3 |
| alt z 0 | 12.730 / 25.659 / 51.517 (12.929 / 25.858 / 51.717) | 2.016, 2.008 | 1.5e-2 |
| alt z 2 | 114.26 / 229.14 / 458.89 (114.88 / 229.76 / 459.51) | 2.005, 2.003 | 5.4e-3 |
Two real roots per wavelength (e.g. -12.73, +12.33 at 1 kpc). G-MEAN PASS both footings. Choice B differs by <= 4.3e-6 per Gyr.

## N4 information (no gate, no line)
- Constant c, reference zone cap sqrt(D l_2)/(2 ell) vs mean at 1 kpc (can): ell 0.1: 8767 vs 1.05 (z 0) / 9.94 (z 2); ell 1:
  877 vs 12.3 / 105; ell 10: 87.7 vs 125 / 1055; ell 100: 8.77 vs 1253 / 1.06e4. Product ~1.1e4 (z 0), ~9.3e4 (z 2) Gyr^-2
  for ell >= 1 (alt 1.13e4 / 1.01e5): no ell keeps both the zone and the mean near Omega.
- Law-keyed window (lam_lo = l_2^2/(4K Nbar), lam_hi = K Nbar/(m^2 W''^2), units lam_ref): open on every row; tightest 6e10 rows
  at 1 H0: can r 10 (4.6e-3, 54.7), r 30 (1.1e-2, 40.0); 2e11 r 30 1 H0 (0.12, 30.5), hi/lo >= 250 everywhere.
- ILLUSTRATIVE guarantee sqrt(max l_2 max(m W'')/2) vs sqrt(K Nbar), 6e10 r 10 can: Q4 226, Q6 358, Q8 488, PL1 179, PL3 236,
  SS 488 vs 15.2; 2e11 r 10 up to 1463 vs 18.3; 1e9 r 30 4.5-12.2 vs 2.0 (alt similar, `egr1.out`). One constant lam guarantees
  nothing near sqrt(K Nbar) across a band crossing: always 1.3x to 80x above it.
- Reference row: regulator length sqrt(c/l_2) 85.5 / 855 / 8552 kpc (f 0.01 / 1 / 100; alt 108 / 1080 / 1.08e4), larger than
  the zone; 1 kpc frequency 5.9e6 / 5.9e7 / 5.9e8 per Gyr vs Omega 26.9 (constant ell 1 / 100: 6.8e4 / 6.9e6).
- Law-keyed P equation at P = 0: S_x - W' - (lam/2) W''' theta_xxx^2 = 0, W'''(0+-) = +-2K^2/a0: set-valued where theta_xxx != 0.
- Gradient of c at the reference row (f = 1, dD/dr -0.437 / -0.354 per kpc): Re tau = (3/2) sqrt(D c) c_x/c = 3.11e5 / 3.78e5
  kpc/Gyr, +-1.96e6 / +-2.37e6 per Gyr at 1 kpc, 3 % of the local frequency; N3 (i) shows no growth for f >= 0.01:
  labelled amplitude transport, not growth.

## MUTATE (`egr1_num_MUTATE.*`, exit 0)
(a) c = -lam_q D: 3.12e8 / 1.59e9 / 7.47e9 (can), 3.70e8 / 1.87e9 / 8.74e9 (alt) per Gyr, ratios 4.7-5.1: PASS. (b) mean with c = 0: largest Re sigma -0.18 (z 0) / -0.36 (z 2); c reversed -0.20 / -0.62 per Gyr: PASS.
(c) D -> 1e-2 / 1e-3 / 1e-4 K: c ~ D^2 15.09 -> 18.13 -> 57.56 -> 182.0 (alt 15.90 -> 15.90 -> 41.95 -> 132.7); c ~ D stays 15.087 (15.900): PASS.
Alt's first c ~ D^2 step rises by 1e-4 only (15.8987 -> 15.9002): passes literally, marginal.

## Departures
1. KA2: kinematic v_x = thb_xx set to 0 (m, m'' free values); chosen after a first run in which KA2 failed with it kept
   (run_egr1.txt 1); remainder printed, subleading. 2. KA3 graded on constant c; c(P) reported (FLAG).
3. N3 (ii): choice A gated = every background-derivative symbol 0, time derivatives included (thb_x, thb_tx, thb_txx,
   thb_xxx..xxxxxx, rhob_t, rhob_x, rhob_xx, Pb_x, Pb_xx, Pb_xxx, c_1..c_4); rho = Omega_c h^2 mean, N = rho, W'' = K, m and
   m' .. m'''' of Q4 at theta_e = 3 H(z); S = -K rho/m. Choice B beside adds rhob_t = -3H rho, thb_txx = 3 dH/dt.
4. N4 window: "both terms of E7's bound below K Nbar" is empty as written (the second term is K Nbar + lam m^2 W''^2); read as
   the first term and the added term each below K Nbar.
5. N4 guarantee: max m'' and max m over a 200001-point grid on [0, theta_z]; zone values at r 10 and 30 kpc at rest.
6. dD/dr 5-point difference; KA5 1e-12 rounding slack; PYTHONHASHSEED=0 pinned in egr1_sympy.py (run_egr1.txt 5).

## Limits
Linear, frozen-coefficient (N1, N2, N3 ii) or planar short-wave operator (N3 i), 1+1, weak field, one layout, one key. The
flagged theta_xxx term was not evaluated on any evolving zone (none built in the record). Nothing adopted; no data handle.
