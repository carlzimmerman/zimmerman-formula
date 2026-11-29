# TDK1 FROZEN CRITERIA: a tidal (Weyl) keyed stiffness (2026-11-24)

Frozen after INVENTORY.md and before any script or number of this lane. Not blind (the inventory discloses what I read
and expect). Never edited after the hash; changes go to AMENDMENTS.md (POST HOC if after numbers).
kappa = 1/2 FITTED; not theory closed. Adopts nothing. Nothing committed. Cold dark energy is a gravitating field
component, never a particle. Both footings, never pooled: canonical a0 = 9.3603e-11, alt a0 = 1.1312e-10 m/s^2.
CPU only, nice -n 19, `python3 -I -B`, < 2 GB, < 2 h, deterministic. No downloads; read-only inputs as in INVENTORY.md.

## 1. Definitions

- n^a: the khronon unit normal. E_ab = C_acbd n^c n^d (electric Weyl in the khronon frame). W = E_ab E^ab >= 0.
- Threshold (no new constant): W_* = (4 pi G rho_DE)^2, rho_DE = 4 a0^2 / (G c^2) per footing (EQUATIONS 3.2).
  q := sqrt(W / W_*).
- Key: mu_K^2 = mu_0^2 f(q), f(q) = 1 / (1 + q^(2n)), n >= 1 a shape exponent (counted as a NEW CONSTANT if the tests
  need n > 1). mu_0 = 8.89e6 per Mpc (the BBN line, mu_out of the record).
- Action term (replaces v3s's 2 K(Q)): S_TDK = (c^3 / 16 pi G) Int sqrt(-g) 2 mu_0^2 f(q) (Q - 1)^2. Two forms of W:
  - (C) covariant: E_ab from the 4D Weyl tensor (contains second time derivatives of the metric);
  - (H) khronon-frame on-shell form: W_H = |[R3_ij + K K_ij - K_ik K^k_j]^TF|^2 (spatial curvature + extrinsic
    curvature of the leaves; equals W on shell in GR where the matter anisotropic stress vanishes).
- Linear-perturbation rms: <W> = (2/3) Int dln k (k/a)^4 Delta_PhiW^2(k) (traceless projector norm 2/3).
  q_rms = sqrt(<W>/W_*). The five traceless components are iid Gaussian, so the 1 % volume quantile is
  q_01 = sqrt(chi2_5(0.01) / 5) q_rms.
- Law-S total field of point baryons M_b: g/a0 = [1/x^2 + sqrt(1/x^4 + 4/x^2)]/2, x = r / r_M, r_M = sqrt(G M_b / a0)
  (= R_k / x_k of RRG1). Spherical tidal norm sqrt(W) = sqrt(2/3) |g' - g/r|. r_W: q(r_W) = 1. Charge the law needs
  inside x: Xlaw(x) = (sqrt(1 + 4 x^2) - 1)/2 M_b.
- Cells (T3, T4): both footings x log M_b {9.4, 10.45, 11.5} x z {0, 0.3} x k {2, 3}, from RRG1 rows (12 per footing, 24 in all).

## 2. Tests and lines

**T1 construct and health.**
- T1a: write the action term and its field equations; sympy residuals stated (FRW Weyl = 0; W_H = 0 on FRW; weak-field
  point mass sqrt(W) = sqrt(6) G M / r^3; spherical identity g' - g/r = 4 pi G (rho - rho_bar_enc); TT reduction of W
  and W_H; quadratic TT Lagrangian and its dispersion).
- T1b Ostrogradsky: form (C) is UNHEALTHY if the quadratic TT Lagrangian has a nonzero coefficient of (h_ij'')^2
  (nondegenerate higher time derivative). Form (H) is NO OSTROGRADSKY if it has none.
- T1c GW170817: linear regime (void, f'(0) = -1 for n = 1 normalisation) |c_T - 1| at 100 Hz against 1e-15. Also the
  GW's own q at the observer (h = 1e-22, 100 Hz). Words: PASS (LINEAR) / FAILS LINEAR, SELF-SCREENED (AMPLITUDE-
  DEPENDENT) if linear fails and q_GW > 1e3 / FAIL otherwise.
- T1d Solar System: q at 1 AU and 9.58 AU (Sun) and the Galactic tide at the Sun (law-S field of the Milky Way baryons
  6e10 M_sun at 8.2 kpc). PASS if mu_K = mu_0 sqrt(f(q)) <= 6.22e3 per Mpc at 9.58 AU for n = 1 (and every n >= 1).
  PPN: the extra metric stress is ~ |u f'(u)| L_K; reported against the Sun's rho c^2 at 1 AU; inherits v3s PPN if
  the ratio < 1e-20.

**T2 cosmology (both footings, background = QX15's fit).** Epochs: BBN (z = 4.3e8, T ~ 0.1 MeV), z 3400, z 1100, z 47
(seed line, H4), z 2.5 forest (k_max = 2 pi / 0.42 Mpc/h), z 0 linear (k_max = 1 h/Mpc).
- Radiation era (BBN, 3400, 1100): exact RD Phi(k tau) = 3 Phi_p [sin y - y cos y]/y^3, y = k tau/sqrt 3,
  Phi_p = 10 zeta / (15 + 4 R_nu), R_nu = 0.405; LOWER BOUND = modes with k tau <= pi only; also reported to
  k tau <= 1e3 (no damping). rho_tot = radiation + matter at that z (today's Omega_r h^2 = 4.18e-5 scaled, a lower
  bound at BBN).
- Matter era (47, 2.5, 0): q_rms = sqrt(2/3) (rho_m(z)/rho_DE) sigma_delta(< k_max, z); Eisenstein-Hu 1998 no-wiggle
  transfer with QX15's numbers, A_s from ln As, growth from the flat w = -1 integral.
- Window test (threshold-free and f-free): with any nonincreasing f and any W_*, the stiff set (z 3400: mu_K >= 198
  over >= 99 % of volume; BBN: >= 8.89e6) and the law-on set (KiDS: mu_K <= 1.00 / 0.765 at R_k, 100 kpc and 300 kpc of
  every cell at z 0.3 and z 0) can both be met only if q_01(stiff epoch) < min q(law-on set).
  Gap = log10[q_01(epoch) / min q_law]. **FAILS COSMOLOGY** if gap > 0 at z 3400 or at BBN on a footing; else
  WINDOW EXISTS (report the threshold range). Also reported at the no-new-constant threshold: q_01 at z 3400 vs 1.

**T3 galaxies.** Per cell: r_W, r_W / R_k, r_W / r_ta, q at R_k, 100 kpc, 300 kpc; mu_K there for n = 1 and the least
n with mu_K <= the KiDS line at 300 kpc. Words: UNSCREENED INSIDE (n_min stated; a new constant if n_min > 1) /
SCREENED (no n <= 20 works).

**T4 supply wall (decisive physics).** Per cell: required charge C_req = Xlaw(min(x_W, x_ta)) and Xlaw(x_W) against the
supply X_s = 59.49 / 59.50 per kept baryon. The edge: static P at r_W, P K = a0 g/(a0+|g|) (HRE1 (c)), checked to be
independent of mu_K symbolically; P(r_W) / P(R_k) reported. Words:
- **FAILS AT THE SUPPLY WALL** if C_req > X_s in any cell on a footing, or if the region can end only through an HRE1 edge
  (negative charge, closed) or the law's tail (unbounded demand);
- STATIC EDGE-FREE (supply met) only if P(r_W) = 0 with N_dust >= 0 and C_req <= X_s in every cell.

**T5 double counting.** If mu_K -> 0 inside r_W, the dust part N_dust = mu_K^2 h / K must move into div P or keep
h -> infinity. Words: COUNTED ONCE (needs the conversion term: present in S_TDK or not) / DOUBLE COUNTS (D-a: dust beside
the law; graded with DEC1's carried SHP1 R1 numbers, 0.263 / 0.310 dex vs 0.10) / DISPERSES (CPF1 (b2)).

## 3. Lane words (headline = the first that applies in this order; every test's word is reported)

ALREADY CLOSED (the key reduces identically to a closed key in every graded regime) > UNHEALTHY (no healthy form) >
FAILS COSMOLOGY > FAILS AT THE SUPPLY WALL > KEY WORKS (passes T1-T5). Words are per footing.

## 4. Known answers (KA FAIL = stop and fix; nothing graded until all pass)

KA1 sympy: Weyl of flat FRW = 0 (all components). KA2 weak-field point mass: sqrt(W) = sqrt(6) G M / r^3 to 1e-12.
KA3 Xlaw(x_ta) over the 24 cells = 84-255 M_b (the brief's range) to 1 %. KA4 Omega_DE = rho_DE / rho_crit(h of QX15)
within 0.66-0.72 per footing. KA5 sigma8 from the transfer + A_s within 0.78-0.84 (LCDM-like CMB fit). KA6 RD closed form:
Phi(y) -> Phi_p as y -> 0 to 1e-6.

## 5. MUTATE twins (must bite)

- M1 threshold x 100 (W_* -> 100 W_*): every q / 10. Bites if r_W moves by the predicted factor (deep regime
  10^(-1/2) in x; reported) and the T2 gap is unchanged (window test is threshold-free) while the no-new-constant q_01 at
  z 3400 falls by exactly 1 dex. Word expected unchanged (stated as a prediction, not a bite).
- M2 key replaced by the closed density key q_rho = rho_tot / rho_DE (local total density): on FRW q_rho != 0. Bites if
  the word becomes ALREADY CLOSED (SLR2b K4 / A.R33 class; the FRW density at the KiDS soft-region density is reached at
  z of order 3-30).
- M3 f flipped (f -> 1 - f: stiff where q >> 1): bites if T3 becomes SCREENED (mu_K ~ mu_0 inside galaxies).
- Lean twin: the window lemma and the supply inequality with one sign flipped must fail to compile.

## 6. Hand estimates before any number (%)

- T1: (C) UNHEALTHY 90 %; (H) no Ostrogradsky 80 %; GW linear fails, self-screened 70 %; Solar System PASS 85 %.
- T2: FAILS COSMOLOGY 95 %. Gap at z 3400: +3 to +5 dex; at BBN +23 to +27 dex. q_rms(z 3400) ~ 1e6; q at 300 kpc ~ 30-100.
- T3: x_W ~ 300-600, r_W ~ 1.5-4 r_ta (75 %); UNSCREENED needs n >~ 4 (70 %).
- T4: FAILS AT THE SUPPLY WALL 92 % (C_req = Xlaw(x_ta) 84-255 > 59.5; Xlaw(x_W) ~ 300-600). Edge: P(r_W) != 0 (95 %).
- T5: DOUBLE COUNTS or DISPERSES without a conversion term, which S_TDK lacks (80 %).
- Lane: FAILS COSMOLOGY (headline) and FAILS AT THE SUPPLY WALL, both footings (90 %).

## 7. Lean

`TDK1.lean`: (L1) window lemma: f nonincreasing, q_s >= q_l, f(q_s) >= A, f(q_l) <= B => A <= B (so A > B is
impossible); (L2) spherical tidal identity g' - g/r = 4 pi G (rho - rho_bar) from m' = 4 pi r^2 rho, g = G m/r^2;
(L3) supply: Xlaw(x) >= x - 1/2, so x >= 60 => Xlaw(x) > 59.5. `TDK1_MUTATE.lean` flips (L1) and (L3) and must fail.
Compile from fable_independent_2026/lean_2026 with `lake env lean FILE`.
