# CAN2 frozen criteria: the Pi-ratio screen (outside model Neon's c_T-safe replacement for form B's blend)

These criteria are committed alone, before any CAN2 script or number. Owner decision: "Yes, open both" (CAN2 and
NLW1), 2026-12-07. Record read first: CAN1 (`closure_2026_12_07/CAN1_candidate_covariant_action/`, result origin
239e2482e5), CQ2X1, RGR1, RTS1's form B specification, and C6 (`covariant_push_2026_10_22/C6_literal_cassini/`).

- This is a TEST lane, and it adopts nothing. Form B, rule 6 and P9 stay ADOPTED. Changing the screen would be an
  owner decision.
- kappa = 1/2 and 5.41 are FITTED.
- The footings are never pooled: canonical a0 = 9.3603e-11 and alt a0 = 1.1312e-10 m/s^2.

## 0. The candidate, fixed for grading

Inside form B (RTS1), replace -gamma_L F(Pi), F = b^2 f(Pi/b), b = rho_DE, by -G, with

    G = (K L*^2 / 2) Pi^2 s(z_P),   s(z) = z^4 / (1 + z^4),   z_P = L* |Pi| / |P|,   L* = 25 pc,
    Pi = nabla_m P^m - P^m A_m,   |P| = sqrt(h^{mn} P_m P_n).

Everything else is form B's action (W, P^m A_m, K(Q), lambda n^m P_m, matter).

**Fixed readings (by hand, to be checked by sympy in 4a):**
- With n^m P_m = 0, P^0 = 0 and P^i = gamma^{ij} P_j in ADM variables. The lapse factor in nabla_m P^m cancels
  P^m A_m, so Pi = (1/sqrt(gamma)) d_i(sqrt(gamma) gamma^{ij} P_j), the 3D divergence on the clock slices: no lapse,
  no shift, no time derivative.
- Static weak limit, p = K P (an acceleration over c^2), D = div p = K Pi. Multiplying the Lagrangian by K:
  L = -|grad Phi|^2/2 + p.grad Phi - K W(|p|) - U(D, |p|) - K rho Phi,  U = (L*^2/2) D^2 s(L*|D|/|p|).
  - Phi equation: lap Phi = K rho + D, i.e. div(grad Phi - p) = K rho (U carries no Phi).
  - p equation: grad Phi + grad U_D - U_|p| p-hat = h(|p|) p-hat, h(p) = a0 p/(a0 - p).
  - At U = 0 this is AQUAL with mu = x/(1+x), the law.
- At large z_P the term is (K L*^2/2) Pi^2, i.e. C6's quadratic stiffness (gamma_L/2) Pi^2 at L*_eff = sqrt(2) L* =
  35.36 pc. At small z_P it is (K L*^6/2) Pi^6/|P|^4. G is homogeneous of degree 2 in P at P = 0 (non-analytic there).

## 1. Item 1: static weak limit

- **1a (sympy).** In the static weak limit, the Phi equation is div(grad Phi - p) = K rho with no U term, and at U = 0
  the p equation gives the law. **REPRODUCES THE LAW** or **DOES NOT**.
- **1b (numbers, information plus a printed word): Neon's "Pi ~ 2 a0/(K r) near r_M".** On the law's spherical
  point-mass solution, p = a0 g/(a0+g), D = (1/r^2)(r^2 p)'. Print D r/(2 a0) at r/r_M = 0.01, 0.1, 0.5, 1, 2, 10.
  **HOLDS AT r_M** iff D r/(2 a0) at r = r_M is within [0.7, 1.3]; otherwise **HOLDS ONLY FOR r << r_M** (if the 0.01
  and 0.1 values are within [0.9, 1.1]), else **DOES NOT HOLD**.
- **1c (SPARC, the frozen estimate).** 175 galaxies, QX8's loader, Vobs > 0, Upsilon 0.5 / 0.7, CAN1's stellar
  midplane density rho_* = (Ud SBdisk + Ub SBbul)/(2 z_d), z_d = 0.196 R_d^0.633 kpc. Per point:
  - law: nu = 1/2 + sqrt(1/4 + a0/g_N), g = nu g_N, p0 = a0 g/(a0 + g);
  - midplane phantom (QUMOND reading): D = (nu - 1) K rho_* + (d nu/dR) g_N, d nu/dR by centred differences in ln R;
  - z = L* |D| / p0; U_D = L*^2 D (s + z s'/2); U_|p| = -(L*^2/2) D^2 s'(z) z / p0;
  - first-order radial shift (spherical identity g - p = g_N): delta g = (dU_D/dR - U_|p|) / (h'(p0) - 1), with
    h'(p) = a0^2/(a0 - p)^2, dU_D/dR by centred differences in ln R;
  - Delta = log10(1 + delta g / g).
  Words per footing, CAN1's lines: **LAW KEPT** iff max |Delta| <= 0.010 dex; **LAW MOVED** iff some SBdisk tercile's
  median |Delta| >= 0.020 dex; **SMALL SHIFT** otherwise. Printed beside: median, p05, p95, tercile medians, and the
  innermost points of CamB and UGC 4305 (Newtonian in CAN1 family B).
- **1d (granular holes, the frozen reading).** Around a star in a galaxy, z_P > 1 inside a radius
  d_h^3 ~ L* G M / p_gal. Because U has no Phi, div(grad Phi - p) = K rho holds exactly, and outside the hole U -> 0
  and the equations are the law's. The far field of a star (r >> d_h) is fixed by its mass alone at linear order about
  the galaxy (SSG1's class). Holes therefore **do not enter the 1c word**; d_h for a 1 Msun star at the SPARC median
  p0 is printed as information. This is a reading fixed now, not a computed sum.

**Item 1 word:** PASSES iff 1a REPRODUCES and 1c LAW KEPT on both footings; PASSES WITH A SHIFT iff SMALL SHIFT on
either and MOVED on neither; FAILS AT 1 otherwise.

## 2. Item 2: Solar System

**2a. Cassini Q2 at 1.778e-10 (CQ2X1 / CAN1 solver: ARA2 `q2_aqual_new.py`, `SA.Grid()` default).** The candidate's
screen is nonlinear (Pi^6 about the uniform external field, so a linear solve about the Galactic field sees no screen).
It is graded with a **frozen local-balance screen**, read through CAN1's kernel mu_eff = 1 - sigma (1 - mu_1(x)):
- on each solver face (units r_M, a0), the unscreened field is QUMOND on Newton plus the uniform external field,
  f = r-hat/r^2 - eta z-hat: |p0| = nu y/(1 + nu y), y = |f|, D0 = nu'(y) f.grad|f| (analytic);
- sigma in (0, 1] solves sigma (1 + c_k Lambda(sigma)/r^2) = 1, Lambda = (L*/r_M)^2 (s(z) + z s'(z)/2),
  z = (L*/r_M) sigma |D0| / |p0| (the C6 kernel factor kappa^2/2 with k ~ 1/r, made self-consistent);
- c_k = 0.1, 1, 10 is the bracket. **The word uses the largest Q2 of the three.**
- Words (CAN1's lines): **PASSES** iff |Q2| <= 0.9e-27 on both footings; **FAILS** iff |Q2| >= 9.0e-27 on either at
  every c_k; **NOT DECIDED** otherwise.
- **Calibration control KC (required):** the same method with C6's quadratic stiffness (Lambda = (24 pc / r_M)^2 / 2,
  sigma = 1/(1 + c_k Lambda/r^2)) must give Q2 >= C6's solved maximum at 24 pc (1.86e-34 canonical, 1.58e-34 alt) at
  every c_k, i.e. the frozen method is conservative. If not, GRADER FAILED and the 2a word is NOT EVALUABLE.
- **Beside it (carried, not a word):** the hedgehog branch. Where |p| drops to GM/L*^2 near the Sun, z_P = 2 L*/r >> 1
  and the candidate is C6 at L*_eff = 35.36 pc: Q2 ~ C6's 24 pc maximum x (24/35.36)^3 (C6's own 24 -> 50 pc scaling).
- Neon's claim (Cassini at ~1e-4 of the line) is printed against the number.

**2a'. Planetary tail.** Sun alone; at Mars (1.524 AU) and Saturn (9.537 AU), unscreened p0, D0 from the law, the same
local balance (c_k = 0.1, the weakest screen): x - y = sigma x/(1+x), delta g = a0 sigma x/(1+x). PASSES iff under
1.4e-15 / 7.0e-15 m/s^2 on both footings. Beside it (carried): the hedgehog branch GM/L*_eff^2, C6's 24 pc fractions
of the bound x (24/35.36)^2.

**2b. PPN.** gamma = 1 is item 3. alpha1, alpha2: the new term's Pi carries no shift and no time derivative (4a), so it
adds no O(v) preferred-frame coupling: **CARRIES G9 (alpha1 = alpha2 = 0 as form B)** iff 4a's identity holds;
otherwise OPEN.

**Item 2 word:** PASSES iff 2a PASSES, 2a' PASSES and 2b CARRIES G9; FAILS AT 2 iff 2a FAILS or 2a' fails; NOT
DECIDED otherwise.

## 3. Item 3: lensing

sympy on the weak static metric -(1+2 Phi) dt^2 + (1-2 Psi) dx^2 with P = O(eps): **PHI = PSI AT O(GM) HOLDS** iff Pi
carries no Phi and Psi enters G only multiplied by P (so the new term's Psi dependence is O(eps^3) in the Lagrangian
and the Psi equation at O(eps) is GR's). Otherwise **SLIP**, with the term printed.

## 4. Item 4: DOF and stability

- **4a (exact rational check).** With generic polynomial N, N^i, gamma_ij, P_j of (t, x, y, z) (rational
  coefficients) and P_0 = N^i P_i, the full 4D Pi = nabla_m P^m - P^m A_m (unitary gauge, l = -ln N) equals
  (1/sqrt(gamma)) d_i(sqrt(gamma) gamma^{ij} P_j) exactly at 50 random rational points, and |P|^2 = gamma^{ij} P_i P_j.
  **3 DOF (UNITARY GAUGE, STRUCTURAL)** iff so (P stays auxiliary; DOF1's count carries). Otherwise COUNT OPEN.
- **4b (linear PN, CAN1's copy of X14's disp).** About homogeneous backgrounds Pi0 = 0.
  - P0 != 0 (M != 1 rows): G ~ Pi^6/|P0|^4, no quadratic term: theta = 0, form B's dispersion unchanged.
  - P0 = 0 (M_L = M_T = 1): G is degree-2 homogeneous. For one longitudinal plane wave
    dP = eps cos(k x) x-hat, z_P = L* k |tan(k x)|, and the averaged quadratic stiffness is
    theta_eff(k) = 2 < sin^2 s(L* k |tan|) > over a period (-> 2 at L* k >> 1). It enters disp as
    theta = theta_eff(k). Why: disp's theta gL k^2 term is gL F'' k^2 with F = Pi^2/2 (theta = 1 is form B's
    quadratic regime); the candidate's G = gL Pi^2 s gives 2 gL s, so theta = 2 s, plane-wave averaged.
  - Scan: CAN1's grid (mu_K 0 and 1; rho0 -1, -0.1, 0, 0.1, 1; four (M_L, M_T); three theta_P angles; k 1e-3 to 1e3
    in units of 1/L*, K = 1).
  - **NO GHOST** iff the root count is form B's and G >= 0 (energy added is non-negative).
  - **GRADIENT UNSTABLE (new)** iff omega^2 < 0 at some real k on a background where form B (theta = 0) has
    omega^2 >= 0. If so, print whether the rate is **BOUNDED** (sup over k finite) or **UNBOUNDED** (grows with k).
- 4c (the non-analytic point P = 0, where z_P = 0/0): printed, not a word.

**Item 4 word:** PASSES iff 3 DOF and NO GHOST with no new gradient instability; FAILS AT 4 otherwise.

## 7. Item 7: c_T, the exact second-order tensor action

Not the linear argument. sympy, at a point (the origin) of a static background:
- spatial metric gamma_ij = e^{2 w(x)} (delta_ij + eps H_ij), w linear with generic gradient; lapse N0 generic;
- background P_j(x) = P0_j + B_jk x_k + (1/2) C_jkl x_k x_l with generic P0 (3), B (9) and a generic symmetric C
  (a radial background is a special case);
- tensor wave along z, both polarizations: plus H = diag(gam, -gam, 0), cross H_xy = H_yx = gam, with
  gam = G0 + G1 z + G2 z^2/2;
- generic G(Pi, |P|^2) (covers the candidate, form B's F(Pi), and CAN1-type terms); expand sqrt(gamma) N G to eps^2.

Checks:
- **7a:** in the eps^2 coefficient, the principal combination [coef(G1^2) - coef(G0 G2)] and the coefficients of
  G2^2 and G1 G2 vanish identically, for both polarizations and the generic background;
- **7b (auxiliary fields):** with P_j -> P_j + delta q_j(z), q_j = Q0_j + Q1_j z + Q2_j z^2/2, and N -> N0(1 + delta n),
  the eps delta coefficient contains only the monomials {G0 Q0_j, G0 Q1_z, G0 n} (no derivative on h, and a derivative
  on q only in the longitudinal d_z q_z);
- **7c:** for the candidate, d^2G/dPi^2 > 0 wherever Pi0 != 0 (so the G0 Q1_z coupling, eliminated through the
  longitudinal operator ~ G_PiPi k^2, leaves only a k-independent term), checked symbolically on
  f(u) = u^6/(1+u^4);
- **7d (local size):** the mass-like terms give |delta v| = m^2/(2 k^2). m^2 = 8K x |coefficient of eps^2 G0^2 in the
  new term| (GR's tensor term is -(1/8K) eps^2 gam'^2), evaluated at local backgrounds: the Sun's hedgehog
  (|p| = G Msun/L*_eff^2, D = 2|p|/r, r = 1 AU to L*), galaxy nuclei (|p| <= a0, D = 2 a0/r, r = 1e-3 to 100 pc), and
  the SPARC maximum D; f = 10 Hz.

**Item 7 word:** **PASSES (c_T = 1 EXACTLY AT THE PRINCIPAL LEVEL)** iff 7a, 7b, 7c hold and the 7d maximum
|delta v| <= 7e-16 (GW170817's upper side) on both footings; **FAILS LOCALLY** otherwise, with the term printed.

**Control K7 (required):** CAN1's item 7 code (copied verbatim, family B, S(z_B) J(x) with Christoffel-built D a)
reproduces CAN1's max |c_T^2 - 1| = 2.9955e-14 / 4.3749e-14 within 1e-3 relative, and 7a run on CAN1 family B's
term (|D_i a_j| norm) shows a NONZERO principal coefficient. **K7b:** 7a on form B's G = F(Pi) gives zero.

## 8. Final word (CAN1's form)

- **CANDIDATE PASSES ITEMS 1-4 AND 7, STILL NEEDING RULES 5/6** iff 1 PASSES (or WITH A SHIFT), 2 PASSES, 3 HOLDS,
  4 PASSES and 7 PASSES. Rules 5 and 6 are not touched by a change of screen (CAN1 items 5, 6 carried: NOT PRODUCED).
- **FAILS AT <item>** otherwise, naming the first failing item and every other failing item.

## 9. Controls (all required; GRADER FAILED otherwise, words printed beside)

- **K1:** U = 0 gives the law (1a), and the 1c machinery at L* = 0 gives Delta = 0 at every SPARC point (<= 1e-12).
- **K2:** sigma = 1 in the 2a solver reproduces CQ2X1: Q2 3.114e-26 / 3.480e-26 within 1e-3.
- **K3:** sigma = 0 gives Newton, |q_zz| <= 1e-6.
- **KC:** the calibration of 2a (above).
- **K4:** GDS1's KA1-KA3 in CAN1's copy of disp, and theta = 0 returns form B.
- **K7, K7b:** above.
- **Old blend (CAN1 family B numbers):** K7 reproduces CAN1 family B's c_T numbers; K2 reproduces CAN1's control Q2.

## 10. MUTATE twin (exit 1 required, with a word flipped)

`--mutate`: z_P is built from the tidal norm |D_i P_j| (Christoffels, as CAN1 family B) instead of D_i P^i, and the
Cassini screen is switched off (sigma = 1).
- 7a must show a nonzero principal coefficient, so item 7 flips to FAILS LOCALLY (symbolic twin exit 1);
- K2-style: 2a flips to FAILS (Q2 = the unscreened 3.1e-26 / 3.5e-26; numeric twin exit 1).

## 11. By-hand expectation (written now, before any number)

- 1a law. 1b: D r/(2 a0) -> 1 for r << r_M and about 0.45 at r_M, so HOLDS ONLY FOR r << r_M.
- 1c: z ~ L*(1 - mu)/z_d ~ 0.01-0.2, s ~ z^4, LAW KEPT (|Delta| << 0.01 dex), CamB and UGC 4305 near zero.
- 2a: in the external field z0 ~ 0.3 L*/r_M ~ 200 at r_M; the Pi^6 balance gives sigma ~ (r/L*)^{6/5} ~ 1e-3; Q2 a few
  1e-29 or less, PASSES at the 0.9e-27 line (Neon's ~1e-30 may be optimistic). KC conservative. 2a' passes by orders.
  2b carries G9.
- 3 HOLDS. 7: c_T = 1 at the principal level (Pi has no first-order h' for TT waves; |P| and sqrt(gamma) give mass
  terms only); 7d ~ 1e-30 or less, PASSES. K7 reproduces CAN1; the MUTATE flips 7.
- **4: the expected weak point.** On P0 = 0 homogeneous backgrounds the stiffness is switched fully on
  (theta_eff -> 2 at L* k >> 1), so omega^2 = rho0 gamma_L theta k^2 at M = 1, mu_K = 0: for rho0 < 0 an
  UNBOUNDED gradient instability (rate ~ k L* sqrt(K |rho0|)), where form B (theta = 0) is marginal. Expected
  final word: FAILS AT 4, passing 1, 2, 3 and 7.

## 12. Lean

`CAN2.lean` decides the word logic on the printed numbers as rational instances (thresholds -> words -> final word),
exit 0. `CAN2_MUTATE.lean` plants a reversed inequality, exit 1.

## 13. Run

From the repo root, `OMP_NUM_THREADS=1 nice -n 15 python3 closure_2026_12_07/CAN2_pi_ratio_screen/can2_symbolic.py
[--mutate]` and `... can2_numeric.py [--mutate]`. Cassini solves (~15 s each) are cached in `parts/`.
