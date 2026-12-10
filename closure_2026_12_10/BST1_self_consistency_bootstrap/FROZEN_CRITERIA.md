# BST1 frozen criteria: can self-consistency fix kappa, X or L*?

Lane BST1, 2026-12-10. Carl's decision (2026-12-10): find the equations that fix the fitted constants; new
mathematics allowed. This file is committed alone, before any script is written or any number is computed by a script.
The by-hand guesses in section 6 come from pencil arithmetic only.

Information only. Adopts nothing. Changes no gate word. kappa = 1/2 and X = 5.41 are FITTED unless a closure here is
DERIVED under the null. Since Carl's decision (2026-12-10) on 5.41, X is read as a free initial condition; this lane asks
only whether a self-consistency equation would fix it anyway. Footings are never pooled. Cold dark energy is a
gravitating field component, never a particle. No network.

## 0. The class tested, and the classes it is not

The class is **self-consistency (bootstrap / fixed point)**. The theory's own outputs are made to reproduce its own
inputs:
- the phantom census;
- the cold share;
- the background evolution;
- a body's own field.

The question is whether such a demand closes only at isolated values of the constants.

The following routes are closed on the record. They are cited here and not repeated:
- horizon / de Sitter thermodynamics;
- the SM bridge (walled);
- attractors and trackers of a scalar sector (ATT1);
- topological or quantized charge (wave 8);
- forced-constant numerology (HFX1, TSK1);
- a particle quantum (CHQ1);
- zero-point, virial and geodesic routes to 1/2.

**How BST1 differs from ATT1.** ATT1 asked whether the dynamics of an added scalar or exchange sector drives the ratio
r = rho_cold / rho_b to an attractor. BST1 adds no sector. It asks whether form B's own law reproduces its own inputs:
the phantom that the law makes from structure, set against the cold share that P10 puts into H(z).

## 1. Form B as used (DRV1 postulates; the DRV1 spine)

- Law: nu(y) = 1/2 + sqrt(1/4 + 1/y), where y = g_N / a0. Equivalently g^2 / (a0 + g) = g_N, and mu(x) = x / (1 + x).
- Action density: (a0^2 / 8 pi G) F(s), where F(s) = s - 2 sqrt s + 2 log(1 + sqrt s) and s = g^2 / a0^2 (P1).
- Spherical phantom: M_ph(<r) = (nu(y(r)) - 1) M for a point mass M (DRV1 Phantom; PD1 Mph).
- Tie (P5-P7): a0 = kappa c sqrt(G rho).
  - Alt footing: rho = rho_crit, kappa_eff := a0 / (c sqrt(G rho_crit)) = kappa.
  - Canonical footing: rho = Omega_L rho_crit, kappa_eff = kappa sqrt(Omega_L).
  - Every closure is written in kappa_eff, then converted to the footing's kappa. Each footing is reported separately.
- Background (P9, P10): H^2 = (8 pi G / 3)(rho_b (1 + X) + rho_L). The charge is conserved and dilutes as a^-3.
- Screen (P14): Newton inside L*, the law outside.
- Data inputs (Planck 2018, as in PD1 and DRV1):
  - H0 = 67.40 km/s/Mpc;
  - Omega_L = 0.6847;
  - omega_b = 0.02237, so Omega_b = 0.049244;
  - Omega_m = 1 - Omega_L = 0.3153;
  - omega_c = 0.1200, which gives the Planck share 5.364.
- Masses: M_sun = 1.98847e30 kg. M_Pal4 = 3.0e4 Msun, the record's value (PAL4 dict). Range for the uncertainty:
  1.84e4 (L_V x 1) to 6.0e4.
- Coefficient abbreviation: S := sqrt(2 pi / 3) = (4 pi / 3) sqrt(3 / 8 pi).

## 2. Windows (data; never moved after this file)

- **kappa**: [0.30, 0.70]. This is HFX1's reading on BK1's a0 window, the same for each footing in the footing's own kappa.
- **X**: Planck 5.36 +- 0.05, so the 1-sigma window is [5.31, 5.41]. The 2-sigma window [5.26, 5.46] is printed beside
  for information.
- **L* (form B)**:
  - canonical [21.8, 270.5] pc;
  - alt [22.9, 270.5] pc (HFX1 windows; G6 floor below, LMAX above).
- **Sun-keyed screen length**, for MUT1's member (M_ERF L_hi, HFX1):
  - canonical [10.31, 13.17] kAU = [0.0500, 0.0639] pc;
  - alt [11.56, 13.85] kAU = [0.0560, 0.0671] pc.
  - This window belongs to MUT1's member, not to form B. It is printed as a second target because the brief names it.

## 3. Closure conditions (each written as an equation before solving)

### (a) Cosmic phantom budget: Omega_ph(a0) = X Omega_b

- **(a1) Halo census.**
  - Equation: X = (1/rho_b) Int dn/dM . f_ret f_b M . [nu(y_cut(M)) - 1] dM.
    - f_b = Omega_b / Omega_m.
    - y_cut = G f_ret f_b M / (R_cut^2 a0).
  - Census inputs:
    - the Sheth-Tormen mass function at z = 0;
    - the Eisenstein-Hu (1998) no-wiggle linear spectrum with n_s = 0.965 and sigma_8 = 0.811 (P10 makes the linear
      background identical to the reference at this order; this is an assumption, stated);
    - M from 1e6 to 1e16 Msun.
  - Twelve variants: R_cut in {1, 2, 5, 10} x R_200m, the mean halo spacing n(>M)^(-1/3), or the EFE radius where
    G f_ret f_b M / R^2 = g_e, with g_e = 0.0042 x 1.2e-10 m/s^2 (EFH1's SPARC ambient field, held in absolute units).
    Each is crossed with f_ret in {1, 0.5}.
  - Solve X_census(kappa_eff) = 5.364 for kappa_eff in each variant.
  - The census uncertainty is the spread across variants.
- **(a3) Hubble cell, baryon source.**
  - A baryon point mass at the centre of a cell of radius c/H0 holding the cell's mean baryon density.
  - Equation: X = nu(y_H) - 1, with y_H = (4 pi / 3) G rho_b (c/H0) / a0 = S Omega_b / kappa_eff.
  - Exact inverse: y = 1 / (X (X + 1)). So kappa_eff = S Omega_b X (X + 1).
- **(a4) Onset.**
  - The census is taken at the epoch the law sets in, defined as y_H(z_on) = 1.
  - Equation: X = nu(1) - 1 = (sqrt 5 - 1)/2, whatever the constants.
- **(a5) Bootstrap cell, the cold share gravitating.**
  - The cell's source is baryons plus charge, so (1 + X) Omega_b.
  - Equation (fixed point): X = nu(S (1 + X) Omega_b / kappa_eff) - 1.
  - Solve for X at kappa = 1/2 on each footing. Solve for kappa at X = 5.364. Report whether the fixed point is
    isolated or unique, and whether it is stable under iteration.

### (b) Background fixed point

- **(b1) Form B's own background.** With N = ln a and r = rho_m / rho_L (Omega_m = (1 + X) Omega_b):
  - dr/dN = -3 r;
  - dOmega_m/dN = -3 Omega_m (1 - Omega_m).
  - The fixed points are r = 0 (stable) and r = infinity (unstable). Question: is today's r a fixed point for any X?
- **(b2) Stationary phantom share.**
  - Take (a3)'s share X(N) = nu(y_H(N)) - 1, with y_H(N) = (4 pi / 3) G rho_b(N) c / (H(N) a0).
  - Fixed point: d ln y_H / dN = 0 today.
  - With P10: d ln y_H / dN = -3 - d ln H / dN = -3 + (3/2) Omega_m(N). Question: does it vanish for any admissible
    Omega_m in [0, 1]?
- **(b3) Self-consistent background.**
  - Equations: X = nu((4 pi / 3) G rho_b c / (H a0)) - 1 and H^2 = (8 pi G / 3)(rho_b (1 + X) + rho_L).
  - Physical densities omega_b and omega_L = Omega_L h^2 are held. H and X are unknowns.
  - Solve for X at kappa = 1/2, each footing.

### (c) Screen self-consistency, keyed on a body's own field

Here r_M = sqrt(G M / a0). Each condition gives L = c_i r_M(M) and is evaluated for the Sun and for Pal 4, each footing.

- **(c1)** The phantom mass inside L equals the body's mass: nu(y_L) = 2, so y_L = 1/2 and L = sqrt 2 r_M.
- **(c2)** The phantom's potential energy in the body's field equals the body's self-binding energy:
  - Int_{0}^{L} G M dM_ph / r = (3/5) G M^2 / R_body.
  - Sun: R_sun = 6.957e8 m, uniform-sphere binding (3/5) G M^2 / R.
  - Pal 4: Plummer, r_h = 23 pc, binding (3 pi / 32) G M^2 / a, with a = r_h / 1.305 (replaces the (3/5) G M^2 / R
    form for Pal 4).
- **(c3)** The local field-energy densities are equal:
  - (a0^2 / 8 pi G) F(s(L)) = g_N(L)^2 / (8 pi G);
  - equivalently F((y nu(y))^2) = y^2, solved for y_L.
- **(c4)** The carrier's own excess field energy inside L equals the source's Newtonian field energy outside L:
  - Int_0^L 4 pi r^2 [u_law - u_N] dr = G M^2 / (2 L), as magnitudes;
  - u_law = (a0^2 / 8 pi G) F(s);
  - u_N = g_N^2 / 8 pi G.
- **(c5)** The body's own Newtonian field equals a0 (the law's onset): L = r_M.
- **(c6)** The body's own law field equals a0: g(L) = a0, so y = 1/2. This is the same root as (c1); it is listed and
  counted.

### (d) Other closures

- **(d1) Variational on kappa.**
  - Equation: dE/dkappa_eff = 0, where E(kappa_eff) is the on-shell field energy of the Hubble cell,
    Int 4 pi r^2 (a0^2 / 8 pi G) F(s) dr over [r_min, c/H0].
  - r_min is the baryon point's r_M / 100.
  - Also with the (a1) R_200m x 2 census.
  - Question: is there any stationary point in kappa_eff in [1e-3, 1e3]?
- **(d2) Marginal ellipticity.**
  - Equation: d(x mu(x))/dx = 0 for some x > 0.
  - The exact derivative is (x^2 + 2x) / (1 + x)^2.
- **(d3) Energy condition saturated.**
  - Equation: rho_ph = 0 at finite y for a point source or a uniform sphere.
  - Question: does a0 enter the locus?
- **(d4) The law's onset scale equals the cosmic cell's own field from all matter.**
  - Equation: a0 = (4 pi / 3) G rho_m (c/H0), so kappa_eff = S Omega_m.
  - Read inverted as an X link: X = kappa_eff / (S Omega_b) - 1.
- **(d5)** As (d4), baryons only: kappa_eff = S Omega_b.

## 4. Look-elsewhere (mandatory)

**Count.** Every condition and variant tried is counted per constant:
- kappa from (a1) x 12, (a3), (a5), (d1) x 2, (d4), (d5);
- X from (a1) at kappa = 1/2 x 12, (a3), (a4), (a5), (b1), (b2), (b3), (d4);
- L* from (c1)-(c6) x {Sun, Pal 4}.

Conditions with no isolated solution are counted in N but cannot land. Each count is taken per footing.

**Null: randomised closure conditions of the same complexity.** Seeded with numpy default_rng(20261210). There are
10^5 draws per class.

- **Class K (kappa).**
  - Form: kappa_eff = C . Omega^e.
  - C is drawn from the coefficient alphabet A = {1, 2, 1/2, 3, 1/3, 4, 1/4, 3/2, 2/3, pi, 1/pi, 2 pi, 1/(2 pi),
    sqrt pi, 4 pi / 3, 3 / (4 pi), S, 1/S, sqrt(3 / 8 pi), sqrt(8 pi / 3), sqrt 2, 1/sqrt 2}.
  - Omega is drawn from {Omega_b, Omega_m, Omega_L, 1 - Omega_b, Omega_m / Omega_L, Omega_b / Omega_m}.
  - e is drawn from {-1, -1/2, 1/2, 1}.
  - The draw is converted to the footing's kappa.
  - Also the form kappa_eff = C . Omega^e . [nu(y0) - 1]^f, with y0 drawn from {1/2, 1, 2} and f from {-1, 1}. This
    mirrors (a3)/(a5).
- **Class X.**
  - Form: X = nu(C . Omega^e / kappa_eff)^p - 1 or X = C . kappa_eff / Omega^e - 1.
  - kappa = 1/2 on the footing. C, Omega and e are as in class K. p is drawn from {1, 2, 1/2}.
- **Class L.**
  - Form: L = C . r_M(M_body) . y0^q.
  - C is drawn from A, y0 from {1/2, 1, 2} and q from {-1/2, 0, 1/2}.
  - Draws are made for the Sun and Pal 4 separately.

**Per class:**
- p_single = the fraction of null draws that land in the window.
- p_glob = 1 - (1 - p_single)^N, where N is the count of conditions tried for that constant and footing.

A second null, N2, is also run: 10^4 random windows of the same log-width, placed log-uniformly over:
- [0.1, 10] for kappa;
- [0.5, 100] for X;
- [1e-3, 1e3] pc for L.

N2 counts how often our condition set lands in a random window. p_N2 is the fraction of random windows hit at least as
often as the real one.

## 5. Words (per constant, per footing)

- **DERIVED** needs all three:
  - a condition written in section 3 before solving;
  - an isolated solution inside the window;
  - both p_glob and p_N2 < 0.01.
- **NUMEROLOGY-LEVEL**: some frozen condition lands in the window, but p_glob or p_N2 >= 0.01.
- **NO CLOSURE**: no frozen condition has an isolated solution inside the window.

L* gets one word for form B's window. A second word, for the Sun-keyed MUT1 window, is printed beside. A body-keyed
closure counts as a universal L* only if one coefficient c_i lands for the Sun and for Pal 4 at once.

Lean: only a DERIVED closure gets a Lean certificate. It goes in a new `[[lean_lib]] name = "BST1"` block, appended
alone, with the lakefile re-read first and committed alone. If nothing is DERIVED, no lakefile edit is made, and the
exact algebra is checked in sympy.

## 6. By-hand guesses (pencil, before any script)

- **(a3)** alt: y_H = 1.447 x 0.0492 / 0.5 = 0.142, so X ~ 2.2. Canonical: kappa_eff = 0.414, so X ~ 2.0. For X =
  5.36, kappa_eff = S Omega_b X (X + 1) ~ 2.5. NO CLOSURE in the window.
- **(a1)** A 1e12 Msun halo's cell field is y ~ 1e-4, which gives a share of ~100 at kappa = 1/2. Matching 5.36 needs
  kappa << 0.3. The census spans more than 1 dex across cutoffs. NO CLOSURE expected.
- **(a4)** X = 0.618, always. Off by a factor of 9.
- **(a5)** X ~ 3-4 at kappa = 1/2 (a guess). It probably misses the 1 % window.
- **(b1)** Only r = 0 and r = infinity are fixed points. NO CLOSURE (structural).
- **(b2)** -3 + 1.5 Omega_m < 0 always. No stationary point. NO CLOSURE.
- **(b3)** X ~ 2. Misses.
- **(c1)/(c6)** L = sqrt 2 r_M.
  - Sun: alt 0.050 pc (misses the alt Sun window), canonical 0.055 pc (inside the canonical Sun window).
  - Pal 4: 8.6 / 9.5 pc, below the floor of 22 pc.
  - Sun and Pal 4 need disjoint coefficients (Sun c ~ 1.3-1.9; Pal 4 c >= 3.3). So there is no universal body-keyed L*.
- **(c2)** Absurd (L >> Hubble radius for the Sun).
- **(c3)/(c4)** c ~ 1-2.
- **(d1)** Monotone. No stationary point.
- **(d2)** Never zero for x > 0.
- **(d3)** Locus only at y -> infinity.
- **(d4)** kappa = 0.456 (alt) / 0.551 (canonical). Both land in [0.30, 0.70], but the window is a factor of 2.3 wide.
  The null should give p_single ~ 0.2. NUMEROLOGY-LEVEL expected. The X link at kappa = 1/2: alt 6.02, canonical 4.81.
  Both miss.
- **Overall guess:** kappa NUMEROLOGY-LEVEL, X NO CLOSURE, L* NO CLOSURE for form B (NUMEROLOGY-LEVEL at most for the
  Sun-keyed window).

## 7. Controls

- **K0.** Reproduce DRV1's S8 values from H0 and Omega_L via a0kit and the closed forms:
  - a0_alt = c H0 / sqrt(32 pi / 3) = 1.1312035e-10;
  - a0_can = sqrt(Omega_L) a0_alt = 9.3603248e-11;
  - Z = 5.7888100365.
  - Pass: relative error <= 1e-9.
- **K1.** A planted toy theory whose closure fixes a known constant.
  - The toy's "data" X_toy is generated by (a3) at kappa = 1/2 (alt), with a 1 % window around it.
  - The pipeline, with the same conditions and nulls, must:
    - recover kappa = 1/2 to 1e-6 from (a3);
    - read X_toy DERIVED (p_glob < 0.01 and p_N2 < 0.01).
  - If K1 cannot reach DERIVED, the null is too strict to ever say yes. That is reported and the lane's words are capped.
- **MUTATE.** The law is swapped to Newton (nu = 1).
  - Every phantom-based condition, (a), (b2), (b3), (c1)-(c6) and (d1), must lose its solution.
  - Also kappa -> 1/3 in the toy: K1's recovered kappa must move to 1/3.
  - Outputs are written to separate `_MUTATE` files.

## 8. Machine

- Small numpy / scipy / sympy only. Peak RSS < 1 GB.
- No simulation, no network, no Mathlib build unless DERIVED.
- HaliFlow engine internals are never used or committed.
