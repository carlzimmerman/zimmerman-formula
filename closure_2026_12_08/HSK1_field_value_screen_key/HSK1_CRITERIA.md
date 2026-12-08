# HSK1 frozen criteria: a screen keyed on the VALUE of an auxiliary field

2026-12-08. Written at about 05:05 UTC and committed alone, before any script or number of this lane.
Opened by the session coordinating TWA1 / GMA1 / TSS1, under Carl's decision 2026-12-08b (the core is fixed: the law
nu = 1/2 + sqrt(1/4 + 1/y) and a0 from dark energy on two footings, canonical 9.3603e-11 and alt 1.1312e-10 m/s^2,
never pooled; everything else is free). kappa = 1/2 and 5.41 FITTED. **Adopts nothing. Changes no gate word.**

## 1. Question

Every screen of the law's extra field tried so far dies: hedgehog, tide-keyed (GMA1: a key built from second
derivatives of a field gives a negative principal symbol on the cone k_perp^2 = 2 k_r^2), Galileon (Cassini), hard step
(TWS1: misfits DR4's bins). A key carried by an auxiliary field's VALUE puts S' and S'' only in terms of order k^0 and
k^1, so the high-k symbol stays positive. **Can such a screen be healthy and pass G1, G3, G8, SPARC and DR4's bins?**

## 2. The candidate (HSK-A): C5's khronon-QUMOND with the key replaced

    S_HSK = ∫ sqrt(-g) { [R - 2 Λ + 2 mu_K^2 (Q-1)^2]/(4K)
                         + (1/2K) [ |A - D chi|^2 + S(sigma/sigma*) W_Q(|D chi|) - |D sigma|^2 - m^2 sigma^2 ] }
            + g_s ∫ sqrt(-g) rho_b sigma + S_matter
    W_Q(g) = a0^2 Q(g^2/a0^2) - g^2,  Q'(z) = nu(sqrt z)

sigma, like chi, carries only the projected derivative D: no time derivative on the khronon foliation (instantaneous).
The NR limit (derived in the lane, checked by sympy):

    lap chi = 4 pi G rho                                   (chi = Phi_N)
    lap Phi = div[(1 + S (nu - 1)) grad chi]                (the screen zeroes the law's extra FIELD, CQ1 / TWR1)
    (-lap + m^2) sigma = 4 pi G g_s rho_b + S'(sigma/sigma*) W_Q(|grad chi|) / (2 sigma*)        (*)
    matter: a = -grad Phi + g_s grad sigma

The last term of (*) is the screen's **back-reaction** on its own key. It follows from the action. It is not optional.

- **Profile:** S(u) = 1/(1 + u^n), n in {1, 2, 3, 4, 6}. n = infinity (the step) is a control.
- **Range:** 1/m in {3, 10, 20, 50} kAU.
- **sigma*:** set through R, the radius where the matter-only key of 1 Msun equals 1:
  sigma* = g_s G Msun e^{-mR}/R, with R = 10^(k/4) AU for k = 4 ... 18 (10 AU to 31.6 kAU, 15 values).
- **Coupling:** alpha = g_s^2. It is graded at alpha_max(1/m), the largest alpha on the grid 10^(j/8) that passes
  row (b)'s analytic lines. That is the value most favourable to the key, because the key's stiffness grows with
  alpha. An alpha scan over 10^-7 ... 1 at a few points is printed as information (the scaling).
- **Environment:** a constant rho_env = 0.084 Msun/pc^3 (McKee et al. 2015, local mid-plane baryons; from memory, not
  fetched; 0.1 printed beside). It adds u_env = 4 pi G rho_env /(m^2 sigma*/g_s) to the key. 1/m is much smaller
  than the disc's scale height, so the Yukawa average is local.

**Two readings:**
- **R1 (graded).** The self-consistent sigma, (*) with its back-reaction, solved as a radial boundary-value problem
  around each body (point mass, chi = -GM/r), by Newton iteration on a log-r grid with homotopy in the back-reaction
  strength.
- **R0 (information, no word).** The matter-only key, back-reaction dropped:
  u = (M/Msun)(R/r) e^{-m(r-R)} + u_env. This is the construction as first briefed.

For pairs, R1 is solved on the total-mass grid M in {0.25, 0.4, 0.63, 1, 1.6, 2.5, 4} Msun. The pair's S(r_3D, M_t)
is interpolated in (log r, log M) and clamped at the grid's ends. As in TSS1, S depends on r only (spherical), so
gamma_S = 1 + S (gamma_PQ,avg - 1) per pair.

## 3. Rows, per graded point and footing

**(a) Health.**
- **a1, principal symbol.** The Hessian of the static functional in (chi, sigma) at high k, all directions, by sympy.
  PASS iff it is non-negative in every direction.
- **a2, DOF.** Neither sigma nor the key carries a time derivative in the khronon frame. Count printed (graviton 2 +
  khronon 1, sigma and chi constrained). PASS iff there is no extra DOF.
- **a3, the low-k band on the R1 background.** sigma is eliminated in TWA1's d6 normalisation:
  - w_eff(k; r) = S w0 + beta^2 / D;
  - beta = S'(u) g (nu - 1) / sigma*_hat;
  - D = k^2 + m^2 - S''(u) W_Q / (2 alpha sigma*_hat^2);
  - w0 = d(y nu)/dy - 1.

  TWA1's ghost band is -1 < w_eff < 0. Reported at each point:
  - the band [k_lo, k_hi];
  - the radial width l of the region where it exists;
  - resolvability: k_hi l >= 2 pi;
  - a representative growth rate Gamma = sqrt(|4 pi G rho~| / 0.5), with rho~ the screened phantom density div(S F)
    on the R1 profile and |w_eff| = 1/2 at the band's centre (GMA1's Gamma^2 ~ rho~ / |w|). It diverges at the band
    edge w -> 0^-, literally.
  - Gamma is compared with 10 Gyr and with the orbital period at the layer and at 10 kAU.

**Health word per point.**
- UNHEALTHY iff a1 fails, or a2 fails, or a resolvable band has a growth time under 10 Gyr.
- HEALTHY otherwise. An unresolved band is printed as "HEALTHY (band unresolved; a global analysis would decide)".

**(b) sigma's own fifth force on matter (G3).**
- **Planets (S2).** The non-absorbable Yukawa part, alpha G Msun/r^2 [1 - (1+mr) e^{-mr}] (that is, the difference
  from 1/r^2 with GM(1+alpha)). Plus the R1 back-reaction field's force, alpha sigma*_hat |w'(r_p)|.
  Lines: Earth 8.6e-15, Mars 1.40e-15, Saturn 6.9e-15 m/s^2.
- **PPN (S1).** sigma does not couple to light, so gamma_eff - 1 = -2 alpha e^{-m AU}/(1 + alpha).
  Line: gamma_eff - 1 >= -2.5e-5 (Bertotti et al. 2003, (2.1 +- 2.3)e-5, 2 sigma).
- **Earth-Moon.** sigma couples to rest mass, so there is a Nordtvedt-type differential acceleration toward the Sun:
  Delta a/a = alpha x 4.45e-10. Line: <= 1.8e-13, the 2 sigma upper end of LLR's (-0.8 +- 1.3)e-13 (Williams, Turyshev
  & Boggs 2012; from memory, not fetched). The Earth-Moon Yukawa monopole, alpha G M_E m^2 / 2, is printed beside.
- All must pass.

**(c) Cassini Q2 (G1).**
- The Sun in CW1 / CQ1's solver (TSS1's S-patched copy), F x S(r) on the R1 profile for 1 Msun, against Hees
  9.0e-27 s^-2. Park's 5.2e-27 is printed beside.
- Shell term: the value key puts no S' term in chi's equation, so TWA1's double-divergence quadrupole is absent
  (sympy check). sigma's own tidal quadrupole, g_s dd sigma from the Galactic-field anisotropy of W_Q, is estimated and
  printed as information.

**(d) The planets' monopole (G3 S2).** |gamma_S,avg - 1| G Msun / r^2 from the same solve, at Earth, Mars and Saturn,
against the lines in (b).

**(e) SPARC floor (UGC 4483).** TSS1's primary line: S >= 0.9 beyond 0.1 r_M.
- **e1, galaxy as a point mass.** As TSS1 reads it.
- **e2, smooth density.** The mean density inside 0.1 r_M is taken as an upper bound, 3 M_b / (4 pi (0.1 r_M)^3), and
  the key is u = 4 pi G rho / (m^2 sigma*_hat).
- Both are read on R0, because R1's back-reaction only lowers u (u_R1 <= u_R0, checked), so an R0 pass is an R1
  pass. Both must pass.

**(f) DR4's seven bins.** TWS1's harness, exactly as TSS1 runs it (ARA6's population, sepbins boot 4, chi2 diagonal,
no offset). Line: p >= 0.05 (chi2 <= 14.067). Newton (27.67) and each template with one flat offset are printed beside
(TWS1 / TSS1's after-result arithmetic).

**(g) Pooled gamma (G2's estimator).** TWR1's pipeline on its four PQ populations with gamma_S, against Arm A's band
(1.1614-1.1814 canonical, 1.1917-1.2267 alt). In the row list, PASS iff in band.

**(h) Environment.**
- Line: S(u_env) >= 0.9 at the Sun's position, so the disc alone does not switch the screen on.
- Outer globulars (G6, read through P4R1). Pal 4, M 3.0e4 Msun, r_h(3D) 23 pc (Frank et al. 2012; from memory), mean
  density inside r_h. Line: S >= 0.9, so Pal 4 stays on the unscreened law that P4R1 found NOT ROBUSTLY rejected, and
  P4R1's reading carries.

## 4. Words, per footing (R1)

A graded point **passes the rows** iff (b), (c), (d), (e1), (e2), (f), (g) and (h) all pass.

- **HEALTHY SCREEN, ROWS PASS** (with the rows listed). Some graded point is HEALTHY and passes the rows.
- **HEALTHY, ROWS FAIL** (with the failing rows listed). Some graded point is HEALTHY, and no HEALTHY point passes the
  rows. The failing rows are listed at the best HEALTHY point: fewest failing rows, ties broken by chi2 on the bins.
  The rows failing at every HEALTHY point are listed too.
- **UNHEALTHY.** No graded point is HEALTHY.
- **NOT EVALUABLE.** A control of section 5 fails, or the R1 solver fails to converge at more than 10 % of the graded
  points. Non-converged points are excluded and counted.

R0 gets the same words beside, as information.

## 5. Controls (any failure: NOT EVALUABLE)

- **K0.** sigma* -> infinity (u = 0, S = 1) reproduces the bare law:
  - bins 48.83 / 84.54, to 0.01;
  - TWR1's bare pooled gamma 1.146875 / 1.206875, to 1e-4;
  - cq1.json's plain Cassini 6.063 / 6.601 x Park, to 1e-9.

  The brief's "sigma* -> 0" is the screened limit in this sign convention: S -> 0 gives Newton, 27.67, and is printed.
- **K1.** R0, n = infinity, M = 1 Msun, with R set to TSS1's step radius at TWS1's T* (the Sun's tide 2GM/r^3 + T_host
  = T*). It reproduces TSS1's n = infinity Q2 at that T*, to 1e-9: a TWR1-style step at a fixed radius.
- **K2.** TWA1's C5 tide key:
  - s''(1/4) = -9.217 to 1e-3, on TWA1's frozen step (eps = 0.1).
  - The k^4 symbol, S'' K_xi^2 + S' (4/9 - K_xi^2) with K_xi = sin^2 theta - 2/3, is negative at every u in (0, 1) on
    the cone sin^2 theta = 2/3 (GMA1's cone).
- **MUTATE.** The key is made a second-derivative one, sigma's own tide (D D sigma)^TF. a1 must turn negative on the
  cone. If it does not, every word reads NOT EVALUABLE.
- **KS (solver).**
  - alpha = 1e8 (back-reaction negligible): R1 equals R0 to 1e-6 in u.
  - The relative residual of (*) is < 1e-8 on every accepted solution.
  - Halving the grid step moves the layer radius (u = 1) by < 1 % at three points.
- **KW.** The closed form of W_Q against quadrature, to 1e-10. W_Q' = 2 g (nu - 1).
- **KL.** TSS1's local-factor check replayed at one (n, R): the S-patched l = 0 coefficient equals S x the unscreened
  one, to 1e-12.
- **Lean.** `HSK1.lean` proves each footing's word from integer-rounded row flags: exit 0. `HSK1_MUTATE.lean`, with one
  word flipped: exit 1.
- **KR.** One thread, niceness 15, under 3 GB, checkpointed, preemptible.

## 6. How this differs from earlier constructions

- **FA2's C2.** That construction Yukawa-screens the phantom's potential at LONG range: the phantom is gone beyond
  L2 ~ Mpc, a cut-off on large scales. Here the Yukawa field is an auxiliary key of SHORT range (kAU). Its value
  switches the law's field off NEAR bodies. The phantom's own range is untouched.
- **famE (Galileons).** The screen there comes from derivative self-interactions of the field that also carries the
  fifth force, so Cassini sees the field's gradient. Here the key is a value, and the screened field is the law's
  field, not the key's.
- **TWA1 / TSS1 / TWR1.** Same field-zeroing construction (CQ1); only the key changes.

## 7. By-hand expectation (stated before any number; may be wrong)

**A stiffness lemma.** Across a thin layer where S rises outward by ΔS, the first integral of (*), in key units
u = sigma/sigma*, gives u'^2_out = u'^2_in - 2 ΔS W_Q/(2 alpha sigma*_hat^2). So a layer can exist only where the matter gradient carries it:
alpha g_N^2 (1+mr)^2 e^{-2mr} >= 2 ΔS W_Q(g_N), which is about 4 ΔS a0 g_N for g_N >> a0. That is
**g_N >= 4 ΔS a0 / alpha, independent of sigma*, n and the profile.**

Row (b) caps alpha:
- the PPN line gives alpha <= 1.25e-5;
- LLR gives 4.0e-4;
- the planets give alpha <= ~4.3e-6 at 3 kAU, ~4.7e-5 at 10 kAU, ~1.9e-4 at 20 kAU, ~1.2e-3 at 50 kAU.

So alpha_max ~ 4e-6 to 1.2e-5, and the screen cannot extend past r_M sqrt(alpha)/2 ~ 13 AU (canonical) / 12 AU (alt),
whatever sigma* is. Expected on R1:
- for every R beyond ~13 AU the layer collapses inward to ~10-13 AU;
- Cassini about bare (6 x Park): FAILS;
- Saturn: FAILS (S at 9.6 AU of order 0.1 or more);
- bins about the bare law (48.8 / 84.5): FAIL;
- pooled about bare: canonical below band, alt in band;
- SPARC and the environment: PASS.

Health:
- a1 positive and a2 no extra DOF (the point of the value key);
- a3 a band at k ~ 1/r_layer, probably unresolved.

Expected word, both footings: **HEALTHY, ROWS FAIL** (c, d, f, and g on canonical).

On R0 (information): TSS1-like fits to the bins are possible, with n >= 3 needed for Saturn, but the back-reaction
coefficient is ~1e4, so the a3 band is resolvable there.

The opposite sign of sigma's quadratic term (ghost-sign, a repulsive fifth force) makes the back-reaction REINFORCE the
key. The screen then sustains itself wherever W_Q > ~ alpha sigma*_hat^2 m^2, which takes in whole galaxies. That is
information, by hand only, not computed.

## 8. Limits stated before the result

- Static weak field. Point-mass bodies (the Sun, each pair's total mass). The R1 layer is spherical; the Galactic
  external field is ignored in the key (printed estimate only).
- Per-star bubbles in galaxies: whether a star inside its own screened bubble feels the full Galactic boost (local
  depolarisation of the phantom field against momentum conservation through sigma's dipole) is not computed. It is
  named as open, and it applies to every field-zeroing screen.
- The LLR, PPN and Pal 4 numbers are from memory with citations, not fetched.
- The rows reuse TSS1's code paths (pinned by SHA-256).
