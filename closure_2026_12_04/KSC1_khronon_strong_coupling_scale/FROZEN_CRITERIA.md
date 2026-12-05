# KSC1 frozen criteria: the strong-coupling scale of the khronon scalar of v3s (form B), before any number

Committed alone, before any script, inventory or number of this lane. Information only: this lane changes no gate word
and adopts nothing. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Cold dark energy is
a gravitating field component, never a particle.

**The question.** The owner's G8 decision (`closure_2026_12_04/OWNER_DECISION_2026-12-04_G8_PACKAGE.md`, line 64) names
one health question as open and outside G8's wording: whether the vanishing sound speed far from a source is a
strong-coupling problem. No lane has computed a strong-coupling scale for v3s (to be confirmed by INVENTORY.md).

## 1. The action used (transcribed, not re-derived)

The weak-field (PN) Lagrangian of v3s as V3X froze it (`rebuild_2026_10_22/V3X_v3s_close_undecided/FROZEN_CRITERIA.md`
lines 91-93), with the adopted Pi^6 stiffness of H2N1 (`closure_2026_12_04/H2N1_h2_nonradial_pi6_at_p9/FROZEN_CRITERIA.md`
line 24):

    L = -|grad phi|^2/2K - rho_b phi + P.grad Xi - W(K|P|) - gamma_L b^2 f(D.P / b) + mu_K^2 Xi^2 / 2K,
    Xi = phi - d_t sigma + |grad sigma|^2 / 2,   K = 4 pi G,   gamma_L = K L*^2 / 2,   b = rho_DE.

(Stiffness normalisation: the term -gamma_L b^2 f(Pi/b) has second variation -(gamma_L/2) f''(q) (div dP)^2, the
record's -(gamma_L/2) Theta (div dP)^2 with Theta = f''(q-bar), q = Pi/b (H2N1 line 31), and third variation
-(gamma_L/6)(f'''(q)/b)(div dP)^3. The cubic coefficient is taken in this same normalisation; f from AC21 iter_6
`form.json`.)

The quadratic action is the record's L2 (V3X README line 81; G8B_H2_AT_P9.md line 23; H2N2 DERIVATION.md line 12). The
lane re-expands L to third order in sympy (jet variables, exact) and must reproduce that L2 before using any cubic term.

## 2. Definition of the strong-coupling scale (fixed now)

**Estimate used: an explicit cubic vertex, canonically normalised, with frozen (local, WKB) background coefficients.**
Not decoupling-limit power counting alone; power counting is the cross-check (D1').

- **Quadratic, per Fourier mode** (H2N2 D2 / D4; mu_K included as H2N1 S2):
  L2 = (1/2)[ |d_t sigma_k|^2 / V(k) - rho k^2 |sigma_k|^2 ],
  V(k) = 1/chi(k) - K/k^2, chi = qH/(1 + G qH) + mu_K^2/K, qH = k^2/(K M), G = gamma_L Theta,
  with M = M_T or M_L (the two brackets of the anisotropic H; both reported, the worse graded), rho = rho_tau-bar.
  omega^2 = rho k^2 V(k); phase speed v(k) = sqrt(rho |V(k)|).
- **Cubic vertices** (from the third-order expansion of L):
  - V1, the universal (Galilean) vertex from |grad sigma|^2/2 inside Xi: -(delta rho_tot) |grad dsig|^2 / 2,
    delta rho_tot the perturbation of rho_tau (the charge div dP and, at mu_K > 0, the dust part -mu_K^2 dXi1/K);
  - V2, the stiffness vertex: -(gamma_L / 6)(f'''(q)/b)(div dP)^3;
  - V3, W's cubic: shown to be suppressed by 1/(k R) (R the background scale) relative to V1, or included if not.
- **Canonical normalisation at wavenumber k:** a = 1/|V(k)|, tau = v t, pi = sqrt(a v) sigma (the quadratic action
  becomes (1/2)[(d_tau pi)^2 - (grad pi)^2]). On shell delta rho = a d_t sigma. The canonical cubic coefficients are
  g1 = (a/2)(a v)^(-3/2) for d_tau pi (grad pi)^2 and g2 = (eps3/6) a^3 v^2 (a v)^(-3/2) for (d_tau pi)^3, with
  eps3 = gamma_L f'''(q)/b.
- **The scale:** with hbar restored, k_sc solves k^2 max(g1, g2) sqrt(hbar) = 1 at k = k_sc, self-consistently (V
  depends on k). Equivalently k_sc^2 = 2 sqrt(rho v(k_sc) / hbar) / max(1, r2), r2 = eps3 rho a / 3. Reported:
  l_sc = 1 / k_sc (m) and E_sc = hbar |omega(k_sc)| (eV).
- **D1' cross-check (power counting on a vacuum fluctuation):** R(k)^2 = hbar k^5 / (rho |omega(k)|) = 1. Its k must
  lie within a factor 2 of k_sc; otherwise the word is NOT DECIDED (estimate unstable).
- **Jeans branch (P9, k < about mu_K):** omega^2 < 0; the estimate uses |V| and |omega| and the row is flagged
  "JEANS BRANCH" (perturbation theory about a static background that is itself growing; information).
- **D2, classical amplitude criterion (information only, never graded):** for a wave, cubic / quadratic =
  delta rho / rho = delta v / v(k); for a source of potential dphi moving at speed u through the khronon frame, the
  driven ratio is about |dphi| / max(u^2, v^2). Reported at the comparison scales with stated illustrative u.

## 3. Backgrounds (the record's; files read with their recorded sha256, edited never)

- **B1 Minkowski:** P = 0, rho_tau = 0, Theta = 0, M = 1 (H2N1 line 64). Structural line only (section 5).
- **B2 FRW:** q = 2, Theta = 1, rho_tau = 2 b, M = 1 (H2N1 line 65).
- **B3 Solar System:** `closure_2026_12_04/H2N2_h2_step2_analytic_bound/ckpt/bg_B3_<foot>.npz` (V3X Route N, L* = 24
  pc); lower bracket rho_lo = min_theta rho + rho_gal,lo with M_lo = 1 + min x; upper bracket rho_hi = max_theta rho +
  rho_gal,hi with M_hi = (1 + max x)^2 (V3X FROZEN lines 87-88). Theta = 1 (q >> 1 on B3, H2N1 line 69; checked).
- **B4 lone Sun, B5 galaxy:** `.../ckpt/bg_B4_<foot>_npd1000.npz`, `.../bg_B5_<foot>_npd1000.npz` (LSB1 units: lengths
  L* = 21.7 / 22.9 pc, Y = |K P|/a0, Z = K Pi L*/a0, q = Z/Z_b, M_T = 1/(1 - |Y|), M_L = 1/(1 - |Y|)^2). SI conversion:
  rho_tau = Z a0 / (4 pi G L*) at mu_K = 0 (dust 0).
- **Far region:** on B4 and B5, the power-law slopes of rho, Theta and M - 1 over the outermost solved decade, the
  slope of l_sc(R), and the radius R_x where l_sc(R) = R (if any, extrapolated with the fitted slopes; labelled
  EXTRAPOLATED).
- **mu_K:** both mu_K = 0 and P9 (mu_K = 1e9 / Mpc, 1 Mpc = 3.0857e22 m) on every background. At P9 the dust part of
  rho_tau is not known on B3-B5 from the files; rho_tau(P9) is taken equal to the file's mu_K = 0 value (the record's
  worst case, dust 0; G8B_H2_AT_P9.md lines 28-30). On B2 at P9, rho_tau = 2 b as at mu_K = 0. Stated as an assumption.
- **Footings:** canonical a0 = 9.3603e-11, alt 1.1312e-10 m/s^2, never pooled.

## 4. Comparison scales (l_c) and where each is evaluated

| id | scale l_c | background and radius R |
|---|---|---|
| C1a | lab, 1 m | B3 lower and upper bracket at its innermost radius (1e-4 r_M, about 0.8 AU); B4 at 1 AU |
| C1b | lab, short-range inverse-square tests, 5e-5 m (order of magnitude, recalled, not looked up) | same as C1a |
| C2 | Solar System: l_c = 0.1 R at R = 1, 30, 1000 AU | B3 (both brackets), B4 |
| C3 | wide binaries: l_c = R at R = 1000 AU and 0.1 pc | B3 (both brackets, R inside its domain), B4 |
| C4 | screening length L*: l_c = 0.1 L* at R = L* | B3 (domain end), B4, B5 |
| C5 | galaxy scales: l_c = 0.1 R at R = 1, 10, 100 kpc and 1 Mpc | B5 |
| C6 | cosmology: l_c = 1 Mpc | B2 |

## 5. Words (per footing; graded at P9, the adopted stiffness; mu_K = 0 printed beside)

- **`WEAKLY COUPLED ON THE SCALES USED`** iff KA1-KA3 pass, every background in section 4 loads with its sha256, D1'
  agrees, and l_sc <= l_c / 10 for every graded pair (both brackets).
- **`STRONGLY COUPLED AT <scale>`** iff some graded pair has l_sc >= l_c; the name is the largest such l_c, with
  background, radius, bracket and mu_K.
- **`NOT DECIDED`** otherwise (some pair with l_c/10 < l_sc < l_c: the O(1) factors decide), or if a background
  fails to load, D1' disagrees, or a KA fails; what is missing is named.
- **Printed beside the word, always (not graded, because no scale of section 4 lies on it):** B1 Minkowski. If the
  third-order expansion shows a non-zero cubic vertex while the quadratic action of the scalar vanishes identically,
  the line reads "B1: no quadratic action, non-zero cubic: strong-coupling scale zero (infinitely strongly coupled)".
- **Printed beside the word: the far region** (slopes, R_x, EXTRAPOLATED), and the reading of whether the R -> infinity
  limit is a real strong-coupling problem or an artefact of a degenerate normalisation, both readings at equal
  strength if the algebra does not decide.
- D2 (classical) is printed as information and never changes the word.

## 6. Known-answer checks (must pass before any v3s number is graded)

- **KA1 (k-essence toy, sympy, own code).** L = P(X), X = (phi_dot^2 - |grad phi|^2)/2, background phi_dot0. Stated
  independently (hand derivation, before code): c_s^2 = P_X/(P_X + 2 X P_XX); with w = rho + p = 2 X P_X the canonical
  coefficient of d_tau pi (grad pi)^2 is (1 - c_s^2)/(2 sqrt(w c_s)), so Lambda^2 = 2 sqrt(w c_s)/(1 - c_s^2) in
  momentum units (hbar = 1) and, for c_s -> 0, E_sc^4 = c_s^4 Lambda^4 -> 4 w c_s^5 (the c_s^5 scaling of the EFT of a
  slowly sounding fluid, recalled from the literature, not looked up). The lane's generic pipeline (the same function
  used for v3s) must return this exactly (sympy simplify to 0) for a generic P and for P = X^n.
- **KA2 (perfect fluid limit).** With V constant (pure Theta stiffness) the solver must return k_sc^4 = 4 rho c_s/hbar
  to 1e-10 relative, and D1' must give k^4 = rho c_s / hbar (ratio of the two k exactly 4^(1/4)).
- **KA3 (the record's L2).** The third-order sympy expansion of section 1 reproduces L2 (residual 0) and its 1-D
  plane-wave elimination of dP, dphi reproduces omega^2 = rho (k^2 / chi - K) (H2N1 S2 / V3X b0), residual 0.

## 7. Planted-error twins (each must bite)

- **TW1:** the pipeline with the normalisation power +3/2 in place of -3/2 must FAIL KA1.
- **TW2:** Xi without |grad sigma|^2/2 (the Galilean term removed): the third-order expansion must return a zero V1
  vertex; the B1 line must then change (no cubic term on Minkowski).

## 8. Compute and conduct

One process, `caffeinate -i nice -n 17 python3 -I -B`, under 1.5 GB; seconds expected. No downloads. Optional web
look-ups (HTML only, generic queries) only to state the standard criterion; every web-read statement PROVISIONAL with
its URL. DEPARTURES.md append-only. Lean optional, only for clean algebraic statements, with a _MUTATE file that fails.
