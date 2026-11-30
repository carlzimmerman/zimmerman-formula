No part of this lane adopts or adds a constant to the record's action. The objects it tests are two free functions of
NEON07 part A's class: a dropping stiffness key mu_eff(s) and a barrier psi(s). They are tested, not adopted.

# NEON08 CRITERIA: is there ANY dropping key that stays healthy on dust-filled backgrounds? (frozen before any script or number)

Written by Claude (Opus) as a follow-up to NEON07 on an opening named in round 3 to Gemini's Neon; not Neon's work.
NEON07 part A7 closed one frozen FAMILY of keys (a tanh ramp in ln mu_eff^2). This lane asks the question over all
smooth positive keys and all barriers. Cold dark energy is a gravitating field component, never a particle. Footings
canonical a0 = 9.3603e-11 / alt 1.1312e-10 m/s^2, run side by side, never pooled. kappa = 1/2 and 5.41 FITTED. Adopts
nothing. Nothing here will say the data favour the framework or LCDM.

## 0. Conventions (NEON07's, re-derived in the script, not trusted from the brief)

- Lagrangian times K (K = 4 pi G). p = K|P| = a0 s (an acceleration); ' = d/dp. Key class:
  Kc(h, p) = (mu_eff(p)^2 / 2)(h - psi(p))^2, so Kc_hh = mu_eff^2 = m(p), the dust density is N_d = Kc_h, and on a
  dust-filled background h - psi = w~ = n/m with n = K rho_d (s^-2).
- Health (NEON07 A2ii, UV, Phi eliminated, Z_a = 0): D > 1 with D = W_law'' - Kc_pp, i.e.
  F'(s) = s(2-s)/(1-s)^2 > Kc_pp(key) = (mu^2)'' w~^2/2 - 2 (mu^2)' w~ psi' - mu^2 w~ psi'' + mu^2 psi'^2.
  The script re-derives that Kc_hp drops out of the UV determinant (det K = m/(D - 1), K_XX = 1/(D - 1)).
- New variables (to be checked by sympy, KA1): u = 1/mu_eff (a length), chi = psi'/u (dimensionless). Then
  Kc_pp = f(n) := chi^2 + n (3 chi u' - u chi') + n^2 (3 u'^2 - u u''),
  and, for constant n, f(n) = (chi + 2 n u')^2 - d/dp [ n u chi + n^2 u u' ].
  The n^2 coefficient 3u'^2 - u u'' is exactly the (mu^2)'' term, m''/(2 m^2).
- Barrier and lift (NEON07 A0 item 2, unchanged): F_bar/g = chi u (1 - s) |d ln s/dr| with |d ln s/dr| = 2(1-s)/((2-s) r)
  (point mass). "Lifts" means F_bar/g >= 0.1 at r = 10 kpc in the log M_b 10.45 cell (z = 0), s = s_g there. On the
  cleared background (n = 0) health is chi^2 < F', so any lifting key has mu_eff(s_g) < mu_lift,1 :=
  10 sqrt(s_g (2 - s_g)) |d ln s/dr|_g. NEON07's members put chi = 0.9 sqrt(F') (theta = 0.9); mu_lift,0.9 = 0.9 mu_lift,1.
- BBN: mu_eff = mu_K = 8.89e6 per Mpc for s <= s1 = 0.01. Key C^2 and positive on (0, 0.99]; barrier C^2.
- s <-> radius in a cell: s from the law for a point mass, g_N/a0 = s^2/(1-s), r = r_M sqrt(1-s)/s (NEON07's map).

## 1. Question

Is there a smooth positive mu_eff(s) (BBN value at s <= 0.01, lifting at s_g) and a barrier psi(s) such that health
holds at every (s, rho_d) the clearing passes through? Either prove none exists (a theorem with named hypotheses,
certified in Lean 4) or construct an explicit key that passes, checked on NEON07's cells on both footings.

## 2. Inputs (read only)

- NEON07: `neon_push/work/NEON07_three_class_closures/` CRITERIA.md, AMENDMENTS.md (A0), RESULT.md 2.2, neon07.py (A7),
  neon07.json (`A7_keys`), for the known answer KA2.
- Reference layout (the record's "reference layout", as RRG1 uses it): SRH1's `halo(ft, lMb, z)` from
  `closure_2026_11_10/SRH1_settled_radius_history/srh1_lens.py`, its prefix executed read-only as
  `closure_2026_11_21/RRG1_rearrangement_budget/rrg1_budget.py` does. Cold mass inside x <= x_ta:
  X M_b m_nfw(x/x_s)/m_nfw(x_ta/x_s) (RRG1's CR); density rho_ref(r) = X M_b / (4 pi r_s^3 m_nfw(x_ta/x_s)) / (y (1+y)^2),
  y = r/r_s, zero beyond r_ta.
- Cosmic background cold density today: rho_bg = (5.41/6.41) Omega_m 3 H0^2/(8 pi G), h and Omega_m from SRH1's FR.
- Cells: log M_b 9.4 / 10.45 / 11.5 at z = 0 (NEON07's). Constants SI as NEON07 (G, c, Mpc, kpc, Msun = 1.98847e30).

## 3. Density paths (what "the clearing passes through" means; frozen)

- **P1, the brief's path.** At each s in [0.01, 0.99], every rho_d in [0, rho_hi(s)], rho_hi(s) = max(rho_bg,
  max over the three cells of rho_ref,c(r_c(s))). It contains the brief's range [rho_bg, rho_ref] and the cleared end
  rho_d = 0 (where the barrier acts and NEON07's lift is measured). Health is required at every s of [0.01, 0.99], also
  outside each cell's R_3 (stricter than "inside R_3 only").
- **P3, the barrier clears.** The dust at a radius is still at its reference density while the polarization there rises
  from 0 to the law's value (the barrier is what clears it). Then at each s every rho_ref,c(r) with r <= r_c(s) is
  visited, and the clearing then visits [0, rho_ref]. For the reference layout's cusp (rho -> infinity as r -> 0) this is
  every rho_d >= 0 at every s.
- P3core (reported, not graded): P3 with the reference layout cut at x = 0.1 (s = 0.99 there): rho_hi = max over cells
  of rho_ref,c(0.1 r_M,c), at every s.

## 4. The theorem to be certified (for P3)

**T1.** Hypotheses: (h1) NEON07's health line as in section 0 (UV, WKB, Z_a = 0, flow terms dropped); (h2) the key class
Kc = (m/2)(h - psi)^2; (h3) health at every n >= 0 at every s in [s1, s_e] = [0.01, 0.99]; (h4) m = mu_eff^2 is C^2 and
positive on [s1, s_e], m(s1) = mu_K^2. Conclusion: m'' <= 0 on [s1, s_e] whatever psi is (the n^2 coefficient of f does
not contain psi), so m is concave and m(s_g) > mu_K^2 (s_e - s_g)/(s_e - s1); hence mu_eff(s_g) > mu_K
sqrt((s_e - s_g)/(s_e - s1)), far above mu_lift,1: no key lifts. Certified in Lean 4 (`NEON08.lean`): the f identity and
the m-form (ring / field_simp), the quadratic lemma (forall n >= 0, alpha n^2 + beta n + gamma < F implies alpha <= 0),
m'' <= 0 from alpha <= 0 and m > 0, concavity from the second derivative (Mathlib `concaveOn_of_deriv2_nonpos`), the
chord bound, and the comparison with mu_lift.

For P1 no theorem is promised. If the construction of section 5 fails, the lane may try the integral bound that follows
from the identity of section 0 (constant n on an interval, Cauchy-Schwarz, the endpoint terms named); it decides P1 only
if its hypotheses are met by P1 and its bound is below 1/mu_lift,1, with every hypothesis named (for example that the key
has stopped dropping at the end of the interval).

## 5. The construction to be checked (for P1; frozen family C)

- Key: u(s) = u_K + (u_L - u_K) S(x), x = clip(ln(s/s_a)/ln(s_b/s_a), 0, 1), S(x) = 35x^4 - 84x^5 + 70x^6 - 20x^7
  (C^3 step), u_K = 1/mu_K, s_a = 0.01, s_b in {0.015, 0.02, 0.03, 0.05, 0.08, 0.12, 0.2, 0.3}.
  u_L = lambda / mu_lift,0.9 with lambda in {1.1, 2, 10} (F_bar/g at the lift point 0.11, 0.2, 1.0). 24 members per footing.
- Barrier: chi(s) = 0.9 sqrt(F'(s)) S(y), y = clip(ln(s/s_b)/ln(s_c/s_b), 0, 1), s_c = sqrt(s_b s_g): off while the key
  drops, switched on after it, full (0.9 of the vacuum line) from s_c < s_g on.
- All derivatives analytic (chain rule, ds/dp = 1/a0). f is quadratic in n, so its maximum over n in [0, N] is taken
  exactly (endpoints and vertex). Grid G1: NEON07's s grid (10,000 log points on [1e-4, 0.1], 10,000 linear on
  [0.1, 0.99], unique). Grid G2: 200,000 log points on [0.01, 0.99]. Margin = (F' - max_n f)/F'.
- A member **passes P1** if min margin > 1e-3 on G1 and on G2, F_bar/g >= 0.1 at the lift point, and mu_eff > 0.
- Reported for every passing member (not graded): (R1) rho_hi with the cells log M_b 8.0 and 9.0 added, and with the
  three cells at z = 0.3 added; (R2) P3core; (R3) NEON07's own frozen test (rho_d in {1e-27, ..., 1e-22} at every s).

## 6. Verdict words (frozen; one per footing per path)

- **NO KEY EXISTS (THEOREM, hypotheses named)**: a theorem whose every step is a sympy identity (residual 0) or a Lean
  theorem (compile exit 0), whose hypotheses hold for the path, and whose conclusion excludes lifting on the footing.
- **A KEY EXISTS (CANDIDATE, explicit)**: at least one member of family C passes the path. A candidate is not a result
  and not an adoption; the word says only that NEON07's closure does not extend to all keys on that path.
- **NOT EVALUABLE**: neither.
- **NO VERDICT** (overrides every word): a known answer fails, or a wrong twin does not bite.
- P1 is graded by section 5 (and, if no member passes, by a theorem as in section 4's last paragraph, or NOT EVALUABLE).
  P3 is graded by T1. The headline answer to the brief is the P1 word, reported beside the P3 word, never merged.

## 7. Known answers (all must pass)

- KA1 (sympy, residual 0): f(n) in (u, chi) equals NEON07's Kc_pp with m = u^-2, psi' = chi u; the total-derivative
  form of section 0; and the UV determinant m/(D - 1) independent of Kc_hp.
- KA2: NEON07's A7 table from this lane's own code (NEON07's tanh key, A0 grid, theta = 0.9): F_bar/g at 10 kpc for
  mu_lo = 1 / 10 / 100 / 1000 per Mpc equal to neon07.json to 3 significant digits (52.8 / 53.5 at mu_lo = 1), and for each
  of the 16 psi-at-line members per footing the lowest frozen density at which health fails equal to neon07.json
  (1e-27 / 1e-27 / 1e-26 / 1e-25 at mu_lo = 1 ... 1e-24 / 1e-24 / 1e-23 / 1e-22 at mu_lo = 1000); 15 of 16 psi = 0 members fail.
- KA3: the BBN-constant key (mu_eff = mu_K at every s) with chi = 0.9 sqrt(F') gives no lift (F_bar/g at 10 kpc in the
  10.45 cell equal to 0.9 x NEON07's UV cap, 5.95e-6 canonical, to 3 digits) and margin 1 - 0.81 = 0.19 at every s and
  every density.
- KA4: r_M(10.45, canonical) = 6.4783 kpc (to 2e-4 kpc).
- KA5: integral of 4 pi r^2 rho_ref to r_ta = X M_b for each cell and footing (relative 1e-6), X = 59.49 / 59.50 (2 decimals).

## 8. Wrong twins (separate outputs; each must bite)

- MT1: the (mu^2)'' term dropped (the n^2 coefficient of f set to 0). Must: change the KA2 table (in particular fewer than
  15 of 16 psi = 0 members fail), and the Lean mutant of T1's quadratic step must fail to compile.
- MT2: the sign of F' flipped (health read as f < -F'). Must: make KA3's BBN-constant key unhealthy at every s and make
  every member of family C fail; the Lean mutant of the vacuum lemma must fail to compile.

## 9. Priors (before any number)

- P1: A KEY EXISTS (CANDIDATE) 55 %; NOT EVALUABLE 30 %; NO KEY EXISTS (THEOREM) 15 %.
- P3: NO KEY EXISTS (THEOREM) 85 %; NOT EVALUABLE 15 %.

## 10. What I had seen when writing this

- The lead session's brief; `neon_push/START_HERE.md`, `01_THEORY.md`, `work/README.md`; NEON07 CRITERIA, AMENDMENTS,
  RESULT (all), run_commands, compile.txt head, NEON07.lean header, neon07.py part A in full, the A7 lines of neon07.out
  (every member's margins) and a count from neon07.json (the one psi = 0 member that stays healthy: mu_lo 1000,
  Delta_s 0.3).
- RRG1's `rrg1_budget.py` lines 1-100 (the reference layout CR and the use of SRH1's halo()), one row of rrg1_budget.json
  (canonical z 0 k 2 log M_b 8.0: x_ta 397.5, X_s 59.49), and SRH1's halo() and profile() source.
- Reasoning in my head, not lane numbers, to be checked by the scripts: (1) the (u, chi) form and the identity of
  section 0; (2) the n^2 coefficient is psi-free, so unbounded densities force m'' <= 0 (T1); (3) with densities bounded by
  N the cost of a drop is the growth of u = 1/mu_eff, not of ln mu_eff: a pure key can grow u at about sqrt(F'/3)/N per
  unit p (the solution m = 6/(kappa (p - c)^2) of m'' = kappa m^2, kappa = 2F'/N^2), and a barrier can raise this by at
  most a factor of order sqrt(3); (4) a rough NFW guess for the 9.4 cell (not from the files) gave densities near
  1e-25 to 1e-23 kg/m^3 at s = 0.01-0.1 and a budget about ten times 1/mu_lift, so on P1 a smooth key may well exist,
  while NEON07's tanh ramp fails because u rises exponentially at its bottom corner; (5) P1 is generous to the key: it
  stays below rho_ref(r(s)), which means the dust at a radius must be largely gone before the polarization there passes
  the key's drop; a barrier-driven clearing is P3. None of these was computed before this file was hashed.
