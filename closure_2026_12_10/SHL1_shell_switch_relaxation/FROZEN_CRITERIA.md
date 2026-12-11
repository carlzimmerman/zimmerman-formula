# SHL1 frozen criteria: does the charge reach the law's layout when the clock-time stiffness falls?

2026-12-10. Committed alone before any script, Lean file or graded number. Carl's decision (2026-12-10).
Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED; not theory closed.
Footings canonical a0 = 9.3603e-11 / alt 1.1312e-10 m/s^2, never pooled.

## 0. Question

Lane CTS1 left one candidate at the lowest tier: a stiffness of clock time that falls from at least 17.02 per Mpc at
z 2 to about 1 per Mpc by z 0.5. CTS1 graded linear response only and named the deciding test: evolve shells of the
conserved charge through the switch with the action's own equations, and see whether the charge reaches the layout
the law needs, on what time scale, and where the energy goes. This lane runs that test for isolated galaxies.

## 1. Model

Spherical reduction of the record's weak-field Lagrangian (JSS1 MEMBERS.md:27; DJN1_A1.lean `Lm`, in Lean for 1+1):
L = -rho S - K rho^2 / (2 m) + P . grad S - W(|P|) - |grad Phi|^2 / (2K) - rho_b Phi, S = theta_t + |grad theta|^2/2 + Phi,
K = 4 pi G, N = rho + div P, v = theta_r. The stiffness is taken as a function of cosmic time, m = mu(t)^2 (the weak-field
form of a clock-time stiffness; the charge source -m'(theta) S^2/(2K) that DJN1 A1 bounds at 1e-9 to 1e-6 per e-fold
is dropped, and that is stated as an approximation). The spherical dynamic form is NOT in Lean; TFD1's reduced shell
model is the record's precedent and is to be read first.

- Lock: rho = -(m/K) S. Phantom: S_r = W'(P). Gauss: Phi_r = G (M_b(<r) + q(<r)) / r^2, q = enclosed charge.
- W is fixed by the law in a held static zone: W'(P) = K P / (1 - K P / a0) for 0 <= K P < a0 (odd in P), so that
  g = W'(P) and g - K P = g_N give g_N = g^2 / (a0 + g). Equivalently P = (a0/K) s / (a0 + |s|) with s = S_r.
  W(P) = -a0 |P| - (a0^2/K) ln(1 - K |P| / a0). Small P is the linear response W' = K P.
- Field solve at each time, on r_min <= r <= R_max: (1/r^2) d_r [ r^2 P(S_r) ] - (m/K) S = N. In enclosed form:
  Y(r) = (a0 r^2 / G) S_r / (a0 + |S_r|) (phantom charge inside r), M_c(r) = -(m/G) * integral of S r^2 dr (cold mass
  inside r), and Y + M_c = q at every shell; outside the last shell N = 0; S(R_max) = 0, R_max >= 30 Mpc.
- Shells: enclosed charge q_i is constant along a shell (before the first fold); d v_i / dt = S_r(r_i) - Phi_r(r_i).
- Baryons: static Hernquist, M_b(<r) = M_b r^2 / (r + a_h)^2; (M_b, a_h) = (1e9 Msun, 1 kpc), (6e10, 3 kpc),
  (2e11, 5 kpc). Inner core: r_min = 1 kpc; the charge inside r_min is held at the law's value for M_b(<r_min), cold
  mass inside r_min neglected (check it is below 1 % of M_b(<r_min) in every state used).
- What baryons and light feel: g(r, t) = G (M_b(<r) + q(<r, t)) / r^2, whatever carries the charge.
- Total charge: q_tot = 59.5 M_b (the record's supply cap, PD1 and MK1). Beside: 20 M_b.
- Time: t(z) = (2 / (3 H0 sqrt(OL))) asinh( sqrt(OL/Om) (1+z)^-1.5 ), h = 0.65, Om = (0.0215 + 0.11958)/0.65^2,
  OL = 1 - Om (CTS1's background, radiation neglected). t_2 = t(z 2), t_s = t(z 0.5), t_0 = t(z 0).
- Constants: G 6.67430e-11, Msun 1.98847e30 kg, kpc 3.0856775814913673e19 m, Gyr 3.15576e16 s. mu in per Mpc, physical.
- No expansion, no cosmic mean density, no external field, no screen length, static baryons. Smooth clock only: a run
  ends for grading at its first fold (two shells meet).

## 2. Lean targets (file SHL1.lean, namespace SHL1; real algebra and one-variable calculus)

With a0 > 0, G > 0, r > 0, u = G (q - M_c) / (a0 r^2) in [0, 1):
- T1 `law_of_held`: g = a0 u / (1 - u) implies g - a0 u = g^2 / (a0 + g) and a0 u = a0 g / (a0 + g).
- T2 `shell_accel`: a0 u / (1 - u) - G (M_b + q) / r^2 = a0 u^2 / (1 - u) - G (M_b + M_c) / r^2.
- T3 `rest_iff_law`: with M_b + q >= 0, the shell acceleration of T2 is zero iff g^2 / (a0 + g) = G (M_b + M_c) / r^2
  for g = G (M_b + q) / r^2. (A shell is at rest exactly where the law holds on baryons plus the cold mass inside.)
- T4 stiff limit (M_c = 0, constant M_b > 0, constant q > 0, c = G q / a0, r^2 > c),
  acc(r) = a0 c^2 / (r^2 (r^2 - c)) - G M_b / r^2:
  (a) `stiff_rest_radius`: acc(r) = 0 iff r^2 = c (1 + q / M_b);
  (b) `stiff_restoring`: acc > 0 below the rest radius and acc < 0 above it (on r^2 > c);
  (c) `stiff_frequency`: at the rest radius acc has derivative -(2 g_N / r) (1 + g / a0), g_N = G M_b / r^2,
      g = G (M_b + q) / r^2, and that number is negative.
- Twins, each must fail (exit 1) on the planted claim only: M1 T1 with g^2 / (a0 - g); M2 T3 with the source M_b
  alone when M_c != 0; M3 T4(c) with g in place of g_N in the leading factor; M4 T4(b) with the signs exchanged.
- Rules: standard axioms only, 0 sorryAx, no quantity defined as its target, never import ChainCert or bare Mathlib,
  lakefile.toml untouched, built with the lean binary directly, LEAN_NUM_THREADS=2.

## 3. Numbers

- Static family: for (m, q_tot, baryons) the state with every shell at rest. It must satisfy max |acc_i| / g_i <= 1e-8
  and agree with an independent integration of the static equations (rho' = -(m/K) g, M_c' = 4 pi r^2 rho,
  g = [g_N + sqrt(g_N^2 + 4 g_N a0)] / 2 with g_N = G (M_b + M_c) / r^2) to 1e-4 in q(<r) on the charged region.
- Start: at t_2, the static state at mu_i = 17.02 per Mpc, at rest. End: t_0. Final stiffness mu_f = 1.00 (canonical),
  0.765 (alt) per Mpc (the upper ends of CTS1's window).
- Histories, all from mu_i to mu_f: H1 floor: ln mu linear in ln a between z 2 and z 0.5, mu_f after (CTS1's
  forest-floor history below z 2). H2 late step: mu_i until z 0.5, then mu_f. H3 early step: mu_f from t_2 on.
- Runs: 3 masses x 2 footings x 3 histories at q_tot = 59.5 M_b; beside, H1 at q_tot = 20 M_b.
- Reported for each run: D(r, t) = log10[ g(r, t) / g_f(r) ], g_f = the static state at mu_f with the same charge;
  D at t_2, at t_0, and its largest size over the last 2 Gyr, at r = 5, 10, 20, 30 kpc (rotation-curve band) and
  50, 100, 200, 300 kpc (lensing band); the time of the first fold; log10[ g_f / g_law(baryons alone) ] at the same
  radii; the edge of the charge at start and in g_f.
- Period table (from T4c, both footings, the three masses): T(r) = 2 pi / sqrt( (2 g_N / r)(1 + g / a0) ) at the
  eight radii, and the radius where T equals t_0 - t_s and t_0 - t_2.
- Energy ledger for each run: H = kinetic + gravitational (baryons plus charge) + cold (integral of m S^2 / (2K))
  + integral of W(P), over all space; for H1 the identity dH/dt = -(m_t / (2K)) * integral of S^2 dV integrated over
  the run; for the steps, H just before and after the step and its drift afterwards.
- Growth gates of CTS1 for these histories: cited from cts1_a1.json where a row matches exactly, otherwise written
  "not graded by CTS1". Nothing of CTS1 is recomputed.
- Known answers (all must pass before any gate is read; tolerances are not changed afterwards):
  KA1 static stays static: constant mu_i for 5 Gyr, 6e10 Msun, canonical: max |r_i(t)/r_i(0) - 1| <= 1e-5.
  KA2 stiff period: point-mass baryons 6e10 Msun, mu = 1e-4 per Mpc, shells displaced by 1 %: period at rest radii
      near 10, 30, 100 kpc within 1 % of the T4c formula.
  KA3 stiff rest radius: same setup, static r^2 = (G q / a0)(1 + q / M_b) to 1e-6 relative; compare with TFD1's
      zero-stiffness standing mass if TFD1 prints the same quantity.
  KA4 energy: constant mu_f after a 5 % outward velocity kick, 5 Gyr: |H(t) - H(0)| <= 1e-3 of the kick's kinetic
      energy; H1 identity closed to 2 % of the pumped energy.
  KA5 slow switch: ln mu linear in time from mu_i to mu_f over 200 Gyr, 6e10 Msun, canonical: |D| <= 0.01 dex at
      r <= 30 kpc at the end.
  KA6 convergence: half the time step and twice the shells move every reported D by <= 0.005 dex (one run per
      history, 6e10 Msun, canonical).
- MUTATE (separate outputs): (a) m held at mu_i throughout must give |D(t_0) - D(t_2)| <= 1e-4 dex; (b) dropping the
  factor (1 + g/a0) from the period formula must fail KA2 at 10 kpc; (c) a run with the phantom force set to the
  linear response W' = K P must not hold the static state (KA1 fails).
- One thread, nice -n 15; fixed seeds are not needed (deterministic); wall time printed.

## 4. Gates and words (per footing)

- G-RC(history, mass): |D| <= 0.05 dex at every rotation-curve radius for all t in [t_0 - 2 Gyr, t_0], and no fold
  before t_0. G-LENS: the same on the lensing radii.
- **RC BAND: LAYOUT REACHED** if for at least one history G-RC passes for all three masses (the histories are
  listed); otherwise **RC BAND: LAYOUT NOT REACHED**, with the reason per mass and history: RINGS (D changes sign in
  the last 2 Gyr), LAGS (it does not), or FOLD (time given).
- **LENS BAND: LAYOUT REACHED / NOT REACHED**, same rule with G-LENS.
- Damping, on H3, 6e10 Msun, r = 10 kpc: A_early = half the peak-to-peak range of D over [t_2 + 1, t_2 + 3] Gyr,
  A_late the same over [t_0 - 2, t_0]. **DAMPS** if A_late < 0.5 A_early; **NO DAMPING SEEN** otherwise;
  **FOLD FIRST** if the run folds before t_0.
- Lean: **SHELL LAW PROVED** if T1 to T4 build on standard axioms with 0 sorryAx and the four twins fail as planted.
- **NOT EVALUABLE** for the numerical words if any known answer fails.

## 5. Limits fixed in advance

- An isolated galaxy with static baryons, started at rest in the static state of the forest-floor stiffness. That
  start is a choice (the closest smooth state to the end state that the forest bound allows at z 2); a real halo at
  z 2 is not shown to be in it.
- The spherical dynamic equations are a reduction of the record's Lagrangian, not a Lean statement; Lean covers the
  shell algebra only. Nothing is said past the first fold, and nothing about clusters (X-COP is unchanged).
- A LAYOUT REACHED word would not make the candidate a member: the history stays fitted, and no data row is graded
  here. A NOT REACHED word closes the candidate only for the frozen start, histories and masses.
- G11a stays FAILS; rule 6 stays an input; the card is unchanged.

## 6. Disclosed before freezing

- The lead's scratch estimate of the T4c period (not a result): canonical, 6e10 Msun: 0.17 / 1.2 / 8.2 / 44 Gyr at
  10 / 30 / 100 / 300 kpc; 1e9 Msun: 2.0 / 10.7 / 66 Gyr at 10 / 30 / 100 kpc; 2e11 Msun: 0.07 / 0.58 / 4.3 / 24 Gyr at
  10 / 30 / 100 / 300 kpc. The period is the free-fall time on the baryons alone. t_2, t_s, t_0 = 3.30, 8.70, 14.07 Gyr.
- The lead's expectation: no damping (the smooth model has none); the lensing band not reached for any history;
  the rotation-curve band open either way. The lead read TFD1's README and the DJN1 and CTS1 results before freezing.
