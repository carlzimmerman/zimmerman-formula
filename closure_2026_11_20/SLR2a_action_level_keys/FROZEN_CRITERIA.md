# SLR2a frozen criteria: screening K1 (the clock past the fold) and K5 (Pi-gated dust outside CP02's proof)

kappa = 1/2 FITTED; not theory closed. Adopts nothing. Screen, not a construction. Untracked lane (commit freeze until
Gaia DR4); nothing committed. Cold dark energy is a gravitating field component, never a particle. Footings canonical /
alt, never pooled. Written 2026-11-20 before any script of this lane exists and before any graded number.

## 0. Inputs and what was read

- Requirement sheet `../SLR1_second_law_requirements/REQUIREMENTS.md`, sha256 checked against its SEAL before reading
  (e5ee23e76f09872051d075fbd435789e2dabc2b61addc99cdaa489a7e1aeb43b, equal). Section 6 is the screening rule and the
  label set, used verbatim below. Censuses A and B beside it were read. Nothing in SLR1 is edited.
- K1 sources read: COL1 RESULT (fable52_push), BCS1 sections 4 and 6, CR1 README, X14 README and results json, VSH1
  RESULT, QSG3 and QSG4 RESULT, CSD1 RESULT (header), O1 README (candidate e, checks K6 / K11).
- K5 sources read: CP02 RESULT, HANDOFF, static_gate/matching RESULT, joint_obstruction RESULT, coupled_health RESULT
  and FAMILY_OBSTRUCTION; PIK1 RESULT (sections 1-6) and CORRECTION_2026_11_12; PIK2 RESULT and FROZEN_CRITERIA.
- Numbers seen before freezing (record numbers, not this lane's): COL1 turned-around charge 1.06 M_b and 1-4 % of the
  law's halo at 10-300 kpc; VSH1 1.4 M_b settled (1.1-3.5 %); X14's C1 window (beta_min 1.99e-6 / 2.20e-6, beta_max
  1.005e-5 at mu 0.1, scaling as mu^-2; c_A 160-770 km/s); CP02's two constrained examples (D, A_infinity, n_eff,
  omega^2); PIK2's linear-health threshold 10^9.5 for E1 at 8.89e6; KD1 settings (I0, mu_B1a, mu_B1b, Omega_r, h,
  omega_b, omega_d per footing); MK1's ceilings. I also derived by hand, before this file, that S S'' < 2 S'^2 for every
  exp(-u^p), p >= 1, and for 1 - tanh(u); and that 1/S concave forces S''(0) >= 2 S'(0)^2. These hand results are
  re-derived symbolically in the scripts (checks L1-L3) and carry no weight until they pass there.

## 1. Constants (frozen)

- a0 from `a0kit.footings()` (canonical / alt). KD1 settings from `closure_2026_11_06/KD1_unpinned_kq_dust/kd1.json`
  (I0, h, omega_b, omega_d, Omega_r, mu_B1a, mu_B1b per footing). Early lines: H2 mu >= mu_B1a (198.25 / 198.24);
  H3 mu >= mu_B1b (8.89e6). Both are screened; the BBN line is the binding early line (sheet W1 and H3).
- Galaxy ceilings on the quadratic clock dust (MK1 as quoted by the sheet's W1): KiDS 1.00 / 0.765, SPARC 7.08 / 5.62,
  Saturn 6.22e3 per Mpc.
- Stiffness gamma_L = K Lstar^2 / 2, Lstar = 21.7 / 22.9 pc (PIK2's value; the adopted Pi^6 blend is not evaluated:
  disclosed; the stiffness multiplier needed to change a K5 label is reported).
- W2: halo 59.49 / 59.50 M_b to ~60 r_M; cosmic share 5.41; KiDS rejects 5.41 at +4.85 / +4.93 sigma (sheet rows).
- W3: polarization charge inside a surface <= a0 x area / (4 pi G).

## 2. K1 completions (frozen list)

- **K1(a1) multi-stream clock, shared law sector.** After shell crossing the clock is multi-valued; each stream obeys
  action (A)'s flow; the charges are summed and source one polarization field (COL1's A4 pass-through reading).
- **K1(a2) multi-stream clock, one copy of action (A) per stream** (sources summed in Poisson). This is the only (a)
  variant that changes W3, since each stream's polarization is capped separately.
- **K1(b) regularising higher-derivative term:** X14's class C1, the K^2 / (box phi)^2 / beta term (mimetic gamma, khronon
  beta), the only record class that removes folds with a new constant.
- **K1(c) dissipative completion** (viscous clock settling by shock). Cite VSH1 (amount) and QSG4 E2 (seeds, cap); do
  not redo.

How each is screened (both footings):
- **W1:** does the completion change either side of the constant conflict? The early side is the single-stream FRW
  background (no fold there); the galaxy side is the held static clock (v = 0, single stream, no fold). A completion
  that acts only at or behind folds answers W1 only if it supplies a number moving one of: mu_B1a / mu_B1b, or the
  galaxy ceilings. Reported: the gap factors mu_B1b / mu_KiDS and mu_B1a / mu_KiDS. For (b), the extra condition that
  X14's window is non-empty (beta_max(mu) = 1.0049e-5 (0.1/mu)^2 >= beta_min) is evaluated, and w(z 3400) at the
  largest window mu, with w = x/(1+x), x = I0 (1+z)^3 / (4 mu^2) (KD1 / PIK1 row 1).
- **W2 (computed here, K1-W2):** no completion acting at or behind folds can put more charge inside the turnaround
  radius at z = 0 than turned around by then, and added pressure or viscosity only lowers the turnaround charge. Upper
  bound, law-dominated regime (mu below the inverse galaxy scale, where TPA1's factor K nbar / (1 + k^2/mu^2) cancels the
  clock's self-gravity): test-particle secondary infall of the clock onto the baryon point mass in the footing's
  background, r'' = -G M_b(t) / r^2 + (a''/a) r, start z = 10 in Hubble flow, M_b ramped linearly over 1 Gyr (COL1),
  also switched on at once (bracket). Q_ta = rho_d0 (4 pi / 3) x_ta^3, x_ta the largest comoving Lagrangian radius whose
  shell has turned around (v <= 0) by a = 1. The law's own self-force on positive enclosed charge (U(y) - y >= 0) is
  repulsive, so dropping it gives an upper bound (stated). Self-gravitating regime (mu at or above the CMB lines): the
  clock collapses like a cold component; the turned-around charge per retained baryon is at most the share 5.41 / F_b,
  and 59.5 needs F_b <= 0.0909 (sheet: excluded by GAS1). W2 is met iff the bound reaches 59.49 / 59.50.
- **W3:** (a1), (b), (c): the cap follows from W's barrier, which none of them changes (QSG4 E2 theorem; X14 C1 acts on
  phi only). (a2): the cap multiplies by the stream count N_s; reported N_s = c^4 / (4 G M a0) needed for a hole of mass M
  at its Schwarzschild radius (M = 1e4, 1e6, 10^7.7 Msun). W3 is met only if a stated mechanism reaches that N_s.
- **H rows reached** (closed form or record): H11 Bullet for all four (a single-valued clock velocity cannot carry two
  interpenetrating halos; record R32 Mach 5-27 for c 175-900 km/s; for (b) Mach = 4500 / c_A with X14's c_A at the
  window top); H8 for (a2) (record O1 K6: per-owner charges never merge, law floor x = N - 1, over-hold up to sqrt(N),
  +0.15 dex at N = 2, against SPARC rms 0.0563); H2 for (b) (w at the window mu). Rows not reached by a completion are
  listed as not reached.

## 3. K5 branches outside CP02's proof (frozen list) and their simplest members

Action: L_K = F(Q) S(Pi / Pi_c), F = mu^2 (Q-1)^2 / (2K), S(0) = 1, S C^2, positive, nonincreasing (PIK1 / PIK2 / CP02).
Threshold xi = Pi_c / (c^2 rho_d0), rho_d0 = I0 c^2 / (8 pi G); u = Pi / Pi_c = rho_halo / (xi rho_d0).

| branch | why outside CP02 | simplest member (graded) |
|---|---|---|
| K5-A non-flat, convex at the origin (S'(0) < 0, S''(0) > 0) | CP02's family theorem assumes S'(0) = 0 | E1 = exp(-u) |
| K5-A' non-flat, FRW-healthy (S'(0) < 0, S''(0) <= 0) | same; not in PIK2's gate list | FERMI = 1 - tanh(u) (S''(0) = 0) |
| K5-B the GR-healthy non-coercive branch (D > 0 with A_infinity > 0), which needs 1/S concave where R large | CP02's matching proof assumes C = -D >= 0 | P1 = 1/(1+u) (boundary of the class) and PH = (1+u)^(-1/2) (inside it) |
| K5-C clamped flat gate with a deformed exterior (Pi < 0 allowed) | escapes matching Claim 1 (CP02 says so) | F3C = exp(-max(u,0)^3); on Pi > 0 it equals the literal F3 |

Notation (CP02 coupled_health, finite positive-Pi centre; q = Q, eps = Q - 1): with R = mu^2 eps / (K Pi_c)
(= the ungated static dust density over the threshold) and m = mu Lstar,
- D < 0 (coercive) iff R^2 S'' < m^2;
- for D > 0, A_infinity > 0 iff q^2 S (R^2 S'' - m^2) > 2 c^2, c = 1 + gamma Pi + R S' (q - eps/2);
- n_eff = q H_Q + Pi (1 + gamma Pi - H_Pi) must be > 0; omega^2 = (n_eff / A_infinity) k^2.
A point is HEALTHY iff n_eff > 0 and (D < 0, or D > 0 with A_infinity > 0). D = 0 exactly counts as healthy.
**Disclosed extension:** CP02 derived these coefficients at a regular centre; this lane applies them pointwise along a
static halo (local high-k symbol). PIK2's fixed-metric row 8b (coercivity) is reported beside it.

Halo model (graded): point baryon mass M_b in {1e9, 1e10, 1e11, 1e12} Msun; the law with the simple mu (action (A)'s
static limit); phantom density rho_halo = M_b x / (sqrt(1/4 + x^2) 4 pi r_M^3 x^2), x = r / r_M; layout capped at
r_c = 60 r_M (W2's ~60 r_M); radii 1 kpc to r_c, 400 log points; plus the **edge shell** where rho_halo falls from its
r_c value to 0 at fixed eps(r_c) (u swept from u(r_c) to 1e-12 u(r_c), 200 log points). Clock offset
eps = eps_bg (1 + delta_c) + dPhi / c^2, eps_bg = I0 / (2 mu^2), with two readings: **J (primary)**: the exterior clock
falls freely (A = -grad h = 0, so h is uniform outside and continuous at the junction), so dPhi = Phi(r_c) - Phi(r)
(zero at the junction) and delta_c = 0; bracket delta_c in {10, 200} (exterior infall overdensity at the junction);
**I (bracket)**: zero at infinity, Phi(r > r_c) = -G M_b sqrt(3600.25) / r, delta_c = 0. A gate passes H12-halo only
if it passes in reading J with delta_c = 0; the other readings are reported. Threshold grid log10 xi from -40 to 20 in
steps of 0.1.

Rows for K5 (per footing, per mu in {mu_B1a, mu_B1b}, per gate, per xi):
- **W1 ceilings (PIK2 R5 / R6 proxies, integrated, on the captured excess only):**
  M_K^gate(<r) = (mu^2/G) Int S(u) dPhi r'^2 dr' must be <= (mu_lim^2 / G) Int dPhi r'^2 dr' at every graded r (the same
  dPhi of the reading on both sides; the uniform cosmic part eps_bg is not a capture and is left out, as in MK1 / PIK2). KiDS: M_b 1e10, 1e11, 1e12,
  r in [1 kpc, min(1 Mpc, r_c)], mu_lim 1.00 / 0.765. SPARC: M_b 1e9, 1e10, 1e11, r in [1, 30] kpc, mu_lim 7.08 / 5.62.
  Pass set X_W1.
- **H12-FRW (linear, about FRW; PIK2 row 2 health, CP02's FRW quadratic):** for S''(0) > 0 the gate has a pole at
  physical k_* = mu sqrt(2 / S''(0)) xi / (1+z)^3; healthy over k <= 1e6 per Mpc and z <= 3400 iff
  xi >= 1e6 (3401)^3 / (mu sqrt(2 / S''(0))). Gates with S''(0) <= 0 pass. Pass set X_FRW.
- **H12-halo:** every point of every graded halo (four masses), interior and edge shell, HEALTHY. Pass set X_H.
  Reported: the worst point, the e-folding time at lambda = 1 kpc where unhealthy, and the stiffness multiplier on
  gamma_L that would make every point coercive.
- **H1-H3:** pass by construction for every gate (Pi = 0 on FRW, S(0) = 1), at mu = mu_B1b; H3 fails at mu_B1a (stiff
  phase), so a mu_B1a pass is reported but cannot SURVIVE.
- **W2:** not answered by any gate: the gated term adds no leafwise flux and conserves the clock current (PIK1 E3), so
  the amount stays form B's (59.5 needed, ~1 delivered, 5.41 cosmic). **W3:** not answered: W's barrier is untouched,
  so K|P| < a0 pointwise whatever G = dL_K/dPi adds to the left side of the P equation.
- **T1 (reported only):** PIK2's X-COP best rms 0.39 against 0.10, no gate; this lane does not regrade clusters.
- A gate passes the K5 screen on a footing iff X_W1 ∩ X_FRW ∩ X_H is non-empty at mu_B1b (and W2, W3 then decide the
  label: PARTIAL (W1 ONLY) at best).

Symbolic checks (scripts, must pass): **L1** S S'' - 2 S'^2 < 0 for exp(-u^p), p in {1, 2, 3}, and for 1 - tanh u, on
u > 0; **L2** (1/S)'' = (2 S'^2 - S S'') / S^3; 1/S concave on [0, inf) with S'(0) = 0 forces S constant, and with
S'(0) < 0 forces S''(0) >= 2 S'(0)^2 > 0; **L3** P1 gives S S'' = 2 S'^2 exactly, PH gives S S'' > 2 S'^2.

## 4. Label rule (sheet section 6, verbatim, applied per candidate per footing)

A candidate SURVIVES the screen only if, on both footings, it (i) meets every H row it reaches with a computed or
closed-form number, (ii) states how it answers W1, W2 and W3, and (iii) uses no key in section 4. A candidate that meets
W1 but not W2 is labelled PARTIAL (W1 ONLY). T rows are reported, never used to pass or fail the screen.
Labels: SURVIVES / PARTIAL (<walls met>) / FAILS AT <row> / NOT SCREENABLE (<missing equation>).

Operational reading (frozen): FAILS AT lists every H row failed (lowest index first) and then every wall not met; the
first item named is the deciding one. PARTIAL needs no failed H row, no section-4 key, and at least one wall met. A
reached H row that cannot be computed blocks SURVIVES; if the missing number needs an equation the record lacks and no
defensible minimal one can be written, the label is NOT SCREENABLE with that equation stated. A section-4 key in use
gives FAILS AT S4 (<key>). Where the failing H rows depend on a free constant (mu) and some H row fails at every value of
it, the label names the wall that encodes that conflict first (W1), then the H rows on each side of it.

## 5. Known answers (all must pass, else that part reads NO VERDICT)

- KA1 (K1-W2 integrator): M_b = 0 keeps every shell on the Hubble flow, |r(a=1)/x - 1| <= 1e-6.
- KA2 (integrator): EdS, self-gravitating top hat, growing mode delta_i = 1e-3 at a_i = 1e-4: turnaround at
  delta_lin = delta_i a / a_i = 1.0624 within 3e-3 relative.
- KA3 (K1-W2): Q_ta / M_b is the same at M_b = 1e9, 1e11, 1e12 within 1e-3 (scale-free).
- KA4: w(z 3400) = 0.01 at mu_B1a from I0, relative 1e-5.
- KA5 (K5 health code): CP02's two constrained examples (C = 1e6, q = 1.000001, Pi = Pi_c = 1, K = 1, F3 at u = 1,
  gamma 1e-8 / 1e-5): D = 1.09363832e-6 / -8.89636168e-6, A_infinity = -596965.0 / 899590.9, n_eff = 1.7357607 /
  1.7357707, omega^2 = -2.90764e-6 / 1.92951e-6, each within 1e-4 relative.
- KA6 (phantom): M_ph(< 60 r_M) / M_b = sqrt(3600.25) - 1/2 = 59.502; finite-difference rho_halo equals the closed form
  within 1e-4 on 1-300 kpc at 1e11; deep limit sqrt(M_b a0 / G) / (4 pi r^2) within 1e-5 at x = 1e3.
- KA7: PIK2's E1 FRW threshold at mu_B1b reproduced: log10 xi_min in [9.45, 9.55].

## 6. MUTATE (separate *_MUTATE outputs; each must move what it names)

- K1-M1: clock self-gravity on (the shell feels its whole enclosed background mass plus M_b): Q_ta / M_b must rise above
  the K1-W2 bound by at least x 2.
- K1-M2: M_b = 0: Q_ta = 0.
- K5-M1: S = 1 (gate off): X_W1 must be empty at mu_B1a and mu_B1b on both footings.
- K5-M2: c set to 0 in A_infinity: X_H must become non-empty for at least one gate (shows the c^2 / D term decides).
- K5-M3: gamma_L x 1e40: every point coercive, X_H non-empty for every gate.

## 7. Limits stated now

Spherical, static halos; point baryon masses; no formation history (COL1 stops at the fold; BCS1 O2 has no junction
flow). The time-dependent exterior of K5-C beyond the free-fall reading J is not solved here: if J (delta_c = 0)
passes and a bracket fails, the H12-halo row reads PASS (J), FRAGILE, and the missing junction flow is named (the
gate can then reach at best PARTIAL); if J fails, the row fails whatever the brackets read. No Lean (a screen, not a
deposit). Runs: nice 15, one thread, RAM < 2 GB, minutes.
