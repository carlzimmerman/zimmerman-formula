# QSG4 FROZEN CRITERIA: the fold seed's escape routes past QSG3 (2026-11-19)

Written before any script or graded number; sealed in SEAL.md (sha256 and time). Later changes go in AMENDMENT_A#.md,
disclosed, before the numbers they affect. Untracked lane: nothing is added, committed or pushed. QSG3's folder is read,
never written (its library is copied verbatim into this folder, `qsg3_lib_copy.py`, with its sha256 logged).
kappa = 1/2 FITTED; not theory closed. Adopts nothing. NOT ADOPTED candidate (H-FOLD and every escape route are post hoc).
Say "the clock" or "cold dark energy"; no particle claims. Footings canonical / alt, never pooled.

## 0. Question

QSG3 graded H-FOLD (the clock's charge focused at the first central fold collapses to a hole) EXCLUDED on both footings:
K4 (the law sector's flux cap, |K P| < a0, plus the dust term's pressure) bites first. The owner's frame: assume the law
is right and a second law works elsewhere; swing harder. This lane grades the escape routes QSG3 did not cover:
E1 a K(Q) dust core, E2 a completion that dissipates at the folds, E3 the fold as a trigger for baryonic direct collapse,
and states E4, the design a second law would need (not graded).

## 1. What the record settles (read before design)

- QSG3 (`../QSG3_clock_fold_seed/`): cap theorem (polarization charge inside a closed surface S <= a0 |S| / (4 pi G),
  671 / 815 Msun inside 1 pc); V-action ceiling C(r) = a0 r^2/G + M_d,ceil(r); kill tests K1 (M33: f x 8.6e9 > 1500
  kills, f = M_seed / M_b), K2 (comoving density of holes reaching 10^6.9 by z 7.04 at duty 1 < 1e-5 cMpc^-3 kills),
  K3 (rho_seed > 6.0e5 Msun/Mpc^3 kills); peak shapes median e ~ 0.17, small-e tail slope 4.5 / 4.7; t_Edd 0.4505 Gyr.
- QX17 (`closure_2026_11_06/QX17_covariant_field_equations/RESULT.md`): K(Q) part p = (mu_K^2/2K)(Q - 1)^2 (Lagrangian),
  energy density (K5) (mu_K^2/2K)(Q^2 - 1), charge mu_K^2 (Q - 1)/K. Constitutive inverse K|P| = a0 |E| / (a0 + |E|) with
  E = (1 + gamma_L Pi_+) A + gamma_L D Pi_+ (QX17D: Pi_+ -> F'(Pi) for the adopted blend). Static weak field:
  div[mu(g/a0) grad Phi] + mu_K^2 Phi = 4 pi G rho_b with mu(x) = x/(1 + x).
- MK1 (`fable52_push/MK1_one_dust_constant/RESULT.md`): NO VALUE; rows (per Mpc, canonical / alt): KiDS <= 1.00 / 0.765,
  groups 0.912-1.514 / 0.759-1.380, SPARC <= 7.08 / 5.62, Saturn <= 6.22e3, background >= 198.25 / 198.24, CMB-lensing
  Jeans >= 2.512e4, BBN >= 8.89e6. At large mu_K the static capped state is the whole share in a core of radius ~1.55/mu_K.
- COL1, TPA1: with the law on and the clock's gradient below a0, the clock's net self-force is suppressed by
  mu_K^2 / (mu_K^2 + k^2); the clock falls as test particles below 1/mu_K and folds; nothing removes infall energy.
- QSG2: form B's seed timing TIED with LCDM; coldness lines (per Mpc) POLY 1.78e6 / 1.78e5 / 1.0e5, TPA1 1.0e5 / 1.0e4-1.78e4
  / 5.6e3-1.0e4 (LIGHT / HEAVY-4 / HEAVY-5); ties at 1e8, 5.6e7 (POLY), 1.78e7, 5.6e6 (TPA1). Atomic-cooling threshold
  M(1e4 K) from QSG2's `M_of_T` (mu_gas 1.22).

## 2. Seen before freezing (design-time arithmetic, disclosed; none is a graded number)

1. The K(Q) part is exactly the relativistic Gamma = 2 polytrope: with rho0 = mu_K^2 (Q-1)/K, p = K rho0^2/(2 mu_K^2),
   e = rho0 c^2 + p. Newtonian core radius pi/mu_K. Its GR maximum mass, FROM MEMORY ~0.164 K_p^(1/2) in G = c = 1
   (K_p = 100 gives 1.64), i.e. M_max ~ 0.41 c^2/(G mu_K) ~ 8.6e18 Msun / (mu_K per Mpc): a 1e4-10^7.7 Msun hole needs
   mu_K ~ 1e11-1e15 per Mpc. Not graded until computed (T-E1).
2. In a dense core (g >> a0) the static law-on equation becomes Newtonian plus the n = 1 dust; TPA1's suppression needs
   the polarization unsaturated, so it does not act there.
3. The dust's pressure is zero-temperature (barotropic: internal energy is a function of the charge density only), so
   removing kinetic energy cannot remove it.
4. Rough E3 orders: a cap-held fold pulls gas inward by at most ~a0 for ~r/v; with S1's supply ((Omega_d/Omega_b) s^3/178
   of M_b) the dense (s = 0.03) cores get a tiny fold and the massive (s = 1) folds sit in gas of n ~ 0.1 cm^-3; a generous
   CDM-like supply in a compact z 20 core gave ~4-13 km/s in two hand-worked rows. Not graded until computed.
5. Inayoshi & Omukai 2012 (arXiv:1202.5380, abstract read 2026-11-19, PROVISIONAL): direct-collapse conditions after a
   shock: T > 6000 K / (n / 1e4 cm^-3) for n < 1e4 cm^-3; T > 5000-6000 K for n > 1e4 cm^-3.

## 3. Setups (frozen)

- a0 from `a0kit.footings()`; cosmology per footing from `closure_2026_11_07/F1A_primary_cmb_audit/parts/
  fit_B2_<footing>_cold.json` via the copied QSG3 library (Cosmo, System, focus, ceiling, PS functions, hole_test).
- Recorded mu_K set S_rec (per Mpc, physical): 0.1, 1 (QSG3 brackets); KiDS, groups (upper end), SPARC (footing values);
  198.25 / 198.24; 5.6e3; 6.22e3; 1.0e4; 1.78e4; 2.512e4; 1.0e5; 1.78e5; 1.78e6; 5.6e6; 8.89e6; 1.78e7; 5.6e7; 1.0e8.
  Upper rows (galaxies, local): KiDS, groups, SPARC, Saturn. Everything else is a lower (coldness / cosmology) line.
- Seed range: a hole counts for QSO1 if 1e4 <= M <= 10^7.7 Msun (QSG3's 1e4 floor; QSO1's top mass).
- Constants SI; Msun 1.98847e30 kg; mu_gas 1.22; T_gas 8000 K (atomic-cooling gas); c_s = sqrt(k T / (mu_gas m_p)).

### E1 dust core (T-E1, `qsg4_e1.py`)
- TOV for P = K_p rho0^2, e = rho0 + P (G = c = 1, K_p = 1), central rho0 on a log grid to past the maximum mass. m* = M_max
  / K_p^(1/2); C_crit = G M_max / (R c^2) at the maximum (onset of the radial instability: turning-point theorem, the
  perturbations obey the same barotropic EOS). Physical: K_p = 2 pi G / mu_K^2, so M_max = m* sqrt(2 pi) c^2 / (G mu_K).
- mu_need(M) = the mu_K with M_max(mu_K) = M, for M = 1e4, 1e5, 1e6, 10^6.9, 10^7.7. Window W = [mu_need(10^7.7), mu_need(1e4)].
- At each S_rec value: M_max, the GR radius at the maximum, pi/mu_K; the host halo mass needed for a share >= M_max
  (M_h = M_max (Omega_d + Omega_b)/Omega_d) and its Press-Schechter density at z 7.04 (QSG3's `ps_n_above`).
- Law-on bracket: (a) the static Newtonian law-on n = 1 core, d rho_d/dr = -(mu_K^2/K) g, g = nu(g_N/a0) g_N,
  nu(y) = 1/2 + sqrt(1/4 + 1/y), against law-off, as compactness at fixed mass; (b) the cap's addition a0 R^2/G at the
  GR radius relative to M_max; (c) the saturation mass a0 (2/mu_K)^2 / G (below it TPA1's suppression holds).
- Gate E1: some S_rec value gives M_max in the seed range AND some host can supply it (QSG3 grid share or a z >= 7.04 halo
  with n >= 1e-5 cMpc^-3); assembly into the core is ASSUMED (it needs E2's dissipation; most favourable).

### E2 beyond the fold, dissipative (T-E2, `qsg4_e2.py`)
- Theorem part (analytic, stated with its proof in RESULT.md): |K P| < a0 holds pointwise for every E (any stiffness F,
  any gamma_L), so the Pi part of the polarization's gravitating mass inside S is <= a0 |S| / (4 pi G) at every instant,
  whatever the clock's flow does. It is beaten only by changing W's barrier. Not covered and reported: the dust charge
  (held by its zero-temperature EOS: T-E1's TOV branch), W's energy (bounded per volume by (a0^2/K)[ln(1+u) - u/(1+u)],
  u = g/a0, evaluated at the hole scale), and the stiffness energy F (positive; not bounded by the theorem; the quadratic-F
  hedgehog estimate a0^2 Lstar^2 / c^4 as compactness, Lstar 21.7 / 22.9 pc from QX17, reported; the blend not evaluated).
- Delivered mass under ANY eps_d: D(R) = a0 R^2/G + m_stab(R; mu_K), m_stab = the largest m(<R) over the stable TOV branch
  (capped by the gathered share). Hole test = QSG3's `hole_test` at N_S = 1 (graded) and 1e3 (reported), M >= 1e4.
  Unstable route: a gathered share >= M_max(mu_K) collapses to a hole of mass >= M_max.
- Sinking (eps_d = 0.01, 0.1, 0.3, 1 of the kinetic energy removed at each central passage): on QSG3's grid (U, M_b 1e5-1e9,
  z_c 10, 15, 20, 30, s 1, 0.1, 0.03), amplitude falls by sqrt(1 - eps_d) per passage; N = ceil(2 ln(R_L/R_t) /
  (-ln(1 - eps_d))) passages (1 at eps_d = 1), T_sink = t_focus + (N - 1) pi / omega, omega^2 = (4 pi/3) G rho_c of the
  baryon core; R_t = pi/mu_K (if >= R_L: no pile-up beyond the static capped state). Gathered share M_g = QSG3's M_inf.
  At the same eps_d an M33-like z = 0 system is reported (M_b 8.6e9, rho 0.1 Msun/pc^3 core, R_L 3 kpc; FROM MEMORY scale).
- Gate E2: at some S_rec value and eps_d, some grid system makes a hole in the seed range by z 7.04 (T_sink <= t(7.04)
  - t(z_c)) by either the hole test or the unstable route. Also evaluated at mu_K = mu_need(M) for the five masses.

### E3 the fold as a trigger (T-E3, `qsg4_e3.py`)
- Systems: atomic-cooling halos, z_c 10, 15, 20; M_h = 1, 10, 100 x M(1e4 K, z_c); M_b = f_b M_h; s = 1, 0.1, 0.03;
  profile U (label rows; the exact sphere included, as QSG3) and P (reported); all gas in the core (generous).
- mu_K brackets: S_rec values 0.1, 1, KiDS, SPARC, 198.25, 5.6e3, 1.0e4, 1.78e4, 2.512e4, 1.0e5, 1.78e5, 8.89e6.
- Regime: fold-specific only if mu_K r_b <= 0.3 (QSG3's rule); else the clock collapses with the halo as self-gravitating
  dust and any coherent focus assumed there would apply to LCDM's CDM in the same halo: those rows are SHARED (TIED),
  reported, not label rows.
- Supply: S1 (QSG3: clock at its FRW mean, harmonic region M_harm, edge speed v_f = R_L |f'(t_f)|) if R_178 <= 1/mu_K;
  else S2: the clock's NFW (c = 4) density at r = 1/mu_K (cored below 1/mu_K by TPA1's suppression) filling r_b, all
  focusing at once, v_f = sqrt(G (M_b + M_sup) / r_b). Reported bracket S2c: the NFW cusp mass inside r_b.
- Ceiling for the spike: C_f(r) = a0 r^2/G + min[sqrt(2 mu_K^2 V(r) E_f / K), M_sup], E_f = (3/10) M_sup v_f^2 (the
  focusing clock's own infall energy). QSG3's all-clock ceiling reported. r_c = the radius where C_f(r_c) = M_sup.
- Impulse on gas at r: S1 U rows by direct time integration on the focus solution, Delta v(r) = integral of
  G min[M_sup min(1, (r/R(t))^3), C_f(r)] / r^2 dt over the fold window (R(t) = R_L |f(t)| < r_b), evaluated at
  max(r, r_c) (gas inside r_c feels the cap-held charge for the whole hold); S2 and P rows by 3 G M_in(R)/(R v_f),
  R = max(r, r_c), times max(1, the largest S1 numeric/formula ratio at r_4). Depth Delta Phi(r), duration
  3 max(r, r_c)/v_f, sound crossing r/c_s, cooling time (Cen 1992 rates, FROM MEMORY, CIE ionization) at T 8000 and 1e4 K.
- Gas radii r_4, r_5 enclosing 1e4, 1e5 Msun of core gas; n_pre = rho_b(r) / (mu_gas m_p).
- Trigger (IO12): T_post = 3 mu_gas m_p Delta v(r_4)^2 / (16 k), n_post = 4 n_pre(r_4); triggers if T_post >= 5000 K with
  n_post >= 1e4, or T_post >= 6000 K x (1e4 / n_post) with n_post < 1e4.
- Shape factor (reported; sets the condition text): Delta v x min(1, max(r_4, r_c) / (e r_b)); e_need = largest e that
  still triggers; P(e < e_need) = min(1, 0.5 (e_need / 0.17)^4.5) (QSG3's median and the shallower tail slope).
- Reported: eta_v = Delta v / c_s, eta_Phi = Delta Phi / c_s^2 at r_4, r_5; inflow boost (1 + eta_v^2)^1.5 against the
  shared c_s^3/G; the host flag where mu_K is below QSG2's TPA1 HEAVY line 5.6e3 (host formation assumed, EB1b).

## 4. Kill tests and labels (frozen)

- K1-K3 are QSG3's definitions and thresholds. Deterministic routes (E1, E2: every system meeting the condition makes
  the hole) use K1 as frozen (f = M_seed / M_b of the seeding system). A probabilistic trigger (E3) with occupation
  p = P(e < e_need) < 0.5 reports K1 as the probability, not a kill; p >= 0.5 uses K1 as frozen. E3 seed 1e5 Msun
  (FROM MEMORY typical direct-collapse mass), grown at duty 1 from z_c; K2 n = p n_PS(> M_h, z_c) for rows reaching
  10^6.9 by z 7.04; K3 rho = p 1e5 n_PS(> M_h, z_c).
- Route labels, per footing (always NOT ADOPTED):
  - ROUTE OPEN: the route's gate opens at an S_rec value (E3: on a P-profile row or with the median shape factor) and
    K1, K2, K3 pass.
  - OPEN ONLY IF <condition>: the gate opens only outside S_rec (E1, E2: inside W, with W's lower end <= 10 x the largest
    recorded upper row, Saturn 6.22e3), or only for U cores / shapes rounder than median / S2c (E3); and K1-K3 pass there.
  - ROUTE CLOSED [wall]: otherwise; [wall] names what closes it: [cap], [EOS] (no in-range hole at any S_rec value and W
    lies > 10 x above every recorded upper row), [trigger] (E3: no label row triggers), [K1] / [K2] / [K3].
  - NO VERDICT: a known answer the label rests on fails.
- Overall word for the fold seed, per footing: H-FOLD+ EXCLUDED (all three routes CLOSED); ALLOWED ONLY IF <condition>
  (some route OPEN ONLY IF, none OPEN); CONSISTENT (some route OPEN).

## 5. Known answers (`qsg4_ka.py`; a fail makes the rows resting on it NO VERDICT)

- KA1: TOV Gamma = 2, K_p = 100: M(rho0_c = 1.28e-3) = 1.400 +- 0.005 and M_max = 1.637 +- 0.01 (FROM MEMORY).
- KA2: Newtonian limit (rho0_c = 1e-8, K_p = 1): R and M within 1e-3 of Lane-Emden n = 1 (pi sqrt(K_p/2pi), 4 pi^2 rho_c
  (K_p/2pi)^1.5).
- KA3: largest 2GM/(Rc^2) over the computed sequence < 8/9 (Buchdahl).
- KA4: the copied QSG3 library reproduces QSG3's KA1 focus times (0.1533 / 0.0824 / 0.0712 / 0.0633 Gyr within 2e-4)
  and the cap at 1 pc (671 / 815 Msun) and c^4/(4 G a0) (1.63e23 / 1.34e23 within 1 %).
- KA5: law-on static n = 1 core at central field 1e6 a0: radius within 1e-3 of pi/mu_K.
- KA6: S1 impulse, naive, U row (M_b 1e8, z_c 15, s 1): numeric / formula within 10 % at r = 1e-3 R_L.
- KA7: a harmonic oscillator integrated with eps_d removed at each centre crossing: amplitude after N crossings and the time
  match the closed form within 1 %.

## 6. MUTATE (separate output files; each must change a route label)

- MUT-1 (E3): S1's supply replaced by the full clock share (Omega_d/Omega_b) M_b focusing at once (cap and dust ceiling
  kept). It must change E3's label (word or [wall]).
- MUT-2 (E1): m* -> 1e-12 m* (a dust 1e12 times softer at high density). E1's gate must open at an S_rec value and the
  label must change (word or [wall]).
If a MUTATE does not change its label, that is disclosed as "does not bite".

## 7. Resources and files

nice -n 15, OMP_NUM_THREADS=1, PYTHONDONTWRITEBYTECODE=1, RAM < 2 GB, minutes; nothing downloaded; relative paths only
(REPO = parents[2]). Scripts write *.out and *.json with wall time. RESULT.md: verdict first, under ~100 lines, header
"kappa = 1/2 FITTED; not theory closed. Adopts nothing. NOT ADOPTED candidate."
