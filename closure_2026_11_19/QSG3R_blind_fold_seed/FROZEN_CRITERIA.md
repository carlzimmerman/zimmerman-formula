# QSG3R FROZEN CRITERIA (blind twin): does the clock's central fold seed a black hole? (2026-11-19)

kappa = 1/2 FITTED; not theory closed. Adopts nothing. NOT ADOPTED candidate. BLIND twin: built only from COL1
(`fable52_push/COL1_clock_collapse/`), FB1 (`fable52_push/FB1_form_b_from_the_action/NOTE.md`), MK1
(`fable52_push/MK1_one_dust_constant/RESULT.md`), a0kit and F1A's `fit_B2_*_cold.json`. No other lane of this date opened.
Written before any script exists and before any graded number. Mental order-of-magnitude estimates were made while
designing (disclosed in RESULT).

## 0. Hypothesis
H-FOLD: clock charge (and/or its K(Q) dust) focused at COL1's central fold collapses into a black hole (direct-collapse
channel), giving naked holes like A2744-QSO1 (z 7.04; 10^6.9 / 10^7.3 / 10^7.7 Msun).

## 1. Setups and inputs (both footings, never pooled)
- a0 = `a0kit.footings()[footing]`. Cosmology: F1A `fit_B2_{footing}_cold.json` pars (h, ob, oc), flat, Lambda = 1 - Om.
  Clock mean charge n_d0 = (oc/h^2) rho_c0 (the cold component of the fit is the clock's dust; form B, counted once).
- **S0 (COL1's setup, rebuilt):** baryon Plummer mass eps = 1 kpc, smoothstep ramp over 1 Gyr from z_i = 10; clock =
  test shells in Hubble flow at z_i, background term as COL1's `col1_focus_check.py` (mean density + Lambda);
  log M_b in {9.4, 10.45, 10.7, 10.9}. Units kpc, km/s, Msun, G = 4.30091e-6.
- **Brackets (reported, label-setting only where said):** eps in {0.3, 1, 3} kpc; z_i in {10, 20};
  mu_K in {0.1, 1, 198, 2.512e4, 8.9e6} per Mpc (physical); epsilon (specific energy available) primary
  |Phi_b(0)| = G M_b/eps plus the initial Hubble kinetic term, generous (1000 km/s)^2 (GRADED), reported c^2/2.
- M_core = clock charge initially inside eps; M_all = clock charge whose test shell reaches r = 0 by z = 7.04 (S0).

## 2. Derivation 1, the action's own bound (reading P)
Gauss on the law sector: |K P| < a0, so polarization charge inside any sphere r is < a0 r^2/G. The rest is dust,
n_d = mu_K^2 h/K, with internal energy density K n_d^2/(2 mu_K^2) (n = 1 polytrope). Cauchy-Schwarz on the ball:
U_in >= 3 G M_d(<r)^2/(2 mu_K^2 r^3). Energy: U_in <= U_max = 2 M_all eps + 1.5 G M_all^2 mu_K (external work plus a
Hardy-Littlewood-Sobolev self-gravity allowance). So
  **M_cap,P(r) = min(M_core, a0 r^2/G + sqrt((2/3) mu_K^2 r^3 U_max / G))** (graded, generous: point-focus geometry,
  i.e. every core shell at r = 0 together). The local homologous form (2/3) mu_K^2 r^3 eps/G is reported.
Tabled at r = 1 pc, 0.01 pc, R_s(M), 1e3 R_s(M), M in {1e4, 10^6.9, 10^7.3, 10^7.7}, both footings, five mu_K.

## 3. Derivation 2, geometry with the caps off (reading I)
Caps off = no flux cap (P unbounded, U(y) -> y) and no dust pressure: the clock is pressureless test particles.
- I-a: S0's own Plummer core (exact spherical, radial): anharmonic arrival spread; M(<R, t) maximised over t from
  test shells (small-window formula over the roots of t0(r0) = t).
- I-b: homogeneous ellipsoidal core, axes from the BBKS peak Hessian (my conditional-Gaussian sampler with the |det|
  peak weight, nu = 3, Gaussian filter), frequencies from the ellipsoid index symbols; Hubble start, no spin.
  Graded at the 1st percentile roundest shape (generous), median reported.
- I-c: homogeneous sphere with rigid rotation Omega = 4.56 lambda omega0 (halo-equivalent TTT spin); graded at the 1st
  percentile of my TTT lambda distribution (generous), median reported; the clock's own shear bracket
  Omega/omega in {1e-2, 1e-4, 1e-6} reported.
- Fraction inside R of the linearly mapped uniform sphere from the exact slab-integral formula; max over time.
- I0 (homogeneous sphere, zero spin, caps off): point focus, a measure-zero case. **Reported; sets no label.**
Graded: **M_cap,I = max over {I-a, I-b, I-c} of max_t M(<R)**.

## 4. Kill tests (evaluation order K4, K1, K2, K3; "first kill" = first in this order that bites)
- **K4 (formation):** bites if no M in [1e4, M_avail] has M_cap(1e3 R_s(M)) >= M (C = 1e3 graded, C = 1 reported).
  Reading P: graded at S0 (eps 1 kpc, z_i 10), all four masses, generous eps, at **all five** mu_K; P's K4 bites only if
  it bites at every mu_K and mass. Reading I: graded at S0, log M_b 10.45 (all masses reported).
- **K1 (local overproduction, PROVISIONAL):** bites if the predicted nuclear hole of an M33 analog exceeds 1500 Msun
  (Gebhardt+01, astro-ph/0107135, AJ). Reported: NGC 205, 3.8e4 Msun 3 sigma (Valluri+05, astro-ph/0502493, ApJ 628,
  137); 6.8(+95.6, -6.7)e3 Msun 3 sigma (Nguyen+19, arXiv 1901.05496, ApJ 872, 104; from a search summary only).
- **K2 (abundance):** bites if n(M_BH >= 10^6.9 at z 7.04) < 1e-5 or > 1e-3 cMpc^-3 (LRD bracket 1e-5..1e-4; high line
  ten times its top). Abundance stand-in: Press-Schechter on F1A's linear spectrum (BBKS transfer, FROM MEMORY formula),
  flagged generous (the clock does not cluster below 1/mu_K in the action).
- **K3 (local mass density, PROVISIONAL):** bites if the fold channel's rho_BH(z 0) > 6.5e5 (h/0.7)^2 Msun Mpc^-3
  (Marconi+04 4.6 +1.9 -1.4, astro-ph/0311619, MNRAS 351, 169).
- Where a hole forms: Eddington growth eps_r 0.1, duty 1 and 0.5, t_Edd from SI constants; seed vs halo-equivalent mass
  M_h (core x R_vir, x in {0.05, 0.1, 0.2}, Delta 18 pi^2) and epoch z_f in {10, 15, 20}; required seeds for the three
  QSO1 masses. I0 variants: I0-s seed only; I0-r seed plus every radial clock shell reaching the centre.

## 5. Labels (per footing; always NOT ADOPTED)
- **H-FOLD EXCLUDED** if K4 bites in P (all mu_K, all masses) and in I.
- **H-FOLD ALLOWED ONLY IF <caps lifted by a term beyond action (A)>** if K4 bites in P, passes in I, and K1-K3 pass in I.
  If K4 passes in I and a later kill bites there, EXCLUDED (named kill).
- **H-FOLD CONSISTENT** if K4 passes in P at some record mu_K and K1-K3 do not bite.
- If KA3 fails: P is NO VERDICT for that footing. If KA2 fails: I-c uses lambda = 0.04 (brief) as a flagged stand-in.
  If KA4 fails: I-b uses the analytic sampler only, flagged. If KA1 fails: S0 is not COL1's setup; label NO VERDICT.

## 6. Known answers (frozen lines)
- KA1: my S0 test-shell focus time vs COL1's graded event (J 1200): canonical 0.1532 / 0.0823 / 0.0711 / 0.0632, alt
  0.1532 / 0.0823 / 0.0711 / 0.0633 Gyr: |rel diff| <= 0.01 every row.
- KA2: TTT spin (my 128^3 Gaussian-field Monte Carlo, Lagrangian patches around nu >= 2.5 peaks, J = a^2 Ddot eps T I,
  lambda at top-hat turnaround): median lambda in [0.02, 0.10] (brief: ~0.04).
- KA3: direct 1-D Lagrangian collapse of n = 1 dust (self-gravity on, harmonic external force, cold start): max over
  time of M(<r) / (graded bound) <= 1 at every tested r, and >= 0.05 at the bounce radius.
- KA4: BBKS shape: median e of my analytic sampler vs grid peaks (same field, nu >= 2.5) within 30 %.
- KA5: Eddington growth integrator vs closed-form exponential, rel 1e-6; t_Edd from SI constants reported.
- KA6: Lane-Emden n = 1 radius with p = K n^2/(2 mu^2) equals pi/mu to 1e-4.

## 7. MUTATE (separate output files; each must flip what it names)
- MUT-P: in P, dust internal energy set to zero and a0 -> 1e30 a0. K4 in P must flip BITES -> PASSES; P's first kill
  must move off K4.
- MUT-I: in I, shape spherical, spin zero, homogeneous core (I0 promoted). K4 in I must flip BITES -> PASSES.
- MUT-L: MUT-P + MUT-I + K1/K2/K3 lines removed. The label must flip from its primary value to CONSISTENT.

## 8. Rules
Relative paths only (REPO = parents[2]); nice -n 15, OMP_NUM_THREADS = 1, RAM < 2 GB, minutes. Untracked; no git
writes. Later changes only as AMENDMENT_A#.md, disclosed, before the numbers they affect.
