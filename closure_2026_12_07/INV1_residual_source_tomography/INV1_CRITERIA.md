# INV1 frozen criteria: residual source tomography (rule 6 run backwards). A data diagnostic, not an action

Written and committed alone, before any INV1 script or number. NOT BLIND: the record's earlier numbers on the same
inputs are known and named below. kappa = 1/2 and 5.41 are FITTED. Form B, rule 6 and P9 stay ADOPTED; this lane
adopts nothing, relabels no row and changes no frozen file. Footings canonical (a0 9.3603e-11) and alt (1.1312e-10),
never pooled. "Cold dark energy", never "cold dark matter". No particle is adopted: a fermion mass printed here is
information only (the no-particle rule is lifted only inside particle_path_a/).

Idea (from the outside model Neon; graded, not assumed): with the record's static law and NO cold component (rule 6
off), compute the residual density each hot system needs,
  Delta_rho(r) = rho_tot_obs(r) - rho_b(r) - rho_phantom_law[rho_b](r),
and ask whether that residual has a common phase-space ceiling, is proportional to the gas, or neither.

## What the record already knows (named before any number)

- QX18 (closure_2026_11_06): plain law on the 7 Humphrey+2006 X-ray ellipticals, Kroupa, gas neglected: D = +0.210 /
  +0.189 dex; carried by NGC 720, 4649, 4472, 1407 (+0.22 to +0.51); NGC 4125, 4261, 6482 within 0.08 of zero;
  shortfall grows outward 2 -> 8 Re in 7 of 7. "Gas to null" at 8 Re 0.3 to 6.3 M*.
- EIM1 (closure_2026_12_07): Kroupa + B18 hot gas D +0.173 / +0.153; NOT EVALUABLE as a word; outward growth remains.
- QX20: the plain law's miss is a STEP between X-ray-hot systems and cold discs (SPARC +0.027 / -0.001, ellipticals
  +0.21 / +0.19, groups +0.26 / +0.23, X-COP +0.47 / +0.44 dex); flat in g_N and f_gas inside the hot class.
- RB1 / RB1R: form B on hot systems; X-COP f_ret near 1 at the deepest wells; law-only Bullet M300 1.112e14 / 7.337e13
  Msun (canonical) against 3.5e14 / 2.3e14 observed (Z -4.55 / -4.54).
- Phase-space work: particle_path_a/PA2, PA5 (Pauli-limited fermion medium, inside path A only), and the June 2026
  reviews (opus_48_extended_research/reviews/CLUSTER_RESIDUAL_CLOSURE_2026-06-19.md and siblings) on a cluster residual.
  INV1 does not re-grade any of them.
- Literature (read before freezing; numbers as the papers print them): Combes, arXiv:2611.08702 (extended HIFLUGCS,
  106 clusters, 20 kpc to R500; residual "proportional to the total gas mass", M_dark / M_MOND on average 0.53 simple,
  0.41 RAR; a PNAS acceptance is in the comments, no journal reference seen). Famaey, Pizzuti & Saltas,
  arXiv:2410.02612 (16 CLASH clusters; missing-to-hot-gas density ratio of order 10 inside about 400 kpc). Famaey,
  arXiv:2605.10022 (Bullet residual: Plummers 5.8e14 Msun a 430 kpc main, 1e14 Msun a 150 kpc sub). Hernandez,
  arXiv:2604.10811 v3 (now titled "A detailed MOND modelling of the Bullet Cluster", accepted ApJL): Section IV
  "9.985 x 10^14" QUMOND total (Table 1 prints 9.989) against R26's kappa map "12.922 x 10^14" in a 1500 x 1100 kpc
  region, residual 2.933e14; nu = [1 + (1 + 4/x)^1/2]/2 (identical to the record's law), a0 1.2e-10, grid 50 Mpc
  deep, no external field.

## Inputs (reused, read-only; nothing fetched)

- **E (7 ellipticals):** M_obs(r) = Humphrey+2006 NFW+stars (QX18 / QX16-fixed per-row binding). Stars: Hernquist
  a = Re/1.8153, Kroupa ups_krou (primary), Salpeter ups_salp (bracket). Gas: EIM1's B18 beta model at the Humphrey
  distance (EIM1's gas_factory, read-only). Shells in r/Re, edges 2, 2.83, 4, 5.66, 8 (4 shells). Aperture for (b): 8 Re.
  Stellar central dispersion (bracket sigma): B18 values from EIM1_INPUTS.md: 235.6, 264.9, 238.2, 296.4, 280.8, 329.1,
  316.8 km/s (NGC 720, 1407, 4125, 4261, 4472, 4649, 6482).
- **X (12 X-COP clusters):** RB1's PROF construction: M_obs = M_FORW, gas = MGAS, stars = MSTAR where the file exists
  (7 clusters), else RB1's median f_star(x) imputation (5 clusters). Primary sample = all 12; bracket = the 7 with
  measured stars. Shells in r/R500 (R500 from xcop_r500_ettori2019.json, as RB1), edges 0.1, 0.2, 0.35, 0.5, 0.75, 1.0;
  a shell is used only if both edges lie inside the finite range of all three profiles. Aperture for (b): R500, or the
  largest finite radius in [0.75, 1.0] R500 if R500 is not reached; else the cluster is dropped from (b) (printed).
- **SPARC (control):** QX5's sparc() loader (Q <= 2, inc >= 30, eV/V <= 0.1) as QX20 used it.
- **Bullet:** RB1's own Bullet model (UX6 Plummers + RB1's projected-mass code, copied); law-only row.

## Definitions

- M_law(r) = g_law(G M_b(r)/r^2) r^2 / G, g_law = g_N/2 + sqrt(g_N^2/4 + a0 g_N) (the law; spherical, so exact).
- Residual (Neon's, primary): Delta_M(<r) = M_obs(r) - M_law(r). Per shell: Delta_rho = [Delta_M(r2) - Delta_M(r1)] /
  (4 pi (r2^3 - r1^3)/3). This is rho_tot - rho_b - rho_phantom exactly, shell-averaged.
- Inverse-law source (bracket, reported): the cold SOURCE mass the law needs, M_src(<r) = g_N,req r^2/G - M_b(r), with
  g_N,req = g_obs^2 / (a0 + g_obs), g_obs = G M_obs / r^2.
- sigma (primary): isothermal one-dimensional dispersion of the total potential at the shell's geometric mid-radius,
  sigma^2 = G M_obs(r_m) / (2 r_m). Bracket (E only): B18 central stellar sigma, constant. No X-ray temperature
  profile is on disk for X-COP; none is fetched.
- Delta_Q = Delta_rho / sigma^3 in Msun kpc^-3 (km/s)^-3, on shells with Delta_rho > 0. Q_max = max over a system's shells.
- Fermion mass (information only): Pauli, m^4 >= rho h^3 / (g (2 pi sigma^2)^(3/2)), g = 2; Tremaine-Gunn thermal
  relic, twice that right-hand side. Printed in eV.
- K = Delta_M(<r_ap) / M_gas(<r_ap) per hot system.

## Readings (lines fixed now)

Hot sample H = 7 E + 12 X (19 systems), each footing separately.

**(a) COMMON CEILING** on a footing if all of:
- a1: sd of log10 Q_max over H <= 0.30 dex;
- a2: |mean log10 Q_max (E) - mean log10 Q_max (X)| <= 0.30 dex;
- a3: in at least 2/3 of H, Q_max is not at the innermost used shell (a Q_max is "at the inner edge" when the innermost
  shell's Delta_Q exceeds every other shell's by more than 0.05 dex). A maximum that sits at the data's inner edge is a
  boundary, not a ceiling.
Else NO COMMON CEILING. If COMMON CEILING, print the implied fermion mass at the median Q_max (information). Either way
print the per-class implied masses as information.

**(b) GAS-PROPORTIONAL** on a footing if all of:
- b1: Delta_M(<r_ap) > 0 in at least 90 % of the H systems graded for (b);
- b2: sd of log10 K over those with Delta_M > 0 <= 0.25 dex;
- b3: |mean log10 K (E) - mean log10 K (X)| <= 0.25 dex.
Else NOT GAS-PROPORTIONAL. Reported beside it, information: the X-only scatter and median of K (the class Combes
measured), the median Delta_M / M_law at R500 (Combes' M_dark / M_MOND), the inner-shell Delta_rho / rho_gas (Famaey et
al. 2024's ratio of about 10), and the Bullet's K in its 300 kpc cylinders (projected; not graded).

**(c) NEITHER** if (a) and (b) both fail. Final word per footing: (a), (b), (a) AND (b), or (c) NEITHER.

Brackets reported, never graded: Salpeter stars (E), the 7 X-COP clusters with measured stars, the stellar sigma (E),
the inverse-law source M_src in place of Delta_M.

## Controls (all must pass, else the word is NOT EVALUABLE)

- K1 SPARC: median over all points of (M_obs - M_law)/M_obs, |.| <= 0.10 on each footing (the law with no cold works on
  discs; the control where Delta_rho should be about 0).
- K2 Newton twin on SPARC (a0 -> 0): the same median >= 0.25 (the control can see a residual).
- K3 the E model reproduces QX18's D (Kroupa, no gas) 0.2099 / 0.1888 within 1e-3.
- K4 the copied Bullet code reproduces RB1's law-only M300 1.1121e14 / 7.3373e13 (canonical) within 0.5 %.
- K5 bookkeeping: sum of shell Delta_M plus Delta_M(<inner edge) equals Delta_M(<outer edge) to 1e-9 relative.

## MUTATE twin (inv1.py --mutate, separate outputs inv1_MUTATE.*)

- T1 planted gas proportionality: every hot shell's Delta_M := 2.0 x its shell gas mass (Delta_M(<r) := 2 M_gas(<r)).
  Must read GAS-PROPORTIONAL on both footings.
- T2 planted ceiling: every hot shell's Delta_rho := Q0 sigma^3 with Q0 = the main run's median Q_max. Must read
  COMMON CEILING on both footings.
- T3 scrambled: each system's main Delta_M multiplied by 10^(+0.5) or 10^(-0.5) alternately by name order. Must read
  NOT GAS-PROPORTIONAL and NO COMMON CEILING on both footings.
- The twin BITES if T1, T2 and T3 all read as required and at least one of T1/T2 flips a main reading. Exit 1 if not.

## Information row GRN1 (no graded word; one control)

On RB1's own Bullet model (UX6 gas Plummers, RB1's two galaxy Plummers, its a0/1000 regulator), law only:
- Hernandez's numbers as read (9.985 text / 9.989 Table 1 vs 12.922; 77.3 % / 77.3 %; residual 2.933 / 2.937 e14).
- Galaxies smooth (RB1) vs grainy: each galaxy Plummer replaced by equal Plummer clumps of a = 2 kpc, 219 in all,
  164 / 55 by stellar mass, 3D positions drawn from the parent Plummer (seed 20261207).
- Phantom (= law minus Newton, by Gauss flux of RB1's extra field) in: the 300 kpc cylinders at BCG1 / BCG3 (RB1's
  surface method, +-18 Mpc); Hernandez's box x [-340, 1160] kpc, y [-440, 660] kpc, z +-25 Mpc; the same box at
  z +-2 Mpc; spheres of 3 and 10 Mpc about the baryon barycentre. Footings canonical, alt, and a0 1.2e-10 (Hernandez's).
- K7 Gauss: grainy / smooth phantom in the 10 Mpc sphere within 1 % (the monopole is fixed at r >> R_cluster).
- Reported: the grainy gain in each 300 kpc cylinder and in the box (redistribution onto galaxies); the share of the
  box phantom from |z| > 2 Mpc (a domain effect); the box phantom against Hernandez's M_p 7.240e14 (raw, and scaled by
  sqrt of the baryon ratio 2.748e14 / ours, information).

## By-hand expectations (before any number)

- (a): NO COMMON CEILING. Elliptical densities at 2-8 Re (~1e7 Msun/kpc^3) are ~100x X-COP's at 0.1-1 R500 and their
  sigma ~4x lower, so Q_max should differ by ~3 dex between classes; Q_max should sit at the inner edge in most systems.
- (b): NOT GAS-PROPORTIONAL across H: three ellipticals have about zero residual (QX18), so K there is near 0 or
  negative; X-COP alone may be near-constant (K ~ 3-6, scatter ~0.15-0.2 dex), as Combes reports for HIFLUGCS.
- Final: (c) NEITHER on both footings, with the X-COP-only gas ratio reported as the Combes-like information.
- K1-K5 pass; K7 holds to well under 1 %; the grainy gain inside 300 kpc is under 10 %; a sizeable share (tens of
  percent) of the box phantom lies at |z| > 2 Mpc.

## Lean

INV1.lean: `decide` on the printed numbers (scaled to integers) against each line and the final words. INV1_MUTATE.lean:
a planted false comparison (a reading that the printed numbers refuse); must exit 1.

Run at nice 15. Script inv1.py -> inv1.out / inv1.json; twin inv1_MUTATE.*. Any change after this file is committed is
a dated, disclosed departure, committed alone before the result.
