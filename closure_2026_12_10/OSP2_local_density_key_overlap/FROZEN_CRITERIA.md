# OSP2 frozen criteria: can a stiffness keyed on local densities, mu_eff(rho_b) or mu_eff(rho_b, n), separate the sites?

Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* stay
FITTED. The cold component is cold dark energy, a gravitating field component, never a particle. Footings canonical
a0 = 9.3603e-11 / alt 1.1312e-10 m/s^2, never pooled. Numbers printed in SI (kg/m^3, per Mpc) beside Msun/kpc^3.

## Disclosure (written before any script)
Read before freezing: OSP1 FROZEN_CRITERIA.md, RESULT.md, osp1.py; FLH1 FROZEN_CRITERIA.md:48-58 and RESULT.md; JCL1
JOINT_CLOSURE_STATEMENT.md section 5 (:71-79); neon_push/01_THEORY.md:143; KD1 kd1.json (omega_b, omega_d, h per footing);
MK1 RESULT.md:24-57 (rows 1, 5, 6), :69; SLR1 census_A.md:25 (R13), :117 (C56); census_B.md:20-24; SLR2a
FROZEN_CRITERIA.md:105-110; NED2 FROZEN_CRITERIA.md:122; SLR2b RESULT.md:1-40 and FROZEN_CRITERIA.md:36-69 and
slr2b_screen.out:3; CP02 RESULT.md:7 and growth_derivation/BBN_STATIC_AUDIT.md:22; FN4c FROZEN_CRITERIA.md:28; KO1R
RESULT.md:98; ONE1 one1_kids.py:20-35, 118-135; STIFF1.md head (local, other stream, not graded). No script, probe or
numerical run was made before this file was committed. Rough hand arithmetic was done and is disclosed: (i) at z 0 the
forest interval [0.1, 10] x mean still lies inside the wells' baryon interval, so the brief's MUTATE (forest at z = 0)
is expected NOT to flip a T2 word; it is kept, run and reported, and a second mutant M-b (forest at z = 3e4) is added as
the binding one; (ii) the z 3400 mean baryon density sits within ~0.01 dex of the b = 1 budget at 1 kpc for M_b = 1e12.
Found while reading, to be reported: SLR2b already graded a baryon-density key (K4, rho_b: FAILS AT H6, RESULT.md:17)
and a delta_b key (K3: FAILS AT H7 / H9, RESULT.md:16), by a background-track growth argument, not by this overlap test.

## Record inputs (quoted, file:line)
- Footings: omega_b, omega_d, h from KD1 kd1.json:41-43 (canonical), :528-530 (alt). rho_b(z) = omega_b rho_c100 (1+z)^3,
  n(z) = omega_d rho_c100 (1+z)^3, rho_c100 = 3 (100 km/s/Mpc)^2/(8 pi G).
- Large sites: forest c_s <= 13 km/s at z 2 at the mean cold density, mu_F = sqrt(4 pi G n(z))/c_s (FLH1 FROZEN:52; census_A
  R13 :25; z range 2-3); z 3400: mu_K >= 198.25 (MK1 RESULT.md:50, KD1 B1a FROZEN_CRITERIA.md:64; background, at the mean);
  BBN: mu_K >= 8.89e6 per Mpc (CP02 RESULT.md:7; census_B.md:22) at T = 0.1 MeV, a* = 1/(1 + T/(k_B T0)), T0 2.7255 K
  (BBN_STATIC_AUDIT.md:22; at the mean); lensing web mu >= 10 per Mpc (census_A C56 :117): epoch and scale NOT TRACED,
  printed, not used in any word.
- Small sites: KiDS host-free wells mu_K <= 1.00 / 0.765 per Mpc (MK1 RESULT.md:55), graded region M_b 1e10, 1e11, 1e12 Msun,
  r in [1 kpc, min(1 Mpc, r_c)] (SLR2a FROZEN_CRITERIA.md:109), r_c = 57.5 r_M (MK1 RESULT.md:69, smallest m), r_M =
  sqrt(G M_b/a0); lens redshift 0.1 < z < 0.5 (FN4c FROZEN_CRITERIA.md:28; KO1R RESULT.md:98). SPARC wells <= 7.08 / 5.62
  (MK1 RESULT.md:54), M_b 1e9, 1e10, 1e11, r in [1, 30] kpc (SLR2a :109), z = 0. Beside: SLR2b's KiDS soft region inner edge
  30 kpc at z 0.3 (SLR2b FROZEN :59).
- K0 anchors: FLH1 17.0 per Mpc (flh1_numbers.out:33, as OSP1 K0b); SLR2b rhobar_b0 = 6.2085e-09 Msun/pc^3
  (slr2b_screen.out:3).

## Physics (frozen)
- ASSUMPTION D: the forest bound holds for gas and cold density within one decade of the mean either side,
  delta in [0.1, 10], over z in [2, 3]: rho_b in [0.1 rho_b(2), 10 rho_b(3)], n in [0.1 n(2), 10 n(3)]. Beside: [0.3, 3].
- z 3400 and BBN sites: the mean point (rho_b, n) at that epoch (interval of zero width).
- Well baryon interval (budget bracket b in {1, 3, 10}): lower = rho_b(z_host), upper = 3 b M_b/(4 pi r^3) at r = r_in;
  also printed at r = r_out. Union over the KiDS redshifts: lower rho_b(0.1). SPARC: the same budget bound, and beside
  (not in the word) an exponential-disc midplane estimate rho = M_b/(4 pi R_d^2 z_d) exp(-r/R_d), R_d = 1, 2, 4 kpc for
  M_b = 1e9, 1e10, 1e11, z_d = 0.1 R_d.
- Well cold interval: lower = n(z_host) (union: n(0.1)); upper = n(0.5) + mu_lim^2 D(r_in)/(4 pi G) (FLH1's hydrostatic
  excess n = mu^2 dPhi/(4 pi G), at the ceiling mu_lim, which bounds every mu <= mu_lim), D(r) = Phi(r_ref) - Phi(r) in the
  law field of a point mass, g = g_N nu(g_N/a0), nu(y) = 1/2 + sqrt(1/4 + 1/y), zero point r_ref = 2 r_out (FLH1 FROZEN:54).
- Profile lemma (to be stated in RESULT): budget(r) and D(r) both fall with r, so the union over r of the per-radius well
  rectangles [rho_lo, budget(r)] x [n_lo, n_lo' + hydro(r)] is the r = r_in rectangle; the rectangle test is exact for it.
- Overlap of [a1, b1] and [a2, b2]: max(a) <= min(b). Gap (if empty) = log10(max(a)/min(b)) dex. Slope a key needs across
  the gap: s = ln(mu_large/mu_small)/ln(rho_large-site edge / rho_small-site edge), nearest edges, sign printed.
- A (large, small) pair is CLOSED for the class iff the intervals (T2) / rectangles (T3) intersect for every M_b of the
  small site; it is printed per b and per footing.

## Tests (both footings, by script, never pooled)
- T1 site table: bound, epoch, rho_b and n intervals (kg/m^3 and Msun/kpc^3), source file:line.
- T2 overlap matrix, one-variable key: {forest, z 3400, BBN} x {KiDS, SPARC}, per b, per M_b, per footing; beside D [0.3, 3].
- T3 the same with (rho_b, n) rectangles.
- T4 epochs where rho_b(z) = 1e-24, 1e-21, 1e-19 kg/m^3; bounds on record applying inside that window, quoted by
  file:line if traceable, else NONE ON RECORD.
- T5 sensitivity: forest delta range [1/x, x] on a grid x = 1 ... 10, and b on a grid 1e-6 ... 10: the smallest x and the
  smallest b at which forest / KiDS still overlaps (every M_b), with the margins in dex at both interval ends.

## Controls (any failure -> NOT EVALUABLE)
- K0a: mu_F(z 2, 13 km/s) = 17.0 per Mpc within 1 %. K0b: rho_b0 vs SLR2b's 6.2085e-09 Msun/pc^3 within 1 %.
- K1: planted pair, large site [1e-30, 1e-29], small site [1e-23, 1e-22] kg/m^3: must read NOT CLOSED with gap 6.000 dex.
- MUTATE (`--mutate`, osp2_MUTATE.out/.json): M-a the forest at z = 0 (brief's mutant; expected not to bite, reported);
  M-b the forest at z = 3e4 (binding): must change at least one T2 word. The mutant run prints the changed cells per
  mutant and exits 1.
- SI check: osp2_si_check.py, no shared code, recomputes two cells (forest/KiDS M_b 1e12 b 1 canonical overlap edges;
  z 3400/KiDS M_b 1e12 b 1 alt gap) within 1e-6 relative.

## The word (frozen)
LOCAL-DENSITY KEYS CLOSED (conditional on D and the budget bracket) iff, on both footings, forest and KiDS wells overlap
in rho_b for every b in {1, 3, 10} (T2) AND in the (rho_b, n) rectangle (T3). CLOSED FOR THE ONE-VARIABLE KEY ONLY if T2
holds and T3 does not. Otherwise OPEN, with the gap in dex and the slope a key would need. NOT EVALUABLE if a control
fails or the KiDS ceiling's radii and redshift cannot be traced. RESULT.md carries the fixed paragraph of the brief.
