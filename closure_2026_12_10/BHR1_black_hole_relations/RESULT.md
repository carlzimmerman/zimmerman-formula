# BHR1 RESULT: form B's black-hole relations

Lane BHR1, 2026-12-10. Carl's decision (2026-12-10). Criteria: FROZEN_CRITERIA.md (origin 14c9d501af, committed alone
before any script or number). Information only: adopts nothing, changes no gate word. kappa = 1/2, X = 5.41 and L* are
FITTED. Footings never pooled. Cold dark energy is a gravitating field component. The black-hole metric is BHS1's.

## Verdict in plain words

Form B does not change black-hole physics where black holes live. Every hole on disk sits deep in the Newtonian
regime. The law, a0 and the khronon leave no mark on the M-sigma slope or normalisation, early growth, GW speed or the
PTA band. The one place form B makes its own prediction is the King feedback balance in low-sigma, large-R_e hosts.
There the law should lower M_BH by 1/(1 + a0 R_e/(2 sigma^2)). The data move the other way: TENSION (canonical) and
INCONSISTENT at the frozen threshold's edge (alt), under the named assumption that the halt radius is R_e. The
M-sigma normalisation matches only in the rule-5 reading, where f_g = 1/(1 + X). That number is LCDM's Omega_b/Omega_m
because X is fitted to the CMB, so it carries no form-B-only information. The "fixed fraction of baryons" reading puts
a0 into M-sigma, and it fails: bulges give a0_est/a0 of about 20-24, so the deep regime does not apply to them. M-sigma
gives no independent kappa. T_H at a0 against de Sitter is a rewriting of the a0 tie (P5-P7), not a link
(NUMEROLOGY).

## Table (every number from bhr1.json; footings separate)

| # | relation | equation | prediction | data on disk | word | a0 appears |
|---|---|---|---|---|---|---|
| R1 | M_BH-sigma slope | M = f_g kappa_es sigma^4/(pi G^2) | 4 | vdB 2016 (177 clean): 4.68 [95 % 4.13, 5.31]; Gaspari (73): 4.33 [3.70, 5.15] | vdB TENSION; Gaspari CONSISTENT | no |
| R1 | normalisation at 200 km/s | same, f_g = 1/(1+X) (rule 5) / 1 (law) | log M 8.49 / 9.30 | vdB 8.27 +- 0.57 (pop); Gaspari 8.53 +- 0.39 | rule5 CONSISTENT both; law CONSISTENT vdB, TENSION Gaspari | no |
| R1L | low-sigma suppression (form-B-only) | M x 1/(1 + a0 R_e/(2 sigma^2)) | c = -1 (LCDM: 0) | vdB 177: c = +1.04 [-0.34, 2.56] canonical, +0.88 [-0.31, 2.22] alt | canonical TENSION; alt INCONSISTENT (offset 1.88 vs threshold 1.88, edge) | yes |
| R2 | fixed baryon fraction, M-V_f | M = eps V_f^4/(G a0) | 4 | Davis 2019 (42): 6.68 [4.75, 8.61] | TENSION | yes |
| R2 | M-M_sph / M-M_gal | M = eps M_b | 1 | 1.14 [1.02, 1.26] / 1.52 [1.32, 1.74] (93) | TENSION / INCONSISTENT | yes |
| R2 | a0 cross-check | a0_est = (81/4) sigma^4/(G M_sph) | a0_est/a0 = 1 | median 24.1 canonical, 19.9 alt (73) | deep reading does NOT apply to bulges; no independent kappa | yes |
| R3 | sphere of influence vs r_M | Q = sigma^4/(G M a0) = (r_M/r_infl)^2 | Q > 1 all; on M-sigma Q = 415 / 343 | min 9.7 / 8.0 (NGC 5055), median 685 / 567, 0 of 177 below 1; 70 of 177 have r_infl > L* | CONSISTENT | yes (definitional) |
| R4 | early SMBH seed budget | M_seed = M_obs exp(-(t_obs - t_seed)/t_Sal), t_Sal 50.1 Myr | form B = LCDM (ages differ 0.39 Myr at z 7) | QSO1: seed >= 193 Msun (z 25; 97-385 for +-0.3 dex), 514 (z 20); GN-z11: 2.2e3 / 5.9e3 | CONSISTENT (both footings) | no |
| R4 | UHZ1 | same | seed = M_obs / 845 (z_seed 25) | not on disk | DERIVED ONLY | no |
| R5 | GW speed | c_T^2 = 1/(1 - c13), c13 = 0 | c_T - 1 = 0 | GW170817 bound | CONSISTENT | no |
| R5 | dipole / scalar radiation | khronometric alpha = c14 = 0, beta = c13 = 0; c14_eff = 2 mu_K^2/k^2 | 0; c14_eff 7e-41 (LIGO), 7e-21 (PTA) | none | DERIVED ONLY | no |
| R5 | PTA final parsec | nu(g/a0) - 1 at 0.01-10 pc | < 1e-3 | none | DERIVED ONLY (max 8.1e-4, BH-only field at 10 pc) | no |
| R6 | charge carried by a hole | X_BH = Mdot_cold/Mdot_b | X_BH < X | brackets only | DERIVED ONLY: X_BH <= 0.51 (full loss cone, share-X density) and <= 6.8e-4 (dissipative, cold-gas fed); BCG core shift ~1e-3 | no |
| R7 | T_H at a0 vs de Sitter | T_H(M_a0) = T_U(a0); T_dS/T_U = 1/(kappa sqrt(3/(8 pi))) | identity | T_H 3.80e-31 K (canonical), 4.59e-31 K (alt); M_a0 1.6e23 / 1.3e23 Msun; ratio 5.789 both | restatement; LEE NUMEROLOGY | yes (by construction) |

## Derivations (short; certified in BHR1.lean where marked)

**R1 (King in form B).** Hydrostatics of an isothermal tracer gives g(R) = 2 sigma^2/R, with no theory in it. Form B's
law g_N = g^2/(a0 + g) gives the baryonic mass M_b(R) = R^2 g_N/G. The gas shell weighs W_B = f_g M_b g =
(4 f_g sigma^4/G) g/(a0 + g) [`weight_formB`] = W_King/(1 + a0 R/(2 sigma^2)) [`weight_formB_R`]. At a0 = 0 it is
King's weight [`weight_newton`, K0]. The Eddington momentum 4 pi G M/kappa_es balanced against the maximum weight
gives M = f_g kappa_es sigma^4/(pi G^2) [`M_sigma_of_balance`]. The transition radius 2 sigma^2/a0 is 26 kpc at
200 km/s, so bulges are on the Newtonian side and the relation is King's. a0 enters only through the low-sigma
correction. The data do not show that correction: c comes out positive. A planted c = -1 is recovered with a 95 %
half-width of 1.1 (control M3), so the test has power. LCDM's King (c = 0) sits inside both intervals. The named
assumption R_h = R_e is the weak link: vdB's R_e is the whole galaxy's K-band radius, and R_e correlates with sigma and
M_BH.

**R2 (fixed fraction, deep regime).** The deep AQUAL virial relation sigma_1D^4 = (4/81) G M_b a0 and M_BH = eps M_b
give M = eps (81/4) sigma^4/(G a0) [`deep_fraction`]. a0 does sit in the normalisation, but only if bulges are in the
deep regime. They are not: a0_est/a0 is about 20 on both footings. M-sigma therefore cannot cross-check kappa.

**R3.** (r_M/r_infl)^2 = sigma^4/(G M a0) [`Q_eq`]. On King's M it is the constant pi G/(f_g kappa_es a0)
[`rinfl_over_rM_sq`], 415 (canonical) or 343 (alt). The field at r_infl is therefore about 400 a0 for every host on
the relation. For a hole to govern an a0 zone, M_BH must exceed sigma^4/(G a0), which is about 400 times the M-sigma
mass. No object on disk comes within a factor 8. This is the sharp test, and it is not yet available. Candidates would
be very overmassive holes in faint hosts, such as the overmassive JWST holes, but no sigma for them is on disk.

**R4.** Form B's background Omega_m = (1 + X) Omega_b = 0.3156 gives t0 = 13.79 Gyr. t_Sal does not contain a0 or X,
so the Eddington budget is LCDM's to 0.4 Myr. Seed halos at z 20-25 have g_vir/a0 = 0.06-0.5, which is deep. Suppose
they were read as slow systems under the law: the collapse speeds up by at most 1.9 e-folds. That is an upper bound,
since it counts the share-X mass and the law together, and it would lower the required seeds by up to x7. Under P16,
fast systems take the reference layout and gain nothing. Neither reading changes a word.

**R5.** c13 = c1 + c3 = 0 under the clock map, so c_T = 1 exactly. With alpha = beta = 0 the khronometric BH
sensitivities vanish in the literature (Ramos-Barausse 2019), and the screened action is GR (PNX1). The clock mass
mu_K = 1.2e-26 /m (FPC1 A5) gives c14_eff = 7e-41 at LIGO wavelengths and 7e-21 at PTA wavelengths. Hardening and
PTA-band separations have g/a0 > 1e3 from the hole alone. Dynamical friction is Newtonian to better than 1e-3.

**R6.** The charge obeys its own conservation law (P9), so baryon accretion moves none of it. A hole built from gas
carries X_BH well below X. The ceiling is 0.51 with a fully refilled loss cone at share-X density. A field component
has no two-body relaxation, so the loss cone empties and the real value is far lower. A BCG hole shifts its core's
charge/baryon ratio by about 1e-3. That is orders below the G13a and G11a residuals, so black holes are not the
missing piece there.

**R7.** kappa_s(M_a0) = a0, so T_H = hbar a0/(2 pi c k_B) [`TH_at_a0`]. With a0 = kappa c sqrt(G rho) and
rho = 3 H^2/(8 pi G), T_dS/T_U = 1/(kappa sqrt(3/(8 pi))) [`dS_over_U`] = 5.789 for kappa = 1/2. Canonical uses
H_ref = H0 sqrt(Omega_L) and alt uses H0. "a0 ~ cH/6" is P5-P7 restated. The 2 pi reading is off by 8.5 %. The frozen
look-elsewhere set (640 simple constants) covers 100 % of log[1, 20] at +-5 %, so every such match is NUMEROLOGY.

## Controls

- K0: W(a0 = 0) = W_King (True); textbook King with f_g = Omega_b/Omega_m gives log M = 8.492 at 200 km/s; t0 is
  within 1 %.
- K1: planted slopes 4 and 5 recovered as 3.97 and 4.93, inside the 95 % intervals.
- MUTATE (bhr1_MUTATE.*), all bite: M1 (the law's correction sign-flipped) moves c by more than 0.5; M2 (f_g x 10)
  gives +1 dex; M3 (planted c = -1) is recovered; M4 (a0 x 100) gives objects with Q < 1.
- Lean: BHR1.lean, 9 certified theorems plus 1 lemma (`sqrt_tie`). Axioms are propext, Classical.choice and
  Quot.sound only, with no sorry (BHR1_lean.out). The twins BHR1_MUTATE_M1/M2/M3 (2 pi in King, 4 pi in the r_infl
  ratio, 4 pi in T_H) each exit 1.

## Against the by-hand guesses

- Matched: the R1 slope (TENSION on vdB), the R1 rule-5 normalisation, R2 M-V_f and M-M_sph, the a0 cross-check,
  R3, R4, R5 and R7.
- Missed:
  - R1L: guessed "no power". It has power, and the sign is opposite to form B's.
  - R1 law normalisation: guessed TENSION or INCONSISTENT. It is CONSISTENT on vdB (wide scatter) and TENSION on
    Gaspari.
  - R6 ceiling: guessed 1e-3. The loss-cone ceiling is 0.5.
  - R4: the boost bound of 1.9 e-folds is larger than guessed.

## Fetch list (not fetched; for Carl's GO only)

- UHZ1 mass and redshift: Bogdan et al. 2024, arXiv 2305.15458, abstract and table page (< 1 MB).
- Sigma for overmassive high-z or faint-host holes would make R3's sharp test possible. Candidates are Maiolino et al.
  2024 (JADES broad-line AGN, arXiv 2308.01230, table < 1 MB) and Juodzbalis et al. 2024 (arXiv 2403.03872).

Run: `python3 bhr1.py` (0.8 s, 102 MB peak RSS), then `python3 bhr1.py --mutate`. Lean: from
`fable_independent_2026/lean_2026`, run `lake env lean <lane>/BHR1.lean`.
