# KESC1 FROZEN CRITERIA: kappa from the Milky Way's escape-speed curve and from the LMC's disc, forecast and feasibility

2026-12-05. Committed alone, after INVENTORY.md and before any code of this lane exists or any number of it has been
computed. FORECAST AND FEASIBILITY: no new data, no fetch, no download, no fit to any data not already scored by the
record. kappa is MEASURED or FITTED, never derived. kappa = 1/2 and 5.41 FITTED; footings never pooled (canonical a0
9.3603e-11, alt 1.1312e-10 m/s^2 at kappa = 1/2); Rule 6 and P9 stay ADOPTED. Adopts nothing. Changes after this commit
go in DEPARTURES.md, each committed alone before use.

## 0. Model (the one KDR4 used, imported read-only)

- `closure_2026_12_02/KAP1_kappa_from_dr4_mw_curve/kdr4_scan.py` is imported read-only (its CFG532 head, `vc_rmv`,
  `b1mix`, `A0`, `G`, `Mtab`, `RS`). a0(kappa, footing) = A0[footing] x kappa / 0.5. Kernel nu_mono, as KDR4.
- Stellar scale s (census stars 5.43e10 x s, `b1mix(s)`); gas as in B1. Census baryon total M_b = 6.6814e10 Msun at
  s = 1 (EFC1); at s: M_b(s) = 6.6814e10 + (s - 1) x 5.43e10.
- Hot-gas corona, amplitude h: h x MB15, enclosed mass 4.3e10 (r / 250 kpc)^1.5 Msun, held at 4.3e10 beyond 250 kpc
  (EFC1 `efc1.py:17-20`, with HG2's stop at 250 kpc). It enters as a spherical baryon component: inside the RM-v form,
  M_enc -> M_enc + h M_hot(r), the in-plane Newtonian field g_N -> g_N + G h M_hot(r) / r^2, and the in-plane total
  field gains G h M_hot(R) / R^2. At h = 0 the curve is KDR4's exactly.
- Inside R_J the in-plane radial field is KDR4's RM-v field (with the corona term); beyond R_J it is the spherical law
  g = nu_mono(g_N / a0) g_N, g_N = G (M_b(s) + h M_hot(r)) / r^2. **R_J = min(40 kpc, the Poisson grid's outer R)**.
- The Milky Way's actual external field (owner's reading, 2026-11-12): g_ext = 1.1913e-12 m/s^2; e_N solves
  nu_mono(e) e = g_ext / a0; takeover radius r_take = sqrt(G M_tot / (e_N a0)), M_tot = M_b(s) + h x 4.3e10;
  saturation mass M_sat = (nu(e_N) + e_N nu'(e_N) / 3) M_tot (EFC1 `efc1.py:169-173`).

## 1. Escape speed v_esc(R), R = 8 to 100 kpc, as a function of kappa, both footings

v_esc(R)^2 = 2 int_R^{r_out} g(r) dr + 2 Phi_tail. Conventions:
- **E1 (primary): to infinity under the actual-field reading**: r_out = r_take; Phi_tail = G M_sat / r_take.
- **E2: to the takeover radius**: r_out = r_take, Phi_tail = 0.
- **E3: to a fixed 300 kpc**; **E4: to a fixed 460 kpc** (DPR1's two finite conventions); Phi_tail = 0.
Printed: v_esc at R = 8.122, 10, 15, 20, 30, 40, 50, 70, 100 kpc for kappa = 0.40, 0.45, 0.50, 0.55, 0.60, each
convention, each footing; and at the fiducial the logarithmic sensitivities d ln v_esc / d ln kappa, d ln v_esc / d ln s,
d ln v_esc / dh (per one MB15 corona) and the convention term Delta_conv(R) = (max - min of ln v_esc over E1-E4) / 2.
Information beside it: E1's speed to climb from 30 kpc to infinity against DPR1 row 14's 490 / 507 (different model;
no check).

## 2. Forecast machinery (Fisher, at the fiducial kappa = 1/2, s = 1, h = 0, E1)

- Parameters p = (ln kappa, ln s, h, t); t is the convention nuisance: d ln v_esc / dt = Delta_conv(R), prior sigma_t = 1.
  Priors: sigma(ln s) = 0.105 (the census +-10.5 %), sigma_h = 1, sigma_t = 1; none on kappa. Derivatives by central
  differences (ln kappa +-0.02, ln s +-0.02, h +-0.25). sigma(kappa)/kappa = sqrt((F^-1)_00).
- Escape data scenarios, fractional error e in {3, 5, 10} %, independent between radii:
  X8 = v_esc at 8.122 kpc; X2050 = v_esc at 20, 30, 40, 50 kpc; Xall = both.
- The curve (KDR4's route): the frozen DR4 curve's R and sigma_stat only (R rescaled to R0 8.122 as KDR4 does; no V
  value enters), KDR4's covariance with the model at the fiducial in place of V; parameters (ln kappa, ln s, h).
- Joint: F_curve + F_escape (shared ln kappa, ln s, h) + priors once.

## 3. Words, frozen

- **Escape against curve**, per footing and per scenario: r = sigma_esc(kappa) / sigma_curve(kappa), both with the
  priors of section 2. **SHARPER THAN THE CURVE** if r < 0.8; **COMPARABLE** if 0.8 <= r <= 1.25; **WEAKER** if r > 1.25.
  Headline scenario: Xall at 5 %. Every scenario printed.
- **Degeneracy** (kappa against stellar mass), per footing, headline scenario: with no prior on s (priors on h, t kept),
  q = sigma_joint(kappa) / sigma_curve(kappa). **BREAKS IT** if q <= 0.5; **PARTLY** if 0.5 < q <= 0.8; **DOES NOT** if
  q > 0.8. The 1-sigma ellipses (sigma ln kappa, sigma ln s, correlation) of curve, escape and joint are printed.
- **LMC** (section 5): **A CLEAN ROUTE**, **A ROUTE THAT FIRST NEEDS THE FRAME QUESTION**, or **NOT A KAPPA ROUTE**, by
  the rule there.

## 4. Route (1), what would improve it (curve Fisher)

sigma_curve(kappa)/kappa with the stellar-mass prior at 10.5 %, 5 %, 2 % and fixed; and with the curve extended to 40 kpc:
extra bins from the last bin to 40 kpc at the median spacing of the frozen curve's outer 10 bins, fractional sigma_stat
= the median of sigma_stat / V over its bins beyond 22 kpc, MWB1's floor and normalisation unchanged. Stated beside it:
the distance scale beyond about 13 kpc is the record's known limit (MWD1, OCR1); the extension's error model does not
include it.

## 5. Route (2), the LMC: arithmetic in SI

Inputs. Record: LMC baryons 3.2e9 Msun (RFX1 FROZEN_CRITERIA:38-39), galactocentric distance 49.08 kpc and speed
320.1 km/s (RFX1 RESULT:68). TEXTBOOK, PROVISIONAL (not from the record): rotation speed about 40 km/s at 1 kpc and about
90 / 92 km/s at 4 / 8 kpc (HST proper-motion rotation curve, flat near 92 +- 19 km/s beyond about 4 kpc); disc scale
length 1.5 kpc; inclination 25-35 deg (sigma_i 5 deg at i 30 deg); baryonic mass uncertainty +-30 %.
Computed per footing at kappa = 1/2:
- (a) the Milky Way's field at 49.08 kpc from section 0's model, in units of a0, and its e_N (nu_mono(e) e = g / a0);
- (b) the LMC's internal field v^2 / R at 1, 4, 8 kpc (textbook speeds), in units of a0, and the ratio (a)/(b);
- (c) the LMC's isolated law curve (baryons as an exponential disc, spherical enclosed mass, R_d 1.5 kpc) and its curve
  with the Milky Way's field as an external field (EFC1's angle average of the kernel, `efc1.py:66-71`, my own code);
- (d) its speed through the Milky Way's field (320.1 km/s); the accretion radius R_A = 2 G M / w^2 for M = baryons and
  for M = v(8 kpc)^2 x 8 kpc / G; gpar = G M_b / (R_d w^2) (XF2's definition);
- (e) its Jacobi radius r_J = (G m(<r_J) / (2 Omega^2))^(1/3), Omega = V_c,MW(49.08) / 49.08 kpc (flat-curve form, crude),
  with m = the isolated law mass and with baryons only;
- (f) its own R_3 from RGK1's grid fit (variant c, z 0, as `hsg2.py:35-41`) against the Milky Way's R_3 (99.49 / 99.45).
Readings of the open frame question:
- **Reading K (kept)**: the LMC keeps its own standing clock and the law inside min(R_3, r_J); the Milky Way's field
  enters as an external field: curve (c) with the external field.
- **Reading S (swept)**: the host's clock sweeps the LMC; beyond R_A (baryons) the LMC keeps no law halo of its own (XF2's
  LOST cells, information only): Newtonian baryons beyond R_A, the isolated law inside.
Forecast per reading: an LMC curve at R = 1 to 8 kpc in 1 kpc steps, 5 % velocity errors, Fisher in (ln kappa, ln M_L
[prior 0.30], delta i [prior 5 deg at 30 deg; ln v shifts by -cot(i) delta i], ln g_MW [prior 0.10; reading K only],
a non-equilibrium term (one ln v shift common to R >= 4 kpc, prior 0.05; SMC interaction and asymmetric drift), a bar
term (the 1 kpc point only, prior 0.20)). Printed: sigma(kappa)/kappa statistical only, each systematic alone, all.
**Word rule**: NOT A KAPPA ROUTE if under every reading either |d ln v / d ln kappa| < 0.05 at every R >= 4 kpc or
sigma(kappa)/kappa with all systematics > 0.5. Otherwise A CLEAN ROUTE if the two readings' curves at kappa = 1/2 agree
within 10 % at 4 and 8 kpc AND the test "Milky-Way-independent" holds AND sigma(kappa)/kappa (all systematics, reading K)
<= KDR4-route's sigma_curve(kappa)/kappa. Otherwise A ROUTE THAT FIRST NEEDS THE FRAME QUESTION.
**"Milky-Way-independent" holds** only if (a)/(b) < 0.1 at 8 kpc and r_J > 8 kpc on both footings; otherwise DOES NOT HOLD.
Rule 5 or rule 6: stated from RTS1's text (rule 5 is the hot branch; rule 6 a slow system), and where the LMC sits
against the Milky Way's R_3.

## 6. Route 4, all together

sigma_best(kappa)/kappa = joint Fisher of the curve (census prior) + Xall escape at 5 % (and at 3 %) + the LMC under
reading K if its word is not NOT A KAPPA ROUTE. Against: the gaps |kappa_rival - 1/2| for CFG493's rivals (canonical
1/sqrt(pi), 0.6, cH0/2pi, cH_Lambda/2pi; alt 1/sqrt(pi), 0.6, cH0/2pi) with 2-sigma separation needing sigma <= gap / 2;
CFG493's 9.3 % floor; and with the kernel term (KDR4's nu_mono -> nu_simple shift, MWK1: +0.0125 / +0.0075 on kappa_best)
added in quadrature.

## 7. Known answers and twins (before any forecast is read; failure -> NOT READY, no word printed)

- **K1** my wrapper at kappa = 1/2, s = 1, h = 0 reproduces CFG553's sealed P2 V_c (5-27 kpc) to 1e-6, both footings.
- **K2** planted kappa = 0.60: noise-free E1 escape data, scenario Xall, 5 %, s, h, t fixed; a chi2 scan over kappa 0.300
  to 0.800 step 0.0025 recovers 0.60 within 0.005, both footings.
- **K3** continuity at R_J: inner and outer forms agree within 2 % at kappa = 1/2, h = 0, both footings.
- **K4** the curve Fisher with s and h fixed gives sigma(kappa)/kappa within 25 % of KDR4's own fixed-mass 68 % half-width
  over its kappa_best (0.155 canonical, 0.153 alt, from `kdr4_frozen.out:5,12`).
- **T1 (twin)** sigma_t -> 0 (the convention known): sigma_esc(kappa) must be smaller than with sigma_t = 1 in every
  escape scenario, both footings.
- **T2 (twin, KESC1_MUTATE=1)** a0 ~ kappa^2 in the fit model only: K2 must fail.

## 8. Limits stated in advance

The escape route here is a model forecast: real escape-speed measurements fit the high-velocity tail of a stellar
distribution with a truncation convention of their own; the convention term is meant to carry that. The LMC inputs
beyond the record's three numbers are textbook values (PROVISIONAL). No LambdaCDM number is computed.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
