# ORI1 frozen criteria (2026-12-09): is G10c's HUD deficit gravity, or deprojection and mass model?

TEST lane. Adopts nothing; changes no gate word (that is Carl's decision). Footings never pooled. kappa = 1/2 and 5.41
FITTED. Cold dark energy is a gravitating field component, never a particle. No network; no raw data committed.
Written and committed alone before any ORI1 code or number. Not blind: RAW10 (-0.507 / -0.545), LAW2 (LCDM -0.46 to
-0.56, FRIDA -0.35 / -0.38), HIW1 (random-orientation forward model, NO VERDICT) and a post hoc q check in Carl's session
(Spearman(Delta_can, q) +0.42 on the 91 raw rows) are known. That q check is treated as a lead, not a result.

## Inputs (all on disk, read-only)

- H: RAW10's 91 raw HUD rows (`closure_2026_12_09/RAW10_g10c_raw_hi/raw10_table.csv` + `raw10_meas.json` for the
  stellar / gas split, our W50, our DR10 q, sq, a_h, D). R_meas = 3 a_h (RAW10). Leisman+2017 table for mug0, rh, the
  selection quantities; Durbala+2020 SDSS b/a as a q bracket.
- F: FRIDA's 9 lfl rows as LAW2 builds them (`law2_core.build()`; Leisman W50, FRIDA I i_HI, point mass at 3 r_h).
- S14: RAW10's 14 ALFALFA-matched SPARC galaxies (our W50, q, a_h; our D central for the pipe, SPARC's own D as the
  frozen bracket because RAW10 traced its 0.20 offset to flow distances).
- S175: SPARC rotmod files + `SPARC_Lelli2016c.mrt` (Q <= 2, i >= 30, Upsilon_disk 0.5, Upsilon_bul 0.7) for the
  like-for-like mass-model check and as a method control.
- HIW1's forward model of the HI profile (`hiw1.py`: median FRIDA Sigma_HI(R/R50) profile, Gaussian turbulence,
  asymmetric drift, W50 at 50 % of each peak) and its Wang+2016 size-mass x FRIDA R50/R_HI.
- LCDM: LCU1's machinery as LAW2 executes it (8 combinations R1-R4 x NFW / DC14), read-only.

## K0 (must pass before any real read)

Recompute RAW10's HUD medians from the table rows (K 0.926, q0 0.30, point mass at 3 a_h): -0.507 / -0.545 to 0.002.
HIW1 already ran a random-orientation forward model: reproduce its central HUD median -0.647 (canonical) from its own
code path to 0.01 (K0b), or state why not and use its tables only.

## T1 orientation-free population test

No per-object inclination. Per object j: V_law,j = sqrt(g_N nu(g_N/a0) R) at R_meas (point mass, the record's recipe;
T1+T2 repeats it with T2's g_bar). Observable u_j = W50_obs,j / (2 V_law,j).
Model: a law-obeying disc with cos i uniform on [0, 1), weighted by the selection, gives W50(i) by HIW1's profile
forward model (central: flat curve, ADC on, median FRIDA profile), turbulence sigma_t, and for our raw W50 the
instrument FWHM 11 km/s in quadrature (RAW10's mock_profile); for Leisman's W50 (channel-corrected) no instrument term.
Per object the PIT value z_j = F_j(u_j) (F_j = the model CDF of u for object j) is uniform if the model is right.
- Statistic 1 (shape): KS and Anderson-Darling of {z_j} against U(0,1); median z.
- Statistic 2 (the orientation-free deficit): the scale s that makes median_j z_j(s) = 0.5 when V_law,j -> s V_law,j;
  Delta_T1 = log10(s^2) (dex in g). 95 % interval: bootstrap over objects (2000 draws, seed 20261209).
- Selection, modelled per object (not assumed). Weight w(i) = ALFALFA flux-limit volume W50(i)^(-3/4) x optical
  selection S(i). S(i): Leisman's mug0 >= 24.0 with mu0(i) = mu0_face,j + 2.5 log10 q(i), mu0_face,j = mug0_j -
  2.5 log10 q_obs,j; and r_eff >= 1.5 kpc. q(i) = sqrt(cos^2 i (1 - q0^2) + q0^2), q0 0.30.
- Frozen variants (each reported): central = aligned HI and optical (selection acts on HI i), r_eff major-axis (no i
  dependence), our W50 + instrument, sigma_t 6, flat. Brackets: sigma_t 5 / 8 / 10; r_eff circularised
  (a sqrt(q(i)) >= 1.5 kpc); HI orientation independent of optical (flux weight only); no selection at all; Leisman W50
  without instrument; rising curve rt 0.5 R50 (HIW1 central); q0 0.2 / 0.5 in the selection; Durbala b/a for mu0_face.
- Same for S14 (central SPARC D) and for F (Leisman W50, no instrument). S175 method control: u = V_last sin i_SPARC /
  V_law(R_last, rotmod g_bar), selection cos i uniform on i >= 30 deg (SPARC's cut); must give |Delta_T1| <= 0.10.
- LCDM like for like: the same T1 with V_law replaced by each row's LCDM median V(R_meas) (8 combinations; R1+NFW
  central), reported only.

## T2 enclosed mass (like for like)

g_bar(R_meas) from a thin gas disc + thick stellar disc instead of a point mass, by one recipe for every sample:
- Gas (1.33 M_HI): HIW1's median FRIDA Sigma_HI(R/R50) shape, R50,HI = Wang+2016 D_HI/2 x FRIDA R50/R_HI (HIW1's
  hud_R50HI). Bracket: exponential with Sigma(R_HI) = 1 Msun/pc^2 at Wang's R_HI; for S175 also SPARC's measured R_HI.
- Stars: exponential, h = a_h / 1.678 (S175: Rdisk), evaluated at height z = q0_star h, q0_star 0.30 (thick);
  bracket 0.15 / 0.5.
- In-plane radial field from rings (elliptic integrals, ring potential at height z_gas = 0.05 R50,HI for the gas),
  numerical derivative. K2: the solver must reproduce Freeman's thin exponential disc V^2(R) to 1 % at 1-6 h.
- Delta recomputed with the same g_obs as RAW10 (K 0.926, q0 0.30). Reported for H, F, S14, AGC 114905 (Leisman
  recipe baryons, LAW2's RAW_CUBE g_obs) and LCDM (g_bar replaced in LCU1's prediction).
- SPARC like for like: S175 with this recipe at every rotmod radius (from M_star = 0.5 L36 [+0.7 bulge], M_gas =
  1.33 M_HI, Rdisk, Wang R_HI) in place of the rotmod g_bar. The recipe stays within SPARC's G10a line if its rms
  about the law (all points, i >= 30, Q <= 2) <= max(0.066, rms_rotmod x 0.066 / 0.0563), rms_rotmod = this lane's own
  rotmod baseline on the same points; and its median moves by <= 0.05 from the rotmod median.

## T3 axis-ratio trend

On recomputed Delta (K 0.926, R_meas = 3 a_h, point mass and T2's g_bar), per footing: Spearman rho(Delta, q) and
binned medians (q < 0.45, 0.45-0.60, 0.60-0.75, 0.75-0.90, >= 0.90) at q0 = 0.30 (record), 0.40, 0.50, 0.60 (frozen
bracket 0.3-0.6; no network). The trend is REMOVED at a q0 only if |rho| < 0.15 and p > 0.05.
Extension (frozen now): Spearman rho(u, q). If optical q traces the HI tilt, u falls with q (u ~ sin i). Simulated
expectation under the aligned model and under the independent model (K1 catalogues with the real q noise) gives each
model's 95 % band; the observed rho is read against both.
FRIDA: Spearman of Delta(i_HI) against Durbala b/a and i_opt(b/a, q0 0.3) against i_HI (n <= 9, reported).

## Words (HUD row, both footings; FRIDA reported beside it)

- GEOMETRY / MASS-MODEL ARTEFACT: some frozen recipe above (T1 variant, T2 variant or T1+T2) brings the HUD central
  deficit to >= -0.10 on both footings AND keeps SPARC within its line (S14 T1 |Delta_T1| <= 0.10 or the S175 T2 rule,
  whichever the recipe touches) AND the q trend is removed under that recipe (T1 has no per-object q by construction;
  for T2 / q0 recipes the T3 rule applies).
- PARTIAL: some recipe moves the HUD central by >= +0.10 dex from K0 on both footings but not past -0.10, or passes
  -0.10 while failing the SPARC or q condition.
- GRAVITY-SIDE: no frozen recipe moves the HUD central by >= +0.10 dex on both footings.
"Moves" is measured against K0 (-0.507 / -0.545). The word is read on the central of each recipe; 95 % intervals are
reported beside it.

## Controls

- K1 planted: the 91 HUDs with W50 drawn from the central T1 model at V = V_law (aligned, selection on), q drawn from
  q(i) + N(0, sq), noise on W50 5 %: T1 must read Delta_T1 within 0.03 of 0 and KS p > 0.05. Same catalogue with HI
  independent of the optical body: T3 reported (does misalignment alone make a +rho trend?).
- K2 disc solver vs Freeman (above).
- MUTATE: a0 x10 in every law call: Delta_T1 must drop by >= 0.3 dex and the words must change accordingly; reported.
- Lean: each printed central and its word mapped by `decide`; a mutant file with one word flipped must fail.

## Reporting

Verdict first in plain words; what it means for LCDM on the same rows. Departures in DEPARTURES.md, each dated before
or after the first grade number. Commit with explicit paths only; push by replay onto origin/main.
