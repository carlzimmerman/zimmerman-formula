# ARA6 frozen criteria: move the registered screen length, nothing else

Committed alone, before any template below the registered grid is fitted to a DR4 number. kappa = 1/2 FITTED. Footings
(canonical / alt) never pooled. Information only: no theory verdict, nothing adopted, form B stays the adopted form.
Every number fitted to DR4 here is post hoc (the DR4 r_b values are already public in the record).

## 0. The question

Owner, verbatim: "how can we get a form that we have that is complete to fit with gaia results". This lane asks: is
there a value of the record's own registered screen length for which the registered form (i) gives the DR4
wide-binary r_b result, (ii) still passes the Solar-System rows the screen was built for, and (iii) still passes the
globular-cluster rows? One parameter moves; everything else in each form is held as registered.

## 1. Map (written before any fit; file and line)

There are TWO registered screen lengths. The brief named one; the record has both, and they are different laws.

**S1. Form B's own screen: v3s's L-star** (the adopted action; `covariant_push_2026_10_22/V3S_FINAL_VERDICT_2026-10-24.md`
line 17: `gamma_L = K Lstar^2/2, Lstar >= 21.7 / 22.9 pc (outer globulars, D10)`; form B keeps v3s as the law's
action, `closure_2026_11_09/OWNER_DECISION_2026-11-09_FINAL_FORM_B.md` line 19).
- Lower end, binding: outer globular clusters, `doors_push_2026_10_22/D10_native_Lstar/README.md` line 9
  (Lstar_95 = 21.68 / 22.85 pc, P1 SPS M/L, E_mid, f_b 0.3; band over priors 2.93-22.67 / 4.40-23.80 pc, line 12;
  AQUAL i.e. Lstar = 0 excluded in all 18 cells, Delta chi2 4.9-22.8, line 18; constraint = Pal 4 and Pal 14, line 20).
- Next lower end: the planets, hedgehog anomaly G M_sun / Lstar^2 (`covariant_push_2026_10_22/C6_literal_cassini/README.md`
  lines 45-46: Mars 0.173, Saturn 0.035, Earth 0.028 of their bounds at 24 pc).
- Cassini Q2: passes by 2.8e7-5e9 at 24-90 pc (same README, lines 40-42); reported Cassini floor Lstar_C <= 1.78 r_M =
  0.069 / 0.063 pc (lines 49-50).
- Upper end: none registered (dwarfs do not pin it: `rebuild_2026_10_22/X27_joint_lstar_band/README.md` lines 1 and 25).
- The wide-binary consequence, sealed: `cq_lanes_2026_11_04/CQ2_v3s_dr4_seal/SEALED_PREDICTION.md` (REST: gamma_r - 1 =
  (s/Lstar)^2 F, Route F monopole, `cq2.py` lines 35-52; MOVE: Newton exactly).

**S2. The derivation chain's heat-filter length xi** (Amendment 14 of `prep_2026/gaia_dr4_prep/PREREGISTRATION_DR4.md`,
lines 1412-1419 and 1424-1436: a two-field AQUAL with kernel J_P2 and a double heat filter; this is the "derivation
chain's law", NOT the v3s action; the DR4 row W5 fits its templates).
- Lower end, binding: the Solar System, the Saturn monopole (phantom mass inside Saturn's orbit) at g_ext = 2.00e-10:
  `real_research/derivation_chain_2026/FP7_aqual_type_repair_results.json` numbers.A4.AQUAL_floors (0.02428 / 0.02683
  pc, binding ["M", "2.00"]); computed by `FP7_aqual_type_repair.py` lines 650-681; per-xi table down to 0.010 pc in
  `FP7_aqual_type_repair.out` lines 98-109 (g_ext 2.32e-10). Read by `XR22_common.py` lines 66-79 and
  `FP14_zero_knob_core.py` line 107.
- Upper end: ~100 pc, "the galaxy ceiling the chain inherits (FP7 F: '~100 pc, disc scales')", `FP14_zero_knob_core.py`
  line 110.
- No globular-cluster row is recorded for the chain (grep of CHAIN_STATUS.md, FP7, FP14: no hit).
- Templates: `real_research/cross_thread_review_2026_09_26/XR22_prereg_statistic.py` (fine_grid lines 262-277,
  phys_boost 279-300, sepbins 324-342); 3-D nonlinear tables only at the floor and above, exact linear kernel
  (`XR22_common.py` lin_boost, lines 162-189) for every other xi. The committed grid starts at the floor, which is why
  W5's xi-hat sits on its edge (`closure_2026_11_25/DR4BR1_outcome_branch_registry/dr4br1_name.py` tmpl_S clips at the
  grid's ends, lines 38-42).
- The ceiling 1.0725 / 1.0900 is gamma-hat at the floor (Amendment 14(b)); the kill line 1.157 / 1.174 is the ceiling
  + 3 sigma_tot.

## 2. What is computed (one-parameter continuations, the record's own code imported read-only)

C-S2 (chain): r_b templates T_b(xi) with XR22's phys_boost + sepbins (population seed 20261216, frozen estimator), on the
grid xi = 0.002 pc (~410 AU) to 0.1 pc, 40 log steps, plus the floor. Below the floor the template uses XR22's exact
linear kernel (the path XR22 itself uses for every xi without a 3-D table). Because the linear kernel ignores the pair's
own nonlinearity, a 3-D nonlinear solve (XR22's solve3d via phys_task, unchanged) is run at xi-hat if xi-hat >= 0.008
pc and the box fits (N <= 231), M = 1 Msun, theta 0/45/90, s = 3-30 kAU, and the ratio (B_nl - 1)/(B_lin - 1) is
reported; if it departs from 1 by more than 15 % in bins carrying > 50 % of the chi2 weight, the S2 xi-hat is labelled
LINEAR-ONLY.
C-S1 (form B / v3s): r_b templates from Route F (cq2.py's routeF_radial, copied verbatim) as a radial, mass-independent
boost B = 1 + rho^2 F(rho, x_e), rho = r3d / Lstar, at the pre-registration's primary field 1.778e-10 (the field the
chain templates use), through the same phys path and sepbins, on Lstar = 0.002 pc to 21.68 / 22.85 pc (50 log steps).
Its linear validity epsilon = G M / Lstar^2 / (a0 x_e/(1+x_e)) (CQ2 K5's measure, line 1e-4) is printed per Lstar; an
Lstar-hat with epsilon > 0.1 is labelled LINEAR-RESPONSE OUTSIDE VALIDITY.

Statistic (both forms, each footing): chi2(L) = sum_b [(r_b - T_b(L)) / sigma_b]^2 over the 7 registered bins, NO offset
(W5's rule). DR4 r_b, sigma_b are read from `closure_2026_12_02/DR4HIS1_every_prediction_tested/wb_score_dr4.out` lines
146-152 (computed with DP8's registered code). Report L-hat, chi2_min, the Delta chi2 <= 1 and <= 4 bands, chi2 of
r_b = 0 (27.7), and gamma-hat through the frozen estimator at L-hat (XR22's fit_phys). If chi2 keeps falling to the
grid's small end, the band is reported as an upper bound only.

## 3. Gates and bounds (evaluated at L-hat and across the DR4 Delta chi2 <= 4 band)

(i) DR4 wide binaries: PASS-WB if chi2_min <= 16.8 (p >= 0.01, 6 dof) and L lies inside the Delta chi2 <= 4 band.
(ii) Solar System:
- S1: planets, anomaly G M_sun / Lstar^2 vs the bounds C6 used (Mars bound = (G M_sun/(24 pc)^2)/0.173, Saturn /0.035,
  Earth /0.028): PASS if every ratio < 1. Cassini Q2: PASS if Lstar >= 0.069 / 0.063 pc (C6 R5); below that NOT
  COMPUTED (stated, not guessed).
- S2: FP7's Saturn-monopole, Q2 and sunward-anomaly ratios: PASS iff xi >= the binding floor 0.02428 / 0.02683 pc; the
  factor of failure is read by log-log interpolation of FP7's committed table (g_ext 2.32e-10, the less strict field;
  printed as a lower limit on the failure at 2.00e-10).
(iii) Globular clusters (the rows that set S1's floor): PASS if Lstar >= the D10 floor 21.68 / 22.85 pc (central) or,
the loosest reading, >= 2.93 / 4.40 pc (MF-slope M/L, D10 P2 E_hi). For Lstar or xi far below the clusters' radii
(Pal 4 r_h ~ 20 pc), D10's AQUAL (Lstar = 0) rows are the rows that apply; their Delta chi2 against Newton is read
from `d10_native_lstar_results.json` and reported. For S2 those AQUAL rows are a STAND-IN (simple-mu kernel, not the
chain's J_P2; both deep-MOND at x_e 0.07-0.21), labelled as such.
(iv) Every other row form B is recorded as passing (V3S_FINAL_VERDICT section 2; FINAL_FORM_B table): SPARC RAR,
MeerKAT a0, isolated groups and Local-Group dwarfs, tidal dwarfs / DF2 / DF4, gravitational waves and binary pulsars
(c_T = c), static black holes / neutron stars, constraint algebra. Each is marked UNCHANGED BY L (scales >> 1 pc or
relativistic sector independent of the static stiffness) or RECOMPUTED; none is recomputed unless its scale is within
a factor 10 of L-hat.

## 4. Verdict rule (first lines of RESULT.md)

YES, with the window, if some L passes (i), (ii) and (iii) together on a footing. Otherwise NO, naming the two gates that
cannot be met together and the factor between the L each needs. Nothing here confirms or supports a theory.

## 5. Checks and twins

K1 the recomputed linear-kernel table at a committed xi (0.05 pc, both footings) equals XR22's lin_tables to 1e-9.
K2 sepbins through this lane's phys path at a committed linear-only xi (0.3 pc) equals XR22's committed sepbins to 1e-9.
K3 the floor template built here from the 3-D tables equals the committed T_S(floor) to 1e-9; the floor template from
   the LINEAR kernel is printed beside it (the linear-vs-nonlinear gap at the floor).
K4 Route F copy reproduces CQ2's committed gamma_r - 1 at Lstar = 21.682 pc (canonical, 1 Msun, 1.9e-10) to 1e-6 rel.
K5 Route F large-rho limit: rho^2 F -> c0lin (CQ2's unscreened far value) to 1 % at rho = 50.
K6 independent SI re-check of every gate number (planet ratios, epsilon, unit conversions) by a separate script.
Twins (must FAIL a check): T1 lin_boost with filt_var = 1 (XR22's own MUTATE, source filter only) breaks K1;
T2 Route F with L in place of L^2 in its prefactor (routeF wrong scaling) breaks K4; T3 the SI re-check with AU off by
1 % breaks K6.

Limits: <= 4 processes at nice 10, < 16 GB; scratch under real_research/data/widebinaries/dr4_extract_bulk/ara6/ (git
ignored). Read-only everywhere else.
