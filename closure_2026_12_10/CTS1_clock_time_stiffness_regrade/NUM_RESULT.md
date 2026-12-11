# CTS1 numbers (frozen sections 3-4): a clock-time stiffness re-graded on the action's own linear dynamics

Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.
`cts1_grade.py` -> `cts1_grade(_MUTATE).out/.json`, log `run_cts1.txt`; `TRACE.md` written first. Cold dark energy is a
gravitating field component. Footings canonical 9.3603e-11 / alt 1.1312e-10 m/s^2, not pooled.

## Words (inputs beside each; G-H5 line = I2.DCHI2_LINE = 4.0)
- **canonical ORIGINAL REASON: DOES NOT SURVIVE.** Arm S, lambda_s 20 Mpc switched at z_s 0.5: dchi2 0.28 <= 4 (arm J 840.61).
- **canonical Lane: WINDOW OPEN (linear response)**, G-H6's sigma8 part NOT GRADED. Stricter SV5 T0.3 (mu 0.3149): dchi2 0.28
  PASS, T^2(1 h/Mpc, z 0) 0.942 >= 0.835 PASS. Weaker MK1 KiDS (1.00): 0.25 PASS, 0.972 PASS. sigma8 estimates 0.71 / 0.11 %.
- **alt ORIGINAL REASON: DOES NOT SURVIVE.** Same row (the growth harness has no a0). **alt Lane: WINDOW OPEN (linear
  response)**, sigma8 part NOT GRADED: SV5 (0.3149) 0.28 / 0.942 PASS; MK1 alt (0.765) 0.30 / 0.963 PASS; sigma8 est 0.71 / 0.18 %.

## Checks
- **K0 PASS**: arm J reproduces all 48 dchi2 of SV5 T0.2, max relative difference 0. **Solver diff** (printed): one line,
  `1.5 * Od * (1 - jeans)` -> `1.5 * Od / (1 + jeans)`. **K1 PASS**: mu = 1e8: dchi2 7.7e-8 both arms; |T^2 - 1| <= 4.4e-10.
- **M-mono PASS** (arm S, T^2(k, z 0) on the 7 listed k and 1 h/Mpc, tolerance 1e-9): no rise when mu_L falls, no fall when
  z_s falls; 0 violations. So E-host is the best case of its class for G-H6. Beside: arm S dchi2 is NOT monotone in lambda_L
  (30 adjacent pairs, largest 7.59 at z_s 2.0, lambda 3 -> 6.28 Mpc): the amplitude refit absorbs flat suppression.
- **MUTATE PASS** (exit 0): planted single-fluid factor in arm S gives max |dm_J - dm_S| = 0 and identical dchi2 on 5
  histories; E-host with mu_L -> dust gives dchi2 7.7e-8 in both arms. Beside: true arm S vs arm J at 20 Mpc, z_s 0.5: 0.28 vs 840.61.

## Step grid (dust for z >= z_s, mu_L = 2 pi / lambda_L below). dchi2 arm J / arm S
| lambda_L Mpc (mu) | z_s 0.1 | 0.25 | 0.5 | 0.75 | 1.0 | 1.5 | 2.0 |
|---|---|---|---|---|---|---|---|
| 1.00 (6.283) | 0.0 / 0.01 | 0.1 / 0.05 | 0.7 / 0.28 | 2.7 / 0.81 | 7.3 / 1.82 | 30.1 / 5.75 | 77.6 / 12.42 |
| 3.00 (2.094) | 0.1 / -0.00 | 1.8 / -0.00 | 22.0 / 0.27 | 94.1 / 1.41 | 224.3 / 3.81 | 514.6 / 12.66 | 731.5 / 25.75 |
| 6.28 (1.000) | 0.6 / -0.01 | 19.1 / -0.03 | 212.2 / 0.25 | 509.2 / 1.33 | 701.3 / 3.36 | 996.5 / 9.83 | 1045.9 / 18.16 |
| 8.21 (0.765) | 1.3 / -0.00 | 46.3 / 0.00 | 383.1 / 0.30 | 663.3 / 1.26 | 868.7 / 2.90 | 972.2 / 7.76 | 1037.0 / 13.62 |
| 10.00 (0.628) | 2.4 / -0.00 | 86.3 / 0.02 | 515.2 / 0.34 | 762.5 / 1.17 | 947.3 / 2.51 | 962.6 / 6.22 | 1022.8 / 10.46 |
| 20.00 (0.314) | 22.6 / 0.01 | 455.4 / 0.06 | 840.6 / 0.28 | 788.4 / 0.65 | 842.5 / 1.11 | 385.7 / 2.12 | 444.9 / 3.05 |
| 30.00 (0.209) | 83.9 / 0.01 | 648.4 / 0.05 | 736.1 / 0.18 | 818.9 / 0.37 | 620.6 / 0.57 | 287.1 / 0.96 | 417.3 / 1.28 |

Arm S T^2(1 h/Mpc, z 0) is below 0.835 only for z_s >= 1.0 at lambda >= 20 Mpc and z_s >= 1.5 at lambda >= 6.28 Mpc (0.623 at
worst); full J / S table in `cts1_grade.out` (i).

## E-host (dust above z 0.5, the bound below), power laws, forest floor
Columns: dchi2 J / S; arm S T^2(z 0) at k 0.05 0.1 0.2 0.35 0.5 0.7 1.0 per Mpc; T^2(1 h/Mpc, z 0) J / S; sigma8 loss
estimate J / S (%); arm S refitted PR4 amplitude shift (%; in sigma_A = 0.0241), beside, not a gate.

| row | mu | dchi2 | arm S T^2 z 0 | T^2 1 h/Mpc | sigma8 est | amp S |
|---|---|---|---|---|---|---|
| E-host SV5 T0.3 (both footings) | 0.3149 | 839.87 / 0.28 | .997 .990 .973 .955 .947 .941 .938 | 0.582 / 0.942 | 1.21 / 0.71 | +5.9 (+2.44) |
| E-host MK1 KiDS canonical | 1.000 | 212.23 / 0.25 | 1.00 .999 .996 .988 .980 .970 .958 | 0.951 / 0.972 | 0.13 / 0.11 | +4.4 (+1.83) |
| E-host MK1 KiDS alt | 0.765 | 383.10 / 0.30 | 1.00 .998 .993 .982 .972 .961 .951 | 0.918 / 0.963 | 0.21 / 0.18 | +4.9 (+2.03) |
| E-host C56 (reported only) | 0.063 | 376.61 / 0.02 | .966 .947 .938 .936 .935 .935 .935 | 0.098 / 0.935 | 21.2 / 2.55 | +6.3 (+2.62) |
| pow 0.3149 q 3 (mu z2 5.78 BELOW 17.02) | | 1343.1 / 35.74 | .988 .963 .911 .848 .802 .755 .704 | 0.058 / 0.765 | - / 2.48 | +45.4 |
| pow 0.3149 q 4 (15.26 BELOW) | | 1310.2 / 14.91 | .987 .964 .923 .879 .847 .815 .780 | 0.011 / 0.822 | - / 2.26 | +30.7 |
| pow 0.3149 q 6 (106.2 ok) | | 869.2 / 4.70 | .980 .959 .931 .904 .884 .865 .844 | 0.006 / 0.869 | - / 2.28 | +19.7 |
| pow 0.765 q 3 / 4 / 6 (14.05 BELOW / 37.1 / 258) | | S 21.48 / 9.49 / 3.31 | k 1.0: .828 / .865 / .895 | S .880 / .901 / .917 | S .69 / .74 / 1.00 | +24.8 / +18.1 / +12.9 |
| pow 1.00 q 3 / 4 / 6 (18.4 / 48.5 / 337, ok) | | S 17.34 / 7.91 / 2.90 | k 1.0: .861 / .888 / .909 | S .908 / .921 / .930 | S .44 / .49 / .74 | +20.1 / +15.0 / +11.1 |
| floor 0.3149 / 0.765 / 1.00, literal | | S 633.2 / 637.8 / 633.4 | k 0.05: .098 (all) | S .006 / .007 / .007 | S 75.9 / 75.8 / 75.8 | |
| floor 0.3149 / 0.765 / 1.00, dust above z 3 | | S 20.22 / 23.81 / 23.90 | k 1.0: .787 / .844 / .867 | S .833 / .899 / .921 | S 1.45 / .42 / .28 | |

Arm J dchi2 of power-law / floor rows 512-1343. Arm S T^2(1 h/Mpc) at z 0.3 / 0.5, E-host: 0.990 / 1.000 (SV5), 0.995 / 1.000
(MK1 canonical), 0.993 / 1.000 (MK1 alt). Reading: under the stricter bound only the
abrupt late switch passes; the smooth power laws to mu_host 0.3149 fail G-H5 (4.70 at best, q 6). Under the weaker bounds q 6
passes G-H5 (3.31 / 2.90) and T^2 (0.917 / 0.930). The floor variant fails G-H5 under all three bounds (20-24).

## Traces (TRACE.md has every file:line)
- Host: SV5 T0.3 mu <= 0.3149 (lambda 19.95 Mpc, both footings; QX10 uncapped n = 1 end state, binding G6 = Brouwer+21 KiDS
  RAR). MK1 row 6 mu <= 1.00 canonical / 0.765 alt (same static equation and 2 pi / mu length; charge capped at 59.5 M_b;
  ONE1 host-free gate on raw KiDS-1000). They differ by cap and gate, not length. Stricter: SV5.
- H6 (X29, raw KiDS-1000 xi+-): 0.835 = lowest T^2(1 h/Mpc) with KiDS dchi2 < 9 (data edge on a sampled family); 1 % and
  270-330 km/s = survivors' sigma8 and C0 ranges (family properties, reported in X29, not gates). X29's ODE is single-fluid.
- Forest 17.02: single-fluid twice (X22 ODE; FLH1's Jeans conversion). 198.25 and 8.89e6: background only. Prior art: CP02
  growth_gate_audit has the same corrected cold row (constant mu, no PR4 likelihood).

## Departures
1. sigma8: X29 used the S0 box's z 0 nonlinear P(k) (`_external_data/cfg654_work/NCS0`), absent here. Estimate: harness CLASS
   linear P(k, z 0), top hat 8/h Mpc, 161 log k in 1e-3..10 per Mpc. sigma8 part NOT GRADED; G-H6 graded on T^2; word qualified.
2. T^2 at the listed k and z 0 / 0.3 / 0.5: the harness grids (70 k, z from 0.02) do not contain them, so solve_gen (unchanged)
   and the arm S copy are called with k and z grids swapped in memory; the integration grid gains those z nodes. Reference =
   the same solver with jeans = 0. k = 1 h/Mpc uses the harness's h = 0.65 (0.65 per Mpc).
3. E-host uses SV5's recorded lambda_host 19.9526 Mpc (its first passing grid value), not 20; ORIGINAL REASON uses 20 Mpc exactly
   as frozen (0.28 in both). Switch rule z < z_s as in SV5's steps (frozen "dust for z > 0.5" differs only at z = 0.5).
4. Power laws applied at every z (mu < mu_host below z 0.5, allowed by an upper bound), capped at DUST. t(a) integrates the
   harness's H table from a = 1/3500 with t = 1/(2H) there. Three rows fail the mu(z 2) >= 17.02 check; graded and flagged.
5. Forest floor literal keeps mu = 17.02 back to z 3400 (against 198.25); reported with a variant, dust above z 3.
6. Added beside, outside the frozen list and in no word: the refitted PR4 amplitude (G-H5 refits it, as SV5 T0.2 does; H5's
   sheet text also asks gain 1 within 3 sigma_A ~ 7 %: E-host SV5 sits at +5.9 % = 2.44 sigma_A) and a reported E-host row at
   census_A C56's mu <= 0.063.
7. The main run was repeated after adding the amplitude column; graded numbers identical (JSON compared, 0 differences).

## Limits
Linear response only. Nothing nonlinear was evolved: no halo, no collapse, no relaxation after the switch, no charge supply,
no clusters or Bullet, and the quadratic term W'(P) - K P near a0 is not graded. Background: the harness's CLASS run (QX3 iter2's
worst G1 corner: h 0.65, omega_b 0.0215, omega_cdm 0.11958 standing for the cold component, n_s 0.95, A_s 2.0e-9, tau 0.06,
N_ur 3.046, T_cmb 2.7255, a cosmological constant closing flatness); PR4 lensing raw bandpowers through I2. Nothing else is loaded.
The switch history is fitted (at least one new number); this derives nothing. Rule 6 stays an input.

## Lead's note (appended 2026-12-10 after the hand-back; no number above is changed)

The G-H5 numbers above use the harness's `limber_ratio` exactly as frozen. That function is the record's
pre-correction lensing kernel: it omits the lensing potential's k^-4 (found by CK4, read CONFIRMED by GL2, labels
re-read by GL1 / GL3 / GL4 and accepted as standing on 2026-11-07). It over-weights z 0.02-0.1 at k 1-3 per Mpc, which
is why a switch at z 0.5 moves the refitted amplitude by several per cent here. The lead froze the gate without
checking this. The numbers above stay as the frozen result; the same grade on the standing kernel, with the rows
that share the late epoch, is addendum A1 (`FROZEN_CRITERIA_A1.md`, then `NUM_RESULT_A1.md`). Read the words above
together with A1's.
