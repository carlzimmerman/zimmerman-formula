# CTS1 addendum A1 numbers: the grade on the standing lensing kernel (n = 4), and the same-epoch rows

Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.
Criteria `FROZEN_CRITERIA_A1.md`; `cts1_a1.py` -> `cts1_a1(_MUTATE).out/.json`, log `run_cts1_a1.txt`. First-result files
unchanged. Cold dark energy; footings never pooled.

## Words (canonical and alt read the same rows: the growth and lensing harness has no a0)
- **SHEET ROW R11: STALE ON THE STANDING KERNEL** (canonical, alt). Arm J (single-fluid), lambda_s 20 Mpc, z_s 0.5, n = 4:
  dchi2 0.0058 <= 4. Beside: arm J T^2(1 h/Mpc, z 0) 0.580 < 0.835, G-H6 FAILS (the single-fluid row still fails late power).
- **LATE WINDOW, CAPPED HOST SET: OPEN (linear response; X-COP unchanged)**. G-H5c, G-H5a, G-H6 PASS at both ends.
  canonical W = [0.912, 1.00]: dchi2 0.0002 / 0.0002, amp +0.004 / +0.003 % (<= 0.002 sigma_A), T^2 0.969 / 0.972.
  alt W = [0.759, 0.765]: dchi2 0.0000 / 0.0001, amp +0.005 / +0.005 %, T^2 0.963 / 0.963.
- **LATE WINDOW, UNCAPPED HOST BOUND: EMPTY BY ROWS** (canonical, alt): groups' lower edge 0.912 / 0.759 > 0.3149.

## Checks
- **Kernel diff** (printed): signature gains `n`; `LMAX` -> `I2.LMAX` (same object); one factor (chi/(L + 1/2))^n on num, den.
- **KA-A1a PASS**: arm J, n = 4, all 48 SV5 T0.2 cells against GL3's "new" column: largest |diff| 7.1e-14.
- **KA-A1b PASS**: both arms, n = 0, step grid + E-host (110 arm-rows) against `cts1_grade.json`: largest |diff| 0 (dchi2).
- **Power check PASS**: arm J lambda_s 1000 Mpc, z_s 3: dchi2 41.98 (GL3 41.98), fails G-H5c. Reference fit (dust history):
  A 1.021029, chi2 8.5708 (= c0) on n = 0 and n = 4 alike (its S(L) is 1 on both).
- **MUTATE: the script prints FAIL (exit 1) from my own amplitude sub-check; the frozen parts pass.** (a) n = 0 planted: all
  110 G-H5 dchi2 reproduce the first result exactly; amplitude shifts differ by up to 1.7e-8 (> my 1e-8), from the reference
  (first result: X0 fit; A1: dust-history fit, ratio - 1 = -1.6e-9); re-referred, 8.9e-16. Rule not changed.
  (b) single-fluid factor planted in arm S equals arm J exactly on 5 histories (n = 4): PASS. (c) E-host with mu_L -> dust,
  n = 4: dchi2 3.7e-11, amplitude shift 0, both arms: PASS.

## Step grid, n = 4: dchi2 arm J / arm S (line 4)
| lambda_L Mpc | z_s 0.1 | 0.25 | 0.5 | 0.75 | 1.0 | 1.5 | 2.0 |
|---|---|---|---|---|---|---|---|
| 1.00 | 0.000 / -0.000 | 0.000 / -0.000 | 0.000 / 0.000 | 0.000 / 0.000 | 0.000 / 0.000 | 0.001 / 0.001 | 0.002 / 0.001 |
| 3.00 | 0.000 / -0.000 | 0.000 / -0.000 | 0.000 / 0.000 | 0.001 / 0.000 | 0.001 / 0.001 | 0.005 / 0.005 | 0.014 / 0.011 |
| 6.28 | 0.000 / 0.000 | 0.000 / 0.000 | 0.000 / 0.000 | 0.002 / 0.001 | 0.006 / 0.003 | 0.027 / 0.012 | 0.064 / 0.030 |
| 8.21 | 0.000 / -0.000 | 0.000 / -0.000 | 0.000 / 0.000 | 0.003 / 0.001 | 0.011 / 0.003 | 0.045 / 0.013 | 0.104 / 0.037 |
| 10.00 | 0.000 / -0.000 | 0.000 / -0.000 | 0.000 / -0.000 | 0.005 / 0.000 | 0.018 / 0.002 | 0.063 / 0.013 | 0.148 / 0.042 |
| 20.00 | 0.000 / -0.000 | -0.000 / -0.000 | 0.006 / -0.002 | 0.022 / -0.006 | 0.050 / -0.009 | 0.184 / -0.006 | 0.530 / 0.034 |
| 30.00 | -0.000 / -0.000 | -0.001 / -0.000 | 0.012 / -0.003 | 0.030 / -0.008 | 0.071 / -0.017 | 0.333 / -0.033 | 1.210 / -0.012 |

Amplitude shifts (%, J / S): <= 0.08 for z_s <= 0.5, up to +4.10 / +1.96 at 30 Mpc, z_s 2.0 (3 sigma_A 7.2 %; `cts1_a1.out`).
Every cell passes G-H5c and G-H5a in both arms.

## E-host (dust for z >= 0.5), n = 4
| host stiffness | mu | dchi2 J / S | amp shift % J / S (S in sigma_A) | no-refit dchi2 J / S | T^2 1 h/Mpc J / S | sigma8 est S |
|---|---|---|---|---|---|---|
| SV5 T0.3 (uncapped) | 0.3149 | 0.0058 / -0.0021 | +0.040 / +0.016 (+0.007) | 0.0060 / -0.0021 | 0.582 / 0.942 | 0.71 % |
| W canonical low end | 0.912 | 0.0004 / 0.0002 | +0.006 / +0.004 (+0.002) | 0.0004 / 0.0002 | 0.942 / 0.969 | 0.13 % |
| W canonical high end | 1.000 | 0.0003 / 0.0002 | +0.005 / +0.003 (+0.001) | 0.0003 / 0.0002 | 0.951 / 0.972 | 0.11 % |
| W alt low end | 0.759 | 0.0004 / 0.0000 | +0.009 / +0.005 (+0.002) | 0.0004 / 0.0000 | 0.916 / 0.963 | 0.18 % |
| W alt high end | 0.765 | 0.0004 / 0.0001 | +0.009 / +0.005 (+0.002) | 0.0004 / 0.0001 | 0.918 / 0.963 | 0.18 % |
| C56 (reported only) | 0.063 | -0.051 / 0.003 | +0.56 / +0.06 (+0.02) | 0.002 / 0.003 | 0.098 / 0.935 | 2.55 % |

Power laws (arm S, n = 4): every row passes G-H5c (|dchi2| <= 0.05) and G-H5a (<= 1.1 %). G-H6 fails for mu_host 0.3149
at q 3 / 4 (T^2 0.765 / 0.822; both break mu(z 2) >= 17.02) and for every C56 row (0.541-0.769); it passes for 0.3149 q 6
(0.869) and for every W end and q (0.879-0.930; q 3 at 0.912, 0.759, 0.765 breaks the 17.02 check: 16.75 / 13.94 / 14.05).
Forest floor (reported): literal (17.02 back to z 3400) fails all three gates at every host (arm S dchi2 438, amp +206 %,
T^2 0.006-0.007); dust above z 3 passes G-H5c / G-H5a everywhere and G-H6 at every W end (0.899-0.921), but not at 0.3149 (0.833).

## Same-epoch rows (cited from MK1 as printed, not recomputed)
- `fable52_push/MK1_one_dust_constant/RESULT.md:52-56` (header :46, canonical / alt): X-COP none (0 of 701); groups 0.912-1.514 /
  0.759-1.380; SPARC <= 7.08 / 5.62; KiDS host-free capped <= 1.00 / 0.765; Solar System <= 6.22e3 / 6.22e3.
- Arithmetic (printed by the script): canonical [0.912, 1.514] & <= 7.08 & <= 1.00 & <= 6.22e3 = [0.912, 1.00]; alt
  [0.759, 1.380] & <= 5.62 & <= 0.765 & <= 6.22e3 = [0.759, 0.765]. Both non-empty, as frozen.
- No stiffness meets SV5's uncapped 0.3149 and the groups row together (0.912 / 0.759 > 0.3149).
- What the inherited rows rest on, in MK1's words:
  1. Groups: "QX5's group gate (stars 0..gas bracket meets +-0.05)", "power-law HSE potential, zero at 3 R200" (RESULT.md:53, :79).
  2. KiDS capped: "total charge (halo plus dust) ends at PD1's 59.5 M_b", ONE1's gate at the 1.6 R_h veto (RESULT.md:55, :68).
  3. "a degeneracy between share and mu_K, not a measurement of mu_K" (RESULT.md:72-75); groups' dust 2.1-3.2 x RB1's share (:37-39).

## Departures
1. MUTATE prints FAIL from my amplitude sub-check (see Checks); both MUTATE runs are in the log; the rule was not changed.
2. G-H5a and the no-refit dchi2 refer to the dust-history fit on the same kernel (identical to 7 digits on n = 0 and n = 4),
   not to the X0 fit used beside the first result.
3. Forest-floor rows are graded at the four W ends and 0.3149 (not at 0.063, which is reported for E-host and power laws only).
4. Carried over: sigma8 NOT GRADED (linear CLASS estimate); k = 1 h/Mpc = 0.65 per Mpc; 19.9526 Mpc; z < z_s; power laws at all z.

## Limits
- **G-H5c has almost no power on late switches.** The largest arm-S dchi2 on the step grid is 0.042 (10 Mpc, z_s 2.0); the
  largest arm-J one is 1.21 (30 Mpc, z_s 2.0); the largest arm-S amplitude shift is 1.96 %. Only an early stiffness (the literal
  floor, or arm J at z_s 3) is seen. The OPEN word rests on G-H6 (T^2 at 1 h/Mpc) more than on lensing.
- Linear response only; nothing nonlinear evolved (no halo conversion, charge supply or clusters; X-COP untouched). The OPEN
  word inherits MK1's capped static host model, edges and share-stiffness degeneracy. Background as in `NUM_RESULT.md`. Rule 6 stays an input.
