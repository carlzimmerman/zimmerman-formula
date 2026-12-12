# RCM1 numbers result (criteria cafcfcd453)

Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.

## Lane word

**RETAINED MASS EXCLUDES THE MEMBERS** (no suffix: no bracket changes a class, resolution within 10 %, no NO RUN, no bracket missing).

No member (k_c 15, 30, 100) passes KiDS and G5 on both footings in any arm (N, L, LB). All 18 primary KiDS points FAIL.
Cold dark energy throughout; footings never pooled. Full numbers: `rcm1.out`, `rcm1.json`; mutations `rcm1_MUT.out`, `rcm1_MUT.json`.

## Known answers (all PASS)

- KA0 (own check, C kernel vs Python branch): same step counts; max rel r 5.66e-13 (N to z 0.3), 5.81e-13 (L to z 3), 5.04e-14 (LB to z 3).
- KA1 switches off vs unmodified qx10_i2_hydro: 1.0067341308316369, 92906456.31102504, 228.406903322981 on both; max rel 0.
- KA2 EdS dust top-hat: turnaround at 0.9999300256922412 of target; density 5.5521249158614765 vs 5.5517; delta_i 0.71749146 analytic, 0.71749145 bisected.
- KA3 FLH1 dust field (canonical, log M_b 9.4, z 0): FLH1 code 308.8850 / 354.9887; engine 309.5295 / 355.2620 (+0.21 % / +0.08 %).
- KA4 G5 at F_c 0.76: 0.1320 / 0.4822 / 3.5858. KA4 KiDS (member 130, canonical): k 0.5054993984466515; z +4.3167 / -0.1933 / +4.4480.
- Primary delta_i 0.804160087196288 (edge turnaround z 3.7884; dust-engine check -4.85e-5).

## F_c = M_cold(<r_c)/(R M_b), z 0.3 / z 0, hosts log M_b 10, 10.5, 11, 11.5, 12

| member | arm | footing | F_c |
|---|---|---|---|
| 15 | N | (none) | 1.37/1.565; 1.311/1.497; 1.279/1.466; 1.271/1.436; 1.285/1.454 |
| 15 | LB | canonical | 15.71/24.54; 11.85/18.42; 9.046/13.99; 7.133/10.75; 5.846/8.655 |
| 15 | LB | alt | 17.82/27.9; 13.36/20.89; 10.15/15.8; 7.986/12.16; 6.502/9.713 |
| 15 | L | canonical | 2.581e4/1.112e5; 9247/3.8e4; 3433/1.361e4; 1329/4802; 548.9/1862 |
| 15 | L | alt | 4.335e4/1.872e5; 1.522e4/6.498e4; 5533/2.24e4; 2127/7908; 857.7/2969 |
| 30 | N | (none) | 1.283/1.471; 1.26/1.448; 1.265/1.424; 1.276/1.451; 1.285/1.459 |
| 30 | LB | canonical | 14.85/23.42; 11.31/17.75; 8.953/13.62; 7.227/10.91; 5.861/8.74 |
| 30 | LB | alt | 16.91/26.59; 12.86/20.12; 10.07/15.38; 8.078/12.24; 6.517/9.779 |
| 30 | L | canonical | 2.574e4/1.111e5; 9223/3.797e4; 3494/1.36e4; 1352/4870; 551.7/1869 |
| 30 | L | alt | 4.324e4/1.87e5; 1.507e4/6.495e4; 5565/2.239e4; 2139/7956; 859.6/3041 |
| 100 | N | (none) | 1.249/1.419; 1.258/1.433; 1.269/1.449; 1.276/1.453; 1.285/1.46 |
| 100 | LB | canonical | 14.46/22.64; 11.4/17.78; 9.034/13.93; 7.243/10.94; 5.866/8.756 |
| 100 | LB | alt | 16.48/25.73; 12.91/20.09; 10.16/15.67; 8.095/12.31; 6.523/9.79 |
| 100 | L | canonical | 2.571e4/1.111e5; 9239/3.797e4; 3498/1.361e4; 1355/4902; 551.9/1873 |
| 100 | L | alt | 4.321e4/1.869e5; 1.525e4/6.495e4; 5692/2.241e4; 2146/7979; 860.6/3049 |

## KiDS (KHL1 picture (B), mu = 1.3 k_c) and G5 (max over six systems, line 0.3 M_b)

- Arm N, KiDS FAIL everywhere. Canonical / alt: member 15 z_all +4.808 / +4.903, R_s 0.1708 / 0.1580 (data 0.811 / 0.809), chi2 22.425 / 23.417, k 0.3763537211519925 / 0.3490920224072977 (alt out of band); member 30 +4.794 / +4.889, k 0.38316914139094044 / 0.35547059182420043; member 100 +4.794 / +4.889, k 0.383832410751612 / 0.35619836682484746.
- Arms L and LB, all 12 points: FAIL (no k fit; the model never comes down to the data's inner amplitude).
- G5: arm N member 15 PASS (max 0.166 canonical, 0.1771 alt); member 30 FAIL (0.6452 / 0.6814); member 100 FAIL (6.063 / 6.169). Arm LB FAIL (0.4615 to 44.46). Arm L FAIL (222.5 to 9.969e4).
- Members passing in some arm: none. Member 15 in arm N passes G5 on both footings but fails KiDS on both.

## Resolution (median host, canonical, N 800 vs 400; line 10 %)

Largest moves: arm L +3.93 % (z 0.3, member 15), +3.95 % (z 0, member 100); LB +2.04 %; N +1.56 %. All under 10 %: no N 800 grid needed.

## Unperturbed rows (delta_i = 0; no word)

- Arm N, F_c(z 0.3) 0.092 to 0.138 (inside 0.05-0.25), so six KiDS points were run: canonical PASS for all three members (z_all +1.414 / +1.346 / +1.345, R_s 0.6495 / 0.6610 / 0.6612, chi2 1.955 / 1.824 / 1.822); alt FAIL for all three (z_all +2.075 / +2.013 / +2.012, chi2 3.892 / 3.665 / 3.661). G5 arm N: PASS for members 15, 30 (max 0.07916 to 0.2469); FAIL for member 100 (0.6802).
- Arms L and LB: F_c(z 0.3) 4.4 to 3.9e4 on every host, KiDS FAIL by rule; G5 FAIL.
- So the background infall alone, without the top-hat, already holds 9-14 % of R M_b inside r_c in arm N, and in arms L and LB far above R M_b.

## Brackets (median host, canonical)

All 54 run brackets plus the 18 r_c x 0.5 / x 2 readings: no class changes. Every bracket F_c(z 0.3) is >= 0.25 (KiDS FAIL by rule), so no bracket KiDS point was needed.
Range of F_c(z 0.3) at r_c: arm N 0.967 (z_coll 0.5, member 15) to 1.593 (z_coll 3, member 15); r_c x 0.5 down to 0.6587 (member 15). LB 4.155 to 17.41. L 1161 to 12981.

## Mutations (arm N, median host, member 30, z 0.3, unmutated r_c 105.644 kpc; all BITE)

- Unmutated F_c 1.265258529105102, M_cold(<r_c) 703722698649.6672 Msun.
- M1 K x 1e4: F_c 0.0007012418687810448, falls by 0.9994457718698193 (line >= 0.5).
- M2 supply halved: M_cold 278139108797.541 Msun, falls by 0.6047603561299841 (line >= 0.2).
- M3 host and sphere doubled: M_cold 1394250475619.714 Msun, rises by 0.9812498279436781 (line >= 0.2).

## Departures (stricter or literal reading where the criteria leave room)

1. Ramp read literally: t_ramp = cosmic t(z_coll), t counted from the big bang.
2. The 0.8 rule read on radius (outer grid extended x4, up to three times, until the turned region is inside 0.8 of the grid radius).
3. delta_i re-bisected for the once-only, z_i 20 and z_coll brackets (each keeps the edge turnaround at t(z_coll)/2 of its own setup).
4. FRAGILE on any KiDS class change in any bracket (strict reading). None occurred.
5. KA0 (own C vs Python check) counted in the known answers.
6. R_opt read as 10 and 20 kpc; M(<10, 20 kpc, z 0) printed for each run.
7. Arm N has no footing; the same F_c is handed to both footings' KiDS and G5.
8. The unperturbed KiDS rule (>= 0.25 FAIL, <= 0.05 PASS) is applied only when all five hosts fall on one side; otherwise a KiDS point is run.
9. A one-time retry at a 1e9 step cap was added after primary_L_alt_kc100_lm10 ended NO RUN at the 4e8 cap (z 0.042). The retry succeeded (409,074,713 steps).
10. Innermost shell m1 = 1e-2 of the sphere mass and M_out per arm (60 / 600 / 768000) were chosen from scratch tests before any lane run. (N kc30 lm11 F_c(z 0.3) moved 1.2414 -> 1.2652 with m1, about 2 %.)
11. A missing resolution test would count as UNCONVERGED (strict reading). None was missing at grading.

## Flags (things that look physically suspicious)

- Arm L runs away. F_c reaches 1e5. Zero-velocity radii are 30-67 Mpc physical, with 5e4 to 1.5e5 R M_b inside. An odd glaw of the total G(M_h + Delta M)/r^2 acts on the whole cosmological shell, so the background itself turns around. Read arm L as a reading that collapses the background, not as a halo.
- Arm LB also exceeds R M_b by 5-28x. This holds even unperturbed (4.4-26).
- Arm N F_c is above 1 at every host and member: the host's pull adds infall to the whole sphere.
- The unperturbed arm N canonical rows pass KiDS while the top-hat rows fail. The pass/fail split is set by how much mass the top-hat adds, not by the pressure members (F_c is nearly the same across k_c in arm N).

## Limits (as frozen)

Spherical, 1-D Lagrangian; point host on a ramp; one top-hat per host; no mergers, no tides, no baryon feedback. KiDS through KHL1's picture (B) only; G5 through QX10's static solver only. This is a test of retention for these three members under these three force readings, not of the law.
