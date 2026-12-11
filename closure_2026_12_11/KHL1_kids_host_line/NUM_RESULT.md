# KHL1 numbers: NOT EVALUABLE (mutation M4 does not bite: k falls by 1.4443, frozen window 1.5-2.5)

Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.
Criteria 151693766d, amendment A1 9cbc8ff317, implemented as frozen in `khl1.py`. Outputs: `khl1.out`, `khl1.json`,
`khl1_MUT.out`, `khl1_MUT.json`, part files in `khl1_parts/`, log in `run_khl1.txt`. Cold dark energy throughout.

**Lane word: NOT EVALUABLE.** Every known answer passes. Three of four mutations bite. M4 does not: doubling the core
mass at member 130 (canonical) lowers the fitted k from 0.5054993984466515 to 0.3499934007471994. That is a factor of
1.4443112280616233; the frozen window is 1.5 to 2.5. The port was checked: the doubled core holds 8.454 M_b = 2 x 4.227,
retained/target is 1 at every table entry, and the code path is the members' own. The numbers below are printed
ungraded. The word the classes would give if M4 were set aside is KIDS HOST LINE HOLDS (no K-FRAGILE, no FRAGILE: no
bracket changes a member's class). That is not a lane word.

## Known answers (all PASS)

- KA1 (A) mu 0 with neighbours: canonical z -1.141/-1.459/-0.651, R_s 1.0034, chi2 1.915; alt -0.232/-1.231/+0.214,
  0.8470, 0.868. Largest |dz| 0.000, |dR_s| 0.0004.
- KA2: canonical gates pass at 1.00 and fail at 1.13; alt pass at 0.7652 and fail at 0.8748. Canonical mu 10: R_s 0.1304,
  z(all) +5.089 (+5.09 printed).
- KA3 QX10: baselines 0.14171 / 0.10160. G6 shift at 15.85 Mpc -0.0567 / -0.0619; at 31.62 Mpc -0.0149 / -0.0163.
- KA4 (B) with zero core (member 39, the members' path): identical to KA1 to the printed digits on both footings.
- KA5a, isolated (law off, host off): R = 161.116 / 80.558 / 24.167 kpc against pi/mu = 161.107 / 80.554 / 24.166
  (rel +5.4e-5 / +5.1e-5 / +3.8e-5). M(R/2)/M = 0.31838 / 0.31838 / 0.31837 against 1/pi = 0.31831.
- KA5b, as used: at every member, footing and table entry (own 45-46, neighbour 29-30) the profile closes, and the
  retained mass equals the target with |ret/target - 1| = 0.0.
- KA6 MK1 row 5 at its edge: canonical 7.0795 PASS (rms 0.1065) and 7.9433 FAIL (0.1193); alt 5.6234 PASS (0.0927) and
  6.3096 FAIL (0.1025).

## KiDS, 1.6 R_h, k fitted (z all/late/early; R_s model vs data; chi2 vs 9.49; k; class with band / strict band)

| pic | mu /Mpc | footing | z | R_s | chi2 | G-K3 z | k (log10) | class |
|---|---|---|---|---|---|---|---|---|
| A | 0.3149 | can | -1.07/-1.43/-0.58 | 0.995 / 0.811 | 1.77 | +1.12 | 2.464 (+0.392) | PASS / PASS |
| A | 0.3149 | alt | -0.13/-1.19/+0.32 | 0.830 / 0.809 | 0.84 | +1.21 | 2.058 (+0.313) | PASS / PASS |
| A | 1 | can | +1.18/-0.87/+1.64 | 0.625 / 0.811 | 2.25 | +1.34 | 1.546 (+0.189) | PASS / PASS |
| A | 1 | alt | +1.93/-0.69/+2.35 | 0.517 / 0.809 | 4.55 | +1.41 | 1.280 (+0.107) | FAIL (G-K1 early) |
| A | 3 | can | +3.94/-0.25/+4.13 | 0.269 / 0.811 | 15.98 | +1.56 | 0.665 (-0.177) | FAIL |
| A | 3 | alt | +4.12/-0.21/+4.29 | 0.245 / 0.809 | 17.39 | +1.58 | 0.608 (-0.216) | FAIL |
| A | 10 | can / alt | +5.09/-0.06/+5.15 ; +5.09/-0.06/+5.16 | 0.130 / 0.130 | 26.00 / 26.05 | +1.69 | 0.322 / 0.321 (-0.49) | FAIL, k out of band |
| A | 19.5, 39, 130 | can and alt | +5.10/-0.06/+5.16 to +5.17 | 0.128-0.129 | 26.12-26.15 | +1.69 | 0.319-0.320 (-0.495) | FAIL, k out of band |
| B | 0.3149 | can | -1.19/-1.45/-0.70 | 1.018 / 0.811 | 2.01 | +1.10 | 2.471 (+0.393) | PASS / PASS |
| B | 0.3149 | alt | -0.25/-1.22/+0.20 | 0.852 / 0.809 | 0.87 | +1.19 | 2.068 (+0.316) | PASS / PASS |
| B | 1 | can | -0.09/-1.08/+0.40 | 0.829 / 0.811 | 0.82 | +1.15 | 1.915 (+0.282) | PASS / PASS |
| B | 1 | alt | +1.09/-0.86/+1.56 | 0.629 / 0.809 | 2.04 | +1.32 | 1.455 (+0.163) | PASS / PASS |
| B | 3 | can | +2.82/-0.46/+3.15 | 0.401 / 0.811 | 8.62 | +1.46 | 0.927 (-0.033) | FAIL (G-K1 all, early) |
| B | 3 | alt | +3.29/-0.37/+3.57 | 0.341 / 0.809 | 11.41 | +1.51 | 0.789 (-0.103) | FAIL |
| B | 10 | can | +4.19/-0.21/+4.34 | 0.231 / 0.811 | 17.85 | +1.59 | 0.534 (-0.272) | FAIL (strict band out) |
| B | 10 | alt | +4.41/-0.16/+4.54 | 0.204 / 0.809 | 19.71 | +1.61 | 0.472 (-0.326) | FAIL |
| B | 19.5 / 39 / 130 | can | +4.31 to +4.32/-0.19/+4.45 | 0.219 / 0.811 | 18.93-18.95 | +1.61 | 0.505-0.506 (-0.296) | FAIL (strict band out) |
| B | 19.5 / 39 / 130 | alt | +4.50/-0.16/+4.61 | 0.196 / 0.809 | 20.50-20.52 | +1.62 | 0.454 (-0.343) | FAIL |

Every member fails G-K1 all, G-K1 early and G-K2 in both pictures. (B) members are inside the band; (A) members are not.
(B) median lens (Mgal 8.96e10, inner window 88-484 kpc), canonical / alt:
- Members: core radius 70.6 / 43.0 / 17.0 kpc (canonical). The whole 4.227 M_b of cold mass lies inside the window's inner
  edge, and the phantom cap shrinks to 223 / 192 kpc.
- mu 10: core 113 kpc; 3.41 / 3.64 M_b inside 88 kpc.
- mu 1: core 666 kpc; 0.05 and 3.06 M_b inside the window's inner and outer edges.
- mu 0.3149: the core is unclosed (radius = r_ta, 1.39 M_b retained).

## Rotation rows at the members' z 0 stiffness (15 / 30 / 100 per Mpc; canonical; alt within 0.03)

- (A) MK1 row 5: rms 0.2403 @ U 0.44, 0.5264 @ 0.30, 1.9356 @ 0.30, all FAIL. On the capped point-mass state of the G5
  systems, cold mass inside R_opt is 0.169 / 0.920 / 20.27 M_b (reference galaxy) and at most 0.718 / 4.682 / 58.9 M_b.
- (B) QX10 G5 (line 0.3 M_b): mu 15 PASS, max 0.132 (reference 0.067); alt PASS, 0.141. mu 30 FAIL, 0.482 / 0.509.
  mu 100 FAIL, 3.586 / 3.646.

## Brackets (members; (A) has no member PASS, so (B) only)

- Veto 1.3 R_h: every (B) member stays FAIL (z(all) +4.18 / +4.38, chi2 19.4 / 21.0). G-K3 also fails here (z +2.05 / +2.07).
- Outer bins 0-2 (three-bin G-K2 line 7.815): every (B) member stays FAIL (R_s 0.182 / 0.163 against 0.697 / 0.695;
  chi2 13.1 / 14.0). No bracket changes a class.

## f_cap rows (own rows, no word)

- f_cap 0.25: all three members FAIL KiDS on both footings (canonical z(all) +2.66, R_s 0.416, chi2 7.74, k 1.005; alt
  +3.23, 0.347, 11.00, 0.841). G5 PASS at 15, FAIL at 30 (0.310 / 0.325) and at 100.
- f_cap 0.05: all three members PASS KiDS on both footings, inside the strict band. Canonical z +0.13/-1.15/+0.56, R_s
  0.790, chi2 0.88, k 1.949; alt +0.92/-0.95/+1.31, 0.665, 1.75, 1.640. G5 PASS at 15, 30 and 100 (max 0.062 / 0.164 /
  0.278). At 100 the whole core, 0.05 x 5.562 = 0.278 M_b, sits inside R_opt.

## Mutations (`khl1_MUT.*`)

- M1, the core as a thin shell at 1 Mpc ((B) 39, canonical): R_s 0.2189 -> 1.0674 (|d| 0.849 >= 0.10). BITES.
- M2, k held at 1 ((B) 130, canonical): z +3.93/-0.33/+4.10, R_s 0.285, chi2 16.03, class FAIL. Inner amplitude model/data is
  1.517. BITES.
- M3, M-SIGN on (A) at 1.00 canonical: PASS -> FAIL; the branch folds (own 40,667 lenses, neighbours 13,364). BITES.
- M4, core mass doubled ((B) 130, canonical): factor 1.4443112280616233, outside 1.5-2.5. DOES NOT BITE.

## Departures (stricter reading or a choice left open) and flags

1. (B) core: each lens is a point host M_b = k Mgal; the core is QX10's solve_static for that host (QX10's z 0 r_ta(M_b)),
   so it scales with k. One table per (mu, footing) in m = mu r_M(M_b) is exact in k (m fixes M_b). Source M_b(1 + kappa);
   phantom ell - ms capped at X, beyond it ell = 1 + kappa + X. Neighbours read the table at m = mu lambda r_MC, total
   ell_end, end radius max(x_cap, x_core). Solver r_M differs from SI r_M by 1.3e-4.
2. Outer-bin bracket: three-bin G-K2, line 7.815 (3 dof), Hartlap 45/49 (not set by the criteria).
3. (A)'s cold mass inside R_opt is read on MK1's capped point-mass profile at QX10's G5 systems (row 5 has no R_opt).
4. KA2 uses MK1's gate status (no band). M2: gates at k = 1 in full and every jackknife sample. M3: "endpoint moves" read
   as the point's class changing. FRAGILE / K-FRAGILE: the word recomputed with bracket / strict-band classes.
5. (A) keeps MK1's table edge m 10; no lens is above it at the members' fitted k (about 0.32).
- Flag: in (B) the core, as a law source, makes the phantom reach X sooner (cap about 60 -> 27 r_M); this shrinking halo,
  not the core's shape, drives R_s down at the members, so 19.5 / 39 / 130 give the same R_s (core inside the inner window).
- Flag: M4's window assumes near-Newtonian scaling (1.81); the deep law gives sqrt(9.45/5.23) = 1.34; measured 1.444.
- Flag: the f_cap 0.05 row passes KiDS and G5 at every member on both footings (frozen as no word).

## Limits as frozen

Statics only; f_cap is an input. One lens epoch; catalogue masses; k absorbs the calibration. Picture (B) is a
construction, not a solution of the action. A pass here is not a pass of the theory; clusters and WID1's other
requirements are not graded.
