PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.

# PA22 (CCB1) RESULT: the dark medium's own infall raises the cluster budget, but G13a still fails and G11a gets worse (2026-12-10)

Spec: `FROZEN_CRITERIA.md` (committed alone first: d586b778d6). Departures D0-D8 in `DEPARTURES.md`; D0-D7 were
written before any graded number, D8 after. Carl's decision (2026-12-10): open this lane.
**Information only: adopts nothing, changes no gate word.** kappa = 1/2 and 5.41 FITTED. Footings never pooled. Inside
this folder the 5.41 x baryon component is the dark medium; outside Path A it is cold dark energy and the record's rules
stand. Run: 10,398 s, peak RSS 1.68 GB, one thread per process, no network.

## Verdict

**BUDGET RAISED BUT INSUFFICIENT, on both footings. Not fragile. G11a gets worse.**

1. **Clusters cannot hold more medium in total.** By mass conservation in the Lagrangian sphere (E1), the medium
   inside turnaround is exactly the cosmic share, 5.41 M_b. The only freedom is where it sits, and infall moves it
   inward. With the self-similar infall profile (eps = 1, PA14's solve), the medium in VG13's deficit shell
   [0.3, 1] r_ta is **B_tot = 0.424 of 5.41 M_b** (0.249 above the cosmic mean). That is more than JLS1's frozen
   0.175, more than VG13's two continuations (0.320 / 0.375), and more than the 0.39 / 0.34 the (e2) shell needed. The
   budget is raised by redistribution alone, with no new constant.
2. **G13a still fails.** The budget is not the binding limit; the shape is. With the derived profile replacing
   5.41 x S1 (cold tracing the cut gas), G-OUT-M3 reads **Z_out +3.350 canonical / +3.166 alt** (record +4.408 /
   +4.074). The outer shear rises 12.0 % / 10.8 %, against the 27 % / 25 % needed. Outside r_ta the medium does not
   matter: cutting it at r_ta, or not subtracting the mean, changes Z_out by under 1e-4. The margin to the line is
   1.35 / 1.17, so the word is not FRAGILE.
3. **The infall cusp breaks the cluster cores.** The r^-9/4 cusp multiplies the M3 inner shear by up to 15 (bin 0 rel
   +14.0) and drives **G-IN-Mall from -0.50 to -13.4 / -11.5**. The mid band overshoots (G-MID-T3, PROXY, +2.17 ->
   -2.70). A condensed core inside lambda_c = 0.1 r_ta (FITTED) restores the inner and mid bands (+1.08 / +0.87,
   -0.17 / +0.30). It leaves Z_out unmoved (1e-4) because it holds the enclosed mass fixed (E5). A core at 0.2 r_ta
   moves the outer band the wrong way (+1.3). **Condensation cannot raise the budget and cannot help G13a.**
4. **G11a gets worse.** The same physics on galaxies keeps the law inside x_set (rule 6), and replaces the record's
   NFW-shaped cold between x_set and x_ta with the infall shape, plus the excess beyond. It moves mass away from
   0.3-3 Mpc, where the corrected chain's model is already low. On G11R1's corrected chain (W1, CENTRAL, KRR1 on B21):
   - chi2 goes from **199.1 to 285.0 canonical, 195.8 to 272.8 alt**; the row fails;
   - G1M goes from +0.185 to +0.242, and G3M from +0.273 to +0.422.

   On the frozen host-free chain (W0) chi2 goes from 319.0 to 337.8 (canonical) and 316.9 to 329.6 (alt). The
   anti-correlation trap holds: the profile that helps G13a hurts G11a.
5. **Look-elsewhere.**
   - **eps family.** None of the five computed members closes G13a, and all five read the same word.
     - Smaller eps puts more medium in the deficit shell (B_tot 0.49-0.75), but further out, which lowers the outer
       shear. Z_out reads +4.73, +5.64, +7.01 and +8.25 canonical at eps = 2/3, 1/2, 1/3 and 1/4.
     - G11a gets worse at every member (chi2 285-432).
     - eps = 1 is the best member on both gates.
   - **Random-profile null** (500 two-slope profiles with the full budget). 9.6 % close G13a on both footings. The
     primary sits at the 14.4 % quantile of Z_out, better than most random shapes. A G13a pass needs a shape the
     infall physics does not give; the budget alone does not decide it.
6. **G14 / CMB: SAME BY CONSTRUCTION.** E0-E4 add no early condensed phase, no bias and no new equation of state.
   **G10a: NOT RE-RUN.** In the rule-6 reading the law is kept inside x_set, so SPARC is untouched by construction, but
   that reading needs a phase rule that condenses the medium in galaxies and not in clusters; PA3 found none in its
   family (READ). In the full-infall reading the cluster physics is carried into galaxies, and PA14's medium-formed
   halos fail G* on SPARC half A (READ).
7. **New constants: none in the primary.** eps = 1 is PA14's frozen choice, DTA is the record's, and 5.41 is FITTED in
   the record. Only the core radius lambda_c is a new constant (FITTED), and it sets no word.
8. **The card does not change.** This is a Path A lane, information only. The latest dated tally (Carl's decision
   2026-12-10) stands: form B **10 PASSES / 4 FAILS (G2, G10c, G11a, G13a) / 2 NOT DECIDED / 1 NO-GO (G0b)**.

## 1. G13a (deciding: G-OUT-M3, own projection, ZN4 `f* 0.034, gas +0.005`)

| row | canonical Z_out (rel) | alt Z_out (rel) |
|---|---|---|
| record, A = 0 (K0 a) | +4.408134 | +4.073681 |
| **primary: infall medium, eps = 1, lambda_max 30** | **+3.350 (+0.1198)** | **+3.166 (+0.1082)** |
| lambda_max 60 (K1 iv) | +3.350 (dZ 3e-8) | +3.166 (dZ 3e-8) |
| info: medium cut at r_ta | +3.350 | +3.166 |
| info: mean not subtracted | +3.350 | +3.166 |
| outer shear needed to reach the line | +0.273 | +0.25 |

Per-bin relative change of the M3 stack (bins 0-7, canonical): +14.04, +6.02, +3.22, +1.83, +1.06, +0.60, +0.29,
+0.01. The excess falls steeply with radius; at the outermost bin (R about 2.5 Mpc, lambda about 0.3) the infall
medium carries the same shear as 5.41 x S1.

Side keys at the primary (Mall / M-split exact; T, b and "all" keys PROXY = the Mall band response on the cell):

| key | canonical | alt |
|---|---|---|
| G-OUT-M2 | +1.90 -> +1.83 | +1.99 -> +1.96 |
| G-OUT-M1 | +0.79 -> +0.88 | +0.98 -> +1.08 |
| G-OUT-Mall | +3.36 -> +3.04 | +3.64 -> +3.38 |
| **G-IN-Mall** | **-0.50 -> -13.38** | **-0.47 -> -11.55** |
| G-MID-T3 (PROXY) | +2.17 -> -2.70 | +2.54 -> -1.94 |
| G-IN-all (PROXY) | -0.49 -> -8.46 | -0.49 -> -8.96 |
| G-OUT-T3 / all (PROXY) | +1.04 -> +0.85 / +0.82 -> +0.60 | +0.88 -> +0.74 / +0.81 -> +0.63 |

## 2. The budget (E6), per profile

| profile | m(0.1) | m(0.3) | B_tot = 1 - m(0.3) | B_ex (above the mean) | vs 0.175 frozen | vs 0.39 / 0.34 needed |
|---|---|---|---|---|---|---|
| **eps = 1 (PA14 cache, primary)** | 0.302 | 0.576 | **0.424** | 0.249 | raised | above both |
| eps = 1 (own solve) | 0.302 | 0.575 | 0.425 | 0.249 | raised | above both |
| eps = 2/3 | 0.232 | 0.514 | 0.487 | 0.311 | raised | above both |
| eps = 1/2 | 0.193 | 0.466 | 0.534 | 0.359 | raised | above both |
| eps = 1/3 | 0.143 | 0.334 | 0.666 | 0.490 | raised | above both |
| eps = 1/4 | 0.114 | 0.249 | 0.751 | 0.576 | raised | above both |

The mean-subtracted excess at lambda = 30 prints -0.386 (primary). That is not physics. The record's rounded
DTA 5.55 differs from 9 pi^2 / 16 by 0.03 % (D1), and the gap is multiplied by lambda^3 = 27,000. In shear it is a
nearly uniform sphere about 230 Mpc across, and K1 (iv) shows it moves Z by 3e-8.

## 3. Condensed cores (E5; lambda_c FITTED; uniform inside, enclosed mass kept)

| lambda_c | dZ_out canonical / alt | G-IN-Mall canonical / alt | G-MID-T3 (PROXY) canonical / alt |
|---|---|---|---|
| none (primary) | 0 / 0 | -13.38 / -11.55 | -2.70 / -1.94 |
| 0.01 | -4e-5 / -6e-5 | -13.22 / -11.42 | -2.70 / -1.94 |
| 0.02 | -4e-5 / -6e-5 | -11.52 / -9.91 | -2.70 / -1.94 |
| 0.05 | -4e-5 / -6e-5 | -3.49 / -2.91 | -2.55 / -1.82 |
| 0.1 | -3e-5 / -6e-5 | +1.08 / +0.87 | -0.17 / +0.30 |
| 0.2 | **+1.30 / +1.14** | +1.69 / +1.39 | +5.14 / +5.28 |

These rows show E5 directly: a core never adds outer shear, because it holds the enclosed mass fixed. Once it
reaches the outer bins (0.2 r_ta is about 1.6 Mpc) it removes outer shear.

## 4. G11a (G11R1's harness; galaxy layout E7)

| row | canonical chi2 / 48 | G1M / G3M | alt chi2 | G1M / G3M |
|---|---|---|---|---|
| corrected chain W1, record layout (K0 c) | 199.11 | +0.185 / +0.273 | 195.83 | +0.181 / +0.272 |
| **W1, infall medium (eps = 1)** | **285.02** | +0.242 / +0.422 | **272.78** | +0.232 / +0.415 |
| W0 (frozen host-free), record | 319.01 | +0.142 / -0.316 | 316.90 | +0.139 / -0.317 |
| W0, infall medium | 337.84 | +0.215 / -0.226 | 329.64 | +0.205 / -0.235 |
| W1, eps = 2/3 / 1/2 / 1/3 / 1/4 | 291.8 / 314.6 / 369.0 / 431.9 | - | 278.1 / 299.2 / 350.2 / 410.2 | - |

logA = log10 data / model; positive means the model is low. The row fails in every case.

## 5. Look-elsewhere

**eps family** (G-OUT-M3; the inner and mid side keys move the opposite way to the outer band):

| eps | iterations / last change | Z_out canonical / alt | G-IN-Mall canonical | G-MID-T3 (PROXY) canonical | G11a W1 chi2 canonical |
|---|---|---|---|---|---|
| 1 (own) | 9 / 1.9e-3 | +3.356 / +3.172 | -13.31 | -2.69 | 284.7 |
| 2/3 | 17 / 1.9e-3 | +4.726 / +4.437 | -7.82 | -0.24 | 291.8 |
| 1/2 | 40 / 4.3e-3, NOT CONVERGED (D5) | +5.637 / +5.310 | -5.46 | +1.09 | 314.6 |
| 1/3 | 10 / 2.1e-2, NOT CONVERGED (D6) | +7.012 / +6.588 | -3.18 | +2.67 | 369.0 |
| 1/4 | 10 / 0.39, NOT CONVERGED (D6) | +8.245 / +7.771 | -1.96 | +3.67 | 431.9 |
| 1/6 | stopped, NOT CONVERGED, no profile (D7) | not graded | - | - | - |

**Random-profile null** (N = 500, seed 20261210):
- 9.6 % close G13a on both footings (9.6 % canonical, 10.0 % alt).
- Z_out quantiles canonical (0, 5, 16, 50, 84, 95, 100 %): -2.39, +0.52, +3.65, +7.18, +9.33, +10.47, +11.13.
- 14.4 % of the null sits at or below the primary.

The frozen rule ("closure is the budget's if >= 0.5") is not reached because the primary does not close. The null
says the budget allows a closing shape, but the infall physics does not choose one. The inner and mid keys were not
graded for the null.

## 6. Controls

| control | result |
|---|---|
| K0 a: record Z at A = 0 | +4.408134 / +4.073681, exact: PASS |
| K0 b: VG13's (e2) own_mis at A 0.390 / 0.350 | +2.0087160 / +1.9624789, against +2.008716 / +1.962479 (d 3e-8 / 1e-7): PASS |
| K0 c: G11R1 W1 / W0 chi2, and its planted shell through my patch | 199.1118 / 195.8267 and 319.0077 / 316.8996, rel <= 5e-14; patch identical (0.0): PASS |
| K1 i: planted uniform shell against VG13's analytic / own | 1.6e-5 / 4e-16: PASS |
| K1 i (D4): r^-2 shells on an exact SIS | 5.5e-5: PASS |
| K1 ii: planted eps = 1/2 medium at 0.7 | 0.7000000 both: PASS |
| K1 iii: self-similar profile | caustic 0.3636; m DTA / lambda^3 at 30: 1.00022; continuity 7.5e-13; own eps = 1 against PA14 1.73 %: PASS |
| K1 iv: lambda_max 30 against 60 | dZ 3e-8: PASS |
| D4 check: S1 at 241 against 481 nodes | 1.2e-4 / 1.2e-4: PASS |
| **D4 check: medium basis at 161 against 321 lambda nodes, 6 clusters** | **1.4 % / 1.7 % at bins 3-7: FAIL** against my own 1e-3 line. D8 (post-result): see section 7 |
| MUTATE M1: medium := 5.41 x S1 | returns +4.408134 / +4.073681 (1e-9): PASS |
| MUTATE M2: PA14's r_ta ~ t^1 solve | K1 iii FAILS (caustic 0.329, 21 % off), NOT READY, exit 1: CAUGHT |
| MUTATE M3: sign flipped | +5.466 / +4.981, above the record: PASS |
| Lean | `PA22.lean` exit 0 (budget raised, G13a outside the line on both footings, words, card unchanged); `PA22_MUTATE.lean` exit 1 (canonical flag flipped; `decide` disproves) |

## 7. D8 (post-result): the failed medium-basis resolution check

My own resolution check on the medium basis (161 against 321 lambda nodes, the six first M3 clusters, max over bins
3-7) read 1.4 % / 1.7 % against my 1e-3 line. It is not a frozen control. After the result, `pa22_d8_resolution.py`
graded the primary profile on the 321-node basis for all 109 M3 clusters, both footings:

| footing | G-OUT-M3 Z_out, 161 / 321 nodes | mid band rel | inner band rel |
|---|---|---|---|
| canonical | +3.3503 / +3.3459 | +0.9710 / +0.9727 | +6.3832 / +6.3838 |
| alt | +3.1662 / +3.1628 | +0.9381 / +0.9392 | +6.5217 / +6.5223 |

The deciding Z moves by 0.004 / 0.003, against a margin of 1.35 / 1.17 to the line. The 1.4 % was a single bin of a
single cluster, and it averages out in the stack. No word depends on it.

## 8. By-hand guess against the outcome

**Right:**
- the budget is raised by redistribution alone (guess 0.41 / 0.24; measured 0.424 / 0.249);
- the word is BUDGET RAISED BUT INSUFFICIENT (guess Z_out +2.6 +- 0.8 / +2.3; measured +3.35 / +3.17, inside the
  canonical band, above it on alt);
- the inner and mid bands rise strongly: G-IN-Mall goes negative and G-MID-T3 overshoots;
- G14 is SAME; G10a stands as stated; Z_out rises as eps falls.

**Wrong or learned:**
- G11a does not improve slightly (guess chi2 180-195). It worsens to 285 / 273: the infall shape holds less mass at
  0.3-3 Mpc than the record's NFW reference at the same X and x_ta.
- The inner break is far larger than guessed (-13 sigma, not -1.5).
- The medium outside r_ta does not matter to the outer band at all.
- 10 % of random shapes with the same budget would close G13a; the derived shape is not one of them.

## 9. Files

`FROZEN_CRITERIA.md` (d586b778d6), `DEPARTURES.md` (D0-D8), `pa22_profiles.py` + `run_profiles.sh` -> `cache/ss_eps*.json`
(logs `run_profiles.txt`, `run_profiles_attempt1.txt`, `run_profiles_attempt2.txt`), `pa22.py` -> `pa22.json` /
`pa22.out` (log `run_main.txt`, stderr `run_main_err.txt`: macOS Accelerate matmul warnings only), `pa22.py MUTATE`
-> `pa22_MUTATE.json` / `pa22_MUTATE.out` / `run_mutate.txt`, `pa22_d8_resolution.py` -> `pa22_D8.json` / `pa22_D8.out`,
`pa22_make_lean.py` -> `PA22.lean` / `PA22_MUTATE.lean` / `*_lean.out`. The shell bases `cache/basis_*.npz` stay on
disk and are not committed. No raw data, no home paths, no names.
