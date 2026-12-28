# SPS5 RESULT: EXCLUDED, a1 and a3, on both footings. Calm cold dark energy that ignores the host's stirred halo still puts too much lensing round groups and clusters

2026-12-27. Carl asked for this test. Rules: [FROZEN_CRITERIA.md](FROZEN_CRITERIA.md), committed alone first (f6b00f890c). First reading committed with a neutral message before the second program's file was opened (28b9578540).
**Information only. Adopts nothing. Nothing joins the record; adoption is Carl's call. No gate word moves. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled. Cold dark energy, never a particle.**

## Verdict, in plain words

| version | canonical | alt |
|---|---|---|
| a1 (QUMOND type) | **EXCLUDED** | **EXCLUDED** |
| a3 (dark-only second potential), eps 0.01 to 1 | **EXCLUDED** | **EXCLUDED** |

Not FRAGILE: every variant, both sigma8 fits, every eps and DES Y1 give the same word.

SPS4 removed SPS1's double counting. The excess over Newton's web falls by half: d +587 / +645 (a1) against SPS1's +1154 / +1217 in the same fit. But the calm shell that the law hangs on each host's ordinary matter is still heavy. Inside 2 r_sp it weighs 2.7 times the host at 1e14 Msun. Summed over all hosts it is 0.54 (canonical) / 0.60 (alt) of the mean matter density, on top of Newton's web. Hosts hold 0.18 of all matter. These shells cluster like their hosts. So lensing power rises about 5 times at k 0.1 to 0.3 /Mpc. Raw shear has power right there. It is even worse than TTG1's law-on-top-of-full-halos-everywhere (+458 / +502).

a1 and a3 differ only between r_sp and 1.5 r_sp. Shear cannot tell them apart: a3 at eps 0.01, 0.1 and 1 gives +605 to +613 (canonical), +664 to +673 (alt).

## Numbers (chi2 over Newton's web; footings separate)

Headline fit "lowered": sigma8 may fall to 0.15, and the CMB prior is paid. No headline SPS4 fit goes below 0.44 (the wider-shell variants V2 and V3 do, down to 0.24), so the floored fit (harness, sigma8 >= 0.40) gives the same d to 0.5.

| test | a1 canonical | a1 alt | a3 (eps 0.1) canonical | a3 (eps 0.1) alt |
|---|---|---|---|---|
| KiDS-Legacy shear, headline (lowered = floored) | **+586.7** | **+645.4** | **+610.3** | **+669.7** |
| robust: amplitude free / n(z) wide / no alignment / large scales only / half the extra | +257 / +574 / +598 / +358 / +319 | +271 / +632 / +656 / +400 / +365 | +280 / +597 / +620 / +355 / +336 | +295 / +655 / +679 / +398 / +383 |
| best-fit sigma8 (CMB says 0.811) | 0.471 | 0.445 | 0.472 | 0.446 |
| kindest variant, V10 (extra only in the 1-halo term) | +261 | +301 | +253 | +293 |
| V8 hosts only above 1e14 / V12 host ordinary share halved / V9 calm shell replaces Newton's cold matter there | +287 / +406 / +518 | +353 / +454 / +579 | +288 / +428 / +543 | +333 / +477 / +605 |
| V1 r_out 1.5 r_sp / V5 diemer20 p50 / V4 w = r_sp | +405 / +467 / +619 | +454 / +519 / +679 | +435 / +493 / +659 | +486 / +545 / +721 |
| V2, V3 (r_out 3, 5 r_sp) / V6 diemer20 p90 / V7 hosts from 1e12 | +898, +1290 / +806 / +854 | +963, +1348 / +867 / +921 | +914, +1299 / +826 / +877 | +979, +1356 / +887 / +944 |
| DES Y1 redMaPPer Delta Sigma, 12 stacks, 132 points, mass fitted | **+472.0** | **+518.3** | **+471.7** | **+524.9** |
| DES Y1 robust: errors x 1.5 / R <= 5 Mpc / no boost / no miscentring | +355 / +463 / +434 / +414 | +389 / +510 / +479 / +456 | +354 / +433 / +438 / +409 | +394 / +482 / +485 / +457 |

Beside them, from the same code path:

| row | canonical | alt |
|---|---|---|
| SPS1's action (control row, SPS3's own function), floored | +2472.0 | +3416.3 |
| the same, lowered (sigma8 falls to 0.27 / 0.24) | +1153.7 | +1217.0 |
| TTG1, law on full halos everywhere (floored) | +458.3 | +501.5 |
| a3 eps 0.01 / eps 1, KiDS headline | +613.3 / +605.0 | +672.6 / +664.4 |
| a3 eps 0.01 / eps 1, DES Y1 | +468.9 / +479.8 | +517.1 / +528.7 |

R(k, z = 0.3), lensing power over Newton's: a1 4.65, 5.71, 3.08, 0.81 at k 0.1, 0.3, 1, 3 /Mpc (canonical), 5.18, 6.44, 3.40, 0.82 (alt); a3 eps 0.1: 4.64, 5.58, 2.48, 1.01 and 5.17, 6.28, 2.71, 1.04. SPS1: 14.5, 19.3, 8.6, 1.4. In DES Y1 the fit pulls every host mass down by about 0.2 to 0.5 dex and still fails; Newton's chi2 is 107.6 for 132 points.

The lowered fit settles the learned-from-SPS3 point: the lowered control row gives +1154 / +1217, which is SPS3's second program's +1172 / +1235. For SPS4 itself the floor does not bite.

## Second program (blind)

An independent Opus agent wrote its own halo model, CAMB table and likelihood from the frozen criteria, SPS4's RESULT.md and the KiDS release alone (`review_second_program/`). It did not read this lane's code or numbers, and I did not open its file until my headline was committed (28b9578540).

| | mine | second program | ratio |
|---|---|---|---|
| a1 canonical | +586.7 | +569.0 | 1.03 |
| a1 alt | +645.4 | +629.7 | 1.02 |
| a3 (0.1) canonical | +610.3 | +592.5 | 1.03 |
| a3 (0.1) alt | +669.7 | +654.0 | 1.02 |

- Same word (EXCLUDED) on every version and footing. Every d within 3 per cent, well inside the frozen factor 1.5. **The second program agrees.**
- Its R at z 0.3 matches mine to 1 per cent at every k (a1 canonical 4.67, 5.74, 3.11, 0.82). Its calm shell mass is 0.545 / 0.601 of the mean, and its host share is 0.181 (mine 0.541 / 0.596 and 0.180).
- Its Newton chi2 is 417.0 (mine 416.5). It also finds sigma8 near 0.45 to 0.47 and lowered = floored.
- One difference. Its fits put feedback at the weak edge (log T 7.3). Mine put it at the strong edge (8.3). So feedback is poorly pinned. Either edge gives the same d to 3 per cent.
- It did not run V1 to V10, the large-scales row, DES Y1 or the mutations. Its own robust rows (amplitude free +239 to +282, no alignment, wide n(z), half extra, V12, eps 0.01 and 1) are all EXCLUDED.

## Checks and mutations

- K1: Newton's web 416.48 in both fits (record 416.5). PASS.
- K2: TTG1's own R gives back +458.3 / +501.5. PASS.
- K3: the calm mass of a point host gives SPS4's table: 3.704 (1e14 Msun, 3.70) and 2.390 (1e15, 2.39). It is the same for a1 and every eps. PASS (checked by hand before the runs, and by the second program).
- K5 and K6: R = 1 to 1e-10 with no extra. My CAMB table at sigma8 0.40 gives back the harness's entry exactly. PASS.
- Control row: SPS3's own function through this code path gives back +2472.0 / +3416.3. PASS.
- Mutation 1, SPS1's coupling put back in this lane's function (`--sps1-coupling`): floored +2472.0 / +3416.3 (lines >= +1236 / +1708), lowered +1153.7 / +1217.0 (lines >= +586 / +618), DES Y1 +910.2 / +957.8 (lines >= +455 / +479, SPS3's own 910.2 / 957.8). PASS. ([sps5_shear_mut_sps1.out](sps5_shear_mut_sps1.out), [sps5_dy_mut_sps1.out](sps5_dy_mut_sps1.out))
- Mutation 2, extra set to zero (`--zero-extra`): R = 1, d = 0.0 in both fits on both footings, DES Y1 D = 0. PASS. ([sps5_shear_mut_zero.out](sps5_shear_mut_zero.out), [sps5_dy_mut_zero.out](sps5_dy_mut_zero.out))
- Caches removed before the mutation reruns.

## Red team

Behind the fail:
- **Scale cuts.** KiDS keeps xi+ from 2 arcmin and xi- from 4 arcmin. The excess is a factor of about 5 at k 0.1 to 0.3, on scales the large-scales-only row keeps. That row is +355 to +400.
- **Baryon feedback** is free and sits at an edge, a different edge in the two programs. It moves power by tens of per cent at k > 1. It cannot touch a factor of 5 at k 0.1.
- **Intrinsic alignments.** The fitted amplitude is 1.2 to 1.4, not wild (Newton's web: 0.4). With no alignment the fit is worse.
- **n(z).** Priors twice as wide move d by about 13.
- **The CMB prior.** With the amplitude free, sigma8 drops to 0.40 to 0.42 and d is still +257 to +295. The shape is wrong as well as the height.
- **Halo model.** R comes from a halo model, not from boxes. Two independent halo models agree to 1 per cent. An error of tens of per cent in R cannot turn 5 into 1.
- **The calm mass itself.** The kindest choices of the model leave it EXCLUDED: replacing Newton's cold matter in the shell (V9), halving the hosts' ordinary share (V12), hosts only above 1e14 (V8), the extra in the 1-halo term only (V10, kindest at +253). The law's calm mass grows with radius (about r sqrt(G M_b a0)/G), so stopping it at 2 r_sp is already kind. V2 and V3 show what happens past that.
- **DES Y1.** Digitised points, diagonal errors only (no published covariance), outer bins correlated. Errors x 1.5 still give +354 to +397. The 2-halo term uses LCDM's linear bias, which Newton's web cannot avoid.
- **Premise carried over from SPS3.** Lone galaxies' lensing is taken as Newton's web gives. SPS4 does not change the law round a lone galaxy, so this is untouched. Giving lone galaxies their own law shells would add lensing, not take it away.

Behind any pass: there is none. The data have power exactly where SPS4 differs from Newton's web.

## What was not tested

- SPS4's satellite price: stirred clumps ignore calm mass, so stars and stirred halos are pulled apart.
- The cosmology of the action: the calm fluid on linear scales.
- a3's extra dark-sector pulls outside the static round case, and the stirred halo's own reshaping under them.
- Non-round hosts, where a1 and a3 differ.
- Planck lensing.
- Galaxy-galaxy lensing of lone discs (WLS1 and LSP1 are the record).

What this leaves: any action in which the host's ordinary matter carries a full law shell outside r_sp, on top of a Newtonian halo inside, is ruled out by shear. That holds whatever the calm part reads, total (SPS1) or ordinary only (SPS4). A door would need the calm response round hosts to be far weaker than the law of their ordinary matter, or the stirred halo to be lighter than Newton's web puts there. Neither is written.

## Files

`sps5_lib.py` (calm mass for a1, a3 and SPS1's coupling; SPS3's halo model imported read-only); `sps5_shear.py` -> `sps5_shear.out/.json` (headline, eps, control, variants), `--sps1-coupling` -> `sps5_shear_mut_sps1.*`, `--zero-extra` -> `sps5_shear_mut_zero.*`; `sps5_dy.py` -> `sps5_dy.out/.json`, `sps5_dy_mut_sps1.*`, `sps5_dy_mut_zero.*`; `sps5_shares.py` -> `sps5_shares.out`. The CAMB tables below sigma8 0.40 (`cache_sps5/`, 1.3 MB) and the second program's caches (`review_second_program/cache_r2/`, 8 MB) are left out of the repository; the scripts rebuild them. The likelihood is TTG1's harness (`ttg1_shear.py`, OVL1's `ovl1_light.py`), exec'd read-only; the DES Y1 route is SPS3's `sps3_dy.py`, imported read-only.

Termination line: SPS5; information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
