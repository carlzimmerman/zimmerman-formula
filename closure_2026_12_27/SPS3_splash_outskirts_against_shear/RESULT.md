# SPS3 RESULT: EXCLUDED, on both footings. The law on the host's whole mass, even only outside the splashback radius, is ruled out by raw cosmic shear and by cluster lensing out to 25 Mpc

2026-12-27. Carl asked for this test. Rules: [FROZEN_CRITERIA.md](FROZEN_CRITERIA.md), committed alone first (f9a03b0806).
**Information only. Adopts nothing. Nothing joins the record; adoption is Carl's call. No gate word moves. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled. Cold dark energy, never a particle.**

*(Added in the evening of 27 December.)* **What came after.** [SPS5](../SPS5_calm_ignores_host_against_shear/RESULT.md) ran this lane's case again with sigma8 free to fall and the CMB prior paid: +1154 / +1217, close to the second program's +1172 / +1235 below. So the gap in size between the two programs is the floor that the harness puts under sigma8. The word stays EXCLUDED. The rework of [SPS4](../SPS4_calm_ignores_the_host_halo/RESULT.md) gives half of that excess in the same fit and is excluded as well.

## Verdict, in plain words

SPS1's action puts the law on top of a full halo, but only outside each host's splashback radius. That is still far too much lensing. Round a host the law turns the stirred halo's mass into a calm shell that weighs several times the host (4 times at 1e15 Msun, 18 times at 1e12 Msun, inside 2 r_sp). Raw KiDS-Legacy shear rejects it by chi2 +2472 (canonical) and +3416 (alt) over Newton's web. That is worse than TTG1's full-everywhere theory (+458 / +502), not better. The outskirts are where shear is measured best, and the extra mass sits round the most clustered halos. Every registered variant is excluded too, the kindest by +766 / +867. DES Y1 cluster lensing, with the host mass fitted freely, gives the same word (+910 / +958). The word does not depend on any choice tried: not FRAGILE.

## Numbers (chi2 over Newton's web; footings separate)

| test | canonical | alt |
|---|---|---|
| KiDS-Legacy shear, headline (M_min 1e13, more15 r_sp, w = r_sp/2, r_out = 2 r_sp) | **+2472** | **+3416** |
| same, against TTG1's full-everywhere version (+458.3 / +501.5) | +2014 worse | +2915 worse |
| robust set: amplitude free / n(z) priors wide / no alignment / large scales only / half the extra | +2050 / +2056 / +2709 / +1712 / +902 | +2994 / +2796 / +3773 / +2370 / +1076 |
| kindest variant (V10: extra only in the 1-halo term) | +766 | +934 |
| V8: hosts only above 1e14 Msun | +792 | +867 |
| V1: r_out = 1.5 r_sp | +1110 | +1393 |
| V9: Newton's cold matter in the shell taken away | +2156 | +2986 |
| V5 / V6: diemer20 r_sp, 50th / 90th percentile | +1586 / +5829 | +2121 / +8296 |
| V4: switch width w = r_sp | +2411 | +3274 |
| V2 / V3 / V7 (r_out 3, 5 r_sp; hosts from 1e12) | +9737 / +51245 / +8757 | +13950 / +73956 / +12586 |
| DES Y1 redMaPPer Delta Sigma, 12 stacks, 132 points, mass fitted | **+910** | **+958** |
| DES Y1 robust: errors x 1.5 / R <= 5 Mpc / no boost / no miscentring | +684 / +849 / +876 / +850 | +719 / +889 / +925 / +901 |
| words | **EXCLUDED** (all variants and DES Y1 agree) | **EXCLUDED** (all agree) |

R(k, z = 0.3), the lensing power over Newton's, headline: 14.5, 19.3, 8.6, 1.4 at k = 0.1, 0.3, 1, 3 /Mpc (canonical); 16.9, 22.7, 9.9, 1.6 (alt). In DES Y1 the fit with the extra pulls every host mass down by about 0.5 to 1 dex and still fails; Newton's chi2 is 108 for 132 points.

## Second program

An independent Opus agent wrote its own likelihood and halo model from the criteria and the KiDS release alone (`review_second_program/`). It did not read this lane's code or numbers.
- Its R at z 0.3: 14.6, 19.5, 8.7, 1.4 (canonical), 17.1, 23.0, 10.1, 1.6 (alt). Same as mine to 1 to 2 per cent.
- Its Newton chi2: 415.9 for 357 points (mine 416.5).
- Its headline d: **+1172 / +1235**. Same word (d >= 9 on both). **SECOND PROGRAM DISAGREES on the number by the frozen line** (factor 1.5): mine is 2.1 / 2.8 times larger.
- Cause, found: TTG1's harness fits sigma8 only down to 0.40 (the edge of its HMcode table). The SPS fit sits on that edge on every row. The second program let sigma8 fall to 0.26 / 0.24, paying about 770 / 830 in the CMB prior, and gained the rest in the data. Its own first run with the 0.40 floor gave +2725 / +3783, within 1.11 of mine. So the size of d depends on how far sigma8 may fall. The word does not: the data alone, with sigma8 near 0.25, are still +402 / +407 worse than Newton.
- I read its report before writing this page; it had finished before my code was written, but its numbers did not change any choice here.

## Checks and mutations

- K1: Newton's web 416.5 (record 416.5). PASS.
- K2: TTG1's own R gives back +458.3 / +501.5. PASS.
- K3: SPS1's table, 4.245 (SPS1 4.2) and 18.11 (18.1). PASS.
- K4: halo-model matter power over HMcode at z 0.3: 0.81 to 1.03 for 0.1 < k < 5. PASS.
- Mutation 1, extra set to zero: R = 1 to 1e-10, d = 0.0 on both footings ([sps3_shear_zero_extra.out](sps3_shear_zero_extra.out)); DES Y1 D = 0 ([sps3_dy_zero_extra.out](sps3_dy_zero_extra.out)). PASS: the statistic falls back to the web with no double counting, which is Newton's web.
- Mutation 2, law also inside r_sp (`--calm-inside`): d +2393 / +3428 ([sps3_shear_calm_inside.out](sps3_shear_calm_inside.out)). The frozen line asked it to rise above the headline. It does on alt (+12) and **does not on canonical (-79)**. The line was badly chosen: the round solution is local, so the extra mass at r_out is the same in both cases; putting the law inside r_sp only moves extra mass inward, it does not add any. Both runs sit on the sigma8 floor. This mutation does not test what I meant it to test. Mutation 1 does.

## Red team

- **Scale cuts.** KiDS keeps xi+ from 2 arcmin and xi- from 4 arcmin. At z 0.3 that is about 0.7 Mpc comoving. The outskirts (1 to 5 Mpc) and the large-scale boost from biased hosts lie inside the kept scales. The test has power; the large-scales-only row is still +1712 / +2370.
- **Baryon feedback** is free in the fit (log T 7.3 to 8.3) and sits at its edge; it can lower power only by tens of per cent at k > 1. The extra is a factor 10 to 20 at k 0.1 to 1. It cannot hide it.
- **Intrinsic alignments**: free; the fit pushes the amplitude to 2 to 6, unphysically large, and still fails. No alignment at all: worse.
- **Masks, n(z)**: the wide-prior row barely moves.
- **Halo model**: R is from a halo model, not from boxes. Its matter power is within 20 per cent of HMcode. An error of tens of per cent in R cannot turn a factor of 10 to 20 into 1.
- **DES Y1**: digitised points, diagonal errors only (the semi-analytic covariance is not published); outer bins are correlated. Errors x 1.5 and R <= 5 Mpc still give +684 to +925. Lambda >= 20 only. Boost and miscentring from the paper's priors.
- **2-halo term in DES Y1** uses LCDM's linear bias and linear power. Unavoidable for Newton's web.

## What was not tested

The cosmology of the action itself (SPS1 D11: the calm fluid on linear scales, which would add more law between hosts, not less). Non-round hosts. The calm layer's own dynamics. Planck lensing. Galaxy-galaxy lensing of lone discs. An action whose push ignores stirred halos (SPS1's named way out: two potentials, a break of the equivalence principle in the dark sector). That last one is the only door this lane leaves open, and it is not written.

## Files

`sps3_lib.py` (extra mass per host, halo-model R); `sps3_shear.py` -> `sps3_shear.out/.json` (headline, variants), `--zero-extra` -> `sps3_shear_zero_extra.*`, `--calm-inside` -> `sps3_shear_calm_inside.*`; `sps3_dy.py` -> `sps3_dy.out/.json`, `--zero-extra` -> `sps3_dy_zero_extra.*`; `sps3_k4.py` -> `sps3_k4.out`. Second program: `review_second_program/` (its CAMB cache, 31 MB, is left out of the repository; `r2_camb_grid.py` rebuilds it). The likelihood is TTG1's harness (`ttg1_shear.py`, OVL1's `ovl1_light.py`), exec'd read-only.

Termination line: SPS3; information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
