# ODS1 RESULT: the outer distance scale is not what stops the Milky Way decision

**In one line:** the stage 1 word is **NO VERDICT (TWIN)**, because MUTATE did not bite.
- As computed, it reads ZHANG LONG BEYOND 13 KPC, and the word is FRAGILE because the K0 bracket reads UNRESOLVED.
- Zhang's distances agree with DR4 at 13-17 kpc (f -0.005 +- 0.002). They read about 6 % long at 17-22 kpc (+0.063 +- 0.006); that is about 3 % under K0 and 8 % under E1.
- Stage 2 (POST HOC) puts MWD1's curve on this DR4-anchored outer scale. LFL1 still reads LEVEL on both footings:
  - canonical: Delta -0.02 (MWD1 had -0.43);
  - alt: Delta +1.70 (MWD1 had +1.62).
- Every MWB1 row reads NOT DIAGNOSTIC.

Run 2026-12-07, about 22:52-22:54 UTC.
- Criteria: `FROZEN_CRITERIA.md`, commit ca74c80f91, sha256 d0558b0b...578b.
- Code: `ods1.py`, commit 6afe40283c, sha256 prefix 71a423c220bfd40e. It imports MWD1's `mwd1_run.py` unchanged (sha256 prefix 15bcd2eb553b75b9).
- Data on disk only: MWD1's cross-match (sha256 prefix 4318dcaae1864c8e) and velocity file (f7d645ee002eb317). No fetch.

kappa = 1/2 and the share 5.41 FITTED; footings never pooled; not theory closed. Self-built only. The test compares
Zhang+23's scale with DR4's tentatively corrected parallaxes; it cannot say which is right. Nothing here says the data
favour either model. MWD1's word (NO VERDICT (DISTANCE SCALE)) is unchanged. Adopts nothing. Nothing deposited.

## 1. Twins (synthetic parallaxes; run first, before any real d was read)

| twin | Z0 6-13 | Z1 13-17 | Z2 17-22 | Z3 22-27.5 | line | result |
|---|---|---|---|---|---|---|
| T-null (K1 truth, no offset) | +0.0000 | +0.0009 +- 0.0006 | -0.0008 +- 0.0045 | +0.0017 +- 0.0337 (n 193) | abs(f) <= 2 sigma + 0.002 | PASS |
| T-inject (Zhang 10 % long beyond true R 13) | +0.0001 | +0.0873 (LONG) | +0.1017 +- 0.0043 (LONG) | +0.1598 (LONG) | Z2 LONG, f in [0.07, 0.13] | PASS |
| MUTATE (bin and cut on w_Z, on T-null) | -0.0010 | +0.0064 +- 0.0006 (WITHIN) | +0.0252 +- 0.0048 (UNRESOLVED) | +0.0638 +- 0.0447 | Z1 or Z2 LONG / SHORT | **does not bite** |

MUTATE missed its line. In Z2 it needed f - 2 sigma > 0.02 and reached 0.0156.
- Under the synthetic K1 Gaussian model, selection on Zhang's parallax makes only a small bias.
- MWD1's D7 statistic on the same synthetic null rises by only 0.4-2.7 % at 13-17 kpc (1.004, 1.007, 1.016, 1.027).
- On the real data, D7 rises by 4.0-8.5 % there (1.040, 1.066, 1.074, 1.085).

So by the frozen rule (criteria 5) the lane word is "NO VERDICT (TWIN)", with the as-computed word after it. Nothing was
re-tuned.

What the miss means: the synthetic model makes less selection bias than the real data shows.
- With w_C binning, the real 13-17 kpc offset falls to -0.5 % (Z1), against D7's 4-8.5 %. In the synthetic it falls by only 0.4-2.7 %.
- So the real errors are not the K1 Gaussian: they have heavier tails, a different correlation, or a different truth distribution.
- That is also why the brackets move the word.

## 2. Stage 1, real data (the word: one for both footings, since no model curve enters)

| model | Z0 6-13 (reference) | Z1 13-17 | Z2 17-22 | Z3 22-27.5 | lane word |
|---|---|---|---|---|---|
| **K1 (primary)** | +0.0207 +- 0.0001 (n 513,556; d +9.6 uas) | -0.0049 +- 0.0017 WITHIN (n 48,952; d -0.7 uas) | **+0.0633 +- 0.0061 LONG** (n 4,797; d +6.0 uas) | +0.0996 +- 0.0813 UNRESOLVED (n 125) | ZHANG LONG BEYOND 13 KPC |
| K0 (c = 0) | +0.0191 | -0.0089 WITHIN | +0.0302 +- 0.0062 UNRESOLVED (d +2.8 uas) | +0.0127 UNRESOLVED | **UNRESOLVED** |
| E1 (sigma_D x 1.2) | +0.0178 | +0.0152 WITHIN | +0.0824 LONG | +0.1967 LONG | ZHANG LONG BEYOND 13 KPC |
| E2 (sigma_Z x 1.2) | +0.0246 | -0.0203 UNRESOLVED | +0.0589 LONG | -0.0273 UNRESOLVED (n 89) | ZHANG LONG BEYOND 13 KPC |

**Stage 1 word:** NO VERDICT (TWIN); as computed: ZHANG LONG BEYOND 13 KPC, FRAGILE (changed by K0).

Per 1 kpc bin (K1, R from 1 / w_C), f and median d:
- 6-12 kpc: f +0.016 to +0.026, d +5 to +16 uas;
- 12-17 kpc: f -0.015 to +0.008, d about 0;
- 17-18: f +0.025;
- 18-19: f +0.080;
- 19-20: f +0.113;
- 20-21: f +0.132;
- 21-22: f +0.118;
- 22-23: f +0.132 (n 70).
- Beyond 18 kpc, d is +8 to +10 uas at parallaxes of 0.07-0.09 mas.

Readings (information, no word):
- **Scale or zero point.** A straight line through the bin medians, d = s w_C + z, gives s +0.015 (attenuated) and z +2.7 uas.
  - The outer excess is the size a few-uas zero-point difference between the two parallax systems would make at w ~ 0.08 mas.
  - The profile is not monotonic (about +2 % inside 12 kpc, 0 at 13-17, then rising), so it is not a clean scale either.
  - ODS1 cannot separate the two. It also cannot say whether Zhang's DR3-based calibration or DR4's tentative bias correction is the one that is off.
- **Z0 reads +2.1 % even at 6-13 kpc,** just outside the 2 % bracket (it carries no word).
- **The error model decides Z2's size.** K1 (shared DR3 noise) gives +6.3 %, K0 (independent errors) +3.0 %, E1 +8.2 %. This dependence, more than the statistics (sigma_f 0.006), is the uncertainty in the outer offset.
- **MWD1's D7 statistic** recomputed on its own sample reproduces D7: 13-14 1.040, 15-16 1.074, 17-18 1.097, 19-20 1.155, 21-22 1.235.
  - Most of D7's rise at 13-17 kpc goes away once the binning is decorrelated.
  - Beyond 17 kpc about 6 % (K1) remains.

## 3. Stage 2 (POST HOC information; MWD1's velocities were read on 2026-12-04)

Each MWD1 star's Zhang parallax is rescaled by stage 1's K1 f(R) (w_Z' = w_Z (1 + f)), and MWD1's curve is rebuilt by MWD1's code.
- Code-path twin with f = 0: max abs(dV) = 0 km/s, PASS.
- Factor (1 + f): median 1.0214; 5 / 95 % 1.0000 / 1.0241.
- Inside 18 kpc V moves by at most 3.3 km/s.
- Beyond 18.5 kpc the bins hold 7-415 stars and move by -19 to +51 km/s.
- The 24.7 kpc bin (N 6) moves by +198 km/s, with sigma 146 km/s, so it carries almost no weight.

| footing | chi2 form B (s) | chi2 halo for M200 0.85 / 1.01 / 1.17 / 1.38e12 | Delta | LFL1 word (POST HOC) | MWD1's Delta |
|---|---|---|---|---|---|
| canonical | 23.38 (1.030) | 27.92 / 24.35 / 23.36 / 24.62 | -0.02 | LEVEL | -0.43 |
| alt | 21.66 (0.976) | 27.92 / 24.35 / 23.36 / 24.62 | +1.70 | LEVEL | +1.62 |

- Scalar rows: V_c(R0) 229.5 +- 4.2 and V20 202.2 +- 6.3 km/s; both read LEVEL on both footings.
- MWB1: every row NOT DIAGNOSTIC on both footings.
- The brackets were not rerun on the rescaled scale (as criteria 6 states).
- MWD1's word is unchanged: canonical NO VERDICT (DISTANCE SCALE), as computed LEVEL FRAGILE; alt NO VERDICT (DISTANCE SCALE), as computed LEVEL.

**What stage 2 says.** On a scale anchored to DR4's parallaxes beyond 13 kpc, the Milky Way curve inside 27 kpc still sits between the model predictions.
- Form B's chi2 (best baryon scale) ties the best of the four predicted halos to within 2 on either footing, so neither Delta comes near the 9 that a word needs.
- The distance scale was one of MWD1's gates, but it is not what keeps the word at LEVEL. The two predictions are too close over 6-25 kpc at this precision.

## 4. Lean

- `ODS1.lean` (exit 0) certifies, by `decide` on integer literals in 1e-4 units:
  - every zone word and lane word of K1, K0, E1 and E2;
  - FRAGILE (K0's lane word differs from K1's);
  - T-null and T-inject passing;
  - MUTATE not biting in Z1 and Z2;
  - stage 2's two LEVEL words (abs(Delta) < 9).
- `ods1_lean.py` writes it from the JSON. It first checks that every word recomputed from the rounded integers equals the word in the JSON; all 26 checks agree.
- `ODS1_MUTATE.lean` changes one literal (K1 Z2's f 633 -> 233). It fails as it must, with exit 1 and three theorems false: K1_Z2, K1_lane and fragile_K0.

## 5. What is not done, and the next step

- The twins did not all pass, so no lane word is given. A MUTATE that bites on the real error distribution would need a synthetic with the real tails, which is a new design and not a re-tune of this one.
- The error covariance between Zhang's and DR4's parallaxes is not known from the data on disk. It sets Z2's offset between 3 and 8 %.
- No independent third distance (clusters, RR Lyrae, Cepheids, red-clump standard candles) is on disk inside MWD1's scopes, so ODS1 compares two parallax systems and cannot say which one is right.
- Stage 2 shows that the outer scale is not what blocks a word. A Milky Way decision between form B and the predicted halo inside 27 kpc does not come from fixing distances.

Files:
- code: `ods1.py`, `ods1_lean.py`;
- outputs: `ods1_twins.out/json`, `ods1_stage1.out/json`, `ods1_stage2.out/json`, `ods1_stage2_mwb1.json`;
- Lean: `ODS1.lean`, `ODS1_MUTATE.lean`, `ODS1_lean.out`, `ODS1_MUTATE_lean.out`.
