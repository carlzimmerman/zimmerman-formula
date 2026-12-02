# Gaia DR4 Milky Way result, 2026-12-02 (SB1 self-built curve; MWB1 and LFL1 scorers)

kappa = 1/2 FITTED; footings never pooled; not theory closed. Nothing here says the data favour the framework.
**Self-built only; not independent of the theory's author** (the SB1 curve is the record's own; it is the only DR4 curve
so far; decision 2026-11-25; LFL1's "self-built only" added by hand, the scorer does not print it).

## Chain as run

- **SPM1 fetch** (`closure_2026_12_01/SPM1_sb1_dr4_pm_fetch/spm1_fetch_pm.py --release dr4`, GO SPM1): ESA archive,
  logged in to the owner's account (DP9) after the anonymous queue refused every job 06:00-09:33 EST; finished
  15:26Z. 120,309 Ou+24 stars; cross-match rows 140,536 for 120,297 stars; 12 with no DR4 counterpart (0.01 %);
  written 120,293 (gaia_source 119,493; all_source_astrometry fallback 800). `sb1_pm_dr4.csv` sha256 171a0fca8a5b30cd.
  **K4 median |DR4 - DR3|: pmra 0.03354, pmdec 0.03513 mas/yr (< 0.1 each): PASS.**
- **SB1 curve** (`sb1_curve_a2.py --run dr4`, sha256 4b431be2..., unmodified): disc sample 33,741 (DR3 33,743);
  41 bins; `sb1_dr4.json` sha256 0233ce0e71bd920f.
- **SMF1** -> `frozen/sb1_dr4_mwb1.json`: 39 bins kept (6.25-26.91 kpc), 2 dropped (> 27.5 kpc); I1 finiteness check:
  0 non-finite values.

## Labels (frozen curve: the headline)

| scorer | canonical | alt |
|---|---|---|
| MWB1 (sealed CFG553 rows P2: vector, slopes 15-22 and 15-27.5, V20, Vc(R0)) | every row NOT DIAGNOSTIC | every row NOT DIAGNOSTIC |
| LFL1 (form B vs LambdaCDM, prediction vs prediction) | vector LEVEL (chi2 form B 7.72, best predicted halo 7.24, Delta -0.48); Vc(R0) LEVEL; V20 LEVEL | vector LEVEL (7.01 vs 7.24, Delta +0.23); Vc(R0) LEVEL; V20 LEVEL |

Said plainly: under the registered error model, Gaia DR4's self-built curve separates form B from neither rival on
either footing, as the DR3 curve did. **Self-built only.** No preference word. COMMON labels equal SB1's (one analysis).

## A defect of the frozen curve script on DR4 (found after the curve, before any score was read)

`sb1_curve_a2.py` fits ln<v_R^2> against R over **all** bins to get the scale length h used in the asymmetric-drift
term. DR4 adds one outermost bin (34.5-82 kpc, R = 62.0, 5 stars, <v_R^2> = 13,626 km^2/s^2) that was not in the DR3
run (DR3: 40 bins, h = 21.4 kpc). It flips the fit's slope, so **h = infinity** and the R/h term is dropped in every
bin: the curve sits about 1 km/s low throughout. The frozen output is the result above, as the lane protocol requires.

**Post hoc diagnostic, information only** (`diag_h_fit_lt_34p5/`: the same script in a scratch copy, the h fit
restricted to bins with R < 34.5 kpc; nothing else changed): h = 21.7 kpc; v_c(6.25) 230.43 (frozen 229.30, DR3
230.10), v_c(15.23) 217.53 (216.13 / 217.30), v_c(20.23) 202.82 (201.87 / 202.41). Its labels are **the same**:
MWB1 every row NOT DIAGNOSTIC; LFL1 canonical vector LEVEL (8.14 vs 7.40, Delta -0.73), alt LEVEL (7.11 vs 7.40,
Delta +0.30), V20 and Vc(R0) LEVEL. So the defect moves numbers, not words. A fix of the script for later releases is
a departure for the owner.

## Variants (separate calls, no weight)

- Random-only errors (`frozen/sb1_dr4_mwb1_random_only.json`): MWB1 P2 slopes 15-22 and 15-27.5 BOTH EXCLUDED on both
  footings, other rows NOT DIAGNOSTIC; LFL1 LEVEL (vector chi2 27.03 / 26.99 vs best halo 26.48). As on DR3, this
  variant omits the systematic error terms; it has no weight.
- A2.7 single-candidate (`a2_7_single/`, in a copy; disc 32,244, h = infinity, same defect): MWB1 every row NOT
  DIAGNOSTIC; LFL1 every row LEVEL.

## Information lines (Milky Way path audit DR4MWA, no rule changed)

- Chosen counterparts beyond 60 mas: 23 of 120,293 (median separation 0.047 mas; maximum 1,888 mas). |G difference|
  > 0.5 mag: 49. Rows with an exact-zero proper motion: 0. No-counterpart rate 0.01 % (ESA quotes 1.24 % of DR3
  sources without a probable match; our sample is bright).
- Not available without a further fetch: `astrometry_origin` / `astro_pipeline` of the rows (audit R2, R3).
- A2.6 per-bin counts are in the DR3 gate's bins over all 120,309 stars (SPM1's criteria disclose this).

## Correction carried beside every LFL1 label

The deposited sentence that inside 27 kpc the test "cannot come out for form B" is wrong: with the registered
functions FORM B PREFERRED is reachable at 1-2 % errors (DR4LFC1, origin dd7a2499f7). At the self-built curve's
registered errors the result reads LEVEL, as here.
