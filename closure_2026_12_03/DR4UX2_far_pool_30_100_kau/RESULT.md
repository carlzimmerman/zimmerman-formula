# DR4UX2 result: the far pool (30-100 kAU) with the chance-alignment cut, shell V and 250 pc sample U

**POST HOC. Information only. No weight for any registered label in either direction.** The registered DR4 wide-binary labels
and DR4CS1's registered word stay UNDECIDED on both footings. Statistical errors only. kappa = 1/2 and 5.41 FITTED. Footings
never pooled. Rule 6 stays ADOPTED. Nothing is adopted. Nothing here says data confirm, support, rule out or close anything.
Criteria: `FROZEN_CRITERIA.md`, committed alone first (c437093498). Code and outputs: a8c5eaec3a. Departures: D-UX2-00 (a
timestamp only).

## The words

| footing | far-excess word | growth word |
|---|---|---|
| canonical | **NO WORD (twin TWM failed)**; the rule alone gives FAR EXCESS PRESENT | **NO WORD (twin TWV2 failed)**; the rule alone gives GROWTH LIKE A LAW |
| alt | **NO WORD (twin TWM failed)**; the rule alone gives FAR EXCESS PRESENT | **NO WORD (twin TWV2 failed)**; the rule alone gives GROWTH LIKE A LAW |

Two frozen twins failed, so both words are NO WORD on both footings and this lane reports measurements only:
- **TWV2** (0.30 km/s per axis on every pair, the case that broke DR4SX1's far rule) read GROWTH LIKE ADDED VELOCITY in 9 of 20
  (12 needed) and UNDECIDED in 11; it never read as a law (0 of 20). The repair removed the false "law" reading but the rule
  does not recognise this very large velocity often enough.
- **TWM** (a 5 sqrt(C_bb) raise of V's 40-50 kAU bin) was caught (N fit p < 0.01) in 11 of 20 (18 needed).
- Passed: TWL (law read as law 16/20 canonical, 18/20 alt, never as velocity), TWV1 (companion-size velocity read as
  velocity 18/20, never as law), TWN (Newton x 1.038: no growth word in 20/20), TWN0 (Newton: not FAR EXCESS PRESENT in 20/20,
  NO FAR EXCESS in 19/20).

**In plain words.** With the chance-alignment cut finished, the shell's excess beyond 30 kAU stays at about the level it has
at 2-30 kAU: +0.109 +- 0.026 far against +0.106 +- 0.007 mid. It does not grow further out. The 250 pc sample's far pool
(only 216 pairs) reads -0.026 +- 0.060, and the two samples differ by 2.05 sigma. Combined, the far excess is +0.088 +- 0.024
against a mid level of +0.084 +- 0.005. A flat excess with little or no extra growth past 30 kAU is the pattern closest to the
small "slight boost" shape (TP6): its fixed-size fit gives chi2 22.8 for 20 dof, with a fitted amplitude of 0.71 +- 0.28. The
declared shape at the registered gamma-hat, the bare law and the companion recipe each predict more far growth than is seen;
with A = 1 their joint fits give chi2 of 40, 66 and 69 on 20 dof. Between the two families, the best law member
(gamma 1.0525, about TP6's size) fits slightly better than the best added-velocity member (0.035 km/s on half the pairs):
Delta chi2 +4.7. That is the reading the rule would give, but the rule did not pass its twins, so no explanation is favoured
by a word. All growth templates are 0.2-0.4 of their predicted size, and the excess is spread across separations at roughly
one level. Before these numbers can be read as a gravity signal, they need more pairs past 30 kAU, the R-selection modelled in
the mocks, and a resolution of the RUWE dependence (below).

## Chance-alignment cut (V, 250-500 pc)

DR4UX1's route was used unchanged. DR4UX1's 14 checkpointed realisations were reused after realisations r00 and r13 were
recomputed and matched bit for bit (relative difference 0). The other 16 were computed here (91-556 s each, depending on
machine load). KR: 200 already-needed pairs recomputed, max relative difference 0, PASS. KC: the R-cut sample equals the
uncut sample restricted to R < 0.01.

| bin kAU | pairs without R cut | kept (R < 0.01) | removed | expected chance pairs among kept (sum R) |
|---|---|---|---|---|
| 0.3-2 (five bins) | 10,944 | 10,944 | 0 | 0.23 |
| 2-30 (seven bins; stage F's R) | 15,444 | 15,360 | 84 | 4.89 |
| 30-40 | 412 | **362** | 50 | **0.84** |
| 40-50 | 224 | **178** | 46 | **0.56** |
| 50-70 | 293 | **205** | 88 | **0.82** |
| 70-100 | 185 | **79** | 106 | **0.37** |
| far 30-100 | 1,114 | **824** | 290 | **2.59** |

Sample V is now 27,128 pairs (sha256 3e7c21a3c3bc8069...). The cut removed 12-57 % of the far pairs, rising with separation,
which is milder than at 250 pc (50-90 %).

## Far bins (Delta = r_b measured - mean of 64 conditioned Newton + noise + perspective skies)

| bin kAU | V n | V Delta | U n | U Delta | combined |
|---|---|---|---|---|---|
| 30-40 | 362 | +0.101 +- 0.037 | 114 | -0.016 +- 0.070 | +0.075 +- 0.033 |
| 40-50 | 178 | +0.058 +- 0.046 | 49 | +0.188 +- 0.198 | +0.065 +- 0.044 |
| 50-70 | 205 | +0.245 +- 0.066 | 40 | -0.182 +- 0.185 | +0.198 +- 0.062 |
| 70-100 | 79 | +0.083 +- 0.154 | 13 | -0.281 +- 0.286 | +0.001 +- 0.136 |
| **far pool** | 824 | **+0.109 +- 0.026** | 216 | **-0.026 +- 0.060** | **+0.088 +- 0.024** (chi2 4.22, p 0.04; z +2.05) |
| mid pool 2-30 | 15,360 | +0.106 +- 0.007 | 8,409 | +0.053 +- 0.009 | +0.084 +- 0.005 (z +4.78) |

The combined far pool sits 3.7 sigma above Newton. The bare law's far-pool excess at A = 1 is +0.145 (canonical) / +0.179
(alt) combined, 2.4 / 3.8 sigma above the measured value. Rule readings (not words): FAR EXCESS PRESENT on both footings; V
alone FAR EXCESS PRESENT; U alone UNDECIDED (canonical) / NO FAR EXCESS (alt). The single bin furthest from Newton is V's
50-70 kAU bin (+3.7 sigma). Second path (`ux2_check.py`, own vtilde in SI, own medians and bootstrap): V far pool +0.112 +-
0.028 against +0.109 +- 0.026, PASS.

**Perspective.** In the far bins the Newtonian r_b comes mostly from the perspective terms (measured systemic motion x
angular extent). V (Newton at 30-40 / 40-50 / 50-70 / 70-100 kAU): +0.052 / +0.092 / +0.129 / +0.247 with perspective,
+0.029 / +0.044 / +0.053 / +0.060 without. U: +0.109 / +0.210 / +0.226 / +0.457 with it, +0.018 / +0.025 / +0.026 / +0.011
without. Sensitivity to the radial velocities is small next to the errors. V moves by at most 0.007 when every pair's v_r is
drawn from the velocity model instead of the measured RV, and by at most 0.004 when the RVs get N(0, 5 km/s) added. U moves by
up to 0.057 (70-100 kAU, model RVs), against a bin error of 0.29. Mock-mean errors are 0.006-0.012 (V) and 0.009-0.031 (U).

## Template growth fits (2-100 kAU, free flat offset per sample; information)

| template | V: chi2 (A=1), A free | U: chi2 (A=1), A free | joint (20 dof at A=1): chi2, A free |
|---|---|---|---|
| Newton (offset only) | 15.8 (p 0.10) | 12.5 (p 0.26) | 28.3 (p 0.10) |
| TP6 canonical / alt | 11.9 / 13.9; 0.72 +- 0.33 / 0.57 +- 0.27 | 10.9 / 11.9; 0.69 +- 0.50 / 0.55 +- 0.40 | 22.8 (p 0.30) / 25.7 (p 0.17); **0.71 +- 0.28 / 0.56 +- 0.22** |
| THAT canonical / alt | 23.2 / 30.4; 0.38 +- 0.18 / 0.33 +- 0.15 | 16.5 / 19.6; 0.36 / 0.31 | 39.8 (p 0.005) / 50.0; 0.38 +- 0.15 / 0.32 +- 0.13 |
| bare law canonical / alt | 41.8 / 64.9; 0.30 +- 0.12 / 0.24 +- 0.10 | 23.7 / 34.8 | 65.6 / 99.7; 0.30 +- 0.10 / 0.25 +- 0.08 |
| COMP (companion recipe) | 41.1; 0.24 +- 0.14 | 28.3; 0.11 +- 0.22 | 69.4; 0.20 +- 0.12 |

Each template's far-minus-mid growth at A = 1 (V's data weights): TP6 +0.039 / +0.049, THAT +0.072 / +0.085, bare law +0.062 /
+0.076, COMP +0.140. Measured V: +0.004 +- 0.027. Families (joint, 2-100 kAU): best law gamma 1.0525 (chi2 22.1 / 19 dof),
best added velocity 0.035 km/s per axis on half the pairs (chi2 26.8 / 18 dof), Delta +4.7 (canonical) / +4.6 (alt). Each
sample alone gives UNDECIDED (Delta +2.4 V, +1.9 U).

## Information rows (V, far pool, no words)

| sub-sample | mid | far |
|---|---|---|
| RUWE cleanest third | +0.062 +- 0.010 | +0.119 +- 0.048 |
| RUWE top third | +0.227 +- 0.015 | +0.196 +- 0.051 |
| wider than 4 arcsec | +0.105 +- 0.007 | +0.105 +- 0.026 |
| no R cut (uncut sample's own skies) | +0.109 +- 0.007 | +0.132 +- 0.025 (1,114 pairs) |
| R < 0.1 | +0.107 +- 0.007 | +0.109 +- 0.023 (1,070) |
| R < 0.01 (same pairs as V, other skies) | +0.104 +- 0.007 | +0.098 +- 0.026 (824) |
| R < 0.001 | +0.103 +- 0.007 | +0.066 +- 0.052 (201) |

The far value falls as the R cut is tightened, but within the errors (+0.132 uncut, +0.098-0.109 at 0.01, +0.066 +- 0.052 at
0.001). Unlike the mid pool, the far pool of the RUWE cleanest third is not much below the full sample's.

## Caveats (all)

- Both words are NO WORD (twins TWV2 and TWM failed); the rule readings are printed only as information.
- TWM's failure means a single far bin raised by 5 sigma is caught only about half the time by the offset-only Newton fit on
  22 bins. The data covariance (bootstrap) is larger than the mock-sky scatter, so the test is diluted.
- The mocks do not model the R_chance selection. R's seventh feature depends on the relative motion near the 5 Msun bound, so
  the cut removes fast-moving pairs preferentially, and it removed 12-57 % of V's far pairs. The R-threshold rows show the far
  value moving by about 1 sigma between thresholds.
- The two samples' far pools differ by 2.05 sigma and their mid pools by 4.8 sigma. Combining them as one measurement assumes
  a shared far behaviour, while each sample keeps its own offset in the fits.
- Perspective dominates Newton in U's far bins (up to +0.46) and is smaller at 250-500 pc. It uses the measured RVs where present, and the RV rows show it is insensitive to them at the bins' precision.
- Families are two specific shapes (the declared shape over gamma, and Gaussian velocity on half or all pairs). The free flat
  offset stands for eccentricities, scale errors, blending and companions.
- Cuts 12 (NSS) and 15 (vtilde error) are not applied in either sample, and cut 13 is the extract fallback. 12,058 V stars
  without a parallax-pm correlation row use 0.
- U's numbers were recomputed with this lane's 400-resample bootstrap and four far bins. K1 (U's Newton means equal DR4SX1's)
  and K5 passed. Its far pool reads -0.026 +- 0.060 here against DR4SX1's -0.018 +- 0.058 on three bins.
- Statistical errors only. This lane is post hoc on results already seen (disclosure in the criteria, section 0).

## Files

`FROZEN_CRITERIA.md` (c437093498), `DEPARTURES.md`, `ux2_build.py/.out/.json`, `ux2_run.py`, `ux2_results.out/.json`,
`ux2_check.py/.out` (a8c5eaec3a), this file. The realisation checkpoints, catalogues (V sha256 3e7c21a3c3bc8069...; the uncut
catalogue beside it), bootstraps and skies are in `work/` (git-ignored). Compute: R route 57 min (4 workers, machine shared), run 185 s.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing. No registered label changes.
