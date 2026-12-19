# RED TEAM — the SPARC SBeff slope claim

Lane `deepseek_push/AGENTS_2026_12_19_REDTEAM`, 2026-12-19. Information only; adopts nothing;
moves no gate word; footings never pooled. Scripts and outputs in this directory:
`rt1_rederive.py`, `rt2_break.py`, `rt3_consistency.py`, `rt4_memo_table.py`, `rt5_misc.py`,
`rt6_ml.py` (+ `.json`, `.out`). Nothing outside this directory was written or modified.

## Verdict

**The arithmetic is exact. There is no arithmetic error in the claim.** Every number in
`R1_robustness.md` reproduces to the last quoted digit from the pinned `data_v3` rows plus the
SPARC master, and every R2/R3/R4 number reproduces too (with one memo misquote and one
misattribution, §5). **138 of 140 explicit checks PASS**; the two non-PASSes are both real
findings, not harness noise: R3's "+0.013" median−outer offset, which is +0.0174 (§5 M1), and
`SBeff ≠ L/(2πReff²)` for NGC4010 (§5 M4).

**What does not survive is the word "robust"**, in three specific and quantifiable ways:

1. **The slope is a strong function of the assumed stellar M/L — the one ingredient that is a
   convention, not a measurement.** Globally: 0.218 (Υ_d=0.3), 0.131 (0.5), 0.093 (0.6), 0.053
   (0.7), 0.000 at Υ_d=0.853; d(slope)/dΥ_d = −0.380. With a *per-galaxy* empirical M/L
   following the WISE II M/L–SBeff relation that this lab itself measured
   (`P1D`, dlog M/L / dlog SBeff = +0.0843): **0.052 ± 0.035**, and **0.019 ± 0.041 on the Q==1
   subset**. At γ = 0.13 the slope is 0.002 ± 0.036. Using the **actual per-galaxy WISE II M/L**
   on the 101 galaxies that have one: **+0.1125 ± 0.0405 → +0.0037 ± 0.0540**. The claim's
   robustness list does not mention M/L at all.
2. **The relation is not linear, and the quoted slope is an average over a curved relation.**
   Low-SBeff half 0.453 ± 0.131, high-SBeff half 0.062 ± 0.083; quadratic c₂ = −0.090 ± 0.054
   (1.7σ). "No significant quadratic term" is true at 1.7σ but it is the wrong summary.
3. **The magnitude is carried by the tails of the dependent variable.** Trimming 5% off both
   ends of a0_eff (8 galaxies each) gives 0.059 ± 0.027 (z 2.2) versus 0.131; trimming the
   *regressor* leaves 0.11–0.14. That is the usual truncation-on-y attenuation rather than a
   refutation, but the honest statement is "positive and rank-significant", not "0.13 ± 0.035".

Everything else that was thrown at it survived (§3), including distance, inclination, quality,
radius, weighting, errors-in-variables, gas-only baryons and dropping the most sensitive
galaxies.

## 1. What the estimator actually is

The pinned row carries `yN` and `R`, and `R` was **defined** (QX8 loader → MMR1 `sparc()`) as

    R = (g_obs/g_bar) / ν(y),      ν(y) = (1+√(1+4/y))/2,   y = g_bar/a0.

So `R·ν(y)` is identically `g_obs/g_bar`, and the record's form-B inversion

    a0_eff/a0 = y·R·ν(y)·(R·ν(y) − 1)

**collapses exactly** to

    a0_eff/a0 = y·x·(x−1),        x ≡ g_obs/g_bar      (i.e. a0_eff = g_obs(g_obs/g_bar − 1))

— verified to 9.99e-16 on all 153 rows (`rt1` A4/A5). This is exactly the simple-μ
(μ = x/(1+x)) single-point inversion, not something form-B-specific: the ν factors in the
written formula are decorative. Two consequences:

* `a0_eff` is a function of the data *only* through `(g_bar, g_obs)`; it does not depend on the
  footing, and it depends on the baryonic model only through the assumed M/L. That is why the
  M/L sweep (§4) is the whole ball game.
* "alt footing (form-B) identical to canonical" (R1 memo line) is a **tautology**, not evidence:
  `yN_alt/yN_can = a0_can/a0_alt` to 7e-17 (that is exactly how the alt rows were built — MMR1
  C2 check), so `a0_eff` is the same number and the slope is identical by construction
  (`rt1` C1–C4). `R` *does* differ between footings (R_alt/R_can ∈ [0.9135, 0.9517]); `yN` and
  `R` differ, `a0_eff` does not.

Sanity of the estimator on the 153: `yN > 0`, `R > 0`, `x = g_obs/g_bar ∈ [1.480, 16.03]`
(median 4.27), `a0_eff/a0 ∈ [0.069, …]`, **positive for all 153** — no galaxy sits near the
x→1 singularity where log a0_eff → −∞. `rt1` A6.

## 2. Reproduction of the claim (`rt1`, `rt4`)

| quantity | claim | recomputed | |
|---|---|---|---|
| OLS slope | +0.1312 ± 0.0345 | **+0.1312462 ± 0.0345211** | PASS |
| OLS SE (HC3) | — | 0.0349596 | — |
| r (r²) | 0.296 (0.087) | **0.295571** (0.0873624) | PASS |
| p (t, 151 dof) | — | 2.079e-4 | — |
| Spearman ρ (p) | 0.294 (2.2e-4) | **0.294096** (2.2436e-4) | PASS |
| Kendall τ (p) | 0.203 (2.0e-4) | **0.202564** (2.0428e-4) | PASS |
| Theil–Sen (95% CI) | 0.1277 [0.0606, 0.1947] | **0.1276683** [0.0606051, 0.1947378] | PASS |
| bootstrap 95% (4000, seed 1) | [0.0598, 0.1961] | **[0.0598165, 0.1960952]** | PASS |
| permutation p (4000) | < 2.5e-4 | 0/4000 | PASS |
| leave-one-out range | [0.1197, 0.1398] | **[0.1196831, 0.1398346]** | PASS |
| 5% winsorized y | 0.107 ± 0.028 | **0.1069258 ± 0.0283128** | PASS |
| old a0-line estimator | 0.1220 ± 0.0326 | **0.1220331 ± 0.0326187** | PASS |
| joint + log Mb | +0.2302 ± 0.0571 / −0.0993 ± 0.0459 | **+0.2301586 ± 0.0570631 / −0.0993277 ± 0.0459392** | PASS |
| Q==1 (n 93) | 0.102 ± 0.040 | **0.1021622 ± 0.0397187** | PASS |
| exclude UMa (n 127) | 0.162 ± 0.039 | **0.1622214 ± 0.0388534** | PASS |
| T≥7 (n 79) | 0.364 ± 0.101 | **0.3642128 ± 0.1008125** | PASS |
| low / high SBeff half | 0.453 ± 0.131 / 0.062 ± 0.083 | **0.4529985 ± 0.1306733 / 0.0617345 ± 0.0834296** | PASS |

All 14 subsamples, both tail-drops and the LOO ordering (UGC07577 0.1197, CamB 0.1211,
UGC11914 0.1230, UGC09992 0.1242, max UGC02916 0.1398, ESO444-G084 0.1382) also reproduce
exactly (`rt4`, 73/74 checks). Max LOO deviation 0.0116, so "no single galaxy moves the slope
by more than 0.012" is correct.

Scale for reading the number: scatter of log10(a0_eff/a0) about the form-B value 0 is 0.339 dex
(16–84%: −0.312/+0.289); sd(log10 SBeff) = 0.764; the fitted trend is 0.131 × 0.764 = 0.100 dex
across 1σ of SBeff, i.e. ~30% of the scatter, r² 0.087.

## 3. Break attempts that FAILED (the result is not fragile in these directions)

| attack | result | verdict |
|---|---|---|
| trim 1 / 2 / 3 / 5% **on SBeff** (both tails) | 0.1225 / 0.1384 / 0.1232 / 0.1105 | survives |
| one-sided drop of lowest SBeff, 1/2/3/5% | 0.1249 / 0.1313 / 0.1253 / 0.1186 | survives |
| Cook's D | max 0.0888 (UGC07577); h_max 0.027 | no leverage point |
| drop the 5 largest Cook's D | 0.1145 ± 0.0310 | survives (−13%) |
| + log D covariate | 0.1456 ± 0.0366 (coef −0.0749 ± 0.0645) | survives, *larger* |
| distance-error log-bias (−σ_D²/2) vs SBeff | slope +0.0005; mean e_D/D 0.173 | negligible |
| fD==1 (Hubble flow, n 83) / fD==2 (TRGB, n 39) | 0.1643 / 0.1584 | both carry it |
| log a0_eff **+** log D (distance-scaling removed) | 0.3223 ± 0.0529 | not a 1/D artefact |
| + Inc | 0.1279 ± 0.0348 | survives |
| + Q | 0.1196 ± 0.0348 | survives |
| + T | 0.1077 ± 0.0661 | survives (loses power) |
| + log R_outer (radius of the estimator point) | 0.1709 ± 0.0444 (coef −0.112 ± 0.080) | survives, *larger* |
| + log D + log R_outer | 0.1686 ± 0.0450 | survives |
| + log Reff (master) | 0.1554 ± 0.0360 | survives |
| inverse-variance weights from the quoted Vobs errors | 0.1567 ± 0.0071 (with a noise floor: 0.1246 ± 0.0163) | survives, *larger* |
| Monte-Carlo errors-in-variables + log-bias (400 draws/galaxy, σ from `sig`) | mean bias −0.0033 dex; its slope on SBeff +0.0001 ± 0.0009; corrected slope **0.1311** | negligible |
| drop the 3/5/10 most estimator-sensitive (lowest-x) galaxies | 0.1370 / 0.1385 / 0.1544 | survives, *larger* |
| gas-only baryons (Vgas² only — no stellar photometry anywhere in a0_eff) | **0.5375 ± 0.0427** | survives, much larger |
| UMa alone (fD==4, n 26) | −0.0832 ± 0.0584 | reverses, as reported |

The gas-only row is the cleanest answer to "is this shared stellar photometry between the
regressor and the estimator?": it is not — with a purely gaseous g_bar the correlation is
stronger.

## 4. What DOES break / qualify it

### 4.1 The assumed stellar M/L (the dominant, undisclosed systematic) — `rt6`

The rows use Υ_disk = 0.5, Υ_bulge = 0.7 (QX8's UPS parameterisation, 1.4×UPS). This is a
convention. Sweeping it (rebuilding the estimator from rotmod at the same outermost point,
which reproduces the rows to 7.8e-16 at 0.5/0.7):

| Υ_d (Υ_b=1.4Υ_d) | 0.30 | 0.40 | 0.50 | 0.55 | 0.60 | 0.70 | 0.80 | 0.90 |
|---|---|---|---|---|---|---|---|---|
| slope | +0.2184 | +0.1719 | **+0.1312** | +0.1120 | +0.0929 | +0.0525 | +0.0266 | −0.0132 |

d(slope)/dΥ_d = −0.380; slope falls below the CL4 0.10-dex line at **Υ_d = 0.60** and crosses
zero at **Υ_d = 0.853**. Bulge-only sweep (Υ_d = 0.5): 0.1943 (Υ_b=0), 0.1598, 0.1312, 0.1051,
0.0788 (Υ_b=1.4). Both M/Ls matter at the same order as the error bar.

Physically motivated version: give each galaxy the empirical M/L of the WISE II M/L–SBeff
relation this lab measured in `P1D` (dlog M/L/dlog SBeff = +0.0843), i.e.
Υ_i = 0.5 (SBeff_i/median)^γ on both disk and bulge:

| γ | 0 | 0.01 | 0.02 | 0.03 | 0.05 | 0.065 | **0.084 (WISE II)** | 0.10 | 0.13 | 0.20 |
|---|---|---|---|---|---|---|---|---|---|---|
| all 153 | +0.1312 | +0.1223 | +0.1132 | +0.1040 | +0.0852 | +0.0707 | **+0.0517 ± 0.0352** | +0.0352 | +0.0023 | −0.0782 |
| Q==1 (93) | +0.1022 | — | — | — | — | — | **+0.0189 ± 0.0409** | +0.0014 | −0.0338 | −0.1134 |

d(slope)/dγ ≈ −0.96, zero at γ ≈ 0.135, smooth and linear in γ (checked at 0.01 steps). The
`P1D`-measured M/L tilt (γ = 0.0843) absorbs **60 %** of the slope and γ ≈ 0.135 zeroes it.

And with the **actual** WISE II per-galaxy M/L (M/L at W1 / median, median 0.600), on the 101
of the 153 that have a WISE II entry (`rt6` X5):

| sample | control (Υ≡0.5/0.7) | WISE II per-galaxy M/L |
|---|---|---|
| 101 WISE-matched | +0.1125 ± 0.0405 | **+0.0037 ± 0.0540** (n 99) |

So on the subset where an empirical M/L exists, the slope is **zero to within 0.05**. This is
the same direction `P1C`/`P1D` already reported (their matched-subset control 0.0565 → WISE
0.0255 at the fit level, with the same caveat that the matched subset is the bright half).
**The claim is therefore a statement about Υ≡0.5, not about a0 and surface brightness.**
Note that `P1` (rigidity) fixed Υ at exactly 0.5/0.7, so it inherits this dependence rather
than testing it.

### 4.2 Shape / non-linearity

Quadratic c₂ = −0.0898 ± 0.0535 (1.68σ) — R2's "no significant curvature" is literally right
but the relation is not a power law: low-SBeff half 0.4530 ± 0.1307, high-SBeff half
0.0617 ± 0.0834 (consistent with zero), tertiles +0.193 ± 0.230 / −0.084 ± 0.145 /
+0.221 ± 0.149. The single linear slope is an average over a relation that is steep at the
faint end and flat at the bright end. Any downstream use of "β_SBeff ≈ 0.13 dex/dex" should
carry that caveat.

### 4.3 Tail support in the dependent variable — `rt2`

| trim both tails of a0_eff | 1% (k=2) | 2% (k=3) | 3% (k=5) | 5% (k=8) |
|---|---|---|---|---|
| slope | +0.1171 ± 0.0308 | +0.1001 ± 0.0300 | +0.0916 ± 0.0278 | **+0.0593 ± 0.0266** |

This is truncation on y and therefore attenuates by construction, so it is not evidence
against the sign; but it does mean the *magnitude* 0.131 is supported by the extreme a0_eff
values, consistent with the winsorized 0.107 and the steep-low-SB-end shape above.

## 5. Consistency audit of R1/R2/R3/R4 — mismatches found

**M1 — R3 memo, one number off.** R3 says "Median vs outer: mean difference **+0.013**, SD 0.21,
corr 0.84". Recomputed: **+0.0174**, SD 0.2045, corr 0.8330 (`rt5` S1; `rt3` confirms the same
+0.0174). R4 quotes the same quantity correctly as "mean −0.017 dex", so this is a slip in R3,
not a definitional difference. Nothing downstream uses it.

**M2 — R1 memo, UMa slope misattributed.** R1's reading section says "UMa's own negative slope
(−0.040 ± 0.074) pulls the full-sample value down". The record-row UMa slope is
**−0.0832 ± 0.0584** (n 26). −0.040 ± 0.074 is the *P1 hierarchical* value (P1's own memo
correctly cites −0.083 ± 0.059 as "SB4's record-row UMa slope"). The conclusion (UMa pulls the
full-sample slope down; excluding UMa raises it to 0.162) is unaffected.

**M3 — provenance of the pinned rows.** The rows carry `yN = g_bar / 9.3603e-11`, i.e. the
5-significant-figure rounding of the canonical a0, not `9.360324825027975e-11`; likewise alt
uses `1.1312e-10`. Rebuilding from rotmod reproduces `yN` to 4.4e-16 with the rounded constant
and is off by 2.65e-6 with the canonical one. Constant multiplicative offset → **zero effect on
any slope**, but the row is not literally the canonical a0.

**M4 — master SBeff data note (NGC4010).** `SBeff` equals `L/(2π Reff²)` for 172/175 master
galaxies to <5%; NGC4010's `SBeff = 14.75` is **4.2× below** `L/(2π Reff²) = 62.25` (only 2
other galaxies deviate >5%: UGC03205 7.6%, UGC02953 5.7%). Substituting the identity value for
NGC4010 moves the slope 0.1312 → 0.1322 ± 0.0347. Immaterial, but the R2 attenuation argument
(error on SBeff ≈ e_L/L) assumes the identity, which fails for this one row.

**M5 — R2's "Sigma_b" proxy is not a surface-density proxy.** `Sigma_b = M_b(<r)/(π r²)` with
`M_b(<r) = g_bar r²/G` is algebraically `g_bar/(πG)`; verified to 2.7e-6 (the a0 rounding) and
`corr(log Sigma_b, log yN) = 1.000000`. So R2's "+0.0813 ± 0.0687, corr 0.53 with SBeff" is the
slope of log a0_eff on **log g_bar** — the estimator's own baryonic acceleration — not an
independent density measurement. It should not be counted as proxy evidence.

**M6 — R2's "Mb/(2πReff²)" proxy is 0.947-correlated with SBeff.** It is `SBeff × (M_b/L)`, so
"the alternative proxy agrees (+0.174)" mostly restates the same variable divided by a
mass-to-light ratio. Only **SBdisk** (corr 0.685) is a genuinely independent stellar proxy, and
it does agree (+0.1349 ± 0.0385). The gas null (−0.0973 ± 0.1982, n 149) is genuine but has no
power to detect anything below |0.4|.

**Verified as correct (no issue):** R3's n_gal 153, n_pts 2974/3168, median 0.1007 ± 0.0402,
mean 0.1256 ± 0.0420; R4's n 152, sR +0.2328 ± 0.0581 (SD 0.716, median 0.242, 59.2% positive,
sign p 0.0282), sSB −0.1011 ± 0.0299, sSBR −2.3979 ± 0.0918, corr(sR, logMb) −0.244 (p 0.0024),
corr(sR, T) +0.173 (p 0.033), rmed–SBeff corr 0.566, median-based slope 0.0820 ± 0.0387,
corrected 0.0042 ± 0.0475, outer−median vs sR r 0.563 (p 4.6e-14), sign split 0.056 ± 0.049
(n 62) / 0.096 ± 0.056 (n 90), subset sR values (+0.3055 low half, +0.1601 high, +0.1649 Q1,
+0.3458 T≥7, +0.0928 T≤3). **R4's CamB statement is right**: R3's 0.1007 (n≥2, CamB in) minus
R4's 0.0820 (n≥4, CamB out) = 0.0187, i.e. "CamB's leverage adds the 0.019" (`rt4`).

## 6. R4's "candidate confound" is itself fragile — and the radius story cuts the other way

R4 reports a within-galaxy radial gradient of log a0_eff (+0.2328 ± 0.0581 per dex R) and shows
that a common-radius correction removes the median-based SBeff slope (0.0820 → 0.0042). That
would be the strongest attack available on the claim. It does not hold up:

* The per-galaxy slope is computed only on points with **a0_eff > 0**, i.e. x = g_obs/g_bar > 1.
  That is a selection on the dependent variable, and it bites hardest at small radii (CamB has
  6 of 9 points removed). Splitting the 152: galaxies with **no** point removed (n 108) have
  mean sR **+0.1078 ± 0.0597**; galaxies with removed points (n 44, mean 16% of points dropped)
  have **+0.5396 ± 0.1268**. So roughly half of R4's "+0.233" is the sign cut, and the
  untruncated gradient (+0.108 ± 0.060) is only 1.8σ.
* On the 108 galaxies where the correction is uncontaminated, the median-based SBeff slope is
  +0.1339 ± 0.0532 and the **R4-style correction makes it larger, not smaller:
  +0.1745 ± 0.0613** (rmed–SBeff corr 0.508 there). So "the correction removes the whole slope"
  does not generalise to the subset where the correction is clean.
* Consistent at the row level: adding log R_outer as a covariate *raises* the slope
  (0.131 → 0.171 ± 0.044), coefficient on radius −0.112 ± 0.080. If the SBeff correlation were
  a radius effect, that coefficient would absorb it.

R4 was right to flag its own result as "a candidate confound, not a result"; the red team
finding is that the candidate does not survive its own selection bias. It should not be used to
discount the SBeff slope.

## 7. Issue list (every one found, with numbers)

| # | severity | issue |
|---|---|---|
| 1 | **material** | slope depends on the assumed M/L: 0.218→−0.013 over Υ_d 0.3→0.9, <0.10 at Υ_d=0.60, zero at 0.853; with the measured WISE II M/L–SBeff tilt (γ=0.084) 0.052 ± 0.035 (all) / 0.019 ± 0.041 (Q==1); with the actual WISE II per-galaxy M/L on the 101 matched galaxies 0.1125 ± 0.0405 → **0.0037 ± 0.0540**. Not in the claim's robustness list. |
| 2 | **material** | the relation is curved: low half 0.453 ± 0.131 vs high half 0.062 ± 0.083; c₂ = −0.090 ± 0.054 (1.7σ). A single slope mis-describes it. |
| 3 | moderate | magnitude is tail-supported in y: 5% two-sided trim → 0.059 ± 0.027; 1% → 0.117. (Truncation-on-y attenuation, so a caveat not a refutation.) |
| 4 | moderate | R4's radius confound is contaminated by the a0_eff>0 sign cut: sR 0.233 → 0.108 ± 0.060 on untruncated galaxies; on those the correction *raises* the slope 0.134 → 0.175 instead of killing it. |
| 5 | minor | "footing invariance" is a tautology (rows are exact 1/a0 rescalings; yN ratio = a0_can/a0_alt to 7e-17). |
| 6 | minor | the ν factors in the written estimator cancel identically; a0_eff/a0 = y·x·(x−1) to 1e-15. "form-B inversion" is the simple-μ inversion. |
| 7 | minor | R3 memo: median−outer mean = +0.0174, not +0.013 (R4 quotes it correctly). |
| 8 | minor | R1 memo attributes UMa's slope as −0.040 ± 0.074 (P1 hierarchical value); the record-row value is −0.083 ± 0.058. |
| 9 | minor | R2's Sigma_b proxy is exactly g_bar/(πG) (corr 1.000000 with yN) — not an independent density. |
| 10 | minor | R2's Mb/(2πReff²) proxy is SBeff × (M_b/L), corr 0.947 with SBeff — not independent; only SBdisk (0.685) is. |
| 11 | minor | rows built with a0 = 9.3603e-11 (2.65e-6 off canonical); constant offset, no effect on slopes. |
| 12 | minor | NGC4010's master SBeff is 4.2× below L/(2πReff²); fixing it moves the slope 0.1312 → 0.1322. |

**No arithmetic error was found.** Items 1–4 are statements about what the number means and how
far it generalises; items 5–12 are provenance/labelling/proxy-independence defects.

## 8. Tightest defensible bounds

* **Exact, reproducible (fixed Υ_d = 0.5, Υ_b = 0.7, outermost valid rotmod point, master
  SBeff, 153 rows):** slope **+0.13125 ± 0.03452** (HC3 0.03496), r = 0.2956, ρ = 0.2941
  (p 2.24e-4), τ = 0.2026, Theil–Sen 0.1277 [0.0606, 0.1947], bootstrap [0.0598, 0.1961],
  LOO [0.1197, 0.1398]. The sign is secure at ~3.8σ (OLS) / 3.6σ (rank).
* **Allowing the defensible conventions to vary:** 0.00–0.22.
  − per-galaxy summary: outer 0.131 / mean 0.126 / median 0.101 (0.082 excluding CamB);
  − M/L: 0.05 at Υ_d=0.70 and at γ=0.084; 0.004 with the WISE II per-galaxy M/L on the 101
    matched galaxies; 0 at Υ_d=0.85 or γ=0.135;
  − y-tail trimming: 0.06–0.12.
* **The strongest true statement**: *for the standard fixed SPARC 3.6-μm M/L convention
  (Υ_d ≈ 0.5, Υ_b ≈ 0.7), the form-B effective acceleration rises with effective surface brightness at
  between +0.05 and +0.22 dex/dex, with rank significance p ≈ 2e-4, and the relation is steeper
  at the faint end (≈0.45) than the bright end (≈0.06, consistent with zero).* The statement
  "a0_eff grows with SBeff" is **not** robust to letting the stellar M/L vary with SBeff: the
  measured M/L–SBeff relation absorbs 60% of it on the full sample, and the actual WISE II
  per-galaxy M/L drives it to +0.004 ± 0.054 on the 101 galaxies where it is measured.

## Reproduce

    cd deepseek_push/AGENTS_2026_12_19_REDTEAM
    python3 rt1_rederive.py        # 23/23 PASS  - estimator identity, headline numbers, footing, influence
    python3 rt2_break.py           # 11/11 PASS  - trims, covariates, weights, MC, gas-only, UMa, distance
    python3 rt3_consistency.py     # 16/16 PASS  - R2/R3/R4 recomputation, truncation test, Ud sweep
    python3 rt4_memo_table.py      # 73/74 PASS  - every number in R1's table; CamB add-back
    python3 rt5_misc.py            # 10/11 PASS  - R4's secondary numbers, Sigma_b identity, NGC4010
    python3 rt6_ml.py              #  5/5  PASS  - M/L sweeps and the WISE II per-galaxy M/L

The single rt4 non-PASS is the deliberate `SBeff == L/(2πReff²)` identity check (NGC4010, §5
M4). The single rt5 non-PASS is R3's +0.013 vs +0.0174 (§5 M1).
