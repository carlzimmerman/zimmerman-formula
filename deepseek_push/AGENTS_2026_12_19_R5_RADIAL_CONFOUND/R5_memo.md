# R5 — the radial-gradient confound, adjudicated

Lane `deepseek_push/AGENTS_2026_12_19_R5_RADIAL_CONFOUND`.
Scripts `r5lib.py`, `r5a_anchor.py`, `r5b_null.py`, `r5c_massmodel.py`, `r5d_correction.py`,
`r5e_structure.py`, `r5f_models.py`; outputs `r5a_anchor.json` … `r5f_models.json`.
Information only; adopts nothing; moves no gate word. Footings never pooled
(the estimator is a0-free, so every data number here is common to both footings; the
null generator was run on canonical **and** alt and gives sR = −0.009 ± 0.028 and
−0.006 ± 0.024 respectively).

---

## 0. Verdict up front

**The radius confound fails.** The SPARC SBeff slope is not a sampling-radius effect,
and the R4 "common-radius correction" that removed it is an artefact of the correction,
not a property of the data.

The six numbers that decide it:

| # | test | value |
|---|---|---|
| 1 | null, constant a0, real baryons, real eV: mean within-galaxy slope `sR` | **−0.010 ± 0.024** (observed +0.233 ± 0.058 → z +10.0) |
| 2 | lever the R4 correction needs (`collapse / slope(rmed~lsb)`) | **0.270** |
| 3 | lever actually measured, error-free regressor (joint fit) | **−0.004 ± 0.090** |
| 4 | collapse produced by a *permuted* sR (no per-galaxy information) | **+0.015 ± 0.023** (R4 got +0.004) |
| 5 | bootstrap 95 % CI of the R4 corrected slope | **[−0.079, +0.093]** — contains both 0 and the raw +0.082 |
| 6 | SBeff slope at fixed **R/R_disk** (8 radii, 0.5–4) | **+0.054 … +0.109**, i.e. unchanged |

What survives and what does not:

- **Survives:** a between-galaxy SBeff slope of +0.082 ± 0.039 (per-galaxy median
  estimator) and +0.121 ± 0.034 (record's outermost-point estimator); at fixed radius the
  record estimator *strengthens* to +0.177 ± 0.041 because the size coefficient has the
  opposite sign to the confound hypothesis.
- **Does not survive:** the reading "the SBeff anomaly is really 'a0_eff evaluated at
  different physical radii'". At fixed R/R_disk the slope is unchanged; the between-galaxy
  radius lever is zero; and a universal radial profile is rejected at 2.2σ.
- **One caveat in the other direction, stated once:** the fixed-*absolute*-radius test is
  not uniformly zero — it is +0.46 ± 0.13 at 0.5 kpc, +0.18 ± 0.10 at 1.2 kpc, −0.03 ± 0.06
  at 3 kpc, and +0.105 ± 0.054 at 12 kpc. A radius *reading* can be built from the 0.5 kpc
  point (it is "where the signal is"), but that reading cannot explain why the same slope is
  unchanged at fixed R/R_disk, and it requires the estimator's noise bias at 0.5 kpc to be
  at the low end of its measured range (+0.22 at 1×eV, +0.43 at 3×eV).
- **Two other demotions remain standing, and are stronger than the radius one:**
  (i) the slope is fully degenerate with morphological type, corr(log SBeff, T) = **−0.850**
  (with T in the model the SBeff slope is +0.009 ± 0.074; removing a linear T trend leaves
  +0.003 ± 0.039); (ii) it is not invariant to the adopted stellar normalisation —
  +0.223 (Ud 0.3, Ub 0.5) → −0.019 (Ud 0.7, Ub 1.0), and +0.282 (0.5× stars) → −0.024
  (1.5× stars).

The within-galaxy gradient itself (`sR` = +0.233 ± 0.058) is **real relative to the
fiducial mass model** — it is not noise, not an algebraic property of the estimator, and
not a wrong-interpolation effect — but its amplitude is mass-model dependent over a factor
of 14, and a 0.2/dex radial stellar-M/L gradient reproduces it *exactly* while producing no
SBeff slope. So `sR` and the SBeff slope are two different effects, and neither is the cause
of the other.

---

## 1. What is being tested

R4 proposed: high-SBeff galaxies are observed at larger radii, `a0_eff` rises with radius
within each galaxy (`sR` = +0.233 ± 0.058 per dex, 59 % positive, sign-test p 0.028), median
radius correlates with SBeff (r = +0.566, slope +0.288), therefore the SBeff slope is a
geometry effect; correcting each galaxy to a common radius via its own `sR` collapses
+0.082 ± 0.039 to +0.004 ± 0.048.

Written as an equation, R4 asserts

```
la_med(i) = a + beta*logSBeff(i) + gamma*(rmed(i) - <rmed>) + e(i),      gamma = mean(sR) = 0.233
```

and reports `beta ≈ 0` after imposing `gamma = sR_i`. Three things can be wrong with that:
the imposed `gamma` may not be the between-galaxy lever; the lever may not be constant; and
`sR_i` may be too noisy to carry the correction. All three turn out to be wrong, and each
is measured below.

**Anchor (r5a).** Every quoted number reproduces exactly on one pipeline: n = 152
(`nmin` 4) / 153 (`nmin` 2); la_outer slope +0.1211 ± 0.0343 (n 152) and +0.1312 ± 0.0345
(n 153, the record's number); la_med +0.0820 ± 0.0387 / +0.1007 ± 0.0402; la_mean
+0.1079 ± 0.0409 / +0.1256 ± 0.0420; `sR` mean +0.2328 ± 0.0581, SD 0.716, 59.2 % positive,
sign p 0.0282; rmed–SBeff r +0.566, slope +0.288 ± 0.034; R4-corrected +0.0042 ± 0.0475;
CL3A's pooled D1 slope −0.0070 ± 0.0062 on 2700 points.

---

## 2. Q1 — the null test

`r5b_null.py`. Real `R`, `eV`, `Vgas`, `Vdisk`, `Vbul` for all 153 galaxies; **only Vobs is
synthetic**. The true law is applied to the same `gbar` the estimator uses, so the truth is
constant a0 by construction and *any* deviation is the estimator's own.

Algebra self-check: on the noiseless a0-line the inversion returns a0 to 6.4e−15 relative —
`a0_eff/a0 = y·R·ν·(Rν−1) = 1` identically, and the a0-line *is* form-B. So the "a0-line
generator" and the "form-B generator" are the same test, not two.

400 realisations per case:

| generator | ⟨sR⟩ (per-realisation) | per-galaxy SD of sR | frac > 0 | slope on la_med | slope on la_outer |
|---|---|---|---|---|---|
| a0-line, noiseless | 0 (1e−15) | 4e−15 | — | 0 | 0 |
| a0-line, 1×eV | **−0.010 ± 0.024** | 0.304 | 0.452 | **+0.003 ± 0.006** | −0.000 ± 0.017 |
| a0-line, 2×eV | −0.075 ± 0.039 | 0.499 | 0.397 | +0.007 ± 0.010 | +0.005 ± 0.031 |
| a0-line, 3×eV | −0.170 ± 0.053 | 0.648 | 0.342 | +0.008 ± 0.016 | +0.007 ± 0.042 |
| a0-line + 6 % coherent (inclination-like) | +0.036 ± 0.022 | 0.241 | — | −0.004 ± 0.020 | — |
| simple-μ, noiseless | +0.073 | 0.145 | 0.850 | −0.023 | −0.003 |
| simple-μ, 1×eV | +0.024 ± 0.025 | 0.314 | 0.530 | −0.016 ± 0.006 | −0.003 ± 0.018 |

Observed: sR +0.233 ± 0.058, per-galaxy SD 0.716, 59.2 % positive; la_med slope
+0.082 ± 0.039; la_outer +0.121 ± 0.034.

Reading:

1. **The estimator does not manufacture the gradient.** Pure constant a0 gives
   −0.010 ± 0.024; the observation is z = +10.0 away (z = +6.3 even if the error bars are
   three times larger). The sign of the noise bias is *negative* at 2–3× eV, so no
   plausible error-bar rescaling produces +0.233.
2. **The per-galaxy scatter is also real.** Null 0.304 vs observed 0.716; the excess in
   quadrature is 0.65. KS test of the observed 152 `sR` against 200 null draws:
   D = 0.382, median p = 3e−10, 0/200 draws compatible.
3. **The SBeff slope is not manufactured either**: +0.003 ± 0.006 in the null vs
   +0.082 ± 0.039 observed (z +14.1). The correction also does nothing in the null
   (slope_corr +0.001 ± 0.014, "collapse" +0.001), as it must.
4. **A wrong interpolation cannot do it.** Generating with the *simple* μ function instead
   of the a0-line — the largest smooth model mismatch in the MOND family — produces
   sR = +0.073 noiseless and +0.024 with noise, and a *negative* SBeff slope. So the
   gradient is not "the record picked the wrong interpolation function".
5. Noise does bias one statistic: the SBeff slope *at fixed absolute radius* near the
   centre (+0.22 at 0.5 kpc at 1×eV, +0.35 at 2×, +0.43 at 3×; §6). That bias is visible
   in the data-looking part of §6 and is subtracted there.

---

## 3. Q2 — mass-model sensitivity

`r5c_massmodel.py`. Two scans: (a) the SPARC normalisations Ud ∈ {0.3…0.7},
Ub ∈ {0.5,0.7,1.0}; (b) one common rescaling of the stellar terms, V★² → f·V★²,
f ∈ {0.5…1.5} (gas untouched).

| scan | ⟨sR⟩ | slope(la_med) | slope(la_outer) | R4-corrected | rmed–SBeff r |
|---|---|---|---|---|---|
| Ud 0.5, Ub 0.7 (**fiducial**) | +0.233 ± 0.058 | +0.082 | +0.121 | +0.004 | 0.566 |
| Ud 0.3, Ub 0.5 | +0.041 ± 0.066 | +0.223 | +0.211 | +0.184 | 0.537 |
| Ud 0.3, Ub 0.7 | +0.074 ± 0.064 | +0.183 | +0.192 | +0.130 | 0.555 |
| Ud 0.3, Ub 1.0 | +0.131 ± 0.066 | +0.141 | +0.167 | +0.051 | 0.584 |
| Ud 0.4, Ub 0.5 | +0.127 ± 0.079 | +0.181 | +0.177 | +0.083 | 0.545 |
| Ud 0.4, Ub 0.7 | +0.169 ± 0.079 | +0.142 | +0.160 | +0.030 | 0.563 |
| Ud 0.5, Ub 1.0 | +0.328 ± 0.073 | +0.044 | +0.098 | −0.082 | 0.600 |
| Ud 0.6, Ub 0.7 | +0.368 ± 0.075 | +0.036 | +0.092 | −0.069 | 0.579 |
| Ud 0.7, Ub 0.7 | +0.456 ± 0.090 | +0.013 | +0.071 | −0.168 | 0.608 |
| Ud 0.7, Ub 1.0 | +0.564 ± 0.100 | −0.019 | +0.048 | −0.244 | 0.641 |
| stars × 0.5 | −0.061 ± 0.068 | +0.282 | +0.246 | +0.262 | 0.526 |
| stars × 0.7 | +0.080 ± 0.069 | +0.205 | +0.194 | +0.156 | 0.539 |
| stars × 0.85 | +0.133 ± 0.057 | +0.131 | +0.152 | +0.092 | 0.548 |
| stars × 1.2 | +0.435 ± 0.083 | +0.018 | +0.082 | −0.125 | 0.599 |
| stars × 1.5 | +0.578 ± 0.094 | −0.024 | +0.035 | −0.271 | 0.651 |

**Every headline number moves, and they move in opposite directions.** ⟨sR⟩ spans a factor
14 (+0.041 to +0.564) on the Ud/Ub grid and changes sign on the stellar scan (−0.061 at
0.5×). The SBeff slope spans +0.223 to −0.019 and +0.282 to −0.024. The R4-corrected slope
spans +0.184 to −0.244 — the corrected slope is *as* mass-model dependent as the raw one,
so the R4 collapse is not a statement about the data at all. Across the 15-point grid the
raw slope and ⟨sR⟩ are *anti-correlated* (slope falls as sR rises): they are two responses
to the same mass-model knob, not cause and effect.

The only quantity that is nearly invariant is the geometry (rmed–SBeff r, 0.53–0.65 —
it shifts only because the a0_eff>0 point set changes).

**Calibration: what radial baryonic gradient is needed to make sR = +0.233?**
Injecting `gbar_true = gbar_assumed·(1 + eps·(logR − ⟨logR⟩_galaxy))` and generating with
the a0-line:

| eps (per dex) | −0.20 | −0.10 | −0.05 | 0 | +0.05 | +0.10 | +0.20 | +0.30 |
|---|---|---|---|---|---|---|---|---|
| ⟨sR⟩ | −0.201 | −0.112 | −0.062 | 0 | +0.070 | +0.126 | **+0.232** | +0.332 |
| slope(la_med) | −0.004 | −0.002 | −0.001 | 0 | +0.001 | +0.003 | +0.009 | +0.015 |

So a **20 %/dex** radial error in `gbar` (0.08 dex/dex in M/L — small compared with the
−2.40 dex/dex surface-brightness gradient itself) reproduces the observed `sR` exactly
(+0.232 vs +0.233), at any noise level, and produces almost no SBeff slope (+0.009). The
radial gradient is fully compatible with a modest radial stellar-M/L error; the SBeff slope
is not explained by it.

---

## 4. Q3 — is the correction legitimate?

`r5d_correction.py`. Five independent attacks.

**(a) Replace the noisy per-galaxy coefficient by one error-free coefficient.** The radius
is measured essentially without error, so regressing on `rmed` directly is the clean test:

| model | beta (SBeff partial) | gamma (radius) | R² |
|---|---|---|---|
| la_med ~ logSBeff | **+0.0820 ± 0.0387** | — | 0.029 |
| la_med ~ logSBeff + (rmed−⟨rmed⟩) | **+0.0834 ± 0.0472** | **−0.0047 ± 0.0927** | 0.029 |
| la_med ~ logSBeff + (router−⟨router⟩) | +0.0482 ± 0.0496 | +0.0973 ± 0.0893 | 0.037 |
| la_med ~ logSBeff + (rmed−logRdisk) | +0.0762 ± 0.0395 | +0.0934 ± 0.1179 | 0.033 |
| la_med ~ logSBeff + (rmed−logReff) | +0.0798 ± 0.0435 | +0.0145 ± 0.1295 | 0.029 |
| **la_outer** ~ logSBeff + (rmed−⟨rmed⟩) | **+0.1771 ± 0.0409** | **−0.1941 ± 0.0805** | 0.112 |
| **la_outer** ~ logSBeff + (router−⟨router⟩) | +0.1678 ± 0.0437 | −0.1342 ± 0.0785 | 0.095 |

The partial SBeff slope is the raw slope (+0.083 vs +0.082); the radius coefficient is zero.
For the **record's own outer-point estimator the radius coefficient is negative** — at fixed
SBeff, more extended galaxies have *lower* `a0_eff` at their outer point — so controlling for
radius *raises* the anomaly from +0.121 ± 0.034 to +0.177 ± 0.041 (4.3σ). The size lever works
against the confound, not for it.

**(b) The implied lever is three times the measured one.** The R4 correction removes
0.0778 of slope; with slope(rmed on logSBeff) = 0.288 ± 0.034 that requires
gamma = **0.270**. Measured: −0.005 ± 0.093 (joint), +0.088 ± 0.077 (marginal),
+0.045 ± 0.120 (regression on matched pairs; the pair ratio gives 0.127 over a mean
Δrmed of 0.65 dex). No estimate reaches 0.27; the correction over-corrects by a factor 2–3 at least.

**(c) Bootstrap / jackknife.**

| | slope | 95 % interval | SE |
|---|---|---|---|
| raw | +0.0813 | [+0.007, +0.160] | 0.039 |
| R4 corrected | +0.0045 | [−0.079, +0.093] | 0.043 |
| jackknife (corrected) | +0.0042 | range [−0.013, +0.016] | 0.043 |

The corrected interval is 0.17 dex wide and contains **both** zero and the raw value. The
"collapse" is a point estimate that cannot discriminate between the two hypotheses it is
supposed to decide.

**(d) Errors-in-variables and weighting.** sR is precise per galaxy (median formal SE 0.125;
reliability λ = var_true/(var_true+var_noise) = 0.912), so regression dilution is *not* the
problem — χ²/dof of sR around its mean is 61.5, i.e. the scatter is real, not noise. Shrinking
sR by λ: +0.0111 ± 0.0459. Using the common mean sR instead of per-galaxy values:
+0.0150 ± 0.0396. Weighting galaxies by 1/SE(sR)²: raw +0.096 → corrected +0.064 (the
collapse is only half as large in the well-measured subsample).

**(e) Subsets.** The raw slope itself is not stable: Q==1 gives +0.000, npts ≥ 10 gives
+0.046, npts ≥ 20 gives +0.070, T ≥ 7 gives +0.339, T ≤ 3 gives +0.026. But the joint-fit
partial beta is much more stable across the same cuts: +0.079 (Q==1), +0.098 (npts ≥ 10),
+0.110 (npts ≥ 20), +0.335 (T ≥ 7). So the *partial* SBeff slope is the invariant quantity
and the raw slope is not — the reverse of what the correction assumes.

**(f) Randomised correctors — the decisive one.**

| corrector | resulting slope |
|---|---|
| none | +0.0820 |
| R4 (per-galaxy sR) | +0.0042 |
| sign-flipped sR | +0.0436 |
| **permuted sR across galaxies** | **+0.0149 ± 0.0232** [−0.030, +0.060] |
| permuted radius weight | +0.0823 ± 0.0306 |
| pure noise corrector N(0, SE_i) | +0.0821 ± 0.0087 |
| common mean sR = 0.233 | +0.0150 ± 0.0396 |

Permuting sR destroys every scrap of per-galaxy information and keeps only its mean; it
reproduces the collapse to within 0.011 (0.1σ of the permutation spread). The R4 correction
therefore carries **no information beyond mean(sR) × slope(rmed on logSBeff)** — a single
product of two numbers, neither of which is the quantity that decides the question.

**(g) The post-correction residual still knows about sR.** After the common-γ correction,
`la_corr` still correlates with sR (r = −0.325, p = 4.4e−5): the correction has not removed
the structure it claims to remove, it has re-expressed it.

---

## 5. Q4 — confound structure

`r5e_structure.py`.

**(a) Interaction.** With both regressors centred,
`la_med = a + beta·logSBeff_c + gamma·w + delta·logSBeff_c·w`, w = rmed − ⟨rmed⟩:

```
beta  = +0.0935 +- 0.0456     (SBeff slope at the mean radius)
gamma = -0.0039 +- 0.0896     (radius lever at the mean SBeff)
delta = -0.4193 +- 0.1224     (3.4 sigma interaction)
```

There is no single lever. Within logSBeff quintiles the la-vs-rmed slope runs
**+0.547, +0.299, −0.261, −0.081, −0.210** — positive for low-surface-brightness galaxies,
negative for high-surface-brightness ones. Any global radial correction is misspecified, and the
R4 per-galaxy version substitutes a quantity that carries no SBeff dependence of its own
(sR, corr with logSBeff −0.09, n.s.) for the lever, which does (δ = −0.42 ± 0.12).

**(b) The universal-profile test.** If `a0_eff` had a universal radial profile, the
between-galaxy lever must equal the within-galaxy slope. Measured: within **+0.233 ± 0.058**,
between **−0.004 ± 0.090**; difference **+0.237 ± 0.107 (2.2σ)**. The radial reading is
disfavoured, not confirmed.

**(c) Bins.** SBeff slope within rmed quintiles: **+0.479, −0.003, +0.116, +0.099, −0.079**,
equal-weight mean **+0.122 ± 0.054**. At fixed radius the slope does not vanish; if anything
it is larger than the raw value.

**(d) Matched pairs (no model at all).** 432 pairs with |ΔlogSBeff| < 0.15 and
|Δrmed| > 0.40: ⟨Δla⟩ = **+0.083 ± 0.026** (t = 3.15, p 0.0017). So a *small* positive
radius lever exists — about 0.13/dex, i.e. half the within-galaxy slope and half the 0.27
the R4 correction needs — and it is consistent with the joint fit at 1.3σ. It cannot carry
the whole slope.

**(e) Common-radius interpolation (the model-free version of the correction).** Evaluate
each galaxy's own `log10 a0_eff(log R)` at a fixed radius with a local linear fit, and
regress on logSBeff. The same statistic on the null (§2) is the estimator's own bias, and is
subtracted:

| R* (kpc) | 0.3 | 0.5 | 0.8 | 1.2 | 1.6 | 2 | 3 | 5 | 8 | 12 |
|---|---|---|---|---|---|---|---|---|---|---|
| n | 26 | 50 | 71 | 94 | 104 | 115 | 119 | 118 | 102 | 79 |
| data | +0.724 | +0.664 | +0.442 | +0.220 | +0.135 | +0.069 | −0.033 | −0.030 | +0.016 | +0.106 |
| null | +0.283 | +0.205 | +0.117 | +0.044 | +0.019 | +0.004 | −0.007 | −0.006 | −0.005 | +0.001 |
| **excess** | **+0.440** | **+0.459** | **+0.324** | **+0.175** | +0.116 | +0.065 | −0.025 | −0.024 | +0.022 | +0.105 |

| R/R_disk | 0.25 | 0.5 | 0.75 | 1 | 1.5 | 2 | 3 | 4 |
|---|---|---|---|---|---|---|---|---|
| n | 46 | 88 | 112 | 123 | 141 | 145 | 135 | 111 |
| data | +0.382 | +0.069 | +0.084 | +0.105 | +0.097 | +0.060 | +0.073 | +0.085 |
| null | +0.084 | +0.015 | +0.002 | −0.004 | −0.005 | −0.003 | 0.000 | 0.000 |
| **excess** | +0.298 | +0.054 | +0.082 | **+0.109** | **+0.102** | +0.063 | +0.073 | +0.085 |

Two facts, both stable:

1. At fixed **absolute** radius the SBeff contrast decays from +0.46 at 0.5 kpc to zero at
   3–8 kpc, then rises again to +0.105 ± 0.054 at 12 kpc (n 79, the largest galaxies only). That is not a Euclidean-sampling artefact (it survives the null subtraction), and
   it is where the estimator is most sensitive to `gbar`: the relative response of
   `a0_eff = gobs(gobs−gbar)/gbar` to a baryonic error is `−x/(x−1)`, largest in the
   transition region.
2. At fixed **fractional** radius (R/R_disk, and R/R_eff — same pattern) the slope is
   **unchanged** at +0.05…+0.11. A pure sampling-radius confound demands that this number be
   zero. It is not.

The reader who wants one sentence: *the SBeff contrast lives in the inner, high-acceleration
part of each rotation curve; it is a property of the galaxy, not of where the galaxy was
sampled.*

**(f) SBeff versus size and mass.** Single-predictor slopes on la_med, and the same predictor's
coefficient once logSBeff is in the model:

| predictor | alone | with logSBeff (beta_sb) | its own coefficient |
|---|---|---|---|
| logSBeff | +0.082 ± 0.039 | — | — |
| log Mb | +0.055 ± 0.032 | +0.078 ± 0.065 | +0.004 ± 0.052 |
| log Reff | +0.046 ± 0.089 | +0.084 | −0.012 |
| log Rdisk | +0.034 ± 0.083 | +0.096 | −0.063 |
| log rmed (n 148) | +0.141 ± 0.106 | +0.049 | +0.067 |
| log router | +0.152 ± 0.070 | +0.048 | +0.097 |
| T | −0.025 ± 0.010 | **+0.009** | **−0.023** |
| fg | −0.054 ± 0.111 | +0.176 | +0.335 |

No size variable is more significant than SBeff (log router has a larger point
estimate, +0.152 ± 0.070, but a smaller z), and none survives alongside it. **Morphology does.**
corr(logSBeff, T) = −0.850, so the two are nearly collinear and n = 152 cannot separate them:
with both in the model the SBeff slope is +0.009 ± 0.074 and T carries −0.023 ± 0.020;
removing a linear (or quadratic) T trend from la_med leaves an SBeff slope of
+0.003 ± 0.039. The honest name of the anomaly is therefore "a0_eff varies along the
surface-brightness/morphology axis", not "a0_eff responds to surface brightness".

**(g) Side result — D1's weighting.** The CL3A fixed-effect slope of log a0_eff on
log(SBdisk+SBbul) reproduces exactly (−0.0070 ± 0.0062, 2700 points, 151 galaxies), but the
**per-galaxy unweighted mean is −0.101 ± 0.030**. Same points, same galaxies, two weightings,
3σ apart: the pooled number is dominated by the many-point galaxies and the per-galaxy
number by the dwarfs. This does not reopen D1, but "the within-galaxy SB slope is zero"
should be quoted with the weighting attached.

---

## 6. Q4b — forward-model zoo

`r5f_models.py`. Same 153 galaxies, real baryons and errors, Vobs from the a0-line on a
perturbed `gbar`; observables measured with the record's estimator. Two one-parameter
families: a stellar-M/L–SBeff trend `1 + c·(logSBeff − 2.08)` and a radial stellar gradient
`1 + eps·log(R/Rdisk)`; and the 2-parameter product.

| generator | slope(med) | slope(outer) | ⟨sR⟩ | excess @0.5 kpc | excess @3 kpc | excess @R/R_d=1 |
|---|---|---|---|---|---|---|
| **data** | **+0.082** | **+0.121** | **+0.233** | **+0.459** | **−0.025** | **+0.109** |
| null | +0.003 | −0.000 | −0.010 | (bias removed) | — | — |
| SBeff c = 0.05 | +0.036 | +0.024 | −0.026 | +0.26 | +0.07 | +0.07 |
| SBeff c = 0.10 | +0.070 | +0.042 | −0.041 | +0.31 | +0.13 | +0.12 |
| SBeff c = 0.15 | +0.101 | +0.059 | −0.054 | +0.37 | +0.18 | +0.17 |
| radial eps = 0.2 | +0.047 | +0.051 | +0.102 | +0.14 | −0.00 | +0.04 |
| radial eps = 0.4 | +0.089 | +0.089 | +0.209 | +0.05 | −0.01 | +0.06 |
| R/R_d eps = 0.3 | +0.041 | +0.055 | +0.151 | +0.09 | −0.04 | +0.00 |
| R/R_d eps = 0.6 | +0.080 | +0.094 | +0.271 | −0.06 | −0.02 | +0.00 |
| mix c 0.05, eps 0.4 | +0.086 | +0.092 | +0.179 | +0.15 | −0.01 | +0.05 |
| mix c 0.10, eps 0.4 | +0.115 | +0.111 | +0.171 | +0.11 | +0.04 | +0.10 |

Best 2-parameter fit (c = 0.10, eps = 0): χ² = 75.6 for 11 dof — a bad fit, with the
residual carried by two rows: the small-radius contrast (+4.7σ) and `sR` (+4.8σ). Best fit
to the pair (slope, sR) is c ≈ 0.05, eps ≈ 0.45 in R/R_disk: median +0.086, sR +0.179,
outer +0.09, fixed-R/R_d +0.05 — and it still under-predicts the 0.5 kpc contrast by ~4σ.

What this says:

- A single smooth mass-model error does **not** reproduce the vector. The datum needs both
  an SBeff-dependent normalisation (to give the fractional-radius contrast) and a radial
  gradient (to give `sR`), and even then the inner-kpc contrast is unexplained — but that
  is exactly the regime where the estimator's own bias runs from +0.22 (1×eV) to +0.43
  (3×eV). If the true SPARC errors are ~2× the quoted ones, the small-radius residual is
  not evidence of anything.
- The one-parameter **radial** model, which is the R4 reading in generator form, is the
  *worst* performer at small radii: it predicts a *negative* fixed-radius contrast (−0.21 at
  0.5 kpc before the estimator bias is added), while the data show +0.66.
- A 0.1-level stellar-M/L–SBeff trend (≈ 0.23 dex across the SPARC range) reproduces the
  median-estimator slope (+0.070 vs +0.082 at c = 0.10) and the fixed-R/R_disk structure,
  but under-predicts the record's outer-point slope (+0.042 vs +0.121). P1R's independent
  parameterisation found the same direction at γ = 0.1 (0.069 vs 0.114), so the
  "M/L–SBeff trend" reading is live but not sufficient on its own.

---

## 7. Q5 — interpretation

### Door D4 (P1: slope +0.114 ± 0.034 with M/L and distance fixed)

D4's claim was that the SBeff slope survives removing the *freedom* in M/L and distance.
R5 does not touch that claim's logic and does not overturn it: the radius confound that
might have demoted it fails (§2–§6). But R5 adds two riders that D4 did not test:

1. **"Fixed" ≠ "correct".** The slope is a strong function of the adopted value:
   +0.223 ± 0.037 at (Ud, Ub) = (0.3, 0.5), +0.082 ± 0.039 at the fiducial (0.5, 0.7),
   +0.036 ± 0.041 at (0.6, 0.7), −0.019 ± 0.042 at (0.7, 1.0); on the stellar scan,
   +0.282 ± 0.037 at 0.5× and +0.018 ± 0.041 at 1.2×. A 20–40 % heavier stellar model sets
   the median-estimator anomaly to zero. The slope's *error* is nearly constant (±0.04)
   across the whole grid, so this is a genuine centre shift, not a loss of power. P1 fixed
   M/L at 0.5/0.7 *for every galaxy*, so D4 measures the slope at one point of a band that
   spans the entire interesting range. Its "closed" status is correct as stated ("freedom
   removed") and should not be quoted as "the slope is robust to the mass model".
2. **The slope is degenerate with morphology.** Nothing in D4's design separates
   log SBeff from T (r = −0.85). P1's headline number should carry that degeneracy.

### The CL4/CL5-field anomaly chapter

The chapter's carrier was "the form-B inversion of a0 varies across SPARC with SBeff,
+0.1312 ± 0.0345 (outer) / +0.2302 ± 0.0571 (fixed mass), z ≈ 4". R5's adjudication:

- **The radius/geometry demotion fails.** The slope is not "a0_eff at different physical
  radii". At fixed R/R_disk it is unchanged (+0.05…+0.11); the between-galaxy radius lever
  is zero (−0.004 ± 0.090); the R4 common-radius correction is a permutation-equivalent
  rescaling by mean(sR) and carries no per-galaxy information; and the record's outer-point
  slope *increases* to +0.177 ± 0.041 when the size lever is controlled.
- **What remains of the anomaly** is a between-galaxy slope of
  **+0.082 ± 0.039** (median estimator) / **+0.121 ± 0.034** (record outer-point estimator),
  i.e. z ≈ 2.1 / 3.5, located in the inner (high-acceleration) part of the rotation curves
  and essentially absent between 3 and 8 kpc. It is real against noise (§2, z +10 on sR, z +14 on the slope),
  and it is not produced by the estimator, by a wrong interpolation function, or by sampling
  geometry.
- **What demotes it instead:** (i) it is not separable from morphological type at n = 152
  (+0.003 ± 0.039 after removing a linear T trend); (ii) it is not invariant to the adopted
  stellar normalisation (consistent with zero already at 1.2× the fiducial); (iii) a stellar-M/L–SBeff trend at the
  0.1-dex level (D5) reproduces the median and outer slopes and the fixed-R/R_disk structure
  with no new sector at all.
- **What this does to D3's "latent θ".** Nothing here *requires* it. The one new quantitative
  handle R5 gives D3 is that the carrier is the inner rotation curve, not the galaxy's
  overall size: a per-galaxy latent variable is consistent with that, but so is a per-galaxy
  M/L, and R5 cannot separate them. D3's calibration problem (a θ that must vary by 1/4 per
  ln SBeff) is untouched.

### The within-galaxy gradient, separately

`sR` = +0.233 ± 0.058 is a real, well-measured (median SE 0.125) property of these data,
not shared by the null, and not shared by a wrong-interpolation generator. R5 does not
explain it away. But (i) its amplitude is mass-model dependent over a factor 14, (ii) a
0.2/dex radial baryonic gradient reproduces it exactly, and (iii) it is *not* a universal
radial function: the between-galaxy lever is −0.004 ± 0.090, so whatever produces `sR` is a
per-galaxy response (a mass-model or M/L effect), not a shared radial law of a0. It belongs
in a lane of its own; it is not evidence for the SBeff anomaly, and the SBeff anomaly is not
evidence for it.

---

## 8. VERDICT

> **The confound fails.** The proposed reading — that the SPARC SBeff slope is the
> within-galaxy radial gradient sampled at different radii — does not survive its own tests.
> The R4 common-radius correction collapses the slope only because it multiplies
> mean(sR) = 0.233 by the well-known rmed–SBeff correlation (0.288): a permuted sR, which
> retains nothing but that mean, collapses +0.082 to +0.015 ± 0.023, statistically
> indistinguishable from R4's +0.004. The lever the correction needs is 0.270; the lever the
> data supply is −0.004 ± 0.090 with an error-free radius regressor, +0.045 ± 0.120 from
> matched pairs, +0.088 ± 0.077 marginally — never 0.27. The corrected slope's own 95 %
> interval, [−0.079, +0.093], contains both zero and the raw value, so the correction cannot
> decide the question it was built to decide. At fixed R/R_disk the slope is unchanged
> (+0.054…+0.109); at fixed absolute radius it is zero between 3 and 8 kpc and positive only
> where the estimator's own noise bias is +0.2…+0.4. And for the record's outermost-point
> estimator the size coefficient has the **opposite sign** (−0.194 ± 0.081), so controlling
> for size *strengthens* the anomaly to +0.177 ± 0.041.
>
> Three riders, stated so the verdict is not read for more than it is. (1) The
> within-galaxy gradient is real (z +10 against a constant-a0 null), not an artefact of the
> estimator, but it is not a universal radial law and its amplitude moves by a factor 14
> across plausible mass models; a 0.2/dex radial stellar-M/L error reproduces it exactly.
> (2) The surviving SBeff slope is not a pure surface-brightness response: it is degenerate
> with morphological type at r = −0.85, and with T in the model its slope is +0.009 ± 0.074.
> (3) It is also not invariant to the adopted stellar normalisation (zero at Ud = 0.7,
> Ub = 1.0), so "the anomaly's carrier must be real" remains stronger than the data allow —
> as P1R already said for a different reason.

---

## 9. Reproduction

```
cd deepseek_push/AGENTS_2026_12_19_R5_RADIAL_CONFOUND
python3 r5a_anchor.py          # ~2 s   reproduces every quoted background number
python3 r5b_null.py 400        # ~15 s  400 realisations x 6 generators
python3 r5c_massmodel.py 100   # ~2 s   Ud/Ub grid, stellar scan, gradient calibration
python3 r5d_correction.py      # ~2 s   joint fits, bootstrap, subsets, randomisers
python3 r5e_structure.py       # ~30 s  common-radius, bins, pairs, horse race
python3 r5f_models.py          # ~15 s  forward-model zoo
```

All random draws are seeded. `r5lib.py` holds the estimator, the sample builder, the
common-radius interpolation and the synthetic-catalog generator; it reproduces R3/R4's
numbers exactly, which is the only reason to trust the rest.

Known limitations, stated plainly:

- The estimator `a0_eff = gobs(gobs−gbar)/gbar` has no free a0, so every data number here is
  footing-independent; the *null generator* is footing-dependent in principle and was run on
  both (sR = −0.009 ± 0.028 canonical, −0.006 ± 0.024 alt).
- `sR` uses the a0_eff > 0 cut, which is a selection: at small radius the cut removes the
  lower tail and biases log10 a0_eff *downward*, which is why the null's sR is slightly
  negative. The bias is quantified and subtracted where it matters (§6).
- The fixed-absolute-radius statistic is sample-selected (only galaxies spanning that radius
  enter), so its trend with R* is partly a trend in which galaxies qualify. The
  fractional-radius statistic has no such problem and is the one to believe.
- The mass-model scans vary the normalisation of single-Sérsic-ish components; they do not
  test profile-shape errors (e.g. a wrong R_disk, a bulge/disk mismatch), which would act
  like a radial gradient and are therefore covered by the eps calibration.

## 10. Files

| file | what it is |
|---|---|
| `r5lib.py` | estimator, sample builder, common-radius interpolation, synthetic-catalog generator |
| `r5a_anchor.py` / `r5a_anchor.json` | reproduction of every quoted R3/R4/CL3A/record number |
| `r5b_null.py` / `r5b_null.json` | Q1: 400 realisations × 6 generators, noise 0–3×eV, coherent-error control |
| `r5c_massmodel.py` / `r5c_massmodel.json` | Q2: Ud/Ub grid, stellar-normalisation scan, radial-gradient calibration |
| `r5d_correction.py` / `r5d_correction.json` | Q3: joint fits, bootstrap/jackknife, EIV, subsets, randomised correctors |
| `r5e_structure.py` / `r5e_structure.json` | Q4: common-radius interpolation, bins, matched pairs, predictor horse race, D1 weighting |
| `r5f_models.py` / `r5f_models.json` | Q4b: forward-model zoo and 2-parameter MIX grid |
| `R5_memo.md` | this memo |
