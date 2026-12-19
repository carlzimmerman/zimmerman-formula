# R8 — the carrier question: what does log a0_eff actually track?

Lane `deepseek_push/AGENTS_2026_12_19_R8_CARRIER`. Scripts `r8lib.py`, `r8a_table.py`,
`r8b_single.py`, `r8c_pairs.py`, `r8d_bins.py`, `r8e_ud.py`, `r8f_noise.py`, `r8g_fig.py`,
`r8h_summary.py` (+ `.json`, `r8_figure.png`). This lane wrote and modified nothing outside
this directory.

Information only; adopts nothing; moves no gate word; footings never pooled. The estimator
is a0-free (`a0_eff/a0 = y·R·ν·(Rν−1) ≡ y·x·(x−1)`, x = g_obs/g_bar), so **every data number
here is identical on both footings**; the null generator was run on canonical and alt
separately and gives the same slopes (SBeff +0.0029 ± 0.0060 vs +0.0030 ± 0.0058).

---

## 0. Verdict up front

**The best single carrier of log a0_eff is the surface-brightness/morphology axis, and
nothing in SPARC resolves which member of that axis is the carrier.**

Six numbers decide it:

| # | statement | value |
|---|---|---|
| 1 | record estimator, best single external predictor: log Σ_eff | **+0.1312 ± 0.0345** (z 3.80, R² 0.087, AIC weight 0.58, LOO-stable 151/153) |
| 2 | its two rivals are the same variable measured differently | log SB_disk +0.1349 ± 0.0385 (R² 0.075); T −0.0318 ± 0.0093 (R² 0.072); corr(T, logΣ_eff) = **−0.852**, corr(SB_disk, logΣ_eff) = +0.685 |
| 3 | the T slope is exactly the Σ_eff slope converted | b_Σeff·dΣ_eff/dT = **−0.0297** vs measured b_T = **−0.0318** (ratio 1.07 ± 0.31); the ratio b_T/b_Σeff = **−0.243** (sd 0.001 for s ≤ 1.4, −0.22 at s = 2.4) across the whole stellar-normalisation sweep |
| 4 | neither survives the other | joint: Σ_eff +0.1077 ± 0.0661 (z 1.63), T −0.0074 ± 0.0176 (z −0.42); on the median estimator +0.0313 ± 0.0767 / −0.0217 ± 0.0204 |
| 5 | on the median estimator **nothing** wins | log SB_disk 0.049, log R_outer 0.047, T 0.046, log Σ_eff 0.040, log M_HI 0.038, log M_b 0.035 — six models inside ΔAIC 2.2 — while the SPARC **quality flag Q** gives R² 0.098 (z −4.04) and beats all of them |
| 6 | the relation is not linear: it lives in the faint/late tail | T ≥ 10 (n 32) carries 44 % of the record Σ_eff slope and *all* of the median one; SBeff slope inside T ≤ 7 is +0.012 ± 0.045 |

What the data cannot decide:

- **Σ_eff vs T.** They are one axis (r = −0.85). The bootstrap picks the surface-brightness
  family (Σ_eff or SB_disk) 70 % of the time on the record estimator — Σ_eff alone 44 % — and
  T 64 % of the time on the median one — i.e. a coin flip that flips sign with the choice of
  a0_eff summary. The two summaries even give **opposite
  nesting verdicts** (§4): on the record estimator T adds nothing to Σ_eff (F 0.17, p 0.68);
  on the median estimator the type axis adds to Σ_eff at p = 0.0085 and Σ_eff adds nothing
  to type (p 0.28).
- **Surface density vs morphology as the *name* of the axis.** A monotone non-parametric
  fit in T reaches R² 0.134 (record) / 0.125 (median) against 0.087 / 0.040 for a linear
  Σ_eff term — but only ΔAIC ≈ 2 better once its blocks are counted, and its shape is a step,
  not a gradient. A linear Σ_eff, a monotone step in T, and a 5-bin type model are not
  separable at n = 153.
- **Physical vs data-systematic.** The axis is the same set of galaxies that carries the
  SPARC quality flag: 77 % of T = 10 galaxies are Q = 2, and Q adds −0.191 ± 0.066 to a
  type model on the median estimator. Q is *not* reproduced by the estimator's noise
  (§10), so it is a real property of those data — but whether it is a property of the
  galaxies or of the observations is not decidable here.
- **The amplitude**, because it is set by the stellar normalisation: the whole effect is
  zero at Υ_d = 0.86 (record) / 0.68 (median). Within the defensible range the amplitude is
  0.00–0.22 dex/dex. R8 reproduces REDTEAM's zero crossing to 0.01 (0.860 vs 0.853).
- **Whether it is a law at all.** The best *single* variable leaves 89 % (record) / 96 %
  (median) of the intrinsic scatter in log a0_eff untracked, and the best 3-variable model
  still leaves 80 % / 88 % of it untracked — it explains only 20 % / 12 % of the variance
  that is even attainable on these estimators (§10).

What survives and is new here:

- The carrier is **not mass, not size, not radius, not gas content**. At fixed stellar mass
  the Σ_eff coefficient *doubles* (+0.1312 → **+0.2302 ± 0.0571**, z 4.03) with a negative
  mass coefficient (−0.0993 ± 0.0459); the type coefficient likewise strengthens
  (−0.0318 → −0.0590 ± 0.0165, z −3.58). The carrier is surface brightness **at fixed mass**,
  not the mass–size axis (PC1 of eleven galaxy properties explains only 0.020 / 0.029).
- Both candidate carriers die at the **same** stellar normalisation, with a slope ratio that
  is constant to 0.6 % across the sweep. Two independent carriers would not do that.

---

## 1. What was built

One table, 153 galaxies (`nmin` 2, Ud 0.5, Ub 0.7), two estimators, twenty candidate
predictors (`r8a_table.py`, `r8a_table.json`):

* **record**: `la_rec = log10(y·R·ν·(Rν−1))` from the pinned row (`y = yN`, `R = row['R']`),
  i.e. the outermost valid rotmod point. Reproduces the rotmod-rebuilt outermost point to
  2.0e−6 dex.
* **median**: `la_med` = median over the a0_eff > 0 rotmod points of `log10(a0_eff/a0)`,
  2974 points. Reproduces +0.1007 ± 0.0402 (n 153) and +0.0820 ± 0.0387 (nmin 4) — R6's and
  R5's numbers exactly.

Anchors, all recomputed before anything else was believed:

| quantity | value |
|---|---|
| record: Σ_eff / T alone | +0.1312 ± 0.0345 / −0.0318 ± 0.0093 |
| median: Σ_eff / T alone | +0.1007 ± 0.0402 / −0.0288 ± 0.0106 |
| record: joint Σ_eff, T | +0.1077 ± 0.0661, −0.0074 ± 0.0176 |
| median: joint Σ_eff, T | +0.0313 ± 0.0767, −0.0217 ± 0.0204 |
| corr(T, log Σ_eff) | −0.8520 |
| corr(la_rec, la_med) | 0.840 |
| sd(la_rec) / sd(la_med) | 0.339 / 0.385 dex |

**Three predictors are aliases and are excluded from the race**, on principle rather than on
results: `log V_obs` (the estimator's own numerator: r = **0.799**), `log g_bar` (its
denominator: r = 0.096) and Σ_b (identically g_bar/πG, REDTEAM M5). It is worth stating how
much of the table is noise: *the strongest raw correlate of la_rec is its own input velocity*,
and among genuine external variables the ceiling is r ≈ 0.30.

Predictor groups: **PHYS** = T, log Σ_eff, log SB_disk, log M_b, log R_eff, log R_disk,
log V_flat, f_gas, log M_HI, log R_HI, log L_3.6, log M_HI/L, log R_eff/R_disk,
log R_outer, log R_med; **NUIS** = Q, Inc, log D; **ALIAS** = log V_obs, log g_bar.

---

## 2. The single-predictor race

`r8b_single.py`. Same n (153) and same y within an estimator, so AIC/BIC are comparable.
ΔAIC is measured from the best **physical** predictor.

### Record estimator (outermost point), sd 0.339 dex

| predictor | slope ± se | z | r | R² | ΔAIC | ΔBIC | AIC w |
|---|---|---|---|---|---|---|---|
| **log Σ_eff** | **+0.1312 ± 0.0345** | +3.80 | +0.296 | **0.087** | 0.00 | 0.00 | **0.583** |
| log SB_disk | +0.1349 ± 0.0385 | +3.50 | +0.274 | 0.075 | 2.06 | 2.06 | 0.209 |
| T | −0.0318 ± 0.0093 | −3.43 | −0.269 | 0.072 | 2.50 | 2.50 | 0.167 |
| log M_HI/L | −0.1166 ± 0.0426 | −2.73 | −0.217 | 0.047 | 6.59 | 6.59 | 0.022 |
| f_gas | −0.2385 ± 0.1005 | −2.37 | −0.190 | 0.036 | 8.39 | 8.39 | 0.009 |
| log L_3.6 | +0.0458 ± 0.0233 | +1.96 | +0.158 | 0.025 | 10.13 | 10.13 | 0.004 |
| log M_b | +0.0492 ± 0.0288 | +1.71 | +0.138 | 0.019 | 11.06 | 11.06 | 0.002 |
| log R_outer | +0.0812 ± 0.0643 | +1.26 | +0.102 | 0.010 | 12.38 | 12.38 | 0.001 |
| log R_eff | −0.0619 ± 0.0819 | −0.76 | −0.061 | 0.004 | 13.41 | 13.41 | 0.001 |
| log R_disk | −0.0144 ± 0.0760 | −0.19 | −0.015 | 0.000 | 13.95 | 13.95 | 0.001 |
| *Q (nuisance)* | −0.1351 ± 0.0553 | −2.44 | −0.195 | 0.038 | 8.05 | — | — |
| *log V_obs (alias)* | +1.3952 ± 0.0854 | +16.35 | +0.799 | 0.639 | — | — | — |
| *log V_flat (n 123)* | +0.3706 ± 0.1080 | +3.43 | +0.298 | 0.089 | — | — | — |

Rank stability (PHYS only): leave-one-out winner **Σ_eff 151/153**, T 1, SB_disk 1;
bootstrap (B = 2000) Σ_eff 872, SB_disk 536, T 429. So Σ_eff is the plurality winner but the
"surface-brightness family" as a whole (Σ_eff + SB_disk) wins 70 % of bootstrap draws against
type (21 %). ΔR²(Σ_eff − T) = +0.0118 [−0.044, +0.063], P(Σ_eff worse) = 0.31.

### Median estimator, sd 0.385 dex

| predictor | slope ± se | z | R² | ΔAIC |
|---|---|---|---|---|
| log SB_disk | +0.1235 ± 0.0443 | +2.79 | 0.049 | 0.00 |
| log R_outer | +0.1942 ± 0.0716 | +2.71 | 0.047 | 0.38 |
| T | −0.0288 ± 0.0106 | −2.70 | 0.046 | 0.45 |
| log Σ_eff | +0.1007 ± 0.0402 | +2.51 | 0.040 | 1.42 |
| log M_HI | +0.1028 ± 0.0423 | +2.43 | 0.038 | 1.79 |
| log M_b | +0.0761 ± 0.0324 | +2.35 | 0.035 | 2.18 |
| log L_3.6 | +0.0560 ± 0.0264 | +2.12 | 0.029 | 3.18 |
| log R_med | +0.1263 ± 0.0799 | +1.58 | 0.016 | 5.16 |
| *Q (nuisance)* | −0.2456 ± 0.0607 | **−4.04** | **0.098** | **−8.06** |
| *log V_obs (alias)* | +1.2390 ± 0.1257 | +9.86 | 0.392 | — |

LOO winner: SB_disk 135/153, R_outer 12, T 6. Bootstrap: SB_disk 613, R_outer 507, T 396,
M_HI 232, Σ_eff 142. ΔR²(Σ_eff − T) = −0.0074 [−0.048, +0.028], P(Σ_eff worse) = 0.64.

**Reading.** The record estimator has a best carrier; the median estimator has a six-way tie
in which the leading variable is a *different* member of the same family (SB_disk, the disk
central surface brightness — the only stellar proxy REDTEAM M6 accepted as independent), and
in which the data-quality flag outranks every physical variable.

---

## 3. AIC/BIC model set

`r8c_pairs.py`; n = 153, Gaussian AIC/BIC.

| model (k) | R² | ΔAIC | ΔBIC |
|---|---|---|---|
| **la_rec**: Σ_eff + M_b + Q (4) | **0.159** | **0.00** | **0.00** |
| Σ_eff + M_b (3) | 0.115 | +5.78 | +2.75 |
| Σ_eff + Q (3) | 0.108 | +6.92 | +3.89 |
| Σ_eff + Σ_eff² (3) | 0.104 | +7.63 | +4.60 |
| **log Σ_eff alone (2)** | 0.087 | +8.47 | +2.41 |
| Σ_eff + T + Q (4) | 0.108 | +8.92 | +8.92 |
| Σ_eff + T (3) | 0.088 | +10.29 | +7.26 |
| **T alone (2)** | 0.072 | +10.98 | +4.92 |
| cat T, 5 bins (5) | 0.099 | +12.50 | +15.53 |
| null (1) | — | +20.46 | +11.37 |
| **la_med**: Σ_eff + Q (3) | **0.119** | **0.00** | +1.34 |
| T + Q (3) | 0.117 | +0.39 | +1.73 |
| **Q alone (2)** | 0.098 | +1.69 | **0.00** |
| cat T, 5 bins (5) | 0.117 | +4.30 | +11.71 |
| log SB_disk (2) | 0.049 | +9.74 | +8.06 |
| **log Σ_eff alone (2)** | 0.040 | +11.17 | +9.48 |
| null (1) | — | +15.41 | +10.69 |

Two things to note.

1. **The mass control is the single largest improvement on the record estimator.** Σ_eff + M_b
   takes the Σ_eff coefficient from +0.1312 ± 0.0345 to +0.2302 ± 0.0571, with M_b at
   −0.0993 ± 0.0459. The carrier is not mass; it is surface brightness *relative to mass*.
   (Identical to REDTEAM's independent joint fit, to 4 digits.)
2. **On the median estimator the best BIC model is Q alone.** No physical variable survives
   the quality flag.

---

## 4. Pairs, collinearity, nested tests

VIF for the Σ_eff/T pair is **3.6** — collinear but not degenerate; for M_b/L_3.6 it is 34,
which is why M_b and L_3.6 cannot be separated.

Selected pairs (joint coefficients, both z):

| pair | la_rec | la_med |
|---|---|---|
| Σ_eff + T | +0.1077 (1.63) / −0.0074 (−0.42) | +0.0313 (0.41) / −0.0217 (−1.06) |
| Σ_eff + M_b | **+0.2302 (4.03)** / −0.0993 (−2.16) | +0.0697 (1.04) / +0.0311 (0.57) |
| Σ_eff + M_HI | +0.1889 (4.28) / −0.0957 (−2.06) | +0.0647 (1.25) / +0.0597 (1.09) |
| T + M_b | **−0.0590 (−3.58)** / −0.0993 (−1.99) | −0.0254 (−1.32) / +0.0122 (0.21) |
| T + M_HI | −0.0498 (−3.97) / −0.1042 (−2.10) | −0.0206 (−1.41) / +0.0472 (0.82) |
| SB_disk + T | +0.0842 (1.65) / −0.0184 (−1.51) | +0.0786 (1.33) / −0.0163 (−1.16) |
| Σ_eff + V_flat (n 123) | +0.0090 (0.15) / +0.3475 (1.82) | −0.1118 (−1.69) / +0.5481 (2.65) |

Nested F-tests (record → larger model):

| test | F | p |
|---|---|---|
| Σ_eff → Σ_eff + T | 0.17 | 0.68 |
| T → T + Σ_eff | 2.65 | 0.105 |
| Σ_eff → Σ_eff + cat T(5) | 1.31 | 0.27 |
| cat T(5) → cat T(5) + Σ_eff | 3.28 | 0.072 |
| Σ_eff → Σ_eff + Q | 3.52 | 0.063 |
| Σ_eff + M_b → + Q | 7.77 | 0.006 |

Nested F-tests (median):

| test | F | p |
|---|---|---|
| Σ_eff → Σ_eff + T | 1.13 | 0.29 |
| T → T + Σ_eff | 0.17 | 0.68 |
| **Σ_eff → Σ_eff + cat T(5)** | **3.55** | **0.0085** |
| cat T(5) → cat T(5) + Σ_eff | 1.20 | 0.28 |
| **Σ_eff → Σ_eff + Q** | **13.48** | **0.0003** |
| cat T(5) → cat T(5) + Q | 8.43 | 0.0043 |

**This is the sharpest statement of indecision in the lane.** Each summary of the same 153
rotation curves contains the other variable and rejects the other's addition — in opposite
directions. Σ_eff ⊃ T on the record estimator; type ⊃ Σ_eff on the median estimator. Neither
nesting is decisive (p 0.07–0.28 for the loser), and the disagreement is created entirely by
*how a0_eff is summarised*, not by the data.

(The Williams test for dependent correlations is in `r8b_single.json` — t = +3.76 (record),
+2.70 (median) — but it tests *signed* equality of two correlations with opposite signs, which
is guaranteed by the −0.85 collinearity. It is **not** evidence about carrier ranking; the
bootstrap ΔR² above is.)

---

## 5. Is the T reading monotone, and is it the required size?

`r8d_bins.py`. Means per integer T (± se):

| T | n | la_rec | la_med | ⟨log Σ_eff⟩ | ⟨log M_b⟩ | Q=2 |
|---|---|---|---|---|---|---|
| 0 | 3 | +0.308 ± 0.132 | +0.354 ± 0.156 | 3.06 | 10.82 | 0.33 |
| 1 | 3 | +0.023 ± 0.061 | −0.144 ± 0.103 | 3.11 | 10.60 | 0.33 |
| 2 | 9 | +0.249 ± 0.117 | +0.215 ± 0.070 | 3.23 | 10.88 | 0.56 |
| 3 | 12 | −0.005 ± 0.074 | −0.001 ± 0.095 | 2.91 | 10.91 | 0.25 |
| 4 | 17 | +0.005 ± 0.063 | −0.030 ± 0.070 | 2.75 | 10.78 | 0.18 |
| 5 | 14 | +0.032 ± 0.077 | +0.024 ± 0.073 | 2.62 | 10.42 | 0.29 |
| 6 | 16 | +0.017 ± 0.053 | +0.088 ± 0.067 | 2.18 | 10.10 | 0.19 |
| 7 | 16 | +0.076 ± 0.047 | +0.174 ± 0.056 | 1.72 | 9.51 | 0.25 |
| 8 | 10 | −0.108 ± 0.136 | −0.075 ± 0.155 | 1.55 | 9.46 | 0.40 |
| 9 | 21 | −0.069 ± 0.062 | +0.050 ± 0.064 | 1.45 | 9.40 | 0.33 |
| 10 | 30 | −0.245 ± 0.071 | −0.302 ± 0.093 | 1.29 | 8.62 | **0.77** |
| 11 | 2 | +0.862 ± 0.337 | +0.660 ± 0.064 | 2.16 | 8.43 | 1.00 |

**Not monotone.** T = 3–7 is flat (+0.005 to +0.076), T = 8–10 falls to −0.245, T = 11 (two
galaxies) jumps to +0.86, and the early bins are high but not ordered (T = 0 +0.31, T = 1
+0.02, T = 2 +0.25). The pattern is a *step* between the early (T ≤ 7) and late (T ≥ 8)
halves with structure inside the late half, not a gradient.

**But it is monotone enough that a monotone fit wins.** Pool-adjacent-violators (non-increasing)
gives 5 blocks, R² **0.1335**, AIC −341.6 (record) and 6 blocks, R² **0.1251**, AIC −299.6
(median), against 0.0723/−337.2 and 0.0461/−294.4 for the linear T term. The isotonic AIC is
optimistic (block boundaries are chosen from the data), so the honest reading is: a monotone
step in type explains roughly what a linear Σ_eff term explains, and a little more.

**Of the required size — yes, identically so.** The two carriers deliver the same amplitude:

| carrier | dex over the observed range (record) | dex per 1 sd | dex over range (median) |
|---|---|---|---|
| log Σ_eff | +0.355 | +0.100 | +0.272 |
| T | −0.349 | −0.091 | −0.316 |
| log SB_disk | +0.412 | +0.093 | +0.377 |
| log M_b | +0.184 | +0.047 | +0.285 |

and the conversion is exact: dΣ_eff/dT = −0.227, so b_T should be −0.0297 if T is a relabelling
of Σ_eff; measured −0.0318 ± 0.0093.

---

## 6. Within/between: one axis, not two effects

`r8d_bins.py`. Group means removed, pooled slope within groups:

| estimator | Σ_eff raw | Σ_eff within type | T raw | T within Σ_eff quintile |
|---|---|---|---|---|
| record | +0.1312 ± 0.0345 | **+0.0453 ± 0.0704** | −0.0318 ± 0.0093 | **−0.0172 ± 0.0166** |
| median | +0.1007 ± 0.0402 | **+0.0052 ± 0.0810** | −0.0288 ± 0.0106 | **−0.0326 ± 0.0193** |

Once the type mean is removed, Σ_eff has no slope left (record z 0.6, median z 0.06). Once the
Σ_eff quintile mean is removed, T keeps about half its slope on the median estimator
(z −1.69) and half on the record one (z −1.04). So: **the record estimator's carrier is
entirely a between-type/between-Σ_eff contrast; the median estimator's type term retains a
marginal within-Σ_eff component.** There is no second, independent variable.

The one-axis test that does not depend on either variable: the ratio of the two slopes is
constant across a factor-4 change in the stellar normalisation,

    b_T / b_Σeff = −0.243, sd 0.001  (record, s ≤ 1.4)   vs   dΣ_eff/dT = −0.227

i.e. the two coefficients move together to within 0.6 % while both change sign (§9). A
genuinely independent carrier would not maintain a fixed ratio through a change of the
baryonic model.

---

## 7. Where the signal lives: the faint/late tail

| subset | n | Σ_eff slope (record) | Σ_eff slope (median) | T slope (record) |
|---|---|---|---|---|
| all | 153 | +0.1312 ± 0.0345 | +0.1007 ± 0.0402 | −0.0318 ± 0.0093 |
| T ≤ 9 | 121 | +0.0730 ± 0.0357 | **−0.0117 ± 0.0386** | −0.0263 ± 0.0102 |
| T ≥ 10 | 32 | **+0.4543 ± 0.1849** | **+0.4745 ± 0.2193** | — (T spans 10–11) |
| T ≤ 7 | 90 | +0.0122 ± 0.0451 | −0.0763 ± 0.0481 | −0.0190 ± 0.0142 |
| T ≥ 8 | 63 | +0.3808 ± 0.1275 | +0.3821 ± 0.1528 | +0.0074 ± 0.0660 |
| T = 10 | 30 | +0.2564 ± 0.1946 | +0.2921 ± 0.2584 | — |
| Σ_eff above its lowest quintile | 122 | +0.0827 ± 0.0426 | +0.0225 ± 0.0447 | −0.0168 ± 0.0101 |

- T ≥ 10 is 21 % of the sample and carries **44 %** of the record Σ_eff slope and **112 %** of
  the median one (the T ≤ 9 slope is −0.012 ± 0.039, i.e. zero).
- The quintile curve is a step, not a gradient: la_rec by Σ_eff quintile is
  **−0.208, −0.087, +0.085, −0.001, +0.112** (±0.05–0.07); la_med is
  −0.203, +0.008, +0.079, +0.018, +0.070. Only the bottom quintile is anomalous.
- It is not *purely* a step: within the tail itself the Σ_eff slope is +0.45 ± 0.18 (record),
  steeper than the full-sample value. Within T ≤ 7 there is nothing (+0.012 ± 0.045).

This reproduces REDTEAM's shape finding independently (low-Σ_eff half
0.453 ± 0.131, high half 0.062 ± 0.083; quadratic c₂ = −0.090 ± 0.054): the single linear
slope is an average over a relation that exists only at the faint end. Any downstream use of
"β ≈ 0.13 dex/dex" should say so.

---

## 8. The quality flag: a second axis in the median estimator

`Q` is the SPARC quality flag (1 = best). 93 galaxies are Q = 1, 60 are Q = 2; Q = 2
galaxies are later-type (⟨T⟩ 7.4 vs 5.9) and fainter (⟨log Σ_eff⟩ 1.91 vs 2.18), and 77 % of
T = 10 are Q = 2.

| | Q = 1 (n 93) | Q = 2 (n 60) | slope on Q |
|---|---|---|---|
| la_rec | +0.034 ± 0.029 | −0.101 ± 0.052 | −0.135 ± 0.055 (z −2.44) |
| la_med | +0.090 ± 0.030 | −0.155 ± 0.059 | **−0.246 ± 0.061 (z −4.04)** |

Slopes within the quality halves:

| estimator | Q = 1: Σ_eff | Q = 1: T | Q = 2: Σ_eff | Q = 2: T |
|---|---|---|---|---|
| record | +0.1022 ± 0.0397 (2.6σ) | −0.0334 ± 0.0110 (−3.0σ) | +0.1412 ± 0.0627 (2.3σ) | −0.0215 ± 0.0168 (−1.3σ) |
| median | **+0.0003 ± 0.0425 (0.0σ)** | **−0.0096 ± 0.0119 (−0.8σ)** | +0.1676 ± 0.0716 (2.3σ) | −0.0296 ± 0.0191 (−1.6σ) |

So on the highest-quality half the **median estimator has no carrier at all**, and on the
record estimator both carriers survive at 2.6–3.0σ.

Crucially, Q is **not** an estimator-noise artefact: the a0-line null with the real eV gives a
Q slope of −0.005 ± 0.027 (record) and −0.003 ± 0.010 (median) against observed −0.135 and
−0.246 (§10). Q also survives the full type axis on the median estimator
(cat T + Q: coefficient −0.191 ± 0.066, F 8.43, p 0.0043) and is present within T ≤ 9
(−0.172 ± 0.059, z −2.93). It is a real, separate, ~0.2 dex dependence of la_med on data
quality — larger than the entire Σ_eff effect (0.27 dex over the full range).

R8 does not claim Q is "the carrier". Q is a flag, not a physical variable, and it cannot be
separated from "being a faint late-type galaxy with a hard rotation curve". It is the reason
the median-estimator ranking cannot be trusted to name a physical carrier.

---

## 9. Stellar-normalisation sensitivity of the winner

`r8e_ud.py`. Both estimators rebuilt at every rotmod point for each (Ud, Ub). Common scale
s: Ud = 0.5 s, Ub = 0.7 s. Fixed galaxy set (136 galaxies present at every scale) so the
comparison is not contaminated by the a0_eff > 0 cut removing galaxies at high Ud:

| s | Ud | Σ_eff (record) | T (record) | Σ_eff (median) | T (median) |
|---|---|---|---|---|---|
| 0.6 | 0.30 | +0.202 ± 0.035 | −0.049 ± 0.009 | +0.217 ± 0.035 | −0.057 ± 0.009 |
| 0.8 | 0.40 | +0.162 ± 0.034 | −0.039 ± 0.009 | +0.146 ± 0.036 | −0.040 ± 0.009 |
| 1.0 | **0.50** | **+0.129 ± 0.035** | **−0.031 ± 0.009** | **+0.093 ± 0.036** | **−0.027 ± 0.009** |
| 1.2 | 0.60 | +0.101 ± 0.035 | −0.024 ± 0.009 | +0.042 ± 0.037 | −0.015 ± 0.010 |
| 1.4 | 0.70 | +0.075 ± 0.036 | −0.018 ± 0.009 | +0.010 ± 0.038 | −0.007 ± 0.010 |
| 1.6 | 0.80 | +0.050 ± 0.036 | −0.012 ± 0.010 | −0.019 ± 0.039 | +0.001 ± 0.010 |
| 1.8 | 0.90 | +0.027 ± 0.037 | −0.006 ± 0.010 | −0.050 ± 0.039 | +0.009 ± 0.010 |
| 2.0 | 1.00 | +0.004 ± 0.039 | −0.001 ± 0.010 | −0.069 ± 0.041 | +0.013 ± 0.011 |
| 2.4 | 1.20 | −0.044 ± 0.042 | +0.010 ± 0.011 | −0.123 ± 0.043 | +0.030 ± 0.011 |

- Over the requested **Ud 0.5 → 1.2** range the record Σ_eff slope runs **+0.131 → −0.044**
  and the type slope **−0.032 → +0.010**: the anomaly is entirely erased, monotonically and
  smoothly, while its error bar grows by only 20 % (±0.035 → ±0.042). This is a centre shift,
  not a loss of power.
- Zero crossings: **Ud = 0.86 (record, both carriers)**, 0.67 (median Σ_eff), 0.72 (median T),
  on the full-sample sweep. REDTEAM's 0.853 is reproduced to 0.01.
- The two carriers cross zero **together**: Σ_eff at 0.860, T at 0.855. Together with the
  constant coefficient ratio of §6 this is the strongest single piece of evidence that there
  is one carrier, not two.
- Error bars on the record slopes are almost unchanged across the sweep (±0.035 → ±0.042),
  which is why the M/L dependence is a genuine systematic rather than a power problem.

---

## 10. How much could *any* carrier explain? Noise budget and disattenuation

`r8f_noise.py`. 300 realisations of the a0-line applied to the *same* baryonic model with the
real SPARC `eV` (1×), two estimators measured identically.

| | record | median |
|---|---|---|
| observed sd of la | 0.339 dex | 0.385 dex |
| rms noise sd (null) | 0.156 dex | 0.055 dex |
| implied intrinsic sd | 0.301 dex | 0.381 dex |
| reliability λ = 1 − σ_noise²/σ_obs² | **0.789** | **0.980** |
| disattenuated Σ_eff slope | **+0.166 ± 0.044** | +0.103 ± 0.041 |
| disattenuated T slope | **−0.040 ± 0.012** | −0.029 ± 0.011 |
| best model R², as a fraction of attainable | 0.159 / 0.789 = **20 %** | 0.119 / 0.980 = **12 %** |

Three consequences.

1. **The single-point estimator is 3× noisier than the median** (0.156 vs 0.055 dex) and its
   slopes are attenuated by ~21 %. The true Σ_eff slope at the record point is **+0.166 ±
   0.044**, not +0.131. Noise corrections do not change any ranking (both carriers attenuate
   identically), but they change the quoted amplitude.
2. **The R² values are not small because the carriers are weakly measured — they are small
   because the relation is loose.** Even a perfect carrier of the *explainable* variance
   would reach R² 0.79 (record) / 0.98 (median); the best available model reaches 20 % / 12 %
   of that. **80–88 % of the intrinsic scatter of log a0_eff is not tracked by any of the
   fifteen candidate variables.** There is no tight law here to name.
3. **Signal vs noise**: null slope distributions are +0.0015 ± 0.0164 (Σ_eff, record) and
   +0.0030 ± 0.0058 (Σ_eff, median), −0.0006 ± 0.0045 and −0.0007 ± 0.0019 (T). The observed
   slopes are z = +7.9 / +16.8 (Σ_eff) and −6.9 / −15.2 (T) away. The correlations are not
   the estimator's noise; what they are *of* is the open question.

---

## 11. Verdict

> **Best single carrier, stated plainly: log Σ_eff (the effective surface brightness) on the
> record's outermost-point estimator, +0.1312 ± 0.0345 dex/dex (z 3.80, R² 0.087, AIC weight
> 0.58, LOO-stable 151/153; +0.166 ± 0.044 after correcting for the estimator's own noise).**
> On the median-over-radii estimator there is no best single carrier: six physical variables
> lie inside ΔAIC 2.2 and the SPARC quality flag outranks all of them (R² 0.098, z −4.0).
>
> **But Σ_eff is not separable from morphology.** T is the same axis with the opposite sign
> (r = −0.852): the measured T slope is exactly the Σ_eff slope times dΣ_eff/dT (−0.0318 vs
> −0.0297), the ratio of the two coefficients is constant to 0.6 % across a factor-4 change of
> the stellar normalisation, and both die at the same Υ_d (0.86 vs 0.855). Once the type mean
> is removed, the Σ_eff slope falls from +0.131 ± 0.035 to +0.045 ± 0.070 (record) and from
> +0.101 ± 0.040 to +0.005 ± 0.081 (median). The honest name of the anomaly remains R5's:
> **"a0_eff varies along the surface-brightness/morphology axis"** — and R8 can now add that
> it varies *at fixed stellar mass* (Σ_eff +0.2302 ± 0.0571, M_b −0.0993 ± 0.0459), which is
> to say it is a star-formation-efficiency / concentration axis, not a mass or size axis
> (PC1 of eleven galaxy properties: R² 0.020 / 0.029, less than Σ_eff alone).
>
> **What the data cannot decide** — five things, in descending order of importance:
> (1) *which* member of the axis is the carrier: the two estimators give opposite nesting
> verdicts (§4) and the bootstrap splits ~70/30 and ~64/36 the other way;
> (2) whether the carrier is a continuous surface density or a discrete type step: a monotone
> step in T and a linear Σ_eff term are within ΔAIC ≈ 2;
> (3) whether the effect is physical or a data-systematic in the faint tail, since the signal
> lives in the same 32 galaxies that carry the quality flag (Q adds −0.191 ± 0.066 to a type
> model and is *not* produced by the quoted errors);
> (4) the amplitude, which is 0.00–0.22 depending on the stellar normalisation (zero at
> Υ_d = 0.86);
> (5) whether it is a law at all: 80–88 % of the intrinsic scatter of log a0_eff is not
> tracked by any candidate, and the relation is a step confined to the low-surface-brightness
> tail rather than a gradient across the sample.

Nothing here touches a gate word, and nothing here is a new physics claim. The one thing R8
adds that the record did not have is a *ranked, nested, noise-corrected* statement of which
variable carries the a0_eff anomaly — and the demonstration that the answer flips with the
choice of a0_eff summary, which is itself the strongest available argument that the carrier
is a single latent axis rather than any of the named variables.

---

## 12. Reproduction

```
cd deepseek_push/AGENTS_2026_12_19_R8_CARRIER
python3 r8a_table.py     # ~3 s   table + anchors + correlation matrix
python3 r8b_single.py    # ~27 s  single-predictor race, LOO + bootstrap rank stability
python3 r8c_pairs.py     # ~3 s   pairs, VIF, nested F, AIC/BIC model set, PC1, isotonic
python3 r8d_bins.py      # ~2 s   T bins, SBeff quintiles, within/between, Q, tail drops
python3 r8e_ud.py        # ~12 s  stellar-normalisation sweeps (full + fixed sample)
python3 r8f_noise.py     # ~60 s  300-realisation a0-line null, reliability, Q in the null
python3 r8g_fig.py       # ~3 s   r8_figure.png
python3 r8h_summary.py   # ~3 s   amplitudes, ratio constancy, variance budget, tail split
```

All random draws are seeded. `r8lib.py` imports R5's `r5lib.py` (read-only) so the estimator
and the sample builder are literally the same code that produced +0.1312 and +0.1007.

| file | what it is |
|---|---|
| `r8lib.py` | table builder, both estimators, predictor definitions, regression utilities |
| `r8a_table.py` / `.json` | the one table, anchors, correlation matrix, per-galaxy dump |
| `r8b_single.py` / `.json` | single-predictor race, AIC/BIC, LOO + bootstrap stability |
| `r8c_pairs.py` / `.json` | pairs, VIF, nested F, model set, PC1, isotonic |
| `r8d_bins.py` / `.json` | binned curves, within/between, quality flag, tail drops |
| `r8e_ud.py` / `.json` | stellar-normalisation sensitivity, zero crossings |
| `r8f_noise.py` / `.json` | null reliability, disattenuation, Q-in-null, alt footing |
| `r8g_fig.py` / `r8_figure.png` | the three-panel figure |
| `r8h_summary.py` / `r8_summary.json` | derived numbers quoted above |
| `R8_memo.md` | this memo |

Known limitations, stated plainly:

- **The candidate list is not exhaustive.** It covers every catalogue variable in the master
  table plus the rotation-curve geometry. It does not cover colour, age, metallicity, bulge
  fraction, or resolved kinematics; `P1B`/`P1D`'s colour- and WISE-based M/L are the closest
  existing probes and they act as M/L rescallings (§9), which zero the effect at Υ_d ≈ 0.86.
- **`Q` is a flag, not a measurement.** Its 0.2 dex effect on la_med is real relative to the
  null but its physical meaning is "these data are less reliable", which is exactly the
  confound R8 cannot remove.
- **`T` is ordinal.** All T slopes assume equal spacing of the Hubble sequence; §5 shows the
  binned curve is a step, so the linear coefficient is a summary, not a response function.
- **`log V_flat` is available for only 123 galaxies and its absence is strongly type-dependent**
  (V_flat = 0 for 30, mostly late-type/dwarf). Its row in §2 is sample-selected and must not
  be compared to the n = 153 rows. Its joint fit with Σ_eff (which kills Σ_eff) is therefore
  not evidence that V_flat is the carrier — V_flat ≈ V_obs at the outer point, and V_obs² is
  an input to the estimator (`log V_obs` alone: r = 0.80).
- **At high stellar scale the sample shrinks** (153 → 136 by s = 2.4) because the a0_eff > 0
  cut removes galaxies; §9 therefore quotes the fixed-136-galaxy version separately, and it is
  the one to believe.
- Footings never pooled: the estimator is a0-free, so all data numbers are footing-independent;
  the null generator was run on canonical (300 realisations) and alt (100) and gives the same
  means (SBeff +0.0030 ± 0.0058 vs +0.0029 ± 0.0060).
