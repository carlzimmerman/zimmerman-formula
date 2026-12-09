# G10C_BIAS (2026-12-09): the 105-HUD low is not a one-sided inclination bias, and the edge-on record says the offset is real for that class

**Lane word: STANDS (canonical), STANDS (alt).** The inclination channel cannot move G10c.
It is worth at most **+0.030 dex** of the **0.547 / 0.586 dex** the row needs, on either footing.

TEST lane, not blind. Adopts nothing. Changes no gate word. kappa = 1/2 and 5.41 FITTED; not
theory closed. Footings canonical / alt, never pooled. Cold dark energy is a gravitating field
component, never a particle. No download. Inputs are read-only imports of committed lanes.

Run: `python3 -B g10c_bias.py` (about 5 min, one process) and `python3 -B g10c_bias.py --mutate`.
Outputs: `g10c_bias.out`, `g10c_bias_MUTATE.out`, `numbers.json`, `table_cache.npz` (HIW1's
60x60 width table, deterministic, regenerated if absent).

---

## 0. The question, and the answer in one table

G10c (FRZ1 row 47): LSB discs, AGC 114905, 105 HUDs; **FAILS / FAILS**; HUD median
**-0.647 / -0.686 dex** in g; line **-0.10**. The attached analysis says the gap is either a
one-sided face-on / intrinsic-ellipticity inclination bias or a real dark-matter deficiency.
The decisive test is edge-on (i >= 60 deg) high-j_b gas-rich diffuse discs.

| test | result | reading |
|---|---|---|
| P(i_true \| detected) ∝ sin i × mu0 selection, q0 ≈ 0.3, intrinsic ellipticity 0.1-0.2, b/a inverted to i_meas, calibrated to the HUDs' own axis-ratio distribution | predicted 105-system median **-0.012 to +0.009 dex** | the bias predicts ~0, not -0.65 |
| the strongest *measured* selection margins (INC2's β = 0.70-1.12) | **-0.009 to -0.036 dex**, and they overproduce round galaxies (f(b/a>0.7) 0.43-0.54 against the observed 0.343) | still ~0, and already in tension with the data |
| what the bias would have to be | β = 1.5-3.7 for the -0.10 line, β = 12.6-31 for -0.647; or ε = 0.35 at β = 1.12 | implies f(b/a>0.7) 0.39-0.74 against 0.343 |
| the 105's own edge-on fifth (b/a < 0.5, median i 78 deg) | **-0.664 [-0.833, -0.435]** | the offset does not shrink at high i |
| resolved / resolved-HI rows at i >= 60 | **-0.632 / -0.667** (n 3) | same size as the 105 |
| SPARC at i >= 60, the same chain (method control) | **+0.017** (n 87); gas-rich +0.017 (n 31) | consistent with zero at high i in ordinary discs |
| AGC 114905 at the measured tilt 31-32 deg | **-0.727 / -0.751** (can), **-0.765 / -0.790** (alt) | the i = 15 deg escape is a fit, not a measurement |

Two conclusions follow, and they are independent:

1. **The bias channel is inert.** A one-sided face-on / ellipticity error shifts the *mean* of
   the residual distribution a little and the *median* by ~0. G10c is a median over 105 rows, so
   the channel cannot reach it even in principle at the strength the data allow.
2. **The edge-on test already answers the question.** Where the inclination lever arm is
   shortest — i >= 60 deg — the HUD/UDG class still reads -0.63 to -0.66 dex, while a
   matched high-inclination control sample reads 0.00. So the offset is not an inclination
   artefact; it is a property of the object class, and the law is falsified on that sample.

---

## 1. The selection model, exactly as specified

For every Monte Carlo draw:

* **True inclination.** A random line of sight n is drawn isotropically (this is the sin i
  prior), and i_true = arccos|n_z|. The detection weight is then applied to n:

  P(i_true | detected) ∝ sin i_true × S(i_true).

* **The mu0 selection (primary form).** An inclined exponential disc is *brighter* in observed
  surface brightness, mu_obs = mu0 + 2.5 log10 cos i (a smaller magnitude). With the HUDs' own
  mu0 distribution (exponential tail, slope λ = 1.022 mag^-1, measured in INC2 on their colours)
  and a limiting depth dmu,

  S_mu0(i) = [1 - exp(-λ (L(i) - 24))] / [1 - exp(-2.5 λ)],
  L(i) = 24 + dmu - 2.5 log10 cos i, clipped to [24, 26.5].

  **The sign matters and is the first result of this lane: this term grows with i.** An
  inclination makes a disc easier to see, so a mu0-limited survey is biased *edge-on*, not
  face-on. It cannot produce the low; at most it suppresses face-on galaxies, which would raise
  the recovered V (see section 3).

* **The face-on form (the hypothesis' strongest form).** S_fac(i) = (cos i)^β. This is the only
  sign that can suppress V, and it is the form INC2 calibrated on the HUDs' own selection
  margins (β = 0.70 r_e tail / 1.04 FRIDA / 1.11 surface brightness / 1.12 own colour).

* **Intrinsic shape.** Axes (A, B, C) = (1, 1-ε, q0) with intrinsic ellipticity ε and thickness
  q0. The projected b/a is computed by INC2's exact ellipsoid projection (copied, credited), so
  the position angle is random, as it is in nature.

* **Inversion.** The analyst measures q = b/a (+ Gaussian noise σ_ba, reflected at 1) and applies
  the standard thin-disc formula with an assumed q0a:
  cos² i_meas = (q² - q0a²) / (1 - q0a²).

* **The suppression.** V is *not* taken as W50/(2 sin i). HIW1's HI-profile forward model
  T(cos i, σ/V) is used (σ = 8 km/s, R_t = 0.5 R50,HI, asymmetric drift on). For each galaxy the
  observed W50 is solved twice — once at i_true, once at i_meas — and

  Δ ≡ 2 log10(V_meas / V_true) = log10(g_obs / g_pred) under the hypothesis.

  This matters: at low i a disc's W50 is turbulence-dominated, so the width does not constrain V
  and the 1/sin inversion cannot run away. A model that ignored the turbulent floor would report
  a far larger (and false) suppression.

* **Calibration.** Each family has exactly one free parameter (dmu or β). It is fixed by the one
  observed number that constrains the inclination distribution: the fraction of the 105 HUDs
  with Durbala b/a > 0.7 = **0.343**. A thin disc with q0 = 0.3 has b/a > 0.7 for i < 48.4 deg,
  and isotropy predicts 0.336. **The observed axis-ratio distribution is isotropic**; there is no
  face-on excess to exploit.

Brackets: ε ∈ {0.10, 0.15, 0.20} with q0 ∈ {0.25, 0.30, 0.35}; q0a ∈ {0.20, 0.30, 0.40};
σ_ba ∈ {0, 0.15, 0.25}. 25 finite corners survive the b/a anchor out of 40 enumerated; the
rest are excluded by it and are reported as such.

---

## 2. The predicted median offset for the 105

Baseline regenerated from the committed HIW1 chain: **-0.6466 canonical / -0.6862 alt**
(record -0.647 / -0.686), Newton +0.1902.

### 2a. mu0 family (as specified), depth calibrated to the observed b/a distribution

| ε | q0 | dmu | median i_true | f(b/a>0.7) | **median Δ (105)** | 95 % |
|---|---|---|---|---|---|---|
| 0.10 | 0.35 | 1.48 | 61.5 | 0.343 | **+0.009** | [-0.004, +0.030] |
| 0.10 | 0.25 | — | — | (0.320 plain) | unreachable | — |
| 0.10 | 0.30 | — | — | (0.336 plain) | unreachable | — |
| 0.15 | 0.30 | — | — | (0.326 plain) | unreachable | — |
| 0.20 | 0.25 | — | — | (0.291 plain) | unreachable | — |
| 0.20 | 0.30 | — | — | (0.308 plain) | unreachable | — |
| 0.20 | 0.35 | — | — | (0.333 plain) | unreachable | — |

"Unreachable" is a result, not a gap: the mu0 term can only push the population **edge-on**, so
it can only *lower* f(b/a>0.7). Six of the seven shape models already sit at or below the
observed 0.343 without any selection, so **no surface-brightness depth can reproduce the
observed axis ratios for them**. The single corner that can (ε = 0.10, q0 = 0.35, whose plain
value is 0.360) needs a mild edge-on tilt and predicts **+0.009 dex** — the wrong sign.

This is the cleanest statement of the lane: an optical surface-brightness selection is biased
edge-on, and the HUDs' axis ratios are already isotropic. There is no face-on excess in the data
to convert into a V suppression.

### 2b. Face-on family, β calibrated the same way

| ε | q0 | β_cal | median i_true | **median Δ (105)** | 95 % |
|---|---|---|---|---|---|
| 0.10 | 0.25 | 0.10 | 57.9 | **-0.006** | [-0.019, +0.000] |
| 0.10 | 0.30 | 0.03 | 59.4 | **-0.001** | [-0.011, +0.014] |
| 0.10 | 0.35 | -0.07 | 61.7 | **+0.007** | [-0.003, +0.025] |
| 0.15 | 0.30 | 0.08 | 58.3 | **-0.002** | [-0.014, +0.014] |
| 0.20 | 0.25 | 0.28 | 54.6 | **-0.012** | [-0.033, -0.002] |
| 0.20 | 0.30 | 0.17 | 56.4 | **-0.006** | [-0.022, +0.009] |
| 0.20 | 0.35 | 0.05 | 59.0 | **+0.003** | [-0.010, +0.025] |

**Every calibrated model predicts between -0.012 and +0.009 dex.** The observed value is -0.647.
The bias hypothesis misses by a factor of ~50 in the median. Applying the model's Δ row by row to
the committed per-row residuals moves the 105-median from -0.647 only to **-0.609 to -0.665**
(the "corr median" column of `g10c_bias.out`) — sometimes up, sometimes down, never near -0.10.

### 2c. The measured selection margins (INC2's β), which are *not* calibrated to b/a

| ε | β | f(b/a>0.7) predicted | observed | **median Δ (105)** | 95 % |
|---|---|---|---|---|---|
| 0.10 | 0.70 | 0.475 | 0.343 | **-0.009** | [-0.033, +0.006] |
| 0.10 | 1.11 | 0.535 | 0.343 | **-0.019** | [-0.050, +0.000] |
| 0.20 | 1.04 | 0.469 | 0.343 | **-0.036** | [-0.076, -0.008] |
| 0.20 | 1.11 | 0.477 | 0.343 | **-0.036** | [-0.085, -0.007] |
| 0.20 | 1.12 | 0.478 | 0.343 | **-0.036** | [-0.076, -0.008] |

Even at the largest measured margin the model predicts -0.036 dex, and it does so by making
**48 % of the sample rounder than 0.7** where the data show 34 %. The measured selection strength
and the observed axis ratios cannot both be right.

### 2d. Nuisance brackets (ε = 0.20, q0 = 0.30)

| assumed q0a | σ_ba | median Δ (105), face-on family | mu0 family |
|---|---|---|---|
| 0.20 | 0.00 | +0.012 [-0.003, +0.021] | unreachable |
| 0.30 | 0.00 | -0.005 [-0.022, +0.002] | unreachable |
| 0.40 | 0.00 | **-0.026** [-0.047, -0.012] | unreachable |
| 0.20 | 0.15 | +0.005 [-0.012, +0.026] | unreachable |
| 0.40 | 0.15 | -0.019 [-0.041, -0.005] | unreachable |
| 0.30 | 0.25 | -0.004 [-0.024, +0.011] | unreachable |

The largest negative value anywhere in the nuisance bracket is **-0.026 dex**, from an analyst
who over-assumes the thickness (q0a = 0.40 against a true 0.25-0.30). That is 5 % of the gap.
The mu0 family is excluded in every one of these cells because ε = 0.20 already sits below the
observed b/a fraction with no selection at all.

---

## 3. Why it is ~0. Two channels, both inert in the median

**(i) A genuine face-on *selection* does nothing by itself.** If each galaxy's inclination is
measured, V = W50/(2 sin i) is unbiased for that galaxy whatever the parent distribution of i is.
The selection only bites through an estimator that uses the population prior; INC2 measured that
route at **+0.074 dex** (β_SB = 1.11, -0.647 → -0.573), i.e. the *wrong sign*, because a
face-on-weighted prior raises the V that reproduces a given W50. The same sign appears here: the
whole measured-β block sits between -0.009 and -0.036, and the positive tail of the Δ
distribution is as populated as the negative one.

**(ii) Intrinsic ellipticity fakes an inclination only at low i.** A disc with ε = 0.20 seen
face-on has b/a = 0.80, which the standard formula reads as i_meas = 46 deg. But its W50 is
turbulence-dominated, so V is undetermined and the residual can go either way. Averaged over
random position angles the mean error in i_meas is only **+1.3 deg** at ε = 0.20 — at i ≈ 60 deg
the projection of an elliptical disc is barely changed by ε, because the ellipticity averages out
over position angle. Measured directly: mean Δ = -0.024 dex (σ_ba 0.15) and **median Δ = 0.000**.

The shape of the effect is a long negative tail with a symmetric middle:

| ε (q0 0.30, σ_ba 0.15) | mean Δ | 16th pct | median | 84th pct | fraction with Δ < -0.10 |
|---|---|---|---|---|---|
| 0.10 | -0.002 | -0.12 | 0.00 | +0.12 | 0.19 |
| 0.20 | -0.024 | -0.17 | 0.00 | +0.11 | 0.23 |

**A median over 105 rows cannot be moved by a tail.** To move it, more than half the sample must
be suppressed by ~0.65 dex, which needs i_meas - i_true ≈ 25-30 deg at the median inclination.
No random-position-angle elliptical disc does that at i ≈ 60.

A third channel, a wrong assumed thickness, is bounded by section 2d at -0.03 dex.

---

## 4. What the bias would have to be to matter

| ε | q0 | β for -0.10 | β for -0.647 | median i_true at β(-0.10) | f(b/a>0.7) there | observed |
|---|---|---|---|---|---|---|
| 0.10 | 0.30 | 3.7 | 31.0 | 30.3 | 0.739 | 0.343 |
| 0.20 | 0.25 | 2.3 | 19.3 | 36.0 | 0.557 | 0.343 |
| 0.20 | 0.30 | 2.4 | 19.1 | 35.4 | 0.579 | 0.343 |
| 0.30 | 0.30 | 1.5 | 12.6 | 40.9 | 0.394 | 0.343 |

To reach the line the population would have to be so face-on that its median inclination is
30-36 deg and **56-74 % of the sample would have b/a > 0.7**, against the measured 34 %. To
explain the full -0.647 the required β is 13-31, which is 11-28 times the largest measured
selection margin. Alternatively, at the largest *measured* β = 1.12, an intrinsic ellipticity of
**ε = 0.35** would be needed — and it would drive f(b/a>0.7) to 0.227, against the observed 0.343.

This reproduces, by a different route, RTG10's committed statement that the HUD median would
need an inclination error of **2.4σ** (σ = 0.27 dex in g) to reach zero.

---

## 5. AGC 114905

* **It is not one of the 105.** HIW1 routes AGC 114905 into the FRIDA rows (`if nm in T2: ... continue`),
  and the 105-row median recomputes to -0.6466 / -0.6862 without it. Excluding or down-weighting
  it therefore **cannot move the 105-system median**: it is already out. Verified in the run
  (`in the 105-HUD list: False`).
* **The deep imaging forbids i = 15 deg.** At the measured tilt:

| i | form B canonical | form B alt | Newton | how |
|---|---|---|---|---|
| 31.0 | **-0.727** | **-0.765** | +0.199 | Mancera Pina+2024 optical (the record) |
| 32.0 | -0.751 | -0.790 | +0.174 | Mancera Pina+2022 HI |
| 15.0 | -0.129 | -0.167 | +0.796 | Lelli 2024 fit — not a measurement |
| 10.8 | +0.152 | +0.113 | +1.077 | MOND-required |

  The i = 15 deg row is a fit, and even it only reaches -0.13, not 0. At the measured tilt the
  object is a genuine -0.73 / -0.77 dex low. Its own inclination escape is closed.

---

## 6. The edge-on test: the offset does not disappear

### 6a. The 105's own axis-ratio split (per-galaxy Durbala inclination, q0 0.35)

| b/a | n | median i | **median Δ** | boot 95 % |
|---|---|---|---|---|
| < 0.5 | 23 | 78.1 | **-0.664** | [-0.833, -0.435] |
| 0.5-0.7 | 43 | 59.5 | **-0.731** | [-0.889, -0.574] |
| > 0.7 | 39 | 39.8 | **-0.425** | [-0.599, -0.260] |

No bin comes near -0.10, and the trend runs **the wrong way** for the hypothesis: the most
face-on third (median i 40 deg), where a face-on bias would do its damage, reads -0.425, while
the edge-on third reads -0.664. (INC2's fixed-i-60 version of the same split gave -0.575 vs
-0.744, the same ordering.)

### 6b. Resolved / resolved-HI rows on record at i >= 60 (dex in g)

| galaxy | i | how | form B canonical / alt | source |
|---|---|---|---|---|
| AGC 248945 | 66 | HI morphology | **-0.792 / -0.825** | HRC1 (MP2020, 3D Barolo) |
| AGC 242019 | 70.2 | HI kinematics | **-0.458 / -0.491** | HRC1 (Shi+2021, 3D Barolo, 7 rings, s_row 0.065) |
| AGC 191707 | 73.2 | HI morphology | **-0.645 / -0.684** | MIR1 (Mirashi+2026; Δ_V -0.323 × 2) |
| **mean (n 3)** | | | **-0.632 / -0.667** | (HRC1's own tilt-safe n=2 weighted mean: -0.550 +- 0.231 / -0.583 +- 0.254) |

Every row is below the law, none is above it. The best-measured (AGC 242019, seven rings,
kinematic tilt) reads -0.46.

### 6c. SPARC — the method control (same UDP1 chain, measured inclinations)

| subset | n | median Δ | 95 % |
|---|---|---|---|
| all Q<3, i >= 30 (control) | 153 | **-0.003** | [-0.034, +0.031] (UDP1: -0.003) |
| i >= 60 | 87 | **+0.017** | [-0.029, +0.056] |
| i >= 70 | 50 | **+0.023** | [-0.030, +0.080] |
| i >= 60 & gas-rich | 31 | **+0.017** | [-0.078, +0.084] |
| i >= 60 & faintest quartile | 17 | **-0.068** | [-0.235, +0.032] |
| i >= 60 & gas-rich & faint | 23 | **-0.013** | [-0.140, +0.048] |

At high inclination, in a sample where the inclination correction is short-levered
(a 5 deg error at i = 60 costs 0.07 dex), the law is **exact**. So the pipeline and the
inclination machinery are not manufacturing a negative offset. The -0.63 to -0.66 dex at
i >= 60 in the HUD/UDG class is therefore a property of those objects, not of their tilts.

### 6d. Grade

**The offset survives at i >= 60 deg. G10c is not an inclination systematic; the law is
falsified on the high-inclination gas-rich diffuse sample.**

The honest qualifier: the resolved i >= 60 sample is n = 3, with heterogeneous systematics and
no primary distances (HRC1's frozen word on its two rows is NOT EVALUABLE for exactly that
reason). What makes the grade robust is not the n = 3 alone but its agreement with the 105's own
edge-on third (n = 23 at median i 78 deg, -0.664) and with the absence of any tilt trend. The
plausible direction of a b/a systematic helps rather than hurts: beam smearing and low resolution
make galaxies look *rounder*, so the b/a < 0.5 bin would contain objects whose true b/a is even
smaller, i.e. *more* edge-on than assigned.

---

## 7. The ceiling, per footing

The maximum justified upward shift any corner of the model delivers is the 97.5th percentile of
the best corner's 105-median: **S_max = +0.030 dex**.

| footing | baseline | after the inclination channel | line | needed | supplied |
|---|---|---|---|---|---|
| canonical | -0.647 | **-0.617** | -0.10 | 0.547 | **5.5 %** |
| alt | -0.686 | **-0.656** | -0.10 | 0.586 | **5.1 %** |

The least favourable justified corner (the measured β = 1.11 with ε = 0.20) makes the low
*worse*: -0.036 [-0.085, -0.007].

**Can the G10c word move by a data correction alone? No.** The channel supplies at most 0.03 dex
of the 0.55-0.59 needed; the two footings would still read -0.617 and -0.656, more than 0.5 dex
below the line. And the edge-on rows close the argument from the other side: the correction is
not merely too small, it is aimed at a mechanism the data exclude.

For continuity: HCR1's joint justified corner (which already contains INC2's +0.144 inclination-
element gain from switching to a population prior, and every other data element) leaves
-0.422 [-0.502, -0.285] / -0.459. This lane does not change that number; it separates it: the
+0.144 is an *estimator switch* (the population prior replacing the per-galaxy b/a), not a bias
correction, and the part of the HUD low attributable to *inclination bias* is 0.03 dex. The
remainder cannot be recovered by tilts either, because the offset is present at i >= 60.

**The exact row and line:** G10c, "LSB discs, AGC 114905, 105 HUDs", FRZ1 row 47, line -0.10 dex
in log10(g_obs/g_pred). The row would move only if the 105-median rose above -0.10, i.e. needed
0.547 (canonical) / 0.586 (alt) dex. This lane finds 0.030.

---

## 8. Checks

| check | result |
|---|---|
| K1 geometry | random-orientation median i 60.09 deg (60.0); mean cos i 0.4999 (0.5); thick-disc closed form max err 3.0e-10; inversion round-trip 1.4e-07 |
| K2 null (M1) | ε = 0, no noise, no selection -> max abs(Δ) = 0.00e+00 (PASS) |
| K3 anchor | observed f(b/a>0.7) = 0.343 (n 105); isotropic thin disc q0 0.3 predicts 0.336 |
| K4 committed chain | HIW1 central regenerated row by row: median -0.6466 / -0.6862 against the record -0.647 / -0.686; Newton +0.1902 |
| K5 SPARC control | -0.003 [-0.034, +0.031] against UDP1's -0.003 |
| K6 AGC 114905 | i = 31 gives -0.727 / -0.765, exactly UDP1/INC2's row |
| M2 false twin | ε = 0.50, q0 = 0.20, β = 3.0 does reach -0.353, but only with f(b/a>0.7) = 0.123 against 0.343 — it reaches the line only by missing the b/a data (PASS for the argument) |
| M3 planted recovery | planting -0.65 dex in the 23 b/a < 0.5 rows moves that bin from -0.664 by exactly -0.650 (recovered to 1e-9) |
| MUTATE flag hygiene | `--mutate` is stripped from `sys.argv` before importing HIW1, whose own MUT would otherwise make the law Newtonian (this was caught by the first mutate run reading +0.1902 for the "committed chain") |

---

## 9. What is proven, what is assumed, what is not covered

**Proven on committed inputs (by the run):** the calibrated prediction of -0.012 to +0.009 dex;
the required β / ε and their b/a implications; the AGC 114905 rows; the b/a-split residuals; the
SPARC subsample medians and its control; the ceiling of +0.030 dex and the per-footing
projection.

**Assumed:**
- the shape bracket ε ∈ [0.10, 0.20], q0 ∈ [0.25, 0.35] and the analyst's q0a ∈ [0.20, 0.40];
- the mu0 exponential-tail form and its slope (INC2's measurement of 1.022 mag^-1 on the HUDs'
  own colours);
- that the observed b/a fraction (0.343, Durbala+2020 via HIW1) is the right calibration anchor
  — Hu+2023's re-measurement (0.56) would *loosen* the face-on bound and is quoted in INC2;
- HIW1's forward model with σ = 8 km/s and R_t = 0.5 R50,HI (its central chain).

**Not covered:**
- The 105's V is a width-derived speed and a statistical-inclination solve, not a resolved curve.
  This lane tests the inclination part of that conversion only; the rest (pressure support,
  non-circular motions, W50 vs V_flat) is HIW1/HRC1's ground and is not re-graded here.
- No new data. No download. The i >= 60 resolved sample is the record's (HRC1, MIR1).
- The lane is not blind: HIW1, INC2, HCR1, HRC1, MIR1 and RTG10's numbers were known.
- QC: the SPARC LSB-gas-rich subset is on the law (+0.02 to -0.07), so the HUD low is specific to
  the extreme HUD class at 3 r_h, not to LSB gas-rich discs at large in their inner curves. That
  is a caution for the class interpretation, not for the inclination verdict.

kappa = 1/2 and 5.41 FITTED. Adopts nothing. Changes no gate word. Footings never pooled.
