# CL4 — the second argument inside the Thermal-Vector Completion: an honest derivation swing

Lane `deepseek_push/AGENTS_2026_12_18_FULL_CLOSURE`. Information only; **adopts nothing; moves no
gate word**. kappa = 1/2, 5.41 and L\* remain **FITTED** in the frozen v3s; the TVP completion's
gate word (`TVP COMPLETION: kappa = 1/2 DERIVED given TVP-1, TVP-T, TVP-3`) is unchanged. Footings
never pooled (canonical a0 = 9.360324825e-11, alt 1.131203541e-10). Scripts `cl4_ground.py`,
`cl4_moments.py`, `cl4_swing.py` (+ `.out`) produce every number below.

---

## 0 · Answer first

**The TVP has no second argument, and this is a derivation, not a failure to find one.** Given
TVP-1, TVP-T, TVP-2, TVP-3, the a0 the completion produces is `a0 = (M2/M1)·a_T` with
`a_T = c·k_B·T_dS/ħ` and `T_dS = ħH_Λ/2πk_B`. Every quantity in that chain is a functional of
`H_Λ`, a constant of the spacetime. The state has exactly five parameters — `d`, the variance
`σ²`, the covariance *shape*, the coherent mean vector `μ`, and `T_dS` — and each one's effect on
a0 is computed exactly below. Their entire image is a **window of width 0.098 dex** (§3.0):
`−0.0356 ≤ Δlog10 a0 ≤ +0.0625`, the upper end reached only by a one-dimensional (needle) field.
The observed anomaly spans **0.271 dex** (a0_eff/a0 = 0.644 → 1.203) — **2.8 windows, a factor 4.3
in the span.**

Worse for every candidate: the observed shift is **two-sided and monotone in SBeff**. The lowest
quartile sits at 0.644 a0 = **−0.191 ± 0.060 dex, 3.2σ below a0**; the highest at +0.080 ± 0.046.
The Gibbs state has only **0.0356 dex of room below a0**, so the *downward* requirement alone
exceeds the whole downward capacity by **5.4×**, and it is the side where the data are most
significant. And the two sides cannot come from one knob: anisotropy *raises* a0 (positive for both signs of
the flattening ε), a coherent mean *lowers* it. A monotone two-sided ordering in one
observed variable would therefore require two independent state variables of the field to be
correlated across the population — an unexplained coincidence on top of a magnitude failure.

| # | what could differ | exact effect on a0 (dex) | needed | verdict |
|---|---|---|---|---|
| 1 | `T_dS` — Tolman shift in the galaxy potential | +4.3e-7 at V = 300 km/s | 0.27 | **WALL (10⁶ short)** |
| 2 | `T_dS` — SdS: the galaxy's mass inside the horizon | −7.7e-13 at 1e11 M☉ | 0.27 | **WALL (10¹¹ short)** |
| 3 | coherent mean field `μ` (EFE, external field, any A₀) | −μ⁴/180, monotone **down**, ceiling −0.0356 | +0.27 | **FAILED: wrong sign at every μ** |
| 4 | variance `σ` / field mass `m_A` / any coth factor | **exactly 0** (m2/m1 is σ-free) | 0.27 | **DERIVED NULL** |
| 5 | number of components `d` | d=2: +0.0169; d=4: −0.0087; dκ/dd = −0.01324 | 0.27 | **FAILED: d = 1 gives +0.0625; 0.27 dex needs d ≈ 0.2** |
| 6 | anisotropy of the field covariance | quadratic, **up only**, ceiling +0.0625 (needle) | 0.27 | **WALL (4.3 short), right sign** |
| 7 | finite-sample / single-draw `N_cells` | −0.078/N, **down only**, −0.0339 at N=1 | ±0.27 | **FAILED: one-sided and 8× short** |
| 8 | local density in `a0² = Gρc²/4` | +3.0 dex (galaxy ρ), **up only** | ±0.27 | **FAILED unless screened to 2e-6; CL3 kills locality** |
| 9 | the fitted share 5.41 as a density multiplier | +3.37 dex (local) / −0.206 dex (cosmic) | 0.27 | **FAILED: not a field, and 12× too strong** |
| 10 | local matter temperature (V~150 km/s: 5e5 K vs 2.2e-30 K) | ×5e17 (17.7 dex) | 0.27 | **FAILED: 10¹⁷ overshoot, 35 orders of fine tuning** |
| 11 | fossil `a0 ∝ H(z_form)` | +0.045 to +0.66 (z 0.2–3), **up only** | ±0.27 | **FAILED: predicts a floor at a0; data go 0.19 dex below** |
| 12 | a latent clock `a0_eff = a0 e^{κθ}` | fits both exponents, but needs a **new postulate** | — | **CONDITIONAL, not derived** |

Only row 12 survives, and it survives as a *postulate*, not as a consequence of TVP. The other
eleven are closed here, several of them exactly.

---

## 1 · The state, exactly, and where a variable could hide

The completion's chain (K5, K7, `OWNER_DECISION_2026-12-16_TVP_COMPLETION.md`), reproduced
numerically in `cl4_swing.py` §S1:

    H_Λ = 1.807422e-18 s⁻¹          T_dS = ħH_Λ/(2πk_B) = 2.1972e-30 K
    a_T = c k_B T_dS/ħ = cH_Λ/2π = 8.623833e-11 m/s²
    a0  = a_T·√(3π/8) = 9.360324825e-11 m/s²   (rel. residual 0.0e+00 against the record footing)
    a0/(c√(Gρ_Λ)) = 0.500000       a0/(cH_Λ) = 0.172747 = √(3/(32π))

A 3-component field in a Gibbs state is specified by **nothing else** than: the number of
components `d`, the per-component variance `σ²`, the covariance shape (a symmetric 3×3 matrix,
three eigenvalues), the coherent mean vector `μ` (three components), and the temperature. The
one-point law is Gaussian (TVP-2, max-entropy at fixed mean energy), so `M1 = m1(σ, shape, μ)` and
`M2 = m2(σ, shape, μ)` are exact chi-distribution moments, and

    a0 = (M2/M1)·a_T,      a_T = a_T(T_dS) = a_T(H_Λ).

Two structural consequences, both exact:

- **`σ` cannot matter.** `m1` and `m2` both scale linearly in `σ`, so `M2/M1` is `σ`-free for every
  `σ`, every field mass `m_A` (which sets `σ² = ħ/(2m_A)coth(ħω/2k_BT)`) and every `coth` factor.
  This is K8 R1, re-derived here analytically. `d ln a0/d ln σ = 0`.
- **Only the *shape* and the *mean* can matter, and both are bounded.** That is the whole of §2.

So the question "what could differ from place to place?" reduces to: *can the field's covariance
shape or its coherent mean differ between galaxies, and by how much?* It cannot differ in `T_dS`
(a constant of the spacetime) or in `σ` (irrelevant). This is what makes the answer analytic rather
than rhetorical.

---

## 2 · The response table, exact

All values are `Δlog10(a0/a0_iso)` for an isotropic reference and are computed in
`cl4_moments.py` at 40 digits (mpmath quadrature for the anisotropic case, an exact `1F1` form for
the coherent-mean case). `κ_eff/κ = (m2/m1)/√(3π/8)`.

### 2.1 The number of components `d`

| d | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---|---|---|---|---|---|
| κ_eff/κ | 1.154701 | 1.039596 | **1.000000** | 0.980140 | 0.968246 | 0.960337 |
| Δlog10 a0 | +0.062469 | +0.016864 | 0 | −0.008712 | −0.014014 | −0.017576 |

`dκ/dd` at d = 3 = **−0.0132403**, reproducing K8 R3 to all quoted digits. `d` is the number of
spatial dimensions, so it is an integer; over integer `d` the whole image is `[−0.0356, +0.0625]`
dex (d = 1 the top, d → ∞ the bottom, d = 100 already at −0.0345). The observed +0.27 dex would
need `d ≈ 0.20` — **one fifth of a dimension.** **FAILED.**

### 2.2 Anisotropy of the covariance (volume-preserving: σ_z = 1+ε, σ_⊥ = (1+ε)^−1/2)

| ε | −0.90 | −0.50 | 0.10 | 0.20 | 0.30 | 0.50 | 1.0 | 2.0 | 5.0 | 20 | 100 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| Δlog10 a0 | +0.0168 | +0.0096 | +0.00042 | +0.00160 | +0.00339 | +0.00819 | +0.0220 | +0.0414 | +0.0577 | +0.0623 | +0.0625 |

The response is **quadratic** near ε = 0 — the linear term vanishes identically (K8 R4's "symmetric
derivative 0"); this run gives 0.0427 dex per ε², i.e. a coefficient of order 1/10 in κ units for
this volume-preserving ε, the same order as K8 R4's 1/15 (symmetric) and 1/20 (trace-fixed) under
their slightly different ε — and it **saturates**: the needle limit ε→∞ is the d = 1 value
(+0.0625 dex) and the pancake limit ε→−1 is the d = 2 value (+0.0169 dex). So anisotropy is
**always upward** and **bounded by +0.0625 dex**. Realistic ε ~ 0.1–0.3 gives +0.0004 to +0.0034
dex. This is the only channel with the right sign, the right (global, per-galaxy) character
(CL3), and a morphology correlation (T slope), and it is **4.3× short of the observed span** even
at its unphysical ceiling.

### 2.3 A coherent mean field `μ` (non-central chi₃, exact)

| μ | 0.1 | 0.2 | 0.5 | 1.0 | 2.0 | 5.0 | 10 | ∞ |
|---|---|---|---|---|---|---|---|---|
| Δκ/κ | −5.5e-7 | −8.7e-6 | −3.1e-4 | −3.6e-3 | −2.3e-2 | −6.2e-2 | −7.4e-2 | −7.86e-2 |
| Δlog10 a0 | −2.4e-7 | −3.8e-6 | −1.3e-4 | −1.6e-3 | −1.0e-2 | −2.8e-2 | −3.3e-2 | −0.0356 |

The μ² terms cancel between numerator and denominator; the leading law is exactly **−μ⁴/180**
(this run: −0.005549, −0.005529, −0.005451 at μ = 0.05, 0.1, 0.2), reproducing K8 R5's
−8.72 / −309.2 / −3615 ppm at μ = 0.2 / 0.5 / 1.0. The function is **strictly monotone decreasing**
(numeric monotone over μ ∈ [0, 10⁶]) onto the asymptote 0.460659 = the d = 1 value.

Two consequences, both fatal to the whole "external field" family:

- a coherent component (EFE, a group potential, the galaxy's own field) **lowers** a0 and never
  raises it. The observed trend needs a0_eff *higher* in the deep-potential, compact, early-type
  systems. **Sign excluded at every μ.**
- more sharply: within the dictionary, TVP-T *is* the statement `M1 = a_T = c k_B T_dS/ħ`. A
  coherent component makes the measured mean exceed the thermal value, so **`μ ≠ 0` breaks TVP-T**.
  The completion is exactly a statement that the acceleration field has no coherent part.

### 2.4 Temperature, mass, and the two thermal routes

| route | formula | Δlog10 a0 |
|---|---|---|
| Tolman, galaxy potential | Δln a0 = (V_circ/c)² | 1.1e-7 (150 km/s), 4.3e-7 (300 km/s) |
| SdS, mass inside the horizon | Δln a0 = −2GMH_Λ/c³ | −7.7e-13 (1e11 M☉), −7.7e-11 (1e13 M☉) |
| field mass / σ / coth | m2/m1 is σ-free | **0 exactly** |
| local matter temperature | Δln a0 = ½ln(T_loc/T_dS) | a0 × 5e17 at 150 km/s (T_vir/T_dS = 2.5e35) |

The de Sitter temperature is a property of the *spacetime*, not of the bound structure inside it.
The Tolman route is the only legitimate per-galaxy variation of `T_dS` and it is 10⁶ too small;
the horizon-mass route (the galaxy perturbs the cosmological horizon's surface gravity) is 10¹¹
too small. And the matter-temperature route shows the *opposite* danger: if the field's variance
coupled to the local baryon temperature at all, a0 would be 10¹⁷ times too large, so the coupling
must be suppressed below ~10⁻³⁵. **Any thermal reading of the second argument is a WALL at 10⁵–10³⁵.**

### 2.5 Density routes: the only channel with enough leverage, and it is not the TVP's

| rho | ρ/ρ_Λ | Δlog10 a0 = ½log10(ρ/ρ_Λ) |
|---|---|---|
| SPARC galaxy mean inside R_eff (Mb = 1e10, R_eff = 3 kpc) | 1.02e6 | **+3.005** |
| Milky-Way-like (220 km/s at 8 kpc) | 4.9e5 | +2.843 |
| halo at 100 kpc (M = 1e12) | 2.8e3 | +1.721 |
| cosmic mean matter today | 0.46 | −0.168 |
| cosmic mean matter at z = 1 | 3.68 | +0.283 |

`a0² = Gρc²/4` is the record's own relation, and if the ρ in it were *local* the effect would be
**+3 dex, eleven times the observed span** — excluded, and independently excluded as local by CL3
(within-galaxy fixed-effect slope −0.0065 ± 0.0061). To keep it at the observed 0.27 dex the
coupling must act on ~2e-6 of the local density while the *residual* still varies by 3.5×. That is
a screened, fine-tuned new sector, not a TVP consequence.

The fitted share **5.41** is a mass-budget constant (`Q_req = (C_law − share)M_b`), not a field. Two
readings, both dead:

- *as a density multiplier*: **+3.37 dex** on local baryons, −0.206 dex on cosmic baryons — 12×
  too strong in the first case and with no per-galaxy variation in either;
- *as a per-galaxy dark fraction* `s = ρ_dm/ρ_b` entering `a0 ∝ √s`: a 0.27-dex shift needs `s` to
  span a factor 3.5, which is observationally possible — but the **sign is wrong**. At fixed stellar
  mass a compact, high-SBeff galaxy is *more* baryon-dominated, so `s` is lower and √s predicts a
  *lower* a0_eff. The data say compact → higher a0_eff (§3, CL2). Sign excluded.

(Recorded and *not* used: 5.41 and κ_sg = 5.418514e-10 m/s² share three digits. A mass ratio and a
surface gravity in different units; coincidence.)

### 2.6 Finite sample and the fossil

| channel | number |
|---|---|
| K8 R7 finite-sample bias, N_cells = 1 / 3 / 10 / 100 | −0.0339 / −0.0113 / −0.0034 / −0.00034 dex |
| fossil `a0 ∝ H(z_form)`: z = 0.2 / 0.5 / 1 / 2 / 3 / 5 | +0.045 / +0.121 / +0.253 / +0.482 / +0.660 / +0.919 dex |

The finite-sample channel is **down only**, and 8× short even at one cell per galaxy. K5 already
excludes the *literal* single-draw reading against the RAR scatter (0.105 dex predicted vs 0.056
dex observed total), so what remains of this channel is a random per-galaxy draw with no SBeff
correlation and a one-signed bias — it cannot be the carrier of a correlated, two-sided 0.27-dex
shift.

The fossil is the most seductive: it has the right *amplitude* (0.25 dex at z_f = 1, 0.66 at z_f = 3)
and the right *sign* (early-formed → higher a0_eff). It dies twice: (i) it is **up only**, so it
predicts `a0_eff ≥ a0` for every galaxy, and the data put the lowest quartile at 0.644 a0, 3.2σ
below the floor; (ii) it requires a0 to be frozen at formation while the completion's a0 *is*
`½c√(Gρ_Λ)` **today** — the fossil is a different theory in which the completion's ρ_Λ is replaced
by ρ(z_f), and then the present-day normalisation is wrong by ≥0.12 dex for any z_f ≥ 0.5.

---

## 3 · The two walls

### 3.0 The Gibbs-state window (a lemma, not an estimate)

**For every state of the TVP field — every `d`, every covariance, every coherent mean —**

    −0.03559 ≤ Δlog10 a0 ≤ +0.06247,      i.e.   0.460659·κ_PT ≤ κ_eff ≤ 0.577350·κ_PT.

- *Lower bound, rigorous and distribution-free.* `E|A| ≤ √(E[A²])` (Cauchy–Schwarz), so
  `m2/m1 ≥ 1` for **any** law, Gaussian or not, and `κ_eff ≥ κ_PT = 0.460659`, i.e.
  `Δlog10 a0 ≥ log10(0.921318) = −0.03559`. Equality only in the degenerate limit of a field whose
  magnitude has zero variance — not a Gibbs state.
- *Upper bound.* Attained by a one-component Gaussian (`d = 1`, half-normal): `m2/m1 = √(π/2)`,
  `κ = 0.57735`, `+0.06247 dex`. A 54-point grid over `ε ∈ [−0.99, 10³]` × `μ ∈ [0, 10]` attains at
  most `+0.06250`, and only in the needle limit `ε → ∞`; no anisotropic-plus-coherent combination
  exceeds the d = 1 value. So `+0.06247` is the ceiling of the Gaussian family.

The window is **0.098 dex wide**, it is realized only by degenerate limits of the field, and the
observed anomaly is **0.271 dex** — 2.8 windows. This is why no rearrangement of the completion's
state can carry the second argument: the completion's entire state space is too small by a factor
2.8 even before the sign argument.

**Wall A (magnitude).** The Gibbs state's parameter space is `(d, shape, μ)`. Its image on a0 is
bounded: `+0.0625 ≥ Δlog10 a0 ≥ −0.0356`; the upper endpoint is the d = 1 (needle) limit, the
lower is the degenerate `m2/m1 → 1` limit (d → ∞ or μ → ∞), and both are attained only by a
degenerate field. The observed span is 0.271 dex. **Short by 4.3×.** For the *inside* of the parameter space — realistic
anisotropy ε ≤ 0.3, realistic |μ| ≤ 1 — the whole allowed range is `[−0.0016, +0.0034]` dex, i.e.
**80× short**.

**Wall B (the downward budget, and the two-knob problem).** The observed shift goes both ways:

| quartile of log10 SBeff | 1 | 2 | 3 | 4 |
|---|---|---|---|---|
| a0_eff/a0 (record, SB4 addendum) | 0.644 | 1.030 | 1.061 | 1.203 |
| Δlog10, ± se | −0.191 ± 0.060 | +0.013 ± 0.054 | +0.026 ± 0.051 | +0.080 ± 0.046 |
| z vs 1 | **−3.19** | +0.24 | +0.50 | +1.74 |

(The per-quartile standard errors are this memo's, from the 38/37/38/40 bin sizes of the
reproduction, applied to the record's central values; the record does not quote them.)

(Independently reproduced from the pinned rows: −0.199 ± 0.060, +0.008 ± 0.054, +0.036 ± 0.051,
+0.074 ± 0.046 dex; 81 of 153 galaxies, 53 %, lie below a0; the regression slope reproduces the
record's +0.1312 ± 0.0345 **exactly**, as do the T and fg slopes and the joint SBeff+lMb fit.)

Three things follow, in increasing strength.

1. The **low side** needs 0.191 dex; the window gives 0.0356 dex below a0. **5.4× over budget**, at
   3.2σ. This alone is decisive for every downward channel (coherent mean, finite sampling).
2. The **high side** needs 0.080 dex against a 0.0625 dex ceiling — 1.3× over, and the ceiling needs
   a needle. Marginal on its own, but not available at realistic ε (§2.2: 0.0034 dex at ε = 0.3).
3. The **monotone ordering** is the part that cannot be assembled at all. The reference a0 = ½c√(Gρ_Λ)
   is the *isotropic, d = 3, μ = 0* configuration. Anisotropy moves a0 **up** for both signs of ε
   (pancake +0.017, needle +0.062 — §2.2); a coherent mean moves it **down** (always negative —
   §2.3). So the two sides of
   the observed crossing are carried by *different, independent* knobs of the field state, and the
   smooth monotone rise with SBeff would require "how anisotropic is this galaxy" and "how coherent
   is its field" to be ordered together across 153 systems by one hidden variable. That is a
   conspiracy, not a mechanism.

**Therefore the second argument is not a parameter of the de Sitter Gibbs state.** D1–D5 in §6 are
the formal content; the window lemma (§3.0) is the quantitative content; items 1–2 above are the
data's refusal of every residual corner of the state space.

**What this means for the completion.** The TVP predicts a *rigid* a0 with slope identically zero
in every environmental variable. The record's 3.8σ SBeff slope is therefore a **falsifier of the
TVP read as a complete a0 sector** — the first one the completion has, and a cheap one: the
prediction is `|dlog10 a0_eff/dlog10 SBeff| < 1e-6`, and 0.1312 ± 0.0345 is measured. Either the
second argument is *not in a0* (the estimator reading, §7 P1), or the completion needs one further
ingredient (the `ρ` of `a0² = Gρc²/4` promoted to a local variable, §6 S1). Nothing in the gate
table moves: frozen v3s has a0 FITTED and this memo does not touch it.

---

## 4 · Can one dimensionless clock `θ` unify the two exponents?

The two measurements, in their own units:

- SPARC (record rows, form-B inversion): `dlog10(a0_eff/a0)/dlog10(SBeff) = +0.1312 ± 0.0345`.
- GQS1 (groups, `σ⁴ ∝ a0_eff`): `4β ln10 = 0.49984 ± 0.03417` per SD of `z(s_q)`.

### 4.1 Multiples of κ

| target | SPARC z | GQS1 z |
|---|---|---|
| κ/8 = 0.0625 | +1.99 | +12.80 |
| **κ/4 = 0.125** | **+0.18** | +10.97 |
| κ/2 = 0.25 | −3.44 | +7.31 |
| **κ = 0.5** | −10.69 | **−0.00** |
| 2κ = 1.0 | −25.18 | −14.64 |

So yes: the SPARC slope is consistent with κ/4 at 0.18σ (reproduced exactly, so the same 0.18σ),
and the group exponent with κ at 0.005σ. **But that is exactly what makes the pair suspicious: the
two datasets select *different* multiples, a factor 3.81 ± 1.04 apart** (z vs 4 = −0.18; vs 1 =
+2.71; vs 2 = +1.75). The ratio is consistent with 4 and inconsistent with 1 at 2.7σ.

### 4.2 The κ match in the groups is dimensionally forced and tests nothing

a0 must be an acceleration built from `(c, G, ρ)`. The unique combination is `κ·c√(Gρ)`; there is no
other dimensional option. So *any* theory in which a0 tracks a density has

    a0 ∝ ρ^{1/2}   ⇒   a0_eff/a0 = (ρ_eff/ρ_0)^{1/2} = e^{θ/2}  if  ρ_eff = ρ_0 e^{θ}.

The exponent 1/2 in `exp(z/2)` **is the square root of the density, i.e. is forced by dimensions**,
and `κ = 1/2` is the same 1/2 seen from the other side (`κ = 1/2` ⟺ `a0² ∝ ρ¹`). The GQS1 result
`0.49984 ± 0.03417` is therefore a **null test that every `a0 ∝ ρ^{1/2}` theory passes by
construction** — including MOND with a constant a0 and a varying baryon fraction. It is evidence
that a0_eff tracks a density through one square root. It is **not** evidence for κ = 1/2, and the
"0.01σ" is a statement about the data's precision, not about the theory.

### 4.3 The κ/4 match in SPARC has no dimensional route

Inverting §4.2: a slope of 1/8 in a0 per dex of a *surface* density requires

    a0 ∝ Σ^{1/8}   ⇔   ρ_eff ∝ Σ^{1/4},

i.e. a **fourth root of a density**, two square roots deep. The dimensional routes available are:

| route | slope in a0 per dex of Σ | z against 0.1312 |
|---|---|---|
| ρ ~ Σ (fixed scale height) | 0.500 | −10.69 |
| ρ ~ Σ^{3/2} (fixed mass, h ∝ R) | 0.750 | −17.94 |
| a0 ~ √Φ, Φ ~ Σ^{1/2} (potential, fixed mass) | 0.250 | −3.44 |
| a0 ~ Σ^{1/8} | 0.125 | +0.18 |

The measured slope is 3.4σ–18σ away from every route that the completion's own `a0 ∝ ρ^{1/2}` can
supply. **1/8 is not derivable; it is a two-number coincidence at 0.18σ.**

There is one further twist that weakens even that coincidence. The **fixed-mass** slope — the
variable CL2 identifies as the physical one, "compactness at fixed mass" — is
`SBeff +0.2302 ± 0.0571` (joint with log Mb, z = 4.0). That is 0.25 within 0.35σ and 0.125 at 1.8σ.
So the record's own joint fit moves the preferred multiple from κ/4 to **κ/2**, whose dimensional
route is the potential (0.250, z −3.44 on the raw slope but the right number at fixed mass). The
"which multiple of κ" answer is **not stable under the record's own regressions**, which is the
signature of a coincidence rather than a mechanism.

### 4.4 What a single clock would require

If `a0_eff/a0 = e^{κθ}` with one latent `θ`, then `dθ/dln SBeff = 0.1312/0.5 = 0.2624 ≈ 1/4` and
`dθ/dz(s_q) = 1` (s_q standardised). Both datasets are then projections of one variable with the
**calibration**

    θ = (1/4)ln(SBeff/S_0) = z(s_q)   ⇒   one SD of s_q  ⟺  ln(SBeff/S_0) = 4  ⟺  Δlog10 SBeff = 1.74 dex.

A factor 55 in stellar surface brightness for one standard deviation of satellite quiescence. That
number is *measured nowhere*: SPARC and the DESI groups share no objects, SBeff and s_q are not
observed in the same systems, and the whole SPARC range is only 1.9 dex (≈ 1.1 SD of the putative
clock). Per standard deviation of its *own* proxy the effect is also unequal: SPARC gives
`0.1312 × 0.764 dex = 0.100 dex = 0.231` in ln per SD, GQS1 gives 0.500 in ln per SD — a factor
2.17, i.e. the single-clock reading needs SBeff to be a 46 %-efficient proxy of θ while s_q is
100 %-efficient. That is possible, and it is **a measurement yet to be made**, not a derivation.

**Verdict for §4:** the unification is **CONDITIONAL on a new postulate plus a calibration**. It
holds numerically (κ/4 at 0.18σ, κ at 0.005σ, ratio 4 at 0.18σ) and it explains nothing: the κ is
dimensional, the κ/4 has no route, and the factor 4 is an unmeasured proxy conversion. As a
derivation it **fails**.

---

## 5 · What would produce κ *and* κ/4 from one mechanism?

Enumerating every way a single θ can give the two exponents:

1. **One exponent on a density, one exponent on a surface density.** `a0 = a0 e^{κθ}` with
   `θ = ln(ρ/ρ_0)` gives `a0 ∝ ρ^{1/2}`. To obtain `a0 ∝ Σ^{1/8}` from the same θ one needs
   `ρ ∝ Σ^{1/4}` — a fourth root with no dimensional origin (a density from a surface density is
   `ρ ~ Σ/h`, i.e. one power at fixed h, `Σ^{3/2}` at fixed mass). **No route.**
2. **Two nested square roots.** `a0² ∝ ρ_eff` with `ρ_eff ∝ √ρ` gives `a0 ∝ ρ^{1/4}`, i.e. slope
   0.25 in ρ — still not 1/8, and one square root too many for the completion. Going the other way,
   a single extra square root on the *observable* (a0 ∝ Σ^{1/4} instead of Σ^{1/2}) also gives 1/4,
   not 1/8. Nothing in the completion supplies the second root in either direction.
3. **The potential route.** `a0 ∝ √Φ` gives 0.250 at fixed mass, matching the *fixed-mass* slope
   0.2302 and not the raw 0.1312. But the normalisation is free (`Φ/c² ~ 1e-6`, so `√(Φ/Φ_ref)`
   needs `Φ_ref/c² ~ 5e-7`, an arbitrary number), and no TVP equation contains Φ. **Conditional
   numerology, not a mechanism.**
4. **A unit conversion.** The only honest "one mechanism" that reproduces both numbers is: one
   clock θ, one exponent κ, and **two different, uncalibrated proxies** — which is item 12 of the
   §0 table, i.e. a postulate plus a calibration. **This is the whole of what survives.**

There is no mechanism in TVP-1/TVP-T/TVP-2/TVP-3 that produces κ/4. The completion produces *one*
dimensionless number from one square root, and a square root cannot be quartered by any structure
in the Gibbs state.

---

## 6 · Status ledger

**DERIVED (equations, no chosen constant, in the TVP completion):**

- **D1 — rigidity, in the strong form.** `a0 = (M2/M1)(σ,shape,μ)·a_T(H_Λ)`, with `M2/M1` exactly
  σ-free and `a_T` a function of `H_Λ` alone. The environmental image of the whole state space is the
  fixed window `[−0.0356, +0.0625]` dex (§3.0), and the isotropic d = 3 state sits *inside* that
  window at 0. So the TVP predicts a0 cannot move by more than 0.098 dex between galaxies, ever —
  a null statement with a hard number attached. (§1, §3.0, §2.4)
- **D2 — the coherent-mean sign theorem.** κ_eff(μ) is strictly monotone decreasing; any coherent
  component lowers a0 and `μ ≠ 0` breaks TVP-T. (§2.3, exact `1F1`, −μ⁴/180 reproduced)
- **D3 — the anisotropy ceiling.** The response is quadratic with a vanishing linear term and
  saturates at the d = 1 value, `+0.0625 dex`. (§2.2, exact quadrature)
- **D4 — the σ/mass null.** `d ln a0/d ln σ = 0` identically. (§2.4)
- **D5 — the dimensional forcing of the group exponent.** `a0 ∝ ρ^{1/2}` is the only dimensionally
  allowed law, so the GQS1 exponent 1/2 is a null test of κ. (§4.2)

**CONDITIONAL (new postulate required; not a consequence of TVP):**

- **C1 — the clock.** `a0_eff/a0 = e^{κθ}` with θ a per-galaxy (global, per CL3) signed variable and
  `ρ_eff = ρ_Λ e^{θ}`, i.e. a **local/fossil vacuum density**. This *is* CL1's F3, and it is exactly
  one new postulate. It reproduces the group exponent by construction and the SPARC slope with one
  calibration (§4.4). **CONDITIONAL.**
- **C2 — "a0_eff ≠ a0".** The form-B inversion of a single rotation curve is not a0 unless the law
  and the mass model are exact. This is a statement about the estimator, not a theory; the record
  has screened μ-shape (0.15/0.15/0.17), M/L (gas-rich subset keeps the slope), EFE (wrong sign),
  distance, inclination, mass and acceleration. **CONDITIONAL, and the leading survivor (§7).**

**FAILED / WALL (closed here, with a number):**

- **W1** Tolman temperature: 1.1e-7 dex vs 0.27 needed. **WALL (10⁶).**
- **W2** SdS horizon mass: 7.7e-13 dex at 1e11 M☉. **WALL (10¹¹).**
- **W3** coherent mean field: wrong sign at every μ, ceiling −0.0356 dex. **FAILED.**
- **W4** field mass / σ / coth: exactly 0. **NULL.**
- **W5** number of components: d = 1 (the integer maximum) gives +0.0625 dex; 0.271 dex needs d ≈ 0.20. **FAILED.**
- **W6** anisotropy: right sign, ceiling +0.0625 dex, 4.3× short (80× for realistic ε). **WALL.**
- **W7** finite-sample / single-draw: down only, ≤0.034 dex. **FAILED (sign + magnitude).**
- **W8** local density in `a0² = Gρc²/4`: +3.0 dex, and local by construction (CL3 kills it);
  needs a 2e-6 screening. **FAILED.**
- **W9** the fitted share 5.41: not a field; +3.37 or −0.206 dex. **FAILED.**
- **W10** local matter temperature: 10³⁵ fine tuning. **FAILED.**
- **W11** fossil `H(z_form)`: up only, predicts a floor at a0 that the data violate at 3.2σ.
  **FAILED.**
- **W12** κ/4 as a derivation: no dimensional route, unit-dependent, unstable under the record's own
  joint fit (which prefers 0.25). **FAILED as derivation.**

**SPECULATIVE (recorded, not claimed):**

- **S1** a screened *local* vacuum density: `ρ_eff = ρ_Λ + ε·ρ_local` with ε ~ 2e-6, or a local
  cosmological term, giving a signed `θ`. This has the leverage (2.5 dex available at ε = 1) and can
  be two-sided, and **it is not the TVP** — it is a new sector attached to the `ρ` of
  `a0² = Gρc²/4`. No equation for ε exists in the record.
- **S2** a second square root (a0 ∝ ρ^{1/4}) from a two-stage structure, which would give κ/2 = 0.25
  rather than 0.125. Not constructed.

---

## 7 · If a candidate survives: the next falsifiable predictions

The survivors are D1 (the null) and C1/C2 (postulate / estimator). Each gives a test whose failure
is decisive.

- **P1 — the rigidity test (kills or confirms D1).** If a0 is rigid, the anomaly must live in the
  estimator: the SBeff slope must shrink when the same 153 curves are re-fit with a **3D** mass model
  or an **independent** distance, or when SBeff is measured from photometry independent of the
  mass-model prior. Concretely: re-run the SB2 MAP+Laplace fit with the distance *and* Υ fixed from
  an external catalogue (so SBeff and the fitted M/L cannot co-vary). A residual slope ≥ 0.10 dex
  per dex there falsifies every "estimator" reading and forces C1/S1. A slope → 0 confirms D1 and
  retires the anomaly. **This is the cheapest decisive test and it uses data already on disk.**
- **P2 — the anisotropy ceiling (kills W6 or promotes it).** Because the anisotropy response is
  quadratic with a vanishing linear term and a hard ceiling of +0.0625 dex, a fit of the a0_eff
  residuals on the **square** of a shape parameter (axis ratio q from the 3.6 μm images, or the
  projected ellipticity) must show (i) no linear term, (ii) a quadratic coefficient consistent with
  zero at the ≤0.003-dex level for ε ≤ 0.1, and (iii) **no system anywhere above +0.0625 dex**
  attributable to shape. A measured +0.2 dex shift in the most anisotropic systems falsifies the
  entire Gibbs-state class at once. The record's Inc control (+0.0011 ± 0.0015, n.s.) is a *linear*
  test only; the quadratic one has not been done.
- **P3 — the clock test (kills or confirms C1).** If the single-clock reading is right, a *true* age
  proxy must steepen the SPARC slope. s_q is 100 %-efficient (§4.4), so an equally clean proxy in
  galaxies — D4000_narrow, or SSFR from full spectral fitting — should give a slope approaching
  **0.217 dex per SD of that proxy** (0.5 in ln). The record's best existing proxies give 0.100 dex
  per SD (SBeff) and ~0.03–0.05 dex per SD (B−V, +0.340 ± 0.172 per mag). **If a clean age proxy
  still gives 0.10 dex per SD, the single-clock unification is dead** (the factor-2.2 efficiency
  gap would have no explanation) **and C1 survives only as a postulate with no lever.**
- **P4 — the sign reversal (the sharpest data test).** SB4 records that the one dense-environment
  subsample, Ursa Major (n = 26), has a slope of **−0.083 ± 0.059** — reversed, not significant. If
  the carrier is a *signed* clock (C1), θ is a property of the galaxy and no environment can flip
  the slope; if the carrier is an environment-coupled variable (S1), a sign flip in a cluster is
  natural. **A ≥3σ replication of the UMa reversal in a larger cluster sample (A1367, Virgo,
  Fornax) discriminates the two surviving readings** and would be the first evidence that the
  second argument is environment-*signed*, which no Gibbs-state channel and no single-clock reading
  can produce.

P1 is the test I would run first: it is decisive, it needs no new data, and it is the only one that
can retire the anomaly rather than re-describe it.

---

## 8 · Coincidences screened and rejected (recorded so they are not re-used)

| coincidence | value | why rejected |
|---|---|---|
| Q1 of the SBeff quartiles ↔ `√(Ω_m/Ω_Λ)` | 0.644 vs 0.679 (0.6σ canonical) | on the **alt** footing Ω_Λ = 1 gives 0, against an alt Q1 of 0.533 — it does not survive the second footing |
| fitted dark share 5.41 ↔ κ_sg | 5.41 vs 5.418514e-10 m/s² | a mass ratio and a surface gravity in different units; digit string only |
| `a0 = cH_0/6` | 1.091e-10 vs 9.360e-11 (17 %) | not the record's footing, and it is a different formula (H_0, not H_Λ) |
| SPARC slope ↔ κ/4 = 1/8 | 0.1312 ± 0.0345 vs 0.125 (0.18σ) | §4.3–4.4: no dimensional route, unstable under the joint fit; **recorded, not adopted** |
| fixed-mass slope ↔ κ/2 = 1/4 | 0.2302 ± 0.0571 vs 0.250 (0.35σ) | potential route only; free normalisation; **recorded, not adopted** |

---

## 9 · Scope, and what this memo does not do

- **Not a gate word.** Nothing here is adopted. `kappa = 1/2` stays **FITTED** in the frozen v3s,
  the TVP completion's gate word is unchanged, 5.41 and L\* stay FITTED, and the two footings are
  never pooled. No file outside this folder is touched.
- **Not a claim that the anomaly is fake.** The slope is 3.8σ in the record's own rows; this memo
  reproduces it exactly (+0.1312 ± 0.0345, and the T, fg and joint fits to four decimals) and
  treats it as real information. What it shows is that the anomaly is **not inside the de Sitter Gibbs
  state**.
- **Not a claim that TVP is wrong.** D1–D5 are consequences of the completion as stated. They make
  the completion *more* falsifiable (a null prediction with a 3.8σ violation), which is what a
  completion should do.
- **Reproduce:**
  `python3 cl4_moments.py` (exact moments, mpmath 40 digits) ·
  `python3 cl4_swing.py` (anchors, response table, ceilings, clock test, two-sidedness) ·
  `python3 cl4_ground.py` (independent reproduction of the record's form-B rows).
  Outputs: `cl4_ground.out`, `cl4_moments.out`, `cl4_swing.out` (all three run clean, exit 0).
- **The record reproduces exactly, and one easy error is worth recording.** The form-B inversion is
  `a0_eff/a0 = R² + R(R−1)·(g_B/a0)` with `g_B/a0 = y·ν(y)`, `ν = (1+√(1+4/y))/2` — the addendum's
  compact form `y R ν (R ν − 1)`. Writing the first form with `yN = g_N/a0` in place of `g_B/a0`
  (the natural misreading, since `yN` is the column on disk) gives slope **+0.1179 ± 0.0307**,
  scatter 0.302 dex, median 0.964; with `yν` it gives **+0.1312 ± 0.0345**, 0.339 dex, 0.961 —
  exactly SB4. The T slope (−0.0318 ± 0.0093), the fg slope (−0.2385 ± 0.1005) and the joint fit
  (+0.2302 ± 0.0571 / −0.0993 ± 0.0459) all reproduce to four decimals. The 10 % slip is recorded
  because a reader implementing the addendum will hit it; it moves no conclusion (κ/4 at 0.18σ
  either way).
