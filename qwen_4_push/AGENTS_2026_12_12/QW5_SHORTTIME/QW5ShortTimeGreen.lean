import QW5ShortTimeType

/-!
# QW5ShortTimeGreen — the Green operator of the carrier constraint, its kernel and its bounds

Lane QW5_SHORTTIME, qwen_4_push wave 2026-12-12. Information only; adopts nothing; changes no gate
word. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled.

THEORY.md's M4 in the u-form is `C_uu - 2 C_u/u = f`. Put `D = C_u/u^2`; then `D' = f/u^2`, so

    C_u(u) = u^2 (e1/u1^2 + int_{u1}^{u} f(s)/s^2 ds),      e1 = C_u(u1),

and one more integration gives the explicit GREEN KERNEL

    C(u) = c1 + e1 (u^3 - u1^3)/(3 u1^2) + int_{u1}^{u} G(u,s) f(s) ds,
    G(u,s) = (u^3 - s^3)/(3 s^2),      d_u G = u^2/s^2,   G(u,u) = 0.

Proved here:

  * `hasDerivAt_greenField`, `greenField_data`, `greenField_ode` — the Green formula SOLVES the
    constraint with the given Cauchy data for every source continuous at positive `u`.
  * `green_representation` — UNIQUENESS: every `C^2` solution with the same data and source is the
    Green formula.
  * `greenKernel_nonneg`, `greenKernel_le`, `greenKernel_abs_le`, `green_integral_bound` — the size of
    the operator: `|G(u,s)| <= (u2^2/u1^2)(u-s)` and `|int G f| <= (u2^2/u1^2)(u-u1)^2/2 . sup|f|`.
  * `slice_source_lipschitz` — the constraint's source is Lipschitz in `(Q-C)` with constant
    `eta^2/(1-p0)^2` on the cap `|p| <= p0 < 1`.
-/

noncomputable section

namespace QW5ShortTime

open Set Filter MeasureTheory
open scoped Topology

/-! ## 1 · The kernel and the Green field -/

/-- The Green kernel of the carrier constraint on `[u1,u2]`: `G(u,s) = (u^3 - s^3)/(3 s^2)`. -/
def greenKernel (u s : ℝ) : ℝ := (u ^ 3 - s ^ 3) / (3 * s ^ 2)

/-- The Green field: the carrier reconstructed from its two Cauchy data at `u1` and the source `f`,
in the split form `u^3/3 . int f/s^2 - 1/3 . int s f`. -/
def greenField (u1 c1 e1 : ℝ) (f : ℝ → ℝ) (u : ℝ) : ℝ :=
  c1 + e1 * ((u ^ 3 - u1 ^ 3) / (3 * u1 ^ 2))
    + (u ^ 3 / 3) * (∫ s in u1..u, f s / s ^ 2) - (1 / 3) * (∫ s in u1..u, s * f s)

/-! ## 2 · The Green field solves the constraint (constructive existence) -/

/-- **The Green field's derivative**, in closed form: `e1 u^2/u1^2 + u^2 int f/s^2`. -/
theorem hasDerivAt_greenField {u1 : ℝ} (hu1 : 0 < u1) {f : ℝ → ℝ}
    (hf : ∀ u, 0 < u → ContinuousAt f u) (c1 e1 : ℝ) {u : ℝ} (hu : 0 < u) :
    HasDerivAt (greenField u1 c1 e1 f)
      (e1 * u ^ 2 / u1 ^ 2 + u ^ 2 * (∫ s in u1..u, f s / s ^ 2)) u := by
  have hg : ∀ y, 0 < y → ContinuousAt (fun s : ℝ => f s / s ^ 2) y := by
    intro y hy
    exact (hf y hy).div (continuousAt_id.pow 2) (pow_ne_zero 2 hy.ne')
  have hA : HasDerivAt (fun v => ∫ s in u1..v, f s / s ^ 2) (f u / u ^ 2) u :=
    QW5Chain5.hasDerivAt_primitive_pos hg hu1 hu
  have hg2 : ∀ y, 0 < y → ContinuousAt (fun s : ℝ => s * f s) y := by
    intro y hy
    exact continuousAt_id.mul (hf y hy)
  have hB : HasDerivAt (fun v => ∫ s in u1..v, s * f s) (u * f u) u :=
    QW5Chain5.hasDerivAt_primitive_pos hg2 hu1 hu
  have h3 : HasDerivAt (fun v : ℝ => v ^ 3 / 3) (u ^ 2) u := by
    have := (hasDerivAt_pow 3 u).div_const 3
    simpa using this
  have h2 : HasDerivAt (fun v : ℝ => (v ^ 3 / 3) * (∫ s in u1..v, f s / s ^ 2))
      (u ^ 2 * (∫ s in u1..u, f s / s ^ 2) + (u ^ 3 / 3) * (f u / u ^ 2)) u :=
    h3.mul hA
  have h1 : HasDerivAt (fun v : ℝ => c1 + e1 * ((v ^ 3 - u1 ^ 3) / (3 * u1 ^ 2)))
      (e1 * (3 * u ^ 2 / (3 * u1 ^ 2))) u := by
    have hnum : HasDerivAt (fun v : ℝ => v ^ 3 - u1 ^ 3) (3 * u ^ 2) u :=
      (hasDerivAt_pow 3 u).sub_const (u1 ^ 3)
    have hdiv : HasDerivAt (fun v : ℝ => (v ^ 3 - u1 ^ 3) / (3 * u1 ^ 2))
        (3 * u ^ 2 / (3 * u1 ^ 2)) u := hnum.div_const (3 * u1 ^ 2)
    exact (hdiv.const_mul e1).const_add c1
  have h4 : HasDerivAt (fun v : ℝ => (1 / 3 : ℝ) * (∫ s in u1..v, s * f s))
      ((1 / 3) * (u * f u)) u := hB.const_mul (1 / 3)
  have h := (h1.add h2).sub h4
  have e : e1 * (3 * u ^ 2 / (3 * u1 ^ 2))
      + (u ^ 2 * (∫ s in u1..u, f s / s ^ 2) + (u ^ 3 / 3) * (f u / u ^ 2))
      - (1 / 3) * (u * f u)
      = e1 * u ^ 2 / u1 ^ 2 + u ^ 2 * (∫ s in u1..u, f s / s ^ 2) := by
    have hu0 : u ≠ 0 := hu.ne'
    field_simp
    ring
  exact h.congr_deriv e

/-- The data of the Green field: `C(u1) = c1`. -/
theorem greenField_data (u1 c1 e1 : ℝ) (f : ℝ → ℝ) :
    greenField u1 c1 e1 f u1 = c1 := by
  simp [greenField]

/-- The data of the Green field: `C_u(u1) = e1`. -/
theorem hasDerivAt_greenField_at {u1 : ℝ} (hu1 : 0 < u1) {f : ℝ → ℝ}
    (hf : ∀ u, 0 < u → ContinuousAt f u) (c1 e1 : ℝ) :
    HasDerivAt (greenField u1 c1 e1 f) e1 u1 := by
  have h := hasDerivAt_greenField hu1 hf c1 e1 hu1
  have h0 : (∫ s in u1..u1, f s / s ^ 2) = 0 := by simp
  rw [h0, mul_zero, add_zero] at h
  have e : e1 * u1 ^ 2 / u1 ^ 2 = e1 := by
    have hu1n : u1 ≠ 0 := hu1.ne'
    field_simp
  rw [e] at h
  exact h

/-- **The Green field solves the carrier constraint.** For every source continuous at positive `u`
and every Cauchy data, `C_uu - 2 C_u/u = f` on the annulus. -/
theorem greenField_ode {u1 u2 : ℝ} (hu1 : 0 < u1) {f : ℝ → ℝ}
    (hf : ∀ u, 0 < u → ContinuousAt f u) (c1 e1 : ℝ) :
    ∀ u ∈ Icc u1 u2,
      HasDerivAt (deriv (greenField u1 c1 e1 f))
        (f u + 2 * deriv (greenField u1 c1 e1 f) u / u) u := by
  intro u hu
  have hu0 : 0 < u := lt_of_lt_of_le hu1 hu.1
  have hderiv : deriv (greenField u1 c1 e1 f) =ᶠ[𝓝 u]
      fun v => e1 * v ^ 2 / u1 ^ 2 + v ^ 2 * (∫ s in u1..v, f s / s ^ 2) := by
    filter_upwards [isOpen_Ioi.mem_nhds hu0] with v hv
    exact (hasDerivAt_greenField hu1 hf c1 e1 hv).deriv
  have hg : ∀ y, 0 < y → ContinuousAt (fun s : ℝ => f s / s ^ 2) y := by
    intro y hy
    exact (hf y hy).div (continuousAt_id.pow 2) (pow_ne_zero 2 hy.ne')
  have hA : HasDerivAt (fun v => ∫ s in u1..v, f s / s ^ 2) (f u / u ^ 2) u :=
    QW5Chain5.hasDerivAt_primitive_pos hg hu1 hu0
  have h1 : HasDerivAt (fun v : ℝ => e1 * v ^ 2 / u1 ^ 2) (e1 * (2 * u) / u1 ^ 2) u := by
    have hp : HasDerivAt (fun v : ℝ => v ^ 2) (2 * u) u := by simpa using hasDerivAt_pow 2 u
    simpa [mul_div_assoc] using (hp.const_mul e1).div_const (u1 ^ 2)
  have hp2 : HasDerivAt (fun v : ℝ => v ^ 2) (2 * u) u := by simpa using hasDerivAt_pow 2 u
  have h2 : HasDerivAt (fun v : ℝ => v ^ 2 * (∫ s in u1..v, f s / s ^ 2))
      (2 * u * (∫ s in u1..u, f s / s ^ 2) + u ^ 2 * (f u / u ^ 2)) u := hp2.mul hA
  have hsum : HasDerivAt (fun v : ℝ => e1 * v ^ 2 / u1 ^ 2 + v ^ 2 * (∫ s in u1..v, f s / s ^ 2))
      (f u + 2 * (e1 * u ^ 2 / u1 ^ 2 + u ^ 2 * (∫ s in u1..u, f s / s ^ 2)) / u) u := by
    have := h1.add h2
    have e : e1 * (2 * u) / u1 ^ 2
        + (2 * u * (∫ s in u1..u, f s / s ^ 2) + u ^ 2 * (f u / u ^ 2))
        = f u + 2 * (e1 * u ^ 2 / u1 ^ 2 + u ^ 2 * (∫ s in u1..u, f s / s ^ 2)) / u := by
      field_simp
      ring
    exact this.congr_deriv e
  have hd : HasDerivAt (deriv (greenField u1 c1 e1 f))
      (f u + 2 * (e1 * u ^ 2 / u1 ^ 2 + u ^ 2 * (∫ s in u1..u, f s / s ^ 2)) / u) u :=
    hsum.congr_of_eventuallyEq hderiv
  have e2 : deriv (greenField u1 c1 e1 f) u
      = e1 * u ^ 2 / u1 ^ 2 + u ^ 2 * (∫ s in u1..u, f s / s ^ 2) :=
    (hasDerivAt_greenField hu1 hf c1 e1 hu0).deriv
  rw [e2]
  exact hd

/-! ## 3 · Uniqueness: every solution is the Green formula -/

/-- **Uniqueness.** Two `C^2` solutions of the constraint with the same source and the same Cauchy
data at `u1` agree on the annulus (QW5_CHAIN5 `constraint_green` gives a zero first derivative for
the difference; a zero derivative with equal value at `u1` gives equality). -/
theorem green_representation {u1 u2 : ℝ} (hu1 : 0 < u1) {f C : ℝ → ℝ}
    (hf : ∀ u, 0 < u → ContinuousAt f u)
    (hC : ∀ u ∈ Icc u1 u2, HasDerivAt C (deriv C u) u)
    (hode : ∀ u ∈ Icc u1 u2, HasDerivAt (deriv C) (f u + 2 * deriv C u / u) u)
    (c1 e1 : ℝ) (hc1 : C u1 = c1) (he1 : deriv C u1 = e1) :
    ∀ u ∈ Icc u1 u2, C u = greenField u1 c1 e1 f u := by
  intro u hu
  have hdeq : ∀ v ∈ Icc u1 u2, deriv C v
      = e1 * v ^ 2 / u1 ^ 2 + v ^ 2 * (∫ s in u1..v, f s / s ^ 2) := by
    intro v hv
    have h := QW5Chain5.constraint_green hu1 hode hf hv
    rw [he1] at h
    have e : v ^ 2 * (e1 / u1 ^ 2 + ∫ s in u1..v, f s / s ^ 2)
        = e1 * v ^ 2 / u1 ^ 2 + v ^ 2 * (∫ s in u1..v, f s / s ^ 2) := by
      rw [mul_add, mul_div_assoc']
      congr 1
      field_simp
    calc deriv C v = v ^ 2 * (e1 / u1 ^ 2 + ∫ s in u1..v, f s / s ^ 2) := h
      _ = e1 * v ^ 2 / u1 ^ 2 + v ^ 2 * (∫ s in u1..v, f s / s ^ 2) := e
  have hzero : ∀ v ∈ uIcc u1 u, HasDerivAt (fun w => C w - greenField u1 c1 e1 f w) 0 v := by
    intro v hv
    rw [uIcc_of_le hu.1] at hv
    have hpos : 0 < v := lt_of_lt_of_le hu1 hv.1
    have h := (hC v ⟨hv.1, le_trans hv.2 hu.2⟩).sub (hasDerivAt_greenField hu1 hf c1 e1 hpos)
    have hval : deriv C v - (e1 * v ^ 2 / u1 ^ 2 + v ^ 2 * (∫ s in u1..v, f s / s ^ 2)) = 0 := by
      rw [hdeq v ⟨hv.1, le_trans hv.2 hu.2⟩]
      ring
    rw [hval] at h
    exact h
  have h := intervalIntegral.integral_eq_sub_of_hasDerivAt hzero
    (intervalIntegrable_const : IntervalIntegrable (fun _ : ℝ => (0 : ℝ)) volume u1 u)
  rw [intervalIntegral.integral_zero] at h
  have hD1 : C u1 - greenField u1 c1 e1 f u1 = 0 := by
    rw [hc1, greenField_data]
    ring
  linarith

/-! ## 4 · Bounds on the kernel -/

theorem greenKernel_eq (u s : ℝ) (hs : s ≠ 0) :
    greenKernel u s = (u - s) * (u ^ 2 + u * s + s ^ 2) / (3 * s ^ 2) := by
  unfold greenKernel
  field_simp
  ring

theorem greenKernel_nonneg {u1 u2 u s : ℝ} (hu1 : 0 < u1) (hs : s ∈ Icc u1 u2)
    (hsu : s ≤ u) : 0 ≤ greenKernel u s := by
  have hs0 : 0 < s := lt_of_lt_of_le hu1 hs.1
  have h3 : s ^ 3 ≤ u ^ 3 := pow_le_pow_left₀ (le_of_lt hs0) hsu 3
  have hpos : (0 : ℝ) < 3 * s ^ 2 := by nlinarith [hs0]
  unfold greenKernel
  exact div_nonneg (by linarith) (le_of_lt hpos)

theorem greenKernel_le {u1 u2 u s : ℝ} (hu1 : 0 < u1) (hs : s ∈ Icc u1 u2)
    (hsu : s ≤ u) (hu : u ∈ Icc u1 u2) :
    greenKernel u s ≤ (u - s) * (u2 ^ 2 / u1 ^ 2) := by
  have hs0 : 0 < s := lt_of_lt_of_le hu1 hs.1
  have h1 : 0 ≤ u - s := by linarith
  have hu0 : 0 < u := lt_of_lt_of_le hu1 hu.1
  have hnum : u ^ 2 + u * s + s ^ 2 ≤ 3 * u ^ 2 := by
    nlinarith [hsu, hs0, hu0, mul_nonneg (le_of_lt hs0) (by linarith : (0 : ℝ) ≤ u - s)]
  have hAB : (u - s) * (u ^ 2 + u * s + s ^ 2) ≤ (u - s) * (3 * u ^ 2) :=
    mul_le_mul_of_nonneg_left hnum h1
  have hs2 : (0 : ℝ) < 3 * s ^ 2 := by nlinarith [hs0]
  have hu12 : (0 : ℝ) < 3 * u1 ^ 2 := by nlinarith [hu1]
  have hstep1 : (u - s) * (u ^ 2 + u * s + s ^ 2) / (3 * s ^ 2)
      ≤ (u - s) * (3 * u ^ 2) / (3 * s ^ 2) :=
    div_le_div_of_nonneg_right hAB (le_of_lt hs2)
  have hstep2 : (u - s) * (3 * u ^ 2) / (3 * s ^ 2)
      ≤ (u - s) * (3 * u ^ 2) / (3 * u1 ^ 2) :=
    div_le_div_of_nonneg_left (mul_nonneg h1 (by nlinarith [sq_nonneg u]))
      hu12 (by nlinarith [hs.1])
  have e1 : (u - s) * (3 * u ^ 2) / (3 * u1 ^ 2) = (u - s) * (u ^ 2 / u1 ^ 2) := by
    field_simp
  have hsq : u ^ 2 ≤ u2 ^ 2 := by nlinarith [hu.2, hu0]
  have hratio : u ^ 2 / u1 ^ 2 ≤ u2 ^ 2 / u1 ^ 2 :=
    div_le_div_of_nonneg_right hsq (by nlinarith [sq_nonneg u1])
  rw [greenKernel_eq u s (ne_of_gt hs0)]
  calc (u - s) * (u ^ 2 + u * s + s ^ 2) / (3 * s ^ 2)
      ≤ (u - s) * (3 * u ^ 2) / (3 * s ^ 2) := hstep1
    _ ≤ (u - s) * (3 * u ^ 2) / (3 * u1 ^ 2) := hstep2
    _ = (u - s) * (u ^ 2 / u1 ^ 2) := e1
    _ ≤ (u - s) * (u2 ^ 2 / u1 ^ 2) := mul_le_mul_of_nonneg_left hratio h1

theorem greenKernel_abs_le {u1 u2 u s : ℝ} (hu1 : 0 < u1) (hs : s ∈ Icc u1 u2)
    (hsu : s ≤ u) (hu : u ∈ Icc u1 u2) :
    |greenKernel u s| ≤ (u - s) * (u2 ^ 2 / u1 ^ 2) := by
  rw [abs_of_nonneg (greenKernel_nonneg hu1 hs hsu)]
  exact greenKernel_le hu1 hs hsu hu

/-- **The Green operator's size.** A source bounded by `B` produces a carrier bounded by
`(u2^2/u1^2)(u-u1)^2/2 . B`. -/
theorem green_integral_bound {u1 u2 : ℝ} (hu1 : 0 < u1) {f : ℝ → ℝ} {B : ℝ}
    (hf : ∀ u, 0 < u → ContinuousAt f u) (_hB : 0 ≤ B) (hfB : ∀ s ∈ Icc u1 u2, |f s| ≤ B)
    {u : ℝ} (hu : u ∈ Icc u1 u2) :
    |∫ s in u1..u, greenKernel u s * f s| ≤ (u2 ^ 2 / u1 ^ 2) * ((u - u1) ^ 2 / 2) * B := by
  have hu1u : u1 ≤ u := hu.1
  have hpt : ∀ s ∈ Icc u1 u, |greenKernel u s * f s| ≤ (u - s) * (u2 ^ 2 / u1 ^ 2) * B := by
    intro s hs
    have hs' : s ∈ Icc u1 u2 := ⟨hs.1, le_trans hs.2 hu.2⟩
    have hk : |greenKernel u s| ≤ (u - s) * (u2 ^ 2 / u1 ^ 2) := greenKernel_abs_le hu1 hs' hs.2 hu
    have hfs : |f s| ≤ B := hfB s hs'
    have hd : (0 : ℝ) ≤ (u - s) * (u2 ^ 2 / u1 ^ 2) :=
      mul_nonneg (by linarith [hs.2]) (div_nonneg (sq_nonneg u2) (sq_nonneg u1))
    calc |greenKernel u s * f s| = |greenKernel u s| * |f s| := abs_mul _ _
      _ ≤ ((u - s) * (u2 ^ 2 / u1 ^ 2)) * B := mul_le_mul hk hfs (abs_nonneg _) hd
  have h1 : |∫ s in u1..u, greenKernel u s * f s|
      ≤ ∫ s in u1..u, |greenKernel u s * f s| :=
    intervalIntegral.abs_integral_le_integral_abs hu1u
  have hcont : ContinuousOn (fun s : ℝ => |greenKernel u s * f s|) (uIcc u1 u) := by
    have hk : ContinuousOn (fun s : ℝ => greenKernel u s) (uIcc u1 u) := by
      have hnum : ContinuousOn (fun s : ℝ => u ^ 3 - s ^ 3) (uIcc u1 u) :=
        continuousOn_const.sub (continuousOn_id.pow 3)
      have hden : ContinuousOn (fun s : ℝ => (3 : ℝ) * s ^ 2) (uIcc u1 u) :=
        continuousOn_const.mul (continuousOn_id.pow 2)
      exact hnum.div hden (fun s hs => by
        rw [uIcc_of_le hu1u] at hs
        have hp : 0 < s := lt_of_lt_of_le hu1 hs.1
        positivity)
    refine (hk.mul ?_).abs
    intro s hs
    rw [uIcc_of_le hu1u] at hs
    exact (hf s (lt_of_lt_of_le hu1 hs.1)).continuousWithinAt
  have h2 : ∫ s in u1..u, |greenKernel u s * f s|
      ≤ ∫ s in u1..u, (u - s) * (u2 ^ 2 / u1 ^ 2) * B := by
    have hc : Continuous (fun s : ℝ => (u - s) * (u2 ^ 2 / u1 ^ 2) * B) := by fun_prop
    exact intervalIntegral.integral_mono_on hu1u hcont.intervalIntegrable
      (hc.intervalIntegrable u1 u) hpt
  have hint : ∫ s in u1..u, (u - s) = (u - u1) ^ 2 / 2 := by
    have hderiv : ∀ s ∈ uIcc u1 u, HasDerivAt (fun s : ℝ => u * s - s ^ 2 / 2) (u - s) s := by
      intro s _
      have h1 : HasDerivAt (fun s : ℝ => u * s) u s := by
        simpa using (hasDerivAt_id s).const_mul u
      have h2 : HasDerivAt (fun s : ℝ => s ^ 2 / 2) s s := by
        have := (hasDerivAt_pow 2 s).div_const 2
        simpa using this
      exact h1.sub h2
    have hc : IntervalIntegrable (fun s : ℝ => u - s) volume u1 u :=
      (by fun_prop : Continuous fun s : ℝ => u - s).intervalIntegrable u1 u
    rw [intervalIntegral.integral_eq_sub_of_hasDerivAt hderiv hc]
    ring
  have h3 : ∫ s in u1..u, (u - s) * (u2 ^ 2 / u1 ^ 2) * B
      = (u2 ^ 2 / u1 ^ 2) * ((u - u1) ^ 2 / 2) * B := by
    rw [show (fun s => (u - s) * (u2 ^ 2 / u1 ^ 2) * B)
        = (fun s => ((u2 ^ 2 / u1 ^ 2) * B) * (u - s)) by
      funext s; ring]
    rw [intervalIntegral.integral_const_mul, hint]
    ring
  calc |∫ s in u1..u, greenKernel u s * f s|
      ≤ ∫ s in u1..u, |greenKernel u s * f s| := h1
    _ ≤ ∫ s in u1..u, (u - s) * (u2 ^ 2 / u1 ^ 2) * B := h2
    _ = (u2 ^ 2 / u1 ^ 2) * ((u - u1) ^ 2 / 2) * B := h3

/-! ## 5 · The source of the constraint is Lipschitz in `Q - C` -/

/-- **The constraint's source Lipschitz constant.** With `p = x/u^2` on the cap `|p| <= p0 < 1`,
the source `f = -eta^2 x/(1-|p|)` is Lipschitz in `x = Q-C` with constant `eta^2/(1-p0)^2`. -/
theorem slice_source_lipschitz {eta p0 : ℝ} (_h0 : 0 ≤ p0) (hp0 : p0 < 1) {x1 x2 u : ℝ}
    (hu : u ≠ 0) (h1 : |x1 / u ^ 2| ≤ p0) (h2 : |x2 / u ^ 2| ≤ p0) :
    |(-eta ^ 2) * (x1 / (1 - |x1 / u ^ 2|)) - (-eta ^ 2) * (x2 / (1 - |x2 / u ^ 2|))|
      ≤ eta ^ 2 / (1 - p0) ^ 2 * |x1 - x2| := by
  have hsq : (0 : ℝ) < u ^ 2 := by positivity
  have hx1 : (1 : ℝ) - |x1 / u ^ 2| ≠ 0 := by
    intro h
    have : |x1 / u ^ 2| = 1 := by linarith
    linarith [h1, hp0]
  have hx2 : (1 : ℝ) - |x2 / u ^ 2| ≠ 0 := by
    intro h
    have : |x2 / u ^ 2| = 1 := by linarith
    linarith [h2, hp0]
  have key := slope_lipschitz (p0 := p0) (p1 := x1 / u ^ 2) (p2 := x2 / u ^ 2) _h0 hp0 h1 h2
  have step : (-eta ^ 2) * (x1 / (1 - |x1 / u ^ 2|)) - (-eta ^ 2) * (x2 / (1 - |x2 / u ^ 2|))
      = -((eta ^ 2 * u ^ 2) * ((x1 / u ^ 2) / (1 - |x1 / u ^ 2|)
          - (x2 / u ^ 2) / (1 - |x2 / u ^ 2|))) := by
    field_simp
    ring
  have e3 : |x1 / u ^ 2 - x2 / u ^ 2| = |x1 - x2| / u ^ 2 := by
    rw [show x1 / u ^ 2 - x2 / u ^ 2 = (x1 - x2) / u ^ 2 by ring, abs_div, abs_of_pos hsq]
  have hstep : (eta ^ 2 * u ^ 2) * |(x1 / u ^ 2) / (1 - |x1 / u ^ 2|)
      - (x2 / u ^ 2) / (1 - |x2 / u ^ 2|)|
      ≤ (eta ^ 2 * u ^ 2) * (|x1 / u ^ 2 - x2 / u ^ 2| / (1 - p0) ^ 2) :=
    mul_le_mul_of_nonneg_left key (by positivity)
  have e4 : (eta ^ 2 * u ^ 2) * (|x1 / u ^ 2 - x2 / u ^ 2| / (1 - p0) ^ 2)
      = eta ^ 2 / (1 - p0) ^ 2 * |x1 - x2| := by
    rw [e3]
    field_simp
  rw [step, abs_neg, abs_mul, abs_of_nonneg (by positivity : (0 : ℝ) ≤ eta ^ 2 * u ^ 2)]
  exact hstep.trans (le_of_eq e4)

#print axioms greenField_data
#print axioms hasDerivAt_greenField
#print axioms hasDerivAt_greenField_at
#print axioms greenField_ode
#print axioms green_representation
#print axioms greenKernel_le
#print axioms green_integral_bound
#print axioms slice_source_lipschitz

end QW5ShortTime

/-!
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
-/
