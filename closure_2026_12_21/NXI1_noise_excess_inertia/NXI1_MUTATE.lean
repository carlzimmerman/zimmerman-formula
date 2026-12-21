import Mathlib

/-!
# NXI1, wrong twins: the true file followed by one altered copy of each main theorem with the same proof.
Every copy named `_WRONG` must fail.

Lean certifies that the conclusions follow from the premises. It does not certify the premises.

* **P1** (postulate): Newtonian pull = mean size of `g + A` less the mean size of `A`; here `gN`, an actual integral over
  three-dimensional space.
* **P2** (postulate; `lam = 1` is a choice): each component of the noise `A` is `lam c / ħ` times a free, massless, canonical, conformally coupled field.
* **P3**: de Sitter temperature. **P4** (a choice): variance counted above the flat vacuum. **P5**: Friedmann.

Result: `kappa_lambda`, `a₀ = (lam / 2) c √(G ρ)`; `half_iff_unit_coupling`: one half is the choice `lam = 1`, no more and no less.
Section 7: with the covariant subtraction the variance is negative (`covariant_variance`), and in general `κ = 12 π √α` with `α` the free
curvature coefficient (`kappa_curvature_coefficient`). So this file certifies an implication, not a derivation of one half.
Sections 1 and 2 hold for every isotropic noise with finite mean size and finite mean inverse size, not only the Gaussian.
-/

open MeasureTheory Filter Real Set Topology

namespace NXI1

/-! ## 1. The inertia rule and its low-acceleration law, any isotropic noise -/

/-- Accelerations: ordinary three-dimensional space. -/
abbrev E := EuclideanSpace ℝ (Fin 3)

/-- Mean size of `g + A` when the noise `A` has density `w ‖A‖`. -/
noncomputable def meanSize (w : ℝ → ℝ) (g : E) : ℝ := ∫ v : E, ‖g + v‖ * w ‖v‖

/-- Premise P1, the inertia rule: Newtonian pull = mean size of `g + A` less its value at rest. -/
noncomputable def gN (w : ℝ → ℝ) (g : E) : ℝ := meanSize w g - meanSize w 0

/-- Mean inverse size of the noise. -/
noncomputable def invSize (w : ℝ → ℝ) : ℝ := ∫ v : E, ‖v‖⁻¹ * w ‖v‖

/-- What is asked of the noise: a probability density that depends on size only, with finite mean size and
finite mean inverse size. -/
structure IsNoise (w : ℝ → ℝ) : Prop where
  nonneg : ∀ r, 0 ≤ w r
  unit : ∫ v : E, w ‖v‖ = 1
  int0 : Integrable (fun v : E => w ‖v‖)
  int1 : Integrable (fun v : E => ‖v‖ * w ‖v‖)
  intInv : Integrable (fun v : E => ‖v‖⁻¹ * w ‖v‖)

variable {w : ℝ → ℝ}

lemma ae_ne_zero : ∀ᵐ v : E, v ≠ 0 := by
  have : (volume : Measure E) {(0 : E)} = 0 := measure_singleton 0
  exact compl_mem_ae_iff.2 this

lemma int_shift (hw : IsNoise w) (g : E) : Integrable (fun v : E => ‖g + v‖ * w ‖v‖) := by
  have hd : Integrable (fun v : E => ‖g‖ * w ‖v‖ + ‖v‖ * w ‖v‖) := (hw.int0.const_mul _).add hw.int1
  refine hd.mono' ?_ (ae_of_all _ fun v => ?_)
  · exact (continuous_const.add continuous_id).norm.aestronglyMeasurable.mul hw.int0.aestronglyMeasurable
  · have h0 := hw.nonneg ‖v‖
    rw [norm_mul, norm_norm, Real.norm_of_nonneg h0, ← add_mul]
    exact mul_le_mul_of_nonneg_right (norm_add_le _ _) h0

lemma meanSize_symm (g : E) : meanSize w g = ∫ v : E, ‖v - g‖ * w ‖v‖ := by
  unfold meanSize
  rw [← integral_neg_eq_self]
  refine integral_congr_ae (ae_of_all _ fun v => ?_)
  simp only [norm_neg]
  rw [show g + -v = -(v - g) by abel, norm_neg]

/-- Second difference of the norm: never negative, and at most `‖h‖² / ‖v‖`. -/
lemma second_diff {v : E} (hv : v ≠ 0) (h : E) :
    0 ≤ ‖v + h‖ + ‖v - h‖ - 2 * ‖v‖ ∧ ‖v + h‖ + ‖v - h‖ - 2 * ‖v‖ ≤ ‖h‖ ^ 2 * ‖v‖⁻¹ := by
  have hn : 0 < ‖v‖ := norm_pos_iff.2 hv
  constructor
  · have h1 : ‖(v + h) + (v - h)‖ ≤ ‖v + h‖ + ‖v - h‖ := norm_add_le _ _
    rw [show (v + h) + (v - h) = (2 : ℝ) • v by rw [two_smul]; abel, norm_smul] at h1
    simp at h1; linarith
  · have hp := parallelogram_law_with_norm ℝ v h
    have h1 : (‖v + h‖ + ‖v - h‖) ^ 2 ≤ (2 * ‖v‖ + ‖h‖ ^ 2 * ‖v‖⁻¹) ^ 2 := by
      have h2 : (2 * ‖v‖ + ‖h‖ ^ 2 * ‖v‖⁻¹) ^ 2 = 4 * (‖v‖ ^ 2 + ‖h‖ ^ 2) + (‖h‖ ^ 2 * ‖v‖⁻¹) ^ 2 := by
        field_simp; ring
      rw [h2]
      nlinarith [sq_nonneg (‖v + h‖ - ‖v - h‖), sq_nonneg (‖h‖ ^ 2 * ‖v‖⁻¹)]
    have h3 := abs_le_of_sq_le_sq h1 (by positivity)
    have h4 := (le_abs_self _).trans h3
    linarith

/-- `g_N` written with the symmetric second difference. -/
lemma gN_eq (hw : IsNoise w) (g : E) :
    gN w g = ∫ v : E, (‖v + g‖ + ‖v - g‖ - 2 * ‖v‖) / 2 * w ‖v‖ := by
  have i1 := int_shift hw g
  have i2 : Integrable (fun v : E => ‖v - g‖ * w ‖v‖) := by
    have := int_shift hw (-g)
    refine this.congr (ae_of_all _ fun v => ?_)
    simp only
    rw [show -g + v = v - g by abel]
  have i0 := hw.int1
  have e1 : (fun v : E => (‖v + g‖ + ‖v - g‖ - 2 * ‖v‖) / 2 * w ‖v‖)
      = fun v : E => (1 / 2) * (‖g + v‖ * w ‖v‖) + (1 / 2) * (‖v - g‖ * w ‖v‖) - ‖v‖ * w ‖v‖ := by
    ext v; rw [add_comm v g]; ring
  have i12 : Integrable (fun v : E => (1 / 2) * (‖g + v‖ * w ‖v‖) + (1 / 2) * (‖v - g‖ * w ‖v‖)) :=
    (i1.const_mul _).add (i2.const_mul _)
  rw [e1, integral_sub i12 i0, integral_add (i1.const_mul _) (i2.const_mul _),
    integral_const_mul, integral_const_mul, ← meanSize_symm g]
  unfold gN
  have h0 : meanSize w 0 = ∫ v : E, ‖v‖ * w ‖v‖ := by simp [meanSize]
  rw [h0]
  change meanSize w g - _ = 1 / 2 * meanSize w g + 1 / 2 * meanSize w g - _
  ring

/-- Pointwise limit of the second difference. -/
lemma second_diff_limit {v : E} (hv : v ≠ 0) {e : E} (he : ‖e‖ = 1) :
    Tendsto (fun t : ℝ => (‖v + t • e‖ + ‖v - t • e‖ - 2 * ‖v‖) / t ^ 2) (𝓝[≠] 0)
      (𝓝 (‖v‖⁻¹ - (inner ℝ e v) ^ 2 * (‖v‖⁻¹) ^ 3)) := by
  have hn : 0 < ‖v‖ := norm_pos_iff.2 hv
  set n := ‖v‖ with hndef
  set c := inner ℝ e v with hcdef
  let a : ℝ → ℝ := fun t => ‖v + t • e‖
  let b : ℝ → ℝ := fun t => ‖v - t • e‖
  have ha2 : ∀ t, a t ^ 2 = n ^ 2 + 2 * t * c + t ^ 2 := by
    intro t
    simp only [a]
    rw [norm_add_sq_real, norm_smul, he, inner_smul_right, real_inner_comm]
    simp; ring
  have hb2 : ∀ t, b t ^ 2 = n ^ 2 - 2 * t * c + t ^ 2 := by
    intro t
    simp only [b]
    rw [norm_sub_sq_real, norm_smul, he, inner_smul_right, real_inner_comm]
    simp; ring
  have ha0 : ∀ t, 0 ≤ a t := fun t => norm_nonneg _
  have hb0 : ∀ t, 0 ≤ b t := fun t => norm_nonneg _
  have hab : ∀ t, 0 < a t + b t := by
    intro t
    have := (second_diff hv (t • e)).1
    have : 2 * ‖v‖ ≤ a t + b t := by simp only [a, b]; linarith
    linarith
  let F : ℝ → ℝ := fun t => (a t + n)⁻¹ + (b t + n)⁻¹ - 8 * c ^ 2 * ((a t + b t)⁻¹ * (a t + n)⁻¹ * (b t + n)⁻¹)
  have hF : ∀ t, t ≠ 0 → (a t + b t - 2 * n) / t ^ 2 = F t := by
    intro t ht
    have h1 : 0 < a t + n := by linarith [ha0 t]
    have h2 : 0 < b t + n := by linarith [hb0 t]
    have h3 := hab t
    simp only [F]
    rw [div_eq_iff (by positivity)]
    have e1 : a t - n = (2 * t * c + t ^ 2) * (a t + n)⁻¹ := by
      rw [eq_mul_inv_iff_mul_eq₀ h1.ne']; nlinarith [ha2 t]
    have e2 : b t - n = (-(2 * t * c) + t ^ 2) * (b t + n)⁻¹ := by
      rw [eq_mul_inv_iff_mul_eq₀ h2.ne']; nlinarith [hb2 t]
    have e3 : b t - a t = -(4 * t * c) * (a t + b t)⁻¹ := by
      rw [eq_mul_inv_iff_mul_eq₀ h3.ne']; nlinarith [ha2 t, hb2 t]
    have e4 : (a t + n)⁻¹ - (b t + n)⁻¹ = (b t - a t) * ((a t + n)⁻¹ * (b t + n)⁻¹) := by
      field_simp; ring
    calc a t + b t - 2 * n = (a t - n) + (b t - n) := by ring
      _ = t ^ 2 * ((a t + n)⁻¹ + (b t + n)⁻¹) + 2 * t * c * ((a t + n)⁻¹ - (b t + n)⁻¹) := by
          rw [e1, e2]; ring
      _ = _ := by rw [e4, e3]; ring
  have hca : Continuous a := (continuous_const.add (continuous_id.smul continuous_const)).norm
  have hcb : Continuous b := (continuous_const.sub (continuous_id.smul continuous_const)).norm
  have a0 : a 0 = n := by simp [a, hndef]
  have b0 : b 0 = n := by simp [b, hndef]
  have hFc : ContinuousAt F 0 := by
    have p1 : a 0 + n ≠ 0 := by rw [a0]; positivity
    have p2 : b 0 + n ≠ 0 := by rw [b0]; positivity
    have p3 : a 0 + b 0 ≠ 0 := (hab 0).ne'
    have c1 : ContinuousAt (fun t => (a t + n)⁻¹) 0 := (hca.continuousAt.add continuousAt_const).inv₀ p1
    have c2 : ContinuousAt (fun t => (b t + n)⁻¹) 0 := (hcb.continuousAt.add continuousAt_const).inv₀ p2
    have c3 : ContinuousAt (fun t => (a t + b t)⁻¹) 0 := (hca.continuousAt.add hcb.continuousAt).inv₀ p3
    exact (c1.add c2).sub (continuousAt_const.mul ((c3.mul c1).mul c2))
  have hF0 : F 0 = n⁻¹ - c ^ 2 * n⁻¹ ^ 3 := by
    simp only [F, a0, b0]; field_simp; ring
  have hlim : Tendsto F (𝓝[≠] 0) (𝓝 (n⁻¹ - c ^ 2 * n⁻¹ ^ 3)) := by
    rw [← hF0]; exact hFc.tendsto.mono_left nhdsWithin_le_nhds
  refine hlim.congr' ?_
  filter_upwards [self_mem_nhdsWithin] with t ht
  exact (hF t ht).symm

/-- Isotropy: a squared component carries one third of the squared size. -/
lemma isotropy {h : ℝ → ℝ} (hi : Integrable (fun v : E => ‖v‖ ^ 2 * h ‖v‖)) {e : E} (he : ‖e‖ = 1) :
    ∫ v : E, (inner ℝ e v) ^ 2 * h ‖v‖ = (1 / 3) * ∫ v : E, ‖v‖ ^ 2 * h ‖v‖ := by
  let b : Fin 3 → E := fun i => EuclideanSpace.single i (1 : ℝ)
  have hb1 : ∀ i, ‖b i‖ = 1 := fun i => by simp [b]
  have hsame : ∀ i, ∫ v : E, (inner ℝ (b i) v) ^ 2 * h ‖v‖ = ∫ v : E, (inner ℝ e v) ^ 2 * h ‖v‖ := by
    intro i
    let R := (Submodule.span ℝ {b i - e})ᗮ.reflection
    have hR : R (b i) = e := Submodule.reflection_sub (by rw [hb1 i, he])
    have hm : MeasurePreserving R (volume : Measure E) volume := R.measurePreserving
    rw [← hm.integral_comp' (f := R.toMeasurableEquiv) (g := fun v : E => (inner ℝ e v) ^ 2 * h ‖v‖)]
    refine integral_congr_ae (ae_of_all _ fun v => ?_)
    change (inner ℝ (b i) v) ^ 2 * h ‖v‖ = (inner ℝ e (R v)) ^ 2 * h ‖R v‖
    rw [← hR, R.inner_map_map, R.norm_map]
  have hint : ∀ i, Integrable (fun v : E => (inner ℝ (b i) v) ^ 2 * h ‖v‖) := by
    intro i
    have hmeas : AEStronglyMeasurable (fun v : E => (inner ℝ (b i) v) ^ 2 * h ‖v‖) := by
      have h1 : AEStronglyMeasurable (fun v : E => (inner ℝ (b i) v) ^ 2 * ‖v‖⁻¹ ^ 2 * (‖v‖ ^ 2 * h ‖v‖)) := by
        refine AEStronglyMeasurable.mul ?_ hi.aestronglyMeasurable
        have : Measurable (fun v : E => (inner ℝ (b i) v) ^ 2 * ‖v‖⁻¹ ^ 2) := by fun_prop
        exact this.aestronglyMeasurable
      refine h1.congr ?_
      filter_upwards [ae_ne_zero] with v hv
      have : ‖v‖ ≠ 0 := norm_ne_zero_iff.2 hv
      field_simp
    refine hi.norm.mono' hmeas (ae_of_all _ fun v => ?_)
    rw [norm_mul, norm_mul]
    refine mul_le_mul_of_nonneg_right ?_ (norm_nonneg _)
    rw [norm_pow, norm_pow, norm_norm]
    have := norm_inner_le_norm (𝕜 := ℝ) (b i) v
    rw [hb1 i, one_mul] at this
    gcongr
  have hsum : ∫ v : E, ‖v‖ ^ 2 * h ‖v‖ = ∑ i, ∫ v : E, (inner ℝ (b i) v) ^ 2 * h ‖v‖ := by
    rw [← integral_finsetSum _ fun i _ => hint i]
    refine integral_congr_ae (ae_of_all _ fun v => ?_)
    simp only
    rw [← Finset.sum_mul]
    congr 1
    rw [EuclideanSpace.norm_sq_eq]
    refine Finset.sum_congr rfl fun i _ => ?_
    simp [b, EuclideanSpace.inner_single_left]
  rw [hsum]
  simp_rw [hsame]
  simp

/-- **Deep limit of the whole class.** For any noise of the kind above, the Newtonian pull at low acceleration is
`g² / a₀` with `1 / a₀` one third of the mean inverse size. -/
theorem class_deep_limit (hw : IsNoise w) {e : E} (he : ‖e‖ = 1) :
    Tendsto (fun t : ℝ => gN w (t • e) / t ^ 2) (𝓝[≠] 0) (𝓝 (invSize w / 3)) := by
  have hI := hw.intInv
  let F : ℝ → E → ℝ := fun t v => (‖v + t • e‖ + ‖v - t • e‖ - 2 * ‖v‖) / t ^ 2 / 2 * w ‖v‖
  let f : E → ℝ := fun v => (‖v‖⁻¹ - (inner ℝ e v) ^ 2 * (‖v‖⁻¹) ^ 3) / 2 * w ‖v‖
  have h1 : ∀ t : ℝ, gN w (t • e) / t ^ 2 = ∫ v : E, F t v := by
    intro t
    rw [gN_eq hw, div_eq_mul_inv, ← integral_mul_const]
    refine integral_congr_ae (ae_of_all _ fun v => ?_)
    simp only [F]; ring
  simp_rw [h1]
  have hmw := hw.int0.aestronglyMeasurable
  have h2 : Tendsto (fun t : ℝ => ∫ v : E, F t v) (𝓝[≠] 0) (𝓝 (∫ v : E, f v)) := by
    refine tendsto_integral_filter_of_dominated_convergence (fun v : E => ‖v‖⁻¹ * w ‖v‖) ?_ ?_ hI ?_
    · refine Eventually.of_forall fun t => ?_
      have : Continuous (fun v : E => (‖v + t • e‖ + ‖v - t • e‖ - 2 * ‖v‖) / t ^ 2 / 2) := by fun_prop
      exact this.aestronglyMeasurable.mul hmw
    · filter_upwards [self_mem_nhdsWithin] with t ht
      filter_upwards [ae_ne_zero] with v hv
      have ht' : (t : ℝ) ≠ 0 := ht
      obtain ⟨l, u⟩ := second_diff hv (t • e)
      have h0 := hw.nonneg ‖v‖
      have hn : 0 < ‖v‖ := norm_pos_iff.2 hv
      have hsq : ‖t • e‖ ^ 2 = t ^ 2 := by rw [norm_smul, he, mul_one, Real.norm_eq_abs, sq_abs]
      rw [hsq] at u
      simp only [F]
      rw [norm_mul, Real.norm_of_nonneg h0, Real.norm_of_nonneg (by positivity)]
      refine mul_le_mul_of_nonneg_right ?_ h0
      have ht2 : 0 < t ^ 2 := by positivity
      have : (‖v + t • e‖ + ‖v - t • e‖ - 2 * ‖v‖) / t ^ 2 ≤ ‖v‖⁻¹ := by
        rw [div_le_iff₀ ht2]; linarith
      have hi : 0 < ‖v‖⁻¹ := by positivity
      linarith
    · filter_upwards [ae_ne_zero] with v hv
      exact ((second_diff_limit hv he).div_const 2).mul_const _
  have h3 : ∫ v : E, f v = invSize w / 3 := by
    have hq : (fun v : E => ‖v‖ ^ 2 * ((‖v‖⁻¹) ^ 3 * w ‖v‖)) = fun v : E => ‖v‖⁻¹ * w ‖v‖ := by
      ext v
      by_cases hv : v = 0
      · simp [hv]
      · have : ‖v‖ ≠ 0 := norm_ne_zero_iff.2 hv
        field_simp
    have hi : Integrable (fun v : E => ‖v‖ ^ 2 * ((‖v‖⁻¹) ^ 3 * w ‖v‖)) := by rw [hq]; exact hI
    have hiso := isotropy (h := fun r => (r⁻¹) ^ 3 * w r) hi he
    rw [hq] at hiso
    have hic : Integrable (fun v : E => (inner ℝ e v) ^ 2 * ((‖v‖⁻¹) ^ 3 * w ‖v‖)) := by
      have hm : Measurable (fun v : E => (inner ℝ e v) ^ 2 * (‖v‖⁻¹) ^ 3) := by fun_prop
      refine hI.mono' ?_ (ae_of_all _ fun v => ?_)
      · have := hm.aestronglyMeasurable (μ := (volume : Measure E)) |>.mul hmw
        refine this.congr (ae_of_all _ fun v => ?_)
        simp only [Pi.mul_apply]; ring
      · have h0 := hw.nonneg ‖v‖
        have hle := norm_inner_le_norm (𝕜 := ℝ) e v
        rw [he, one_mul] at hle
        by_cases hv : v = 0
        · simp [hv]
        · have hn : 0 < ‖v‖ := norm_pos_iff.2 hv
          rw [norm_mul, norm_pow, Real.norm_of_nonneg (by positivity : 0 ≤ (‖v‖⁻¹) ^ 3 * w ‖v‖)]
          calc ‖inner ℝ e v‖ ^ 2 * ((‖v‖⁻¹) ^ 3 * w ‖v‖) ≤ ‖v‖ ^ 2 * ((‖v‖⁻¹) ^ 3 * w ‖v‖) := by gcongr
            _ = ‖v‖⁻¹ * w ‖v‖ := by field_simp
    have e1 : f = fun v : E => (1 / 2) * (‖v‖⁻¹ * w ‖v‖) - (1 / 2) * ((inner ℝ e v) ^ 2 * ((‖v‖⁻¹) ^ 3 * w ‖v‖)) := by
      ext v; simp only [f]; ring
    rw [e1, integral_sub (hI.const_mul _) (hic.const_mul _), integral_const_mul, integral_const_mul, hiso]
    unfold invSize; ring
  rw [← h3]; exact h2

/-! ## 2. Health, high-acceleration limit and the pull left over -/

/-- The Newtonian pull lies between zero and the total pull. -/
theorem gN_bounds (hw : IsNoise w) (g : E) : 0 ≤ gN w g ∧ gN w g ≤ ‖g‖ := by
  constructor
  · rw [gN_eq hw]
    refine integral_nonneg_of_ae ?_
    filter_upwards [ae_ne_zero] with v hv
    exact mul_nonneg (div_nonneg (second_diff hv g).1 (by norm_num)) (hw.nonneg _)
  · have i0 := int_shift hw 0
    have h : gN w g = ∫ v : E, (‖g + v‖ - ‖(0:E) + v‖) * w ‖v‖ := by
      unfold gN meanSize
      rw [← integral_sub (int_shift hw g) i0]
      refine integral_congr_ae (ae_of_all _ fun v => ?_)
      simp only; ring
    have hr : ∫ v : E, ‖g‖ * w ‖v‖ = ‖g‖ := by rw [integral_const_mul, hw.unit, mul_one]
    rw [h, ← hr]
    refine integral_mono ?_ (hw.int0.const_mul _) fun v => ?_
    · refine ((int_shift hw g).sub i0).congr (ae_of_all _ fun v => ?_)
      simp only [Pi.sub_apply]; ring
    · refine mul_le_mul_of_nonneg_right ?_ (hw.nonneg _)
      have := norm_add_le g v
      simp only [zero_add]; linarith

/-- The extra pull `t - g_N` never falls as the acceleration grows. -/
theorem pull_monotone (hw : IsNoise w) {e : E} (he : ‖e‖ = 1) : Monotone fun t : ℝ => t - gN w (t • e) := by
  intro s t hst
  have h : gN w (t • e) - gN w (s • e) = ∫ v : E, (‖t • e + v‖ - ‖s • e + v‖) * w ‖v‖ := by
    unfold gN meanSize
    rw [show ∀ a b c : ℝ, a - c - (b - c) = a - b by intros; ring,
      ← integral_sub (int_shift hw _) (int_shift hw _)]
    refine integral_congr_ae (ae_of_all _ fun v => ?_)
    simp only; ring
  have hr : ∫ v : E, (t - s) * w ‖v‖ = t - s := by rw [integral_const_mul, hw.unit, mul_one]
  have hle : gN w (t • e) - gN w (s • e) ≤ t - s := by
    rw [h, ← hr]
    refine integral_mono ?_ (hw.int0.const_mul _) fun v => ?_
    · refine ((int_shift hw (t • e)).sub (int_shift hw (s • e))).congr (ae_of_all _ fun v => ?_)
      simp only [Pi.sub_apply]; ring
    · refine mul_le_mul_of_nonneg_right ?_ (hw.nonneg _)
      have h1 := norm_sub_norm_le (t • e + v) (s • e + v)
      rw [show t • e + v - (s • e + v) = (t - s) • e by rw [sub_smul]; abel, norm_smul, he, mul_one,
        Real.norm_of_nonneg (by linarith)] at h1
      exact h1
  simp only; linarith

/-- At high acceleration the extra pull levels off at the mean size of the noise. -/
theorem pull_level (hw : IsNoise w) {e : E} (he : ‖e‖ = 1) :
    Tendsto (fun t : ℝ => t - gN w (t • e)) atTop (𝓝 (meanSize w 0)) := by
  have hmw := hw.int0.aestronglyMeasurable
  -- the size of `t e + v` less `t` tends to the component of `v` along `e`, whose mean is zero
  have hodd : ∫ v : E, inner ℝ e v * w ‖v‖ = 0 := by
    have h := integral_neg_eq_self (fun v : E => inner ℝ e v * w ‖v‖) volume
    simp only [norm_neg, inner_neg_right, neg_mul, integral_neg] at h
    linarith
  have hD : Tendsto (fun t : ℝ => ∫ v : E, (‖t • e + v‖ - t) * w ‖v‖) atTop (𝓝 (∫ v : E, inner ℝ e v * w ‖v‖)) := by
    refine tendsto_integral_filter_of_dominated_convergence (fun v : E => ‖v‖ * w ‖v‖) ?_ ?_ hw.int1 ?_
    · refine Eventually.of_forall fun t => ?_
      have : Continuous (fun v : E => ‖t • e + v‖ - t) := by fun_prop
      exact this.aestronglyMeasurable.mul hmw
    · filter_upwards [eventually_ge_atTop (0:ℝ)] with t ht
      refine ae_of_all _ fun v => ?_
      rw [norm_mul, Real.norm_of_nonneg (hw.nonneg _)]
      refine mul_le_mul_of_nonneg_right ?_ (hw.nonneg _)
      have h1 := abs_norm_sub_norm_le (t • e + v) (t • e)
      rw [add_sub_cancel_left, norm_smul, he, mul_one, Real.norm_of_nonneg ht] at h1
      rwa [Real.norm_eq_abs]
    · refine ae_of_all _ fun v => ?_
      refine Tendsto.mul_const _ ?_
      set c := inner ℝ e v with hc
      have hcn : c ^ 2 ≤ ‖v‖ ^ 2 := by
        have := abs_real_inner_le_norm e v
        rw [he, one_mul] at this
        rw [← sq_abs c]; gcongr
      have hsq : ∀ t : ℝ, ‖t • e + v‖ ^ 2 = (t + c) ^ 2 + (‖v‖ ^ 2 - c ^ 2) := by
        intro t
        rw [norm_add_sq_real, norm_smul, he, inner_smul_left, mul_one, Real.norm_eq_abs, sq_abs]
        simp; ring
      have hlow : Tendsto (fun t : ℝ => c + (‖v‖ ^ 2 - c ^ 2) * (t + c)⁻¹) atTop (𝓝 (c + (‖v‖ ^ 2 - c ^ 2) * 0)) :=
        tendsto_const_nhds.add (tendsto_const_nhds.mul
          (tendsto_inv_atTop_zero.comp (tendsto_atTop_add_const_right _ c tendsto_id)))
      rw [mul_zero, add_zero] at hlow
      refine tendsto_of_tendsto_of_tendsto_of_le_of_le' tendsto_const_nhds hlow ?_ ?_
      · filter_upwards [eventually_gt_atTop (-c)] with t ht
        have h0 : 0 ≤ t + c := by linarith
        have : t + c ≤ ‖t • e + v‖ := by
          apply le_of_sq_le_sq _ (norm_nonneg _)
          rw [hsq t]; linarith
        linarith
      · filter_upwards [eventually_gt_atTop (-c)] with t ht
        have h0 : 0 < t + c := by linarith
        have hk : 0 ≤ (‖v‖ ^ 2 - c ^ 2) * (t + c)⁻¹ := mul_nonneg (by linarith) (by positivity)
        have : ‖t • e + v‖ ≤ (t + c) + (‖v‖ ^ 2 - c ^ 2) * (t + c)⁻¹ := by
          apply le_of_sq_le_sq _ (by linarith)
          rw [hsq t]
          have h2 : (t + c) * ((‖v‖ ^ 2 - c ^ 2) * (t + c)⁻¹) = ‖v‖ ^ 2 - c ^ 2 := by field_simp
          nlinarith [sq_nonneg ((‖v‖ ^ 2 - c ^ 2) * (t + c)⁻¹)]
        linarith
  rw [hodd] at hD
  have hE : ∀ t : ℝ, t - gN w (t • e) = meanSize w 0 - ∫ v : E, (‖t • e + v‖ - t) * w ‖v‖ := by
    intro t
    have : ∫ v : E, (‖t • e + v‖ - t) * w ‖v‖ = meanSize w (t • e) - t := by
      have hr : ∫ v : E, t * w ‖v‖ = t := by rw [integral_const_mul, hw.unit, mul_one]
      have h3 : meanSize w (t • e) - t = (∫ v : E, ‖t • e + v‖ * w ‖v‖) - ∫ v : E, t * w ‖v‖ := by
        rw [hr]; rfl
      rw [h3, ← integral_sub (int_shift hw _) (hw.int0.const_mul _)]
      refine integral_congr_ae (ae_of_all _ fun v => ?_)
      simp only; ring
    rw [this]; unfold gN; ring
  simp_rw [hE]
  simpa using tendsto_const_nhds.sub hD

/-- Newton's law at high acceleration. -/
theorem newton_limit (hw : IsNoise w) {e : E} (he : ‖e‖ = 1) :
    Tendsto (fun t : ℝ => gN w (t • e) / t) atTop (𝓝 1) := by
  have h := (pull_level hw he).mul tendsto_inv_atTop_zero
  rw [mul_zero] at h
  have h2 : Tendsto (fun t : ℝ => 1 - (t - gN w (t • e)) * t⁻¹) atTop (𝓝 (1 - 0)) := tendsto_const_nhds.sub h
  rw [sub_zero] at h2
  refine h2.congr' ?_
  filter_upwards [eventually_gt_atTop (0:ℝ)] with t ht
  field_simp; ring

/-- The pull left over at high acceleration is at least one third of `a₀ = 3 / invSize`. -/
theorem level_bound (hw : IsNoise w) : 1 ≤ meanSize w 0 * invSize w := by
  have hq : ∀ x : ℝ, 0 ≤ meanSize w 0 * (x * x) + (-2) * x + invSize w := by
    intro x
    have h0 : meanSize w 0 = ∫ v : E, ‖v‖ * w ‖v‖ := by simp [meanSize]
    have e1 : meanSize w 0 * (x * x) + (-2) * x + invSize w
        = ∫ v : E, (x * x) * (‖v‖ * w ‖v‖) + (-2 * x) * w ‖v‖ + ‖v‖⁻¹ * w ‖v‖ := by
      have i12 : Integrable (fun v : E => (x * x) * (‖v‖ * w ‖v‖) + (-2 * x) * w ‖v‖) :=
        (hw.int1.const_mul _).add (hw.int0.const_mul _)
      rw [integral_add i12 hw.intInv, integral_add (hw.int1.const_mul _) (hw.int0.const_mul _),
        integral_const_mul, integral_const_mul, hw.unit, h0]
      unfold invSize; ring
    rw [e1]
    refine integral_nonneg_of_ae ?_
    filter_upwards [ae_ne_zero] with v hv
    have hn : 0 < ‖v‖ := norm_pos_iff.2 hv
    have : (x * x) * (‖v‖ * w ‖v‖) + (-2 * x) * w ‖v‖ + ‖v‖⁻¹ * w ‖v‖ = ‖v‖ * (x - ‖v‖⁻¹) ^ 2 * w ‖v‖ := by
      field_simp; ring
    simp only [Pi.zero_apply]
    rw [this]
    exact mul_nonneg (by positivity) (hw.nonneg _)
  have hd := discrim_le_zero hq
  unfold discrim at hd
  linarith

/-! ## 3. Thermal variance -/

/-- Variance of a free massless canonical field above the flat vacuum, temperature `Θ` in energy units:
one over `2 E` per mode, mode density `E² / 2π²`, occupation `1 / (e^{E/Θ} - 1)`, factor 2. -/
noncomputable def thermalVar (Θ : ℝ) : ℝ := 1 / (2 * π ^ 2) * ∫ k in Ioi (0:ℝ), k / (exp (k / Θ) - 1)

lemma int_pow_exp (n : ℕ) {b : ℝ} (hb : 0 < b) :
    IntegrableOn (fun y : ℝ => y ^ n * exp (-b * y)) (Ioi 0) := by
  have := integrableOn_rpow_mul_exp_neg_mul_rpow (s := (n:ℝ)) (p := 1) (b := b)
    (by have : (0:ℝ) ≤ n := n.cast_nonneg
        linarith) one_pos hb
  simpa [rpow_natCast] using this

lemma one_integral {b : ℝ} (hb : 0 < b) : ∫ y in Ioi (0:ℝ), y ^ 1 * exp (-b * y) = 1 / b ^ 2 := by
  have h1 := integral_rpow_mul_exp_neg_mul_Ioi (a := 2) (r := b) (by norm_num) hb
  rw [Real.Gamma_two] at h1
  have h3 : ∀ y : ℝ, y ^ 1 * exp (-b * y) = y ^ ((2:ℝ) - 1) * exp (-(b * y)) := by
    intro y
    rw [show ((2:ℝ) - 1) = ((1:ℕ):ℝ) by norm_num, rpow_natCast, neg_mul]
  simp_rw [h3]
  rw [h1, show (2:ℝ) = ((2:ℕ):ℝ) by norm_num, rpow_natCast]
  field_simp

lemma sum_exp {t : ℝ} (ht : 0 < t) : ∑' n : ℕ, exp (-((n:ℝ) + 1) * t) = 1 / (exp t - 1) := by
  have hr : exp (-t) < 1 := by rw [← exp_zero]; exact exp_lt_exp.2 (by linarith)
  have h1 : ∀ n : ℕ, exp (-((n:ℝ) + 1) * t) = exp (-t) * exp (-t) ^ n := by
    intro n; rw [← exp_nat_mul, ← exp_add]; ring_nf
  simp_rw [h1]
  rw [tsum_mul_left, tsum_geometric_of_lt_one (exp_pos _).le hr, exp_neg]
  have h2 : 0 < exp t - 1 := by have := add_one_lt_exp ht.ne'; linarith
  have h3 := exp_pos t
  have h4 : 1 - (exp t)⁻¹ ≠ 0 := by
    have : (exp t)⁻¹ < 1 := by rw [← exp_neg]; exact hr
    linarith
  field_simp

lemma zeta2_shift {a : ℝ} (ha : 0 < a) :
    HasSum (fun n : ℕ => 1 / (((n:ℝ) + 1) * a) ^ 2) (π ^ 2 / (6 * a ^ 2)) := by
  have h1 := (hasSum_nat_add_iff' (f := fun n : ℕ => (1:ℝ) / (n:ℝ) ^ 2) 1).2 hasSum_zeta_two
  have h2 := h1.mul_left (1 / a ^ 2)
  convert! h2 using 1
  · ext n; push_cast; field_simp
  · simp; field_simp

lemma bose_two {a : ℝ} (ha : 0 < a) :
    ∫ y in Ioi (0:ℝ), y / (exp (a * y) - 1) = π ^ 2 / (6 * a ^ 2) := by
  let F : ℕ → ℝ → ℝ := fun n y => y ^ 1 * exp (-(((n:ℝ) + 1) * a) * y)
  have hb : ∀ n : ℕ, 0 < ((n:ℝ) + 1) * a := fun n => by positivity
  have hint : ∀ n, Integrable (F n) (volume.restrict (Ioi 0)) := fun n => int_pow_exp 1 (hb n)
  have hnorm : ∀ n, ∫ y in Ioi (0:ℝ), ‖F n y‖ = 1 / (((n:ℝ) + 1) * a) ^ 2 := by
    intro n
    rw [← one_integral (hb n)]
    refine setIntegral_congr_fun measurableSet_Ioi fun y hy => ?_
    have hy' : (0:ℝ) < y := hy
    exact norm_of_nonneg (by positivity)
  have hS := hasSum_integral_of_summable_integral_norm hint
    (by simp_rw [hnorm]; exact (zeta2_shift ha).summable)
  have h1 : ∀ n, ∫ y in Ioi (0:ℝ), F n y = 1 / (((n:ℝ) + 1) * a) ^ 2 := fun n => one_integral (hb n)
  simp_rw [h1] at hS
  rw [← hS.unique (zeta2_shift ha)]
  refine setIntegral_congr_fun measurableSet_Ioi fun y hy => ?_
  have hy' : (0:ℝ) < y := hy
  simp only [F]
  rw [tsum_mul_left]
  have := sum_exp (mul_pos ha hy')
  have h3 : ∀ n : ℕ, exp (-(((n:ℝ) + 1) * a) * y) = exp (-((n:ℝ) + 1) * (a * y)) := by
    intro n; ring_nf
  simp_rw [h3]
  rw [this]; ring

/-- The thermal variance is `Θ² / 12`. -/
theorem thermal_variance {Θ : ℝ} (hΘ : 0 < Θ) : thermalVar Θ = Θ ^ 2 / 12 := by
  have h := bose_two (inv_pos.2 hΘ)
  unfold thermalVar
  have e : ∀ k : ℝ, k / (exp (k / Θ) - 1) = k / (exp (Θ⁻¹ * k) - 1) := fun k => by
    rw [div_eq_inv_mul k Θ]
  simp_rw [e]
  rw [h]
  have := pi_pos
  field_simp; norm_num

/-! ### The same variance from the de Sitter two-point function -/

lemma sinh_cubic : Tendsto (fun x : ℝ => (sinh x - x) / x ^ 3) (𝓝[≠] 0) (𝓝 (1 / 6)) := by
  have key : ∀ x : ℝ, |x| ≤ 1 → |sinh x - x - x ^ 3 / 6| ≤ |x| ^ 4 := by
    intro x hx
    have h1 := Real.exp_bound hx (n := 4) (by norm_num)
    have h2 := Real.exp_bound (x := -x) (by rwa [abs_neg]) (n := 4) (by norm_num)
    rw [abs_neg] at h2
    simp only [Finset.sum_range_succ, Finset.sum_range_zero] at h1 h2
    norm_num [Nat.factorial] at h1 h2
    rw [sinh_eq]
    have h4 : 0 ≤ |x| ^ 4 := by positivity
    rw [abs_le] at *
    constructor <;> nlinarith [h1.1, h1.2, h2.1, h2.2]
  rw [Metric.tendsto_nhdsWithin_nhds]
  intro ε hε
  refine ⟨min 1 ε, by positivity, fun x hx hd => ?_⟩
  have hx0 : x ≠ 0 := hx
  rw [dist_zero_right, Real.norm_eq_abs] at hd
  have h1 := key x (hd.le.trans (min_le_left _ _))
  have hp : 0 < |x| := abs_pos.2 hx0
  rw [Real.dist_eq]
  have e : (sinh x - x) / x ^ 3 - 1 / 6 = (sinh x - x - x ^ 3 / 6) / x ^ 3 := by field_simp
  rw [e, abs_div, abs_pow, div_lt_iff₀ (by positivity)]
  calc |sinh x - x - x ^ 3 / 6| ≤ |x| ^ 4 := h1
    _ = |x| * |x| ^ 3 := by ring
    _ < ε * |x| ^ 3 := by
        have : |x| < ε := hd.trans_le (min_le_right _ _)
        gcongr

lemma sinh_ratio : Tendsto (fun x : ℝ => sinh x / x) (𝓝[≠] 0) (𝓝 1) := by
  have h := (hasDerivAt_sinh 0).tendsto_slope
  simp only [cosh_zero] at h
  refine h.congr' ?_
  filter_upwards [self_mem_nhdsWithin] with x hx
  simp [slope_def_field]

lemma inv_sq_sub : Tendsto (fun x : ℝ => 1 / x ^ 2 - 1 / sinh x ^ 2) (𝓝[≠] 0) (𝓝 (1 / 3)) := by
  have h1 := sinh_cubic
  have h2 := sinh_ratio
  have h3 : Tendsto (fun x : ℝ => (sinh x - x) / x ^ 3 * (sinh x / x + 1) * ((sinh x / x) ^ 2)⁻¹) (𝓝[≠] 0)
      (𝓝 (1 / 6 * (1 + 1) * ((1:ℝ) ^ 2)⁻¹)) :=
    (h1.mul (h2.add_const 1)).mul ((h2.pow 2).inv₀ (by norm_num))
  rw [show (1:ℝ) / 6 * (1 + 1) * ((1:ℝ) ^ 2)⁻¹ = 1 / 3 by norm_num] at h3
  refine h3.congr' ?_
  filter_upwards [self_mem_nhdsWithin] with x hx
  have hx0 : x ≠ 0 := hx
  have hs : sinh x ≠ 0 := by rwa [Ne, sinh_eq_zero]
  field_simp
  ring

/-- Two-point function of a conformally coupled massless field along a resting worldline of de Sitter space, at proper
time separation `τ`, less the flat one. At coincidence it is `H² / 48π²`, the thermal variance at `T = H / 2π`. -/
theorem worldline_variance {H : ℝ} (hH : 0 < H) :
    Tendsto (fun τ : ℝ => -(H ^ 2 / (16 * π ^ 2)) / sinh (H * τ / 2) ^ 2 - -(1 / (4 * π ^ 2 * τ ^ 2))) (𝓝[≠] 0)
      (𝓝 (thermalVar (H / (2 * π)))) := by
  have hp := pi_pos
  rw [thermal_variance (by positivity)]
  have hm : Tendsto (fun τ : ℝ => H * τ / 2) (𝓝[≠] 0) (𝓝[≠] 0) := by
    refine tendsto_nhdsWithin_iff.2 ⟨?_, ?_⟩
    · have : Tendsto (fun τ : ℝ => H * τ / 2) (𝓝 0) (𝓝 (H * 0 / 2)) := by
        exact ((continuous_const.mul continuous_id).div_const 2).tendsto 0
      simp only [mul_zero, zero_div] at this
      exact this.mono_left nhdsWithin_le_nhds
    · filter_upwards [self_mem_nhdsWithin] with τ hτ
      have hτ0 : τ ≠ 0 := hτ
      have : H * τ / 2 ≠ 0 := by positivity
      exact this
  have h := (inv_sq_sub.comp hm).const_mul (H ^ 2 / (16 * π ^ 2))
  rw [show H ^ 2 / (16 * π ^ 2) * (1 / 3) = (H / (2 * π)) ^ 2 / 12 by field_simp; norm_num] at h
  refine h.congr' ?_
  filter_upwards [self_mem_nhdsWithin] with τ hτ
  have hτ0 : τ ≠ 0 := hτ
  have hs : sinh (H * τ / 2) ≠ 0 := by rw [Ne, sinh_eq_zero]; positivity
  simp only [Function.comp]
  field_simp
  ring

/-! ## 4. Gaussian noise -/

/-- Density of a three-dimensional Gaussian with variance `σ²` per component, as a function of size. -/
noncomputable def gauss (σ r : ℝ) : ℝ := (√(2 * π) * σ)⁻¹ ^ 3 * exp (-(1 / (2 * σ ^ 2)) * r ^ 2)

lemma radial (f : ℝ → ℝ) : ∫ v : E, f ‖v‖ = 4 * π * ∫ r in Ioi (0:ℝ), r ^ 2 * f r := by
  have h := integral_fun_norm_addHaar (volume : Measure E) f
  have hd : Module.finrank ℝ E = 3 := by simp
  have hb : (volume : Measure E).real (Metric.ball 0 1) = π * 4 / 3 := by
    rw [Measure.real, EuclideanSpace.volume_ball_fin_three]
    have := pi_pos
    simp; positivity
  rw [h, hd, hb]
  simp only [smul_eq_mul, nsmul_eq_mul]
  push_cast; ring

lemma radial_int (f : ℝ → ℝ) : Integrable (fun v : E => f ‖v‖) ↔ IntegrableOn (fun r : ℝ => r ^ 2 * f r) (Ioi 0) := by
  have h := integrable_fun_norm_addHaar (volume : Measure E) (f := f)
  have hd : Module.finrank ℝ E = 3 := by simp
  rw [hd] at h
  simpa using h

lemma moment_int (n : ℕ) {b : ℝ} (hb : 0 < b) : IntegrableOn (fun r : ℝ => r ^ n * exp (-b * r ^ 2)) (Ioi 0) := by
  have hn : (-1:ℝ) < n := by
    have : (0:ℝ) ≤ n := n.cast_nonneg
    linarith
  have := integrableOn_rpow_mul_exp_neg_mul_sq hb hn
  simpa [rpow_natCast] using this

lemma moment (n : ℕ) {b : ℝ} (hb : 0 < b) :
    ∫ r in Ioi (0:ℝ), r ^ n * exp (-b * r ^ 2) = b ^ (-((n:ℝ) + 1) / 2) * (1 / 2) * Gamma (((n:ℝ) + 1) / 2) := by
  have h := integral_rpow_mul_exp_neg_mul_rpow (p := 2) (q := (n:ℝ)) (b := b) two_pos
    (by have : (0:ℝ) ≤ n := n.cast_nonneg
        linarith) hb
  rw [← h]
  refine setIntegral_congr_fun measurableSet_Ioi fun r _ => ?_
  simp only [rpow_natCast]
  norm_num

lemma m1 {b : ℝ} (hb : 0 < b) : ∫ r in Ioi (0:ℝ), r ^ 1 * exp (-b * r ^ 2) = 1 / (2 * b) := by
  rw [moment 1 hb]
  have : ((1:ℕ):ℝ) + 1 = 2 := by norm_num
  rw [this, show -(2:ℝ) / 2 = -1 by norm_num, show (2:ℝ) / 2 = 1 by norm_num, Real.Gamma_one, rpow_neg_one]
  field_simp

lemma m2 {b : ℝ} (hb : 0 < b) : ∫ r in Ioi (0:ℝ), r ^ 2 * exp (-b * r ^ 2) = √π / (4 * (b * √b)) := by
  rw [moment 2 hb]
  have h1 : ((2:ℕ):ℝ) + 1 = 3 := by norm_num
  rw [h1, show (3:ℝ) / 2 = 1 / 2 + 1 by norm_num, Real.Gamma_add_one (by norm_num), Real.Gamma_one_half_eq,
    show -(3:ℝ) / 2 = -(1 + 1 / 2) by norm_num, rpow_neg hb.le, rpow_add hb, rpow_one, ← sqrt_eq_rpow]
  have := sqrt_pos.2 hb
  field_simp; norm_num

lemma m3 {b : ℝ} (hb : 0 < b) : ∫ r in Ioi (0:ℝ), r ^ 3 * exp (-b * r ^ 2) = 1 / (2 * b ^ 2) := by
  rw [moment 3 hb]
  have : ((3:ℕ):ℝ) + 1 = 4 := by norm_num
  rw [this, show -(4:ℝ) / 2 = -((2:ℕ):ℝ) by norm_num, show (4:ℝ) / 2 = 2 by norm_num, Real.Gamma_two, rpow_neg hb.le,
    rpow_natCast]
  field_simp

lemma m4 {b : ℝ} (hb : 0 < b) : ∫ r in Ioi (0:ℝ), r ^ 4 * exp (-b * r ^ 2) = 3 * √π / (8 * (b ^ 2 * √b)) := by
  rw [moment 4 hb]
  have h1 : ((4:ℕ):ℝ) + 1 = 5 := by norm_num
  rw [h1, show (5:ℝ) / 2 = (1 / 2 + 1) + 1 by norm_num, Real.Gamma_add_one (by norm_num), Real.Gamma_add_one (by norm_num),
    Real.Gamma_one_half_eq, show -(5:ℝ) / 2 = -(((2:ℕ):ℝ) + 1 / 2) by norm_num, rpow_neg hb.le, rpow_add hb, rpow_natCast,
    ← sqrt_eq_rpow]
  have := sqrt_pos.2 hb
  field_simp; norm_num

section
variable {σ : ℝ}

lemma bpos (hσ : 0 < σ) : 0 < 1 / (2 * σ ^ 2) := by positivity

lemma sqrt_b (hσ : 0 < σ) : √(1 / (2 * σ ^ 2)) = 1 / (√2 * σ) := by
  rw [sqrt_div zero_le_one, sqrt_one, sqrt_mul zero_le_two, sqrt_sq hσ.le]

lemma gauss_int_pow (hσ : 0 < σ) (n : ℕ) : IntegrableOn (fun r : ℝ => r ^ n * gauss σ r) (Ioi 0) := by
  have h := (moment_int n (bpos hσ)).const_mul ((√(2 * π) * σ)⁻¹ ^ 3)
  refine h.congr (ae_of_all _ fun r => ?_)
  unfold gauss; ring

lemma gauss_mom (n : ℕ) : ∫ r in Ioi (0:ℝ), r ^ n * gauss σ r
    = (√(2 * π) * σ)⁻¹ ^ 3 * ∫ r in Ioi (0:ℝ), r ^ n * exp (-(1 / (2 * σ ^ 2)) * r ^ 2) := by
  rw [← integral_const_mul]
  refine integral_congr_ae (ae_of_all _ fun r => ?_)
  unfold gauss; ring

lemma s2pi : √(2 * π) = √2 * √π := sqrt_mul zero_le_two _

lemma sq2 : √2 ^ 2 = 2 := sq_sqrt zero_le_two
lemma sq4 : √2 ^ 4 = 4 := by rw [show (4:ℕ) = 2 * 2 by norm_num, pow_mul, sq2]; norm_num
lemma sqpi : √π ^ 2 = π := sq_sqrt pi_pos.le

/-- The Gaussian is normalised. -/
theorem gauss_unit (hσ : 0 < σ) : ∫ v : E, gauss σ ‖v‖ = 1 := by
  rw [radial (gauss σ), gauss_mom, m2 (bpos hσ), sqrt_b hσ, s2pi]
  have h2 : 0 < √2 := by positivity
  have hp : 0 < √π := by have := pi_pos; positivity
  have e2 := sq2; have ep := sqpi
  field_simp
  nlinarith [e2, ep]

/-- Mean size of the noise at rest. -/
theorem gauss_meanSize (hσ : 0 < σ) : meanSize (gauss σ) 0 = 2 * σ * √(2 / π) := by
  have h0 : meanSize (gauss σ) 0 = ∫ v : E, (fun r => r * gauss σ r) ‖v‖ := by simp [meanSize]
  rw [h0, radial (fun r => r * gauss σ r)]
  have h1 : ∀ r : ℝ, r ^ 2 * (r * gauss σ r) = r ^ 3 * gauss σ r := fun r => by ring
  simp_rw [h1]
  rw [gauss_mom, m3 (bpos hσ), s2pi, sqrt_div zero_le_two]
  have h2 : 0 < √2 := by positivity
  have hp : 0 < √π := by have := pi_pos; positivity
  have e2 := sq2; have ep := sqpi
  field_simp
  rw [sq4, ep]

/-- Mean inverse size of the noise. -/
theorem gauss_invSize (hσ : 0 < σ) : invSize (gauss σ) = √(2 / π) / σ := by
  have h0 : invSize (gauss σ) = ∫ v : E, (fun r => r⁻¹ * gauss σ r) ‖v‖ := rfl
  rw [h0, radial (fun r => r⁻¹ * gauss σ r)]
  have h1 : ∫ r in Ioi (0:ℝ), r ^ 2 * (r⁻¹ * gauss σ r) = ∫ r in Ioi (0:ℝ), r ^ 1 * gauss σ r := by
    refine setIntegral_congr_fun measurableSet_Ioi fun r hr => ?_
    have : r ≠ 0 := ne_of_gt hr
    field_simp
  rw [h1, gauss_mom, m1 (bpos hσ), s2pi, sqrt_div zero_le_two]
  have h2 : 0 < √2 := by positivity
  have hp : 0 < √π := by have := pi_pos; positivity
  have e2 := sq2; have ep := sqpi
  field_simp
  rw [sq4, ep]

/-- Mean square size is `3 σ²`. -/
lemma gauss_sq (hσ : 0 < σ) : ∫ v : E, ‖v‖ ^ 2 * gauss σ ‖v‖ = 3 * σ ^ 2 := by
  have h0 : ∫ v : E, ‖v‖ ^ 2 * gauss σ ‖v‖ = ∫ v : E, (fun r => r ^ 2 * gauss σ r) ‖v‖ := rfl
  rw [h0, radial (fun r => r ^ 2 * gauss σ r)]
  have h1 : ∀ r : ℝ, r ^ 2 * (r ^ 2 * gauss σ r) = r ^ 4 * gauss σ r := fun r => by ring
  simp_rw [h1]
  rw [gauss_mom, m4 (bpos hσ), sqrt_b hσ, s2pi]
  have h2 : 0 < √2 := by positivity
  have hp : 0 < √π := by have := pi_pos; positivity
  have e2 := sq2; have ep := sqpi
  field_simp
  nlinarith [e2, ep]

lemma gauss_sq_int (hσ : 0 < σ) : Integrable (fun v : E => ‖v‖ ^ 2 * gauss σ ‖v‖) := by
  refine (radial_int (fun r => r ^ 2 * gauss σ r)).2 ?_
  refine (gauss_int_pow hσ 4).congr (ae_of_all _ fun r => ?_)
  simp only; ring

/-- Variance `σ²` along every direction. -/
theorem gauss_variance (hσ : 0 < σ) {e : E} (he : ‖e‖ = 1) : ∫ v : E, (inner ℝ e v) ^ 2 * gauss σ ‖v‖ = σ ^ 2 := by
  rw [isotropy (gauss_sq_int hσ) he, gauss_sq hσ]; ring

/-- The Gaussian is a noise of the class. -/
theorem gauss_isNoise (hσ : 0 < σ) : IsNoise (gauss σ) where
  nonneg r := by unfold gauss; positivity
  unit := gauss_unit hσ
  int0 := (radial_int (gauss σ)).2 (gauss_int_pow hσ 2)
  int1 := by
    refine (radial_int (fun r => r * gauss σ r)).2 ((gauss_int_pow hσ 3).congr (ae_of_all _ fun r => ?_))
    simp only; ring
  intInv := by
    refine (radial_int (fun r => r⁻¹ * gauss σ r)).2 ?_
    refine (gauss_int_pow hσ 1).congr_fun (fun r hr => ?_) measurableSet_Ioi
    have : r ≠ 0 := ne_of_gt hr
    simp only; field_simp

end

/-! ## 5. The number -/

/-- Low-acceleration law of Gaussian noise: `g_N = g² / a₀` with `a₀ = 3 σ √(π/2)`. -/
theorem gauss_deep_limit {σ : ℝ} (hσ : 0 < σ) {e : E} (he : ‖e‖ = 1) :
    Tendsto (fun t : ℝ => gN (gauss σ) (t • e) / t ^ 2) (𝓝[≠] 0) (𝓝 (1 / (3 * σ * √(π / 2)))) := by
  have h := class_deep_limit (gauss_isNoise hσ) he
  rw [gauss_invSize hσ] at h
  have e1 : √(2 / π) / σ / 3 = 1 / (3 * σ * √(π / 2)) := by
    have hp : 0 < √(π / 2) := sqrt_pos.2 (by have := pi_pos; positivity)
    have : √(2 / π) = 1 / √(π / 2) := by
      rw [one_div, ← sqrt_inv, inv_div]
    rw [this]; field_simp
  rwa [e1] at h

/-- The five premises, with the constants of nature and the coupling `lam` written out.
`P1` is the use of `gN` in the statements below; it is read as a mean over imagined copies of the universe. Two more inputs are not
in this list: the Gaussian shape sits in `gauss`, the three components in `E`. -/
structure Premises (G ρ c hbar kB H T lam σ : ℝ) : Prop where
  posG : 0 < G
  posρ : 0 < ρ
  posc : 0 < c
  posh : 0 < hbar
  posk : 0 < kB
  posH : 0 < H
  posl : 0 < lam
  posσ : 0 < σ
  /-- `P2`, `P4`: per component the noise is `lam c / ħ` times a canonical field at temperature `T`, above the flat vacuum. -/
  noise : σ ^ 2 = (lam * c / hbar) ^ 2 * thermalVar (kB * T)
  /-- `P3`: temperature of de Sitter space. -/
  temperature : T = hbar * H / (2 * π * kB)
  /-- `P5`: Friedmann's equation for the vacuum energy alone. -/
  friedmann : H ^ 2 = 8 * π * G * ρ / 3

section
variable {G ρ c hbar kB H T lam σ a0 : ℝ}

/-- `σ` in terms of `c H`: the constants `ħ` and `k_B` cancel. -/
lemma Premises.sigma_sq (P : Premises G ρ c hbar kB H T lam σ) : σ ^ 2 = lam ^ 2 * (c * H) ^ 2 / (48 * π ^ 2) := by
  have h1 := P.posh; have h2 := P.posk; have h3 := P.posH; have hp := pi_pos
  have hT : kB * T = hbar * H / (2 * π) := by rw [P.temperature]; field_simp
  rw [P.noise, hT, thermal_variance (by positivity)]
  field_simp; ring

/-- The scale of the Gaussian law under the premises. -/
lemma Premises.scale (P : Premises G ρ c hbar kB H T lam σ) : 3 * σ * √(π / 2) = lam / 2 * (c * √(G * ρ)) := by
  have hp := pi_pos
  have h1 := P.posG; have h2 := P.posρ; have h3 := P.posc; have h4 := P.posl; have h5 := P.posσ
  have hs : (3 * σ * √(π / 2)) ^ 2 = (lam / 2 * (c * √(G * ρ))) ^ 2 := by
    have e1 : (3 * σ * √(π / 2)) ^ 2 = 9 * σ ^ 2 * (π / 2) := by
      rw [mul_pow, mul_pow, sq_sqrt (by positivity)]; norm_num
    have e2 : (lam / 2 * (c * √(G * ρ))) ^ 2 = lam ^ 2 / 4 * (c ^ 2 * (G * ρ)) := by
      rw [mul_pow, mul_pow, sq_sqrt (by positivity)]; ring
    rw [e1, e2, P.sigma_sq, mul_pow c H, P.friedmann]
    field_simp; ring
  exact (pow_left_inj₀ (by positivity) (by positivity) two_ne_zero).1 hs

/-- **kappa = lam / 2.** Under the premises, `a₀` is the low-acceleration scale of the law if and only if
`a₀ = (lam / 2) c √(G ρ)`. Both directions, so the statement is not empty. -/
theorem kappa_lambda (P : Premises G ρ c hbar kB H T lam σ) {e : E} (he : ‖e‖ = 1) :
    Tendsto (fun t : ℝ => gN (gauss σ) (t • e) / t ^ 2) (𝓝[≠] 0) (𝓝 (1 / a0)) ↔ a0 = lam / 2 * (c * √(G * ρ)) := by
  have h := gauss_deep_limit P.posσ he
  rw [P.scale] at h
  constructor
  · intro h2
    have h3 := tendsto_nhds_unique h2 h
    rw [one_div, one_div] at h3
    exact inv_injective h3
  · intro h2; rw [h2]; exact h

/-- **kappa = 1/2 at unit coupling.** -/
theorem kappa_half (P : Premises G ρ c hbar kB H T 1 σ) {e : E} (he : ‖e‖ = 1) :
    Tendsto (fun t : ℝ => gN (gauss σ) (t • e) / t ^ 2) (𝓝[≠] 0) (𝓝 (1 / a0)) ↔ a0 = 1 / 2 * (c * √(G * ρ)) :=
  kappa_lambda P he

/-- One half is what unit coupling gives and nothing else: the free number has moved into `lam`. -/
theorem half_iff_unit_coupling (P : Premises G ρ c hbar kB H T lam σ) {e : E} (he : ‖e‖ = 1) :
    Tendsto (fun t : ℝ => gN (gauss σ) (t • e) / t ^ 2) (𝓝[≠] 0) (𝓝 (1 / (1 / 2 * (c * √(G * ρ))))) ↔ lam = 1 := by
  have h1 := P.posG; have h2 := P.posρ; have h3 := P.posc
  have hq : 0 < c * √(G * ρ) := by positivity
  rw [kappa_lambda P he]
  constructor
  · intro h; have := mul_right_cancel₀ hq.ne' h; linarith
  · intro h; rw [h]

/-- The premises can be met: for any positive constants and coupling there are `H`, `T`, `σ` that satisfy them. -/
theorem premises_exist {G ρ c hbar kB lam : ℝ} (hG : 0 < G) (hρ : 0 < ρ) (hc : 0 < c) (hh : 0 < hbar) (hk : 0 < kB)
    (hl : 0 < lam) : ∃ H T σ, Premises G ρ c hbar kB H T lam σ := by
  have hp := pi_pos
  set H := √(8 * π * G * ρ / 3) with hH
  have hH0 : 0 < H := sqrt_pos.2 (by positivity)
  set T := hbar * H / (2 * π * kB) with hT
  have hT0 : 0 < T := by positivity
  have hv : 0 < thermalVar (kB * T) := by rw [thermal_variance (by positivity)]; positivity
  refine ⟨H, T, √((lam * c / hbar) ^ 2 * thermalVar (kB * T)), hG, hρ, hc, hh, hk, hH0, hl, sqrt_pos.2 (by positivity), ?_, rfl, ?_⟩
  · rw [sq_sqrt (by positivity)]
  · rw [hH, sq_sqrt (by positivity)]

/-- Left-over pull at strong field, in units of `a₀`: `4 / 3π`. -/
theorem gauss_level {σ : ℝ} (hσ : 0 < σ) {e : E} (he : ‖e‖ = 1) :
    Tendsto (fun t : ℝ => t - gN (gauss σ) (t • e)) atTop (𝓝 (4 / (3 * π) * (3 * σ * √(π / 2)))) := by
  have hm : meanSize (gauss σ) 0 = 4 / (3 * π) * (3 * σ * √(π / 2)) := by
    have hp := pi_pos
    rw [gauss_meanSize hσ, sqrt_div zero_le_two, sqrt_div hp.le]
    have h2 : 0 < √2 := by positivity
    have hpp : 0 < √π := by positivity
    have e2 := sq2; have ep := sqpi
    field_simp
    nlinarith [e2, ep]
  rw [← hm]
  exact pull_level (gauss_isNoise hσ) he

end

/-! ## 6. Other readings -/

/-- Root mean square size of `g + A`. -/
noncomputable def rmsSize (w : ℝ → ℝ) (g : E) : ℝ := √(∫ v : E, ‖g + v‖ ^ 2 * w ‖v‖)

lemma rms_closed {σ : ℝ} (hσ : 0 < σ) (g : E) : rmsSize (gauss σ) g = √(‖g‖ ^ 2 + (√3 * σ) ^ 2) := by
  have hN := gauss_isNoise hσ
  have hin : Integrable (fun v : E => inner ℝ g v * gauss σ ‖v‖) := by
    refine (hN.int1.const_mul ‖g‖).mono' ?_ (ae_of_all _ fun v => ?_)
    · have : Continuous (fun v : E => inner ℝ g v) := by fun_prop
      exact this.aestronglyMeasurable.mul hN.int0.aestronglyMeasurable
    · rw [norm_mul, Real.norm_of_nonneg (hN.nonneg _), ← mul_assoc]
      exact mul_le_mul_of_nonneg_right (norm_inner_le_norm _ _) (hN.nonneg _)
  have hodd : ∫ v : E, inner ℝ g v * gauss σ ‖v‖ = 0 := by
    have h := integral_neg_eq_self (fun v : E => inner ℝ g v * gauss σ ‖v‖) volume
    simp only [norm_neg, inner_neg_right, neg_mul, integral_neg] at h
    linarith
  have h : ∫ v : E, ‖g + v‖ ^ 2 * gauss σ ‖v‖ = ‖g‖ ^ 2 + 3 * σ ^ 2 := by
    have e1 : (fun v : E => ‖g + v‖ ^ 2 * gauss σ ‖v‖)
        = fun v : E => ‖g‖ ^ 2 * gauss σ ‖v‖ + 2 * (inner ℝ g v * gauss σ ‖v‖) + ‖v‖ ^ 2 * gauss σ ‖v‖ := by
      ext v; rw [norm_add_sq_real]; ring
    have i12 : Integrable (fun v : E => ‖g‖ ^ 2 * gauss σ ‖v‖ + 2 * (inner ℝ g v * gauss σ ‖v‖)) :=
      (hN.int0.const_mul _).add (hin.const_mul _)
    rw [e1, integral_add i12 (gauss_sq_int hσ), integral_add (hN.int0.const_mul _) (hin.const_mul _),
      integral_const_mul, integral_const_mul, hN.unit, hodd, gauss_sq hσ]
    ring
  unfold rmsSize
  rw [h, mul_pow, sq_sqrt (by norm_num : (0:ℝ) ≤ 3)]

lemma sqrt_slope {m : ℝ} (hm : 0 < m) :
    Tendsto (fun t : ℝ => (√(t ^ 2 + m ^ 2) - m) / t ^ 2) (𝓝[≠] 0) (𝓝 (1 / (2 * m))) := by
  have hc : Continuous (fun t : ℝ => 1 / (√(t ^ 2 + m ^ 2) + m)) := by
    refine continuous_const.div (by fun_prop) fun t => ?_
    positivity
  have h := hc.tendsto 0
  have e0 : √((0:ℝ) ^ 2 + m ^ 2) = m := by rw [zero_pow two_ne_zero, zero_add, sqrt_sq hm.le]
  rw [e0, ← two_mul] at h
  refine (h.mono_left nhdsWithin_le_nhds).congr' ?_
  filter_upwards [self_mem_nhdsWithin] with t ht
  have ht0 : t ≠ 0 := ht
  have hs := sq_sqrt (by positivity : 0 ≤ t ^ 2 + m ^ 2)
  have hp : 0 < √(t ^ 2 + m ^ 2) + m := by positivity
  rw [div_eq_div_iff hp.ne' (by positivity)]
  nlinarith

variable {G ρ c hbar kB H T lam σ a0 : ℝ}

/-- Root mean square in place of the mean: `kappa = lam √(2 / 3π)`. -/
theorem rms_reading (P : Premises G ρ c hbar kB H T lam σ) {e : E} (he : ‖e‖ = 1) :
    Tendsto (fun t : ℝ => (rmsSize (gauss σ) (t • e) - rmsSize (gauss σ) 0) / t ^ 2) (𝓝[≠] 0) (𝓝 (1 / a0))
      ↔ a0 = lam * √(2 / (3 * π)) * (c * √(G * ρ)) := by
  have hp := pi_pos
  have h1 := P.posG; have h2 := P.posρ; have h3 := P.posc; have h4 := P.posl; have h5 := P.posσ
  have hm : 0 < √3 * σ := by positivity
  have hs : 2 * (√3 * σ) = lam * √(2 / (3 * π)) * (c * √(G * ρ)) := by
    have : (2 * (√3 * σ)) ^ 2 = (lam * √(2 / (3 * π)) * (c * √(G * ρ))) ^ 2 := by
      have e1 : (2 * (√3 * σ)) ^ 2 = 12 * σ ^ 2 := by
        rw [mul_pow, mul_pow, sq_sqrt (by norm_num : (0:ℝ) ≤ 3)]; ring
      have e2 : (lam * √(2 / (3 * π)) * (c * √(G * ρ))) ^ 2 = lam ^ 2 * (2 / (3 * π)) * (c ^ 2 * (G * ρ)) := by
        rw [mul_pow, mul_pow, mul_pow, sq_sqrt (by positivity), sq_sqrt (by positivity)]
      rw [e1, e2, P.sigma_sq, mul_pow c H, P.friedmann]
      field_simp; ring
    exact (pow_left_inj₀ (by positivity) (by positivity) two_ne_zero).1 this
  have hE : ∀ t : ℝ, (rmsSize (gauss σ) (t • e) - rmsSize (gauss σ) 0) / t ^ 2
      = (√(t ^ 2 + (√3 * σ) ^ 2) - √3 * σ) / t ^ 2 := by
    intro t
    rw [rms_closed h5, rms_closed h5, norm_smul, he, mul_one, Real.norm_eq_abs, sq_abs, norm_zero,
      zero_pow two_ne_zero, zero_add, sqrt_sq hm.le]
  simp_rw [hE]
  have h := sqrt_slope hm
  rw [hs] at h
  constructor
  · intro h6
    have h7 := tendsto_nhds_unique h6 h
    rw [one_div, one_div] at h7
    exact inv_injective h7
  · intro h6; rw [h6]; exact h

/-- That number is not one half. -/
theorem rms_not_half : √(2 / (3 * π)) ≠ 1 / 2 := by
  intro h
  have hp := pi_gt_three
  have h2 : 2 / (3 * π) = 1 / 4 := by
    have := congrArg (· ^ 2) h
    rw [sq_sqrt (by positivity)] at this
    rw [this]; norm_num
  rw [div_eq_div_iff (by positivity) (by norm_num)] at h2
  linarith

/-- The horizon's own temperature kept in place of the noise (Milgrom 1999): `kappa = 2 √(8π/3)`. -/
theorem direct_floor (P : Premises G ρ c hbar kB H T lam σ) :
    Tendsto (fun t : ℝ => (√(t ^ 2 + (c * H) ^ 2) - c * H) / t ^ 2) (𝓝[≠] 0) (𝓝 (1 / a0))
      ↔ a0 = 2 * √(8 * π / 3) * (c * √(G * ρ)) := by
  have hp := pi_pos
  have h1 := P.posG; have h2 := P.posρ; have h3 := P.posc; have h4 := P.posH
  have hm : 0 < c * H := by positivity
  have hs : 2 * (c * H) = 2 * √(8 * π / 3) * (c * √(G * ρ)) := by
    have hH : H = √(8 * π / 3) * √(G * ρ) := by
      rw [← sqrt_mul (by positivity), ← sqrt_sq h4.le, P.friedmann]; congr 1; ring
    rw [hH]; ring
  have h := sqrt_slope hm
  rw [hs] at h
  constructor
  · intro h6
    have h7 := tendsto_nhds_unique h6 h
    rw [one_div, one_div] at h7
    exact inv_injective h7
  · intro h6; rw [h6]; exact h

/-- That number is above five. -/
theorem floor_not_half : 5 < 2 * √(8 * π / 3) := by
  have hp := pi_gt_three
  have : √((5 / 2 : ℝ) ^ 2) < √(8 * π / 3) := sqrt_lt_sqrt (by positivity) (by linarith)
  rw [sqrt_sq (by norm_num)] at this
  linarith

/-! ## 7. Premise P4 is a choice as well (added after the criteria; it can only weaken the route) -/

lemma ratio_sub_one : Tendsto (fun x : ℝ => (x / sinh x - 1) / x ^ 2) (𝓝[≠] 0) (𝓝 (-(1 / 6))) := by
  have h := (sinh_cubic.mul (sinh_ratio.inv₀ one_ne_zero)).neg
  rw [show -((1:ℝ) / 6 * (1:ℝ)⁻¹) = -(1 / 6) by norm_num] at h
  refine h.congr' ?_
  filter_upwards [self_mem_nhdsWithin] with x hx
  have hx0 : x ≠ 0 := hx
  have hs : sinh x ≠ 0 := by rwa [Ne, sinh_eq_zero]
  field_simp
  ring

lemma ratio_ne_one : Tendsto (fun x : ℝ => x / sinh x) (𝓝[≠] 0) (𝓝[≠] 1) := by
  refine tendsto_nhdsWithin_iff.2 ⟨?_, ?_⟩
  · have h := sinh_ratio.inv₀ one_ne_zero
    simp only [inv_div, inv_one] at h
    exact h
  · filter_upwards [self_mem_nhdsWithin] with x hx
    have hx0 : x ≠ 0 := hx
    have hs : sinh x ≠ 0 := by rwa [Ne, sinh_eq_zero]
    intro h
    have h' : x / sinh x = 1 := h
    rw [div_eq_one_iff_eq hs] at h'
    rcases lt_or_gt_of_ne hx0 with h1 | h1
    · have := sinh_lt_self_iff.2 h1; linarith
    · have := self_lt_sinh_iff.2 h1; linarith

lemma vanVleck_sub_one :
    Tendsto (fun x : ℝ => ((x / sinh x) ^ (3 / 2 : ℝ) - 1) / x ^ 2) (𝓝[≠] 0) (𝓝 (-(1 / 4))) := by
  have hd := (Real.hasDerivAt_rpow_const (x := 1) (p := (3 / 2 : ℝ)) (Or.inl one_ne_zero)).tendsto_slope
  have h := (hd.comp ratio_ne_one).mul ratio_sub_one
  rw [one_rpow, show (3 / 2 : ℝ) * 1 * -(1 / 6) = -(1 / 4) by norm_num] at h
  refine h.congr' ?_
  filter_upwards [self_mem_nhdsWithin, ratio_ne_one.eventually self_mem_nhdsWithin] with x hx h1
  have hx0 : x ≠ 0 := hx
  have h2 : x / sinh x - 1 ≠ 0 := sub_ne_zero.2 h1
  simp only [Function.comp, slope_def_field, one_rpow]
  rw [div_mul_div_comm, mul_comm (x / sinh x - 1) (x ^ 2), mul_div_mul_right _ _ h2]

/-- The same two-point function less the covariant singular part, which is the flat form in proper time multiplied by the square
root of the Van Vleck determinant, `(H τ / sinh (H τ)) ^ (3/2)` in four-dimensional de Sitter space. The limit is **negative**,
`- H² / 24π²`: with the textbook covariant subtraction there is no noise to average. -/
theorem covariant_variance {H : ℝ} (hH : 0 < H) :
    Tendsto (fun τ : ℝ => -(H ^ 2 / (16 * π ^ 2)) / sinh (H * τ / 2) ^ 2
        - -(1 / (4 * π ^ 2 * τ ^ 2)) * (H * τ / sinh (H * τ)) ^ (3 / 2 : ℝ)) (𝓝[≠] 0) (𝓝 (-(H ^ 2 / (24 * π ^ 2)))) := by
  have hp := pi_pos
  have hm : Tendsto (fun τ : ℝ => H * τ) (𝓝[≠] 0) (𝓝[≠] 0) := by
    refine tendsto_nhdsWithin_iff.2 ⟨?_, ?_⟩
    · have : Tendsto (fun τ : ℝ => H * τ) (𝓝 0) (𝓝 (H * 0)) := (continuous_const.mul continuous_id).tendsto 0
      rw [mul_zero] at this
      exact this.mono_left nhdsWithin_le_nhds
    · filter_upwards [self_mem_nhdsWithin] with τ hτ
      have hτ0 : τ ≠ 0 := hτ
      have : H * τ ≠ 0 := by positivity
      exact this
  have h1 := worldline_variance hH
  rw [thermal_variance (by positivity)] at h1
  have h2 := (vanVleck_sub_one.comp hm).const_mul (H ^ 2 / (4 * π ^ 2))
  have h := h1.add h2
  rw [show (H / (2 * π)) ^ 2 / 12 + H ^ 2 / (4 * π ^ 2) * -(1 / 4) = -(H ^ 2 / (24 * π ^ 2)) by field_simp; norm_num] at h
  refine h.congr' ?_
  filter_upwards [self_mem_nhdsWithin] with τ hτ
  have hτ0 : τ ≠ 0 := hτ
  simp only [Function.comp]
  generalize (H * τ / sinh (H * τ)) ^ (3 / 2 : ℝ) = V
  generalize -(H ^ 2 / (16 * π ^ 2)) / sinh (H * τ / 2) ^ 2 = W
  field_simp
  ring

/-- In curved space the variance of a free field is fixed only up to a multiple of the curvature scalar, `R = 12 H²` in de Sitter
space. If the noise has variance `α R` (as an acceleration squared, `12 α (c H)²`), then `κ = 12 π √α`. So the number is that free
coefficient; no other premise is left to set it. -/
theorem kappa_curvature_coefficient {G ρ c H σ α a0 : ℝ} (hG : 0 < G) (hρ : 0 < ρ) (hc : 0 < c) (hα : 0 < α) (hσ : 0 < σ)
    (noise : σ ^ 2 = α * (12 * (c * H) ^ 2)) (friedmann : H ^ 2 = 8 * π * G * ρ / 3) {e : E} (he : ‖e‖ = 1) :
    Tendsto (fun t : ℝ => gN (gauss σ) (t • e) / t ^ 2) (𝓝[≠] 0) (𝓝 (1 / a0)) ↔ a0 = 12 * π * √α * (c * √(G * ρ)) := by
  have hp := pi_pos
  have h := gauss_deep_limit hσ he
  have hs : 3 * σ * √(π / 2) = 12 * π * √α * (c * √(G * ρ)) := by
    have hq : (3 * σ * √(π / 2)) ^ 2 = (12 * π * √α * (c * √(G * ρ))) ^ 2 := by
      have e1 : (3 * σ * √(π / 2)) ^ 2 = 9 * σ ^ 2 * (π / 2) := by
        rw [mul_pow, mul_pow, sq_sqrt (by positivity)]; norm_num
      have e2 : (12 * π * √α * (c * √(G * ρ))) ^ 2 = 144 * π ^ 2 * α * (c ^ 2 * (G * ρ)) := by
        rw [mul_pow, mul_pow, mul_pow, mul_pow, sq_sqrt hα.le, sq_sqrt (by positivity)]; norm_num
      rw [e1, e2, noise, mul_pow c H, friedmann]
      ring
    exact (pow_left_inj₀ (by positivity) (by positivity) two_ne_zero).1 hq
  rw [hs] at h
  constructor
  · intro h2
    have h3 := tendsto_nhds_unique h2 h
    rw [one_div, one_div] at h3
    exact inv_injective h3
  · intro h2; rw [h2]; exact h

/-- One half is one value of that coefficient, `α = 1 / 576π²`. -/
theorem half_iff_coefficient {α : ℝ} (hα : 0 < α) : 12 * π * √α = 1 / 2 ↔ α = 1 / (576 * π ^ 2) := by
  have hp := pi_pos
  constructor
  · intro h
    have h2 : (12 * π * √α) ^ 2 = (1 / 2) ^ 2 := by rw [h]
    rw [mul_pow, sq_sqrt hα.le] at h2
    field_simp at h2 ⊢
    linarith
  · intro h
    have h2 : √α = 1 / (24 * π) := by
      rw [h, show 1 / (576 * π ^ 2) = (1 / (24 * π)) ^ 2 by ring, sqrt_sq (by positivity)]
    rw [h2]; field_simp; norm_num

/-! ## Wrong twins -/

theorem class_deep_limit_WRONG (hw : IsNoise w) {e : E} (he : ‖e‖ = 1) :
    Tendsto (fun t : ℝ => gN w (t • e) / t ^ 2) (𝓝[≠] 0) (𝓝 (invSize w / 2)) := by
  have hI := hw.intInv
  let F : ℝ → E → ℝ := fun t v => (‖v + t • e‖ + ‖v - t • e‖ - 2 * ‖v‖) / t ^ 2 / 2 * w ‖v‖
  let f : E → ℝ := fun v => (‖v‖⁻¹ - (inner ℝ e v) ^ 2 * (‖v‖⁻¹) ^ 3) / 2 * w ‖v‖
  have h1 : ∀ t : ℝ, gN w (t • e) / t ^ 2 = ∫ v : E, F t v := by
    intro t
    rw [gN_eq hw, div_eq_mul_inv, ← integral_mul_const]
    refine integral_congr_ae (ae_of_all _ fun v => ?_)
    simp only [F]; ring
  simp_rw [h1]
  have hmw := hw.int0.aestronglyMeasurable
  have h2 : Tendsto (fun t : ℝ => ∫ v : E, F t v) (𝓝[≠] 0) (𝓝 (∫ v : E, f v)) := by
    refine tendsto_integral_filter_of_dominated_convergence (fun v : E => ‖v‖⁻¹ * w ‖v‖) ?_ ?_ hI ?_
    · refine Eventually.of_forall fun t => ?_
      have : Continuous (fun v : E => (‖v + t • e‖ + ‖v - t • e‖ - 2 * ‖v‖) / t ^ 2 / 2) := by fun_prop
      exact this.aestronglyMeasurable.mul hmw
    · filter_upwards [self_mem_nhdsWithin] with t ht
      filter_upwards [ae_ne_zero] with v hv
      have ht' : (t : ℝ) ≠ 0 := ht
      obtain ⟨l, u⟩ := second_diff hv (t • e)
      have h0 := hw.nonneg ‖v‖
      have hn : 0 < ‖v‖ := norm_pos_iff.2 hv
      have hsq : ‖t • e‖ ^ 2 = t ^ 2 := by rw [norm_smul, he, mul_one, Real.norm_eq_abs, sq_abs]
      rw [hsq] at u
      simp only [F]
      rw [norm_mul, Real.norm_of_nonneg h0, Real.norm_of_nonneg (by positivity)]
      refine mul_le_mul_of_nonneg_right ?_ h0
      have ht2 : 0 < t ^ 2 := by positivity
      have : (‖v + t • e‖ + ‖v - t • e‖ - 2 * ‖v‖) / t ^ 2 ≤ ‖v‖⁻¹ := by
        rw [div_le_iff₀ ht2]; linarith
      have hi : 0 < ‖v‖⁻¹ := by positivity
      linarith
    · filter_upwards [ae_ne_zero] with v hv
      exact ((second_diff_limit hv he).div_const 2).mul_const _
  have h3 : ∫ v : E, f v = invSize w / 3 := by
    have hq : (fun v : E => ‖v‖ ^ 2 * ((‖v‖⁻¹) ^ 3 * w ‖v‖)) = fun v : E => ‖v‖⁻¹ * w ‖v‖ := by
      ext v
      by_cases hv : v = 0
      · simp [hv]
      · have : ‖v‖ ≠ 0 := norm_ne_zero_iff.2 hv
        field_simp
    have hi : Integrable (fun v : E => ‖v‖ ^ 2 * ((‖v‖⁻¹) ^ 3 * w ‖v‖)) := by rw [hq]; exact hI
    have hiso := isotropy (h := fun r => (r⁻¹) ^ 3 * w r) hi he
    rw [hq] at hiso
    have hic : Integrable (fun v : E => (inner ℝ e v) ^ 2 * ((‖v‖⁻¹) ^ 3 * w ‖v‖)) := by
      have hm : Measurable (fun v : E => (inner ℝ e v) ^ 2 * (‖v‖⁻¹) ^ 3) := by fun_prop
      refine hI.mono' ?_ (ae_of_all _ fun v => ?_)
      · have := hm.aestronglyMeasurable (μ := (volume : Measure E)) |>.mul hmw
        refine this.congr (ae_of_all _ fun v => ?_)
        simp only [Pi.mul_apply]; ring
      · have h0 := hw.nonneg ‖v‖
        have hle := norm_inner_le_norm (𝕜 := ℝ) e v
        rw [he, one_mul] at hle
        by_cases hv : v = 0
        · simp [hv]
        · have hn : 0 < ‖v‖ := norm_pos_iff.2 hv
          rw [norm_mul, norm_pow, Real.norm_of_nonneg (by positivity : 0 ≤ (‖v‖⁻¹) ^ 3 * w ‖v‖)]
          calc ‖inner ℝ e v‖ ^ 2 * ((‖v‖⁻¹) ^ 3 * w ‖v‖) ≤ ‖v‖ ^ 2 * ((‖v‖⁻¹) ^ 3 * w ‖v‖) := by gcongr
            _ = ‖v‖⁻¹ * w ‖v‖ := by field_simp
    have e1 : f = fun v : E => (1 / 2) * (‖v‖⁻¹ * w ‖v‖) - (1 / 2) * ((inner ℝ e v) ^ 2 * ((‖v‖⁻¹) ^ 3 * w ‖v‖)) := by
      ext v; simp only [f]; ring
    rw [e1, integral_sub (hI.const_mul _) (hic.const_mul _), integral_const_mul, integral_const_mul, hiso]
    unfold invSize; ring
  rw [← h3]; exact h2

theorem gN_bounds_WRONG (hw : IsNoise w) (g : E) : 0 ≤ gN w g ∧ gN w g ≤ ‖g‖ / 2 := by
  constructor
  · rw [gN_eq hw]
    refine integral_nonneg_of_ae ?_
    filter_upwards [ae_ne_zero] with v hv
    exact mul_nonneg (div_nonneg (second_diff hv g).1 (by norm_num)) (hw.nonneg _)
  · have i0 := int_shift hw 0
    have h : gN w g = ∫ v : E, (‖g + v‖ - ‖(0:E) + v‖) * w ‖v‖ := by
      unfold gN meanSize
      rw [← integral_sub (int_shift hw g) i0]
      refine integral_congr_ae (ae_of_all _ fun v => ?_)
      simp only; ring
    have hr : ∫ v : E, ‖g‖ * w ‖v‖ = ‖g‖ := by rw [integral_const_mul, hw.unit, mul_one]
    rw [h, ← hr]
    refine integral_mono ?_ (hw.int0.const_mul _) fun v => ?_
    · refine ((int_shift hw g).sub i0).congr (ae_of_all _ fun v => ?_)
      simp only [Pi.sub_apply]; ring
    · refine mul_le_mul_of_nonneg_right ?_ (hw.nonneg _)
      have := norm_add_le g v
      simp only [zero_add]; linarith

theorem pull_monotone_WRONG (hw : IsNoise w) {e : E} (he : ‖e‖ = 1) : Monotone fun t : ℝ => gN w (t • e) - t := by
  intro s t hst
  have h : gN w (t • e) - gN w (s • e) = ∫ v : E, (‖t • e + v‖ - ‖s • e + v‖) * w ‖v‖ := by
    unfold gN meanSize
    rw [show ∀ a b c : ℝ, a - c - (b - c) = a - b by intros; ring,
      ← integral_sub (int_shift hw _) (int_shift hw _)]
    refine integral_congr_ae (ae_of_all _ fun v => ?_)
    simp only; ring
  have hr : ∫ v : E, (t - s) * w ‖v‖ = t - s := by rw [integral_const_mul, hw.unit, mul_one]
  have hle : gN w (t • e) - gN w (s • e) ≤ t - s := by
    rw [h, ← hr]
    refine integral_mono ?_ (hw.int0.const_mul _) fun v => ?_
    · refine ((int_shift hw (t • e)).sub (int_shift hw (s • e))).congr (ae_of_all _ fun v => ?_)
      simp only [Pi.sub_apply]; ring
    · refine mul_le_mul_of_nonneg_right ?_ (hw.nonneg _)
      have h1 := norm_sub_norm_le (t • e + v) (s • e + v)
      rw [show t • e + v - (s • e + v) = (t - s) • e by rw [sub_smul]; abel, norm_smul, he, mul_one,
        Real.norm_of_nonneg (by linarith)] at h1
      exact h1
  simp only; linarith

theorem pull_level_WRONG (hw : IsNoise w) {e : E} (he : ‖e‖ = 1) :
    Tendsto (fun t : ℝ => t - gN w (t • e)) atTop (𝓝 (2 * meanSize w 0)) := by
  have hmw := hw.int0.aestronglyMeasurable
  -- the size of `t e + v` less `t` tends to the component of `v` along `e`, whose mean is zero
  have hodd : ∫ v : E, inner ℝ e v * w ‖v‖ = 0 := by
    have h := integral_neg_eq_self (fun v : E => inner ℝ e v * w ‖v‖) volume
    simp only [norm_neg, inner_neg_right, neg_mul, integral_neg] at h
    linarith
  have hD : Tendsto (fun t : ℝ => ∫ v : E, (‖t • e + v‖ - t) * w ‖v‖) atTop (𝓝 (∫ v : E, inner ℝ e v * w ‖v‖)) := by
    refine tendsto_integral_filter_of_dominated_convergence (fun v : E => ‖v‖ * w ‖v‖) ?_ ?_ hw.int1 ?_
    · refine Eventually.of_forall fun t => ?_
      have : Continuous (fun v : E => ‖t • e + v‖ - t) := by fun_prop
      exact this.aestronglyMeasurable.mul hmw
    · filter_upwards [eventually_ge_atTop (0:ℝ)] with t ht
      refine ae_of_all _ fun v => ?_
      rw [norm_mul, Real.norm_of_nonneg (hw.nonneg _)]
      refine mul_le_mul_of_nonneg_right ?_ (hw.nonneg _)
      have h1 := abs_norm_sub_norm_le (t • e + v) (t • e)
      rw [add_sub_cancel_left, norm_smul, he, mul_one, Real.norm_of_nonneg ht] at h1
      rwa [Real.norm_eq_abs]
    · refine ae_of_all _ fun v => ?_
      refine Tendsto.mul_const _ ?_
      set c := inner ℝ e v with hc
      have hcn : c ^ 2 ≤ ‖v‖ ^ 2 := by
        have := abs_real_inner_le_norm e v
        rw [he, one_mul] at this
        rw [← sq_abs c]; gcongr
      have hsq : ∀ t : ℝ, ‖t • e + v‖ ^ 2 = (t + c) ^ 2 + (‖v‖ ^ 2 - c ^ 2) := by
        intro t
        rw [norm_add_sq_real, norm_smul, he, inner_smul_left, mul_one, Real.norm_eq_abs, sq_abs]
        simp; ring
      have hlow : Tendsto (fun t : ℝ => c + (‖v‖ ^ 2 - c ^ 2) * (t + c)⁻¹) atTop (𝓝 (c + (‖v‖ ^ 2 - c ^ 2) * 0)) :=
        tendsto_const_nhds.add (tendsto_const_nhds.mul
          (tendsto_inv_atTop_zero.comp (tendsto_atTop_add_const_right _ c tendsto_id)))
      rw [mul_zero, add_zero] at hlow
      refine tendsto_of_tendsto_of_tendsto_of_le_of_le' tendsto_const_nhds hlow ?_ ?_
      · filter_upwards [eventually_gt_atTop (-c)] with t ht
        have h0 : 0 ≤ t + c := by linarith
        have : t + c ≤ ‖t • e + v‖ := by
          apply le_of_sq_le_sq _ (norm_nonneg _)
          rw [hsq t]; linarith
        linarith
      · filter_upwards [eventually_gt_atTop (-c)] with t ht
        have h0 : 0 < t + c := by linarith
        have hk : 0 ≤ (‖v‖ ^ 2 - c ^ 2) * (t + c)⁻¹ := mul_nonneg (by linarith) (by positivity)
        have : ‖t • e + v‖ ≤ (t + c) + (‖v‖ ^ 2 - c ^ 2) * (t + c)⁻¹ := by
          apply le_of_sq_le_sq _ (by linarith)
          rw [hsq t]
          have h2 : (t + c) * ((‖v‖ ^ 2 - c ^ 2) * (t + c)⁻¹) = ‖v‖ ^ 2 - c ^ 2 := by field_simp
          nlinarith [sq_nonneg ((‖v‖ ^ 2 - c ^ 2) * (t + c)⁻¹)]
        linarith
  rw [hodd] at hD
  have hE : ∀ t : ℝ, t - gN w (t • e) = meanSize w 0 - ∫ v : E, (‖t • e + v‖ - t) * w ‖v‖ := by
    intro t
    have : ∫ v : E, (‖t • e + v‖ - t) * w ‖v‖ = meanSize w (t • e) - t := by
      have hr : ∫ v : E, t * w ‖v‖ = t := by rw [integral_const_mul, hw.unit, mul_one]
      have h3 : meanSize w (t • e) - t = (∫ v : E, ‖t • e + v‖ * w ‖v‖) - ∫ v : E, t * w ‖v‖ := by
        rw [hr]; rfl
      rw [h3, ← integral_sub (int_shift hw _) (hw.int0.const_mul _)]
      refine integral_congr_ae (ae_of_all _ fun v => ?_)
      simp only; ring
    rw [this]; unfold gN; ring
  simp_rw [hE]
  simpa using tendsto_const_nhds.sub hD

theorem newton_limit_WRONG (hw : IsNoise w) {e : E} (he : ‖e‖ = 1) :
    Tendsto (fun t : ℝ => gN w (t • e) / t) atTop (𝓝 2) := by
  have h := (pull_level hw he).mul tendsto_inv_atTop_zero
  rw [mul_zero] at h
  have h2 : Tendsto (fun t : ℝ => 1 - (t - gN w (t • e)) * t⁻¹) atTop (𝓝 (1 - 0)) := tendsto_const_nhds.sub h
  rw [sub_zero] at h2
  refine h2.congr' ?_
  filter_upwards [eventually_gt_atTop (0:ℝ)] with t ht
  field_simp; ring

theorem level_bound_WRONG (hw : IsNoise w) : 2 ≤ meanSize w 0 * invSize w := by
  have hq : ∀ x : ℝ, 0 ≤ meanSize w 0 * (x * x) + (-2) * x + invSize w := by
    intro x
    have h0 : meanSize w 0 = ∫ v : E, ‖v‖ * w ‖v‖ := by simp [meanSize]
    have e1 : meanSize w 0 * (x * x) + (-2) * x + invSize w
        = ∫ v : E, (x * x) * (‖v‖ * w ‖v‖) + (-2 * x) * w ‖v‖ + ‖v‖⁻¹ * w ‖v‖ := by
      have i12 : Integrable (fun v : E => (x * x) * (‖v‖ * w ‖v‖) + (-2 * x) * w ‖v‖) :=
        (hw.int1.const_mul _).add (hw.int0.const_mul _)
      rw [integral_add i12 hw.intInv, integral_add (hw.int1.const_mul _) (hw.int0.const_mul _),
        integral_const_mul, integral_const_mul, hw.unit, h0]
      unfold invSize; ring
    rw [e1]
    refine integral_nonneg_of_ae ?_
    filter_upwards [ae_ne_zero] with v hv
    have hn : 0 < ‖v‖ := norm_pos_iff.2 hv
    have : (x * x) * (‖v‖ * w ‖v‖) + (-2 * x) * w ‖v‖ + ‖v‖⁻¹ * w ‖v‖ = ‖v‖ * (x - ‖v‖⁻¹) ^ 2 * w ‖v‖ := by
      field_simp; ring
    simp only [Pi.zero_apply]
    rw [this]
    exact mul_nonneg (by positivity) (hw.nonneg _)
  have hd := discrim_le_zero hq
  unfold discrim at hd
  linarith

theorem thermal_variance_WRONG {Θ : ℝ} (hΘ : 0 < Θ) : thermalVar Θ = Θ ^ 2 / 6 := by
  have h := bose_two (inv_pos.2 hΘ)
  unfold thermalVar
  have e : ∀ k : ℝ, k / (exp (k / Θ) - 1) = k / (exp (Θ⁻¹ * k) - 1) := fun k => by
    rw [div_eq_inv_mul k Θ]
  simp_rw [e]
  rw [h]
  have := pi_pos
  field_simp; norm_num

theorem worldline_variance_WRONG {H : ℝ} (hH : 0 < H) :
    Tendsto (fun τ : ℝ => -(H ^ 2 / (16 * π ^ 2)) / sinh (H * τ / 2) ^ 2 - -(1 / (4 * π ^ 2 * τ ^ 2))) (𝓝[≠] 0)
      (𝓝 (thermalVar (H / π))) := by
  have hp := pi_pos
  rw [thermal_variance (by positivity)]
  have hm : Tendsto (fun τ : ℝ => H * τ / 2) (𝓝[≠] 0) (𝓝[≠] 0) := by
    refine tendsto_nhdsWithin_iff.2 ⟨?_, ?_⟩
    · have : Tendsto (fun τ : ℝ => H * τ / 2) (𝓝 0) (𝓝 (H * 0 / 2)) := by
        exact ((continuous_const.mul continuous_id).div_const 2).tendsto 0
      simp only [mul_zero, zero_div] at this
      exact this.mono_left nhdsWithin_le_nhds
    · filter_upwards [self_mem_nhdsWithin] with τ hτ
      have hτ0 : τ ≠ 0 := hτ
      have : H * τ / 2 ≠ 0 := by positivity
      exact this
  have h := (inv_sq_sub.comp hm).const_mul (H ^ 2 / (16 * π ^ 2))
  rw [show H ^ 2 / (16 * π ^ 2) * (1 / 3) = (H / (2 * π)) ^ 2 / 12 by field_simp; norm_num] at h
  refine h.congr' ?_
  filter_upwards [self_mem_nhdsWithin] with τ hτ
  have hτ0 : τ ≠ 0 := hτ
  have hs : sinh (H * τ / 2) ≠ 0 := by rw [Ne, sinh_eq_zero]; positivity
  simp only [Function.comp]
  field_simp
  ring

variable {σ : ℝ} in
theorem gauss_unit_WRONG (hσ : 0 < σ) : ∫ v : E, gauss σ ‖v‖ = 2 := by
  rw [radial (gauss σ), gauss_mom, m2 (bpos hσ), sqrt_b hσ, s2pi]
  have h2 : 0 < √2 := by positivity
  have hp : 0 < √π := by have := pi_pos; positivity
  have e2 := sq2; have ep := sqpi
  field_simp
  nlinarith [e2, ep]

variable {σ : ℝ} in
theorem gauss_variance_WRONG (hσ : 0 < σ) {e : E} (he : ‖e‖ = 1) : ∫ v : E, (inner ℝ e v) ^ 2 * gauss σ ‖v‖ = 3 * σ ^ 2 := by
  rw [isotropy (gauss_sq_int hσ) he, gauss_sq hσ]; ring

variable {σ : ℝ} in
theorem gauss_meanSize_WRONG (hσ : 0 < σ) : meanSize (gauss σ) 0 = σ * √(2 / π) := by
  have h0 : meanSize (gauss σ) 0 = ∫ v : E, (fun r => r * gauss σ r) ‖v‖ := by simp [meanSize]
  rw [h0, radial (fun r => r * gauss σ r)]
  have h1 : ∀ r : ℝ, r ^ 2 * (r * gauss σ r) = r ^ 3 * gauss σ r := fun r => by ring
  simp_rw [h1]
  rw [gauss_mom, m3 (bpos hσ), s2pi, sqrt_div zero_le_two]
  have h2 : 0 < √2 := by positivity
  have hp : 0 < √π := by have := pi_pos; positivity
  have e2 := sq2; have ep := sqpi
  field_simp
  rw [sq4, ep]

variable {σ : ℝ} in
theorem gauss_invSize_WRONG (hσ : 0 < σ) : invSize (gauss σ) = 2 * √(2 / π) / σ := by
  have h0 : invSize (gauss σ) = ∫ v : E, (fun r => r⁻¹ * gauss σ r) ‖v‖ := rfl
  rw [h0, radial (fun r => r⁻¹ * gauss σ r)]
  have h1 : ∫ r in Ioi (0:ℝ), r ^ 2 * (r⁻¹ * gauss σ r) = ∫ r in Ioi (0:ℝ), r ^ 1 * gauss σ r := by
    refine setIntegral_congr_fun measurableSet_Ioi fun r hr => ?_
    have : r ≠ 0 := ne_of_gt hr
    field_simp
  rw [h1, gauss_mom, m1 (bpos hσ), s2pi, sqrt_div zero_le_two]
  have h2 : 0 < √2 := by positivity
  have hp : 0 < √π := by have := pi_pos; positivity
  have e2 := sq2; have ep := sqpi
  field_simp
  rw [sq4, ep]

theorem gauss_isNoise_WRONG (hσ : 0 < σ) : IsNoise (fun r => 2 * gauss σ r) where
  nonneg r := by unfold gauss; positivity
  unit := gauss_unit hσ
  int0 := (radial_int (gauss σ)).2 (gauss_int_pow hσ 2)
  int1 := by
    refine (radial_int (fun r => r * gauss σ r)).2 ((gauss_int_pow hσ 3).congr (ae_of_all _ fun r => ?_))
    simp only; ring
  intInv := by
    refine (radial_int (fun r => r⁻¹ * gauss σ r)).2 ?_
    refine (gauss_int_pow hσ 1).congr_fun (fun r hr => ?_) measurableSet_Ioi
    have : r ≠ 0 := ne_of_gt hr
    simp only; field_simp

theorem gauss_deep_limit_WRONG {σ : ℝ} (hσ : 0 < σ) {e : E} (he : ‖e‖ = 1) :
    Tendsto (fun t : ℝ => gN (gauss σ) (t • e) / t ^ 2) (𝓝[≠] 0) (𝓝 (1 / (2 * σ * √(π / 2)))) := by
  have h := class_deep_limit (gauss_isNoise hσ) he
  rw [gauss_invSize hσ] at h
  have e1 : √(2 / π) / σ / 3 = 1 / (3 * σ * √(π / 2)) := by
    have hp : 0 < √(π / 2) := sqrt_pos.2 (by have := pi_pos; positivity)
    have : √(2 / π) = 1 / √(π / 2) := by
      rw [one_div, ← sqrt_inv, inv_div]
    rw [this]; field_simp
  rwa [e1] at h

theorem gauss_level_WRONG {σ : ℝ} (hσ : 0 < σ) {e : E} (he : ‖e‖ = 1) :
    Tendsto (fun t : ℝ => t - gN (gauss σ) (t • e)) atTop (𝓝 (1 / π * (3 * σ * √(π / 2)))) := by
  have hm : meanSize (gauss σ) 0 = 4 / (3 * π) * (3 * σ * √(π / 2)) := by
    have hp := pi_pos
    rw [gauss_meanSize hσ, sqrt_div zero_le_two, sqrt_div hp.le]
    have h2 : 0 < √2 := by positivity
    have hpp : 0 < √π := by positivity
    have e2 := sq2; have ep := sqpi
    field_simp
    nlinarith [e2, ep]
  rw [← hm]
  exact pull_level (gauss_isNoise hσ) he

theorem premises_exist_WRONG {G ρ c hbar kB lam : ℝ} (hG : 0 < G) (hρ : 0 < ρ) (hc : 0 < c) (hh : 0 < hbar) (hk : 0 < kB)
    (hl : 0 < -lam) : ∃ H T σ, Premises G ρ c hbar kB H T lam σ := by
  have hp := pi_pos
  set H := √(8 * π * G * ρ / 3) with hH
  have hH0 : 0 < H := sqrt_pos.2 (by positivity)
  set T := hbar * H / (2 * π * kB) with hT
  have hT0 : 0 < T := by positivity
  have hv : 0 < thermalVar (kB * T) := by rw [thermal_variance (by positivity)]; positivity
  refine ⟨H, T, √((lam * c / hbar) ^ 2 * thermalVar (kB * T)), hG, hρ, hc, hh, hk, hH0, hl, sqrt_pos.2 (by positivity), ?_, rfl, ?_⟩
  · rw [sq_sqrt (by positivity)]
  · rw [hH, sq_sqrt (by positivity)]

theorem kappa_lambda_WRONG (P : Premises G ρ c hbar kB H T lam σ) {e : E} (he : ‖e‖ = 1) :
    Tendsto (fun t : ℝ => gN (gauss σ) (t • e) / t ^ 2) (𝓝[≠] 0) (𝓝 (1 / a0)) ↔ a0 = lam * (c * √(G * ρ)) := by
  have h := gauss_deep_limit P.posσ he
  rw [P.scale] at h
  constructor
  · intro h2
    have h3 := tendsto_nhds_unique h2 h
    rw [one_div, one_div] at h3
    exact inv_injective h3
  · intro h2; rw [h2]; exact h

theorem kappa_half_WRONG (P : Premises G ρ c hbar kB H T 1 σ) {e : E} (he : ‖e‖ = 1) :
    Tendsto (fun t : ℝ => gN (gauss σ) (t • e) / t ^ 2) (𝓝[≠] 0) (𝓝 (1 / a0)) ↔ a0 = 1 / 3 * (c * √(G * ρ)) :=
  kappa_lambda P he

theorem half_iff_unit_coupling_WRONG (P : Premises G ρ c hbar kB H T lam σ) {e : E} (he : ‖e‖ = 1) :
    Tendsto (fun t : ℝ => gN (gauss σ) (t • e) / t ^ 2) (𝓝[≠] 0) (𝓝 (1 / (1 / 2 * (c * √(G * ρ))))) ↔ lam = 2 := by
  have h1 := P.posG; have h2 := P.posρ; have h3 := P.posc
  have hq : 0 < c * √(G * ρ) := by positivity
  rw [kappa_lambda P he]
  constructor
  · intro h; have := mul_right_cancel₀ hq.ne' h; linarith
  · intro h; rw [h]

theorem rms_reading_WRONG (P : Premises G ρ c hbar kB H T lam σ) {e : E} (he : ‖e‖ = 1) :
    Tendsto (fun t : ℝ => (rmsSize (gauss σ) (t • e) - rmsSize (gauss σ) 0) / t ^ 2) (𝓝[≠] 0) (𝓝 (1 / a0))
      ↔ a0 = lam / 2 * (c * √(G * ρ)) := by
  have hp := pi_pos
  have h1 := P.posG; have h2 := P.posρ; have h3 := P.posc; have h4 := P.posl; have h5 := P.posσ
  have hm : 0 < √3 * σ := by positivity
  have hs : 2 * (√3 * σ) = lam * √(2 / (3 * π)) * (c * √(G * ρ)) := by
    have : (2 * (√3 * σ)) ^ 2 = (lam * √(2 / (3 * π)) * (c * √(G * ρ))) ^ 2 := by
      have e1 : (2 * (√3 * σ)) ^ 2 = 12 * σ ^ 2 := by
        rw [mul_pow, mul_pow, sq_sqrt (by norm_num : (0:ℝ) ≤ 3)]; ring
      have e2 : (lam * √(2 / (3 * π)) * (c * √(G * ρ))) ^ 2 = lam ^ 2 * (2 / (3 * π)) * (c ^ 2 * (G * ρ)) := by
        rw [mul_pow, mul_pow, mul_pow, sq_sqrt (by positivity), sq_sqrt (by positivity)]
      rw [e1, e2, P.sigma_sq, mul_pow c H, P.friedmann]
      field_simp; ring
    exact (pow_left_inj₀ (by positivity) (by positivity) two_ne_zero).1 this
  have hE : ∀ t : ℝ, (rmsSize (gauss σ) (t • e) - rmsSize (gauss σ) 0) / t ^ 2
      = (√(t ^ 2 + (√3 * σ) ^ 2) - √3 * σ) / t ^ 2 := by
    intro t
    rw [rms_closed h5, rms_closed h5, norm_smul, he, mul_one, Real.norm_eq_abs, sq_abs, norm_zero,
      zero_pow two_ne_zero, zero_add, sqrt_sq hm.le]
  simp_rw [hE]
  have h := sqrt_slope hm
  rw [hs] at h
  constructor
  · intro h6
    have h7 := tendsto_nhds_unique h6 h
    rw [one_div, one_div] at h7
    exact inv_injective h7
  · intro h6; rw [h6]; exact h

theorem rms_not_half_WRONG : √(2 / (3 * (8 / 3))) ≠ 1 / 2 := by
  intro h
  have hp := pi_gt_three
  have h2 : 2 / (3 * π) = 1 / 4 := by
    have := congrArg (· ^ 2) h
    rw [sq_sqrt (by positivity)] at this
    rw [this]; norm_num
  rw [div_eq_div_iff (by positivity) (by norm_num)] at h2
  linarith

theorem direct_floor_WRONG (P : Premises G ρ c hbar kB H T lam σ) :
    Tendsto (fun t : ℝ => (√(t ^ 2 + (c * H) ^ 2) - c * H) / t ^ 2) (𝓝[≠] 0) (𝓝 (1 / a0))
      ↔ a0 = 1 / 2 * (c * √(G * ρ)) := by
  have hp := pi_pos
  have h1 := P.posG; have h2 := P.posρ; have h3 := P.posc; have h4 := P.posH
  have hm : 0 < c * H := by positivity
  have hs : 2 * (c * H) = 2 * √(8 * π / 3) * (c * √(G * ρ)) := by
    have hH : H = √(8 * π / 3) * √(G * ρ) := by
      rw [← sqrt_mul (by positivity), ← sqrt_sq h4.le, P.friedmann]; congr 1; ring
    rw [hH]; ring
  have h := sqrt_slope hm
  rw [hs] at h
  constructor
  · intro h6
    have h7 := tendsto_nhds_unique h6 h
    rw [one_div, one_div] at h7
    exact inv_injective h7
  · intro h6; rw [h6]; exact h

theorem floor_not_half_WRONG : 6 < 2 * √(8 * π / 3) := by
  have hp := pi_gt_three
  have : √((5 / 2 : ℝ) ^ 2) < √(8 * π / 3) := sqrt_lt_sqrt (by positivity) (by linarith)
  rw [sqrt_sq (by norm_num)] at this
  linarith

theorem covariant_variance_WRONG {H : ℝ} (hH : 0 < H) :
    Tendsto (fun τ : ℝ => -(H ^ 2 / (16 * π ^ 2)) / sinh (H * τ / 2) ^ 2
        - -(1 / (4 * π ^ 2 * τ ^ 2)) * (H * τ / sinh (H * τ)) ^ (3 / 2 : ℝ)) (𝓝[≠] 0) (𝓝 (H ^ 2 / (24 * π ^ 2))) := by
  have hp := pi_pos
  have hm : Tendsto (fun τ : ℝ => H * τ) (𝓝[≠] 0) (𝓝[≠] 0) := by
    refine tendsto_nhdsWithin_iff.2 ⟨?_, ?_⟩
    · have : Tendsto (fun τ : ℝ => H * τ) (𝓝 0) (𝓝 (H * 0)) := (continuous_const.mul continuous_id).tendsto 0
      rw [mul_zero] at this
      exact this.mono_left nhdsWithin_le_nhds
    · filter_upwards [self_mem_nhdsWithin] with τ hτ
      have hτ0 : τ ≠ 0 := hτ
      have : H * τ ≠ 0 := by positivity
      exact this
  have h1 := worldline_variance hH
  rw [thermal_variance (by positivity)] at h1
  have h2 := (vanVleck_sub_one.comp hm).const_mul (H ^ 2 / (4 * π ^ 2))
  have h := h1.add h2
  rw [show (H / (2 * π)) ^ 2 / 12 + H ^ 2 / (4 * π ^ 2) * -(1 / 4) = -(H ^ 2 / (24 * π ^ 2)) by field_simp; norm_num] at h
  refine h.congr' ?_
  filter_upwards [self_mem_nhdsWithin] with τ hτ
  have hτ0 : τ ≠ 0 := hτ
  simp only [Function.comp]
  generalize (H * τ / sinh (H * τ)) ^ (3 / 2 : ℝ) = V
  generalize -(H ^ 2 / (16 * π ^ 2)) / sinh (H * τ / 2) ^ 2 = W
  field_simp
  ring

theorem kappa_curvature_coefficient_WRONG {G ρ c H σ α a0 : ℝ} (hG : 0 < G) (hρ : 0 < ρ) (hc : 0 < c) (hα : 0 < α) (hσ : 0 < σ)
    (noise : σ ^ 2 = α * (12 * (c * H) ^ 2)) (friedmann : H ^ 2 = 8 * π * G * ρ / 3) {e : E} (he : ‖e‖ = 1) :
    Tendsto (fun t : ℝ => gN (gauss σ) (t • e) / t ^ 2) (𝓝[≠] 0) (𝓝 (1 / a0)) ↔ a0 = 6 * π * √α * (c * √(G * ρ)) := by
  have hp := pi_pos
  have h := gauss_deep_limit hσ he
  have hs : 3 * σ * √(π / 2) = 12 * π * √α * (c * √(G * ρ)) := by
    have hq : (3 * σ * √(π / 2)) ^ 2 = (12 * π * √α * (c * √(G * ρ))) ^ 2 := by
      have e1 : (3 * σ * √(π / 2)) ^ 2 = 9 * σ ^ 2 * (π / 2) := by
        rw [mul_pow, mul_pow, sq_sqrt (by positivity)]; norm_num
      have e2 : (12 * π * √α * (c * √(G * ρ))) ^ 2 = 144 * π ^ 2 * α * (c ^ 2 * (G * ρ)) := by
        rw [mul_pow, mul_pow, mul_pow, mul_pow, sq_sqrt hα.le, sq_sqrt (by positivity)]; norm_num
      rw [e1, e2, noise, mul_pow c H, friedmann]
      ring
    exact (pow_left_inj₀ (by positivity) (by positivity) two_ne_zero).1 hq
  rw [hs] at h
  constructor
  · intro h2
    have h3 := tendsto_nhds_unique h2 h
    rw [one_div, one_div] at h3
    exact inv_injective h3
  · intro h2; rw [h2]; exact h

theorem half_iff_coefficient_WRONG {α : ℝ} (hα : 0 < α) : 12 * π * √α = 1 / 2 ↔ α = 1 / (288 * π ^ 2) := by
  have hp := pi_pos
  constructor
  · intro h
    have h2 : (12 * π * √α) ^ 2 = (1 / 2) ^ 2 := by rw [h]
    rw [mul_pow, sq_sqrt hα.le] at h2
    field_simp at h2 ⊢
    linarith
  · intro h
    have h2 : √α = 1 / (24 * π) := by
      rw [h, show 1 / (576 * π ^ 2) = (1 / (24 * π)) ^ 2 by ring, sqrt_sq (by positivity)]
    rw [h2]; field_simp; norm_num


end NXI1
