import SOB1.Pointwise
import Mathlib.MeasureTheory.Integral.Bochner.Basic

/-!
# Coercivity of the exact form B Bregman density

The exact profile has cubic small-gradient and quadratic large-gradient growth.
The lower bounds here keep the acceleration scale and the normalization of
`SOB1.Coef`, and hold uniformly in the background gradient.
-/

open DRV1 MeasureTheory

namespace Spine4.S2b

private theorem flux_coefficient {a r : ℝ} (ha : 0 < a) (hr : 0 ≤ r) :
    muB (r / a) = r / (a + r) := by
  have h : 0 < a + r := by linarith
  unfold muB
  field_simp

private theorem radial_coefficient_mono {a : ℝ} (ha : 0 < a) :
    ∀ ⦃s t : ℝ⦄, 0 ≤ s → s ≤ t → s / (a + s) ≤ t / (a + t) := by
  intro s t hs hst
  have ht := hs.trans hst
  rw [div_le_div_iff₀ (by positivity) (by positivity)]
  nlinarith [mul_nonneg ha.le (sub_nonneg.mpr hst)]

private theorem radial_coefficient_subadditive {a s t : ℝ} (ha : 0 < a)
    (hs : 0 ≤ s) (ht : 0 ≤ t) :
    (s + t) / (a + (s + t)) ≤ s / (a + s) + t / (a + t) := by
  rw [add_div]
  exact add_le_add
    (div_le_div_of_nonneg_left hs (by positivity) (by linarith))
    (div_le_div_of_nonneg_left ht (by positivity) (by linarith))

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

private theorem formB_flux_weighted (K : SOB1.Coef) (p q : E) :
    let w := (‖p‖ + ‖q‖) / (K.a0 + (‖p‖ + ‖q‖)) * ‖p - q‖ ^ 2
    let D := inner ℝ (K.Df p - K.Df q) (p - q)
    K.c / K.a0 ^ 2 * w ≤ D ∧ D ≤ 3 * (K.c / K.a0 ^ 2) * w := by
  let s := ‖p‖
  let t := ‖q‖
  let d := ‖p - q‖
  let α := s / (K.a0 + s)
  let β := t / (K.a0 + t)
  let C := 2 * K.c / K.a0 ^ 2
  have hs : 0 ≤ s := norm_nonneg _
  have ht : 0 ≤ t := norm_nonneg _
  have hd : 0 ≤ d := norm_nonneg _
  have ha := K.a0_pos
  have hC : 0 ≤ C := by dsimp [C]; positivity [K.c_pos]
  let γ := (s + t) / (K.a0 + (s + t))
  have hab : γ ≤ α + β := radial_coefficient_subadditive ha hs ht
  have habUp : α + β ≤ 2 * γ := by
    have hs' : α ≤ γ := radial_coefficient_mono ha hs (by linarith)
    have ht' : β ≤ γ := radial_coefficient_mono ha ht (by linarith)
    linarith
  have hreg : 0 ≤ (α - β) * (s ^ 2 - t ^ 2) := by
    rcases le_total s t with h | h
    · exact mul_nonneg_of_nonpos_of_nonpos (sub_nonpos.mpr (radial_coefficient_mono ha hs h))
        (sub_nonpos.mpr (pow_le_pow_left₀ hs h 2))
    · exact mul_nonneg (sub_nonneg.mpr (radial_coefficient_mono ha ht h))
        (sub_nonneg.mpr (pow_le_pow_left₀ ht h 2))
  have hregUp : (α - β) * (s ^ 2 - t ^ 2) ≤ γ * d ^ 2 := by
    have hden : K.a0 / ((K.a0 + s) * (K.a0 + t)) ≤ 1 / (K.a0 + (s + t)) := by
      rw [div_le_div_iff₀ (by positivity) (by positivity)]
      nlinarith [mul_nonneg hs ht]
    have hdiff : |s - t| ≤ d := abs_norm_sub_norm_le p q
    have hdiffSq : (s - t) ^ 2 ≤ d ^ 2 := by
      rw [← sq_abs (s - t)]
      exact pow_le_pow_left₀ (abs_nonneg _) hdiff 2
    have hγ : 0 ≤ γ := by dsimp [γ]; positivity
    calc
      (α - β) * (s ^ 2 - t ^ 2) =
          (K.a0 / ((K.a0 + s) * (K.a0 + t))) * ((s - t) ^ 2 * (s + t)) := by
        dsimp [α, β]
        have hs' : 0 < K.a0 + s := by positivity
        have ht' : 0 < K.a0 + t := by positivity
        field_simp
        ring
      _ ≤ (1 / (K.a0 + (s + t))) * ((s - t) ^ 2 * (s + t)) :=
        mul_le_mul_of_nonneg_right hden (by positivity)
      _ = γ * (s - t) ^ 2 := by dsimp [γ]; ring
      _ ≤ γ * d ^ 2 := mul_le_mul_of_nonneg_left hdiffSq hγ
  have hpq := real_inner_comm p q
  have hdSq : d ^ 2 = s ^ 2 + t ^ 2 - 2 * inner ℝ p q := by
    change ‖p - q‖ ^ 2 = _
    rw [norm_sub_sq_real]
    ring
  have hEq : inner ℝ (K.Df p - K.Df q) (p - q) =
      C * ((α + β) * d ^ 2 + (α - β) * (s ^ 2 - t ^ 2)) / 2 := by
    unfold SOB1.Coef.Df
    rw [K.norm_scale, K.norm_scale, flux_coefficient ha hs, flux_coefficient ha ht]
    change inner ℝ ((C * α) • p - (C * β) • q) (p - q) = _
    simp only [inner_sub_left, inner_sub_right, real_inner_smul_left,
      real_inner_self_eq_norm_sq, hpq, hdSq]
    ring
  change (K.c / K.a0 ^ 2 * (γ * d ^ 2) ≤ _) ∧
    (_ ≤ 3 * (K.c / K.a0 ^ 2) * (γ * d ^ 2))
  rw [hEq]
  have hmul := mul_le_mul_of_nonneg_right hab (sq_nonneg d)
  have hmulUp := mul_le_mul_of_nonneg_right habUp (sq_nonneg d)
  have h1 := mul_le_mul_of_nonneg_left (show γ * d ^ 2 ≤
    (α + β) * d ^ 2 + (α - β) * (s ^ 2 - t ^ 2) by linarith) hC
  have h2 := mul_le_mul_of_nonneg_left (show
    (α + β) * d ^ 2 + (α - β) * (s ^ 2 - t ^ 2) ≤ 3 * (γ * d ^ 2) by linarith) hC
  have hhalf : C / 2 = K.c / K.a0 ^ 2 := by dsimp [C]; ring
  rw [← hhalf]
  constructor
  · calc
      C / 2 * (γ * d ^ 2) = (C * (γ * d ^ 2)) / 2 := by ring
      _ ≤ _ := div_le_div_of_nonneg_right h1 (by norm_num)
  · calc
      _ ≤ (C * (3 * (γ * d ^ 2))) / 2 := div_le_div_of_nonneg_right h2 (by norm_num)
      _ = 3 * (C / 2) * (γ * d ^ 2) := by ring

/-- Exact form B flux has a uniform lower bound with cubic growth near zero
and quadratic growth at infinity. -/
theorem formB_flux_lower (K : SOB1.Coef) (p q : E) :
    K.c / K.a0 ^ 2 * (‖p - q‖ ^ 3 / (K.a0 + ‖p - q‖)) ≤
      inner ℝ (K.Df p - K.Df q) (p - q) := by
  have ha := K.a0_pos
  have hC : 0 ≤ K.c / K.a0 ^ 2 := by positivity [K.c_pos]
  have hd := norm_sub_le p q
  have hγ := radial_coefficient_mono ha (norm_nonneg (p - q)) hd
  have h := mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_right hγ (sq_nonneg ‖p - q‖)) hC
  calc
    K.c / K.a0 ^ 2 * (‖p - q‖ ^ 3 / (K.a0 + ‖p - q‖)) =
        K.c / K.a0 ^ 2 * (‖p - q‖ / (K.a0 + ‖p - q‖) * ‖p - q‖ ^ 2) := by ring
    _ ≤ _ := h.trans (formB_flux_weighted K p q).1

private theorem bregman_ge_midpoint_flux (K : SOB1.Coef) (p q : E) :
    let h := (1 / 2 : ℝ) • q
    inner ℝ (K.Df (p + h) - K.Df p) h ≤ K.Pf (p + q) - K.Pf p - inner ℝ (K.Df p) q := by
  let h := (1 / 2 : ℝ) • q
  have hh₁ : p + h - p = h := by abel
  have hh₂ : p + q - (p + h) = h := by
    dsimp [h]
    module
  have h1 := K.Pf_subgrad p (p + h)
  have h2 := K.Pf_subgrad (p + h) (p + q)
  rw [hh₁] at h1
  rw [hh₂] at h2
  have hInner : inner ℝ (K.Df p) q = 2 * inner ℝ (K.Df p) h := by
    rw [show q = (2 : ℝ) • h by dsimp [h]; module, real_inner_smul_right]
  change inner ℝ (K.Df (p + h) - K.Df p) h ≤ _
  rw [inner_sub_left, hInner]
  linarith

/-- Bregman subtraction of the exact form B profile controls the mixed
quadratic-cubic growth of every perturbation. -/
theorem formB_bregman_lower (K : SOB1.Coef) (p q : E) :
    K.c / K.a0 ^ 2 * ((‖q‖ / 2) ^ 3 / (K.a0 + ‖q‖ / 2)) ≤
      K.Pf (p + q) - K.Pf p - inner ℝ (K.Df p) q := by
  let h := (1 / 2 : ℝ) • q
  have hh : ‖h‖ = ‖q‖ / 2 := by simp [h, norm_smul, div_eq_inv_mul]
  have hx : p + h - p = h := by abel
  have hb := formB_flux_lower K (p + h) p
  rw [hx, hh] at hb
  exact hb.trans (bregman_ge_midpoint_flux K p q)

/-- Two-sided bounds for the exact renormalized density. They identify its
background-dependent growth in addition to the uniform mixed-growth term. -/
theorem formB_bregman_two_sided (K : SOB1.Coef) (p q : E) :
    let t := ‖p‖ + ‖q‖
    let w := t / (K.a0 + t) * ‖q‖ ^ 2
    let B := K.Pf (p + q) - K.Pf p - inner ℝ (K.Df p) q
    (K.c / K.a0 ^ 2 / 12) * w ≤ B ∧ B ≤ (6 * (K.c / K.a0 ^ 2)) * w := by
  let h := (1 / 2 : ℝ) • q
  let t := ‖p‖ + ‖q‖
  let s := ‖p + h‖ + ‖p‖
  let v := ‖p + q‖ + ‖p‖
  let γ := fun x : ℝ => x / (K.a0 + x)
  let C := K.c / K.a0 ^ 2
  have hC : 0 ≤ C := by dsimp [C]; positivity [K.c_pos]
  have ha := K.a0_pos
  have hp : 0 ≤ ‖p‖ := norm_nonneg _
  have hq : 0 ≤ ‖q‖ := norm_nonneg _
  have ht : 0 ≤ t := add_nonneg hp hq
  have hs : 0 ≤ s := add_nonneg (norm_nonneg _) hp
  have hv : 0 ≤ v := add_nonneg (norm_nonneg _) hp
  have hh : ‖h‖ = ‖q‖ / 2 := by simp [h, norm_smul, div_eq_inv_mul]
  have hx : p + h - p = h := by abel
  have hd : ‖q‖ / 2 ≤ s := by
    have hl := norm_sub_le (p + h) p
    rwa [hx, hh] at hl
  have hγvs : γ v ≤ 2 * γ t := by
    have hv' : v ≤ t + t := by dsimp [v, t]; linarith [norm_add_le p q]
    have h1 := radial_coefficient_mono ha hv hv'
    have h2 := radial_coefficient_subadditive ha ht ht
    change γ v ≤ γ (t + t) at h1
    change γ (t + t) ≤ γ t + γ t at h2
    linarith
  have hγst : γ t ≤ 3 * γ s := by
    have hs' : ‖p‖ ≤ s := by dsimp [s]; linarith [norm_nonneg (p + h)]
    have hq' : ‖q‖ ≤ s + s := by linarith
    have h1 := radial_coefficient_subadditive ha hp hq
    have h2 := radial_coefficient_mono ha hp hs'
    have h3 := radial_coefficient_mono ha hq hq'
    have h4 := radial_coefficient_subadditive ha hs hs
    change γ t ≤ γ ‖p‖ + γ ‖q‖ at h1
    change γ ‖p‖ ≤ γ s at h2
    change γ ‖q‖ ≤ γ (s + s) at h3
    change γ (s + s) ≤ γ s + γ s at h4
    linarith
  have hmid := (formB_flux_weighted K (p + h) p).1
  rw [hx] at hmid
  have hleft := mul_le_mul_of_nonneg_right hγst (mul_nonneg hC (sq_nonneg ‖q‖))
  have hflux := bregman_ge_midpoint_flux K p q
  have hry : p + q - p = q := by abel
  have hrz : p - (p + q) = -q := by abel
  have hright := (formB_flux_weighted K (p + q) p).2
  rw [hry, inner_sub_left] at hright
  have hsub := K.Pf_subgrad (p + q) p
  rw [hrz, inner_neg_right] at hsub
  have hup := mul_le_mul_of_nonneg_right hγvs
    (mul_nonneg (mul_nonneg (by norm_num : (0 : ℝ) ≤ 3) hC) (sq_nonneg ‖q‖))
  constructor
  · change C / 12 * (γ t * ‖q‖ ^ 2) ≤ _
    calc
      C / 12 * (γ t * ‖q‖ ^ 2) ≤ C * (γ s * (‖q‖ / 2) ^ 2) := by
        nlinarith only [hleft]
      _ ≤ inner ℝ (K.Df (p + h) - K.Df p) h := by
        simpa only [hh] using hmid
      _ ≤ _ := hflux
  · change _ ≤ 6 * C * (γ t * ‖q‖ ^ 2)
    calc
      K.Pf (p + q) - K.Pf p - inner ℝ (K.Df p) q ≤
          inner ℝ (K.Df (p + q)) q - inner ℝ (K.Df p) q := by linarith
      _ ≤ 3 * C * (γ v * ‖q‖ ^ 2) := hright
      _ ≤ _ := by nlinarith only [hup]

/-- A measurable background and perturbation yield a finite absolute Bregman
integral exactly when the background-dependent density in the two-sided bound
is integrable. -/
theorem formB_bregman_integrable_iff {X : Type*} [MeasurableSpace X] (μ : Measure X)
    (K : SOB1.Coef) {p q : X → E} (hp : AEStronglyMeasurable p μ)
    (hq : AEStronglyMeasurable q μ) :
    Integrable (fun x => K.Pf (p x + q x) - K.Pf (p x) - inner ℝ (K.Df (p x)) (q x)) μ ↔
      Integrable (fun x => (‖p x‖ + ‖q x‖) / (K.a0 + (‖p x‖ + ‖q x‖)) * ‖q x‖ ^ 2) μ := by
  let t := fun z : E × E => ‖z.1‖ + ‖z.2‖
  let w := fun z : E × E => t z / (K.a0 + t z) * ‖z.2‖ ^ 2
  let B := fun z : E × E => K.Pf (z.1 + z.2) - K.Pf z.1 - inner ℝ (K.Df z.1) z.2
  let f := fun x => (p x, q x)
  let C := K.c / K.a0 ^ 2
  have ha := K.a0_pos
  have hC : 0 < C := by dsimp [C]; positivity [K.c_pos]
  have ht : ∀ z, 0 ≤ t z := fun _ => add_nonneg (norm_nonneg _) (norm_nonneg _)
  have hwNonneg : ∀ z, 0 ≤ w z := fun z => by dsimp [w]; positivity [ht z]
  have htC : Continuous t := continuous_fst.norm.add continuous_snd.norm
  have hwC : Continuous w :=
    (htC.div (continuous_const.add htC) fun z => ne_of_gt (add_pos_of_pos_of_nonneg ha (ht z))).mul
       (continuous_snd.norm.pow 2)
  have hBC : Continuous B := ((K.Pf_continuous.comp (continuous_fst.add continuous_snd)).sub
    (K.Pf_continuous.comp continuous_fst)).sub ((K.Df_continuous.comp continuous_fst).inner continuous_snd)
  have hf : AEStronglyMeasurable f μ := hp.prodMk hq
  have hW := hwC.comp_aestronglyMeasurable hf
  have hB := hBC.comp_aestronglyMeasurable hf
  have hbounds (x : X) : (C / 12) * w (f x) ≤ B (f x) ∧ B (f x) ≤ (6 * C) * w (f x) :=
    formB_bregman_two_sided K (p x) (q x)
  change Integrable (B ∘ f) μ ↔ Integrable (w ∘ f) μ
  constructor
  · intro h
    apply (h.const_mul (C / 12)⁻¹).mono' hW
    refine Filter.Eventually.of_forall fun x => ?_
    change ‖w (f x)‖ ≤ (C / 12)⁻¹ * B (f x)
    rw [Real.norm_eq_abs, abs_of_nonneg (hwNonneg (f x))]
    have hC' : 0 < C / 12 := by positivity
    calc
      w (f x) = (C / 12)⁻¹ * ((C / 12) * w (f x)) := by rw [← mul_assoc, inv_mul_cancel₀ hC'.ne', one_mul]
      _ ≤ _ := mul_le_mul_of_nonneg_left (hbounds x).1 (inv_nonneg.mpr hC'.le)
  · intro h
    apply (h.const_mul (6 * C)).mono' hB
    refine Filter.Eventually.of_forall fun x => ?_
    change ‖B (f x)‖ ≤ (6 * C) * w (f x)
    have hBNonneg : 0 ≤ B (f x) := (mul_nonneg (by positivity) (hwNonneg (f x))).trans (hbounds x).1
    rw [Real.norm_eq_abs, abs_of_nonneg hBNonneg]
    exact (hbounds x).2

/-- The pointwise exact Bregman density after removing the first variation at `p`. -/
noncomputable def formBBregman (K : SOB1.Coef) (p q : E) : ℝ :=
  K.Pf (p + q) - K.Pf p - inner ℝ (K.Df p) q

/-- The midpoint deficit for the exact renormalized energy controls the
mixed-growth density of the gradient difference, regardless of background. -/
theorem formB_midpoint_gap (K : SOB1.Coef) (p q r : E) :
    K.c / K.a0 ^ 2 * ((‖q - r‖ / 4) ^ 3 / (K.a0 + ‖q - r‖ / 4)) ≤
      (formBBregman K p q + formBBregman K p r) / 2 - formBBregman K p ((1 / 2 : ℝ) • (q + r)) := by
  let m := (1 / 2 : ℝ) • (q + r)
  let d := (1 / 2 : ℝ) • (q - r)
  have hM : inner ℝ (K.Df p) m = (inner ℝ (K.Df p) q + inner ℝ (K.Df p) r) / 2 := by
    simp [m, real_inner_smul_right, inner_add_right, div_eq_inv_mul, mul_add]
  have hd : ‖d‖ / 2 = ‖q - r‖ / 4 := by
    simp [d, norm_smul, div_eq_inv_mul]; ring
  have hq : p + m + d = p + q := by dsimp [m, d]; module
  have hr : p + m + -d = p + r := by dsimp [m, d]; module
  have h1 := formB_bregman_lower K (p + m) d
  have h2 := formB_bregman_lower K (p + m) (-d)
  rw [hd, hq] at h1
  rw [norm_neg, hd, hr, inner_neg_right] at h2
  change _ ≤ (formBBregman K p q + formBBregman K p r) / 2 - formBBregman K p m
  unfold formBBregman
  linarith

#print axioms formB_flux_lower
#print axioms formB_bregman_lower
#print axioms formB_bregman_two_sided
#print axioms formB_bregman_integrable_iff
#print axioms formB_midpoint_gap

end Spine4.S2b
