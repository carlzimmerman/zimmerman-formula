import LCC28_Theorem

/-!
# LCC28, part 13: the hypotheses can be met (T7); without the last light there is a slice for every T (T8 a)

Flat space-time and its level slices t = T. Nothing bends, nothing leans, the frame is steady, `u = t - r`. All of H1 to H8 hold as long as
T ≤ R1, so that the far zone lies under the light r = t. Without that, all but H6 hold for every T ≥ 0.
Information only; adopts nothing; moves no gate word.
-/

open MeasureTheory Set Filter Topology Metric
open scoped Gradient InnerProductSpace

namespace LCC28

noncomputable section

/-- the numbers `A` of flat space are positive semidefinite for slopes below one -/
theorem A0_pos {p : Space} (hp : ‖p‖ < 1) : (A0 p).PosSemidef := by
  refine Matrix.PosSemidef.of_dotProduct_mulVec_nonneg ?_ fun y => ?_
  · ext i j
    simp only [Matrix.conjTranspose_apply, A0, star_trivial]
    simp only [eq_comm, mul_comm]
  · have h1 : 0 < 1 - ‖p‖ ^ 2 := by nlinarith [norm_nonneg p]
    have e : star y ⬝ᵥ (A0 p).mulVec y = y 0 ^ 2 + y 1 ^ 2 + y 2 ^ 2 + (p 0 * y 0 + p 1 * y 1 + p 2 * y 2) ^ 2 / (1 - ‖p‖ ^ 2) := by
      simp only [dotProduct, Matrix.mulVec, A0, Fin.sum_univ_three, Pi.star_apply, star_trivial]
      simp only [Fin.isValue, reduceIte, show (0 : Fin 3) ≠ 1 by decide, show (0 : Fin 3) ≠ 2 by decide, show (1 : Fin 3) ≠ 0 by decide,
        show (1 : Fin 3) ≠ 2 by decide, show (2 : Fin 3) ≠ 0 by decide, show (2 : Fin 3) ≠ 1 by decide]
      field_simp
      ring
    rw [e]; positivity

/-- the distance along a ray -/
theorem ray_dist {w : Space} (hw : ‖w‖ = 1) {r : ℝ} (hr : 0 < r) : HasDerivAt (fun s : ℝ => ‖s • w‖) 1 r := by
  refine (hasDerivAt_id r).congr_of_eventuallyEq ?_
  filter_upwards [lt_mem_nhds hr] with s hs using ray_norm hw hs.le

/-- the level slice t = T of flat space-time -/
def level (T : ℝ) : Slice where
  f := fun _ => T
  v := fun _ => 1
  ka := fun _ => 0
  nu := fun _ => 0
  ga := fun _ => 1
  m := fun _ => 1
  N := fun _ => 0
  u := fun x => T - ‖x‖
  A := fun _ _ p => A0 p
  B := fun _ _ _ => 0

variable (Z : Zone) {T : ℝ}

/-- the level slice meets H1 -/
theorem level_h1 (hT : 0 ≤ T) : H1 Z T (level T) where
  slopes := fun _ _ => differentiableAt_const _
  second_slopes := fun x _ => by
    have : fderiv ℝ (level T).f = fun _ => 0 := funext fun y => fderiv_const_apply _
    rw [this]; exact differentiableAt_const _
  after_start := fun _ _ => hT
  far_time := tendsto_const_nhds
  spacelike := fun x y _ => by
    change |T - T| ≤ _
    rw [sub_self, abs_zero]; positivity

/-- the level slice meets H2: nothing bends, it costs nothing -/
theorem level_h2 : H2 Z (level T) where
  v_pos := fun _ _ => one_pos
  v_le := fun _ _ => le_rfl
  v_far := tendsto_const_nhds
  ka_nonneg := fun _ _ => le_rfl
  nu_nonneg := fun _ _ => le_rfl
  m_nonneg := fun _ _ => zero_le_one
  volume := fun x _ => by
    change (1 - Z.om ‖x‖) / 1 ≤ 1
    have := Z.om_nonneg ‖x‖; rw [div_one]; linarith
  finite := by simp [level]
  mass := by
    have h1 := Z.E_pos; have h2 := Real.pi_pos
    have : ∫ x in far Z.R1, (8 * (level T).nu x ^ 2 + (level T).ka x ^ 2 * (level T).v x ^ 2) * (level T).m x = 0 := by simp [level]
    rw [this]; positivity

/-- the level slice meets H3: nothing leans -/
theorem level_h3 : H3 Z (level T) where
  ga_ge := fun _ _ => le_rfl
  ga_far := tendsto_const_nhds
  N_nonneg := fun _ _ => le_rfl
  v_slope := fun _ _ _ _ => differentiableAt_const _
  v_rate := fun w _ r _ => by
    have : deriv (ray (level T).v w) r = 0 := deriv_const _ _
    rw [this, abs_zero]; change 0 ≤ _ * 0; rw [mul_zero]
  ga_slope := fun _ _ _ _ => differentiableAt_const _
  ga_rate := fun w _ r _ _ => by
    have : deriv (ray (level T).ga w) r = 0 := deriv_const _ _
    rw [this, abs_zero]; change 0 ≤ _ * (_ * 0 + _ * 0); rw [mul_zero, mul_zero, add_zero, mul_zero]

/-- the level slice has no slope along a ray -/
theorem level_ray (w : Space) (r : ℝ) : deriv (ray (level T).f w) r = 0 := deriv_const _ _

/-- the level slice meets H4 -/
theorem level_h4 : H4 Z (level T) where
  slope_le := fun w _ r _ => by have := Z.om_nonneg r; rw [level_ray, abs_zero]; linarith
  slope_lean := fun w _ r _ _ => by have := Z.om_nonneg r; rw [level_ray, abs_zero]; positivity

/-- its `u = t - r` falls at the rate 1 -/
theorem level_u {w : Space} (hw : ‖w‖ = 1) {r : ℝ} (hr : Z.R1 < r) : HasDerivAt (ray (level T).u w) (-1) r :=
  (ray_dist hw (Z.R1_pos.trans hr)).const_sub T

/-- the level slice meets H5: the frame is steady -/
theorem level_h5 : H5 Z (level T) where
  u_slope := fun _ hw _ hr => (level_u Z hw hr).differentiableAt
  u_rate := fun w hw r hr => by
    rw [(level_u Z hw hr).deriv, level_ray]; simpa using Z.om_nonneg r
  u_near := fun x _ => by
    change |T - ‖x‖ - (T - ‖x‖)| ≤ _
    have := Z.δ_pos
    rw [sub_self, abs_zero]; positivity
  steady := fun x _ => by
    have := Z.C_pos
    change 0 ≤ _; positivity

/-- the level slice meets H7 -/
theorem level_h7 : H7 Z (level T) := fun _ hw _ hr _ => by rw [(level_u Z hw hr).deriv]; norm_num

/-- the level slice meets H8: it is even -/
theorem level_h8 : H8 Z (level T) where
  positive := fun _ _ _ _ _ _ hp => A0_pos (hp.trans_lt (by norm_num))
  near_flat := fun x _ _ _ _ _ _ i j => by
    have := Z.C_pos
    change |A0 _ i j - A0 _ i j| ≤ _
    rw [sub_self, abs_zero]; positivity
  low := fun x _ t _ ht _ _ => by
    have := Z.C_pos
    change |(0 : ℝ)| ≤ _
    rw [abs_zero]; positivity
  even := fun x _ _ => by
    have h : ∀ i j, slope2 (level T).f x i j = 0 := fun i j => by
      have : fderiv ℝ (level T).f = fun _ => 0 := funext fun y => fderiv_const_apply _
      rw [slope2, this]; simp
    simp only [h, mul_zero, Finset.sum_const_zero, zero_add]; rfl

/-- the level slice stays under the light r = t as long as T ≤ R1 -/
theorem level_h6 (hT : T ≤ Z.R1) : H6 Z (level T) := fun x hx => by
  have h1 := Z.om_nonneg ‖x‖
  have h2 : Z.R1 < ‖x‖ := hx
  change T ≤ _
  nlinarith [norm_nonneg x]

/-- **T7.** In every far zone H1 to H8 can be met: level slices of flat space-time, 0 ≤ T ≤ R1. -/
theorem hypotheses_can_be_met (h0 : 0 ≤ T) (hT : T ≤ Z.R1) : EvenSlice Z T (level T) :=
  ⟨level_h1 Z h0, level_h2 Z, level_h3 Z, level_h4 Z, level_h5 Z, level_h6 Z hT, level_h7 Z, level_h8 Z⟩

/-- **T8 (a): the last light is needed.** In every far zone and for every T ≥ 0 there is a slice that meets all but H6. -/
theorem last_light_is_needed : ∀ T, 0 ≤ T → ∃ S, H1 Z T S ∧ H2 Z S ∧ H3 Z S ∧ H4 Z S ∧ H5 Z S ∧ H7 Z S ∧ H8 Z S := fun T h0 =>
  ⟨level T, level_h1 Z h0, level_h2 Z, level_h3 Z, level_h4 Z, level_h5 Z, level_h7 Z, level_h8 Z⟩

/-- so the time `T*` of the theorem is never below R1 -/
theorem Tstar_ge {Tstar : ℝ} (h : ∀ T, Tstar ≤ T → ∀ S : Slice, ¬ EvenSlice Z T S) : Z.R1 < Tstar := by
  by_contra hc
  exact h Z.R1 (not_lt.mp hc) (level Z.R1) (hypotheses_can_be_met Z Z.R1_pos.le le_rfl)

end

end LCC28
