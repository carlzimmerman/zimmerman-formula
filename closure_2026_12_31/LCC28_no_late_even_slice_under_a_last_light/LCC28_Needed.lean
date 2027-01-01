import LCC28_Hanging

/-!
# LCC28, part 15: the hanging slice meets all but the bound by the mass (T8 b, end)

For every T > 0 the slice of part 14 meets H1 and H3 to H8 in every far zone. H2 it meets with some energy that depends on T, so no time
`T*` can serve for all energies.
Information only; adopts nothing; moves no gate word.
-/

open MeasureTheory Set Filter Topology Metric
open scoped Gradient InnerProductSpace

namespace LCC28

noncomputable section

/-- the hanging slice of size `a` in flat space-time: its time, its lean, its bending, its volume, and `u = t - r` -/
def hang (a : ℝ) : Slice where
  f := fun x => hangH a (‖x‖ ^ 2)
  v := fun _ => 1
  ka := fun x => √6 * a ^ 2 / ‖x‖ ^ 3
  nu := fun _ => 0
  ga := fun x => √(1 + (a / ‖x‖) ^ 4)
  m := fun x => (√(1 + (a / ‖x‖) ^ 4))⁻¹
  N := fun _ => 0
  u := fun x => hangH a (‖x‖ ^ 2) - ‖x‖
  A := fun _ _ p => A0 p
  B := fun _ _ _ => 0

variable (Z : Zone) {a T : ℝ}

/-- the time of the hanging slice at the place x -/
theorem hang_f (a : ℝ) (x : Space) : (hang a).f x = a * G (‖x‖ / a) := by
  change hangH a (‖x‖ ^ 2) = _
  rw [hangH, Real.sqrt_sq (norm_nonneg x)]

/-- the shape changes by no more than its argument -/
theorem G_close (x y : ℝ) : |G x - G y| ≤ |x - y| := by
  have h0 : ∀ y, HasDerivAt (fun y => y - G y) (1 - g1 y) y := fun y => (hasDerivAt_id y).sub (G_slope y)
  have h : Monotone fun y => y - G y := monotone_of_deriv_nonneg (fun y => (h0 y).differentiableAt) fun y => by
    rw [(h0 y).deriv]; linarith [g1_le y]
  rcases le_total x y with hxy | hxy
  · have h1 := h hxy; have h2 := G_mono.monotone hxy
    simp only at h1
    rw [abs_sub_comm, abs_sub_comm x, abs_of_nonneg (by linarith), abs_of_nonneg (by linarith)]; linarith
  · have h1 := h hxy; have h2 := G_mono.monotone hxy
    simp only at h1
    rw [abs_of_nonneg (by linarith), abs_of_nonneg (by linarith)]; linarith

/-- in the far zone r is positive -/
theorem far_norm {x : Space} (hx : x ∈ far Z.R1) : 0 < ‖x‖ := Z.R1_pos.trans hx

/-- `hangH1` is the slope of `hangH` all around a place -/
theorem hang_near (ha : 0 < a) {x : Space} (hx : 0 < ‖x‖) : ∀ᶠ y in 𝓝 (‖x‖ ^ 2), HasDerivAt (hangH a) (hangH1 a y) y :=
  (lt_mem_nhds (show 0 < ‖x‖ ^ 2 by positivity)).mono fun _ hy => hangH_slope ha hy

/-- the hanging slice meets H1, with the far time `a` times `reach` -/
theorem hang_h1 (ha : 0 < a) (hT : a * reach = T) : H1 Z T (hang a) where
  slopes := fun x hx => (round_slope (hangH_slope ha (show 0 < ‖x‖ ^ 2 by have := far_norm Z hx; positivity))).differentiableAt
  second_slopes := fun x hx =>
    (round_second (hang_near ha (far_norm Z hx)) (hangH1_slope (show 0 < ‖x‖ ^ 2 by have := far_norm Z hx; positivity))).differentiableAt
  after_start := fun x _ => by
    rw [hang_f]
    have h1 := G_mono.monotone (show 0 ≤ ‖x‖ / a by positivity)
    rw [G_zero] at h1; positivity
  far_time := by
    have h1 : Tendsto (fun x : Space => a * G (‖x‖ / a)) (cocompact Space) (𝓝 (a * reach)) :=
      (G_far.comp ((tendsto_norm_cocompact_atTop (E := Space)).atTop_div_const ha)).const_mul a
    rw [hT] at h1
    exact h1.congr fun x => (hang_f a x).symm
  spacelike := fun x y _ => by
    rw [hang_f, hang_f, ← mul_sub, abs_mul, abs_of_pos ha]
    have h1 := G_close (‖x‖ / a) (‖y‖ / a)
    have h2 := abs_norm_sub_norm_le x y
    rw [← sub_div, abs_div, abs_of_pos ha, le_div_iff₀ ha] at h1
    have h3 := norm_nonneg (x - y)
    linarith

/-- the slope of the hanging slice along a ray -/
theorem hang_ray (ha : 0 < a) {w : Space} (hw : ‖w‖ = 1) {r : ℝ} (hr : 0 < r) : HasDerivAt (ray (hang a).f w) (g1 (r / a)) r := by
  have h1 : HasDerivAt (fun s : ℝ => a * G (s / a)) (g1 (r / a)) r := by
    refine (((G_slope (r / a)).comp r ((hasDerivAt_id r).div_const a)).const_mul a).congr_deriv ?_
    field_simp
  refine h1.congr_of_eventuallyEq ?_
  filter_upwards [lt_mem_nhds hr] with s hs
  rw [ray, hang_f, ray_norm hw hs.le]

/-- the slope of its `u = t - r` along a ray -/
theorem hang_u (ha : 0 < a) {w : Space} (hw : ‖w‖ = 1) {r : ℝ} (hr : 0 < r) : HasDerivAt (ray (hang a).u w) (g1 (r / a) - 1) r :=
  (hang_ray ha hw hr).sub (ray_dist hw hr)

/-- the lean along a ray -/
theorem hang_ga {w : Space} (hw : ‖w‖ = 1) {r : ℝ} (hr : 0 < r) :
    HasDerivAt (ray (hang a).ga w) (-(2 * a ^ 4 / (r ^ 5 * √(1 + (a / r) ^ 4)))) r := by
  have h0 : HasDerivAt (fun s : ℝ => a / s) (-(a / r ^ 2)) r := by
    refine ((hasDerivAt_inv hr.ne').const_mul a).congr_deriv ?_
    rw [div_eq_mul_inv]; ring
  have hp : 0 < 1 + (a / r) ^ 4 := by positivity
  have h1 : HasDerivAt (fun s : ℝ => √(1 + (a / s) ^ 4)) (-(2 * a ^ 4 / (r ^ 5 * √(1 + (a / r) ^ 4)))) r := by
    refine ((Real.hasDerivAt_sqrt hp.ne').comp r ((h0.pow 4).const_add 1)).congr_deriv ?_
    have h4 := Real.sqrt_pos.mpr hp
    simp only [Nat.cast_ofNat, Nat.add_one_sub_one]
    field_simp
    ring
  refine h1.congr_of_eventuallyEq ?_
  filter_upwards [lt_mem_nhds hr] with s hs
  change √(1 + (a / ‖s • w‖) ^ 4) = _
  rw [ray_norm hw hs.le]

/-- the hanging slice meets H3 -/
theorem hang_h3 : H3 Z (hang a) where
  ga_ge := fun x _ => Real.one_le_sqrt.mpr (by have : 0 ≤ (a / ‖x‖) ^ 4 := by positivity
                                               linarith)
  ga_far := by
    have h1 : Tendsto (fun x : Space => a / ‖x‖) (cocompact Space) (𝓝 0) := (tendsto_norm_cocompact_atTop (E := Space)).const_div_atTop a
    have h2 := (Real.continuous_sqrt.tendsto _).comp ((h1.pow 4).const_add 1)
    rw [zero_pow (by norm_num), add_zero, Real.sqrt_one] at h2
    exact h2
  N_nonneg := fun _ _ => le_rfl
  v_slope := fun _ _ _ _ => differentiableAt_const _
  v_rate := fun w _ r _ => by
    have : deriv (ray (hang a).v w) r = 0 := deriv_const _ _
    rw [this, abs_zero]; change 0 ≤ _ * 0; rw [mul_zero]
  ga_slope := fun _ hw _ hr => (hang_ga hw (Z.R1_pos.trans hr)).differentiableAt
  ga_rate := fun w hw r hr _ => by
    have hr0 := Z.R1_pos.trans hr
    have ho := Z.om_nonneg r
    rw [(hang_ga hw hr0).deriv, abs_neg, abs_of_nonneg (by positivity)]
    change _ ≤ (1 + Z.om r) * (√3 * (√6 * a ^ 2 / ‖r • w‖ ^ 3) + 7 * 0)
    rw [ray_norm hw hr0.le, mul_zero, add_zero]
    have h1 : (a / r) ^ 2 ≤ √(1 + (a / r) ^ 4) := Real.le_sqrt_of_sq_le (by nlinarith [sq_nonneg ((a / r) ^ 2)])
    have h2 : 2 * a ^ 4 / (r ^ 5 * √(1 + (a / r) ^ 4)) ≤ 2 * a ^ 2 / r ^ 3 := by
      rw [div_le_div_iff₀ (by positivity) (by positivity)]
      have h3 : 2 * a ^ 4 * r ^ 3 = 2 * a ^ 2 * (r ^ 5 * (a / r) ^ 2) := by field_simp
      rw [h3]; gcongr
    have h4 : 2 ≤ √3 * √6 := by
      rw [← Real.sqrt_mul (by norm_num)]; exact Real.le_sqrt_of_sq_le (by norm_num)
    have h5 : 2 * a ^ 2 / r ^ 3 ≤ √3 * (√6 * a ^ 2 / r ^ 3) := by
      rw [show √3 * (√6 * a ^ 2 / r ^ 3) = (√3 * √6) * a ^ 2 / r ^ 3 by ring]; gcongr
    have h6 : 0 ≤ √3 * (√6 * a ^ 2 / r ^ 3) := by positivity
    nlinarith

/-- the hanging slice meets H4 -/
theorem hang_h4 (ha : 0 < a) : H4 Z (hang a) where
  slope_le := fun w hw r hr => by
    rw [(hang_ray ha hw (Z.R1_pos.trans hr)).deriv, abs_of_pos (g1_pos _)]
    have := Z.om_nonneg r; linarith [g1_le (r / a)]
  slope_lean := fun w hw r hr _ => by
    have hr0 := Z.R1_pos.trans hr
    rw [(hang_ray ha hw hr0).deriv, abs_of_pos (g1_pos _)]
    have h1 : g1 (r / a) ≤ √(1 - 1 / (hang a).ga (r • w) ^ 2) := by
      refine Real.le_sqrt_of_sq_le (le_of_eq ?_)
      change _ = 1 - 1 / √(1 + (a / ‖r • w‖) ^ 4) ^ 2
      rw [ray_norm hw hr0.le, Real.sq_sqrt (by positivity), g1, inv_pow, Real.sq_sqrt (by positivity)]
      field_simp; ring
    have := Z.om_nonneg r; linarith

/-- the hanging slice meets H5 -/
theorem hang_h5 (ha : 0 < a) : H5 Z (hang a) where
  u_slope := fun _ hw _ hr => (hang_u ha hw (Z.R1_pos.trans hr)).differentiableAt
  u_rate := fun w hw r hr => by
    rw [(hang_u ha hw (Z.R1_pos.trans hr)).deriv, (hang_ray ha hw (Z.R1_pos.trans hr)).deriv, sub_self, abs_zero]
    exact Z.om_nonneg r
  u_near := fun x _ => by
    change |hangH a (‖x‖ ^ 2) - ‖x‖ - (hangH a (‖x‖ ^ 2) - ‖x‖)| ≤ _
    have := Z.δ_pos
    rw [sub_self, abs_zero]; positivity
  steady := fun x _ => by
    have := Z.C_pos
    change 0 ≤ _; positivity

/-- it leans outward under the light r = t -/
theorem hang_h6 (ha : 0 < a) : H6 Z (hang a) := fun x _ => by
  rw [hang_f]
  have h1 := G_le (show 0 ≤ ‖x‖ / a by positivity)
  have h2 : a * G (‖x‖ / a) ≤ ‖x‖ := by
    calc a * G (‖x‖ / a) ≤ a * (‖x‖ / a) := by gcongr
      _ = ‖x‖ := by field_simp
  have h3 := Z.om_nonneg ‖x‖
  nlinarith [norm_nonneg x]

/-- the hanging slice meets H7 -/
theorem hang_h7 (ha : 0 < a) : H7 Z (hang a) := fun w hw r hr _ => by
  rw [(hang_u ha hw (Z.R1_pos.trans hr)).deriv]; linarith [g1_le (r / a)]

/-- the hanging slice meets H8: it is even -/
theorem hang_h8 (ha : 0 < a) : H8 Z (hang a) where
  positive := fun _ _ _ _ _ _ hp => A0_pos (hp.trans_lt (by norm_num))
  near_flat := fun x _ _ _ _ _ _ i j => by
    have := Z.C_pos
    change |A0 _ i j - A0 _ i j| ≤ _
    rw [sub_self, abs_zero]; positivity
  low := fun x _ t _ ht _ _ => by
    have := Z.C_pos
    change |(0 : ℝ)| ≤ _
    rw [abs_zero]; positivity
  even := fun x hx _ => by
    have hx0 := far_norm Z hx
    have hy : 0 < ‖x‖ ^ 2 := by positivity
    have h1 : ∇ (hang a).f x = (2 * hangH1 a (‖x‖ ^ 2)) • x := round_grad (hangH_slope ha hy)
    have h2 : ∀ i j, slope2 (hang a).f x i j = (if i = j then 2 * hangH1 a (‖x‖ ^ 2) else 0) + 4 * hangH2 a (‖x‖ ^ 2) * (x i * x j) :=
      round_slope2 (hang_near ha hx0) (hangH1_slope hy)
    change ∑ i, ∑ j, A0 (∇ (hang a).f x) i j * slope2 (hang a).f x i j + 0 = 0
    simp only [h1, h2, add_zero]
    exact hang_even ha hx0

/-- its bending can be added up over the far zone -/
theorem hang_finite : IntegrableOn (fun x => (8 * (hang a).nu x ^ 2 + (hang a).ka x ^ 2 * (hang a).v x ^ 2) * (hang a).m x) (far Z.R1) := by
  have hi : Integrable (fun x : Space => 384 * a ^ 4 * (1 + ‖x‖) ^ (-(6 : ℝ))) :=
    (integrable_one_add_norm (by rw [finrank_euclideanSpace, Fintype.card_fin]; norm_num)).const_mul _
  refine Integrable.mono' hi.integrableOn ?_ ?_
  · refine Measurable.aestronglyMeasurable ?_
    change Measurable fun x : Space => (8 * 0 ^ 2 + (√6 * a ^ 2 / ‖x‖ ^ 3) ^ 2 * 1 ^ 2) * (√(1 + (a / ‖x‖) ^ 4))⁻¹
    fun_prop
  · refine (ae_restrict_mem (isOpen_far _).measurableSet).mono fun x hx => ?_
    have hx0 := far_norm Z hx
    have hx1 : 1 ≤ ‖x‖ := Z.one_le_R1.trans (le_of_lt hx)
    change ‖(8 * (0 : ℝ) ^ 2 + (√6 * a ^ 2 / ‖x‖ ^ 3) ^ 2 * 1 ^ 2) * (√(1 + (a / ‖x‖) ^ 4))⁻¹‖ ≤ _
    have h1 : (√(1 + (a / ‖x‖) ^ 4))⁻¹ ≤ 1 := inv_le_one_of_one_le₀ (Real.one_le_sqrt.mpr (by
      have : 0 ≤ (a / ‖x‖) ^ 4 := by positivity
      linarith))
    have h6 : √6 ^ 2 = 6 := Real.sq_sqrt (by norm_num)
    have e1 : (8 * (0 : ℝ) ^ 2 + (√6 * a ^ 2 / ‖x‖ ^ 3) ^ 2 * 1 ^ 2) = 6 * a ^ 4 / ‖x‖ ^ 6 := by
      rw [div_pow, mul_pow, h6]; ring
    rw [e1, Real.norm_of_nonneg (by positivity)]
    calc 6 * a ^ 4 / ‖x‖ ^ 6 * (√(1 + (a / ‖x‖) ^ 4))⁻¹ ≤ 6 * a ^ 4 / ‖x‖ ^ 6 := mul_le_of_le_one_right (by positivity) h1
      _ = 384 * a ^ 4 / (2 * ‖x‖) ^ 6 := by field_simp; ring
      _ ≤ 384 * a ^ 4 / (1 + ‖x‖) ^ 6 := by gcongr; linarith
      _ = _ := by
        rw [Real.rpow_neg (by positivity), div_eq_mul_inv]; norm_cast

/-- **H2 but for its last line:** the energy has to be chosen to fit -/
theorem hang_h2 : ∃ E0 : ℝ, 0 < E0 ∧ ∀ Z' : Zone, Z'.R1 = Z.R1 → E0 ≤ Z'.E → H2 Z' (hang a) := by
  set I := ∫ x in far Z.R1, (8 * (hang a).nu x ^ 2 + (hang a).ka x ^ 2 * (hang a).v x ^ 2) * (hang a).m x with hI
  have hpi := Real.pi_pos
  refine ⟨|I| + 1, by positivity, fun Z' hZ hE => ?_⟩
  have hv : ∀ x : Space, 1 ≤ √(1 + (a / ‖x‖) ^ 4) := fun x => Real.one_le_sqrt.mpr (by
    have : 0 ≤ (a / ‖x‖) ^ 4 := by positivity
    linarith)
  exact
  { v_pos := fun _ _ => one_pos
    v_le := fun _ _ => le_rfl
    v_far := tendsto_const_nhds
    ka_nonneg := fun x _ => by change 0 ≤ √6 * a ^ 2 / ‖x‖ ^ 3; positivity
    nu_nonneg := fun _ _ => le_rfl
    m_nonneg := fun x _ => by change 0 ≤ (√(1 + (a / ‖x‖) ^ 4))⁻¹; positivity
    volume := fun x _ => by
      change (1 - Z'.om ‖x‖) / √(1 + (a / ‖x‖) ^ 4) ≤ (√(1 + (a / ‖x‖) ^ 4))⁻¹
      have h1 := Z'.om_nonneg ‖x‖
      have h2 := hv x
      rw [inv_eq_one_div]; gcongr; linarith
    finite := by rw [hZ]; exact hang_finite Z
    mass := by
      rw [hZ, ← hI]
      have h3 : I ≤ Z'.E := (le_abs_self I).trans (by linarith)
      have h4 := Z'.E_pos
      nlinarith [Real.pi_gt_three] }

/-- the size of the hanging slice that reaches the far time `T` -/
theorem size_ok (hT : 0 < T) : 0 < T / reach ∧ T / reach * reach = T :=
  ⟨div_pos hT reach_pos, div_mul_cancel₀ _ reach_pos.ne'⟩

/-- **T8 (b): the mass is needed.** In every far zone and for every T > 0 there is a slice that meets all but H2. -/
theorem mass_is_needed : ∀ T, 0 < T → ∃ S, H1 Z T S ∧ H3 Z S ∧ H4 Z S ∧ H5 Z S ∧ H6 Z S ∧ H7 Z S ∧ H8 Z S := fun _ hT => by
  obtain ⟨ha, hTa⟩ := size_ok hT
  exact ⟨hang _, hang_h1 Z ha hTa, hang_h3 Z, hang_h4 Z ha, hang_h5 Z ha, hang_h6 Z ha, hang_h7 Z ha, hang_h8 Z ha⟩

/-- the same far zone with another energy -/
def Zone.withEnergy (Z : Zone) (E0 : ℝ) (h : 0 < E0) : Zone := { Z with E := E0, E_pos := h }

/-- **T8 (b), with the energy not fixed:** for every T > 0 there is an energy with which all of H1 to H8 can be met. So the time `T*` must
depend on the energy. -/
theorem energy_must_be_fixed : ∀ T, 0 < T → ∃ (E0 : ℝ) (h : 0 < E0) (S : Slice), EvenSlice (Z.withEnergy E0 h) T S := fun _ hT => by
  obtain ⟨ha, hTa⟩ := size_ok hT
  obtain ⟨E0, hE0, h2⟩ := hang_h2 Z (a := _ / reach)
  exact ⟨E0, hE0, hang _, hang_h1 _ ha hTa, h2 _ rfl le_rfl, hang_h3 _, hang_h4 _ ha, hang_h5 _ ha, hang_h6 _ ha, hang_h7 _ ha, hang_h8 _ ha⟩

/-- put as a statement about `T*`: no time serves for all energies -/
theorem no_time_for_all_energies :
    ¬ ∃ Tstar : ℝ, ∀ (E0 : ℝ) (h : 0 < E0) (T : ℝ), Tstar ≤ T → ∀ S : Slice, ¬ EvenSlice (Z.withEnergy E0 h) T S := by
  rintro ⟨Tstar, h⟩
  obtain ⟨E0, hE0, S, hS⟩ := energy_must_be_fixed Z (max Tstar 1) (one_pos.trans_le (le_max_right _ _))
  exact h E0 hE0 _ (le_max_left _ _) S hS

end

end LCC28
