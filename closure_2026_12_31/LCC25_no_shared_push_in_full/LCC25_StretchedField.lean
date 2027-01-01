import LCC25_BlindNumbering

/-! LCC25, part 15: the field of a small satellite for an energy that is not quadratic, to first order. It
is the round field, stretched by the second slopes `B` of the energy at the host's flux. All bounds needed
in part 16 are here. -/
namespace LCC25
open Finset MeasureTheory Set Filter Topology

/-- a symmetric positive table, as a linear map -/
structure Stiff (B : V →L[ℝ] V) (m : ℝ) : Prop where
  pos : 0 < m
  symm : ∀ v w, dot (B v) w = dot (B w) v
  coercive : ∀ v, m * ‖v‖ ^ 2 ≤ dot (B v) v

/-- inner product with a fixed triple, as a linear map -/
noncomputable def dotL (v : V) : V →L[ℝ] ℝ := ∑ k, v k • (ContinuousLinearMap.proj k : V →L[ℝ] ℝ)

theorem dotL_apply (v w : V) : dotL v w = dot v w := by simp [dotL, dot]

theorem dot_single (v : V) (j : Fin 3) : dot v (Pi.single j 1) = v j := by simp [dot, Pi.single_apply]

theorem abs_dot_le (v w : V) : |dot v w| ≤ 3 * (‖v‖ * ‖w‖) := by
  refine (abs_sum_le_sum_abs _ _).trans ((sum_le_sum (g := fun _ => ‖v‖ * ‖w‖) fun k _ => ?_).trans (le_of_eq ?_))
  · rw [abs_mul]; exact mul_le_mul (norm_le_pi_norm v k) (norm_le_pi_norm w k) (abs_nonneg _) (norm_nonneg _)
  · rw [sum_const, card_univ, Fintype.card_fin, nsmul_eq_mul]; norm_num

/-- `1 + x·Bx` -/
noncomputable def sB (B : V →L[ℝ] V) (x : V) : ℝ := 1 + dot (B x) x

/-- the push: the host's `h0` and the satellite's own, of strength `ε` -/
noncomputable def field (B : V →L[ℝ] V) (h0 : V) (ε : ℝ) (x : V) : V :=
  h0 + ε • (sB B x ^ (-3 / 2 : ℝ) • B x)

/-- its slopes -/
noncomputable def fieldD (B : V →L[ℝ] V) (ε : ℝ) (x : V) : V →L[ℝ] V :=
  ε • (sB B x ^ (-3 / 2 : ℝ) • B - (3 * sB B x ^ (-5 / 2 : ℝ)) • (dotL (B x)).smulRight (B x))

theorem fieldD_apply (B : V →L[ℝ] V) (ε : ℝ) (x v : V) : fieldD B ε x v
    = ε • (sB B x ^ (-3 / 2 : ℝ) • B v - (3 * sB B x ^ (-5 / 2 : ℝ) * dot (B x) v) • B x) := by
  simp [fieldD, dotL_apply, smul_smul]

variable {B : V →L[ℝ] V} {m : ℝ}

theorem one_le_sB (h : Stiff B m) (x : V) : 1 + m * ‖x‖ ^ 2 ≤ sB B x := by
  unfold sB; linarith [h.coercive x]

theorem sB_pos (h : Stiff B m) (x : V) : 0 < sB B x := by
  have := one_le_sB h x
  have h2 : 0 ≤ m * ‖x‖ ^ 2 := mul_nonneg h.pos.le (sq_nonneg _)
  linarith

theorem hasFDerivAt_sB (h : Stiff B m) (x : V) : HasFDerivAt (sB B) ((2 : ℝ) • dotL (B x)) x := by
  have h1 : HasFDerivAt (fun z => ∑ k, B z k * z k)
      (∑ k, (B x k • (ContinuousLinearMap.proj k : V →L[ℝ] ℝ)
        + x k • ((ContinuousLinearMap.proj k : V →L[ℝ] ℝ).comp B))) x :=
    HasFDerivAt.fun_sum fun k _ => (((ContinuousLinearMap.proj k : V →L[ℝ] ℝ).comp B).hasFDerivAt.mul
      (ContinuousLinearMap.proj k : V →L[ℝ] ℝ).hasFDerivAt)
  have h2 : (∑ k, (B x k • (ContinuousLinearMap.proj k : V →L[ℝ] ℝ)
        + x k • ((ContinuousLinearMap.proj k : V →L[ℝ] ℝ).comp B))) = (2 : ℝ) • dotL (B x) := by
    apply ContinuousLinearMap.ext
    intro v
    have hs := h.symm v x
    rw [_root_.sum_apply, smul_apply, dotL_apply]
    simp only [add_apply, smul_apply, ContinuousLinearMap.proj_apply, ContinuousLinearMap.comp_apply, smul_eq_mul]
    simp only [dot, Fin.sum_univ_three] at hs ⊢
    linarith
  rw [h2] at h1
  exact h1.const_add 1

theorem hasFDerivAt_field (h : Stiff B m) (h0 : V) (ε : ℝ) (x : V) :
    HasFDerivAt (field B h0 ε) (fieldD B ε x) x := by
  have h1 := (Real.hasDerivAt_rpow_const (p := (-3 / 2 : ℝ)) (Or.inl (sB_pos h x).ne')).comp_hasFDerivAt x
    (hasFDerivAt_sB h x)
  have h2 := ((h1.smul B.hasFDerivAt).const_smul ε).const_add h0
  refine h2.congr_fderiv ?_
  apply ContinuousLinearMap.ext
  intro v
  rw [fieldD_apply]
  simp only [smul_apply, add_apply, ContinuousLinearMap.smulRight_apply, dotL_apply, smul_eq_mul, Function.comp_apply]
  rw [show (-3 / 2 - 1 : ℝ) = -5 / 2 by norm_num]
  module

theorem no_curl_field (h : Stiff B m) (h0 : V) (ε : ℝ) (x : V) (i j : Fin 3) :
    D j (fun z => field B h0 ε z i) x = D i (fun z => field B h0 ε z j) x := by
  have e (k l : Fin 3) : D l (fun z => field B h0 ε z k) x = fieldD B ε x (Pi.single l 1) k := by
    unfold D
    rw [((hasFDerivAt_pi'.1 (hasFDerivAt_field h h0 ε x)) k).fderiv]; rfl
  have hs := h.symm (Pi.single j 1) (Pi.single i 1)
  rw [dot_single, dot_single] at hs
  rw [e, e, fieldD_apply, fieldD_apply]
  simp only [Pi.smul_apply, Pi.sub_apply, smul_eq_mul, dot_single, hs]
  ring

/-- the one power that is needed: `w = 1/√s` -/
theorem root_facts {s : ℝ} (hs : 1 ≤ s) : 0 < s ^ (-(1 / 2) : ℝ) ∧ s ^ (-(1 / 2) : ℝ) ≤ 1 ∧
    (s ^ (-(1 / 2) : ℝ)) ^ 2 * s = 1 ∧ s ^ (-3 / 2 : ℝ) = (s ^ (-(1 / 2) : ℝ)) ^ 3 ∧
    s ^ (-5 / 2 : ℝ) = (s ^ (-(1 / 2) : ℝ)) ^ 5 ∧ s ^ (-4 / 2 : ℝ) = (s ^ (-(1 / 2) : ℝ)) ^ 4 := by
  have h0 : 0 < s := by linarith
  have e : (s ^ (-(1 / 2) : ℝ)) ^ 2 * s = 1 := by
    rw [← Real.rpow_natCast, ← Real.rpow_mul h0.le]
    rw [show (-(1 / 2) * ((2 : ℕ) : ℝ) : ℝ) = -1 by norm_num, Real.rpow_neg_one, inv_mul_cancel₀ h0.ne']
  have hw := Real.rpow_pos_of_pos h0 (-(1 / 2))
  refine ⟨hw, ?_, e, ?_, ?_, ?_⟩
  · by_contra h
    nlinarith
  · rw [← Real.rpow_natCast, ← Real.rpow_mul h0.le]; norm_num
  · rw [← Real.rpow_natCast, ← Real.rpow_mul h0.le]; norm_num
  · rw [← Real.rpow_natCast, ← Real.rpow_mul h0.le]; norm_num

/-- `w = 1/√(1 + x·Bx)`; it falls off like `1/|x|` -/
noncomputable def wB (B : V →L[ℝ] V) (x : V) : ℝ := sB B x ^ (-(1 / 2) : ℝ)

/-- **All bounds of the satellite's own field.** -/
theorem field_bounds (h : Stiff B m) {ε : ℝ} (hε : 0 ≤ ε) (h0 x : V) :
    0 < wB B x ∧ wB B x ≤ 1 ∧ m * (‖x‖ * wB B x) ^ 2 ≤ 1 ∧ sB B x ^ (-5 / 2 : ℝ) = wB B x ^ 5 ∧
      ‖field B h0 ε x - h0‖ ≤ ε * (‖B‖ * (1 / m + 1)) * wB B x ^ 2 ∧
      (∀ v, ‖fieldD B ε x v‖ ≤ ε * (‖B‖ + 9 * ‖B‖ ^ 2 * (1 / m + 1) ^ 2) * wB B x ^ 3 * ‖v‖) ∧
      ∀ A : V →L[ℝ] V, (∀ v, A (B v) = v) →
        ∑ j, A (fieldD B ε x (Pi.single j 1)) j = 3 * ε * wB B x ^ 5 := by
  have hs := one_le_sB h x
  have hm := h.pos
  have h1 : 1 ≤ sB B x := by nlinarith [mul_nonneg hm.le (sq_nonneg ‖x‖)]
  obtain ⟨w0, w1, w2, w3, w5, _⟩ := root_facts h1
  change 0 < wB B x at w0
  change wB B x ≤ 1 at w1
  change wB B x ^ 2 * sB B x = 1 at w2
  change sB B x ^ (-3 / 2 : ℝ) = wB B x ^ 3 at w3
  change sB B x ^ (-5 / 2 : ℝ) = wB B x ^ 5 at w5
  set w := wB B x
  have hx0 : 0 ≤ ‖x‖ := norm_nonneg x
  have hB0 : 0 ≤ ‖B‖ := norm_nonneg B
  have hBx (v : V) : ‖B v‖ ≤ ‖B‖ * ‖v‖ := B.le_opNorm v
  have a1 : m * (‖x‖ * w) ^ 2 ≤ 1 := by
    have : w ^ 2 * (1 + m * ‖x‖ ^ 2) ≤ w ^ 2 * sB B x := mul_le_mul_of_nonneg_left hs (sq_nonneg w)
    rw [w2] at this
    nlinarith [sq_nonneg w]
  have a2 : ‖x‖ * w ≤ 1 / m + 1 := by
    have h2 : (‖x‖ * w) ^ 2 ≤ 1 / m := by rw [le_div_iff₀ hm]; linarith
    nlinarith [sq_nonneg (‖x‖ * w - 1)]
  have c0 : 0 ≤ 1 / m + 1 := by positivity
  have t0 : 0 ≤ ‖x‖ * w := by positivity
  refine ⟨w0, w1, a1, w5, ?_, fun v => ?_, fun A hA => ?_⟩
  · have e : field B h0 ε x - h0 = (ε * w ^ 3) • B x := by unfold field; rw [w3]; module
    rw [e, norm_smul, Real.norm_of_nonneg (by positivity)]
    calc ε * w ^ 3 * ‖B x‖ ≤ ε * w ^ 3 * (‖B‖ * ‖x‖) := by gcongr; exact hBx x
      _ = ε * (‖B‖ * (‖x‖ * w)) * w ^ 2 := by ring
      _ ≤ ε * (‖B‖ * (1 / m + 1)) * w ^ 2 := by gcongr
  · rw [fieldD_apply, w3, w5, norm_smul, Real.norm_of_nonneg hε]
    have b1 : ‖w ^ 3 • B v‖ ≤ w ^ 3 * (‖B‖ * ‖v‖) := by
      rw [norm_smul, Real.norm_of_nonneg (by positivity)]; gcongr; exact hBx v
    have b2 : ‖(3 * w ^ 5 * dot (B x) v) • B x‖ ≤ 9 * ‖B‖ ^ 2 * (1 / m + 1) ^ 2 * w ^ 3 * ‖v‖ := by
      rw [norm_smul, Real.norm_eq_abs, abs_mul, abs_of_nonneg (show 0 ≤ 3 * w ^ 5 by positivity)]
      calc 3 * w ^ 5 * |dot (B x) v| * ‖B x‖ ≤ 3 * w ^ 5 * (3 * (‖B‖ * ‖x‖ * ‖v‖)) * (‖B‖ * ‖x‖) := by
            gcongr
            · exact (abs_dot_le _ _).trans (by gcongr; exact hBx x)
            · exact hBx x
        _ = 9 * ‖B‖ ^ 2 * (‖x‖ * w) ^ 2 * w ^ 3 * ‖v‖ := by ring
        _ ≤ _ := by gcongr
    calc ε * ‖w ^ 3 • B v - (3 * w ^ 5 * dot (B x) v) • B x‖
        ≤ ε * (w ^ 3 * (‖B‖ * ‖v‖) + 9 * ‖B‖ ^ 2 * (1 / m + 1) ^ 2 * w ^ 3 * ‖v‖) := by
          gcongr; exact (norm_sub_le _ _).trans (add_le_add b1 b2)
      _ = _ := by ring
  · have e (j : Fin 3) : A (fieldD B ε x (Pi.single j 1)) j = ε * (w ^ 3 - 3 * w ^ 5 * (B x j * x j)) := by
      rw [fieldD_apply, map_smul, map_sub, map_smul, map_smul, hA, hA, dot_single, w3, w5]
      simp only [Pi.smul_apply, Pi.sub_apply, Pi.single_eq_same, smul_eq_mul]; ring
    have e2 : B x 0 * x 0 + B x 1 * x 1 + B x 2 * x 2 = sB B x - 1 := by
      unfold sB dot; rw [Fin.sum_univ_three]; ring
    simp only [e, Fin.sum_univ_three]
    linear_combination (-3 * ε * w ^ 5) * e2 - 3 * ε * w ^ 3 * w2

/-- powers of `w` above the third are integrable -/
theorem integrable_sB (h : Stiff B m) {r : ℝ} (hr : 3 < r) : Integrable fun x : V => sB B x ^ (-r / 2 : ℝ) := by
  have hm := h.pos
  have h1 := integrable_rpow_neg_one_add_norm_sq (E := V) (μ := volume) (r := r) (by simpa using hr)
  have c0 : 0 < min 1 m := lt_min one_pos hm
  refine (h1.const_mul (min 1 m ^ (-r / 2 : ℝ))).mono' ?_ (ae_of_all _ fun x => ?_)
  · have : Continuous fun x : V => sB B x ^ (-r / 2 : ℝ) := by
      have hc : Continuous (sB B) :=
        Differentiable.continuous (𝕜 := ℝ) fun x => (hasFDerivAt_sB h x).differentiableAt
      exact hc.rpow_const fun x => Or.inl (sB_pos h x).ne'
    exact this.aestronglyMeasurable
  · rw [Real.norm_of_nonneg (Real.rpow_nonneg (sB_pos h x).le _)]
    have h2 : min 1 m * (1 + ‖x‖ ^ 2) ≤ sB B x := by
      refine le_trans ?_ (one_le_sB h x)
      rw [mul_add, mul_one]
      exact add_le_add (min_le_left _ _) (mul_le_mul_of_nonneg_right (min_le_right _ _) (sq_nonneg _))
    have h3 : 0 < min 1 m * (1 + ‖x‖ ^ 2) := by positivity
    have h4 := Real.rpow_le_rpow_of_nonpos h3 h2 (show (-r / 2 : ℝ) ≤ 0 by linarith)
    rwa [Real.mul_rpow c0.le (by positivity)] at h4

/-- **The push is the slope of a potential,** the host's even one and the satellite's own well. -/
theorem hasFDerivAt_wellB (h : Stiff B m) (h0 : V) (ε : ℝ) (x : V) :
    HasFDerivAt (fun z => dotL h0 z - ε * wB B z) (dotL (field B h0 ε x)) x := by
  have h1 := (Real.hasDerivAt_rpow_const (p := (-(1 / 2) : ℝ)) (Or.inl (sB_pos h x).ne')).comp_hasFDerivAt x
    (hasFDerivAt_sB h x)
  have h2 := (dotL h0).hasFDerivAt (x := x) |>.fun_sub (h1.const_mul ε)
  refine h2.congr_fderiv ?_
  apply ContinuousLinearMap.ext
  intro v
  have e : dot (field B h0 ε x) v = dot h0 v + ε * (sB B x ^ (-3 / 2 : ℝ) * dot (B x) v) := by
    unfold field dot
    rw [mul_sum, mul_sum, ← sum_add_distrib]
    exact sum_congr rfl fun k _ => by simp only [Pi.add_apply, Pi.smul_apply, smul_eq_mul]; ring
  rw [dotL_apply, e]
  simp only [sub_apply, smul_apply, dotL_apply, smul_eq_mul]
  rw [show (-(1 / 2) - 1 : ℝ) = -3 / 2 by norm_num]; ring

end LCC25
#print axioms LCC25.hasFDerivAt_field
#print axioms LCC25.no_curl_field
#print axioms LCC25.field_bounds
#print axioms LCC25.integrable_sB
#print axioms LCC25.hasFDerivAt_wellB
