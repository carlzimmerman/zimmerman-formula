import LES1_Place
import LES1_Gravity
import LES1_Smooth
/-! LES1: whole bodies (L3, L4, L5, L7). -/
open MeasureTheory Set
open scoped ContDiff RealInnerProductSpace
namespace LES1
open LCC1 LCC1.Par

lemma sq_of {A : Space → Space} (h : MemLp A 2) : Integrable fun x => ‖A x‖ ^ 2 := h.integrable_norm_pow (by norm_num)

/-- a move is integrable: it is square-integrable and ends somewhere -/
lemma move_int {Q : Space → Space} (h : MemLp Q 2) (f : HasCompactSupport Q) : Integrable Q := by
  have hi : Integrable (indicator (tsupport Q) fun _ => (1:ℝ)) := (integrable_indicator_iff (isClosed_tsupport Q).measurableSet).2 (integrableOn_const f.isCompact.measure_lt_top.ne)
  refine (hi.add (sq_of h)).mono' h.1 (ae_of_all _ fun x => ?_)
  by_cases m : x ∈ tsupport Q
  · simp only [Pi.add_apply, indicator_of_mem m]; nlinarith [sq_nonneg (‖Q x‖ - 1), sq_nonneg ‖Q x‖]
  · have : 0 ≤ (indicator (tsupport Q) fun _ => (1:ℝ)) x := indicator_nonneg (fun _ _ => zero_le_one) x
    simpa [image_eq_zero_of_notMem_tsupport m] using this

lemma dot_int {A Q : Space → Space} (hA : Measurable A) {B : ℝ} (hB : ∀ x, ‖A x‖ ≤ B) (hQ : Integrable Q) : Integrable fun x => ⟪A x, Q x⟫ := int_inner hA hB hQ

lemma w_bound (c : Par) {P : Space → Space} {B : ℝ} (hB : ∀ x, ‖P x‖ ≤ B) (x : Space) : ‖c.w (P x)‖ ≤ c.K * B := by
  have := c.w_lip.dist_le_mul (P x) 0
  rw [c.w_zero, dist_zero_right, dist_zero_right, Real.coe_toNNReal _ c.K_pos.le] at this
  exact this.trans (mul_le_mul_of_nonneg_left (hB x) c.K_pos.le)

/-- the push's change is integrable -/
lemma change_int (c : Par) {P Q : Space → Space} (hP : Measurable P) {B : ℝ} (hB : ∀ x, ‖P x‖ ≤ B) (hQ : MemLp Q 2) (hf : HasCompactSupport Q) :
    Integrable fun x => c.W ‖P x + Q x‖ - c.W ‖P x‖ := by
  have wi : Integrable fun x => ⟪c.w (P x), Q x⟫ := dot_int (c.w_lip.continuous.measurable.comp hP) (w_bound c hB) (move_int hQ hf)
  refine (wi.norm.add ((sq_of hQ).const_mul c.K)).mono' ?_ (ae_of_all _ fun x => ?_)
  · exact (c.W_cont.comp_aestronglyMeasurable (hP.aestronglyMeasurable.add hQ.1).norm).sub (c.W_cont.comp_aestronglyMeasurable hP.aestronglyMeasurable.norm)
  · have := c.W_parabola (P x) (Q x) 1
    rw [one_smul, one_mul, one_pow, mul_one] at this
    simp only [Pi.add_apply, Real.norm_eq_abs]
    calc |c.W ‖P x + Q x‖ - c.W ‖P x‖| = |(c.W ‖P x + Q x‖ - c.W ‖P x‖ - ⟪c.w (P x), Q x⟫) + ⟪c.w (P x), Q x⟫| := by ring_nf
      _ ≤ _ := (abs_add_le _ _).trans (by linarith)

/-- gravity takes back at most 2 pi G |Q|^2, summed over space -/
lemma own_pull {c : Par} {Q V : Space → Space} (hQ : MemLp Q 2) (h : Answer c Q V) : -(2 * Real.pi * c.G * ∫ x, ‖Q x‖ ^ 2) ≤ (∫ x, ⟪Q x, V x⟫) / 2 := by
  set k := 4 * Real.pi * c.G with hk
  have k0 : 0 < k := four_pi c
  have b := answer_le hQ h
  have i : Integrable fun x => ⟪Q x, V x⟫ := by
    refine (((sq_of hQ).add (sq_of h.sq))).mono' (hQ.1.inner h.sq.1) (ae_of_all _ fun x => ?_)
    rw [Real.norm_eq_abs]; have := abs_real_inner_le_norm (Q x) (V x)
    simp only [Pi.add_apply]; nlinarith [sq_nonneg (‖Q x‖ - ‖V x‖), sq_nonneg (‖Q x‖ + ‖V x‖)]
  have y : ∀ x, -(k / 2 * ‖Q x‖ ^ 2 + 1 / (2 * k) * ‖V x‖ ^ 2) ≤ ⟪Q x, V x⟫ := fun x => by
    have a := abs_le.1 (abs_real_inner_le_norm (Q x) (V x))
    have : ‖Q x‖ * ‖V x‖ ≤ k / 2 * ‖Q x‖ ^ 2 + 1 / (2 * k) * ‖V x‖ ^ 2 := by
      have e : k / 2 * ‖Q x‖ ^ 2 + 1 / (2 * k) * ‖V x‖ ^ 2 - ‖Q x‖ * ‖V x‖ = (k * ‖Q x‖ - ‖V x‖) ^ 2 / (2 * k) := by field_simp; ring
      have : 0 ≤ (k * ‖Q x‖ - ‖V x‖) ^ 2 / (2 * k) := by positivity
      linarith
    linarith [a.1]
  have m := integral_mono (((sq_of hQ).const_mul (k / 2)).add ((sq_of h.sq).const_mul (1 / (2 * k)))).neg i y
  simp only [Pi.neg_apply, Pi.add_apply] at m
  rw [integral_neg, integral_add ((sq_of hQ).const_mul _) ((sq_of h.sq).const_mul _), integral_const_mul, integral_const_mul] at m
  have b' : 1 / (2 * k) * ∫ x, ‖V x‖ ^ 2 ≤ k / 2 * ∫ x, ‖Q x‖ ^ 2 := by
    calc _ ≤ 1 / (2 * k) * (k ^ 2 * ∫ x, ‖Q x‖ ^ 2) := mul_le_mul_of_nonneg_left b (by positivity)
      _ = _ := by field_simp
  have : 2 * Real.pi * c.G = k / 2 := by rw [hk]; ring
  rw [this]; linarith

theorem l3 : L3 := by
  rintro c phi P Q V h1 ⟨K, hK⟩ hP ⟨B, hB⟩ hm ha first
  have qi := move_int hm.sq hm.far
  have wi : Integrable fun x => ⟪c.w (P x), Q x⟫ := dot_int (c.w_lip.continuous.measurable.comp hP) (w_bound c hB) qi
  have gi : Integrable fun x => ⟪gradient phi x, Q x⟫ := dot_int (grad_meas phi) (grad_bound hK) qi
  have ci := change_int c hP hB hm.sq hm.far
  have e1 : ∫ x, ⟪c.w (P x) + gradient phi x, Q x⟫ = (∫ x, ⟪c.w (P x), Q x⟫) + ∫ x, ⟪Q x, gradient phi x⟫ := by
    rw [← integral_add wi (by simpa only [real_inner_comm] using gi)]
    exact integral_congr_ae (ae_of_all _ fun x => by simp only [inner_add_left, real_inner_comm (Q x) (gradient phi x)])
  have low : ∀ᵐ x, 2 * Real.pi * c.G * stiff c * ‖Q x‖ ^ 2 ≤ (c.W ‖P x + Q x‖ - c.W ‖P x‖) - ⟪c.w (P x), Q x⟫ := by
    filter_upwards [hm.edge] with x hx
    by_cases z : Q x = 0
    · simp [z]
    · exact l1 c h1 (P x) (Q x) (hx z)
  have m := integral_mono_ae ((sq_of hm.sq).const_mul (2 * Real.pi * c.G * stiff c)) (ci.sub wi) low
  simp only [Pi.sub_apply] at m
  rw [integral_const_mul, integral_sub ci wi] at m
  have o := own_pull hm.sq ha
  rw [e1] at first
  unfold gain; nlinarith

/-- on a body at rest a move among its own charge gains nothing to first order -/
lemma rest_first {c : Par} {rb rc phi y : Space → ℝ} {P Q : Space → Space} (hf : c.Field rb rc phi y P) (on : ∀ᵐ x, Q x ≠ 0 → rc x ≠ 0) :
    ∫ x, ⟪c.w (P x) + gradient phi x, Q x⟫ = 0 := by
  rw [← integral_zero Space ℝ]
  refine integral_congr_ae ?_
  filter_upwards [hf.slope_eq, hf.rest, on] with x a b d
  by_cases z : Q x = 0
  · simp [z]
  · rw [← a, add_comm, b (d z), inner_zero_left]

lemma stiff_gt {c : Par} (h1 : c.D0 < 1) (h : c.eps < c.D0) : 1 < stiff c := by
  rw [stiff, lt_div_iff₀ (den_pos c h1)]; linarith

lemma margin {c : Par} (h1 : c.D0 < 1) (h : c.eps < c.D0) : 0 < 2 * Real.pi * c.G * (stiff c - 1) := by
  have := c.hG
  have : 0 < stiff c - 1 := by have := stiff_gt h1 h; linarith
  positivity

theorem l4 : L4 := by
  intro c rb rc phi y P Q V h1 hc hf hm on ha
  have main := l3 c phi P Q V h1 hc.phi hc.P_meas hc.P_bound hm ha (rest_first hf on).ge
  refine ⟨main, fun he g0 => ?_⟩
  have p := margin h1 he
  have z : ∫ x, ‖Q x‖ ^ 2 = 0 := le_antisymm (by by_contra n; push Not at n; have := mul_pos p n; linarith) (integral_nonneg fun x => sq_nonneg _)
  have := (integral_eq_zero_iff_of_nonneg (fun x => sq_nonneg ‖Q x‖) (sq_of hm.sq)).1 z
  filter_upwards [this] with x hx
  simpa using hx

theorem l7 : L7 := by
  intro c rb rc phi y P Q V T e h1 he hc hf hm on ha hT hE
  have main := (l4 c rb rc phi y P Q V h1 hc hf hm on ha).1
  have p := margin h1 he
  rw [le_div_iff₀ p]; linarith

theorem l5 : L5 := by
  rintro c phi y P Q V l h1 ⟨K, hK⟩ ⟨K', hK'⟩ hP hB sl hQ hm ha lev
  refine l3 c phi P Q V h1 ⟨K, hK⟩ hP hB hm ha ?_
  have hU : LipschitzWith (K + K') fun x => phi x + y x := hK.add hK'
  have e : ∫ x, ⟪c.w (P x) + gradient phi x, Q x⟫ = ∫ x, ⟪Q x, gradient (fun x => phi x + y x) x⟫ := by
    refine integral_congr_ae ?_
    filter_upwards [sl, hK.ae_differentiableAt, hK'.ae_differentiableAt] with x a b d
    have := grad_add 1 b d
    simp only [one_mul, one_smul] at this
    rw [this, a, real_inner_comm, add_comm]
  have z : ∫ x, brought Q x * l = 0 := by rw [integral_mul_const, none_made hQ, zero_mul]
  have pt : ∀ x : Space, 0 ≤ brought Q x * (phi x + y x) - brought Q x * l := fun x => by
    rw [← mul_sub]
    rcases lev x with h | ⟨h, h'⟩
    · rw [h, sub_self, mul_zero]
    · exact mul_nonneg h' (by linarith)
  have i : 0 ≤ ∫ x, (brought Q x * (phi x + y x) - brought Q x * l) := integral_nonneg pt
  rw [integral_sub (brought_int hQ hU.continuous) (brought_int hQ continuous_const), z, sub_zero] at i
  rw [e, parts hQ hU]; exact i

end LES1
