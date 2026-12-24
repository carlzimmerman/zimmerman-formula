import LCC1_Statement
/-! T1 and the facts about the push that the other parts use. -/
open MeasureTheory Set
open scoped ContDiff RealInnerProductSpace
namespace LCC1

lemma share_mono {a b : ℝ} (ha : 0 ≤ a) (h : a ≤ b) : a / (1 + a) ≤ b / (1 + b) := by
  rw [div_le_div_iff₀ (by linarith) (by linarith)]; nlinarith

lemma flux_gap {D0 eps a b : ℝ} (ha : 0 ≤ a) (h : a ≤ b) : flux D0 eps a + eps * (b - a) ≤ flux D0 eps b := by
  have := max_le_max (le_refl D0) (share_mono ha h)
  unfold flux; linarith

lemma push_step {D0 eps D D' E E' : ℝ} (he : 0 < eps) (h : Push D0 eps D E) (h' : Push D0 eps D' E') (hD : D ≤ D') :
    E ≤ E' ∧ eps * (E' - E) ≤ D' - D := by
  obtain ⟨a, b, d⟩ := h
  obtain ⟨a', b', d'⟩ := h'
  have low : ∀ x : ℝ, D0 + eps * x ≤ flux D0 eps x := fun x => by unfold flux; linarith [le_max_left D0 (x / (1 + x))]
  have h1 : E ≤ E' := by
    by_contra bad
    push Not at bad
    have hE : 0 < E := lt_of_le_of_lt a' bad
    have e1 := d hE
    rcases a'.eq_or_lt with z | z
    · have := b' z.symm; have := low E; nlinarith
    · have := d' z; have := flux_gap (D0 := D0) (eps := eps) a' bad.le; nlinarith
  refine ⟨h1, ?_⟩
  rcases a'.eq_or_lt with z | z
  · have : E = 0 := le_antisymm (z ▸ h1) a
    rw [this, ← z]; linarith
  · have e2 := d' z
    rcases a.eq_or_lt with t | t
    · have := b t.symm; have := low E'; rw [← t]; linarith
    · have := d t; have := flux_gap (D0 := D0) (eps := eps) a h1; linarith

lemma push_exists {D0 eps : ℝ} (h0 : 0 < D0) (he : 0 < eps) (D : ℝ) : ∃ E, Push D0 eps D E := by
  rcases le_or_gt D D0 with h | h
  · exact ⟨0, le_rfl, fun _ => h, fun x => absurd x (lt_irrefl _)⟩
  have hD : 0 < D := h0.trans h
  have hc : ContinuousOn (flux D0 eps) (Icc 0 (D / eps)) := by
    unfold flux
    refine ContinuousOn.add (ContinuousOn.sup continuousOn_const (ContinuousOn.div continuousOn_id (continuousOn_const.add continuousOn_id) ?_)) (continuousOn_const.mul continuousOn_id)
    intro x hx; have := hx.1; positivity
  have f0 : flux D0 eps 0 = D0 := by simp [flux, h0.le]
  have f1 : D ≤ flux D0 eps (D / eps) := by
    have : eps * (D / eps) = D := by field_simp
    unfold flux; rw [this]; linarith [le_max_left D0 (D / eps / (1 + D / eps))]
  obtain ⟨E, hE, e⟩ := intermediate_value_Icc (by positivity) hc ⟨by rw [f0]; exact h.le, f1⟩
  refine ⟨E, hE.1, fun z => ?_, fun _ => e.symm⟩
  rw [z, f0] at e; exact e.symm.le

lemma push_unique {D0 eps D E E' : ℝ} (he : 0 < eps) (h : Push D0 eps D E) (h' : Push D0 eps D E') : E = E' :=
  le_antisymm (push_step he h h' le_rfl).1 (push_step he h' h le_rfl).1

lemma push_spec {D0 eps : ℝ} (h0 : 0 < D0) (he : 0 < eps) (D : ℝ) : Push D0 eps D (push D0 eps D) :=
  Classical.epsilon_spec (push_exists h0 he D)

namespace Par
variable (c : Par)

/-- how fast the push can grow with the flux -/
noncomputable def K : ℝ := 4 * Real.pi * c.G / c.eps
lemma K_pos : 0 < c.K := by have := c.hG; have := c.he; unfold K; positivity
/-- units: from |P| to D -/
noncomputable def k : ℝ := 4 * Real.pi * c.G / c.a0
lemma k_pos : 0 < c.k := by have := c.hG; have := c.ha; unfold k; positivity

lemma slope_def (p : ℝ) : c.slope p = c.a0 * push c.D0 c.eps (c.k * p) := by unfold slope k; ring_nf

lemma spec (p : ℝ) : Push c.D0 c.eps (c.k * p) (c.slope p / c.a0) := by
  rw [slope_def, mul_div_cancel_left₀ _ c.ha.ne']; exact push_spec c.h0 c.he _

lemma slope_nonneg (p : ℝ) : 0 ≤ c.slope p := by
  have := (c.spec p).1; have h := c.ha
  calc 0 ≤ c.a0 * (c.slope p / c.a0) := by positivity
    _ = c.slope p := by field_simp

lemma slope_step {p q : ℝ} (h : p ≤ q) : c.slope p ≤ c.slope q ∧ c.slope q - c.slope p ≤ c.K * (q - p) := by
  have ha := c.ha
  obtain ⟨h1, h2⟩ := push_step c.he (c.spec p) (c.spec q) (mul_le_mul_of_nonneg_left h c.k_pos.le)
  refine ⟨(div_le_div_iff_of_pos_right ha).1 h1, ?_⟩
  have e1 : c.eps * (c.slope q / c.a0 - c.slope p / c.a0) = c.eps / c.a0 * (c.slope q - c.slope p) := by ring
  have e2 : c.k * q - c.k * p = c.eps / c.a0 * (c.K * (q - p)) := by
    have := c.he; unfold k K; field_simp
  rw [e1, e2] at h2
  exact le_of_mul_le_mul_left h2 (div_pos c.he ha)

lemma slope_mono : Monotone c.slope := fun _ _ h => (c.slope_step h).1

lemma slope_lip : LipschitzWith (Real.toNNReal c.K) c.slope := by
  refine LipschitzWith.of_le_add_mul _ fun p q => ?_
  rw [Real.coe_toNNReal _ c.K_pos.le, Real.dist_eq]
  rcases le_total p q with h | h
  · have := (c.slope_step h).1; have := mul_nonneg c.K_pos.le (abs_nonneg (p - q)); linarith
  · rw [abs_of_nonneg (sub_nonneg.2 h)]; linarith [(c.slope_step h).2]

lemma slope_cont : Continuous c.slope := c.slope_lip.continuous

lemma slope_low {p : ℝ} (h : c.k * p ≤ c.D0) : c.slope p = 0 := by
  have : c.slope p / c.a0 = 0 := push_unique c.he (c.spec p) ⟨le_rfl, fun _ => h, fun x => absurd x (lt_irrefl _)⟩
  exact (div_eq_zero_iff.1 this).resolve_right c.ha.ne'

lemma slope_zero : c.slope 0 = 0 := c.slope_low (by rw [mul_zero]; exact c.h0.le)

lemma slope_ge (p : ℝ) : c.K * p - c.a0 * max c.D0 1 / c.eps ≤ c.slope p := by
  have ha := c.ha; have he := c.he
  obtain ⟨h1, h2, h3⟩ := c.spec p
  set E := c.slope p / c.a0 with hE
  have e : c.slope p = c.a0 * E := by rw [hE]; field_simp
  have key : c.k * p ≤ max c.D0 1 + c.eps * E := by
    rcases h1.eq_or_lt with z | z
    · rw [← z, mul_zero, add_zero]; exact (h2 z.symm).trans (le_max_left _ _)
    · rw [h3 z, flux]
      have : E / (1 + E) ≤ 1 := by rw [div_le_one (by linarith)]; linarith
      linarith [max_le_max (le_refl c.D0) this]
  have e2 : c.K * p = c.a0 / c.eps * (c.k * p) := by unfold K k; field_simp
  rw [e, e2]
  calc c.a0 / c.eps * (c.k * p) - c.a0 * max c.D0 1 / c.eps ≤ c.a0 / c.eps * (max c.D0 1 + c.eps * E) - c.a0 * max c.D0 1 / c.eps := by
        gcongr
    _ = c.a0 * E := by field_simp; ring

lemma W_deriv (p : ℝ) : HasDerivAt c.W (c.slope p) p := (c.slope_cont.integral_hasStrictDerivAt 0 p).hasDerivAt

lemma W_zero : c.W 0 = 0 := by simp [W]

theorem t1 : T1 := fun c => by
  refine ⟨fun D _ => ?_, c.slope_mono.monotoneOn _, c.slope_cont.continuousOn, fun p _ => c.W_deriv p, ?_, fun p hp => ?_⟩
  · obtain ⟨E, h⟩ := push_exists c.h0 c.he D
    exact ⟨E, h, fun E' h' => push_unique c.he h' h⟩
  · have hd : deriv c.W = c.slope := funext fun p => (c.W_deriv p).deriv
    exact (Monotone.convexOn_univ_of_deriv (fun p => (c.W_deriv p).differentiableAt) (hd ▸ c.slope_mono)).subset (subset_univ _) (convex_Ici 0)
  · exact intervalIntegral.integral_nonneg hp fun s _ => c.slope_nonneg s

/-! ### the push as a vector -/

lemma norm_w (P : Space) : ‖c.w P‖ = c.slope ‖P‖ := by
  rcases eq_or_ne P 0 with h | h
  · simp [w, h, slope_zero]
  · have hp := norm_pos_iff.2 h
    rw [w, norm_smul, Real.norm_of_nonneg (div_nonneg (c.slope_nonneg _) hp.le)]; field_simp

lemma w_zero : c.w 0 = 0 := by simp [w]

lemma inner_w (P Q : Space) : ‖P‖ * ⟪c.w P, Q⟫ = c.slope ‖P‖ * ⟪P, Q⟫ := by
  rcases eq_or_ne P 0 with h | h
  · simp [h, w_zero]
  · have hp := norm_pos_iff.2 h
    rw [w, real_inner_smul_left]; field_simp

/-- where two fluxes differ in their push, the push points the same way at least as much as this -/
lemma w_coco (P Q : Space) : ‖c.w P - c.w Q‖ ^ 2 ≤ c.K * ⟪c.w P - c.w Q, P - Q⟫ := by
  have hK := c.K_pos
  rcases eq_or_ne P 0 with h | h
  · have h1 := c.slope_nonneg ‖Q‖
    have h2 := (c.slope_step (norm_nonneg Q)).2
    have h3 : ⟪c.w Q, Q⟫ = c.slope ‖Q‖ * ‖Q‖ := by
      rcases eq_or_ne Q 0 with q | q
      · simp [q, w_zero]
      · have := c.inner_w Q Q; rw [real_inner_self_eq_norm_sq] at this
        have hq := norm_pos_iff.2 q
        apply mul_left_cancel₀ hq.ne'; rw [this]; ring
    rw [slope_zero] at h2
    simp only [h, w_zero, zero_sub, norm_neg, inner_neg_neg, norm_w, h3]
    nlinarith
  rcases eq_or_ne Q 0 with h' | h'
  · have h1 := c.slope_nonneg ‖P‖
    have h2 := (c.slope_step (norm_nonneg P)).2
    have h3 : ⟪c.w P, P⟫ = c.slope ‖P‖ * ‖P‖ := by
      have := c.inner_w P P; rw [real_inner_self_eq_norm_sq] at this
      have hq := norm_pos_iff.2 h
      apply mul_left_cancel₀ hq.ne'; rw [this]; ring
    rw [slope_zero] at h2
    simp only [h', w_zero, sub_zero, norm_w, h3]
    nlinarith
  have hp := norm_pos_iff.2 h
  have hq := norm_pos_iff.2 h'
  set r := ‖P‖ with hr
  set s := ‖Q‖ with hs
  set a := c.slope r with ha
  set b := c.slope s with hb
  have a0 : 0 ≤ a := c.slope_nonneg _
  have b0 : 0 ≤ b := c.slope_nonneg _
  have aK : a ≤ c.K * r := by have := (c.slope_step hp.le).2; rw [slope_zero] at this; linarith
  have bK : b ≤ c.K * s := by have := (c.slope_step hq.le).2; rw [slope_zero] at this; linarith
  set t := ⟪P, Q⟫ / (r * s) with ht
  have hPQ : ⟪P, Q⟫ = r * s * t := by rw [ht]; field_simp
  have t1 : t ≤ 1 := by rw [ht, div_le_one (by positivity)]; exact real_inner_le_norm P Q
  have t2 : -1 ≤ t := by
    rw [ht, le_div_iff₀ (by positivity)]; have := neg_le_of_abs_le (abs_real_inner_le_norm P Q); linarith
  have e1 : ‖c.w P - c.w Q‖ ^ 2 = a ^ 2 + b ^ 2 - 2 * (a * b * t) := by
    rw [norm_sub_sq_real, norm_w, norm_w, w, w, real_inner_smul_left, real_inner_smul_right, hPQ]
    field_simp; ring
  have e2 : ⟪c.w P - c.w Q, P - Q⟫ = a * r + b * s - (a * s + b * r) * t := by
    rw [inner_sub_left, inner_sub_right, inner_sub_right, w, w, real_inner_smul_left, real_inner_smul_left, real_inner_smul_left, real_inner_smul_left,
      real_inner_self_eq_norm_sq, real_inner_self_eq_norm_sq, real_inner_comm P Q, hPQ]
    field_simp; ring
  have m : (a - b) ^ 2 ≤ c.K * ((a - b) * (r - s)) := by
    rcases le_total r s with u | u
    · obtain ⟨x, y⟩ := c.slope_step u; nlinarith
    · obtain ⟨x, y⟩ := c.slope_step u; nlinarith
  have n : (a + b) ^ 2 ≤ c.K * ((a + b) * (r + s)) := by nlinarith
  rw [e1, e2]
  nlinarith [mul_le_mul_of_nonneg_left m (by linarith : (0:ℝ) ≤ 1 + t), mul_le_mul_of_nonneg_left n (by linarith : (0:ℝ) ≤ 1 - t)]

lemma w_lip : LipschitzWith (Real.toNNReal c.K) c.w := by
  refine LipschitzWith.of_dist_le_mul fun P Q => ?_
  rw [Real.coe_toNNReal _ c.K_pos.le, dist_eq_norm, dist_eq_norm]
  have h1 := c.w_coco P Q
  have h2 := real_inner_le_norm (c.w P - c.w Q) (P - Q)
  have h3 := norm_nonneg (c.w P - c.w Q)
  rcases h3.eq_or_lt with z | z
  · rw [← z]; exact mul_nonneg c.K_pos.le (norm_nonneg _)
  · have := mul_le_mul_of_nonneg_left h2 c.K_pos.le
    have : ‖c.w P - c.w Q‖ * ‖c.w P - c.w Q‖ ≤ ‖c.w P - c.w Q‖ * (c.K * ‖P - Q‖) := by nlinarith
    exact le_of_mul_le_mul_left this z

lemma inner_w_self (P : Space) : ⟪c.w P, P⟫ = c.slope ‖P‖ * ‖P‖ := by
  rcases eq_or_ne P 0 with q | q
  · simp [q, w_zero]
  · have := c.inner_w P P; rw [real_inner_self_eq_norm_sq] at this
    have hq := norm_pos_iff.2 q
    apply mul_left_cancel₀ hq.ne'; rw [this]; ring

/-- a flux is fixed by its push wherever the push acts -/
lemma flux_of_push {P : Space} (h : c.w P ≠ 0) :
    c.k * ‖P‖ = flux c.D0 c.eps (‖c.w P‖ / c.a0) ∧ P = (‖P‖ / ‖c.w P‖) • c.w P := by
  have hw := norm_pos_iff.2 h
  have hP : P ≠ 0 := fun e => h (by rw [e, w_zero])
  have hp := norm_pos_iff.2 hP
  refine ⟨?_, ?_⟩
  · have := (c.spec ‖P‖).2.2; rw [norm_w]; rw [norm_w] at hw; exact this (div_pos hw c.ha)
  · rw [norm_w] at hw ⊢
    rw [w, smul_smul, div_mul_div_comm, mul_comm ‖P‖, div_self (by positivity), one_smul]

lemma w_inj {P Q : Space} (h : c.w P ≠ 0) (e : c.w Q = c.w P) : Q = P := by
  obtain ⟨a1, a2⟩ := c.flux_of_push h
  obtain ⟨b1, b2⟩ := c.flux_of_push (e ▸ h : c.w Q ≠ 0)
  rw [e] at b1 b2
  have : ‖Q‖ = ‖P‖ := mul_left_cancel₀ c.k_pos.ne' (b1.trans a1.symm)
  rw [b2, this]; exact a2.symm

end Par
end LCC1
