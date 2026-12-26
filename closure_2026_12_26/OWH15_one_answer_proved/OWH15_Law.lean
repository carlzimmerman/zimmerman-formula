import OWH15_Statement
/-! OWH15, proofs, part 1: the law of the push at a point. Information only; adopts nothing; kappa = 1/2 and 5.41 are FITTED; footings never pooled. -/
open MeasureTheory Set
open scoped RealInnerProductSpace
namespace OWH15

variable (L : Law)

/-- the part of the flux that has the step -/
noncomputable def Law.stp (L : Law) (e : ℝ) : ℝ := max L.D0 (e / (1 + e))

lemma disp_eq (e : ℝ) : L.disp e = L.stp e + L.eps * e := rfl

lemma frac_mono {e f : ℝ} (hf : 0 ≤ f) (h : f ≤ e) : f / (1 + f) ≤ e / (1 + e) := by
  rw [div_le_div_iff₀ (by linarith) (by linarith)]; nlinarith

lemma stp_mono {e f : ℝ} (hf : 0 ≤ f) (h : f ≤ e) : L.stp f ≤ L.stp e := max_le_max le_rfl (frac_mono hf h)

lemma D0_le_stp (e : ℝ) : L.D0 ≤ L.stp e := le_max_left _ _

lemma stp_zero : L.stp 0 = L.D0 := by simp [Law.stp, L.hD.le]

lemma disp_zero : L.disp 0 = L.D0 := by rw [disp_eq, stp_zero]; ring

lemma D0_le_disp {e : ℝ} (he : 0 ≤ e) : L.D0 ≤ L.disp e := by
  rw [disp_eq]; have := D0_le_stp L e; have := mul_nonneg L.he.le he; linarith

lemma disp_pos {e : ℝ} (he : 0 ≤ e) : 0 < L.disp e := L.hD.trans_le (D0_le_disp L he)

lemma disp_mono {e f : ℝ} (hf : 0 ≤ f) (h : f ≤ e) : L.disp f + L.eps * (e - f) ≤ L.disp e := by
  rw [disp_eq, disp_eq]; have := stp_mono L hf h; linarith [mul_sub L.eps e f]

/-- the flux over the push falls -/
lemma star {e f : ℝ} (hf : 0 ≤ f) (h : f ≤ e) : L.disp e * f ≤ L.disp f * e := by
  have he : 0 ≤ e := hf.trans h
  have : L.stp e * f ≤ L.stp f * e := by
    rcases le_total L.D0 (e / (1 + e)) with h1 | h1
    · rw [Law.stp, max_eq_right h1]
      calc e / (1 + e) * f = e * (f / (1 + e)) := by ring
        _ ≤ e * (f / (1 + f)) := by gcongr
        _ ≤ L.stp f * e := by rw [mul_comm]; exact mul_le_mul_of_nonneg_right (le_max_right _ _) he
    · rw [Law.stp, max_eq_left h1]
      calc L.D0 * f ≤ L.D0 * e := mul_le_mul_of_nonneg_left h L.hD.le
        _ ≤ L.stp f * e := mul_le_mul_of_nonneg_right (D0_le_stp L f) he
  rw [disp_eq, disp_eq]; nlinarith

/-- how far the flux is above the step -/
noncomputable def Law.up (L : Law) (e : ℝ) : ℝ := L.disp e - L.D0

lemma up_nonneg {e : ℝ} (he : 0 ≤ e) : 0 ≤ L.up e := sub_nonneg.2 (D0_le_disp L he)

lemma up_sq {e : ℝ} (he : 0 ≤ e) : L.up e ^ 2 ≤ 2 * (e * L.disp e) := by
  have h1 : L.up e ≤ 2 * e := by
    have : e / (1 + e) ≤ e := div_le_self he (by linarith)
    have h2 : L.stp e ≤ L.D0 + e := max_le (by linarith) (by linarith [L.hD])
    have h3 : L.eps * e ≤ e := by nlinarith [L.h1]
    rw [Law.up, disp_eq]; linarith
  have h2 : L.up e ≤ L.disp e := by rw [Law.up]; linarith [L.hD]
  nlinarith [up_nonneg L he, disp_pos L he]

/-! ### push and flux that belong together -/

variable {L} {F P F' P' : Vec}

lemma Law.Fits.inner (h : L.Fits F P) : ⟪P, F⟫ = ‖F‖ * L.disp ‖F‖ := by
  rcases h with ⟨h, _⟩ | ⟨h, h'⟩
  · simp [h]
  · have : ‖F‖ ≠ 0 := norm_ne_zero_iff.2 h
    rw [h', real_inner_smul_left, real_inner_self_eq_norm_sq]; field_simp

lemma Law.Fits.norm (h : L.Fits F P) : ‖P‖ ≤ L.disp ‖F‖ := by
  rcases h with ⟨h, h'⟩ | ⟨h, h'⟩
  · rw [h, norm_zero, disp_zero]; exact h'
  · have : ‖F‖ ≠ 0 := norm_ne_zero_iff.2 h
    rw [h', norm_smul, Real.norm_eq_abs, abs_of_nonneg (div_nonneg (disp_pos L (norm_nonneg F)).le (norm_nonneg F))]; field_simp; exact le_rfl

/-- STEEP: two states, two fluxes -/
lemma steep (h : L.Fits F P) (h' : L.Fits F' P') : L.eps * ‖F - F'‖ ^ 2 ≤ ⟪P - P', F - F'⟫ := by
  have key : ∀ {F P : Vec}, L.Fits F P → ⟪P - L.eps • F, F⟫ = L.stp ‖F‖ * ‖F‖ ∧ ‖P - L.eps • F‖ ≤ L.stp ‖F‖ := by
    intro F P h
    constructor
    · rw [inner_sub_left, h.inner, real_inner_smul_left, real_inner_self_eq_norm_sq, disp_eq]; ring
    · rcases h with ⟨h, h'⟩ | ⟨h, h'⟩
      · simp only [h, smul_zero, sub_zero, norm_zero, stp_zero]; exact h'
      · have h0 : ‖F‖ ≠ 0 := norm_ne_zero_iff.2 h
        have : P - L.eps • F = (L.stp ‖F‖ / ‖F‖) • F := by
          rw [h', ← sub_smul, disp_eq]; congr 1; field_simp; ring
        rw [this, norm_smul, Real.norm_eq_abs, abs_of_nonneg (div_nonneg (L.hD.le.trans (D0_le_stp L _)) (norm_nonneg F))]; field_simp; exact le_rfl
  obtain ⟨a1, a2⟩ := key h
  obtain ⟨b1, b2⟩ := key h'
  set R := P - L.eps • F
  set R' := P' - L.eps • F'
  have e1 : ⟪P - P', F - F'⟫ = L.eps * ‖F - F'‖ ^ 2 + ⟪R - R', F - F'⟫ := by
    have : P - P' = L.eps • (F - F') + (R - R') := by simp only [R, R', smul_sub]; abel
    rw [this, inner_add_left, real_inner_smul_left, real_inner_self_eq_norm_sq]
  have e2 : ⟪R - R', F - F'⟫ = L.stp ‖F‖ * ‖F‖ + L.stp ‖F'‖ * ‖F'‖ - ⟪R, F'⟫ - ⟪R', F⟫ := by
    rw [inner_sub_left, inner_sub_right, inner_sub_right, a1, b1]; ring
  have c1 : ⟪R, F'⟫ ≤ L.stp ‖F‖ * ‖F'‖ := (real_inner_le_norm _ _).trans (mul_le_mul_of_nonneg_right a2 (norm_nonneg _))
  have c2 : ⟪R', F⟫ ≤ L.stp ‖F'‖ * ‖F‖ := (real_inner_le_norm _ _).trans (mul_le_mul_of_nonneg_right b2 (norm_nonneg _))
  have c3 : 0 ≤ (L.stp ‖F‖ - L.stp ‖F'‖) * (‖F‖ - ‖F'‖) := by
    rcases le_total ‖F‖ ‖F'‖ with h | h
    · exact mul_nonneg_of_nonpos_of_nonpos (sub_nonpos.2 (stp_mono L (norm_nonneg _) h)) (sub_nonpos.2 h)
    · exact mul_nonneg (sub_nonneg.2 (stp_mono L (norm_nonneg _) h)) (sub_nonneg.2 h)
  rw [e1, e2]; nlinarith

/-- numbers behind CROSS, for e the greater -/
lemma cross_num {e f g k c : ℝ} (hf : 0 ≤ f) (h : f ≤ e) (hk : 0 ≤ k) (hg : k ≤ g) (hs : g * f ≤ k * e) (hc : -1 ≤ c) (hc' : c ≤ 1) :
    (g * e - k * f + c * (g * f - k * e)) ^ 2 ≤ 2 * (g * e + k * f - c * (g * f + k * e)) * (g * e + k * f) := by
  have he : 0 ≤ e := hf.trans h
  have hg0 : 0 ≤ g := hk.trans hg
  have hS : 0 ≤ g * e + k * f := by positivity
  have h1 : ((g - k) * (e + f)) ^ 2 ≤ 2 * ((g - k) * (e - f)) * (g * e + k * f) := by
    rcases eq_or_lt_of_le he with h0 | h0
    · have : f = 0 := le_antisymm (h.trans h0.symm.le) hf
      simp [← h0, this]
    · have a : (g - k) * e ≤ g * (e - f) := by nlinarith
      have b : g * (e + f) ^ 2 ≤ 2 * e * (g * e + k * f) := by nlinarith [mul_nonneg hg0 (sq_nonneg (e - f)), mul_le_mul_of_nonneg_right hs hf]
      have d : (g - k) * (e + f) ^ 2 * e ≤ 2 * (e - f) * (g * e + k * f) * e := by
        calc (g - k) * (e + f) ^ 2 * e = ((g - k) * e) * (e + f) ^ 2 := by ring
          _ ≤ (g * (e - f)) * (e + f) ^ 2 := mul_le_mul_of_nonneg_right a (sq_nonneg _)
          _ = (e - f) * (g * (e + f) ^ 2) := by ring
          _ ≤ (e - f) * (2 * e * (g * e + k * f)) := mul_le_mul_of_nonneg_left b (sub_nonneg.2 h)
          _ = _ := by ring
      have d' := le_of_mul_le_mul_right d h0
      calc ((g - k) * (e + f)) ^ 2 = (g - k) * ((g - k) * (e + f) ^ 2) := by ring
        _ ≤ (g - k) * (2 * (e - f) * (g * e + k * f)) := mul_le_mul_of_nonneg_left d' (sub_nonneg.2 hg)
        _ = _ := by ring
  have h2 : ((g + k) * (e - f)) ^ 2 ≤ 2 * ((g + k) * (e + f)) * (g * e + k * f) := by
    have a : (g + k) * (e - f) ≤ 2 * (g * e + k * f) := by nlinarith [mul_le_mul_of_nonneg_right hg he, mul_nonneg hg0 hf, mul_nonneg hk hf]
    have b : 0 ≤ (g + k) * (e - f) := mul_nonneg (by linarith) (sub_nonneg.2 h)
    have d : (g + k) * (e - f) ≤ (g + k) * (e + f) := mul_le_mul_of_nonneg_left (by linarith) (by linarith)
    nlinarith [mul_le_mul d a b (b.trans d)]
  have h3 : (g * e - k * f + c * (g * f - k * e)) = (1 + c) / 2 * ((g - k) * (e + f)) + (1 - c) / 2 * ((g + k) * (e - f)) := by ring
  have h4 : 2 * (g * e + k * f - c * (g * f + k * e)) * (g * e + k * f) =
      (1 + c) / 2 * (2 * ((g - k) * (e - f)) * (g * e + k * f)) + (1 - c) / 2 * (2 * ((g + k) * (e + f)) * (g * e + k * f)) := by ring
  rw [h3, h4]
  set A := (g - k) * (e + f)
  set B := (g + k) * (e - f)
  have h5 : ((1 + c) / 2 * A + (1 - c) / 2 * B) ^ 2 ≤ (1 + c) / 2 * A ^ 2 + (1 - c) / 2 * B ^ 2 := by
    have : (1 + c) / 2 * A ^ 2 + (1 - c) / 2 * B ^ 2 - ((1 + c) / 2 * A + (1 - c) / 2 * B) ^ 2 = (1 + c) / 2 * ((1 - c) / 2) * (A - B) ^ 2 := by ring
    have : 0 ≤ (1 + c) / 2 * ((1 - c) / 2) * (A - B) ^ 2 := mul_nonneg (mul_nonneg (by linarith) (by linarith)) (sq_nonneg _)
    linarith
  have h6 := mul_le_mul_of_nonneg_left h1 (show 0 ≤ (1 + c) / 2 by linarith)
  have h7 := mul_le_mul_of_nonneg_left h2 (show 0 ≤ (1 - c) / 2 by linarith)
  linarith

/-- CROSS: what a change of the clock can draw from the push -/
lemma cross (h : L.Fits F P) (h' : L.Fits F' P') :
    ⟪P - P', (1 / 2 : ℝ) • (F + F')⟫ ^ 2 ≤ 1 / 2 * ⟪P - P', F - F'⟫ * (‖F‖ * L.disp ‖F‖ + ‖F'‖ * L.disp ‖F'‖) := by
  have : ∃ c : ℝ, -1 ≤ c ∧ c ≤ 1 ∧ ⟪P, F'⟫ = c * (L.disp ‖F‖ * ‖F'‖) ∧ ⟪P', F⟫ = c * (L.disp ‖F'‖ * ‖F‖) := by
    have one : ∀ {F P F' : Vec}, L.Fits F P → |⟪P, F'⟫| ≤ L.disp ‖F‖ * ‖F'‖ := fun {F P F'} h =>
      (abs_real_inner_le_norm P F').trans (mul_le_mul_of_nonneg_right h.norm (norm_nonneg _))
    have two : ∀ {F P F' P' : Vec}, L.Fits F P → F' = 0 → L.Fits F' P' → ∃ c : ℝ, -1 ≤ c ∧ c ≤ 1 ∧ ⟪P, F'⟫ = c * (L.disp ‖F‖ * ‖F'‖) ∧ ⟪P', F⟫ = c * (L.disp ‖F'‖ * ‖F‖) := by
      intro F P F' P' h h0 h'
      have a := one (F' := F) h'
      rcases eq_or_ne F 0 with h1 | h1
      · exact ⟨0, by norm_num, by norm_num, by simp [h0], by simp [h1]⟩
      · have p : 0 < L.disp ‖F'‖ * ‖F‖ := mul_pos (disp_pos L (norm_nonneg _)) (norm_pos_iff.2 h1)
        refine ⟨⟪P', F⟫ / (L.disp ‖F'‖ * ‖F‖), ?_, ?_, by simp [h0], (div_mul_cancel₀ _ p.ne').symm⟩
        · rw [le_div_iff₀ p]; linarith [(abs_le.1 a).1]
        · rw [div_le_iff₀ p]; linarith [(abs_le.1 a).2]
    rcases h with h | ⟨h1, h2⟩
    · obtain ⟨c, c1, c2, c3, c4⟩ := two h' h.1 (Or.inl h); exact ⟨c, c1, c2, c4, c3⟩
    · rcases h' with h' | ⟨h3, h4⟩
      · exact two (Or.inr ⟨h1, h2⟩) h'.1 (Or.inl h')
      · have n1 := norm_pos_iff.2 h1
        have n2 := norm_pos_iff.2 h3
        have a := abs_le.1 (abs_real_inner_le_norm F F')
        refine ⟨⟪F, F'⟫ / (‖F‖ * ‖F'‖), ?_, ?_, ?_, ?_⟩
        · rw [le_div_iff₀ (mul_pos n1 n2)]; linarith [a.1]
        · rw [div_le_iff₀ (mul_pos n1 n2)]; linarith [a.2]
        · rw [h2, real_inner_smul_left]; field_simp
        · rw [h4, real_inner_smul_left, real_inner_comm]; field_simp
  obtain ⟨c, c1, c2, c3, c4⟩ := this
  have e1 : ⟪P - P', (1 / 2 : ℝ) • (F + F')⟫ = 1 / 2 * (L.disp ‖F‖ * ‖F‖ - L.disp ‖F'‖ * ‖F'‖ + c * (L.disp ‖F‖ * ‖F'‖ - L.disp ‖F'‖ * ‖F‖)) := by
    rw [real_inner_smul_right, inner_sub_left, inner_add_right, inner_add_right, h.inner, h'.inner, c3, c4]; ring
  have e2 : ⟪P - P', F - F'⟫ = L.disp ‖F‖ * ‖F‖ + L.disp ‖F'‖ * ‖F'‖ - c * (L.disp ‖F‖ * ‖F'‖ + L.disp ‖F'‖ * ‖F‖) := by
    rw [inner_sub_left, inner_sub_right, inner_sub_right, h.inner, h'.inner, c3, c4]; ring
  rw [e1, e2]
  have mono : ∀ {e f : ℝ}, 0 ≤ f → f ≤ e → L.disp f ≤ L.disp e := fun {e f} hf h => by
    have := disp_mono L hf h; have := mul_nonneg L.he.le (sub_nonneg.2 h); linarith
  rcases le_total ‖F'‖ ‖F‖ with o | o
  · have := cross_num (norm_nonneg F') o (disp_pos L (norm_nonneg F')).le (mono (norm_nonneg _) o) (star L (norm_nonneg _) o) c1 c2
    nlinarith
  · have := cross_num (norm_nonneg F) o (disp_pos L (norm_nonneg F)).le (mono (norm_nonneg _) o) (star L (norm_nonneg _) o) c1 c2
    nlinarith

/-! ### the weight -/

lemma disp_cont (L : Law) : ContinuousOn L.disp (Ici 0) := by
  unfold Law.disp
  have h : ContinuousOn (fun e : ℝ => e / (1 + e)) (Ici 0) := continuousOn_id.div (by fun_prop) fun x hx => by have : (0 : ℝ) ≤ x := hx; positivity
  exact (continuous_const.continuousOn.sup h).add (by fun_prop)

lemma disp_int (L : Law) {e f : ℝ} (he : 0 ≤ e) (hf : 0 ≤ f) : IntervalIntegrable L.disp volume e f :=
  ((disp_cont L).mono fun x hx => by rw [mem_uIcc] at hx; rcases hx with h | h <;> exact le_trans (by assumption) h.1).intervalIntegrable

lemma wt_sub (L : Law) {e f : ℝ} (he : 0 ≤ e) (hf : 0 ≤ f) : L.wt f - L.wt e = ∫ t in e..f, L.disp t :=
  intervalIntegral.integral_interval_sub_left (disp_int L le_rfl hf) (disp_int L le_rfl he)

lemma wt_sub_ge (L : Law) {e f : ℝ} (he : 0 ≤ e) (h : e ≤ f) : L.disp e * (f - e) ≤ L.wt f - L.wt e := by
  rw [wt_sub L he (he.trans h)]
  calc L.disp e * (f - e) = ∫ _ in e..f, L.disp e := by simp [mul_comm]
    _ ≤ _ := intervalIntegral.integral_mono_on h (by simp) (disp_int L he (he.trans h)) fun x hx => by
        have := disp_mono L he hx.1; have := mul_nonneg L.he.le (sub_nonneg.2 hx.1); linarith

lemma wt_sub_le (L : Law) {e f : ℝ} (he : 0 ≤ e) (h : e ≤ f) : L.wt f - L.wt e ≤ L.disp f * (f - e) := by
  rw [wt_sub L he (he.trans h)]
  calc _ ≤ ∫ _ in e..f, L.disp f := intervalIntegral.integral_mono_on h (disp_int L he (he.trans h)) (by simp) fun x hx => by
        have := disp_mono L (he.trans hx.1) hx.2; have := mul_nonneg L.he.le (sub_nonneg.2 hx.2); linarith
    _ = _ := by simp [mul_comm]

lemma wt_nonneg (L : Law) {e : ℝ} (he : 0 ≤ e) : 0 ≤ L.wt e := by
  have := wt_sub_ge L le_rfl he
  have h0 : L.wt 0 = 0 := by simp [Law.wt]
  rw [h0] at this; have := mul_nonneg (disp_pos L le_rfl).le (sub_nonneg.2 he); linarith

lemma wt_tangent (L : Law) {e f : ℝ} (he : 0 ≤ e) (hf : 0 ≤ f) : L.disp e * (f - e) ≤ L.wt f - L.wt e := by
  rcases le_total e f with h | h
  · exact wt_sub_ge L he h
  · have := wt_sub_le L hf h; nlinarith

/-- WEIGHT: it changes no faster than the flux allows -/
lemma weight (h : L.Fits F P) (h' : L.Fits F' P') : |L.wt ‖F‖ - L.wt ‖F'‖| ≤ max ‖P‖ ‖P'‖ * ‖F - F'‖ := by
  have one : ∀ {F P F' : Vec}, L.Fits F P → L.wt ‖F‖ - L.wt ‖F'‖ ≤ ‖P‖ * ‖F - F'‖ := by
    intro F P F' h
    have a := wt_tangent L (norm_nonneg F) (norm_nonneg F')
    have b : ⟪P, F'⟫ ≤ L.disp ‖F‖ * ‖F'‖ := (real_inner_le_norm _ _).trans (mul_le_mul_of_nonneg_right h.norm (norm_nonneg _))
    have c : ⟪P, F - F'⟫ ≤ ‖P‖ * ‖F - F'‖ := real_inner_le_norm _ _
    rw [inner_sub_right, h.inner] at c; nlinarith
  rw [abs_le]
  constructor
  · have := one (F' := F) h'
    rw [norm_sub_rev] at this
    have := mul_le_mul_of_nonneg_right (le_max_right ‖P‖ ‖P'‖) (norm_nonneg (F - F')); linarith
  · have := one (F' := F') h
    have := mul_le_mul_of_nonneg_right (le_max_left ‖P‖ ‖P'‖) (norm_nonneg (F - F')); linarith

/-- the weight as a function that can be measured -/
lemma wt_meas (L : Law) {Ω : Type} [MeasurableSpace Ω] {g : Ω → ℝ} (hg : Measurable g) (h0 : ∀ x, 0 ≤ g x) : Measurable fun x => L.wt (g x) := by
  let d : ℝ → ℝ := fun t => max L.D0 (|t| / (1 + |t|)) + L.eps * t
  have dc : Continuous d := by
    refine Continuous.add (continuous_const.max (continuous_abs.div (by fun_prop) fun x => ?_)) (by fun_prop)
    have := abs_nonneg x; positivity
  have e : (fun x => L.wt (g x)) = (fun s => ∫ t in (0 : ℝ)..s, d t) ∘ g := by
    funext x
    refine intervalIntegral.integral_congr fun t ht => ?_
    rw [uIcc_of_le (h0 x)] at ht
    simp only [Law.disp, abs_of_nonneg ht.1]
  rw [e]
  exact (intervalIntegral.continuous_primitive (fun a b => dc.intervalIntegrable a b) 0).measurable.comp hg

/-! ### U0 -/

theorem u0 : U0 := by
  intro L E h0 h1
  have En : ∀ D, 0 ≤ E D := fun D => by
    rcases le_or_gt D L.D0 with h | h
    · rw [h0 D h]
    · exact (h1 D h).1.le
  have step : ∀ D D', D ≤ D' → E D ≤ E D' ∧ E D' - E D ≤ (D' - D) / L.eps := by
    intro D D' h
    rcases le_or_gt D' L.D0 with a | a
    · rw [h0 D' a, h0 D (h.trans a)]; exact ⟨le_rfl, by rw [sub_self]; exact div_nonneg (by linarith) L.he.le⟩
    · obtain ⟨p1, p2⟩ := h1 D' a
      rcases le_or_gt D L.D0 with b | b
      · rw [h0 D b, le_div_iff₀ L.he]
        have := D0_le_stp L (E D'); rw [disp_eq] at p2; exact ⟨p1.le, by nlinarith⟩
      · obtain ⟨q1, q2⟩ := h1 D b
        have m : E D ≤ E D' := by
          by_contra c; push Not at c
          have := disp_mono L p1.le c.le; have := mul_pos L.he (sub_pos.2 c); linarith
        have := disp_mono L q1.le m
        exact ⟨m, by rw [le_div_iff₀ L.he]; nlinarith⟩
  have Em : Monotone E := fun D D' h => (step D D' h).1
  have Ei : ∀ a b, IntervalIntegrable E volume a b := fun a b => Em.intervalIntegrable
  have Dd : ∀ D, 0 < E D → L.disp (E D) = D := fun D h => by
    rcases le_or_gt D L.D0 with a | a
    · rw [h0 D a] at h; exact absurd h (lt_irrefl _)
    · exact (h1 D a).2
  -- the misfit changes by the square of the step at most
  let M : ℝ → ℝ := fun D => D * E D - (∫ t in (0 : ℝ)..D, E t) - L.wt (E D)
  have key : ∀ D D', D ≤ D' → |M D' - M D| ≤ (D' - D) ^ 2 / L.eps := by
    intro D D' h
    obtain ⟨s1, s2⟩ := step D D' h
    have i : (∫ t in (0 : ℝ)..D', E t) - (∫ t in (0 : ℝ)..D, E t) = ∫ t in D..D', E t := intervalIntegral.integral_interval_sub_left (Ei _ _) (Ei _ _)
    have i1 : E D * (D' - D) ≤ ∫ t in D..D', E t := by
      calc E D * (D' - D) = ∫ _ in D..D', E D := by simp [mul_comm]
        _ ≤ _ := intervalIntegral.integral_mono_on h (by simp) (Ei _ _) fun x hx => Em hx.1
    have i2 : (∫ t in D..D', E t) ≤ E D' * (D' - D) := by
      calc _ ≤ ∫ _ in D..D', E D' := intervalIntegral.integral_mono_on h (Ei _ _) (by simp) fun x hx => Em hx.2
        _ = _ := by simp [mul_comm]
    have w1 : D * (E D' - E D) ≤ L.wt (E D') - L.wt (E D) := by
      rcases eq_or_lt_of_le (En D) with z | z
      · rcases le_or_gt D L.D0 with a | a
        · have := wt_sub_ge L (En D) s1
          have b : L.D0 ≤ L.disp (E D) := D0_le_disp L (En D)
          nlinarith
        · exact absurd z (h1 D a).1.ne
      · have := wt_sub_ge L (En D) s1; rwa [Dd D z] at this
    have w2 : L.wt (E D') - L.wt (E D) ≤ D' * (E D' - E D) := by
      rcases eq_or_lt_of_le (En D') with z | z
      · have : E D = E D' := le_antisymm s1 (z ▸ En D)
        rw [this]; simp
      · have := wt_sub_le L (En D) s1; rwa [Dd D' z] at this
    have u : (D' - D) * (E D' - E D) ≤ (D' - D) ^ 2 / L.eps := by
      have := mul_le_mul_of_nonneg_left s2 (sub_nonneg.2 h)
      calc _ ≤ _ := this
        _ = _ := by ring
    have q : M D' - M D = (D' * E D' - D * E D) - ((∫ t in (0 : ℝ)..D', E t) - (∫ t in (0 : ℝ)..D, E t)) - (L.wt (E D') - L.wt (E D)) := by simp only [M]; ring
    rw [q, i, abs_le]; constructor <;> nlinarith
  have der : ∀ D, HasDerivAt M 0 D := by
    intro D
    rw [hasDerivAt_iff_isLittleO]
    have big : (fun x => M x - M D - (x - D) • (0 : ℝ)) =O[nhds D] fun x => (x - D) ^ 2 := by
      refine Asymptotics.IsBigO.of_bound (1 / L.eps) (Filter.Eventually.of_forall fun x => ?_)
      rw [smul_zero, sub_zero, Real.norm_eq_abs, Real.norm_eq_abs, abs_of_nonneg (sq_nonneg (x - D))]
      rcases le_total D x with h | h
      · calc _ ≤ _ := key D x h
          _ = _ := by ring
      · rw [abs_sub_comm]
        calc _ ≤ _ := key x D h
          _ = _ := by ring
    refine big.trans_isLittleO ?_
    have := (Asymptotics.isLittleO_pow_sub_sub D (m := 2) (by norm_num))
    simpa only [Real.norm_eq_abs, sq_abs] using this
  have con := is_const_of_deriv_eq_zero (fun D => (der D).differentiableAt) (fun D => (der D).deriv)
  intro D _
  have z : M 0 = 0 := by simp only [M]; rw [h0 0 L.hD.le]; simp [Law.wt]
  have := con D 0
  rw [z] at this; simp only [M] at this; linarith

end OWH15
