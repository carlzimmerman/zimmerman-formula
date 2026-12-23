import FEX6_Main

/-! FEX6, independent review (written by a reader who wrote none of the proofs).
1. the targets restated without the lane's vocabulary, G and a0 written out, and derived; 2. consequences that would fail if a statement were empty;
3. false statements shown false, among them the self-force statement without "isolated". g points outward; the pull is -g. -/
noncomputable section
open MeasureTheory Metric Filter Topology
open scoped ContDiff
open Astra63.Gap (Space)
namespace FEX6.Rev.Pushed
open FEX1 (Test Potential Solves)
open FEX1.A23 (A A_div A_continuous A_nonneg A_hasFDerivAt flux_weak mass_inside Df_eq)

/-! a body in a steady pull from far away -/

def e : Space := EuclideanSpace.single 0 1
lemma e_norm : ‖e‖ = 1 := by simp [e]
lemma e_self : inner ℝ e e = (1 : ℝ) := by rw [real_inner_self_eq_norm_sq, e_norm]; norm_num
lemma e_le (x : Space) : |inner ℝ e x| ≤ ‖x‖ := by
  have := abs_real_inner_le_norm e x
  rwa [e_norm, one_mul] at this

/-- the squeezed square distance -/
def s (x : Space) : ℝ := ‖x‖ ^ 2 - 1 / 3 * inner ℝ e x ^ 2
lemma s_low (x : Space) : 2 / 3 * ‖x‖ ^ 2 ≤ s x := by
  have h := sq_le_sq' (by linarith [(abs_le.1 (e_le x)).1]) (abs_le.1 (e_le x)).2
  unfold s; linarith
lemma s_smul (t : ℝ) (x : Space) : s (t • x) = t ^ 2 * s x := by
  unfold s; rw [norm_smul, real_inner_smul_right, mul_pow, Real.norm_eq_abs, sq_abs]; ring
lemma s_smooth : ContDiff ℝ ∞ s := (contDiff_norm_sq ℝ).sub (contDiff_const.mul ((contDiff_const.inner ℝ contDiff_id).pow 2))

def β (t : ℝ) : ℝ := Real.smoothTransition (2 - t)
lemma β_smooth : ContDiff ℝ ∞ β := Real.smoothTransition.contDiff.comp (contDiff_const.sub contDiff_id)
lemma β_nn (t : ℝ) : 0 ≤ β t := Real.smoothTransition.nonneg _
lemma β_anti {a b : ℝ} (h : a ≤ b) : β b ≤ β a := Real.smoothTransition.monotone (by linarith)
lemma β_zero {t : ℝ} (h : 2 ≤ t) : β t = 0 := Real.smoothTransition.zero_of_nonpos (by linarith)

/-- the body: an egg of matter -/
def F (x : Space) : ℝ := β (s x)
/-- a round lump that is larger everywhere -/
def F1 (x : Space) : ℝ := β (2 / 3 * ‖x‖ ^ 2)
lemma F_smooth : ContDiff ℝ ∞ F := β_smooth.comp s_smooth
lemma F1_smooth : ContDiff ℝ ∞ F1 := β_smooth.comp (contDiff_const.mul (contDiff_norm_sq ℝ))
lemma F_nn (x : Space) : 0 ≤ F x := β_nn _
lemma F_le (x : Space) : F x ≤ F1 x := β_anti (s_low x)
lemma F_zero {x : Space} (h : 2 ≤ ‖x‖) : F x = 0 := β_zero (by nlinarith [s_low x])
lemma F_comp : HasCompactSupport F := HasCompactSupport.intro (isCompact_closedBall (0 : Space) 2) fun x hx => F_zero (by
  have : 2 < ‖x‖ := by simpa using hx
  exact this.le)
lemma F1_comp : HasCompactSupport F1 := HasCompactSupport.intro (isCompact_closedBall (0 : Space) 2) fun x hx => by
  have : 2 < ‖x‖ := by simpa using hx
  exact β_zero (by nlinarith)
lemma F_mass : 0 < ∫ x, F x := F_smooth.continuous.integral_pos_of_hasCompactSupport_nonneg_nonzero F_comp F_nn (x := 0)
  (by simp [F, β, s, Real.smoothTransition.one_of_one_le])

lemma F_body : Body F := by
  obtain ⟨m, hm⟩ := F_smooth.continuous.bounded_above_of_compact_support F_comp
  exact ⟨F_smooth.continuous.measurable, F_comp, m, hm⟩

lemma A_le (x : Space) : A F x ≤ A F1 x := by
  unfold A
  apply intervalIntegral.integral_mono_on zero_le_one
  · exact (Continuous.intervalIntegrable (by have := F_smooth.continuous; fun_prop) _ _)
  · exact (Continuous.intervalIntegrable (by have := F1_smooth.continuous; fun_prop) _ _)
  · intro t _; exact mul_le_mul_of_nonneg_left (F_le _) (sq_nonneg t)

lemma A_far {x : Space} (hx : x ≠ 0) : ‖x‖ ^ 3 * A F x ≤ ∫ y, F1 y := by
  have hn : 0 < ‖x‖ := norm_pos_iff.2 hx
  have h := mass_inside (f := F1) (fun a b h => by unfold F1; rw [h]) hx
  have h1 : (∫ y in ball 0 ‖x‖, F1 y) ≤ ∫ y, F1 y :=
    setIntegral_le_integral (F1_smooth.continuous.integrable_of_hasCompactSupport F1_comp) (Eventually.of_forall fun y => β_nn _)
  have h2 := mul_le_mul_of_nonneg_left (A_le x) (pow_nonneg hn.le 3)
  have h3 : 0 ≤ ‖x‖ ^ 3 * A F1 x := mul_nonneg (by positivity) (A_nonneg (fun y => β_nn _) x)
  nlinarith [Real.pi_gt_three]

/-! the potential of the first guess -/
def k (t : ℝ) : ℝ := ∫ σ in (0 : ℝ)..1, σ ^ 2 * β (σ ^ 2 * t)
lemma k_cont : Continuous k := by
  unfold k
  refine intervalIntegral.continuous_parametric_intervalIntegral_of_continuous' ?_ 0 1
  have := β_smooth.continuous
  fun_prop
lemma A_k (x : Space) : A F x = k (s x) := by unfold A k F; simp only [s_smul]
def Φ (t : ℝ) : ℝ := ∫ τ in (0 : ℝ)..t, k τ
lemma Φ_deriv (t : ℝ) : HasDerivAt Φ (k t) t := intervalIntegral.integral_hasDerivAt_right (k_cont.intervalIntegrable 0 t)
  (k_cont.stronglyMeasurableAtFilter _ _) k_cont.continuousAt

lemma s_deriv (x : Space) : HasFDerivAt s (innerSL ℝ ((2 : ℝ) • (x - (1 / 3 * inner ℝ e x : ℝ) • e))) x := by
  have h1 := (hasStrictFDerivAt_norm_sq x).hasFDerivAt
  have h2 : HasFDerivAt (fun y : Space => (inner ℝ e y : ℝ)) (innerSL ℝ e) x := (innerSL ℝ e).hasFDerivAt
  have h3 := h1.sub ((h2.pow 2).const_mul (1 / 3 : ℝ))
  refine h3.congr_fderiv ?_
  ext v
  simp [inner_sub_left, real_inner_smul_left]; ring

/-- the pull of the first guess: a steady one, a0 along e, and what the body adds -/
def v (K : SOB1.Coef) (x : Space) : Space := (2 / d K * A F x) • (x - (1 / 3 * inner ℝ e x : ℝ) • e)
def p (K : SOB1.Coef) (x : Space) : Space := K.a0 • e + v K x
def u0 (K : SOB1.Coef) (x : Space) : ℝ := K.a0 * inner ℝ e x + 1 / d K * Φ (s x)

lemma d_pos (K : SOB1.Coef) : 0 < d K := by have := K.a0_pos; have := K.c_pos; unfold d; positivity

lemma v_cont (K : SOB1.Coef) : Continuous (v K) := by
  have := A_continuous F_smooth.continuous
  unfold v; fun_prop
lemma p_cont (K : SOB1.Coef) : Continuous (p K) := continuous_const.add (v_cont K)

lemma u0_deriv (K : SOB1.Coef) (x : Space) : HasFDerivAt (u0 K) (innerSL ℝ (p K x)) x := by
  have h2 : HasFDerivAt (fun y : Space => (inner ℝ e y : ℝ)) (innerSL ℝ e) x := (innerSL ℝ e).hasFDerivAt
  have h3 := (h2.const_mul K.a0).add (((Φ_deriv (s x)).comp_hasFDerivAt x (s_deriv x)).const_mul (1 / d K))
  refine h3.congr_fderiv ?_
  ext y
  simp only [p, v, A_k]
  simp [inner_add_left, inner_sub_left, real_inner_smul_left]; ring

/-- a function with a continuous gradient is a potential -/
lemma pot {u : Space → ℝ} {g : Space → Space} (hg : Continuous g) (hd : ∀ x, HasFDerivAt u (innerSL ℝ (g x)) x) : Potential u g := by
  have hU : Continuous u := continuous_iff_continuousAt.2 fun x => (hd x).continuousAt
  refine ⟨hU.aestronglyMeasurable, hg.aestronglyMeasurable, FEX2.U.cont_ball (hU.pow 2), FEX2.U.cont_ball (hg.norm.pow 2), ?_⟩
  rintro ψ ⟨hψ, hψc⟩ v
  have hψ' : Continuous (fderiv ℝ ψ) := hψ.continuous_fderiv (by simp)
  have hψ0 := hψ.continuous
  have e2 : ∀ x, fderiv ℝ u x v = inner ℝ (g x) v := fun x => by rw [(hd x).fderiv]; rfl
  simp_rw [FEX2.U.grad_inner]
  have := integral_mul_fderiv_eq_neg_fderiv_mul_of_integrable (μ := (volume : Measure Space)) (𝕜 := ℝ) (f := u) (g := ψ) (v := v)
    (by simp_rw [e2]; exact Continuous.integrable_of_hasCompactSupport (by fun_prop) hψc.mul_left)
    (Continuous.integrable_of_hasCompactSupport (by fun_prop) ((hψc.fderiv_apply (𝕜 := ℝ) v).mul_left))
    (Continuous.integrable_of_hasCompactSupport (by fun_prop) hψc.mul_left)
    (fun x _ => (hd x).differentiableAt) (fun x _ => hψ.differentiable (by simp) x)
  rw [this]
  simp_rw [e2, mul_comm]

/-- the slope of a test function has mean zero -/
lemma grad_zero {φ : Space → ℝ} (h : Test φ) (c : Space) : (∫ x, inner ℝ c (gradient φ x)) = 0 := by
  have h1 := (pot (u := fun _ => 1) (g := fun _ => 0) continuous_const fun x => by simpa using hasFDerivAt_const (1 : ℝ) x).weak φ h c
  simp only [one_mul, inner_zero_left, mul_zero, integral_zero, neg_zero] at h1
  simpa only [real_inner_comm] using h1

/-! the size of what the body adds -/
lemma v_bound (K : SOB1.Coef) : ∃ B : ℝ, 0 < B ∧ ∀ x, ‖v K x‖ ≤ B * ((1 + ‖x‖) ^ 2)⁻¹ := by
  have hd := d_pos K
  obtain ⟨C, hC⟩ := (isCompact_closedBall (0 : Space) 1).exists_bound_of_continuousOn (v_cont K).continuousOn
  set m := ∫ y, F1 y
  have hm : 0 ≤ m := integral_nonneg fun y => β_nn _
  refine ⟨4 * (|C| + 2 / d K * m * 2) + 1, by positivity, fun x => ?_⟩
  rw [← div_eq_mul_inv, le_div_iff₀ (by positivity)]
  have hv := norm_nonneg (v K x)
  rcases le_total ‖x‖ 1 with h | h
  · have h1 := (hC x (by simpa using h)).trans (le_abs_self C)
    have h2 : (1 + ‖x‖) ^ 2 ≤ 4 := by nlinarith [norm_nonneg x]
    have h3 : 0 ≤ 2 / d K * m * 2 := by positivity
    nlinarith
  · have hx : x ≠ 0 := by rintro rfl; norm_num at h
    have hA := A_nonneg F_nn x
    have h1 : ‖x - (1 / 3 * inner ℝ e x : ℝ) • e‖ ≤ 2 * ‖x‖ := by
      refine (norm_sub_le _ _).trans ?_
      rw [norm_smul, e_norm, Real.norm_eq_abs, abs_mul, abs_of_pos (by norm_num : (0 : ℝ) < 1 / 3)]
      linarith [e_le x, norm_nonneg x]
    have h2 : ‖v K x‖ ≤ 2 / d K * A F x * (2 * ‖x‖) := by
      unfold v; rw [norm_smul, Real.norm_of_nonneg (by positivity)]; gcongr
    have h3 : ‖v K x‖ * ‖x‖ ^ 2 ≤ 2 / d K * m * 2 := by
      calc _ ≤ 2 / d K * A F x * (2 * ‖x‖) * ‖x‖ ^ 2 := by gcongr
        _ = 2 / d K * (‖x‖ ^ 3 * A F x) * 2 := by ring
        _ ≤ _ := by gcongr; exact A_far hx
    have h4 : (1 + ‖x‖) ^ 2 ≤ 4 * ‖x‖ ^ 2 := by nlinarith
    have := mul_le_mul_of_nonneg_left h4 hv
    nlinarith [abs_nonneg C]

lemma dec : Integrable (fun x : Space => ((1 + ‖x‖) ^ 4)⁻¹) volume := by
  have h3 : Module.finrank ℝ Space = 3 := by simp [Space]
  have hi : Integrable (fun x : Space => (1 + ‖x‖) ^ (-(4 : ℝ))) volume := integrable_one_add_norm (by rw [h3]; norm_num)
  refine hi.congr (Eventually.of_forall fun x => ?_)
  change (1 + ‖x‖) ^ (-(4 : ℝ)) = _
  rw [Real.rpow_neg (by positivity)]; congr 1; exact_mod_cast Real.rpow_natCast (1 + ‖x‖) 4

lemma v_sq (K : SOB1.Coef) : Integrable (fun x => ‖v K x‖ ^ 2) volume := by
  obtain ⟨B, hB, h⟩ := v_bound K
  refine (dec.const_mul (B ^ 2)).mono' ((v_cont K).norm.pow 2).aestronglyMeasurable (Eventually.of_forall fun x => ?_)
  rw [Real.norm_of_nonneg (by positivity)]
  calc _ ≤ (B * ((1 + ‖x‖) ^ 2)⁻¹) ^ 2 := pow_le_pow_left₀ (norm_nonneg _) (h x) 2
    _ = _ := by rw [mul_pow, inv_pow, ← pow_mul]

/-! the law near a steady pull of size a0 -/
/-- what is left of the flux after the steady part and the part linear in y -/
def rem (K : SOB1.Coef) (y : Space) : Space := K.Df (K.a0 • e + y) - K.Df (K.a0 • e) - (d K / 2) • (y + (1 / 2 * inner ℝ e y : ℝ) • e)

lemma Df_steady (K : SOB1.Coef) : K.Df (K.a0 • e) = (d K / 2 * K.a0) • e := by
  have ha := K.a0_pos
  rw [Df_eq, norm_smul, e_norm, mul_one, Real.norm_of_nonneg ha.le, smul_smul]
  congr 1; unfold d; field_simp; ring

lemma rem_le (K : SOB1.Coef) (y : Space) : ‖rem K y‖ ≤ 2 * d K / K.a0 * ‖y‖ ^ 2 := by
  have ha := K.a0_pos
  have hd := d_pos K
  set r := ‖K.a0 • e + y‖ with hr
  set t : ℝ := inner ℝ e y with ht
  have hy := norm_nonneg y
  have r0 : 0 ≤ r := norm_nonneg _
  have hq : r ^ 2 = K.a0 ^ 2 + 2 * K.a0 * t + ‖y‖ ^ 2 := by
    rw [hr, norm_add_sq_real, norm_smul, e_norm, mul_one, Real.norm_of_nonneg ha.le, real_inner_smul_left]; ring
  have hw : ‖K.a0 • e‖ = K.a0 := by rw [norm_smul, e_norm, mul_one, Real.norm_of_nonneg ha.le]
  have h1 : |r - K.a0| ≤ ‖y‖ := by
    have := abs_norm_sub_norm_le (K.a0 • e + y) (K.a0 • e)
    rwa [add_sub_cancel_left, hw] at this
  have ht' : |t| ≤ ‖y‖ := e_le y
  have e1 : rem K y = d K • (((r - K.a0) / (2 * (K.a0 + r))) • y + (K.a0 * ‖y‖ ^ 2 / (2 * (r + K.a0) ^ 2) + t * ((K.a0 - r) * (3 * K.a0 + r) / (4 * (r + K.a0) ^ 2))) • e) := by
    have h2 : K.a0 * ‖y‖ ^ 2 / (2 * (r + K.a0) ^ 2) + t * ((K.a0 - r) * (3 * K.a0 + r) / (4 * (r + K.a0) ^ 2)) = K.a0 * ((r - K.a0) / (2 * (K.a0 + r))) - t / 4 := by
      have : ‖y‖ ^ 2 = r ^ 2 - K.a0 ^ 2 - 2 * K.a0 * t := by linarith
      rw [this]; field_simp; ring
    rw [h2]
    unfold rem
    rw [Df_steady, Df_eq, ← hr, ← ht]
    have h3 : 2 * K.c / K.a0 ^ 2 * (r / (K.a0 + r)) = d K * (1 / 2 + (r - K.a0) / (2 * (K.a0 + r))) := by unfold d; field_simp; ring
    rw [h3]; module
  have b1 : |(r - K.a0) / (2 * (K.a0 + r))| ≤ ‖y‖ / (2 * K.a0) := by
    rw [abs_div, abs_of_pos (by positivity : 0 < 2 * (K.a0 + r))]
    exact div_le_div₀ hy h1 (by positivity) (by linarith)
  have b2 : |K.a0 * ‖y‖ ^ 2 / (2 * (r + K.a0) ^ 2)| ≤ ‖y‖ ^ 2 / (2 * K.a0) := by
    rw [abs_of_nonneg (by positivity), div_le_div_iff₀ (by positivity) (by positivity)]
    have : K.a0 ^ 2 ≤ (r + K.a0) ^ 2 := pow_le_pow_left₀ ha.le (by linarith) 2
    nlinarith [mul_le_mul_of_nonneg_left this (sq_nonneg ‖y‖)]
  have b3 : |(K.a0 - r) * (3 * K.a0 + r) / (4 * (r + K.a0) ^ 2)| ≤ 3 * ‖y‖ / (4 * K.a0) := by
    rw [abs_div, abs_mul, abs_of_pos (by positivity : 0 < 3 * K.a0 + r), abs_of_pos (by positivity : 0 < 4 * (r + K.a0) ^ 2), abs_sub_comm,
      div_le_div_iff₀ (by positivity) (by positivity)]
    have h5 : |r - K.a0| * (3 * K.a0 + r) ≤ ‖y‖ * (3 * (r + K.a0)) := mul_le_mul h1 (by linarith) (by positivity) hy
    have h6 : (r + K.a0) * K.a0 ≤ (r + K.a0) ^ 2 := by nlinarith
    calc _ ≤ ‖y‖ * (3 * (r + K.a0)) * (4 * K.a0) := by gcongr
      _ = 12 * ‖y‖ * ((r + K.a0) * K.a0) := by ring
      _ ≤ 12 * ‖y‖ * (r + K.a0) ^ 2 := by gcongr
      _ = _ := by ring
  rw [e1, norm_smul, Real.norm_of_nonneg hd.le]
  have b4 : ‖((r - K.a0) / (2 * (K.a0 + r))) • y + (K.a0 * ‖y‖ ^ 2 / (2 * (r + K.a0) ^ 2) + t * ((K.a0 - r) * (3 * K.a0 + r) / (4 * (r + K.a0) ^ 2))) • e‖ ≤
      ‖y‖ / (2 * K.a0) * ‖y‖ + (‖y‖ ^ 2 / (2 * K.a0) + ‖y‖ * (3 * ‖y‖ / (4 * K.a0))) := by
    refine (norm_add_le _ _).trans (add_le_add ?_ ?_)
    · rw [norm_smul, Real.norm_eq_abs]; gcongr
    · rw [norm_smul, e_norm, mul_one, Real.norm_eq_abs]
      refine (abs_add_le _ _).trans (add_le_add b2 ?_)
      rw [abs_mul]; exact mul_le_mul ht' b3 (abs_nonneg _) hy
  calc _ ≤ d K * (‖y‖ / (2 * K.a0) * ‖y‖ + (‖y‖ ^ 2 / (2 * K.a0) + ‖y‖ * (3 * ‖y‖ / (4 * K.a0)))) := mul_le_mul_of_nonneg_left b4 hd.le
    _ = 7 / 4 * (d K / K.a0 * ‖y‖ ^ 2) := by field_simp; ring
    _ ≤ 2 * (d K / K.a0 * ‖y‖ ^ 2) := by gcongr; norm_num
    _ = _ := by ring

lemma linear_part (K : SOB1.Coef) (x : Space) : (d K / 2) • (v K x + (1 / 2 * inner ℝ e (v K x) : ℝ) • e) = A F x • x := by
  have hd := (d_pos K).ne'
  have h : (inner ℝ e (v K x) : ℝ) = 2 / d K * A F x * (2 / 3 * inner ℝ e x) := by
    unfold v; rw [real_inner_smul_right, inner_sub_right, real_inner_smul_right, e_self]; ring
  rw [h]; unfold v
  have : (2 : ℝ) / d K * A F x = (d K / 2)⁻¹ * A F x := by field_simp
  rw [this, smul_add, smul_smul, smul_smul, ← mul_assoc, mul_inv_cancel₀ (by positivity), one_mul]
  have h2 : d K / 2 * (1 / 2 * ((d K / 2)⁻¹ * A F x * (2 / 3 * inner ℝ e x))) = A F x * (1 / 3 * inner ℝ e x) := by field_simp
  rw [h2]; module

def H (K : SOB1.Coef) (x : Space) : Space := - rem K (v K x)

lemma rem_cont (K : SOB1.Coef) : Continuous (rem K) := by
  have := K.Df_continuous (E := Space)
  unfold rem; fun_prop

lemma H_source (K : SOB1.Coef) : Astra63.Gap.Source volume (H K) := by
  have hc : Continuous (H K) := ((rem_cont K).comp (v_cont K)).neg
  obtain ⟨B, hB, h⟩ := v_bound K
  have ha := K.a0_pos; have hd := d_pos K
  set C := 2 * d K / K.a0 * B ^ 2
  have hC : 0 ≤ C := by positivity
  have b : ∀ x, ‖H K x‖ ≤ C * ((1 + ‖x‖) ^ 4)⁻¹ := fun x => by
    unfold H; rw [norm_neg]
    refine (rem_le K _).trans ?_
    calc _ ≤ 2 * d K / K.a0 * (B * ((1 + ‖x‖) ^ 2)⁻¹) ^ 2 := by gcongr; exact h x
      _ = _ := by rw [mul_pow, inv_pow, ← pow_mul]; ring
  have b1 : ∀ x, ‖H K x‖ ≤ C := fun x => (b x).trans (mul_le_of_le_one_right hC (inv_le_one_of_one_le₀ (one_le_pow₀ (by linarith [norm_nonneg x]))))
  refine ⟨hc.aestronglyMeasurable, (dec.const_mul C).mono' hc.norm.aestronglyMeasurable (Eventually.of_forall fun x => by rw [norm_norm]; exact b x),
    ((dec.const_mul C).const_mul C).mono' (hc.norm.pow 2).aestronglyMeasurable (Eventually.of_forall fun x => ?_)⟩
  rw [Real.norm_of_nonneg (by positivity), pow_two]
  exact mul_le_mul (b1 x) (b x) (norm_nonneg _) hC

/-- there is a solution with this body in a steady pull; what it adds to the steady pull is square integrable on all of space -/
theorem solution (K : SOB1.Coef) (hE : Edges K) : ∃ g : Space → Space, Continuous g ∧ (∃ u, Potential u g) ∧ Solves K F g ∧
    (∃ u : Space → ℝ, ContDiff ℝ 1 u ∧ ∀ x, gradient (𝕜 := ℝ) u x = g x) ∧ Integrable (fun x => ‖g x - K.a0 • e‖ ^ 2) volume := by
  have ha := K.a0_pos
  obtain ⟨q, qm, -, qs, qw⟩ := Astra63.Gap.whole_space K (p_cont K) (H_source K)
  obtain ⟨z, hz⟩ := FEX1.B.hasPotential K q qm.1.meas qm.1.approx fun R => qs _ measure_ball_lt_top
  have hpot : Potential (fun x => u0 K x + z x) (fun x => p K x + q x) := FEX1.C.Potential.add (pot (p_cont K) (u0_deriv K)) hz
  have hsol : Solves K F (fun x => p K x + q x) := by
    intro φ hφ
    obtain ⟨a1, a2⟩ := qw φ hφ.1 hφ.2
    obtain ⟨b1, b2⟩ := flux_weak F_smooth F_comp hφ
    obtain ⟨gc, gs⟩ := FEX2.U.grad_cont hφ
    have c1 : Integrable (fun x => inner ℝ (K.Df (K.a0 • e)) (gradient φ x)) volume :=
      (continuous_const.inner gc).integrable_of_hasCompactSupport (gs.mono fun x hx h0 => hx (by simp only [h0, inner_zero_right]))
    have eq1 : (fun x => inner ℝ (K.Df (p K x + q x)) (gradient φ x)) = fun x => (inner ℝ (K.Df (p K x + q x) - K.Df (p K x) - H K x) (gradient φ x) +
        inner ℝ (A F x • x) (gradient φ x)) + inner ℝ (K.Df (K.a0 • e)) (gradient φ x) := by
      funext x
      rw [← inner_add_left, ← inner_add_left]
      congr 1
      unfold H rem; rw [linear_part]; unfold p; abel
    have ab : Integrable (fun x => inner ℝ (K.Df (p K x + q x) - K.Df (p K x) - H K x) (gradient φ x) + inner ℝ (A F x • x) (gradient φ x)) volume := a1.add b1
    refine ⟨by rw [eq1]; exact ab.add c1, ?_⟩
    rw [eq1, integral_add ab c1, integral_add a1 b1, a2, b2, grad_zero hφ]; ring
  obtain ⟨φ, f1, -, f3⟩ := hE F _ _ F_body hpot hsol
  have hc := FEX4.C.grad_continuous f1
  refine ⟨fun x => gradient (𝕜 := ℝ) φ x, hc, ⟨φ, pot hc fun x => ?_⟩, fun ψ hψ => ?_, ⟨φ, f1, fun x => rfl⟩, ?_⟩
  · have h1 := (f1.differentiable (by simp) x).hasFDerivAt
    refine h1.congr_fderiv ?_
    ext y; exact (FEX2.U.grad_inner φ x y).symm
  · obtain ⟨a1, a2⟩ := hsol ψ hψ
    have ee : (fun x => inner ℝ (K.Df (p K x + q x)) (gradient ψ x)) =ᵐ[volume] fun x => inner ℝ (K.Df (gradient (𝕜 := ℝ) φ x)) (gradient ψ x) :=
      f3.mono fun x hx => by simp only [hx]
    exact ⟨a1.congr ee, by rw [← integral_congr_ae ee, a2]⟩
  · -- the correction is square integrable: near by the local bound, far out because the steady pull does not vanish
    obtain ⟨B, hB, hv⟩ := v_bound K
    set R := 2 * B / K.a0 + 1
    have hw := (Spine4.S2b.formB_bregman_integrable_iff volume K (p_cont K).aestronglyMeasurable qm.1.meas).1 qm.1.finite
    have q2 : Integrable (fun x => ‖q x‖ ^ 2) volume := by
      have i1 : Integrable ((ball (0 : Space) R).indicator fun x => ‖q x‖ ^ 2) volume := (integrable_indicator_iff measurableSet_ball).2 (qs _ measure_ball_lt_top)
      refine (i1.add (hw.const_mul 3)).mono' (qm.1.meas.norm.pow 2) (Eventually.of_forall fun x => ?_)
      rw [Real.norm_of_nonneg (by positivity)]
      change _ ≤ (ball (0 : Space) R).indicator (fun x => ‖q x‖ ^ 2) x + 3 * ((‖p K x‖ + ‖q x‖) / (K.a0 + (‖p K x‖ + ‖q x‖)) * ‖q x‖ ^ 2)
      by_cases hx : x ∈ ball (0 : Space) R
      · rw [Set.indicator_of_mem hx]
        have : 0 ≤ 3 * ((‖p K x‖ + ‖q x‖) / (K.a0 + (‖p K x‖ + ‖q x‖)) * ‖q x‖ ^ 2) := by positivity
        linarith
      · rw [Set.indicator_of_notMem hx, zero_add, ← mul_assoc]
        have hx' : R ≤ ‖x‖ := by simpa using hx
        have h1 : ‖v K x‖ ≤ K.a0 / 2 := by
          refine (hv x).trans ?_
          rw [← div_eq_mul_inv, div_le_iff₀ (by positivity)]
          have h2 : 2 * B / K.a0 ≤ (1 + ‖x‖) ^ 2 := by
            have : 0 ≤ 2 * B / K.a0 := by positivity
            have h4 : 2 * B / K.a0 ≤ 1 + ‖x‖ := by simp only [R] at hx'; linarith
            nlinarith [norm_nonneg x]
          rw [div_le_iff₀ ha] at h2; linarith
        have h2 : K.a0 / 2 ≤ ‖p K x‖ := by
          have h3 := norm_sub_le (p K x) (v K x)
          have h4 : p K x - v K x = K.a0 • e := by unfold p; abel
          rw [h4, norm_smul, e_norm, mul_one, Real.norm_of_nonneg ha.le] at h3; linarith
        refine le_mul_of_one_le_left (by positivity) ?_
        have := norm_nonneg (q x)
        rw [mul_div_assoc', le_div_iff₀ (by positivity)]; linarith
    have hm : AEStronglyMeasurable (fun x => ‖gradient (𝕜 := ℝ) φ x - K.a0 • e‖ ^ 2) volume := ((hc.sub continuous_const).norm.pow 2).aestronglyMeasurable
    refine (((v_sq K).const_mul 2).add (q2.const_mul 2)).mono' hm (f3.mono fun x hx => ?_)
    rw [Real.norm_of_nonneg (by positivity), hx]
    change ‖p K x + q x - K.a0 • e‖ ^ 2 ≤ 2 * ‖v K x‖ ^ 2 + 2 * ‖q x‖ ^ 2
    have h4 : p K x + q x - K.a0 • e = v K x + q x := by unfold p; abel
    rw [h4]
    have := norm_add_le (v K x) (q x)
    nlinarith [sq_nonneg (‖v K x‖ - ‖q x‖), norm_nonneg (v K x + q x), norm_nonneg (v K x), norm_nonneg (q x)]

/-- the force on the body is its mass times the steady pull (component along the pull) -/
theorem force (K : SOB1.Coef) (hS : Stress K) {g : Space → Space} (hc : Continuous g) (hs : Solves K F g)
    (hu : ∃ u : Space → ℝ, ContDiff ℝ 1 u ∧ ∀ x, gradient (𝕜 := ℝ) u x = g x) (h2 : Integrable (fun x => ‖g x - K.a0 • e‖ ^ 2) volume) :
    (∫ x, F x * inner ℝ (g x) e) = K.a0 * ∫ x, F x := by
  have ha := K.a0_pos
  have hcp := K.c_pos
  have hd := d_pos K
  obtain ⟨u, u1, u2⟩ := hu
  obtain ⟨C0, hC0, hcut⟩ := FEX2.U.cutoff
  set w := K.a0 • e with hw
  set I2 := ∫ x, ‖g x - w‖ ^ 2
  have fc := F_smooth.continuous
  have i1 : Integrable (fun x => F x * inner ℝ (g x) e) volume := (fc.mul (hc.inner continuous_const)).integrable_of_hasCompactSupport F_comp.mul_right
  have i0 : Integrable F volume := fc.integrable_of_hasCompactSupport F_comp
  set D := 6 * (K.c / K.a0 ^ 2) + 2 * d K
  have hD : 0 ≤ D := by positivity
  have key : ∀ R : ℝ, 2 ≤ R → |(∫ x, F x * inner ℝ (g x) e) - K.a0 * ∫ x, F x| ≤ D * C0 * I2 / R := by
    intro R hR
    have hR0 : 0 < R := by linarith
    obtain ⟨η, tη, -, -, n3, -, n5, -⟩ := hcut R hR0
    have one : ∀ x, F x * η x = F x := fun x => by
      by_cases hx : x ∈ ball (0 : Space) R
      · rw [n3 x hx, mul_one]
      · rw [F_zero (hR.trans (by simpa using hx)), zero_mul]
    have a := hS F u g F_body u1 u2 hc hs η e tη
    have b := (hs η tη).2
    simp only [one] at a b
    obtain ⟨gc, gs⟩ := FEX2.U.grad_cont tη
    have cD : Continuous fun x => K.Df (g x) := K.Df_continuous.comp hc
    have cP : Continuous fun x => K.Pf (g x) := K.Pf_continuous.comp hc
    have cs : ∀ {j : Space → ℝ}, Continuous j → (∀ x, gradient η x = 0 → j x = 0) → Integrable j volume := fun hj h =>
      hj.integrable_of_hasCompactSupport (gs.mono fun x hx h0 => hx (h x h0))
    have j1 : Integrable (fun x => K.Pf (g x) * inner ℝ (gradient η x) e) volume := cs (cP.mul (gc.inner continuous_const : Continuous fun x => (inner ℝ (gradient η x) e : ℝ))) fun x h => by simp only [h, inner_zero_left, mul_zero]
    have j2 : Integrable (fun x => inner ℝ (g x) e * inner ℝ (K.Df (g x)) (gradient η x)) volume := cs ((hc.inner continuous_const : Continuous fun x => (inner ℝ (g x) e : ℝ)).mul (cD.inner gc)) fun x h => by simp only [h, inner_zero_right, mul_zero]
    have j3 : Integrable (fun x => inner ℝ (K.Df (g x)) (gradient η x)) volume := cs (cD.inner gc) fun x h => by simp only [h, inner_zero_right]
    have j4 : Integrable (fun x => (inner ℝ (gradient η x) e : ℝ)) volume := cs (gc.inner continuous_const) fun x h => by simp only [h, inner_zero_left]
    have j5 : Integrable (fun x => K.Pf (g x) * inner ℝ (gradient η x) e - inner ℝ (g x) e * inner ℝ (K.Df (g x)) (gradient η x)) volume := j1.sub j2
    have j6 : Integrable (fun x => K.a0 * inner ℝ (K.Df (g x)) (gradient η x)) volume := j3.const_mul _
    have j7 : Integrable (fun x => K.Pf (g x) * inner ℝ (gradient η x) e - inner ℝ (g x) e * inner ℝ (K.Df (g x)) (gradient η x) + K.a0 * inner ℝ (K.Df (g x)) (gradient η x)) volume := j5.add j6
    have z : (∫ x, (inner ℝ (gradient η x) e : ℝ)) = 0 := by
      have := grad_zero tη e; simpa only [real_inner_comm] using this
    -- the steady part and the linear part cancel
    have pt : ∀ x, K.Pf (g x) * inner ℝ (gradient η x) e - inner ℝ (g x) e * inner ℝ (K.Df (g x)) (gradient η x) + K.a0 * inner ℝ (K.Df (g x)) (gradient η x) - K.Pf w * inner ℝ (gradient η x) e =
        (K.Pf (w + (g x - w)) - K.Pf w - inner ℝ (K.Df w) (g x - w)) * inner ℝ (gradient η x) e - inner ℝ (g x - w) e * inner ℝ (K.Df (g x) - K.Df w) (gradient η x) := by
      intro x
      rw [add_sub_cancel, hw, Df_steady, real_inner_smul_left, inner_sub_left (K.Df (g x)), real_inner_smul_left, inner_sub_left (g x), real_inner_smul_left, e_self,
        inner_sub_right, real_inner_smul_right, e_self, real_inner_comm e (gradient η x), real_inner_comm e (g x)]; ring
    have eqn : (∫ x, F x * inner ℝ (g x) e) - K.a0 * ∫ x, F x = ∫ x, ((K.Pf (w + (g x - w)) - K.Pf w - inner ℝ (K.Df w) (g x - w)) * inner ℝ (gradient η x) e -
        inner ℝ (g x - w) e * inner ℝ (K.Df (g x) - K.Df w) (gradient η x)) := by
      rw [← integral_congr_ae (Eventually.of_forall pt)]
      rw [integral_sub j7 (j4.const_mul _), integral_add j5 j6, integral_sub j1 j2, integral_const_mul, integral_const_mul, z, b, a]
      ring
    rw [eqn]
    have bd : ∀ x, ‖(K.Pf (w + (g x - w)) - K.Pf w - inner ℝ (K.Df w) (g x - w)) * inner ℝ (gradient η x) e - inner ℝ (g x - w) e * inner ℝ (K.Df (g x) - K.Df w) (gradient η x)‖ ≤
        D * (C0 / R) * ‖g x - w‖ ^ 2 := by
      intro x
      set r := g x - w with hr
      have nr := norm_nonneg r
      have g1 : ‖gradient η x‖ ≤ C0 / R := n5 x
      have t := (Spine4.S2b.formB_bregman_two_sided K w r)
      have t1 : (‖w‖ + ‖r‖) / (K.a0 + (‖w‖ + ‖r‖)) * ‖r‖ ^ 2 ≤ ‖r‖ ^ 2 :=
        mul_le_of_le_one_left (sq_nonneg _) ((div_le_one (by positivity)).2 (by linarith))
      have t2 : 0 ≤ K.Pf (w + r) - K.Pf w - inner ℝ (K.Df w) r := (by positivity : (0 : ℝ) ≤ (K.c / K.a0 ^ 2 / 12) * ((‖w‖ + ‖r‖) / (K.a0 + (‖w‖ + ‖r‖)) * ‖r‖ ^ 2)).trans t.1
      have t3 : K.Pf (w + r) - K.Pf w - inner ℝ (K.Df w) r ≤ 6 * (K.c / K.a0 ^ 2) * ‖r‖ ^ 2 := t.2.trans (mul_le_mul_of_nonneg_left t1 (by positivity))
      have l1 : |(inner ℝ (gradient η x) e : ℝ)| ≤ C0 / R := by rw [real_inner_comm]; exact (e_le _).trans g1
      have l2 : |(inner ℝ r e : ℝ)| ≤ ‖r‖ := by rw [real_inner_comm]; exact e_le _
      have l3 : ‖K.Df (g x) - K.Df w‖ ≤ 2 * d K * ‖r‖ := by
        refine (FEX2.U.flux_upper K _ _).trans ?_
        have := FEX2.U.mu_le_one ha (add_nonneg (norm_nonneg (g x)) (norm_nonneg w))
        change 2 * d K * _ * ‖r‖ ≤ _
        exact mul_le_mul_of_nonneg_right (mul_le_of_le_one_right (by positivity) this) nr
      have l4 : |(inner ℝ (K.Df (g x) - K.Df w) (gradient η x) : ℝ)| ≤ 2 * d K * ‖r‖ * (C0 / R) :=
        (abs_real_inner_le_norm _ _).trans (mul_le_mul l3 g1 (norm_nonneg _) (by positivity))
      refine (norm_sub_le _ _).trans ?_
      rw [norm_mul, norm_mul, Real.norm_of_nonneg t2, Real.norm_eq_abs, Real.norm_eq_abs, Real.norm_eq_abs]
      calc _ ≤ 6 * (K.c / K.a0 ^ 2) * ‖r‖ ^ 2 * (C0 / R) + ‖r‖ * (2 * d K * ‖r‖ * (C0 / R)) :=
            add_le_add (mul_le_mul t3 l1 (abs_nonneg _) (by positivity)) (mul_le_mul l2 l4 (abs_nonneg _) nr)
        _ = _ := by simp only [D]; ring
    have := norm_integral_le_of_norm_le (h2.const_mul (D * (C0 / R))) (Eventually.of_forall bd)
    rw [integral_const_mul, Real.norm_eq_abs] at this
    refine this.trans (le_of_eq ?_)
    change D * (C0 / R) * I2 = _; ring
  have lim : Tendsto (fun R : ℝ => D * C0 * I2 / R) atTop (𝓝 0) := tendsto_const_nhds.div_atTop tendsto_id
  have := ge_of_tendsto lim ((eventually_ge_atTop 2).mono key)
  exact sub_eq_zero.1 (abs_eq_zero.1 (le_antisymm this (abs_nonneg _)))

/-- FALSE: the self-force statement without "isolated" -/
theorem selfForce_needs_isolated (K : SOB1.Coef) (hE : Edges K) (hS : Stress K) : ¬ ∀ (f : Space → ℝ) (g : Space → Space), Body f → (∀ x, 0 ≤ f x) →
    ((∃ u, Potential u g) ∧ Solves K f g) → Continuous g → (∫ x, f x • g x) = 0 := by
  intro h
  obtain ⟨g, g1, g2, g3, g4, g5⟩ := solution K hE
  have a := h F g F_body F_nn ⟨g2, g3⟩ g1
  have b := force K hS g1 g3 g4 g5
  have i : Integrable (fun x => F x • g x) volume := (F_smooth.continuous.smul g1).integrable_of_hasCompactSupport F_comp.smul_right
  have c := integral_inner (𝕜 := ℝ) i e
  rw [a, inner_zero_right] at c
  have c' : (∫ x, F x * inner ℝ (g x) e) = 0 := by
    rw [← c]; congr 1; funext x; rw [real_inner_smul_right, real_inner_comm]
  rw [c'] at b
  exact (mul_pos K.a0_pos F_mass).ne b
end FEX6.Rev.Pushed

namespace FEX6.Rev
open FEX1 (Test Potential Solves Round)
open FEX2 (Isolated law RoundLump)

/-! ## 1. The page's words, written again without the lane's vocabulary -/

/-- a density of matter: measurable, bounded, nowhere negative, zero outside some ball -/
structure Matter (ρ : Space → ℝ) : Prop where
  meas : Measurable ρ
  nonneg : ∀ x, 0 ≤ ρ x
  bounded : ∃ m : ℝ, ∀ x, ρ x ≤ m
  ends : ∃ R : ℝ, ∀ x, R ≤ ‖x‖ → ρ x = 0

/-- div ( |g| g / (a0 + |g|) ) = 4 pi G rho against every smooth function of compact support; the integral on the left exists -/
def Equation (G a0 : ℝ) (ρ : Space → ℝ) (g : Space → Space) : Prop := ∀ φ : Space → ℝ, ContDiff ℝ ∞ φ → HasCompactSupport φ →
  Integrable (fun x => inner ℝ ((‖g x‖ / (a0 + ‖g x‖)) • g x) (gradient φ x)) volume ∧
  (∫ x, inner ℝ ((‖g x‖ / (a0 + ‖g x‖)) • g x) (gradient φ x)) = -(4 * Real.pi * G) * ∫ x, ρ x * φ x

/-- the energy density of a pull of size t, times 4 pi G -/
def En (a0 t : ℝ) : ℝ := t ^ 2 / 2 - a0 * t + a0 ^ 2 * Real.log (1 + t / a0)

/-- the field p of a round smooth lump with density f0: along x, of the size the law gives for the mass inside -/
structure RoundField (G a0 : ℝ) (f0 : Space → ℝ) (p : Space → Space) : Prop where
  smooth : ContDiff ℝ ∞ f0
  compact : HasCompactSupport f0
  nonneg : ∀ x, 0 ≤ f0 x
  round : ∀ x y, ‖x‖ = ‖y‖ → f0 x = f0 y
  cont : Continuous p
  along : ∀ x, ∃ k : ℝ, 0 ≤ k ∧ p x = k • x
  size : ∀ x, x ≠ 0 → ‖p x‖ ^ 2 / (a0 + ‖p x‖) = G * (∫ y in ball 0 ‖x‖, f0 y) / ‖x‖ ^ 2

/-- g is everywhere the gradient of a C^1 potential, solves the equation, and its energy differs from that of a round lump of the same mass
(less the part linear in the difference) by a finite amount -/
def Alone (G a0 : ℝ) (ρ : Space → ℝ) (g : Space → Space) : Prop :=
  (∃ u : Space → ℝ, ContDiff ℝ 1 u ∧ ∀ x, gradient (𝕜 := ℝ) u x = g x) ∧ Equation G a0 ρ g ∧
  ∃ f0 p, RoundField G a0 f0 p ∧ (∫ x, f0 x) = (∫ x, ρ x) ∧
    Integrable (fun x => En a0 ‖g x‖ - En a0 ‖p x‖ - inner ℝ ((‖p x‖ / (a0 + ‖p x‖)) • p x) (g x - p x)) volume

lemma Matter.body {ρ : Space → ℝ} (h : Matter ρ) : Body ρ := by
  obtain ⟨m, hm⟩ := h.bounded
  obtain ⟨R, hR⟩ := h.ends
  refine ⟨h.meas, HasCompactSupport.intro (isCompact_closedBall (0 : Space) R) fun x hx => hR x ?_, m, fun x => by rw [abs_of_nonneg (h.nonneg x)]; exact hm x⟩
  have : R < ‖x‖ := by simpa using hx
  exact this.le

section dict
variable (G a0 : ℝ) (hG : 0 < G) (ha : 0 < a0)

lemma flux (w : Space) : (law G a0 hG ha).Df w = (4 * Real.pi * G)⁻¹ • ((‖w‖ / (a0 + ‖w‖)) • w) := by
  rw [FEX1.A23.Df_eq, smul_smul, FEX2.law_d]; rfl

lemma en (w : Space) : (law G a0 hG ha).Pf w = (4 * Real.pi * G)⁻¹ * En a0 ‖w‖ := by
  have := Real.pi_pos
  unfold SOB1.Coef.Pf DRV1.LAT.fB En
  rw [SOB1.Coef.norm_scale]
  change a0 ^ 2 / (8 * Real.pi * G) * ((‖w‖ / a0) ^ 2 - 2 * (‖w‖ / a0) + 2 * Real.log (1 + ‖w‖ / a0)) = _
  field_simp; ring

lemma eq_iff (ρ : Space → ℝ) (g : Space → Space) : Equation G a0 ρ g ↔ Solves (law G a0 hG ha) ρ g := by
  have hp : (4 * Real.pi * G) ≠ 0 := by have := Real.pi_pos; positivity
  have e : ∀ φ : Space → ℝ, (fun x => inner ℝ ((law G a0 hG ha).Df (g x)) (gradient φ x)) =
      fun x => (4 * Real.pi * G)⁻¹ * inner ℝ ((‖g x‖ / (a0 + ‖g x‖)) • g x) (gradient φ x) := fun φ => by
    funext x; rw [flux, real_inner_smul_left]
  constructor
  · intro h φ hφ
    obtain ⟨a, b⟩ := h φ hφ.1 hφ.2
    rw [e]
    refine ⟨a.const_mul _, ?_⟩
    rw [integral_const_mul, b]; field_simp
  · intro h φ h1 h2
    obtain ⟨a, b⟩ := h φ ⟨h1, h2⟩
    rw [e] at a b
    refine ⟨(integrable_const_mul_iff (IsUnit.mk0 _ (inv_ne_zero hp)) _).1 a, ?_⟩
    rw [integral_const_mul, inv_mul_eq_iff_eq_mul₀ hp] at b
    rw [b]; ring

lemma round_iff (f0 : Space → ℝ) (p : Space → Space) (M : ℝ) : (RoundField G a0 f0 p ∧ (∫ x, f0 x) = M) ↔ RoundLump (law G a0 hG ha) M f0 p := by
  have hpi := Real.pi_pos
  constructor
  · rintro ⟨h, hM⟩
    have hR : Round (law G a0 hG ha) f0 p := by
      refine ⟨h.cont, h.along, fun x hx => ?_⟩
      have hx' : ‖x‖ ≠ 0 := norm_ne_zero_iff.2 hx
      rw [FEX2.law_d]
      change 4 * Real.pi * ‖x‖ ^ 2 * (4 * Real.pi * G)⁻¹ * (‖p x‖ ^ 2 / (a0 + ‖p x‖)) = _
      rw [h.size x hx]; field_simp
    obtain ⟨u, p', hR', -, hS⟩ := FEX1.A23.roundGalaxy (law G a0 hG ha) f0 h.smooth h.compact h.nonneg h.round
    have e : p = p' := by
      funext x
      obtain ⟨k, k0, hk⟩ := hR.along x
      obtain ⟨k', k0', hk'⟩ := hR'.along x
      by_cases hx : x = 0
      · subst hx; rw [hk, hk']; simp
      have a := FEX2.round_law G a0 hG ha hR x hx
      have b := FEX2.round_law G a0 hG ha hR' x hx
      have c := FEX5.C.size_inj ha (norm_nonneg _) (norm_nonneg _) (a.trans b.symm)
      rw [hk, hk', norm_smul, norm_smul, Real.norm_of_nonneg k0, Real.norm_of_nonneg k0'] at c
      rw [hk, hk', mul_right_cancel₀ (norm_ne_zero_iff.2 hx) c]
    exact ⟨h.smooth, h.compact, h.nonneg, h.round, hM, hR, e ▸ hS⟩
  · intro h
    exact ⟨⟨h.smooth, h.compact, h.nonneg, h.round, h.field.cont, h.field.along, FEX2.round_law G a0 hG ha h.field⟩, h.mass⟩

/-- for continuous fields the page's "isolated" and the lane's are the same thing -/
lemma alone_iff {ρ : Space → ℝ} (hb : Body ρ) {g : Space → Space} (hc : Continuous g) : Alone G a0 ρ g ↔ Isolated (law G a0 hG ha) ρ g := by
  have hp : (4 * Real.pi * G) ≠ 0 := by have := Real.pi_pos; positivity
  have ee : ∀ p : Space → Space, Astra63.Gap.energy (law G a0 hG ha) p (fun x => g x - p x) =
      fun x => (4 * Real.pi * G)⁻¹ * (En a0 ‖g x‖ - En a0 ‖p x‖ - inner ℝ ((‖p x‖ / (a0 + ‖p x‖)) • p x) (g x - p x)) := fun p => by
    funext x
    unfold Astra63.Gap.energy Spine4.S2b.formBBregman
    rw [add_sub_cancel, en, en, flux, real_inner_smul_left]; ring
  constructor
  · rintro ⟨⟨u, u1, u2⟩, h2, f0, p, h3, h4, h5⟩
    refine ⟨⟨u, Pushed.pot hc fun x => ?_⟩, (eq_iff G a0 hG ha ρ g).1 h2, f0, p, (round_iff G a0 hG ha f0 p _).1 ⟨h3, h4⟩, ?_⟩
    · refine (u1.differentiable (by simp) x).hasFDerivAt.congr_fderiv ?_
      ext y; rw [← FEX2.U.grad_inner, u2]; rfl
    · rw [ee]; exact h5.const_mul _
  · rintro ⟨⟨u, hu⟩, h2, f0, p, h3, h4⟩
    obtain ⟨h5, h6⟩ := (round_iff G a0 hG ha f0 p _).2 h3
    obtain ⟨φ, p1, -, p3⟩ := edges_all (law G a0 hG ha) ρ u g hb hu h2
    refine ⟨⟨φ, p1, fun x => congrFun (FEX4.C.eq_of_continuous hc (FEX4.C.grad_continuous p1) p3) x⟩, (eq_iff G a0 hG ha ρ g).2 h2, f0, p, h5, h6, ?_⟩
    rw [ee] at h4
    exact (integrable_const_mul_iff (IsUnit.mk0 _ (inv_ne_zero hp)) _).1 h4
end dict

/-! ## 2. The targets, derived -/

/-- targets 2 to 6 in the words of the page, G and a0 written out -/
theorem restated (G a0 : ℝ) (hG : 0 < G) (ha : 0 < a0) (ρ : Space → ℝ) (h : Matter ρ) : ∃ g : Space → Space,
    Continuous g ∧ Alone G a0 ρ g ∧ (∀ g', Continuous g' → Alone G a0 ρ g' → g' = g) ∧
    Tendsto (fun x : Space => ‖x‖ • g x - √(G * (∫ y, ρ y) * a0) • (‖x‖⁻¹ • x)) (cocompact Space) (𝓝 0) ∧
    Integrable (fun x => ρ x • g x) volume ∧ (∫ x, ρ x • g x) = 0 ∧
    (∀ i j : Fin 3, (∫ x, ρ x * (x i * g x j - x j * g x i)) = 0) ∧
    Integrable (fun x => 3 * En a0 ‖g x‖ - ‖g x‖ ^ 3 / (a0 + ‖g x‖)) volume ∧ (∀ x, 0 ≤ 3 * En a0 ‖g x‖ - ‖g x‖ ^ 3 / (a0 + ‖g x‖)) ∧
    (∫ x, ρ x * inner ℝ (g x) x) = 2 / 3 * (∫ y, ρ y) * √(G * (∫ y, ρ y) * a0) + (4 * Real.pi * G)⁻¹ * ∫ x, (3 * En a0 ‖g x‖ - ‖g x‖ ^ 3 / (a0 + ‖g x‖)) := by
  have hb := h.body
  have hp : 0 < (4 * Real.pi * G) := by have := Real.pi_pos; positivity
  obtain ⟨g, g1, g2, -, -, g5⟩ := oneFieldEveryBody_all (law G a0 hG ha) ρ hb h.nonneg
  have far := flatFarAway_all _ ρ g hb h.nonneg g1 g2
  obtain ⟨v1, v2, v3⟩ := virial_all _ ρ g hb h.nonneg g1 g2
  have ex : ∀ x, excess (law G a0 hG ha) (g x) = (4 * Real.pi * G)⁻¹ * (3 * En a0 ‖g x‖ - ‖g x‖ ^ 3 / (a0 + ‖g x‖)) := fun x => by
    unfold excess; rw [en, flux, real_inner_smul_left, real_inner_smul_left, real_inner_self_eq_norm_sq]; ring
  simp only [ex] at v1 v2 v3
  rw [law_flat] at far v3
  rw [integral_const_mul] at v3
  exact ⟨g, g2, (alone_iff G a0 hG ha hb g2).2 g1, fun g' c' h' => g5 g' ((alone_iff G a0 hG ha hb c').1 h') c', far, V.body_int hb g2,
    noSelfForce_all _ ρ g hb h.nonneg g1 g2, noSelfTorque_all _ ρ g hb h.nonneg g1 g2, (integrable_const_mul_iff (IsUnit.mk0 _ (inv_ne_zero hp.ne')) _).1 v1,
    fun x => nonneg_of_mul_nonneg_right (v2 x) (inv_pos.2 hp), v3⟩

/-- target 1: any solution on all of space, isolated or not, for matter of either sign; the weak gradient is written out -/
theorem restated_edges (G a0 : ℝ) (hG : 0 < G) (ha : 0 < a0) (ρ u : Space → ℝ) (g : Space → Space) (h1 : Measurable ρ) (h2 : ∃ m : ℝ, ∀ x, |ρ x| ≤ m) (h3 : HasCompactSupport ρ)
    (u1 : AEStronglyMeasurable u volume) (g1 : AEStronglyMeasurable g volume) (u2 : ∀ R : ℝ, IntegrableOn (fun x => u x ^ 2) (ball 0 R) volume)
    (g2 : ∀ R : ℝ, IntegrableOn (fun x => ‖g x‖ ^ 2) (ball 0 R) volume)
    (weak : ∀ φ : Space → ℝ, ContDiff ℝ ∞ φ → HasCompactSupport φ → ∀ v : Space, (∫ x, u x * fderiv ℝ φ x v) = - ∫ x, φ x * inner ℝ (g x) v)
    (eqn : Equation G a0 ρ g) : ∃ φ : Space → ℝ, ContDiff ℝ 1 φ ∧ φ =ᵐ[volume] u ∧ (fun x => gradient (𝕜 := ℝ) φ x) =ᵐ[volume] g :=
  edges_all (law G a0 hG ha) ρ u g ⟨h1, h3, h2⟩ ⟨u1, g1, u2, g2, fun ψ hψ v => by simp_rw [FEX2.U.grad_inner]; exact weak ψ hψ.1 hψ.2 v⟩ ((eq_iff G a0 hG ha ρ g).1 eqn)

/-! ## 3. Consequences that would fail if a statement were empty -/

/-- far from a body with mass the field vanishes nowhere -/
theorem field_not_zero (G a0 : ℝ) (hG : 0 < G) (ha : 0 < a0) {ρ : Space → ℝ} (h : Matter ρ) (hM : 0 < ∫ y, ρ y) {g : Space → Space} (hc : Continuous g)
    (hi : Alone G a0 ρ g) : ∀ᶠ x : Space in cocompact Space, g x ≠ 0 := by
  have h1 := speed G a0 hG ha h.body h.nonneg ((alone_iff G a0 hG ha h.body hc).1 hi) hc
  filter_upwards [h1.eventually_const_lt (Real.sqrt_pos.2 (by positivity : 0 < G * (∫ y, ρ y) * a0))] with x hx h0
  rw [h0, inner_zero_left] at hx; exact lt_irrefl _ hx

lemma ex_pos {a0 t : ℝ} (ha : 0 < a0) (ht : 0 < t) : 0 < 3 * En a0 t - t ^ 3 / (a0 + t) := by
  have hd : ∀ s : ℝ, 0 ≤ s → HasDerivAt (fun s => 3 * En a0 s - s ^ 3 / (a0 + s)) (a0 * 0 + s ^ 3 / (a0 + s) ^ 2) s := fun s hs => by
    have h0 : a0 + s ≠ 0 := by positivity
    have h1 : 1 + s / a0 ≠ 0 := by positivity
    have l := (((hasDerivAt_id s).div_const a0).const_add 1).log h1
    have q2 : HasDerivAt (fun s : ℝ => s ^ 2) (2 * s) s := by simpa using hasDerivAt_pow 2 s
    have q3 : HasDerivAt (fun s : ℝ => s ^ 3) (3 * s ^ 2) s := by simpa using hasDerivAt_pow 3 s
    have a := ((q2.div_const 2).sub ((hasDerivAt_id s).const_mul a0)).add (l.const_mul (a0 ^ 2))
    have b := (a.const_mul 3).sub (q3.div ((hasDerivAt_id s).const_add a0) h0)
    refine b.congr_deriv ?_
    simp only [id]
    have h2 : 1 + s / a0 = (a0 + s) / a0 := by field_simp
    rw [h2]; field_simp; ring
  have hm : StrictMonoOn (fun s => 3 * En a0 s - s ^ 3 / (a0 + s)) (Set.Ici 0) := by
    apply strictMonoOn_of_deriv_pos (convex_Ici 0)
    · exact fun s hs => (hd s hs).continuousAt.continuousWithinAt
    · intro s hs
      rw [interior_Ici] at hs
      have hs' : 0 < s := hs
      rw [(hd s hs'.le).deriv]; positivity
  have := hm (Set.mem_Ici.2 le_rfl) (Set.mem_Ici.2 ht.le) ht
  simpa [En] using this

/-- the floor of the virial is never reached by a body with mass: the extra term is not zero -/
theorem floor_not_reached (G a0 : ℝ) (hG : 0 < G) (ha : 0 < a0) {ρ : Space → ℝ} (h : Matter ρ) (hM : 0 < ∫ y, ρ y) {g : Space → Space} (hc : Continuous g)
    (hi : Alone G a0 ρ g) : 2 / 3 * (∫ y, ρ y) * √(G * (∫ y, ρ y) * a0) < ∫ x, ρ x * inner ℝ (g x) x := by
  obtain ⟨g0, -, -, c3, -, -, -, -, c8, c9, c10⟩ := restated G a0 hG ha ρ h
  obtain rfl := c3 g hc hi
  rw [c10]
  have hp : 0 < (4 * Real.pi * G)⁻¹ := by have := Real.pi_pos; positivity
  refine lt_add_of_pos_right _ (mul_pos hp ?_)
  obtain ⟨x, hx⟩ := (field_not_zero G a0 hG ha h hM hc hi).exists
  have cE : Continuous fun x => 3 * En a0 ‖g x‖ - ‖g x‖ ^ 3 / (a0 + ‖g x‖) := by
    have hn : ∀ x, a0 + ‖g x‖ ≠ 0 := fun x => by positivity
    have hl : ∀ x, 1 + ‖g x‖ / a0 ≠ 0 := fun x => by positivity
    unfold En
    exact (continuous_const.mul (((hc.norm.pow 2).div_const 2 |>.sub (continuous_const.mul hc.norm)).add (continuous_const.mul ((continuous_const.add (hc.norm.div_const a0)).log hl)))).sub
      ((hc.norm.pow 3).div (continuous_const.add hc.norm) hn)
  rw [integral_pos_iff_support_of_nonneg c9 c8]
  exact cE.isOpen_support.measure_pos volume ⟨x, (ex_pos ha (norm_pos_iff.2 hx)).ne'⟩

/-- a ball of radius R and density σ with a sharp edge -/
def sharp (σ R : ℝ) (x : Space) : ℝ := (closedBall (0 : Space) R).indicator (fun _ => σ) x

lemma sharp_matter {σ : ℝ} (R : ℝ) (hσ : 0 ≤ σ) : Matter (sharp σ R) where
  meas := measurable_const.indicator measurableSet_closedBall
  nonneg x := Set.indicator_nonneg (fun _ _ => hσ) x
  bounded := ⟨σ, fun x => by by_cases hx : x ∈ closedBall (0 : Space) R <;> simp [sharp, hx, hσ]⟩
  ends := ⟨R + 1, fun x hx => Set.indicator_of_notMem (by rw [mem_closedBall_zero_iff]; linarith) _⟩

lemma sharp_mass (σ : ℝ) {R : ℝ} (hR : 0 < R) : (∫ x, sharp σ R x) = σ * (4 / 3 * Real.pi * R ^ 3) := by
  unfold sharp
  rw [integral_indicator measurableSet_closedBall, setIntegral_const, smul_eq_mul, mul_comm, Measure.real, InnerProductSpace.volume_closedBall_of_dim_odd (k := 1) (by simp)]
  rw [ENNReal.toReal_mul, ENNReal.toReal_pow, ENNReal.toReal_ofReal hR.le, ENNReal.toReal_ofReal (by positivity)]
  simp [Nat.doubleFactorial]; ring_nf; simp

/-- the circular speed far from a ball with a sharp edge: positive, and the fourth root of G M a0 with M = (4/3) pi R^3 σ -/
theorem sharp_speed (G a0 : ℝ) (hG : 0 < G) (ha : 0 < a0) {σ R : ℝ} (hσ : 0 < σ) (hR : 0 < R) : ∃ g : Space → Space, Continuous g ∧ Alone G a0 (sharp σ R) g ∧
    Tendsto (fun x : Space => √(inner ℝ (g x) x)) (cocompact Space) (𝓝 ((G * (σ * (4 / 3 * Real.pi * R ^ 3)) * a0) ^ (1 / 4 : ℝ))) ∧
    0 < (G * (σ * (4 / 3 * Real.pi * R ^ 3)) * a0) ^ (1 / 4 : ℝ) := by
  have h := sharp_matter R hσ.le
  have hp := Real.pi_pos
  obtain ⟨g, g1, g2, -⟩ := restated G a0 hG ha _ h
  have h1 := (speed G a0 hG ha h.body h.nonneg ((alone_iff G a0 hG ha h.body g1).1 g2) g1).sqrt
  rw [sharp_mass σ hR] at h1
  refine ⟨g, g1, g2, ?_, by positivity⟩
  convert h1 using 2
  rw [Real.sqrt_eq_rpow, Real.sqrt_eq_rpow, ← Real.rpow_mul (by positivity)]; norm_num

/-- sixteen times the mass, twice the speed: whatever the two shapes -/
theorem speed_scales (G a0 : ℝ) (hG : 0 < G) (ha : 0 < a0) {ρ1 ρ2 : Space → ℝ} (h1 : Matter ρ1) (h2 : Matter ρ2) (hM : (∫ y, ρ2 y) = 16 * ∫ y, ρ1 y) (h0 : 0 < ∫ y, ρ1 y)
    {g1 g2 : Space → Space} (c1 : Continuous g1) (c2 : Continuous g2) (i1 : Alone G a0 ρ1 g1) (i2 : Alone G a0 ρ2 g2) :
    Tendsto (fun x : Space => √(inner ℝ (g2 x) x) / √(inner ℝ (g1 x) x)) (cocompact Space) (𝓝 2) := by
  have t1 := (speed G a0 hG ha h1.body h1.nonneg ((alone_iff G a0 hG ha h1.body c1).1 i1) c1).sqrt
  have t2 := (speed G a0 hG ha h2.body h2.nonneg ((alone_iff G a0 hG ha h2.body c2).1 i2) c2).sqrt
  have p1 : 0 < √√(G * (∫ y, ρ1 y) * a0) := Real.sqrt_pos.2 (Real.sqrt_pos.2 (by positivity))
  have e : √√(G * (∫ y, ρ2 y) * a0) = 2 * √√(G * (∫ y, ρ1 y) * a0) := by
    rw [hM, show G * (16 * ∫ y, ρ1 y) * a0 = 4 ^ 2 * (G * (∫ y, ρ1 y) * a0) by ring, Real.sqrt_mul (by positivity), Real.sqrt_sq (by norm_num),
      show (4 : ℝ) = 2 ^ 2 by norm_num, Real.sqrt_mul (by positivity), Real.sqrt_sq (by norm_num)]
  have := t2.div t1 p1.ne'
  rwa [e, mul_div_assoc, div_self p1.ne', mul_one] at this

/-- a round smooth body: the field is the law at every radius, and the virial becomes an identity between integrals of that known size s,
s^2 / (a0 + s) = G M(r) / r^2 (checked with numbers for uniform balls outside Lean) -/
theorem round_virial (G a0 : ℝ) (hG : 0 < G) (ha : 0 < a0) {ρ : Space → ℝ} (h1 : ContDiff ℝ ∞ ρ) (h2 : HasCompactSupport ρ) (h3 : ∀ x, 0 ≤ ρ x) (h4 : ∀ x y, ‖x‖ = ‖y‖ → ρ x = ρ y) :
    ∃ s : Space → ℝ, (∀ x, 0 ≤ s x) ∧ (∀ x, x ≠ 0 → s x ^ 2 / (a0 + s x) = G * (∫ y in ball 0 ‖x‖, ρ y) / ‖x‖ ^ 2) ∧
      (∫ x, ρ x * (s x * ‖x‖)) = 2 / 3 * (∫ y, ρ y) * √(G * (∫ y, ρ y) * a0) + (4 * Real.pi * G)⁻¹ * ∫ x, (3 * En a0 (s x) - s x ^ 3 / (a0 + s x)) := by
  obtain ⟨m, hm⟩ := h1.continuous.bounded_above_of_compact_support h2
  obtain ⟨R, hR⟩ := h2.isCompact.isBounded.subset_ball (0 : Space)
  have h : Matter ρ := ⟨h1.continuous.measurable, h3, ⟨m, fun x => (le_abs_self _).trans (hm x)⟩, ⟨R, fun x hx => by
    by_contra h0
    have := mem_ball_zero_iff.1 (hR (subset_tsupport _ h0)); linarith⟩⟩
  obtain ⟨p, p1, p2, p3, -⟩ := FEX4.roundSmooth (law G a0 hG ha) ρ h1 h2 h3 h4
  obtain ⟨g, -, -, g3, -, -, -, -, -, -, g10⟩ := restated G a0 hG ha ρ h
  obtain rfl := g3 p p3 ((alone_iff G a0 hG ha h.body p3).2 p2)
  refine ⟨fun x => ‖p x‖, fun x => norm_nonneg _, FEX2.round_law G a0 hG ha p1, ?_⟩
  rw [← g10]
  congr 1; funext x
  obtain ⟨k, k0, hk⟩ := p1.along x
  change ρ x * (‖p x‖ * ‖x‖) = _
  rw [hk, norm_smul, Real.norm_of_nonneg k0, real_inner_smul_left, real_inner_self_eq_norm_sq]; ring

/-! ## 4. False statements, shown false -/

/-- FALSE: altered statement 2, no self-force without "isolated". An egg of matter in a steady pull a0 from far away is pulled with its mass times a0. -/
theorem altered2_false (K : SOB1.Coef) : ¬ ∀ (f : Space → ℝ) (g : Space → Space), Body f → (∀ x, 0 ≤ f x) → ((∃ u, Potential u g) ∧ Solves K f g) → Continuous g →
    (∫ x, f x • g x) = 0 := Pushed.selfForce_needs_isolated K (edges_all K) (stress K)

/-- FALSE: altered statement 4 exactly as it stands, |x|^3 in place of |x|^2 in the far flux -/
theorem altered4_false (K : SOB1.Coef) : ¬ ∀ (f : Space → ℝ) (g : Space → Space), Body f → (∀ x, 0 ≤ f x) → Isolated K f g → Continuous g →
    Tendsto (fun x : Space => ‖x‖ ^ 3 • K.Df (g x) - ((∫ y, f y) / (4 * Real.pi)) • (‖x‖⁻¹ • x)) (cocompact Space) (𝓝 0) := by
  intro h
  have hm := sharp_matter (σ := 1) 1 zero_le_one
  have hM : 0 < ∫ x, sharp 1 1 x := by rw [sharp_mass 1 one_pos]; have := Real.pi_pos; positivity
  obtain ⟨g, g1, g2, -⟩ := oneFieldEveryBody_all K _ hm.body hm.nonneg
  have a := h _ g hm.body hm.nonneg g1 g2
  have b := fluxFar_all K _ g hm.body hm.nonneg g1 g2
  set c := (∫ x, sharp 1 1 x) / (4 * Real.pi)
  have hc : 0 < c := by have := Real.pi_pos; positivity
  have a1 := (tendsto_zero_iff_norm_tendsto_zero.1 a).eventually_lt_const hc
  have b1 := (tendsto_zero_iff_norm_tendsto_zero.1 b).eventually_lt_const (half_pos hc)
  obtain ⟨x, hx, ha, hb⟩ := ((tendsto_norm_cocompact_atTop (E := Space)).eventually_ge_atTop 4 |>.and (a1.and b1)).exists
  have hx0 : 0 < ‖x‖ := by linarith
  have hn : ‖c • (‖x‖⁻¹ • x)‖ = c := by rw [norm_smul, norm_smul, norm_inv, norm_norm, inv_mul_cancel₀ hx0.ne', mul_one, Real.norm_of_nonneg hc.le]
  have a2 := norm_le_norm_add_norm_sub' (‖x‖ ^ 3 • K.Df (g x)) (c • (‖x‖⁻¹ • x))
  have b2 := norm_le_norm_add_norm_sub (‖x‖ ^ 2 • K.Df (g x)) (c • (‖x‖⁻¹ • x))
  rw [hn, norm_smul, Real.norm_of_nonneg (by positivity)] at a2 b2
  have : ‖x‖ ^ 3 * ‖K.Df (g x)‖ = ‖x‖ * (‖x‖ ^ 2 * ‖K.Df (g x)‖) := by ring
  nlinarith
end FEX6.Rev

#print axioms FEX6.Rev.restated
#print axioms FEX6.Rev.restated_edges
#print axioms FEX6.Rev.field_not_zero
#print axioms FEX6.Rev.floor_not_reached
#print axioms FEX6.Rev.sharp_speed
#print axioms FEX6.Rev.speed_scales
#print axioms FEX6.Rev.round_virial
#print axioms FEX6.Rev.altered2_false
#print axioms FEX6.Rev.altered4_false
