import LES1_Statement
import LCC1_Tools
/-! LES1: one place. From the edge of the law up the push is stiffer than the charge's own pull (L1). -/
open MeasureTheory Set
open scoped ContDiff RealInnerProductSpace
namespace LES1
open LCC1 LCC1.Par
variable (c : Par)

lemma den_pos (h1 : c.D0 < 1) : 0 < 1 - c.D0 + c.eps := by have := c.he; linarith
lemma stiff_pos (h1 : c.D0 < 1) : 0 < stiff c := one_div_pos.2 (den_pos c h1)
lemma four_pi : 0 < 4 * Real.pi * c.G := by have := c.hG; positivity

/-- the law's share grows at most with 1 - D0 once the push is at the edge -/
lemma share_step {d a b : ℝ} (d1 : d < 1) (d0 : 0 < d) (ha : d / (1 - d) ≤ a) (h : a ≤ b) : b / (1 + b) - a / (1 + a) ≤ (1 - d) * (b - a) := by
  have q : 0 < 1 - d := by linarith
  have a0 : 0 < a := (div_pos d0 q).trans_le ha
  have b0 : 0 < b := a0.trans_le h
  have ha' : d ≤ a * (1 - d) := (div_le_iff₀ q).1 ha
  have hb : 1 ≤ (1 - d) * (1 + b) := by nlinarith
  have e : b / (1 + b) - a / (1 + a) = (b - a) / ((1 + b) * (1 + a)) := by field_simp; ring
  rw [e, div_le_iff₀ (by positivity)]
  have : (b - a) * 1 ≤ (b - a) * ((1 - d) * (1 + b) * (1 + a)) := by
    apply mul_le_mul_of_nonneg_left _ (by linarith)
    nlinarith
  linarith

lemma share_edge {d : ℝ} (d1 : d < 1) : d / (1 - d) / (1 + d / (1 - d)) = d := by
  have q : 1 - d ≠ 0 := by intro h; linarith
  field_simp; ring

/-- at or above the edge the flux is the law's -/
lemma flux_above (h1 : c.D0 < 1) {F : ℝ} (hF : c.D0 / (1 - c.D0) ≤ F) : flux c.D0 c.eps F = F / (1 + F) + c.eps * F := by
  have q : 0 < 1 - c.D0 := by linarith
  have F0 : 0 < F := (div_pos c.h0 q).trans_le hF
  have : c.D0 ≤ F / (1 + F) := by rw [le_div_iff₀ (by linarith)]; have := (div_le_iff₀ q).1 hF; nlinarith
  rw [flux, max_eq_right this]

/-- a larger flux than one at or above the edge: E - m D is larger -/
lemma unit_high (h1 : c.D0 < 1) {D D' E F : ℝ} (hE : Push c.D0 c.eps D E) (hF : Push c.D0 c.eps D' F) (hF0 : c.D0 / (1 - c.D0) ≤ F) (hD : D' ≤ D) :
    F - stiff c * D' ≤ E - stiff c * D := by
  have q : 0 < 1 - c.D0 := by linarith
  have F0 : 0 < F := (div_pos c.h0 q).trans_le hF0
  have m := (push_step c.he hF hE hD).1
  have s := share_step h1 c.h0 hF0 m
  have eD := hE.2.2 (F0.trans_le m)
  have eD' := hF.2.2 F0
  rw [flux_above c h1 (hF0.trans m)] at eD
  rw [flux_above c h1 hF0] at eD'
  have key : D - D' ≤ (1 - c.D0 + c.eps) * (E - F) := by rw [eD, eD']; linarith
  have : stiff c * (D - D') ≤ E - F := by rw [stiff, one_div, inv_mul_le_iff₀ (den_pos c h1)]; exact key
  linarith

/-- a smaller flux, down to none: E - m D is smaller, also where the push is below the edge or off -/
lemma unit_low (h1 : c.D0 < 1) {D D' E F : ℝ} (hE : Push c.D0 c.eps D E) (hF : Push c.D0 c.eps D' F) (hF0 : c.D0 / (1 - c.D0) ≤ F) (hD : D ≤ D') (hD0 : 0 ≤ D) :
    E - stiff c * D ≤ F - stiff c * D' := by
  have q : 0 < 1 - c.D0 := by linarith
  have e0 := div_pos c.h0 q
  have F0 : 0 < F := e0.trans_le hF0
  have m := (push_step c.he hE hF hD).1
  have eD' := hF.2.2 F0
  rw [flux_above c h1 hF0] at eD'
  have key : D' - D ≤ (1 - c.D0 + c.eps) * (F - E) := by
    rcases hE.1.eq_or_lt with z | z
    · rw [← z, eD']
      have : F / (1 + F) ≤ (1 - c.D0) * F := by
        rw [div_le_iff₀ (by linarith)]; have := (div_le_iff₀ q).1 hF0; nlinarith
      linarith
    · have eD := hE.2.2 z
      rcases le_total (c.D0 / (1 - c.D0)) E with u | u
      · rw [flux_above c h1 u] at eD; rw [eD, eD']; have := share_step h1 c.h0 u m; linarith
      · have a := share_step h1 c.h0 le_rfl hF0
        rw [share_edge h1] at a
        have b : c.D0 + c.eps * E ≤ D := by rw [eD, flux]; linarith [le_max_left c.D0 (E / (1 + E))]
        have : (1 - c.D0) * (F - c.D0 / (1 - c.D0)) ≤ (1 - c.D0) * (F - E) := mul_le_mul_of_nonneg_left (by linarith) q.le
        rw [eD']; linarith
  have : stiff c * (D' - D) ≤ F - E := by rw [stiff, one_div, inv_mul_le_iff₀ (den_pos c h1)]; exact key
  linarith

/-- the stiffness of L1 in the units of the slope -/
noncomputable def kap : ℝ := 4 * Real.pi * c.G * stiff c

lemma slope_unit (s : ℝ) : c.slope s - kap c * s = c.a0 * (c.slope s / c.a0 - stiff c * (c.k * s)) := by
  have := c.ha; unfold kap Par.k; field_simp

lemma edge_unit {p : ℝ} (h : c.edge ≤ c.slope p) : c.D0 / (1 - c.D0) ≤ c.slope p / c.a0 := by
  have := c.ha
  rw [le_div_iff₀ this]; unfold Par.edge at h; calc _ = c.a0 * c.D0 / (1 - c.D0) := by ring
    _ ≤ _ := h

lemma tilt_low (h1 : c.D0 < 1) {s p : ℝ} (hp : c.edge ≤ c.slope p) (h0 : 0 ≤ s) (h : s ≤ p) : c.slope s - kap c * s ≤ c.slope p - kap c * p := by
  rw [slope_unit, slope_unit]
  exact mul_le_mul_of_nonneg_left (unit_low c h1 (c.spec s) (c.spec p) (edge_unit c hp) (mul_le_mul_of_nonneg_left h c.k_pos.le) (mul_nonneg c.k_pos.le h0)) c.ha.le

lemma tilt_high (h1 : c.D0 < 1) {s p : ℝ} (hp : c.edge ≤ c.slope p) (h : p ≤ s) : c.slope p - kap c * p ≤ c.slope s - kap c * s := by
  rw [slope_unit, slope_unit]
  exact mul_le_mul_of_nonneg_left (unit_high c h1 (c.spec s) (c.spec p) (edge_unit c hp) (mul_le_mul_of_nonneg_left h c.k_pos.le)) c.ha.le

/-- the push's energy less m times that of the charge's own pull lies above its tangent, at every other size of the flux -/
lemma tangent (h1 : c.D0 < 1) {s p : ℝ} (hp : c.edge ≤ c.slope p) (hs : 0 ≤ s) (p0 : 0 ≤ p) :
    (c.slope p - kap c * p) * (s - p) ≤ c.W s - kap c * s ^ 2 / 2 - (c.W p - kap c * p ^ 2 / 2) := by
  set A := c.slope p - kap c * p with hA
  let f : ℝ → ℝ := fun x => c.W x - kap c * x ^ 2 / 2 - A * x
  have d : ∀ x, HasDerivAt f (c.slope x - kap c * x - A) x := fun x => by
    have := ((c.W_deriv x).sub (((hasDerivAt_pow 2 x).const_mul (kap c)).div_const 2)).sub ((hasDerivAt_id x).const_mul A)
    refine this.congr_deriv ?_; simp; ring
  have dc : Continuous f := continuous_iff_continuousAt.2 fun x => (d x).continuousAt
  have goal : f p ≤ f s := by
    rcases le_total s p with h | h
    · refine antitoneOn_of_deriv_nonpos (convex_Icc 0 p) dc.continuousOn (fun x _ => (d x).differentiableAt.differentiableWithinAt) (fun x hx => ?_) ⟨hs, h⟩ ⟨p0, le_rfl⟩ h
      rw [interior_Icc] at hx; rw [(d x).deriv]; have := tilt_low c h1 hp hx.1.le hx.2.le; linarith
    · refine monotoneOn_of_deriv_nonneg (convex_Ici p) dc.continuousOn (fun x _ => (d x).differentiableAt.differentiableWithinAt) (fun x hx => ?_) self_mem_Ici h h
      rw [interior_Ici] at hx; rw [(d x).deriv]; have := tilt_high c h1 hp hx.le; linarith
  simp only [f] at goal; linarith

/-- m times the charge's own pull is at most the push itself -/
lemma push_over (h1 : c.D0 < 1) {p : ℝ} (hp : c.edge ≤ c.slope p) (p0 : 0 ≤ p) : 0 ≤ c.slope p - kap c * p := by
  have := tilt_low c h1 hp le_rfl p0; rw [c.slope_zero] at this; linarith

theorem l1 : L1 := by
  intro c h1 P Q h
  rw [c.norm_w] at h
  have hP : P ≠ 0 := by
    rintro rfl; rw [norm_zero, c.slope_zero] at h
    have : 0 < c.edge := div_pos (mul_pos c.ha c.h0) (by linarith)
    linarith
  have hp := norm_pos_iff.2 hP
  have t := tangent c h1 h (norm_nonneg (P + Q)) hp.le
  have o := push_over c h1 h hp.le
  have w := c.inner_w P Q
  have n : ‖P + Q‖ ^ 2 = ‖P‖ ^ 2 + 2 * ⟪P, Q⟫ + ‖Q‖ ^ 2 := norm_add_sq_real P Q
  have b : ‖P‖ ^ 2 + ⟪P, Q⟫ ≤ ‖P‖ * ‖P + Q‖ := by
    have := real_inner_le_norm P (P + Q); rwa [inner_add_right, real_inner_self_eq_norm_sq] at this
  set p := ‖P‖
  set s := ‖P + Q‖
  set t' := ⟪P, Q⟫
  have w' : ⟪c.w P, Q⟫ = c.slope p * (t' / p) := by field_simp; linarith
  have b' : t' / p ≤ s - p := by rw [div_le_iff₀ hp]; nlinarith
  have k1 : kap c * p * (t' / p) = kap c * t' := by field_simp
  have := mul_le_mul_of_nonneg_left b' o
  unfold gap
  rw [w']
  have e : 2 * Real.pi * c.G * stiff c * ‖Q‖ ^ 2 = kap c * s ^ 2 / 2 - kap c * p ^ 2 / 2 - kap c * t' := by unfold kap; rw [n]; ring
  rw [e]; nlinarith

end LES1
