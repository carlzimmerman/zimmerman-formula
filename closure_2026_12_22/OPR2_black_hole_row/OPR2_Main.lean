import OPR2_Cart
import OPR2_Orbits

/-!
# OPR2_Main: the capstone, and the two altered twins proved false
Information only; adopts nothing; moves no gate word. The row's word is for the spine's owner lane.
-/

noncomputable section
namespace OPR2
open BHS1.A5 BHS1.A6 HIL1 FEQ1
open scoped ContDiff

/-- **the row's content in one theorem**, no cited premise. -/
theorem row_S18 : RowS18 :=
  ⟨cartesian_hole, chart_is_all_but_centre, hole_stationary, flow_forced, law_qualifies, no_universal_horizon,
    photon_sphere, shadow, class_not_empty⟩

/-- the capstone's key clause used on the theory's own W and raw F: nothing is vacuous. -/
theorem hole_stationary_law (s M Lam mu gam K a0 : ℝ) (hs : s ^ 2 = 1) (ha : 0 < a0) (hK : K ≠ 0) :
    Stationary Lam mu gam K (lawW a0 K) rawF (cU M Lam) (cG s M Lam) Tc :=
  (hole_stationary s M Lam mu gam K hs _ _ 0 (law_qualifies a0 K ha hK).1).2

/-! ## the altered twins are false -/

/-- a point of the axis on the horizon of the hole M = 1, Lam = 0. -/
def pH : X := ![0, 0, 0, 2]

lemma pH_mem : pH ∈ cU 1 0 := class_not_empty.2.1

lemma rad_pH : rad pH = 2 := by unfold rad pH; simp [Matrix.cons_val]

lemma zero_WF : WF (fun _ => 0) (fun _ => 0) 0 :=
  ⟨rfl, hasDerivAt_const _ _, Filter.Eventually.of_forall fun _ => continuousAt_const, rfl, hasDerivAt_const _ _,
    Filter.Eventually.of_forall fun _ => continuousAt_const⟩

theorem twin_wrong_lambda_false : ¬ TwinWrongLambda := by
  intro h
  have h' := h 1 1 0 1 1 0 1 (by norm_num) (by norm_num) le_rfl (by norm_num) (by norm_num) _ _ 0 zero_WF
  have hE := (unit_clock_iff (by norm_num) zero_WF (cart_mbg 1 1 0) (fun x _ => cart_norm x)).mp h' pH pH_mem 1 1
  have h0 := cart_einstein (s := 1) (by norm_num) pH_mem 1 1
  have hl : low (cG 1 1 0) 1 1 pH = 1 := by rw [cG_eq, low_nG]; simp [nL]
  unfold EinG at hE h0
  rw [hl] at hE h0
  linarith

theorem twin_double_clock_false : ¬ TwinDoubleClock := by
  intro h
  have h' := h 1 1 0 1 0 1 (by norm_num) (by norm_num) le_rfl (by norm_num) (by norm_num) _ _ 0 zero_WF
  have hquad : ∀ x, -∑ a, ∑ b, cG 1 1 0 a b x * pd a (fun y : X => 2 * y 0) x * pd b (fun y : X => 2 * y 0) x = 4 := by
    intro x; simp [BHW1.pd_two, cG]; norm_num
  have hbg : MBg (cU 1 0) (cG 1 1 0) (fun x => 2 * x 0) lam0 :=
    ⟨cart_background, (contDiff_const.mul (contDiff_apply ℝ ℝ (0 : Fin 4))).contDiffOn, contDiffOn_const,
      fun x _ => by rw [hquad]; norm_num⟩
  have hE := ((local_field_equations 0 1 0 1 _ _ 0 zero_WF _ _ _ hbg).mp h' pH pH_mem).1 0 0
  have h0 := cart_einstein (s := 1) (by norm_num) pH_mem 0 0
  have hsq : HIL1.sq (cG 1 1 0) pH ≠ 0 := (Sg_pos (hbg.bg.det pH pH_mem)).ne'
  have hQ : (bj (cG 1 1 0) (fun x => 2 * x 0) lam0 pH).Q = 2 := by
    have e : -∑ a, ∑ b, (bj (cG 1 1 0) (fun x => 2 * x 0) lam0 pH).G a b *
        (bj (cG 1 1 0) (fun x => 2 * x 0) lam0 pH).T1 a * (bj (cG 1 1 0) (fun x => 2 * x 0) lam0 pH).T1 b = 4 :=
      hquad pH
    unfold Jet.Q Qf
    rw [e, show (4:ℝ) = 2 ^ 2 by norm_num, Real.sqrt_sq (by norm_num)]
  have hT1 : (bj (cG 1 1 0) (fun x => 2 * x 0) lam0 pH).T1 0 = 2 := by simp [bj, cj, BHW1.pd_two]
  have hg : gl (bj (cG 1 1 0) (fun x => 2 * x 0) lam0 pH).G 0 0 = 0 := by
    have e : low (cG 1 1 0) 0 0 pH = 0 := by
      rw [cG_eq, low_nG]
      have hv : vS 1 1 0 2 ^ 2 = 1 := by
        have hm : (2:ℝ) ∈ BHW1.UW 1 0 := by have := pH_mem; unfold cU at this; rwa [Set.mem_setOf_eq, rad_pH] at this
        rw [BHW1.I1W (by norm_num) hm]; unfold wS; norm_num
      simp only [nL, flow, rad_pH]
      simp [pH, Matrix.cons_val]
      rw [hv]; norm_num
    exact e
  unfold EG TmF Tm at hE
  rw [h0, hQ, hT1, hg] at hE
  rcases mul_eq_zero.mp hE with h1 | h1
  · exact hsq h1
  · norm_num at h1

end OPR2
end
