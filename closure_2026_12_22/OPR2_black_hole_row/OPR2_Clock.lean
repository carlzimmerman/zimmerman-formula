import OPR2_Main
import Mathlib.MeasureTheory.Integral.IntervalIntegral.FundThmCalculus

/-!
# OPR2_Clock: outside the capstone. The clock on Painleve time is a choice, not a consequence
On the same hole, for every E >= 1, a clock E T + h(r) of unit rate, smooth through the horizon, is stationary too.
Information only; adopts nothing; moves no gate word.
-/

noncomputable section
namespace OPR2
open BHS1.A5 BHS1.A6 HIL1 FEQ1
open scoped ContDiff

variable {M Lam E : ℝ}

/-- the slope h'(r) of the clock. -/
def slope (M Lam E r : ℝ) : ℝ :=
  (E ^ 2 - 1) / (E * Real.sqrt (wS M Lam r) + Real.sqrt (E ^ 2 - 1 + wS M Lam r))

lemma wS_pos' (hM : 0 < M) (hL : 0 ≤ Lam) {r : ℝ} (hr : 0 < r) : 0 < wS M Lam r := by unfold wS; positivity

lemma UW_eq (hM : 0 < M) (hL : 0 ≤ Lam) : BHW1.UW M Lam = Set.Ioi 0 := by
  ext r
  show (0 < r ∧ fS M Lam r < 1) ↔ 0 < r
  rw [fS_eq]
  exact ⟨fun h => h.1, fun h => ⟨h, by linarith [wS_pos' hM hL h]⟩⟩

lemma slope_smooth (hM : 0 < M) (hL : 0 ≤ Lam) (hE : 1 ≤ E) : ContDiffOn ℝ ∞ (slope M Lam E) (Set.Ioi 0) := by
  intro r hr
  refine ContDiffAt.contDiffWithinAt ?_
  have hr0 : r ≠ 0 := ne_of_gt hr
  have hw := wS_pos' hM hL hr
  have hE2 : 0 ≤ E ^ 2 - 1 := by nlinarith
  have hwc : ContDiffAt ℝ ∞ (wS M Lam) r := by unfold wS; fun_prop (disch := assumption)
  have h1 : 0 < Real.sqrt (wS M Lam r) := Real.sqrt_pos.mpr hw
  have h2 : 0 < Real.sqrt (E ^ 2 - 1 + wS M Lam r) := Real.sqrt_pos.mpr (by linarith)
  unfold slope
  refine contDiffAt_const.div ((contDiffAt_const.mul (hwc.sqrt hw.ne')).add
    ((contDiffAt_const.add hwc).sqrt (by linarith))) ?_
  have : 0 < E := by linarith
  positivity

/-- the slope solves the unit-rate equation -E^2 + 2 E v p + (1 - v^2) p^2 = -1. -/
lemma slope_eq (hM : 0 < M) (hL : 0 ≤ Lam) (hE : 1 ≤ E) {r : ℝ} (hr : 0 < r) :
    -E ^ 2 + 2 * E * Real.sqrt (wS M Lam r) * slope M Lam E r +
      (1 - Real.sqrt (wS M Lam r) ^ 2) * slope M Lam E r ^ 2 = -1 := by
  have hw := wS_pos' hM hL hr
  have hE2 : 0 ≤ E ^ 2 - 1 := by nlinarith
  have h1 : 0 < Real.sqrt (wS M Lam r) := Real.sqrt_pos.mpr hw
  have h2 : 0 < Real.sqrt (E ^ 2 - 1 + wS M Lam r) := Real.sqrt_pos.mpr (by linarith)
  have q1 : Real.sqrt (wS M Lam r) ^ 2 = wS M Lam r := Real.sq_sqrt hw.le
  have q2 : Real.sqrt (E ^ 2 - 1 + wS M Lam r) ^ 2 = E ^ 2 - 1 + wS M Lam r := Real.sq_sqrt (by linarith)
  have hq : Real.sqrt (E ^ 2 - 1 + wS M Lam r) ^ 2 = E ^ 2 - 1 + Real.sqrt (wS M Lam r) ^ 2 := by rw [q2, q1]
  unfold slope
  set V := Real.sqrt (wS M Lam r)
  set Y := Real.sqrt (E ^ 2 - 1 + wS M Lam r)
  have hE0 : 0 < E := by linarith
  have hD : E * V + Y ≠ 0 := by positivity
  field_simp
  linear_combination (-(E ^ 2 - 1)) * hq

/-- the clock's radial part. -/
def hC (M Lam E r : ℝ) : ℝ := ∫ t in (1:ℝ)..r, slope M Lam E t

lemma hC_deriv (hM : 0 < M) (hL : 0 ≤ Lam) (hE : 1 ≤ E) {r : ℝ} (hr : 0 < r) :
    HasDerivAt (hC M Lam E) (slope M Lam E r) r := by
  have hc := (slope_smooth hM hL hE).continuousOn
  have hsub : Set.uIcc 1 r ⊆ Set.Ioi (0:ℝ) := fun t ht =>
    lt_of_lt_of_le (lt_min one_pos hr) (Set.mem_uIcc.mp ht |>.elim (fun h => (min_le_left _ _).trans h.1)
      (fun h => (min_le_right _ _).trans h.1))
  exact intervalIntegral.integral_hasDerivAt_right ((hc.mono hsub).intervalIntegrable)
    (hc.stronglyMeasurableAtFilter isOpen_Ioi r hr) (hc.continuousAt (isOpen_Ioi.mem_nhds hr))

lemma hC_smooth (hM : 0 < M) (hL : 0 ≤ Lam) (hE : 1 ≤ E) : ContDiffOn ℝ ∞ (hC M Lam E) (Set.Ioi 0) := by
  rw [contDiffOn_infty_iff_deriv_of_isOpen isOpen_Ioi]
  exact ⟨fun r hr => (hC_deriv hM hL hE hr).differentiableAt.differentiableWithinAt,
    (slope_smooth hM hL hE).congr fun r hr => (hC_deriv hM hL hE hr).deriv⟩

/-- the clock E T + h(r). -/
def tauE (M Lam E : ℝ) (x : X) : ℝ := E * x 0 + hC M Lam E (x 1)

lemma pd_tauE (hM : 0 < M) (hL : 0 ≤ Lam) (hE : 1 ≤ E) {x : X} (hx : 0 < x 1) (a : Fin 4) :
    pd a (tauE M Lam E) x = ![E, slope M Lam E (x 1), 0, 0] a := by
  refine pd_of_hasDerivAt ?_
  unfold tauE
  have hd := hC_deriv hM hL hE hx
  fin_cases a
  · simpa using ((hasDerivAt_id (x 0)).const_mul E).add_const (hC M Lam E (x 1))
  · simpa using hd.const_add (E * x 0)
  · simpa using hasDerivAt_const (x 2) (E * x 0 + hC M Lam E (x 1))
  · simpa using hasDerivAt_const (x 3) (E * x 0 + hC M Lam E (x 1))

theorem clock_not_forced : ClockNotForced := by
  intro M Lam mu gam K E hM hL hE W F dF0 hWF
  have hn : ∀ x ∈ D6 (BHW1.UW M Lam),
      ∑ a, ∑ b, giS 1 M Lam a b x * pd a (tauE M Lam E) x * pd b (tauE M Lam E) x = -1 := by
    intro x hx
    have hr := hx.1.1
    simp only [pd_tauE hM hL hE hr]
    rw [← slope_eq hM hL hE hr]
    simp [Fin.sum_univ_four, giS, gi, gicf, vS, Matrix.cons_val]
    ring
  have hbg : MBg (D6 (BHW1.UW M Lam)) (giS 1 M Lam) (tauE M Lam E) lam0 := by
    refine ⟨sds_background_on BHW1.isOpen_UW BHW1.UW_pos (fun _ hr => BHW1.UW_w hr), ?_, contDiffOn_const,
      fun x hx => by rw [hn x hx]; norm_num⟩
    refine (contDiff_const.mul (contDiff_apply ℝ ℝ (0 : Fin 4))).contDiffOn.add ?_
    exact (hC_smooth hM hL hE).comp (contDiff_apply ℝ ℝ (1 : Fin 4)).contDiffOn fun x hx => hx.1.1
  refine ⟨hC M Lam E, hbg, unit_clock_stationary hWF hbg hn fun x hx m n => ?_⟩
  rw [EinG_sds_on BHW1.isOpen_UW BHW1.UW_pos hx, BHW1.sdsW_einstein (by norm_num) (D6_sub hx)]

end OPR2
end
