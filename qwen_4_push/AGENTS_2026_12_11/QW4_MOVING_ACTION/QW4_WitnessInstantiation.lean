import QW4_Witness
import Moving

/-!
# QW4 witness instantiation of Astra63.Moving.actionToInfall

Lane QW4_MOVING_ACTION (qwen_4_push wave 2026-12-11), Task 2. Information only; adopts
nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled.

Astra's fixed-time slice theorem `Astra63.Moving.actionToInfall` (astra_63_push/Moving.lean)
is NOT reproved here. This file instantiates EVERY hypothesis of that theorem from the exact
rational witness of qwen_4_push/instructions_from_astra/02_EXPLICIT_WITNESS.md, as verified
premise by premise in QW4_Witness.lean, and reads off the conclusion:
99/100 <= fV. The W premise class is instantiated by Wcan, the integral of w, whose
derivative on |y| < 1 is certified in QW4_Witness.lean (Wcan_hasDeriv).

qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never
pooled; adopts nothing; changes no gate word.
-/

noncomputable section
namespace QW4Witness

open Set MeasureTheory

theorem H_zero (s : ℝ) : Astra63.Moving.H bV (SW_ s) (hW_ s) = 0 := by
  show bV ^ 2 * SW_ s + hW_ s = 0
  exact H_vanishes s

theorem Pdir_zero (s : ℝ) : Astra63.Moving.P xV (DW_ s) (pW_ s) = 0 := by
  show DW_ s + xV ^ 2 * (pV / (1 - |pV|)) = 0
  exact Pdir_vanishes s

/-- The H residual stays zero when its third argument is shifted along itself. -/
theorem H_shift (e s : ℝ) :
    Astra63.Moving.H bV (SW_ s) (hW_ s + e * Astra63.Moving.H bV (SW_ s) (hW_ s)) = 0 := by
  unfold Astra63.Moving.H
  linear_combination (1 + e) * H_vanishes s

/-- The path at the witness is independent of the variation parameter e. -/
theorem path_eq_zero (e s : ℝ) :
    Astra63.Moving.path Wcan bV xV SW_ DW_ hW_ pW_ e s
      = Astra63.Moving.path Wcan bV xV SW_ DW_ hW_ pW_ 0 s := by
  unfold Astra63.Moving.path Astra63.Moving.L
  rw [H_zero s, Pdir_zero s]
  simp [pW_]

/-- The rate at the witness is identically zero. -/
theorem rate_zero (e s : ℝ) : Astra63.Moving.rate bV xV SW_ DW_ hW_ pW_ e s = 0 := by
  unfold Astra63.Moving.rate
  simp only [H_zero s, Pdir_zero s, mul_zero, add_zero]

/-- S = A + U^2/2 + Phi as functions (the hS premise shape). -/
theorem S_decomp : SW_ = fun s => AW_ s + UW_ s ^ 2 / 2 + PhiW_ s := by
  funext s
  simp only [SW_, AW_, UW_, PhiW_]
  ring

/-- The explicit form of the path at e = 0 (all residual terms cancelled). -/
theorem path_zero_form (s : ℝ) :
    Astra63.Moving.path Wcan bV xV SW_ DW_ hW_ pW_ 0 s
      = (1 - s) ^ 2 * (bV ^ 2 * hW_ s * SW_ s + hW_ s ^ 2 / 2
        + bV ^ 2 * xV ^ 2 * (pV * DW_ s + xV ^ 2 * Wcan pV)) := by
  simp only [Astra63.Moving.path, Astra63.Moving.L, Astra63.Moving.H, Astra63.Moving.P,
    pW_, mul_zero, add_zero]
  ring

/-- Continuity of the path in s, uniformly in e. -/
theorem path_continuous (e : ℝ) (he : e ∈ Icc (-δV) δV) :
    ContinuousOn (Astra63.Moving.path Wcan bV xV SW_ DW_ hW_ pW_ e)
      (Icc 0 (1 / 25)) := by
  have h : Astra63.Moving.path Wcan bV xV SW_ DW_ hW_ pW_ e
      = Astra63.Moving.path Wcan bV xV SW_ DW_ hW_ pW_ 0 := by
    funext s
    exact path_eq_zero e s
  rw [h]
  have hform : Astra63.Moving.path Wcan bV xV SW_ DW_ hW_ pW_ 0
      = fun s : ℝ => (1 - s) ^ 2 * (bV ^ 2 * hW_ s * SW_ s + hW_ s ^ 2 / 2
        + bV ^ 2 * xV ^ 2 * (pV * DW_ s + xV ^ 2 * Wcan pV)) := by
    funext s
    exact path_zero_form s
  rw [hform]
  have hc : Continuous fun s : ℝ =>
      (1 - s) ^ 2 * (bV ^ 2 * hW_ s * SW_ s + hW_ s ^ 2 / 2
        + bV ^ 2 * xV ^ 2 * (pV * DW_ s + xV ^ 2 * Wcan pV)) := by
    unfold hW_ SW_ DW_
    fun_prop
  exact hc.continuousOn

/-- Continuity of the rate in (e, s). -/
theorem rate_continuous :
    ContinuousOn (fun a : ℝ × ℝ => Astra63.Moving.rate bV xV SW_ DW_ hW_ pW_ a.1 a.2)
      (Icc (-δV) δV ×ˢ Icc 0 (1 / 25)) := by
  have h : (fun a : ℝ × ℝ => Astra63.Moving.rate bV xV SW_ DW_ hW_ pW_ a.1 a.2)
      = fun _ => 0 := by
    funext a
    exact rate_zero a.1 a.2
  rw [h]
  exact continuousOn_const

/-- The subcap premise holds because the P-direction vanishes. -/
theorem cap_ok (e : ℝ) (he : e ∈ Icc (-δV) δV) (s : ℝ) (hs : s ∈ Icc 0 (1 / 25)) :
    |pW_ s + e * Astra63.Moving.P xV (DW_ s) (pW_ s)| < 1 := by
  rw [Pdir_zero, mul_zero, add_zero]
  exact p_subcap

/-- The integral is constant in e, so its derivative at 0 is 0. -/
theorem integral_const :
    HasDerivAt (fun t => ∫ s in Icc 0 (1 / 25),
      Astra63.Moving.path Wcan bV xV SW_ DW_ hW_ pW_ t s) 0 0 := by
  have h : (fun t => ∫ s in Icc 0 (1 / 25),
      Astra63.Moving.path Wcan bV xV SW_ DW_ hW_ pW_ t s)
      = fun _ => ∫ s in Icc 0 (1 / 25),
        Astra63.Moving.path Wcan bV xV SW_ DW_ hW_ pW_ 0 s := by
    funext t
    congr 1
    funext s
    exact path_eq_zero t s
  rw [h]
  exact hasDerivAt_const _ _

/-- Every hypothesis of Astra63.Moving.actionToInfall instantiated from the exact rational
witness; the conclusion is 99/100 <= fV. -/
theorem witness_actionToInfall : (99 : ℝ) / 100 ≤ fV :=
  Astra63.Moving.actionToInfall (W := Wcan) (b := bV) (x := xV) (δ := δV)
    (T := TV) (q := qV) (f := fV) (At := AtV) (Ur := UrV)
    (A := AW_) (U := UW_) (Φ := PhiW_) (S := SW_) (D := DW_) (h := hW_)
    (p := pW_) (z := zW_) (v := vW_) (a := aW_) (Q := QW_)
    numeric_bounds.1 numeric_bounds.2.1 numeric_bounds.2.2.1 numeric_bounds.2.2.2
    gap_small Q_zero Q_above_q (fun s _ => z_hasDeriv s) (fun s _ => v_hasDeriv s)
    hmass_bound (fun s hs => h_nonneg s hs) (fun s _ => hC_coupling s)
    (fun s _ => hP_coupling s) S_decomp (fun s _ => S_hasDeriv s) A_hasDeriv_at_zero
    U_hasDeriv_at_zero Phi_hasDeriv_at_zero hf_relation (by norm_num [δV])
    (fun y hy => Wcan_hasDeriv hy) path_continuous rate_continuous cap_ok integral_const

end QW4Witness

/-!
qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never
pooled; adopts nothing; changes no gate word.
-/
