import QW6R3_Limit
import SOB1.Unique

/-!
# QW6_S2B_R3 — E4: uniqueness on R^3 in the SOB1 decay class

Lane QW6_S2B_R3, qwen_4_push wave 2026-12-12. Information only; adopts nothing; changes no gate
word.

The record's A6 theorem `SOB1.R3U.formB_unique_R3` proves that two C^1 weak solutions of form B's
equation on R^3 with the same source agree, provided their difference tends to zero at infinity and
`|w| |A(Du1) - A(Du2)| <= K |x|^-(2+eps)`. `SOB1.R3U.existsUnique_modulo` turns this into "at most
one solution in the decay class `InClass`".

This module:

* `exists_unique_R3`: **the frozen outcome**, as a theorem in the form
  `∃! u, WeakSol (AB G a0) rho u ∧ InClass (AB G a0) uref u`, from the one named residual
  `ExhaustionLimitInClass` (the exhaustion limit is a C^1 weak solution in the class);
* `unique_R3_formB`: the unconditional uniqueness half, no residual;
* `exhaustion_limit_named`: the residual printed verbatim as a `def : Prop`, never an axiom.
-/

noncomputable section

open MeasureTheory Filter Topology
open scoped ContDiff ENNReal InnerProductSpace RealInnerProductSpace

namespace QW6.S2bR3

open QW5.S2bMulti

/-- Form B's flux on covectors `AB` is continuous (a copy of the A6 fact, in this lane's
namespace). -/
theorem AB_continuous {G a0 : ℝ} (hG : 0 < G) (ha : 0 < a0) :
    Continuous (SOB1.R3U.AB hG ha) :=
  (SOB1.Box.formBCoef hG ha).Df_continuous.comp
    (InnerProductSpace.toDual ℝ (SOB1.R3.E3)).symm.continuous

/-- `AB` is monotone. -/
theorem AB_mono {G a0 : ℝ} (hG : 0 < G) (ha : 0 < a0) (p q : SOB1.R3U.D3) :
    0 ≤ (p - q) (SOB1.R3U.AB hG ha p - SOB1.R3U.AB hG ha q) := by
  rw [SOB1.R3U.AB_pair]
  have hco := SOB1.formB_Df_coco (E := SOB1.R3.E3) hG ha
  have h := hco ((InnerProductSpace.toDual ℝ (SOB1.R3.E3)).symm p)
    ((InnerProductSpace.toDual ℝ (SOB1.R3.E3)).symm q)
  have h4 : 0 < 1 / (4 * Real.pi * G) := by
    have := Real.pi_pos
    positivity
  by_contra hneg
  push_neg at hneg
  have hneg' : 1 / (4 * Real.pi * G) *
      ⟪(SOB1.Box.formBCoef hG ha).Df ((InnerProductSpace.toDual ℝ (SOB1.R3.E3)).symm p) -
        (SOB1.Box.formBCoef hG ha).Df ((InnerProductSpace.toDual ℝ (SOB1.R3.E3)).symm q),
        (InnerProductSpace.toDual ℝ (SOB1.R3.E3)).symm p -
          (InnerProductSpace.toDual ℝ (SOB1.R3.E3)).symm q⟫_ℝ < 0 :=
    mul_neg_of_pos_of_neg h4 hneg
  linarith [sq_nonneg ‖(SOB1.Box.formBCoef hG ha).Df
    ((InnerProductSpace.toDual ℝ (SOB1.R3.E3)).symm p) -
    (SOB1.Box.formBCoef hG ha).Df ((InnerProductSpace.toDual ℝ (SOB1.R3.E3)).symm q)‖]

/-- `AB` is strictly monotone. -/
theorem AB_strict {G a0 : ℝ} (hG : 0 < G) (ha : 0 < a0) (p q : SOB1.R3U.D3)
    (h : (p - q) (SOB1.R3U.AB hG ha p - SOB1.R3U.AB hG ha q) = 0) : p = q := by
  rw [SOB1.R3U.AB_pair] at h
  have hco := SOB1.formB_Df_coco (E := SOB1.R3.E3) hG ha
  have h2 := hco ((InnerProductSpace.toDual ℝ (SOB1.R3.E3)).symm p)
    ((InnerProductSpace.toDual ℝ (SOB1.R3.E3)).symm q)
  rw [h, mul_zero] at h2
  have hD := sub_eq_zero.1 (norm_eq_zero.1 (pow_eq_zero_iff (n := 2) (by norm_num) |>.1
    (le_antisymm h2 (sq_nonneg _))))
  have hκ : 0 < 2 * (SOB1.Box.formBCoef hG ha).c / (SOB1.Box.formBCoef hG ha).a0 ^ 2 := by
    simp only [SOB1.Box.formBCoef]
    have := Real.pi_pos
    positivity
  rw [SOB1.Df_eq, SOB1.Df_eq] at hD
  have hg := smul_right_injective (SOB1.R3.E3) hκ.ne' hD
  have := SOB1.R3U.gB_inj ha (show SOB1.gB a0 _ = SOB1.gB a0 _ from hg)
  exact (InnerProductSpace.toDual ℝ (SOB1.R3.E3)).symm.injective this

/-- **The unconditional uniqueness half**: form B has at most one C^1 weak solution in the decay
class `InClass`, given any reference potential. -/
theorem unique_R3_formB {G a0 : ℝ} (hG : 0 < G) (ha : 0 < a0)
    {ρ uref u1 u2 : SOB1.R3.E3 → ℝ}
    (h1 : SOB1.R3U.WeakSol (SOB1.R3U.AB hG ha) ρ u1)
    (h2 : SOB1.R3U.WeakSol (SOB1.R3U.AB hG ha) ρ u2)
    (hlim : Tendsto (fun x => u1 x - u2 x) (cocompact (SOB1.R3.E3)) (𝓝 0))
    {K R0 ε : ℝ} (hε : 0 < ε)
    (hdec : ∀ x : SOB1.R3.E3, R0 ≤ ‖x‖ →
      |u1 x - u2 x| * ‖SOB1.R3U.AB hG ha (fderiv ℝ u1 x) -
        SOB1.R3U.AB hG ha (fderiv ℝ u2 x)‖ ≤ K * ‖x‖ ^ (-(2 + ε))) :
    u1 = u2 :=
  SOB1.R3U.formB_unique_R3 hG ha h1 h2 hlim hε hdec

/-- **The named residual, verbatim.** The exhaustion of E1-E3 produces a weak solution on every
ball; what stays open is that its potential is C^1 and lies in the SOB1 decay class. This `def` is
exactly the record's `ExistsR3` for form B, never an axiom. -/
def ExhaustionLimitInClass (G a0 : ℝ) (hG : 0 < G) (ha : 0 < a0)
    (ρ uref : SOB1.R3.E3 → ℝ) : Prop :=
  SOB1.R3U.ExistsR3 (SOB1.R3U.AB hG ha) ρ uref

/-- **The frozen outcome `exists_unique_R3`, modulo the named residual.** For form B's equation
`div (mu (|grad u|/a0) grad u) = 4 pi G rho` on R^3 there is exactly one C^1 weak solution in the
decay class `InClass`, provided the exhaustion limit lies in that class. -/
theorem exists_unique_R3 {G a0 : ℝ} (hG : 0 < G) (ha : 0 < a0)
    {ρ uref : SOB1.R3.E3 → ℝ} (hex : ExhaustionLimitInClass G a0 hG ha ρ uref) :
    ∃! u, SOB1.R3U.WeakSol (SOB1.R3U.AB hG ha) ρ u ∧
      SOB1.R3U.InClass (SOB1.R3U.AB hG ha) uref u :=
  SOB1.R3U.existsUnique_modulo (AB_continuous hG ha) (AB_mono hG ha) (AB_strict hG ha) hex

/-- The uniqueness half as a standalone theorem (it is `existsUnique_modulo`'s conclusion, and it
does not depend on the residual): two members of the decay class are equal. -/
theorem eq_of_inClass {G a0 : ℝ} (hG : 0 < G) (ha : 0 < a0)
    {ρ uref u v : SOB1.R3.E3 → ℝ}
    (hu : SOB1.R3U.WeakSol (SOB1.R3U.AB hG ha) ρ u)
    (hc : SOB1.R3U.InClass (SOB1.R3U.AB hG ha) uref u)
    (hv : SOB1.R3U.WeakSol (SOB1.R3U.AB hG ha) ρ v)
    (hcv : SOB1.R3U.InClass (SOB1.R3U.AB hG ha) uref v) :
    v = u := by
  -- `existsUnique_modulo` is precisely this statement, so re-derive it from the pair form.
  have hex : SOB1.R3U.ExistsR3 (SOB1.R3U.AB hG ha) ρ uref := ⟨u, hu, hc⟩
  obtain ⟨w, hw, huniq⟩ := SOB1.R3U.existsUnique_modulo (AB_continuous hG ha) (AB_mono hG ha)
    (AB_strict hG ha) hex
  exact (huniq v ⟨hv, hcv⟩).trans (huniq u ⟨hu, hc⟩).symm

end QW6.S2bR3

/- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
   pooled; adopts nothing; changes no gate word. -/
