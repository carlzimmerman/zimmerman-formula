import QW4S18_Integrated

/-!
# Twin 1 (must FAIL to compile): A7's analytic `VarOK` class admitted as a contentful class

The claim: on the enlarged chart there is an A7-admissible variation at the analytic level (`ContDiff ℝ ⊤`)
with a non-zero metric entry.  HIL1's `varOK_trivial` proves every field of such a variation is identically
zero, and the proof below also fails at the bump's smoothness level (`ContDiff ℝ ∞`, not `⊤`).  The smooth
class `VarPG` is the honest class; control `C1_smooth_class_nonzero` compiles.

qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no
gate word.
-/

noncomputable section
namespace QW4S18

open BHS1.A5 BHS1.A6 BHS1.A7
open scoped ContDiff

theorem twin_analytic_class_nonzero {M Lam : ℝ} {x : X} (hx : x ∈ pgChart M Lam) :
    ∃ (δ : Var) (Kc : Set X), VarOK M Lam δ Kc ∧ δ.G 0 0 x ≠ 0 := by
  obtain ⟨e, he, hball⟩ := Metric.isOpen_iff.mp (isOpen_pgChart (M := M) (Lam := Lam)) x hx
  let φ : ContDiffBump x := ⟨e / 4, e / 2, by positivity, by linarith⟩
  have hKc : Metric.closedBall x (e / 2) ⊆ pgChart M Lam :=
    (Metric.closedBall_subset_ball (by linarith)).trans hball
  have hKD : Metric.closedBall x (e / 2) ⊆ D6 (US M Lam) := fun y hy => ?_
  have hsupp : tsupport (φ : X → ℝ) ⊆ Metric.closedBall x (e / 2) := by rw [φ.tsupport_eq]
  have h0 : ∀ {f : X → ℝ}, f = 0 → tsupport f ⊆ Metric.closedBall x (e / 2) := by
    intro f hf; subst hf; simp
  refine ⟨⟨fun _ _ => φ, 0, fun _ => 0, 0⟩, Metric.closedBall x (e / 2), ?_, ?_⟩
  · exact
      { cG := fun a b => φ.contDiff
        cT := contDiff_const
        cP := fun _ => contDiff_const
        cl := contDiff_const
        hK := isCompact_closedBall x (e / 2)
        hKD := hKD
        sG := fun _ _ => hsupp
        sT := h0 rfl
        sP := fun _ => h0 rfl
        sl := h0 rfl }
  · show φ x ≠ 0
    rw [φ.one_of_mem_closedBall (Metric.mem_closedBall_self (by positivity))]
    exact one_ne_zero

end QW4S18
