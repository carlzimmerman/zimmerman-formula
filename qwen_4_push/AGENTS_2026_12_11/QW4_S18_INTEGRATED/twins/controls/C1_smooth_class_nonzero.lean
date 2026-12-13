import QW4S18_Integrated

/-!
# Control C1 (must COMPILE): the smooth class is not empty of non-zero variations on the enlarged chart

The twin's statement with the mutation undone: a bump at any point of the enlarged chart, in the smooth class
`VarPG`.  Also: the horizon point of `M = 1`, `Lam = 0` (r = 2, theta = pi/2) is in the enlarged chart and not
in the static one.

qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no
gate word.
-/

noncomputable section
namespace QW4S18

open BHS1.A5 BHS1.A6 BHS1.A7
open scoped ContDiff

theorem control_smooth_class_nonzero {x : X} (hx : x ∈ pgChart 1 0) :
    ∃ (δ : Var) (Kc : Set X), VarPG 1 0 δ Kc ∧ δ.G 0 0 x ≠ 0 := by
  obtain ⟨e, he, hball⟩ := Metric.isOpen_iff.mp (isOpen_pgChart (M := 1) (Lam := 0)) x hx
  let φ : ContDiffBump x := ⟨e / 4, e / 2, by positivity, by linarith⟩
  have hKc : Metric.closedBall x (e / 2) ⊆ pgChart 1 0 :=
    (Metric.closedBall_subset_ball (by linarith)).trans hball
  have hsupp : tsupport (φ : X → ℝ) ⊆ Metric.closedBall x (e / 2) := by rw [φ.tsupport_eq]
  have h0 : ∀ {f : X → ℝ}, f = 0 → tsupport f ⊆ Metric.closedBall x (e / 2) := by
    intro f hf; subst hf; simp
  refine ⟨⟨fun _ _ => φ, 0, fun _ => 0, 0⟩, Metric.closedBall x (e / 2), ?_, ?_⟩
  · exact
      { cG := fun _ _ => φ.contDiff
        cT := contDiff_const
        cP := fun _ => contDiff_const
        cl := contDiff_const
        hK := isCompact_closedBall x (e / 2)
        hKD := hKc
        sG := fun _ _ => hsupp
        sT := h0 rfl
        sP := fun _ => h0 rfl
        sl := h0 rfl }
  · show φ x ≠ 0
    rw [φ.one_of_mem_closedBall (Metric.mem_closedBall_self (by positivity))]
    exact one_ne_zero

/-- the horizon point r = 2, theta = pi/2 of `M = 1`, `Lam = 0` is in the enlarged chart and not the static one. -/
theorem control_horizon_point :
    (fun i : Fin 4 => if i = 1 then (2 : ℝ) else if i = 2 then Real.pi / 2 else 0) ∈ pgChart 1 0 ∧
      (fun i : Fin 4 => if i = 1 then (2 : ℝ) else if i = 2 then Real.pi / 2 else 0) ∉ staticChart 1 0 := by
  have hf : fS 1 0 2 = 0 := by unfold fS; norm_num
  refine ⟨horizon_in_pgChart (M := 1) (Lam := 0) (x := fun i => if i = 1 then 2 else if i = 2 then
    Real.pi / 2 else 0) (by norm_num) hf (by simp), ?_⟩
  exact horizon_not_in_staticChart (M := 1) (Lam := 0) (x := fun i => if i = 1 then 2 else if i = 2 then
    Real.pi / 2 else 0) hf

end QW4S18
