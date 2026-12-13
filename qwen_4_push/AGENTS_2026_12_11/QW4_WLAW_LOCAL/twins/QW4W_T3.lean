import QW4W_Trunc

/-!
# Twin T3 (must FAIL): the kink/boundary point admitted into the smooth class

Lane QW4W_WLAW_LOCAL (Claude B4). Information only; adopts nothing; changes no gate word.

The law's potential is not differentiable at its boundary `s = a0` (`SRA1_Defs.lean:77-78`: meaningful for
`0 <= s < a0`). This twin supplies the lane's smoothness term where a boundary differentiability is demanded: it
feeds `wlaw_hasDerivAt`, which is a `HasDerivAt` at the point `0` (the `|P|` kink, absorbed by `W'(0) = 0`), where a
`DifferentiableAt` at the boundary point `a0` is required. Wrong point: type mismatch, the twin must fail.

The control file `twins/controls/QW4W_T3_control.lean` states the TRUE absorption statement
(`wlaw_kink_absorbed`) and compiles.
-/

noncomputable section
namespace QW4W

/-- Twin T3: differentiability of the law's potential at its boundary point, from the derivative at the kink.
Must fail to compile. -/
theorem twin_T3_boundary_differentiable : DifferentiableAt ℝ (SRA1.Wlaw 1 1) 1 := by
  have h := wlaw_hasDerivAt (a0 := 1) (K := 1) (by norm_num) (by norm_num)
  exact h.differentiableAt

end QW4W

-- qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never
-- pooled; adopts nothing; changes no gate word.
