import NVA1_D_HIL

/-!
# NVA1 part D twin: `bumpVar_ok` + `bumpVar_ne` with the explicit bump replaced by the zero variation

Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.
The zero variation is admissible (the class part goes through), but the non-triviality clause must FAIL to compile.
-/

noncomputable section
open BHS1.A5 BHS1.A6 BHS1.A7 HIL1 HIL1.A7s NVA1.D

theorem bumpVar_nontrivial_T : VarOKs 1 0 zeroVar (Metric.closedBall x0 (1 / 4)) ∧ zeroVar.G 0 0 x0 ≠ 0 := by
  refine ⟨
    { cG := fun _ _ => contDiff_const
      cT := contDiff_const
      cP := fun _ => contDiff_const
      cl := contDiff_const
      hK := isCompact_closedBall x0 (1 / 4)
      hKD := ball_sub
      sG := fun _ _ => by simp [zeroVar]
      sT := by simp [zeroVar]
      sP := fun _ => by simp [zeroVar]
      sl := by simp [zeroVar] }, ?_⟩
  simp [zeroVar]

end
