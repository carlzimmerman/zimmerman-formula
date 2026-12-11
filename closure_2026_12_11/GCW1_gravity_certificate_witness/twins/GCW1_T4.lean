import GCW1

/-! GCW1 twin T4: W5 with the claim that the law function vanishes at 1. Must FAIL: 1 - log 2 is not 0.
Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED. -/

open Real Set

namespace GCW1

theorem twin_T4 (f : DRV1.Footing) :
    ∃ P : GRAVCERT.GravPremises, P.footing = f ∧ P.X = 541 / 100 ∧
      P.F = (fun x => x - Real.log (1 + x)) ∧ P.W = (fun x => x - Real.log (1 + x)) ∧ P.dF0 = 0 ∧
      P.F 1 = 0 := by -- planted
  obtain ⟨SP, hf⟩ := FPC1FS.static_consistent f
  refine ⟨mkGrav (FPC1Full.fullWitness SP (ρ := 1) (m := 1) (μ := 1) one_pos one_pos one_pos)
    1 one_pos 0 le_rfl 1 (by norm_num) 0 le_rfl 0 lawJ lawJ 0 lawJ_zero lawJ_hasDeriv lawJ_zero
    lawJ_hasDeriv, hf, SP.X_measured, rfl, rfl, rfl, ?_⟩
  intro h
  exact lawJ_one_ne (congrFun h 1)

end GCW1
