import GCW1

/-! GCW1 twin T1: W1 with `P.X = 542 / 100`. Must FAIL: the model carries the measured share 541/100.
Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED. -/

open Real Set

namespace GCW1

theorem twin_T1 (f : DRV1.Footing) :
    ∃ P : GRAVCERT.GravPremises, P.footing = f ∧ P.X = 542 / 100 ∧ 0 < P.Mbh ∧ 0 ≤ P.Lam ∧ 0 < P.B0 ∧ -- planted
      (∃ tb : ℝ, tb < 0 ∧ P.I = Ioi tb) ∧
      ∃ SP : FPC1FS.StaticPremises, P.toFullPremises =
        FPC1Full.fullWitness SP (ρ := 1) (m := 1) (μ := 1) one_pos one_pos one_pos := by
  obtain ⟨SP, hf⟩ := FPC1FS.static_consistent f
  refine ⟨mkGrav (FPC1Full.fullWitness SP (ρ := 1) (m := 1) (μ := 1) one_pos one_pos one_pos)
    1 one_pos 0 le_rfl 1 (by norm_num) 0 le_rfl 0 (fun _ => 0) (fun _ => 0) 0 rfl (hasDerivAt_const _ _) rfl
    (hasDerivAt_const _ _), hf, ?_, one_pos, le_rfl, one_pos, ?_, SP, rfl⟩
  · exact SP.X_measured
  · exact ⟨_, FPC1A13.tbw_neg SP.hG SP.X_nonneg one_pos one_pos, rfl⟩

end GCW1
