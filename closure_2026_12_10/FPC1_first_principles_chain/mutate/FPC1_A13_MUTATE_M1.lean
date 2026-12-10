import FPC1_A13

/-!
FPC1 addendum A13, MUTATE twin I-M1 (must FAIL to compile). Carl's decision (2026-12-10). Information only; adopts
nothing; changes no gate word. Imports the main file's olean (built into the temp directory by `build_a13.sh`); every
definition is the main file's.
Planted error: a GLOBAL `FPC1.EinsteinFRW` with n(0) = 1 exists, built from the I4 dust + Lambda witness by claiming
that every real time lies after its big bang tb (the claim `hmem`). Every other field is filled from the witness.
-/

open Set

namespace FPC1A13

theorem global_matter_M1 : ∃ E : FPC1.EinsteinFRW 1 1 (0 : ℝ), E.n 0 = 1 := by
  let W := witness (G := 1) (X := 0) (ρ := 1) (m := 1) one_pos le_rfl one_pos one_pos 1
  -- the planted claim: every real time is after the big bang
  have hmem : ∀ t : ℝ, t ∈ Ioi (tbw 1 0 1 1) := by
    intro t
    simp only [mem_Ioi]
    have := tbw_neg (G := 1) (X := 0) (ρ := 1) (m := 1) one_pos le_rfl one_pos one_pos
    linarith
  refine ⟨{
    a := W.a
    a' := W.a'
    a'' := W.a''
    n := W.n
    n' := W.n'
    ρL := W.ρL
    ρL' := W.ρL'
    G_pos := W.G_pos
    X_nonneg := W.X_nonneg
    a_pos := fun t => W.a_pos t (hmem t)
    da := fun t => W.da t (hmem t)
    da' := fun t => W.da' t (hmem t)
    dn := fun t => W.dn t (hmem t)
    dρL := fun t => W.dρL t (hmem t)
    efe := fun y => W.efe y (hmem (y 0))
    matter_conserved := fun x => W.matter_conserved x (hmem (x 0))
    a_zero := W.a_zero }, ?_⟩
  exact (witness_fields (G := 1) (H0 := 1) (X := 0) (ρ := 1) (m := 1) one_pos le_rfl one_pos one_pos).2.2.2.2

end FPC1A13
