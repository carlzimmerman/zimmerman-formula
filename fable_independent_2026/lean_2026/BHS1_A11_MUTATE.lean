import BHS1.R.Witness
/- BHS1 A11 MUTATE twin (criteria FROZEN_CRITERIA_A11.md): both statements must FAIL to compile.
   M1: W1's statement with the record's analytic-level class BHS1.A7.VarOK, W1's proof shape.
   M2: W4 (rejection of the evaluation functional) for the record's premise, which V3 shows accepts it. -/
open scoped ContDiff
open BHS1.A5 BHS1.A6 BHS1.A11

theorem mut_old_nonvacuous {M Lam : ℝ} {x0 : X} (hx0 : x0 ∈ D6 (US M Lam)) :
    ∃ (δ : BHS1.A7.Var) (K : Set X), BHS1.A7.VarOK M Lam δ K ∧ δ.G 0 0 x0 = 1 := by
  obtain ⟨f, hfs, hfc, hfd, -, hf1⟩ :=
    exists_contDiff_tsupport_subset (n := ⊤) ((isOpen_D6 isOpen_US).mem_nhds hx0)
  refine ⟨⟨fun a b => if a = 0 ∧ b = 0 then f else 0, f, fun _ => 0, 0⟩, tsupport f,
    ⟨?_, hfd, fun _ => contDiff_const, contDiff_const, hfc.isCompact, hfs, ?_, subset_rfl, ?_, ?_⟩, by simp [hf1]⟩
  · intro a b; split_ifs
    · exact hfd
    · exact contDiff_const
  · intro a b; split_ifs
    · exact subset_rfl
    · simp
  · intro c; simp
  · simp

theorem mut_old_rejects_eval (K : ℝ) :
    ¬ BHS1.A7.HilbertIntegrated 1 1 0 K (fun δ => δ.G 0 0 (pt 4)) := by
  intro hH
  obtain ⟨δ, Kset, hok, hsym, hG, -⟩ := varOK_nonvacuous chart_point
  have h := hH δ Kset hok hsym
  exact one_ne_zero h
