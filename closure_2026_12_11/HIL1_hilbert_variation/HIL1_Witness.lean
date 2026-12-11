import HIL1_Defs

/-!
# HIL1 witnesses: a non-zero admissible variation (H3) and the flat known answer (H4)

Lane HIL1 (Hilbert's variation, Carroll gr-qc/9712019v1 eqs. (4.65)-(4.66), in Lean).
H3: on every open chart domain U and at every point of it there is an admissible variation (smooth, symmetric,
compactly supported inside U) that is not zero at that point: a Mathlib bump function on the entry (0, 0).
So the class `Variation` is not the zero class.
H4: the constant field diag(-1, 1, 1, 1) is an admissible background on all of R^4, its lowered metric is the same
diagonal table, its Christoffel symbols and Ricci tensor vanish, and G_mn + Lam g_mn reduces to Lam g_mn.
Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word.
-/

noncomputable section
namespace HIL1
open BHS1.A5 BHS1.A6
open scoped ContDiff

/-! ## H3: a non-zero admissible variation -/

theorem variation_nontrivial {U : Set X} (hU : IsOpen U) {x0 : X} (hx0 : x0 ∈ U) :
    ∃ dG Kc, Variation U dG Kc ∧ dG 0 0 x0 ≠ 0 := by
  obtain ⟨f, hfs, hfc, hfd, -, hf1⟩ := exists_contDiff_tsupport_subset (n := ⊤) (hU.mem_nhds hx0)
  refine ⟨fun a b => if a = 0 ∧ b = 0 then f else 0, tsupport f, ⟨?_, ?_, hfc.isCompact, hfs, ?_⟩, ?_⟩
  · intro a b
    split_ifs
    · exact hfd
    · exact contDiff_const
  · intro a b x
    simp only [and_comm]
  · intro a b
    split_ifs
    · exact subset_rfl
    · simp
  · simp [hf1]

/-! ## H4: the flat known answer -/

/-- the constant inverse-metric field diag(-1, 1, 1, 1). -/
def etaF : Field := fun a b _ => if a = b then (if a = 0 then -1 else 1) else 0

theorem etaF_background : Background Set.univ etaF where
  hU := isOpen_univ
  smooth := fun _ _ => contDiffOn_const
  symm := by
    intro a b _ _
    simp only [etaF]
    by_cases h : a = b
    · subst h; rfl
    · simp [h, Ne.symm h]
  det := by
    intro x _
    simp [det4, mat, etaF]

/-- the lowered metric of `etaF` is the same diagonal table. -/
theorem etaF_low (m n : Fin 4) (x : X) : low etaF m n x = if m = n then (if m = 0 then -1 else 1) else 0 := by
  fin_cases m <;> fin_cases n <;> simp [low, gl, cof, det4, mat, etaF, Matrix.cons_val]

theorem etaF_low_const (d c : Fin 4) : low etaF d c = fun _ => gl (mat etaF 0) d c := funext fun _ => rfl

theorem etaF_GamG (a b c : Fin 4) : GamG etaF a b c = fun _ => 0 := by
  funext x
  simp only [GamG, etaF_low_const, pd_const, add_zero, sub_self, mul_zero, zero_div, Finset.sum_const_zero]

theorem etaF_RicG (b c : Fin 4) (x : X) : RicG etaF b c x = 0 := by
  simp only [RicG, etaF_GamG, pd_const, sub_self, mul_zero, Finset.sum_const_zero, add_zero]

/-- the known answer: for the flat field, G_mn + Lam g_mn = Lam g_mn. -/
theorem etaF_einstein (Lam : ℝ) (m n : Fin 4) (x : X) : EinG etaF Lam m n x = Lam * low etaF m n x := by
  simp only [EinG, RsG, etaF_RicG, mul_zero, Finset.sum_const_zero, zero_mul, zero_div, sub_zero, zero_add]

end HIL1
end
