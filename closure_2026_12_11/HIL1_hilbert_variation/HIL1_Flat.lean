import HIL1_Main
import HIL1_Witness

/-!
# HIL1 flat check: the first variation computed by Hilbert's variation is not always zero

Lane HIL1 (Hilbert's variation, Carroll gr-qc/9712019v1 eqs. (4.65)-(4.66), in Lean). On the flat background
`etaF` = diag(-1, 1, 1, 1) with Lam ≠ 0 (not a solution of G_mn + Lam g_mn = 0) and the admissible variation that is a
bump f on the (0, 0) entry only, the derivative at 0 of the Lean-defined action difference `dS` is
-(Lam / (4 K)) ∫ f, which is non-zero because ∫ f > 0. So `hilbert_variation` has content.
Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word.
-/

noncomputable section
namespace HIL1
open BHS1.A5 BHS1.A6
open scoped ContDiff

theorem etaF_sq (x : X) : sq etaF x = 1 := by
  simp [sq, Sg, det4, mat, etaF]

/-- the variation on the (0, 0) entry only. -/
def entry00 (f : X → ℝ) : Field := fun a b => if a = 0 ∧ b = 0 then f else 0

/-- the integrand of Hilbert's variation on the flat background, for the (0, 0) variation. -/
theorem flat_integrand (Lam K : ℝ) (f : X → ℝ) (x : X) :
    ∑ m, ∑ n, sq etaF x * EinG etaF Lam m n x / (4 * K) * entry00 f m n x = -(Lam / (4 * K)) * f x := by
  simp only [Fin.sum_univ_four, etaF_sq, etaF_einstein, etaF_low, entry00]
  simp
  ring

/-- the value: on the flat background the derivative of the action difference at 0 is -(Lam / (4 K)) ∫ f. -/
theorem flat_first_variation_value {Kc : Set X} {f : X → ℝ} (hV : Variation Set.univ (entry00 f) Kc)
    (Lam K : ℝ) : HasDerivAt (dS Lam K etaF (entry00 f)) (-(Lam / (4 * K)) * ∫ x, f x) 0 := by
  have h := hilbert_variation etaF_background hV Lam K
  simp only [flat_integrand] at h
  rwa [MeasureTheory.integral_const_mul] at h

theorem flat_first_variation_ne_zero {Lam K : ℝ} (hLam : Lam ≠ 0) (hK : K ≠ 0) :
    ∃ dG Kc, Variation Set.univ dG Kc ∧ ∃ d : ℝ, d ≠ 0 ∧ HasDerivAt (dS Lam K etaF dG) d 0 := by
  obtain ⟨f, -, hfc, hfd, hfr, hf1⟩ :=
    exists_contDiff_tsupport_subset (n := ⊤) (Filter.univ_mem (f := nhds (0 : X)))
  have hV : Variation Set.univ (entry00 f) (tsupport f) := by
    refine ⟨?_, ?_, hfc.isCompact, Set.subset_univ _, ?_⟩
    · intro a b
      simp only [entry00]
      split_ifs
      · exact hfd
      · exact contDiff_const
    · intro a b x
      simp only [entry00, and_comm]
    · intro a b
      simp only [entry00]
      split_ifs
      · exact subset_rfl
      · simp
  have hpos : 0 < ∫ x, f x :=
    hfd.continuous.integral_pos_of_hasCompactSupport_nonneg_nonzero hfc
      (fun x => (hfr ⟨x, rfl⟩).1) (x := 0) (by rw [hf1]; norm_num)
  refine ⟨entry00 f, tsupport f, hV, _, ?_, flat_first_variation_value hV Lam K⟩
  have h4 : (4 * K) ≠ 0 := mul_ne_zero (by norm_num) hK
  exact mul_ne_zero (neg_ne_zero.mpr (div_ne_zero hLam h4)) hpos.ne'

end HIL1
end
