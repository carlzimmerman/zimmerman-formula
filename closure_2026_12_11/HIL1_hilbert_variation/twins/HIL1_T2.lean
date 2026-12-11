import HIL1_Main
/-! HIL1 twin T2 (must FAIL to compile): the Lambda term with the opposite sign, claimed from the lane's theorem
unchanged.
Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. -/
open HIL1 BHS1.A5 BHS1.A6
theorem HIL1_T2 {U Kc : Set X} {Gf dG : Field} (hB : Background U Gf) (hV : Variation U dG Kc) (Lam K : ℝ) :
    HasDerivAt (dS Lam K Gf dG)
      (∫ x, ∑ m, ∑ n, sq Gf x * EinG Gf (-Lam) m n x / (4 * K) * dG m n x) 0 :=
  hilbert_variation hB hV Lam K
