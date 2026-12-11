import HIL1_Main
/-! HIL1 twin T1 (must FAIL to compile): Hilbert's variation with the trace term dropped (R_mn + Lam g_mn in place of
R_mn - R g_mn/2 + Lam g_mn), claimed from the lane's theorem unchanged.
Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. -/
open HIL1 BHS1.A5 BHS1.A6
theorem HIL1_T1 {U Kc : Set X} {Gf dG : Field} (hB : Background U Gf) (hV : Variation U dG Kc) (Lam K : ℝ) :
    HasDerivAt (dS Lam K Gf dG)
      (∫ x, ∑ m, ∑ n, sq Gf x * (RicG Gf m n x + Lam * low Gf m n x) / (4 * K) * dG m n x) 0 :=
  hilbert_variation hB hV Lam K
