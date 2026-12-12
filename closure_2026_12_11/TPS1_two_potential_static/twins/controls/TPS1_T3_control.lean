import TPS1_Density

/-! # TPS1 twin T3 (control): `lstar_two` with the mutation undone (same proof text)

Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.
-/

noncomputable section
namespace TPS1
open scoped ContDiff

theorem lstar_two_T3 {K : ℝ} (hK : K ≠ 0) (a0 Lam mu r φ ψ q s : ℝ) (hφ : |φ| < 1) (hψ : |ψ| < 1) :
    SRA1.lstar a0 Lam mu K r (1 + φ) q (1 - ψ) (-s) =
      r ^ 2 * (L2 a0 K mu Lam φ ψ q s + Rem2 a0 Lam mu K φ ψ q s) := by
  obtain ⟨h1, h2⟩ := abs_lt.mp hφ
  obtain ⟨h3, h4⟩ := abs_lt.mp hψ
  have hp : 1 + φ ≠ 0 := by linarith
  have hm : 1 - ψ ≠ 0 := by linarith
  unfold SRA1.lstar SRA1.lgrav SRA1.lmatstar L2 Rem2
  generalize SRA1.legH (|q| / (a0 * (1 + φ) * (1 - ψ))) = H1
  generalize SRA1.legH (|q| / a0) = H2
  field_simp
  ring

end TPS1
end
