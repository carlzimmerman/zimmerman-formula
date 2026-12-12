import SRA1_Weak

/-! # SRA1 twin T3b (added by the lead): lstar_weak with twice the remainder (must fail, on the arithmetic)

Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.
-/

noncomputable section
namespace SRA1
open BHS1.A5 BHS1.A6 HIL1 MeasureTheory
open scoped ContDiff

theorem lstar_weak_T3b {a0 K : ℝ} (ha : 0 < a0) (hK : K ≠ 0) (Lam mu r φ q : ℝ) (hφ : |φ| < 1) :
    lstar a0 Lam mu K r (1 + φ) q (1 - φ) (-q) =
      r ^ 2 * (FPC1A5.Ldens a0 K mu 0 Lam (-(Lam / K)) φ q + 2 * Rem a0 Lam mu K φ q) := by
  obtain ⟨h1, h2⟩ := abs_lt.mp hφ
  have hp : 1 + φ ≠ 0 := by linarith
  have hm : 1 - φ ≠ 0 := by linarith
  have hpm : 1 - φ ^ 2 ≠ 0 := by
    rw [show 1 - φ ^ 2 = (1 + φ) * (1 - φ) by ring]; exact mul_ne_zero hp hm
  have ha0 : a0 ≠ 0 := ha.ne'
  unfold lstar lgrav lmatstar Rem FPC1A5.Ldens FPC1A5.Lgrad FPC1A5.Fj legH
  rw [wk_sqrt ha q, show a0 * (1 + φ) * (1 - φ) = a0 * (1 - φ ^ 2) by ring]
  generalize Real.log (1 + |q| / (a0 * (1 - φ ^ 2))) = L1
  generalize Real.log (1 + |q| / a0) = L2
  field_simp
  ring

end SRA1
end
