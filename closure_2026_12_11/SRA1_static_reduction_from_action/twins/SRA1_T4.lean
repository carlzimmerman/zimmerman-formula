import SRA1_PVar

/-! # SRA1 twin T4: pvar_not_stationary with p = p* in place of p = 0 (must fail to compile)

Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.
-/

noncomputable section
namespace SRA1
open BHS1.A5 BHS1.A6 HIL1 MeasureTheory
open scoped ContDiff

theorem T4_not_stationary (mu : ℝ) (F : ℝ → ℝ) :
    ¬ ∀ (δP : Fin 4 → X → ℝ) (δl : X → ℝ) (Kc : Set X), PVar (Set.Ioi 0) δP δl Kc →
        HasDerivAt (dSP 1 mu 1 F Nw Bw (fun r => pstar 1 1 (Nw r) (deriv Nw r) (Bw r)) (fun _ => 0) δP δl) 0 0 := by
  intro hall
  have h := (pvar_equations (p := fun _ => 0) (lam := fun _ => 0) witness_SData one_pos one_pos mu F
    continuousOn_const (fun r _ => by simp) continuousOn_const).mp hall
  exact pstar_witness_ne (h.2 1 (by norm_num)).symm

end SRA1
end
