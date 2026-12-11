import NVA1_C2

/-!
# NVA1 part C, zero-witness twin (must FAIL to compile)

Lane NVA1. Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* FITTED.

Copy of `NVA1.C.nontrivial_IsTest3` (file NVA1_C2.lean) with the bump `eta3` replaced by the zero function. The
membership part is re-proved for the zero function (it holds); the non-triviality clause `η bc ≠ 0` keeps the
witness's closing tactic `norm_num` and cannot hold for the zero element, so this file must not compile.
-/

open ELV1.D3

namespace NVA1.C.Twin

open NVA1.C

theorem nontrivial_IsTest3_zero : IsTest3 (0 : Fin 3 → ℝ) 1 (fun _ => (0 : ℝ)) ∧ (fun _ : Fin 3 → ℝ => (0 : ℝ)) bc ≠ 0 :=
  ⟨⟨contDiff_const, HasCompactSupport.zero, by simp⟩, by norm_num⟩

end NVA1.C.Twin
