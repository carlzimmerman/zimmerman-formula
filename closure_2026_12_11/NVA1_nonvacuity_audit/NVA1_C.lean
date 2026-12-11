import NVA1_C1
import NVA1_C2
import NVA1_C3
import NVA1_C_Moraw

/-!
# NVA1 part C — umbrella module (namespace NVA1.C)

Lane NVA1 (closure_2026_12_11/NVA1_nonvacuity_audit/FROZEN_CRITERIA.md), part C of NVA1_INPUT_LIST.txt (51 names:
ELV1, ELV1.D3, ELV1.FRW, ELV2, SOB1).
Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.

* NVA1_C1.lean: ELV1 1-D variation (S2b spherical, S4) and the FRW / Bianchi theorems (S9).
* NVA1_C2.lean: ELV1.D3 (S2b 3-D, S14b energy identity) and ELV2 (S10c-disc uniqueness).
* NVA1_C3.lean: SOB1 (S2b boxes, R^3 uniqueness, S14b T^3); a model of `SOB1.Box.CutFam`.
* NVA1_C_Moraw.lean: `ELV1.D3.MorawetzIntegration` is DEGENERATE: its solution class is {0}
  (`degenerate_MorawetzIntegration_class`), and the Prop holds with every constant C
  (`degenerate_MorawetzIntegration_any_C`).
-/

namespace NVA1.C

/-- the part-C finding in one line: every psi in the class of `MorawetzIntegration` is zero -/
theorem degenerate_MorawetzIntegration {A B : ℝ} (hA : 0 < A) (hB : 0 < B) (ψ : (Fin 4 → ℝ) → ℝ)
    (hψ : ContDiff ℝ 2 ψ) (hwave : ∀ z, A * ELV1.D3.pdi (ELV1.D3.pdi ψ 0) 0 z = B * ELV1.D3.slap ψ z)
    (hsupp : ∃ Ks : Set (Fin 3 → ℝ), IsCompact Ks ∧ ∀ t y, y ∉ Ks → ψ (ELV1.D3.emb t y) = 0) : ψ = 0 :=
  degenerate_MorawetzIntegration_class hA hB ψ hψ hwave hsupp

end NVA1.C
