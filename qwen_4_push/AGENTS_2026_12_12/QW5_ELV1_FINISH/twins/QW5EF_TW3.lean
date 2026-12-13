import QW5EF_Energy

/-!
# QW5EF_TW3 — TWIN 3: the pointwise slice derivative with a WRONG derivative (must FAIL on content)

Lane QW5_ELV1_FINISH, wave 2026-12-12. Mutation: F1 is asserted with the sign of the kinetic (A) term
of `dEdt` flipped (`dEdt (-A)` in place of `dEdt A`). False on content wherever the kinetic term is
non-zero (e.g. a profile with `pdi ψ 0 * pdi (pdi ψ 0) 0 ≠ 0`): the true derivative is `dEdt A`, and
`ring` cannot turn `A * P * P'` into `-(A * P * P')` unless `A * P * P' = 0`.
-/

open Set Filter Topology MeasureTheory Finset

namespace QW5EF_TW3

open ELV1.D3

theorem twin_slice_deriv_sign {a0 k R0 : ℝ} (ha : 0 < a0) (hk : 0 ≤ k) (hR0 : 0 < R0) (A : ℝ)
    {ψ : (Fin 4 → ℝ) → ℝ} (hψ : ContDiff ℝ 2 ψ) (t : ℝ) (y : Fin 3 → ℝ) :
    HasDerivAt (fun s => eDen (fun _ => A) (QW4EC.GALift a0 k R0) ψ (emb s y))
      (QW4EC.dEdt (-A) (QW4EC.GALift a0 k R0) ψ (emb t y)) t := by
  have h := QW5EF.hasDerivAt_eDen_gal ha hk hR0 A hψ t y
  convert h using 1
  unfold QW4EC.dEdt
  ring

end QW5EF_TW3
