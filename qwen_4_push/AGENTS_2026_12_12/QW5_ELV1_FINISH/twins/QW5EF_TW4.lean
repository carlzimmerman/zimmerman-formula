import QW5EF_Energy

/-!
# QW5EF_TW4 — TWIN 4: the pointwise conservation law AT the centre worldline (must FAIL on content)

Lane QW5_ELV1_FINISH, wave 2026-12-12. Mutation: F4's excision structure is removed and the
pointwise local-conservation identity is asserted at the CENTRE worldline, where the medium `galG` is
only O(|x|) and is NOT differentiable, so `local_conservation` does not apply (`Fin.tail (emb t 0) = 0`).
The proof fails exactly where the falsehood enters.
-/

open Set Filter Topology MeasureTheory Finset

namespace QW5EF_TW4

open ELV1.D3

theorem twin_local_conservation_centre {a0 k R0 : ℝ} (ha : 0 < a0) (hk : 0 ≤ k) (hR0 : 0 < R0)
    (A : ℝ) {T : ℝ} {ψ : (Fin 4 → ℝ) → ℝ} (hψ : ContDiff ℝ 2 ψ)
    (hwave : ∀ z : Fin 4 → ℝ, z 0 ∈ Ioo (-1) (T + 1) → Fin.tail z ≠ 0 →
      A * pdi (pdi ψ 0) 0 z = ∑ j : Fin 3, pdi (gflux (QW4EC.GALift a0 k R0) ψ j) j.succ z)
    {t : ℝ} (ht : t ∈ Ioo (-1) (T + 1)) :
    pdi (eDen (fun _ => A) (QW4EC.GALift a0 k R0) ψ) 0 (emb t 0) =
      ∑ j : Fin 3, pdi (ecur (QW4EC.GALift a0 k R0) ψ j) j.succ (emb t 0) := by
  -- the mutation: the medium is claimed to be differentiable at the centre worldline
  have hz : Fin.tail (emb t 0) ≠ 0 := by simp [emb]
  have hz0 : emb t 0 0 ∈ Ioo (-1) (T + 1) := by simpa [emb] using ht
  exact local_conservation (K := fun _ => A) (G := QW4EC.GALift a0 k R0) (ψ := ψ)
    (x := emb t 0) hψ.contDiffAt (differentiableAt_const A)
    (fun i j => QW4EC.GALift_differentiableAt ha hk hR0 i j hz) (pdi_const A 0)
    (fun i j => QW4EC.GALift_pdi_zero ha hk hR0 i j hz)
    (fun i j => QW4EC.GALift_comm ha hk hR0 i j _)
    (by simpa using hwave (emb t 0) hz0 hz)

end QW5EF_TW4
