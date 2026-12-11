import ELV1.Integrate5
import ELV1.IdentityG5
import ELV1.NoGo5

open Set Filter Topology MeasureTheory Finset

namespace ELV1.D3

variable {A B R ε : ℝ} {ψ : (Fin 4 → ℝ) → ℝ} {Ks : Set (Fin 3 → ℝ)}

theorem bulkE_nonneg_mutant {A B R ε : ℝ} (hA : 0 < A) (hB : 0 < B) (hR : 0 < R) (ψ : (Fin 4 → ℝ) → ℝ)
    {x : Fin 4 → ℝ} (hx : 0 < rsq x + ε ^ 2) : 0 ≤ bulk A B (aE R ε) (fun y => 2 * bE R ε y) ψ x := by
  rw [bulk_closed A B hR ψ hx]
  exact bulkF_nonneg hA hB hR (sE_pos hx) (rsq_nonneg x) (sE_sq ε x)
    (Finset.sum_nonneg fun _ _ => sq_nonneg _) (cs3 (fun i => x i.succ) (fun i => pdi ψ i.succ x))

end ELV1.D3
