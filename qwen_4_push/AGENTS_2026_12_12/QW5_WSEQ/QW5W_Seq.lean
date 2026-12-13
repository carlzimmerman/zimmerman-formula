import QW5W_Hilbert
import QW5W_Instances
import QW5C_Min

/-!
# QW5_WSEQ — the residual of QW5_S2B_CLOSE is proved

`QW5.S2bClose.WeakSeqCompact a b` is, verbatim, the statement that every bounded sequence in
`H a b` has a subsequence converging in the duality pairing against every continuous linear
functional. This module proves it, for every `a b : ℝ`, from `QW5.Wseq.exists_forall_tendsto_subseq`
(the separable Hilbert-space engine) applied to the instances certified in `QW5W_Instances`.

Nothing is assumed: the proof term is a proof of the imported `def`, and the imported `def` is not
touched.
-/

noncomputable section

open Filter Topology
open scoped Topology

namespace QW5.Wseq

open QW5.S2bBuild

/-- **`WeakSeqCompact` PROVED.** Sequential Banach–Alaoglu / Eberlein–Šmulian for
`H a b = UniformSpace.Completion (GraphSpace a b)`: every norm-bounded sequence has a subsequence
along which every continuous linear functional converges. -/
theorem weakSeqCompact (a b : ℝ) : QW5.S2bClose.WeakSeqCompact a b :=
  fun xn ⟨R, hR⟩ => exists_forall_tendsto_subseq (E := H a b) xn R hR

/-- The statement is not about the empty set of sequences: a constant sequence is bounded and
converges in every pairing (identity subsequence). -/
theorem weakSeqCompact_nonvacuous (a b : ℝ) (x : H a b) :
    ∃ (xn : ℕ → H a b), (∃ R : ℝ, ∀ n, ‖xn n‖ ≤ R) ∧
      ∃ (y : H a b) (phi : ℕ → ℕ), StrictMono phi ∧
        ∀ ell : H a b →L[ℝ] ℝ,
          Tendsto (fun n => ell (xn (phi n))) atTop (𝓝 (ell y)) :=
  ⟨fun _ => x, ⟨‖x‖, fun _ => le_rfl⟩, x, id, strictMono_id, fun _ => tendsto_const_nhds⟩

/-- Negation preserves the norm of an element of `H` (through the record's isometry `emb`). -/
theorem norm_neg_H (a b : ℝ) (x : H a b) : ‖(-x : H a b)‖ = ‖x‖ := by
  have h1 : ‖(-x : H a b)‖ = ‖emb a b (-x)‖ := (emb_norm _).symm
  have h2 : ‖(x : H a b)‖ = ‖emb a b x‖ := (emb_norm _).symm
  rw [h1, h2, map_neg, norm_neg]

/-- **An exhibited extraction on a sequence that does not converge.** In `H 0 1`, the bounded
sequence `n ↦ (if n even then x else -x)` alternates between `x` and `-x`; the extraction
`n ↦ 2n` selects the constant subsequence at `x`, so every pairing converges to `ell x`. The
conclusion of `weakSeqCompact` is realised here explicitly, and not merely asserted. -/
theorem weakSeqCompact_witness (x : H 0 1) :
    (∃ R : ℝ, ∀ n : ℕ, ‖(if Even n then x else -x)‖ ≤ R) ∧
      ∃ (phi : ℕ → ℕ), StrictMono phi ∧
        ∀ ell : H 0 1 →L[ℝ] ℝ,
          Tendsto (fun n => ell (if Even (phi n) then x else -x)) atTop (𝓝 (ell x)) := by
  refine ⟨⟨‖x‖, fun n => ?_⟩, (fun n : ℕ => 2 * n), ?_, fun ell => ?_⟩
  · split_ifs with h
    · exact le_rfl
    · exact le_of_eq (norm_neg_H 0 1 x)
  · intro m n hmn
    dsimp only
    omega
  · have hconst : ∀ n : ℕ, (if Even (2 * n) then x else -x) = x := by
      intro n
      have he : Even (2 * n) := ⟨n, by ring⟩
      rw [ite_eq_left he]
    simp only [hconst]
    exact tendsto_const_nhds

end QW5.Wseq
/- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
   pooled; adopts nothing; changes no gate word. -/
