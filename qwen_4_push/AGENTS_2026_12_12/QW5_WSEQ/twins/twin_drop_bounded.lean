import QW5W_Seq

/-! # Twin 1 — the boundedness hypothesis of `WeakSeqCompact` is dropped (must NOT compile) -/

noncomputable section

open Filter Topology
open QW5.S2bBuild
open scoped Topology

namespace QW5.Wseq.TwinDropBounded

theorem twin_drop_bounded (a b : ℝ) :
    ∀ (xn : ℕ → H a b), ∃ (x : H a b) (phi : ℕ → ℕ), StrictMono phi ∧
      ∀ ell : H a b →L[ℝ] ℝ, Tendsto (fun n => ell (xn (phi n))) atTop (𝓝 (ell x)) :=
  fun xn => exists_forall_tendsto_subseq (E := H a b) xn

end QW5.Wseq.TwinDropBounded
