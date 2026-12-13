import QW5W_Seq

/-! # Twin 5 (frozen criteria B6(iv)) - the `StrictMono phi` conjunct is dropped from the
conclusion of `WeakSeqCompact` (must NOT compile) -/

noncomputable section

open Filter Topology
open QW5.S2bBuild
open scoped Topology

namespace QW5.Wseq.TwinStrictMonoDropped

theorem frozen_twin_strictmono_dropped (a b : ℝ) :
    ∀ (xn : ℕ → H a b), (∃ R : ℝ, ∀ n, ‖xn n‖ ≤ R) →
      ∃ (x : H a b) (phi : ℕ → ℕ),
        ∀ ell : H a b →L[ℝ] ℝ,
          Tendsto (fun n => ell (xn (phi n))) atTop (𝓝 (ell x)) :=
  QW5.Wseq.weakSeqCompact a b

end QW5.Wseq.TwinStrictMonoDropped
