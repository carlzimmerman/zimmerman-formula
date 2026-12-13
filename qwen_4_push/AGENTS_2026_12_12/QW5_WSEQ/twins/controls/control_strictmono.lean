import QW5W_Seq

/-! # Control 5 — twin 5 with the `StrictMono phi` conjunct of the conclusion kept
(must COMPILE) -/

noncomputable section

open Filter Topology
open QW5.S2bBuild
open scoped Topology

namespace QW5.Wseq.ControlStrictMono

theorem control_strictmono (a b : ℝ) :
    ∀ (xn : ℕ → H a b), (∃ R : ℝ, ∀ n, ‖xn n‖ ≤ R) →
      ∃ (x : H a b) (phi : ℕ → ℕ), StrictMono phi ∧
        ∀ ell : H a b →L[ℝ] ℝ,
          Tendsto (fun n => ell (xn (phi n))) atTop (𝓝 (ell x)) :=
  QW5.Wseq.weakSeqCompact a b

end QW5.Wseq.ControlStrictMono
