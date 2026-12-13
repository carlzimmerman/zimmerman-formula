import QW5W_Seq

/-! # Twin 4 — the uniform bound is weakened to `‖xn n‖ ≤ R + n`, which no longer bounds the
sequence; the extraction engine cannot be applied (must NOT compile) -/

noncomputable section

open Filter Topology
open QW5.S2bBuild
open scoped Topology

namespace QW5.Wseq.TwinWeakBound

theorem twin_weak_bound (a b : ℝ) :
    ∀ (xn : ℕ → H a b), (∃ R : ℝ, ∀ n, ‖xn n‖ ≤ R + n) →
      ∃ (x : H a b) (phi : ℕ → ℕ), StrictMono phi ∧
        ∀ ell : H a b →L[ℝ] ℝ,
          Tendsto (fun n => ell (xn (phi n))) atTop (𝓝 (ell x)) := by
  intro xn hbdd
  obtain ⟨R, hR⟩ := hbdd
  exact exists_forall_tendsto_subseq (E := H a b) xn R hR

end QW5.Wseq.TwinWeakBound
