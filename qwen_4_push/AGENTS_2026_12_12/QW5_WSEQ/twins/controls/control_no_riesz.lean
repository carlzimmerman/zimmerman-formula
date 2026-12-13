import QW5W_Seq

/-! # Control 2 — twin 2 with the Riesz representative (the weak limit) kept (must COMPILE) -/

noncomputable section

open Filter Topology
open QW5.S2bBuild
open scoped Topology

namespace QW5.Wseq.ControlNoRiesz

theorem control_limit_is_the_riesz_vector (a b : ℝ) :
    ∀ (xn : ℕ → H a b), (∃ R : ℝ, ∀ n, ‖xn n‖ ≤ R) →
      ∃ (x : H a b) (phi : ℕ → ℕ), StrictMono phi ∧
        ∀ ell : H a b →L[ℝ] ℝ,
          Tendsto (fun n => ell (xn (phi n))) atTop (𝓝 (ell x)) := by
  intro xn hbdd
  obtain ⟨R, hR⟩ := hbdd
  exact exists_forall_tendsto_subseq (E := H a b) xn R hR

end QW5.Wseq.ControlNoRiesz
