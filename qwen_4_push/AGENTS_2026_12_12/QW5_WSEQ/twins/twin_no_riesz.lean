import QW5W_Seq

/-! # Twin 2 — the Riesz representative is dropped from the limit: the conclusion is claimed with
the zero element instead of the weak limit (must NOT compile) -/

noncomputable section

open Filter Topology
open QW5.S2bBuild
open scoped Topology

namespace QW5.Wseq.TwinNoRiesz

theorem twin_no_riesz (a b : ℝ) :
    ∀ (xn : ℕ → H a b), (∃ R : ℝ, ∀ n, ‖xn n‖ ≤ R) →
      ∃ (phi : ℕ → ℕ), StrictMono phi ∧
        ∀ ell : H a b →L[ℝ] ℝ,
          Tendsto (fun n => ell (xn (phi n))) atTop (𝓝 (ell 0)) := by
  intro xn hbdd
  obtain ⟨R, hR⟩ := hbdd
  obtain ⟨x, phi, hphi, hconv⟩ := exists_forall_tendsto_subseq (E := H a b) xn R hR
  exact ⟨phi, hphi, hconv⟩

end QW5.Wseq.TwinNoRiesz
