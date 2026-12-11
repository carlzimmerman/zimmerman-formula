import BHS1.H.Bifurcation

/-! BHS1 A10 MUTATE twin: two planted false statements. Each block must fail (one error each);
`lake env lean BHS1_A10_MUTATE.lean` must exit 1. -/

namespace BHS1H.A10.Mutate
open Filter Topology BHS1H.A10

/-- FALSE: the PG clock has a finite limit (0) at the bifurcation sphere. -/
theorem mut_Tp_finite {M : ℝ} (hM : 0 < M) : Tendsto (fun r => Tp M 0 r) (𝓝[>] (2 * M)) (𝓝 0) := by
  exact (bifurcation_path hM).2.2.1

/-- FALSE: the two PG clocks differ by a constant on region I. -/
theorem mut_branches_same {M : ℝ} (hM : 0 < M) : ∃ c : ℝ, ∀ t r, 2 * M < r → Tp M t r - Tm M t r = c := by
  exact ⟨0, fun t r _ => by unfold Tp Tm; ring⟩

end BHS1H.A10.Mutate
