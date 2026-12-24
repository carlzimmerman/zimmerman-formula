import LCC4_Rip
/-! The second change of Einstein's action by first slopes: once by the ripple (clock rate A, shift b, size C), once by any H. The long formula was made by computer algebra and is checked here. -/
open Set Filter Topology
open scoped ContDiff
namespace LCC4
open LCC1 LCC2 LCC3

/-- the second change of Einstein's action -/
noncomputable def lagRS (a p A C : ℝ) (b Ad Cd : Fin 4 → ℝ) (bd : Fin 4 → Fin 4 → ℝ) (H : Tab) (K : Slopes) : ℝ :=
    H 0 0 * (bd 1 1 * p / 2 + bd 2 2 * p / 2 + bd 3 3 * p / 2 - 9 * C * p ^ 2 * a - 6 * Cd 0 * p * a ^ 2 + 9 * A * p ^ 2 * a)
    + H 0 1 * (2 * Ad 1 * p + 4 * Cd 1 * p + 6 * b 1 * p ^ 2 / a)
    + H 0 2 * (2 * Ad 2 * p + 4 * Cd 2 * p + 6 * b 2 * p ^ 2 / a)
    + H 0 3 * (2 * Ad 3 * p + 4 * Cd 3 * p + 6 * b 3 * p ^ 2 / a)
    + H 1 1 * (bd 1 1 * p / (2 * a ^ 2) - bd 2 2 * p / (2 * a ^ 2) - bd 3 3 * p / (2 * a ^ 2) + C * p ^ 2 / a - A * p ^ 2 / a + 2 * Cd 0 * p)
    + H 1 2 * (bd 1 2 * p / a ^ 2 + bd 2 1 * p / a ^ 2)
    + H 1 3 * (bd 1 3 * p / a ^ 2 + bd 3 1 * p / a ^ 2)
    + H 2 2 * (bd 2 2 * p / (2 * a ^ 2) - bd 1 1 * p / (2 * a ^ 2) - bd 3 3 * p / (2 * a ^ 2) + C * p ^ 2 / a - A * p ^ 2 / a + 2 * Cd 0 * p)
    + H 2 3 * (bd 2 3 * p / a ^ 2 + bd 3 2 * p / a ^ 2)
    + H 3 3 * (bd 3 3 * p / (2 * a ^ 2) - bd 1 1 * p / (2 * a ^ 2) - bd 2 2 * p / (2 * a ^ 2) + C * p ^ 2 / a - A * p ^ 2 / a + 2 * Cd 0 * p)
    + K 0 0 0 * (-(bd 1 1 * a / 2) - bd 2 2 * a / 2 - bd 3 3 * a / 2)
    + K 0 0 1 * (-(Ad 1 * a) + 3 * Cd 1 * a)
    + K 0 0 2 * (-(Ad 2 * a) + 3 * Cd 2 * a)
    + K 0 0 3 * (-(Ad 3 * a) + 3 * Cd 3 * a)
    + K 0 1 1 * (bd 2 2 / (2 * a) + bd 3 3 / (2 * a) - 2 * Cd 0 * a - bd 1 1 / (2 * a) - 2 * C * p + 2 * A * p)
    + K 0 1 2 * (-(bd 1 2 / a) - bd 2 1 / a)
    + K 0 1 3 * (-(bd 1 3 / a) - bd 3 1 / a)
    + K 0 2 2 * (bd 1 1 / (2 * a) + bd 3 3 / (2 * a) - 2 * Cd 0 * a - bd 2 2 / (2 * a) - 2 * C * p + 2 * A * p)
    + K 0 2 3 * (-(bd 2 3 / a) - bd 3 2 / a)
    + K 0 3 3 * (bd 1 1 / (2 * a) + bd 2 2 / (2 * a) - 2 * Cd 0 * a - bd 3 3 / (2 * a) - 2 * C * p + 2 * A * p)
    + K 1 0 0 * (bd 0 1 * a / 2 - 2 * Cd 1 * a - b 1 * p)
    + K 1 0 1 * (Ad 0 * a + Cd 0 * a + C * p - A * p)
    + K 1 0 2 * (bd 1 2 / a - bd 2 1 / a)
    + K 1 0 3 * (bd 1 3 / a - bd 3 1 / a)
    + K 1 1 1 * (bd 0 1 / (2 * a))
    + K 1 1 2 * (-(Ad 2 / a) - Cd 2 / a - b 2 * p / a ^ 2)
    + K 1 1 3 * (-(Ad 3 / a) - Cd 3 / a - b 3 * p / a ^ 2)
    + K 1 2 2 * (Ad 1 / a + Cd 1 / a + bd 0 1 / (2 * a) + b 1 * p / a ^ 2)
    + K 1 3 3 * (Ad 1 / a + Cd 1 / a + bd 0 1 / (2 * a) + b 1 * p / a ^ 2)
    + K 2 0 0 * (bd 0 2 * a / 2 - 2 * Cd 2 * a - b 2 * p)
    + K 2 0 1 * (bd 2 1 / a - bd 1 2 / a)
    + K 2 0 2 * (Ad 0 * a + Cd 0 * a + C * p - A * p)
    + K 2 0 3 * (bd 2 3 / a - bd 3 2 / a)
    + K 2 1 1 * (Ad 2 / a + Cd 2 / a + bd 0 2 / (2 * a) + b 2 * p / a ^ 2)
    + K 2 1 2 * (-(Ad 1 / a) - Cd 1 / a - b 1 * p / a ^ 2)
    + K 2 2 2 * (bd 0 2 / (2 * a))
    + K 2 2 3 * (-(Ad 3 / a) - Cd 3 / a - b 3 * p / a ^ 2)
    + K 2 3 3 * (Ad 2 / a + Cd 2 / a + bd 0 2 / (2 * a) + b 2 * p / a ^ 2)
    + K 3 0 0 * (bd 0 3 * a / 2 - 2 * Cd 3 * a - b 3 * p)
    + K 3 0 1 * (bd 3 1 / a - bd 1 3 / a)
    + K 3 0 2 * (bd 3 2 / a - bd 2 3 / a)
    + K 3 0 3 * (Ad 0 * a + Cd 0 * a + C * p - A * p)
    + K 3 1 1 * (Ad 3 / a + Cd 3 / a + bd 0 3 / (2 * a) + b 3 * p / a ^ 2)
    + K 3 1 3 * (-(Ad 1 / a) - Cd 1 / a - b 1 * p / a ^ 2)
    + K 3 2 2 * (Ad 3 / a + Cd 3 / a + bd 0 3 / (2 * a) + b 3 * p / a ^ 2)
    + K 3 2 3 * (-(Ad 2 / a) - Cd 2 / a - b 2 * p / a ^ 2)
    + K 3 3 3 * (bd 0 3 / (2 * a))

set_option maxHeartbeats 4000000 in
set_option maxRecDepth 100000 in
lemma lag_jet {a : ℝ} (ha : 0 < a) (p A C : ℝ) (b Ad Cd : Fin 4 → ℝ) (bd : Fin 4 → Fin 4 → ℝ) {H : Tab} {K : Slopes} (hH : ∀ i j, H i j = H j i) (hK : ∀ c i j, K c i j = K c j i) :
    ∃ x y z, Jet (fun r s => Lag (met a (rp a A C b) H r s) (slo a p (rk a p C Ad Cd bd) K r s)) x y z (lagRS a p A C b Ad Cd bd H K) := by
  have G := gam_jet ha p (rp a A C b) H (rk a p C Ad Cd bd) K
  have J := (vol_jet ha (rp a A C b) H).mul (tri_jet (inv_jet ha (rp a A C b) H) G G)
  refine ⟨_, _, _, (J.vals rfl rfl rfl ?_).same fun r s => lag_tri _ _⟩
  simp only [tri_left, tri_right, tri_diag, Fin.sum_univ_four]
  simp [rp, ev, evG, cg, rk, lagRS, Fin.sum_univ_four, hH 1 0, hH 2 0, hH 3 0, hH 2 1, hH 3 1, hH 3 2, hK _ 1 0, hK _ 2 0, hK _ 3 0, hK _ 2 1, hK _ 3 1, hK _ 3 2]
  field_simp; ring

end LCC4
