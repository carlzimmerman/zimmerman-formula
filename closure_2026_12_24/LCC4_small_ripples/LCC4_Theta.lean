import LCC4_Rip
/-! The second change of the clock's theta. -/
open Set Filter Topology
open scoped ContDiff
namespace LCC4
open LCC1 LCC2 LCC3

/-- the first change of theta -/
noncomputable def thA (a p : ℝ) (H : Tab) (K : Slopes) : ℝ := (K 0 1 1 + K 0 2 2 + K 0 3 3) / (2 * a ^ 2) - (K 1 0 1 + K 2 0 2 + K 3 0 3) / a ^ 2 - p * (H 1 1 + H 2 2 + H 3 3) / a ^ 3 + 3 * p * H 0 0 / (2 * a)
/-- the second change of theta -/
noncomputable def thRS (a p A C : ℝ) (b Ad Cd : Fin 4 → ℝ) (bd : Fin 4 → Fin 4 → ℝ) (H : Tab) (K : Slopes) : ℝ :=
    H 0 0 * (3 * Cd 0 / 2 - bd 1 1 / (2 * a ^ 2) - bd 2 2 / (2 * a ^ 2) - bd 3 3 / (2 * a ^ 2) - 9 * A * p / (2 * a))
    + H 0 1 * (-(Cd 1 / a ^ 2) - 3 * b 1 * p / a ^ 3)
    + H 0 2 * (-(Cd 2 / a ^ 2) - 3 * b 2 * p / a ^ 3)
    + H 0 3 * (-(Cd 3 / a ^ 2) - 3 * b 3 * p / a ^ 3)
    + H 1 1 * (bd 1 1 / a ^ 4 - Cd 0 / a ^ 2 + A * p / a ^ 3 + 2 * C * p / a ^ 3)
    + H 1 2 * (bd 1 2 / a ^ 4 + bd 2 1 / a ^ 4)
    + H 1 3 * (bd 1 3 / a ^ 4 + bd 3 1 / a ^ 4)
    + H 2 2 * (bd 2 2 / a ^ 4 - Cd 0 / a ^ 2 + A * p / a ^ 3 + 2 * C * p / a ^ 3)
    + H 2 3 * (bd 2 3 / a ^ 4 + bd 3 2 / a ^ 4)
    + H 3 3 * (bd 3 3 / a ^ 4 - Cd 0 / a ^ 2 + A * p / a ^ 3 + 2 * C * p / a ^ 3)
    + K 0 1 1 * (-(C / a ^ 2) - A / (2 * a ^ 2))
    + K 0 2 2 * (-(C / a ^ 2) - A / (2 * a ^ 2))
    + K 0 3 3 * (-(C / a ^ 2) - A / (2 * a ^ 2))
    + K 1 0 1 * (A / a ^ 2 + 2 * C / a ^ 2)
    + K 1 1 1 * (b 1 / (2 * a ^ 4))
    + K 1 1 2 * (b 2 / a ^ 4)
    + K 1 1 3 * (b 3 / a ^ 4)
    + K 1 2 2 * (-(b 1 / (2 * a ^ 4)))
    + K 1 3 3 * (-(b 1 / (2 * a ^ 4)))
    + K 2 0 2 * (A / a ^ 2 + 2 * C / a ^ 2)
    + K 2 1 1 * (-(b 2 / (2 * a ^ 4)))
    + K 2 1 2 * (b 1 / a ^ 4)
    + K 2 2 2 * (b 2 / (2 * a ^ 4))
    + K 2 2 3 * (b 3 / a ^ 4)
    + K 2 3 3 * (-(b 2 / (2 * a ^ 4)))
    + K 3 0 3 * (A / a ^ 2 + 2 * C / a ^ 2)
    + K 3 1 1 * (-(b 3 / (2 * a ^ 4)))
    + K 3 1 3 * (b 1 / a ^ 4)
    + K 3 2 2 * (-(b 3 / (2 * a ^ 4)))
    + K 3 2 3 * (b 2 / a ^ 4)
    + K 3 3 3 * (b 3 / (2 * a ^ 4))
section
variable {a : ℝ} (ha : 0 < a) (p A C : ℝ) (b Ad Cd : Fin 4 → ℝ) (bd : Fin 4 → Fin 4 → ℝ) {H : Tab} {K : Slopes} (hH : ∀ i j, H i j = H j i) (hK : ∀ c i j, K c i j = K c j i)
include ha hH hK

set_option maxHeartbeats 4000000 in
set_option maxRecDepth 100000 in
lemma theta_jet : Jet (fun r s => Theta (met a (rp a A C b) H r s) (slo a p (rk a p C Ad Cd bd) K r s)) (3 * p / a) (thA a p (rp a A C b) (rk a p C Ad Cd bd)) (thA a p H K) (thRS a p A C b Ad Cd bd H K) := by
  have G := gam_jet ha p (rp a A C b) H (rk a p C Ad Cd bd) K
  have I := inv_jet ha (rp a A C b) H
  have k := slo_jet a p (rk a p C Ad Cd bd) K
  have L := lapse_jet ha (rp a A C b) H
  have D := fun c i j => (Jet.sum Finset.univ fun d _ => Jet.sum Finset.univ fun e _ => ((I i d).mul (k c d e)).mul (I e j)).neg
  have J := (Jet.sum Finset.univ fun a _ => ((((L.mul (L.mul L)).scale (1 / 2)).mul (D a 0 0)).neg.mul (I a 0)).sub (L.mul (D a a 0))).add
    (Jet.sum Finset.univ fun a _ => Jet.sum Finset.univ fun b _ => (G a a b).mul (L.mul (I b 0)).neg)
  refine (J.vals ?_ ?_ ?_ ?_).same fun r s => ?_
  · simp only [Fin.sum_univ_four]; simp [ev, evG, evk, Fin.sum_univ_four]; field_simp; ring
  · simp only [Fin.sum_univ_four]; simp [thA, rp, rk, ev, evG, evk, cg, Fin.sum_univ_four, Fin.sum_univ_three]; field_simp; ring
  · simp only [Fin.sum_univ_four]; simp [thA, ev, evG, evk, cg, Fin.sum_univ_four, Fin.sum_univ_three, hH 1 0, hH 2 0, hH 3 0, hK _ 1 0, hK _ 2 0, hK _ 3 0]; field_simp; ring
  · simp only [Fin.sum_univ_four]
    simp [thRS, rp, rk, ev, evG, evk, cg, Fin.sum_univ_four, Fin.sum_univ_three, hH 1 0, hH 2 0, hH 3 0, hH 2 1, hH 3 1, hH 3 2, hK _ 1 0, hK _ 2 0, hK _ 3 0, hK _ 2 1, hK _ 3 1, hK _ 3 2]
    field_simp; ring
  · unfold Theta clock dinv
    refine congrArg₂ (· + ·) (Finset.sum_congr rfl fun a _ => by ring) rfl

end

end LCC4
