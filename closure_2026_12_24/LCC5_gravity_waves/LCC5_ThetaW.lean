import LCC5_Tide
/-! The second change of the clock's theta for a bending of space alone; its first change is zero. -/
open Set Filter Topology
open scoped ContDiff
namespace LCC5
open LCC1 LCC2 LCC3 LCC4

/-- the first change of theta by H -/
noncomputable def thB (a p : ℝ) (H : Tab) (K : Slopes) : ℝ := (K 0 1 1 + K 0 2 2 + K 0 3 3) / (2 * a ^ 2) - (K 1 0 1 + K 2 0 2 + K 3 0 3) / a ^ 2 - p * (H 1 1 + H 2 2 + H 3 3) / a ^ 3 + 3 * p * H 0 0 / (2 * a)

set_option maxHeartbeats 4000000 in
set_option maxRecDepth 100000 in
lemma thetaW_jet {a : ℝ} (ha : 0 < a) (p : ℝ) {g : Fin 4 → Fin 4 → ℝ} {d : Fin 4 → Fin 4 → Fin 4 → ℝ} (f : Flat g d) {H : Tab} {K : Slopes} (hH : ∀ i j, H i j = H j i) (hK : ∀ c i j, K c i j = K c j i) :
    Jet (fun r s => Theta (met a (wp a g) H r s) (slo a p (wk a p g d) K r s)) (3 * p / a) 0 (thB a p H K) (thW a p g d H K) := by
  have t1 : (Fin.succ (0 : Fin 3)) = 1 := rfl
  have t2 : (Fin.succ (1 : Fin 3)) = 2 := rfl
  have t3 : (Fin.succ (2 : Fin 3)) = 3 := rfl
  have G := gam_jet ha p (wp a g) H (wk a p g d) K
  have I := inv_jet ha (wp a g) H
  have k := slo_jet a p (wk a p g d) K
  have L := lapse_jet ha (wp a g) H
  have D := fun c i j => (Jet.sum Finset.univ fun d _ => Jet.sum Finset.univ fun e _ => ((I i d).mul (k c d e)).mul (I e j)).neg
  have J := (Jet.sum Finset.univ fun a _ => ((((L.mul (L.mul L)).scale (1 / 2)).mul (D a 0 0)).neg.mul (I a 0)).sub (L.mul (D a a 0))).add
    (Jet.sum Finset.univ fun a _ => Jet.sum Finset.univ fun b _ => (G a a b).mul (L.mul (I b 0)).neg)
  refine (J.vals ?_ ?_ ?_ ?_).same fun r s => ?_
  · simp only [Fin.sum_univ_four]; simp [ev, evG, evk, Fin.sum_univ_four]; field_simp; ring
  · simp only [Fin.sum_univ_four]; simp [wp, wk, ev, evG, evk, cg, Fin.sum_univ_four, Fin.sum_univ_three, f.g0, f.g1, f.gt, f.d0, f.d1, f.dt]; field_simp; ring
  · simp only [Fin.sum_univ_four]; simp [thB, ev, evG, evk, cg, Fin.sum_univ_four, Fin.sum_univ_three, hH 1 0, hH 2 0, hH 3 0, hK _ 1 0, hK _ 2 0, hK _ 3 0]; field_simp; ring
  · simp only [Fin.sum_univ_four]
    simp [thW, dv, wp, wk, ev, evG, evk, cg, Fin.sum_univ_four, Fin.sum_univ_three, t1, t2, t3, f.g0, f.g1, f.gt, f.d0, f.d1, f.dt, f.gs 2 1, f.gs 3 1, f.gs 3 2, f.ds _ 2 1, f.ds _ 3 1, f.ds _ 3 2,
      hH 1 0, hH 2 0, hH 3 0, hH 2 1, hH 3 1, hH 3 2, hK _ 1 0, hK _ 2 0, hK _ 3 0, hK _ 2 1, hK _ 3 1, hK _ 3 2]
    field_simp; ring
  · unfold Theta clock dinv
    refine congrArg₂ (· + ·) (Finset.sum_congr rfl fun a _ => by ring) rfl

end LCC5
