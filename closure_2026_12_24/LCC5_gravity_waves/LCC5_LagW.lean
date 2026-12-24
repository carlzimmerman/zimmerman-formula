import LCC5_Tide
/-! The second change of Einstein's action by first slopes for a bending of space alone. -/
open Set Filter Topology
open scoped ContDiff
namespace LCC5
open LCC1 LCC2 LCC3 LCC4

set_option maxHeartbeats 4000000 in
set_option maxRecDepth 100000 in
lemma lagW_jet {a : ℝ} (ha : 0 < a) (p : ℝ) {g : Fin 4 → Fin 4 → ℝ} {d : Fin 4 → Fin 4 → Fin 4 → ℝ} (f : Flat g d) {H : Tab} {K : Slopes} (hH : ∀ i j, H i j = H j i) (hK : ∀ c i j, K c i j = K c j i) :
    ∃ x y z, Jet (fun r s => Lag (met a (wp a g) H r s) (slo a p (wk a p g d) K r s)) x y z (lagW a p g d H K) := by
  have G := gam_jet ha p (wp a g) H (wk a p g d) K
  have J := (vol_jet ha (wp a g) H).mul (tri_jet (inv_jet ha (wp a g) H) G G)
  refine ⟨_, _, _, (J.vals rfl rfl rfl ?_).same fun r s => lag_tri _ _⟩
  simp only [tri_left, tri_right, tri_diag, Fin.sum_univ_four]
  have t1 : (Fin.succ (0 : Fin 3)) = 1 := rfl
  have t2 : (Fin.succ (1 : Fin 3)) = 2 := rfl
  have t3 : (Fin.succ (2 : Fin 3)) = 3 := rfl
  simp [wp, ev, evG, cg, wk, lagW, dv, Fin.sum_univ_four, Fin.sum_univ_three, t1, t2, t3, f.g0, f.g1, f.gt, f.d0, f.d1, f.dt, f.gs 2 1, f.gs 3 1, f.gs 3 2, f.ds _ 2 1, f.ds _ 3 1, f.ds _ 3 2,
    hH 1 0, hH 2 0, hH 3 0, hH 2 1, hH 3 1, hH 3 2, hK _ 1 0, hK _ 2 0, hK _ 3 0, hK _ 2 1, hK _ 3 1, hK _ 3 2]
  field_simp; ring

end LCC5
