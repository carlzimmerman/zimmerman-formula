import LCC5_LagW
import LCC5_ThetaW
import LCC5_Both
/-! Gravity's part of the action: its second change for a bending of space alone. -/
open Set Filter Topology
open scoped ContDiff
namespace LCC5
open LCC1 LCC2 LCC3 LCC4

lemma gravW_jet {a : ℝ} (ha : 0 < a) (p : ℝ) {g : Fin 4 → Fin 4 → ℝ} {d : Fin 4 → Fin 4 → Fin 4 → ℝ} (f : Flat g d) {H : Tab} {K : Slopes} (hH : ∀ i j, H i j = H j i) (hK : ∀ c i j, K c i j = K c j i) (lam Lam : ℝ) :
    ∃ x y z, Jet (fun r s => gra lam Lam (met a (wp a g) H r s) (slo a p (wk a p g d) K r s)) x y z (gravW a p g d H K lam Lam) := by
  obtain ⟨x, y, z, J⟩ := lagW_jet ha p f hH hK
  have T := thetaW_jet ha p f hH hK
  have t1 : (Fin.succ (0 : Fin 3)) = 1 := rfl
  have t2 : (Fin.succ (1 : Fin 3)) = 2 := rfl
  have t3 : (Fin.succ (2 : Fin 3)) = 3 := rfl
  have tr : ∑ i, ev 1 a i * wp a g i i = 0 := by simp only [Fin.sum_univ_four, wp, f.g0, f.gt]; ring_nf; simp [ev]; ring
  have V := (vol_jet ha (wp a g) H).vals (x' := a ^ 3) (a' := 0) rfl (by rw [tr]; ring) rfl (c' := -(a / 2) * gH g H)
    (by simp [Fin.sum_univ_four, Fin.sum_univ_three, wp, ev, gH, t1, t2, t3, f.g0, f.g1, f.gt, f.gs 2 1, f.gs 3 1, f.gs 3 2, hH 2 1, hH 3 1, hH 3 2]; field_simp; ring)
  refine ⟨_, _, _, (((J.sub ((V.mul (T.mul T)).scale lam)).sub (V.scale (2 * Lam))).vals rfl rfl rfl ?_).same fun r s => by unfold gra; ring⟩
  unfold gravW
  field_simp; ring

end LCC5
