import LCC15_Drift4
import LCC19_Statement
import LCC19_p15Drift3
/-! For the wider class of motions: what LCC15_Drift4 proves of a motion, changed in 3 places where the wider class asks for it. The first change, told by the slice's names, and as a sum over the shift and its slopes. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC19.Drift
open LCC15
open LCC15.Drift hiding Ns_D Ns_c1 Ns_pos Ns_sq bit_drift dens_cross fo_D gg_eq h_xi in_pos lie_sym mix_cross sD_sym start_is uu_c1 uu_nn xi_c1
open LCC3
open LCC1 hiding start
open LCC2 hiding u1
open LCC13 hiding cross
open LCC4 (HasD D_near)
open LCC9 (spread Glued)
open LCC10 hiding Same Bump cross lin start xi
variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A : ℝ} {S : Story k}
section one
variable (M : Motion w K J A S)
include M
lemma sD_sym (oJ : IsOpen J) {e : Event} (he : e 0 ∈ J) (c : Fin 4) (i j : Fin 3) : sD S.h e c i j = sD S.h e c j i := h_sym M he oJ c i j
lemma lie_sym (oJ : IsOpen J) {e : Event} (he : e 0 ∈ J) (ξ : Fin 3 → Event → ℝ) (i j : Fin 3) : lie S ξ e i j = lie S ξ e j i := by
  unfold lie; refine Finset.sum_congr rfl fun l _ => ?_
  rw [sD_sym M oJ he, M.symm he l j, M.symm he l i]; ring
lemma fo_D {e : Event} (he : e 0 ∈ J) (c : Fin 4) : D c (fo S) e = S.root e * (S.N e)⁻¹ * (1 / 2 * (∑ i, ∑ j, S.q e i j * sD S.h e c i j) - (S.N e)⁻¹ * D c S.N e) :=
  (Fo_D (N := S.N) (h := S.h) (M.N.2 e he) (qi_inv (M.det he)) (M.det he) (q_sym M he) ((M.n1 he).differentiableAt (by simp)) (fun i j => (M.h2 he i j).differentiableAt (by simp)) c).v
lemma gg_eq (oJ : IsOpen J) {e : Event} (he : e 0 ∈ J) (i : Fin 3) : gg S e i = 1 / 2 * ∑ a, ∑ b, S.q e a b * sD S.h e i.succ a b := by
  unfold gg ga; simp only [Fin.sum_univ_three]; rw [q_sym M he 1 0, q_sym M he 2 0, q_sym M he 2 1]
  have a := fun c => sD_sym M oJ he c 1 0; have b := fun c => sD_sym M oJ he c 2 0; have c := fun c => sD_sym M oJ he c 2 1
  simp only [a, b, c]
  fin_cases i <;> simp [a, b, c] <;> ring
/-- the closed form starts to change as said -/
theorem start_is (oJ : IsOpen J) (ξ : Fin 3 → Event → ℝ) {e : Event} (he : e 0 ∈ J) :
    HasDerivAt (fun s : ℝ => Gs (s, dat w S ξ e)) (start w S ξ e) 0 := by
  refine (Gs_line (M.N.2 e he) _ _ _ _ _ _ _ _ _).congr_deriv ?_
  have n := (M.N.2 e he).ne'
  have r := (root0 M he).ne'
  have u : ∀ i j, u1 S ξ e i j = -(1 / 2) * up (S.q e) (lie S ξ e) i j := fun i j => by unfold u1 up; simp only [Fin.sum_univ_three]; ring
  have tw : S.root e * ∑ i, ∑ j, tt S e i j * lie S ξ e i j = S.root e * (∑ i, ∑ j, S.mb e i j * up (S.q e) (lie S ξ e) j i - S.grow e * ∑ i, up (S.q e) (lie S ξ e) i i) := by
    unfold tt up; simp only [Fin.sum_univ_three]
    rw [lie_sym M oJ he ξ 1 0, lie_sym M oJ he ξ 2 0, lie_sym M oJ he ξ 2 1]; ring
  unfold start
  rw [tw, fo_D M he 0]
  simp only [fun i : Fin 3 => fo_D M he i.succ, gg_eq M oJ he, u]
  have th : 1 / 2 * (∑ i, ∑ j, S.q e i j * sD S.h e 0 i j) = S.θ e := by
    unfold Story.θ Story.U up; simp only [Fin.sum_univ_three]; rw [sD_sym M oJ he 0 1 0, sD_sym M oJ he 0 2 0, sD_sym M oJ he 0 2 1]; ring
  rw [th, sig_root M he, grow_sum]
  simp only [mb_eq M he, Story.θ]
  generalize up (S.q e) (lie S ξ e) = X
  generalize S.U e = U
  generalize S.sig e = sg
  generalize dv ξ e = σ
  generalize D 0 S.N e = n0
  generalize (fun i : Fin 3 => ∑ a, ∑ b, S.q e a b * sD S.h e i.succ a b) = Q
  simp only [Fin.sum_univ_three]
  simp
  field_simp
  ring
end one
end LCC19.Drift
