import LCC15_Drift3
/-! The first change, told by the slice's names, and as a sum over the shift and its slopes. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC15.Drift
open LCC1 LCC2 LCC3 LCC13
open LCC4 (HasD D_near)
open LCC9 (spread Glued)
open LCC10 hiding Same Bump

variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A : ℝ} {S : Story k}

/-- slopes of sqrt(h) over N -/
noncomputable def fo (S : Story k) (e : Event) : ℝ := S.root e / S.N e
/-- k^ij - k h^ij -/
noncomputable def tt (S : Story k) (e : Event) (i j : Fin 3) : ℝ := (∑ l, S.mb e i l * S.q e l j) - S.grow e * S.q e i j
/-- how the action starts to change -/
noncomputable def start (w : Law) (S : Story k) (ξ : Fin 3 → Event → ℝ) (e : Event) : ℝ :=
  kap0 w * (-(S.root e * ∑ i, ∑ j, tt S e i j * lie S ξ e i j) + (-(D 0 (fo S) e * dv ξ e) + ∑ i : Fin 3, D i.succ (fo S) e * D 0 (ξ i) e))
/-- the same by the shift and its slopes -/
noncomputable def al (w : Law) (S : Story k) (e : Event) (l : Fin 3) : ℝ := -(kap0 w * S.root e * ∑ i, ∑ j, tt S e i j * sD S.h e l.succ i j)
noncomputable def be (w : Law) (S : Story k) (e : Event) (c : Fin 4) (l : Fin 3) : ℝ :=
  (Fin.cons (kap0 w * D l.succ (fo S) e) fun m : Fin 3 => -(kap0 w * (S.root e * ∑ j, (tt S e m j * S.h e l j + tt S e j m * S.h e j l) + if m = l then D 0 (fo S) e else 0)) : Fin 4 → ℝ) c
lemma start_eq (ξ : Fin 3 → Event → ℝ) (e : Event) : start w S ξ e = ∑ l, al w S e l * ξ l e + ∑ c, ∑ l, be w S e c l * D c (ξ l) e := by
  unfold start al be lie dv
  rw [Fin.sum_univ_succ (n := 3)]
  simp only [Fin.cons_zero, Fin.cons_succ, Fin.sum_univ_three]
  simp
  ring

section one
variable (M : Motion w K J A S)
include M
lemma sD_sym (oJ : IsOpen J) {e : Event} (he : e 0 ∈ J) (c : Fin 4) (i j : Fin 3) : sD S.h e c i j = sD S.h e c j i := h_sym M he oJ c i j
lemma lie_sym (oJ : IsOpen J) {e : Event} (he : e 0 ∈ J) (ξ : Fin 3 → Event → ℝ) (i j : Fin 3) : lie S ξ e i j = lie S ξ e j i := by
  unfold lie; refine Finset.sum_congr rfl fun l _ => ?_
  rw [sD_sym M oJ he, M.symm he l j, M.symm he l i]; ring
lemma fo_D {e : Event} (he : e 0 ∈ J) (c : Fin 4) : D c (fo S) e = S.root e * (S.N e)⁻¹ * (1 / 2 * (∑ i, ∑ j, S.q e i j * sD S.h e c i j) - (S.N e)⁻¹ * D c S.N e) :=
  (Fo_D (N := S.N) (h := S.h) (M.N.2 e he) (qi_inv (M.det he)) (M.det he) (q_sym M he) ((M.n2 he).differentiableAt (by simp)) (fun i j => (M.h2 he i j).differentiableAt (by simp)) c).v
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
end LCC15.Drift
