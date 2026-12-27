import LCC13_Two5
/-! Two motions in one state: the change of matter's energy. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC13
open LCC1 LCC2 LCC3
open LCC4 (HasD D_near spot_emb emb emb_zero emb_succ)
open LCC9 (Glued cube slab door)
open LCC10 hiding Same Bump

variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A : ℝ} {S S' : Story k} {t : ℝ}

/-- energy and momentum of a bit: gamma^2 = 1 + h^ij p_i p_j -/
lemma gam_mom (M : Motion w K J A S) {e : Event} (he : e 0 ∈ J) (j : Fin k) : S.gam j e ^ 2 = 1 + ∑ i, ∑ l, S.q (spot (S.F.v j) e) i l * S.mom j e i * S.mom j e l := by
  have he' : (spot (S.F.v j) e) 0 ∈ J := he
  have o := own_pos M he j
  have o2 : S.own j e ^ 2 = S.N (spot (S.F.v j) e) ^ 2 - sq (S.h (spot (S.F.v j) e)) (dash (S.F.v j) e) := Real.sq_sqrt (Real.sqrt_pos.1 o).le
  have k1 : ∀ i m, ∑ l, S.q (spot (S.F.v j) e) i l * S.h (spot (S.F.v j) e) l m = if i = m then 1 else 0 := fun i m => qh M he' i m
  have k2 : ∀ i, ∑ l, S.q (spot (S.F.v j) e) i l * (∑ m, S.h (spot (S.F.v j) e) l m * dash (S.F.v j) e m) = dash (S.F.v j) e i := fun i => by
    have : ∑ l, S.q (spot (S.F.v j) e) i l * (∑ m, S.h (spot (S.F.v j) e) l m * dash (S.F.v j) e m) = ∑ m, (∑ l, S.q (spot (S.F.v j) e) i l * S.h (spot (S.F.v j) e) l m) * dash (S.F.v j) e m := by
      simp only [Finset.mul_sum, Finset.sum_mul]; rw [Finset.sum_comm]; exact Finset.sum_congr rfl fun _ _ => Finset.sum_congr rfl fun _ _ => by ring
    rw [this]; simp only [k1]; simp
  have k3 : ∑ i, ∑ l, S.q (spot (S.F.v j) e) i l * S.mom j e i * S.mom j e l = sq (S.h (spot (S.F.v j) e)) (dash (S.F.v j) e) / S.own j e ^ 2 := by
    calc ∑ i, ∑ l, S.q (spot (S.F.v j) e) i l * S.mom j e i * S.mom j e l
        = ∑ i, S.mom j e i * (∑ l, S.q (spot (S.F.v j) e) i l * (∑ m, S.h (spot (S.F.v j) e) l m * dash (S.F.v j) e m)) / S.own j e := by
          refine Finset.sum_congr rfl fun i _ => ?_
          rw [Finset.mul_sum, Finset.sum_div]; exact Finset.sum_congr rfl fun l _ => by unfold Story.mom; ring
      _ = _ := by
          simp only [k2]; unfold Story.mom sq
          simp only [Fin.sum_univ_three]; field_simp
  rw [k3]; unfold Story.gam
  have : S.N (spot (S.F.v j) e) ^ 2 = S.own j e ^ 2 + sq (S.h (spot (S.F.v j) e)) (dash (S.F.v j) e) := by linarith
  rw [div_pow, this]; field_simp
/-- its rate -/
lemma gam_rate (oJ : IsOpen J) (M : Motion w K J A S) {e : Event} (he : e 0 ∈ J) (j : Fin k) : 2 * S.gam j e * D 0 (S.gam j) e = ∑ i, ∑ l, ((D 0 (fun z => S.q z i l) (spot (S.F.v j) e) + ∑ m : Fin 3, dash (S.F.v j) e m * D m.succ (fun z => S.q z i l) (spot (S.F.v j) e)) * S.mom j e i * S.mom j e l
    + S.q (spot (S.F.v j) e) i l * D 0 (fun z => S.mom j z i) e * S.mom j e l + S.q (spot (S.F.v j) e) i l * S.mom j e i * D 0 (fun z => S.mom j z l) e) := by
  have he' : (spot (S.F.v j) e) 0 ∈ J := he
  have g := D_line ((gam_c1 M he j).differentiableAt (by simp)) 0
  have m := fun i => D_line ((mom_c1 M he j i).differentiableAt (by simp)) 0
  have dv : ∀ i : Fin 3, DifferentiableAt ℝ (fun z => S.F.v j z i) e := fun i => (M.v1 he j i).differentiableAt (by simp)
  have dq : ∀ i l, DifferentiableAt ℝ (fun z => S.q z i l) (spot (S.F.v j) e) := fun i l => (q_c2 M he' i l).differentiableAt (by simp)
  have ds : ∀ i l, DifferentiableAt ℝ (fun z => S.q (spot (S.F.v j) z) i l) e := fun i l => (dq i l).comp e ((spot_c1 M he j).differentiableAt (by simp))
  have q := fun i l => D_line (ds i l) 0
  have a := HasDerivAt.fun_sum (u := Finset.univ) fun i (_ : i ∈ Finset.univ) => HasDerivAt.fun_sum (u := Finset.univ) fun l (_ : l ∈ Finset.univ) => ((q i l).fun_mul (m i)).fun_mul (m l)
  have b := g.fun_pow 2
  have n : ∀ᶠ r in 𝓝 (0 : ℝ), (e + r • (Pi.single 0 1 : Event)) 0 ∈ J := by
    have c : ContinuousAt (fun r : ℝ => (e + r • (Pi.single 0 1 : Event)) 0) 0 := by fun_prop
    exact c.eventually (by simpa using oJ.mem_nhds he)
  have u := b.unique ((a.const_add 1).congr_of_eventuallyEq (n.mono fun r hr => gam_mom M hr j))
  simp only [zero_smul, add_zero, Nat.cast_ofNat, Nat.add_one_sub_one, pow_one] at u
  rw [u]
  refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun l _ => ?_
  rw [D_at_spot dv (dq i l)]; ring

section two
variable (oJ : IsOpen J) (hA : 0 < A) (hK : Stuff K A) (M : Motion w K J A S) (M' : Motion w K J A S') (ht : t ∈ J) (s : Same t S S') (T : Told w t S S')
include oJ hA hK M M' ht s T
theorem gam_change {e : Event} (he : e 0 = t) (j : Fin k) :
    (K j).M (place e) * (D 0 (S'.gam j) e - D 0 (S.gam j) e) = -((K j).M (place e) * (S'.sig (spot (S.F.v j) e) - S.sig (spot (S.F.v j) e)) * (S.gam j e - 1 / S.gam j e)) := by
  have he' : e 0 ∈ J := by rwa [he]
  have hz : (spot (S.F.v j) e) 0 = t := he
  have g0 : 0 < S.gam j e := div_pos (M.N.2 (spot (S.F.v j) e) he') (own_pos M he' j)
  have a := gam_rate oJ M he' j; have a' := gam_rate oJ M' he' j
  have γ := gam_mom M he' j
  have ge : S'.gam j e = S.gam j e := by unfold Story.gam; rw [own_same M ht s T j he, s_spot s j he, T.clock (spot (S.F.v j) e) he]
  have qe : S'.q (spot (S.F.v j) e) = S.q (spot (S.F.v j) e) := s_q s hz
  have qs : ∀ (i l : Fin 3) (m : Fin 3), D m.succ (fun z => S'.q z i l) (spot (S.F.v j) e) = D m.succ (fun z => S.q z i l) (spot (S.F.v j) e) := fun i l m =>
    D_slice (fun z hz => (q_c2 M' (by rwa [hz]) i l).differentiableAt (by simp)) (fun z hz => (q_c2 M (by rwa [hz]) i l).differentiableAt (by simp)) (fun z hz => by rw [s_q s hz]) m hz
  have qt : ∀ i l, D 0 (fun z => S'.q z i l) (spot (S.F.v j) e) = D 0 (fun z => S.q z i l) (spot (S.F.v j) e) - 2 * (S'.sig (spot (S.F.v j) e) - S.sig (spot (S.F.v j) e)) * S.q (spot (S.F.v j) e) i l := fun i l => by
    have := q_diff M M' ht s T hz i l; linarith
  have pd := mom_change oJ hA hK M M' ht s T he j
  rw [ge, s_spot s j he, dash_same M ht s T j he, qe] at a'
  simp only [mom_same M ht s T j he, qs, qt] at a'
  set M0 := (K j).M (place e)
  set τ := S'.sig (spot (S.F.v j) e) - S.sig (spot (S.F.v j) e)
  have key : 2 * S.gam j e * (M0 * (D 0 (S'.gam j) e - D 0 (S.gam j) e)) = -(2 * M0 * τ * (S.gam j e ^ 2 - 1)) := by
    have b : 2 * S.gam j e * (M0 * (D 0 (S'.gam j) e - D 0 (S.gam j) e)) = M0 * (2 * S.gam j e * D 0 (S'.gam j) e) - M0 * (2 * S.gam j e * D 0 (S.gam j) e) := by ring
    rw [b, a, a', γ, add_sub_cancel_left, Finset.mul_sum, Finset.mul_sum, ← Finset.sum_sub_distrib, Finset.mul_sum, ← Finset.sum_neg_distrib]
    refine Finset.sum_congr rfl fun i _ => ?_
    rw [Finset.mul_sum, Finset.mul_sum, ← Finset.sum_sub_distrib, Finset.mul_sum, ← Finset.sum_neg_distrib]
    refine Finset.sum_congr rfl fun l _ => ?_
    have x := pd i; have y := pd l
    linear_combination (S.q (spot (S.F.v j) e) i l * S.mom j e l) * x + (S.q (spot (S.F.v j) e) i l * S.mom j e i) * y
  have g1 := g0.ne'
  have : M0 * (D 0 (S'.gam j) e - D 0 (S.gam j) e) = -(M0 * τ * (S.gam j e ^ 2 - 1)) / S.gam j e := by rw [eq_div_iff g1]; linarith
  rw [this]; field_simp
end two
end LCC13
