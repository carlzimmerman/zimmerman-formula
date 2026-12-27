import LCC13_Two4
import LCC19_Statement
import LCC19_Grow
import LCC19_p13Two3
/-! For the wider class of motions: what LCC13_Two4 proves of a motion, changed in 8 places where the wider class asks for it. Two motions in one state: the bending's change, from the twist's rate for every constant change of the shape. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC19
open LCC13
open LCC1 LCC2 LCC3
open LCC4 (HasD D_near spot_emb emb)
open LCC9 (Glued cube slab door)
open LCC10 hiding Same Bump
variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A : ℝ} {S S' : Story k} {t : ℝ}
section one
variable (oJ : IsOpen J) (M : Motion w K J A S) {e : Event} (he : e 0 ∈ J)
include M he
/-- the twist's rate, term by term -/
lemma tw_rate (oJ : IsOpen J) (hA : 0 < A) (hK : Stuff K A) (E : Shape) : D 0 (S.tw E) e = D 0 S.root e * (∑ i, ∑ j, S.mb e i j * up (S.q e) E j i - S.grow e * ∑ i, up (S.q e) E i i)
    + S.root e * (∑ i, ∑ j, (D 0 (fun z => S.mb z i j) e * up (S.q e) E j i + S.mb e i j * ∑ l, D 0 (fun z => S.q z j l) e * E l i)
      - (D 0 S.grow e * ∑ i, up (S.q e) E i i + S.grow e * ∑ i, ∑ l, D 0 (fun z => S.q z i l) e * E l i)) := by
  have r := D_line ((root_c2 M he).differentiableAt (by simp)) 0
  have g := D_line ((grow_c1 M he oJ hA hK).differentiableAt (by simp)) 0
  have b := fun i j => D_line ((mb_c1 M he oJ hA hK i j).differentiableAt (by simp)) 0
  have q := fun i j => D_line ((q_c2 M he i j).differentiableAt (by simp)) 0
  have u := fun i j => HasDerivAt.fun_sum (u := Finset.univ) fun l (_ : l ∈ Finset.univ) => (q i l).mul_const (E l j)
  have x := r.fun_mul ((HasDerivAt.fun_sum (u := Finset.univ) fun i (_ : i ∈ Finset.univ) => HasDerivAt.fun_sum (u := Finset.univ) fun j (_ : j ∈ Finset.univ) => (b i j).fun_mul (u j i)).fun_sub (g.fun_mul (HasDerivAt.fun_sum (u := Finset.univ) fun i (_ : i ∈ Finset.univ) => u i i)))
  have y := D_line ((tw_c1 M E he oJ hA hK).differentiableAt (by simp)) 0
  refine y.unique (x.congr_deriv ?_)
  simp only [zero_smul, add_zero]; rfl
include oJ
/-- k^ij is the same read either way, and so is its rate -/
lemma twist_sym (hA : 0 < A) (hK : Stuff K A) (i l : Fin 3) : ∑ j, (D 0 (fun z => S.mb z i j) e * S.q e j l + S.mb e i j * D 0 (fun z => S.q z j l) e) = ∑ j, (D 0 (fun z => S.mb z l j) e * S.q e j i + S.mb e l j * D 0 (fun z => S.q z j i) e) := by
  have b := fun i j => D_line ((mb_c1 M he oJ hA hK i j).differentiableAt (by simp)) 0
  have q := fun i j => D_line ((q_c2 M he i j).differentiableAt (by simp)) 0
  have x := fun i l => HasDerivAt.fun_sum (u := Finset.univ) fun j (_ : j ∈ Finset.univ) => (b i j).fun_mul (q j l)
  have y : ∀ z : Event, z 0 ∈ J → ∑ j, S.mb z i j * S.q z j l = ∑ j, S.mb z l j * S.q z j i := fun z hz => by
    have s := fun i j => bend_symm M hz i j oJ; have s' := q_sym M hz
    unfold Story.mb up; simp only [Fin.sum_univ_three]
    rw [s 1 0, s 2 0, s 2 1]
    fin_cases i <;> fin_cases l <;> simp only [Fin.zero_eta, Fin.mk_one, Fin.reduceFinMk, s' 1 0, s' 2 0, s' 2 1] <;> ring
  have n : ∀ᶠ r in 𝓝 (0 : ℝ), (e + r • (Pi.single 0 1 : Event)) 0 ∈ J := by
    have c : ContinuousAt (fun r : ℝ => (e + r • (Pi.single 0 1 : Event)) 0) 0 := by fun_prop
    exact c.eventually (by simpa using oJ.mem_nhds he)
  have a := (x i l).unique ((x l i).congr_of_eventuallyEq (n.mono fun r hr => y _ hr))
  simpa only [zero_smul, add_zero] using a
end one
section two
variable (oJ : IsOpen J) (hA : 0 < A) (hK : Stuff K A) (M : Motion w K J A S) (M' : Motion w K J A S') (ht : t ∈ J) (s : Same t S S') (T : Told w t S S')
include M M' ht s T
/-- the volume and h^ij: how their rates differ -/
lemma root_diff {e : Event} (he : e 0 = t) : D 0 S'.root e - D 0 S.root e = 3 * (S'.sig e - S.sig e) * S.root e := by
  have he' : e 0 ∈ J := by rwa [he]
  have a := grow_eq M he'; have a' := grow_eq M' he'
  rw [T.clock e he, s_grow s he] at a'
  rw [root_rate M he', root_rate M' he', s_root s he]
  have : S'.θ e - S.θ e = 3 * (S'.sig e - S.sig e) := by linarith
  rw [← mul_sub, this]; ring
lemma q_diff {e : Event} (he : e 0 = t) (i j : Fin 3) : D 0 (fun z => S'.q z i j) e - D 0 (fun z => S.q z i j) e = -2 * (S'.sig e - S.sig e) * S.q e i j := by
  have he' : e 0 ∈ J := by rwa [he]
  have c := fun a b => shape_change M M' ht s T he a b
  have c' : ∀ a b, sD S'.h e 0 a b = sD S.h e 0 a b + 2 * (S'.sig e - S.sig e) * S.h e a b := fun a b => by
    have : sD S'.h e 0 a b - sD S.h e 0 a b = _ := c a b
    linarith
  rw [q_rate M he', q_rate M' he', s_q s he]
  have x : ∑ a, ∑ b, S.q e i a * S.h e a b * S.q e b j = S.q e i j := by
    have : ∀ a, ∑ b, S.q e i a * S.h e a b * S.q e b j = S.q e i a * if a = j then 1 else 0 := fun a => by rw [← hq M he' a j, Finset.mul_sum]; exact Finset.sum_congr rfl fun b _ => by ring
    simp only [this]; simp
  rw [← x]; simp only [c', Fin.sum_univ_three]; ring
include oJ hA hK
theorem bend_change {e : Event} (he : e 0 = t) (i j : Fin 3) :
    D 0 (fun z => S'.mb z i j) e - D 0 (fun z => S.mb z i j) e = (S'.sig e - S.sig e) * ((if i = j then S.grow e else 0) - 3 * S.mb e i j) := by
  have he' : e 0 ∈ J := by rwa [he]
  have r0 := (root0 M he').ne'
  obtain ⟨τ, hτ⟩ : ∃ x, x = S'.sig e - S.sig e := ⟨_, rfl⟩
  have rd := root_diff M M' ht s T he
  have qd := q_diff M M' ht s T he
  -- the change, and what is to vanish
  obtain ⟨β, hβ⟩ : ∃ β : Shape, ∀ i j, D 0 (fun z => S'.mb z i j) e = D 0 (fun z => S.mb z i j) e + β i j := ⟨fun i j => D 0 (fun z => S'.mb z i j) e - D 0 (fun z => S.mb z i j) e, fun i j => by ring⟩
  obtain ⟨κ, hκ⟩ : ∃ κ, D 0 S'.grow e = D 0 S.grow e + κ := ⟨D 0 S'.grow e - D 0 S.grow e, by ring⟩
  have q' : ∀ i j, D 0 (fun z => S'.q z i j) e = D 0 (fun z => S.q z i j) e - 2 * τ * S.q e i j := fun i j => by have := qd i j; rw [← hτ] at this; linarith
  have r' : D 0 S'.root e = D 0 S.root e + 3 * τ * S.root e := by rw [← hτ] at rd; linarith
  have tr : κ = ∑ i, β i i := by
    have x : ∀ (S : Story k) (M : Motion w K J A S), D 0 S.grow e = ∑ i, D 0 (fun z => S.mb z i i) e := fun S M => by
      have a := D_line ((grow_c1 M he' oJ hA hK).differentiableAt (by simp)) 0
      have b := HasDerivAt.fun_sum (u := Finset.univ) fun i (_ : i ∈ Finset.univ) => D_line ((mb_c1 M he' oJ hA hK i i).differentiableAt (by simp)) 0
      exact a.unique (b.congr_of_eventuallyEq (Eventually.of_forall fun r => grow_sum))
    have a := x S M; have a' := x S' M'
    simp only [hβ, hκ, Finset.sum_add_distrib] at a'; linarith
  obtain ⟨C, hC⟩ : ∃ C : Shape, ∀ i j, C i j = β i j + 3 * τ * S.mb e i j - (τ * S.grow e + κ) * if i = j then 1 else 0 := ⟨_, fun _ _ => rfl⟩
  have key : ∀ E : Shape, (∀ i j, E i j = E j i) → ∑ i, ∑ j, C i j * up (S.q e) E j i = 0 := fun E hE => by
    have a := tw_diff oJ hA hK M M' ht s T hE he
    rw [tw_rate M he' oJ hA hK, tw_rate M' he' oJ hA hK, s_root s he, s_mb s he, s_q s he, s_grow s he, ← hτ] at a
    simp only [hβ, hκ, q', r'] at a
    have b : S.root e * ∑ i, ∑ j, C i j * up (S.q e) E j i = 0 := by
      simp only [hC, up, Fin.sum_univ_three] at a ⊢
      simp only [show (0 : Fin 3) = 1 ↔ False by decide, show (0 : Fin 3) = 2 ↔ False by decide, show (1 : Fin 3) = 0 ↔ False by decide, show (1 : Fin 3) = 2 ↔ False by decide, show (2 : Fin 3) = 0 ↔ False by decide, show (2 : Fin 3) = 1 ↔ False by decide, ite_true, ite_false, mul_one, mul_zero, sub_zero] at a ⊢
      linear_combination a
    exact (mul_eq_zero.1 b).resolve_left r0
  have sym : ∀ i l, ∑ j, C i j * S.q e j l = ∑ j, C l j * S.q e j i := fun i l => by
    have a := twist_sym oJ M he' hA hK i l; have a' := twist_sym oJ M' he' hA hK i l
    rw [s_mb s he, s_q s he] at a'
    simp only [hβ, q'] at a'
    have b : ∑ j, S.mb e i j * S.q e j l = ∑ j, S.mb e l j * S.q e j i := by
      have s := fun i j => bend_symm M he' i j oJ; have s' := q_sym M he'
      unfold Story.mb up; simp only [Fin.sum_univ_three]
      rw [s 1 0, s 2 0, s 2 1]
      fin_cases i <;> fin_cases l <;> simp only [Fin.zero_eta, Fin.mk_one, Fin.reduceFinMk, s' 1 0, s' 2 0, s' 2 1] <;> ring
    have c : ∀ i l, ∑ j, (if i = j then (1 : ℝ) else 0) * S.q e j l = S.q e i l := fun i l => by simp
    have d : ∀ i l, ∑ j, C i j * S.q e j l = ∑ j, β i j * S.q e j l + 3 * τ * ∑ j, S.mb e i j * S.q e j l - (τ * S.grow e + κ) * S.q e i l := fun i l => by
      rw [← c i l, Finset.mul_sum, Finset.mul_sum, ← Finset.sum_add_distrib, ← Finset.sum_sub_distrib]; exact Finset.sum_congr rfl fun j _ => by rw [hC]; ring
    rw [d, d, q_sym M he' i l]
    simp only [Finset.sum_add_distrib, add_mul, mul_sub, Finset.sum_sub_distrib] at a a' 
    have e1 : ∀ i l, ∑ j, S.mb e i j * (2 * τ * S.q e j l) = 2 * τ * ∑ j, S.mb e i j * S.q e j l := fun i l => by rw [Finset.mul_sum]; exact Finset.sum_congr rfl fun j _ => by ring
    rw [e1, e1] at a'
    linear_combination a' - a + (3 * τ + 2 * τ) * b
  have z : ∀ a b, ∑ j, C a j * S.q e j b = 0 := fun a b => by
    have x := key (fun i j => (if i = a ∧ j = b then 1 else 0) + if i = b ∧ j = a then 1 else 0) fun i j => by rw [add_comm]; congr 1 <;> simp only [and_comm]
    have y : ∑ i, ∑ j, C i j * up (S.q e) (fun i j => (if i = a ∧ j = b then 1 else 0) + if i = b ∧ j = a then 1 else 0) j i = ∑ j, C a j * S.q e j b + ∑ j, C b j * S.q e j a := by
      unfold up; simp only [Fin.sum_univ_three]
      fin_cases a <;> fin_cases b <;> simp <;> ring
    rw [y, sym b a] at x; linarith
  have C0 : ∀ i m, C i m = 0 := fun i m => by
    calc C i m = ∑ j, C i j * if j = m then 1 else 0 := by simp
      _ = ∑ j, C i j * ∑ l, S.q e j l * S.h e l m := by simp only [qh M he']
      _ = ∑ l, (∑ j, C i j * S.q e j l) * S.h e l m := by
        simp only [Finset.mul_sum, Finset.sum_mul]; rw [Finset.sum_comm]; exact Finset.sum_congr rfl fun _ _ => Finset.sum_congr rfl fun _ _ => by ring
      _ = 0 := by simp [z]
  have k0 : κ = 0 := by
    have g := grow_sum (S := S) (e := e)
    have a := C0 0 0; have b := C0 1 1; have c := C0 2 2
    rw [hC] at a b c; rw [Fin.sum_univ_three] at tr g
    simp only [ite_true, mul_one] at a b c
    linear_combination (-1 / 2) * (a + b + c) + (1 / 2) * tr * (-1) + (3 * τ / 2) * g * (-1)
  have a := C0 i j; rw [hC, k0] at a
  rw [hβ, ← hτ]
  by_cases h : i = j
  · rw [ite_eq_left h] at a ⊢; linarith
  · rw [ite_eq_right h] at a ⊢; linarith
end two
end LCC19
