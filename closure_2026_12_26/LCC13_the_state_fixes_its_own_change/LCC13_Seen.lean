import LCC13_Seen1
import LCC13_Calm
import LCC13_Statement_2
/-! G5, G6, G7: the state told by the bending one would measure. The first step (the helper's part can differ by one number of the slice only) was found and proved by the second reader. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC13
open LCC1 LCC2 LCC3
open LCC4 (HasD D_near)
open LCC9 (Glued cube slab door)
open LCC10 hiding Same Bump

variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A : ℝ} {S S' : Story k} {t : ℝ}

/-- k_ij is the usual bending less the helper's part -/
lemma bend_usual (S : Story k) (e : Event) (i j : Fin 3) : S.bend e i j = S.usual e i j - S.h e i j * (S.sig e / S.N e) := by
  have z : ∀ (c : Fin 4) (l : Fin 3), D c (fun _ : Event => (0 : Space) l) e = 0 := fun c l => D_num _ c e
  unfold Story.bend LCC11.bowk LCC11.bow Story.usual Story.sig Story.root
  simp only [z]; simp

section one
variable (oJ : IsOpen J) (hA : 0 < A) (hK : Stuff K A) (M : Motion w K J A S) (ht : t ∈ J)
include M ht
/-- the mean bending from the usual one -/
lemma grow_usual {e : Event} (he : e 0 = t) : S.grow e = ∑ i, up (S.q e) (S.usual e) i i - 3 * (S.sig e / S.N e) := by
  have hJ : e 0 ∈ J := by rwa [he]
  have b : S.bend e = fun i j => S.usual e i j - (S.sig e / S.N e) * S.h e i j := by funext i j; rw [bend_usual]; ring
  have a : ∀ i, S.mb e i i = up (S.q e) (S.usual e) i i - S.sig e / S.N e := fun i => by
    have o := up_one M hJ (S.sig e / S.N e) i i
    simp only [ite_true, mul_one] at o
    rw [← o]; unfold Story.mb; rw [b]; simp only [up, mul_sub, Finset.sum_sub_distrib]
  rw [grow_tr, Finset.sum_congr rfl fun i _ => a i]; simp only [Fin.sum_univ_three]; ring

include hA in
/-- the helper's spreading sums to nothing round the box -/
lemma helper_none : Sum A t (LCC9.spread S.l) = 0 :=
  Sum_div hA (F := fun i e => S.l e i) (fun i e he => (contDiffAt_euclidean.1 (M.l e (by rwa [he])) i).of_le (by norm_num)) fun i => M.glued.2.2.1.map fun L => L i

include oJ hA hK in
/-- the slice has a place where the push's potential is greatest; it has no slope there, so the push has no energy there -/
theorem some_rest : ∃ e, e 0 = t ∧ S.W w e = 0 := by
  have Y := tY M ht
  obtain ⟨x, hx, top⟩ := (LCC9.cube_compact A).exists_isMaxOn (f := fun x : Fin 3 → ℝ => S.Y (Fin.cons t x)) ⟨0, le_rfl, fun _ => hA.le⟩ Y.cs.cont.continuousOn
  set m := S.Y (Fin.cons t x) with hm
  -- greatest on the whole slice
  have all : ∀ e, e 0 = t → S.Y e ≤ m := fun e he => by
    have g : Glued A fun e => max (S.Y e - m) 0 := Y.glue.map fun y => max (y - m) 0
    have := from_cube hA g (g := fun _ => 0) (fun _ _ => rfl) (fun y hy => max_eq_right (sub_nonpos.2 (top hy))) e he
    have := le_max_left (S.Y e - m) 0; linarith
  refine ⟨Fin.cons t x, rfl, ?_⟩
  have hJ : (Fin.cons t x : Event) 0 ∈ J := ht
  have flat : ∀ i : Fin 3, D i.succ S.Y (Fin.cons t x) = 0 := fun i => by
    rw [D_tail (Y.d rfl) i]
    have l : IsLocalMax (fun y : Fin 3 → ℝ => S.Y (Fin.cons t y)) x := Filter.Eventually.of_forall fun y => all _ rfl
    rw [l.fderiv_eq_zero]; rfl
  have q : S.W w (Fin.cons t x) = (w.par (S.F.mu (Fin.cons t x))).W (S.p (Fin.cons t x)) := (Wr_eq w _ _).symm
  rw [q]
  by_contra n
  have far : door (w.par (S.F.mu (Fin.cons t x))) < S.p (Fin.cons t x) := by
    by_contra h; exact n (LCC9.W_flat _ (not_lt.1 h))
  have p0 : 0 < S.p (Fin.cons t x) := (LCC9.door_pos _).trans far
  have G0 := w.c.hG; have pi := Real.pi_pos
  have pull0 : 0 < S.pull w (Fin.cons t x) := by
    have s := LCC9.steep (w.par (S.F.mu (Fin.cons t x))) le_rfl far.le
    rw [LCC9.slope_door, sub_zero] at s
    have e0 := (w.par (S.F.mu (Fin.cons t x))).he
    have g0 := (w.par (S.F.mu (Fin.cons t x))).hG
    exact (mul_pos (by positivity) (sub_pos.2 far)).trans_le s
  have H := M.h.2 _ hJ
  have z : ∀ i, ∑ l, S.h (Fin.cons t x) i l * S.F.P (Fin.cons t x) l = 0 := fun i => by
    have e := push_eq oJ hA hK M hJ i
    rw [flat i] at e
    have := (mul_eq_zero.1 ((mul_eq_zero.1 e.symm).resolve_left (M.N.2 _ hJ).ne')).resolve_left (by positivity)
    exact this
  have e := p_sq (S := S) H
  rw [bil_low] at e
  have : S.p (Fin.cons t x) ^ 2 = 0 := by
    rw [e]; exact Finset.sum_eq_zero fun i _ => by
      rw [show ∑ l, S.h (Fin.cons t x) l i * S.F.P (Fin.cons t x) l = ∑ l, S.h (Fin.cons t x) i l * S.F.P (Fin.cons t x) l from Finset.sum_congr rfl fun l _ => by rw [real_symm H l i], z i, mul_zero]
  exact p0.ne' (pow_eq_zero_iff two_ne_zero |>.1 this)
end one

section two
variable (oJ : IsOpen J) (hA : 0 < A) (hK : Stuff K A) (M : Motion w K J A S) (M' : Motion w K J A S') (ht : t ∈ J) (s : Seen t S S')
omit oJ hA hK in
lemma Seen.near (s : Seen t S S') : Near t S S' := ⟨s.shape, s.spots, s.speed⟩
include oJ hA hK M M' ht s
/-- one number of the slice is all that the usual bending leaves open (the second reader's) -/
theorem one_left : ∃ c : ℝ, ∀ e, e 0 = t → (∀ i j, S'.bend e i j = S.bend e i j + c * S.h e i j) ∧ S'.sig e / S'.N e = S.sig e / S.N e - c := by
  refine ⟨(S'.grow (Fin.cons t 0) - S.grow (Fin.cons t 0)) / 3, fun e he => ?_⟩
  have g := grow_usual M ht he
  have g' := grow_usual M' ht he
  rw [grow_num oJ hA hK M' ht he, Alike.s_q s.near he, s.usual e he] at g'
  rw [grow_num oJ hA hK M ht he] at g
  have d : S'.sig e / S'.N e = S.sig e / S.N e - (S'.grow (Fin.cons t 0) - S.grow (Fin.cons t 0)) / 3 := by linarith
  refine ⟨fun i j => ?_, d⟩
  rw [bend_usual, bend_usual, d, s.shape e he, s.usual e he]; ring
omit oJ hA hK M' in
/-- what that number does to k and to k_ij k^ij -/
lemma with_c {c : ℝ} {e : Event} (he : e 0 = t) (h : ∀ i j, S'.bend e i j = S.bend e i j + c * S.h e i j) :
    S'.grow e = S.grow e + 3 * c ∧ S'.kk e = S.kk e + 2 * c * S.grow e + 3 * c ^ 2 := by
  have hJ : e 0 ∈ J := by rwa [he]
  have m : ∀ i j, S'.mb e i j = S.mb e i j + c * if i = j then 1 else 0 := fun i j => by
    rw [← up_one M hJ c i j]; unfold Story.mb; rw [Alike.s_q s.near he, funext fun i => funext fun j => h i j]
    simp only [up, mul_add, Finset.sum_add_distrib]
  constructor
  · rw [grow_tr, grow_tr]; simp only [m, ite_true, Fin.sum_univ_three]; ring
  · rw [grow_tr]; unfold Story.kk; simp only [m, Fin.sum_univ_three]
    simp only [show ((0 : Fin 3) = 1) = False by decide, show ((0 : Fin 3) = 2) = False by decide, show ((1 : Fin 3) = 0) = False by decide, show ((1 : Fin 3) = 2) = False by decide, show ((2 : Fin 3) = 0) = False by decide, show ((2 : Fin 3) = 1) = False by decide, ite_true, ite_false]
    ring
/-- the push's energies then differ by one number of the slice -/
theorem energy_c {c : ℝ} (h : ∀ e, e 0 = t → ∀ i j, S'.bend e i j = S.bend e i j + c * S.h e i j) {e : Event} (he : e 0 = t) :
    16 * Real.pi * w.c.G * (S'.W w e - S.W w e) = 4 * c * S.grow (Fin.cons t 0) + 6 * c ^ 2 := by
  have r := (troot M ht).fn; have W := fW M ht; have W' := fW M' ht
  have f : Fn A t fun e => S.root e * (16 * Real.pi * w.c.G * (S'.W w e - S.W w e) - (4 * c * S.grow (Fin.cons t 0) + 6 * c ^ 2)) := by fn
  have z := quiet hA f.c f.g (fun φ hφ gφ => by
    have T : Test A t φ := .ofs hφ gφ
    have a := energy_eq oJ hA hK M ht T
    have b := energy_eq oJ hA hK M' ht T
    have l : Sum A t (fun e => S'.root e * (φ e * L3 (S'.q e) (sD S'.h e) - ∑ i : Fin 3, D i.succ φ e * Fl (S'.q e) (sD S'.h e) i)) = Sum A t (fun e => S.root e * (φ e * L3 (S.q e) (sD S.h e) - ∑ i : Fin 3, D i.succ φ e * Fl (S.q e) (sD S.h e) i)) :=
      Sum_congr fun e he => by simp only [Alike.s_root s.near he, Alike.s_L3 s.near M M' ht he, Alike.s_Fl s.near M M' ht he]
    have m : ∀ j, Sum A t (fun e => (K j).M (place e) * S'.gam j e * φ (spot (S'.F.v j) e)) = Sum A t fun e => (K j).M (place e) * S.gam j e * φ (spot (S.F.v j) e) := fun j =>
      Sum_congr fun e he => by rw [Alike.s_gam s.near M M' ht j he, Alike.s_spot s.near j he]
    rw [l, a] at b; simp only [m] at b
    have q := (tkk M ht).fn; have g := (tgrow M ht).fn; have p := T.fn
    have o : Sum A t (fun e => S'.root e * φ e * (S'.kk e - S'.grow e ^ 2 + 2 * w.Lam + 16 * Real.pi * w.c.G * S'.W w e))
        = Sum A t (fun e => S.root e * φ e * (S.kk e - S.grow e ^ 2 + 2 * w.Lam + 16 * Real.pi * w.c.G * S.W w e))
          + Sum A t fun e => S.root e * (16 * Real.pi * w.c.G * (S'.W w e - S.W w e) - (4 * c * S.grow (Fin.cons t 0) + 6 * c ^ 2)) * φ e := by
      rw [← SFadd (by fn) (by fn)]
      exact Sum_congr fun e he => by
        obtain ⟨u, v⟩ := with_c M ht s he (h e he)
        rw [Alike.s_root s.near he, u, v, grow_num oJ hA hK M ht he]; ring
    rw [o] at b
    linarith) e he
  have := (mul_eq_zero.1 z).resolve_left (root_pos M (by rwa [he])).ne'
  linarith

/-- G5 -/
theorem seen_same {lo hi d C : ℝ} (pc : Pace A t S S') (R : Reach w K A t S lo hi d C) : Same t S S' := by
  have inJ : ∀ {e : Event}, e 0 = t → e 0 ∈ J := fun h => by rwa [h]
  obtain ⟨c, hc⟩ := one_left oJ hA hK M M' ht s
  have G0 := w.c.hG; have pi := Real.pi_pos
  have en := fun {e : Event} (he : e 0 = t) => energy_c oJ hA hK M M' ht s (fun e he => (hc e he).1) he
  have Wn : ∀ (S : Story k) (e : Event), 0 ≤ S.W w e := fun S e => LCC9.W_nonneg (w.par (S.F.mu e)) (S.p e)
  -- where a push rests its energy is zero: the number is neither above nor below zero
  have z : 4 * c * S.grow (Fin.cons t 0) + 6 * c ^ 2 = 0 := by
    obtain ⟨e, he, we⟩ := some_rest oJ hA hK M ht
    obtain ⟨e', he', we'⟩ := some_rest oJ hA hK M' ht
    have a := en he; have a' := en he'
    rw [we, sub_zero] at a; rw [we', zero_sub] at a'
    have b := mul_nonneg (by positivity : 0 ≤ 16 * Real.pi * w.c.G) (Wn S' e)
    have b' := mul_nonneg (by positivity : 0 ≤ 16 * Real.pi * w.c.G) (Wn S e')
    linarith
  have z' : c * (2 * S.grow (Fin.cons t 0) + 3 * c) = 0 := by linarith
  -- so the clock's equation reads the same
  have al : Alike t S S' := ⟨s.near, fun e he => by
    rw [(with_c M ht s he (hc e he).1).2, grow_num oJ hA hK M ht he]; linarith, fun e he => by
    rw [(with_c M ht s he (hc e he).1).1, grow_num oJ hA hK M ht he]; linear_combination 3 * z'⟩
  have n : ∀ e, e 0 = t → S'.N e = S.N e := fun e he => Alike.s_clock oJ hA hK M M' ht al pc R he
  -- the helper's spreading sums to nothing round the box
  have r := (troot M ht).fn; have nn := (tN M ht).fn
  have sp : ∀ e, e 0 = t → LCC9.spread S'.l e = LCC9.spread S.l e - c * (S.root e * S.N e) := fun e he => by
    have a := (hc e he).2
    have r0 := (root_pos M (inJ he)).ne'; have n0 := (M.N.2 e (inJ he)).ne'
    unfold Story.sig at a; rw [Alike.s_root s.near he, n e he] at a
    field_simp at a; linarith
  have fs : Fn A t (LCC9.spread S.l) := by
    have a := (tsig M ht).fn
    have : Fn A t fun e => S.sig e * S.root e := by fn
    exact ⟨fun e he => (this.c e he).congr (by
      filter_upwards [(oJ.preimage (continuous_apply (0 : Fin 4))).mem_nhds (inJ he)] with z hz
      exact div_mul_cancel₀ _ (root_pos M hz).ne'), glue_spread M⟩
  have c0 : c = 0 := by
    have a := helper_none hA M' ht
    rw [Sum_congr sp, SFsub fs (by fn), helper_none hA M ht, Sum_mul, zero_sub, neg_eq_zero] at a
    exact (mul_eq_zero.1 a).resolve_right (Sum_pos hA (Fn.c (A := A) (by fn)) (Fn.g (t := t) (by fn)) fun e he => mul_pos (root_pos M (inJ he)) (M.N.2 e (inJ he))).ne'
  exact ⟨s.shape, fun e he => funext fun i => funext fun j => by rw [(hc e he).1 i j, c0, zero_mul, add_zero], s.spots, s.speed⟩
end two

/-- G5. THE HELPER'S PART OF THE BENDING IS TOLD BY THE REST -/
theorem g5 : G5 := fun _ _ _ _ _ _ _ _ _ _ _ _ oJ ht hA hK M M' s pc R => seen_same oJ hA hK M M' ht s pc R
/-- G6. THE STATE AS ONE WOULD MEASURE IT FIXES CLOCK AND PUSH, AND ITS OWN CHANGE -/
theorem g6 : G6 := fun k w K J A t lo hi d C S S' oJ ht hA hK M M' s pc R => by
  have s' := seen_same oJ hA hK M M' ht s pc R
  exact ⟨g1 k w K J A t lo hi d C S S' oJ ht hA hK M M' s' pc R, fun Q => (g2 k w K J A t lo hi d C S S' oJ ht hA hK M M' s' pc R Q).2⟩
/-- G7. THE TWO WAYS TO TELL A STATE ARE ONE -/
theorem g7 : G7 := fun k w K J A t lo hi d C S S' oJ ht hA hK M M' pc R Q => by
  refine ⟨fun s => seen_same oJ hA hK M M' ht s pc R, fun s => ⟨s.shape, fun e he => ?_, s.spots, s.speed⟩⟩
  obtain ⟨T, m⟩ := g2 k w K J A t lo hi d C S S' oJ ht hA hK M M' s pc R Q
  funext i j; unfold Story.usual; rw [m.shape e he i j, T.clock e he]
end LCC13
