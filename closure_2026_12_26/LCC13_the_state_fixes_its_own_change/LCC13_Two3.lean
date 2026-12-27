import LCC13_Two2
/-! Two motions in one state: how the change of the bending differs. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC13
open LCC1 LCC2 LCC3
open LCC4 (HasD D_near spot_emb emb)
open LCC9 (Glued cube slab door)
open LCC10 hiding Same Bump

variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A : ℝ} {S S' : Story k} {t : ℝ}

/-- what the twist of the slice reads of a change E of the shape's rate, times 16 pi G -/
noncomputable def Story.tw (S : Story k) (E : Shape) (e : Event) : ℝ := S.root e * (∑ i, ∑ j, S.mb e i j * up (S.q e) E j i - S.grow e * ∑ i, up (S.q e) E i i)
lemma up_mul (q E : Shape) (c : ℝ) (i j : Fin 3) : up q (fun i j => c * E i j) i j = c * up q E i j := by
  unfold up; rw [Finset.mul_sum]; exact Finset.sum_congr rfl fun l _ => by ring
lemma tw_c1 (M : Motion w K J A S) (E : Shape) {e : Event} (he : e 0 ∈ J) : ContDiffAt ℝ 1 (S.tw E) e := by
  have u : ∀ i j, ContDiffAt ℝ 1 (fun z => up (S.q z) E i j) e := fun i j => by
    unfold up; exact ContDiffAt.sum fun l _ => ((q_c2 M he i l).of_le (by norm_num)).mul contDiffAt_const
  unfold Story.tw
  exact ((root_c2 M he).of_le (by norm_num)).mul ((ContDiffAt.sum fun i _ => ContDiffAt.sum fun j _ => (mb_c1 M he i j).mul (u j i)).sub ((grow_c1 M he).mul (ContDiffAt.sum fun i _ => u i i)))
lemma tw_glue (M : Motion w K J A S) (E : Shape) : Glued A (S.tw E) := fun e m => by
  unfold Story.tw; rw [glue_root M e m, glue_mb M e m, glue_q M e m, glue_grow M e m]

section two
variable (oJ : IsOpen J) (hA : 0 < A) (hK : Stuff K A) (M : Motion w K J A S) (M' : Motion w K J A S') (ht : t ∈ J) (s : Same t S S') (T : Told w t S S')
include oJ hA hK M ht in
/-- the change of the shape by psi times a constant E, seen by one motion -/
lemma tw_law {ψ : Event → ℝ} (hψ : Test A t ψ) {E : Shape} (hE : ∀ i j, E i j = E j i) :
    1 / (16 * Real.pi * w.c.G) * Sum A t (fun e => D 0 (S.tw E) e * ψ e) = Sum A t (fun e => Gd w S e (turn (fun i j => still t ψ e * E i j) fun c => fun i j => D c (still t ψ) e * E i j)) - ∑ j, Sum A t (Mt K S j (cH fun z i j => still t ψ z * E i j)) := by
  have c := still_c1 hψ
  have gφ : Glued A (still t ψ) := still_glue hψ.glue
  have son : ∀ e, e 0 = t → still t ψ e = ψ e := fun e he => still_on he
  have srt : ∀ e, D 0 (still t ψ) e = 0 := still_rate hψ
  set φ := still t ψ with hφ
  set g : Event → Fld := cH fun z i j => φ z * E i j with hg
  have g1 : ∀ e, e 0 ∈ J → ContDiffAt ℝ 1 g e := fun e he => (contDiffAt_const.prodMk (contDiffAt_pi.2 fun i => contDiffAt_pi.2 fun j => (c e).mul contDiffAt_const)).prodMk contDiffAt_const
  have gg : Glued A g := fun e m => by
    show ((0, fun i j => φ (e + A • Pi.single m.succ 1) * E i j), 0, 0, 0) = _; rw [gφ e m]; rfl
  have law := law_told oJ hA hK M ht g1 gg
  set R : Event → ℝ := fun e => 1 / (16 * Real.pi * w.c.G) * (φ e * S.tw E e) with hR
  have hf : ∀ e, half (fun i j => φ e * E i j) = fun i j => φ e * E i j := fun e => by funext i j; show (φ e * E i j + φ e * E j i) / 2 = _; rw [hE j i]; ring
  have rate : ∀ u ∈ J, (Sum A u fun e => Gd w S e (look (0, Pi.single 0 (g e)))) = Sum A u R := fun u hu => Sum_congr fun e he => by
    have he' : e 0 ∈ J := by rwa [he]
    have hf' : half (g e).1.2 = fun i j => φ e * E i j := hf e
    rw [look_rate, hf', Gd_rate M he']
    simp only [up_mul, hR, Story.tw, Fin.sum_univ_three]; ring
  have R1 : ∀ e, e 0 ∈ J → ContDiffAt ℝ 1 R e := fun e he => contDiffAt_const.mul ((c e).mul (tw_c1 M E he))
  have gR : Glued A R := fun e m => by simp only [hR]; rw [gφ e m, tw_glue M E e m]
  have dR := Sum_ddt oJ hA ht R1 gR
  have eq1 : Sum A t (D 0 R) = Sum A t (fun e => Gd w S e (look (g e, slop g e))) - ∑ j, Sum A t (Mt K S j g) :=
    dR.unique (law.congr_of_eventuallyEq (by filter_upwards [oJ.mem_nhds ht] with s hs using (rate s hs).symm))
  have l : Sum A t (D 0 R) = 1 / (16 * Real.pi * w.c.G) * Sum A t (fun e => D 0 (S.tw E) e * ψ e) := by
    rw [← Sum_mul]; refine Sum_congr fun e he => ?_
    have he' : e 0 ∈ J := by rwa [he]
    have x1 : DifferentiableAt ℝ φ e := (c e).differentiableAt (by simp)
    have x2 : DifferentiableAt ℝ (S.tw E) e := (tw_c1 M E he').differentiableAt (by simp)
    have x4 : D 0 R e = 1 / (16 * Real.pi * w.c.G) * D 0 (fun z => φ z * S.tw E z) e := by unfold LCC2.D; rw [hR, fderiv_const_mul (x1.fun_mul x2)]; rfl
    rw [x4, D_mul x1 x2, srt, son e he]; ring
  rw [← l, eq1]; congr 1
  refine Sum_congr fun e he => ?_
  have dX : DifferentiableAt ℝ (fun z => fun i j => φ z * E i j) e := differentiableAt_pi.2 fun i => differentiableAt_pi.2 fun j => ((c e).differentiableAt (by simp)).mul_const _
  rw [look_cH dX, hf]
  have : (fun c : Fin 4 => half fun i j => D c (fun z => φ z * E i j) e) = fun c => fun i j => D c φ e * E i j := by
    funext a i j
    have q : ∀ i j, D a (fun z => φ z * E i j) e = D a φ e * E i j := fun i j => by
      unfold LCC2.D; rw [fderiv_mul_const ((c e).differentiableAt (by simp))]; simp [mul_comm]
    show (D a (fun z => φ z * E i j) e + D a (fun z => φ z * E j i) e) / 2 = _
    rw [q, q, hE j i]; ring
  rw [this]; rfl
include M ht s T in
/-- matter in one state reads the change alike -/
lemma mt_same {g : Event → Fld} (j : Fin k) : Sum A t (Mt K S' j g) = Sum A t (Mt K S j g) := Sum_congr fun e he => by
  have a := s_spot s j he
  have n : S'.N (spot (S.F.v j) e) = S.N (spot (S.F.v j) e) := T.clock _ he
  have d : dash (S'.F.v j) e = dash (S.F.v j) e := by
    ext i
    have q := congrFun (s.speed j e he) i
    unfold Story.speed at q; rw [a, n] at q
    have n0 := (M.N.2 (spot (S.F.v j) e) (show (spot (S.F.v j) e) 0 ∈ J by rw [show (spot (S.F.v j) e) 0 = t from he]; exact ht)).ne'
    exact (div_left_inj' n0).1 q
  have h : S'.h (spot (S.F.v j) e) = S.h (spot (S.F.v j) e) := s.shape _ he
  have o : S'.own j e = S.own j e := by unfold Story.own; rw [a, n, h, d]
  unfold Mt; rw [a, d, n, o]
include oJ hA hK M M' ht s T
/-- the twists' rates differ by the helpers' spreading times the twist's own number -/
theorem tw_diff {E : Shape} (hE : ∀ i j, E i j = E j i) {e : Event} (he : e 0 = t) :
    D 0 (S'.tw E) e - D 0 (S.tw E) e = -2 * (S'.sig e - S.sig e) * S.root e * ∑ i, ∑ a, up (S.q e) E i a * S.mb e a i := by
  have G := w.c.hG.ne'; have pi := Real.pi_ne_zero
  have J' : ∀ {z : Event}, z 0 = t → z 0 ∈ J := fun h => by rwa [h]
  have f1 : Fn A t (D 0 (S'.tw E)) := ⟨fun e he => D_ca (tw_c1 M' E (J' he)) 0, (tw_glue M' E).D 0⟩
  have f2 : Fn A t (D 0 (S.tw E)) := ⟨fun e he => D_ca (tw_c1 M E (J' he)) 0, (tw_glue M E).D 0⟩
  have f3 : Fn A t S.root := ⟨fun e he => (root_c2 M (J' he)).continuousAt, glue_root M⟩
  have f4 : Fn A t S.sig := ⟨fun e he => (sig_c1 M (J' he)).continuousAt, glue_sig M⟩
  have f5 : Fn A t S'.sig := ⟨fun e he => (sig_c1 M' (J' he)).continuousAt, glue_sig M'⟩
  have f6 : ∀ i a, Fn A t fun e => S.mb e a i := fun i a => ⟨fun e he => (mb_c1 M (J' he) a i).continuousAt, (glue_mb M).map fun h => h a i⟩
  have f7 : ∀ i a, Fn A t fun e => up (S.q e) E i a := fun i a => by
    have fq : ∀ i j, Fn A t fun e => S.q e i j := fun i j => ⟨fun e he => (q_c2 M (J' he) i j).continuousAt, (glue_q M).map fun h => h i j⟩
    unfold up; fn
  have f : Fn A t fun e => (D 0 (S'.tw E) e - D 0 (S.tw E) e) - -2 * (S'.sig e - S.sig e) * S.root e * ∑ i, ∑ a, up (S.q e) E i a * S.mb e a i := by fn
  have z := quiet hA f.c f.g (fun ψ hψ gψ => by
    have t1 : Test A t ψ := .ofs hψ gψ
    have a := tw_law oJ hA hK M ht t1 hE; have a' := tw_law oJ hA hK M' ht t1 hE
    simp only [mt_same M ht s T] at a'
    have fψ := t1.fn
    have d : Sum A t (fun e => Gd w S' e (turn (fun i j => still t ψ e * E i j) fun c => fun i j => D c (still t ψ) e * E i j))
        - Sum A t (fun e => Gd w S e (turn (fun i j => still t ψ e * E i j) fun c => fun i j => D c (still t ψ) e * E i j))
        = 1 / (16 * Real.pi * w.c.G) * Sum A t fun e => -2 * (S'.sig e - S.sig e) * S.root e * (∑ i, ∑ a, up (S.q e) E i a * S.mb e a i) * ψ e := by
      have c := still_c1 t1
      have gφ : Glued A (still t ψ) := still_glue gψ
      have son : ∀ e, e 0 = t → still t ψ e = ψ e := fun e he => still_on he
      have srt : ∀ e, D 0 (still t ψ) e = 0 := still_rate t1
      have tc : ∀ e, ContinuousAt (fun e => turn (fun i j => still t ψ e * E i j) fun c => fun i j => D c (still t ψ) e * E i j) e := fun e =>
        continuousAt_const.prodMk (((continuousAt_pi.2 fun i => continuousAt_pi.2 fun j => (c e).continuousAt.mul continuousAt_const).prodMk
          (continuousAt_pi.2 fun a => continuousAt_pi.2 fun i => continuousAt_pi.2 fun j => (D_ca (c e) a).mul continuousAt_const)).prodMk continuousAt_const)
      have tg : Glued A (fun e => turn (fun i j => still t ψ e * E i j) fun c => fun i j => D c (still t ψ) e * E i j) := fun e m => by
        have q : ∀ c, D c (still t ψ) (e + A • Pi.single m.succ 1) = D c (still t ψ) e := fun c => gφ.D c e m
        simp only [q, gφ e m]
      have k1 : Fn A t fun e => Gd w S e (turn (fun i j => still t ψ e * E i j) fun c => fun i j => D c (still t ψ) e * E i j) :=
        ⟨fun e he => (Gd_ca M (J' he)).clm_apply (tc e), fun e m => by show Gd w S _ _ = Gd w S e _; rw [glue_Gd M e m]; exact congrArg (Gd w S e) (tg e m)⟩
      have k2 : Fn A t fun e => Gd w S' e (turn (fun i j => still t ψ e * E i j) fun c => fun i j => D c (still t ψ) e * E i j) :=
        ⟨fun e he => (Gd_ca M' (J' he)).clm_apply (tc e), fun e m => by show Gd w S' _ _ = Gd w S' e _; rw [glue_Gd M' e m]; exact congrArg (Gd w S' e) (tg e m)⟩
      rw [← SFsub k2 k1, ← Sum_mul]
      refine Sum_congr fun e he => ?_
      rw [turn_diff oJ hA hK M M' ht s T he _ _ (by funext i j; simp [srt])]
      simp only [up_mul, son e he, Fin.sum_univ_three]; ring
    have x : Sum A t (fun e => ((D 0 (S'.tw E) e - D 0 (S.tw E) e) - -2 * (S'.sig e - S.sig e) * S.root e * ∑ i, ∑ a, up (S.q e) E i a * S.mb e a i) * ψ e)
        = (Sum A t (fun e => D 0 (S'.tw E) e * ψ e) - Sum A t (fun e => D 0 (S.tw E) e * ψ e)) - Sum A t fun e => -2 * (S'.sig e - S.sig e) * S.root e * (∑ i, ∑ a, up (S.q e) E i a * S.mb e a i) * ψ e := by
      rw [← SFsub (by fn) (by fn), ← SFsub (by fn) (by fn)]; exact Sum_congr fun e _ => by ring
    rw [x]
    have g0 : 1 / (16 * Real.pi * w.c.G) ≠ 0 := by positivity
    have : 1 / (16 * Real.pi * w.c.G) * ((Sum A t (fun e => D 0 (S'.tw E) e * ψ e) - Sum A t (fun e => D 0 (S.tw E) e * ψ e)) - Sum A t fun e => -2 * (S'.sig e - S.sig e) * S.root e * (∑ i, ∑ a, up (S.q e) E i a * S.mb e a i) * ψ e) = 0 := by
      linear_combination a' - a + d
    exact (mul_eq_zero.1 this).resolve_left g0) e he
  linarith
end two
end LCC13
