import LCC13_Statement
import LCC13_Raw
import LCC9_Box
/-! What a motion's fields are like at the times J: how smooth, above zero, glued. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC13
open LCC1 LCC2 LCC3
open LCC4 (HasD D_near)
open LCC9 (spread Glued cube slab)
open LCC10 hiding Same

section tools
variable {A : ℝ} {E : Type*}
/-- the same place in the box from 0 to A -/
noncomputable def back (A : ℝ) (e : Event) : Event := Fin.cons (e 0) fun i => e i.succ - ⌊e i.succ / A⌋ * A
lemma back_time (A : ℝ) (e : Event) : back A e 0 = e 0 := rfl
lemma back_mem (hA : 0 < A) (e : Event) (i : Fin 3) : back A e i.succ ∈ Icc 0 A := by
  have a := Int.floor_le (e i.succ / A); have b := Int.lt_floor_add_one (e i.succ / A)
  rw [le_div_iff₀ hA] at a; rw [div_lt_iff₀ hA] at b
  simp only [back, Fin.cons_succ]; constructor <;> nlinarith
lemma back_same {f : Event → E} (h : Glued A f) (e : Event) : f (back A e) = f e := by
  have : back A e = e + (((-⌊e (Fin.succ 0) / A⌋ : ℤ) : ℝ) * A) • Pi.single (Fin.succ 0) 1 + (((-⌊e (Fin.succ 1) / A⌋ : ℤ) : ℝ) * A) • Pi.single (Fin.succ 1) 1 + (((-⌊e (Fin.succ 2) / A⌋ : ℤ) : ℝ) * A) • Pi.single (Fin.succ 2) 1 := by
    funext c
    refine Fin.cases ?_ (fun i => ?_) c
    · simp [back]
    · simp only [back, Fin.cons_succ, Pi.add_apply, Pi.smul_apply, Pi.single_apply, Fin.succ_inj, smul_eq_mul]
      fin_cases i <;> simp <;> ring
  rw [this, h.int 2, h.int 1, h.int 0]
/-- a closed box of space-time -/
def room (I : Set ℝ) (R : ℝ) : Set Event := {e | e 0 ∈ I ∧ ∀ i : Fin 3, |e i.succ| ≤ R}
lemma room_compact {I : Set ℝ} (h : IsCompact I) (R : ℝ) : IsCompact (room I R) := by
  have : room I R = univ.pi (Fin.cons I fun _ : Fin 3 => Icc (-R) R) := by
    ext e; simp only [room, mem_ofPred_eq, mem_univ_pi]
    constructor
    · rintro ⟨a, b⟩ c; refine Fin.cases a (fun i => ?_) c; exact abs_le.1 (b i)
    · intro a; exact ⟨a 0, fun i => abs_le.2 (a i.succ)⟩
  rw [this]
  exact isCompact_univ_pi fun c => by refine Fin.cases h (fun i => ?_) c; exact isCompact_Icc
/-- what fits the box is bounded on a compact stretch of times -/
lemma glued_bdd [NormedAddCommGroup E] (hA : 0 < A) {J I : Set ℝ} (hI : IsCompact I) (hIJ : I ⊆ J) {f : Event → E} (hf : ∀ e, e 0 ∈ J → ContinuousAt f e) (gf : Glued A f) : ∃ B, 0 ≤ B ∧ ∀ e, e 0 ∈ I → ‖f e‖ ≤ B := by
  obtain ⟨B, hB⟩ := (room_compact hI A).exists_bound_of_continuousOn (f := f) fun e he => (hf e (hIJ he.1)).continuousWithinAt
  refine ⟨max B 0, le_max_right _ _, fun e he => ?_⟩
  rw [← back_same gf e]
  exact (hB (back A e) ⟨he, fun i => by have := back_mem hA e i; rw [abs_of_nonneg this.1]; exact this.2⟩).trans (le_max_left _ _)
/-- places in the box are places of the cube -/
lemma cube_mem {A t : ℝ} {x : Fin 3 → ℝ} (hx : x ∈ cube A) (i : Fin 3) : (Fin.cons t x : Event) i.succ ∈ Icc 0 A := ⟨hx.1 i, hx.2 i⟩
/-- what holds in the cube at the time t holds everywhere at the time t -/
lemma from_cube (hA : 0 < A) {f g : Event → E} (hf : Glued A f) (hg : Glued A g) {t : ℝ} (h : ∀ x ∈ cube A, f (Fin.cons t x) = g (Fin.cons t x)) : ∀ e, e 0 = t → f e = g e := fun e he => by
  rw [← back_same hf e, ← back_same hg e]
  have : back A e = Fin.cons t fun i => back A e i.succ := by rw [← he, ← back_time A e]; exact (Fin.cons_self_tail _).symm
  rw [this]; exact h _ ⟨fun i => (back_mem hA e i).1, fun i => (back_mem hA e i).2⟩
lemma D_ca {f : Event → ℝ} {e : Event} (h : ContDiffAt ℝ 1 f e) (c : Fin 4) : ContinuousAt (D c f) e := ((h.fderiv_right (m := 0) (by simp)).continuousAt).clm_apply continuousAt_const
lemma D_c1 {f : Event → ℝ} {e : Event} (h : ContDiffAt ℝ 2 f e) (c : Fin 4) : ContDiffAt ℝ 1 (D c f) e := (h.fderiv_right (m := 1) (by norm_num)).clm_apply contDiffAt_const
end tools

variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A : ℝ} {S : Story k}

namespace Motion
section
variable (M : Motion w K J A S)
include M
lemma n2 {e : Event} (he : e 0 ∈ J) : ContDiffAt ℝ 2 S.N e := M.N.1 e he
lemma h2 {e : Event} (he : e 0 ∈ J) (i j : Fin 3) : ContDiffAt ℝ 2 (fun z => S.h z i j) e := contDiffAt_pi.1 (contDiffAt_pi.1 (M.h.1 e he) i) j
lemma l2 {e : Event} (he : e 0 ∈ J) (i : Fin 3) : ContDiffAt ℝ 2 (fun z => S.l z i) e := contDiffAt_euclidean.1 (M.l e he) i
lemma v1 {e : Event} (he : e 0 ∈ J) (j : Fin k) (i : Fin 3) : ContDiffAt ℝ 1 (fun z => S.F.v j z i) e := contDiffAt_euclidean.1 ((M.v j).1 e he) i
lemma vd {e : Event} (he : e 0 ∈ J) (j : Fin k) (i : Fin 3) : ContDiffAt ℝ 1 (D 0 fun z => S.F.v j z i) e := (M.v j).2 i e he
lemma det {e : Event} (he : e 0 ∈ J) : 0 < (Matrix.of (S.h e)).det := real_det (M.h.2 e he)
lemma symm {e : Event} (he : e 0 ∈ J) (i j : Fin 3) : S.h e i j = S.h e j i := real_symm (M.h.2 e he) i j
lemma g00 (e : Event) : S.F.g e 0 0 = -(S.N e) ^ 2 := by rw [M.told]; simp
lemma gss (e : Event) (i j : Fin 3) : S.F.g e i.succ j.succ = S.h e i j := by rw [M.told]; simp
lemma g0s (e : Event) (i : Fin 3) : S.F.g e 0 i.succ = 0 := by rw [M.told]; simp
lemma gs0 (e : Event) (i : Fin 3) : S.F.g e i.succ 0 = 0 := by rw [M.told]; simp
lemma g2 {e : Event} (he : e 0 ∈ J) (a b : Fin 4) : ContDiffAt ℝ 2 (fun z => S.F.g z a b) e := by
  refine Fin.cases (Fin.cases ?_ (fun j => ?_) b) (fun i => Fin.cases ?_ (fun j => ?_) b) a
  · simp only [M.g00]; exact ((M.n2 he).pow 2).neg
  · simp only [M.g0s]; exact contDiffAt_const
  · simp only [M.gs0]; exact contDiffAt_const
  · simp only [M.gss]; exact M.h2 he i j
lemma plain {e : Event} (he : e 0 ∈ J) : Plain (S.F.g e) where
  off i := ⟨M.g0s e i, M.gs0 e i⟩
  run := by rw [M.g00]; have := pow_pos (M.N.2 e he) 2; linarith
  det := by simp only [M.gss]; exact M.det he
  symm i j := by rw [M.gss, M.gss]; exact M.symm he i j
/-- what the action reads, from the metric and from clock and shape -/
lemma hat_raw {e : Event} (he : e 0 ∈ J) : hat (raw S.F S.l e) = jets S.N S.h S.l S.F e := by
  have n0 := M.N.2 e he
  have r : √(-(S.F.g e 0 0)) = S.N e := by rw [M.g00, neg_neg, Real.sqrt_sq n0.le]
  have d : ∀ i : Fin 3, D i.succ (fun z => -(S.F.g z 0 0)) e / (2 * S.N e) = D i.succ S.N e := fun i => by
    have a : (fun z => -(S.F.g z 0 0)) = fun z => S.N z * S.N z := by funext z; rw [M.g00]; ring
    have dn := (M.n2 he).differentiableAt (by simp)
    rw [a, D_mul dn dn]; field_simp; ring
  unfold hat raw jets
  simp only [r, d, M.gss]; rfl
lemma raw_ca {e : Event} (he : e 0 ∈ J) : ContinuousAt (raw S.F S.l) e := by
  have g := fun a b => (M.g2 he a b).continuousAt
  have dg := fun a b c => (D_c1 (M.g2 he a b) c).continuousAt
  have y := M.y e he; have n := M.even.1 e he; have kp := M.even.2.1 e he; have m := M.even.2.2 e he
  have dn : ∀ i : Fin 3, ContinuousAt (D i.succ (fun z => -(S.F.g z 0 0))) e := fun i => (D_c1 (M.g2 he 0 0).neg i.succ).continuousAt
  have sp : ContinuousAt (spread S.l) e := by
    unfold LCC9.spread; exact tendsto_finsetSum _ fun i _ => (D_c1 (M.l2 he i) i.succ).continuousAt
  have pr : ∀ {f : Event → ℝ}, ContDiffAt ℝ 1 f e → ContinuousAt (fun z => (f z, fun i : Fin 3 => D i.succ f z)) e := fun h => h.continuousAt.prodMk (continuousAt_pi.2 fun i => D_ca h i.succ)
  exact ((g 0 0).neg.prodMk (continuousAt_pi.2 dn)).prodMk (((continuousAt_pi.2 fun i => continuousAt_pi.2 fun j => g _ _).prodMk (continuousAt_pi.2 fun c => continuousAt_pi.2 fun i => continuousAt_pi.2 fun j => dg _ _ c)).prodMk
    (sp.prodMk (((pr y).prodMk ((pr n).prodMk ((pr kp).prodMk (pr m)))).prodMk ((M.P e he).prodMk ((M.keep.1 e he).continuousAt.prodMk ((M.keep.2.1 e he).continuousAt.prodMk (M.keep.2.2 e he).continuousAt))))))
lemma raw1_ca {e : Event} (he : e 0 ∈ J) : ContinuousAt (raw1 S.F) e :=
  (M.g2 he 0 0).continuousAt.neg.prodMk ((continuousAt_pi.2 fun _ => continuousAt_pi.2 fun _ => (M.g2 he _ _).continuousAt).prodMk ((M.y e he).continuousAt.prodMk (M.even.2.1 e he).continuousAt))
lemma raw_run {e : Event} (he : e 0 ∈ J) : 0 < (raw S.F S.l e).1.1 := by have := (M.plain he).run; show 0 < -(S.F.g e 0 0); linarith
lemma nice {e : Event} (he : e 0 ∈ J) : Nice w (hat (raw S.F S.l e)) := by
  rw [M.hat_raw he]; exact ⟨M.N.2 e he, M.h.2 e he, M.thr e he⟩
lemma act_c1 {e : Event} (he : e 0 ∈ J) : ContDiffAt ℝ 1 (fun x => Act w (hat x)) (raw S.F S.l e) :=
  ContDiffAt.comp (g := Act w) (f := hat) _ (Act_cd (M.nice he)) (hat_cd (M.raw_run he))
lemma vc {e : Event} (he : e 0 ∈ J) (j : Fin k) : ContinuousAt (S.F.v j) e := ((M.v j).1 e he).continuousAt
lemma spot_ca {e : Event} (he : e 0 ∈ J) (j : Fin k) : ContinuousAt (spot (S.F.v j)) e := by
  have : spot (S.F.v j) = fun e => e + LCC4.emb (S.F.v j e) := funext fun e => LCC4.spot_emb _ _
  rw [this]; exact continuousAt_id.add (LCC4.emb.continuous.continuousAt.comp (M.vc he j))
lemma dash_ca {e : Event} (he : e 0 ∈ J) (j : Fin k) : ContinuousAt (dash (S.F.v j)) e :=
  (PiLp.continuous_toLp 2 _).continuousAt.comp (continuousAt_pi.2 fun i => (M.vd he j i).continuousAt)
lemma glue_g : Glued A S.F.g := fun e i => by rw [M.told, M.told, M.glued.1 e i, M.glued.2.1 e i]
lemma glue_v (j : Fin k) : Glued A (S.F.v j) := M.glued.2.2.2.2.2.2.2.2.2.2.2 j
lemma glue_raw : Glued A (raw S.F S.l) := fun e i => by
  obtain ⟨-, -, gl, gy, gP, gn, gk, gm, gQ, gZ, gX, -⟩ := M.glued
  have gg := M.glue_g
  unfold raw
  have a : ∀ c : Fin 4, D c (fun z => -(S.F.g z 0 0)) (e + A • Pi.single i.succ 1) = D c (fun z => -(S.F.g z 0 0)) e := fun c => (gg.map fun g => -(g 0 0)).D c e i
  have b : ∀ (c : Fin 4) (a b : Fin 4), D c (fun z => S.F.g z a b) (e + A • Pi.single i.succ 1) = D c (fun z => S.F.g z a b) e := fun c a b => (gg.map fun g => g a b).D c e i
  have s : spread S.l (e + A • Pi.single i.succ 1) = spread S.l e := Finset.sum_congr rfl fun m _ => (gl.map fun v => v m).D m.succ e i
  simp only [a, b, s, gg e i, gy e i, gn e i, gk e i, gm e i, gP e i, gQ e i, gZ e i, gX e i, gy.D _ e i, gn.D _ e i, gk.D _ e i, gm.D _ e i]
lemma glue_raw1 : Glued A (raw1 S.F) := fun e i => by
  obtain ⟨-, -, -, gy, -, -, gk, -⟩ := M.glued
  unfold raw1; rw [M.glue_g e i, gy e i, gk e i]
end
end Motion

/-- a bit's place moves with the box -/
lemma spot_glue {v : Event → Space} (h : Glued A v) (e : Event) (i : Fin 3) : spot v (e + A • Pi.single i.succ 1) = spot v e + A • Pi.single i.succ 1 := by
  rw [LCC4.spot_emb, LCC4.spot_emb, h e i]; abel
lemma Glued_spot {E : Type*} {v : Event → Space} (h : Glued A v) {f : Event → E} (hf : Glued A f) : Glued A fun e => f (spot v e) := fun e i => by
  show f (spot v (e + A • Pi.single i.succ 1)) = _; rw [spot_glue h, hf]
lemma glue_dash {v : Event → Space} (h : Glued A v) : Glued A (dash v) := fun e i => by
  unfold dash; congr 1; funext m; exact (h.map fun u => u m).D 0 e i
end LCC13
