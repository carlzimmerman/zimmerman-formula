import LCC18_Wave2
import LCC19_Statement
import LCC19_Grow
import LCC19_p18Flat3
import LCC19_p18Rate3
import LCC19_p18Rate4
/-! For the wider class of motions: what LCC18_Wave2 proves of a motion, changed in 14 places where the wider class asks for it. X3, LCC18's H3: THE WAVE'S OWN EQUATION: what the action says of the two lengths along the sheets, set against each other. Neither matter nor push stands in it. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC19
open LCC18
open LCC15 hiding H3 sD_flat
open LCC1 LCC2 LCC3
open LCC13
open LCC9 (Glued cube)
open LCC10 (Shape Real3 up sD)
open LCC15.Rate (pt_t pt_x d_t d_x Fl' stay aa sum_flat Rd_ddt uu)
open LCC19.Rate
open LCC18.Rate hiding Gd_h11 Gd_wave LQ_ss LZ_zs a_t b0 b_c2 b_d b_t dN_none force gam_L grow_flat h_t kk_mb logb_t mb0_ss mb1_ss mb2_ss mb_fl mb_flat mom0 on_c1 on_fl on_glue own_sq q_tri r_d r_dt root_ab root_sqrt sq_a ss_fl tw_dt tw_two upw_c1 upw_fl upw_glue wave_t wave_weak zs_fl
variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A t : ℝ} {S : Story k}
section eqs
variable (oJ : IsOpen J) (hA : 0 < A) (hK : Stuff K A) (M : Motion w K J A S) (F : Sheets K J S) (ht : t ∈ J)
include M in
lemma Rate.on_c1 {e : Event} (he : e 0 ∈ J) (oJ : IsOpen J) (hA : 0 < A) (hK : Stuff K A) : ContDiffAt ℝ 1 (on S) e := ((root_c2 M he).of_le (by norm_num)).mul (((mb_c1 M he oJ hA hK 1 1).sub (mb_c1 M he oJ hA hK 2 2)).div_const 2)
include oJ M in
lemma Rate.upw_c1 {e : Event} (he : e 0 ∈ J) : ContDiffAt ℝ 1 (upw S) e :=
  (((n1 M he).mul ((root_c2 M he).of_le (by norm_num))).div ((M.h2 he 0 0).of_le (by norm_num)) (h_pos M he 0).ne').mul (D_c1 (log_c2 oJ M he).2 1)
include oJ M F in
lemma Rate.on_fl : Fl' J (on S) := fun e he => by unfold on; rw [root_fl F e he, zs_fl oJ M F e he]
include oJ M F in
lemma Rate.upw_fl : Fl' J (upw S) := fun e he => by unfold upw; rw [root_fl F e he, F.clock e he, F.shape e he, (z_fl F).D1 oJ (fun _ h => (log_c2 oJ M h).2.differentiableAt (by simp)) e he]
include M in
lemma Rate.on_glue : Glued A (on S) := fun e i => by unfold on zs; rw [glue_root M e i, glue_mb M e i]
include M in
lemma Rate.upw_glue : Glued A (upw S) := fun e i => by
  have gw : Glued A (wave S) := fun e i => by unfold wave; rw [M.glued.2.1 e i]
  unfold upw; rw [M.glued.1 e i, glue_root M e i, M.glued.2.1 e i, gw.D 1 e i]
include oJ M F in
/-- the twist for the two changes, together -/
lemma Rate.tw_two {e : Event} (he : e 0 ∈ J) : S.tw (tri 0 1 0) e * S.h e 1 1 - S.tw (tri 0 0 1) e * S.h e 2 2 = 2 * on S e := by
  have p1 := (h_pos M he 1).ne'; have p2 := (h_pos M he 2).ne'
  have u1 : ∀ i j, up (S.q e) (tri 0 1 0) i j = if i = 1 ∧ j = 1 then 1 / S.h e 1 1 else 0 := fun i j => by
    rw [q_tri M F he]; unfold up; rw [Fin.sum_univ_three]
    fin_cases i <;> fin_cases j <;> simp [tri]
  have u2 : ∀ i j, up (S.q e) (tri 0 0 1) i j = if i = 2 ∧ j = 2 then 1 / S.h e 2 2 else 0 := fun i j => by
    rw [q_tri M F he]; unfold up; rw [Fin.sum_univ_three]
    fin_cases i <;> fin_cases j <;> simp [tri]
  unfold Story.tw on zs; simp only [u1, u2, Fin.sum_univ_three, grow_flat oJ M F he]; simp; field_simp; ring
include oJ hA hK M F in
/-- and its rate -/
lemma Rate.tw_dt {e : Event} (he : e 0 ∈ J) : D 0 (S.tw (tri 0 1 0)) e * S.h e 1 1 - D 0 (S.tw (tri 0 0 1)) e * S.h e 2 2 = 2 * D 0 (on S) e + 4 * on S e * (S.N e * S.mb e 0 0 - S.sig e) := by
  have p1 := (h_pos M he 1).ne'; have p2 := (h_pos M he 2).ne'
  have l1 := D_line ((tw_c1 M (tri 0 1 0) he oJ hA hK).differentiableAt (by simp)) 0
  have l2 := D_line ((tw_c1 M (tri 0 0 1) he oJ hA hK).differentiableAt (by simp)) 0
  have h1 := D_line ((M.h2 he 1 1).differentiableAt (by simp)) 0
  have h2 := D_line ((M.h2 he 2 2).differentiableAt (by simp)) 0
  have lo := (D_line ((on_c1 M he oJ hA hK).differentiableAt (by simp)) 0).const_mul 2
  have u := lo.unique (((l1.fun_mul h1).fun_sub (l2.fun_mul h2)).congr_of_eventuallyEq ((stay oJ he 0).mono fun r hr => (tw_two oJ M F hr).symm))
  simp only [zero_smul, add_zero] at u
  rw [show D 0 (fun z => S.h z 1 1) e = _ from h_t oJ M F he 1, show D 0 (fun z => S.h z 2 2) e = _ from h_t oJ M F he 2] at u
  have T1 : S.tw (tri 0 1 0) e * S.h e 1 1 = S.root e * (S.mb e 1 1 - S.grow e) := by
    have u1 : ∀ i j, up (S.q e) (tri 0 1 0) i j = if i = 1 ∧ j = 1 then 1 / S.h e 1 1 else 0 := fun i j => by
      rw [q_tri M F he]; unfold up; rw [Fin.sum_univ_three]
      fin_cases i <;> fin_cases j <;> simp [tri]
    unfold Story.tw; simp only [u1, Fin.sum_univ_three]; simp; field_simp
  have T2 : S.tw (tri 0 0 1) e * S.h e 2 2 = S.root e * (S.mb e 2 2 - S.grow e) := by
    have u2 : ∀ i j, up (S.q e) (tri 0 0 1) i j = if i = 2 ∧ j = 2 then 1 / S.h e 2 2 else 0 := fun i j => by
      rw [q_tri M F he]; unfold up; rw [Fin.sum_univ_three]
      fin_cases i <;> fin_cases j <;> simp [tri]
    unfold Story.tw; simp only [u2, Fin.sum_univ_three]; simp; field_simp
  rw [grow_flat oJ M F he] at T1 T2
  rw [u]; unfold on zs
  linear_combination -2 * (S.N e * S.mb e 1 1 + S.sig e) * T1 + 2 * (S.N e * S.mb e 2 2 + S.sig e) * T2
include oJ hA hK M F ht
/-- summed against a test of the height -/
lemma Rate.wave_weak {f f' : ℝ → ℝ} (T : Tst A f f') : Rd A (fun x => D 0 (on S) (pt t x) * f x) = -Rd A fun x => upw S (pt t x) * f' x := by
  have G := w.c.hG.ne'; have pi := Real.pi_ne_zero
  have J' : ∀ {z : Event}, z 0 = t → z 0 ∈ J := fun h => by rwa [h]
  obtain ⟨tf, tf1, tf2⟩ := lift_test (t := t) T
  have h1t : ∀ i, Test A t fun e => S.h e i i := fun i => ⟨fun e he => (M.h2 (J' he) i i).of_le (by norm_num), (glue_h M).map fun h => h i i⟩
  have t1 : Test A t fun e => S.h e 1 1 * f (e 1) := (h1t 1).mul tf
  have t2 : Test A t fun e => S.h e 2 2 * f (e 1) := (h1t 2).mul tf
  have sy : ∀ y z i j, tri 0 y z i j = tri 0 y z j i := fun y z i j => by
    unfold tri; by_cases h : i = j
    · rw [h]
    · rw [ite_eq_right h, ite_eq_right (Ne.symm h)]
  have L1 := tw_law oJ hA hK M ht t1 (sy 1 0)
  have L2 := tw_law oJ hA hK M ht t2 (sy 0 1)
  rw [Finset.sum_eq_zero fun j _ => (Sum_congr fun e he => mt_none oJ F ht j he _ 1 0).trans (by simp [LCC13.Sum]), sub_zero] at L1
  rw [Finset.sum_eq_zero fun j _ => (Sum_congr fun e he => mt_none oJ F ht j he _ 0 1).trans (by simp [LCC13.Sum]), sub_zero] at L2
  set ψ1 : Event → ℝ := still t fun e => S.h e 1 1 * f (e 1) with hψ1
  set ψ2 : Event → ℝ := still t fun e => S.h e 2 2 * f (e 1) with hψ2
  have fg : ∀ {ψ : Event → ℝ} (_ : Test A t ψ) (E : Shape), Fn A t fun e => Gd w S e (turn (fun i j => still t ψ e * E i j) fun c => fun i j => D c (still t ψ) e * E i j) := fun {ψ} tψ E => by
    have c := still_c1 tψ
    have gφ : Glued A (still t ψ) := still_glue tψ.glue
    have tc : ∀ e, ContinuousAt (fun e => turn (fun i j => still t ψ e * E i j) fun c => fun i j => D c (still t ψ) e * E i j) e := fun e =>
      continuousAt_const.prodMk (((continuousAt_pi.2 fun i => continuousAt_pi.2 fun j => (c e).continuousAt.mul continuousAt_const).prodMk
        (continuousAt_pi.2 fun a => continuousAt_pi.2 fun i => continuousAt_pi.2 fun j => (D_ca (c e) a).mul continuousAt_const)).prodMk continuousAt_const)
    have tg : Glued A (fun e => turn (fun i j => still t ψ e * E i j) fun c => fun i j => D c (still t ψ) e * E i j) := fun e m => by
      have q : ∀ c, D c (still t ψ) (e + A • Pi.single m.succ 1) = D c (still t ψ) e := fun c => gφ.D c e m
      simp only [q, gφ e m]
    exact ⟨fun e he => (Gd_ca M (J' he)).clm_apply (tc e), fun e m => by show Gd w S _ _ = Gd w S e _; rw [glue_Gd M e m]; exact congrArg (Gd w S e) (tg e m)⟩
  have f1 := fg t1 (tri 0 1 0); have f2 := fg t2 (tri 0 0 1)
  have r1 : Fn A t fun e => D 0 (S.tw (tri 0 1 0)) e * (S.h e 1 1 * f (e 1)) := (Fn.mk (fun e he => D_ca (tw_c1 M (tri 0 1 0) (J' he) oJ hA hK) 0) ((tw_glue M (tri 0 1 0)).D 0)).mul t1.fn
  have r2 : Fn A t fun e => D 0 (S.tw (tri 0 0 1)) e * (S.h e 2 2 * f (e 1)) := (Fn.mk (fun e he => D_ca (tw_c1 M (tri 0 0 1) (J' he) oJ hA hK) 0) ((tw_glue M (tri 0 0 1)).D 0)).mul t2.fn
  -- at each event
  have pw : ∀ e, e 0 = t → 16 * Real.pi * w.c.G * (Gd w S e (turn (fun i j => ψ1 e * tri 0 1 0 i j) fun c => fun i j => D c ψ1 e * tri 0 1 0 i j) - Gd w S e (turn (fun i j => ψ2 e * tri 0 0 1 i j) fun c => fun i j => D c ψ2 e * tri 0 0 1 i j))
      = 4 * on S e * (S.N e * S.mb e 0 0 - S.sig e) * f (e 1) - 2 * (upw S e * f' (e 1)) := fun e he => by
    have he' := J' he
    have dh : ∀ i, DifferentiableAt ℝ (fun z => S.h z i i) e := fun i => (M.h2 he' i i).differentiableAt (by simp)
    have df := tf.d he
    have D1 : ∀ c, D c (fun z : Event => S.h z 1 1 * f (z 1)) e = sD S.h e c 1 1 * f (e 1) + S.h e 1 1 * D c (fun z : Event => f (z 1)) e := fun c => (D_mul (dh 1) df c).trans (add_comm _ _)
    have D2' : ∀ c, D c (fun z : Event => S.h z 2 2 * f (z 1)) e = sD S.h e c 2 2 * f (e 1) + S.h e 2 2 * D c (fun z : Event => f (z 1)) e := fun c => (D_mul (dh 2) df c).trans (add_comm _ _)
    have o := (sD_flat oJ F he').2
    have s2 : sD S.h e 2 = 0 := o 1 (by decide)
    have s3 : sD S.h e 3 = 0 := o 2 (by decide)
    have g2 : D 2 (fun z : Event => f (z 1)) e = 0 := tf2 1 (by decide) e
    have g3 : D 3 (fun z : Event => f (z 1)) e = 0 := tf2 2 (by decide) e
    have g := Gd_wave oJ hA hK M F he' (f (e 1)) (f' (e 1)) (fun c => D c ψ1 e) (fun c => D c ψ2 e) ⟨still_rate t1 e, still_rate t2 e⟩
      ⟨(still_D t1 he 1).trans (by show D 2 _ e = 0; rw [D1, s2, g2]; simp), (still_D t2 he 1).trans (by show D 2 _ e = 0; rw [D2', s2, g2]; simp)⟩
      ⟨(still_D t1 he 2).trans (by show D 3 _ e = 0; rw [D1, s3, g3]; simp), (still_D t2 he 2).trans (by show D 3 _ e = 0; rw [D2', s3, g3]; simp)⟩
      ⟨(still_D t1 he 0).trans (by show D 1 _ e = _; rw [D1, tf1]), (still_D t2 he 0).trans (by show D 1 _ e = _; rw [D2', tf1])⟩
    rw [← map_sub, turn_sub]
    have q1 : ψ1 e = S.h e 1 1 * f (e 1) := still_on he
    have q2 : ψ2 e = S.h e 2 2 * f (e 1) := still_on he
    have E1 : ((fun i j => ψ1 e * tri 0 1 0 i j) - fun i j => ψ2 e * tri 0 0 1 i j : Shape) = tri 0 (S.h e 1 1 * f (e 1)) (-(S.h e 2 2 * f (e 1))) := by
      funext i j; rw [Pi.sub_apply, Pi.sub_apply, q1, q2]; fin_cases i <;> fin_cases j <;> simp [tri]
    have E2 : (((fun c => fun i j => D c ψ1 e * tri 0 1 0 i j) - fun c => fun i j => D c ψ2 e * tri 0 0 1 i j) : Fin 4 → Shape) = fun c => tri 0 (D c ψ1 e) (-(D c ψ2 e)) := by
      funext c i j; rw [Pi.sub_apply, Pi.sub_apply, Pi.sub_apply]; fin_cases i <;> fin_cases j <;> simp [tri]
    rw [E1, E2, g]; unfold on upw; ring
  have fo : Fn A t (on S) := ⟨fun e he => (on_c1 M (J' he) oJ hA hK).continuousAt, on_glue M⟩
  have fo' : Fn A t (D 0 (on S)) := ⟨fun e he => D_ca (on_c1 M (J' he) oJ hA hK) 0, (on_glue M).D 0⟩
  have fu : Fn A t (upw S) := ⟨fun e he => (upw_c1 oJ M (J' he)).continuousAt, upw_glue M⟩
  have ff' : Fn A t fun e : Event => f' (e 1) := by have := tf.dfn 1; rwa [funext tf1] at this
  have a1 : LCC13.Sum A t (fun e => D 0 (on S) e * f (e 1)) = -LCC13.Sum A t fun e => upw S e * f' (e 1) := by
    have x : LCC13.Sum A t (fun e => 16 * Real.pi * w.c.G * (Gd w S e (turn (fun i j => ψ1 e * tri 0 1 0 i j) fun c => fun i j => D c ψ1 e * tri 0 1 0 i j) - Gd w S e (turn (fun i j => ψ2 e * tri 0 0 1 i j) fun c => fun i j => D c ψ2 e * tri 0 0 1 i j)))
        = LCC13.Sum A t (fun e => D 0 (S.tw (tri 0 1 0)) e * (S.h e 1 1 * f (e 1)) - D 0 (S.tw (tri 0 0 1)) e * (S.h e 2 2 * f (e 1))) := by
      rw [Sum_mul, SFsub f1 f2, SFsub r1 r2, ← L1, ← L2]; field_simp
    have y : LCC13.Sum A t (fun e => 2 * (D 0 (on S) e * f (e 1)) + 2 * (upw S e * f' (e 1))) = 0 := by
      have z : LCC13.Sum A t (fun e => (D 0 (S.tw (tri 0 1 0)) e * (S.h e 1 1 * f (e 1)) - D 0 (S.tw (tri 0 0 1)) e * (S.h e 2 2 * f (e 1))) - 16 * Real.pi * w.c.G * (Gd w S e (turn (fun i j => ψ1 e * tri 0 1 0 i j) fun c => fun i j => D c ψ1 e * tri 0 1 0 i j) - Gd w S e (turn (fun i j => ψ2 e * tri 0 0 1 i j) fun c => fun i j => D c ψ2 e * tri 0 0 1 i j))) = 0 := by
        rw [SFsub (r1.sub r2) ((Fn.const _).mul (f1.sub f2)), x, sub_self]
      rw [← z]; refine Sum_congr fun e he => ?_
      rw [pw e he]; have := tw_dt oJ hA hK M F (J' he); linear_combination -f (e 1) * this
    rw [SFadd ((Fn.const 2).mul (fo'.mul tf.fn)) ((Fn.const 2).mul (fu.mul ff')), Sum_mul, Sum_mul] at y; linarith
  have z : (A ^ 2) ≠ 0 := by positivity
  rw [sum_flat hA fun e he => by rw [(on_fl oJ M F).D0 oJ (fun _ h => (on_c1 M h oJ hA hK).differentiableAt (by simp)) e (J' he)]; rfl,
    sum_flat hA fun e he => by rw [(upw_fl oJ M F) e (J' he)]; rfl, ← mul_neg] at a1
  exact mul_left_cancel₀ z a1
/-- AT EVERY HEIGHT -/
theorem wave_eq (x : ℝ) : HasDerivAt (fun y => upw S (pt t y)) (D 0 (on S) (pt t x)) x := by
  have J' : ∀ {z : Event}, z 0 = t → z 0 ∈ J := fun h => by rwa [h]
  have fo' : Fn A t (D 0 (on S)) := ⟨fun e he => D_ca (on_c1 M (J' he) oJ hA hK) 0, (on_glue M).D 0⟩
  have fu : Fn A t (upw S) := ⟨fun e he => (upw_c1 oJ M (J' he)).continuousAt, upw_glue M⟩
  exact slope_of_weak hA (Fn_rd fo') (go_round fo'.g t) (Fn_rd fu) (go_round fu.g t) (fun f f' T => wave_weak oJ hA hK M F ht T) x
end eqs
/-- H3: ITS EQUATION -/
theorem h3 : LCC19.X3 := fun k w K J A S oJ hA hK M F e he => by
  have pd : ∀ z, z 0 ∈ J → S.root z / S.N z * D 0 (wave S) z = Rate.on S z := fun z hz => by
    have n := (M.N.2 z hz).ne'
    rw [wave_t oJ M F hz]; unfold Rate.on; field_simp
  have near : (fun z => S.root z / S.N z * D 0 (wave S) z) =ᶠ[𝓝 e] Rate.on S := by
    filter_upwards [(oJ.preimage (continuous_apply (0 : Fin 4))).mem_nhds he] with z hz using pd z hz
  have ut : (fun z => S.N z * S.root z / S.h z 0 0 * D 1 (wave S) z) = Rate.upw S := rfl
  have d1 := (on_c1 M he oJ hA hK).differentiableAt (by simp)
  have d2 := (upw_c1 oJ M he).differentiableAt (by simp)
  refine ⟨d1.congr_of_eventuallyEq near, by rw [ut]; exact d2, ?_⟩
  show D 0 _ e = D 1 _ e
  rw [ut, show D 0 (fun z => S.root z / S.N z * D 0 (wave S) z) e = D 0 (Rate.on S) e from congrArg (fun L : Event →L[ℝ] ℝ => L (Pi.single 0 1)) near.fderiv_eq]
  rw [(on_fl oJ M F).D0 oJ (fun _ h => (on_c1 M h oJ hA hK).differentiableAt (by simp)) e he, (upw_fl oJ M F).D1 oJ (fun _ h => (upw_c1 oJ M h).differentiableAt (by simp)) e he, lane_pt]
  exact (wave_eq oJ hA hK M F he (e 1)).unique (d_x ((upw_c1 oJ M (e := pt (e 0) (e 1)) he).differentiableAt (by simp)))
end LCC19
