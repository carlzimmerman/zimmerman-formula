import LCC19_ShutY0
import LCC18_Uni6
import LCC19_Proof
/-! G1 IS FALSE: k_ij cannot be left off the list. A universe of evenly spread matter whose lengths along the sheets part up to the moment 2, and from then on close again just as fast: the shape has no jump there, its rate of change has, and so has k_ij. Before the moment and after it, it is LCC18's `parting`, once with the beat 1 and once with the beat -1. Up to the moment 2 it is in the same state as the universe that goes on parting. No push acts in either. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC19.Shut.Turn
open LCC1 LCC2 LCC3 LCC13 LCC18.Uni
open LCC9 (Glued cube)
open LCC10 (Real3 mix)
open LCC15 (Carried Within Look One)
open LCC18 (Sheets room)
open LCC13.World (glued_time soft_time w0 M0 m0 M0p)

variable {w : Law} {T : Set ℝ} {m : ℝ} {X k : Fin 3 → ℝ → ℝ} {V : ℝ → ℝ}
/-- the equations are asked at each time by itself: near each time it is enough to be like something that obeys them -/
lemma glue (h : ∀ t ∈ T, ∃ (T1 : Set ℝ) (X1 k1 : Fin 3 → ℝ → ℝ), Grows w m T1 X1 k1 V ∧ t ∈ T1 ∧ ∀ᶠ s in 𝓝 t, ∀ i, X i s = X1 i s ∧ k i s = k1 i s) : Grows w m T X k V := by
  have a : ∀ t ∈ T, ∃ (T1 : Set ℝ) (X1 k1 : Fin 3 → ℝ → ℝ), Grows w m T1 X1 k1 V ∧ t ∈ T1 ∧ (∀ i, X i =ᶠ[𝓝 t] X1 i) ∧ (∀ i, k i =ᶠ[𝓝 t] k1 i) ∧ (∀ i, X i t = X1 i t) ∧ ∀ i, k i t = k1 i t := fun t ht => by
    obtain ⟨T1, X1, k1, G, h1, e⟩ := h t ht
    exact ⟨T1, X1, k1, G, h1, fun i => e.mono fun s h => (h i).1, fun i => e.mono fun s h => (h i).2, fun i => (e.self_of_nhds i).1, fun i => (e.self_of_nhds i).2⟩
  refine ⟨fun i t ht => ?_, fun i t ht => ?_, fun i t ht => ?_, fun i t ht => ?_, fun t ht => ?_, fun t ht => ?_, fun t ht => ?_, fun t ht => ?_, fun i t ht => ?_⟩
  all_goals obtain ⟨T1, X1, k1, G, h1, eX, ek, x, y⟩ := a t ht
  · rw [x]; exact G.pos i t h1
  · rw [x, y]; exact (G.dX i t h1).congr_of_eventuallyEq (eX i)
  · exact (G.cX i t h1).congr_of_eventuallyEq (eX i)
  · exact (G.ck i t h1).congr_of_eventuallyEq (ek i)
  · exact G.V0 t h1
  · exact G.cV t h1
  · rw [x, x, x]; exact G.sq t h1
  · have := G.first t h1; unfold pr at this ⊢; rw [y, y, y]; exact this
  · have e : LCC18.Uni.cb X k V i =ᶠ[𝓝 t] LCC18.Uni.cb X1 k1 V i := by
      filter_upwards [eX i, ek 0, ek 1, ek 2, ek i] with s a b c d f
      unfold LCC18.Uni.cb sm; rw [a, b, c, d, f]
    have c : LCC18.Uni.ca w X k V i t = LCC18.Uni.ca w X1 k1 V i t := by unfold LCC18.Uni.ca sm pr; rw [x, y, y, y, y]
    rw [c]; exact (G.second i t h1).congr_of_eventuallyEq e

/-- a universe with straight axes and lengths squared X i, clock's rate 1, no push, no charge, helper zero, matter evenly spread and at rest -/
noncomputable def gw (X : Fin 3 → ℝ → ℝ) : Story 1 where
  N _ := 1
  h e := fun i j => if i = j then X i (e 0) else 0
  l _ := 0
  F := uw 1 X (fun _ => 0) fun _ => 0
section
lemma gw_told (e : Event) : (gw X).F.g e = mix 1 0 ((gw X).h e) := by
  show dg (fun l => X l (e 0)) = _
  refine LCC10.tab_ext ?_ (fun j => ?_) (fun i => ?_) fun i j => ?_
  · rw [LCC10.mix00, dg_apply]; simp
  · rw [LCC10.mix0s, dg_apply]; simp [(Fin.succ_ne_zero j).symm]
  · rw [LCC10.mixs0, dg_apply]; simp
  · rw [LCC10.mixss, dg_apply]; fin_cases i <;> fin_cases j <;> simp [gw]
lemma gw_v0 (j : Fin 1) (i : Fin 3) (e : Event) : D 0 (fun z => (gw X).F.v j z i) e = 0 := dD_const 0 (fun _ _ => rfl) e
lemma gw_mat (e : Event) : Matrix.of ((gw X).h e) = Matrix.diagonal fun i => X i (e 0) := by ext i j; rw [Matrix.diagonal_apply]; rfl
lemma gw_real {e : Event} (h : ∀ i, 0 < X i (e 0)) : Real3 ((gw X).h e) := by unfold Real3; rw [gw_mat]; exact Matrix.PosDef.diagonal h
lemma gw_glued (A : ℝ) : Glued A (gw X).h := glued_time A fun t => fun i j => if i = j then X i t else 0
/-- it does not change along the slice -/
lemma gw_even (c : Fin 3) (i j : Fin 3) : D c.succ (fun z => (gw X).h z i j) = fun _ => 0 := funext fun e => timeline (fun t => if i = j then X i t else 0) c e
variable (G : Grows w0 (∑ j, M0 j) T X k V)
include G
/-- a motion where the equations hold -/
theorem gw_motion (oT : IsOpen T) (A : ℝ) : LCC19.Motion w0 K0 T A (gw X) where
  told := gw_told
  N := ⟨fun e _ => contDiffAt_const, fun e _ => one_pos⟩
  h := by
    refine ⟨fun e he => ?_, fun e he => gw_real fun i => G.pos i _ he⟩
    refine contDiffAt_pi.2 fun i => contDiffAt_pi.2 fun j => ?_
    by_cases h : i = j
    · have : ContDiffAt ℝ 2 (fun z : Event => X i (z 0)) e := soft_time (G.cX i _ he)
      simpa [gw, h] using this
    · simpa [gw, h] using (contDiffAt_const : ContDiffAt ℝ _ (fun _ : Event => (0 : ℝ)) e)
  l := fun e _ => contDiffAt_const
  y := fun e _ => contDiffAt_const
  P := fun e _ => continuousAt_const
  even := ⟨fun e _ => contDiffAt_const, fun e _ => contDiffAt_const, fun e _ => contDiffAt_const⟩
  keep := ⟨fun e _ => contDiffAt_const, fun e _ => contDiffAt_const, fun e _ => contDiffAt_const⟩
  v := fun j => ⟨fun e _ => contDiffAt_const, fun i e _ => by rw [funext (gw_v0 (X := X) j i)]; exact contDiffAt_const⟩
  slow := fun j e _ => by simp only [gw_v0, mul_zero, Finset.sum_const_zero]; exact pow_pos one_pos 2
  glued := ⟨fun _ _ => rfl, gw_glued A, fun _ _ => rfl, fun _ _ => rfl, fun _ _ => rfl, fun _ _ => rfl, fun _ _ => rfl, fun _ _ => rfl, fun _ _ => rfl, fun _ _ => rfl, fun _ _ => rfl, fun _ _ _ => rfl⟩
  thr := fun e _ => contDiffAt_const
  obeys := steady rfl G (fun t _ => by simp [m0]) fun t _ => by simp [m0]
lemma gw_rate {e : Event} (he : e 0 ∈ T) (i j : Fin 3) : D 0 (fun z => (gw X).h z i j) e = if i = j then 2 * X i (e 0) * k i (e 0) else 0 := by
  by_cases h : i = j
  · subst h
    have : (fun z : Event => (gw X).h z i i) = fun z => X i (z 0) := funext fun z => by simp [gw]
    rw [this, ite_eq_left rfl]; exact timeD (G.dX i _ he)
  · have : (fun z : Event => (gw X).h z i j) = fun _ => 0 := funext fun z => by simp [gw, h]
    rw [this, ite_eq_right h]; exact dD_const 0 (fun _ _ => rfl) e
lemma gw_usual {e : Event} (he : e 0 ∈ T) (i j : Fin 3) : (gw X).usual e i j = if i = j then X i (e 0) * k i (e 0) else 0 := by
  unfold Story.usual; rw [gw_rate G he, show (gw X).N e = 1 from rfl]; split_ifs <;> ring
lemma gw_root {e : Event} (he : e 0 ∈ T) : (gw X).root e = V (e 0) := by
  unfold Story.root; rw [gw_mat, Matrix.det_diagonal, Fin.prod_univ_three, ← G.sq _ he]; exact Real.sqrt_sq (G.V0 _ he).le
end
lemma gw_sheets (J : Set ℝ) : Sheets K0 J (gw X) where
  stuff _ _ := ⟨rfl, rfl⟩
  clock _ _ := rfl
  shape _ _ := rfl
  straight e _ i j h := ite_eq_right h
  push _ _ := ⟨rfl, rfl, rfl, rfl⟩
  places _ _ _ := ⟨rfl, rfl, rfl⟩

/-! ### parting up to the moment 2, closing from then on -/
noncomputable abbrev DD : ℝ := ∑ j, M0 j
/-- the lean with which the second part has to start -/
noncomputable def qq : ℝ := 2 * ∫ s in (1 : ℝ)..2, 1 / room w0 DD 1 s
noncomputable def Xt (i : Fin 3) (t : ℝ) : ℝ := if t < 2 then XX w0 DD 1 0 1 i t else XX w0 DD (-1) qq 1 i t
noncomputable def kt (i : Fin 3) (t : ℝ) : ℝ := if t < 2 then KK w0 DD 1 i t else KK w0 DD (-1) i t
lemma rm_same : room w0 DD (-1) = room w0 DD 1 := funext fun t => rm_abs ab1 t
/-- the lengths have no jump -/
lemma join (i : Fin 3) : XX w0 DD (-1) qq 1 i 2 = XX w0 DD 1 0 1 i 2 := by
  have : LCC18.lean w0 DD (-1) qq 1 2 = LCC18.lean w0 DD 1 0 1 2 := by unfold LCC18.lean qq; rw [rm_same]; ring
  unfold XX; rw [this, rm_same]
lemma grows_t : Grows w0 DD (Ioi 0 \ {2}) Xt kt (room w0 DD 1) := glue fun t ht => by
  have t0 : (0 : ℝ) < t := ht.1
  have t2 : t ≠ 2 := ht.2
  rcases lt_or_gt_of_ne t2 with h | h
  · exact ⟨Ioi 0, _, _, grows 1 0 1 Lp M0p one_pos, t0, (eventually_lt_nhds h).mono fun s hs i => ⟨ite_eq_left hs, ite_eq_left hs⟩⟩
  · have G := grows (w := w0) (D := DD) (-1) qq 1 Lp M0p one_pos
    rw [rm_same] at G
    exact ⟨Ioi 0, _, _, G, t0, (eventually_gt_nhds h).mono fun s hs i => ⟨ite_eq_right hs.not_gt, ite_eq_right hs.not_gt⟩⟩
lemma XX_ca (p q : ℝ) (i : Fin 3) : ContinuousAt (XX w0 DD p q 1 i) 2 := (XX_c p q 1 Lp M0p one_pos i two_pos).continuousAt
lemma KK_ca (p : ℝ) (i : Fin 3) : ContinuousAt (KK w0 DD p i) 2 := ((grows (w := w0) (D := DD) p 0 1 Lp M0p one_pos).ck i 2 (mem_Ioi.2 two_pos)).continuousAt
lemma Xt_ca (i : Fin 3) : ContinuousAt (Xt i) 2 := by
  have e : Xt i 2 = XX w0 DD 1 0 1 i 2 := by unfold Xt; rw [ite_eq_right (lt_irrefl _)]; exact join i
  show Tendsto (Xt i) (𝓝 2) (𝓝 (Xt i 2))
  rw [e]
  have a := (XX_ca 1 0 i).tendsto; have b := (XX_ca (-1) qq i).tendsto; rw [join] at b
  exact a.if' b
lemma Xt_pos (i : Fin 3) {t : ℝ} (ht : 0 < t) : 0 < Xt i t := by
  unfold Xt; split_ifs
  · exact XX_pos 1 0 1 Lp M0p i ht
  · exact XX_pos (-1) qq 1 Lp M0p i ht
/-- how fast they change is bounded near the moment 2 -/
lemma rate_t : ∃ B : ℝ, ∀ᶠ s in 𝓝 (2 : ℝ), ∀ i, |2 * Xt i s * kt i s| ≤ B := by
  let f : ℝ → ℝ → Fin 3 → ℝ → ℝ := fun p q i s => 2 * XX w0 DD p q 1 i s * KK w0 DD p i s
  have c : ∀ p q i, ∀ᶠ s in 𝓝 (2 : ℝ), |f p q i s| < |f p q i 2| + 1 := fun p q i =>
    (((continuousAt_const.mul (XX_ca p q i)).mul (KK_ca p i)).abs).eventually_lt continuousAt_const (lt_add_one _)
  refine ⟨∑ i, ((|f 1 0 i 2| + 1) + (|f (-1) qq i 2| + 1)), ?_⟩
  filter_upwards [eventually_all.2 (c 1 0), eventually_all.2 (c (-1) qq)] with s a b i
  have t : |2 * Xt i s * kt i s| ≤ (|f 1 0 i 2| + 1) + (|f (-1) qq i 2| + 1) := by
    unfold Xt kt; split_ifs
    · have := a i; have := abs_nonneg (f (-1) qq i 2); show |f 1 0 i s| ≤ _; linarith
    · have := b i; have := abs_nonneg (f 1 0 i 2); show |f (-1) qq i s| ≤ _; linarith
  exact t.trans (Finset.single_le_sum (f := fun i => (|f 1 0 i 2| + 1) + (|f (-1) qq i 2| + 1)) (fun i _ => by positivity) (Finset.mem_univ i))
/-- THE UNIVERSE THAT TURNS ROUND passes the moment 2 in all but k_ij -/
theorem turn_joined : Joined w0 K0 (Ioi 0) {2} 1 (gw Xt) := by
  have two : ∀ {e : Event}, e 0 ∈ Ioi (0 : ℝ) ∩ {2} → e 0 = 2 := fun h => h.2
  have nil : ∀ (J Z : Set ℝ), Closes J Z fun _ => 0 := fun _ _ _ _ => ⟨0, tendsto_const_nhds⟩
  exact
  { between := gw_motion grows_t (isOpen_Ioi.sdiff isClosed_singleton) 1
    N := fun e _ => ⟨continuousAt_const, one_pos⟩
    slope := fun c => by rw [show D c.succ (gw Xt).N = fun _ => 0 from funext fun e => timeline (fun _ => 1) c e]; exact nil _ _
    h := fun e he => by
      refine ⟨continuousAt_pi.2 fun i => continuousAt_pi.2 fun j => ?_, gw_real fun i => Xt_pos i he.1⟩
      by_cases h : i = j
      · have : ContinuousAt (fun z : Event => Xt i (z 0)) e := ContinuousAt.comp (g := Xt i) (f := fun z : Event => z 0) (by rw [two he]; exact Xt_ca i) (continuous_apply (0 : Fin 4)).continuousAt
        simpa [gw, h] using this
      · simpa [gw, h] using (continuousAt_const : ContinuousAt (fun _ : Event => (0 : ℝ)) e)
    bent := fun i j c => ⟨by rw [gw_even]; exact nil _ _, fun d => by rw [gw_even, show D c.succ (fun _ : Event => (0 : ℝ)) = fun _ => 0 from funext fun e => dD_const _ (fun _ _ => rfl) e]; exact nil _ _⟩
    rate := fun z hz => by
      obtain ⟨B, h⟩ := rate_t
      have z2 : z = 2 := hz.2
      subst z2
      refine ⟨max B 0, ?_⟩
      filter_upwards [nhdsWithin_le_nhds h, nhdsWithin_le_nhds (isOpen_Ioi.mem_nhds hz.1), self_mem_nhdsWithin] with s b s0 sn e he i j
      rw [gw_rate grows_t (by rw [he]; exact ⟨s0, sn⟩)]
      split_ifs
      · rw [he]; exact (b i).trans (le_max_left _ _)
      · rw [abs_zero]; exact le_max_right _ _
    push := fun e _ => ⟨continuousAt_const, continuousAt_const⟩
    even := fun e _ => ⟨continuousAt_const, continuousAt_const, continuousAt_const⟩
    v := fun j e _ => contDiffAt_const
    slow := fun j e _ => by simp only [gw_v0, mul_zero, Finset.sum_const_zero]; exact pow_pos one_pos 2 }
/-- the limits at a moment of Z are among LCC15's -/
lemma _root_.LCC19.Shut.within_inside {k : ℕ} {w : Law} {K : Fin k → Kind} {A t : ℝ} {S : Story k} (W : Within w K A t S) : Inside w K A t S := by
  obtain ⟨lo, hi, d, C, R, H⟩ := W
  exact ⟨lo, hi, d, C, ⟨R.rate, R.depth, fun e _ => by show 3 * (0 : ℝ) ≤ S.grow e ^ 2; rw [mul_zero]; exact sq_nonneg _, R.long, R.thin⟩, ⟨H.eps, H.rate, H.depth, H.thin⟩⟩
theorem _root_.LCC19.g1_false : ¬ LCC19.G1 := fun F => by
  obtain ⟨a, b, c, d, i, -⟩ := U_in 1 0
  have ap : Apart (Ioi 0) {(2 : ℝ)} := fun s _ => by
    by_cases h : s = 2
    · subst h; exact self_mem_nhdsWithin
    · exact nhdsWithin_le_nhds (isOpen_compl_singleton.mem_nhds h)
  have P : Joined w0 K0 (Ioi 0) {2} 1 (U 1 0) := (((y0 1 w0 K0 (Ioi 0) {2} 1 (U 1 0) isOpen_Ioi ap one_pos a).1 (x0 1 w0 K0 (Ioi 0) 1 (U 1 0) c))).toJoined
  have G := grows_t
  have G1 := grows (w := w0) (D := DD) 1 0 1 Lp M0p one_pos
  have us : ∀ {e : Event}, 0 < e 0 → ∀ i j, (U 1 0).usual e i j = if i = j then XX w0 DD 1 0 1 i (e 0) * KK w0 DD 1 i (e 0) else 0 := fun he i j => par_usual 1 0 Lp M0p one_pos he i j
  have o := F 1 w0 K0 (Ioi 0) {2} 1 0 1 (U 1 0) (gw Xt) isOpen_Ioi isPreconnected_Ioi ap ⟨one_in, by norm_num⟩ one_pos a b (fun _ _ => contDiffAt_const) P turn_joined d (gw_sheets _)
    ⟨fun e he => by funext i j; rw [U_h, he]; show (if i = j then Xt i (e 0) else 0) = _; rw [he]; unfold Xt; rw [ite_eq_left (by norm_num : (1 : ℝ) < 2)],
      fun e he => by
        funext i j
        rw [us (by rw [he]; exact one_pos), gw_usual G (by rw [he]; exact ⟨one_in, by norm_num⟩), he]; unfold Xt kt
        rw [ite_eq_left (by norm_num : (1 : ℝ) < 2), ite_eq_left (by norm_num : (1 : ℝ) < 2)],
      fun _ _ _ _ => rfl, fun j e _ _ => by
        rw [show (U 1 0).speed j e = 0 from par_speed _ _ _ _ _ _ _ _ _]; funext i; unfold Story.speed; rw [gw_v0, zero_div]; rfl⟩
    (fun s hs => by
      have n : ∀ e, (U 1 0).N e = 1 := fun _ => rfl
      have n' : ∀ e, (gw Xt).N e = 1 := fun _ => rfl
      have r : ∀ x : Fin 3 → ℝ, (gw Xt).root (Fin.cons s x) = room w0 DD 1 s := fun x => gw_root G (e := Fin.cons s x) hs
      unfold Pace; simp only [U_root (show 0 < s from hs.1), n, n', r])
    (fun s hs => i s hs.1) (fun s hs => within_inside (i s hs.1)) 3 ⟨mem_Ioi.2 (by norm_num), by norm_num⟩
  let e : Event := Fin.cons 3 0
  have e3 : e 0 = 3 := rfl
  have h3 : (0 : ℝ) < e 0 := by rw [e3]; norm_num
  have s1 := congrFun (congrFun (o.look.usual e rfl) 1) 1
  have s2 := congrFun (congrFun (o.look.shape e rfl) 1) 1
  rw [us h3, gw_usual G (by rw [e3]; exact ⟨mem_Ioi.2 (by norm_num), by norm_num⟩), ite_eq_left rfl, ite_eq_left rfl, e3] at s1
  rw [U_h, ite_eq_left rfl, e3] at s2
  change Xt 1 (e 0) = _ at s2
  rw [e3] at s2
  have x := (XX_pos (w := w0) (D := DD) 1 0 1 Lp M0p 1 (t := 3) (by norm_num)).ne'
  rw [s2] at s1
  have k3 := mul_left_cancel₀ x s1
  have r3 := (room_pos (w := w0) (D := DD) 1 Lp M0p (t := 3) (by norm_num)).ne'
  unfold kt at k3
  rw [ite_eq_right (by norm_num : ¬ (3 : ℝ) < 2)] at k3
  unfold KK at k3
  rw [rm_same, vd_abs ab1, div_left_inj' r3] at k3
  have one : LCC18.Uni.sg 1 = 1 := by simp [LCC18.Uni.sg]
  rw [one] at k3
  linarith
end LCC19.Shut.Turn
