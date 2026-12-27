import LCC13_False
import LCC13_Seen
/-! F4, F5, F6 are false: the examples of F1 and F2 once more, and for F6 the second reader's: the same universe, its slices numbered at a pace that changes. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC13.World
open LCC1 LCC2 LCC3 LCC13
open LCC9 (Glued cube door)
open LCC10 (Shape mix Real3)

/-- where the helper spreads nowhere the usual bending is k_ij -/
lemma usual_bend {S : Story 1} {e : Event} (h : LCC9.spread S.l e = 0) : S.usual e = S.bend e := by
  funext i j; rw [bend_usual]; unfold Story.sig; rw [h, zero_div, zero_div, mul_zero, sub_zero]

theorem f4_of (h3 : G3) : ¬ F4 := by
  intro F
  have hJ : ∀ t ∈ Ioi (1 / 2 : ℝ), 0 < (1 : ℝ) * t + 0 := fun t ht => by have : (1 / 2 : ℝ) < t := ht; linarith
  have hJ' : ∀ t ∈ Ioi (1 / 2 : ℝ), 0 < (2 : ℝ) * t + -1 := fun t ht => by have : (1 / 2 : ℝ) < t := ht; linarith
  have m1 : (1 : ℝ) ∈ Ioi (1 / 2 : ℝ) := by norm_num [mem_Ioi]
  have R := tale_reach h3 0 isOpen_Ioi hJ m1
  have := (F 1 w0 (LCC3.spread M0 m0 m0) (Ioi (1 / 2)) 1 1 1 1 0 _ (tale 1 0 0) (tale 2 (-1) 0) isOpen_Ioi m1 one_pos (st0 1) (tale_motion one_ne_zero 0 isOpen_Ioi hJ) (tale_motion two_ne_zero 0 isOpen_Ioi hJ')
    ⟨fun e he => ?_, fun e he => ?_, fun _ _ _ => rfl, fun j e _ => by rw [tale_speed, tale_speed]⟩ R.1 R.2).clock (Fin.cons 1 0) rfl
  · change |(2 : ℝ)| = |1| at this; norm_num at this
  · funext i j; change (if i = j then sz (2 * e 0 + -1) ^ 2 else 0) = if i = j then sz (1 * e 0 + 0) ^ 2 else 0; rw [he]; norm_num
  · rw [usual_bend (space_div 0 e), usual_bend (space_div 0 e), tale_bend two_ne_zero 0 (by rw [he]; norm_num), tale_bend one_ne_zero 0 (by rw [he]; norm_num), he]; norm_num

theorem f5_of (h3 : G3) : ¬ F5 := by
  intro F
  have hJ : ∀ t ∈ Ioi (0 : ℝ), 0 < (1 : ℝ) * t + 0 := fun t ht => by simpa using ht
  have m1 : (1 : ℝ) ∈ Ioi (0 : ℝ) := by simp
  have R := tale_reach h3 0 isOpen_Ioi hJ m1
  have := F 1 w0 (LCC3.spread M0 m0 m0) (Ioi 0) 1 1 1 1 0 _ (tale 1 0 0) (tale 1 0 (EuclideanSpace.single 0 1)) isOpen_Ioi m1 one_pos (st0 1) (tale_motion one_ne_zero 0 isOpen_Ioi hJ) (tale_motion one_ne_zero _ isOpen_Ioi hJ)
    ⟨fun e he => rfl, fun e he => rfl, fun _ _ _ => rfl, fun j e _ => by rw [tale_speed, tale_speed]⟩ rfl R.1 R.2 (Fin.cons 1 0) rfl
  change (EuclideanSpace.single 0 1 : Space) = 0 at this
  have := congrArg (fun v : Space => v 0) this; simp at this

/-! ### the second reader's example -/
noncomputable def ph (t : ℝ) : ℝ := (t ^ 2 + 1) / 2
lemma ph_d (t : ℝ) : HasDerivAt ph t t := by
  have := (((hasDerivAt_id t).pow 2).add_const 1).div_const 2
  refine this.congr_deriv ?_; simp
lemma ph_c : ContDiff ℝ ∞ ph := by unfold ph; fun_prop
lemma ph_p (t : ℝ) : 0 < ph t := by unfold ph; positivity
/-- the same universe, clock's rate t, size sz ((t^2+1)/2) -/
noncomputable def slow : Story 1 := uni 1 (fun t => t) (fun t => sz (ph t)) (fun t => (∑ j, m0 j * m0 j) / sz (ph t) ^ 3) (fun t => (∑ j, m0 j) / sz (ph t) ^ 3) fun _ => 0

lemma da (t : ℝ) : HasDerivAt (fun t => sz (ph t)) (deriv sz (ph t) * t) t := (fine0.da (ph_p t)).comp t (ph_d t)
lemma fineS : Fine (Ioi 0) (fun t => t) fun t => sz (ph t) :=
  ⟨fun _ _ => contDiffAt_id, fun t _ => ContDiffAt.comp t (fine0.a2 _ (ph_p t)) (ph_c.contDiffAt.of_le (by simp)), fun _ h => h, fun t _ => fine0.a0 _ (ph_p t)⟩
lemma ra {t : ℝ} (ht : 0 < t) : rate (fun t => t) (fun t => sz (ph t)) t = rate (fun _ => 1) sz (ph t) := by
  unfold rate; rw [(da t).deriv]; have := (fine0.a0 _ (ph_p t)).ne'; field_simp
lemma exS : Expands w0 M0 m0 m0 (Ioi 0) (fun t => t) (fun t => sz (ph t)) (fun _ => 0) (fun t => (∑ j, m0 j * m0 j) / sz (ph t) ^ 3) (fun _ => 0) fun t => (∑ j, m0 j) / sz (ph t) ^ 3 := by
  refine ⟨fun _ _ => rfl, fun _ _ => rfl, fun _ _ => rfl, fun _ _ => rfl, fun t ht => ?_, fun t ht => ?_⟩
  · rw [ra ht]; exact ex0.first _ (ph_p t)
  · have e : rate (fun t => t) (fun t => sz (ph t)) =ᶠ[𝓝 t] fun t => rate (fun _ => 1) sz (ph t) := Filter.eventuallyEq_of_mem (isOpen_Ioi.mem_nhds ht) fun t ht => ra ht
    have d2 := (fine0.drate (ph_p t)).differentiableAt.hasDerivAt.comp t (ph_d t)
    have d3 : deriv (rate (fun t => t) fun t => sz (ph t)) t = deriv (rate (fun _ => 1) sz) (ph t) * t := by rw [e.deriv_eq]; exact d2.deriv
    have s := ex0.second _ (ph_p t)
    simp only [div_one] at s
    rw [d3, mul_div_cancel_right₀ _ (show t ≠ 0 from ne_of_gt (show (0:ℝ) < t from ht)), ← s]

lemma slow_motion : Motion w0 (LCC3.spread M0 m0 m0) (Ioi 0) 1 slow := by
  have hF := fineS
  have q : ∀ (x : ℝ) t, t ∈ Ioi (0 : ℝ) → ContDiffAt ℝ 1 (fun t => x / sz (ph t) ^ 3) t := fun x t ht =>
    contDiffAt_const.div (((hF.a2 t ht).of_le (by norm_num)).pow 3) (by have := hF.a0 t ht; positivity)
  have div0 : ∀ e : Event, LCC4.div (fun _ => (0 : Space)) e = 0 := fun e => Finset.sum_eq_zero fun i _ => dD_const _ (fun _ _ => rfl) e
  have v0 : ∀ (j : Fin 1) (i : Fin 3) e, D 0 (fun z => slow.F.v j z i) e = 0 := fun j i e => dD_const 0 (fun _ _ => rfl) e
  exact
  { told := LCC13.World.told _ _ _ _ _
    N := ⟨fun e _ => soft_time (φ := fun t => t) contDiffAt_id, fun e he => he⟩
    h := by
      refine ⟨fun e he => ?_, fun e he => ?_⟩
      · refine contDiffAt_pi.2 fun i => contDiffAt_pi.2 fun j => ?_
        by_cases h : i = j
        · have := (soft_time (e := e) (hF.a2 (e 0) he)).pow 2
          simpa [slow, uni, h] using this
        · simpa [slow, uni, h] using (contDiffAt_const : ContDiffAt ℝ _ (fun _ : Event => (0 : ℝ)) e)
      · change (Matrix.of fun i j : Fin 3 => if i = j then sz (ph (e 0)) ^ 2 else 0).PosDef
        rw [shape_diag]; exact Matrix.PosDef.diagonal fun _ => by have := hF.a0 _ he; positivity
    l := fun e _ => contDiffAt_const
    y := fun e _ => contDiffAt_const
    P := fun e _ => continuousAt_const
    even := ⟨fun e he => by rw [Nat.cast_one]; exact soft_time (q (∑ j, m0 j * m0 j) _ he), fun e _ => contDiffAt_const, fun e he => by rw [Nat.cast_one]; exact soft_time (q (∑ j, m0 j) _ he)⟩
    keep := ⟨fun e _ => contDiffAt_const, fun e _ => contDiffAt_const, fun e _ => contDiffAt_const⟩
    v := fun j => ⟨fun e _ => contDiffAt_const, fun i e _ => by rw [show (D 0 fun z => slow.F.v j z i) = fun _ => 0 from funext (v0 j i)]; exact contDiffAt_const⟩
    slow := fun j e he => by simp only [v0, mul_zero, Finset.sum_const_zero]; exact pow_pos (show (0 : ℝ) < e 0 from he) 2
    glued := ⟨glued_time 1 fun t => t, glued_time 1 fun t => fun i j => if i = j then sz (ph t) ^ 2 else 0, fun _ _ => rfl, fun _ _ => rfl, fun _ _ => rfl, glued_time 1 fun t => (∑ j, m0 j * m0 j) / sz (ph t) ^ 3, fun _ _ => rfl,
      glued_time 1 fun t => (∑ j, m0 j) / sz (ph t) ^ 3, fun _ _ => rfl, fun _ _ => rfl, fun _ _ => rfl, fun _ _ _ => rfl⟩
    thr := fun e _ => contDiffAt_const
    obeys := (LCC12.e7 1 w0 M0 m0 m0 (Ioi 0) (fun t => t) _ _ _ _ _ (fun _ => 0) rfl isOpen_Ioi hF continuousOn_const (fun t ht => (q _ t ht).continuousAt.continuousWithinAt) continuousOn_const
      (fun t ht => (q _ t ht).continuousAt.continuousWithinAt) (LCC12.held_zero _)).2 ⟨exS, fun e _ => div0 e⟩ }

/-- all of G2's hypotheses hold for this pair at t = 1, and the clock's rate does not change alike -/
theorem clock_rate_free : ∃ (S S' : Story 1) (C : ℝ), Motion w0 (LCC3.spread M0 m0 m0) (Ioi 0) 1 S ∧ Motion w0 (LCC3.spread M0 m0 m0) (Ioi 0) 1 S' ∧ Same 1 S S' ∧ Pace 1 1 S S' ∧
    Reach w0 (LCC3.spread M0 m0 m0) 1 1 S 1 1 0 C ∧ Shallow w0 (LCC3.spread M0 m0 m0) 1 1 S 1 1 0 ∧ ∀ e, e 0 = 1 → D 0 S.N e = 0 ∧ D 0 S'.N e = 1 := by
  have hJ : ∀ t ∈ Ioi (0 : ℝ), 0 < (1 : ℝ) * t + 0 := fun t ht => by simpa using ht
  have m1 : (1 : ℝ) ∈ Ioi (0 : ℝ) := by simp
  have R := tale_reach g3 0 isOpen_Ioi hJ m1
  have p1 : ph 1 = 1 := by norm_num [ph]
  have hh : ∀ e : Event, e 0 = 1 → slow.h e = (tale 1 0 0).h e := fun e he => by
    funext i j; change (if i = j then sz (ph (e 0)) ^ 2 else 0) = if i = j then sz (1 * e 0 + 0) ^ 2 else 0; rw [he, p1]; norm_num
  refine ⟨tale 1 0 0, slow, _, tale_motion one_ne_zero 0 isOpen_Ioi hJ, slow_motion, ⟨hh, fun e he => ?_, fun _ _ _ => rfl, fun j e _ => ?_⟩, ?_, R.1, R.2, fun e he => ⟨?_, ?_⟩⟩
  · rw [tale_bend one_ne_zero 0 (by rw [he]; norm_num)]
    have := bend_uni (k := 1) (N := fun t => t) (a := fun t => sz (ph t)) (nu := fun t => (∑ j, m0 j * m0 j) / sz (ph t) ^ 3) (mu := fun t => (∑ j, m0 j) / sz (ph t) ^ 3) (l := fun _ => 0) (e := e)
      (da _).differentiableAt (space_div 0 e) (by rw [he]; norm_num)
    unfold slow; rw [this, (da _).deriv, he, p1]; norm_num
  · rw [tale_speed]; funext i
    change D 0 (fun z => slow.F.v j z i) e / _ = 0
    rw [show D 0 (fun z => slow.F.v j z i) e = 0 from dD_const 0 (fun _ _ => rfl) e, zero_div]
  · refine setIntegral_congr_fun measurableSet_Icc fun x _ => ?_
    have a : slow.root (Fin.cons 1 x) = (tale 1 0 0).root (Fin.cons 1 x) := by unfold Story.root; rw [hh _ rfl]
    have b : slow.N (Fin.cons 1 x) = (tale 1 0 0).N (Fin.cons 1 x) := by change (1 : ℝ) = |1|; norm_num
    simp only [a, b]
  · exact dD_const 0 (fun _ _ => rfl) e
  · exact timeD (φ := fun t => t) (hasDerivAt_id (e 0))

theorem f6_of : ¬ F6 := by
  intro F
  obtain ⟨S, S', C, M, M', s, pc, R, Q, h⟩ := clock_rate_free
  have m1 : (1 : ℝ) ∈ Ioi (0 : ℝ) := by simp
  have se := (g7 1 w0 _ (Ioi 0) 1 1 1 1 0 C S S' isOpen_Ioi m1 one_pos (st0 1) M M' pc R Q).2 s
  have := F 1 w0 _ (Ioi 0) 1 1 1 1 0 C S S' isOpen_Ioi m1 one_pos (st0 1) M M' se pc R Q (Fin.cons 1 0) rfl
  rw [(h _ rfl).1, (h _ rfl).2] at this; exact one_ne_zero this
end LCC13.World

namespace LCC13
theorem f4_false : ¬ F4 := World.f4_of g3
theorem f5_false : ¬ F5 := World.f5_of g3
theorem f6_false : ¬ F6 := World.f6_of
end LCC13
