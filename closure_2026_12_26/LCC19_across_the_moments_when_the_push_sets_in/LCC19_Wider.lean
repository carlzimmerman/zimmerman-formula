import LCC19_Statement
import LCC13_False2
/-! F8 IS FALSE: the class is wider. A uniform universe whose slices are numbered by a function with two continuous slopes and not three, so that its clock's rate has one and not two. It crosses no moment at which a push sets in. This proof was found by the independent reader of the draft; only names were changed. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC19.Wider
open LCC1 LCC2 LCC3 LCC13 LCC13.World
open LCC9 (Glued cube door)
open LCC10 (Shape mix Real3)

/-- x |x| has one continuous slope and no second -/
lemma sq_d (x : ℝ) : HasDerivAt (fun x : ℝ => x * |x|) (2 * |x|) x := by
  rcases lt_trichotomy x 0 with h | h | h
  · have : HasDerivAt (fun x : ℝ => -(x ^ 2)) (-(2 * x)) x := by
      have q : HasDerivAt (fun x : ℝ => x ^ 2) (2 * x) x := by have := hasDerivAt_pow 2 x; simpa using this
      exact q.fun_neg
    rw [abs_of_neg h]
    refine (this.congr_of_eventuallyEq ?_).congr_deriv (by ring)
    filter_upwards [eventually_lt_nhds h] with y hy; rw [abs_of_neg hy]; ring
  · subst h
    rw [hasDerivAt_iff_tendsto_slope]
    have : Tendsto (fun y : ℝ => |y|) (𝓝[≠] 0) (𝓝 (2 * |0|)) := by simpa using (continuous_abs.tendsto (0 : ℝ)).mono_left nhdsWithin_le_nhds
    refine this.congr' ?_
    filter_upwards [self_mem_nhdsWithin] with y hy
    have : y ≠ 0 := hy
    simp [slope_def_field]; field_simp
  · have : HasDerivAt (fun x : ℝ => x ^ 2) (2 * x) x := by have := hasDerivAt_pow 2 x; simpa using this
    rw [abs_of_pos h]
    refine this.congr_of_eventuallyEq ?_
    filter_upwards [eventually_gt_nhds h] with y hy; rw [abs_of_pos hy]; ring
lemma cube_d (x : ℝ) : HasDerivAt (fun x : ℝ => |x| ^ 3) (3 * (x * |x|)) x := by
  have a : (fun x : ℝ => |x| ^ 3) = fun x => x * (x * |x|) := by funext y; rw [show |y| ^ 3 = |y| ^ 2 * |y| by ring, sq_abs]; ring
  rw [a]; exact ((hasDerivAt_id x).mul (sq_d x)).congr_deriv (by simp; ring)
noncomputable def nn (t : ℝ) : ℝ := 1 + (t - 1) * |t - 1| / 2
noncomputable def pp (t : ℝ) : ℝ := t + |t - 1| ^ 3 / 6
lemma sh (t : ℝ) : HasDerivAt (fun t : ℝ => t - 1) 1 t := (hasDerivAt_id t).sub_const 1
lemma nn_d (t : ℝ) : HasDerivAt nn |t - 1| t := by
  have := (((sq_d (t - 1)).comp t (sh t)).div_const 2).const_add 1
  refine this.congr_deriv ?_; ring
lemma pp_d (t : ℝ) : HasDerivAt pp (nn t) t := by
  have := (hasDerivAt_id t).add (((cube_d (t - 1)).comp t (sh t)).div_const 6)
  refine this.congr_deriv ?_; unfold nn; ring
lemma nn_c : ContDiff ℝ 1 nn := contDiff_one_iff_deriv.2 ⟨fun t => (nn_d t).differentiableAt, by rw [show deriv nn = fun t => |t - 1| from funext fun t => (nn_d t).deriv]; fun_prop⟩
lemma pp_c : ContDiff ℝ 2 pp := by
  rw [show (2 : WithTop ℕ∞) = 1 + 1 by norm_num, contDiff_succ_iff_deriv]
  exact ⟨fun t => (pp_d t).differentiableAt, by simp, by rw [show deriv pp = nn from funext fun t => (pp_d t).deriv]; exact nn_c⟩
lemma nn_p {t : ℝ} (h : 0 < t) : 0 < nn t := by
  unfold nn; rcases le_total 0 (t - 1) with a | a
  · rw [abs_of_nonneg a]; positivity
  · rw [abs_of_nonpos a]; nlinarith
lemma pp_p {t : ℝ} (h : 0 < t) : 0 < pp t := by unfold pp; positivity
/-- not two slopes -/
lemma nn_n : ¬ ContDiffAt ℝ 2 nn 1 := fun h => by
  have d : ContDiffAt ℝ 1 (deriv nn) 1 := by
    have q := ContDiffAt.fderiv_right (m := 1) h (by norm_num)
    have : deriv nn = fun t => fderiv ℝ nn t 1 := by funext t; exact (fderiv_apply_one_eq_deriv).symm
    rw [this]; exact q.clm_apply contDiffAt_const
  rw [show deriv nn = fun t => |t - 1| from funext fun t => (nn_d t).deriv] at d
  have e : DifferentiableAt ℝ (fun t : ℝ => |t - 1|) 1 := d.differentiableAt (by norm_num)
  have g : DifferentiableAt ℝ (fun t : ℝ => t + 1) 0 := by fun_prop
  have : DifferentiableAt ℝ (fun t : ℝ => |t|) 0 := by
    have := DifferentiableAt.comp (0 : ℝ) (f := fun t : ℝ => t + 1) (g := fun t : ℝ => |t - 1|) (by simpa using e) g
    simpa [Function.comp_def] using this
  exact not_differentiableAt_abs_zero this

noncomputable def odd : Story 1 := uni 1 nn (fun t => sz (pp t)) (fun t => (∑ j, m0 j * m0 j) / sz (pp t) ^ 3) (fun t => (∑ j, m0 j) / sz (pp t) ^ 3) fun _ => 0
lemma da' {t : ℝ} (h : 0 < t) : HasDerivAt (fun t => sz (pp t)) (deriv sz (pp t) * nn t) t := (fine0.da (pp_p h)).comp t (pp_d t)
lemma fineO : Fine (Ioi 0) nn fun t => sz (pp t) :=
  ⟨fun _ _ => nn_c.contDiffAt, fun t h => ContDiffAt.comp t (fine0.a2 _ (pp_p h)) pp_c.contDiffAt, fun _ h => nn_p h, fun t h => fine0.a0 _ (pp_p h)⟩
lemma ra' {t : ℝ} (ht : 0 < t) : rate nn (fun t => sz (pp t)) t = rate (fun _ => 1) sz (pp t) := by
  unfold rate; rw [(da' ht).deriv]; have := (fine0.a0 _ (pp_p ht)).ne'; have := (nn_p ht).ne'; field_simp
lemma exO : Expands w0 M0 m0 m0 (Ioi 0) nn (fun t => sz (pp t)) (fun _ => 0) (fun t => (∑ j, m0 j * m0 j) / sz (pp t) ^ 3) (fun _ => 0) fun t => (∑ j, m0 j) / sz (pp t) ^ 3 := by
  refine ⟨fun _ _ => rfl, fun _ _ => rfl, fun _ _ => rfl, fun _ _ => rfl, fun t ht => ?_, fun t ht => ?_⟩
  · rw [ra' ht]; exact ex0.first _ (pp_p ht)
  · have e : rate nn (fun t => sz (pp t)) =ᶠ[𝓝 t] fun t => rate (fun _ => 1) sz (pp t) := Filter.eventuallyEq_of_mem (isOpen_Ioi.mem_nhds ht) fun t ht => ra' ht
    have d2 := (fine0.drate (pp_p ht)).differentiableAt.hasDerivAt.comp t (pp_d t)
    have d3 : deriv (rate nn fun t => sz (pp t)) t = deriv (rate (fun _ => 1) sz) (pp t) * nn t := by rw [e.deriv_eq]; exact d2.deriv
    have s := ex0.second _ (pp_p ht)
    simp only [div_one] at s
    rw [d3, mul_div_cancel_right₀ _ (nn_p ht).ne', ← s]
lemma odd_motion : LCC19.Motion w0 (LCC3.spread M0 m0 m0) (Ioi 0) 1 odd := by
  have hF := fineO
  have q : ∀ (x : ℝ) t, t ∈ Ioi (0 : ℝ) → ContDiffAt ℝ 1 (fun t => x / sz (pp t) ^ 3) t := fun x t ht =>
    contDiffAt_const.div (((hF.a2 t ht).of_le (by norm_num)).pow 3) (by have := hF.a0 t ht; positivity)
  have div0 : ∀ e : Event, LCC4.div (fun _ => (0 : Space)) e = 0 := fun e => Finset.sum_eq_zero fun i _ => dD_const _ (fun _ _ => rfl) e
  have v0 : ∀ (j : Fin 1) (i : Fin 3) e, D 0 (fun z => odd.F.v j z i) e = 0 := fun j i e => dD_const 0 (fun _ _ => rfl) e
  exact
  { toFits := {
      told := LCC13.World.told _ _ _ _ _
      N := ⟨fun e _ => soft_time (φ := nn) (by exact_mod_cast nn_c.contDiffAt), fun e he => nn_p he⟩
      h := by
        refine ⟨fun e he => ?_, fun e he => ?_⟩
        · refine contDiffAt_pi.2 fun i => contDiffAt_pi.2 fun j => ?_
          by_cases h : i = j
          · have := (soft_time (e := e) (hF.a2 (e 0) he)).pow 2
            simpa [odd, uni, h] using this
          · simpa [odd, uni, h] using (contDiffAt_const : ContDiffAt ℝ _ (fun _ : Event => (0 : ℝ)) e)
        · change (Matrix.of fun i j : Fin 3 => if i = j then sz (pp (e 0)) ^ 2 else 0).PosDef
          rw [shape_diag]; exact Matrix.PosDef.diagonal fun _ => by have := hF.a0 _ he; positivity
      l := fun e _ => contDiffAt_const
      y := fun e _ => contDiffAt_const
      P := fun e _ => continuousAt_const
      even := ⟨fun e he => by rw [Nat.cast_one]; exact soft_time (q (∑ j, m0 j * m0 j) _ he), fun e _ => contDiffAt_const, fun e he => by rw [Nat.cast_one]; exact soft_time (q (∑ j, m0 j) _ he)⟩
      keep := ⟨fun e _ => contDiffAt_const, fun e _ => contDiffAt_const, fun e _ => contDiffAt_const⟩
      v := fun j => ⟨fun e _ => contDiffAt_const, fun i e _ => by rw [show (D 0 fun z => odd.F.v j z i) = fun _ => 0 from funext (v0 j i)]; exact contDiffAt_const⟩
      slow := fun j e he => by simp only [v0, mul_zero, Finset.sum_const_zero]; exact pow_pos (nn_p he) 2
      glued := ⟨glued_time 1 nn, glued_time 1 fun t => fun i j => if i = j then sz (pp t) ^ 2 else 0, fun _ _ => rfl, fun _ _ => rfl, fun _ _ => rfl, glued_time 1 fun t => (∑ j, m0 j * m0 j) / sz (pp t) ^ 3, fun _ _ => rfl,
        glued_time 1 fun t => (∑ j, m0 j) / sz (pp t) ^ 3, fun _ _ => rfl, fun _ _ => rfl, fun _ _ => rfl, fun _ _ _ => rfl⟩
      thr := fun e _ => contDiffAt_const }
    obeys := (LCC12.e7 1 w0 M0 m0 m0 (Ioi 0) nn _ _ _ _ _ (fun _ => 0) rfl isOpen_Ioi hF continuousOn_const (fun t ht => (q _ t ht).continuousAt.continuousWithinAt) continuousOn_const
      (fun t ht => (q _ t ht).continuousAt.continuousWithinAt) (LCC12.held_zero _)).2 ⟨exO, fun e _ => div0 e⟩ }
theorem f8 : ¬ LCC19.F8 := fun F => by
  have M := F 1 w0 (LCC3.spread M0 m0 m0) (Ioi 0) 1 odd isOpen_Ioi one_pos (st0 1) odd_motion
  have h : ContDiffAt ℝ 2 (fun e : Event => nn (e 0)) (Fin.cons 1 0) := M.N.1 (Fin.cons 1 0) (show (0 : ℝ) < 1 from one_pos)
  have g : ContDiffAt ℝ 2 (fun t : ℝ => (Fin.cons t 0 : Event)) 1 := contDiffAt_pi.2 fun c => by
    refine Fin.cases ?_ (fun i => ?_) c
    · exact contDiffAt_id
    · exact contDiffAt_const
  exact nn_n (ContDiffAt.comp (1 : ℝ) (f := fun t : ℝ => (Fin.cons t 0 : Event)) (g := fun e : Event => nn (e 0)) h g)
end LCC19.Wider
theorem LCC19.f8_false : ¬ LCC19.F8 := LCC19.Wider.f8
