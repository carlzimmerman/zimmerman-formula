import LCC19_ShutY0
import LCC19_Wider
/-! G2 IS FALSE: the class of the second set is wider. A uniform universe whose slices are numbered so that its clock's rate has a corner in time, at the moment 1. It passes that moment, but it is no motion there in the sense of the first set, which asks for one slope of the clock's rate in time. No push has to do with it. After LCC19_Wider, with the numbering less smooth by one slope. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC19.Shut.Corner
open LCC1 LCC2 LCC3 LCC13 LCC13.World
open LCC9 (Glued)
open LCC10 (Real3)
open LCC19.Wider (sq_d sh)

/-- the clock's rate, with a corner at 1; and the universe's own time -/
noncomputable def nn (t : ℝ) : ℝ := 1 + |t - 1|
noncomputable def pp (t : ℝ) : ℝ := 1 + t + (t - 1) * |t - 1| / 2
lemma pp_d (t : ℝ) : HasDerivAt pp (nn t) t := by
  have := ((hasDerivAt_id t).const_add 1).add (((sq_d (t - 1)).comp t (sh t)).div_const 2)
  refine this.congr_deriv ?_; unfold nn; ring
lemma nn_ca : Continuous nn := by unfold nn; fun_prop
lemma nn_p (t : ℝ) : 0 < nn t := by unfold nn; positivity
lemma pp_p {t : ℝ} (h : 0 < t) : 0 < pp t := by
  unfold pp; rcases le_total 0 (t - 1) with a | a
  · rw [abs_of_nonneg a]; positivity
  · rw [abs_of_nonpos a]; nlinarith
lemma ab_c {t : ℝ} (h : t ≠ 1) : ContDiffAt ℝ ∞ (fun t : ℝ => |t - 1|) t := (contDiffAt_id.sub contDiffAt_const).abs (sub_ne_zero.2 h)
lemma nn_c {t : ℝ} (h : t ≠ 1) : ContDiffAt ℝ ∞ nn t := contDiffAt_const.add (ab_c h)
lemma pp_c {t : ℝ} (h : t ≠ 1) : ContDiffAt ℝ ∞ pp t := (contDiffAt_const.add contDiffAt_id).add (((contDiffAt_id.sub contDiffAt_const).mul (ab_c h)).div_const 2)
lemma two_le : (2 : WithTop ℕ∞) ≤ ∞ := by
  have : ((2 : ℕ∞) : WithTop ℕ∞) ≤ ((⊤ : ℕ∞) : WithTop ℕ∞) := WithTop.coe_le_coe.2 le_top
  exact this
lemma pp_ca : Continuous pp := by unfold pp; fun_prop

abbrev off : Set ℝ := Ioi 0 \ {1}
lemma o_off : IsOpen off := isOpen_Ioi.sdiff isClosed_singleton
noncomputable def bent : Story 1 := uni 1 nn (fun t => sz (pp t)) (fun t => (∑ j, m0 j * m0 j) / sz (pp t) ^ 3) (fun t => (∑ j, m0 j) / sz (pp t) ^ 3) fun _ => 0
lemma da' {t : ℝ} (h : 0 < t) : HasDerivAt (fun t => sz (pp t)) (deriv sz (pp t) * nn t) t := (fine0.da (pp_p h)).comp t (pp_d t)
lemma fineO : LCC3.Fine off nn fun t => sz (pp t) :=
  ⟨fun _ h => (nn_c h.2).of_le (by exact_mod_cast le_top), fun t h => ContDiffAt.comp t (fine0.a2 _ (pp_p h.1)) ((pp_c h.2).of_le two_le), fun t _ => nn_p t, fun t h => fine0.a0 _ (pp_p h.1)⟩
lemma ra' {t : ℝ} (ht : 0 < t) : rate nn (fun t => sz (pp t)) t = rate (fun _ => 1) sz (pp t) := by
  unfold rate; rw [(da' ht).deriv]; have := (fine0.a0 _ (pp_p ht)).ne'; have := (nn_p t).ne'; field_simp
lemma exO : Expands w0 M0 m0 m0 off nn (fun t => sz (pp t)) (fun _ => 0) (fun t => (∑ j, m0 j * m0 j) / sz (pp t) ^ 3) (fun _ => 0) fun t => (∑ j, m0 j) / sz (pp t) ^ 3 := by
  refine ⟨fun _ _ => rfl, fun _ _ => rfl, fun _ _ => rfl, fun _ _ => rfl, fun t ht => ?_, fun t ht => ?_⟩
  · rw [ra' ht.1]; exact ex0.first _ (pp_p ht.1)
  · have e : rate nn (fun t => sz (pp t)) =ᶠ[𝓝 t] fun t => rate (fun _ => 1) sz (pp t) := Filter.eventuallyEq_of_mem (isOpen_Ioi.mem_nhds ht.1) fun t ht => ra' ht
    have d2 := (fine0.drate (pp_p ht.1)).differentiableAt.hasDerivAt.comp t (pp_d t)
    have d3 : deriv (rate nn fun t => sz (pp t)) t = deriv (rate (fun _ => 1) sz) (pp t) * nn t := by rw [e.deriv_eq]; exact d2.deriv
    have s := ex0.second _ (pp_p ht.1)
    simp only [div_one] at s
    rw [d3, mul_div_cancel_right₀ _ (nn_p t).ne', ← s]
lemma v0 (j : Fin 1) (i : Fin 3) (e : Event) : D 0 (fun z => bent.F.v j z i) e = 0 := dD_const 0 (fun _ _ => rfl) e
lemma sz_ca {t : ℝ} (h : 0 < t) : ContinuousAt (fun t => sz (pp t)) t := (da' h).continuousAt
lemma real_b {e : Event} (he : 0 < e 0) : Real3 (bent.h e) := by
  change (Matrix.of fun i j : Fin 3 => if i = j then sz (pp (e 0)) ^ 2 else 0).PosDef
  rw [shape_diag]; exact Matrix.PosDef.diagonal fun _ => by have := fine0.a0 _ (pp_p he); positivity
lemma q_ca (x : ℝ) {t : ℝ} (h : 0 < t) : ContinuousAt (fun t => x / sz (pp t) ^ 3) t := continuousAt_const.div ((sz_ca h).pow 3) (by have := fine0.a0 _ (pp_p h); positivity)
/-- a motion at all times but 1 -/
lemma motion_off : LCC19.Motion w0 (LCC3.spread M0 m0 m0) off 1 bent := by
  have hF := fineO
  have q : ∀ (x : ℝ) t, t ∈ off → ContDiffAt ℝ 1 (fun t => x / sz (pp t) ^ 3) t := fun x t ht =>
    contDiffAt_const.div (((hF.a2 t ht).of_le (by norm_num)).pow 3) (by have := hF.a0 t ht; positivity)
  have div0 : ∀ e : Event, LCC4.div (fun _ => (0 : Space)) e = 0 := fun e => Finset.sum_eq_zero fun i _ => dD_const _ (fun _ _ => rfl) e
  exact
  { toFits := {
      told := LCC13.World.told _ _ _ _ _
      N := ⟨fun e he => soft_time (φ := nn) ((nn_c he.2).of_le (by exact_mod_cast le_top)), fun e _ => nn_p (e 0)⟩
      h := by
        refine ⟨fun e he => ?_, fun e he => real_b he.1⟩
        refine contDiffAt_pi.2 fun i => contDiffAt_pi.2 fun j => ?_
        by_cases h : i = j
        · have := (soft_time (e := e) (hF.a2 (e 0) he)).pow 2
          simpa [bent, uni, h] using this
        · simpa [bent, uni, h] using (contDiffAt_const : ContDiffAt ℝ _ (fun _ : Event => (0 : ℝ)) e)
      l := fun e _ => contDiffAt_const
      y := fun e _ => contDiffAt_const
      P := fun e _ => continuousAt_const
      even := ⟨fun e he => by rw [Nat.cast_one]; exact soft_time (q (∑ j, m0 j * m0 j) _ he), fun e _ => contDiffAt_const, fun e he => by rw [Nat.cast_one]; exact soft_time (q (∑ j, m0 j) _ he)⟩
      keep := ⟨fun e _ => contDiffAt_const, fun e _ => contDiffAt_const, fun e _ => contDiffAt_const⟩
      v := fun j => ⟨fun e _ => contDiffAt_const, fun i e _ => by rw [show (D 0 fun z => bent.F.v j z i) = fun _ => 0 from funext (v0 j i)]; exact contDiffAt_const⟩
      slow := fun j e he => by simp only [v0, mul_zero, Finset.sum_const_zero]; exact pow_pos (nn_p _) 2
      glued := ⟨glued_time 1 nn, glued_time 1 fun t => fun i j => if i = j then sz (pp t) ^ 2 else 0, fun _ _ => rfl, fun _ _ => rfl, fun _ _ => rfl, glued_time 1 fun t => (∑ j, m0 j * m0 j) / sz (pp t) ^ 3, fun _ _ => rfl,
        glued_time 1 fun t => (∑ j, m0 j) / sz (pp t) ^ 3, fun _ _ => rfl, fun _ _ => rfl, fun _ _ => rfl, fun _ _ _ => rfl⟩
      thr := fun e _ => contDiffAt_const }
    obeys := (LCC12.e7 1 w0 M0 m0 m0 off nn _ _ _ _ _ (fun _ => 0) rfl o_off hF continuousOn_const (fun t ht => (q _ t ht).continuousAt.continuousWithinAt) continuousOn_const
      (fun t ht => (q _ t ht).continuousAt.continuousWithinAt) (LCC12.held_zero _)).2 ⟨exO, fun e _ => div0 e⟩ }
/-- how the shape changes, and k_ij, at all times after the start -/
lemma rate_b {e : Event} (he : 0 < e 0) (i j : Fin 3) : D 0 (fun z => bent.h z i j) e = if i = j then 2 * sz (pp (e 0)) * (deriv sz (pp (e 0)) * nn (e 0)) else 0 := by
  by_cases h : i = j
  · subst h
    have : (fun z : Event => bent.h z i i) = fun z => sz (pp (z 0)) ^ 2 := funext fun z => by simp [bent, uni]
    rw [this, ite_eq_left rfl]
    have d := (da' he).pow 2
    rw [timeD (φ := fun t => sz (pp t) ^ 2) d]; norm_num
  · have : (fun z : Event => bent.h z i j) = fun _ => 0 := funext fun z => by simp [bent, uni, h]
    rw [this, ite_eq_right h]; exact dD_const 0 (fun _ _ => rfl) e
/-- k_ij, a function of time -/
noncomputable def kk (i j : Fin 3) (t : ℝ) : ℝ := if i = j then sz (pp t) * deriv sz (pp t) else 0
lemma bend_b {e : Event} (he : 0 < e 0) (i j : Fin 3) : bent.bend e i j = kk i j (e 0) := by
  have := bend_uni (k := 1) (N := nn) (a := fun t => sz (pp t)) (nu := fun t => (∑ j, m0 j * m0 j) / sz (pp t) ^ 3) (mu := fun t => (∑ j, m0 j) / sz (pp t) ^ 3) (l := fun _ => 0) (e := e)
    (da' he).differentiableAt (space_div 0 e) (nn_p _).ne'
  unfold bent; rw [this, (da' he).deriv]; unfold kk
  have n := (nn_p (e 0)).ne'
  by_cases h : i = j
  · simp only [h, ite_true]; field_simp
  · simp [h]
lemma dsz_ca {t : ℝ} (h : 0 < t) : ContinuousAt (fun t => deriv sz (pp t)) t := by
  have : ContinuousAt (deriv sz) (pp t) := by
    have c := ((fine0.a2 _ (pp_p h)).fderiv_right (m := 1) (by norm_num)).clm_apply (contDiffAt_const (c := (1 : ℝ)))
    have e : deriv sz = fun t => fderiv ℝ sz t 1 := funext fun t => (fderiv_apply_one_eq_deriv).symm
    rw [e]; exact c.continuousAt
  exact ContinuousAt.comp (f := pp) (g := deriv sz) this pp_ca.continuousAt
lemma kk_ca (i j : Fin 3) {t : ℝ} (h : 0 < t) : ContinuousAt (kk i j) t := by
  by_cases q : i = j
  · have : kk i j = fun t => sz (pp t) * deriv sz (pp t) := funext fun t => ite_eq_left q
    rw [this]; exact (sz_ca h).mul (dsz_ca h)
  · have : kk i j = fun _ => 0 := funext fun t => ite_eq_right q
    rw [this]; exact continuousAt_const
/-- IT PASSES the moment 1 -/
theorem bent_passes : Passes w0 (LCC3.spread M0 m0 m0) (Ioi 0) {1} 1 bent := by
  have nil : ∀ (J Z : Set ℝ), Closes J Z fun _ => 0 := fun _ _ _ _ => ⟨0, tendsto_const_nhds⟩
  have t0 : Continuous fun z : Event => z 0 := continuous_apply (0 : Fin 4)
  have he0 : ∀ (c : Fin 3) (i j : Fin 3), D c.succ (fun z => bent.h z i j) = fun _ => 0 := fun c i j => funext fun e => timeline (fun t => if i = j then sz (pp t) ^ 2 else 0) c e
  have at0 : ∀ {f : ℝ → ℝ} {e : Event}, ContinuousAt f (e 0) → ContinuousAt (fun z : Event => f (z 0)) e := fun h => ContinuousAt.comp (f := fun z : Event => z 0) h t0.continuousAt
  have nb : ∀ {e : Event}, 0 < e 0 → ∀ᶠ z : Event in 𝓝 e, 0 < z 0 := fun h => t0.continuousAt.eventually (lt_mem_nhds h)
  have same : ∀ i j {e : Event}, 0 < e 0 → (fun z => bent.bend z i j) =ᶠ[𝓝 e] fun z => kk i j (z 0) := fun i j e h => (nb h).mono fun z hz => bend_b hz i j
  exact
  { between := motion_off
    N := fun e _ => ⟨at0 (f := nn) nn_ca.continuousAt, nn_p _⟩
    slope := fun c => by rw [show D c.succ bent.N = fun _ => 0 from funext fun e => timeline nn c e]; exact nil _ _
    h := fun e he => by
      refine ⟨continuousAt_pi.2 fun i => continuousAt_pi.2 fun j => ?_, real_b he.1⟩
      by_cases h : i = j
      · have : ContinuousAt (fun z : Event => sz (pp (z 0)) ^ 2) e := (at0 (sz_ca he.1)).pow 2
        simpa [bent, uni, h] using this
      · simpa [bent, uni, h] using (continuousAt_const : ContinuousAt (fun _ : Event => (0 : ℝ)) e)
    bent := fun i j c => ⟨by rw [he0]; exact nil _ _, fun d => by rw [he0, show D c.succ (fun _ : Event => (0 : ℝ)) = fun _ => 0 from funext fun e => dD_const _ (fun _ _ => rfl) e]; exact nil _ _⟩
    rate := fun z hz => by
      have c : ContinuousAt (fun t => |2 * sz (pp t) * (deriv sz (pp t) * nn t)|) z := ((continuousAt_const.mul (sz_ca hz.1)).mul ((dsz_ca hz.1).mul nn_ca.continuousAt)).abs
      refine ⟨|2 * sz (pp z) * (deriv sz (pp z) * nn z)| + 1, ?_⟩
      filter_upwards [nhdsWithin_le_nhds (c.eventually_lt continuousAt_const (lt_add_one _)), nhdsWithin_le_nhds (isOpen_Ioi.mem_nhds hz.1)] with s b s0 e he i j
      rw [rate_b (by rw [he]; exact s0), he]
      split_ifs
      · exact b.le
      · rw [abs_zero]; positivity
    push := fun e _ => ⟨continuousAt_const, continuousAt_const⟩
    even := fun e he => ⟨at0 (q_ca _ he.1), continuousAt_const, at0 (q_ca _ he.1)⟩
    v := fun j e _ => contDiffAt_const
    slow := fun j e _ => by simp only [v0, mul_zero, Finset.sum_const_zero]; exact pow_pos (nn_p _) 2
    bend := fun i j => ⟨fun e he => ⟨kk i j (e 0), ((at0 (kk_ca i j he.1)).tendsto.mono_left nhdsWithin_le_nhds).congr' (nhdsWithin_le_nhds ((same i j he.1).symm))⟩, fun c e he => ⟨0, by
      refine tendsto_const_nhds.congr' (nhdsWithin_le_nhds ?_)
      filter_upwards [nb he.1] with u hu
      have : D c.succ (fun z => bent.bend z i j) u = D c.succ (fun z : Event => kk i j (z 0)) u := by unfold D; rw [(same i j hu).fderiv_eq]
      rw [this]; exact (timeline (kk i j) c u).symm⟩⟩ }
/-- the corner -/
lemma no_slope : ¬ DifferentiableAt ℝ nn 1 := fun h => by
  have e : DifferentiableAt ℝ (fun t : ℝ => |t - 1|) 1 := by
    have := h.sub_const 1
    refine this.congr_of_eventuallyEq (.of_forall fun t => ?_)
    show |t - 1| = nn t - 1; unfold nn; ring
  have g : DifferentiableAt ℝ (fun t : ℝ => t + 1) 0 := by fun_prop
  have : DifferentiableAt ℝ (fun t : ℝ => |t|) 0 := by
    have := DifferentiableAt.comp (0 : ℝ) (f := fun t : ℝ => t + 1) (g := fun t : ℝ => |t - 1|) (by simpa using e) g
    simpa [Function.comp_def] using this
  exact not_differentiableAt_abs_zero this
theorem _root_.LCC19.g2_false : ¬ LCC19.G2 := fun F => by
  have ap : Apart (Ioi 0) {(1 : ℝ)} := fun s _ => by
    by_cases h : s = 1
    · subst h; exact self_mem_nhdsWithin
    · exact nhdsWithin_le_nhds (isOpen_compl_singleton.mem_nhds h)
  have M := F 1 w0 (LCC3.spread M0 m0 m0) (Ioi 0) {1} 1 bent isOpen_Ioi ap one_pos (st0 1) bent_passes
  have h : ContDiffAt ℝ 1 (fun e : Event => nn (e 0)) (Fin.cons 1 0) := M.N.1 (Fin.cons 1 0) (show (0 : ℝ) < 1 from one_pos)
  have g : ContDiffAt ℝ 1 (fun t : ℝ => (Fin.cons t 0 : Event)) 1 := contDiffAt_pi.2 fun c => by
    refine Fin.cases ?_ (fun i => ?_) c
    · exact contDiffAt_id
    · exact contDiffAt_const
  exact no_slope ((ContDiffAt.comp (1 : ℝ) (f := fun t : ℝ => (Fin.cons t 0 : Event)) (g := fun e : Event => nn (e 0)) h g).differentiableAt (by norm_num))
end LCC19.Shut.Corner
