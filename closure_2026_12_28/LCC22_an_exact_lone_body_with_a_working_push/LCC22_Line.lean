import LCC22_Out
/-! BY PARTS ALONG LINES that miss the centre: a flow that turns over at the centre and kinks on spheres still gives nothing with every change. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC22
open LCC1 LCC2 LCC3
open LCC4 (HasD)
open LCC21 (Null)

/-- on one line -/
lemma line_zero {g g' : ℝ → ℝ} {T : Set ℝ} (hT : T.Countable) (hc : Continuous g) (hd : ∀ s ∉ T, HasDerivAt g (g' s) s) {L : ℝ} (hL : ∀ s, L < |s| → g s = 0) (gi : Integrable g') : ∫ s, g' s = 0 := by
  have t := intervalIntegral_tendsto_integral gi tendsto_neg_atTop_atBot tendsto_id
  refine tendsto_nhds_unique t (tendsto_const_nhds.congr' ?_)
  filter_upwards [eventually_gt_atTop (max L 0)] with x hx
  have x0 := (le_max_right L 0).trans_lt hx; have xL := (le_max_left L 0).trans_lt hx
  rw [id, integral_eq_of_hasDerivAt_off_countable_of_le g g' (by linarith) hT hc.continuousOn (fun s hs => hd s hs.2) gi.intervalIntegrable,
    hL x (by rwa [abs_of_pos x0]), hL (-x) (by rwa [abs_neg, abs_of_pos x0]), sub_zero]

/-- the line through y in the direction c -/
def ray (c : Fin 4) (y : Fin 3 → ℝ) (s : ℝ) : Event := c.insertNth s y
lemma ray_c (c : Fin 4) (y : Fin 3 → ℝ) (s : ℝ) : ray c y s c = s := Fin.insertNth_apply_same _ _ _
lemma ray_y (c : Fin 4) (y : Fin 3 → ℝ) (s : ℝ) (k : Fin 3) : ray c y s (c.succAbove k) = y k := Fin.insertNth_apply_succAbove _ _ _ _
lemma ray_D (c : Fin 4) (y : Fin 3 → ℝ) (s : ℝ) : HasDerivAt (ray c y) (Pi.single c 1) s := by
  refine hasDerivAt_pi.2 ((Fin.forall_iff_succAbove c).2 ⟨?_, fun k => ?_⟩)
  · simp only [ray_c, Pi.single_eq_same]; exact hasDerivAt_id s
  · simp only [ray_y, Pi.single_eq_of_ne (Fin.succAbove_ne c k)]; exact hasDerivAt_const s (y k)
lemma ray_cont (c : Fin 4) (y : Fin 3 → ℝ) : Continuous (ray c y) := continuous_iff_continuousAt.2 fun s => (ray_D c y s).continuousAt
lemma ray_far (c : Fin 4) {y : Fin 3 → ℝ} (hy : y 1 ≠ 0) (s : ℝ) : 0 < far (ray c y s) := by
  have k : c.succAbove 1 ≠ 0 := by revert c; decide
  have := far_ge (ray c y s) k
  rw [ray_y] at this; exact (abs_pos.2 hy).trans_le this
lemma ray_along {c : Fin 4} {y : Fin 3 → ℝ} {s : ℝ} {F : Event → ℝ} {v : ℝ} (h : HasD c F v (ray c y s)) : HasDerivAt (fun s => F (ray c y s)) v s := by
  have := h.d.hasFDerivAt.comp_hasDerivAt s (ray_D c y s)
  rw [← h.v]; exact this
lemma ray_sq (j : Fin 3) (y : Fin 3 → ℝ) (s : ℝ) : far (ray j.succ y s) ^ 2 = s ^ 2 + (y 1 ^ 2 + y 2 ^ 2) := by
  rw [far_sq]
  fin_cases j
  · show s ^ 2 + y 1 ^ 2 + y 2 ^ 2 = _; ring
  · show y 1 ^ 2 + s ^ 2 + y 2 ^ 2 = _; ring
  · show y 1 ^ 2 + y 2 ^ 2 + s ^ 2 = _; ring
lemma ray_thin {T : Set ℝ} (hT : T.Countable) (j : Fin 3) (y : Fin 3 → ℝ) : {s : ℝ | far (ray j.succ y s) ∈ T}.Countable := by
  refine (hT.biUnion fun v _ => ((finite_singleton (-√(v ^ 2 - (y 1 ^ 2 + y 2 ^ 2)))).insert √(v ^ 2 - (y 1 ^ 2 + y 2 ^ 2))).countable).mono fun s hs => ?_
  refine mem_biUnion hs ?_
  have := ray_sq j y s
  rw [this, add_sub_cancel_right, Real.sqrt_sq_eq_abs]
  rcases abs_choice s with h | h <;> rw [h] <;> simp

theorem null_line (c : Fin 4) {h h' φ : Event → ℝ} (hφ : ContDiff ℝ 1 φ) (cs : HasCompactSupport φ) (gi : Integrable fun e => h' e * φ e + h e * D c φ e)
    (hl : ∀ y : Fin 3 → ℝ, y 1 ≠ 0 → Continuous (fun s : ℝ => h (ray c y s)) ∧ ∃ T : Set ℝ, T.Countable ∧ ∀ s ∉ T, HasDerivAt (fun s : ℝ => h (ray c y s)) (h' (ray c y s)) s) :
    Null fun e => h' e * φ e + h e * D c φ e := by
  refine ⟨gi, ?_⟩
  have mp := (volume_preserving_piFinSuccAbove (fun _ : Fin 4 => ℝ) c).symm
  have me := (MeasurableEquiv.piFinSuccAbove (fun _ : Fin 4 => ℝ) c).symm.measurableEmbedding
  have i2 : Integrable (fun q : ℝ × (Fin 3 → ℝ) => h' (ray c q.2 q.1) * φ (ray c q.2 q.1) + h (ray c q.2 q.1) * D c φ (ray c q.2 q.1)) (volume.prod volume) := (mp.integrable_comp_emb me).2 gi
  have e1 : ∫ e, (h' e * φ e + h e * D c φ e) = ∫ q : ℝ × (Fin 3 → ℝ), (h' (ray c q.2 q.1) * φ (ray c q.2 q.1) + h (ray c q.2 q.1) * D c φ (ray c q.2 q.1)) ∂(volume.prod volume) :=
    (mp.integral_comp me fun e => h' e * φ e + h e * D c φ e).symm
  rw [e1, integral_prod_symm _ i2]
  refine integral_eq_zero_of_ae ?_
  have y1 : ∀ᵐ y : Fin 3 → ℝ, y 1 ≠ 0 := by
    rw [ae_iff]; simp only [not_not]; exact Measure.pi_hyperplane (fun _ : Fin 3 => (volume : Measure ℝ)) 1 0
  obtain ⟨L, hL⟩ := cs.isCompact.exists_bound_of_continuousOn (f := fun e : Event => e c) (continuous_apply c).continuousOn
  filter_upwards [y1, i2.prod_left_ae] with y hy iy
  obtain ⟨hc, T, hT, hd⟩ := hl y hy
  refine line_zero hT (g := fun s => h (ray c y s) * φ (ray c y s)) (hc.mul (hφ.continuous.comp (ray_cont c y))) (fun s hs => ?_) (L := L) (fun s hs => ?_) iy
  · exact (hd s hs).mul (ray_along ⟨(hφ.differentiable (by simp)) _, rfl⟩)
  · have : φ (ray c y s) = 0 := image_eq_zero_of_notMem_tsupport fun q => by
      have := hL _ q; rw [ray_c, Real.norm_eq_abs] at this; linarith
    rw [this, mul_zero]

/-- the flow G(r) x_k / r along the axis j, by parts against φ -/
noncomputable def dirs (G : ℝ → ℝ) (j k : Fin 3) (φ : Event → ℝ) (e : Event) : ℝ :=
  ((if j = k then G (far e) / far e else 0) + (deriv G (far e) - G (far e) / far e) * out e j * out e k) * φ e + G (far e) * out e k * D j.succ φ e
theorem null_dir {G : ℝ → ℝ} (cG : Continuous G) {T : Set ℝ} (hT : T.Countable) (dG : ∀ r, 0 < r → r ∉ T → DifferentiableAt ℝ G r) (bG : ∀ A : ℝ, ∃ C : ℝ, ∀ r, 0 < r → r ≤ A → r ∉ T → r * |deriv G r| ≤ C)
    {φ : Event → ℝ} (hφ : ContDiff ℝ 1 φ) (cs : HasCompactSupport φ) (j k : Fin 3) : Null (dirs G j k φ) := by
  have cD : Continuous (D j.succ φ) := (hφ.continuous_fderiv (by simp)).clm_apply continuous_const
  have mf := far_c.measurable
  refine null_line j.succ (h := fun e => G (far e) * out e k) hφ cs ?_ fun y hy => ⟨?_, _, ray_thin hT j y, fun s hs => ?_⟩
  · obtain ⟨A, A0, hA⟩ := compact_room cs.isCompact
    obtain ⟨C1, h1⟩ := (isCompact_Icc (a := (0 : ℝ)) (b := A)).exists_bound_of_continuousOn cG.continuousOn
    obtain ⟨C2, h2⟩ := bG A
    obtain ⟨C3, h3⟩ := cs.exists_bound_of_continuous hφ.continuous
    obtain ⟨C4, h4⟩ := cs.isCompact.exists_bound_of_continuousOn cD.continuousOn
    have m : Measurable fun e : Event => ((if j = k then G (far e) / far e else 0) + (deriv G (far e) - G (far e) / far e) * out e j * out e k) * φ e + G (far e) * out e k * D j.succ φ e := by
      have a := cG.measurable.comp mf; have b := (measurable_deriv G).comp mf
      have g : Measurable fun e : Event => G (far e) / far e := a.div mf
      have i : Measurable fun e : Event => if j = k then G (far e) / far e else 0 := by split_ifs; exacts [g, measurable_const]
      exact ((i.add (((b.sub g).mul (out_meas j)).mul (out_meas k))).mul hφ.continuous.measurable).add ((a.mul (out_meas k)).mul cD.measurable)
    refine tame m.aestronglyMeasurable cs.isCompact (C := (2 * |C1| + |C2|) * |C3| + |C1| * |C4|) (fun e he => ?_) ?_
    · have a := image_eq_zero_of_notMem_tsupport he
      have b : D j.succ φ e = 0 := image_eq_zero_of_notMem_tsupport fun z => he (tsupport_fderiv_apply_subset ℝ _ z)
      rw [a, b]; ring
    · filter_upwards [far_pos_ae, thin hT] with e h0 ht he
      have fA := (hA e he).2
      have a1 : |G (far e)| ≤ |C1| := (h1 _ ⟨h0.le, fA⟩).trans (le_abs_self _)
      have a2 : |deriv G (far e)| ≤ |C2| * (far e)⁻¹ := by
        rw [← div_eq_mul_inv, le_div_iff₀ h0, mul_comm]; exact (h2 _ h0 fA ht).trans (le_abs_self _)
      have a3 : |φ e| ≤ |C3| := (h3 e).trans (le_abs_self _)
      have a4 : |D j.succ φ e| ≤ |C4| := (h4 e he).trans (le_abs_self _)
      have oj := out_le e j; have ok := out_le e k
      have i0 : 0 < (far e)⁻¹ := inv_pos.2 h0
      have g : |G (far e) / far e| ≤ |C1| * (far e)⁻¹ := by rw [abs_div, abs_of_pos h0, div_eq_mul_inv]; gcongr
      have g' : |if j = k then G (far e) / far e else 0| ≤ |C1| * (far e)⁻¹ := by split_ifs; exacts [g, by simpa using by positivity]
      have p1 : |(deriv G (far e) - G (far e) / far e) * out e j * out e k| ≤ (|C2| + |C1|) * (far e)⁻¹ := by
        rw [abs_mul, abs_mul]
        have := (abs_sub (deriv G (far e)) (G (far e) / far e)).trans (add_le_add a2 g)
        calc |deriv G (far e) - G (far e) / far e| * |out e j| * |out e k| ≤ (|C2| * (far e)⁻¹ + |C1| * (far e)⁻¹) * 1 * 1 := by gcongr
          _ = _ := by ring
      have p2 : |G (far e) * out e k * D j.succ φ e| ≤ |C1| * 1 * |C4| := by rw [abs_mul, abs_mul]; gcongr
      calc _ ≤ (|C1| * (far e)⁻¹ + (|C2| + |C1|) * (far e)⁻¹) * |C3| + |C1| * 1 * |C4| := by
            refine (abs_add_le _ _).trans (add_le_add ?_ p2)
            rw [abs_mul]; exact mul_le_mul ((abs_add_le _ _).trans (add_le_add g' p1)) a3 (abs_nonneg _) (by positivity)
        _ ≤ _ := by nlinarith [mul_nonneg (add_nonneg (mul_nonneg zero_le_two (abs_nonneg C1)) (abs_nonneg C2)) (abs_nonneg C3), mul_nonneg (mul_nonneg (abs_nonneg C1) (abs_nonneg C4)) i0.le]
  · exact (cG.comp (far_c.comp (ray_cont _ y))).mul (continuous_iff_continuousAt.2 fun s => (((EuclideanSpace.proj k).continuous.continuousAt.comp (out_ca (ray_far _ hy s))).comp (ray_cont _ y).continuousAt : ContinuousAt (fun s => out (ray j.succ y s) k) s))
  · have h0 := ray_far j.succ hy s
    have d := mul_D (rad_D h0 (dG _ h0 hs).hasDerivAt j.succ) (out_D h0 j.succ k)
    refine (ray_along d).congr_deriv ?_
    have : (if j.succ = k.succ then (1 : ℝ) else 0) = if j = k then 1 else 0 := by simp only [Fin.succ_inj]
    rw [this, tips]
    split_ifs <;> field_simp <;> ring
/-- in the direction of time -/
theorem null_time {H : ℝ → ℝ} (cH : Continuous H) {φ : Event → ℝ} (hφ : ContDiff ℝ 1 φ) (cs : HasCompactSupport φ) (k : Fin 3) : Null fun e => H (far e) * out e k * D 0 φ e := by
  have cD : Continuous (D 0 φ) := (hφ.continuous_fderiv (by simp)).clm_apply continuous_const
  have R : ∀ (y : Fin 3 → ℝ) (s : ℝ), far (ray 0 y s) = far (ray 0 y 0) ∧ out (ray 0 y s) k = out (ray 0 y 0) k := fun y s => by
    have : place (ray 0 y s) = place (ray 0 y 0) := by ext i; rfl
    have a : far (ray 0 y s) = far (ray 0 y 0) := congrArg norm this
    exact ⟨a, by unfold out; rw [this, a]⟩
  have n := null_line 0 (h := fun e => H (far e) * out e k) (h' := fun _ => 0) hφ cs ?_ fun y _ => ⟨?_, ∅, countable_empty, fun s _ => ?_⟩
  · exact n.of fun e => by ring
  · obtain ⟨A, A0, hA⟩ := compact_room cs.isCompact
    obtain ⟨C1, h1⟩ := (isCompact_Icc (a := (0 : ℝ)) (b := A)).exists_bound_of_continuousOn cH.continuousOn
    obtain ⟨C4, h4⟩ := cs.isCompact.exists_bound_of_continuousOn cD.continuousOn
    have m : Measurable fun e : Event => 0 * φ e + H (far e) * out e k * D 0 φ e := (measurable_const.mul hφ.continuous.measurable).add (((cH.measurable.comp far_c.measurable).mul (out_meas k)).mul cD.measurable)
    refine tame m.aestronglyMeasurable cs.isCompact (C := |C1| * |C4|) (fun e he => ?_) ?_
    · have b : D 0 φ e = 0 := image_eq_zero_of_notMem_tsupport fun z => he (tsupport_fderiv_apply_subset ℝ _ z)
      rw [b]; ring
    · filter_upwards [far_pos_ae] with e h0 he
      have a1 : |H (far e)| ≤ |C1| := (h1 _ ⟨h0.le, (hA e he).2⟩).trans (le_abs_self _)
      have a4 : |D 0 φ e| ≤ |C4| := (h4 e he).trans (le_abs_self _)
      have ok := out_le e k
      have i0 : 0 < (far e)⁻¹ := inv_pos.2 h0
      have p2 : |H (far e) * out e k * D 0 φ e| ≤ |C1| * 1 * |C4| := by rw [abs_mul, abs_mul]; gcongr
      rw [zero_mul, zero_add]
      nlinarith [mul_nonneg (mul_nonneg (abs_nonneg C1) (abs_nonneg C4)) i0.le]
  · simp only [(R y _).1, (R y _).2]; exact continuous_const
  · simp only [(R y _).1, (R y _).2]; exact hasDerivAt_const _ _
end LCC22
