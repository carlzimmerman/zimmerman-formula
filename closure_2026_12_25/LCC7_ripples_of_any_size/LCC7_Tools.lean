import LCC7_Statement
import LCC1_Tools
/-! Slopes of functions of t and z, integrals over a ring, and a bent function against an oppositely ordered one. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC7

section slopes
variable {J : Set ℝ} {f : ℝ → ℝ → ℝ} {t z : ℝ} {n m : WithTop ℕ∞}

lemma strip_open (hJ : IsOpen J) : IsOpen (J ×ˢ (univ : Set ℝ)) := hJ.prod isOpen_univ

lemma at_pt {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] {g : ℝ → ℝ → E} (hJ : IsOpen J) (h : ContDiffOn ℝ n (Function.uncurry g) (J ×ˢ univ)) (ht : t ∈ J) (z : ℝ) :
    ContDiffAt ℝ n (Function.uncurry g) (t, z) := h.contDiffAt ((strip_open hJ).mem_nhds ⟨ht, mem_univ z⟩)

lemma cont_at {E : Type*} [TopologicalSpace E] {g : ℝ → ℝ → E} (hJ : IsOpen J) (h : ContinuousOn (Function.uncurry g) (J ×ˢ univ)) (ht : t ∈ J) (z : ℝ) :
    ContinuousAt (Function.uncurry g) (t, z) := h.continuousAt ((strip_open hJ).mem_nhds ⟨ht, mem_univ z⟩)

lemma cont_z {E : Type*} [TopologicalSpace E] {g : ℝ → ℝ → E} (h : ContinuousOn (Function.uncurry g) (J ×ˢ univ)) (ht : t ∈ J) : Continuous (g t) :=
  h.comp_continuous (f := fun z => (t, z)) (by fun_prop) fun z => ⟨ht, mem_univ z⟩

lemma has_dt (h : DifferentiableAt ℝ (Function.uncurry f) (t, z)) : HasDerivAt (fun r => f r z) (fderiv ℝ (Function.uncurry f) (t, z) (1, 0)) t := by
  have : HasDerivAt (fun r : ℝ => (r, z)) ((1 : ℝ), (0 : ℝ)) t := (hasDerivAt_id t).prodMk (hasDerivAt_const t z)
  exact h.hasFDerivAt.comp_hasDerivAt t this

lemma has_dz (h : DifferentiableAt ℝ (Function.uncurry f) (t, z)) : HasDerivAt (f t) (fderiv ℝ (Function.uncurry f) (t, z) (0, 1)) z := by
  have : HasDerivAt (fun r : ℝ => (t, r)) ((0 : ℝ), (1 : ℝ)) z := (hasDerivAt_const z t).prodMk (hasDerivAt_id z)
  exact h.hasFDerivAt.comp_hasDerivAt z this

lemma dt_eq (h : DifferentiableAt ℝ (Function.uncurry f) (t, z)) : dt f t z = fderiv ℝ (Function.uncurry f) (t, z) (1, 0) := (has_dt h).deriv
lemma dz_eq (h : DifferentiableAt ℝ (Function.uncurry f) (t, z)) : dz f t z = fderiv ℝ (Function.uncurry f) (t, z) (0, 1) := (has_dz h).deriv

lemma has_dt' (h : DifferentiableAt ℝ (Function.uncurry f) (t, z)) : HasDerivAt (fun r => f r z) (dt f t z) t := by rw [dt_eq h]; exact has_dt h
lemma has_dz' (h : DifferentiableAt ℝ (Function.uncurry f) (t, z)) : HasDerivAt (f t) (dz f t z) z := by rw [dz_eq h]; exact has_dz h

lemma dt_cd (hJ : IsOpen J) (h : ContDiffOn ℝ n (Function.uncurry f) (J ×ˢ univ)) (hm : m + 1 ≤ n) : ContDiffOn ℝ m (Function.uncurry (dt f)) (J ×ˢ univ) := by
  have n1 : n ≠ 0 := by rintro rfl; simp at hm
  refine ((h.fderiv_of_isOpen (strip_open hJ) hm).clm_apply (contDiffOn_const (c := ((1 : ℝ), (0 : ℝ))))).congr fun p hp => ?_
  exact dt_eq ((at_pt hJ h hp.1 p.2).differentiableAt n1)

lemma dz_cd (hJ : IsOpen J) (h : ContDiffOn ℝ n (Function.uncurry f) (J ×ˢ univ)) (hm : m + 1 ≤ n) : ContDiffOn ℝ m (Function.uncurry (dz f)) (J ×ˢ univ) := by
  have n1 : n ≠ 0 := by rintro rfl; simp at hm
  refine ((h.fderiv_of_isOpen (strip_open hJ) hm).clm_apply (contDiffOn_const (c := ((0 : ℝ), (1 : ℝ))))).congr fun p hp => ?_
  exact dz_eq ((at_pt hJ h hp.1 p.2).differentiableAt n1)

/-- the order of the two slopes does not matter -/
lemma swap (hJ : IsOpen J) (h : ContDiffOn ℝ 2 (Function.uncurry f) (J ×ˢ univ)) (ht : t ∈ J) (z : ℝ) : dt (dz f) t z = dz (dt f) t z := by
  have s : IsSymmSndFDerivAt ℝ (Function.uncurry f) (t, z) := (at_pt hJ h ht z).isSymmSndFDerivAt (by simp)
  have d1 : ∀ᶠ p in 𝓝 (t, z), DifferentiableAt ℝ (Function.uncurry f) p := by
    filter_upwards [(strip_open hJ).mem_nhds ⟨ht, mem_univ z⟩] with p hp
    exact (at_pt hJ h hp.1 p.2).differentiableAt (by simp)
  have d2 : DifferentiableAt ℝ (fderiv ℝ (Function.uncurry f)) (t, z) := ((at_pt hJ h ht z).fderiv_right (m := 1) (by norm_num)).differentiableAt (by simp)
  have e1 : Function.uncurry (dz f) =ᶠ[𝓝 (t, z)] fun p => fderiv ℝ (Function.uncurry f) p (0, 1) := d1.mono fun p hp => dz_eq hp
  have e2 : Function.uncurry (dt f) =ᶠ[𝓝 (t, z)] fun p => fderiv ℝ (Function.uncurry f) p (1, 0) := d1.mono fun p hp => dt_eq hp
  have a1 : HasFDerivAt (fun p => fderiv ℝ (Function.uncurry f) p (0, 1)) ((fderiv ℝ (fderiv ℝ (Function.uncurry f)) (t, z)).flip (0, 1)) (t, z) := by
    simpa using d2.hasFDerivAt.clm_apply (hasFDerivAt_const ((0 : ℝ), (1 : ℝ)) (t, z))
  have a2 : HasFDerivAt (fun p => fderiv ℝ (Function.uncurry f) p (1, 0)) ((fderiv ℝ (fderiv ℝ (Function.uncurry f)) (t, z)).flip (1, 0)) (t, z) := by
    simpa using d2.hasFDerivAt.clm_apply (hasFDerivAt_const ((1 : ℝ), (0 : ℝ)) (t, z))
  have b1 := a1.congr_of_eventuallyEq e1
  have b2 := a2.congr_of_eventuallyEq e2
  rw [dt_eq b1.differentiableAt, dz_eq b2.differentiableAt, b1.fderiv, b2.fderiv]
  exact s (1, 0) (0, 1)
end slopes

section ring
variable {J : Set ℝ}

lemma iadd {f g : ℝ → ℝ} {a b : ℝ} (hf : Continuous f) (hg : Continuous g) : ∫ z in a..b, (f z + g z) = (∫ z in a..b, f z) + ∫ z in a..b, g z :=
  intervalIntegral.integral_add (hf.intervalIntegrable _ _) (hg.intervalIntegrable _ _)
lemma isub {f g : ℝ → ℝ} {a b : ℝ} (hf : Continuous f) (hg : Continuous g) : ∫ z in a..b, (f z - g z) = (∫ z in a..b, f z) - ∫ z in a..b, g z :=
  intervalIntegral.integral_sub (hf.intervalIntegrable _ _) (hg.intervalIntegrable _ _)
/-- a period may start anywhere -/
lemma turned {g : ℝ → ℝ} {L : ℝ} (p : Function.Periodic g L) (h : ℝ) : ∫ z in (0 : ℝ)..L, g (z + h) = ∫ z in (0 : ℝ)..L, g z := by
  rw [intervalIntegral.integral_comp_add_right g h, zero_add, add_comm L h, ← p.intervalIntegral_add_eq 0 h, zero_add]

/-- a bound near one time, over a stretch of places -/
lemma bound_near {g : ℝ → ℝ → ℝ} (hJ : IsOpen J) (h : ContinuousOn (Function.uncurry g) (J ×ˢ univ)) {t0 : ℝ} (h0 : t0 ∈ J) (a b : ℝ) :
    ∃ r > 0, Metric.closedBall t0 r ⊆ J ∧ ∃ M, ∀ t ∈ Metric.closedBall t0 r, ∀ z ∈ uIcc a b, |g t z| ≤ M := by
  obtain ⟨r, r0, hr⟩ := Metric.nhds_basis_closedBall.mem_iff.1 (hJ.mem_nhds h0)
  obtain ⟨M, hM⟩ := ((isCompact_closedBall t0 r).prod (isCompact_uIcc (a := a) (b := b))).exists_bound_of_continuousOn (h.mono (prod_mono hr (subset_univ _)))
  exact ⟨r, r0, hr, M, fun t ht z hz => hM (t, z) ⟨ht, hz⟩⟩

lemma ring_deriv {g g' : ℝ → ℝ → ℝ} (hJ : IsOpen J) (cg : ContinuousOn (Function.uncurry g) (J ×ˢ univ)) (cg' : ContinuousOn (Function.uncurry g') (J ×ˢ univ))
    (d : ∀ t ∈ J, ∀ z, HasDerivAt (fun r => g r z) (g' t z) t) {t0 : ℝ} (h0 : t0 ∈ J) (a b : ℝ) :
    HasDerivAt (fun t => ∫ z in a..b, g t z) (∫ z in a..b, g' t0 z) t0 := by
  obtain ⟨r, r0, hr, M, hM⟩ := bound_near hJ cg' h0 a b
  refine (intervalIntegral.hasDerivAt_integral_of_dominated_loc_of_deriv_le (s := Metric.closedBall t0 r) (bound := fun _ => M) (Metric.closedBall_mem_nhds t0 r0) ?_ ?_ ?_ ?_ ?_ ?_).2
  · filter_upwards [hJ.mem_nhds h0] with t ht using (cont_z cg ht).aestronglyMeasurable
  · exact (cont_z cg h0).intervalIntegrable _ _
  · exact (cont_z cg' h0).aestronglyMeasurable
  · exact ae_of_all _ fun z hz t ht => by simpa using hM t ht z (uIoc_subset_uIcc hz)
  · exact intervalIntegrable_const
  · exact ae_of_all _ fun z _ t ht => d t (hr ht) z

lemma ring_cont {g : ℝ → ℝ → ℝ} (hJ : IsOpen J) (cg : ContinuousOn (Function.uncurry g) (J ×ˢ univ)) {t0 : ℝ} (h0 : t0 ∈ J) (a b : ℝ) :
    ContinuousAt (fun t => ∫ z in a..b, g t z) t0 := by
  obtain ⟨r, r0, hr, M, hM⟩ := bound_near hJ cg h0 a b
  refine intervalIntegral.continuousAt_of_dominated_interval (bound := fun _ => M) ?_ ?_ intervalIntegrable_const ?_
  · filter_upwards [hJ.mem_nhds h0] with t ht using (cont_z cg ht).aestronglyMeasurable
  · filter_upwards [Metric.closedBall_mem_nhds t0 r0] with t ht
    exact ae_of_all _ fun z hz => by simpa using hM t ht z (uIoc_subset_uIcc hz)
  · exact ae_of_all _ fun z _ => (cont_at hJ cg h0 z).comp (f := fun t => (t, z)) (by fun_prop)

/-- the rate of the sum of a times the slope of y; the slope of y need have no rate of its own -/
lemma rate_of_pair {a y : ℝ → ℝ → ℝ} (hJ : IsOpen J) (ha : ContDiffOn ℝ 1 (Function.uncurry a) (J ×ˢ univ)) (hy : ContDiffOn ℝ 1 (Function.uncurry y) (J ×ˢ univ))
    {t0 : ℝ} (h0 : t0 ∈ J) (L : ℝ) :
    HasDerivAt (fun t => ∫ z in (0 : ℝ)..L, a t z * dz y t z)
      ((∫ z in (0 : ℝ)..L, dt a t0 z * dz y t0 z) + (a t0 L * dt y t0 L - a t0 0 * dt y t0 0 - ∫ z in (0 : ℝ)..L, dz a t0 z * dt y t0 z)) t0 := by
  have da : ∀ t ∈ J, ∀ z, DifferentiableAt ℝ (Function.uncurry a) (t, z) := fun t ht z => (at_pt hJ ha ht z).differentiableAt (by simp)
  have dy : ∀ t ∈ J, ∀ z, DifferentiableAt ℝ (Function.uncurry y) (t, z) := fun t ht z => (at_pt hJ hy ht z).differentiableAt (by simp)
  have cat := (dt_cd hJ ha (m := 0) (by simp)).continuousOn
  have caz := (dz_cd hJ ha (m := 0) (by simp)).continuousOn
  have cyt := (dt_cd hJ hy (m := 0) (by simp)).continuousOn
  have cyz := (dz_cd hJ hy (m := 0) (by simp)).continuousOn
  -- the part in which a stays as it is
  have p2 : HasDerivAt (fun t => ∫ z in (0 : ℝ)..L, a t0 z * dz y t z) (a t0 L * dt y t0 L - a t0 0 * dt y t0 0 - ∫ z in (0 : ℝ)..L, dz a t0 z * dt y t0 z) t0 := by
    have e : (fun t => ∫ z in (0 : ℝ)..L, a t0 z * dz y t z) =ᶠ[𝓝 t0] fun t => a t0 L * y t L - a t0 0 * y t 0 - ∫ z in (0 : ℝ)..L, dz a t0 z * y t z := by
      filter_upwards [hJ.mem_nhds h0] with t ht
      exact intervalIntegral.integral_mul_deriv_eq_deriv_mul (fun z _ => has_dz' (da t0 h0 z)) (fun z _ => has_dz' (dy t ht z))
        ((cont_z caz h0).intervalIntegrable _ _) ((cont_z cyz ht).intervalIntegrable _ _)
    refine HasDerivAt.congr_of_eventuallyEq ?_ e
    refine (((has_dt' (dy t0 h0 L)).const_mul _).sub ((has_dt' (dy t0 h0 0)).const_mul _)).sub ?_
    have cz : ContinuousOn (fun p : ℝ × ℝ => dz a t0 p.2) (J ×ˢ univ) := ((cont_z caz h0).comp continuous_snd).continuousOn
    exact ring_deriv (g := fun t z => dz a t0 z * y t z) (g' := fun t z => dz a t0 z * dt y t z) hJ (cz.mul hy.continuousOn) (cz.mul cyt)
      (fun t ht z => (has_dt' (dy t ht z)).const_mul _) h0 0 L
  -- the part that comes from the change of a
  have p1 : HasDerivAt (fun t => ∫ z in (0 : ℝ)..L, (a t z - a t0 z) * dz y t z) (∫ z in (0 : ℝ)..L, dt a t0 z * dz y t0 z) t0 := by
    rw [hasDerivAt_iff_tendsto_slope]
    obtain ⟨r, r0, hr, M, hM⟩ := bound_near hJ cat h0 0 L
    obtain ⟨r', r0', hr', M', hM'⟩ := bound_near hJ cyz h0 0 L
    have nb : ∀ᶠ t in 𝓝[≠] t0, t ∈ Metric.closedBall t0 r ∧ t ∈ Metric.closedBall t0 r' :=
      nhdsWithin_le_nhds (inter_mem (Metric.closedBall_mem_nhds t0 r0) (Metric.closedBall_mem_nhds t0 r0'))
    have e : ∀ᶠ t in 𝓝[≠] t0, ∫ z in (0 : ℝ)..L, (t - t0)⁻¹ * (a t z - a t0 z) * dz y t z = slope (fun t => ∫ z in (0 : ℝ)..L, (a t z - a t0 z) * dz y t z) t0 t := by
      refine Eventually.of_forall fun t => ?_
      simp only [slope, vsub_eq_sub, smul_eq_mul, sub_self, zero_mul, intervalIntegral.integral_zero, sub_zero, ← intervalIntegral.integral_const_mul, mul_assoc]
    refine Tendsto.congr' e ?_
    refine intervalIntegral.tendsto_integral_filter_of_dominated_convergence (fun _ => M * M') ?_ ?_ intervalIntegrable_const ?_
    · filter_upwards [nb] with t ht
      exact (((continuous_const.mul ((cont_z ha.continuousOn (hr ht.1)).sub (cont_z ha.continuousOn h0)))).mul (cont_z cyz (hr ht.1))).aestronglyMeasurable
    · filter_upwards [nb, self_mem_nhdsWithin] with t ht hne
      refine ae_of_all _ fun z hz => ?_
      have hz := uIoc_subset_uIcc hz
      have mv : |a t z - a t0 z| ≤ M * |t - t0| := by
        have := (convex_closedBall t0 r).norm_image_sub_le_of_norm_hasDerivWithin_le (f := fun u => a u z) (f' := fun u => dt a u z)
          (fun u hu => (has_dt' (da u (hr hu) z)).hasDerivWithinAt) (fun u hu => hM u hu z hz) (Metric.mem_closedBall_self r0.le) ht.1
        simpa using this
      have m0 : 0 ≤ M := (abs_nonneg _).trans (hM t0 (Metric.mem_closedBall_self r0.le) z hz)
      have nz : 0 < |t - t0| := abs_pos.2 (sub_ne_zero.2 hne)
      rw [Real.norm_eq_abs, abs_mul, abs_mul, abs_inv]
      refine mul_le_mul ?_ (hM' t ht.2 z hz) (abs_nonneg _) m0
      rw [inv_mul_le_iff₀ nz]; linarith
    · refine ae_of_all _ fun z _ => Tendsto.mul ?_ ?_
      · exact (hasDerivAt_iff_tendsto_slope.1 (has_dt' (da t0 h0 z))).congr fun t => by simp [slope]
      · exact ((cont_at hJ cyz h0 z).comp (f := fun t => (t, z)) (by fun_prop : ContinuousAt (fun t : ℝ => (t, z)) t0)).tendsto.mono_left nhdsWithin_le_nhds
  refine (p1.add p2).congr_of_eventuallyEq ?_
  filter_upwards [hJ.mem_nhds h0] with t ht
  have c1 := cont_z ha.continuousOn ht
  have c2 := cont_z ha.continuousOn h0
  have c3 := cont_z cyz ht
  simp only [Pi.add_apply]
  rw [← iadd (f := fun z => (a t z - a t0 z) * dz y t z) (g := fun z => a t0 z * dz y t z) ((c1.sub c2).mul c3) (c2.mul c3)]
  exact intervalIntegral.integral_congr fun z _ => by ring

/-- a function bent against one that is ordered the other way round: the sum over a period is not negative. Only the first has to have slopes -/
lemma bent_nonneg {N s : ℝ → ℝ} {L : ℝ} (hN : ContDiff ℝ 2 N) (hs : Continuous s) (pN : Function.Periodic N L) (ps : Function.Periodic s L) (hL : 0 < L)
    (o : ∀ z z', (N z - N z') * (s z - s z') ≤ 0) : 0 ≤ ∫ z in (0 : ℝ)..L, deriv (deriv N) z * s z := by
  have dN : Differentiable ℝ N := hN.differentiable (by simp)
  have h1 : ContDiff ℝ 1 (deriv N) := ((contDiff_succ_iff_deriv (n := 1)).1 (hN.of_le one_add_one_eq_two.le)).2.2
  have dN' : Differentiable ℝ (deriv N) := h1.differentiable (by simp)
  have cN'' : Continuous (deriv (deriv N)) := h1.continuous_deriv (by simp)
  let D : ℝ → ℝ := fun h => ∫ z in (0 : ℝ)..L, (N (z + h) + N (z - h)) * s z
  have d1 : ∀ h, HasDerivAt D (∫ z in (0 : ℝ)..L, (deriv N (z + h) - deriv N (z - h)) * s z) h := fun h => by
    refine ring_deriv (g := fun h z => (N (z + h) + N (z - h)) * s z) (g' := fun h z => (deriv N (z + h) - deriv N (z - h)) * s z) isOpen_univ ?_ ?_ (fun t _ z => ?_) (mem_univ h) 0 L
    · have := hN.continuous; exact Continuous.continuousOn (by unfold Function.uncurry; fun_prop)
    · have := h1.continuous; exact Continuous.continuousOn (by unfold Function.uncurry; fun_prop)
    · have a := (dN (z + t)).hasDerivAt.comp_const_add z t
      have b := (dN (z - t)).hasDerivAt.comp_const_sub z t
      simpa [sub_eq_add_neg] using (a.add b).mul_const (s z)
  have d2 : HasDerivAt (fun h => ∫ z in (0 : ℝ)..L, (deriv N (z + h) - deriv N (z - h)) * s z) (∫ z in (0 : ℝ)..L, (deriv (deriv N) (z + 0) + deriv (deriv N) (z - 0)) * s z) 0 := by
    refine ring_deriv (g := fun h z => (deriv N (z + h) - deriv N (z - h)) * s z) (g' := fun h z => (deriv (deriv N) (z + h) + deriv (deriv N) (z - h)) * s z) isOpen_univ ?_ ?_ (fun t _ z => ?_) (mem_univ 0) 0 L
    · have := h1.continuous; exact Continuous.continuousOn (by unfold Function.uncurry; fun_prop)
    · exact Continuous.continuousOn (by unfold Function.uncurry; fun_prop)
    · have a := (dN' (z + t)).hasDerivAt.comp_const_add z t
      have b := (dN' (z - t)).hasDerivAt.comp_const_sub z t
      simpa [sub_neg_eq_add] using (a.sub b).mul_const (s z)
  have eD : deriv D = fun h => ∫ z in (0 : ℝ)..L, (deriv N (z + h) - deriv N (z - h)) * s z := funext fun h => (d1 h).deriv
  -- D is least at 0
  have least : ∀ h, D 0 ≤ D h := fun h => by
    have c : ∀ u, Continuous fun z => N (z + u) := fun u => hN.continuous.comp (by fun_prop)
    have cs : Continuous fun z => s (z + h) := hs.comp (by fun_prop)
    have cm : Continuous fun z => N (z - h) := hN.continuous.comp (by fun_prop)
    have sh1 : ∫ z in (0 : ℝ)..L, N (z - h) * s z = ∫ z in (0 : ℝ)..L, N z * s (z + h) := by
      have per : Function.Periodic (fun z => N (z - h) * s z) L := fun z => by
        show N (z + L - h) * s (z + L) = _
        rw [ps z, show z + L - h = z - h + L by ring, pN]
      rw [← turned per h]; simp
    have sh2 : ∫ z in (0 : ℝ)..L, N (z + h) * s (z + h) = ∫ z in (0 : ℝ)..L, N z * s z :=
      turned (g := fun z => N z * s z) (fun z => by show N (z + L) * s (z + L) = _; rw [ps z, pN z]) h
    have key : D h - D 0 = ∫ z in (0 : ℝ)..L, -((N (z + h) - N z) * (s (z + h) - s z)) := by
      have e1 : D h = (∫ z in (0 : ℝ)..L, N (z + h) * s z) + ∫ z in (0 : ℝ)..L, N z * s (z + h) := by
        rw [← sh1, ← iadd (f := fun z => N (z + h) * s z) (g := fun z => N (z - h) * s z) ((c h).mul hs) (cm.mul hs)]
        exact intervalIntegral.integral_congr fun z _ => by ring
      have e2 : D 0 = (∫ z in (0 : ℝ)..L, N z * s z) + ∫ z in (0 : ℝ)..L, N (z + h) * s (z + h) := by
        rw [sh2, ← iadd (f := fun z => N z * s z) (g := fun z => N z * s z) (hN.continuous.mul hs) (hN.continuous.mul hs)]
        exact intervalIntegral.integral_congr fun z _ => by simp only [add_zero, sub_zero]; ring
      rw [e1, e2, ← iadd (f := fun z => N (z + h) * s z) (g := fun z => N z * s (z + h)) ((c h).mul hs) (hN.continuous.mul cs),
        ← iadd (f := fun z => N z * s z) (g := fun z => N (z + h) * s (z + h)) (hN.continuous.mul hs) ((c h).mul cs),
        ← isub (f := fun z => N (z + h) * s z + N z * s (z + h)) (g := fun z => N z * s z + N (z + h) * s (z + h)) (((c h).mul hs).add (hN.continuous.mul cs)) ((hN.continuous.mul hs).add ((c h).mul cs))]
      exact intervalIntegral.integral_congr fun z _ => by ring
    have : 0 ≤ D h - D 0 := by
      rw [key]; exact intervalIntegral.integral_nonneg hL.le fun z _ => by linarith [o (z + h) z]
    linarith
  by_contra neg
  have neg := not_le.1 neg
  have v2 : deriv (deriv D) 0 < 0 := by
    rw [eD, d2.deriv]
    have : ∫ z in (0 : ℝ)..L, (deriv (deriv N) (z + 0) + deriv (deriv N) (z - 0)) * s z = 2 * ∫ z in (0 : ℝ)..L, deriv (deriv N) z * s z := by
      rw [← intervalIntegral.integral_const_mul]; exact intervalIntegral.integral_congr fun z _ => by simp only [add_zero, sub_zero]; ring
    rw [this]; linarith
  have v1 : deriv D 0 = 0 := by rw [eD]; simp
  have mx := isLocalMax_of_deriv_deriv_neg v2 v1 (d1 0).continuousAt
  have flat : D =ᶠ[𝓝 0] fun _ => D 0 := mx.mono fun h hh => le_antisymm hh (least h)
  have f1 : deriv D =ᶠ[𝓝 0] fun _ => 0 := by simpa using flat.deriv
  have : deriv (deriv D) 0 = 0 := by rw [f1.deriv_eq]; simp
  linarith

/-- Cauchy and Schwarz on a stretch -/
lemma sq_int_le {g : ℝ → ℝ} (hg : Continuous g) {L : ℝ} (hL : 0 < L) : (∫ z in (0 : ℝ)..L, g z) ^ 2 ≤ L * ∫ z in (0 : ℝ)..L, g z ^ 2 := by
  set A := ∫ z in (0 : ℝ)..L, g z with hA
  have : 0 ≤ ∫ z in (0 : ℝ)..L, (L * g z - A) ^ 2 := intervalIntegral.integral_nonneg hL.le fun z _ => sq_nonneg _
  have e : ∫ z in (0 : ℝ)..L, (L * g z - A) ^ 2 = L ^ 2 * (∫ z in (0 : ℝ)..L, g z ^ 2) - L * A ^ 2 := by
    have : ∀ z, (L * g z - A) ^ 2 = (L ^ 2 * g z ^ 2 - 2 * L * A * g z) + A ^ 2 := fun z => by ring
    simp only [this]
    rw [iadd (f := fun z => L ^ 2 * g z ^ 2 - 2 * L * A * g z) (g := fun _ => A ^ 2) ((continuous_const.mul (hg.pow 2)).sub (continuous_const.mul hg)) continuous_const,
      isub (f := fun z => L ^ 2 * g z ^ 2) (g := fun z => 2 * L * A * g z) (continuous_const.mul (hg.pow 2)) (continuous_const.mul hg),
      intervalIntegral.integral_const_mul, intervalIntegral.integral_const_mul, ← hA, intervalIntegral.integral_const]
    simp only [sub_zero, smul_eq_mul]; ring
  rw [e] at this
  have : 0 ≤ L * (L * (∫ z in (0 : ℝ)..L, g z ^ 2) - A ^ 2) := by linarith
  linarith [nonneg_of_mul_nonneg_right this hL]
end ring

/-- what rises at least as its own square over C, from a value h > 0, does so for less than C/h -/
lemma ends_soon {I I' : ℝ → ℝ} {C t0 t1 : ℝ} (hC : 0 < C) (ht : t0 ≤ t1) (d : ∀ t ∈ Icc t0 t1, HasDerivAt I (I' t) t) (g : ∀ t ∈ Icc t0 t1, I t ^ 2 / C ≤ I' t) :
    (0 < I t0 → t1 - t0 < C / I t0) ∧ (I t1 < 0 → t1 - t0 < C / -I t1) := by
  have mono : MonotoneOn I (Icc t0 t1) := by
    refine monotoneOn_of_deriv_nonneg (convex_Icc _ _) (fun t h => (d t h).continuousAt.continuousWithinAt) (fun t h => (d t (interior_subset h)).differentiableAt.differentiableWithinAt) fun t h => ?_
    rw [(d t (interior_subset h)).deriv]; exact (by positivity : 0 ≤ I t ^ 2 / C).trans (g t (interior_subset h))
  have key : (∀ t ∈ Icc t0 t1, I t ≠ 0) → t1 / C - t0 / C ≤ (I t0)⁻¹ - (I t1)⁻¹ := fun nz => by
    have m : MonotoneOn (fun t => -(I t)⁻¹ - t / C) (Icc t0 t1) := by
      have dd : ∀ t ∈ Icc t0 t1, HasDerivAt (fun t => -(I t)⁻¹ - t / C) (I' t / I t ^ 2 - 1 / C) t := fun t h => by
        have : HasDerivAt (fun t => -(I t)⁻¹ - t / C) (-(-I' t / I t ^ 2) - 1 / C) t := ((d t h).inv (nz t h)).neg.sub ((hasDerivAt_id t).div_const C)
        exact this.congr_deriv (by ring)
      refine monotoneOn_of_deriv_nonneg (convex_Icc _ _) (fun t h => (dd t h).continuousAt.continuousWithinAt) (fun t h => (dd t (interior_subset h)).differentiableAt.differentiableWithinAt) fun t h => ?_
      have hh := interior_subset h
      rw [(dd t hh).deriv, sub_nonneg, le_div_iff₀ (pow_pos (abs_pos.2 (nz t hh)) 2 |>.trans_eq (sq_abs _))]
      calc 1 / C * I t ^ 2 = I t ^ 2 / C := by ring
        _ ≤ _ := g t hh
    have := m (left_mem_Icc.2 ht) (right_mem_Icc.2 ht) ht
    simp only at this; linarith
  have fin : ∀ u, 0 < u → t1 / C - t0 / C < u⁻¹ → t1 - t0 < C / u := fun u hu h => by
    rw [lt_div_iff₀ hu]
    have : (t1 - t0) / C < u⁻¹ := by rw [sub_div]; exact h
    rw [div_lt_iff₀ hC] at this
    calc (t1 - t0) * u < u⁻¹ * C * u := mul_lt_mul_of_pos_right this hu
      _ = C := by field_simp
  constructor
  · intro h0
    have pos : ∀ t ∈ Icc t0 t1, 0 < I t := fun t h => h0.trans_le (mono (left_mem_Icc.2 ht) h h.1)
    have := key fun t h => (pos t h).ne'
    exact fin _ h0 (by have := inv_pos.2 (pos t1 (right_mem_Icc.2 ht)); linarith)
  · intro h1
    have neg : ∀ t ∈ Icc t0 t1, I t < 0 := fun t h => (mono h (right_mem_Icc.2 ht) h.2).trans_lt h1
    have := key fun t h => (neg t h).ne
    refine fin _ (neg_pos.2 h1) ?_
    have := inv_lt_zero.2 (neg t0 (left_mem_Icc.2 ht))
    rw [inv_neg]; linarith

end LCC7
