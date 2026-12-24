import LCC4_R2
/-! Heights that obey the law of growth exist, for every start, and are smooth. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC4
open LCC1 LCC2 LCC3

/-- a solution of x' = f x is as smooth as f lets it be -/
lemma boot {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] {f : E → E} {x : ℝ → E} {I : Set ℝ} (hI : IsOpen I) (d : ∀ t ∈ I, HasDerivAt x (f (x t)) t) (hf : ∀ t ∈ I, ContDiffAt ℝ ∞ f (x t)) :
    ∀ t ∈ I, ContDiffAt ℝ ∞ x t := by
  have s : ∀ n : ℕ, ContDiffOn ℝ n x I := fun n => by
    induction n with
    | zero => exact contDiffOn_zero.2 fun t ht => (d t ht).continuousAt.continuousWithinAt
    | succ n ih =>
      rw [show ((n + 1 : ℕ) : WithTop ℕ∞) = (n : WithTop ℕ∞) + 1 by push_cast; rfl, contDiffOn_succ_iff_deriv_of_isOpen hI]
      refine ⟨fun t ht => (d t ht).differentiableAt.differentiableWithinAt, by simp, ?_⟩
      have c : ContDiffOn ℝ n (fun t => f (x t)) I := fun t ht => (((hf t ht).of_le (by exact_mod_cast le_top)).comp t ((ih t ht).contDiffAt (hI.mem_nhds ht))).contDiffWithinAt
      exact c.congr fun t ht => (d t ht).deriv
  intro t ht
  exact contDiffAt_infty.2 fun n => (s n t ht).contDiffAt (hI.mem_nhds ht)

section
variable {k : ℕ} {T : Set ℝ} {q : Space} {a : ℝ → ℝ}

/-- what drives every kind: s is the time, u the heights, p their slopes -/
noncomputable def drive (g : ℝ) (M : Fin k → ℝ) (q : Space) (a : ℝ → ℝ) (x : ℝ × (Fin k → ℝ) × (Fin k → ℝ)) : ℝ :=
  4 * Real.pi * g * ((∑ j, M j) / a x.1 ^ 3) * (((∑ j, M j * x.2.1 j) / (∑ j, M j) - 3 * hub a x.1 * a x.1 ^ 2 * ((∑ j, M j * x.2.2 j) / ∑ j, M j) / ‖q‖ ^ 2) / (1 + wide g (∑ j, M j) q a x.1))
/-- the law of growth of all kinds as a flow -/
noncomputable def flow (g : ℝ) (M : Fin k → ℝ) (q : Space) (a : ℝ → ℝ) (x : ℝ × (Fin k → ℝ) × (Fin k → ℝ)) : ℝ × (Fin k → ℝ) × (Fin k → ℝ) :=
  (1, x.2.2, fun j => drive g M q a x - 2 * hub a x.1 * x.2.2 j)

lemma flow_cd {g : ℝ} (hg : 0 < g) {M : Fin k → ℝ} (A0 : 0 < ∑ j, M j) (hq : q ≠ 0) (ca : Cn T a) (pa : ∀ t ∈ T, 0 < a t) {x : ℝ × (Fin k → ℝ) × (Fin k → ℝ)} (hx : x.1 ∈ T) : ContDiffAt ℝ ∞ (flow g M q a) x := by
  have p := pa _ hx
  have pi := Real.pi_pos
  have np : 0 < ‖q‖ := norm_pos_iff.2 hq
  have c1 : ContDiffAt ℝ ∞ (fun x : ℝ × (Fin k → ℝ) × (Fin k → ℝ) => a x.1) x := (ca _ hx).comp x contDiffAt_fst
  have c2 : ContDiffAt ℝ ∞ (fun x : ℝ × (Fin k → ℝ) × (Fin k → ℝ) => hub a x.1) x := (show ContDiffAt ℝ ∞ (hub a) x.1 from (ca.d _ hx).div (ca _ hx) p.ne').comp x contDiffAt_fst
  have c3 : ∀ j, ContDiffAt ℝ ∞ (fun x : ℝ × (Fin k → ℝ) × (Fin k → ℝ) => x.2.1 j) x := fun j => (show ContDiff ℝ ∞ fun x : ℝ × (Fin k → ℝ) × (Fin k → ℝ) => x.2.1 j by fun_prop).contDiffAt
  have c4 : ∀ j, ContDiffAt ℝ ∞ (fun x : ℝ × (Fin k → ℝ) × (Fin k → ℝ) => x.2.2 j) x := fun j => (show ContDiff ℝ ∞ fun x : ℝ × (Fin k → ℝ) × (Fin k → ℝ) => x.2.2 j by fun_prop).contDiffAt
  have c5 : ContDiffAt ℝ ∞ (fun x : ℝ × (Fin k → ℝ) × (Fin k → ℝ) => (∑ j, M j) / a x.1 ^ 3) x := contDiffAt_const.div (c1.pow 3) (pow_pos p 3).ne'
  have c6 : ContDiffAt ℝ ∞ (fun x : ℝ × (Fin k → ℝ) × (Fin k → ℝ) => 1 + wide g (∑ j, M j) q a x.1) x := contDiffAt_const.add (((contDiffAt_const.mul c5).mul (c1.pow 2)).div_const _)
  have k0 : 1 + wide g (∑ j, M j) q a x.1 ≠ 0 := by unfold wide; positivity
  have dr : ContDiffAt ℝ ∞ (drive g M q a) x := (contDiffAt_const.mul c5).mul ((((ContDiffAt.sum fun j _ => contDiffAt_const.mul (c3 j)).div_const _).sub
    ((((contDiffAt_const.mul c2).mul (c1.pow 2)).mul ((ContDiffAt.sum fun j _ => contDiffAt_const.mul (c4 j)).div_const _)).div_const _)).div c6 k0)
  exact contDiffAt_const.prodMk ((contDiffAt_pi.2 c4).prodMk (contDiffAt_pi.2 fun j => dr.sub ((contDiffAt_const.mul c2).mul (c4 j))))

/-- heights with any start -/
lemma heights {g : ℝ} (hg : 0 < g) {M : Fin k → ℝ} (A0 : 0 < ∑ j, M j) (hq : q ≠ 0) (hO : IsOpen T) (ca : Cn T a) (pa : ∀ t ∈ T, 0 < a t) (h0 h1 : Fin k → ℝ) {t0 : ℝ} (ht : t0 ∈ T) :
    ∃ r > 0, Ioo (t0 - r) (t0 + r) ⊆ T ∧ ∃ h : Fin k → ℝ → ℝ, (∀ j, Cn (Ioo (t0 - r) (t0 + r)) (h j)) ∧ (∀ j, h j t0 = h0 j ∧ deriv (h j) t0 = h1 j) ∧
      ∀ j, ∀ t ∈ Ioo (t0 - r) (t0 + r), deriv (deriv (h j)) t + 2 * hub a t * deriv (h j) t = 4 * Real.pi * g * ((∑ j, M j) / a t ^ 3) * pull g (∑ j, M j) q a (mean M h) t := by
  have c := flow_cd (g := g) (M := M) hg A0 hq ca pa (x := (t0, h0, h1)) ht
  obtain ⟨x, x0, e, he, dx⟩ := (c.of_le (show (1 : WithTop ℕ∞) ≤ ∞ by simp)).exists_forall_mem_closedBall_exists_eq_forall_mem_Ioo_hasDerivAt₀ t0
  obtain ⟨e', he', sub⟩ := Metric.isOpen_iff.1 hO t0 ht
  let r := min e e'
  have r0 : 0 < r := lt_min he he'
  let I := Ioo (t0 - r) (t0 + r)
  have t0I : t0 ∈ I := ⟨by linarith, by linarith⟩
  have IT : I ⊆ T := fun t h => sub (by rw [Real.ball_eq_Ioo]; exact ⟨by linarith [h.1, min_le_right e e'], by linarith [h.2, min_le_right e e']⟩)
  have dx' : ∀ t ∈ I, HasDerivAt x (flow g M q a (x t)) t := fun t h => dx t ⟨by linarith [h.1, min_le_left e e'], by linarith [h.2, min_le_left e e']⟩
  -- the first part is the time
  have cl : ∀ t ∈ I, (x t).1 = t := fun t h => by
    have d1 : ∀ s ∈ I, HasDerivAt (fun s => (x s).1 - s) 0 s := fun s hs => by
      have c : HasDerivAt (fun s => (x s).1) 1 s := (ContinuousLinearMap.fst ℝ ℝ ((Fin k → ℝ) × (Fin k → ℝ))).hasFDerivAt.comp_hasDerivAt s (dx' s hs)
      exact (c.fun_sub (hasDerivAt_id' s)).congr_deriv (sub_self _)
    have := (convex_Ioo _ _).is_const_of_fderivWithin_eq_zero (𝕜 := ℝ) (f := fun s => (x s).1 - s) (s := I) (fun s hs => (d1 s hs).differentiableAt.differentiableWithinAt)
      (fun s hs => by rw [fderivWithin_of_isOpen isOpen_Ioo hs]; ext; simp [(d1 s hs).hasFDerivAt.fderiv]) h t0I
    simp only [x0, sub_self] at this; linarith
  have sm := boot isOpen_Ioo dx' fun t h => flow_cd (g := g) (M := M) hg A0 hq ca pa (by rw [cl t h]; exact IT h)
  have d2 : ∀ j, ∀ t ∈ I, HasDerivAt (fun t => (x t).2.1 j) ((x t).2.2 j) t := fun j t h => (hasDerivAt_pi.1 (dx' t h).snd.fst) j
  have d3 : ∀ j, ∀ t ∈ I, HasDerivAt (fun t => (x t).2.2 j) (drive g M q a (x t) - 2 * hub a t * (x t).2.2 j) t := fun j t h => by
    have := (hasDerivAt_pi.1 (dx' t h).snd.snd) j
    simpa only [flow, cl t h] using this
  refine ⟨r, r0, IT, fun j t => (x t).2.1 j, fun j t h => ?_, fun j => ⟨by simp [x0], by rw [(d2 j t0 t0I).deriv, x0]⟩, fun j t h => ?_⟩
  · exact contDiffAt_pi.1 (sm t h).snd.fst j
  · have e1 : deriv (fun t => (x t).2.1 j) =ᶠ[𝓝 t] fun t => (x t).2.2 j := by filter_upwards [isOpen_Ioo.mem_nhds h] with s hs using (d2 j s hs).deriv
    rw [e1.deriv_eq, (d2 j t h).deriv, (d3 j t h).deriv]
    have me : deriv (mean M fun j t => (x t).2.1 j) t = (∑ j, M j * (x t).2.2 j) / ∑ j, M j := ((HasDerivAt.fun_sum fun j _ => (d2 j t h).const_mul (M j)).div_const _).deriv
    unfold drive pull
    rw [me, cl t h]; unfold mean; ring
end
end LCC4
