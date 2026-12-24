import LCC5_Statement
import LCC4_Ode
/-! W5 (b) and (c): waves of one length exist for every start, and fade while the universe grows. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC5
open LCC1 LCC2 LCC3 LCC4

/-- the law of a wave's height as a flow: time, height, slope -/
noncomputable def beat (Q : ℝ) (a : ℝ → ℝ) (x : ℝ × ℝ × ℝ) : ℝ × ℝ × ℝ := (1, x.2.2, -(3 * hub a x.1 * x.2.2) - Q * x.2.1 / a x.1 ^ 2)

lemma beat_cd {T : Set ℝ} {a : ℝ → ℝ} (Q : ℝ) (ca : Cn T a) (pa : ∀ t ∈ T, 0 < a t) {x : ℝ × ℝ × ℝ} (hx : x.1 ∈ T) : ContDiffAt ℝ ∞ (beat Q a) x := by
  have p := pa _ hx
  have c1 : ContDiffAt ℝ ∞ (fun x : ℝ × ℝ × ℝ => a x.1) x := (ca _ hx).comp x contDiffAt_fst
  have c2 : ContDiffAt ℝ ∞ (fun x : ℝ × ℝ × ℝ => hub a x.1) x := (show ContDiffAt ℝ ∞ (hub a) x.1 from (ca.d _ hx).div (ca _ hx) p.ne').comp x contDiffAt_fst
  have c3 : ContDiffAt ℝ ∞ (fun x : ℝ × ℝ × ℝ => x.2.1) x := (show ContDiff ℝ ∞ fun x : ℝ × ℝ × ℝ => x.2.1 by fun_prop).contDiffAt
  have c4 : ContDiffAt ℝ ∞ (fun x : ℝ × ℝ × ℝ => x.2.2) x := (show ContDiff ℝ ∞ fun x : ℝ × ℝ × ℝ => x.2.2 by fun_prop).contDiffAt
  exact contDiffAt_const.prodMk (c4.prodMk ((((contDiffAt_const.mul c2).mul c4).neg).sub ((contDiffAt_const.mul c3).div (c1.pow 2) (pow_pos p 2).ne')))

lemma ring_ex (T : Set ℝ) (a : ℝ → ℝ) (q : Space) (h0 h1 t0 : ℝ) (hO : IsOpen T) (ca : ∀ t ∈ T, ContDiffAt ℝ ∞ a t) (pa : ∀ t ∈ T, 0 < a t) (ht : t0 ∈ T) :
    ∃ r > 0, Ioo (t0 - r) (t0 + r) ⊆ T ∧ ∃ h : ℝ → ℝ, (∀ t ∈ Ioo (t0 - r) (t0 + r), ContDiffAt ℝ ∞ h t) ∧ h t0 = h0 ∧ deriv h t0 = h1 ∧ Rings q (Ioo (t0 - r) (t0 + r)) a h := by
  have c := beat_cd (‖q‖ ^ 2) ca pa (x := (t0, h0, h1)) ht
  obtain ⟨x, x0, e, he, dx⟩ := (c.of_le (show (1 : WithTop ℕ∞) ≤ ∞ by simp)).exists_forall_mem_closedBall_exists_eq_forall_mem_Ioo_hasDerivAt₀ t0
  obtain ⟨e', he', sub⟩ := Metric.isOpen_iff.1 hO t0 ht
  let r := min e e'
  have r0 : 0 < r := lt_min he he'
  let I := Ioo (t0 - r) (t0 + r)
  have t0I : t0 ∈ I := ⟨by linarith, by linarith⟩
  have IT : I ⊆ T := fun t h => sub (by rw [Real.ball_eq_Ioo]; exact ⟨by linarith [h.1, min_le_right e e'], by linarith [h.2, min_le_right e e']⟩)
  have dx' : ∀ t ∈ I, HasDerivAt x (beat (‖q‖ ^ 2) a (x t)) t := fun t h => dx t ⟨by linarith [h.1, min_le_left e e'], by linarith [h.2, min_le_left e e']⟩
  have cl : ∀ t ∈ I, (x t).1 = t := fun t h => by
    have d1 : ∀ s ∈ I, HasDerivAt (fun s => (x s).1 - s) 0 s := fun s hs => by
      have c : HasDerivAt (fun s => (x s).1) 1 s := (ContinuousLinearMap.fst ℝ ℝ (ℝ × ℝ)).hasFDerivAt.comp_hasDerivAt s (dx' s hs)
      exact (c.fun_sub (hasDerivAt_id' s)).congr_deriv (sub_self _)
    have := (convex_Ioo _ _).is_const_of_fderivWithin_eq_zero (𝕜 := ℝ) (f := fun s => (x s).1 - s) (s := I) (fun s hs => (d1 s hs).differentiableAt.differentiableWithinAt)
      (fun s hs => by rw [fderivWithin_of_isOpen isOpen_Ioo hs]; ext; simp [(d1 s hs).hasFDerivAt.fderiv]) h t0I
    simp only [x0, sub_self] at this; linarith
  have sm := boot isOpen_Ioo dx' fun t h => beat_cd (‖q‖ ^ 2) ca pa (by rw [cl t h]; exact IT h)
  have d2 : ∀ t ∈ I, HasDerivAt (fun t => (x t).2.1) ((x t).2.2) t := fun t h => (dx' t h).snd.fst
  have d3 : ∀ t ∈ I, HasDerivAt (fun t => (x t).2.2) (-(3 * hub a t * (x t).2.2) - ‖q‖ ^ 2 * (x t).2.1 / a t ^ 2) t := fun t h => by
    have : HasDerivAt (fun t => (x t).2.2) (beat (‖q‖ ^ 2) a (x t)).2.2 t := (dx' t h).snd.snd
    refine this.congr_deriv ?_
    simp only [beat, cl t h]
  refine ⟨r, r0, IT, fun t => (x t).2.1, fun t h => (sm t h).snd.fst, by simp [x0], by rw [(d2 t0 t0I).deriv, x0], fun t h => ?_⟩
  have e1 : deriv (fun t => (x t).2.1) =ᶠ[𝓝 t] fun t => (x t).2.2 := by filter_upwards [isOpen_Ioo.mem_nhds h] with s hs using (d2 s hs).deriv
  rw [e1.deriv_eq, (d2 t h).deriv, (d3 t h).deriv]
  ring

lemma ring_fade (T : Set ℝ) (a h : ℝ → ℝ) (q : Space) (t0 t1 : ℝ) (ca : ∀ t ∈ T, ContDiffAt ℝ ∞ a t) (pa : ∀ t ∈ T, 0 < a t) (up : ∀ t ∈ T, 0 ≤ deriv a t) (ch : ∀ t ∈ T, ContDiffAt ℝ ∞ h t) (hR : Rings q T a h)
    (h01 : t0 ≤ t1) (hI : Icc t0 t1 ⊆ T) : deriv h t1 ^ 2 + ‖q‖ ^ 2 * h t1 ^ 2 / a t1 ^ 2 ≤ deriv h t0 ^ 2 + ‖q‖ ^ 2 * h t0 ^ 2 / a t0 ^ 2 := by
  have ca' : Cn T a := ca
  have ch' : Cn T h := ch
  have d : ∀ t ∈ T, HasDerivAt (fun t => deriv h t ^ 2 + ‖q‖ ^ 2 * h t ^ 2 / a t ^ 2) (-(6 * hub a t * deriv h t ^ 2) - 2 * ‖q‖ ^ 2 * hub a t * h t ^ 2 / a t ^ 2) t := fun t ht => by
    have p := pa t ht
    have x := ((ch'.d.sl t ht).fun_pow 2).fun_add ((((ch'.sl t ht).fun_pow 2).const_mul (‖q‖ ^ 2)).fun_div ((ca'.sl t ht).fun_pow 2) (pow_pos p 2).ne')
    refine x.congr_deriv ?_
    have y : deriv (deriv h) t = -(3 * hub a t * deriv h t) - ‖q‖ ^ 2 * h t / a t ^ 2 := by linarith [hR t ht]
    rw [y]; unfold hub; push_cast; field_simp; ring
  have anti : AntitoneOn (fun t => deriv h t ^ 2 + ‖q‖ ^ 2 * h t ^ 2 / a t ^ 2) (Icc t0 t1) := antitoneOn_of_deriv_nonpos (convex_Icc _ _) (fun t ht => (d t (hI ht)).continuousAt.continuousWithinAt)
    (fun t ht => (d t (hI (interior_subset ht))).differentiableAt.differentiableWithinAt) fun t ht => by
      have hT := hI (interior_subset ht)
      rw [(d t hT).deriv]
      have H : 0 ≤ hub a t := div_nonneg (up t hT) (pa t hT).le
      have b1 : 0 ≤ 6 * hub a t * deriv h t ^ 2 := by positivity
      have b2 : 0 ≤ 2 * ‖q‖ ^ 2 * hub a t * h t ^ 2 / a t ^ 2 := by positivity
      linarith
  exact anti ⟨le_rfl, h01⟩ ⟨h01, le_rfl⟩ h01
end LCC5
