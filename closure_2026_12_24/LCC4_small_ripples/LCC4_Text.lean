import LCC4_Growth
/-! R4: without lam the density ripple that pulls obeys the textbook law of growth, for waves of every length. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC4
open LCC1 LCC2 LCC3

/-- without lam the ripple that pulls climbs as the height does -/
lemma pull_slope {w : Law} {k : ℕ} {M m f : Fin k → ℝ} {T : Set ℝ} {a nu mu h : ℝ → ℝ} {q : Space} (lam0 : w.lam = 0) (hO : IsOpen T) (hT : ∀ t ∈ T, ContDiffAt ℝ ∞ a t) (pa : ∀ t ∈ T, 0 < a t)
    (hE : Expands w M m f T (fun _ => 1) a (fun _ => 0) nu (fun _ => 0) mu) (hM : 0 < ∑ j, M j) (hq : q ≠ 0) (hh : ∀ t ∈ T, ContDiffAt ℝ ∞ h t) (hg : Grows w.c.G (∑ j, M j) q T a h) :
    ∀ s ∈ T, HasDerivAt (pull w.c.G (∑ j, M j) q a h) (deriv h s) s := by
  let d := pull w.c.G (∑ j, M j) q a h
  have G := w.c.hG
  have pi := Real.pi_pos
  have q2 : 0 < ‖q‖ ^ 2 := by positivity
  let A := ∑ j, M j
  have A0 : (∑ j, M j) = A := rfl
  have fine : Fine T (fun _ => 1) a := ⟨fun _ _ => contDiffAt_const, fun t ht => (hT t ht).of_le (by simp), fun _ _ => one_pos, pa⟩
  -- the slopes at any time s of T
  have da : ∀ s ∈ T, HasDerivAt a (deriv a s) s := fun s hs => fine.da hs
  have dH : ∀ s ∈ T, HasDerivAt (hub a) (-(4 * Real.pi * w.c.G * (A / a s ^ 3))) s := fun s hs => by
    have e := hE.second s hs
    have r : rate (fun _ => 1) a = hub a := by funext t; simp [rate, hub]
    rw [r, lam0] at e
    have dd := fine.drate hs
    rw [r] at dd
    refine dd.differentiableAt.hasDerivAt.congr_deriv ?_
    rw [div_one] at e; linarith
  have dh : ∀ s ∈ T, HasDerivAt h (deriv h s) s := fun s hs => ((hh s hs).differentiableAt (by simp)).hasDerivAt
  have ddh : ∀ s ∈ T, HasDerivAt (deriv h) (4 * Real.pi * w.c.G * (A / a s ^ 3) * d s - 2 * hub a s * deriv h s) s := fun s hs => by
    have c : ContDiffAt ℝ ∞ (fun t => fderiv ℝ h t 1) s := ((hh s hs).fderiv_right (m := ∞) (by simp)).clm_apply contDiffAt_const
    have c' : ContDiffAt ℝ ∞ (deriv h) s := c
    refine ((c'.differentiableAt (by simp)).hasDerivAt).congr_deriv ?_
    have := hg s hs
    linarith
  have k0 : ∀ s ∈ T, 0 < 1 + wide w.c.G A q a s := fun s hs => by
    have p := pa s hs
    unfold wide; positivity
  have dw : ∀ s ∈ T, HasDerivAt (wide w.c.G A q a) (-(hub a s * wide w.c.G A q a s)) s := fun s hs => by
    have p := pa s hs
    have x : wide w.c.G A q a =ᶠ[𝓝 s] fun t => 12 * Real.pi * w.c.G * A / ‖q‖ ^ 2 * (a t)⁻¹ := by
      filter_upwards [hO.mem_nhds hs] with t ht
      have := pa t ht
      unfold wide; field_simp
    refine ((((da s hs).fun_inv p.ne').const_mul (12 * Real.pi * w.c.G * A / ‖q‖ ^ 2)).congr_of_eventuallyEq x).congr_deriv ?_
    unfold wide hub; field_simp
  -- d has the slope of h
  intro s hs
  show HasDerivAt d (deriv h s) s
  · have p := pa s hs
    have kp := k0 s hs
    have n := ((dh s hs).fun_sub ((((((dH s hs).const_mul 3).fun_mul ((da s hs).fun_pow 2)).fun_mul (ddh s hs))).div_const (‖q‖ ^ 2))).fun_div ((dw s hs).const_add 1) kp.ne'
    refine n.congr_deriv ?_
    have dval : (h s - 3 * hub a s * a s ^ 2 * deriv h s / ‖q‖ ^ 2) = d s * (1 + wide w.c.G A q a s) := by
      show _ = pull w.c.G A q a h s * _
      unfold pull; field_simp
    rw [dval]
    rw [div_eq_iff (pow_pos kp 2).ne']
    have ha : deriv a s = hub a s * a s := by unfold hub; field_simp
    rw [ha]
    unfold wide
    push_cast
    field_simp
    ring

theorem r4 : R4 := by
  intro w k M m f T a nu mu h q lam0 hO hT pa hE hM hq hh hg d t ht
  have dd := pull_slope lam0 hO hT pa hE hM hq hh hg
  -- so d'' = h''
  have e1 : deriv d =ᶠ[𝓝 t] deriv h := by filter_upwards [hO.mem_nhds ht] with s hs using (dd s hs).deriv
  rw [e1.deriv_eq, (dd t ht).deriv]
  exact hg t ht
end LCC4
