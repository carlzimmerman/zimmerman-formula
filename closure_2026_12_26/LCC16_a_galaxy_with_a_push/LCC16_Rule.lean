import LCC14_Bow
import LCC14_Same
/-! The push rule is smooth but at the threshold and at the edge; and so is the push's energy. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC16
open LCC1 LCC14
open LCC9 (stiff door carry slope_under)
variable (c : Par)

lemma stiff_cd {s : ℝ} (hs : 0 < s) (he : s ≠ c.edge) : ContDiffAt ℝ ∞ (stiff c) s := by
  have ha := c.ha; have h0 := c.he
  rcases lt_or_gt_of_ne he with h | h
  · have : stiff c =ᶠ[𝓝 s] fun _ => 4 * Real.pi * c.G / (0 + c.eps) := by
      filter_upwards [Iio_mem_nhds h] with y hy; unfold stiff; rw [ite_eq_right (not_lt.2 (le_of_lt hy))]
    exact contDiffAt_const.congr_of_eventuallyEq this
  · have : stiff c =ᶠ[𝓝 s] fun s => 4 * Real.pi * c.G / ((c.a0 / (c.a0 + s)) ^ 2 + c.eps) := by
      filter_upwards [Ioi_mem_nhds h] with y hy; unfold stiff; rw [ite_eq_left (show c.edge < y from hy)]
    refine ContDiffAt.congr_of_eventuallyEq ?_ this
    exact contDiffAt_const.div (((contDiffAt_const.div (contDiffAt_const.add contDiffAt_id) (by simp only [id]; positivity)).pow 2).add contDiffAt_const) (by positivity)

/-- where the rule is smooth -/
def fine (c : Par) : Set ℝ := {p | p ≠ door c ∧ c.slope p ≠ c.edge}
lemma fine_open : IsOpen (fine c) := (isOpen_ne).inter (isOpen_ne.preimage c.slope_cont)
theorem slope_cd (h1 : c.D0 < 1) {p : ℝ} (hp : p ∈ fine c) : ContDiffAt ℝ ∞ c.slope p := by
  have oU := fine_open c
  have dd : ∀ p ∈ fine c, HasDerivAt c.slope (risen c p) p := fun p hp => slope_rise c h1 hp.1 hp.2
  have key : ∀ n : ℕ, ContDiffOn ℝ n c.slope (fine c) := fun n => by
    induction n with
    | zero => exact contDiffOn_zero.2 c.slope_cont.continuousOn
    | succ n ih =>
      push_cast
      refine (contDiffOn_succ_iff_deriv_of_isOpen (n := (n : WithTop ℕ∞)) oU).2 ⟨fun p hp => (dd p hp).differentiableAt.differentiableWithinAt, fun h => absurd h (by simp), ?_⟩
      refine ContDiffOn.congr (f := risen c) (fun p hp => ?_) fun p hp => (dd p hp).deriv
      refine ContDiffAt.contDiffWithinAt ?_
      have i := (ih p hp).contDiffAt (oU.mem_nhds hp)
      rcases lt_or_gt_of_ne hp.1 with h | h
      · refine contDiffAt_const (c := (0 : ℝ)) |>.congr_of_eventuallyEq ?_
        filter_upwards [Iio_mem_nhds h] with y hy; unfold risen; rw [ite_eq_left (slope_under c (le_of_lt hy))]
      · refine ContDiffAt.congr_of_eventuallyEq (f := fun y => stiff c (c.slope y)) (((stiff_cd c (LCC14.slope_pos c h) hp.2).of_le (by exact_mod_cast le_top)).comp p i) ?_
        filter_upwards [Ioi_mem_nhds h] with y hy; unfold risen; rw [ite_eq_right (LCC14.slope_pos c hy).ne']
  exact ((contDiffOn_infty.2 key) p hp).contDiffAt (oU.mem_nhds hp)
/-- a function whose slope is smooth on an open set is smooth there -/
lemma cd_up {U : Set ℝ} (oU : IsOpen U) {F F' : ℝ → ℝ} (h : ∀ u ∈ U, HasDerivAt F (F' u) u) (h' : ∀ u ∈ U, ContDiffAt ℝ ∞ F' u) {u : ℝ} (hu : u ∈ U) : ContDiffAt ℝ ∞ F u := by
  refine ((contDiffOn_infty_iff_deriv_of_isOpen oU).2 ⟨fun u hu => (h u hu).differentiableAt.differentiableWithinAt, ?_⟩ u hu).contDiffAt (oU.mem_nhds hu)
  exact ContDiffOn.congr (fun u hu => (h' u hu).contDiffWithinAt) fun u hu => (h u hu).deriv
theorem W_cd (h1 : c.D0 < 1) {p : ℝ} (hp : p ∈ fine c) : ContDiffAt ℝ ∞ c.W p := cd_up (fine_open c) (fun p _ => c.W_deriv p) (fun _ hp => slope_cd c h1 hp) hp
lemma W_small {p : ℝ} : c.W p ≤ p * c.slope p := by have := c.W_tangent (r := p) (s := 0); rw [c.W_zero] at this; linarith
end LCC16
