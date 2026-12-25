import LCC7_Tools
import LCC7_Law
/-! Fields that agree in a neighbourhood have the same slopes there, and the same action. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC7
open LCC1

lemma near_dz {f g : ℝ → ℝ → ℝ} {U : Set (ℝ × ℝ)} (hU : IsOpen U) (h : ∀ p ∈ U, f p.1 p.2 = g p.1 p.2) : ∀ p ∈ U, dz f p.1 p.2 = dz g p.1 p.2 := fun p hp => by
  unfold dz
  refine Filter.EventuallyEq.deriv_eq ?_
  have : ∀ᶠ r in 𝓝 p.2, (p.1, r) ∈ U := (by fun_prop : ContinuousAt (fun r => (p.1, r)) p.2).eventually (hU.mem_nhds hp)
  exact this.mono fun r hr => h _ hr

lemma near_dt {f g : ℝ → ℝ → ℝ} {U : Set (ℝ × ℝ)} (hU : IsOpen U) (h : ∀ p ∈ U, f p.1 p.2 = g p.1 p.2) : ∀ p ∈ U, dt f p.1 p.2 = dt g p.1 p.2 := fun p hp => by
  unfold dt
  refine Filter.EventuallyEq.deriv_eq ?_
  have : ∀ᶠ r in 𝓝 p.1, (r, p.2) ∈ U := (by fun_prop : ContinuousAt (fun r => (r, p.2)) p.1).eventually (hU.mem_nhds hp)
  exact this.mono fun r hr => h _ hr

/-- where two ripples agree in a whole neighbourhood their action is the same -/
lemma near_act (c : Par) (lam q : ℝ) (b : Space) {F F' : Plane} {U : Set (ℝ × ℝ)} (hU : IsOpen U)
    (h : ∀ p ∈ U, F'.T p.1 p.2 = F.T p.1 p.2 ∧ F'.y p.1 p.2 = F.y p.1 p.2 ∧ F'.P p.1 p.2 = F.P p.1 p.2) : ∀ p ∈ U, act c lam q b F' p.1 p.2 = act c lam q b F p.1 p.2 := fun p hp => by
  have t1 := near_dt hU fun p hp => (h p hp).1
  have t2 := near_dz hU fun p hp => (h p hp).1
  have t3 := near_dz hU fun p hp => (h p hp).2.1
  have t4 := near_dz (f := fun t z => dz F'.T t z / √(1 - q * dz F'.T t z ^ 2)) (g := fun t z => dz F.T t z / √(1 - q * dz F.T t z ^ 2)) hU fun p hp => by simp only [t2 p hp]
  unfold act grade
  rw [t1 p hp, t2 p hp, t3 p hp, t4 p hp, (h p hp).2.2]

end LCC7
