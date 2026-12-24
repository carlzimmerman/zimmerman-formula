import LCC5_Statement
import LCC4_Weak
import LCC3_Even
/-! W2. The equation is the wave equation of the metric itself. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC5
open LCC1 LCC2 LCC3 LCC4

lemma box_even {T : Set ℝ} {a : ℝ → ℝ} (hO : IsOpen T) (ca : ∀ t ∈ T, ContDiffAt ℝ ∞ a t) (pa : ∀ t ∈ T, 0 < a t) {φ : Event → ℝ} {e : Event} (he : e 0 ∈ T) (cφ : ContDiffAt ℝ ∞ φ e) :
    box (fun z => even 1 (a (z 0))) φ e = -(D 0 (D 0 φ) e + 3 * hub a (e 0) * D 0 φ e - lap φ e / a (e 0) ^ 2) := by
  have p := pa _ he
  have near : ∀ᶠ z : Event in 𝓝 e, z 0 ∈ T := (continuous_apply (0 : Fin 4)).continuousAt.eventually (hO.mem_nhds he)
  have d1 := ((ca _ he).differentiableAt (by simp)).hasDerivAt
  have f0 : D 0 (fun z => vol (even 1 (a (z 0))) * ∑ j, (even 1 (a (z 0)))⁻¹ 0 j * D j φ z) e = D 0 (fun z => (-(a (z 0) ^ 3)) * D 0 φ z) e := D_near (near.mono fun z hz => by
    have q := pa _ hz
    simp only [even_vol one_pos q, even_inv one_pos q, Fin.sum_univ_four]; simp [ev]) 0
  have fs : ∀ i : Fin 3, D i.succ (fun z => vol (even 1 (a (z 0))) * ∑ j, (even 1 (a (z 0)))⁻¹ i.succ j * D j φ z) e = D i.succ (fun z => a (z 0) * D i.succ φ z) e := fun i => D_near (near.mono fun z hz => by
    have q := pa _ hz
    simp only [even_vol one_pos q, even_inv one_pos q, ite_mul, zero_mul, Finset.sum_ite_eq, Finset.mem_univ, ite_true]
    have : ev 1 (a (z 0)) i.succ = 1 / a (z 0) ^ 2 := by fin_cases i <;> rfl
    rw [this]; field_simp) i.succ
  have g0 := ((HasD.of (c := 0) (cd_D cφ 0)).tm (d1.fun_pow 3).fun_neg).v
  have gs := fun i : Fin 3 => ((HasD.of (c := i.succ) (cd_D cφ i.succ)).tm d1).v
  unfold box
  rw [Fin.sum_univ_succ, f0, g0]
  simp only [fs, gs, even_vol one_pos p, Fin.succ_ne_zero, ite_false, ite_true, zero_mul, zero_add, lap, hub, Fin.sum_univ_three]
  push_cast; field_simp; ring

theorem w2 : W2 := by
  intro T a γ hO ca pa hγ
  refine forall₂_congr fun e he => forall₂_congr fun i j => ?_
  rw [box_even hO ca pa he (hγ.smooth i j e he)]
  constructor <;> intro q <;> linarith
end LCC5
