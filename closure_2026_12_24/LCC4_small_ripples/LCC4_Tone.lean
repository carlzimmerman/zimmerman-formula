import LCC4_Cos
/-! A wave: every term of the equations of small ripples as (something of time) cos(q x) or sin(q x), and R2, what a wave does, from those equations. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC4
open LCC1 LCC2 LCC3

section
variable {T : Set ℝ} {q : Space} {φ : ℝ → ℝ}

/-- smooth at the times T -/
def Cn (T : Set ℝ) (φ : ℝ → ℝ) : Prop := ∀ t ∈ T, ContDiffAt ℝ ∞ φ t
lemma Cn.d (h : Cn T φ) : Cn T (deriv φ) := fun t ht => by
  have : ContDiffAt ℝ ∞ (fun t => fderiv ℝ φ t 1) t := ((h t ht).fderiv_right (m := ∞) (by simp)).clm_apply contDiffAt_const
  exact this
lemma Cn.sl (h : Cn T φ) : Sl T φ (deriv φ) := fun t ht => ((h t ht).differentiableAt (by simp)).hasDerivAt

variable {k : ℕ} {lam : ℝ} {a : ℝ → ℝ} {al be ga : ℝ → ℝ} {h : Fin k → ℝ → ℝ} {G : Ripple k}

/-- a wave with smooth heights in a universe with smooth size -/
structure Wv (T : Set ℝ) (q : Space) (a al be ga : ℝ → ℝ) (h : Fin k → ℝ → ℝ) (G : Ripple k) : Prop where
  op : IsOpen T
  q0 : q ≠ 0
  ca : Cn T a
  pa : ∀ t ∈ T, 0 < a t
  cA : Cn T al
  cB : Cn T be
  cC : Cn T ga
  ch : ∀ j, Cn T (h j)
  w : Wave T q al be ga h G

/-- the height of turn -/
noncomputable def theta (lam : ℝ) (q : Space) (a al be ga : ℝ → ℝ) (t : ℝ) : ℝ := (2 + 3 * lam) * (deriv ga t - hub a t * al t) + lam * (‖q‖ ^ 2 * be t) / a t ^ 2
/-- the height of slip -/
noncomputable def sig (a al be ga : ℝ → ℝ) (t : ℝ) : ℝ := al t + ga t + deriv be t + hub a t * be t
/-- the height of the flow -/
noncomputable def flo (q : Space) (a be h : ℝ → ℝ) (t : ℝ) : ℝ := be t + a t ^ 2 * deriv h t / ‖q‖ ^ 2

namespace Wv
variable (H : Wv T q a al be ga h G)
include H

lemma cH : Cn T (hub a) := fun t ht => (H.ca.d t ht).div (H.ca t ht) (H.pa t ht).ne'
lemma cT : Cn T (theta lam q a al be ga) := fun t ht =>
  (contDiffAt_const.mul ((H.cC.d t ht).sub ((H.cH t ht).mul (H.cA t ht)))).add ((contDiffAt_const.mul (contDiffAt_const.mul (H.cB t ht))).div ((H.ca t ht).pow 2) (pow_pos (H.pa t ht) 2).ne')
lemma cS : Cn T (sig a al be ga) := fun t ht => (((H.cA t ht).add (H.cC t ht)).add (H.cB.d t ht)).add ((H.cH t ht).mul (H.cB t ht))
lemma cF (j : Fin k) : Cn T (flo q a be (h j)) := fun t ht => (H.cB t ht).add ((((H.ca t ht).pow 2).mul ((H.ch j).d t ht)).div contDiffAt_const (pow_ne_zero 2 (norm_ne_zero_iff.2 H.q0)))
lemma wA : Co T q al G.A := H.w.A
lemma wB : Co T q be G.B := H.w.B
lemma wC : Co T q ga G.C := H.w.C
lemma n1 : ‖q‖ ≠ 0 := norm_ne_zero_iff.2 H.q0
lemma nq : ‖q‖ ^ 2 ≠ 0 := pow_ne_zero 2 (norm_ne_zero_iff.2 H.q0)

lemma tu : Co T q (theta lam q a al be ga) (turn lam a G) := fun e he => by
  unfold turn theta
  rw [H.wC.t H.op H.cC.sl e he, H.w.A e he, H.wB.lap H.op H.cB.sl e he]; ring
lemma sl : Co T q (sig a al be ga) (slip a G) := fun e he => by
  unfold slip sig
  rw [H.wB.t H.op H.cB.sl e he, H.w.A e he, H.w.B e he, H.w.C e he]; ring
lemma vi (j : Fin k) (i : Fin 3) : Si T q (fun t => -(q i / ‖q‖ ^ 2) * h j t) (fun z => G.v j z i) := fun e he => by
  show G.v j e i = _
  rw [H.w.v j e he]; simp; ring
lemma dv (j : Fin k) : Co T q (fun t => -h j t) (div (G.v j)) := fun e he => by
  have n := H.n1
  unfold div
  simp only [(H.vi j _).x H.op ((H.ch j).sl.mul _) _ e he]
  have : ∀ i : Fin 3, q i * (-(q i / ‖q‖ ^ 2) * h j (e 0)) * Real.cos (phase q e) = q i * q i * (-(h j (e 0)) * Real.cos (phase q e) / ‖q‖ ^ 2) := fun i => by ring
  simp only [this]; rw [← Finset.sum_mul, qq]; field_simp
/-- the flow along the wave -/
lemma fl (j : Fin k) (i : Fin 3) : Si T q (fun t => -q i * flo q a be (h j) t) (fun z => D i.succ G.B z + a (z 0) ^ 2 * D 0 (fun z => G.v j z i) z) := fun e he => by
  show D i.succ G.B e + a (e 0) ^ 2 * D 0 (fun z => G.v j z i) e = _
  rw [H.wB.x H.op H.cB.sl i e he, (H.vi j i).t H.op ((H.ch j).sl.mul _) e he]; unfold flo; ring
end Wv

/-! ### what the equations say of a wave -/
section
variable {w : Law} {M m f : Fin k → ℝ} {nu mu : ℝ → ℝ}

/-- the equation of the clock for a wave, and the same read backwards -/
lemma tone_clock (H : Wv T q a al be ga h G) {e : Event} (he : e 0 ∈ T) :
    ((1 + 3 * w.lam / 2) * hub a (e 0) * (3 * (D 0 G.C e - hub a (e 0) * G.A e) - lap G.B e / a (e 0) ^ 2) - lap G.C e / a (e 0) ^ 2 + 4 * Real.pi * w.c.G * (∑ j, M j * (div (G.v j) e + 3 * G.C e)) / a (e 0) ^ 3) =
      ((1 + 3 * w.lam / 2) * hub a (e 0) * (3 * (deriv ga (e 0) - hub a (e 0) * al (e 0)) + ‖q‖ ^ 2 * be (e 0) / a (e 0) ^ 2) + ‖q‖ ^ 2 * ga (e 0) / a (e 0) ^ 2
        - 4 * Real.pi * w.c.G * ((∑ j, M j * h j (e 0)) - (∑ j, M j) * (3 * ga (e 0))) / a (e 0) ^ 3) * Real.cos (phase q e) := by
  have s : ∑ j, M j * (div (G.v j) e + 3 * G.C e) = -((∑ j, M j * h j (e 0)) - (∑ j, M j) * (3 * ga (e 0))) * Real.cos (phase q e) := by
    rw [Finset.sum_mul, ← Finset.sum_sub_distrib, ← Finset.sum_neg_distrib, Finset.sum_mul]
    exact Finset.sum_congr rfl fun j _ => by rw [H.dv j e he, H.w.C e he]; ring
  rw [s, H.wC.t H.op H.cC.sl e he, H.w.A e he, H.wB.lap H.op H.cB.sl e he, H.wC.lap H.op H.cC.sl e he]; ring

lemma tone_shift (H : Wv T q a al be ga h G) {e : Event} (he : e 0 ∈ T) (i : Fin 3) :
    D i.succ (turn w.lam a G) e - 8 * Real.pi * w.c.G * (∑ j, M j * (D i.succ G.B e + a (e 0) ^ 2 * D 0 (fun z => G.v j z i) e)) / a (e 0) ^ 3 =
      -q i * (theta w.lam q a al be ga (e 0) - 8 * Real.pi * w.c.G * (∑ j, M j * flo q a be (h j) (e 0)) / a (e 0) ^ 3) * Real.sin (phase q e) := by
  have s : ∑ j, M j * (D i.succ G.B e + a (e 0) ^ 2 * D 0 (fun z => G.v j z i) e) = (∑ j, M j * flo q a be (h j) (e 0)) * (-q i * Real.sin (phase q e)) := by
    rw [Finset.sum_mul]; exact Finset.sum_congr rfl fun j _ => by
      have y : D i.succ G.B e + a (e 0) ^ 2 * D 0 (fun z => G.v j z i) e = -q i * flo q a be (h j) (e 0) * Real.sin (phase q e) := H.fl j i e he
      rw [y]; ring
  rw [s, H.tu.x H.op H.cT.sl i e he]; ring

lemma tone_bits (H : Wv T q a al be ga h G) {e : Event} (he : e 0 ∈ T) (j : Fin k) (i : Fin 3) :
    D 0 (fun z => D i.succ G.B z + a (z 0) ^ 2 * D 0 (fun z => G.v j z i) z) e + D i.succ G.A e = -q i * (deriv (flo q a be (h j)) (e 0) + al (e 0)) * Real.sin (phase q e) := by
  rw [(H.fl j i).t H.op ((H.cF j).sl.mul _) e he, H.wA.x H.op H.cA.sl i e he]; ring
end

/-! ### the wave obeys these equations of time alone -/
section
variable {w : Law} {M m f : Fin k → ℝ} {nu mu : ℝ → ℝ}

lemma half (t : ℝ) (ht : t ∈ T) (H : Wv T q a al be ga h G) : ∃ i, q i ≠ 0 ∧ ∃ e : Event, e 0 = t ∧ Real.sin (phase q e) = 1 := by
  obtain ⟨i, hi⟩ : ∃ i, q i ≠ 0 := by
    by_contra z; push Not at z; exact H.q0 (by ext i; simpa using z i)
  exact ⟨i, hi, pt q (Real.pi / 2) t, rfl, by rw [pt_ph H.q0, Real.sin_pi_div_two]⟩

lemma hears (H : Wv T q a al be ga h G) (O : Obeys w M m f T a nu mu G) {t : ℝ} (ht : t ∈ T) :
    (1 + 3 * w.lam / 2) * hub a t * (3 * (deriv ga t - hub a t * al t) + ‖q‖ ^ 2 * be t / a t ^ 2) + ‖q‖ ^ 2 * ga t / a t ^ 2 = 4 * Real.pi * w.c.G * ((∑ j, M j * h j t) - (∑ j, M j) * (3 * ga t)) / a t ^ 3 ∧
    theta w.lam q a al be ga t = 8 * Real.pi * w.c.G * (∑ j, M j * flo q a be (h j) t) / a t ^ 3 ∧ sig a al be ga t = 0 ∧ ∀ j, deriv (flo q a be (h j)) t = -al t := by
  obtain ⟨i, hi, e, e0, es⟩ := half t ht H
  have he : e 0 ∈ T := by rw [e0]; exact ht
  refine ⟨?_, ?_, ?_, fun j => ?_⟩
  · have x := tone_clock (w := w) (M := M) H (e := pt q 0 t) ht
    rw [O.clock _ ht, pt_ph H.q0, Real.cos_zero, pt0] at x
    linarith
  · have x := tone_shift (w := w) (M := M) H he i
    rw [O.shift _ he i, sub_self, es, e0] at x
    have := (mul_eq_zero.1 ((mul_one _).symm.trans x.symm)).resolve_left (neg_ne_zero.2 hi)
    linarith
  · by_contra z
    have n := H.nq
    have x : ∀ i j : Fin 3, q i * q j = if i = j then ‖q‖ ^ 2 / 3 else 0 := fun i j => by
      have x := O.shear (pt q 0 t) ht i j
      rw [H.sl.xx H.op H.cS.sl i j _ ht, H.sl.lap H.op H.cS.sl _ ht, pt_ph H.q0, Real.cos_zero, pt0] at x
      split_ifs at x ⊢
      · refine mul_right_cancel₀ z ?_; linarith
      · refine mul_right_cancel₀ z ?_; linarith
    have x0 := x 0 0; have x1 := x 1 1; have x2 := x 0 1
    simp only [ite_true, show ((0 : Fin 3) = 1) = False by decide, ite_false] at x0 x1 x2
    have : (q 0 * q 0) * (q 1 * q 1) = 0 := by linear_combination (q 0 * q 1) * x2
    rw [x0, x1] at this
    exact n (by nlinarith [sq_nonneg (‖q‖ ^ 2)])
  · have x := tone_bits H he j i
    rw [O.bits _ he j i, es, e0] at x
    have : -q i * (deriv (flo q a be (h j)) t + al t) = 0 := by linarith
    linarith [(mul_eq_zero.1 this).resolve_left (neg_ne_zero.2 hi)]

end
end
end LCC4
