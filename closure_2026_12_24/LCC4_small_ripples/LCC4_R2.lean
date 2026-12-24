import LCC4_Tone
import LCC4_R1
/-! R2: what a wave does. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC4
open LCC1 LCC2 LCC3

lemma sum_pos' {k : ℕ} {M : Fin k → ℝ} (hk : 0 < k) (hM : ∀ j, 0 < M j) : 0 < ∑ j, M j :=
  haveI : Nonempty (Fin k) := ⟨⟨0, hk⟩⟩
  Finset.sum_pos (fun j _ => hM j) Finset.univ_nonempty

section
variable {k : ℕ} {T : Set ℝ} {q : Space} {a al be ga nu mu : ℝ → ℝ} {h : Fin k → ℝ → ℝ} {G : Ripple k} {w : Law} {M m f : Fin k → ℝ}

/-- the smooth heights are there for every smooth wave -/
lemma wv_of (hO : IsOpen T) (hT : ∀ t ∈ T, ContDiffAt ℝ ∞ a t) (pa : ∀ t ∈ T, 0 < a t) (hq : q ≠ 0) (hG : Smooth T G) (hw : Wave T q al be ga h G) : Wv T q a al be ga h G where
  op := hO
  q0 := hq
  ca := hT
  pa := pa
  cA := Co.sm hO hq hw.A hG.A
  cB := Co.sm hO hq hw.B hG.B
  cC := Co.sm hO hq hw.C hG.C
  w := hw
  ch j t ht := by
    have n : ‖q‖ ≠ 0 := norm_ne_zero_iff.2 hq
    have c : ContDiffAt ℝ ∞ (fun t => -∑ i : Fin 3, q i * G.v j (pt q (Real.pi / 2) t) i) t :=
      (ContDiffAt.sum fun i _ => contDiffAt_const.mul (((EuclideanSpace.proj i : Space →L[ℝ] ℝ).contDiff.contDiffAt).comp t ((hG.v j (pt q (Real.pi / 2) t) ht).comp t (pt_cd _).contDiffAt))).neg
    refine c.congr_of_eventuallyEq ?_
    filter_upwards [hO.mem_nhds ht] with s hs
    have y : ∀ i, q i * G.v j (pt q (Real.pi / 2) s) i = q i * q i * (-(h j s) / ‖q‖ ^ 2) := fun i => by
      rw [hw.v j _ (show pt q (Real.pi / 2) s 0 ∈ T from hs), pt_ph hq, Real.sin_pi_div_two, pt0]; simp; ring
    simp only [y]; rw [← Finset.sum_mul, qq]; field_simp

lemma flo_d (H : Wv T q a al be ga h G) {t : ℝ} (ht : t ∈ T) (j : Fin k) : deriv (flo q a be (h j)) t = deriv be t + (2 * a t * deriv a t * deriv (h j) t + a t ^ 2 * deriv (deriv (h j)) t) / ‖q‖ ^ 2 := by
  have d := (H.cB.sl t ht).fun_add ((((H.ca.sl t ht).fun_pow 2).fun_mul ((H.ch j).d.sl t ht)).div_const (‖q‖ ^ 2))
  refine d.deriv.trans ?_
  push_cast; ring

lemma mean_d (H : Wv T q a al be ga h G) (M : Fin k → ℝ) {t : ℝ} (ht : t ∈ T) : deriv (mean M h) t = (∑ j, M j * deriv (h j) t) / ∑ j, M j ∧ deriv (deriv (mean M h)) t = (∑ j, M j * deriv (deriv (h j)) t) / ∑ j, M j := by
  have d : ∀ s ∈ T, deriv (mean M h) s = (∑ j, M j * deriv (h j) s) / ∑ j, M j := fun s hs => ((HasDerivAt.fun_sum fun j _ => ((H.ch j).sl s hs).const_mul (M j)).div_const _).deriv
  refine ⟨d t ht, ?_⟩
  have e : deriv (mean M h) =ᶠ[𝓝 t] fun s => (∑ j, M j * deriv (h j) s) / ∑ j, M j := by filter_upwards [H.op.mem_nhds ht] with s hs using d s hs
  rw [e.deriv_eq]
  exact ((HasDerivAt.fun_sum fun j _ => ((H.ch j).d.sl t ht).const_mul (M j)).div_const _).deriv

/-- Poisson's equation and the growth of every kind, from the equations of time alone -/
lemma does (H : Wv T q a al be ga h G) (A0 : 0 < ∑ j, M j) {t : ℝ} (ht : t ∈ T)
    (x1 : (1 + 3 * w.lam / 2) * hub a t * (3 * (deriv ga t - hub a t * al t) + ‖q‖ ^ 2 * be t / a t ^ 2) + ‖q‖ ^ 2 * ga t / a t ^ 2 = 4 * Real.pi * w.c.G * ((∑ j, M j * h j t) - (∑ j, M j) * (3 * ga t)) / a t ^ 3)
    (x2 : theta w.lam q a al be ga t = 8 * Real.pi * w.c.G * (∑ j, M j * flo q a be (h j) t) / a t ^ 3) (x3 : sig a al be ga t = 0) (x4 : ∀ j, deriv (flo q a be (h j)) t = -al t) :
    -(‖q‖ ^ 2 * (al t + deriv be t)) = 4 * Real.pi * w.c.G * ((∑ j, M j) / a t ^ 3) * a t ^ 2 * pull w.c.G (∑ j, M j) q a (mean M h) t ∧
    ∀ j, deriv (deriv (h j)) t + 2 * hub a t * deriv (h j) t = 4 * Real.pi * w.c.G * ((∑ j, M j) / a t ^ 3) * pull w.c.G (∑ j, M j) q a (mean M h) t := by
  have g := w.c.hG
  have pi := Real.pi_pos
  have p := H.pa t ht
  have n := H.n1
  have np : 0 < ‖q‖ := lt_of_le_of_ne (norm_nonneg _) n.symm
  have k0 : 0 < 1 + wide w.c.G (∑ j, M j) q a t := by unfold wide; positivity
  have s1 : ∑ j, M j * h j t = (∑ j, M j) * mean M h t := by unfold mean; field_simp
  have s2 : ∑ j, M j * flo q a be (h j) t = (∑ j, M j) * (be t + a t ^ 2 * deriv (mean M h) t / ‖q‖ ^ 2) := by
    rw [(mean_d H M ht).1]
    have : ∀ j, M j * flo q a be (h j) t = M j * be t + M j * deriv (h j) t * (a t ^ 2 / ‖q‖ ^ 2) := fun j => by unfold flo; ring
    simp only [this, Finset.sum_add_distrib, ← Finset.sum_mul]; field_simp
  have P : -(‖q‖ ^ 2 * (al t + deriv be t)) = 4 * Real.pi * w.c.G * ((∑ j, M j) / a t ^ 3) * a t ^ 2 * pull w.c.G (∑ j, M j) q a (mean M h) t := by
    have y : pull w.c.G (∑ j, M j) q a (mean M h) t * (1 + wide w.c.G (∑ j, M j) q a t) = mean M h t - 3 * hub a t * a t ^ 2 * deriv (mean M h) t / ‖q‖ ^ 2 := by unfold pull; field_simp
    refine mul_right_cancel₀ k0.ne' ?_
    rw [mul_assoc _ (pull _ _ _ _ _ _), y]
    rw [s1] at x1
    rw [s2] at x2
    unfold theta at x2
    unfold sig at x3
    have ga' : ga t = -(al t + deriv be t) - hub a t * be t := by linarith
    have z : ‖q‖ ^ 2 * (al t + deriv be t) / a t ^ 2 = -(4 * Real.pi * w.c.G * (∑ j, M j) / a t ^ 3 * (mean M h t + 3 * (al t + deriv be t) - 3 * hub a t * (a t ^ 2 * deriv (mean M h) t / ‖q‖ ^ 2))) := by
      linear_combination (-1) * x1 + 3 / 2 * hub a t * x2 + (‖q‖ ^ 2 / a t ^ 2 + 12 * Real.pi * w.c.G * (∑ j, M j) / a t ^ 3) * ga'
    unfold wide
    field_simp at z ⊢
    linear_combination (-1) * z
  refine ⟨P, fun j => ?_⟩
  have y := x4 j
  rw [flo_d H ht j] at y
  have ha : deriv a t = hub a t * a t := by unfold hub; field_simp
  rw [ha] at y
  have y' : a t ^ 2 * (deriv (deriv (h j)) t + 2 * hub a t * deriv (h j) t) = -(‖q‖ ^ 2 * (al t + deriv be t)) := by field_simp at y; linarith
  rw [P] at y'
  have a2 : a t ^ 2 ≠ 0 := by positivity
  refine mul_left_cancel₀ a2 ?_
  rw [y']; ring
end

theorem r2 : R2 := by
  intro k w M m f T a nu mu G q al be ga h hO hT pa hthr hk hM hE hG hq hw hR
  have O := (r1 k w M m f T a nu mu G hO hT pa hthr hM hE hG).1 hR
  have H := wv_of hO hT pa hq hG hw
  have A0 := sum_pos' hk hM
  have x := fun (t : ℝ) (ht : t ∈ T) => hears H O ht
  have y := fun (t : ℝ) (ht : t ∈ T) => does H A0 ht (x t ht).1 (x t ht).2.1 (x t ht).2.2.1 (x t ht).2.2.2
  refine ⟨fun t ht => ?_, fun t ht => (y t ht).1, fun j t ht => (y t ht).2 j, fun t ht => ?_⟩
  · have := (x t ht).2.2.1; unfold sig at this; linarith
  · rw [(mean_d H M ht).1, (mean_d H M ht).2]
    have z := fun j => (y t ht).2 j
    have s : ∑ j, M j * deriv (deriv (h j)) t = (∑ j, M j) * (4 * Real.pi * w.c.G * ((∑ j, M j) / a t ^ 3) * pull w.c.G (∑ j, M j) q a (mean M h) t) - 2 * hub a t * ∑ j, M j * deriv (h j) t := by
      rw [Finset.sum_mul, Finset.mul_sum, ← Finset.sum_sub_distrib]
      exact Finset.sum_congr rfl fun j _ => by rw [← z j]; ring
    rw [s]; field_simp; ring
end LCC4
