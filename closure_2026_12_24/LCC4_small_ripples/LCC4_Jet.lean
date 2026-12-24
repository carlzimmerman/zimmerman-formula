import LCC4_Statement
import LCC3_Tools
/-! The calculus of small ripples: r is the height of the ripple, s the size of the change it is tested with. Jet f x a b c: f = x, its slope in r is a, in s is b, and the slope in r of its slope in s is c, all at r = s = 0. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC4
open LCC1 LCC2 LCC3

structure Jet (f : ℝ → ℝ → ℝ) (x a b c : ℝ) : Prop where
  at0 : f 0 0 = x
  row : HasDerivAt (fun r => f r 0) a 0
  col : ∃ d : ℝ → ℝ, (∀ᶠ r in 𝓝 0, HasDerivAt (f r) (d r) 0) ∧ d 0 = b ∧ HasDerivAt d c 0

namespace Jet
variable {f g : ℝ → ℝ → ℝ} {x a b c x' a' b' c' : ℝ}

lemma vals (h : Jet f x a b c) (hx : x = x') (ha : a = a') (hb : b = b') (hc : c = c') : Jet f x' a' b' c' := by subst hx ha hb hc; exact h
lemma same (h : Jet f x a b c) (e : ∀ r s, g r s = f r s) : Jet g x a b c := (show g = f from funext fun r => funext fun s => e r s) ▸ h
lemma fixed (x : ℝ) : Jet (fun _ _ => x) x 0 0 0 := ⟨rfl, hasDerivAt_const _ _, fun _ => 0, Eventually.of_forall fun _ => hasDerivAt_const _ _, rfl, hasDerivAt_const _ _⟩
lemma line (x a b : ℝ) : Jet (fun r s => x + r * a + s * b) x a b 0 :=
  ⟨by simp, by simpa using ((hasDerivAt_id (0 : ℝ)).mul_const a).const_add x, fun _ => b,
    Eventually.of_forall fun r => by simpa using ((hasDerivAt_id (0 : ℝ)).mul_const b).const_add (x + r * a), rfl, hasDerivAt_const _ _⟩
lemma add (h : Jet f x a b c) (k : Jet g x' a' b' c') : Jet (fun r s => f r s + g r s) (x + x') (a + a') (b + b') (c + c') := by
  obtain ⟨h0, h1, d, h2, h3, h4⟩ := h
  obtain ⟨k0, k1, d', k2, k3, k4⟩ := k
  exact ⟨by rw [h0, k0], h1.fun_add k1, fun r => d r + d' r, by filter_upwards [h2, k2] with r u v using u.fun_add v, by simp only [h3, k3], h4.fun_add k4⟩
lemma neg (h : Jet f x a b c) : Jet (fun r s => -f r s) (-x) (-a) (-b) (-c) := by
  obtain ⟨h0, h1, d, h2, h3, h4⟩ := h
  exact ⟨by rw [h0], h1.fun_neg, fun r => -d r, by filter_upwards [h2] with r u using u.fun_neg, by simp only [h3], h4.fun_neg⟩
lemma sub (h : Jet f x a b c) (k : Jet g x' a' b' c') : Jet (fun r s => f r s - g r s) (x - x') (a - a') (b - b') (c - c') :=
  ((h.add k.neg).vals (by ring) (by ring) (by ring) (by ring)).same fun r s => by ring
lemma mul (h : Jet f x a b c) (k : Jet g x' a' b' c') : Jet (fun r s => f r s * g r s) (x * x') (a * x' + x * a') (b * x' + x * b') (c * x' + b * a' + a * b' + x * c') := by
  obtain ⟨h0, h1, d, h2, h3, h4⟩ := h
  obtain ⟨k0, k1, d', k2, k3, k4⟩ := k
  refine ⟨by rw [h0, k0], (h1.fun_mul k1).congr_deriv (by rw [h0, k0]), fun r => d r * g r 0 + f r 0 * d' r, by filter_upwards [h2, k2] with r u v using u.fun_mul v, by simp only [h3, k3, h0, k0], ?_⟩
  exact ((h4.fun_mul k1).fun_add (h1.fun_mul k4)).congr_deriv (by rw [h3, k3, h0, k0]; ring)
lemma scale (q : ℝ) (h : Jet f x a b c) : Jet (fun r s => q * f r s) (q * x) (q * a) (q * b) (q * c) := ((fixed q).mul h).vals rfl (by ring) (by ring) (by ring)
lemma sum {ι : Type*} (S : Finset ι) {F : ι → ℝ → ℝ → ℝ} {X A B C : ι → ℝ} (h : ∀ i ∈ S, Jet (F i) (X i) (A i) (B i) (C i)) :
    Jet (fun r s => ∑ i ∈ S, F i r s) (∑ i ∈ S, X i) (∑ i ∈ S, A i) (∑ i ∈ S, B i) (∑ i ∈ S, C i) := by
  classical
  induction S using Finset.induction_on with
  | empty => simpa using fixed 0
  | insert i S hi ih =>
    simp only [Finset.sum_insert hi]
    exact (h i (Finset.mem_insert_self i S)).add (ih fun j hj => h j (Finset.mem_insert_of_mem hj))
lemma inv (h : Jet f x a b c) (hx : x ≠ 0) : Jet (fun r s => (f r s)⁻¹) x⁻¹ (-a / x ^ 2) (-b / x ^ 2) (2 * a * b / x ^ 3 - c / x ^ 2) := by
  obtain ⟨h0, h1, d, h2, h3, h4⟩ := h
  have hx' : f 0 0 ≠ 0 := by rw [h0]; exact hx
  refine ⟨by rw [h0], (h1.fun_inv hx').congr_deriv (by rw [h0]), fun r => -d r / f r 0 ^ 2, ?_, by simp only [h3, h0], ?_⟩
  · filter_upwards [h2, h1.continuousAt.eventually_ne hx'] with r u v using u.fun_inv v
  · exact (h4.fun_neg.fun_div (h1.fun_pow 2) (pow_ne_zero 2 hx')).congr_deriv (by rw [h3, h0]; field_simp; push_cast; ring)
lemma sqrt (h : Jet f x a b c) (hx : 0 < x) : Jet (fun r s => √(f r s)) (√x) (a / (2 * √x)) (b / (2 * √x)) (c / (2 * √x) - a * b / (4 * x * √x)) := by
  obtain ⟨h0, h1, d, h2, h3, h4⟩ := h
  have hx' : f 0 0 ≠ 0 := by rw [h0]; exact hx.ne'
  have q := Real.sqrt_pos.2 hx
  have q2 := Real.sq_sqrt hx.le
  refine ⟨by rw [h0], (h1.sqrt hx').congr_deriv (by rw [h0]), fun r => d r / (2 * √(f r 0)), ?_, by simp only [h3, h0], ?_⟩
  · filter_upwards [h2, h1.continuousAt.eventually_ne hx'] with r u v using u.sqrt v
  · refine (h4.fun_div ((h1.sqrt hx').const_mul 2) (by rw [h0]; positivity)).congr_deriv ?_
    rw [h3, h0]
    generalize √x = y at q q2 ⊢
    subst q2
    field_simp; ring
end Jet

section at_place
variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]

/-- r times a function, read at a place that the ripple and the change move -/
lemma jet_ripple {φ : E → ℝ} {e : E} (h : ContDiffAt ℝ 1 φ e) (v V : E) : Jet (fun r s => r * φ (e + r • v + s • V)) 0 (φ e) 0 (fderiv ℝ φ e V) := by
  have mv : ∀ r : ℝ, HasDerivAt (fun s : ℝ => e + r • v + s • V) V 0 := fun r => by simpa using ((hasDerivAt_id (0 : ℝ)).smul_const V).const_add (e + r • v)
  have mr : HasDerivAt (fun r : ℝ => e + r • v + (0 : ℝ) • V) v 0 := by simpa using (((hasDerivAt_id (0 : ℝ)).smul_const v).const_add e).add_const ((0 : ℝ) • V)
  have e0 : e + (0 : ℝ) • v + (0 : ℝ) • V = e := by simp
  have near : ∀ᶠ r : ℝ in 𝓝 0, ContDiffAt ℝ 1 φ (e + r • v + (0 : ℝ) • V) := by
    refine mr.continuousAt.eventually ?_; simp only [e0]; exact h.eventually (by simp)
  refine ⟨by simp, ?_, fun r => r * fderiv ℝ φ (e + r • v + (0 : ℝ) • V) V, ?_, by simp, ?_⟩
  · have d := ((h.differentiableAt (by simp)).hasFDerivAt.congr_fderiv rfl)
    have k : HasDerivAt (fun r : ℝ => φ (e + r • v + (0 : ℝ) • V)) (fderiv ℝ φ e v) 0 := by
      have := HasFDerivAt.comp_hasDerivAt (f := fun r : ℝ => e + r • v + (0 : ℝ) • V) (0 : ℝ) (by rw [e0]; exact d) mr; exact this
    exact ((hasDerivAt_id (0 : ℝ)).fun_mul k).congr_deriv (by simp)
  · filter_upwards [near] with r hr
    have := HasFDerivAt.comp_hasDerivAt (f := fun s : ℝ => e + r • v + s • V) (0 : ℝ) (hr.differentiableAt (by simp)).hasFDerivAt (mv r)
    exact this.const_mul r
  · have c1 : ContinuousAt (fun r : ℝ => fderiv ℝ φ (e + r • v + (0 : ℝ) • V) V) 0 := by
      have c2 : ContinuousAt (fderiv ℝ φ) (e + (0 : ℝ) • v + (0 : ℝ) • V) := by rw [e0]; exact (h.fderiv_right (m := 0) (by simp)).continuousAt
      exact (ContinuousAt.comp (f := fun r : ℝ => e + r • v + (0 : ℝ) • V) c2 mr.continuousAt).clm_apply continuousAt_const
    rw [hasDerivAt_iff_tendsto_slope]
    have t := (c1.tendsto).mono_left (nhdsWithin_le_nhds (s := {0}ᶜ))
    rw [e0] at t
    refine t.congr' ?_
    filter_upwards [self_mem_nhdsWithin] with r hr
    have : r ≠ 0 := hr
    simp [slope_def_field, this]

/-- s times a function, read there -/
lemma jet_change {φ : E → ℝ} {e : E} (h : ContDiffAt ℝ 1 φ e) (v V : E) : Jet (fun r s => s * φ (e + r • v + s • V)) 0 0 (φ e) (fderiv ℝ φ e v) := by
  have mv : ∀ r : ℝ, HasDerivAt (fun s : ℝ => e + r • v + s • V) V 0 := fun r => by simpa using ((hasDerivAt_id (0 : ℝ)).smul_const V).const_add (e + r • v)
  have mr : HasDerivAt (fun r : ℝ => e + r • v + (0 : ℝ) • V) v 0 := by simpa using (((hasDerivAt_id (0 : ℝ)).smul_const v).const_add e).add_const ((0 : ℝ) • V)
  have e0 : e + (0 : ℝ) • v + (0 : ℝ) • V = e := by simp
  have near : ∀ᶠ r : ℝ in 𝓝 0, ContDiffAt ℝ 1 φ (e + r • v + (0 : ℝ) • V) := by
    refine mr.continuousAt.eventually ?_; simp only [e0]; exact h.eventually (by simp)
  refine ⟨by simp, by simpa using hasDerivAt_const (0 : ℝ) (0 : ℝ), fun r => φ (e + r • v + (0 : ℝ) • V), ?_, by simp only [e0], ?_⟩
  · filter_upwards [near] with r hr
    have := HasFDerivAt.comp_hasDerivAt (f := fun s : ℝ => e + r • v + s • V) (0 : ℝ) (hr.differentiableAt (by simp)).hasFDerivAt (mv r)
    exact ((hasDerivAt_id (0 : ℝ)).fun_mul this).congr_deriv (by simp)
  · have := HasFDerivAt.comp_hasDerivAt (f := fun r : ℝ => e + r • v + (0 : ℝ) • V) (0 : ℝ) (by rw [e0]; exact (h.differentiableAt (by simp)).hasFDerivAt) mr
    exact this
end at_place

/-- The change of an integral over a bounded piece K, read to first order in the ripple: its slope in s exists near r = 0, and the slope of that in r is the integral of the jets' last numbers -/
lemma plane {K : Set Event} (hK : IsCompact K) {L : ℝ × ℝ × Event → ℝ} (hL : ∀ e ∈ K, ContDiffAt ℝ 2 L (0, 0, e)) {f : ℝ → ℝ → Event → ℝ}
    (h1 : ∀ᶠ p : ℝ × ℝ in 𝓝 (0, 0), ∀ e ∈ K, f p.1 p.2 e = L (p.1, p.2, e) - L (p.1, 0, e)) (h0 : ∀ᶠ r in 𝓝 (0 : ℝ), ∀ s, ∀ e ∉ K, f r s e = 0)
    {c : Event → ℝ} (hc : ∀ e ∈ K, ∃ x a b, Jet (fun r s => L (r, s, e)) x a b (c e)) :
    ∃ d : ℝ → ℝ, (∀ᶠ r in 𝓝 0, HasDerivAt (fun s => ∫ e, f r s e) (d r) 0) ∧ HasDerivAt d (∫ e in K, c e) 0 := by
  classical
  let L1 : ℝ × Event → ℝ := fun p => fderiv ℝ L (p.1, 0, p.2) (0, 1, 0)
  have mK := hK.measurableSet
  have cm : Continuous fun p : ℝ × Event => (p.1, (0 : ℝ), p.2) := by fun_prop
  have dm : ContDiff ℝ 1 fun p : ℝ × Event => (p.1, (0 : ℝ), p.2) := by fun_prop
  have ev : ∀ᶠ r in 𝓝 (0 : ℝ), ∀ e ∈ K, ContDiffAt ℝ 2 L (r, 0, e) := by
    refine hK.eventually_forall_of_forall_eventually (P := fun r e => ContDiffAt ℝ 2 L (r, 0, e)) fun e he => ?_
    exact (cm.continuousAt (x := ((0 : ℝ), e))).eventually ((hL e he).eventually (by simp))
  have l1 : ∀ r e, ContDiffAt ℝ 2 L (r, 0, e) → ContDiffAt ℝ 1 L1 (r, e) := fun r e h =>
    ((h.fderiv_right (m := 1) (by norm_num)).comp (r, e) (f := fun p : ℝ × Event => (p.1, (0 : ℝ), p.2)) dm.contDiffAt).clm_apply contDiffAt_const
  have ds : ∀ r e, ContDiffAt ℝ 2 L (r, 0, e) → HasDerivAt (fun s => L (r, s, e)) (L1 (r, e)) 0 := fun r e h => by
    have m : HasDerivAt (fun s : ℝ => (r, s, e)) (0, 1, 0) 0 := (hasDerivAt_const _ r).prodMk ((hasDerivAt_id (0 : ℝ)).prodMk (hasDerivAt_const _ e))
    exact (h.differentiableAt (by simp)).hasFDerivAt.comp_hasDerivAt (f := fun s : ℝ => (r, s, e)) (0 : ℝ) m
  refine ⟨fun r => ∫ e in K, L1 (r, e), ?_, ?_⟩
  · filter_upwards [ev, h0, h1.curry_nhds] with r hr z0 z1
    have key := under (μ := (volume : Measure Event)) (G := fun p : ℝ × Event => L (r, p.1, p.2)) (q := fun e => e) hK continuousOn_id
      (fun e he => ((hr e he).of_le (by norm_num)).comp ((0 : ℝ), e) (f := fun p : ℝ × Event => (r, p.1, p.2)) (by fun_prop))
      (f := fun s e => if e ∈ K then L (r, s, e) - L (r, 0, e) else 0) (fun s e he => by simp [he]) (fun s e he => by simp [he]) (c := fun e => L1 (r, e)) (fun e he => ds r e (hr e he))
    refine key.congr_of_eventuallyEq ?_
    filter_upwards [z1] with s hs
    refine integral_congr_ae (ae_of_all _ fun e => ?_)
    by_cases he : e ∈ K
    · simp only [he, ite_true]; exact hs e he
    · simp only [he, ite_false]; exact z0 s e he
  · have key := under (μ := (volume : Measure Event)) (G := L1) (q := fun e => e) hK continuousOn_id (fun e he => l1 0 e (hL e he))
      (f := fun r e => if e ∈ K then L1 (r, e) - L1 (0, e) else 0) (fun s e he => by simp [he]) (fun s e he => by simp [he]) (c := c) (fun e he => by
        obtain ⟨x, a, b, _, _, d, d1, _, d2⟩ := hc e he
        refine d2.congr_of_eventuallyEq ?_
        filter_upwards [ev, d1] with r hr hd using (ds r e (hr e he)).unique hd)
    have ci : ∀ r, (∀ e ∈ K, ContDiffAt ℝ 2 L (r, 0, e)) → IntegrableOn (fun e => L1 (r, e)) K := fun r h =>
      ContinuousOn.integrableOn_compact hK fun z hz => ((l1 r z (h z hz)).continuousAt.comp (f := fun e : Event => (r, e)) (by fun_prop)).continuousWithinAt
    refine (key.const_add (∫ e in K, L1 (0, e))).congr_of_eventuallyEq ?_
    filter_upwards [ev] with r hr
    have e1 : ∫ e, (if e ∈ K then L1 (r, e) - L1 (0, e) else 0) = ∫ e in K, (L1 (r, e) - L1 (0, e)) := by
      rw [← integral_indicator mK]; exact integral_congr_ae (ae_of_all _ fun e => by simp only [indicator_apply])
    have e2 : ∫ e in K, (L1 (r, e) - L1 (0, e)) = (∫ e in K, L1 (r, e)) - ∫ e in K, L1 (0, e) := integral_sub (ci r hr) (ci 0 hL)
    simp only [e1, e2]; ring

/-- with the slope at r = 0 known, the ripple is allowed by this change if and only if the integral is zero -/
lemma first_iff {S : ℝ → ℝ → ℝ} {I : ℝ} (h : ∃ d : ℝ → ℝ, (∀ᶠ r in 𝓝 0, HasDerivAt (S r) (d r) 0) ∧ HasDerivAt d I 0) (z : HasDerivAt (S 0) 0 0) : First S ↔ I = 0 := by
  obtain ⟨d, d1, d2⟩ := h
  constructor
  · rintro ⟨d', e1, _, e2⟩
    refine d2.unique (e2.congr_of_eventuallyEq ?_)
    filter_upwards [d1, e1] with r u v using u.unique v
  · rintro rfl
    exact ⟨d, d1, d1.self_of_nhds.unique z, d2⟩

end LCC4
