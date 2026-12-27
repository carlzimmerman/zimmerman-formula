import LCC17_Statement
import LCC16_Round
/-! Along a line: what is even, and has slopes below a number off a thin set, changes no faster than that number. And so in space and time, off a thin set of round shells. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC17
open LCC1 LCC2 LCC3 LCC14 LCC16
open LCC4 (HasD D_near)
/-- along a line -/
lemma bd_off {f f' : ℝ → ℝ} {a b C : ℝ} {N : Set ℝ} (hN : N.Countable) (ab : a ≤ b) (c : ContinuousOn f (Icc a b)) (d : ∀ x ∈ Ioo a b, x ∉ N → HasDerivAt f (f' x) x ∧ |f' x| ≤ C) : |f b - f a| ≤ C * (b - a) := by
  have nz : ∀ᵐ x : ℝ, x ∉ N ∪ {a, b} := measure_eq_zero_iff_ae_notMem.1 ((hN.union (by simp)).measure_zero volume)
  have b' : ∀ᵐ x : ℝ, x ∈ uIoc a b → ‖deriv f x‖ ≤ C := nz.mono fun x hx h => by
    rw [uIoc_of_le ab] at h
    have : x ∉ N ∧ x ≠ a ∧ x ≠ b := ⟨fun k => hx (.inl k), fun k => hx (.inr (.inl k)), fun k => hx (.inr (.inr k))⟩
    obtain ⟨p, q⟩ := d x ⟨h.1, lt_of_le_of_ne h.2 this.2.2⟩ this.1; rw [p.deriv]; exact q
  have I : IntervalIntegrable (deriv f) volume a b := by
    rw [intervalIntegrable_iff]
    exact IntegrableOn.of_bound (by simp [uIoc_of_le ab]) (measurable_deriv f).aestronglyMeasurable C ((ae_restrict_iff' measurableSet_uIoc).2 b')
  have k := MeasureTheory.integral_eq_of_hasDerivAt_off_countable_of_le f (deriv f) ab hN c (fun x hx => by have := (d x hx.1 hx.2).1; rwa [this.deriv]) I
  rw [← k, ← abs_of_nonneg (sub_nonneg.2 ab)]
  exact intervalIntegral.norm_integral_le_of_norm_le_const_ae b'
/-! ### in space and time -/
/-- round shells: a closed thin set of distances squared -/
def Sh (N : Set ℝ) : Set Space := {x | ‖x‖ ^ 2 ∈ N}
/-- a line that moves in space meets a thin set of shells in a thin set of points -/
lemma cross {N : Set ℝ} (hN : N.Countable) (e v : Event) (hv : place v ≠ 0) : {s : ℝ | place (e + s • v) ∈ Sh N}.Countable := by
  have hp : 0 < ‖place v‖ ^ 2 := by have := norm_pos_iff.2 hv; positivity
  have q : ∀ s : ℝ, ‖place (e + s • v)‖ ^ 2 = ‖place e‖ ^ 2 + 2 * s * inner ℝ (place e) (place v) + s ^ 2 * ‖place v‖ ^ 2 := fun s => by
    have : place (e + s • v) = place e + s • place v := rfl
    rw [this, norm_add_sq_real, real_inner_smul_right, norm_smul, mul_pow, Real.norm_eq_abs, sq_abs]; ring
  have one : ∀ c : ℝ, {s : ℝ | ‖place (e + s • v)‖ ^ 2 = c}.Countable := fun c => by
    set p := ‖place v‖ ^ 2; set b := inner ℝ (place e) (place v) / p with hb
    have sub : {s : ℝ | ‖place (e + s • v)‖ ^ 2 = c} ⊆ {-b + √(b ^ 2 - (‖place e‖ ^ 2 - c) / p), -b - √(b ^ 2 - (‖place e‖ ^ 2 - c) / p)} := fun s hs => by
      have h : ‖place (e + s • v)‖ ^ 2 = c := hs
      rw [q] at h
      have k : (s + b) ^ 2 = b ^ 2 - (‖place e‖ ^ 2 - c) / p := by
        have : 2 * s * inner ℝ (place e) (place v) = 2 * s * (b * p) := by rw [hb]; field_simp
        rw [this] at h; field_simp; linear_combination h
      have a : |s + b| = √(b ^ 2 - (‖place e‖ ^ 2 - c) / p) := by rw [← k, Real.sqrt_sq_eq_abs]
      rcases abs_eq (Real.sqrt_nonneg _) |>.1 a with h | h
      · left; linarith
      · right; change s = _; linarith
    exact (by simp : ({-b + √(b ^ 2 - (‖place e‖ ^ 2 - c) / p), -b - √(b ^ 2 - (‖place e‖ ^ 2 - c) / p)} : Set ℝ).Countable).mono sub
  have : {s : ℝ | place (e + s • v) ∈ Sh N} = ⋃ c ∈ N, {s : ℝ | ‖place (e + s • v)‖ ^ 2 = c} := by ext s; simp [Sh]
  rw [this]; exact hN.biUnion fun c _ => one c
/-- IN SPACE AND TIME: even everywhere, slopes no more than C off the shells: it changes no faster than C -/
theorem key {N : Set ℝ} (hN : N.Countable) {F : Event → ℝ} (cF : Continuous F) {e0 : Event} {ρ C : ℝ} (C0 : 0 ≤ C) (d : ∀ e ∈ Metric.ball e0 ρ, place e ∉ Sh N → DifferentiableAt ℝ F e ∧ ‖fderiv ℝ F e‖ ≤ C) :
    ∀ x ∈ Metric.ball e0 ρ, ∀ y ∈ Metric.ball e0 ρ, |F y - F x| ≤ C * ‖y - x‖ := by
  have gen : ∀ x ∈ Metric.ball e0 ρ, ∀ y ∈ Metric.ball e0 ρ, place (y - x) ≠ 0 → |F y - F x| ≤ C * ‖y - x‖ := fun x hx y hy hv => by
    set v := y - x with hvd
    have cl : Continuous fun s : ℝ => x + s • v := by fun_prop
    have k := bd_off (f := fun s : ℝ => F (x + s • v)) (f' := fun s => fderiv ℝ F (x + s • v) v) (C := C * ‖v‖) (cross hN x v hv) zero_le_one (cF.comp cl).continuousOn fun s hs hn => by
      have m : x + s • v ∈ Metric.ball e0 ρ := by
        have := (convex_ball e0 ρ).add_smul_sub_mem hx hy ⟨hs.1.le, hs.2.le⟩; exact this
      obtain ⟨a, b⟩ := d _ m hn
      refine ⟨?_, (ContinuousLinearMap.le_opNorm _ _).trans (mul_le_mul_of_nonneg_right b (norm_nonneg _))⟩
      have l : HasDerivAt (fun s : ℝ => x + s • v) v s := by simpa using ((hasDerivAt_id s).smul_const v).const_add x
      exact a.hasFDerivAt.comp_hasDerivAt s l
    simp only [one_smul, zero_smul, add_zero, sub_zero, mul_one] at k
    rwa [show x + v = y by rw [hvd]; abel] at k
  intro x hx y hy
  by_cases hv : place (y - x) = 0
  · -- lean a little to the side
    let u : Event := Pi.single 1 1
    have hu : place u ≠ 0 := fun h => by have := congrFun (congrArg (fun x : Space => (x : Fin 3 → ℝ)) h) 0; simp [u, place] at this
    have T : Tendsto (fun s : ℝ => y + s • u) (𝓝[≠] 0) (𝓝 y) := by
      have : Continuous fun s : ℝ => y + s • u := by fun_prop
      have := this.tendsto 0; simp only [zero_smul, add_zero] at this; exact this.mono_left nhdsWithin_le_nhds
    have l1 : Tendsto (fun s : ℝ => |F (y + s • u) - F x|) (𝓝[≠] 0) (𝓝 |F y - F x|) := (((cF.tendsto y).comp T).sub_const _).abs
    have l2 : Tendsto (fun s : ℝ => C * ‖y + s • u - x‖) (𝓝[≠] 0) (𝓝 (C * ‖y - x‖)) := (((T.sub_const x).norm).const_mul C)
    refine le_of_tendsto_of_tendsto l1 l2 ?_
    filter_upwards [T.eventually (Metric.isOpen_ball.mem_nhds hy), self_mem_nhdsWithin] with s hs h0
    refine gen x hx _ hs fun h => ?_
    have e : place (y + s • u - x) = place (y - x) + s • place u := by
      rw [show y + s • u - x = (y - x) + s • u by abel]; rfl
    rw [e, hv, zero_add, smul_eq_zero] at h
    exact h.elim h0 hu
  · exact gen x hx y hy hv
/-! ### slope by slope -/
lemma slp (F : Event → ℝ) (e v : Event) : fderiv ℝ F e v = ∑ c, v c * D c F e := by
  conv_lhs => rw [← Finset.univ_sum_single v]
  rw [map_sum]; refine Finset.sum_congr rfl fun c _ => ?_
  rw [show (Pi.single c (v c) : Event) = v c • Pi.single c 1 by rw [← Pi.single_smul]; simp, map_smul]; rfl
lemma slp_le {F : Event → ℝ} {e : Event} {B : ℝ} (h : ∀ c, |D c F e| ≤ B) : ‖fderiv ℝ F e‖ ≤ 4 * B := by
  have B0 := (abs_nonneg _).trans (h 0)
  refine ContinuousLinearMap.opNorm_le_bound _ (by positivity) fun v => ?_
  rw [slp, Real.norm_eq_abs]
  refine (Finset.abs_sum_le_sum_abs _ _).trans ((Finset.sum_le_sum fun c _ => ?_).trans (b := ∑ _c : Fin 4, B * ‖v‖) (by simp; linarith))
  rw [abs_mul, mul_comm]; exact mul_le_mul (h c) (norm_le_pi_norm v c) (abs_nonneg _) B0
section
variable {N : Set ℝ} (hN : N.Countable) {F : Event → ℝ} {e0 : Event}
include hN
/-- even, with bounded slopes off the shells: it changes evenly -/
lemma lat_of (cF : Continuous F) (dF : ∀ e, place e ∉ Sh N → DifferentiableAt ℝ F e) (b : ∃ B, ∀ᶠ e in 𝓝 e0, place e ∉ Sh N → ∀ c, |D c F e| ≤ B) : Lat F e0 := by
  obtain ⟨B, b⟩ := b; obtain ⟨ρ, r0, hρ⟩ := Metric.eventually_nhds_iff_ball.1 b
  have k := key hN cF (e0 := e0) (ρ := ρ) (C := 4 * max B 0) (by positivity) fun e he hz => ⟨dF e hz, slp_le fun c => (hρ e he hz c).trans (le_max_left _ _)⟩
  refine ⟨(4 * max B 0).toNNReal, _, Metric.ball_mem_nhds e0 r0, LipschitzOnWith.of_dist_le_mul fun x hx y hy => ?_⟩
  rw [Real.coe_toNNReal _ (by positivity), dist_eq_norm, dist_eq_norm]; exact k y hy x hx
/-- even, with slopes that are even across the shells: it has these slopes there too -/
lemma dif_of (cF : Continuous F) {g : Fin 4 → Event → ℝ} (dF : ∀ e, place e ∉ Sh N → ∀ c, HasD c F (g c e) e) (cg : ∀ c, Continuous (g c)) : HasFDerivAt F (∑ c, g c e0 • (ContinuousLinearMap.proj c : Event →L[ℝ] ℝ)) e0 := by
  rw [hasFDerivAt_iff_isLittleO, Asymptotics.isLittleO_iff]
  intro ε e1
  have cc : ∀ᶠ e in 𝓝 e0, ∀ c, |g c e - g c e0| ≤ ε / 4 := by
    refine Filter.eventually_all.2 fun c => ?_
    have := (cg c).continuousAt (x := e0) (Metric.closedBall_mem_nhds _ (by positivity : 0 < ε / 4))
    filter_upwards [this] with e he; exact he
  obtain ⟨ρ, r0, hρ⟩ := Metric.eventually_nhds_iff_ball.1 cc
  set L : Event →L[ℝ] ℝ := ∑ c, g c e0 • (ContinuousLinearMap.proj c : Event →L[ℝ] ℝ) with hL
  have le : ∀ v : Event, L v = ∑ c, g c e0 * v c := fun v => by simp [hL]
  have dH : ∀ e, place e ∉ Sh N → ∀ c, HasD c (fun e => F e - L e) (g c e - g c e0) e := fun e hz c => by
    refine (dF e hz c).sub ⟨L.differentiableAt, ?_⟩
    unfold LCC2.D; rw [L.fderiv, le]; simp [Pi.single_apply]
  have k := key hN (F := fun e => F e - L e) (cF.sub L.continuous) (e0 := e0) (ρ := ρ) (C := ε) e1.le fun e he hz => ⟨(dH e hz 0).d, (slp_le (B := ε / 4) fun c => by rw [(dH e hz c).v]; exact hρ e he c).trans (by linarith)⟩
  filter_upwards [Metric.ball_mem_nhds e0 r0] with y hy
  have := k e0 (Metric.mem_ball_self r0) y hy
  rw [Real.norm_eq_abs, map_sub, show F y - F e0 - (L y - L e0) = F y - L y - (F e0 - L e0) by ring]; exact this
/-- SOFT, slope by slope -/
theorem soft_of (cF : Continuous F) (sF : ∀ e, place e ∉ Sh N → ContDiffAt ℝ ∞ F e) {g : Fin 4 → Event → ℝ} (dF : ∀ e, place e ∉ Sh N → ∀ c, HasD c F (g c e) e) (cg : ∀ c, Continuous (g c))
    (sg : ∀ c e, place e ∉ Sh N → DifferentiableAt ℝ (g c) e) (b : ∀ c e0, ∃ B, ∀ᶠ e in 𝓝 e0, place e ∉ Sh N → ∀ c', |D c' (g c) e| ≤ B) : Soft (Sh N) univ F ∧ ∀ c e, HasD c F (g c e) e := by
  have d := fun e0 => dif_of (e0 := e0) hN cF dF cg
  refine ⟨.of isOpen_univ (fun e _ hz => sF e hz) (fun e _ => (d e).differentiableAt) fun e _ => ?_, fun c e => ⟨(d e).differentiableAt, ?_⟩⟩
  · have l : Lat (fun e => fun c => g c e) e := .pi fun c => lat_of hN (cg c) (sg c) (b c e)
    exact (l.post (φ := fun p : Fin 4 → ℝ => ∑ c, p c • (ContinuousLinearMap.proj c : Event →L[ℝ] ℝ)) (by fun_prop)).congr (.of_forall fun e => (d e).fderiv)
  · unfold LCC2.D; rw [(d e).fderiv]; simp [Pi.single_apply]
end
end LCC17
