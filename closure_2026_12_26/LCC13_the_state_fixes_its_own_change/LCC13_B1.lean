import LCC13_Two6
import LCC11_Same
/-! LIMITS NEAR A SLICE. `Ord n e f c`: f z / (z 0 - e 0)^n goes to c as z goes to e off the slice of e. `Tw`: two functions with the same limit, and the rate of their difference. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC13.Lim
set_option linter.unusedVariables false
open LCC1 LCC2 LCC3
open LCC4 (D_near emb along_emb spot_emb)
open LCC9 (Glued cube cube_compact)
open LCC10 hiding Same Bump
open LCC11 (hold hold_self hold_cd)

/-- near e, off its slice -/
def nr (e : Event) : Filter Event := 𝓝[{z | z 0 ≠ e 0}] e
structure Ord (n : ℕ) (e : Event) (f : Event → ℝ) (c : ℝ) : Prop where
  t : Tendsto (fun z => f z / (z 0 - e 0) ^ n) (nr e) (𝓝 c)

variable {n m l : ℕ} {e : Event} {f g f' g' : Event → ℝ} {a b c d : ℝ}
lemma nr_le (e : Event) : nr e ≤ 𝓝 e := nhdsWithin_le_nhds
lemma nr_ne (e : Event) : ∀ᶠ z in nr e, z 0 - e 0 ≠ 0 := by
  have : ∀ᶠ z in nr e, z ∈ {z : Event | z 0 ≠ e 0} := self_mem_nhdsWithin
  exact this.mono fun z hz => sub_ne_zero.2 hz
lemma s_zero (e : Event) : Tendsto (fun z : Event => z 0 - e 0) (nr e) (𝓝 0) := by
  have : Continuous fun z : Event => z 0 - e 0 := by fun_prop
  have k := this.tendsto e; rw [sub_self] at k; exact k.mono_left (nr_le e)

lemma Ord.congr (h : Ord n e f c) (k : ∀ᶠ z in nr e, f z = g z) : Ord n e g c := ⟨Tendsto.congr' (k.mono fun z hz => by simp only [hz]) h.t⟩
lemma Ord.eq (h : Ord n e f c) (k : ∀ z, f z = g z) : Ord n e g c := (funext k : f = g) ▸ h
lemma Ord.val (h : Ord n e f c) (k : c = d) : Ord n e f d := k ▸ h
lemma Ord.add (h : Ord n e f a) (k : Ord n e g b) : Ord n e (fun z => f z + g z) (a + b) := ⟨(h.t.add k.t).congr fun z => (add_div _ _ _).symm⟩
lemma Ord.sub (h : Ord n e f a) (k : Ord n e g b) : Ord n e (fun z => f z - g z) (a - b) := ⟨(h.t.sub k.t).congr fun z => (sub_div _ _ _).symm⟩
lemma Ord.neg (h : Ord n e f a) : Ord n e (fun z => -f z) (-a) := ⟨h.t.neg.congr fun z => (neg_div _ _).symm⟩
lemma Ord.mul (h : Ord n e f a) (k : Ord m e g b) (hl : n + m = l := by first | rfl | omega) : Ord l e (fun z => f z * g z) (a * b) := by
  subst hl; exact ⟨(h.t.mul k.t).congr fun z => by rw [pow_add, div_mul_div_comm]⟩
lemma Ord.sum {ι : Type*} {s : Finset ι} {f : ι → Event → ℝ} {c : ι → ℝ} (h : ∀ i ∈ s, Ord n e (f i) (c i)) : Ord n e (fun z => ∑ i ∈ s, f i z) (∑ i ∈ s, c i) :=
  ⟨(tendsto_finsetSum s fun i hi => (h i hi).t).congr fun z => (Finset.sum_div _ _ _).symm⟩
lemma Ord.tends (h : Ord 0 e f c) : Tendsto f (nr e) (𝓝 c) := h.t.congr fun z => by rw [pow_zero, div_one]
lemma Ord.of_tends (h : Tendsto f (nr e) (𝓝 c)) : Ord 0 e f c := ⟨h.congr fun z => by rw [pow_zero, div_one]⟩
lemma ord0 (h : ContinuousAt f e) : Ord 0 e f (f e) := .of_tends (h.tendsto.mono_left (nr_le e))
lemma ord_const (r : ℝ) (e : Event) : Ord 0 e (fun _ => r) r := ord0 continuousAt_const
lemma ord_zero (n : ℕ) (e : Event) : Ord n e (fun _ => 0) 0 := ⟨by simp only [zero_div]; exact tendsto_const_nhds⟩
lemma Ord.con (h : Ord n e f a) (r : ℝ) : Ord n e (fun z => r * f z) (r * a) := ⟨(h.t.const_mul r).congr fun z => (mul_div_assoc _ _ _).symm⟩
lemma ord_s (e : Event) : Ord 1 e (fun z => z 0 - e 0) 1 := by
  refine ⟨Tendsto.congr' ?_ tendsto_const_nhds⟩
  filter_upwards [nr_ne e] with z hz; rw [pow_one, div_self hz]
/-- a lower order is zero -/
lemma Ord.down (h : Ord (n + 1) e f c) : Ord n e f 0 := by
  have := h.t.mul (s_zero e); rw [mul_zero] at this
  refine ⟨this.congr' ?_⟩
  filter_upwards [nr_ne e] with z hz; rw [pow_succ]; field_simp
lemma Ord.div (h : Ord n e f a) (k : Ord 0 e g b) (b0 : b ≠ 0) : Ord n e (fun z => f z / g z) (a / b) := ⟨(h.t.div k.tends b0).congr fun z => div_right_comm _ _ _⟩
/-- the way to the slice of e -/
lemma Ord.comp {φ : Event → Event} {e1 : Event} (h : Ord n e1 f c) (k : Tendsto φ (nr e) (𝓝 e1)) (k0 : ∀ᶠ z in nr e, φ z 0 = z 0) (t : e1 0 = e 0) : Ord n e (fun z => f (φ z)) c := by
  have : Tendsto φ (nr e) (nr e1) := tendsto_nhdsWithin_iff.2 ⟨k, by filter_upwards [k0, nr_ne e] with z a b; show φ z 0 ≠ e1 0; rw [a, t]; exact sub_ne_zero.1 b⟩
  refine ⟨(h.t.comp this).congr' ?_⟩
  filter_upwards [k0] with z a; simp only [Function.comp_apply, a, t]
/-- what goes to zero times what stays bounded -/
lemma ord_small (h : Ord 0 e f 0) {C : ℝ} (k : ∀ᶠ z in nr e, |g z| ≤ C * |z 0 - e 0| ^ n) : Ord n e (fun z => f z * g z) 0 := by
  have b : ∀ᶠ z in nr e, |g z / (z 0 - e 0) ^ n| ≤ C := by
    filter_upwards [k, nr_ne e] with z a b
    rw [abs_div, abs_pow, div_le_iff₀ (by positivity)]; exact a
  have := (h.tends).zero_mul_isBoundedUnder_le (g := fun z => g z / (z 0 - e 0) ^ n) ⟨C, by simpa [eventually_map] using b⟩
  exact ⟨this.congr fun z => (mul_div_assoc _ _ _).symm⟩
lemma Ord.bound (h : Ord n e f c) : ∀ᶠ z in nr e, |f z| ≤ (|c| + 1) * |z 0 - e 0| ^ n := by
  have : ∀ᶠ z in nr e, |f z / (z 0 - e 0) ^ n| < |c| + 1 := (h.t.abs).eventually_lt_const (by linarith)
  filter_upwards [this, nr_ne e] with z a b
  rw [abs_div, abs_pow, div_lt_iff₀ (by positivity)] at a; exact a.le

/-! ### the slice next to it -/
lemma hold_t (e : Event) : Tendsto (hold (e 0)) (nr e) (𝓝 e) := by
  have := (hold_cd (e 0)).continuous.tendsto e; rw [hold_self] at this; exact this.mono_left (nr_le e)
lemma hold_add (t : ℝ) (z : Event) : hold t z + (z 0 - t) • (Pi.single 0 1 : Event) = z := by
  funext c; refine Fin.cases ?_ (fun i => ?_) c <;> simp [hold]
lemma sub_hold (t : ℝ) (z : Event) : z - hold t z = (z 0 - t) • (Pi.single 0 1 : Event) := by rw [sub_eq_iff_eq_add, add_comm]; exact (hold_add t z).symm
lemma one_norm : ‖(Pi.single 0 1 : Event)‖ = 1 := by rw [Pi.norm_single, norm_one]
/-- zero on the slice: the rate is the slope in time -/
lemma ord1 (h : ContDiffAt ℝ 1 f e) (z0 : ∀ z, z 0 = e 0 → f z = 0) : Ord 1 e f (D 0 f e) := by
  have s : HasStrictFDerivAt f (fderiv ℝ f e) e := h.hasStrictFDerivAt (by simp)
  have l := s.isLittleO.comp_tendsto ((tendsto_id.mono_left (nr_le e)).prodMk_nhds (hold_t e))
  have l2 : (fun z : Event => f z - (z 0 - e 0) * D 0 f e) =o[nr e] fun z => z 0 - e 0 := by
    refine (l.congr_left fun z => ?_).trans_isBigO (Asymptotics.IsBigO.of_bound 1 (Eventually.of_forall fun z => ?_))
    · have q := sub_hold (e 0) z
      simp only [Function.comp_apply, id]; rw [q, z0 (hold (e 0) z) rfl, map_smul, sub_zero]; rfl
    · have q := sub_hold (e 0) z
      simp only [Function.comp_apply, id]; rw [q, norm_smul, one_mul, one_norm, mul_one]
  have := l2.tendsto_div_nhds_zero.add_const (D 0 f e)
  rw [zero_add] at this
  refine ⟨Tendsto.congr' ?_ this⟩
  filter_upwards [nr_ne e] with z hz; rw [pow_one]; field_simp; ring
/-- second order, where the first is taken off -/
lemma ord2 (h : ContDiffAt ℝ 2 f e) : Ord 2 e (fun z => f z - f (hold (e 0) z) - (z 0 - e 0) * D 0 f (hold (e 0) z)) (D 0 (D 0 f) e / 2) := by
  have t := tay h (Pi.single 0 1)
  have k : Tendsto (fun z : Event => (hold (e 0) z, z 0 - e 0)) (nr e) (𝓝 e ×ˢ 𝓝[≠] 0) :=
    (hold_t e).prodMk (tendsto_nhdsWithin_iff.2 ⟨s_zero e, nr_ne e⟩)
  have v : D 0 (D 0 f) e = fderiv ℝ (fderiv ℝ f) e (Pi.single 0 1) (Pi.single 0 1) := by
    have d : DifferentiableAt ℝ (fderiv ℝ f) e := (h.fderiv_right (m := 1) (by norm_num)).differentiableAt (by simp)
    unfold D; rw [fderiv_clm_apply d (differentiableAt_const _)]; simp
  rw [v]; refine ⟨(t.comp k).congr fun z => ?_⟩
  simp only [Function.comp_apply, hold_add]; rfl
/-- second order, zero on the slice with its slope in time: only the slope need have a slope -/
lemma ord2' (hf : ∀ᶠ z in 𝓝 e, DifferentiableAt ℝ f z) (h : ContDiffAt ℝ 1 (D 0 f) e) (z0 : ∀ z, z 0 = e 0 → f z = 0) (z1 : ∀ z, z 0 = e 0 → D 0 f z = 0) : Ord 2 e f (D 0 (D 0 f) e / 2) := by
  have o := (ord1 h z1).t
  set κ := D 0 (D 0 f) e
  refine ⟨?_⟩
  rw [Metric.tendsto_nhds] at o ⊢
  intro ε hε
  have o' := o (ε / 2) (half_pos hε)
  rw [nr, eventually_nhdsWithin_iff] at o'
  obtain ⟨δ, δ0, hδ⟩ := Metric.eventually_nhds_iff_ball.1 (o'.and hf)
  have near : ∀ᶠ z in nr e, z ∈ Metric.ball e (δ / 2) := nr_le e (Metric.ball_mem_nhds e (half_pos δ0))
  have near' : ∀ᶠ z in nr e, hold (e 0) z ∈ Metric.ball e (δ / 2) := (hold_t e).eventually (Metric.ball_mem_nhds e (half_pos δ0))
  filter_upwards [near, near', nr_ne e] with z hz hz' ne
  set s := z 0 - e 0
  let p : ℝ → Event := fun r => hold (e 0) z + r • (Pi.single 0 1 : Event)
  have p0 : ∀ r, p r 0 - e 0 = r := fun r => by simp [p, hold]
  have inb : ∀ r, |r| ≤ |s| → p r ∈ Metric.ball e δ := fun r hr => by
    have a : dist (p r) (hold (e 0) z) ≤ |s| := by simp only [p, dist_eq_norm, add_sub_cancel_left, norm_smul, one_norm, mul_one]; exact hr
    have b : |s| < δ / 2 := by
      have := (dist_le_pi_dist z e 0).trans_lt (Metric.mem_ball.1 hz); rwa [Real.dist_eq] at this
    have := (dist_triangle (p r) (hold (e 0) z) e).trans_lt (add_lt_add_of_le_of_lt a (Metric.mem_ball.1 hz')); rw [Metric.mem_ball]; linarith
  have dφ : ∀ r, |r| ≤ |s| → HasDerivAt (fun r => f (p r) - κ * r ^ 2 / 2) (D 0 f (p r) - κ * r) r := fun r hr => by
    have l : HasDerivAt p (Pi.single 0 1) r := by simpa [p] using ((hasDerivAt_id r).smul_const (Pi.single 0 1 : Event)).const_add (hold (e 0) z)
    have x := (hδ _ (inb r hr)).2.hasFDerivAt.comp_hasDerivAt r l
    exact (x.sub ((((hasDerivAt_id r).fun_pow 2).const_mul κ).div_const 2)).congr_deriv (by simp [D]; ring)
  have bd : ∀ r, |r| ≤ |s| → ‖D 0 f (p r) - κ * r‖ ≤ ε / 2 * |s| := fun r hr => by
    by_cases r0 : r = 0
    · subst r0; rw [z1 (p 0) (by have := p0 0; linarith)]; simp; positivity
    · have x := (hδ _ (inb r hr)).1 (by show p r 0 ≠ e 0; have := p0 r; intro q; rw [q, sub_self] at this; exact r0 this.symm)
      rw [p0, pow_one, Real.dist_eq] at x
      have y : D 0 f (p r) - κ * r = (D 0 f (p r) / r - κ) * r := by field_simp
      rw [y, norm_mul, Real.norm_eq_abs, Real.norm_eq_abs]; exact mul_le_mul x.le hr (abs_nonneg _) (half_pos hε).le
  have mv := Convex.norm_image_sub_le_of_norm_hasDerivWithin_le (C := ε / 2 * |s|) (s := Metric.closedBall 0 |s|) (x := 0) (y := s)
    (fun r hr => (dφ r (by simpa using hr)).hasDerivWithinAt) (fun r hr => bd r (by simpa using hr)) (convex_closedBall _ _) (Metric.mem_closedBall_self (abs_nonneg _)) (by simp)
  have ps : p s = z := hold_add _ _
  rw [ps, z0 (p 0) (by have := p0 0; linarith)] at mv
  simp only [ne_eq, OfNat.ofNat_ne_zero, not_false_eq_true, zero_pow, mul_zero, zero_div, sub_zero, Real.norm_eq_abs] at mv
  have s2 : 0 < |s| := abs_pos.2 ne
  have e1 : f z / s ^ 2 - κ / 2 = (f z - κ * s ^ 2 / 2) / s ^ 2 := by field_simp
  rw [Real.dist_eq, e1, abs_div, abs_of_pos (by positivity : 0 < s ^ 2), div_lt_iff₀ (by positivity)]
  have := sq_abs s; nlinarith [pow_pos s2 2]
end LCC13.Lim
