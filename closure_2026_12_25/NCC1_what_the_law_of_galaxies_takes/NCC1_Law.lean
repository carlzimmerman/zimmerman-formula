import NCC1_Reduce
/-! G1 and G2: push = pull, and what the ordinary matter alone makes up, in every exact round galaxy. -/
open MeasureTheory Set Filter Topology
namespace NCC1

/-! ### the field's energy -/
section
variable {Q : ℝ → ℝ} (hQ : Fluid Q)
include hQ

lemma Q_int {s : ℝ} (hs : 0 ≤ s) : IntervalIntegrable Q volume 0 s := by
  rw [intervalIntegrable_iff_integrableOn_Ioc_of_le hs]
  have m : AEStronglyMeasurable Q (volume.restrict (Ioc 0 s)) := (hQ.cont.mono fun x hx => hx.1).aestronglyMeasurable measurableSet_Ioc
  refine Integrable.of_bound m (Q s) ((ae_restrict_iff' measurableSet_Ioc).2 (ae_of_all _ fun x hx => ?_))
  rw [Real.norm_of_nonneg (hQ.nonneg x hx.1)]
  exact hQ.mono hx.1 (lt_of_lt_of_le hx.1 hx.2) hx.2

lemma en_step {a b : ℝ} (ha : 0 < a) (hb : 0 < b) : 0 ≤ en Q b - en Q a - a * (Q b - Q a) ∧ en Q b - en Q a - a * (Q b - Q a) ≤ |b - a| * |Q b - Q a| := by
  have ia := Q_int hQ ha.le
  have ib := Q_int hQ hb.le
  have iab : IntervalIntegrable Q volume a b := ia.symm.trans ib
  have e : (∫ z in (0 : ℝ)..b, Q z) = (∫ z in (0 : ℝ)..a, Q z) + ∫ z in a..b, Q z := (intervalIntegral.integral_add_adjacent_intervals ia iab).symm
  have E : en Q b - en Q a - a * (Q b - Q a) = (b - a) * Q b - ∫ z in a..b, Q z := by unfold en; rw [e]; ring
  rw [E]
  rcases le_total a b with h | h
  · have q : Q a ≤ Q b := hQ.mono ha hb h
    have l : (b - a) * Q a ≤ ∫ z in a..b, Q z := by
      have := intervalIntegral.integral_mono_on h (intervalIntegrable_const (c := Q a)) iab fun x hx => hQ.mono ha (lt_of_lt_of_le ha hx.1) hx.1
      simpa using this
    have k : ∫ z in a..b, Q z ≤ (b - a) * Q b := by
      have := intervalIntegral.integral_mono_on h iab (intervalIntegrable_const (c := Q b)) fun x hx => hQ.mono (lt_of_lt_of_le ha hx.1) hb hx.2
      simpa using this
    rw [abs_of_nonneg (sub_nonneg.2 h), abs_of_nonneg (sub_nonneg.2 q)]
    constructor <;> nlinarith
  · have q : Q b ≤ Q a := hQ.mono hb ha h
    have l : (a - b) * Q b ≤ ∫ z in b..a, Q z := by
      have := intervalIntegral.integral_mono_on h (intervalIntegrable_const (c := Q b)) iab.symm fun x hx => hQ.mono hb (lt_of_lt_of_le hb hx.1) hx.1
      simpa using this
    have k : ∫ z in b..a, Q z ≤ (a - b) * Q a := by
      have := intervalIntegral.integral_mono_on h iab.symm (intervalIntegrable_const (c := Q a)) fun x hx => hQ.mono (lt_of_lt_of_le hb hx.1) ha hx.2
      simpa using this
    rw [intervalIntegral.integral_symm b a, abs_of_nonpos (sub_nonpos.2 h), abs_of_nonpos (sub_nonpos.2 q)]
    constructor <;> nlinarith

lemma en_range {s : ℝ} (hs : 0 < s) : 0 ≤ en Q s ∧ en Q s ≤ s * Q s := by
  have i := Q_int hQ hs.le
  have k : ∫ z in (0 : ℝ)..s, Q z ≤ s * Q s := by
    have := intervalIntegral.integral_mono_on_of_le_Ioo hs.le i (intervalIntegrable_const (c := Q s)) fun x hx => hQ.mono hx.1 hs hx.2.le
    simpa using this
  have l : 0 ≤ ∫ z in (0 : ℝ)..s, Q z := by
    have := intervalIntegral.integral_mono_on_of_le_Ioo hs.le (intervalIntegrable_const (c := (0 : ℝ))) i fun x hx => hQ.nonneg x hx.1
    simpa using this
  unfold en; constructor <;> linarith

/-- the energy's slope along any path is the push times the slope of the flux -/
lemma en_slope {E : ℝ → ℝ} {r q' : ℝ} (hE : ContinuousAt E r) (h0 : 0 < E r) (hq : HasDerivAt (fun s => Q (E s)) q' r) : HasDerivAt (fun s => en Q (E s)) (E r * q') r := by
  rw [hasDerivAt_iff_isLittleO] at hq ⊢
  have o1 : (fun s => E r * (Q (E s) - Q (E r) - (s - r) • q')) =o[𝓝 r] fun s => s - r := hq.const_mul_left (E r)
  have o2 : (fun s => en Q (E s) - en Q (E r) - E r * (Q (E s) - Q (E r))) =o[𝓝 r] fun s => s - r := by
    have b1 : (fun s => Q (E s) - Q (E r)) =O[𝓝 r] fun s => s - r := by
      have := hq.isBigO.add ((Asymptotics.isBigO_refl (fun s : ℝ => s - r) (𝓝 r)).const_mul_left q')
      refine this.congr_left fun s => ?_
      simp only [smul_eq_mul]; ring
    have b2 : (fun s => E s - E r) =o[𝓝 r] fun _ => (1 : ℝ) := by
      rw [Asymptotics.isLittleO_one_iff]; simpa using (hE.tendsto.sub_const (E r))
    have b3 := b2.mul_isBigO b1
    simp only [one_mul] at b3
    refine Asymptotics.IsBigO.trans_isLittleO (Asymptotics.IsBigO.of_bound 1 ?_) b3
    filter_upwards [hE.eventually (lt_mem_nhds h0)] with s hs
    have := en_step hQ h0 hs
    rw [Real.norm_of_nonneg this.1, one_mul, norm_mul, Real.norm_eq_abs, Real.norm_eq_abs]; exact this.2
  refine (o1.add o2).congr_left fun s => ?_
  simp only [smul_eq_mul]; ring
end

/-! ### what the premises say at r -/
section
variable {G R : ℝ} {Q : ℝ → ℝ} {B : Body} (hG : 0 < G) (hQ : Fluid Q) (h : Galaxy G Q R B)
include hG h

lemma facts {r : ℝ} (hr : r ∈ Ioo 0 R) : Ein3 G Q B r ∧ deriv (fun r => r ^ 2 * Q (B.E r)) r = 4 * Real.pi * G * r ^ 2 * B.A r * B.rc r ∧ B.v r ^ 2 = r * deriv B.N r / B.N r := by
  have hn := fun r hr => (h.pos r hr).1
  have ha := fun r hr => (h.pos r hr).2.1
  have hv := fun r hr => (h.pos r hr).2.2.2.2.2.2
  let x : Event := ![0, r, Real.pi / 2, 0]
  have x1 : x 1 = r := rfl
  have x2 : x 2 ∈ Ioo 0 Real.pi := by
    have := Real.pi_pos
    exact ⟨show (0 : ℝ) < Real.pi / 2 by linarith, show Real.pi / 2 < Real.pi by linarith⟩
  have x1' : x 1 ∈ Ioo 0 R := by rw [x1]; exact hr
  refine ⟨?_, ?_, (fall_iff h.N_smooth h.A_smooth hn ha hv hr).1 (h.fall r hr)⟩
  · have := (einstein_iff hG h.N_smooth h.A_smooth hn ha hv x1' x2).1 (h.einstein x x1' x2)
    rwa [x1] at this
  · have := (source_iff hG hn ha h.flux_smooth x1' x2).1 (h.source x x1' x2)
    rwa [x1] at this

/-- Einstein's equations at r without fractions: nu = N'/N, ka = N''/N, al = A'/A, y = 1/A^2 -/
lemma plain {r : ℝ} (hr : r ∈ Ioo 0 R) :
    (1 - 1 / B.A r ^ 2) + 2 * r * (deriv B.A r / B.A r) * (1 / B.A r ^ 2) = r ^ 2 * (8 * Real.pi * G * (B.rs r / (1 - B.v r ^ 2) + (1 + B.u r) * B.rc r) + 2 * en Q (B.E r)) ∧
    2 * r * (deriv B.N r / B.N r) * (1 / B.A r ^ 2) - (1 - 1 / B.A r ^ 2) = -(2 * r ^ 2 * en Q (B.E r)) ∧
    (r * (deriv (deriv B.N) r / B.N r) - r * (deriv B.N r / B.N r) * (deriv B.A r / B.A r) + deriv B.N r / B.N r - deriv B.A r / B.A r) * (1 / B.A r ^ 2) =
      r * (2 * (∫ z in (0 : ℝ)..B.E r, Q z) + 4 * Real.pi * G * (B.rs r / (1 - B.v r ^ 2)) * B.v r ^ 2) := by
  obtain ⟨⟨e1, e2, e3⟩, _, _⟩ := facts hG h hr
  have n0 := (h.pos r hr).1.ne'
  have a0 := (h.pos r hr).2.1.ne'
  have r0 := hr.1.ne'
  refine ⟨?_, ?_, ?_⟩
  · rw [← e1]; field_simp
  · have : -(2 * r ^ 2 * en Q (B.E r)) = r ^ 2 * -(2 * en Q (B.E r)) := by ring
    rw [this, ← e2]; field_simp
  · have : 4 * Real.pi * G * (B.rs r / (1 - B.v r ^ 2)) * B.v r ^ 2 = 4 * Real.pi * G * (B.rs r * B.v r ^ 2 / (1 - B.v r ^ 2)) := by ring
    rw [this, ← e3]; field_simp

include hQ in
theorem push_pull {r : ℝ} (hr : r ∈ Ioo 0 R) (hc : 0 < B.rc r) : (1 + B.u r) * B.pull r = B.E r := by
  have n0 := (h.pos r hr).1.ne'
  have a0 := (h.pos r hr).2.1.ne'
  have r0 := hr.1.ne'
  have e0 := (h.pos r hr).2.2.1
  have near : ∀ᶠ s in 𝓝 r, s ∈ Ioo 0 R := isOpen_Ioo.mem_nhds hr
  have dN := (N_diff h.N_smooth hr).hasDerivAt
  have dN1 := N1_diff h.N_smooth hr
  have dA := (A_diff h.A_smooth hr).hasDerivAt
  have dq : HasDerivAt (fun s => Q (B.E s)) (deriv (fun s => Q (B.E s)) r) r := ((h.flux_smooth.contDiffAt near).differentiableAt (by simp)).hasDerivAt
  have de := en_slope hQ (h.E_cont.continuousAt near) e0 dq
  have dy : HasDerivAt (fun s => 1 / B.A s ^ 2) (-(2 * (deriv B.A r / B.A r) * (1 / B.A r ^ 2))) r := by
    have := (hasDerivAt_const r (1 : ℝ)).fun_div (dA.fun_pow 2) (pow_ne_zero 2 a0)
    refine this.congr_deriv ?_
    field_simp; ring
  have dnu : HasDerivAt (fun s => deriv B.N s / B.N s) (deriv (deriv B.N) r / B.N r - (deriv B.N r / B.N r) ^ 2) r := by
    refine (dN1.fun_div dN n0).congr_deriv ?_
    field_simp
  -- the equation along the radius holds at every s, so its slope is nothing
  have d1 := (((hasDerivAt_id' r).const_mul 2).fun_mul dnu).fun_mul dy
  have d2 := (hasDerivAt_const r (1 : ℝ)).fun_sub dy
  have d3 := (((hasDerivAt_id' r).fun_pow 2).const_mul 2).fun_mul de
  have dF := (d1.fun_sub d2).fun_add d3
  have z : (fun s => 2 * s * (deriv B.N s / B.N s) * (1 / B.A s ^ 2) - (1 - 1 / B.A s ^ 2) + 2 * s ^ 2 * en Q (B.E s)) =ᶠ[𝓝 r] fun _ => 0 := by
    filter_upwards [near] with s hs
    rw [(plain hG h hs).2.1]; ring
  have F0 := (dF.congr_of_eventuallyEq z.symm).unique (hasDerivAt_const r (0 : ℝ))
  have src : 2 * r * Q (B.E r) + r ^ 2 * deriv (fun s => Q (B.E s)) r = 4 * Real.pi * G * r ^ 2 * B.A r * B.rc r := by
    rw [← (facts hG h hr).2.1, (((hasDerivAt_id' r).fun_pow 2).fun_mul dq).deriv]; simp
  obtain ⟨p1, p2, p3⟩ := plain hG h hr
  have pv := (facts hG h hr).2.2
  have pv' : B.v r ^ 2 = r * (deriv B.N r / B.N r) := by rw [pv]; ring
  have pe : en Q (B.E r) = B.E r * Q (B.E r) - ∫ z in (0 : ℝ)..B.E r, Q z := rfl
  have key : 8 * Real.pi * G * r ^ 2 * B.rc r * (B.E r * B.A r - (deriv B.N r / B.N r) * (1 + B.u r)) = 0 := by
    simp only [Nat.cast_ofNat, Nat.add_one_sub_one, pow_one, mul_one] at F0
    generalize (∫ z in (0 : ℝ)..B.E r, Q z) = I at *
    generalize deriv (fun s => Q (B.E s)) r = q1 at *
    generalize Q (B.E r) = q at *
    generalize en Q (B.E r) = e at *
    generalize B.E r = E at *
    generalize B.rs r / (1 - B.v r ^ 2) = sg at *
    generalize B.v r ^ 2 = v2 at *
    generalize deriv B.N r / B.N r = nu at *
    generalize deriv (deriv B.N) r / B.N r = ka at *
    generalize deriv B.A r / B.A r = al at *
    generalize 1 / B.A r ^ 2 = y at *
    generalize B.A r = a at *
    generalize B.u r = u at *
    generalize B.rc r = rc at *
    subst pe pv'
    linear_combination F0 - 2 * p3 + nu * p1 + nu * p2 - 2 * E * src
  have k0 : 8 * Real.pi * G * r ^ 2 * B.rc r ≠ 0 := by have := Real.pi_pos; have := hr.1; positivity
  have fin := (mul_eq_zero.1 key).resolve_left k0
  unfold Body.pull
  field_simp at fin ⊢
  linarith

theorem g1a {r : ℝ} (hr : r ∈ Ioo 0 R) : B.v r ^ 2 = r * B.A r * B.pull r := by
  have n0 := (h.pos r hr).1.ne'
  have a0 := (h.pos r hr).2.1.ne'
  rw [(facts hG h hr).2.2, Body.pull]; field_simp
end

theorem g1 : G1 := fun _ _ _ _ hG hQ h _ hr => ⟨g1a hG h hr, push_pull hG hQ h hr⟩
end NCC1
