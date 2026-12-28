import LCC13_Eqs3
import LCC13_A2
/-! THE PUSH'S RULE UNDER A COMMON SCALE. If threshold and flux are both made lam times as large (lam at least 1), the push does not get smaller. So the energy the push stores, less what it gives when it is let go, is bounded by what the threshold takes: H + d dW/dd >= eps/(1+eps) W. The whole rule is used, not only its first stretch. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC21
open LCC1 LCC2 LCC3
open LCC13 (Wr Wr_c1)

/-- the action's numbers with the threshold d -/
noncomputable def pr (c : Par) {d : ℝ} (hd : 0 < d) : Par := { c with D0 := d, h0 := hd }

lemma push_scale {d eps D l : ℝ} (hd : 0 < d) (he : 0 < eps) (h1 : 1 ≤ l) : (1 + (l - 1) * (eps / (1 + eps))) * push d eps D ≤ push (l * d) eps (l * D) := by
  have l0 : 0 < l := by linarith
  obtain ⟨a, b, f⟩ := push_spec hd he D
  obtain ⟨a', b', f'⟩ := push_spec (mul_pos l0 hd) he (l * D)
  generalize push d eps D = E at *; generalize push (l * d) eps (l * D) = E' at *
  have k0 : 0 ≤ eps / (1 + eps) := by positivity
  have k1 : eps / (1 + eps) ≤ 1 := by rw [div_le_one (by linarith)]; linarith
  have k2 : (1 + eps) * (eps / (1 + eps)) = eps := by field_simp
  generalize eps / (1 + eps) = κ at *
  rcases a.eq_or_lt with z | z
  · rw [← z, mul_zero]; exact a'
  by_contra bad
  push Not at bad
  have u0 : 0 ≤ (l - 1) * E := mul_nonneg (by linarith) z.le
  have u1 : 0 ≤ (l - 1) * E * κ := mul_nonneg u0 k0
  have u2 : (l - 1) * E * κ ≤ (l - 1) * E := mul_le_of_le_one_right u0 k1
  have u3 : (1 + eps) * ((l - 1) * E * κ) = (l - 1) * E * eps := by linear_combination ((l - 1) * E) * k2
  set y := (1 + (l - 1) * κ) * E with hy
  have ye : y = E + (l - 1) * E * κ := by rw [hy]; ring
  have sh : y / (1 + y) ≤ E / (1 + E) + (y - E) := by
    have y0 : 0 < 1 + y := by linarith
    have E0 : 0 < 1 + E := by linarith
    have q : y / (1 + y) - E / (1 + E) = (y - E) / ((1 + y) * (1 + E)) := by field_simp; ring
    have r : (y - E) / ((1 + y) * (1 + E)) ≤ y - E := div_le_self (by linarith) (by nlinarith)
    linarith
  have m1 := le_max_left d (E / (1 + E)); have m2 := le_max_right d (E / (1 + E))
  have m3 : l * d ≤ l * max d (E / (1 + E)) := mul_le_mul_of_nonneg_left m1 l0.le
  have m4 : max d (E / (1 + E)) ≤ l * max d (E / (1 + E)) := le_mul_of_one_le_left (hd.le.trans m1) h1
  have fy : flux (l * d) eps y ≤ l * D := by
    rw [f z]; unfold flux
    have A1 : l * d + eps * y ≤ l * (max d (E / (1 + E)) + eps * E) := by have := mul_le_mul_of_nonneg_left u2 he.le; rw [ye]; linarith
    have A2 : y / (1 + y) + eps * y ≤ l * (max d (E / (1 + E)) + eps * E) := by rw [ye] at sh ⊢; linarith
    rcases max_cases (l * d) (y / (1 + y)) with ⟨h, _⟩ | ⟨h, _⟩ <;> rw [h] <;> linarith
  have g := flux_gap (D0 := l * d) (eps := eps) a' bad.le
  rcases a'.eq_or_lt with t | t
  · have h := b' t.symm
    have : d + eps * E ≤ D := by rw [f z]; unfold flux; linarith
    have := mul_le_mul_of_nonneg_left this l0.le
    nlinarith [mul_pos l0 (mul_pos he z)]
  · have h := f' t
    have := mul_pos he (sub_pos.2 bad); linarith
lemma push_anti {d d' eps D : ℝ} (hd : 0 < d) (he : 0 < eps) (h : d ≤ d') : push d' eps D ≤ push d eps D := by
  obtain ⟨a, b, f⟩ := push_spec hd he D
  obtain ⟨a', b', f'⟩ := push_spec (hd.trans_le h) he D
  generalize push d eps D = E at *; generalize push d' eps D = E' at *
  by_contra bad
  push Not at bad
  have z := a.trans_lt bad
  have e := f' z
  have p := mul_pos he (sub_pos.2 bad)
  have low : d' + eps * E' ≤ flux d' eps E' := by unfold flux; linarith [le_max_left d' (E' / (1 + E'))]
  have mon : flux d eps E' ≤ flux d' eps E' := by unfold flux; linarith [max_le_max_right (E' / (1 + E')) h]
  rcases a.eq_or_lt with t | t
  · have := b t.symm; have := mul_pos he z; linarith
  · have := f t; have := flux_gap (D0 := d) (eps := eps) a bad.le; linarith

section
variable (c : Par) {d p : ℝ} (hd : 0 < d) (hp : 0 ≤ p)
lemma Wr_int (x : ℝ) (hx : 0 < x) : Continuous fun s => c.a0 * push x c.eps (4 * Real.pi * c.G * s / c.a0) := (pr c hx).slope_cont
include hd hp
lemma Wr_scale {l : ℝ} (h1 : 1 ≤ l) : l * (1 + (l - 1) * (c.eps / (1 + c.eps))) * Wr c d p ≤ Wr c (l * d) (l * p) := by
  have l0 : 0 < l := by linarith
  have e : Wr c (l * d) (l * p) = l * ∫ s in (0 : ℝ)..p, c.a0 * push (l * d) c.eps (4 * Real.pi * c.G * (l * s) / c.a0) := by
    have := intervalIntegral.mul_integral_comp_mul_left (a := 0) (b := p) (f := fun s => c.a0 * push (l * d) c.eps (4 * Real.pi * c.G * s / c.a0)) l
    rw [mul_zero] at this; exact this.symm
  rw [e, mul_assoc]; refine mul_le_mul_of_nonneg_left ?_ l0.le
  unfold Wr; rw [← intervalIntegral.integral_const_mul]
  refine intervalIntegral.integral_mono_on hp (((Wr_int c d hd).const_mul _).intervalIntegrable _ _) (((Wr_int c _ (mul_pos l0 hd)).comp (continuous_const.mul continuous_id)).intervalIntegrable _ _) fun s _ => ?_
  have := mul_le_mul_of_nonneg_left (push_scale (D := 4 * Real.pi * c.G * s / c.a0) hd c.he h1) c.ha.le
  rw [show 4 * Real.pi * c.G * (l * s) / c.a0 = l * (4 * Real.pi * c.G * s / c.a0) by ring]; linarith
lemma Wr_anti {d' : ℝ} (h : d ≤ d') : Wr c d' p ≤ Wr c d p :=
  intervalIntegral.integral_mono_on hp ((Wr_int c d' (hd.trans_le h)).intervalIntegrable _ _) ((Wr_int c d hd).intervalIntegrable _ _) fun _ _ => mul_le_mul_of_nonneg_left (push_anti hd c.he h) c.ha.le
omit hd hp in
lemma one_side {h : ℝ → ℝ} {h' a : ℝ} (d : HasDerivAt h h' a) (m : ∀ x, a ≤ x → h a ≤ h x) : 0 ≤ h' := by
  refine ge_of_tendsto d.tendsto_slope_zero_right ?_
  filter_upwards [self_mem_nhdsWithin] with x hx
  have : (0 : ℝ) < x := hx
  exact mul_nonneg (inv_nonneg.2 this.le) (sub_nonneg.2 (m _ (by linarith)))
/-- THE PRICE OF A PUSH, at one place: g is how the energy feels the threshold -/
theorem price : deriv (fun x => Wr c x p) d ≤ 0 ∧ (1 + c.eps / (1 + c.eps)) * Wr c d p ≤ d * deriv (fun x => Wr c x p) d + p * (pr c hd).slope p := by
  have F := ((Wr_c1 c hd p).differentiableAt (by simp)).hasFDerivAt
  set L := fderiv ℝ (fun z : ℝ × ℝ => Wr c z.1 z.2) (d, p)
  have l1 : HasDerivAt (fun x => Wr c x p) (L (1, 0)) d := F.comp_hasDerivAt (f := fun x : ℝ => (x, p)) d ((hasDerivAt_id d).prodMk (hasDerivAt_const d p))
  have l2 : HasDerivAt (fun q => Wr c d q) (L (0, 1)) p := F.comp_hasDerivAt (f := fun q : ℝ => (d, q)) p ((hasDerivAt_const p d).prodMk (hasDerivAt_id p))
  have s2 : L (0, 1) = (pr c hd).slope p := l2.unique ((pr c hd).W_deriv p)
  have l3 : HasDerivAt (fun l => Wr c (l * d) (l * p)) (L (d, p)) 1 := by
    have F' : HasFDerivAt (fun z : ℝ × ℝ => Wr c z.1 z.2) L ((fun l : ℝ => (l * d, l * p)) 1) := by simpa using F
    exact (F'.comp_hasDerivAt (f := fun l : ℝ => (l * d, l * p)) 1 (((hasDerivAt_id (1 : ℝ)).mul_const d).prodMk ((hasDerivAt_id (1 : ℝ)).mul_const p))).congr_deriv (by simp)
  have s3 : L (d, p) = d * L (1, 0) + p * L (0, 1) := by
    rw [show ((d, p) : ℝ × ℝ) = d • (1, 0) + p • (0, 1) by simp, map_add, map_smul, map_smul]; rfl
  rw [l1.deriv]
  constructor
  · have := one_side l1.fun_neg fun x hx => neg_le_neg (Wr_anti c hd hp hx); linarith
  · set κ := c.eps / (1 + c.eps)
    have q : HasDerivAt (fun l : ℝ => l * (1 + (l - 1) * κ) * Wr c d p) ((1 + κ) * Wr c d p) 1 := by
      have := ((hasDerivAt_id (1 : ℝ)).fun_mul ((((hasDerivAt_id (1 : ℝ)).sub_const 1).mul_const κ).const_add 1)).mul_const (Wr c d p)
      exact this.congr_deriv (by simp)
    have := one_side (l3.fun_sub q) fun l hl => by have := Wr_scale c hd hp hl; simp only [one_mul, sub_self, zero_mul, add_zero]; linarith
    rw [s3, s2] at this; linarith
omit hp in
lemma price_d (p : ℝ) : DifferentiableAt ℝ (fun x => Wr c x p) d :=
  (((Wr_c1 c hd p).differentiableAt (by simp)).hasFDerivAt.comp_hasDerivAt (f := fun x : ℝ => (x, p)) d ((hasDerivAt_id d).prodMk (hasDerivAt_const d p))).differentiableAt
omit hp in
/-- and it changes without jumps with the flux -/
lemma price_cont : Continuous fun p => deriv (fun x => Wr c x p) d := by
  have e : (fun p => deriv (fun x => Wr c x p) d) = fun p => fderiv ℝ (fun z : ℝ × ℝ => Wr c z.1 z.2) (d, p) (1, 0) := funext fun p =>
    (((Wr_c1 c hd p).differentiableAt (by simp)).hasFDerivAt.comp_hasDerivAt (f := fun x : ℝ => (x, p)) d ((hasDerivAt_id d).prodMk (hasDerivAt_const d p))).deriv
  rw [e]
  refine continuous_iff_continuousAt.2 fun p => ?_
  have a : ContinuousAt (fderiv ℝ fun z : ℝ × ℝ => Wr c z.1 z.2) (d, p) := ((Wr_c1 c hd p).fderiv_right (m := 0) (by norm_num)).continuousAt
  exact (ContinuousAt.comp (f := fun p : ℝ => (d, p)) a (by fun_prop)).clm_apply continuousAt_const
end
end LCC21
