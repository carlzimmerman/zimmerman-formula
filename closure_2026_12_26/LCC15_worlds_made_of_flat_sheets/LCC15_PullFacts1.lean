import LCC15_Pull
/-! Tools for the push when flux and threshold both move. The first part repeats private lemmas of LCC13_Law (they cannot be used from outside). The end: the energy's slope in the threshold, written out. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC15.Aux
open LCC1 LCC2 LCC3 LCC13

/-- a higher threshold lets less push through, and never less by more than its own rise over eps -/
lemma thr_step {eps d d' D E E' : ℝ} (he : 0 < eps) (h : Push d eps D E) (h' : Push d' eps D E') (hd : d ≤ d') : E' ≤ E ∧ eps * (E - E') ≤ d' - d := by
  obtain ⟨a, b, f⟩ := h
  obtain ⟨a', b', f'⟩ := h'
  have low : ∀ x y : ℝ, x + eps * y ≤ flux x eps y := fun x y => by unfold flux; linarith [le_max_left x (y / (1 + y))]
  have mon : ∀ y, flux d eps y ≤ flux d' eps y := fun y => by unfold flux; linarith [max_le_max_right (y / (1 + y)) hd]
  have up : ∀ y, flux d' eps y ≤ flux d eps y + (d' - d) := fun y => by
    have : max d' (y / (1 + y)) ≤ max d (y / (1 + y)) + (d' - d) := max_le (by linarith [le_max_left d (y / (1 + y))]) (by linarith [le_max_right d (y / (1 + y))])
    unfold flux; linarith
  have h1 : E' ≤ E := by
    by_contra bad
    push Not at bad
    have e := f' (a.trans_lt bad)
    have p := mul_pos he (sub_pos.2 bad)
    rcases a.eq_or_lt with z | z
    · have := b z.symm; have := low d' E'; rw [← z, sub_zero] at p; linarith
    · have := f z; have := flux_gap (D0 := d) (eps := eps) a bad.le; have := mon E'; linarith
  refine ⟨h1, ?_⟩
  rcases a.eq_or_lt with z | z
  · have : E' = 0 := le_antisymm (z ▸ h1) a'
    rw [this, ← z]; linarith
  · have := f z
    rcases a'.eq_or_lt with t | t
    · have := b' t.symm; have := low d E; rw [← t]; linarith
    · have := f' t; have := flux_gap (D0 := d') (eps := eps) a' h1; have := up E; linarith

/-- the push moves little when threshold and flux move little -/
lemma push_near {eps d d' : ℝ} (he : 0 < eps) (hd : 0 < d) (hd' : 0 < d') (D D' : ℝ) : |push d' eps D' - push d eps D| ≤ (|d' - d| + |D' - D|) / eps := by
  rw [le_div_iff₀ he]
  have a := push_spec hd he D
  have b := push_spec hd he D'
  have c := push_spec hd' he D'
  generalize push d eps D = x at *; generalize push d eps D' = y at *; generalize push d' eps D' = z at *
  have h1 : |y - x| * eps ≤ |D' - D| := by
    rcases le_total D D' with h | h
    · obtain ⟨u, v⟩ := push_step he a b h; rw [abs_of_nonneg (sub_nonneg.2 u), abs_of_nonneg (sub_nonneg.2 h)]; linarith
    · obtain ⟨u, v⟩ := push_step he b a h; rw [abs_of_nonpos (sub_nonpos.2 u), abs_of_nonpos (sub_nonpos.2 h)]; linarith
  have h2 : |z - y| * eps ≤ |d' - d| := by
    rcases le_total d d' with h | h
    · obtain ⟨u, v⟩ := thr_step he b c h; rw [abs_of_nonpos (sub_nonpos.2 u), abs_of_nonneg (sub_nonneg.2 h)]; linarith
    · obtain ⟨u, v⟩ := thr_step he c b h; rw [abs_of_nonneg (sub_nonneg.2 u), abs_of_nonpos (sub_nonpos.2 h)]; linarith
  have := mul_le_mul_of_nonneg_right (abs_sub_le z y x) he.le
  linarith

/-- the push has no jumps, threshold and flux moving together -/
lemma push_cont {eps : ℝ} (he : 0 < eps) {q : ℝ × ℝ} (h : 0 < q.1) : ContinuousAt (fun q : ℝ × ℝ => push q.1 eps q.2) q := by
  refine tendsto_iff_norm_sub_tendsto_zero.2 (squeeze_zero' (.of_forall fun _ => norm_nonneg _) (g := fun r => (|r.1 - q.1| + |r.2 - q.2|) / eps) ?_ ?_)
  · filter_upwards [(isOpen_lt continuous_const continuous_fst).mem_nhds h] with r hr using push_near he h hr _ _
  · have : Continuous fun r : ℝ × ℝ => (|r.1 - q.1| + |r.2 - q.2|) / eps := by fun_prop
    simpa using this.tendsto q

/-- up to the threshold there is no push -/
lemma push_low {d eps D : ℝ} (hd : 0 < d) (he : 0 < eps) (h : D ≤ d) : push d eps D = 0 :=
  push_unique he (push_spec hd he D) ⟨le_rfl, fun _ => h, fun x => absurd x (lt_irrefl _)⟩

/-! ### the energy in closed form -/

/-- how much of the push x builds up while its share x/(1+x) is still under the threshold d -/
noncomputable def cut (d x : ℝ) : ℝ := min (x / (1 + x)) d / (1 - min (x / (1 + x)) d)

/-- it is all of x while the share of x is under d; if not, it stops where the share is d -/
lemma cut_spec {d x : ℝ} (hd : 0 < d) (hx : 0 ≤ x) : 0 ≤ cut d x ∧ cut d x ≤ x ∧ (cut d x = x ∧ x / (1 + x) ≤ d ∨ cut d x / (1 + cut d x) = d ∧ d < x / (1 + x)) := by
  have h1 : 0 < 1 + x := by linarith
  unfold cut
  rcases le_or_gt (x / (1 + x)) d with h | h
  · have full : x / (1 + x) / (1 - x / (1 + x)) = x := by
      have : 1 - x / (1 + x) = 1 / (1 + x) := by field_simp; ring
      rw [this]; field_simp
    rw [min_eq_left h, full]; exact ⟨hx, le_rfl, .inl ⟨rfl, h⟩⟩
  · have s1 : x / (1 + x) < 1 := by rw [div_lt_one h1]; linarith
    have d1 : 0 < 1 - d := by linarith
    rw [min_eq_right h.le]
    refine ⟨by positivity, ?_, .inr ⟨?_, h⟩⟩
    · rw [lt_div_iff₀ h1] at h; rw [div_le_iff₀ d1]; linarith
    · have : 1 + d / (1 - d) = 1 / (1 - d) := by field_simp; ring
      rw [this]; field_simp

/-- of no push, nothing -/
lemma cut_zero {d : ℝ} (hd : 0 < d) : cut d 0 = 0 := le_antisymm (cut_spec hd le_rfl).2.1 (cut_spec hd le_rfl).1

/-- it has no jumps -/
lemma cut_cont {q : ℝ × ℝ} (h : 0 ≤ q.2) : ContinuousAt (fun q : ℝ × ℝ => cut q.1 q.2) q := by
  have h1 : 0 < 1 + q.2 := by linarith
  have s1 : q.2 / (1 + q.2) < 1 := by rw [div_lt_one h1]; linarith
  have m : ContinuousAt (fun q : ℝ × ℝ => min (q.2 / (1 + q.2)) q.1) q := (continuousAt_snd.div (continuousAt_const.add continuousAt_snd) h1.ne').min continuousAt_fst
  exact m.div (continuousAt_const.sub m) (sub_pos.2 ((min_le_left _ _).trans_lt s1)).ne'

/-- t - log(1+t) lies above its tangents -/
lemma log_tangent {a b : ℝ} (ha : 0 ≤ a) (hb : 0 ≤ b) : a / (1 + a) * (b - a) ≤ b - Real.log (1 + b) - (a - Real.log (1 + a)) := by
  have h1 : 0 < 1 + a := by linarith
  have h2 : 0 < 1 + b := by linarith
  have := Real.log_le_sub_one_of_pos (div_pos h2 h1)
  rw [Real.log_div h2.ne' h1.ne'] at this
  have e : a / (1 + a) * (b - a) = b - a - ((1 + b) / (1 + a) - 1) := by field_simp; ring
  linarith

/-- no other cut l of the push x does better -/
lemma cut_best {d x l : ℝ} (hd : 0 < d) (hx : 0 ≤ x) (hl : 0 ≤ l) (hlx : l ≤ x) :
    d * l - (l - Real.log (1 + l)) ≤ d * cut d x - (cut d x - Real.log (1 + cut d x)) := by
  obtain ⟨c0, _, h⟩ := cut_spec hd hx
  have t := log_tangent c0 hl
  rcases h with ⟨e, h⟩ | ⟨e, _⟩
  · rw [e] at t ⊢; linarith [mul_nonneg (sub_nonneg.2 h) (sub_nonneg.2 hlx)]
  · rw [e] at t; linarith

/-- the energy at the flux D and the threshold d, all in units of a0 -/
noncomputable def val (eps d D : ℝ) : ℝ := D * push d eps D - eps * push d eps D ^ 2 / 2 - (push d eps D - Real.log (1 + push d eps D))
  - (d * cut d (push d eps D) - (cut d (push d eps D) - Real.log (1 + cut d (push d eps D))))

/-- a straight line laid at one flux and threshold stays below the energy at every other -/
lemma val_step {eps d d' : ℝ} (he : 0 < eps) (hd : 0 < d) (hd' : 0 < d') (D D' : ℝ) :
    push d eps D * (D' - D) - cut d' (push d eps D) * (d' - d) ≤ val eps d' D' - val eps d D := by
  have x0 := (push_spec hd he D).1
  obtain ⟨y0, y1, y2⟩ := push_spec hd' he D'
  unfold val
  generalize push d eps D = x at *; generalize push d' eps D' = y at *
  obtain ⟨l0, l1, _⟩ := cut_spec hd' x0
  obtain ⟨k0, _, h⟩ := cut_spec hd' y0
  have a := cut_best hd x0 l0 l1
  have b := cut_best hd' x0 x0 le_rfl
  have s := mul_nonneg he.le (sq_nonneg (x - y))
  rcases h with ⟨e, h⟩ | ⟨e, h⟩
  · have : D' * (x - y) ≤ (d' + eps * y) * (x - y) := by
      rcases y0.eq_or_lt with z | z
      · rw [← z] at y1 ⊢; have := mul_le_mul_of_nonneg_right (y1 rfl) x0; linarith
      · rw [y2 z, flux, max_eq_left h]
    rw [e]; linarith
  · have z : 0 < y := y0.lt_of_ne fun z => by rw [← z, zero_div] at h; linarith
    have t := log_tangent y0 x0
    have t' := log_tangent y0 k0
    rw [y2 z, flux, max_eq_right h.le]
    rcases le_total (cut d' y) x with k | k
    · have := cut_best hd' x0 k0 k; linarith
    · have := mul_nonneg (sub_nonneg.2 h.le) (sub_nonneg.2 k); linarith

/-! ### its slopes -/

/-- what is held from below, from every point to every other, by straight lines that turn without jumps, has those lines for its slopes -/
lemma held {F : Type*} [NormedAddCommGroup F] [NormedSpace ℝ F] {O : Set F} (hO : IsOpen O) {V : F → ℝ} {L : F → F → F →L[ℝ] ℝ}
    (h : ∀ a ∈ O, ∀ b ∈ O, L a b (b - a) ≤ V b - V a) {a : F} (ha : a ∈ O) (hL : ContinuousAt (fun q : F × F => L q.1 q.2) (a, a)) : HasFDerivAt V (L a a) a := by
  rw [hasFDerivAt_iff_isLittleO, Asymptotics.isLittleO_iff]
  intro r hr
  have n := Metric.continuousAt_iff'.1 hL r hr
  have c1 : ContinuousAt (fun b : F => (a, b)) a := by fun_prop
  have c2 : ContinuousAt (fun b : F => (b, a)) a := by fun_prop
  filter_upwards [hO.mem_nhds ha, c1.eventually n, c2.eventually n] with b hb n1 n2
  have l1 := h a ha b hb
  have l2 := h b hb a ha
  rw [dist_eq_norm] at n1 n2
  have m1 := ((L a b - L a a).le_opNorm (b - a)).trans (mul_le_mul_of_nonneg_right n1.le (norm_nonneg _))
  have m2 := ((L b a - L a a).le_opNorm (b - a)).trans (mul_le_mul_of_nonneg_right n2.le (norm_nonneg _))
  rw [sub_apply, Real.norm_eq_abs, abs_le] at m1 m2
  rw [← neg_sub b a, map_neg] at l2
  rw [Real.norm_eq_abs, abs_le]
  constructor <;> linarith

/-- the line laid at a = (threshold, flux); how steep it is in the threshold is read at b -/
noncomputable def tilt (c : Par) (a b : ℝ × ℝ) : ℝ × ℝ →L[ℝ] ℝ :=
  (c.a0 * push a.1 c.eps (c.k * a.2)) • ContinuousLinearMap.snd ℝ ℝ ℝ - (c.a0 / c.k * cut b.1 (push a.1 c.eps (c.k * a.2))) • ContinuousLinearMap.fst ℝ ℝ ℝ

/-- the lines turn without jumps -/
lemma tilt_cont (c : Par) {a : ℝ × ℝ} (ha : 0 < a.1) : ContinuousAt (fun q : (ℝ × ℝ) × (ℝ × ℝ) => tilt c q.1 q.2) (a, a) := by
  have p : ContinuousAt (fun q : (ℝ × ℝ) × (ℝ × ℝ) => push q.1.1 c.eps (c.k * q.1.2)) (a, a) :=
    ContinuousAt.comp (g := fun q : ℝ × ℝ => push q.1 c.eps q.2) (f := fun q : (ℝ × ℝ) × (ℝ × ℝ) => (q.1.1, c.k * q.1.2)) (push_cont c.he ha) (by fun_prop)
  have k : ContinuousAt (fun q : (ℝ × ℝ) × (ℝ × ℝ) => cut q.2.1 (push q.1.1 c.eps (c.k * q.1.2))) (a, a) :=
    ContinuousAt.comp (g := fun q : ℝ × ℝ => cut q.1 q.2) (f := fun q : (ℝ × ℝ) × (ℝ × ℝ) => (q.2.1, push q.1.1 c.eps (c.k * q.1.2))) (cut_cont (push_spec ha c.he _).1) (.prodMk (by fun_prop) p)
  exact ((continuousAt_const.mul p).smul continuousAt_const).sub ((continuousAt_const.mul k).smul continuousAt_const)

/-- so they are the slopes of the closed form -/
lemma val_slopes (c : Par) {a : ℝ × ℝ} (ha : 0 < a.1) : HasFDerivAt (fun z : ℝ × ℝ => c.a0 / c.k * val c.eps z.1 (c.k * z.2)) (tilt c a a) a := by
  refine held (O := {z : ℝ × ℝ | 0 < z.1}) (isOpen_lt continuous_const continuous_fst) (fun a ha b hb => ?_) ha (tilt_cont c ha)
  have s := mul_le_mul_of_nonneg_left (val_step c.he ha hb (c.k * a.2) (c.k * b.2)) (div_pos c.ha c.k_pos).le
  have k0 := c.k_pos.ne'
  refine le_trans (le_of_eq ?_) (s.trans_eq (mul_sub _ _ _))
  simp only [tilt, sub_apply, smul_apply, ContinuousLinearMap.coe_fst', ContinuousLinearMap.coe_snd', smul_eq_mul, Prod.fst_sub, Prod.snd_sub]
  field_simp

/-- the closed form is right: it starts at zero and has the push for its slope -/
lemma Wr_val (c : Par) {d : ℝ} (hd : 0 < d) (p : ℝ) : Wr c d p = c.a0 / c.k * val c.eps d (c.k * p) := by
  have e : (fun s : ℝ => c.a0 * push d c.eps (4 * Real.pi * c.G * s / c.a0)) = fun s => c.a0 * push d c.eps (c.k * s) := by unfold Par.k; ext s; ring_nf
  have v0 : val c.eps d (c.k * 0) = 0 := by rw [mul_zero, val, push_low hd c.he hd.le, cut_zero hd]; simp
  have D : ∀ s, HasDerivAt (fun s : ℝ => c.a0 / c.k * val c.eps d (c.k * s)) (c.a0 * push d c.eps (c.k * s)) s := fun s =>
    ((val_slopes c (a := (d, s)) hd).comp_hasDerivAt s ((hasDerivAt_const s d).prodMk (hasDerivAt_id s))).congr_deriv (by simp [tilt])
  have C : Continuous fun s : ℝ => c.a0 * push d c.eps (c.k * s) := continuous_iff_continuousAt.2 fun s =>
    continuousAt_const.mul (ContinuousAt.comp (g := fun q : ℝ × ℝ => push q.1 c.eps q.2) (f := fun s : ℝ => (d, c.k * s)) (push_cont c.he hd) (by fun_prop))
  rw [Wr, e, intervalIntegral.integral_eq_sub_of_hasDerivAt (fun s _ => D s) (C.intervalIntegrable _ _), v0, mul_zero, sub_zero]

/-- the energy's slopes: a0 times the push in the flux; in the threshold, minus a0/k times what builds up while the share is under it -/
lemma Wr_slopes (c : Par) {a : ℝ × ℝ} (ha : 0 < a.1) : HasFDerivAt (fun z : ℝ × ℝ => Wr c z.1 z.2) (tilt c a a) a :=
  (val_slopes c ha).congr_of_eventuallyEq (by filter_upwards [(isOpen_lt continuous_const continuous_fst).mem_nhds ha] with z hz using Wr_val c hz _)

/-! ### the slope in the threshold -/

/-- the slope in the threshold, written out -/
lemma Ts_has (c : Par) {d : ℝ} (hd : 0 < d) (p : ℝ) : HasDerivAt (fun x => Ws c x p) (-(c.a0 / c.k * cut d (push d c.eps (c.k * |p|)))) d := by
  have h := (Wr_slopes c (a := (d, |p|)) hd).comp_hasDerivAt d ((hasDerivAt_id d).prodMk (hasDerivAt_const d |p|))
  exact h.congr_deriv (by simp [tilt])

/-- how far the cut moves with threshold and push -/
lemma cut_near {d d' x y : ℝ} (hx : 0 ≤ x) (hy : 0 ≤ y) : |cut d' y - cut d x| ≤ (1 + x) * (1 + y) * (|d' - d| + |y - x|) := by
  have key : ∀ e z : ℝ, 0 ≤ z → 0 < 1 - min (z / (1 + z)) e ∧ 1 ≤ (1 + z) * (1 - min (z / (1 + z)) e) := fun e z hz => by
    have h1 : 0 < 1 + z := by linarith
    have t : (1 + z) * (1 - z / (1 + z)) = 1 := by field_simp; ring
    have u : 1 ≤ (1 + z) * (1 - min (z / (1 + z)) e) := by
      exact t.symm.le.trans (mul_le_mul_of_nonneg_left (sub_le_sub_left (min_le_left (z / (1 + z)) e) 1) h1.le)
    exact ⟨pos_of_mul_pos_right (one_pos.trans_le u) h1.le, u⟩
  obtain ⟨a0, a1⟩ := key d x hx
  obtain ⟨b0, b1⟩ := key d' y hy
  have m : |min (y / (1 + y)) d' - min (x / (1 + x)) d| ≤ |d' - d| + |y - x| := by
    have s : |y / (1 + y) - x / (1 + x)| ≤ |y - x| := by
      have h1 : 0 < 1 + x := by linarith
      have h2 : 0 < 1 + y := by linarith
      have e : y / (1 + y) - x / (1 + x) = (y - x) / ((1 + y) * (1 + x)) := by field_simp; ring
      rw [e, abs_div, abs_of_pos (mul_pos h2 h1)]
      exact div_le_self (abs_nonneg _) (by nlinarith)
    have := abs_min_sub_min_le_max (y / (1 + y)) d' (x / (1 + x)) d
    exact this.trans (max_le (by linarith [abs_nonneg (d' - d)]) (by linarith [abs_nonneg (y - x)]))
  unfold cut
  generalize min (y / (1 + y)) d' = v at *; generalize min (x / (1 + x)) d = u at *
  have e : v / (1 - v) - u / (1 - u) = (v - u) / ((1 - u) * (1 - v)) := by field_simp; ring
  have ab := mul_pos a0 b0
  rw [e, abs_div, abs_of_pos ab, div_le_iff₀ ab]
  have one : 1 ≤ (1 + x) * (1 - u) * ((1 + y) * (1 - v)) := one_le_mul_of_one_le_of_one_le a1 b1
  have := mul_le_mul_of_nonneg_left one ((abs_nonneg _).trans m)
  linarith
end LCC15.Aux
