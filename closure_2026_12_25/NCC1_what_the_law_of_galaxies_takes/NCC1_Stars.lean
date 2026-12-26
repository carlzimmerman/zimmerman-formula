import NCC1_Sum
/-! G2, the end: the stars' masses added up from the centre. -/
open MeasureTheory Set Filter Topology
namespace NCC1

section
variable {G R : ℝ} {Q : ℝ → ℝ} {B : Body} (hG : 0 < G) (hQ : Fluid Q) (h : Galaxy G Q R B)
include hG h

/-- G times the mass a far observer would give to all that lies inside s -/
noncomputable def mass (B : Body) (s : ℝ) : ℝ := s * (1 - 1 / B.A s ^ 2) / 2
/-- its slope: 4 pi G s^2 times all energy at s -/
noncomputable def dmass (G : ℝ) (Q : ℝ → ℝ) (B : Body) (s : ℝ) : ℝ := 4 * Real.pi * G * s ^ 2 * (B.rs s / (1 - B.v s ^ 2) + (1 + B.u s) * B.rc s) + s ^ 2 * en Q (B.E s)
/-- what the stars add at s -/
noncomputable def dstars (B : Body) (s : ℝ) : ℝ := 4 * Real.pi * s ^ 2 * B.A s * (B.rs s / √(1 - B.v s ^ 2))

lemma mass_slope {s : ℝ} (hs : s ∈ Ioo 0 R) : HasDerivAt (mass B) (dmass G Q B s) s := by
  have a0 := (h.pos s hs).2.1.ne'
  have dA := (A_diff h.A_smooth hs).hasDerivAt
  have dy : HasDerivAt (fun s => 1 / B.A s ^ 2) (-(2 * (deriv B.A s / B.A s) * (1 / B.A s ^ 2))) s := by
    have := (hasDerivAt_const s (1 : ℝ)).fun_div (dA.fun_pow 2) (pow_ne_zero 2 a0)
    refine this.congr_deriv ?_
    field_simp; ring
  have d := ((hasDerivAt_id' s).fun_mul ((hasDerivAt_const s (1 : ℝ)).fun_sub dy)).div_const 2
  refine d.congr_deriv ?_
  have p := (plain hG h hs).1
  unfold dmass
  linear_combination p / 2

omit hG in
lemma v_lt {s : ℝ} (hs : s ∈ Ioo 0 R) : 0 < 1 - B.v s ^ 2 := by
  have v0 := (h.pos s hs).2.2.2.2.2.2.1
  have v1 := (h.pos s hs).2.2.2.2.2.2.2
  nlinarith

lemma dstars_cont : ContinuousOn (dstars B) (Ioo 0 R) := by
  intro s hs
  have near : ∀ᶠ t in 𝓝 s, t ∈ Ioo 0 R := isOpen_Ioo.mem_nhds hs
  have cv : ContinuousAt (fun t => B.v t ^ 2) s := by
    have c : ContinuousAt (fun t => t * deriv B.N t / B.N t) s :=
      (continuousAt_id.mul (N1_diff h.N_smooth hs).continuousAt).div (N_diff h.N_smooth hs).continuousAt (h.pos s hs).1.ne'
    refine c.congr ?_
    filter_upwards [near] with t ht
    exact (facts hG h ht).2.2.symm
  have cr : ContinuousAt (fun t => √(1 - B.v t ^ 2)) s := (continuousAt_const.sub cv).sqrt
  refine ContinuousAt.continuousWithinAt ?_
  unfold dstars
  exact ((continuousAt_const.mul (continuousAt_id.pow 2)).mul (A_diff h.A_smooth hs).continuousAt).mul ((h.rs_cont.continuousAt near).div cr (Real.sqrt_pos.2 (v_lt h hs)).ne')

omit hG h in
/-- the stars' gamma -/
lemma gammas {v w : ℝ} (w0 : 0 ≤ w) (hw : w ≤ 1 / 10) (l : 0 < 1 - v ^ 2) (hv : v ^ 2 ≤ w) : 1 ≤ 1 / √(1 - v ^ 2) ∧ 1 / √(1 - v ^ 2) ≤ 1 + 9 / 8 * w ∧ (1 / √(1 - v ^ 2)) ^ 2 = 1 / (1 - v ^ 2) := by
  have q := Real.sqrt_pos.2 l
  have qs := Real.sq_sqrt l.le
  refine ⟨?_, ?_, ?_⟩
  · rw [le_div_iff₀ q, one_mul]; exact Real.sqrt_le_one.2 (by linarith [sq_nonneg v])
  · refine le_of_sq ?_ (by linarith)
    rw [div_pow, qs, one_pow, div_le_iff₀ l]
    have : (1 + 9 / 8 * w) ^ 2 * (1 - w) ≤ (1 + 9 / 8 * w) ^ 2 * (1 - v ^ 2) := mul_le_mul_of_nonneg_left (by linarith) (sq_nonneg _)
    have k : 1 ≤ (1 + 9 / 8 * w) ^ 2 * (1 - w) := by
      have ww : w ^ 2 ≤ w / 10 := by have := mul_nonneg w0 (sub_nonneg.2 hw); nlinarith
      have www : w ^ 3 ≤ w / 100 := by have := mul_nonneg w0 (sub_nonneg.2 ww); nlinarith
      have e : (1 + 9 / 8 * w) ^ 2 * (1 - w) = 1 + 5 / 4 * w - 63 / 64 * w ^ 2 - 81 / 64 * w ^ 3 := by ring
      rw [e]; linarith
    linarith
  · rw [div_pow, qs, one_pow]

omit hG h in
/-- stars' part against all energy, in numbers -/
lemma part_alg {k A g m c u Y w : ℝ} (k0 : 0 ≤ k) (m0 : 0 ≤ m) (c0 : 0 ≤ c) (u0 : 0 ≤ u) (uw : u ≤ w) (Y0 : 0 ≤ Y) (a1 : 1 ≤ A) (a2 : A ≤ 1 + 9 / 8 * w) (g1 : 1 ≤ g) (g2 : g ≤ 1 + 9 / 8 * w) :
    |k * (A * (m * g)) + k * A * c - (k * (m * g ^ 2 + (1 + u) * c) + Y)| ≤ 9 / 8 * w * (k * (m * g ^ 2 + (1 + u) * c) + Y) + Y := by
  have e3 : k * (A * (m * g)) + k * A * c - (k * (m * g ^ 2 + (1 + u) * c) + Y) = k * (m * g * (A - g) + c * (A - 1 - u)) - Y := by ring
  rw [e3]
  have g0 : 0 ≤ m * g := mul_nonneg m0 (by linarith)
  have d0 : 0 ≤ 9 / 8 * w := by linarith
  have t1 : |m * g * (A - g)| ≤ 9 / 8 * w * (m * g ^ 2) := by
    rw [abs_mul, abs_of_nonneg g0]
    have l1 : |A - g| ≤ 9 / 8 * w := abs_le.2 ⟨by linarith, by linarith⟩
    have l2 : m * g ≤ m * g ^ 2 := by
      have : m * g ^ 2 = m * g * g := by ring
      rw [this]; exact le_mul_of_one_le_right g0 g1
    calc m * g * |A - g| ≤ m * g * (9 / 8 * w) := mul_le_mul_of_nonneg_left l1 g0
      _ = 9 / 8 * w * (m * g) := mul_comm _ _
      _ ≤ _ := mul_le_mul_of_nonneg_left l2 d0
  have t2 : |c * (A - 1 - u)| ≤ 9 / 8 * w * ((1 + u) * c) := by
    rw [abs_mul, abs_of_nonneg c0]
    have l1 : |A - 1 - u| ≤ 9 / 8 * w := abs_le.2 ⟨by linarith, by linarith⟩
    have l2 : c ≤ (1 + u) * c := le_mul_of_one_le_left c0 (by linarith)
    calc c * |A - 1 - u| ≤ c * (9 / 8 * w) := mul_le_mul_of_nonneg_left l1 c0
      _ = 9 / 8 * w * c := mul_comm _ _
      _ ≤ _ := mul_le_mul_of_nonneg_left l2 d0
  have t3 : |k * (m * g * (A - g) + c * (A - 1 - u))| ≤ k * (9 / 8 * w * (m * g ^ 2) + 9 / 8 * w * ((1 + u) * c)) := by
    rw [abs_mul, abs_of_nonneg k0]; exact mul_le_mul_of_nonneg_left ((abs_add_le _ _).trans (add_le_add t1 t2)) k0
  have t4 : 0 ≤ 9 / 8 * w * Y := mul_nonneg d0 Y0
  refine (abs_sub _ _).trans ?_
  rw [abs_of_nonneg Y0]
  have e4 : 9 / 8 * w * (k * (m * g ^ 2 + (1 + u) * c) + Y) = k * (9 / 8 * w * (m * g ^ 2) + 9 / 8 * w * ((1 + u) * c)) + 9 / 8 * w * Y := by ring
  rw [e4]; linarith

omit hG h in
/-- the last step in numbers: H what is left over, x = 1/A, V = v^2, Y = r^2 e -/
lemma last_alg {r w V x Y H a : ℝ} (r0 : 0 < r) (w0 : 0 ≤ w) (hw : w ≤ 1 / 10) (V0 : 0 ≤ V) (Vw : V ≤ w) (x0 : 0 < x) (x1 : x ≤ 1) (x2 : 1 - x ≤ 9 / 8 * w) (Y0 : 0 ≤ Y) (Y1 : Y ≤ 121 / 100 * w ^ 2)
    (H1 : H ≤ 9 / 8 * w * (r * (V * x ^ 2 + Y)) + 121 / 100 * w ^ 2 * r) (H2 : -H ≤ 9 / 8 * w * (r * (V * x ^ 2 + Y)) + 121 / 100 * w ^ 2 * r) (e : a = H + r * (V * x ^ 2 + Y) - r * (V * x)) : |a| ≤ 4 * w ^ 2 * r := by
  have ww : w ^ 2 ≤ w / 10 := by have := mul_nonneg w0 (sub_nonneg.2 hw); nlinarith
  have q0 : 0 ≤ x * (1 - x) := mul_nonneg x0.le (by linarith)
  have q1 : x * (1 - x) ≤ 9 / 8 * w := (mul_le_of_le_one_left (by linarith) x1).trans x2
  have s0 : 0 ≤ V * (x * (1 - x)) := mul_nonneg V0 q0
  have s1 : V * (x * (1 - x)) ≤ 9 / 8 * w ^ 2 := (mul_le_mul Vw q1 q0 w0).trans_eq (by ring)
  have s2 : V * x ^ 2 ≤ w := by
    have : x ^ 2 ≤ 1 := pow_le_one₀ x0.le x1
    exact (mul_le_of_le_one_right V0 this).trans Vw
  have t : 9 / 8 * w * (V * x ^ 2 + Y) ≤ 13 / 10 * w ^ 2 := by
    have k : V * x ^ 2 + Y ≤ 1121 / 1000 * w := by linarith
    have := mul_le_mul_of_nonneg_left k (by linarith : 0 ≤ 9 / 8 * w)
    have e' : 9 / 8 * w * (1121 / 1000 * w) = 10089 / 8000 * w ^ 2 := by ring
    linarith [sq_nonneg w]
  have a' : a = H + r * Y - r * (V * (x * (1 - x))) := by rw [e]; ring
  have b1 := mul_le_mul_of_nonneg_left t r0.le
  have b2 := mul_le_mul_of_nonneg_left s1 r0.le
  have b3 := mul_nonneg r0.le s0
  have b4 := mul_nonneg r0.le Y0
  have b5 := mul_le_mul_of_nonneg_left Y1 r0.le
  have b6 := mul_nonneg r0.le (sq_nonneg w)
  have c1 : 9 / 8 * w * (r * (V * x ^ 2 + Y)) = r * (9 / 8 * w * (V * x ^ 2 + Y)) := by ring
  rw [c1] at H1 H2
  rw [a', abs_le]; constructor <;> linarith

include hQ
variable {r w : ℝ} (hr : r ∈ Ioo 0 R) (hf : B.Filled r) (hE : ∀ s, 0 < s → s ≤ r → Q (B.E s) ≤ B.E s) (hw : w ≤ 1 / 10) (hsl : B.Slow r w)
include hr hf hE hw hsl

/-- at every s up to r: the slopes, and how the stars' one compares with the mass' -/
lemma slopes_at {s : ℝ} (h1 : 0 < s) (h2 : s ≤ r) : 0 ≤ dmass G Q B s ∧ 0 ≤ dstars B s ∧ G * dstars B s ≤ 2 * dmass G Q B s ∧
    |G * dstars B s + 4 * Real.pi * G * s ^ 2 * B.A s * B.rc s - dmass G Q B s| ≤ 9 / 8 * w * dmass G Q B s + 121 / 100 * w ^ 2 := by
  have hs : s ∈ Ioo 0 R := ⟨h1, h2.trans_lt hr.2⟩
  obtain ⟨_, _, _, u0, c0, m0, _, _⟩ := h.pos s hs
  have l := v_lt h hs
  obtain ⟨vw, uw⟩ := hsl s h1 h2
  have w0 : 0 ≤ w := (sq_nonneg _).trans vw
  obtain ⟨g1, g2, g3⟩ := gammas w0 hw l vw
  obtain ⟨a1, a2, a3, a4, _⟩ := sizes hG hQ h hs (hf s h1 h2) (hE s h1 h2) hw vw uw
  have k0 : 0 ≤ 4 * Real.pi * G * s ^ 2 := by have := Real.pi_pos; positivity
  have e1 : G * dstars B s = 4 * Real.pi * G * s ^ 2 * (B.A s * (B.rs s * (1 / √(1 - B.v s ^ 2)))) := by unfold dstars; ring
  have e2 : dmass G Q B s = 4 * Real.pi * G * s ^ 2 * (B.rs s * (1 / √(1 - B.v s ^ 2)) ^ 2 + (1 + B.u s) * B.rc s) + s ^ 2 * en Q (B.E s) := by unfold dmass; rw [g3]; ring
  have b := part_alg k0 m0 c0 u0 uw a3 a1 a2 g1 g2
  have g0 : 0 ≤ B.rs s * (1 / √(1 - B.v s ^ 2)) := mul_nonneg m0 (by linarith)
  have c1 : 0 ≤ (1 + B.u s) * B.rc s := mul_nonneg (by linarith) c0
  have d0 : 0 ≤ dstars B s := by
    have : dstars B s = 4 * Real.pi * s ^ 2 * (B.A s * (B.rs s * (1 / √(1 - B.v s ^ 2)))) := by unfold dstars; ring
    rw [this]; exact mul_nonneg (by have := Real.pi_pos; positivity) (mul_nonneg (by linarith) g0)
  rw [e1, e2]
  generalize 1 / √(1 - B.v s ^ 2) = g at *
  generalize s ^ 2 * en Q (B.E s) = Y at *
  generalize 4 * Real.pi * G * s ^ 2 = k at *
  have n2 : B.rs s * g ≤ B.rs s * g ^ 2 := by
    have : B.rs s * g ^ 2 = B.rs s * g * g := by ring
    rw [this]; exact le_mul_of_one_le_right g0 g1
  have n0 : 0 ≤ k * (B.rs s * g ^ 2 + (1 + B.u s) * B.rc s) := mul_nonneg k0 (by linarith)
  refine ⟨by linarith, d0, ?_, b.trans (by linarith)⟩
  have k1 : B.A s * (B.rs s * g) ≤ 2 * (B.rs s * g) := mul_le_mul_of_nonneg_right (by linarith) g0
  have k2 : k * (B.A s * (B.rs s * g)) ≤ k * (2 * (B.rs s * g ^ 2 + (1 + B.u s) * B.rc s)) := mul_le_mul_of_nonneg_left (by linarith) k0
  linarith

/-- what is left over at r when the fluid's own and the stars' masses are taken from the whole -/
lemma left_over : |G * B.stars r + r ^ 2 * Q (B.E r) - mass B r| ≤ 9 / 8 * w * mass B r + 121 / 100 * w ^ 2 * r := by
  have r0 := hr.1
  have inn : ∀ s, 0 < s → s ≤ r → s ∈ Ioo 0 R := fun s h1 h2 => ⟨h1, h2.trans_lt hr.2⟩
  have sl := fun s h1 h2 => slopes_at hG hQ h hr hf hE hw hsl (s := s) h1 h2
  have cm : ContinuousOn (mass B) (Icc 0 r) := by
    refine to_zero (fun s hs => (mass_slope hG h (inn s hs.1 hs.2)).continuousAt.continuousWithinAt) ?_
    have := h.no_point_mass.div_const 2
    rw [zero_div] at this
    have z : mass B 0 = 0 := by simp [mass]
    rw [z]; exact this
  have dq : ∀ s ∈ Ioo 0 R, HasDerivAt (fun s => s ^ 2 * Q (B.E s)) (4 * Real.pi * G * s ^ 2 * B.A s * B.rc s) s := fun s hs => by
    rw [← (facts hG h hs).2.1]
    exact ((differentiableAt_fun_id.fun_pow 2).fun_mul ((h.flux_smooth.contDiffAt (isOpen_Ioo.mem_nhds hs)).differentiableAt (by simp))).hasDerivAt
  have cq : ContinuousOn (fun s => s ^ 2 * Q (B.E s)) (Icc 0 r) := by
    refine to_zero (fun s hs => (dq s (inn s hs.1 hs.2)).continuousAt.continuousWithinAt) ?_
    simpa using h.no_point_charge
  have im : IntervalIntegrable (dmass G Q B) volume 0 r := by
    refine intervalIntegral.intervalIntegrable_deriv_of_nonneg (g := mass B) (by rwa [uIcc_of_le r0.le]) (fun s hs => ?_) (fun s hs => ?_)
    · rw [min_eq_left r0.le, max_eq_right r0.le] at hs; exact mass_slope hG h (inn s hs.1 hs.2.le)
    · rw [min_eq_left r0.le, max_eq_right r0.le] at hs; exact (sl s hs.1 hs.2.le).1
  have is : IntervalIntegrable (dstars B) volume 0 r := by
    refine (im.const_mul (2 / G)).mono_fun ?_ ?_
    · rw [uIoc_of_le r0.le]
      exact ((dstars_cont hG h).mono fun s hs => inn s hs.1 hs.2).aestronglyMeasurable measurableSet_Ioc
    · rw [uIoc_of_le r0.le]
      refine (ae_restrict_iff' measurableSet_Ioc).2 (ae_of_all _ fun s hs => ?_)
      obtain ⟨m, d, k, _⟩ := sl s hs.1 hs.2
      have e : 2 / G * dmass G Q B s = 2 * dmass G Q B s / G := by ring
      show ‖dstars B s‖ ≤ ‖2 / G * dmass G Q B s‖
      rw [e, Real.norm_of_nonneg d, Real.norm_of_nonneg (by positivity), le_div_iff₀ hG]; linarith
  have cs : ContinuousOn (fun s => ∫ t in (0 : ℝ)..s, dstars B t) (Icc 0 r) := by
    have := intervalIntegral.continuousOn_primitive_interval' is (left_mem_uIcc)
    rwa [uIcc_of_le r0.le] at this
  have dM : ∀ s ∈ Ioo 0 r, HasDerivAt (fun s => ∫ t in (0 : ℝ)..s, dstars B t) (dstars B s) s := fun s hs => by
    have hs' := inn s hs.1 hs.2.le
    refine intervalIntegral.integral_hasDerivAt_right (is.mono_set ?_) ((dstars_cont hG h).stronglyMeasurableAtFilter isOpen_Ioo s hs') ((dstars_cont hG h).continuousAt (isOpen_Ioo.mem_nhds hs'))
    rw [uIcc_of_le hs.1.le, uIcc_of_le r0.le]; exact Icc_subset_Icc_right hs.2.le
  have H1 := climb (f := fun s => 9 / 8 * w * mass B s + 121 / 100 * w ^ 2 * s - (G * (∫ t in (0 : ℝ)..s, dstars B t) + s ^ 2 * Q (B.E s) - mass B s))
    (f' := fun s => 9 / 8 * w * dmass G Q B s + 121 / 100 * w ^ 2 * 1 - (G * dstars B s + 4 * Real.pi * G * s ^ 2 * B.A s * B.rc s - dmass G Q B s)) r0
    (((cm.const_mul _).add (continuousOn_id.const_mul _)).sub (((cs.const_mul G).add cq).sub cm))
    (fun s hs => (((mass_slope hG h (inn s hs.1 hs.2.le)).const_mul _).fun_add ((hasDerivAt_id' s).const_mul _)).fun_sub ((((dM s hs).const_mul G).fun_add (dq s (inn s hs.1 hs.2.le))).fun_sub (mass_slope hG h (inn s hs.1 hs.2.le))))
    (fun s hs => by have := (abs_le.1 (sl s hs.1 hs.2.le).2.2.2).2; rw [mul_one]; linarith)
  have H2 := climb (f := fun s => 9 / 8 * w * mass B s + 121 / 100 * w ^ 2 * s + (G * (∫ t in (0 : ℝ)..s, dstars B t) + s ^ 2 * Q (B.E s) - mass B s))
    (f' := fun s => 9 / 8 * w * dmass G Q B s + 121 / 100 * w ^ 2 * 1 + (G * dstars B s + 4 * Real.pi * G * s ^ 2 * B.A s * B.rc s - dmass G Q B s)) r0
    (((cm.const_mul _).add (continuousOn_id.const_mul _)).add (((cs.const_mul G).add cq).sub cm))
    (fun s hs => (((mass_slope hG h (inn s hs.1 hs.2.le)).const_mul _).fun_add ((hasDerivAt_id' s).const_mul _)).fun_add ((((dM s hs).const_mul G).fun_add (dq s (inn s hs.1 hs.2.le))).fun_sub (mass_slope hG h (inn s hs.1 hs.2.le))))
    (fun s hs => by have := (abs_le.1 (sl s hs.1 hs.2.le).2.2.2).1; rw [mul_one]; linarith)
  have mz : mass B 0 = 0 := by simp [mass]
  simp only [mz, intervalIntegral.integral_same, mul_zero, ne_eq, OfNat.ofNat_ne_zero, not_false_eq_true, zero_pow, zero_mul, add_zero, sub_zero] at H1 H2
  have st : B.stars r = ∫ t in (0 : ℝ)..r, dstars B t := rfl
  rw [st, abs_le]; constructor <;> linarith

theorem sum_rule : abs (G * B.stars r / r - r * (B.pull r - Q (B.E r))) ≤ 4 * w ^ 2 := by
  have r0 := hr.1
  obtain ⟨vw, uw⟩ := hsl r r0 le_rfl
  have w0 : 0 ≤ w := (sq_nonneg _).trans vw
  obtain ⟨a1, a2, a3, a4, a5⟩ := sizes hG hQ h hr (hf r r0 le_rfl) (hE r r0 le_rfl) hw vw uw
  have L := left_over hG hQ h hr hf hE hw hsl
  have pv := g1a hG h hr
  have a0 := (h.pos r hr).2.1
  have rg : r * B.pull r = B.v r ^ 2 * (1 / B.A r) := by rw [pv]; field_simp
  have em : mass B r = r * (B.v r ^ 2 * (1 / B.A r) ^ 2 + r ^ 2 * en Q (B.E r)) := by unfold mass; rw [a5]; ring
  have i1 : 1 / B.A r ≤ 1 := by rw [div_le_one a0]; exact a1
  have i0 : 0 < 1 / B.A r := one_div_pos.2 a0
  have i2 : 1 - 1 / B.A r ≤ 9 / 8 * w := by
    have e : (1 / B.A r) * B.A r = 1 := by field_simp
    have := mul_nonneg i0.le (sub_nonneg.2 a1)
    have k : (1 / B.A r) * (B.A r - 1) ≤ 1 * (B.A r - 1) := mul_le_mul_of_nonneg_right i1 (sub_nonneg.2 a1)
    have e' : (1 / B.A r) * (B.A r - 1) = 1 - 1 / B.A r := by rw [mul_sub, e, mul_one]
    linarith
  have target : G * B.stars r / r - r * (B.pull r - Q (B.E r)) = (G * B.stars r + r ^ 2 * Q (B.E r) - r * (r * B.pull r)) / r := by field_simp; ring
  rw [target, rg, abs_div, abs_of_pos r0, div_le_iff₀ r0]
  obtain ⟨l1, l2⟩ := abs_le.1 L
  rw [em] at l1 l2
  exact last_alg r0 w0 hw (sq_nonneg _) vw i0 i1 i2 a3 a4 l2 (by linarith) (by ring)
end

theorem g2 : G2 := fun _ _ _ _ hG hQ h _ hr hf hE _ hw hs => sum_rule hG hQ h hr hf hE hw hs
end NCC1
