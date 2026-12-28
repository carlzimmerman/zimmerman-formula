import LCC21_Allow2
/-! Every coefficient of the equations is as smooth as the sums by parts ask. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC21
open LCC1 LCC2 LCC3 LCC13
variable {s : Sheet} {r A : ℝ} {w : Law} {M0 m0 Ms ms : ℝ → ℝ} {tau : ℝ}

section
variable (g : Good s r A)
include g
lemma c_n : Continuous s.n := g.n2.continuous
lemma c_X : Continuous s.X := g.X2.continuous
lemma c_Z : Continuous s.Z := g.Z2.continuous
lemma d1_of {φ : ℝ → ℝ} (h : ContDiff ℝ 2 φ) : ContDiff ℝ 1 (deriv φ) := (contDiff_succ_iff_deriv.1 (show ContDiff ℝ (1 + 1) φ by norm_num; exact h)).2.2
lemma V_1 : ContDiff ℝ 1 s.V := ((g.n2.of_le (by norm_num)).mul ((g.X2.of_le (by norm_num)).sqrt fun x => (g.pos x).2.1.ne')).mul (g.Z2.of_le (by norm_num))
lemma a_1 : ContDiff ℝ 1 s.a := (d1_of g g.n2).div (g.n2.of_le (by norm_num)) fun x => (g.pos x).1.ne'
lemma p_1 : ContDiff ℝ 1 s.p := (d1_of g g.X2).div (contDiff_const.mul (g.X2.of_le (by norm_num))) fun x => mul_ne_zero two_ne_zero (g.pos x).2.1.ne'
lemma q_1 : ContDiff ℝ 1 s.q := (d1_of g g.Z2).div (contDiff_const.mul (g.Z2.of_le (by norm_num))) fun x => mul_ne_zero two_ne_zero (g.pos x).2.2.ne'
lemma c_pp : Continuous s.pp := (c_X g).sqrt.mul g.P0.abs
lemma c_u : Continuous (s.u w) := by
  have := c_pp g; unfold Sheet.pp at this; unfold Sheet.u pul; fun_prop
lemma c_sq : Continuous (s.sq r) := by have := c_n g; have := c_Z g; unfold Sheet.sq; fun_prop
lemma sq_pos (x : ℝ) : 0 < s.sq r x := Real.sqrt_pos.2 (sub_pos.2 (g.slow x))
lemma c_W (hr : ∀ x, kk w.c * s.pp x < w.thr s.μ + w.c.eps * w.thr s.μ) : Continuous fun x => Wr w.c (w.thr s.μ) (s.pp x) := by
  have e : (fun x => Wr w.c (w.thr s.μ) (s.pp x)) = fun x => w.c.a0 / (2 * kk w.c * w.c.eps) * max (kk w.c * s.pp x - w.thr s.μ) 0 ^ 2 := funext fun x => Wr_first w.c (w.pos _) (mul_nonneg (Real.sqrt_nonneg _) (abs_nonneg _)) (hr x).le
  have := c_pp g; rw [e]; fun_prop
lemma c_L0 (hr : ∀ x, kk w.c * s.pp x < w.thr s.μ + w.c.eps * w.thr s.μ) : Continuous (s.L0 w) := by
  have := c_W g hr; have := g.P0; have := g.y1.continuous; have := g.y1.continuous_deriv (by simp); have := g.k1.continuous; have := g.k1.continuous_deriv (by simp); have := g.Q1.continuous; have := (a_1 g).continuous
  unfold Sheet.L0; fun_prop

/-- the right sides are continuous -/
lemma c_right (hr : ∀ x, kk w.c * s.pp x < w.thr s.μ + w.c.eps * w.thr s.μ) (h : Continuous M0 ∧ Continuous m0 ∧ Continuous Ms ∧ Continuous ms) :
    (Continuous fun x => s.V x * ((-(s.q x * (s.q x - 2 * s.a x)) / (s.n x ^ 2 * s.X x) + w.Lam / s.n x ^ 2) / (16 * Real.pi * w.c.G) - s.L0 w x / (2 * s.n x ^ 2) + (s.y x * s.P x + s.κ x * s.Q x) * s.a x / s.n x ^ 2)
      + M0 x / (2 * s.n x) + 2 * Ms x / s.sq r x + (m0 x + 4 * ms x) * (s.y x + s.κ x) / (2 * s.n x)) ∧
    (Continuous fun x => s.V x * ((-(s.q x ^ 2) / (s.X x * s.Z x) - w.Lam / s.Z x) / (16 * Real.pi * w.c.G) + s.L0 w x / (2 * s.Z x)) + Ms x * r ^ 2 / s.sq r x) ∧
    (Continuous fun x => s.V x * (s.ν + s.P x * s.a x) - (m0 x + 4 * ms x) * s.n x) ∧
    (Continuous fun x => s.V x * (s.μ + s.Q x * s.a x) - (m0 x + 4 * ms x) * s.n x) ∧
    (Continuous fun x => s.V x * s.y x) ∧ Continuous fun x => s.V x * (s.κ x + s.u w x * tau / kk w.c) := by
  obtain ⟨h1, h2, h3, h4⟩ := h
  have L := c_L0 g hr; have P := g.P0; have y := g.y1.continuous; have k := g.k1.continuous; have Q := g.Q1.continuous; have a := (a_1 g).continuous; have q := (q_1 g).continuous
  have V := (V_1 g).continuous; have n := c_n g; have X := c_X g; have Z := c_Z g; have sq := c_sq g; have u := c_u (w := w) g
  have n0 : ∀ x, s.n x ≠ 0 := fun x => (g.pos x).1.ne'
  have X0 : ∀ x, s.X x ≠ 0 := fun x => (g.pos x).2.1.ne'
  have Z0 : ∀ x, s.Z x ≠ 0 := fun x => (g.pos x).2.2.ne'
  have s0 : ∀ x, s.sq r x ≠ 0 := fun x => (sq_pos g x).ne'
  have n2 : ∀ x, 2 * s.n x ≠ 0 := fun x => mul_ne_zero two_ne_zero (n0 x)
  have n3 : ∀ x, s.n x ^ 2 ≠ 0 := fun x => pow_ne_zero 2 (n0 x)
  have n4 : ∀ x, 2 * s.n x ^ 2 ≠ 0 := fun x => mul_ne_zero two_ne_zero (n3 x)
  have n5 : ∀ x, s.n x ^ 2 * s.X x ≠ 0 := fun x => mul_ne_zero (n3 x) (X0 x)
  have n6 : ∀ x, s.X x * s.Z x ≠ 0 := fun x => mul_ne_zero (X0 x) (Z0 x)
  have n7 : ∀ x, 2 * s.Z x ≠ 0 := fun x => mul_ne_zero two_ne_zero (Z0 x)
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_⟩ <;> fun_prop (disch := assumption)
/-- the side coefficients have a continuous slope -/
lemma c_side : (ContDiff ℝ 1 fun x => s.V x * ((s.p x + 2 * s.q x - s.a x) / (s.n x ^ 2 * s.X x)) / (16 * Real.pi * w.c.G)) ∧ ContDiff ℝ 1 fun x => s.V x * (-((s.a x + s.p x) / (s.X x * s.Z x))) / (16 * Real.pi * w.c.G) := by
  have V := V_1 g; have a := a_1 g; have p := p_1 g; have q := q_1 g
  have n : ContDiff ℝ 1 s.n := g.n2.of_le (by norm_num); have X : ContDiff ℝ 1 s.X := g.X2.of_le (by norm_num); have Z : ContDiff ℝ 1 s.Z := g.Z2.of_le (by norm_num)
  have G0 : (16 * Real.pi * w.c.G) ≠ 0 := mul_ne_zero (mul_ne_zero (by norm_num) Real.pi_ne_zero) w.c.hG.ne'
  have n5 : ∀ x, s.n x ^ 2 * s.X x ≠ 0 := fun x => mul_ne_zero (pow_ne_zero 2 (g.pos x).1.ne') (g.pos x).2.1.ne'
  have n6 : ∀ x, s.X x * s.Z x ≠ 0 := fun x => mul_ne_zero (g.pos x).2.1.ne' (g.pos x).2.2.ne'
  exact ⟨(V.mul (((p.add (contDiff_const.mul q)).sub a).div ((n.pow 2).mul X) n5)).div_const _, (V.mul (((a.add p).div (X.mul Z) n6).neg)).div_const _⟩
end
end LCC21
