import LCC21_Allow
/-! NUMBERING THE SLICES ANEW. If t is called t/T, the clock's rate is T times as large and the streams' dx/dt is T times as large; all else stays, and the equations hold as before. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC21
open LCC1 LCC2 LCC3 LCC13

variable {s : Sheet} {r A : ℝ} {w : Law} {M0 m0 Ms ms : ℝ → ℝ} {tau T : ℝ}

noncomputable def Sheet.renum (s : Sheet) (T : ℝ) : Sheet := { s with n := fun x => T * s.n x }

lemma good_renum (hT : 0 < T) (g : Good s r A) : Good (s.renum T) (T * r) A :=
  ⟨contDiff_const.mul g.n2, g.X2, g.Z2, g.y1, g.k1, g.P0, g.Q1, g.z1, g.x1, fun x => ⟨mul_pos hT (g.pos x).1, (g.pos x).2⟩,
    fun x => by show s.Z x * (T * r) ^ 2 < (T * s.n x) ^ 2; have := mul_lt_mul_of_pos_left (g.slow x) (pow_pos hT 2); nlinarith,
    fun x => ⟨by show T * s.n (x + A) = T * s.n x; rw [(g.per x).1], (g.per x).2⟩⟩

section
variable (hT : 0 < T) (g : Good s r A)
include hT g
lemma rn_d (x : ℝ) : deriv (s.renum T).n x = T * deriv s.n x := deriv_const_mul_field T
lemma rn_a (x : ℝ) : (s.renum T).a x = s.a x := by unfold Sheet.a; rw [rn_d hT g]; show T * _ / (T * s.n x) = _; rw [mul_div_mul_left _ _ hT.ne']
lemma rn_V (x : ℝ) : (s.renum T).V x = T * s.V x := by show T * s.n x * √(s.X x) * s.Z x = T * (s.n x * √(s.X x) * s.Z x); ring
lemma rn_sq (x : ℝ) : (s.renum T).sq (T * r) x = T * s.sq r x := by
  show √((T * s.n x) ^ 2 - s.Z x * (T * r) ^ 2) = _
  rw [show (T * s.n x) ^ 2 - s.Z x * (T * r) ^ 2 = T ^ 2 * (s.n x ^ 2 - s.Z x * r ^ 2) by ring, Real.sqrt_mul (sq_nonneg _), Real.sqrt_sq hT.le]; rfl
lemma rn_L0 (x : ℝ) : (s.renum T).L0 w x = s.L0 w x := by unfold Sheet.L0; rw [rn_a hT g]; rfl
lemma rn_yk (x : ℝ) : deriv (fun x => (s.renum T).n x * ((s.renum T).y x + (s.renum T).κ x)) x = T * deriv (fun x => s.n x * (s.y x + s.κ x)) x := by
  rw [show (fun x => (s.renum T).n x * ((s.renum T).y x + (s.renum T).κ x)) = fun x => T * (s.n x * (s.y x + s.κ x)) from funext fun x => mul_assoc _ _ _]; exact deriv_const_mul_field T
theorem eqs_renum (E : Eqs w s r tau M0 m0 Ms ms) : Eqs w (s.renum T) (T * r) tau M0 m0 Ms ms := by
  have t := hT.ne'; have G := w.c.hG.ne'; have pi := Real.pi_ne_zero
  have sq0 : ∀ x, s.sq r x ≠ 0 := fun x => (Real.sqrt_pos.2 (sub_pos.2 (g.slow x))).ne'
  refine ⟨fun x => ?_, fun x => ?_, fun x => ?_, fun x => ?_, fun x => ?_, fun x => ?_, fun x => ?_, fun x => ?_, fun x => ?_, fun x => ?_, fun x => ?_, E.thr, E.first⟩
  · have n := (g.pos x).1.ne'; have X := (g.pos x).2.1.ne'; have q := sq0 x
    rw [show (fun x => (s.renum T).V x * (-(2 * (s.renum T).q x / ((s.renum T).n x ^ 2 * (s.renum T).X x)) / (16 * Real.pi * w.c.G) - ((s.renum T).y x * (s.renum T).P x + (s.renum T).κ x * (s.renum T).Q x) / (2 * (s.renum T).n x ^ 2))) =
      fun x => T⁻¹ * (s.V x * (-(2 * s.q x / (s.n x ^ 2 * s.X x)) / (16 * Real.pi * w.c.G) - (s.y x * s.P x + s.κ x * s.Q x) / (2 * s.n x ^ 2))) from funext fun x => by
        have n := (g.pos x).1.ne'; have X := (g.pos x).2.1.ne'
        rw [rn_V hT g]; show T * s.V x * (-(2 * s.q x / ((T * s.n x) ^ 2 * s.X x)) / (16 * Real.pi * w.c.G) - (s.y x * s.P x + s.κ x * s.Q x) / (2 * (T * s.n x) ^ 2)) = _; field_simp]
    refine ((E.e00 x).const_mul T⁻¹).congr_deriv ?_
    rw [rn_V hT g, rn_a hT g, rn_L0 hT g, rn_sq hT g]
    show _ = T * s.V x * ((-(s.q x * (s.q x - 2 * s.a x)) / ((T * s.n x) ^ 2 * s.X x) + w.Lam / (T * s.n x) ^ 2) / (16 * Real.pi * w.c.G) - s.L0 w x / (2 * (T * s.n x) ^ 2) + (s.y x * s.P x + s.κ x * s.Q x) * s.a x / (T * s.n x) ^ 2) + M0 x / (2 * (T * s.n x)) + 2 * Ms x / (T * s.sq r x) + (m0 x + 4 * ms x) * (s.y x + s.κ x) / (2 * (T * s.n x))
    field_simp
  · rw [rn_a hT g, rn_L0 hT g]; exact E.e11 x
  · have X := (g.pos x).2.1.ne'; have Z := (g.pos x).2.2.ne'; have q := sq0 x
    rw [show (fun x => (s.renum T).V x * (((s.renum T).a x + (s.renum T).q x) / ((s.renum T).X x * (s.renum T).Z x)) / (16 * Real.pi * w.c.G)) = fun x => T * (s.V x * ((s.a x + s.q x) / (s.X x * s.Z x)) / (16 * Real.pi * w.c.G)) from funext fun x => by
      rw [rn_V hT g, rn_a hT g]; show T * s.V x * ((s.a x + s.q x) / (s.X x * s.Z x)) / _ = _; ring]
    refine ((E.e22 x).const_mul T).congr_deriv ?_
    rw [rn_V hT g, rn_L0 hT g, rn_sq hT g]
    show _ = T * s.V x * ((-(s.q x ^ 2) / (s.X x * s.Z x) - w.Lam / s.Z x) / (16 * Real.pi * w.c.G) + s.L0 w x / (2 * s.Z x)) + Ms x * (T * r) ^ 2 / (T * s.sq r x)
    field_simp
  · rw [show (fun x => (s.renum T).V x * (s.renum T).P x) = fun x => T * (s.V x * s.P x) from funext fun x => by rw [rn_V hT g]; exact mul_assoc _ _ _]
    refine ((E.ey x).const_mul T).congr_deriv ?_
    rw [rn_V hT g, rn_a hT g]; show _ = T * s.V x * (s.ν + s.P x * s.a x) - (m0 x + 4 * ms x) * (T * s.n x); ring
  · rw [show (fun x => (s.renum T).V x * (s.renum T).Q x) = fun x => T * (s.V x * s.Q x) from funext fun x => by rw [rn_V hT g]; exact mul_assoc _ _ _]
    refine ((E.ek x).const_mul T).congr_deriv ?_
    rw [rn_V hT g, rn_a hT g]; show _ = T * s.V x * (s.μ + s.Q x * s.a x) - (m0 x + 4 * ms x) * (T * s.n x); ring
  · rw [show (fun x => (s.renum T).V x * (s.renum T).ζ x) = fun x => T * (s.V x * s.ζ x) from funext fun x => by rw [rn_V hT g]; exact mul_assoc _ _ _]
    refine ((E.en x).const_mul T).congr_deriv ?_
    rw [rn_V hT g]; show _ = T * s.V x * s.y x; ring
  · rw [show (fun x => (s.renum T).V x * (s.renum T).ξ x) = fun x => T * (s.V x * s.ξ x) from funext fun x => by rw [rn_V hT g]; exact mul_assoc _ _ _]
    refine ((E.em x).const_mul T).congr_deriv ?_
    rw [rn_V hT g]; show _ = T * s.V x * (s.κ x + s.u w x * tau / kk w.c); ring
  · rw [rn_a hT g]; exact E.eP x
  · rw [rn_a hT g]; exact E.eQ x
  · rw [rn_d hT g, rn_yk hT g]; linear_combination T * E.rest x
  · have q := sq0 x
    rw [rn_d hT g, rn_yk hT g, rn_sq hT g]
    have e : Ms x * (2 * (s.renum T).n x * (T * deriv s.n x) - deriv (s.renum T).Z x * (T * r) ^ 2) / (2 * (T * s.sq r x)) = T * (Ms x * (2 * s.n x * deriv s.n x - deriv s.Z x * r ^ 2) / (2 * s.sq r x)) := by
      show Ms x * (2 * (T * s.n x) * (T * deriv s.n x) - deriv s.Z x * (T * r) ^ 2) / (2 * (T * s.sq r x)) = _; field_simp
    rw [e]; linear_combination T * E.stream x
end
end LCC21
