import LCC21_World4
/-! THE WORLD, written out: every equation of the action holds at every height. -/
set_option linter.unusedSectionVars false
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC21.World
open LCC1 LCC3
open Real (sin cos exp)

section
variable {c : Par} {om : ℝ} (h0 : 0 < om) (h1 : om ≤ 1 / 1000)
include h0 h1
lemma mtot (x : ℝ) : m0 c om x + 4 * ms c om x = Ln c om / (8 * Real.pi * c.G) * (ll c om x * bb om x ^ 2 / r0 c + 2 * J1 c om x) := by unfold m0 UU; ring
lemma root_ne (x : ℝ) : √(NN om x ^ 2 - bb om x ^ 2 / 4) ≠ 0 := (Real.sqrt_pos.2 (root_pos h0 h1 x)).ne'
lemma Ms_sq (x : ℝ) : Ms c om x / (sheet c om).sq (1 / 2) x = 2 * (Ln c om / (8 * Real.pi * c.G)) * ll c om x * NN om x * py c om x / Ln c om := by
  have L := (Ln_pos (c := c) h0).ne'; have s := root_ne h0 h1 x
  rw [r_sq h0 h1]; unfold Ms UU; generalize √(NN om x ^ 2 - bb om x ^ 2 / 4) = t at s ⊢; field_simp
lemma jj_eq (x : ℝ) : jj c om x = r0 c * w0 om x * (1 + 2 * w1 om x) / (ll c om x * NN om x) := rfl
lemma rel_E (x : ℝ) : NN om x * ll c om x ^ 2 = 1 - c.eps * r0 c ^ 2 * (1 + 2 * w1 om x) ^ 2 - NN om x ^ 2 * ph om x ^ 2 := by rw [ll_sq c h0 h1]; exact (NE_bd c h0 h1 x).2.2
lemma py_eq (x : ℝ) : py c om x = (w0 om x ^ 2 * ph om x / NN om x + w1 om x * ph om x + w0 om x * ph1 om x - w0 om x * ph om x * E1 c om x / (2 * ll c om x ^ 2) + qh om x ^ 2 - ll c om x ^ 2 * (2 * dl c om * TT x * jj c om x + c.eps * jj c om x ^ 2 - w0 om x ^ 2 / NN om x)) / ll c om x ^ 2 := by
  rw [ll_sq c h0 h1]; rfl
lemma rh_eq (x : ℝ) : rh c om x = 1 - 2 * (qh1 om x / ll c om x ^ 2 - qh om x * E1 c om x / (2 * (ll c om x ^ 2) ^ 2)) - 3 * qh om x ^ 2 / ll c om x ^ 2 - c.eps * jj c om x ^ 2 := by rw [ll_sq c h0 h1]; rfl

/-- clock's rate -/
lemma q00 (x : ℝ) : HasDerivAt (fun x => (sheet c om).V x * (-(2 * (sheet c om).q x / ((sheet c om).n x ^ 2 * (sheet c om).X x)) / (16 * Real.pi * (law c om).c.G) - ((sheet c om).y x * (sheet c om).P x + (sheet c om).κ x * (sheet c om).Q x) / (2 * (sheet c om).n x ^ 2)))
    ((sheet c om).V x * ((-((sheet c om).q x * ((sheet c om).q x - 2 * (sheet c om).a x)) / ((sheet c om).n x ^ 2 * (sheet c om).X x) + (law c om).Lam / (sheet c om).n x ^ 2) / (16 * Real.pi * (law c om).c.G) - (sheet c om).L0 (law c om) x / (2 * (sheet c om).n x ^ 2) + ((sheet c om).y x * (sheet c om).P x + (sheet c om).κ x * (sheet c om).Q x) * (sheet c om).a x / (sheet c om).n x ^ 2)
      + M0 c om x / (2 * (sheet c om).n x) + 2 * Ms c om x / (sheet c om).sq (1 / 2) x + (m0 c om x + 4 * ms c om x) * ((sheet c om).y x + (sheet c om).κ x) / (2 * (sheet c om).n x)) x := by
  have L := (Ln_pos (c := c) h0).ne'; have G := c.hG.ne'; have p := Real.pi_ne_zero; have r := (r0_bd c).1.ne'
  have f : (fun x => (sheet c om).V x * (-(2 * (sheet c om).q x / ((sheet c om).n x ^ 2 * (sheet c om).X x)) / (16 * Real.pi * (law c om).c.G) - ((sheet c om).y x * (sheet c om).P x + (sheet c om).κ x * (sheet c om).Q x) / (2 * (sheet c om).n x ^ 2))) =
      fun x => -(1 / (8 * Real.pi * c.G)) * (bb om x ^ 2 * qh om x / (NN om x * ll c om x) + r0 c * ((NN om x + w0 om x ^ 2) * (bb om x ^ 2 * kf c om x) / NN om x ^ 2)) := by
    funext x
    have l := (ll_pos c h0 h1 x).ne'; have n := (NN_pos h0 x).ne'
    rw [r_V h0 h1, r_q h0 h1, r_yP h0 h1]
    show _ * (-(2 * qh om x / ((Ln c om * NN om x) ^ 2 * (Ln c om ^ 2 * EE c om x))) / (16 * Real.pi * c.G) - _ / (2 * (Ln c om * NN om x) ^ 2)) = _
    rw [← ll_sq c h0 h1 x]; field_simp; ring
  rw [f]
  have l := (ll_pos c h0 h1 x).ne'; have n := (NN_pos h0 x).ne'
  have d1 := (((dbb h0 h1 x).fun_pow 2).fun_mul (dqh h0 h1 x)).fun_div ((dNN om x).fun_mul (dll c h0 h1 x)) (mul_ne_zero n l)
  have d2 := (((dNN om x).fun_add ((dw0 om x).fun_pow 2)).fun_mul (dJJ c h0 h1 x)).fun_div ((dNN om x).fun_pow 2) (pow_ne_zero 2 n)
  refine ((d1.fun_add (d2.const_mul (r0 c))).const_mul (-(1 / (8 * Real.pi * c.G)))).congr_deriv ?_
  have A := Alg.a00 (N := NN om x) (l := ll c om x) (b := bb om x) (w := w0 om x) (w1 := w1 om x) (q := qh om x) (q1 := qh1 om x) (E1 := E1 c om x) (k := kf c om x) (J1 := J1 c om x) (eps := c.eps) (p := py c om x) n l G L r p (jj_eq h0 h1 x)
  rw [r_V h0 h1, r_q h0 h1, r_a h0 h1, r_L0 h0 h1, r_yP h0 h1, r_yk h0 h1, mtot h0 h1, mul_div_assoc 2 (Ms c om x), Ms_sq h0 h1]
  show _ = _ * ((_ / ((Ln c om * NN om x) ^ 2 * (Ln c om ^ 2 * EE c om x)) + -1 / Ln c om ^ 2 / (Ln c om * NN om x) ^ 2) / (16 * Real.pi * c.G) - _ / (2 * (Ln c om * NN om x) ^ 2) + _ / (Ln c om * NN om x) ^ 2) + M0 c om x / (2 * (Ln c om * NN om x)) + _ + _ / (2 * (Ln c om * NN om x))
  unfold M0 UU
  rw [rh_eq h0 h1, ← ll_sq c h0 h1 x, ← A]
  unfold JJ; push_cast; ring
/-- length along the height -/
lemma q11 (x : ℝ) : (-((sheet c om).q x * (2 * (sheet c om).a x + (sheet c om).q x)) / (sheet c om).X x ^ 2 - (law c om).Lam / (sheet c om).X x) / (16 * Real.pi * (law c om).c.G) + (sheet c om).L0 (law c om) x / (2 * (sheet c om).X x) - (sheet c om).u (law c om) x * ((sheet c om).P x ^ 2 / 2 / (sheet c om).pp x) = 0 := by
  have L := (Ln_pos (c := c) h0).ne'; have G := c.hG.ne'; have p := Real.pi_ne_zero
  have l := (ll_pos c h0 h1 x).ne'; have n := (NN_pos h0 x).ne'
  rw [r_push2 h0 h1, r_L0 h0 h1, r_q h0 h1, r_a h0 h1]
  show (_ / (Ln c om ^ 2 * EE c om x) ^ 2 - -1 / Ln c om ^ 2 / (Ln c om ^ 2 * EE c om x)) / (16 * Real.pi * c.G) + _ / (2 * (Ln c om ^ 2 * EE c om x)) - _ = 0
  rw [← ll_sq c h0 h1 x]
  exact Alg.a11 (f := ph om x) n l G L p (jj_eq h0 h1 x) rfl (rel_E h0 h1 x)
/-- lengths along the sheets -/
lemma q22 (x : ℝ) : HasDerivAt (fun x => (sheet c om).V x * (((sheet c om).a x + (sheet c om).q x) / ((sheet c om).X x * (sheet c om).Z x)) / (16 * Real.pi * (law c om).c.G))
    ((sheet c om).V x * ((-((sheet c om).q x ^ 2) / ((sheet c om).X x * (sheet c om).Z x) - (law c om).Lam / (sheet c om).Z x) / (16 * Real.pi * (law c om).c.G) + (sheet c om).L0 (law c om) x / (2 * (sheet c om).Z x)) + Ms c om x * (1 / 2) ^ 2 / (sheet c om).sq (1 / 2) x) x := by
  have L := (Ln_pos (c := c) h0).ne'; have G := c.hG.ne'; have p := Real.pi_ne_zero
  have f : (fun x => (sheet c om).V x * (((sheet c om).a x + (sheet c om).q x) / ((sheet c om).X x * (sheet c om).Z x)) / (16 * Real.pi * (law c om).c.G)) = fun x => NN om x * (w0 om x * ph om x) / ll c om x / (16 * Real.pi * c.G) := by
    funext x
    have l := (ll_pos c h0 h1 x).ne'; have n := (NN_pos h0 x).ne'; have b := (bb_pos h0 x).ne'
    rw [r_V h0 h1, r_q h0 h1, r_a h0 h1]
    show _ * (_ / (Ln c om ^ 2 * EE c om x * (Ln c om ^ 2 * bb om x ^ 2))) / (16 * Real.pi * c.G) = _
    rw [← ll_sq c h0 h1 x]; unfold qh; field_simp; ring
  rw [f]
  have l := (ll_pos c h0 h1 x).ne'; have n := (NN_pos h0 x).ne'; have b := (bb_pos h0 x).ne'
  refine ((((dNN om x).fun_mul ((dw0 om x).fun_mul (dph om x))).fun_div (dll c h0 h1 x) l).div_const (16 * Real.pi * c.G)).congr_deriv ?_
  have A := Alg.a22 (q := qh om x) (w1 := w1 om x) (f1 := ph1 om x) (E1 := E1 c om x) (d := dl c om) (T := TT x) (eps := c.eps) n l b G L p (show kf c om x * jj c om x = dl c om * TT x * jj c om x + c.eps * jj c om x ^ 2 by unfold kf; ring) rfl (py_eq h0 h1 x)
  rw [r_V h0 h1, r_q h0 h1, r_L0 h0 h1, mul_div_right_comm (Ms c om x), Ms_sq h0 h1]
  show _ = _ * ((_ / (Ln c om ^ 2 * EE c om x * (Ln c om ^ 2 * bb om x ^ 2)) - -1 / Ln c om ^ 2 / (Ln c om ^ 2 * bb om x ^ 2)) / (16 * Real.pi * c.G) + _ / (2 * (Ln c om ^ 2 * bb om x ^ 2))) + _
  rw [← ll_sq c h0 h1 x, ← A]; ring
end
end LCC21.World
