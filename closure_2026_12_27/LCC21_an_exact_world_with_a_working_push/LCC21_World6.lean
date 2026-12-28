import LCC21_World5
/-! THE WORLD, written out: the equations of the potentials, of the flux, of the vectors, and that no kind of matter feels a force. -/
set_option linter.unusedSectionVars false
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC21.World
open LCC1 LCC3
open Real (sin cos exp)

section
variable {c : Par} {om : ℝ} (h0 : 0 < om) (h1 : om ≤ 1 / 1000)
include h0 h1
lemma VP (x : ℝ) : (sheet c om).V x * (sheet c om).P x = -(Ln c om ^ 2 / (4 * Real.pi * c.G)) * (NN om x * JJ c om x) := by
  have L := (Ln_pos (c := c) h0).ne'; have G := c.hG.ne'; have p := Real.pi_ne_zero; have l := (ll_pos c h0 h1 x).ne'
  rw [r_V h0 h1]; show _ * -(kf c om x / (4 * Real.pi * c.G * Ln c om ^ 2 * ll c om x)) = _
  unfold JJ; field_simp
lemma qy (x : ℝ) : HasDerivAt (fun x => (sheet c om).V x * (sheet c om).P x) ((sheet c om).V x * ((sheet c om).ν + (sheet c om).P x * (sheet c om).a x) - (m0 c om x + 4 * ms c om x) * (sheet c om).n x) x := by
  have L := (Ln_pos (c := c) h0).ne'; have G := c.hG.ne'; have p := Real.pi_ne_zero; have r := (r0_bd c).1.ne'
  have l := (ll_pos c h0 h1 x).ne'; have n := (NN_pos h0 x).ne'
  rw [show (fun x => (sheet c om).V x * (sheet c om).P x) = fun x => -(Ln c om ^ 2 / (4 * Real.pi * c.G)) * (NN om x * JJ c om x) from funext fun x => VP h0 h1 x]
  refine (((dNN om x).fun_mul (dJJ c h0 h1 x)).const_mul _).congr_deriv ?_
  rw [r_V h0 h1, r_a h0 h1, mtot h0 h1]
  exact Alg.ay n l G L r p
lemma qn (x : ℝ) : HasDerivAt (fun x => (sheet c om).V x * (sheet c om).ζ x) ((sheet c om).V x * (sheet c om).y x) x := by
  have f : (fun x => (sheet c om).V x * (sheet c om).ζ x) = fun x => Ln c om ^ 4 * ∫ t in (0 : ℝ)..x, gz c om t := by
    funext x
    have l := (ll_pos c h0 h1 x).ne'; have n := (NN_pos h0 x).ne'; have b := (bb_pos h0 x).ne'
    rw [r_V h0 h1]; show _ * ((∫ t in (0 : ℝ)..x, gz c om t) / (NN om x * ll c om x * bb om x ^ 2)) = _; field_simp
  have n := (NN_pos h0 x).ne'
  rw [f]
  refine ((intervalIntegral.integral_hasDerivAt_right ((k_gz h0 h1).intervalIntegrable _ _) ((k_gz h0 h1).stronglyMeasurableAtFilter _ _) (k_gz h0 h1).continuousAt).const_mul _).congr_deriv ?_
  rw [r_V h0 h1]; show _ = _ * ((Y0 c om - RR c om x) / NN om x); unfold gz; field_simp
lemma qm (x : ℝ) : HasDerivAt (fun x => (sheet c om).V x * (sheet c om).ξ x) ((sheet c om).V x * ((sheet c om).κ x + (sheet c om).u (law c om) x * tau c om / kk (law c om).c)) x := by
  have f : (fun x => (sheet c om).V x * (sheet c om).ξ x) = fun x => Ln c om ^ 4 * ∫ t in (0 : ℝ)..x, gx c om t := by
    funext x
    have l := (ll_pos c h0 h1 x).ne'; have n := (NN_pos h0 x).ne'; have b := (bb_pos h0 x).ne'
    rw [r_V h0 h1]; show _ * ((∫ t in (0 : ℝ)..x, gx c om t) / (NN om x * ll c om x * bb om x ^ 2)) = _; field_simp
  have n := NN_pos h0 x; have l := ll_pos c h0 h1 x; have L := (Ln_pos (c := c) h0).ne'; have k := (kk_pos c).ne'
  rw [f]
  refine ((intervalIntegral.integral_hasDerivAt_right ((k_gx h0 h1).intervalIntegrable _ _) ((k_gx h0 h1).stronglyMeasurableAtFilter _ _) (k_gx h0 h1).continuousAt).const_mul _).congr_deriv ?_
  have a : |R1 c om x| = |jj c om x| * (ll c om x * NN om x) := by unfold jj; rw [abs_div, abs_of_pos (mul_pos l n)]; field_simp
  have l' := l.ne'; have n' := n.ne'
  rw [r_V h0 h1, r_u h0 h1]; show _ = _ * (-(r0 c + Y0 c om) / NN om x + |jj c om x| / Ln c om * tau c om / kk c); unfold gx; rw [a]; field_simp; ring
lemma dnyk (x : ℝ) : deriv (fun x => (sheet c om).n x * ((sheet c om).y x + (sheet c om).κ x)) x = -(Ln c om * R1 c om x) := by
  have f : (fun x => (sheet c om).n x * ((sheet c om).y x + (sheet c om).κ x)) = fun x => -(Ln c om) * (r0 c + RR c om x) := by
    funext x
    have n := (NN_pos h0 x).ne'
    rw [r_yk h0 h1]; show Ln c om * NN om x * _ = _; unfold RR NN at *; field_simp; ring
  rw [f, (((dRR c x).const_add (r0 c)).const_mul _).deriv]; ring
/-- the streams: gravity's pull, the turning of the sheets and the push cancel -/
lemma stream_eq (x : ℝ) : ms c om x * R1 c om x = 2 * UU c om * ll c om x * NN om x * py c om x * (NN om x * w0 om x - bb om x ^ 2 * qh om x / 4) := by
  have n := (NN_pos h0 x).ne'; have r := (r0_bd c).1.ne'; have s : 1 + 2 * w1 om x ≠ 0 := by have := (s1_bd h0 h1 x).1; exact (by linarith : (0 : ℝ) < 1 + 2 * w1 om x).ne'
  unfold ms R1 qh; field_simp; ring
/-- what rests: gravity's pull on its rest mass and the push on its calm charge cancel -/
lemma rest_eq (x : ℝ) : M0 c om x * w0 om x = m0 c om x * R1 c om x := by
  have n := (NN_pos h0 x).ne'; have l := (ll_pos c h0 h1 x).ne'; have r := (r0_bd c).1.ne'
  have B := Alg.bal (N := NN om x) (l := ll c om x) (b := bb om x) (w := w0 om x) (w1 := w1 om x) (w2 := w2 om x) (f := ph om x) (f1 := ph1 om x) (q := qh om x) (q1 := qh1 om x) (E1 := E1 c om x) (T := TT x) (T1 := T1 x) (d := dl c om) (k := kf c om x) (J1 := J1 c om x) (eps := c.eps) (p := py c om x)
    n l (jj_eq h0 h1 x) rfl rfl (rel_E h0 h1 x) (by rw [ll_sq c h0 h1]; rfl) (w_T1 om x) rfl (by rw [ll_sq c h0 h1]; rfl) (py_eq h0 h1 x)
  rw [← rh_eq h0 h1] at B
  have S := stream_eq (c := c) h0 h1 x
  have q : NN om x * qh om x = w0 om x * (NN om x * ph om x - 1) := by unfold qh; field_simp
  have e : m0 c om x * R1 c om x = UU c om * (ll c om x * bb om x ^ 2 / r0 c + 2 * J1 c om x) * R1 c om x - 4 * (ms c om x * R1 c om x) := by unfold m0; ring
  have e1 : UU c om * (ll c om x * bb om x ^ 2 / r0 c + 2 * J1 c om x) * R1 c om x = UU c om * (w0 om x * ((1 + 2 * w1 om x) * (ll c om x * bb om x ^ 2 + 2 * r0 c * J1 c om x))) := by unfold R1; field_simp
  rw [e, e1, S]; unfold M0
  linear_combination (-(UU c om)) * B - (2 * UU c om * ll c om x * py c om x * bb om x ^ 2) * q

/-- EVERY EQUATION HOLDS -/
theorem eqs : Eqs (law c om) (sheet c om) (1 / 2) (tau c om) (M0 c om) (m0 c om) (Ms c om) (ms c om) where
  e00 := q00 h0 h1
  e11 := q11 h0 h1
  e22 := q22 h0 h1
  ey := qy h0 h1
  ek := qy h0 h1
  en := qn h0 h1
  em := qm h0 h1
  eP x := by rw [r_dy h0 h1, r_push h0 h1, jl h0 h1]; ring
  eQ := r_dk h0 h1
  rest x := by
    rw [(v_n h0 h1 x).deriv, dnyk h0 h1]; linear_combination (Ln c om) * rest_eq (c := c) h0 h1 x
  stream x := by
    have S := stream_eq (c := c) h0 h1 x
    have L := (Ln_pos (c := c) h0).ne'; have s := root_ne h0 h1 x
    rw [(v_n h0 h1 x).deriv, (v_Z h0 h1 x).deriv, dnyk h0 h1, r_sq h0 h1]
    have e : Ms c om x * (2 * (sheet c om).n x * (Ln c om * w0 om x) - Ln c om ^ 2 * (2 * bb om x ^ 2 * qh om x) * (1 / 2) ^ 2) / (2 * (Ln c om * √(NN om x ^ 2 - bb om x ^ 2 / 4))) = Ln c om * (2 * UU c om * ll c om x * NN om x * py c om x * (NN om x * w0 om x - bb om x ^ 2 * qh om x / 4)) := by
      show Ms c om x * (2 * (Ln c om * NN om x) * (Ln c om * w0 om x) - _) / _ = _
      unfold Ms; generalize √(NN om x ^ 2 - bb om x ^ 2 / 4) = t at s ⊢; field_simp; ring
    rw [e, ← S]; ring
  thr := by
    show HasDerivAt (fun m => c.D0 * exp (tau c om * (m - m1 c om) / c.D0)) (tau c om) (m1 c om)
    have a := ((((hasDerivAt_id (m1 c om)).sub_const (m1 c om)).const_mul (tau c om)).div_const c.D0).exp.const_mul c.D0
    have := c.h0.ne'
    exact a.congr_deriv (by simp; field_simp)
  first := r_first h0 h1
end
end LCC21.World
