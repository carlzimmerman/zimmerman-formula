import LCC21_World8
import LCC21_World9
import LCC21_Renum
/-! THE WORLD, written out: its stuff, and that the action allows it. -/
set_option linter.unusedSectionVars false
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC21.World
open LCC1 LCC3
open Real (sin cos exp)

section
variable {c : Par} {om : ℝ} (h0 : 0 < om) (h1 : om ≤ 1 / 1000)
include h0 h1

lemma k_E1 : Continuous (E1 c om) := by
  obtain ⟨a, b, d⟩ := k_w (om := om); have n := k_NN (om := om); have e := (cEE c h0 h1).continuous
  have p : Continuous (ph om) := by unfold ph; fun_prop
  have q : Continuous (ph1 om) := by unfold ph1; fun_prop
  exact Continuous.div (by fun_prop) n fun x => (NN_pos h0 x).ne'
lemma k_qh : Continuous (qh om) ∧ Continuous (qh1 om) := by
  obtain ⟨a, b, d⟩ := k_w (om := om); have n := k_NN (om := om)
  have p : Continuous (ph om) := by unfold ph; fun_prop
  have q : Continuous (ph1 om) := by unfold ph1; fun_prop
  have z := fun x => (NN_pos h0 x).ne'
  exact ⟨(a.mul p).sub (a.div n z), (((b.mul p).add (a.mul q)).sub (b.div n z)).add ((a.pow 2).div (n.pow 2) fun x => pow_ne_zero 2 (z x))⟩
lemma k_jj : Continuous (jj c om) ∧ Continuous (j1 c om) := by
  obtain ⟨a, b, d⟩ := k_w (om := om); have n := k_NN (om := om); have e := (cEE c h0 h1).continuous; have l := k_ll (c := c) h0 h1; have f := k_E1 (c := c) h0 h1
  have z := fun x => (NN_pos h0 x).ne'; have y := fun x => (EE_pos c h0 h1 x).ne'; have v := fun x => mul_ne_zero (ll_pos c h0 h1 x).ne' (NN_pos h0 x).ne'
  have j := (cjj c h0 h1).continuous
  exact ⟨j, (Continuous.div (by fun_prop) (l.mul n) v).sub (j.mul ((f.div (continuous_const.mul e) fun x => mul_ne_zero two_ne_zero (y x)).add (a.div n z)))⟩
omit h0 h1 in
lemma k_T1 : Continuous T1 := by
  have b := BB_cont; have f := cFF.continuous
  exact Continuous.div (by fun_prop) (f.mul f.sqrt) fun x => mul_ne_zero (FF_pos x).ne' (Real.sqrt_pos.2 (FF_pos x)).ne'
lemma k_J1 : Continuous (J1 c om) := by
  have b := k_bb h0 h1; have q := (k_qh h0 h1).1; have k := (ckf c h0 h1).continuous; have t := k_T1; have j := (k_jj (c := c) h0 h1).2
  unfold J1; fun_prop
lemma k_py : Continuous (py c om) := by
  obtain ⟨a, b, d⟩ := k_w (om := om); have n := k_NN (om := om); have e := (cEE c h0 h1).continuous; have f := k_E1 (c := c) h0 h1; have q := (k_qh h0 h1).1; have j := (k_jj (c := c) h0 h1).1; have t := cTT.continuous
  have p : Continuous (ph om) := by unfold ph; fun_prop
  have p1 : Continuous (ph1 om) := by unfold ph1; fun_prop
  have z := fun x => (NN_pos h0 x).ne'; have y := fun x => (EE_pos c h0 h1 x).ne'
  have i1 : Continuous fun x => w0 om x ^ 2 * ph om x / NN om x := Continuous.div (by fun_prop) n z
  have i2 : Continuous fun x => w0 om x * ph om x * E1 c om x / (2 * EE c om x) := Continuous.div (by fun_prop) (continuous_const.mul e) fun x => mul_ne_zero two_ne_zero (y x)
  have i3 : Continuous fun x => w0 om x ^ 2 / NN om x := (a.pow 2).div n z
  exact Continuous.div (by fun_prop) e y
lemma k_rh : Continuous (rh c om) := by
  have e := (cEE c h0 h1).continuous; have f := k_E1 (c := c) h0 h1; obtain ⟨q, q1⟩ := k_qh h0 h1; have j := (k_jj (c := c) h0 h1).1
  have y := fun x => (EE_pos c h0 h1 x).ne'
  have i1 : Continuous fun x => qh1 om x / EE c om x := q1.div e y
  have i2 : Continuous fun x => qh om x * E1 c om x / (2 * EE c om x ^ 2) := (q.mul f).div (by fun_prop) fun x => mul_ne_zero two_ne_zero (pow_ne_zero 2 (y x))
  have i3 : Continuous fun x => 3 * qh om x ^ 2 / EE c om x := Continuous.div (by fun_prop) e y
  unfold rh; fun_prop
lemma k_ms : Continuous (Ms c om) ∧ Continuous (ms c om) := by
  obtain ⟨a, b, d⟩ := k_w (om := om); have n := k_NN (om := om); have l := k_ll (c := c) h0 h1; have b' := k_bb h0 h1; have p := k_py (c := c) h0 h1
  have q : Continuous (ph om) := by unfold ph; fun_prop
  have z := fun x => (NN_pos h0 x).ne'
  have i1 : Continuous fun x => 1 / NN om x := continuous_const.div n z
  have i2 : Continuous fun x => √(NN om x ^ 2 - bb om x ^ 2 / 4) := Continuous.sqrt (by fun_prop)
  refine ⟨by unfold Ms; fun_prop, Continuous.div (by fun_prop) (by fun_prop) fun x => mul_ne_zero (r0_bd c).1.ne' ?_⟩
  have := (s1_bd h0 h1 x).1; exact (by linarith : (0 : ℝ) < 1 + 2 * w1 om x).ne'
lemma k_m0 : Continuous (M0 c om) ∧ Continuous (m0 c om) := by
  have n := k_NN (om := om); have l := k_ll (c := c) h0 h1; have b := k_bb h0 h1; have p := k_py (c := c) h0 h1; have r := k_rh (c := c) h0 h1; have J := k_J1 (c := c) h0 h1; have m := (k_ms (c := c) h0 h1).2
  exact ⟨by unfold M0; fun_prop, by unfold m0; fun_prop⟩
lemma per_m (x : ℝ) : M0 c om (x + 2 * Real.pi) = M0 c om x ∧ m0 c om (x + 2 * Real.pi) = m0 c om x ∧ Ms c om (x + 2 * Real.pi) = Ms c om x ∧ ms c om (x + 2 * Real.pi) = ms c om x := by
  obtain ⟨_, _, p0, p1, p2, pH, pN, pp, pq, pb, pT, pU⟩ := per_all (om := om) x
  obtain ⟨e, e1, l, r, r1, j, jp, k, J⟩ := per_c (c := c) (om := om) x
  have q : qh om (x + 2 * Real.pi) = qh om x := by unfold qh; rw [p0, pp, pN]
  have q1 : qh1 om (x + 2 * Real.pi) = qh1 om x := by unfold qh1; rw [p0, p1, pp, pq, pN]
  have P : py c om (x + 2 * Real.pi) = py c om x := by unfold py; rw [p0, p1, pp, pq, pN, e, e1, q, pT, j]
  have R : rh c om (x + 2 * Real.pi) = rh c om x := by unfold rh; rw [q, q1, e, e1, j]
  have S : ms c om (x + 2 * Real.pi) = ms c om x := by unfold ms; rw [l, pN, P, pb, pp, p1]
  refine ⟨?_, ?_, ?_, S⟩
  · unfold M0; rw [l, pb, R, pN, P]
  · unfold m0; rw [l, pb, J, S]
  · unfold Ms; rw [l, pN, P, pb]
lemma M0_pos (x : ℝ) : 0 < M0 c om x := lt_of_lt_of_le (mul_pos (UU_pos h0) (by norm_num)) (M0_ge h0 h1 x)
lemma m0_pos (x : ℝ) : 0 < m0 c om x := lt_of_lt_of_le (mul_pos (UU_pos h0) (div_pos (by norm_num) (r0_bd c).1)) (m0_ge h0 h1 x)
theorem hp : Heap (2 * Real.pi) (M0 c om) (m0 c om) (Ms c om) (ms c om) :=
  ⟨⟨(k_m0 h0 h1).1, (k_m0 h0 h1).2, (k_ms h0 h1).1, (k_ms h0 h1).2⟩, per_m h0 h1, fun x => ⟨(M0_pos h0 h1 x).le, (m0_pos h0 h1 x).le, (Ms_bd h0 h1 x).1, (ms_bd h0 h1 x).1⟩⟩
variable (c om) in
/-- THE WORLD: the sheets, their slices numbered so that the streams run at dx/dt = 1 -/
noncomputable def world : Sheet := (sheet c om).renum 2
theorem w_good : Good (world c om) 1 (2 * Real.pi) := by have := good_renum two_pos (good (c := c) h0 h1); rwa [show (2 : ℝ) * (1 / 2) = 1 by norm_num] at this
theorem w_eqs : Eqs (law c om) (world c om) 1 (tau c om) (M0 c om) (m0 c om) (Ms c om) (ms c om) := by have := eqs_renum two_pos (good (c := c) h0 h1) (eqs h0 h1); rwa [show (2 : ℝ) * (1 / 2) = 1 by norm_num] at this
/-- THE ACTION ALLOWS THIS WORLD -/
theorem allows (J : Set ℝ) : LCC12.Steady (law c om) (heap (M0 c om) (m0 c om) (Ms c om) (ms c om)) J ((world c om).story 1).F ((world c om).story 1).l :=
  allowed (by have := Real.pi_pos; linarith) (w_good h0 h1) law_smooth (hp h0 h1) (w_eqs h0 h1) J
end
end LCC21.World
#print axioms LCC21.World.allows
