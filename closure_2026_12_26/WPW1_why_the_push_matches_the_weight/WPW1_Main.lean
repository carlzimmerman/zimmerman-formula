import WPW1_Space
import WPW1_Where
/-! W4, W8, W10 and X5; then everything in one place, against the frozen statements, with the axioms each proof rests on. -/
open MeasureTheory Set Filter Topology
namespace WPW1
open NCC1

/-- an event at the distance r, in the plane theta = pi/2 -/
noncomputable def spot (r : ℝ) : Event := ![0, r, Real.pi / 2, 0]
lemma spot_in (r : ℝ) : spot r 2 ∈ Ioo 0 Real.pi := by
  have := Real.pi_pos
  exact ⟨show (0 : ℝ) < Real.pi / 2 by linarith, show Real.pi / 2 < Real.pi by linarith⟩

/-- the integral of Q where Q(s) = s - k s^2 -/
lemma pot_shape {Q : ℝ → ℝ} (hQ : Fluid Q) {k s1 g : ℝ} (hk : ∀ s ∈ Ioo 0 s1, Q s = s - k * s ^ 2) (hg : g ∈ Ioo 0 s1) : ∫ z in (0 : ℝ)..g, Q z = g ^ 2 / 2 - k * g ^ 3 / 3 := by
  have p := (none_iff hQ (hg.1.trans hg.2)).2 ⟨k, hk⟩ g hg
  unfold press at p
  rw [hk g hg] at p
  linarith

theorem w10 : W10 := fun G R Q B hG hQ gal x h1 h2 => by
  refine ⟨w10a gal h1 h2 hG, fun k s1 hk hc u0 lt => ?_⟩
  obtain ⟨n0, a0, _, _, _, _, v0, v1⟩ := gal.pos _ h1
  have r0 := h1.1
  have s0 := Real.sin_pos_of_mem_Ioo h2
  have g0 := pull_pos hG hQ gal h1 hc
  have e := push_pull hG hQ gal h1 hc
  rw [u0, add_zero, one_mul] at e
  have I := pot_shape hQ hk ⟨g0, lt⟩
  have q := hk _ ⟨g0, lt⟩
  have p0 := Real.pi_pos.ne'
  have G0 := hG.ne'
  have n1 := n0.ne'
  have a1 := a0.ne'
  have r1 := r0.ne'
  have s1' := s0.ne'
  have gg : (deriv B.N (x 1) / B.N (x 1)) * (deriv B.N (x 1) / B.N (x 1)) = B.pull (x 1) ^ 2 * B.A (x 1) ^ 2 := by unfold Body.pull; field_simp
  refine ⟨?_, fun i hi => ?_⟩
  · simp only [Matrix.add_apply, fluid_diag n0, own, NCC1.round, Matrix.diagonal_apply_eq, Matrix.cons_val, gg, lagr, ← e, I, q]
    field_simp; ring
  · obtain rfl | rfl : i = 2 ∨ i = 3 := by revert hi; revert i; decide
    all_goals
      simp only [Matrix.add_apply, fluid_diag n0, own, NCC1.round, Matrix.diagonal_apply_eq, Matrix.cons_val, lagr, ← e, I, q]
      field_simp; ring

theorem w4 : W4 := fun G s1 Q hG h1 hQ less => by
  have p0 := Real.pi_pos.ne'
  have G0 := hG.ne'
  refine ⟨⟨fun H => ?_, fun ⟨k, _, hk⟩ R B gal x x1 x2 hc u0 lt => ?_⟩, fun k k0 hk => ?_⟩
  · -- a galaxy with the pull s everywhere, for each s
    have none : ∀ s ∈ Ioo 0 s1, press Q s = 0 := fun s hs => by
      obtain ⟨R, B, R0, gal, all⟩ := g7 G s 1 Q hG hQ hs.1 (less s hs.1).2 (less s hs.1).1 one_pos
      have x1 : spot (R / 2) 1 ∈ Ioo 0 R := ⟨show (0 : ℝ) < R / 2 by linarith, show R / 2 < R by linarith⟩
      obtain ⟨p, _, u0, c0, _⟩ := all _ x1
      have a := H R B gal _ x1 (spot_in _) c0 u0 (by rw [p]; exact hs.2)
      rw [w1a gal x1 (spot_in _) hG, w1b gal x1 (spot_in _) hG hQ c0 u0, p, mul_add] at a
      have z : -(16 * Real.pi * G) * (press Q s / (4 * Real.pi * G)) = 0 := by linarith
      have : -(16 * Real.pi * G) * (press Q s / (4 * Real.pi * G)) = -4 * press Q s := by field_simp; ring
      linarith
    obtain ⟨k, hk⟩ := (none_iff hQ h1).1 none
    have h2 : 0 < s1 / 2 := by linarith
    have l := (less _ h2).2
    rw [hk _ ⟨h2, by linarith⟩] at l
    exact ⟨k, pos_of_mul_pos_left (by linarith : 0 < k * (s1 / 2) ^ 2) (sq_nonneg _), hk⟩
  · rw [w1a gal x1 x2 hG, w1b gal x1 x2 hG hQ hc u0, (none_iff hQ h1).2 ⟨k, hk⟩ _ ⟨pull_pos hG hQ gal x1 hc, lt⟩]
    ring
  · exact (law_of_limit hQ less (limit_of_shape h1 hk)).1 k0 G hG

theorem w8 : W8 := fun G R Q B hG hQ gal r hr fil less u0 w hw slow => by
  have h := g2 G R Q B hG hQ gal r hr fil less w hw slow
  have c0 := fil r hr.1 le_rfl
  have g0 := pull_pos hG hQ gal hr c0
  have e := push_pull hG hQ gal hr c0
  rw [u0, add_zero, one_mul] at e
  rw [← e] at h
  have r0 := hr.1
  have s : (1 - Q (B.pull r) / B.pull r) - G * B.stars r / (r ^ 2 * B.pull r) = -(G * B.stars r / r - r * (B.pull r - Q (B.pull r))) / (r * B.pull r) := by
    have := g0.ne'; field_simp; ring
  rw [s, abs_div, abs_neg, abs_of_pos (mul_pos r0 g0)]
  exact div_le_div_of_nonneg_right h (mul_pos r0 g0).le

theorem not_x5 : ¬ X5 := fun X => by
  obtain ⟨hQ, less, shape⟩ := cold_fluid (one_pos (α := ℝ))
  have g0 : (0 : ℝ) < 1 / 4 := by norm_num
  have g1 : (1 : ℝ) / 4 < 1 / 2 := by norm_num
  obtain ⟨R, B, R0, gal, all⟩ := g7 1 (1 / 4) 1 _ one_pos hQ g0 (less _ g0).2 (less _ g0).1 one_pos
  have x1 : spot (R / 2) 1 ∈ Ioo 0 R := ⟨show (0 : ℝ) < R / 2 by linarith, show R / 2 < R by linarith⟩
  obtain ⟨p, _, u0, c0, _⟩ := all _ x1
  have z := X 1 R (1 / 2) _ B one_pos hQ less ((none_iff hQ (by norm_num)).2 ⟨_, shape⟩) gal _ x1 (spot_in _) c0 u0 (by rw [p]; exact g1)
  obtain ⟨a, b⟩ := w10 1 R _ B one_pos hQ gal _ x1 (spot_in _)
  have a1 : Ric (threads B.N B.A) 1 1 (spot (R / 2)) - Scal (threads B.N B.A) (spot (R / 2)) / 2 * threads B.N B.A (spot (R / 2)) 1 1 = _ := a 0 0
  rw [z] at a1
  have b1 := (b _ (1 / 2) shape c0 u0 (by rw [p]; exact g1)).1
  rw [p] at b1
  obtain ⟨n0, a0, _, _, _, _, v0, v1⟩ := gal.pos _ x1
  have star : starStress B (spot (R / 2)) 1 1 = 0 := by
    rw [star_diag n0 x1.1 (Real.sin_pos_of_mem_Ioo (spot_in _)) v0 v1]; simp
  have P := Real.pi_pos
  have s : (fluidStress 1 (level (1 / 1) (1 / 2) 0) B (spot (R / 2)) + own 1 B (spot (R / 2))) 1 1 = 0 := by
    have k : 8 * Real.pi * 1 * ((starStress B (spot (R / 2)) + fluidStress 1 (level (1 / 1) (1 / 2) 0) B (spot (R / 2))) 1 1 + own 1 B (spot (R / 2)) 1 1) = 0 := a1.symm
    have k1 := (mul_eq_zero.1 k).resolve_left (by positivity)
    rw [Matrix.add_apply, star, zero_add] at k1
    rw [Matrix.add_apply]; exact k1
  rw [s, zero_div] at b1
  have : (0 : ℝ) < 2 / 3 * (1 / 1) * (1 / 4) ^ 3 / (4 * Real.pi * 1) := by positivity
  linarith

/-! ## Everything together -/

/-- the targets as frozen in WPW1_Statement.lean -/
theorem all_targets : (W1 ∧ W2 ∧ W3 ∧ W4 ∧ W5 ∧ W6 ∧ W7 ∧ W8 ∧ W9 ∧ W10) ∧ R1 ∧ R2 ∧ R3 ∧ R4 := ⟨⟨w1, w2, w3, w4, w5, w6, w7, w8, w9, w10⟩, r1, r2, r3, r4⟩

/-- the altered statements are false -/
theorem altered_false : ¬ X1 ∧ ¬ X2 ∧ ¬ X3 ∧ ¬ X4 ∧ ¬ X5 := ⟨not_x1, not_x2, not_x3, not_x4, not_x5⟩
end WPW1

#print axioms WPW1.w1
#print axioms WPW1.w2
#print axioms WPW1.w3
#print axioms WPW1.w4
#print axioms WPW1.w5
#print axioms WPW1.w6
#print axioms WPW1.w7
#print axioms WPW1.w8
#print axioms WPW1.w9
#print axioms WPW1.w10
#print axioms WPW1.r1
#print axioms WPW1.r2
#print axioms WPW1.r3
#print axioms WPW1.r4
#print axioms WPW1.not_x1
#print axioms WPW1.not_x2
#print axioms WPW1.not_x3
#print axioms WPW1.not_x4
#print axioms WPW1.not_x5
#print axioms WPW1.all_targets
#print axioms WPW1.altered_false
