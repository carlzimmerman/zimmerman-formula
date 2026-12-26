import NCC1_Curv
/-! Energy and stress of the stars and of the fluid, as numbers; the flux's law; free fall on a circle. -/
open MeasureTheory Set Filter Topology intervalIntegral
namespace NCC1

lemma low_diag (d U : Fin 4 → ℝ) (i : Fin 4) : low (Matrix.diagonal d) U i = d i * U i := by
  unfold low; rw [Finset.sum_eq_single i]
  · simp
  · intro j _ h; simp [Matrix.diagonal_apply_ne _ h.symm]
  · simp

lemma int_cos2 : ∫ p in (0 : ℝ)..(2 * Real.pi), Real.cos p ^ 2 = Real.pi := by rw [integral_cos_sq]; simp
lemma int_sin2 : ∫ p in (0 : ℝ)..(2 * Real.pi), Real.sin p ^ 2 = Real.pi := by rw [integral_sin_sq]; simp
lemma int_sc : ∫ p in (0 : ℝ)..(2 * Real.pi), Real.sin p * Real.cos p = 0 := by rw [integral_sin_mul_cos₁]; simp
lemma int_c : ∫ p in (0 : ℝ)..(2 * Real.pi), Real.cos p = 0 := by simp
lemma int_s : ∫ p in (0 : ℝ)..(2 * Real.pi), Real.sin p = 0 := by simp

/-- the stars' part: energy, nothing along the radius, half the density times v^2 across it -/
lemma star_diag {B : Body} {x : Event} (n0 : 0 < B.N (x 1)) (r0 : 0 < x 1) (s0 : 0 < Real.sin (x 2)) (v0 : 0 ≤ B.v (x 1)) (v1 : B.v (x 1) < 1) (i j : Fin 4) :
    starStress B x i j = Matrix.diagonal ![B.N (x 1) ^ 2 * (B.rs (x 1) / (1 - B.v (x 1) ^ 2)), 0, x 1 ^ 2 * (B.rs (x 1) * B.v (x 1) ^ 2 / (2 * (1 - B.v (x 1) ^ 2))),
      (x 1 * Real.sin (x 2)) ^ 2 * (B.rs (x 1) * B.v (x 1) ^ 2 / (2 * (1 - B.v (x 1) ^ 2)))] i j := by
  have w2 : 0 < 1 - B.v (x 1) ^ 2 := by nlinarith
  have w0 : 0 < √(1 - B.v (x 1) ^ 2) := Real.sqrt_pos.2 w2
  have ws : √(1 - B.v (x 1) ^ 2) ^ 2 = 1 - B.v (x 1) ^ 2 := Real.sq_sqrt w2.le
  have p0 := Real.pi_pos
  unfold starStress round
  simp only [low_diag, whirl]
  generalize hw : √(1 - B.v (x 1) ^ 2) = w at *
  rw [← ws]
  generalize B.v (x 1) = v at *
  generalize B.N (x 1) = n at *
  generalize B.rs (x 1) = m at *
  generalize Real.sin (x 2) = s at *
  generalize B.A (x 1) = a at *
  generalize x 1 = r at *
  have c2 := int_cos2; have q2 := int_sin2; have sc := int_sc; have c := int_c; have q := int_s
  have cs : ∫ p in (0 : ℝ)..(2 * Real.pi), Real.cos p * Real.sin p = 0 := by simpa only [mul_comm] using sc
  have pull : ∀ (k : ℝ) (f : ℝ → ℝ) (F : ℝ → ℝ), (∀ p, F p = k * f p) → ∫ p in (0 : ℝ)..(2 * Real.pi), F p = k * ∫ p in (0 : ℝ)..(2 * Real.pi), f p := fun k f F h => by
    rw [← intervalIntegral.integral_const_mul]; exact intervalIntegral.integral_congr fun p _ => h p
  clear hw
  fin_cases i <;> fin_cases j <;> simp only [Fin.zero_eta, Fin.mk_one, Fin.reduceFinMk, Matrix.cons_val, Matrix.diagonal, Matrix.of_apply, ite_true, ite_false, mul_zero, zero_mul, intervalIntegral.integral_zero, Fin.reduceEq]
  · rw [pull (n ^ 2 / w ^ 2) (fun _ => 1) _ fun p => by field_simp]; simp; field_simp
  · rw [pull (-(n * r * v / w ^ 2)) Real.cos _ fun p => by field_simp, c]; simp
  · rw [pull (-(n * r * s * v / w ^ 2)) Real.sin _ fun p => by field_simp, q]; simp
  · rw [pull (-(n * r * v / w ^ 2)) Real.cos _ fun p => by field_simp, c]; simp
  · rw [pull (r ^ 2 * v ^ 2 / w ^ 2) (fun p => Real.cos p ^ 2) _ fun p => by field_simp, c2]; field_simp
  · rw [pull (r ^ 2 * s * v ^ 2 / w ^ 2) (fun p => Real.cos p * Real.sin p) _ fun p => by field_simp, cs]; simp
  · rw [pull (-(n * r * s * v / w ^ 2)) Real.sin _ fun p => by field_simp, q]; simp
  · rw [pull (r ^ 2 * s * v ^ 2 / w ^ 2) (fun p => Real.cos p * Real.sin p) _ fun p => by field_simp, cs]; simp
  · rw [pull (r ^ 2 * s ^ 2 * v ^ 2 / w ^ 2) (fun p => Real.sin p ^ 2) _ fun p => by field_simp, q2]; field_simp

/-- the fluid's part: I the integral of Q up to E -/
lemma fluid_diag {G : ℝ} {Q : ℝ → ℝ} {B : Body} {x : Event} (n0 : 0 < B.N (x 1)) (i j : Fin 4) :
    fluidStress G Q B x i j = Matrix.diagonal ![B.N (x 1) ^ 2 * ((1 + B.u (x 1)) * B.rc (x 1) + (B.E (x 1) * (Q (B.E (x 1)) / (4 * Real.pi * G)) - lagr G Q (B.E (x 1)))),
      -(B.A (x 1) ^ 2 * (B.E (x 1) * (Q (B.E (x 1)) / (4 * Real.pi * G)) - lagr G Q (B.E (x 1)))), x 1 ^ 2 * lagr G Q (B.E (x 1)), (x 1 * Real.sin (x 2)) ^ 2 * lagr G Q (B.E (x 1))] i j := by
  have k : low (round B.N B.A x) (whirl B.N 0 0 x) = ![-B.N (x 1), 0, 0, 0] := by
    funext i; rw [round, low_diag, whirl]
    fin_cases i <;> simp
    field_simp
  unfold fluidStress field
  rw [k, round]
  generalize lagr G Q (B.E (x 1)) = L
  generalize Q (B.E (x 1)) / (4 * Real.pi * G) = p
  fin_cases i <;> fin_cases j <;> simp [Matrix.diagonal] <;> ring
end NCC1
