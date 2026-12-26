import NCC1_Ricci
import NCC1_Stress
/-! The premises of `Galaxy` as equations between numbers at each r, in both directions. -/
open MeasureTheory Set Filter Topology
namespace NCC1

/-- 4 pi G times the field's energy at strength s -/
noncomputable def en (Q : ℝ → ℝ) (s : ℝ) : ℝ := s * Q s - ∫ z in (0 : ℝ)..s, Q z

/-- Einstein's equations at r: along time, along the radius, across it -/
def Ein3 (G : ℝ) (Q : ℝ → ℝ) (B : Body) (r : ℝ) : Prop :=
  (1 - 1 / B.A r ^ 2) / r ^ 2 + 2 * deriv B.A r / (r * B.A r ^ 3) = 8 * Real.pi * G * (B.rs r / (1 - B.v r ^ 2) + (1 + B.u r) * B.rc r) + 2 * en Q (B.E r) ∧
  2 * deriv B.N r / (B.N r * r * B.A r ^ 2) - (1 - 1 / B.A r ^ 2) / r ^ 2 = -(2 * en Q (B.E r)) ∧
  (deriv (deriv B.N) r / B.N r - deriv B.N r * deriv B.A r / (B.N r * B.A r) + deriv B.N r / (B.N r * r) - deriv B.A r / (r * B.A r)) / B.A r ^ 2 =
    2 * (∫ z in (0 : ℝ)..B.E r, Q z) + 4 * Real.pi * G * (B.rs r * B.v r ^ 2 / (1 - B.v r ^ 2))

section
variable {G R : ℝ} {Q : ℝ → ℝ} {B : Body} (hG : 0 < G) (hN : ContDiffOn ℝ 2 B.N (Ioo 0 R)) (hA : ContDiffOn ℝ 1 B.A (Ioo 0 R)) (hn : ∀ r ∈ Ioo 0 R, 0 < B.N r) (ha : ∀ r ∈ Ioo 0 R, 0 < B.A r)
  (hv : ∀ r ∈ Ioo 0 R, 0 ≤ B.v r ∧ B.v r < 1)
include hG hn ha hv

include hN hA in
theorem einstein_iff {x : Event} (h1 : x 1 ∈ Ioo 0 R) (h2 : x 2 ∈ Ioo 0 Real.pi) :
    Einstein G (round B.N B.A) (fun z => starStress B z + fluidStress G Q B z) x ↔ Ein3 G Q B (x 1) := by
  have n0 := hn _ h1
  have a0 := ha _ h1
  have r0 := h1.1
  have s0 := Real.sin_pos_of_mem_Ioo h2
  have v0 := (hv _ h1).1
  have v1 := (hv _ h1).2
  have w2 : 0 < 1 - B.v (x 1) ^ 2 := by nlinarith
  have p0 := Real.pi_pos
  have key : Einstein G (round B.N B.A) (fun z => starStress B z + fluidStress G Q B z) x ↔ ∀ i, einT (B.N (x 1)) (deriv B.N (x 1)) (deriv (deriv B.N) (x 1)) (B.A (x 1)) (deriv B.A (x 1)) (x 1) (Real.sin (x 2)) i =
      8 * Real.pi * G * ((![B.N (x 1) ^ 2 * (B.rs (x 1) / (1 - B.v (x 1) ^ 2)), 0, x 1 ^ 2 * (B.rs (x 1) * B.v (x 1) ^ 2 / (2 * (1 - B.v (x 1) ^ 2))), (x 1 * Real.sin (x 2)) ^ 2 * (B.rs (x 1) * B.v (x 1) ^ 2 / (2 * (1 - B.v (x 1) ^ 2)))] : Fin 4 → ℝ) i +
        (![B.N (x 1) ^ 2 * ((1 + B.u (x 1)) * B.rc (x 1) + (B.E (x 1) * (Q (B.E (x 1)) / (4 * Real.pi * G)) - lagr G Q (B.E (x 1)))),
          -(B.A (x 1) ^ 2 * (B.E (x 1) * (Q (B.E (x 1)) / (4 * Real.pi * G)) - lagr G Q (B.E (x 1)))), x 1 ^ 2 * lagr G Q (B.E (x 1)), (x 1 * Real.sin (x 2)) ^ 2 * lagr G Q (B.E (x 1))] : Fin 4 → ℝ) i) := by
    unfold Einstein
    simp only [ein_round hN hA hn ha h1 h2, Matrix.add_apply, star_diag n0 r0 s0 v0 v1, fluid_diag n0]
    constructor
    · intro h i; simpa only [Matrix.diagonal_apply_eq] using h i i
    · intro h i j
      by_cases e : i = j
      · subst e; simpa only [Matrix.diagonal_apply_eq] using h i
      · simp [Matrix.diagonal_apply_ne _ e]
  rw [key, Ein3]
  unfold lagr en
  generalize (∫ z in (0 : ℝ)..B.E (x 1), Q z) = I
  generalize Q (B.E (x 1)) = q
  generalize B.E (x 1) = E
  generalize B.u (x 1) = u
  generalize B.rc (x 1) = rc
  generalize B.rs (x 1) = rs
  generalize deriv (deriv B.N) (x 1) = n2
  generalize deriv B.N (x 1) = n1
  generalize deriv B.A (x 1) = a1
  generalize B.N (x 1) = n at *
  generalize B.A (x 1) = a at *
  generalize Real.sin (x 2) = s at *
  generalize B.v (x 1) = v at *
  generalize x 1 = r at *
  have w0 := w2.ne'
  have cn := pow_ne_zero 2 n0.ne'
  have ca := pow_ne_zero 2 a0.ne'
  have cr := pow_ne_zero 2 r0.ne'
  have cs := pow_ne_zero 2 (mul_pos r0 s0).ne'
  have t0 : 8 * Real.pi * G * (n ^ 2 * (rs / (1 - v ^ 2)) + n ^ 2 * ((1 + u) * rc + (E * (q / (4 * Real.pi * G)) - I / (4 * Real.pi * G)))) = n ^ 2 * (8 * Real.pi * G * (rs / (1 - v ^ 2) + (1 + u) * rc) + 2 * (E * q - I)) := by field_simp; ring
  have t1 : 8 * Real.pi * G * (0 + -(a ^ 2 * (E * (q / (4 * Real.pi * G)) - I / (4 * Real.pi * G)))) = a ^ 2 * -(2 * (E * q - I)) := by field_simp; ring
  have t2 : ∀ k : ℝ, 8 * Real.pi * G * (k * (rs * v ^ 2 / (2 * (1 - v ^ 2))) + k * (I / (4 * Real.pi * G))) = k * (2 * I + 4 * Real.pi * G * (rs * v ^ 2 / (1 - v ^ 2))) := fun k => by field_simp; ring
  constructor
  · intro h
    have h0 := h 0; have h1 := h 1; have h2 := h 2
    simp only [einT, Matrix.cons_val] at h0 h1 h2
    rw [t0] at h0; rw [t1] at h1; rw [t2] at h2
    exact ⟨mul_left_cancel₀ cn h0, mul_left_cancel₀ ca h1, mul_left_cancel₀ cr h2⟩
  · rintro ⟨h0, h1, h2⟩ i
    fin_cases i <;> simp only [einT, Matrix.cons_val, Fin.zero_eta, Fin.mk_one, Fin.reduceFinMk]
    · rw [t0, h0]
    · rw [t1, h1]
    · rw [t2, h2]
    · rw [t2, h2]

omit hG hv in
lemma root_round {z : Event} (h1 : z 1 ∈ Ioo 0 R) (h2 : z 2 ∈ Ioo 0 Real.pi) : √(-(round B.N B.A z).det) = B.N (z 1) * B.A (z 1) * z 1 ^ 2 * Real.sin (z 2) := by
  have n0 := hn _ h1
  have a0 := ha _ h1
  have r0 := h1.1
  have s0 := Real.sin_pos_of_mem_Ioo h2
  have e : -(round B.N B.A z).det = (B.N (z 1) * B.A (z 1) * z 1 ^ 2 * Real.sin (z 2)) ^ 2 := by
    rw [round, Matrix.det_diagonal, Fin.prod_univ_four]; simp only [Matrix.cons_val]; ring
  rw [e, Real.sqrt_sq (by positivity)]

omit hv in
/-- the flux's law -/
theorem source_iff (hq : ContDiffOn ℝ 1 (fun r => Q (B.E r)) (Ioo 0 R)) {x : Event} (h1 : x 1 ∈ Ioo 0 R) (h2 : x 2 ∈ Ioo 0 Real.pi) :
    (∀ a, ∑ b, D b (fun z => √(-(round B.N B.A z).det) * flux G Q B z a b) x = √(-(round B.N B.A x).det) * (B.rc (x 1) * whirl B.N 0 0 x a)) ↔
      deriv (fun r => r ^ 2 * Q (B.E r)) (x 1) = 4 * Real.pi * G * x 1 ^ 2 * B.A (x 1) * B.rc (x 1) := by
  have n0 := hn _ h1
  have a0 := ha _ h1
  have r0 := h1.1
  have s0 := Real.sin_pos_of_mem_Ioo h2
  have p0 := Real.pi_pos
  have c1 : ∀ᶠ z : Event in 𝓝 x, z 1 ∈ Ioo 0 R := (continuous_apply (1 : Fin 4)).continuousAt.eventually (isOpen_Ioo.mem_nhds h1)
  have c2 : ∀ᶠ z : Event in 𝓝 x, z 2 ∈ Ioo 0 Real.pi := (continuous_apply (2 : Fin 4)).continuousAt.eventually (isOpen_Ioo.mem_nhds h2)
  have dq : DifferentiableAt ℝ (fun r => r ^ 2 * Q (B.E r)) (x 1) := by
    exact (differentiableAt_fun_id.fun_pow 2).fun_mul ((hq.contDiffAt (isOpen_Ioo.mem_nhds h1)).differentiableAt (by simp))
  have near : (fun z : Event => √(-(round B.N B.A z).det) * (Q (B.E (z 1)) / (4 * Real.pi * G) / (B.N (z 1) * B.A (z 1)))) =ᶠ[𝓝 x] fun z => (fun r => r ^ 2 * Q (B.E r) / (4 * Real.pi * G)) (z 1) * Real.sin (z 2) := by
    filter_upwards [c1, c2] with z z1 z2
    have := (hn _ z1).ne'; have := (ha _ z1).ne'
    rw [root_round hn ha z1 z2]; field_simp
  have sl : ∀ b, D b (fun z : Event => √(-(round B.N B.A z).det) * (Q (B.E (z 1)) / (4 * Real.pi * G) / (B.N (z 1) * B.A (z 1)))) x =
      if b = 1 then deriv (fun r => r ^ 2 * Q (B.E r)) (x 1) / (4 * Real.pi * G) * Real.sin (x 2) else if b = 2 then x 1 ^ 2 * Q (B.E (x 1)) / (4 * Real.pi * G) * Real.cos (x 2) else 0 := fun b =>
    (D_congr near b).trans (D_two (dq.hasDerivAt.div_const _) (Real.hasDerivAt_sin (x 2)) b)
  have zero : ∀ b, D b (fun _ : Event => (0 : ℝ)) x = 0 := fun b => D_const 0 b x
  have neg : D 0 (fun z : Event => -(√(-(round B.N B.A z).det) * (Q (B.E (z 1)) / (4 * Real.pi * G) / (B.N (z 1) * B.A (z 1))))) x = 0 := by
    have := sl 0
    unfold D at this ⊢
    rw [fderiv_fun_neg, neg_apply, this]; simp
  constructor
  · intro h
    have h0 := h 0
    simp only [flux, Fin.sum_univ_four, whirl, Matrix.cons_val, true_and, Fin.reduceEq, false_and, ite_false, ite_true, mul_zero, mul_one, zero, sl, root_round hn ha h1 h2, ne_eq, OfNat.ofNat_ne_zero, not_false_eq_true, zero_pow, sub_zero, Real.sqrt_one, zero_add, add_zero] at h0
    field_simp at h0
    linarith
  · intro h a
    fin_cases a <;> simp only [flux, Fin.sum_univ_four, whirl, Matrix.cons_val, true_and, Fin.reduceEq, false_and, ite_false, ite_true, mul_zero, mul_one, zero_mul, zero_div, zero, sl, neg, mul_neg, root_round hn ha h1 h2, ne_eq, OfNat.ofNat_ne_zero, not_false_eq_true, zero_pow, sub_zero, Real.sqrt_one, zero_add, add_zero, Fin.zero_eta, Fin.mk_one, Fin.reduceFinMk, h]
    field_simp

omit hG in
include hN hA in
/-- free fall on the circle -/
theorem fall_iff {r : ℝ} (hr : r ∈ Ioo 0 R) : FreeFall (round B.N B.A) (circle (B.N r) r (B.v r)) ↔ B.v r ^ 2 = r * deriv B.N r / B.N r := by
  have n0 := hn _ hr
  have a0 := ha _ hr
  have r0 := hr.1
  have w2 : 0 < 1 - B.v r ^ 2 := by nlinarith [(hv _ hr).1, (hv _ hr).2]
  have w0 : 0 < √(1 - B.v r ^ 2) := Real.sqrt_pos.2 w2
  set w := √(1 - B.v r ^ 2) with hw
  have d1 : ∀ s a, deriv (fun s => circle (B.N r) r (B.v r) s a) s = (![1 / (B.N r * w), 0, 0, B.v r / (r * w)] : Fin 4 → ℝ) a := by
    intro s a
    fin_cases a
    · exact ((hasDerivAt_id s).div_const (B.N r * w)).deriv
    · exact deriv_const s r
    · exact deriv_const s (Real.pi / 2)
    · have := ((hasDerivAt_id' s).const_mul (B.v r)).div_const (r * w)
      rw [mul_one] at this
      exact this.deriv
  have d2 : ∀ s a, deriv (deriv fun s => circle (B.N r) r (B.v r) s a) s = 0 := by
    intro s a
    have : (deriv fun s => circle (B.N r) r (B.v r) s a) = fun _ => (![1 / (B.N r * w), 0, 0, B.v r / (r * w)] : Fin 4 → ℝ) a := funext fun s => d1 s a
    rw [this]; exact deriv_const _ _
  have g : ∀ s c a b, Gam (round B.N B.A) c a b (circle (B.N r) r (B.v r) s) = chr B.N B.A c a b (circle (B.N r) r (B.v r) s) := fun s c a b =>
    gam_round (N_diff hN hr) (A_diff hA hr) n0.ne' a0.ne' r0.ne' (by simp [circle]) c a b
  have e1 : ∀ s, circle (B.N r) r (B.v r) s 1 = r := fun s => rfl
  have e2 : ∀ s, circle (B.N r) r (B.v r) s 2 = Real.pi / 2 := fun s => rfl
  unfold FreeFall
  simp only [d1, d2, g, chr, e1, e2, Real.sin_pi_div_two, Real.cos_pi_div_two]
  generalize deriv B.N r = n1
  generalize deriv B.A r = a1
  generalize B.v r = v at *
  generalize B.N r = n at *
  generalize B.A r = a at *
  clear_value w
  constructor
  · intro h
    have := h 0 1
    simp [Fin.sum_univ_four] at this
    field_simp at this ⊢
    linarith
  · intro h s c
    have h' : v ^ 2 * n = r * n1 := by rw [h]; field_simp
    fin_cases c <;> simp [Fin.sum_univ_four]
    field_simp
    linarith
end
end NCC1
