import WPW1_Press
import WPW1_Ricci
/-! The words on galaxies: W1, W4, W8, W10, and the altered statement X5. -/
open MeasureTheory Set Filter Topology
namespace WPW1
open NCC1

lemma threads_ball (N A : ℝ → ℝ) : threads N A = ball (fun _ => 1) (fun r => N r * A r) fun r => N r * r := by
  funext x; unfold threads ball; norm_num

section
variable {G R : ℝ} {Q : ℝ → ℝ} {B : Body} (h : Galaxy G Q R B) {x : Event} (h1 : x 1 ∈ Ioo 0 R)
include h h1

/-- what the curvature of the space of threads needs: smoothness, and the slopes of N A and of N r -/
lemma thread_slopes : ContDiffAt ℝ 1 (fun r => B.N r * B.A r) (x 1) ∧ ContDiffAt ℝ 2 (fun r => B.N r * r) (x 1) ∧ deriv (fun r => B.N r * B.A r) (x 1) = deriv B.N (x 1) * B.A (x 1) + B.N (x 1) * deriv B.A (x 1) ∧
    deriv (fun r => B.N r * r) (x 1) = deriv B.N (x 1) * x 1 + B.N (x 1) ∧ deriv (deriv fun r => B.N r * r) (x 1) = deriv (deriv B.N) (x 1) * x 1 + 2 * deriv B.N (x 1) := by
  have o := isOpen_Ioo.mem_nhds h1
  have cN : ContDiffAt ℝ 2 B.N (x 1) := h.N_smooth.contDiffAt o
  have cA : ContDiffAt ℝ 1 B.A (x 1) := h.A_smooth.contDiffAt o
  have ci : ContDiffAt ℝ 2 (fun s : ℝ => s) (x 1) := contDiffAt_id
  have dN := fun {r} (hr : r ∈ Ioo 0 R) => (N_diff h.N_smooth hr).hasDerivAt
  have s1 : ∀ r ∈ Ioo 0 R, deriv (fun r => B.N r * r) r = deriv B.N r * r + B.N r := fun r hr => ((dN hr).fun_mul (hasDerivAt_id' r)).deriv.trans (by ring)
  refine ⟨(cN.of_le (by norm_num)).mul cA, cN.mul ci, ((dN h1).fun_mul (A_diff h.A_smooth h1).hasDerivAt).deriv, s1 _ h1, ?_⟩
  have near : deriv (fun r => B.N r * r) =ᶠ[𝓝 (x 1)] fun r => deriv B.N r * r + B.N r := by filter_upwards [o] with r hr; exact s1 r hr
  rw [near.deriv_eq]
  exact (((N1_diff h.N_smooth h1).fun_mul (hasDerivAt_id' (x 1))).fun_add (dN h1)).deriv.trans (by ring)

lemma pull_sq : B.pull (x 1) ^ 2 = (deriv B.N (x 1) / B.N (x 1)) ^ 2 * (1 / B.A (x 1) ^ 2) := by
  have n0 := (h.pos _ h1).1.ne'
  have a0 := (h.pos _ h1).2.1.ne'
  unfold Body.pull; field_simp

variable (h2 : x 2 ∈ Ioo 0 Real.pi)
include h2

/-- Ricci's tensor of the space of threads: nu = N'/N, ka = N''/N, al = A'/A -/
lemma thread_ric :
    let nu := deriv B.N (x 1) / B.N (x 1); let ka := deriv (deriv B.N) (x 1) / B.N (x 1); let al := deriv B.A (x 1) / B.A (x 1); let y := 1 / B.A (x 1) ^ 2; let r := x 1
    let across := 1 - r ^ 2 * y * ((nu + 1 / r) ^ 2 + (ka + 2 * nu / r) - (nu + 1 / r) * (nu + al))
    Ric (threads B.N B.A) 1 1 x = -2 * (ka + 2 * nu / r) + 2 * (nu + 1 / r) * (nu + al) ∧ Ric (threads B.N B.A) 2 2 x = across ∧ Ric (threads B.N B.A) 3 3 x = Real.sin (x 2) ^ 2 * across ∧
    ∀ i j, i ≠ j → Ric (threads B.N B.A) i j x = 0 := by
  obtain ⟨c1, c2, p1, q1, q2⟩ := thread_slopes h h1
  have n0 := (h.pos _ h1).1.ne'
  have a0 := (h.pos _ h1).2.1.ne'
  have r0 := h1.1.ne'
  have R := ric_ball contDiffAt_const c1 c2 (one_ne_zero (α := ℝ)) (mul_ne_zero n0 a0) (mul_ne_zero n0 r0) h2
  rw [← threads_ball] at R
  simp only [p1, q1, q2, deriv_const', deriv_const] at R
  refine ⟨?_, ?_, ?_, fun i j e => by rw [R, Matrix.diagonal_apply_ne _ e]⟩
  · rw [R, Matrix.diagonal_apply_eq]; simp only [ric3, Matrix.cons_val]; field_simp; ring
  · rw [R, Matrix.diagonal_apply_eq]; simp only [ric3, Matrix.cons_val]; field_simp; ring
  · rw [R, Matrix.diagonal_apply_eq]; simp only [ric3, Matrix.cons_val]; congr 1; field_simp; ring

lemma thread_scal :
    let nu := deriv B.N (x 1) / B.N (x 1); let ka := deriv (deriv B.N) (x 1) / B.N (x 1); let al := deriv B.A (x 1) / B.A (x 1); let y := 1 / B.A (x 1) ^ 2; let r := x 1
    B.N (x 1) ^ 2 * Scal (threads B.N B.A) x = y * (-4 * ka + 2 * nu ^ 2 + 4 * nu * al - 8 * nu / r + 4 * al / r - 2 / r ^ 2) + 2 / r ^ 2 := by
  obtain ⟨c1, c2, p1, q1, q2⟩ := thread_slopes h h1
  have n0 := (h.pos _ h1).1.ne'
  have a0 := (h.pos _ h1).2.1.ne'
  have r0 := h1.1.ne'
  have s0 := (Real.sin_pos_of_mem_Ioo h2).ne'
  rw [threads_ball, scal_ball contDiffAt_const c1 c2 one_ne_zero (mul_ne_zero n0 a0) (mul_ne_zero n0 r0) h2]
  simp only [p1, q1, q2, deriv_const', deriv_const, Fin.sum_univ_four, ric3, Matrix.cons_val]
  field_simp; ring

/-- the pressures of the stars and of the field, added up -/
lemma squeeze_eq : squeeze (NCC1.round B.N B.A x) (starStress B x + fluidStress G Q B x) =
    B.rs (x 1) * B.v (x 1) ^ 2 / (1 - B.v (x 1) ^ 2) + (3 * (∫ z in (0 : ℝ)..B.E (x 1), Q z) - B.E (x 1) * Q (B.E (x 1))) / (4 * Real.pi * G) := by
  obtain ⟨n0, a0, _, _, _, _, v0, v1⟩ := h.pos _ h1
  have r0 := h1.1
  have s0 := Real.sin_pos_of_mem_Ioo h2
  have half : B.rs (x 1) * B.v (x 1) ^ 2 / (2 * (1 - B.v (x 1) ^ 2)) = B.rs (x 1) * B.v (x 1) ^ 2 / (1 - B.v (x 1) ^ 2) / 2 := by rw [mul_comm (2 : ℝ), div_div]
  have e1 : (Fin.succ 0 : Fin 4) = 1 := rfl
  have e2 : (Fin.succ 1 : Fin 4) = 2 := rfl
  have e3 : (Fin.succ 2 : Fin 4) = 3 := rfl
  unfold squeeze
  simp only [Fin.sum_univ_three, e1, e2, e3, Matrix.add_apply, star_diag n0 r0 s0 v0 v1, fluid_diag n0, NCC1.round, lagr, Matrix.diagonal_apply_eq, Matrix.cons_val, half]
  generalize B.rs (x 1) * B.v (x 1) ^ 2 / (1 - B.v (x 1) ^ 2) = k
  field_simp; ring

variable (hG : 0 < G)
include hG

lemma w1a : B.N (x 1) ^ 2 * Scal (threads B.N B.A) x = -(16 * Real.pi * G) * (squeeze (NCC1.round B.N B.A x) (starStress B x + fluidStress G Q B x) - B.pull (x 1) ^ 2 / (8 * Real.pi * G)) := by
  obtain ⟨_, e2, e3⟩ := plain hG h h1
  have p0 := Real.pi_pos.ne'
  have G0 := hG.ne'
  have r0 := h1.1.ne'
  have s : -(16 * Real.pi * G) * (B.rs (x 1) * B.v (x 1) ^ 2 / (1 - B.v (x 1) ^ 2) + (3 * (∫ z in (0 : ℝ)..B.E (x 1), Q z) - B.E (x 1) * Q (B.E (x 1))) / (4 * Real.pi * G) -
      (deriv B.N (x 1) / B.N (x 1)) ^ 2 * (1 / B.A (x 1) ^ 2) / (8 * Real.pi * G)) =
      -(16 * Real.pi * G) * (B.rs (x 1) / (1 - B.v (x 1) ^ 2) * B.v (x 1) ^ 2) - 4 * (3 * (∫ z in (0 : ℝ)..B.E (x 1), Q z) - B.E (x 1) * Q (B.E (x 1))) + 2 * ((deriv B.N (x 1) / B.N (x 1)) ^ 2 * (1 / B.A (x 1) ^ 2)) := by
    generalize deriv B.N (x 1) / B.N (x 1) = nu
    generalize 1 / B.A (x 1) ^ 2 = y
    have : B.rs (x 1) * B.v (x 1) ^ 2 / (1 - B.v (x 1) ^ 2) = B.rs (x 1) / (1 - B.v (x 1) ^ 2) * B.v (x 1) ^ 2 := by ring
    rw [this]
    generalize B.rs (x 1) / (1 - B.v (x 1) ^ 2) = k
    field_simp; ring
  rw [thread_scal h h1 h2, squeeze_eq h h1 h2, pull_sq h h1, s]
  unfold en at e2
  generalize deriv B.N (x 1) / B.N (x 1) = nu at *
  generalize deriv (deriv B.N) (x 1) / B.N (x 1) = ka at *
  generalize deriv B.A (x 1) / B.A (x 1) = al at *
  generalize 1 / B.A (x 1) ^ 2 = y at *
  generalize B.rs (x 1) / (1 - B.v (x 1) ^ 2) = sg at *
  generalize B.v (x 1) ^ 2 = v2 at *
  generalize (∫ z in (0 : ℝ)..B.E (x 1), Q z) = I at *
  generalize B.E (x 1) * Q (B.E (x 1)) = eq at *
  linear_combination (norm := (field_simp; ring)) (-4 / x 1) * e3 - (2 / x 1 ^ 2) * e2

lemma w1b (hQ : Fluid Q) (hc : 0 < B.rc (x 1)) (u0 : B.u (x 1) = 0) : squeeze (NCC1.round B.N B.A x) (starStress B x + fluidStress G Q B x) - B.pull (x 1) ^ 2 / (8 * Real.pi * G) =
    B.rs (x 1) * B.v (x 1) ^ 2 / (1 - B.v (x 1) ^ 2) + press Q (B.pull (x 1)) / (4 * Real.pi * G) := by
  have e := push_pull hG hQ h h1 hc
  rw [u0, add_zero, one_mul] at e
  rw [squeeze_eq h h1 h2, ← e]
  have p0 := Real.pi_pos.ne'
  have G0 := hG.ne'
  unfold press
  generalize B.rs (x 1) * B.v (x 1) ^ 2 / (1 - B.v (x 1) ^ 2) = k
  field_simp; ring

/-! ### W10, direction by direction -/

lemma w10a (i j : Fin 3) : Ric (threads B.N B.A) i.succ j.succ x - Scal (threads B.N B.A) x / 2 * threads B.N B.A x i.succ j.succ =
    8 * Real.pi * G * ((starStress B x + fluidStress G Q B x) i.succ j.succ + own G B x i.succ j.succ) := by
  obtain ⟨n0, a0, _, _, _, _, v0, v1⟩ := h.pos _ h1
  have r0 := h1.1
  have s0 := Real.sin_pos_of_mem_Ioo h2
  obtain ⟨R1, R2, R3, Ro⟩ := thread_ric h h1 h2
  by_cases e : i = j
  · subst e
    obtain ⟨_, e2, e3⟩ := plain hG h h1
    have S := thread_scal h h1 h2
    have gg := pull_sq h h1
    have p0 := Real.pi_pos.ne'
    have G0 := hG.ne'
    have n1 := n0.ne'
    have a1 := a0.ne'
    have r1 := r0.ne'
    have half : B.rs (x 1) * B.v (x 1) ^ 2 / (2 * (1 - B.v (x 1) ^ 2)) = B.rs (x 1) / (1 - B.v (x 1) ^ 2) * B.v (x 1) ^ 2 / 2 := by rw [mul_comm (2 : ℝ), ← div_div]; ring
    have k1 : (Fin.succ 0 : Fin 4) = 1 := rfl
    have k2 : (Fin.succ 1 : Fin 4) = 2 := rfl
    have k3 : (Fin.succ 2 : Fin 4) = 3 := rfl
    have S' : Scal (threads B.N B.A) x = _ := (eq_div_iff (pow_ne_zero 2 n1)).2 ((mul_comm _ _).trans S)
    unfold en at e2
    have f1 : ((starStress B x + fluidStress G Q B x) i.succ i.succ + own G B x i.succ i.succ) = Matrix.diagonal ![0, -(B.A (x 1) ^ 2 * (B.E (x 1) * (Q (B.E (x 1)) / (4 * Real.pi * G)) - lagr G Q (B.E (x 1)))) + ((deriv B.N (x 1) / B.N (x 1)) ^ 2 - B.pull (x 1) ^ 2 / 2 * B.A (x 1) ^ 2) / (4 * Real.pi * G),
        x 1 ^ 2 * (B.rs (x 1) * B.v (x 1) ^ 2 / (2 * (1 - B.v (x 1) ^ 2)) + lagr G Q (B.E (x 1)) - B.pull (x 1) ^ 2 / 2 / (4 * Real.pi * G)),
        (x 1 * Real.sin (x 2)) ^ 2 * (B.rs (x 1) * B.v (x 1) ^ 2 / (2 * (1 - B.v (x 1) ^ 2)) + lagr G Q (B.E (x 1)) - B.pull (x 1) ^ 2 / 2 / (4 * Real.pi * G))] i.succ i.succ := by
      simp only [Matrix.add_apply, star_diag n0 r0 s0 v0 v1, fluid_diag n0, own, NCC1.round, Matrix.diagonal_apply_eq]
      fin_cases i <;> simp [k1, k2, k3] <;> ring
    rw [f1, half, gg, S']
    unfold lagr threads
    have G4 : ∀ c : ℝ, c / (4 * Real.pi * G) = c * (1 / (4 * Real.pi * G)) := fun c => by ring
    generalize deriv B.N (x 1) / B.N (x 1) = nu at *
    generalize deriv (deriv B.N) (x 1) / B.N (x 1) = ka at *
    generalize deriv B.A (x 1) / B.A (x 1) = al at *
    generalize B.rs (x 1) / (1 - B.v (x 1) ^ 2) = sg at *
    generalize B.v (x 1) ^ 2 = v2 at *
    generalize (∫ z in (0 : ℝ)..B.E (x 1), Q z) = I at *
    generalize Q (B.E (x 1)) = q at *
    generalize B.E (x 1) = E at *
    clear f1 S S' gg half Ro
    fin_cases i
    · show Ric (threads B.N B.A) 1 1 x - _ / 2 * Matrix.diagonal _ 1 1 = 8 * Real.pi * G * Matrix.diagonal _ 1 1
      rw [R1, Matrix.diagonal_apply_eq, Matrix.diagonal_apply_eq]
      simp only [Matrix.cons_val]
      linear_combination (norm := (field_simp; ring)) (B.A (x 1) ^ 2 / x 1 ^ 2) * e2
    · show Ric (threads B.N B.A) 2 2 x - _ / 2 * Matrix.diagonal _ 2 2 = 8 * Real.pi * G * Matrix.diagonal _ 2 2
      rw [R2, Matrix.diagonal_apply_eq, Matrix.diagonal_apply_eq]
      simp only [Matrix.cons_val]
      linear_combination (norm := (field_simp; ring)) (x 1) * e3
    · show Ric (threads B.N B.A) 3 3 x - _ / 2 * Matrix.diagonal _ 3 3 = 8 * Real.pi * G * Matrix.diagonal _ 3 3
      rw [R3, Matrix.diagonal_apply_eq, Matrix.diagonal_apply_eq]
      simp only [Matrix.cons_val]
      linear_combination (norm := (field_simp; ring)) (Real.sin (x 2) ^ 2 * x 1) * e3
  · have e' : i.succ ≠ j.succ := fun k => e (Fin.succ_injective _ k)
    have o : ∀ a b : Fin 4, a ≠ b → (![0, deriv B.N (x 1) / B.N (x 1), 0, 0] : Fin 4 → ℝ) a * (![0, deriv B.N (x 1) / B.N (x 1), 0, 0] : Fin 4 → ℝ) b = 0 := by
      intro a b hab; fin_cases a <;> fin_cases b <;> simp at hab ⊢
    rw [Ro _ _ e']
    simp only [Matrix.add_apply, star_diag n0 r0 s0 v0 v1, fluid_diag n0, own, NCC1.round, threads, Matrix.diagonal_apply_ne _ e', o _ _ e']
    simp
end

theorem w1 : W1 := fun _ _ _ _ hG hQ gal _ h1 h2 => ⟨w1a gal h1 h2 hG, w1b gal h1 h2 hG hQ⟩
end WPW1
