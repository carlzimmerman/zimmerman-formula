import WPW1_Statement
import NCC1_Ricci
/-! Curvature of a round metric at rest with any three functions of r: -n^2 dt^2 + p^2 dr^2 + q^2 (dtheta^2 + sin^2 theta dphi^2). NCC1 had q = r. Everything is asked for near one place only. -/
open MeasureTheory Set Filter Topology
namespace WPW1
open NCC1

/-- the metric -/
noncomputable def ball (n p q : ℝ → ℝ) (x : Event) : Tab := Matrix.diagonal ![-(n (x 1)) ^ 2, p (x 1) ^ 2, q (x 1) ^ 2, (q (x 1) * Real.sin (x 2)) ^ 2]

/-- its Christoffel symbols -/
noncomputable def chr3 (n p q : ℝ → ℝ) (c a b : Fin 4) (z : Event) : ℝ :=
  (![![![0, deriv n (z 1) / n (z 1), 0, 0], ![deriv n (z 1) / n (z 1), 0, 0, 0], ![0, 0, 0, 0], ![0, 0, 0, 0]],
     ![![n (z 1) * deriv n (z 1) / p (z 1) ^ 2, 0, 0, 0], ![0, deriv p (z 1) / p (z 1), 0, 0], ![0, 0, -(q (z 1) * deriv q (z 1) / p (z 1) ^ 2), 0], ![0, 0, 0, -(q (z 1) * deriv q (z 1) / p (z 1) ^ 2) * Real.sin (z 2) ^ 2]],
     ![![0, 0, 0, 0], ![0, 0, deriv q (z 1) / q (z 1), 0], ![0, deriv q (z 1) / q (z 1), 0, 0], ![0, 0, 0, -(Real.sin (z 2) * Real.cos (z 2))]],
     ![![0, 0, 0, 0], ![0, 0, 0, deriv q (z 1) / q (z 1)], ![0, 0, 0, Real.cos (z 2) / Real.sin (z 2)], ![0, deriv q (z 1) / q (z 1), Real.cos (z 2) / Real.sin (z 2), 0]]] : Fin 4 → Fin 4 → Fin 4 → ℝ) c a b

lemma gam_ball {n p q : ℝ → ℝ} {z : Event} (hn : DifferentiableAt ℝ n (z 1)) (hp : DifferentiableAt ℝ p (z 1)) (hq : DifferentiableAt ℝ q (z 1)) (n0 : n (z 1) ≠ 0) (p0 : p (z 1) ≠ 0) (q0 : q (z 1) ≠ 0)
    (s0 : Real.sin (z 2) ≠ 0) (c a b : Fin 4) : Gam (ball n p q) c a b z = chr3 n p q c a b z := by
  have sq : ∀ {f : ℝ → ℝ}, DifferentiableAt ℝ f (z 1) → ∀ e, D e (fun z : Event => f (z 1) ^ 2) z = if e = 1 then 2 * f (z 1) * deriv f (z 1) else 0 := fun {f} hf e =>
    D_one (p := fun r => f r ^ 2) ((hf.hasDerivAt.pow 2).congr_deriv (by simp)) e
  have d0 : ∀ e, D e (fun z : Event => -(n (z 1)) ^ 2) z = if e = 1 then -(2 * n (z 1) * deriv n (z 1)) else 0 := fun e =>
    D_one (p := fun r => -(n r) ^ 2) (((hn.hasDerivAt.pow 2).neg).congr_deriv (by simp)) e
  have d1 := sq hp
  have d2 := sq hq
  have d3 : ∀ e, D e (fun z : Event => (q (z 1) * Real.sin (z 2)) ^ 2) z = if e = 1 then 2 * q (z 1) * deriv q (z 1) * Real.sin (z 2) ^ 2 else if e = 2 then q (z 1) ^ 2 * (2 * Real.sin (z 2) * Real.cos (z 2)) else 0 := fun e => by
    have := D_two (p := fun r => q r ^ 2) (q := fun t => Real.sin t ^ 2) (p' := 2 * q (z 1) * deriv q (z 1)) (q' := 2 * Real.sin (z 2) * Real.cos (z 2)) (x := z) ((hq.hasDerivAt.pow 2).congr_deriv (by simp)) (((Real.hasDerivAt_sin (z 2)).pow 2).congr_deriv (by simp)) e
    simpa only [mul_pow] using this
  have h : ∀ i, (![-(n (z 1)) ^ 2, p (z 1) ^ 2, q (z 1) ^ 2, (q (z 1) * Real.sin (z 2)) ^ 2] : Fin 4 → ℝ) i ≠ 0 := by
    intro i; fin_cases i <;> simp [n0, p0, q0, s0]
  have g := gam_diag (fun z => ![-(n (z 1)) ^ 2, p (z 1) ^ 2, q (z 1) ^ 2, (q (z 1) * Real.sin (z 2)) ^ 2]) z h c a b
  unfold ball; rw [g]; unfold chr3
  fin_cases c <;> fin_cases a <;> fin_cases b <;> simp [d0, d1, d2, d3] <;> field_simp

/-- slopes of the symbols; J stands for the slope of p'/p, which drops out -/
noncomputable def dchr3 (n n1 n2 p p1 J q q1 q2 s c : ℝ) (e k i j : Fin 4) : ℝ :=
  (![![![0, if e = 1 then (n2 * n - n1 ^ 2) / n ^ 2 else 0, 0, 0], ![if e = 1 then (n2 * n - n1 ^ 2) / n ^ 2 else 0, 0, 0, 0], ![0, 0, 0, 0], ![0, 0, 0, 0]],
     ![![if e = 1 then (n1 ^ 2 + n * n2) / p ^ 2 - 2 * n * n1 * p1 / p ^ 3 else 0, 0, 0, 0], ![0, if e = 1 then J else 0, 0, 0], ![0, 0, if e = 1 then -((q1 ^ 2 + q * q2) / p ^ 2 - 2 * q * q1 * p1 / p ^ 3) else 0, 0],
        ![0, 0, 0, if e = 1 then -((q1 ^ 2 + q * q2) / p ^ 2 - 2 * q * q1 * p1 / p ^ 3) * s ^ 2 else if e = 2 then -(q * q1 / p ^ 2) * (2 * s * c) else 0]],
     ![![0, 0, 0, 0], ![0, 0, if e = 1 then (q2 * q - q1 ^ 2) / q ^ 2 else 0, 0], ![0, if e = 1 then (q2 * q - q1 ^ 2) / q ^ 2 else 0, 0, 0], ![0, 0, 0, if e = 2 then -(c ^ 2 - s ^ 2) else 0]],
     ![![0, 0, 0, 0], ![0, 0, 0, if e = 1 then (q2 * q - q1 ^ 2) / q ^ 2 else 0], ![0, 0, 0, if e = 2 then -(s ^ 2 + c ^ 2) / s ^ 2 else 0],
        ![0, if e = 1 then (q2 * q - q1 ^ 2) / q ^ 2 else 0, if e = 2 then -(s ^ 2 + c ^ 2) / s ^ 2 else 0, 0]]] : Fin 4 → Fin 4 → Fin 4 → ℝ) k i j

lemma D_chr3 {n p q : ℝ → ℝ} {x : Event} {n2 q2 : ℝ} (hn : DifferentiableAt ℝ n (x 1)) (hn2 : HasDerivAt (deriv n) n2 (x 1)) (hp : DifferentiableAt ℝ p (x 1)) (hq : DifferentiableAt ℝ q (x 1)) (hq2 : HasDerivAt (deriv q) q2 (x 1))
    (n0 : n (x 1) ≠ 0) (p0 : p (x 1) ≠ 0) (q0 : q (x 1) ≠ 0) (s0 : Real.sin (x 2) ≠ 0) (e k i j : Fin 4) :
    D e (chr3 n p q k i j) x = dchr3 (n (x 1)) (deriv n (x 1)) n2 (p (x 1)) (deriv p (x 1)) (D 1 (fun z => deriv p (z 1) / p (z 1)) x) (q (x 1)) (deriv q (x 1)) q2 (Real.sin (x 2)) (Real.cos (x 2)) e k i j := by
  have hp' := hp.hasDerivAt
  have a2 : p (x 1) ^ 2 ≠ 0 := pow_ne_zero 2 p0
  have ratio : ∀ {f : ℝ → ℝ} {f2 : ℝ}, DifferentiableAt ℝ f (x 1) → HasDerivAt (deriv f) f2 (x 1) → f (x 1) ≠ 0 → ∀ e, D e (fun z : Event => deriv f (z 1) / f (z 1)) x = if e = 1 then (f2 * f (x 1) - deriv f (x 1) ^ 2) / f (x 1) ^ 2 else 0 := fun {f f2} h1 h2 h0 e =>
    D_one (p := fun r => deriv f r / f r) ((h2.fun_div h1.hasDerivAt h0).congr_deriv (by ring)) e
  have prod : ∀ {f : ℝ → ℝ} {f2 : ℝ}, DifferentiableAt ℝ f (x 1) → HasDerivAt (deriv f) f2 (x 1) →
      HasDerivAt (fun r => f r * deriv f r / p r ^ 2) ((deriv f (x 1) ^ 2 + f (x 1) * f2) / p (x 1) ^ 2 - 2 * f (x 1) * deriv f (x 1) * deriv p (x 1) / p (x 1) ^ 3) (x 1) := fun {f f2} h1 h2 =>
    ((h1.hasDerivAt.fun_mul h2).fun_div (hp'.fun_pow 2) a2).congr_deriv (by field_simp; ring)
  have t1 := ratio hn hn2 n0
  have t2 : ∀ e, D e (fun z : Event => n (z 1) * deriv n (z 1) / p (z 1) ^ 2) x = if e = 1 then (deriv n (x 1) ^ 2 + n (x 1) * n2) / p (x 1) ^ 2 - 2 * n (x 1) * deriv n (x 1) * deriv p (x 1) / p (x 1) ^ 3 else 0 := fun e =>
    D_one (p := fun r => n r * deriv n r / p r ^ 2) (prod hn hn2) e
  have t3 : ∀ e, D e (fun z : Event => deriv p (z 1) / p (z 1)) x = if e = 1 then D 1 (fun z => deriv p (z 1) / p (z 1)) x else 0 := fun e => by
    split_ifs with h
    · rw [h]
    · exact D_off (fun r => deriv p r / p r) h x
  have qq := (prod hq hq2).fun_neg
  have t4 : ∀ e, D e (fun z : Event => -(q (z 1) * deriv q (z 1) / p (z 1) ^ 2)) x = if e = 1 then -((deriv q (x 1) ^ 2 + q (x 1) * q2) / p (x 1) ^ 2 - 2 * q (x 1) * deriv q (x 1) * deriv p (x 1) / p (x 1) ^ 3) else 0 := fun e => D_one qq e
  have t5 : ∀ e, D e (fun z : Event => -(q (z 1) * deriv q (z 1) / p (z 1) ^ 2) * Real.sin (z 2) ^ 2) x = if e = 1 then -((deriv q (x 1) ^ 2 + q (x 1) * q2) / p (x 1) ^ 2 - 2 * q (x 1) * deriv q (x 1) * deriv p (x 1) / p (x 1) ^ 3) * Real.sin (x 2) ^ 2 else if e = 2 then -(q (x 1) * deriv q (x 1) / p (x 1) ^ 2) * (2 * Real.sin (x 2) * Real.cos (x 2)) else 0 := fun e =>
    D_two (q := fun t => Real.sin t ^ 2) qq (((Real.hasDerivAt_sin (x 2)).fun_pow 2).congr_deriv (by simp)) e
  have t6 := ratio hq hq2 q0
  have t7 : ∀ e, D e (fun z : Event => -(Real.sin (z 2) * Real.cos (z 2))) x = if e = 2 then -(Real.cos (x 2) ^ 2 - Real.sin (x 2) ^ 2) else 0 := fun e =>
    D_ang (q := fun t => -(Real.sin t * Real.cos t)) (((Real.hasDerivAt_sin (x 2)).fun_mul (Real.hasDerivAt_cos (x 2))).fun_neg.congr_deriv (by ring)) e
  have t8 : ∀ e, D e (fun z : Event => Real.cos (z 2) / Real.sin (z 2)) x = if e = 2 then -(Real.sin (x 2) ^ 2 + Real.cos (x 2) ^ 2) / Real.sin (x 2) ^ 2 else 0 := fun e =>
    D_ang (q := fun t => Real.cos t / Real.sin t) (((Real.hasDerivAt_cos (x 2)).fun_div (Real.hasDerivAt_sin (x 2)) s0).congr_deriv (by ring)) e
  unfold chr3 dchr3
  fin_cases k <;> fin_cases i <;> fin_cases j <;> simp only [Fin.zero_eta, Fin.mk_one, Fin.reduceFinMk, Matrix.cons_val, D_const, t1, t2, t3 e, t4, t5, t6, t7, t8]
end WPW1
