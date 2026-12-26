import NCC1_Statement
/-! Einstein's tensor of the round metric at rest, from the definition of curvature. -/
open MeasureTheory Set Filter Topology
namespace NCC1

/-! ### slopes -/

lemma D_congr {f g : Event → ℝ} {x : Event} (h : f =ᶠ[𝓝 x] g) (a : Fin 4) : D a f x = D a g x := by
  unfold D; rw [h.fderiv_eq]
lemma D_const (k : ℝ) (a : Fin 4) (x : Event) : D a (fun _ => k) x = 0 := by simp [D]
/-- a function of one coordinate does not change along another, smooth or not -/
lemma D_off (f : ℝ → ℝ) {i a : Fin 4} (h : a ≠ i) (x : Event) : D a (fun z => f (z i)) x = 0 := by
  unfold D
  by_cases d : DifferentiableAt ℝ (fun z : Event => f (z i)) x
  · have l : HasDerivAt (fun t : ℝ => x + t • (Pi.single a 1 : Event)) (Pi.single a 1) 0 := by
      simpa using ((hasDerivAt_id (0 : ℝ)).smul_const (Pi.single a 1 : Event)).const_add x
    have k := HasFDerivAt.comp_hasDerivAt_of_eq (0 : ℝ) d.hasFDerivAt l (by simp)
    have e : ((fun z : Event => f (z i)) ∘ fun t : ℝ => x + t • (Pi.single a 1 : Event)) = fun _ => f (x i) := by
      funext t; simp [h.symm]
    rw [e] at k
    exact k.unique (hasDerivAt_const _ _)
  · simp [fderiv_zero_of_not_differentiableAt d]
/-- a function of r times a function of theta -/
lemma D_two {p q : ℝ → ℝ} {p' q' : ℝ} {x : Event} (hp : HasDerivAt p p' (x 1)) (hq : HasDerivAt q q' (x 2)) (a : Fin 4) :
    D a (fun z => p (z 1) * q (z 2)) x = if a = 1 then p' * q (x 2) else if a = 2 then p (x 1) * q' else 0 := by
  have h1 : HasFDerivAt (fun z : Event => p (z 1)) (p' • ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 4 => ℝ) 1) x := hp.comp_hasFDerivAt x (hasFDerivAt_apply 1 x)
  have h2 : HasFDerivAt (fun z : Event => q (z 2)) (q' • ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 4 => ℝ) 2) x := hq.comp_hasFDerivAt x (hasFDerivAt_apply 2 x)
  rw [D, (h1.fun_mul h2).fderiv]
  fin_cases a <;> simp
  ring
lemma D_one {p : ℝ → ℝ} {p' : ℝ} {x : Event} (hp : HasDerivAt p p' (x 1)) (a : Fin 4) : D a (fun z => p (z 1)) x = if a = 1 then p' else 0 := by
  simpa using D_two hp (hasDerivAt_const (x 2) (1 : ℝ)) a
lemma D_ang {q : ℝ → ℝ} {q' : ℝ} {x : Event} (hq : HasDerivAt q q' (x 2)) (a : Fin 4) : D a (fun z => q (z 2)) x = if a = 2 then q' else 0 := by
  have := D_two (hasDerivAt_const (x 1) (1 : ℝ)) hq a
  simp only [one_mul, zero_mul] at this
  rw [this]; fin_cases a <;> simp

/-! ### a metric with nothing off the diagonal -/

lemma diag_inv {d : Fin 4 → ℝ} (h : ∀ i, d i ≠ 0) : (Matrix.diagonal d)⁻¹ = Matrix.diagonal fun i => (d i)⁻¹ := by
  refine Matrix.inv_eq_right_inv ?_
  rw [Matrix.diagonal_mul_diagonal, ← Matrix.diagonal_one]
  congr 1; funext i; exact mul_inv_cancel₀ (h i)
lemma D_diag (d : Event → Fin 4 → ℝ) (e a b : Fin 4) (x : Event) : D e (fun z => (Matrix.diagonal (d z) : Tab) a b) x = if a = b then D e (fun z => d z a) x else 0 := by
  by_cases h : a = b
  · subst h; simp
  · simp [h, D_const]
lemma gam_diag (d : Event → Fin 4 → ℝ) (x : Event) (h : ∀ i, d x i ≠ 0) (c a b : Fin 4) : Gam (fun z => Matrix.diagonal (d z)) c a b x =
    (d x c)⁻¹ / 2 * ((if b = c then D a (fun z => d z c) x else 0) + (if a = c then D b (fun z => d z c) x else 0) - if a = b then D c (fun z => d z a) x else 0) := by
  unfold Gam
  rw [Finset.sum_eq_single c]
  · rw [diag_inv h, Matrix.diagonal_apply_eq, D_diag, D_diag, D_diag]
    have e1 : (if b = c then D a (fun z => d z b) x else 0) = if b = c then D a (fun z => d z c) x else 0 := by split_ifs with k <;> simp [k]
    have e2 : (if a = c then D b (fun z => d z a) x else 0) = if a = c then D b (fun z => d z c) x else 0 := by split_ifs with k <;> simp [k]
    rw [e1, e2]; ring
  · intro e _ he; rw [diag_inv h, Matrix.diagonal_apply_ne _ he.symm, zero_mul]
  · simp

/-! ### the round metric -/

/-- its Christoffel symbols -/
noncomputable def chr (N A : ℝ → ℝ) (c a b : Fin 4) (z : Event) : ℝ :=
  (![![![0, deriv N (z 1) / N (z 1), 0, 0], ![deriv N (z 1) / N (z 1), 0, 0, 0], ![0, 0, 0, 0], ![0, 0, 0, 0]],
     ![![N (z 1) * deriv N (z 1) / A (z 1) ^ 2, 0, 0, 0], ![0, deriv A (z 1) / A (z 1), 0, 0], ![0, 0, -(z 1 / A (z 1) ^ 2), 0], ![0, 0, 0, -(z 1 / A (z 1) ^ 2) * Real.sin (z 2) ^ 2]],
     ![![0, 0, 0, 0], ![0, 0, (z 1)⁻¹, 0], ![0, (z 1)⁻¹, 0, 0], ![0, 0, 0, -(Real.sin (z 2) * Real.cos (z 2))]],
     ![![0, 0, 0, 0], ![0, 0, 0, (z 1)⁻¹], ![0, 0, 0, Real.cos (z 2) / Real.sin (z 2)], ![0, (z 1)⁻¹, Real.cos (z 2) / Real.sin (z 2), 0]]] : Fin 4 → Fin 4 → Fin 4 → ℝ) c a b

lemma gam_round {N A : ℝ → ℝ} {z : Event} (hN : DifferentiableAt ℝ N (z 1)) (hA : DifferentiableAt ℝ A (z 1)) (n0 : N (z 1) ≠ 0) (a0 : A (z 1) ≠ 0) (r0 : z 1 ≠ 0) (s0 : Real.sin (z 2) ≠ 0) (c a b : Fin 4) :
    Gam (round N A) c a b z = chr N A c a b z := by
  have d0 : ∀ e, D e (fun z : Event => -(N (z 1)) ^ 2) z = if e = 1 then -(2 * N (z 1) * deriv N (z 1)) else 0 := fun e =>
    D_one (p := fun r => -(N r) ^ 2) (((hN.hasDerivAt.pow 2).neg).congr_deriv (by simp)) e
  have d1 : ∀ e, D e (fun z : Event => A (z 1) ^ 2) z = if e = 1 then 2 * A (z 1) * deriv A (z 1) else 0 := fun e =>
    D_one (p := fun r => A r ^ 2) ((hA.hasDerivAt.pow 2).congr_deriv (by simp)) e
  have d2 : ∀ e, D e (fun z : Event => z 1 ^ 2) z = if e = 1 then 2 * z 1 else 0 := fun e =>
    D_one (p := fun r => r ^ 2) (((hasDerivAt_id (z 1)).pow 2).congr_deriv (by simp)) e
  have d3 : ∀ e, D e (fun z : Event => (z 1 * Real.sin (z 2)) ^ 2) z = if e = 1 then 2 * z 1 * Real.sin (z 2) ^ 2 else if e = 2 then z 1 ^ 2 * (2 * Real.sin (z 2) * Real.cos (z 2)) else 0 := fun e => by
    have := D_two (p := fun r => r ^ 2) (q := fun t => Real.sin t ^ 2) (p' := 2 * z 1) (q' := 2 * Real.sin (z 2) * Real.cos (z 2)) (x := z) (((hasDerivAt_id (z 1)).pow 2).congr_deriv (by simp)) (((Real.hasDerivAt_sin (z 2)).pow 2).congr_deriv (by simp)) e
    simpa only [mul_pow] using this
  have h : ∀ i, (![-(N (z 1)) ^ 2, A (z 1) ^ 2, z 1 ^ 2, (z 1 * Real.sin (z 2)) ^ 2] : Fin 4 → ℝ) i ≠ 0 := by
    intro i; fin_cases i <;> simp [n0, a0, r0, s0]
  have g := gam_diag (fun z => ![-(N (z 1)) ^ 2, A (z 1) ^ 2, z 1 ^ 2, (z 1 * Real.sin (z 2)) ^ 2]) z h c a b
  unfold round; rw [g]; unfold chr
  fin_cases c <;> fin_cases a <;> fin_cases b <;> simp [d0, d1, d2, d3] <;> field_simp

/-- slopes of the symbols: n1, n2 the first two derivatives of N at the place, a1 that of A; J what stands for the slope of A'/A, which drops out -/
noncomputable def dchr (n n1 n2 a a1 J r s c : ℝ) (e k i j : Fin 4) : ℝ :=
  (![![![0, if e = 1 then (n2 * n - n1 ^ 2) / n ^ 2 else 0, 0, 0], ![if e = 1 then (n2 * n - n1 ^ 2) / n ^ 2 else 0, 0, 0, 0], ![0, 0, 0, 0], ![0, 0, 0, 0]],
     ![![if e = 1 then (n1 ^ 2 + n * n2) / a ^ 2 - 2 * n * n1 * a1 / a ^ 3 else 0, 0, 0, 0], ![0, if e = 1 then J else 0, 0, 0], ![0, 0, if e = 1 then -(1 / a ^ 2 - 2 * r * a1 / a ^ 3) else 0, 0],
        ![0, 0, 0, if e = 1 then -(1 / a ^ 2 - 2 * r * a1 / a ^ 3) * s ^ 2 else if e = 2 then -(r / a ^ 2) * (2 * s * c) else 0]],
     ![![0, 0, 0, 0], ![0, 0, if e = 1 then -(r ^ 2)⁻¹ else 0, 0], ![0, if e = 1 then -(r ^ 2)⁻¹ else 0, 0, 0], ![0, 0, 0, if e = 2 then -(c ^ 2 - s ^ 2) else 0]],
     ![![0, 0, 0, 0], ![0, 0, 0, if e = 1 then -(r ^ 2)⁻¹ else 0], ![0, 0, 0, if e = 2 then -(s ^ 2 + c ^ 2) / s ^ 2 else 0], ![0, if e = 1 then -(r ^ 2)⁻¹ else 0, if e = 2 then -(s ^ 2 + c ^ 2) / s ^ 2 else 0, 0]]] : Fin 4 → Fin 4 → Fin 4 → ℝ) k i j

lemma D_chr {N A : ℝ → ℝ} {x : Event} {n2 : ℝ} (hN : DifferentiableAt ℝ N (x 1)) (hN2 : HasDerivAt (deriv N) n2 (x 1)) (hA : DifferentiableAt ℝ A (x 1)) (n0 : N (x 1) ≠ 0) (a0 : A (x 1) ≠ 0) (r0 : x 1 ≠ 0) (s0 : Real.sin (x 2) ≠ 0) (e k i j : Fin 4) :
    D e (chr N A k i j) x = dchr (N (x 1)) (deriv N (x 1)) n2 (A (x 1)) (deriv A (x 1)) (D 1 (fun z => deriv A (z 1) / A (z 1)) x) (x 1) (Real.sin (x 2)) (Real.cos (x 2)) e k i j := by
  have h1 := hN.hasDerivAt
  have h2 := hA.hasDerivAt
  have a2 : A (x 1) ^ 2 ≠ 0 := pow_ne_zero 2 a0
  have t1 : ∀ e, D e (fun z : Event => deriv N (z 1) / N (z 1)) x = if e = 1 then (n2 * N (x 1) - deriv N (x 1) ^ 2) / N (x 1) ^ 2 else 0 := fun e =>
    D_one (p := fun r => deriv N r / N r) ((hN2.fun_div h1 n0).congr_deriv (by ring)) e
  have t2 : ∀ e, D e (fun z : Event => N (z 1) * deriv N (z 1) / A (z 1) ^ 2) x = if e = 1 then (deriv N (x 1) ^ 2 + N (x 1) * n2) / A (x 1) ^ 2 - 2 * N (x 1) * deriv N (x 1) * deriv A (x 1) / A (x 1) ^ 3 else 0 := fun e =>
    D_one (p := fun r => N r * deriv N r / A r ^ 2) (((h1.fun_mul hN2).fun_div (h2.fun_pow 2) a2).congr_deriv (by field_simp; ring)) e
  have t3 : ∀ e, D e (fun z : Event => deriv A (z 1) / A (z 1)) x = if e = 1 then D 1 (fun z => deriv A (z 1) / A (z 1)) x else 0 := fun e => by
    split_ifs with h
    · rw [h]
    · exact D_off (fun r => deriv A r / A r) h x
  have q : HasDerivAt (fun r => -(r / A r ^ 2)) (-(1 / A (x 1) ^ 2 - 2 * x 1 * deriv A (x 1) / A (x 1) ^ 3)) (x 1) :=
    (((hasDerivAt_id' (x 1)).fun_div (h2.fun_pow 2) a2).fun_neg).congr_deriv (by field_simp; ring)
  have t4 : ∀ e, D e (fun z : Event => -(z 1 / A (z 1) ^ 2)) x = if e = 1 then -(1 / A (x 1) ^ 2 - 2 * x 1 * deriv A (x 1) / A (x 1) ^ 3) else 0 := fun e => D_one q e
  have t5 : ∀ e, D e (fun z : Event => -(z 1 / A (z 1) ^ 2) * Real.sin (z 2) ^ 2) x = if e = 1 then -(1 / A (x 1) ^ 2 - 2 * x 1 * deriv A (x 1) / A (x 1) ^ 3) * Real.sin (x 2) ^ 2 else if e = 2 then -(x 1 / A (x 1) ^ 2) * (2 * Real.sin (x 2) * Real.cos (x 2)) else 0 := fun e =>
    D_two (q := fun t => Real.sin t ^ 2) q (((Real.hasDerivAt_sin (x 2)).fun_pow 2).congr_deriv (by simp)) e
  have t6 : ∀ e, D e (fun z : Event => (z 1)⁻¹) x = if e = 1 then -(x 1 ^ 2)⁻¹ else 0 := fun e => D_one (p := fun r => r⁻¹) (hasDerivAt_inv r0) e
  have t7 : ∀ e, D e (fun z : Event => -(Real.sin (z 2) * Real.cos (z 2))) x = if e = 2 then -(Real.cos (x 2) ^ 2 - Real.sin (x 2) ^ 2) else 0 := fun e =>
    D_ang (q := fun t => -(Real.sin t * Real.cos t)) (((Real.hasDerivAt_sin (x 2)).fun_mul (Real.hasDerivAt_cos (x 2))).fun_neg.congr_deriv (by ring)) e
  have t8 : ∀ e, D e (fun z : Event => Real.cos (z 2) / Real.sin (z 2)) x = if e = 2 then -(Real.sin (x 2) ^ 2 + Real.cos (x 2) ^ 2) / Real.sin (x 2) ^ 2 else 0 := fun e =>
    D_ang (q := fun t => Real.cos t / Real.sin t) (((Real.hasDerivAt_cos (x 2)).fun_div (Real.hasDerivAt_sin (x 2)) s0).congr_deriv (by ring)) e
  unfold chr dchr
  fin_cases k <;> fin_cases i <;> fin_cases j <;> simp only [Fin.zero_eta, Fin.mk_one, Fin.reduceFinMk, Matrix.cons_val, D_const, t1, t2, t3 e, t4, t5, t6, t7, t8]
end NCC1
