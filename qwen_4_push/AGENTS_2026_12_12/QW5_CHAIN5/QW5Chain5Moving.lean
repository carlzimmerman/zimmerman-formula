import QW5Chain5Fields

/-!
# QW5Chain5Moving — W1: a genuinely moving witness of the frozen statement

Lane QW5_CHAIN5, qwen_4_push wave 2026-12-12. Information only; adopts nothing; changes no gate
word. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled.

The zero-polarization cubic class

    Q = C = -1 + B(tau) u^3,      V = alpha(tau) u,      p = (Q-C)/u^2 = 0

solves the refined moving system for EVERY `eta` and every annulus, provided

    alpha' = -(alpha^2 + B),      B' = -3 alpha B.

(`p = 0` makes the signed law and the cap exact; `C = Q` makes the radial equation `0 = 0`; the
transport equation and the force law reduce to the two ODEs.) With `alpha(0) = 0` and `B(0) = B0 > 0`
this is a genuine continuation of a zero-velocity slice whose acceleration at `tau = 0` is
`V_tau(0,u) = -B0 u != 0`: the witness is NOT a static solution, so the frozen statement is not
satisfied only by frozen data.

The ODE system is polynomial, so Picard-Lindelof (Mathlib `IsPicardLindelof`) supplies the local
solution with explicit constants: `a = 2 B0`, `K = 19 B0 + 1`, `L = 22 B0^2 + 3 B0`, `T = B0 / L`.
-/

noncomputable section

namespace QW5Chain5

open Set Metric

/-- The `(alpha, B)` vector field of the cubic zero-polarization class. -/
def cubicField : ℝ → ℝ × ℝ → ℝ × ℝ := fun _ p => (-(p.1 ^ 2 + p.2), -3 * p.1 * p.2)

/-- Component bounds inside the closed ball of radius `a = 2 B0` around `(0, B0)`. -/
theorem cubicField_bounds {B0 : ℝ} (hB0 : 0 < B0) {p : ℝ × ℝ}
    (hp : p ∈ closedBall ((0 : ℝ), B0) (2 * B0)) :
    |p.1| ≤ 2 * B0 ∧ |p.2| ≤ 3 * B0 := by
  have hd : max (dist p.1 (0 : ℝ)) (dist p.2 B0) ≤ 2 * B0 := by
    have := hp
    rwa [mem_closedBall, Prod.dist_eq] at this
  constructor
  · have h1 : dist p.1 (0 : ℝ) ≤ 2 * B0 := le_trans (le_max_left _ _) hd
    simpa using h1
  · have h1 : dist p.2 B0 ≤ 2 * B0 := le_trans (le_max_right _ _) hd
    rw [Real.dist_eq] at h1
    have h2 := abs_le.mp h1
    have h3 : |p.2| = |(p.2 - B0) + B0| := by ring_nf
    rw [h3]
    calc |(p.2 - B0) + B0| ≤ |p.2 - B0| + |B0| := abs_add_le _ _
      _ ≤ 2 * B0 + B0 := by rw [abs_of_pos hB0]; linarith [h2.2]
      _ = 3 * B0 := by ring

/-- The vector field is Lipschitz on the ball with `K = 19 B0 + 1` (it is time-independent). -/
theorem cubicField_lipschitz {B0 : ℝ} (hB0 : 0 < B0) (t : ℝ) :
    LipschitzOnWith (Real.toNNReal (19 * B0 + 1)) (cubicField t)
      (closedBall ((0 : ℝ), B0) (2 * B0)) := by
  refine LipschitzOnWith.of_dist_le_mul ?_
  intro x hx y hy
  obtain ⟨hx1, hx2⟩ := cubicField_bounds hB0 hx
  obtain ⟨hy1, hy2⟩ := cubicField_bounds hB0 hy
  have hd : (0 : ℝ) ≤ dist x y := dist_nonneg
  have hd1 : dist x.1 y.1 ≤ dist x y := by
    have := le_max_left (dist x.1 y.1) (dist x.2 y.2)
    rwa [← Prod.dist_eq] at this
  have hd2 : dist x.2 y.2 ≤ dist x y := by
    have := le_max_right (dist x.1 y.1) (dist x.2 y.2)
    rwa [← Prod.dist_eq] at this
  have hK : ((Real.toNNReal (19 * B0 + 1) : NNReal) : ℝ) = 19 * B0 + 1 :=
    Real.coe_toNNReal _ (by linarith [hB0.le])
  rw [Prod.dist_eq, hK]
  have hc1 : |(cubicField t x).1 - (cubicField t y).1| ≤ (19 * B0 + 1) * dist x y := by
    have h1 : (cubicField t x).1 - (cubicField t y).1
        = (y.1 - x.1) * (y.1 + x.1) + (y.2 - x.2) := by
      simp only [cubicField]; ring
    have ha : |y.1 + x.1| ≤ 4 * B0 := by
      calc |y.1 + x.1| ≤ |y.1| + |x.1| := abs_add_le _ _
        _ ≤ 2 * B0 + 2 * B0 := by linarith
        _ = 4 * B0 := by ring
    have hb : |y.1 - x.1| = dist x.1 y.1 := by rw [Real.dist_eq, abs_sub_comm]
    have hc : |y.2 - x.2| = dist x.2 y.2 := by rw [Real.dist_eq, abs_sub_comm]
    have hmul : |(y.1 - x.1) * (y.1 + x.1)| ≤ dist x.1 y.1 * (4 * B0) := by
      rw [abs_mul, hb]
      exact mul_le_mul_of_nonneg_left ha (abs_nonneg _)
    have hsum : |(y.1 - x.1) * (y.1 + x.1) + (y.2 - x.2)|
        ≤ dist x.1 y.1 * (4 * B0) + dist x.2 y.2 := by
      calc |(y.1 - x.1) * (y.1 + x.1) + (y.2 - x.2)|
          ≤ |(y.1 - x.1) * (y.1 + x.1)| + |y.2 - x.2| := abs_add_le _ _
        _ ≤ dist x.1 y.1 * (4 * B0) + dist x.2 y.2 := by rw [hc]; linarith
    rw [h1]
    have hfin : dist x.1 y.1 * (4 * B0) + dist x.2 y.2 ≤ (19 * B0 + 1) * dist x y := by
      have p1 : dist x.1 y.1 * (4 * B0) ≤ dist x y * (4 * B0) :=
        mul_le_mul_of_nonneg_right hd1 (by linarith)
      nlinarith [p1, hd2, hd, hB0]
    exact le_trans hsum hfin
  have hc2 : |(cubicField t x).2 - (cubicField t y).2| ≤ (19 * B0 + 1) * dist x y := by
    have h1 : (cubicField t x).2 - (cubicField t y).2 =
        -3 * (x.1 * (x.2 - y.2) + y.2 * (x.1 - y.1)) := by
      simp only [cubicField]; ring
    have h2 : |x.1 * (x.2 - y.2) + y.2 * (x.1 - y.1)|
        ≤ 2 * B0 * dist x.2 y.2 + 3 * B0 * dist x.1 y.1 := by
      have e1 : |x.2 - y.2| = dist x.2 y.2 := by rw [Real.dist_eq]
      have e2 : |x.1 - y.1| = dist x.1 y.1 := by rw [Real.dist_eq]
      have m1 : |x.1 * (x.2 - y.2)| ≤ 2 * B0 * dist x.2 y.2 := by
        rw [abs_mul, e1]
        exact mul_le_mul_of_nonneg_right hx1 (abs_nonneg _)
      have m2 : |y.2 * (x.1 - y.1)| ≤ 3 * B0 * dist x.1 y.1 := by
        rw [abs_mul, e2]
        exact mul_le_mul_of_nonneg_right hy2 (abs_nonneg _)
      calc |x.1 * (x.2 - y.2) + y.2 * (x.1 - y.1)|
          ≤ |x.1 * (x.2 - y.2)| + |y.2 * (x.1 - y.1)| := abs_add_le _ _
        _ ≤ 2 * B0 * dist x.2 y.2 + 3 * B0 * dist x.1 y.1 := by linarith
    rw [h1, abs_mul]
    have h3 : |(-3 : ℝ)| = 3 := by norm_num
    rw [h3]
    have hfin : 3 * (2 * B0 * dist x.2 y.2 + 3 * B0 * dist x.1 y.1)
        ≤ (19 * B0 + 1) * dist x y := by
      have p1 : 2 * B0 * dist x.2 y.2 ≤ 2 * B0 * dist x y :=
        mul_le_mul_of_nonneg_left hd2 (by linarith)
      have p2 : 3 * B0 * dist x.1 y.1 ≤ 3 * B0 * dist x y :=
        mul_le_mul_of_nonneg_left hd1 (by linarith)
      nlinarith [p1, p2, hd, hB0]
    have h3' : |x.1 * (x.2 - y.2) + y.2 * (x.1 - y.1)|
        ≤ 2 * B0 * dist x.2 y.2 + 3 * B0 * dist x.1 y.1 := h2
    calc 3 * |x.1 * (x.2 - y.2) + y.2 * (x.1 - y.1)|
        ≤ 3 * (2 * B0 * dist x.2 y.2 + 3 * B0 * dist x.1 y.1) := by linarith
      _ ≤ (19 * B0 + 1) * dist x y := hfin
  exact max_le hc1 hc2

/-- The vector field is bounded on the ball by `L = 22 B0^2 + 3 B0`. -/
theorem cubicField_norm_le {B0 : ℝ} (hB0 : 0 < B0) (t : ℝ) {p : ℝ × ℝ}
    (hp : p ∈ closedBall ((0 : ℝ), B0) (2 * B0)) :
    ‖cubicField t p‖ ≤ 22 * B0 ^ 2 + 3 * B0 := by
  obtain ⟨h1, h2⟩ := cubicField_bounds hB0 hp
  have hc1 : |(cubicField t p).1| ≤ 22 * B0 ^ 2 + 3 * B0 := by
    have e : (cubicField t p).1 = -(p.1 ^ 2 + p.2) := rfl
    rw [e, abs_neg]
    have ha : p.1 ^ 2 ≤ (2 * B0) ^ 2 := by
      have := abs_le.mp h1
      nlinarith [this.1, this.2]
    have hb := abs_le.mp h2
    calc |p.1 ^ 2 + p.2| ≤ |p.1 ^ 2| + |p.2| := abs_add_le _ _
      _ = p.1 ^ 2 + |p.2| := by rw [abs_of_nonneg (sq_nonneg _)]
      _ ≤ (2 * B0) ^ 2 + 3 * B0 := by linarith [hb.2]
      _ = 4 * B0 ^ 2 + 3 * B0 := by ring
      _ ≤ 22 * B0 ^ 2 + 3 * B0 := by nlinarith [sq_nonneg B0]
  have hc2 : |(cubicField t p).2| ≤ 22 * B0 ^ 2 + 3 * B0 := by
    have e : (cubicField t p).2 = -3 * p.1 * p.2 := rfl
    rw [e, abs_mul, abs_mul]
    have h3 : |(-3 : ℝ)| = 3 := by norm_num
    rw [h3]
    have hm : |p.1| * |p.2| ≤ (2 * B0) * (3 * B0) :=
      mul_le_mul h1 h2 (abs_nonneg _) (by linarith)
    nlinarith [hm, hB0, sq_nonneg B0]
  rw [Prod.norm_def]
  exact max_le hc1 hc2

/-- **W1, the ODE.** Picard-Lindelof for the cubic class: for every `B0 > 0` there are `alpha`,
`B` on a right interval `[0, eps)` with `alpha 0 = 0`, `B 0 = B0` and the two equations. -/
theorem exists_cubic_solution (B0 : ℝ) (hB0 : 0 < B0) :
    ∃ eps : ℝ, 0 < eps ∧ ∃ α B : ℝ → ℝ, α 0 = 0 ∧ B 0 = B0 ∧
      (∀ τ ∈ Ico 0 eps, HasDerivAt α (-(α τ ^ 2 + B τ)) τ) ∧
      (∀ τ ∈ Ico 0 eps, HasDerivAt B (-3 * α τ * B τ) τ) := by
  set L : ℝ := 22 * B0 ^ 2 + 3 * B0 with hL
  have hLpos : 0 < L := by rw [hL]; nlinarith [sq_nonneg B0, hB0]
  set T : ℝ := B0 / L with hT
  have hTpos : 0 < T := by rw [hT]; exact div_pos hB0 hLpos
  have hmul : L * max (T - 0) (0 - -T) ≤ 2 * B0 - 0 := by
    have hTL : L * T = B0 := by
      rw [hT]; field_simp
    have hle : max (T - 0) (0 - -T) ≤ T := by
      apply max_le <;> linarith
    calc L * max (T - 0) (0 - -T) ≤ L * T := mul_le_mul_of_nonneg_left hle hLpos.le
      _ = B0 := hTL
      _ ≤ 2 * B0 - 0 := by linarith
  have hPL : IsPicardLindelof (f := cubicField) (tmin := -T) (tmax := T)
      (t₀ := ⟨0, by linarith, hTpos.le⟩) (x₀ := ((0 : ℝ), B0))
      (a := ⟨2 * B0, by linarith [hB0.le]⟩) (r := 0) (L := ⟨L, hLpos.le⟩)
      (K := Real.toNNReal (19 * B0 + 1)) := by
    refine ⟨?_, ?_, ?_, ?_⟩
    · intro t _
      exact cubicField_lipschitz hB0 t
    · intro x _
      exact continuousOn_const
    · intro t _ x hx
      exact cubicField_norm_le hB0 t hx
    · show L * max (T - 0) (0 - -T) ≤ 2 * B0 - 0
      exact hmul
  obtain ⟨sol, hsol0, hsol⟩ :=
    IsPicardLindelof.exists_eq_forall_mem_Icc_hasDerivWithinAt₀ (tmin := -T) (tmax := T) hPL
  have hval : sol 0 = ((0 : ℝ), B0) := hsol0
  refine ⟨T, hTpos, fun τ => (sol τ).1, fun τ => (sol τ).2, by simp [hval], by simp [hval], ?_, ?_⟩
  · intro τ hτ
    have hd : HasDerivAt sol (cubicField τ (sol τ)) τ :=
      (hsol τ ⟨by linarith [hτ.1, hTpos], hτ.2.le⟩).hasDerivAt (Icc_mem_nhds (by linarith [hτ.1, hTpos]) hτ.2)
    have h1 := (ContinuousLinearMap.fst ℝ ℝ ℝ).hasFDerivAt.comp_hasDerivAt τ hd
    have e : cubicField τ (sol τ) = (-((sol τ).1 ^ 2 + (sol τ).2), -3 * (sol τ).1 * (sol τ).2) := rfl
    rw [e] at h1
    exact h1
  · intro τ hτ
    have hd : HasDerivAt sol (cubicField τ (sol τ)) τ :=
      (hsol τ ⟨by linarith [hτ.1, hTpos], hτ.2.le⟩).hasDerivAt (Icc_mem_nhds (by linarith [hτ.1, hTpos]) hτ.2)
    have h1 := (ContinuousLinearMap.snd ℝ ℝ ℝ).hasFDerivAt.comp_hasDerivAt τ hd
    have e : cubicField τ (sol τ) = (-((sol τ).1 ^ 2 + (sol τ).2), -3 * (sol τ).1 * (sol τ).2) := rfl
    rw [e] at h1
    exact h1

/-- The cubic class fields. -/
def cubicQ (B : ℝ → ℝ) : ℝ → ℝ → ℝ := fun τ u => -1 + B τ * u ^ 3
def cubicV (α : ℝ → ℝ) : ℝ → ℝ → ℝ := fun τ u => α τ * u

/-- Derivative of the cubic charge profile in `u`. -/
theorem deriv_cubicQ (B : ℝ → ℝ) (τ : ℝ) :
    deriv (cubicQ B τ) = fun u => 3 * B τ * u ^ 2 := by
  funext u
  have h : HasDerivAt (fun v : ℝ => -1 + B τ * v ^ 3) (3 * B τ * u ^ 2) u := by
    simpa [mul_assoc, mul_comm, mul_left_comm] using
      (((hasDerivAt_pow 3 u).const_mul (B τ)).const_add (-1))
  exact h.deriv

/-- **W1 (the witness).** For every `eta`, every annulus and every `B0 > 0`, the cubic
zero-polarization class with `(alpha, B)` from `exists_cubic_solution` satisfies the refined frozen
statement, with `Q = C = -1 + B tau u^3` and `V = alpha tau u`. -/
theorem exists_moving_continuation (eta u1 u2 B0 : ℝ) (hB0 : 0 < B0) :
    LocalMovingContinuation (fun u => -1 + B0 * u ^ 3) eta u1 u2 := by
  obtain ⟨eps, heps, α, B, hα0, hB0', hα, hB⟩ := exists_cubic_solution B0 hB0
  refine ⟨eps, heps, cubicQ B, cubicV α, cubicQ B, ?_⟩
  refine ⟨fun u _ => by simp [cubicQ, hB0'], fun u _ => by simp [cubicV, hα0], ?_, ?_, ?_, ?_⟩
  · -- transport: Q_tau = -V Q_u
    intro τ hτ u _
    rcases eq_or_ne u 0 with rfl | hu
    · simpa [cubicQ, cubicV] using hasDerivAt_const (x := τ) (-1 : ℝ)
    · have h1 : HasDerivAt (fun t => -1 + B t * u ^ 3) ((-3 * α τ * B τ) * u ^ 3) τ :=
        (hB τ hτ).mul_const (u ^ 3) |>.const_add (-1)
      have h2 : -((cubicV α τ u) * deriv (cubicQ B τ) u) = (-3 * α τ * B τ) * u ^ 3 := by
        rw [deriv_cubicQ]
        simp only [cubicV]
        field_simp
        try ring
      rw [h2]
      exact h1
  · -- force law: V_tau = W'(0) - (1+Q)/u^2 - V V_u
    intro τ hτ u _
    rcases eq_or_ne u 0 with rfl | hu
    · have hc : HasDerivAt (fun t => cubicV α t 0) 0 τ := by
        have hfun : (fun t => cubicV α t 0) = fun _ => (0 : ℝ) := by
          funext t; simp [cubicV]
        rw [hfun]; exact hasDerivAt_const τ 0
      simpa [cubicQ, cubicV] using hc
    · have hv : deriv (cubicV α τ) u = α τ := by
        have h : HasDerivAt (fun v : ℝ => α τ * v) (α τ) u := by
          simpa using (hasDerivAt_id u).const_mul (α τ)
        exact h.deriv
      have h1 : HasDerivAt (fun t => α t * u) ((-(α τ ^ 2 + B τ)) * u) τ :=
        (hα τ hτ).mul_const u
      have h2 : (cubicQ B τ u - cubicQ B τ u) / u ^ 2
            / (1 - |(cubicQ B τ u - cubicQ B τ u) / u ^ 2|)
          - (1 + cubicQ B τ u) / u ^ 2 - cubicV α τ u * deriv (cubicV α τ) u
          = (-(α τ ^ 2 + B τ)) * u := by
        rw [hv]
        simp only [cubicQ, cubicV]
        field_simp
        ring
      rw [h2]
      exact h1
  · -- radial equation: C_uu - 2 C_u/u = 0
    intro τ hτ u _
    have h1 : deriv (deriv (cubicQ B τ)) u = 6 * B τ * u := by
      rw [deriv_cubicQ]
      have h2 : HasDerivAt (fun v : ℝ => 3 * B τ * v ^ 2) (6 * B τ * u) u := by
        have h0 : HasDerivAt (fun v : ℝ => v ^ 2) (2 * u) u := by
          simpa using hasDerivAt_pow 2 u
        have h3 : HasDerivAt (fun v : ℝ => 3 * B τ * v ^ 2) ((3 * B τ) * (2 * u)) u :=
          h0.const_mul (3 * B τ)
        have h4 : (3 * B τ) * (2 * u) = 6 * B τ * u := by ring
        rw [h4] at h3
        exact h3
      exact h2.deriv
    have h1' : deriv (cubicQ B τ) u = 3 * B τ * u ^ 2 := congrFun (deriv_cubicQ B τ) u
    rw [h1, h1']
    rcases eq_or_ne u 0 with rfl | hu
    · simp
    · have hL : 6 * B τ * u - 2 * (3 * B τ * u ^ 2) / u = 0 := by
        field_simp
        ring
      have hR : -eta ^ 2 * ((cubicQ B τ u - cubicQ B τ u))
          / (1 - |(cubicQ B τ u - cubicQ B τ u) / u ^ 2|) = 0 := by simp
      rw [hL, hR]
  · -- cap: |0| < 1
    intro τ hτ u _
    simp

/-- **W1b (the witness moves).** The witness is not static: at `tau = 0` its velocity field has
derivative `-B0 u`, nonzero for every `u != 0`. The frozen statement is therefore not satisfied only
by frozen data. -/
theorem witness_is_moving (B0 : ℝ) (hB0 : 0 < B0) :
    ∃ eps : ℝ, 0 < eps ∧ ∃ α B : ℝ → ℝ, α 0 = 0 ∧ B 0 = B0 ∧
      ∀ u : ℝ, u ≠ 0 →
        HasDerivAt (fun t => cubicV α t u) (-B0 * u) 0 ∧ (-B0 * u) ≠ 0 := by
  obtain ⟨eps, heps, α, B, hα0, hB0', hα, hB⟩ := exists_cubic_solution B0 hB0
  refine ⟨eps, heps, α, B, hα0, hB0', fun u hu => ?_⟩
  have h1 : HasDerivAt (fun t => α t * u) ((-(α 0 ^ 2 + B 0)) * u) 0 :=
    (hα 0 ⟨le_rfl, heps⟩).mul_const u
  have h2 : (-(α 0 ^ 2 + B 0)) * u = -B0 * u := by rw [hα0, hB0']; ring
  rw [h2] at h1
  exact ⟨h1, mul_ne_zero (by simpa using hB0.ne') hu⟩

/-- **W2c.** The PRINTED statement is also satisfiable: the constant `-1` fields satisfy the
`+2 C_u/u` constraint too (`0 + 0 = 0`). So the printed text is not false; it is inconsistent with
the record's own M4 on the cubic zero-polarization family (W2), which is D1. -/
theorem exists_printed_continuation_const (eta u1 u2 : ℝ) :
    LocalMovingContinuationPrinted (fun _ => -1) eta u1 u2 := by
  refine ⟨1, one_pos, fun _ _ => -1, fun _ _ => 0, fun _ _ => -1, ?_⟩
  refine ⟨fun u _ => rfl, fun u _ => rfl, ?_, ?_, ?_, ?_⟩
  · intro τ _ u _
    simpa using hasDerivAt_const (x := τ) (-1 : ℝ)
  · intro τ _ u _
    simpa using hasDerivAt_const (x := τ) (0 : ℝ)
  · intro τ _ u _
    simp
  · intro τ _ u _
    simp

#print axioms cubicField_bounds
#print axioms cubicField_lipschitz
#print axioms cubicField_norm_le
#print axioms exists_cubic_solution
#print axioms deriv_cubicQ
#print axioms exists_moving_continuation
#print axioms witness_is_moving
#print axioms exists_printed_continuation_const

end QW5Chain5

/-!
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
-/
