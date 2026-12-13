import QW5ShortTimeGreen

/-!
# QW5ShortTimePicard — the standard theorem the frozen step reduces to, and the reduction

Lane QW5_SHORTTIME, qwen_4_push wave 2026-12-12. Information only; adopts nothing; changes no gate
word. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled.

`picard_local` is Picard-Lindeloef for an ODE in an arbitrary COMPLETE NORMED SPACE `E`, with the
explicit interval `eps` fixed by `2 eps M <= 1` and `2 eps L <= 1` (bound `M`, Lipschitz constant
`L` on the unit ball). It is the standard theorem the frozen step reduces to: instantiate
`E = C^1([u1,u2])^2` with the sup-C^1 norm, `y = (Q(tau,.), V(tau,.))`, and
`F tau y = (-(V d_u Q), -(V d_u V) + W'(p) - (1+Q)/u^2)` with `C = ` the Green field of `Q`
(QW5ShortTimeGreen `greenField_ode`): the frozen system IS that ODE (see
`REPORT.md` "exact hypotheses"), and `shortTimeCoupledSolution_of_methodOfLines` below turns any
such ODE solution into the frozen statement.

`MethodOfLines` is the printed hypothesis bundle: a complete normed space `E`, a vector field `F`
with the bound `M` and constant `L` on the unit ball, continuity in `tau`, the explicit `eps`, a
decode map `E -> (tau,u) -> (Q,V,C)`, and the two clauses that make the decode a solution of M1-M4
and of the joint C^1 class. `shortTimeCoupledSolution_of_methodOfLines` proves that the bundle
implies `ShortTimeCoupledSolution`; the bundle itself is NOT proved inhabited here (that is the
analytic step: constructing the Banach space of C^1 slices, which the pinned Mathlib does not
carry), and the numeric layer measures its constants at the member's data.
-/

noncomputable section

set_option linter.style.haveILetI false

namespace QW5ShortTime

open Set Filter Metric

/-! ## 1 · The standard theorem: Picard-Lindeloef in a Banach space, explicit interval -/

/-- **Picard-Lindeloef in a complete normed space, with explicit constants.**
`M` bounds the field on the unit ball around `y0`, `L` is its Lipschitz constant there, and
`eps > 0` satisfies `2 eps M <= 1`, `2 eps L <= 1`. Then there is a solution on `[0,eps)`. -/
theorem picard_local {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] [CompleteSpace E]
    {F : ℝ → E → E} {y0 : E} {M L eps : ℝ}
    (hM : 0 ≤ M) (hL : 0 ≤ L) (heps : 0 < eps)
    (hbound : ∀ t ∈ Icc 0 eps, ∀ y ∈ closedBall y0 1, ‖F t y‖ ≤ M)
    (hlip : ∀ t ∈ Icc 0 eps, ∀ y ∈ closedBall y0 1, ∀ z ∈ closedBall y0 1,
      ‖F t y - F t z‖ ≤ L * ‖y - z‖)
    (hcont : ∀ x ∈ closedBall y0 1, ContinuousOn (F · x) (Icc 0 eps))
    (hT1 : eps * M ≤ 1 / 2) (_hT2 : eps * L ≤ 1 / 2) :
    ∃ y : ℝ → E, y 0 = y0 ∧ ∀ t ∈ Ioo 0 eps, HasDerivAt y (F t (y t)) t := by
  have hmul : M * max (eps - 0) (0 - 0) ≤ 1 - 0 := by
    have hmax : max (eps - 0) (0 - 0) ≤ eps := by
      apply max_le <;> linarith
    have h1 : M * max (eps - 0) (0 - 0) ≤ M * eps :=
      mul_le_mul_of_nonneg_left hmax hM
    linarith
  have hPL : IsPicardLindelof (f := F) (tmin := 0) (tmax := eps)
      (t₀ := ⟨0, le_rfl, le_of_lt heps⟩) (x₀ := y0) (a := 1) (r := 0)
      (L := ⟨M, hM⟩) (K := Real.toNNReal L) := by
    refine ⟨?_, ?_, ?_, ?_⟩
    · intro t ht
      refine LipschitzOnWith.of_dist_le_mul ?_
      intro x hx z hz
      rw [Real.coe_toNNReal L hL, dist_eq_norm, dist_eq_norm]
      exact hlip t ht x hx z hz
    · exact hcont
    · intro t ht x hx
      exact hbound t ht x hx
    · show M * max (eps - 0) (0 - 0) ≤ 1 - 0
      exact hmul
  obtain ⟨y, hy0, hy⟩ := IsPicardLindelof.exists_eq_forall_mem_Icc_hasDerivWithinAt₀ hPL
  exact ⟨y, hy0, fun t ht => (hy t ⟨ht.1.le, ht.2.le⟩).hasDerivAt (Icc_mem_nhds ht.1 ht.2)⟩

/-- Non-vacuity of the standard theorem: the constant field `F = 0` on `E = ℝ`. -/
theorem picard_local_nonvacuous :
    ∃ y : ℝ → ℝ, y 0 = 0 ∧ ∀ t ∈ Ioo 0 (1 : ℝ), HasDerivAt y 0 t := by
  have hzero := picard_local (E := ℝ) (F := fun _ _ => (0 : ℝ)) (y0 := 0) (M := 0) (L := 0)
    (eps := 1) le_rfl le_rfl one_pos
    (by intro t _ y _; simp)
    (by intro t _ y _ z _; simp)
    (by intro x _; exact continuousOn_const)
    (by norm_num) (by norm_num)
  exact hzero

/-! ## 2 · The printed hypothesis bundle: the method of lines -/

/-- **The printed hypothesis bundle.** A complete normed space of slices `E`, the method-of-lines
vector field `F`, its bound `M` and constant `L` on the unit ball, continuity in `tau`, the explicit
`eps` with `2 eps M <= 1` and `2 eps L <= 1`, a decode map from a slice to the three fields, the
initial slice, and the two compatibility clauses: the decode of any ODE solution satisfies the
frozen M1-M4 (`hfield`) and the joint C^1 class (`hsmooth`). -/
structure MethodOfLines (Qm Cm : ℝ → ℝ) (eta u1 u2 : ℝ) where
  E : Type*
  [instNA : NormedAddCommGroup E]
  [instNS : NormedSpace ℝ E]
  [instCS : CompleteSpace E]
  F : ℝ → E → E
  y0 : E
  M : ℝ
  L : ℝ
  eps : ℝ
  hM : 0 ≤ M
  hL : 0 ≤ L
  heps : 0 < eps
  hbound : ∀ t ∈ Icc 0 eps, ∀ y ∈ closedBall y0 1, ‖F t y‖ ≤ M
  hlip : ∀ t ∈ Icc 0 eps, ∀ y ∈ closedBall y0 1, ∀ z ∈ closedBall y0 1,
    ‖F t y - F t z‖ ≤ L * ‖y - z‖
  hcont : ∀ x ∈ closedBall y0 1, ContinuousOn (F · x) (Icc 0 eps)
  hT1 : eps * M ≤ 1 / 2
  hT2 : eps * L ≤ 1 / 2
  decode : E → ℝ → ℝ × ℝ × ℝ
  hinit : ∀ u ∈ Icc u1 u2, decode y0 u = (Qm u, 0, Cm u)
  hfield : ∀ y : ℝ → E, y 0 = y0 → (∀ t ∈ Ioo 0 eps, HasDerivAt y (F t (y t)) t) →
    QW5Chain5.MovingFields eps Qm eta u1 u2
      (fun τ u => (decode (y τ) u).1) (fun τ u => (decode (y τ) u).2.1)
      (fun τ u => (decode (y τ) u).2.2)
  hsmooth : ∀ y : ℝ → E, (∀ t ∈ Ioo 0 eps, HasDerivAt y (F t (y t)) t) →
    ∀ τ ∈ Ico 0 eps, ∀ u ∈ Icc u1 u2,
      ContinuousAt (fun p : ℝ × ℝ => deriv (fun v => (decode (y τ) v).1) p.2) (τ, u) ∧
      ContinuousAt (fun p : ℝ × ℝ => deriv (fun v => (decode (y τ) v).2.1) p.2) (τ, u) ∧
      ContinuousAt (fun p : ℝ × ℝ => deriv (fun v => (decode (y τ) v).2.2) p.2) (τ, u)

/-- **The reduction.** The printed bundle implies `ShortTimeCoupledSolution`. -/
theorem shortTimeCoupledSolution_of_methodOfLines {Qm Cm : ℝ → ℝ} {eta u1 u2 : ℝ}
    (h : MethodOfLines Qm Cm eta u1 u2) :
    QW5Chain5.ShortTimeCoupledSolution Qm Cm eta u1 u2 := by
  letI := h.instNA
  letI := h.instNS
  letI := h.instCS
  obtain ⟨y, hy0, hy⟩ := picard_local (F := h.F) (y0 := h.y0) (M := h.M) (L := h.L)
    (eps := h.eps) h.hM h.hL h.heps h.hbound h.hlip h.hcont h.hT1 h.hT2
  exact ⟨h.eps, h.heps, (fun τ u => (h.decode (y τ) u).1), (fun τ u => (h.decode (y τ) u).2.1),
    (fun τ u => (h.decode (y τ) u).2.2), h.hfield y hy0 hy,
    (fun u hu => by
      dsimp only
      rw [hy0]
      exact congrArg (fun t => t.2.2) (h.hinit u hu)), h.hsmooth y hy⟩

#print axioms picard_local
#print axioms picard_local_nonvacuous
#print axioms shortTimeCoupledSolution_of_methodOfLines

end QW5ShortTime

/-!
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
-/
