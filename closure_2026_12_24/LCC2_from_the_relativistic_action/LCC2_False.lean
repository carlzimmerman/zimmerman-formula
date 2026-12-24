import LCC2_Curvature
import LCC2_Stream
import LCC2_Run
import LCC1_False
/-! F1 to F5: five altered statements, each proved false. They show that the targets say something. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC2
open LCC1

/-- F1. U1 without the divergence -/
def F1 : Prop := ∀ (g : Event → Tab) (x : Event), (∀ z, (g z).IsSymm) → (∀ a b, ContDiffAt ℝ 2 (fun z => g z a b) x) → (g x).det < 0 →
  vol (g x) * Scal g x = Lag (g x) (slopes g x)

/-- F2. U6 with the clock's rate bent and space left flat -/
def F2 : Prop := ∀ (c : Par) (lam kap : ℝ) (rb rc phi y : Space → ℝ) (P : Space → Space), Par.Class rb rc phi y P → c.Stationary rb rc phi y P →
  Still c ⟨lam, 0, 0, kap⟩ rb rc (fun x => Matrix.diagonal ![-2 * phi x, 0, 0, 0]) y P

/-- F3. A stream may move at any speed -/
def F3 : Prop := ∀ (g : Tab) (M : ℝ) (V : Fin 4 → ℝ), g.IsSymm → g.det ≠ 0 → 0 < M → ∃ p e, 0 < e ∧ Settled g M V p e

/-- F4. Free charge (f = 0) feels the push -/
def F4 : Prop := ∀ (a b : ℝ) (Phi y : Space → ℝ) (X : ℝ → Space), a < b → ContDiff ℝ 1 Phi → ContDiff ℝ 1 y → ContDiff ℝ 2 X →
  (∀ w : ℝ → Space, ContDiff ℝ ∞ w → HasCompactSupport w → tsupport w ⊆ Ioo a b →
    HasDerivAt (fun t : ℝ => ∫ T in a..b, slowRun 0 Phi y (fun T => X T + t • w T) T) 0 0) →
  ∀ T ∈ Ioo a b, deriv (deriv X) T = -gradient Phi (X T) - gradient y (X T)

/-- F5. U5 (a) with Lambda left out -/
def F5 : Prop := ∀ (c : Par) (lam kap Lam nu : ℝ) (rb rc : Space → ℝ) (h : Space → Tab) (y : Space → ℝ) (P : Space → Space),
  (∀ x, (h x).IsSymm) → (∀ a b, ∃ K, LipschitzWith K fun x => h x a b) → Par.Class rb rc (fun x => pot (h x)) y P → ∀ f : Space → ℝ, Par.Test f →
  slowChange c ⟨lam, Lam, nu, kap⟩ rb rc ⟨h, y, P, id⟩ ⟨fun x => h x + (-2 * f x) • (1 : Tab), y, P, id⟩ =
    c.change rb rc (fun x => pot (h x)) y P (fun x => pot (h x) + f x) y P id

/-! ### F1: a clock whose rate has a least value at one place -/
noncomputable def cup (e : Event) : Tab := Matrix.diagonal ![-(1 + e 1 ^ 2), 1, 1, 1]

lemma cup_pos (e : Event) : 0 < 1 + e 1 ^ 2 := by positivity
lemma cup_det (e : Event) : (cup e).det = -(1 + e 1 ^ 2) := by simp [cup, Matrix.det_diagonal, Fin.prod_univ_four]
lemma cup_inv (e : Event) : (cup e)⁻¹ = Matrix.diagonal ![-(1 + e 1 ^ 2)⁻¹, 1, 1, 1] := by
  refine Matrix.inv_eq_left_inv ?_
  have := (cup_pos e).ne'
  rw [cup, Matrix.diagonal_mul_diagonal, ← Matrix.diagonal_one]
  congr 1; funext i; fin_cases i <;> simp
  field_simp; ring

lemma sq_slope (e : Event) (c : Fin 4) : D c (fun z : Event => -(1 + z 1 ^ 2)) e = if c = 1 then -(2 * e 1) else 0 := by
  have h : HasFDerivAt (fun z : Event => z 1) (ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 4 => ℝ) 1) e := (ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 4 => ℝ) 1).hasFDerivAt
  have := ((h.fun_mul h).const_add 1).fun_neg
  have q : (fun z : Event => -(1 + z 1 ^ 2)) = fun z => -(1 + z 1 * z 1) := by funext z; ring
  unfold D; rw [q, this.fderiv]
  simp only [neg_apply, add_apply, smul_apply, ContinuousLinearMap.proj_apply, Pi.single_apply, smul_eq_mul, eq_comm (a := (1 : Fin 4))]
  split_ifs <;> ring

lemma cup_slopes (e : Event) (c a b : Fin 4) : slopes cup e c a b = if c = 1 ∧ a = 0 ∧ b = 0 then -(2 * e 1) else 0 := by
  unfold slopes
  by_cases h : a = 0 ∧ b = 0
  · obtain ⟨rfl, rfl⟩ := h
    have : (fun z => cup z 0 0) = fun z : Event => -(1 + z 1 ^ 2) := by funext z; simp [cup]
    rw [this, sq_slope]; simp
  · have : (fun z => cup z a b) = fun _ => cup 0 a b := by
      funext z; revert h; fin_cases a <;> fin_cases b <;> simp [cup]
    rw [this]; simp only [D, fderiv_fun_const]
    split_ifs with k
    · exact absurd k.2 h
    · rfl

lemma cup_flow (c : Fin 4) : flow cup c = fun e => if c = 1 then -(2 * e 1) * (√(1 + e 1 ^ 2) * (1 + e 1 ^ 2)⁻¹) else 0 := by
  funext e
  have v : vol (cup e) = √(1 + e 1 ^ 2) := by rw [vol, cup_det, neg_neg]
  unfold flow Chr Gam
  rw [v]
  simp only [cup_inv, cup_slopes]
  fin_cases c <;> simp [Fin.sum_univ_four, Matrix.diagonal]
  ring

theorem not_f1 : ¬ F1 := fun h => by
  have hs : ∀ z, (cup z).IsSymm := fun z => Matrix.isSymm_diagonal _
  have hd : ∀ a b, ContDiffAt ℝ 2 (fun z => cup z a b) 0 := fun a b => by
    have p : ContDiff ℝ 2 fun z : Event => -(1 + z 1 ^ 2) := by fun_prop
    by_cases h : a = 0 ∧ b = 0
    · obtain ⟨rfl, rfl⟩ := h
      have : (fun z => cup z 0 0) = fun z : Event => -(1 + z 1 ^ 2) := by funext z; simp [cup]
      rw [this]; exact p.contDiffAt
    · have : (fun z => cup z a b) = fun _ => cup 0 a b := by
        funext z; revert h; fin_cases a <;> fin_cases b <;> simp [cup]
      rw [this]; exact contDiffAt_const
  have dn : (cup 0).det < 0 := by rw [cup_det]; simp
  have a := h cup 0 hs hd dn
  have b := u1 cup 0 hs hd dn
  rw [a] at b
  have z : ∑ c, D c (flow cup c) 0 = 0 := by linarith
  have d1 : D 1 (flow cup 1) 0 = -2 := by
    have e : flow cup 1 = fun e : Event => -(2 * e 1) * (√(1 + e 1 ^ 2) * (1 + e 1 ^ 2)⁻¹) := by rw [cup_flow]; simp
    have h1 : HasFDerivAt (fun z : Event => z 1) (ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 4 => ℝ) 1) 0 := (ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 4 => ℝ) 1).hasFDerivAt
    have h2 : DifferentiableAt ℝ (fun e : Event => √(1 + e 1 ^ 2) * (1 + e 1 ^ 2)⁻¹) 0 := by
      have q : DifferentiableAt ℝ (fun e : Event => 1 + e 1 ^ 2) 0 := by fun_prop
      exact (q.sqrt (by simp)).mul (q.inv (by simp))
    have := ((h1.const_mul 2).fun_neg).fun_mul h2.hasFDerivAt
    unfold D; rw [e, this.fderiv]; simp
  have d0 : ∀ c, c ≠ 1 → D c (flow cup c) 0 = 0 := fun c hc => by
    have : flow cup c = fun _ => 0 := by rw [cup_flow]; funext e; simp [hc]
    rw [this]; simp [D]
  rw [Fin.sum_univ_four, d0 0 (by decide), d1, d0 2 (by decide), d0 3 (by decide)] at z
  norm_num at z

/-! ### F2: space has to bend as well -/
/-- slopes of a function of the place -/
noncomputable def sl (p : Space → ℝ) (x : Space) : Fin 4 → ℝ := Fin.cons 0 fun i => gradient p x i

lemma still_diag (p q : Space → ℝ) (x : Space) : still (fun x => Matrix.diagonal ![p x, q x, q x, q x]) x = fun c => Matrix.diagonal ![sl p x c, sl q x c, sl q x c, sl q x c] := by
  funext c a b
  refine Fin.cases ?_ (fun i => ?_) c
  · change (0 : ℝ) = _; fin_cases a <;> fin_cases b <;> simp [sl]
  · rw [still_succ]; simp only [sl, Fin.cons_succ, ← grad_coord]
    fin_cases a <;> fin_cases b <;> simp

lemma lag_two {al be : Fin 4 → ℝ} (a0 : al 0 = 0) (b0 : be 0 = 0) :
    Lag eta (fun c => Matrix.diagonal ![al c, be c, be c, be c]) = -(al 1 * be 1 + al 2 * be 2 + al 3 * be 3) + (be 1 ^ 2 + be 2 ^ 2 + be 3 ^ 2) / 2 := by
  simp only [lag_eta, gam_eta, Fin.sum_univ_four, sg]
  simp [Matrix.diagonal, a0, b0]
  ring

lemma theta_two {al be : Fin 4 → ℝ} (a0 : al 0 = 0) (b0 : be 0 = 0) : Theta eta (fun c => Matrix.diagonal ![al c, be c, be c, be c]) = 0 := by
  have h : Calm fun c => Matrix.diagonal ![al c, be c, be c, be c] := by
    refine ⟨?_, fun c a b => (Matrix.isSymm_diagonal ![al c, be c, be c, be c]).apply b a⟩
    ext a b; fin_cases a <;> fin_cases b <;> simp [a0, b0]
  rw [theta_eta h]; simp

lemma lag_diag (p q : Space → ℝ) (x : Space) : Lag eta (still (fun x => Matrix.diagonal ![p x, q x, q x, q x]) x) = -⟪gradient p x, gradient q x⟫ + ‖gradient q x‖ ^ 2 / 2 := by
  rw [still_diag, lag_two rfl rfl, inner3, norm3]; rfl
lemma theta_diag (p q : Space → ℝ) (x : Space) : Theta eta (still (fun x => Matrix.diagonal ![p x, q x, q x, q x]) x) = 0 := by
  rw [still_diag, theta_two rfl rfl]

/-- a bump -/
noncomputable def bump : ContDiffBump (0 : Space) := ⟨1, 2, one_pos, one_lt_two⟩
lemma bump_test : Par.Test (bump : Space → ℝ) := ⟨bump.contDiff, bump.hasCompactSupport⟩
lemma bump_pos : 0 < ∫ x, bump x := bump.integral_pos

theorem not_f2 : ¬ F2 := fun h => by
  have h1 : ex.D0 < 1 := by norm_num [ex]
  obtain ⟨rb, rc, phi, y, P, hc, hs, -, -, all⟩ := t6 ex 1 h1 ex_edge.le (by norm_num [ex])
  have st := h ex 0 0 rb rc phi y P hc hs
  let f : Space → ℝ := bump
  have hf : Par.Test f := bump_test
  obtain ⟨K, hK⟩ := hc.phi
  have G1 : ex.G = 1 := rfl
  have i1 : Integrable fun x => ⟪gradient phi x, gradient f x⟫ := int_inner (grad_meas phi) (grad_bound hK) hf.grad_int
  let H : Space → Tab := fun x => Matrix.diagonal ![0, f x, f x, f x]
  have hH : ∀ a b, Par.Test fun x => H x a b := fun a b => by
    have z : Par.Test fun _ : Space => (0 : ℝ) := ⟨contDiff_const, HasCompactSupport.zero⟩
    fin_cases a <;> fin_cases b <;> simp [H] <;> first | exact hf | exact z
  have key : ∀ t : ℝ, slowChange ex ⟨0, 0, 0, 0⟩ rb rc ⟨fun x => Matrix.diagonal ![-2 * phi x, 0, 0, 0], y, P, id⟩ ⟨fun x => Matrix.diagonal ![-2 * phi x, 0, 0, 0] + t • H x, y, P, id⟩ =
      ∫ x, (t * ((8 * Real.pi)⁻¹ * ⟪gradient phi x, gradient f x⟫) - (32 * Real.pi)⁻¹ * ‖gradient f x‖ ^ 2 * (-t ^ 2)) := fun t => by
    refine integral_congr_ae (ae_of_all _ fun x => ?_)
    have e1 : (fun x => Matrix.diagonal ![-2 * phi x, 0, 0, 0] + t • H x) = fun x => Matrix.diagonal ![-2 * phi x, t * f x, t * f x, t * f x] := by
      funext z; ext a b; fin_cases a <;> fin_cases b <;> simp [H]
    have e2 := lag_diag (fun x => -2 * phi x) (fun x => t * f x) x
    have e3 := lag_diag (fun x => -2 * phi x) (fun _ => 0) x
    have e4 := theta_diag (fun x => -2 * phi x) (fun x => t * f x) x
    have e5 := theta_diag (fun x => -2 * phi x) (fun _ => 0) x
    have g0 : gradient (fun _ : Space => (0 : ℝ)) x = 0 := by simp [gradient]
    rw [grad_far, grad_far, real_inner_smul_left, real_inner_smul_right, norm_smul, mul_pow, Real.norm_eq_abs, sq_abs] at e2
    rw [g0, inner_zero_right, norm_zero] at e3
    have p1 : pot (Matrix.diagonal ![-2 * phi x, 0, 0, 0] + t • H x) = pot (Matrix.diagonal ![-2 * phi x, 0, 0, 0]) := by simp [pot, H]
    simp only [slow, e1, e2, e3, e4, e5, p1, id, G1]
    have := Real.pi_pos
    field_simp; ring
  have ia : Integrable fun x => (8 * Real.pi)⁻¹ * ⟪gradient phi x, gradient f x⟫ := i1.const_mul _
  have iq : Integrable fun x => (32 * Real.pi)⁻¹ * ‖gradient f x‖ ^ 2 := Par.sq_int hf.grad_cont hf.grad_supp _
  have pi0 := Real.pi_pos
  have a := lin_start ia iq (R := fun t x => (32 * Real.pi)⁻¹ * ‖gradient f x‖ ^ 2 * (-t ^ 2)) (fun t => iq.mul_const _)
    (fun t x => by rw [abs_mul, abs_neg, abs_of_nonneg (sq_nonneg t), abs_of_nonneg (by positivity)]) key
  have b := st.vary_metric H (fun x => Matrix.isSymm_diagonal _) hH
  have z := a.unique b
  rw [integral_const_mul] at z
  have z1 : ∫ x, ⟪gradient phi x, gradient f x⟫ = 0 := (mul_eq_zero.1 z).resolve_left (by positivity)
  rw [((Par.t2 ex rb rc phi y P hc).1 hs).gravity f hf] at z1
  have z2 : ∫ x, (rb x + rc x) * f x = 0 := (mul_eq_zero.1 z1).resolve_left (by rw [G1]; exact neg_ne_zero.2 (by positivity))
  have i2 : Integrable fun x => (rb x + rc x) * f x := int_mul (hc.rb.add hc.rc) hf
  have nn : 0 ≤ᵐ[volume] fun x => (rb x + rc x) * f x := by
    filter_upwards [Round.off_zero] with x hx
    exact mul_nonneg (by linarith [(all x hx).1, (all x hx).2.1]) bump.nonneg
  have z3 := (integral_eq_zero_iff_of_nonneg_ae nn i2).1 z2
  have z4 : f =ᵐ[volume] fun _ => 0 := by
    filter_upwards [z3, Round.off_zero] with x hx hx0
    exact (mul_eq_zero.1 hx).resolve_left (by linarith [(all x hx0).1, (all x hx0).2.1] : (0 : ℝ) < rb x + rc x).ne'
  have := bump_pos
  rw [integral_congr_ae z4] at this
  simp at this

/-! ### F3 to F5 -/
theorem not_f3 : ¬ F3 := fun h => by
  have hs : eta.IsSymm := Matrix.isSymm_diagonal _
  obtain ⟨p, e, he, s⟩ := h eta 1 (Pi.single 1 1) hs eta_ne one_pos
  have := ((u3 eta 1 (Pi.single 1 1) hs eta_ne one_pos).1 p e he s).1
  rw [pair_eq] at this
  simp [eta] at this
  linarith

theorem not_f4 : ¬ F4 := fun h => by
  let l : Space →L[ℝ] ℝ := EuclideanSpace.proj 0
  have hl : ContDiff ℝ 1 fun x : Space => l x := l.contDiff
  have g0 : ∀ x : Space, gradient (fun _ : Space => (0 : ℝ)) x = 0 := fun x => by simp [gradient]
  have z := h (-1) 1 (fun _ => 0) (fun x => l x) (fun _ => 0) (by norm_num) contDiff_const hl contDiff_const
    ((u8b 0 (-1) 1 (fun _ => 0) (fun x => l x) (fun _ => 0) (by norm_num) contDiff_const hl contDiff_const).2 fun T _ => by simp [g0]) 0 (by norm_num)
  have e := grad_coord (fun x : Space => l x) 0 0
  have f : fderiv ℝ (fun x : Space => l x) 0 = l := l.fderiv
  rw [f] at e
  have q : gradient (fun x : Space => l x) 0 = 0 := by simpa [g0] using z
  rw [q] at e; simp [l] at e

theorem not_f5 : ¬ F5 := fun h => by
  have hc : Par.Class (fun _ => 0) (fun _ => 0) (fun x : Space => pot ((fun _ => 0 : Space → Tab) x)) (fun _ => 0) (fun _ => 0) :=
    ⟨locallyIntegrable_const 0, locallyIntegrable_const 0, ⟨0, LipschitzWith.const _⟩, ⟨0, LipschitzWith.const _⟩, measurable_const, ⟨0, fun _ => by simp⟩⟩
  have hs : ∀ x : Space, ((fun _ => 0 : Space → Tab) x).IsSymm := fun x => Matrix.isSymm_zero
  have hl : ∀ a b, ∃ K, LipschitzWith K fun x : Space => (fun _ => 0 : Space → Tab) x a b := fun a b => ⟨0, LipschitzWith.const _⟩
  have a := h ex 0 0 1 0 _ _ _ _ _ hs hl hc _ bump_test
  have b := (u5 ex 0 0 _ _ _ _ _ hs hl hc).1 1 0 _ bump_test
  rw [a] at b
  have G1 : ex.G = 1 := rfl
  have pi0 := Real.pi_pos
  have g0 : ∀ x : Space, gradient (fun _ : Space => (0 : ℝ)) x = 0 := fun x => by simp [gradient]
  have p0 : pot (0 : Tab) = 0 := by simp [pot]
  have i1 : Integrable fun x : Space => (8 * Real.pi)⁻¹ * ‖gradient (bump : Space → ℝ) x‖ ^ 2 := Par.sq_int bump_test.grad_cont bump_test.grad_supp _
  have i2 : Integrable fun x : Space => (4 * Real.pi)⁻¹ * bump x := (bump_test.1.continuous.integrable_of_hasCompactSupport bump_test.2).const_mul _
  have e1 : ∀ r : ℝ, ex.change (fun _ => 0 - r / (4 * Real.pi * ex.G)) (fun _ => 0) (fun _ => pot (0 : Tab)) (fun _ => 0) (fun _ => 0) (fun x => pot (0 : Tab) + bump x) (fun _ => 0) (fun _ => 0) id =
      r * (∫ x, (4 * Real.pi)⁻¹ * bump x) - ∫ x, (8 * Real.pi)⁻¹ * ‖gradient (bump : Space → ℝ) x‖ ^ 2 := fun r => by
    rw [← integral_const_mul, ← integral_sub (i2.const_mul r) i1]
    refine integral_congr_ae (ae_of_all _ fun x => ?_)
    simp only [Par.density, p0, g0, zero_add, G1, norm_zero, inner_zero_left]
    field_simp; ring
  have b1 := e1 1
  have b0 := e1 0
  simp only [zero_div, sub_zero, zero_mul, zero_sub] at b0
  have b' : ex.change (fun _ => 0) (fun _ => 0) (fun _ => pot (0 : Tab)) (fun _ => 0) (fun _ => 0) (fun x => pot (0 : Tab) + bump x) (fun _ => 0) (fun _ => 0) id =
    ex.change (fun _ => 0 - 1 / (4 * Real.pi * ex.G)) (fun _ => 0) (fun _ => pot (0 : Tab)) (fun _ => 0) (fun _ => 0) (fun x => pot (0 : Tab) + bump x) (fun _ => 0) (fun _ => 0) id := b
  rw [b1, b0] at b'
  have : (4 * Real.pi)⁻¹ * ∫ x, bump x = 0 := by rw [← integral_const_mul]; linarith
  have q := bump_pos
  have : 0 < (4 * Real.pi)⁻¹ * ∫ x, bump x := by positivity
  linarith

end LCC2
