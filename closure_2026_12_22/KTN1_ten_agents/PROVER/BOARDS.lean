import Mathlib
/-! # KTN1 PROVER, BOARDS: statements handed in by EDGE, CHARGE, ONEMU and HALO
Lean certifies that each conclusion follows from its premises as written, not that a premise is true. No statement here gives a kappa; `edge_any_kappa` says that all are allowed. No `sorry`, no `axiom`. -/
open Real
noncomputable section
namespace KTN1B

/-! ## EDGE -/
/-- weight of a cell under a pull x = g/a0 -/
def Z (x : ℝ) : ℝ := exp x / (1 + x)

/-- slope of the cell weight, over x -/
theorem cell_slope {x : ℝ} (hx : 0 < x) : deriv Z x / x = exp x / (1 + x) ^ 2 := by
  have h1 : 1 + x ≠ 0 := by linarith
  have h := (hasDerivAt_exp x).div ((hasDerivAt_id x).const_add 1) h1
  have h' : HasDerivAt Z ((exp x * (1 + x) - exp x * 1) / (1 + x) ^ 2) x := h
  rw [h'.deriv]; field_simp; ring

/-- **Free cells lose form B at every pull** -/
theorem free_cells_lose_shape {x : ℝ} (hx : 0 < x) : 1 - deriv Z x / x < x / (1 + x) := by
  have h1 : 0 < 1 + x := by linarith
  have h2 : 1 + x < exp x := by have := add_one_lt_exp hx.ne'; linarith
  rw [cell_slope hx]
  have h3 : 1 / (1 + x) < exp x / (1 + x) ^ 2 := by
    rw [div_lt_div_iff₀ h1 (by positivity)]; nlinarith
  have h4 : x / (1 + x) = 1 - 1 / (1 + x) := by field_simp; ring
  linarith

/-- the medium turns unstable under a pull x only where the coefficient is gone -/
theorem clumps_too_late {x L : ℝ} (hx : 0 < x) (h : L = 1 + x) : 1 - L / (1 + x) = 0 := by
  rw [h, div_self (by linarith), sub_self]

/-- **The edge says nothing about kappa:** for every kappa there is a holding pull h with the medium exactly on the edge -/
theorem edge_any_kappa {G c ρ κ : ℝ} (hG : 0 < G) (hc : 0 < c) (hρ : 0 < ρ) (hk : 0 < κ) :
    ∃ h P : ℝ, 0 < h ∧ 4 * π * G * P = h ^ 2 ∧ h / (c * √(G * ρ)) = κ := by
  have hp := pi_pos
  have hs : 0 < c * √(G * ρ) := by positivity
  exact ⟨κ * (c * √(G * ρ)), (κ * (c * √(G * ρ))) ^ 2 / (4 * π * G), by positivity, by field_simp, by field_simp⟩

/-! ## CHARGE -/
/-- the pairs' free energy as a function of the pull is the other face of form B's W -/
theorem pairs_are_W {K a x : ℝ} (hK : K ≠ 0) (ha : a ≠ 0) (hx : 0 ≤ x) :
    -(a ^ 2 / K) * (a * x / (1 + x) / a + log (1 - a * x / (1 + x) / a)) = -(a ^ 2 / K) * (x - log (1 + x)) + a ^ 2 / K * (x ^ 2 / (1 + x)) := by
  have h1 : 1 + x ≠ 0 := by linarith
  have e1 : a * x / (1 + x) / a = x / (1 + x) := by field_simp
  have e2 : 1 - x / (1 + x) = (1 + x)⁻¹ := by field_simp; ring
  have e3 : x / (1 + x) = x - x ^ 2 / (1 + x) := by field_simp; ring
  rw [e1, e2, log_inv, e3]; ring

/-- response of heights with weight e^(-h/l)/l to a wave k: the size squared of the mean of e^(ikh) is 1/(1 + k^2 l^2) -/
theorem height_response {l k : ℝ} (hl : 0 < l) :
    Complex.normSq (((1 / l : ℝ) : ℂ) * ∫ h in Set.Ioi (0:ℝ), Complex.exp ((⟨-(1 / l), k⟩ : ℂ) * h)) = 1 / (1 + k ^ 2 * l ^ 2) := by
  have hr : (⟨-(1 / l), k⟩ : ℂ).re < 0 := by
    show -(1 / l) < 0
    have : 0 < 1 / l := by positivity
    linarith
  rw [integral_exp_mul_complex_Ioi hr]
  simp only [Complex.ofReal_zero, mul_zero, Complex.exp_zero, Complex.normSq_mul, Complex.normSq_div, Complex.normSq_neg, Complex.normSq_one,
    Complex.normSq_ofReal]
  rw [Complex.normSq_mk]; field_simp

/-- **Crowding gives an upper limit, not a value** -/
theorem crowding_bound {κ ε e h : ℝ} (hh : 0 ≤ h) (hk : κ ^ 2 = 4 * π * ε * h) (he : ε ≤ e) : κ ≤ √(4 * π * e * h) := by
  have hp := pi_pos
  refine le_sqrt_of_sq_le ?_
  rw [hk]; gcongr

/-! ## ONEMU -/
/-- **The clock lets go outward:** at the join, with charge n at rest just inside and none outside -/
theorem join_slope {a K μ r x n L X p Xi Xo Fi Fo : ℝ} (hx : 0 < x) (hrest : Xi = Fi)
    (h1 : Xi / (1 + x) ^ 2 = μ ^ 2 * X + K * n - 2 * p / r) (h2 : Fi = K * n - L - 2 * a * x / r)
    (h3 : Xo / (1 + x) ^ 2 = μ ^ 2 * X - 2 * p / r) (h4 : Fo = -L - 2 * a * x / r) : Xo - Fo = -(K * n) * (x ^ 2 + 2 * x) := by
  have hq : (1 + x) ^ 2 ≠ 0 := by positivity
  rw [div_eq_iff hq] at h1 h3
  rw [h3, h4]; linear_combination hrest + h2 - h1

/-- slow motion at one Lambda: the two groups of the round equations do not change. The first needs mu squared -/
theorem join_scaling {t a μ X r L : ℝ} (ht : t ≠ 0) :
    (μ / t) ^ 2 * (t ^ 2 * X) * (t * r) / (t * a) = μ ^ 2 * X * r / a ∧ L * (t * r) / (t * a) = L * r / a := by
  constructor <;> field_simp

/-! ## HALO -/
/-- **A pressure that reads the ordinary pull D pushes back on what makes D.** V = a0 D/(4 pi G rho) is the halo's speed squared -/
theorem push_back {C C' : ℝ → ℝ} {a G ρ D cs2 dρ dD : ℝ} (ha : 0 < a) (hG : 0 < G) (hρ : 0 < ρ) (hD : 0 < D)
    (hC : ∀ v, HasDerivAt C (C' v) v)
    (h1 : HasDerivAt (fun s => C (a * D / (4 * π * G * s)) + a * D / (4 * π * G * s) * log (D / a) / 2) dρ ρ)
    (h2 : HasDerivAt (fun E => C (a * E / (4 * π * G * ρ)) + a * E / (4 * π * G * ρ) * log (E / a) / 2) dD D)
    (hs : cs2 = ρ * dρ) : 4 * π * G * ρ * dD = a * (1 / 2 - cs2 / (a * D / (4 * π * G * ρ))) := by
  have hp := pi_pos
  set V := a * D / (4 * π * G * ρ) with hV
  have v1 : HasDerivAt (fun s => a * D / (4 * π * G * s)) (-(V / ρ)) ρ := by
    have h := ((hasDerivAt_inv hρ.ne').const_mul (a * D / (4 * π * G)))
    have e : (fun s => a * D / (4 * π * G * s)) = fun s => a * D / (4 * π * G) * s⁻¹ := by
      funext s; rw [← div_div, div_eq_mul_inv]
    rw [e]; refine h.congr_deriv ?_; rw [hV]; field_simp
  have v2 : HasDerivAt (fun E => a * E / (4 * π * G * ρ)) (V / D) D := by
    refine (((hasDerivAt_id D).const_mul a).div_const (4 * π * G * ρ)).congr_deriv ?_
    rw [hV]; field_simp
  have l2 : HasDerivAt (fun E => log (E / a)) (1 / D) D := by
    refine (((hasDerivAt_id D).div_const a).log (by simp only [id]; positivity)).congr_deriv ?_
    simp only [id]; field_simp
  have d1 : HasDerivAt (fun s => C (a * D / (4 * π * G * s)) + a * D / (4 * π * G * s) * log (D / a) / 2)
      (C' V * (-(V / ρ)) + -(V / ρ) * log (D / a) / 2) ρ :=
    ((hC V).comp ρ v1).add ((v1.mul_const (log (D / a))).div_const 2)
  have d2 : HasDerivAt (fun E => C (a * E / (4 * π * G * ρ)) + a * E / (4 * π * G * ρ) * log (E / a) / 2)
      (C' V * (V / D) + (V / D * log (D / a) + V * (1 / D)) / 2) D :=
    ((hC V).comp D v2).add ((v2.mul l2).div_const 2)
  have hVpos : 0 < V := by rw [hV]; positivity
  have key : 4 * π * G * ρ * V = a * D := by rw [hV]; field_simp
  rw [hs, h1.unique d1, h2.unique d2]
  have e1 : 4 * π * G * ρ * (C' V * (V / D) + (V / D * log (D / a) + V * (1 / D)) / 2) = 4 * π * G * ρ * V / D * (C' V + log (D / a) / 2 + 1 / 2) := by
    field_simp; try ring
  rw [e1, key]; field_simp; ring

/-! ## Altered copies, proved false -/
/-- altered: "free cells give form B's shape" -/
theorem altered_cells : ¬ ∃ x : ℝ, 0 < x ∧ 1 - deriv Z x / x = x / (1 + x) := by
  rintro ⟨x, hx, h⟩; exact (free_cells_lose_shape hx).ne h

/-- altered ONEMU O2 as first handed in, with mu to the first power: not unchanged -/
theorem altered_scaling : ¬ ∀ t a μ X r : ℝ, t ≠ 0 → (μ / t) * (t ^ 2 * X) * (t * r) / (t * a) = μ * X * r / a := by
  intro h; have := h 2 1 1 1 1 (by norm_num); norm_num at this

/-- altered ONEMU O1: with the other sign it fails wherever there is charge -/
theorem altered_join {K n x Y : ℝ} (hK : 0 < K) (hn : 0 < n) (hx : 0 < x) (h : Y = -(K * n) * (x ^ 2 + 2 * x)) : Y ≠ K * n * (x ^ 2 + 2 * x) := by
  have : 0 < K * n * (x ^ 2 + 2 * x) := by positivity
  intro h'; linarith

end KTN1B
#print axioms KTN1B.cell_slope
#print axioms KTN1B.free_cells_lose_shape
#print axioms KTN1B.clumps_too_late
#print axioms KTN1B.edge_any_kappa
#print axioms KTN1B.pairs_are_W
#print axioms KTN1B.height_response
#print axioms KTN1B.crowding_bound
#print axioms KTN1B.join_slope
#print axioms KTN1B.join_scaling
#print axioms KTN1B.push_back
#print axioms KTN1B.altered_cells
#print axioms KTN1B.altered_scaling
#print axioms KTN1B.altered_join
