import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Analysis.SpecialFunctions.Sqrt
import Mathlib.Tactic
/-!
# XKP1: the share-kappa tie H, X = (4/3)/kappa^2 = (c H/a0)^2/(2 pi)

Lane `closure_2026_12_10/XKP1_share_kappa_tie` (criteria b51ce37cc8). Certifies the algebra only:
H's equivalence when a0 and H use the same density, the footing map (canonical a0 read against rho_crit),
the M5 sphere path (LEAN2's kappa path) and why it restates kappa, the M0 flat-direction no-go
(a scale-invariant property of (kappa, X) cannot single out X), the rational fold at kappa = 1/2, and the
a0^-2 sensitivity of the galaxy test. No cosmological number is proved here.
kappa = 1/2 and 5.41 FITTED. Adopts nothing; changes no gate word.
-/

namespace XKP1

open Real

/-- H's equivalence: with a0 = kappa c sqrt(G rho) and H^2 = 8 pi G rho / 3 (the SAME rho),
(c H / a0)^2 / (2 pi) = (4/3) / kappa^2. -/
theorem share_from_kappa (κ c G ρ H a0 : ℝ) (hκ : 0 < κ) (hc : 0 < c) (hG : 0 < G) (hρ : 0 < ρ)
    (ha : a0 = κ * c * Real.sqrt (G * ρ)) (hH : H ^ 2 = 8 * π * G * ρ / 3) :
    (c * H / a0) ^ 2 / (2 * π) = (4 / 3) / κ ^ 2 := by
  have hGρ : 0 < G * ρ := mul_pos hG hρ
  have hs : Real.sqrt (G * ρ) ^ 2 = G * ρ := Real.sq_sqrt hGρ.le
  have hs0 : Real.sqrt (G * ρ) ≠ 0 := (Real.sqrt_pos.mpr hGρ).ne'
  have hpi : π ≠ 0 := Real.pi_ne_zero
  subst ha
  rw [div_pow, mul_pow, hH, mul_pow, mul_pow, hs]
  field_simp
  ring

/-- At the fitted kappa = 1/2 the tie reads X = 16/3. -/
theorem tie_at_half : (4 / 3 : ℝ) / (1 / 2) ^ 2 = 16 / 3 := by norm_num

/-- The rational fold: at kappa = 1/2 the monomial (4/3) kappa^-2 is the rational 16/3 = (8/3) / kappa. -/
theorem rational_fold : (4 / 3 : ℚ) / (1 / 2) ^ 2 = 16 / 3 ∧ (8 / 3 : ℚ) / (1 / 2) = 16 / 3 := by
  constructor <;> norm_num

/-- MUTATE value: at kappa = 1/3 the tie gives X = 12. -/
theorem tie_at_third : (4 / 3 : ℝ) / (1 / 3) ^ 2 = 12 := by norm_num

/-- Footing map: a0 = kappa c sqrt(G Omega rho_c) is a0 = (kappa sqrt Omega) c sqrt(G rho_c). -/
theorem footing_map (κ c G Ω ρc : ℝ) (hΩ : 0 ≤ Ω) :
    κ * c * Real.sqrt (G * (Ω * ρc)) = (κ * Real.sqrt Ω) * c * Real.sqrt (G * ρc) := by
  have : G * (Ω * ρc) = Ω * (G * ρc) := by ring
  rw [this, Real.sqrt_mul hΩ]
  ring

/-- The tie read against rho_crit on the canonical footing: (4/3)/(kappa sqrt Omega)^2 = ((4/3)/kappa^2)/Omega. -/
theorem crit_reading (κ Ω : ℝ) (hκ : κ ≠ 0) (hΩ : 0 < Ω) :
    (4 / 3) / (κ * Real.sqrt Ω) ^ 2 = ((4 / 3) / κ ^ 2) / Ω := by
  rw [mul_pow, Real.sq_sqrt hΩ.le]
  field_simp

/-- The canonical H-crit value is not 16/3 unless Omega_L = 1: the reading picks the footing. -/
theorem crit_ne_own (Ω : ℝ) (hΩ : 0 < Ω) (h1 : Ω ≠ 1) : (16 / 3 : ℝ) / Ω ≠ 16 / 3 := by
  intro h
  apply h1
  field_simp at h
  linarith

/-- M5 (LEAN2's sphere path): with g = (4 pi/3) G rho R, R = c/H and H^2 = 8 pi G rho/3, g = c H / 2. -/
theorem sphere_gravity (G ρ c H : ℝ) (hH : 0 < H) (hH2 : H ^ 2 = 8 * π * G * ρ / 3) :
    (4 * π / 3) * G * ρ * (c / H) = c * H / 2 := by
  have hH0 : H ≠ 0 := hH.ne'
  have h8 : 8 * π * G * ρ = 3 * H ^ 2 := by linarith
  have e : (4 * π / 3) * G * ρ * (c / H) = c * (8 * π * G * ρ) / (6 * H) := by field_simp; ring
  rw [e, h8]
  field_simp
  ring

/-- M5 restates kappa: (4/3) (c H / g)^2 with g = c H / 2 is 16/3 for every c, H, with no charge input. -/
theorem m5_restates (c H : ℝ) (hc : c ≠ 0) (hH : H ≠ 0) : (4 / 3) * (c * H / (c * H / 2)) ^ 2 = 16 / 3 := by
  have : c * H ≠ 0 := mul_ne_zero hc hH
  field_simp
  ring

/-- M0, the flat direction: if a property of (kappa, X) is invariant under X -> s X for every s > 0, and holds at
one X0 > 0, it holds at every X > 0. -/
theorem flat_direction (P : ℝ → ℝ → Prop) (hinv : ∀ κ X s, 0 < s → P κ X → P κ (s * X))
    (κ X0 X : ℝ) (h0 : 0 < X0) (hX : 0 < X) (hP : P κ X0) : P κ X := by
  have hs : 0 < X / X0 := div_pos hX h0
  have := hinv κ X0 (X / X0) hs hP
  rwa [div_mul_cancel₀ X h0.ne'] at this

/-- M0, the no-go: such a property cannot single out one X per kappa (no relation X = f kappa follows from it). -/
theorem no_selection (P : ℝ → ℝ → Prop) (hinv : ∀ κ X s, 0 < s → P κ X → P κ (s * X))
    (f : ℝ → ℝ) (κ : ℝ) (hf : 0 < f κ) (hP : P κ (f κ)) : ¬ (∀ X, 0 < X → P κ X → X = f κ) := by
  intro h
  have h2 : P κ (2 * f κ) := hinv κ (f κ) 2 (by norm_num) hP
  have := h (2 * f κ) (by linarith) h2
  linarith

/-- Step 2's inversion: for a0 > 0, X = (c H / a0)^2/(2 pi) iff a0 = c H / sqrt(2 pi X) (c H > 0, X > 0). -/
theorem a0_of_X (c H a0 X : ℝ) (hcH : 0 < c * H) (ha : 0 < a0) (hX : 0 < X) :
    X = (c * H / a0) ^ 2 / (2 * π) ↔ a0 = c * H / Real.sqrt (2 * π * X) := by
  have hp : 0 < 2 * π * X := by positivity
  have hsq : Real.sqrt (2 * π * X) ^ 2 = 2 * π * X := Real.sq_sqrt hp.le
  have hs : 0 < Real.sqrt (2 * π * X) := Real.sqrt_pos.mpr hp
  constructor
  · intro h
    have e : (c * H / a0) ^ 2 = 2 * π * X := by
      rw [h]; field_simp
    have e2 : c * H / a0 = Real.sqrt (2 * π * X) := by
      rw [← e, Real.sqrt_sq (le_of_lt (div_pos hcH ha))]
    field_simp at e2 ⊢
    linarith
  · intro h
    have e : c * H / a0 = Real.sqrt (2 * π * X) := by
      rw [h]; field_simp; exact div_self hcH.ne'
    rw [e, hsq]
    field_simp

/-- The galaxy test's sensitivity: X_pred(lambda a0) = X_pred(a0) / lambda^2. -/
theorem sensitivity (c H a0 l : ℝ) (ha : a0 ≠ 0) (hl : l ≠ 0) :
    (c * H / (l * a0)) ^ 2 / (2 * π) = ((c * H / a0) ^ 2 / (2 * π)) / l ^ 2 := by
  have hpi : π ≠ 0 := Real.pi_ne_zero
  field_simp

end XKP1

#print axioms XKP1.share_from_kappa
#print axioms XKP1.tie_at_half
#print axioms XKP1.rational_fold
#print axioms XKP1.tie_at_third
#print axioms XKP1.footing_map
#print axioms XKP1.crit_reading
#print axioms XKP1.crit_ne_own
#print axioms XKP1.sphere_gravity
#print axioms XKP1.m5_restates
#print axioms XKP1.flat_direction
#print axioms XKP1.no_selection
#print axioms XKP1.a0_of_X
#print axioms XKP1.sensitivity
