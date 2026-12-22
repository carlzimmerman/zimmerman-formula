import Mathlib

/-!
# CLF1: a clock that falls passes on no outside pull; the one-number family of static equations with the same law

Lean certifies that the conclusions follow from the premises. It does not certify that nature uses form B.
`φ` Newtonian potential, `σ` the clock's flow potential (the flow is `-∇σ`), `Ξ = φ - ∂ₜσ + ‖∇σ‖²/2`, whose gradient is the clock's own acceleration. In part 2, `a₀ = 1`.

1. `xi_frame`: go to a frame `x = y + b(t)` that moves in any way. `Ξ` at the same event changes by a function of time only, so its gradient is untouched (`xi_frame_same` with the free function of time chosen, `grad_untouched`).
   `falls_iff`: the clock falls like a star exactly where `∇Ξ = 0`. `share`: a clock that resists a share `s` of a pull `g` leaves `∇Ξ = -s g`. `tide_ratio`, `uneven`: what is left when it falls dies as `1/d²`.
2. `same_law`: every member of the family has the law `g²/(1+g) = g_N` for round bodies. `stiff_radial`, `stiff_across`: for `lam ≤ 1` the polarisation energy is convex. `empty_unstable`: for `lam > 1` empty space is not the lowest state.
   `enters`, `enters_le`: what an outside pull puts into the field. `kinetic_ge`: the clock's kinetic coefficient `1 - μ_eff` is never below form B's.
-/

open Real

namespace CLF1

section frame
variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
local notation "⟪" x ", " y "⟫" => @inner ℝ E _ x y

/-- The clock's flow potential seen from the moving frame. -/
noncomputable def sigmaNew (σ : ℝ × E → ℝ) (b b' : ℝ → E) (h : ℝ → ℝ) (t : ℝ) (y : E) : ℝ := σ (t, y + b t) + ⟪b' t, y⟫ + h t

theorem sigma_time (σ : ℝ × E → ℝ) (b b' : ℝ → E) (h : ℝ → ℝ) (t σt h1 : ℝ) (y s v a : E)
    (hσ : HasFDerivAt σ (σt • ContinuousLinearMap.fst ℝ ℝ E + (innerSL ℝ s).comp (ContinuousLinearMap.snd ℝ ℝ E)) (t, y + b t))
    (hb : HasDerivAt b v t) (hb' : HasDerivAt b' a t) (hh : HasDerivAt h h1 t) :
    HasDerivAt (fun τ => sigmaNew σ b b' h τ y) (σt + ⟪s, v⟫ + ⟪a, y⟫ + h1) t := by
  have h1' : HasDerivAt (fun τ : ℝ => (τ, y + b τ)) ((1 : ℝ), v) t := (hasDerivAt_id t).prodMk (hb.const_add y)
  have h2 := HasFDerivAt.comp_hasDerivAt t hσ h1'
  have h3 : HasDerivAt (fun τ => ⟪b' τ, y⟫) ⟪a, y⟫ t := by simpa using hb'.inner ℝ (hasDerivAt_const t y)
  have h4 := (h2.add h3).add hh
  refine h4.congr_deriv ?_
  simp

theorem sigma_space (σ : ℝ × E → ℝ) (b b' : ℝ → E) (h : ℝ → ℝ) (t σt : ℝ) (y s : E)
    (hσ : HasFDerivAt σ (σt • ContinuousLinearMap.fst ℝ ℝ E + (innerSL ℝ s).comp (ContinuousLinearMap.snd ℝ ℝ E)) (t, y + b t)) :
    HasFDerivAt (fun z => sigmaNew σ b b' h t z) (innerSL ℝ (s + b' t)) y := by
  have h1 : HasFDerivAt (fun z : E => (t, z + b t)) (ContinuousLinearMap.inr ℝ ℝ E) y := by
    have := (hasFDerivAt_const t y).prodMk ((hasFDerivAt_id (𝕜 := ℝ) y).add_const (b t))
    refine this.congr_fderiv ?_
    ext z <;> simp
  have h2 := hσ.comp y h1
  have h3 : HasFDerivAt (fun z => ⟪b' t, z⟫) (innerSL ℝ (b' t)) y := (innerSL ℝ (b' t)).hasFDerivAt
  have h4 := (h2.add h3).add_const (h t)
  refine h4.congr_fderiv ?_
  ext z
  simp

/-- `Ξ` in the moving frame is `Ξ` at the same event, plus a function of time only. -/
theorem xi_frame (φ σt h1 f : ℝ) (y s v a : E) :
    (φ + ⟪a, y⟫ + f) - (σt + ⟪s, v⟫ + ⟪a, y⟫ + h1) + ‖s + v‖ ^ 2 / 2 = (φ - σt + ‖s‖ ^ 2 / 2) + (f - h1 + ‖v‖ ^ 2 / 2) := by
  rw [@norm_add_sq_real]; ring

theorem xi_frame_same (φ σt f : ℝ) (y s v a : E) :
    (φ + ⟪a, y⟫ + f) - (σt + ⟪s, v⟫ + ⟪a, y⟫ + (f + ‖v‖ ^ 2 / 2)) + ‖s + v‖ ^ 2 / 2 = φ - σt + ‖s‖ ^ 2 / 2 := by
  rw [@norm_add_sq_real]; ring

/-- A function of time does not show in the gradient, wherever the frame has moved. -/
theorem grad_untouched (Xi : E → ℝ) (L : E →L[ℝ] ℝ) (c : ℝ) (y b : E) (hX : HasFDerivAt Xi L (y + b)) :
    HasFDerivAt (fun z => Xi (z + b) + c) L y := by
  have h1 : HasFDerivAt (fun z : E => z + b) (ContinuousLinearMap.id ℝ E) y := (hasFDerivAt_id (𝕜 := ℝ) y).add_const b
  have h2 := (hX.comp y h1).add_const c
  simpa using h2

/-- The clock obeys `acc = -∇φ + ∇Ξ`; it falls like a star exactly where `∇Ξ = 0`. -/
theorem falls_iff (acc gφ gX : E) (h : acc = -gφ + gX) : acc = -gφ ↔ gX = 0 := by
  subst h; constructor
  · intro h; simpa using h
  · intro h; simp [h]

/-- Clock accelerating at `(1 - s) g` in a pull `g = -∇φ`. -/
theorem share (acc gφ gX g : E) (s : ℝ) (h : acc = -gφ + gX) (hg : gφ = -g) (ha : acc = (1 - s) • g) : gX = -(s • g) := by
  have : gX = acc + gφ := by rw [h]; abel
  rw [this, ha, hg, sub_smul, one_smul]; abel
end frame

theorem tide_ratio (V R d : ℝ) (hV : V ≠ 0) (hR : R ≠ 0) (hd : d ≠ 0) : (V ^ 2 / d ^ 2 * R) / (V ^ 2 / R) = (R / d) ^ 2 := by
  field_simp

/-- The pull `V²/d` of a flat-curve neighbour over a disc of radius `r` facing it is even within `(r/d)²`. -/
theorem uneven (V r d : ℝ) (hd : 0 < d) : 0 ≤ V ^ 2 / d - V ^ 2 * d / (d ^ 2 + r ^ 2) ∧ V ^ 2 / d - V ^ 2 * d / (d ^ 2 + r ^ 2) ≤ V ^ 2 / d * (r / d) ^ 2 := by
  have h1 : 0 < d ^ 2 + r ^ 2 := by positivity
  have h2 : V ^ 2 / d - V ^ 2 * d / (d ^ 2 + r ^ 2) = V ^ 2 * r ^ 2 / (d * (d ^ 2 + r ^ 2)) := by field_simp; ring
  rw [h2]; refine ⟨by positivity, ?_⟩
  have h3 : V ^ 2 / d * (r / d) ^ 2 = V ^ 2 * r ^ 2 / (d * d ^ 2) := by field_simp
  rw [h3]; apply div_le_div_of_nonneg_left (by positivity) (by positivity)
  nlinarith [sq_nonneg r]

/-- The family: polarisation `p = g/(1+g)`, field `Y = p/(1-p) - lam p`. The pull less the polarisation is Newton's, for every `lam`. -/
theorem same_law (lam g : ℝ) (hg : 0 ≤ g) :
    (g / (1 + g)) / (1 - g / (1 + g)) - lam * (g / (1 + g)) = (1 - lam) * g + lam * (g ^ 2 / (1 + g)) ∧ g - g / (1 + g) = g ^ 2 / (1 + g) := by
  have h : (1 : ℝ) + g ≠ 0 := by positivity
  have h2 : 1 - g / (1 + g) = 1 / (1 + g) := by field_simp; ring
  constructor
  · rw [h2]; field_simp; ring
  · field_simp; ring

theorem stiff_across (lam p : ℝ) (h0 : 0 ≤ p) (h1 : p < 1) : 1 - lam ≤ 1 / (1 - p) - lam := by
  have : 1 ≤ 1 / (1 - p) := by rw [le_div_iff₀ (by linarith)]; linarith
  linarith

theorem stiff_radial (lam p : ℝ) (h0 : 0 ≤ p) (h1 : p < 1) : 1 - lam ≤ 1 / (1 - p) ^ 2 - lam := by
  have : 1 ≤ 1 / (1 - p) ^ 2 := by rw [le_div_iff₀ (by nlinarith)]; nlinarith
  linarith

/-- Energy of a uniform swirl of polarisation `p` in empty space: `-p - log(1-p) - lam p²/2`. For `lam > 1` some `p` lies below empty space. -/
theorem empty_unstable (lam : ℝ) (h : 1 < lam) : ∃ p : ℝ, 0 < p ∧ p < 1 ∧ -p - log (1 - p) - lam * p ^ 2 / 2 < 0 := by
  set y : ℝ := (lam - 1) / 4 with hy
  have hy0 : 0 < y := by rw [hy]; linarith
  refine ⟨y / (1 + y), by positivity, by rw [div_lt_one (by positivity)]; linarith, ?_⟩
  set p : ℝ := y / (1 + y) with hp
  have hp0 : 0 < p := by positivity
  have hp1 : p < 1 := by rw [hp, div_lt_one (by positivity)]; linarith
  have hb := Real.abs_log_sub_add_sum_range_le (x := p) (by rwa [abs_of_pos hp0]) 2
  simp only [Finset.sum_range_succ, Finset.sum_range_zero, abs_of_pos hp0] at hb
  have hb2 := (abs_le.mp hb).1
  have hq : p / (1 - p) = y := by rw [hp]; field_simp; ring
  have hc : p ^ (2 + 1) / (1 - p) = p ^ 2 * y := by rw [← hq]; ring
  rw [hc] at hb2
  have hp2 : 0 < p ^ 2 := by positivity
  have : p ^ 2 * y < (lam - 1) / 2 * p ^ 2 := by nlinarith
  norm_num at hb2
  nlinarith

/-- What an outside pull `g` puts into the field, per unit `g`. -/
theorem enters (lam g : ℝ) (hg : 0 ≤ g) : (1 - lam) * g + lam * (g ^ 2 / (1 + g)) = g * (1 - lam / (1 + g)) := by
  have h : (1 : ℝ) + g ≠ 0 := by positivity
  field_simp; ring

theorem enters_le (g : ℝ) (hg : 0 ≤ g) : (1 - (1 : ℝ)) * g + 1 * (g ^ 2 / (1 + g)) ≤ g ^ 2 := by
  have : g ^ 2 / (1 + g) ≤ g ^ 2 := div_le_self (by positivity) (by linarith)
  linarith

/-- `m₁, m₂` form B's static response along the two axes of a background, `w₁ + w₂ = 1` the squared direction of a wave.
The family's response `μ_eff` is never above form B's, so the clock's kinetic coefficient `1 - μ_eff` is never below it. -/
theorem kinetic_ge (lam m₁ m₂ w₁ w₂ : ℝ) (hl0 : 0 ≤ lam) (hl1 : lam ≤ 1) (h1 : 0 < m₁) (h1' : m₁ ≤ 1) (h2 : 0 < m₂) (h2' : m₂ ≤ 1)
    (hw1 : 0 ≤ w₁) (hw2 : 0 ≤ w₂) (hw : w₁ + w₂ = 1) :
    1 - (w₁ * m₁ + w₂ * m₂) ≤
      1 - (w₁ * m₁ / (1 - lam * (1 - m₁)) + w₂ * m₂ / (1 - lam * (1 - m₂))) / (w₁ / (1 - lam * (1 - m₁)) + w₂ / (1 - lam * (1 - m₂))) := by
  have d1 : 0 < 1 - lam * (1 - m₁) := by nlinarith
  have d2 : 0 < 1 - lam * (1 - m₂) := by nlinarith
  have hs : 0 < w₁ / (1 - lam * (1 - m₁)) + w₂ / (1 - lam * (1 - m₂)) := by
    rcases lt_or_eq_of_le hw1 with h | h
    · have := div_pos h d1; have := div_nonneg hw2 d2.le; linarith
    · have hw2' : w₂ = 1 := by linarith
      have := div_nonneg hw1 d1.le; have : 0 < w₂ / (1 - lam * (1 - m₂)) := by rw [hw2']; positivity
      linarith
  have key : (w₁ * m₁ / (1 - lam * (1 - m₁)) + w₂ * m₂ / (1 - lam * (1 - m₂))) - (w₁ * m₁ + w₂ * m₂) * (w₁ / (1 - lam * (1 - m₁)) + w₂ / (1 - lam * (1 - m₂)))
      = -(lam * (w₁ * w₂) * (m₁ - m₂) ^ 2 / ((1 - lam * (1 - m₁)) * (1 - lam * (1 - m₂)))) := by
    have e2 : w₂ = 1 - w₁ := by linarith
    subst e2; field_simp; ring
  have hk : 0 ≤ lam * (w₁ * w₂) * (m₁ - m₂) ^ 2 / ((1 - lam * (1 - m₁)) * (1 - lam * (1 - m₂))) := by positivity
  have := (div_le_iff₀ hs).mpr (show w₁ * m₁ / (1 - lam * (1 - m₁)) + w₂ * m₂ / (1 - lam * (1 - m₂)) ≤ (w₁ * m₁ + w₂ * m₂) * (w₁ / (1 - lam * (1 - m₁)) + w₂ / (1 - lam * (1 - m₂))) by linarith)
  linarith

/-- The discs' reading as arithmetic: a share `s` found with error `e` more than five errors below 0.55 leaves no room for a clock that stands, even if masses and pulls are off by 1.8. -/
theorem not_standing (s e x : ℝ) (he : 0 < e) (h : 5 ≤ (0.55 - s) / e) (hx : x ≤ s + 5 * e) : x ≤ 1 / 1.8 := by
  have := (le_div_iff₀ he).mp h
  norm_num at *; linarith

end CLF1

#print axioms CLF1.sigma_time
#print axioms CLF1.sigma_space
#print axioms CLF1.xi_frame
#print axioms CLF1.xi_frame_same
#print axioms CLF1.grad_untouched
#print axioms CLF1.falls_iff
#print axioms CLF1.share
#print axioms CLF1.tide_ratio
#print axioms CLF1.uneven
#print axioms CLF1.same_law
#print axioms CLF1.stiff_across
#print axioms CLF1.stiff_radial
#print axioms CLF1.empty_unstable
#print axioms CLF1.enters
#print axioms CLF1.enters_le
#print axioms CLF1.kinetic_ge
#print axioms CLF1.not_standing
