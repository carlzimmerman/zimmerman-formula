import DRV1.Field

/-!
# DRV1.Scale — the BTFR and the acceleration scale (steps S7, S8, S9)

Lane DRV1.
* S7 `btfr`: for a point mass under the law, v^4 = (r g)^2 -> G M a0 as r -> inf (re-proof of ChainCert.Certificates
  `C2_deep_mond_flat_speed` with form B's nu, whose deep limit is DRV1.Law `nuB_deep`).
* S8 the scale. `dim_unique` (re-proof of ChainCert C1): if a0 is a monomial in (c, G, rho) with the units of an
  acceleration, the exponents are (1, 1/2, 1/2) — the monomial restriction is the premise. `a0_alt_footing`: with
  kappa = 1/2 and rho = rho_crit = 3 H0^2 / (8 pi G), a0 = c H0 / (2 sqrt(8 pi / 3)); `Z_bounds`: 5.7888 < 2 sqrt(8 pi / 3)
  < 5.7889 (Mathlib's pi bounds, no floats); `a0_canonical_footing`: with rho = rho_DE = Omega_L rho_crit, the same times
  sqrt(Omega_L); `a0_lambda_form`: with rho_Lambda = Lambda c^2 / (8 pi G), a0 = c^2 sqrt(Lambda / (32 pi)) (a0kit's
  canonical route). The footings are separate theorems.
* S9 `rho_const_of_bianchi`, `a0_const`: AZT1's step. If rho_Lambda(t) has zero derivative everywhere (the content of the
  Bianchi identity when Lambda is coupled to no field: P-Lambda; the tensor identity itself is NOT FORMALIZED), it is
  constant, and so is a0 = kappa c sqrt(G rho_Lambda). In the postulate structure a0 is a coefficient (a real number,
  not a field), which is AZT1's P1.
-/

open Filter Topology Real

namespace DRV1

/-! ## S7: the BTFR -/

/-- S7: v_c^4 -> G M a0 as r -> inf for a point mass under form B's law, v_c^2 = r g = (G M / r) nu(G M / (r^2 a0)) -/
theorem btfr {G M a0 : ℝ} (hG : 0 < G) (hM : 0 < M) (ha : 0 < a0) :
    Tendsto (fun r : ℝ => ((G * M / r) * nuB (G * M / (r ^ 2 * a0))) ^ 2) atTop (𝓝 (G * M * a0)) := by
  have hy : Tendsto (fun r : ℝ => G * M / (r ^ 2 * a0)) atTop (𝓝[>] 0) := by
    refine tendsto_nhdsWithin_iff.mpr ⟨?_, ?_⟩
    · have h1 : Tendsto (fun r : ℝ => r ^ 2 * a0) atTop atTop :=
        (tendsto_pow_atTop (by norm_num : (2:ℕ) ≠ 0)).atTop_mul_const ha
      exact tendsto_const_nhds.div_atTop h1
    · filter_upwards [eventually_gt_atTop 0] with r hr
      exact Set.mem_Ioi.mpr (by positivity)
  have hcomp := nuB_deep.comp hy
  have hsq := (hcomp.pow 2).mul_const (G * M * a0)
  have hlim : (1 : ℝ) ^ 2 * (G * M * a0) = G * M * a0 := by ring
  rw [hlim] at hsq
  refine hsq.congr' ?_
  filter_upwards [eventually_gt_atTop 0] with r hr
  simp only [Function.comp]
  have hy0 : 0 < G * M / (r ^ 2 * a0) := by positivity
  have hs : Real.sqrt (G * M / (r ^ 2 * a0)) * Real.sqrt (G * M * a0) = G * M / r := by
    rw [← Real.sqrt_mul hy0.le]
    have : G * M / (r ^ 2 * a0) * (G * M * a0) = (G * M / r) ^ 2 := by field_simp
    rw [this, Real.sqrt_sq (by positivity)]
  have hsa : Real.sqrt (G * M * a0) ^ 2 = G * M * a0 := Real.sq_sqrt (by positivity)
  have hx : ∀ x : ℝ, x ^ 2 * (G * M * a0) = (x * Real.sqrt (G * M * a0)) ^ 2 := fun x => by
    rw [mul_pow, hsa]
  rw [hx]
  have : nuB (G * M / (r ^ 2 * a0)) * Real.sqrt (G * M / (r ^ 2 * a0)) * Real.sqrt (G * M * a0)
      = G * M / r * nuB (G * M / (r ^ 2 * a0)) := by
    rw [mul_assoc, hs]; ring
  rw [this]

/-- S7 with the tie: the BTFR zero point is G M kappa c sqrt(G rho) -/
theorem btfr_tied {G M κ c ρ : ℝ} (hG : 0 < G) (hM : 0 < M) (hκ : 0 < κ) (hc : 0 < c) (hρ : 0 < ρ) :
    Tendsto (fun r : ℝ => ((G * M / r) * nuB (G * M / (r ^ 2 * (κ * c * Real.sqrt (G * ρ))))) ^ 2) atTop
      (𝓝 (G * M * (κ * c * Real.sqrt (G * ρ)))) :=
  btfr hG hM (by positivity)

/-! ## S8: the scale -/

/-- C1 (re-proof): a monomial xi c^alpha G^beta rho^gamma has the units of an acceleration iff
    (alpha, beta, gamma) = (1, 1/2, 1/2) -/
theorem dim_unique (α β γ : ℚ) :
    (-β + γ = 0 ∧ α + 3 * β - 3 * γ = 1 ∧ -α - 2 * β = -2) ↔ (α = 1 ∧ β = 1 / 2 ∧ γ = 1 / 2) := by
  constructor
  · rintro ⟨h1, h2, h3⟩
    refine ⟨?_, ?_, ?_⟩ <;> linarith
  · rintro ⟨rfl, rfl, rfl⟩
    norm_num

/-- the tie (rule 4): a0 = kappa c sqrt(G rho) -/
noncomputable def a0tie (κ c G ρ : ℝ) : ℝ := κ * c * Real.sqrt (G * ρ)

/-- the critical density 3 H^2 / (8 pi G) -/
noncomputable def rhoCrit (G H : ℝ) : ℝ := 3 * H ^ 2 / (8 * π * G)

/-- Z := 2 sqrt(8 pi / 3) = sqrt(32 pi / 3) -/
noncomputable def Zfoot : ℝ := 2 * Real.sqrt (8 * π / 3)

theorem Zfoot_eq : Zfoot = Real.sqrt (32 * π / 3) := by
  unfold Zfoot
  rw [show 32 * π / 3 = 2 ^ 2 * (8 * π / 3) by ring, Real.sqrt_mul (by norm_num), Real.sqrt_sq (by norm_num)]

theorem Zfoot_pos : 0 < Zfoot := by unfold Zfoot; have := Real.pi_pos; positivity

/-- S8: 5.7888 < 2 sqrt(8 pi / 3) < 5.7889 (from 3.141592 < pi < 3.141593) -/
theorem Z_bounds : 5.7888 < Zfoot ∧ Zfoot < 5.7889 := by
  rw [Zfoot_eq]
  have h1 := Real.pi_gt_d6
  have h2 := Real.pi_lt_d6
  constructor
  · rw [Real.lt_sqrt (by norm_num)]; nlinarith
  · rw [Real.sqrt_lt' (by norm_num)]; nlinarith

/-- S8, ALT FOOTING (rho = rho_crit): a0 = kappa c sqrt(G rho_crit) = 2 kappa c H / Z; at kappa = 1/2, c H / Z -/
theorem a0_alt_general {κ c G H : ℝ} (hG : 0 < G) (hH : 0 < H) :
    a0tie κ c G (rhoCrit G H) = 2 * κ * c * H / Zfoot := by
  unfold a0tie rhoCrit Zfoot
  have hpi := Real.pi_pos
  have e : G * (3 * H ^ 2 / (8 * π * G)) = H ^ 2 / (8 * π / 3) := by field_simp
  rw [e, Real.sqrt_div' _ (by positivity : (0:ℝ) ≤ 8 * π / 3), Real.sqrt_sq hH.le]
  have : 0 < Real.sqrt (8 * π / 3) := Real.sqrt_pos.mpr (by positivity)
  field_simp

theorem a0_alt_footing {κ c G H : ℝ} (hκ : κ = 1 / 2) (hG : 0 < G) (hH : 0 < H) :
    a0tie κ c G (rhoCrit G H) = c * H / Zfoot := by
  rw [a0_alt_general hG hH, hκ]; ring

/-- S8, CANONICAL FOOTING (rho = rho_DE = Omega_L rho_crit): a0 = sqrt(Omega_L) c H / Z at kappa = 1/2 -/
theorem a0_canonical_footing {κ c G H ΩΛ : ℝ} (hκ : κ = 1 / 2) (hG : 0 < G) (hH : 0 < H) (hΩ : 0 ≤ ΩΛ) :
    a0tie κ c G (ΩΛ * rhoCrit G H) = Real.sqrt ΩΛ * (c * H / Zfoot) := by
  rw [← a0_alt_footing hκ hG hH]
  unfold a0tie
  rw [show G * (ΩΛ * rhoCrit G H) = ΩΛ * (G * rhoCrit G H) by ring, Real.sqrt_mul hΩ]
  ring

/-- the canonical scale is sqrt(Omega_L) times the alt scale, for ANY kappa (the footings are never pooled) -/
theorem a0_canonical_general {κ c G ρ ΩΛ : ℝ} (hΩ : 0 ≤ ΩΛ) :
    a0tie κ c G (ΩΛ * ρ) = Real.sqrt ΩΛ * a0tie κ c G ρ := by
  unfold a0tie
  rw [show G * (ΩΛ * ρ) = ΩΛ * (G * ρ) by ring, Real.sqrt_mul hΩ]
  ring

/-- their ratio is sqrt(Omega_L), for any positive kappa -/
theorem footing_ratio {κ c G H ΩΛ : ℝ} (hκ : 0 < κ) (hc : 0 < c) (hG : 0 < G) (hH : 0 < H) (hΩ : 0 ≤ ΩΛ) :
    a0tie κ c G (ΩΛ * rhoCrit G H) / a0tie κ c G (rhoCrit G H) = Real.sqrt ΩΛ := by
  rw [a0_canonical_general hΩ]
  have hpi := Real.pi_pos
  have : 0 < a0tie κ c G (rhoCrit G H) := by
    unfold a0tie rhoCrit; exact mul_pos (mul_pos hκ hc) (Real.sqrt_pos.mpr (by positivity))
  field_simp

/-- S8, the Lambda form: with rho_Lambda = Lambda c^2/(8 pi G) and kappa = 1/2, a0 = c^2 sqrt(Lambda/(32 pi)) -/
theorem a0_lambda_form {κ c G Λ : ℝ} (hκ : κ = 1 / 2) (hc : 0 < c) (hG : 0 < G) (hΛ : 0 ≤ Λ) :
    a0tie κ c G (Λ * c ^ 2 / (8 * π * G)) = c ^ 2 * Real.sqrt (Λ / (32 * π)) := by
  unfold a0tie
  have hpi := Real.pi_pos
  have e : G * (Λ * c ^ 2 / (8 * π * G)) = c ^ 2 * (4 * (Λ / (32 * π))) := by field_simp; ring
  rw [e, Real.sqrt_mul (by positivity), Real.sqrt_sq hc.le, Real.sqrt_mul (by norm_num),
    show (4 : ℝ) = 2 ^ 2 by norm_num, Real.sqrt_sq (by norm_num), hκ]
  ring

/-- the inverse tie: kappa = a0 / (c sqrt(G rho)). kappa is whatever this ratio is; nothing above fixes its value -/
theorem kappa_of_a0 {κ c G ρ : ℝ} (hc : 0 < c) (hG : 0 < G) (hρ : 0 < ρ) :
    κ = a0tie κ c G ρ / (c * Real.sqrt (G * ρ)) := by
  unfold a0tie
  have : 0 < Real.sqrt (G * ρ) := Real.sqrt_pos.mpr (by positivity)
  field_simp

/-! ## S9: a0 is constant (AZT1) -/

/-- P-Lambda => constancy: a density with zero time derivative everywhere is constant -/
theorem rho_const_of_bianchi {ρΛ : ℝ → ℝ} (hd : ∀ t, HasDerivAt ρΛ 0 t) (t : ℝ) : ρΛ t = ρΛ 0 := by
  have hdiff : Differentiable ℝ ρΛ := fun t => (hd t).differentiableAt
  exact is_const_of_deriv_eq_zero hdiff (fun t => (hd t).deriv) t 0

/-- S9: with rho_Lambda constant, a0 = kappa c sqrt(G rho_Lambda) is the same at every time (and redshift) -/
theorem a0_const {κ c G : ℝ} {ρΛ : ℝ → ℝ} (hd : ∀ t, HasDerivAt ρΛ 0 t) (t : ℝ) :
    a0tie κ c G (ρΛ t) = a0tie κ c G (ρΛ 0) := by
  rw [rho_const_of_bianchi hd t]

end DRV1
