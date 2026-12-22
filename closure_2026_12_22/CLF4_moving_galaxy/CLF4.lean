import Mathlib

/-!
# CLF4: a galaxy that is free to move with its held halo: how it falls, and why it stops bending

Lean certifies that the conclusions follow from the premises. It does not certify that nature uses form B.
`Mb` ordinary matter, `Mt` held charge, `g` outside pull, `p` outside push on the charge, `F` force of the charge on the ordinary matter, `u` pull in units of `a0`.

1. `fall`: if both parts move together, `a = g - p Mt/(Mb + Mt)`. `fall_held`: inside a bigger galaxy's held region (`p = g`) that is `g/(1 + m)`. `half_at_most`: with `m ≥ 1` at most half the pull. `pinned`: if the charge is held at rest instead, the ordinary matter feels exactly `g`.
2. `two_galaxies`: two equal galaxies far apart, clock not stiff: the pull is less than twice Newton's pull of the ordinary matter alone.
3. `grow`: a mode of stiffness `k` under a push growing like `exp(t/T)` lags its settled place by the share `1/(1 + k T²)`. `slow`: the lag dies as `T → ∞`. `fast`: nothing has moved yet as `T → 0`.
4. `outside`: the clock's pull outside the edge. `deep_in`, `deep_out`: deep in the law an even push goes like `r` and `1/r`. `cos_mean`, `match_edge`: a large halo passes 3/4 of the outside push inward, and 4/3 of that is what the body feels: 1.
5. `light`: if companions feel the share `Q` of the pull, the light called for by their speeds is too bright by `1/Q` deep in the law.
-/

open Real Filter Topology

namespace CLF4

theorem fall (Mb Mt a g p F : ℝ) (hb : 0 < Mb) (ht : 0 ≤ Mt) (h1 : Mb * a = Mb * g + F) (h2 : Mt * a = Mt * (g - p) - F) :
    a = g - p * (Mt / (Mb + Mt)) := by
  have h : Mb + Mt ≠ 0 := by positivity
  field_simp
  linarith

theorem fall_held (Mb Mt a g F : ℝ) (hb : 0 < Mb) (ht : 0 ≤ Mt) (h1 : Mb * a = Mb * g + F) (h2 : Mt * a = Mt * (g - g) - F) :
    a = g / (1 + Mt / Mb) := by
  have h : Mb + Mt ≠ 0 := by positivity
  have e : 1 + Mt / Mb = (Mb + Mt) / Mb := by field_simp
  rw [e, div_div_eq_mul_div, eq_div_iff h]
  linarith

theorem half_at_most (g m : ℝ) (hg : 0 < g) (hm : 1 ≤ m) : g - g * (m / (1 + m)) ≤ g / 2 := by
  have h : 1 / 2 ≤ m / (1 + m) := by rw [div_le_div_iff₀ (by norm_num) (by linarith)]; linarith
  nlinarith

theorem pinned (Mb Mt g F : ℝ) (h2 : 0 = Mt * (g - g) - F) : Mb * g + F = Mb * g := by linarith

theorem two_galaxies (Mb Mt K : ℝ) (hb : 0 < Mb) (ht : 0 ≤ Mt) (hK : 0 < K) :
    K * (Mb + Mt) - K * Mt * (Mt / (Mb + Mt)) < 2 * (K * Mb) := by
  have h : 0 < Mb + Mt := by positivity
  have e : K * (Mb + Mt) - K * Mt * (Mt / (Mb + Mt)) = 2 * (K * Mb) - K * Mb ^ 2 / (Mb + Mt) := by field_simp; ring
  rw [e]
  have : 0 < K * Mb ^ 2 / (Mb + Mt) := by positivity
  linarith

theorem grow (k T X z : ℝ) (hk : 0 < k) (hT : 0 < T) (h : z / T ^ 2 = X - k * z) : 1 - z / (X / k) = 1 / (1 + k * T ^ 2) ∨ X = 0 := by
  by_cases hX : X = 0
  · exact Or.inr hX
  left
  have hT2 : (0 : ℝ) < T ^ 2 := by positivity
  have hz : z * (1 + k * T ^ 2) = X * T ^ 2 := by field_simp at h; linarith
  have hd : (1 + k * T ^ 2) ≠ 0 := by positivity
  have hz' : z = X * T ^ 2 / (1 + k * T ^ 2) := by rw [eq_div_iff hd]; exact hz
  rw [hz']
  field_simp
  ring

theorem slow (k : ℝ) (hk : 0 < k) : Tendsto (fun T : ℝ => 1 / (1 + k * T ^ 2)) atTop (𝓝 0) := by
  have h1 : Tendsto (fun T : ℝ => k * T ^ 2) atTop atTop := (tendsto_pow_atTop (two_ne_zero)).const_mul_atTop hk
  have h2 : Tendsto (fun T : ℝ => 1 + k * T ^ 2) atTop atTop := tendsto_atTop_add_const_left _ _ h1
  refine h2.inv_tendsto_atTop.congr fun T => ?_
  simp

theorem fast (k : ℝ) : Tendsto (fun T : ℝ => 1 / (1 + k * T ^ 2)) (𝓝 0) (𝓝 1) := by
  have h : ContinuousAt (fun T : ℝ => 1 / (1 + k * T ^ 2)) 0 := by
    apply ContinuousAt.div continuousAt_const (by fun_prop)
    norm_num
  simpa using h.tendsto

theorem outside (Q r : ℝ) (hQ : 0 < Q) (hr : Q < r ^ 2) : Q / (r ^ 2 - Q) / (1 + Q / (r ^ 2 - Q)) = Q / r ^ 2 := by
  have h1 : r ^ 2 - Q ≠ 0 := by linarith [hr] |> fun h : 0 < r ^ 2 - Q => ne_of_gt h
  have h2 : r ^ 2 ≠ 0 := by linarith |> fun h : 0 < r ^ 2 => ne_of_gt h
  have e : 1 + Q / (r ^ 2 - Q) = r ^ 2 / (r ^ 2 - Q) := by field_simp; ring
  rw [e]
  field_simp

theorem deep_in (k r : ℝ) (hr : 0 < r) : HasDerivAt (fun s => s ^ 2 * (2 * k / s) * 1) (2 * (k / r) * r) r := by
  have e : (fun s : ℝ => s ^ 2 * (2 * k / s) * 1) = fun s => 2 * k * s := by
    funext s
    by_cases hs : s = 0
    · simp [hs]
    · field_simp
  rw [e]
  exact ((hasDerivAt_id' r).const_mul (2 * k)).congr_deriv (by field_simp)

theorem deep_out (k r : ℝ) (hr : 0 < r) : HasDerivAt (fun s => s ^ 2 * (2 * k / s) * (-1 / s ^ 2)) (2 * (k / r) * (1 / r)) r := by
  have e : (fun s : ℝ => s ^ 2 * (2 * k / s) * (-1 / s ^ 2)) = fun s => -(2 * k) * s⁻¹ := by
    funext s
    by_cases hs : s = 0
    · simp [hs]
    · field_simp
  rw [e]
  exact ((hasDerivAt_inv hr.ne').const_mul (-(2 * k))).congr_deriv (by field_simp)

theorem cos_mean : (1 / 2 : ℝ) * ∫ x in (-1 : ℝ)..1, x ^ 2 = 1 / 3 := by
  rw [integral_pow]; norm_num

theorem match_edge (b A : ℝ) (h1 : A = 1 - b) (h2 : A = (1 + 2 * b) / 2) : A = 3 / 4 ∧ (1 + 1 / 3) * A = 1 := by
  constructor <;> linarith

theorem light (M Q : ℝ) (hM : 0 < M) (hQ : 0 < Q) : sqrt M / sqrt (M / Q ^ 2) = Q := by
  rw [sqrt_div hM.le, sqrt_sq hQ.le]
  have : sqrt M ≠ 0 := (sqrt_pos.mpr hM).ne'
  field_simp

#print axioms fall
#print axioms fall_held
#print axioms half_at_most
#print axioms pinned
#print axioms two_galaxies
#print axioms grow
#print axioms slow
#print axioms fast
#print axioms outside
#print axioms deep_in
#print axioms deep_out
#print axioms cos_mean
#print axioms match_edge
#print axioms light

end CLF4
