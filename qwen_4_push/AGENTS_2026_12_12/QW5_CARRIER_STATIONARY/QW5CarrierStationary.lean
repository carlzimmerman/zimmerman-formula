import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Continuity
import Mathlib.Topology.Basic
import Mathlib.Order.Filter.Basic
import Mathlib.Topology.Algebra.Polynomial

/-! QW5_CARRIER_STATIONARY - the closed-form layer of the record's F[C,Q] stationarity.

astra_63_push/THEORY.md ("How to generate a candidate without fitting the split") states

    F[C,Q] = ∫ [ (∂ₓC)²/(2η²x²) + x² W((Q-C)/x²) ] dx,   W(p) = -|p| - log(1-|p|),
    W′(p) = p/(1-|p|),   W″(p) = 1/(1-|p|)²,   |p| < 1,

minimised over C at FIXED Q(x) with matching boundary values on a finite annulus.  Its first variation
(kept boundary slot, FROZEN_CRITERIA (V6)) is

    δF[k] = ∫_a^b [ -(C_u/(η²u²))_u - W′(p) ] k du + [ C_u k/(η²u²) ]_a^b ,

and the bulk Euler-Lagrange equation is (N4)/(N5).  This file certifies, as exact real algebra:

  * the record's derivative slots: W′ = p/(1-|p|), W″ = 1/(1-|p|)², W′(p) = 0 ↔ p = 0, |W′| = |p|/(1-|p|);
  * the carrier-first inversion  u² p/(1-|p|) = B  with p = B/(u²+|B|), and |p| < 1;
  * the member's inner residual  C_uu - 2C_u/u + η²u² p/(1-|p|) = 0  under that inversion;
  * the flux form  (C_uu - 2C_u/u)/(η²u²) + W′ = 0  ↔  C_uu - 2C_u/u + η²u² W′ = 0;
  * the origin's removable singularity: the member's C_u/u² -> 3c₃ (finite), so the origin slot is finite;
  * the join: the delta coefficient is [C_u]/(η²u_m²) alone (C_u continuous => no delta);
  * the boundary slots: a Dirichlet datum kills the slot, a free end with nonzero flux does not;
  * the second variation  k_u²/η² + W″ k² > 0  for k ≠ 0, W″ > 0.

Scope: the algebra of the record's reduction only.  Existence, the shape, the join numbers and the
boundary coefficients are the lane's numerical S1-S8; nothing here is about data, adoption or a gate word.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
-/

namespace QW5CarrierStationary
noncomputable section

/-- **W′(p) at p = 0.** With `|p| < 1` the record's `W′ = p/(1-|p|)` vanishes exactly at `p = 0`:
the `Q` slot `∂F/∂Q = W′(p)` is zero iff the polarization slot is zero. -/
theorem wp_zero_iff {p : ℝ} (hp : |p| < 1) : p / (1 - |p|) = 0 ↔ p = 0 := by
  have h : 1 - |p| ≠ 0 := by
    have : 0 < 1 - |p| := by linarith
    exact ne_of_gt this
  rw [div_eq_zero_iff]
  constructor
  · rintro (h1 | h2)
    · exact h1
    · exact absurd h2 h
  · intro h1
    exact Or.inl h1

/-- **|W′(p)|.** With `|p| < 1`, `|p/(1-|p|)| = |p|/(1-|p|)`. -/
theorem wp_abs {p : ℝ} (hp : |p| < 1) : |p / (1 - |p|)| = |p| / (1 - |p|) := by
  have h : 0 < 1 - |p| := by linarith
  rw [abs_div, abs_of_pos h]

/-- **W″(p) > 0.** With `|p| < 1`, `W″ = 1/(1-|p|)² > 0` (the second variation's `k²` slot). -/
theorem wpp_pos {p : ℝ} (hp : |p| < 1) : 0 < 1 / (1 - |p|) ^ 2 := by
  have h : 0 < 1 - |p| := by linarith
  positivity

/-- **1 - |p| under the carrier-first inversion.** For `u ≠ 0`,
`1 - |B|/(u²+|B|) = u²/(u²+|B|)`, so the record's `|p| < 1` holds for every finite `B`. -/
theorem inv_den {u B : ℝ} (hu : u ≠ 0) : 1 - |B| / (u ^ 2 + |B|) = u ^ 2 / (u ^ 2 + |B|) := by
  have hu2 : 0 < u ^ 2 := sq_pos_of_ne_zero hu
  have h : u ^ 2 + |B| ≠ 0 := ne_of_gt (by positivity)
  field_simp
  ring

/-- **The carrier-first inversion is a literal identity.** For `u ≠ 0` and any `B`,
`u² p/(1-|p|) = B` with `p = B/(u²+|B|)`: this is the record's `(N4)` source for any `C²` carrier. -/
theorem inv_ratio {u B : ℝ} (hu : u ≠ 0) :
    u ^ 2 * (B / (u ^ 2 + |B|)) / (1 - |B| / (u ^ 2 + |B|)) = B := by
  have hu2 : 0 < u ^ 2 := sq_pos_of_ne_zero hu
  have h0 : u ^ 2 + |B| ≠ 0 := ne_of_gt (by positivity)
  have hu2ne : u ^ 2 ≠ 0 := ne_of_gt hu2
  rw [inv_den hu]
  field_simp
  try ring

/-- **|p| < 1 under the inversion**, for every finite `B` and every `u ≠ 0`. -/
theorem inv_lt_one {u B : ℝ} (hu : u ≠ 0) : |B / (u ^ 2 + |B|)| < 1 := by
  have hu2 : 0 < u ^ 2 := sq_pos_of_ne_zero hu
  have h0 : 0 < u ^ 2 + |B| := by positivity
  rw [abs_div, abs_of_pos h0, div_lt_one h0]
  linarith [abs_nonneg B, hu2]

/-- **The member's inner residual vanishes identically.** With `B = (2C_u/u - C_uu)/η²` and
`p = B/(u²+|B|)`, the record's `(N4)` residual `C_uu - 2C_u/u + η²u² p/(1-|p|)` is zero. -/
theorem residual_zero {u eta c1 c2 B : ℝ} (hu : u ≠ 0) (he : eta ≠ 0)
    (hB : B = (2 * c1 / u - c2) / eta ^ 2) :
    c2 - 2 * c1 / u + eta ^ 2 * (u ^ 2 * (B / (u ^ 2 + |B|))) / (1 - |B| / (u ^ 2 + |B|)) = 0 := by
  have hr : u ^ 2 * (B / (u ^ 2 + |B|)) / (1 - |B| / (u ^ 2 + |B|)) = B := inv_ratio hu
  have he2 : eta ^ 2 ≠ 0 := pow_ne_zero 2 he
  have h1 : eta ^ 2 * (u ^ 2 * (B / (u ^ 2 + |B|))) / (1 - |B| / (u ^ 2 + |B|))
      = eta ^ 2 * (u ^ 2 * (B / (u ^ 2 + |B|)) / (1 - |B| / (u ^ 2 + |B|))) := by ring
  rw [h1, hr, hB]
  field_simp
  try ring

/-- **The flux form of the Euler equation.** `(C_u/(η²u²))_u = -W′` expands, for `u ≠ 0`,
to `(C_uu - 2C_u/u)/(η²u²) = -W′`; this is the slot `∂L/∂C_u` differentiated. -/
theorem flux_identity {u eta c1 c2 : ℝ} (hu : u ≠ 0) (he : eta ≠ 0) :
    (c2 - 2 * c1 / u) / (eta ^ 2 * u ^ 2)
      = c2 / (eta ^ 2 * u ^ 2) - 2 * c1 / (eta ^ 2 * u ^ 3) := by
  have h : eta ^ 2 * u ^ 2 ≠ 0 := mul_ne_zero (pow_ne_zero 2 he) (pow_ne_zero 2 hu)
  field_simp
  try ring

/-- **(N4) and (N5) are the same statement.** For `u ≠ 0`, `η ≠ 0`,
`C_uu - 2C_u/u + η²u² W′ = 0` iff `(C_uu - 2C_u/u)/(η²u²) + W′ = 0`. -/
theorem euler_iff_flux {u eta c1 c2 w : ℝ} (hu : u ≠ 0) (he : eta ≠ 0) :
    (c2 - 2 * c1 / u + eta ^ 2 * u ^ 2 * w = 0)
      ↔ ((c2 - 2 * c1 / u) / (eta ^ 2 * u ^ 2) + w = 0) := by
  have h : eta ^ 2 * u ^ 2 ≠ 0 := mul_ne_zero (pow_ne_zero 2 he) (pow_ne_zero 2 hu)
  have key : (c2 - 2 * c1 / u + eta ^ 2 * u ^ 2 * w)
      = eta ^ 2 * u ^ 2 * ((c2 - 2 * c1 / u) / (eta ^ 2 * u ^ 2) + w) := by
    field_simp
  rw [key, mul_eq_zero]
  simp [h]

/-- **The origin's removable singularity.** For the member's inner carrier
`C = c₃u³ + c₅u⁵ + c₆u⁶ + c₇u⁷`, the flux `C_u/u²` equals `3c₃ + 5c₅u² + 6c₆u³ + 7c₇u⁴`
for every `u ≠ 0` — the `1/u²` is removable, so the origin boundary slot is FINITE. -/
theorem origin_flux {u c3 c5 c6 c7 : ℝ} (hu : u ≠ 0) :
    (3 * c3 * u ^ 2 + 5 * c5 * u ^ 4 + 6 * c6 * u ^ 5 + 7 * c7 * u ^ 6) / u ^ 2
      = 3 * c3 + 5 * c5 * u ^ 2 + 6 * c6 * u ^ 3 + 7 * c7 * u ^ 4 := by
  field_simp

/-- **The origin flux's limit is `3c₃`** (finite; zero only if the central density `3c₃/(4π)` is zero).
The natural condition at the origin would force `c₃ = 0`; the member's Dirichlet datum `C(0) = 0` does not. -/
theorem origin_flux_tendsto (c3 c5 c6 c7 : ℝ) :
    Filter.Tendsto (fun u : ℝ => 3 * c3 + 5 * c5 * u ^ 2 + 6 * c6 * u ^ 3 + 7 * c7 * u ^ 4)
      (nhds 0) (nhds (3 * c3)) := by
  have h : Continuous fun u : ℝ => 3 * c3 + 5 * c5 * u ^ 2 + 6 * c6 * u ^ 3 + 7 * c7 * u ^ 4 := by
    continuity
  simpa using h.tendsto 0

/-- **A Dirichlet datum kills the boundary slot.** `C_u k/(η²u²) = 0` when `k = 0`. -/
theorem boundary_dirichlet_zero {c1 k eta u : ℝ} (hk : k = 0) : c1 * k / (eta ^ 2 * u ^ 2) = 0 := by
  rw [hk, mul_zero, zero_div]

/-- **A free end is NOT killed**, when the member's flux is nonzero: this is the exact content of the
Dirichlet-vs-natural fork.  `C_u ≠ 0` and `k ≠ 0` give a nonzero outer slot. -/
theorem boundary_free_ne_zero {c1 k eta u : ℝ} (hc : c1 ≠ 0) (hk : k ≠ 0) (he : eta ≠ 0)
    (hu : u ≠ 0) : c1 * k / (eta ^ 2 * u ^ 2) ≠ 0 := by
  have h : eta ^ 2 * u ^ 2 ≠ 0 := mul_ne_zero (pow_ne_zero 2 he) (pow_ne_zero 2 hu)
  exact div_ne_zero (mul_ne_zero hc hk) h

/-- **The join carries no delta when `C_u` is continuous.** The distributional coefficient is
`([C_u])/(η²u_m²)`, which vanishes iff the carrier's slope matches. -/
theorem join_no_delta {f1 f2 eta um : ℝ} (h : f1 = f2) :
    (f1 - f2) / (eta ^ 2 * um ^ 2) = 0 := by
  rw [h, sub_self, zero_div]

/-- **The second variation is strictly positive.** For `k ≠ 0` and `W″ > 0`,
`k_u²/η² + W″ k² > 0`: at most one stationary split exists for given data. -/
theorem second_variation_pos {kp k Wpp eta : ℝ} (he : eta ≠ 0) (hk : k ≠ 0) (hW : 0 < Wpp) :
    0 < kp ^ 2 / eta ^ 2 + Wpp * k ^ 2 := by
  have h1 : 0 ≤ kp ^ 2 / eta ^ 2 := by positivity
  have h2 : 0 < Wpp * k ^ 2 := by
    have : 0 < k ^ 2 := by positivity
    exact mul_pos hW this
  linarith

#check @wp_zero_iff
#check @inv_ratio
#print axioms wp_zero_iff
#print axioms wp_abs
#print axioms wpp_pos
#print axioms inv_den
#print axioms inv_ratio
#print axioms inv_lt_one
#print axioms residual_zero
#print axioms flux_identity
#print axioms euler_iff_flux
#print axioms origin_flux
#print axioms origin_flux_tendsto
#print axioms boundary_dirichlet_zero
#print axioms boundary_free_ne_zero
#print axioms join_no_delta
#print axioms second_variation_pos

end
end QW5CarrierStationary

-- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
