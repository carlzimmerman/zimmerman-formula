import Mathlib

/-!
# ODF1: algebraic checks for the Milky Way's field off the disc under the action on record

Information only. kappa = 1/2, 5.41 and L* are FITTED. Footings never pooled: every statement holds for every a0 > 0.
Lean certifies that the conclusions follow from the premises, not the premises. An algebraic identity is not a derivation.

Premises, by name:
* P-LAW  : the law at rest, g^2/(a0 + g) = g_N, i.e. g mu(g/a0) = g_N with mu(x) = x/(1+x) (eps = 0 here).
* P-AQUAL: for a body of any shape at rest, div[mu(|g|/a0) g] = -4 pi G rho_b (THE_WHOLE_THEORY, section 4).
  Two solutions with the same rho_b and the same far field give, after one integration by parts (by hand),
  the integral of (mu(|a|)a - mu(|b|)b).(a - b) = 0, a, b the two fields. `flux_monotone_strict` is the pointwise
  core: the integrand is >= 0 and is 0 only where a = b. So the field, and with it the cold density, is unique.
* For vectors a, b we write A = |a|, B = |b|, c = a.b, so |c| <= A B (Cauchy-Schwarz) and |a - b|^2 = A^2 + B^2 - 2c.
-/

namespace ODF1

/-- mu(x) = x/(1+x) -/
noncomputable def mu (x : ℝ) : ℝ := x / (1 + x)

/-- 1. the law solved for g: g = (g_N + sqrt(g_N^2 + 4 g_N a0))/2 obeys g^2 = g_N (a0 + g) -/
theorem law_inversion (gN a0 : ℝ) (hN : 0 ≤ gN) (ha : 0 < a0) :
    let g := (gN + Real.sqrt (gN ^ 2 + 4 * gN * a0)) / 2
    g ^ 2 = gN * (a0 + g) := by
  intro g
  have hs : 0 ≤ gN ^ 2 + 4 * gN * a0 := by positivity
  have h2 := Real.sq_sqrt hs
  simp only [g]
  nlinarith [h2]

/-- 1b. the calm charge's pull at rest: g - g_N = a0 g/(a0 + g) (record, section 4, step 3) -/
theorem calm_pull (g gN a0 : ℝ) (ha : 0 < a0) (hg : 0 ≤ g) (hlaw : g ^ 2 = gN * (a0 + g)) :
    g - gN = a0 * g / (a0 + g) := by
  have hp : 0 < a0 + g := by linarith
  have hN : gN = g ^ 2 / (a0 + g) := by field_simp; linarith
  rw [hN]; field_simp; ring

/-- 2. the flux magnitude x mu(x) = x^2/(1+x) is strictly increasing on x >= 0 (scalar form) -/
theorem flux_scalar_strict (A B : ℝ) (hA : 0 ≤ A) (hB : 0 ≤ B) (hne : A ≠ B) :
    0 < (A * mu A - B * mu B) * (A - B) := by
  unfold mu
  have h1 : 0 < 1 + A := by linarith
  have h2 : 0 < 1 + B := by linarith
  have key : A * (A / (1 + A)) - B * (B / (1 + B)) = (A - B) * (A + B + A * B) / ((1 + A) * (1 + B)) := by
    field_simp; ring
  rw [key]
  have hd : 0 < (A - B) ^ 2 := by
    have : A - B ≠ 0 := sub_ne_zero.mpr hne
    positivity
  have hs : 0 < A + B + A * B := by
    rcases lt_or_gt_of_ne hne with h | h
    · nlinarith [mul_nonneg hA hB]
    · nlinarith [mul_nonneg hA hB]
  have : (A - B) * (A + B + A * B) / ((1 + A) * (1 + B)) * (A - B)
      = (A - B) ^ 2 * (A + B + A * B) / ((1 + A) * (1 + B)) := by ring
  rw [this]
  positivity

/-- 3. the pointwise core of uniqueness: (mu(|a|)a - mu(|b|)b).(a - b) >= 0 -/
theorem flux_monotone (A B c : ℝ) (hA : 0 ≤ A) (hB : 0 ≤ B) (hc : |c| ≤ A * B) :
    0 ≤ mu A * A ^ 2 + mu B * B ^ 2 - (mu A + mu B) * c := by
  have hmA : 0 ≤ mu A := by unfold mu; positivity
  have hmB : 0 ≤ mu B := by unfold mu; positivity
  have hcle : c ≤ A * B := le_trans (le_abs_self c) hc
  have hsplit : mu A * A ^ 2 + mu B * B ^ 2 - (mu A + mu B) * c
      = (A * mu A - B * mu B) * (A - B) + (mu A + mu B) * (A * B - c) := by ring
  rw [hsplit]
  have h1 : 0 ≤ (A * mu A - B * mu B) * (A - B) := by
    rcases eq_or_ne A B with h | h
    · subst h; simp
    · exact le_of_lt (flux_scalar_strict A B hA hB h)
  have h2 : 0 ≤ (mu A + mu B) * (A * B - c) := mul_nonneg (by linarith) (by linarith)
  linarith

/-- 3b. strict: the integrand vanishes only where the two fields agree (|a - b|^2 = A^2 + B^2 - 2c > 0 gives > 0) -/
theorem flux_monotone_strict (A B c : ℝ) (hA : 0 ≤ A) (hB : 0 ≤ B) (hc : |c| ≤ A * B)
    (hdiff : 0 < A ^ 2 + B ^ 2 - 2 * c) :
    0 < mu A * A ^ 2 + mu B * B ^ 2 - (mu A + mu B) * c := by
  have hcle : c ≤ A * B := le_trans (le_abs_self c) hc
  have hmA : 0 ≤ mu A := by unfold mu; positivity
  have hmB : 0 ≤ mu B := by unfold mu; positivity
  have hsplit : mu A * A ^ 2 + mu B * B ^ 2 - (mu A + mu B) * c
      = (A * mu A - B * mu B) * (A - B) + (mu A + mu B) * (A * B - c) := by ring
  rw [hsplit]
  rcases eq_or_ne A B with h | h
  · subst h
    have hApos : 0 < A := by
      by_contra hn
      have hA0 : A = 0 := le_antisymm (not_lt.mp hn) hA
      subst hA0
      have : c = 0 := by simpa using hc
      subst this; simp at hdiff
    have hm : 0 < mu A := by unfold mu; positivity
    have hlt : c < A * A := by nlinarith
    have : 0 < (mu A + mu A) * (A * A - c) := mul_pos (by linarith) (by linarith)
    simp; linarith
  · have h1 := flux_scalar_strict A B hA hB h
    have h2 : 0 ≤ (mu A + mu B) * (A * B - c) := mul_nonneg (by linarith) (by linarith)
    linarith

/-- 4. both limits of the law: g >= g_N, g^2 >= g_N a0 (deep side), g <= g_N + sqrt(g_N a0) -/
theorem law_bounds (g gN a0 : ℝ) (ha : 0 < a0) (hN : 0 ≤ gN) (hg : 0 ≤ g) (hlaw : g ^ 2 = gN * (a0 + g)) :
    gN ≤ g ∧ gN * a0 ≤ g ^ 2 ∧ g ≤ gN + Real.sqrt (gN * a0) := by
  have hs0 : 0 ≤ Real.sqrt (gN * a0) := Real.sqrt_nonneg _
  have hs2 : Real.sqrt (gN * a0) ^ 2 = gN * a0 := Real.sq_sqrt (by positivity)
  refine ⟨?_, ?_, ?_⟩
  · by_contra h
    push_neg at h
    nlinarith [mul_nonneg hN ha.le]
  · nlinarith [mul_nonneg hN hg]
  · by_contra h
    push_neg at h
    nlinarith [mul_nonneg hN hs0]

/-- 5. the line of sight: a_los = D . n changes sign with n, and is 0 at the Sun (D = 0) -/
theorem los_sign (D1 D2 D3 n1 n2 n3 : ℝ) :
    D1 * (-n1) + D2 * (-n2) + D3 * (-n3) = -(D1 * n1 + D2 * n2 + D3 * n3) := by ring

theorem los_at_sun (g1 g2 g3 n1 n2 n3 : ℝ) :
    (g1 - g1) * n1 + (g2 - g2) * n2 + (g3 - g3) * n3 = 0 := by ring

/-- 6. a round cold cloud pulls along the radius: Delta g_z / Delta g_R = z/R; at (8.122, 1.1) kpc that is 0.135.. -/
theorem round_ratio (f R z r : ℝ) (hf : f ≠ 0) (hR : R ≠ 0) (hr : r ≠ 0) :
    (f * z / r) / (f * R / r) = z / R := by
  field_simp

theorem round_ratio_sun : (0.135 : ℝ) < 1.1 / 8.122 ∧ 1.1 / 8.122 < (0.136 : ℝ) := by
  constructor <;> norm_num

/-- 7. the split used in the tables: total = Newton of the baryons + the calm charge's pull, component by component -/
theorem split (gT gN : ℝ) : gT = gN + (gN - gT) := by ring

end ODF1

#print axioms ODF1.law_inversion
#print axioms ODF1.calm_pull
#print axioms ODF1.flux_scalar_strict
#print axioms ODF1.flux_monotone
#print axioms ODF1.flux_monotone_strict
#print axioms ODF1.law_bounds
#print axioms ODF1.los_sign
#print axioms ODF1.los_at_sun
#print axioms ODF1.round_ratio
#print axioms ODF1.round_ratio_sun
#print axioms ODF1.split
