import Mathlib

/-!
# SQR1: which length a stiffness of calm charge may carry

T1. A length that is a function of (G, a0, M) alone and obeys the three unit scalings (length, time, mass) is
    f(1,1,1) * sqrt(G M / a0): the MOND radius, up to one constant.
T2. With the length and mass scalings only, it is not fixed.
T3. An identity, not a derivation: v^4 = G M a gives v^2 / a = sqrt(G M / a).
T4. A logarithmic potential measured from a far end is never flat over a factor 2 in radius.

Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
-/

namespace SQR1

/-- the three unit scalings: lengths by l, masses by m, times by t; G ~ L^3 M^-1 T^-2, a ~ L T^-2, M ~ M, f ~ L -/
def Scales (f : ℝ → ℝ → ℝ → ℝ) : Prop :=
  ∀ G a M l m t : ℝ, 0 < G → 0 < a → 0 < M → 0 < l → 0 < m → 0 < t →
    f (l ^ 3 / m / t ^ 2 * G) (l / t ^ 2 * a) (m * M) = l * f G a M

/-- only lengths and masses scaled (times fixed) -/
def ScalesLM (f : ℝ → ℝ → ℝ → ℝ) : Prop :=
  ∀ G a M l m : ℝ, 0 < G → 0 < a → 0 < M → 0 < l → 0 < m →
    f (l ^ 3 / m * G) (l * a) (m * M) = l * f G a M

/-- **T1.** -/
theorem length_is_mond_radius (f : ℝ → ℝ → ℝ → ℝ) (hf : Scales f) {G a M : ℝ}
    (hG : 0 < G) (ha : 0 < a) (hM : 0 < M) : f G a M = f 1 1 1 * Real.sqrt (G * M / a) := by
  set l := Real.sqrt (a / (G * M)) with hldef
  have hl : 0 < l := Real.sqrt_pos.2 (by positivity)
  have hl2 : l ^ 2 = a / (G * M) := Real.sq_sqrt (by positivity)
  set t := Real.sqrt (l * a) with htdef
  have ht : 0 < t := Real.sqrt_pos.2 (by positivity)
  have ht2 : t ^ 2 = l * a := Real.sq_sqrt (by positivity)
  have e1 : l ^ 3 / (1 / M) / t ^ 2 * G = 1 := by
    rw [ht2]
    have : l ^ 3 / (1 / M) / (l * a) * G = l ^ 2 * (G * M) / a := by
      field_simp
    rw [this, hl2]
    field_simp
  have e2 : l / t ^ 2 * a = 1 := by
    rw [ht2]; field_simp
  have e3 : 1 / M * M = 1 := by field_simp
  have h := hf G a M l (1 / M) t hG ha hM hl (by positivity) ht
  rw [e1, e2, e3] at h
  have hs : Real.sqrt (G * M / a) = l⁻¹ := by
    rw [hldef, ← Real.sqrt_inv, inv_div]
  rw [hs, h]
  field_simp

/-- the function of T2: the MOND radius times (G M / a^3), which no time-free scaling can see -/
noncomputable def f0 (G a M : ℝ) : ℝ := Real.sqrt (G * M / a) * (G * M / a ^ 3)

theorem f0_scalesLM : ScalesLM f0 := by
  intro G a M l m hG ha hM hl hm
  unfold f0
  have h1 : l ^ 3 / m * G * (m * M) / (l * a) = l ^ 2 * (G * M / a) := by
    field_simp
  have h2 : l ^ 3 / m * G * (m * M) / (l * a) ^ 3 = G * M / a ^ 3 := by
    field_simp
  rw [h1, h2, Real.sqrt_mul (by positivity), Real.sqrt_sq hl.le]
  ring

/-- **T2.** Without the time scaling the length is not fixed by (G, a0, M). -/
theorem not_fixed_without_time :
    ∃ f : ℝ → ℝ → ℝ → ℝ, ScalesLM f ∧ f 2 1 1 ≠ f 1 1 1 * Real.sqrt (2 * 1 / 1) := by
  refine ⟨f0, f0_scalesLM, ?_⟩
  unfold f0
  have h2 : (0 : ℝ) < Real.sqrt 2 := Real.sqrt_pos.2 (by norm_num)
  norm_num

/-- **T3** (an identity). -/
theorem deep_identity {v G M a : ℝ} (hv : 0 < v) (ha : 0 < a)
    (h : v ^ 4 = G * M * a) : v ^ 2 / a = Real.sqrt (G * M / a) := by
  symm
  rw [Real.sqrt_eq_iff_mul_self_eq_of_pos (by positivity)]
  field_simp
  nlinarith [h]

/-- **T4.** -/
theorem log_reference_not_flat {r R : ℝ} (hr : 0 < r) (h : 2 * r < R) :
    1 < Real.log (R / r) / Real.log (R / (2 * r)) := by
  have hR : 0 < R := by linarith
  have h1 : 1 < R / (2 * r) := by rw [lt_div_iff₀ (by positivity)]; linarith
  have hpos : 0 < Real.log (R / (2 * r)) := Real.log_pos h1
  have hsplit : Real.log (R / r) = Real.log (R / (2 * r)) + Real.log 2 := by
    rw [← Real.log_mul (by positivity) (by norm_num)]
    congr 1
    field_simp
  rw [one_lt_div hpos, hsplit]
  have : 0 < Real.log 2 := Real.log_pos (by norm_num)
  linarith

end SQR1

#print axioms SQR1.length_is_mond_radius
#print axioms SQR1.f0_scalesLM
#print axioms SQR1.not_fixed_without_time
#print axioms SQR1.deep_identity
#print axioms SQR1.log_reference_not_flat
