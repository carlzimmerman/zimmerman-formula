/- SXP1 SIZE. Units c = 1, K = 1 unless named. Information only; proves nothing about kappa's value. -/
import Mathlib
namespace SXP1SIZE
noncomputable def w (x : ℝ) : ℝ := -x - Real.log (1 - x)
/-- energy with a rest term -/
noncomputable def E (s A p : ℝ) : ℝ := A ^ 2 * (w (p / A) + s)

/-- In the vacuum's own unit B = A sqrt s, the number s stands only inside the law. -/
theorem rescale (s B p : ℝ) (hs : 0 < s) (hB : 0 < B) :
    E s (B / Real.sqrt s) p = B ^ 2 * (1 + w (Real.sqrt s * p / B) / s) := by
  have h1 : Real.sqrt s ≠ 0 := (Real.sqrt_pos.mpr hs).ne'
  have h2 : Real.sqrt s ^ 2 = s := Real.sq_sqrt hs.le
  have h3 : p / (B / Real.sqrt s) = Real.sqrt s * p / B := by field_simp
  unfold E
  rw [h3, div_pow, h2]
  field_simp
  ring

/-- Empty space: every s and every B give the same energy B^2. -/
theorem empty_blind (s B : ℝ) (hs : 0 < s) (hB : 0 < B) :
    E s (B / Real.sqrt s) 0 = B ^ 2 := by
  rw [rescale s B 0 hs hB]; simp [w]

/-- Four-sphere: A times the flux, 2 s A^2 V4 / K with V4 = 8 pi^2/(3 H^4), 3 H^2 = 2 s A^2, holds H alone. -/
theorem flux_blind (s A H K : ℝ) (hH : 0 < H) (hK : 0 < K) (h : 3 * H ^ 2 = 2 * s * A ^ 2) :
    2 * s * A ^ 2 / K * (8 * Real.pi ^ 2 / (3 * H ^ 4)) = 8 * Real.pi ^ 2 / (K * H ^ 2) := by
  rw [← h]; field_simp

/-- G carried by a field f, V = lam A^2 f^2 + al f^4: a steady f in empty space (f V_f = 4 V) forces lam = 0. -/
theorem steady_G (lam al A f : ℝ) (hA : 0 < A) (hf : 0 < f)
    (h : f * (2 * lam * A ^ 2 * f + 4 * al * f ^ 3) = 4 * (lam * A ^ 2 * f ^ 2 + al * f ^ 4)) : lam = 0 := by
  have h1 : lam * (A ^ 2 * f ^ 2) = 0 := by linarith
  rcases mul_eq_zero.mp h1 with h2 | h2
  · exact h2
  · exact absurd h2 (by positivity)

/-- Slow weak fields: mu H-units. With mu = m A and 3 H^2 = 2 s A^2 the one number is mu A / H^2 = 3 m/(2 s). -/
theorem slow_number (s m A H : ℝ) (hs : 0 < s) (hA : 0 < A) (hH : 0 < H) (h : 3 * H ^ 2 = 2 * s * A ^ 2) :
    (m * A) * A / H ^ 2 = 3 * m / (2 * s) := by
  have h' : H ^ 2 = 2 * s * A ^ 2 / 3 := by linarith
  rw [h']; field_simp

#print axioms rescale
#print axioms empty_blind
#print axioms flux_blind
#print axioms steady_G
#print axioms slow_number
end SXP1SIZE
