/-
NWT2: a galaxy moving through form B's clock. The logical core only; premises are the weak-field clock equation
Dv/Dt = -grad phi + grad chi (V3_FULL_PICTURE lines 53 to 56), read along one radius, and the numbers printed by nwt2.py.
Build: cd fable_independent_2026/lean_2026 && lake env lean <this file>
-/
import Mathlib

namespace NWT2

/-- held clock (mu_K = 0): the outward hold gq/(1 - gq/a0) balances baryons and charge exactly when g = gN + gq obeys the law -/
theorem hold_iff_law {gN gq a0 : ℝ} (ha : 0 < a0) (hq : 0 ≤ gq) (hlt : gq < a0) (hN : 0 < gN) :
    (-gN - gq + gq / (1 - gq / a0) = 0) ↔ (gN + gq) ^ 2 / (a0 + (gN + gq)) = gN := by
  have h1 : a0 - gq ≠ 0 := by linarith
  have h2 : a0 + (gN + gq) ≠ 0 := by positivity
  have h3 : gq / (1 - gq / a0) = gq * a0 / (a0 - gq) := by
    have : 1 - gq / a0 = (a0 - gq) / a0 := by field_simp
    rw [this, div_div_eq_mul_div]
  rw [h3, div_eq_iff h2]
  constructor
  · intro h
    have : (-gN - gq) * (a0 - gq) + gq * a0 = 0 := by
      have := congrArg (· * (a0 - gq)) h
      simp only [add_mul, zero_mul, div_mul_cancel₀ _ h1] at this
      linarith
    nlinarith
  · intro h
    have e : (-gN - gq) * (a0 - gq) + gq * a0 = 0 := by nlinarith
    have : -gN - gq + gq * a0 / (a0 - gq) = ((-gN - gq) * (a0 - gq) + gq * a0) / (a0 - gq) := by field_simp
    rw [this, e, zero_div]

/-- pressureless clock (the adopted stiffness): a clock that stays at rest feels no pull, so it cannot stand where g > 0 -/
theorem no_rest_without_hold {v : ℝ → ℝ} {g : ℝ} (hg : 0 < g) (hrest : ∀ t, v t = 0) :
    ¬ ∀ t, HasDerivAt v (-g) t := by
  intro h
  have hv : v = fun _ => (0 : ℝ) := funext hrest
  have h0 := h 0
  rw [hv] at h0
  have := h0.unique (hasDerivAt_const (0 : ℝ) (0 : ℝ))
  linarith

/-- the galaxy and a falling clock at one place obey the same equation, so a times their speed difference is constant -/
theorem same_fall {a vg vc g H : ℝ → ℝ} (ha : ∀ t, HasDerivAt a (H t * a t) t)
    (hg : ∀ t, HasDerivAt vg (g t - H t * vg t) t) (hc : ∀ t, HasDerivAt vc (g t - H t * vc t) t) (t : ℝ) :
    HasDerivAt (fun s => a s * (vg s - vc s)) 0 t := by
  have h : HasDerivAt (fun s => a s * (vg s - vc s))
      (H t * a t * (vg t - vc t) + a t * ((g t - H t * vg t) - (g t - H t * vc t))) t := (ha t).mul ((hg t).sub (hc t))
  exact h.congr_deriv (by ring)

/-- the wind stops where the escape speed beats it: r <= 2GM/w^2 iff w^2 r <= 2GM -/
theorem capture_iff {GM w r : ℝ} (hw : 0 < w) : r ≤ 2 * GM / w ^ 2 ↔ w ^ 2 * r ≤ 2 * GM := by
  rw [le_div_iff₀ (by positivity), mul_comm]

/-- log M_b 10.75, 84th percentile local speed 70.9 km/s, baryons and share: the capture radius exceeds R_3 = 93.9 kpc -/
theorem capture_covers_R3 : (93.9 : ℝ) < 2 * (4.30091e-6 * 6.41 * 5.62e10) / 70.9 ^ 2 := by norm_num

/-- the same with the cosmic-frame 84th percentile, 706.9 km/s: it does not reach 10 kpc -/
theorem capture_cmb_small : 2 * (4.30091e-6 * 6.41 * 5.63e10) / 706.9 ^ 2 < (10 : ℝ) := by norm_num

inductive Word | kept | lost | partly | notEvaluable
deriving DecidableEq

/-- CANDIDATES section 4: without the law at rest no word about motion is issued -/
def laneWord (ka1 : Bool) (w : Word) : Word := if ka1 then w else Word.notEvaluable

theorem no_word_without_rest (w : Word) : laneWord false w = Word.notEvaluable := by simp [laneWord]

end NWT2

#print axioms NWT2.hold_iff_law
#print axioms NWT2.no_rest_without_hold
#print axioms NWT2.same_fall
#print axioms NWT2.capture_iff
#print axioms NWT2.capture_covers_R3
#print axioms NWT2.capture_cmb_small
#print axioms NWT2.no_word_without_rest
