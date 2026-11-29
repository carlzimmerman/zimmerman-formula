/-
SLP1 algebra certificate. Lane: a dust stiffness keyed on the slip gamma_rel = -u.n of the two frames,
folder closure_2026_11_29/SLP1_slip_keyed_dust_stiffness. Written 2026-11-29 with the lane.
It certifies only algebraic steps the lane uses; not the physics, and no number, label or verdict beyond the
W1 ratios, which are fixed by the frozen inputs.
  rest_lemma: gamma_rel = cosh (a - b) >= 1 for frame rapidity a and dust rapidity b (T1 a).
  Hzz_form: with E = exp(etan) > 0, the frame's mass entry of slp1_derive.py,
     q^2 (E^4 f2 + 2 E^3 f1 - 2 E^2 f2 + 2 E f1 + f2)/(8 E^2), equals q^2/2 (f1 cosh etan + f2 sinh^2 etan)
     written with cosh = (E + 1/E)/2, sinh = (E - 1/E)/2.
  Hzz_static_stable_iff: at etan = 0 (E = 1) the entry is f1 q^2/2, and for q /= 0 it is <= 0 iff f1 <= 0
     (a softening key gives the frame a positive restoring potential at rest).
  W1_ratios: 8.89e6 / 1.00, / 7.08, / 0.77, / 5.62 all exceed 1 (T1 word STANDING DUST FAILS W1 on both footings).
  K1_calibration: with R = (h - l)/l - 1 and l > 0, h > 2 l: l + (h - l)/(1 + R) = 2 l (the key reaches 2 mu_lo^2 at x_e).
kappa = 1/2 and 5.41 FITTED; not theory closed. Adopts nothing.
MUTATE twin: the stability sign is flipped (f1 >= 0); this file must FAIL to compile.
Cold dark energy is a gravitating field component, never a particle.
-/
import Mathlib

theorem rest_lemma (a b : ℝ) : 1 ≤ Real.cosh (a - b) := Real.one_le_cosh _

theorem Hzz_form (E q f1 f2 : ℝ) (hE : 0 < E) :
    q^2 * (E^4*f2 + 2*E^3*f1 - 2*E^2*f2 + 2*E*f1 + f2) / (8*E^2)
      = q^2/2 * (f1 * ((E + 1/E)/2) + f2 * ((E - 1/E)/2)^2) := by
  have : E ≠ 0 := ne_of_gt hE
  field_simp
  ring

theorem Hzz_static_value (q f1 f2 : ℝ) :
    q^2 * ((1:ℝ)^4*f2 + 2*1^3*f1 - 2*1^2*f2 + 2*1*f1 + f2) / (8*1^2) = f1 * q^2 / 2 := by
  ring

theorem Hzz_static_stable_iff (q f1 : ℝ) (hq : q ≠ 0) : f1 * q^2 / 2 ≤ 0 ↔ 0 ≤ f1 := by
  have hq2 : 0 < q^2 := by positivity
  constructor
  · intro h
    by_contra hf
    push_neg at hf
    have : 0 < f1 * q^2 / 2 := by positivity
    linarith
  · intro h
    have : f1 * q^2 ≤ 0 := mul_nonpos_of_nonpos_of_nonneg h (le_of_lt hq2)
    linarith

theorem W1_ratios :
    (1:ℝ) < 8.89e6 / 1.00 ∧ (1:ℝ) < 8.89e6 / 7.08 ∧ (1:ℝ) < 8.89e6 / 0.77 ∧ (1:ℝ) < 8.89e6 / 5.62 := by
  norm_num

theorem K1_calibration (h l : ℝ) (hl : 0 < l) (hh : 2*l < h) :
    l + (h - l) / (1 + ((h - l)/l - 1)) = 2*l := by
  have hne : l ≠ 0 := ne_of_gt hl
  have hhl : h - l ≠ 0 := by linarith
  have : 1 + ((h - l)/l - 1) = (h - l)/l := by ring
  rw [this]
  field_simp
  ring
