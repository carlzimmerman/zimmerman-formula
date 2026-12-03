import Mathlib.Tactic

namespace PolarizationRays

/-- Squared principal coefficients of the odd polarization dispersion. The
    coordinate axis called parallel is the background polarization direction. -/
theorem oddCoefficients {j u : ℝ} (hj : 0 < j) :
    let d := 1+j+j*u^2/2
    0 < j/d ∧ j/d ≤ j*(1+u^2/2)/d ∧ j*(1+u^2/2)/d < 1 := by
  dsimp
  have hd : 0 < 1+j+j*u^2/2 := by positivity
  refine ⟨div_pos hj hd, (div_le_div_iff_of_pos_right hd).2 ?_, (div_lt_one hd).2 ?_⟩
  · nlinarith [mul_nonneg hj.le (sq_nonneg u)]
  · ring_nf
    linarith

/-- For an ellipsoidal characteristic shell, the parallel coefficient also
    bounds the squared norm of its group velocity. The transverse plane has
    been rotated to the single nonnegative transverse wavenumber magnitude. -/
theorem raySpeed {A B p q w : ℝ} (hb : 0 < B) (hba : B ≤ A) (ha : A < 1)
    (hw : w ≠ 0) (hs : w^2=A*p^2+B*q^2) :
    (A*p/w)^2+(B*q/w)^2 < 1 := by
  have hd : 0 < w^2 := sq_pos_of_ne_zero hw
  have hk : (A*p)^2+(B*q)^2 ≤ A*w^2 := by
    rw [hs]
    nlinarith only [mul_nonneg (mul_nonneg hb.le (sub_nonneg.mpr hba)) (sq_nonneg q)]
  rw [div_pow, div_pow, ← add_div, div_lt_one hd]
  exact lt_of_le_of_lt hk (by simpa only [one_mul] using mul_lt_mul_of_pos_right ha hd)

/-- Young's inequality used for the compressional part of the full pencil. -/
theorem compressionCost (q u z : ℝ) :
    (q+2*u*z)^2 ≤ (5/4 : ℝ)*q^2+20*u^2*z^2 := by
  nlinarith only [sq_nonneg (q-8*u*z)]

/-- Sufficient numerical margins for the sign of the full time-cone estimate.
    U here is the *squared* norm, so no square root enters the bounds. -/
theorem activeMargins {U g : ℝ} (hu : 0 ≤ U) (hU : U ≤ 4/10^18)
    (hg : 0 < g) (hG : g ≤ 682/1000) :
    1/(1+U/2) > (5/4 : ℝ)*g ∧ 8 > 20*g*U ∧ (1/10 : ℝ)*U < 1/10^8 := by
  have hd : 0 < 1+U/2 := by linarith
  have prod := mul_le_mul hG hU hu (by norm_num : (0:ℝ) ≤ 682/1000)
  constructor
  · apply (lt_div_iff₀ hd).2
    nlinarith only [hG,prod]
  · constructor <;> nlinarith only [prod,hU]

#print axioms oddCoefficients
#print axioms raySpeed
#print axioms compressionCost
#print axioms activeMargins
end PolarizationRays
