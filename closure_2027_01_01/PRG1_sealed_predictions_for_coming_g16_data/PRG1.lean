import Mathlib

/-!
# PRG1: algebra behind the sealed G16 predictions and the proposed minimum-power line

Information only. kappa = 1/2, 5.41 and L* are FITTED. Footings never pooled: nothing here depends on a0.
Lean certifies that the conclusions follow from the premises, not the premises, and not any number of the tables.

* `los_linear`, `los_at_sun`: the projection a_los = [g(X) - g(Sun)] . n is linear in the field (so a gap between two
  models is the projection of their field difference) and is 0 when the pulsar sits at the Sun.
* `parallax_band`: with 0 < sigma < p, 1/(p + sigma) < 1/p < 1/(p - sigma) (the distance band of criteria section 3).
* `slab_identity`: with no radial term, 4 pi G Sigma = 2 K_z, i.e. Sigma(<z) = K_z/(2 pi G) (criteria section 5).
* `forecast_10yr`, `forecast_5yr`: (10/20)^2 sqrt(10/20) < 0.18 and (10/15)^2 sqrt(10/15) < 0.37 (section 7).
* `shk_term_falls`: the proper-motion term's distance error v^2/d f falls with distance d.
* `power_grows`: adding a datum never lowers the noncentrality sum.
* `min_gap_le`: the gap taken as a minimum over rows is at most each row's gap.
* `band_blocks`: if the distance half-band is at least the gap, no measurement error lets the datum count (PL1).
* `needed_suffices`: a measurement error below sqrt(gap^2 - band^2) makes the datum count (PL1).
-/

namespace PRG1

/-- projection is linear in the field difference -/
theorem los_linear (a1 a2 a3 b1 b2 b3 n1 n2 n3 : ℝ) :
    (a1 - b1) * n1 + (a2 - b2) * n2 + (a3 - b3) * n3
      = (a1 * n1 + a2 * n2 + a3 * n3) - (b1 * n1 + b2 * n2 + b3 * n3) := by
  ring

/-- a pulsar at the Sun: the field difference vanishes, so a_los = 0 -/
theorem los_at_sun (g1 g2 g3 n1 n2 n3 : ℝ) :
    (g1 - g1) * n1 + (g2 - g2) * n2 + (g3 - g3) * n3 = 0 := by
  ring

/-- the parallax distance band -/
theorem parallax_band (p s : ℝ) (hs : 0 < s) (hsp : s < p) :
    1 / (p + s) < 1 / p ∧ 1 / p < 1 / (p - s) := by
  have hp : 0 < p := by linarith
  have hps : 0 < p - s := by linarith
  constructor
  · exact one_div_lt_one_div_of_lt hp (by linarith)
  · exact one_div_lt_one_div_of_lt hps (by linarith)

/-- with no radial term the surface density equals K_z/(2 pi G) -/
theorem slab_identity (G Sig K I : ℝ) (hG : 0 < G) (hI : I = 0)
    (hpois : 4 * Real.pi * G * Sig = 2 * K - I) :
    Sig = K / (2 * Real.pi * G) := by
  have hpi : 0 < Real.pi := Real.pi_pos
  rw [hI, sub_zero] at hpois
  field_simp
  linarith

lemma sqrt_half_lt : Real.sqrt (1 / 2 : ℝ) < 0.71 := by
  rw [Real.sqrt_lt' (by norm_num)]; norm_num

lemma sqrt_twothirds_lt : Real.sqrt (2 / 3 : ℝ) < 0.82 := by
  rw [Real.sqrt_lt' (by norm_num)]; norm_num

/-- the 10-year forecast factor of an orbital error, (T0/(T0+10))^2.5 with T0 = 10 -/
theorem forecast_10yr : (10 / 20 : ℝ) ^ 2 * Real.sqrt (10 / 20) < 0.18 := by
  have h : (10 / 20 : ℝ) = 1 / 2 := by norm_num
  rw [h]; have := sqrt_half_lt; nlinarith [Real.sqrt_nonneg (1 / 2 : ℝ)]

/-- the 5-year factor, (10/15)^2.5 -/
theorem forecast_5yr : (10 / 15 : ℝ) ^ 2 * Real.sqrt (10 / 15) < 0.37 := by
  have h : (10 / 15 : ℝ) = 2 / 3 := by norm_num
  rw [h]; have := sqrt_twothirds_lt; nlinarith [Real.sqrt_nonneg (2 / 3 : ℝ)]

/-- the proper-motion term's error from the distance, v^2/d f, falls as d grows -/
theorem shk_term_falls (v f d1 d2 : ℝ) (hv : 0 < v) (hf : 0 < f) (h1 : 0 < d1) (h12 : d1 < d2) :
    v ^ 2 / d2 * f < v ^ 2 / d1 * f := by
  have hv2 : 0 < v ^ 2 := by positivity
  have : v ^ 2 / d2 < v ^ 2 / d1 := div_lt_div_of_pos_left hv2 h1 h12
  exact mul_lt_mul_of_pos_right this hf

/-- one more datum never lowers the noncentrality -/
theorem power_grows (lam D s : ℝ) (hs : s ≠ 0) : lam ≤ lam + (D / s) ^ 2 := by
  nlinarith [sq_nonneg (D / s)]

/-- the minimum over rows is at most each row's gap -/
theorem min_gap_le (g1 g2 g3 g4 : ℝ) :
    min (min g1 g2) (min g3 g4) ≤ g1 ∧ min (min g1 g2) (min g3 g4) ≤ g4 := by
  constructor
  · exact le_trans (min_le_left _ _) (min_le_left _ _)
  · exact le_trans (min_le_right _ _) (min_le_right _ _)

/-- PL1: if the half-band reaches the gap, no measurement error lets the datum count -/
theorem band_blocks (sm sb gap : ℝ) (hg : 0 ≤ gap) (hb : gap ≤ sb) :
    ¬ (sm ^ 2 + sb ^ 2 < gap ^ 2) := by
  intro h; nlinarith [sq_nonneg sm]

/-- PL1: a measurement error below sqrt(gap^2 - band^2) makes the datum count -/
theorem needed_suffices (sm sb gap : ℝ) (hm : 0 ≤ sm) (hbg : sb ^ 2 ≤ gap ^ 2)
    (h : sm < Real.sqrt (gap ^ 2 - sb ^ 2)) : sm ^ 2 + sb ^ 2 < gap ^ 2 := by
  have h0 : 0 ≤ gap ^ 2 - sb ^ 2 := by linarith
  have h2 : sm ^ 2 < gap ^ 2 - sb ^ 2 := by
    have := Real.lt_sqrt hm |>.mp h
    linarith
  linarith

end PRG1

#print axioms PRG1.los_linear
#print axioms PRG1.los_at_sun
#print axioms PRG1.parallax_band
#print axioms PRG1.slab_identity
#print axioms PRG1.forecast_10yr
#print axioms PRG1.forecast_5yr
#print axioms PRG1.shk_term_falls
#print axioms PRG1.power_grows
#print axioms PRG1.min_gap_le
#print axioms PRG1.band_blocks
#print axioms PRG1.needed_suffices
