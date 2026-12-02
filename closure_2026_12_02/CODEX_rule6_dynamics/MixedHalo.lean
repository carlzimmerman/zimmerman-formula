import Mathlib

namespace MixedHalo
open Set

/-! Geometric quantities are in units c=1. The exterior radial conservation
and on-shell constitutive identities underlying the hypotheses are derived
in mixed_stationary/RESULT.md. -/

private noncomputable def legendreRemainder (x : ℝ) := 1 / x - x + 2 * Real.log x

private theorem remainder_deriv (x : ℝ) (hx : 0 < x) :
    HasDerivAt legendreRemainder (-((x - 1)^2) / x^2) x := by
  have h := (((hasDerivAt_const x (1 : ℝ)).div (hasDerivAt_id x) hx.ne').sub
    (hasDerivAt_id x)).add ((Real.hasDerivAt_log hx.ne').const_mul 2)
  apply h.congr_deriv
  simp only [id_eq]
  field_simp
  ring

/-- The exact logarithmic Legendre law obeys d >= 2W on the whole physical
sub-saturation interval, including the limit of zero polarization. -/
theorem twice_legendre (t : ℝ) (ht : 0 ≤ t) (ht1 : t < 1) :
    2 * (-t - Real.log (1 - t)) ≤ t^2 / (1 - t) := by
  have hm : AntitoneOn legendreRemainder (Ioi 0) := by
    apply antitoneOn_of_deriv_nonpos (convex_Ioi 0)
    · intro x hx
      exact (remainder_deriv x hx).continuousAt.continuousWithinAt
    · intro x hx
      exact (remainder_deriv x (interior_subset hx)).differentiableAt.differentiableWithinAt
    · intro x hx
      rw [(remainder_deriv x (interior_subset hx)).deriv]
      exact div_nonpos_of_nonpos_of_nonneg (neg_nonpos.mpr (sq_nonneg _)) (sq_nonneg _)
  have hx : 0 < 1-t := by linarith
  have hh := hm (show 1-t ∈ Ioi 0 from hx) (show (1:ℝ) ∈ Ioi 0 by norm_num)
    (show 1-t ≤ 1 by linarith)
  simp [legendreRemainder] at hh
  have hi : t^2 / (1-t) = 1/(1-t) - 1 - t := by field_simp; ring
  rw [hi]
  rw [one_div]
  linarith

/-- The tangent bound for any convex radial energy that vanishes at zero. -/
theorem convex_force_energy (W : ℝ → ℝ) (p : ℝ) (hp : 0 < p)
    (hz : W 0 = 0) (hc : ConvexOn ℝ (Icc 0 p) W)
    (hd : DifferentiableAt ℝ W p) : W p ≤ p * deriv W p := by
  have hs := hc.slope_le_deriv (show 0 ∈ Icc 0 p from ⟨le_rfl,hp.le⟩)
    (show p ∈ Icc 0 p from ⟨hp.le,le_rfl⟩) hp hd
  rw [slope_def_field, hz, sub_zero, sub_zero] at hs
  simpa [mul_comm] using (div_le_iff₀ hp).mp hs

/-- The radial conservation law in a stationary tilted clock enforces a
logarithmic density slope at least four wherever its energy is positive. -/
theorem tilted_slope (e de r d W : ℝ) (he : 0 < e)
    (hwork : e ≤ W) (hleg : 2*W ≤ d) (hcons : r*de = -2*d) :
    4 ≤ -(r * de) / e := by
  apply (le_div_iff₀ he).2
  linarith

/-- Even the weaker bound from convexity alone excludes a positive-energy
profile of logarithmic slope strictly below two on a tilted interval. -/
theorem convex_tilt_excludes_shallow (e de r d W : ℝ)
    (hwork : e ≤ W) (hconvex : W ≤ d) (hcons : r*de = -2*d)
    (hprofile : - (r*de) < 2*e) : False := by linarith

/-- The exact inner law's energy shape is proportional to
1/(r sqrt(r²+B)), B>0. Its logarithmic slope is strictly below two. -/
theorem inner_law_shallow (r B : ℝ) (hr : 0 < r) (hB : 0 < B) :
    deriv (fun x => Real.log x + (1/2 : ℝ)*Real.log (x^2+B)) r * r < 2 := by
  have harg : 0 < r^2 + B := by positivity
  have hsq := (hasDerivAt_pow 2 r).add_const B
  have hh := (Real.hasDerivAt_log hr.ne').add
    (((Real.hasDerivAt_log harg.ne').comp r hsq).const_mul (1/2 : ℝ))
  change HasDerivAt (fun x : ℝ => Real.log x + (1/2 : ℝ)*Real.log (x^2+B)) _ r at hh
  rw [show deriv (fun x => Real.log x + (1/2 : ℝ)*Real.log (x^2+B)) r =
    r⁻¹ + (1/2 : ℝ)*((r^2+B)⁻¹ * (2 * r)) by simpa using hh.deriv]
  field_simp
  nlinarith [mul_pos hr hB]

/-- Radial conservation in a tilted phase makes r^4 e nonincreasing.
This version takes the local stress bound directly from the field law. -/
theorem radial_energy_monotone {a b : ℝ} (ha : 0 < a) (e : ℝ → ℝ)
    (hder : ∀ r ∈ Icc a b, DifferentiableAt ℝ e r)
    (hslope : ∀ r ∈ Icc a b, 4*e r + r * deriv e r ≤ 0) :
    AntitoneOn (fun r => r^4 * e r) (Icc a b) := by
  have hprod (r : ℝ) (hr : r ∈ Icc a b) :
      HasDerivAt (fun x => x^4 * e x) (r^3 * (4*e r + r * deriv e r)) r := by
    apply ((hasDerivAt_pow 4 r).mul (hder r hr).hasDerivAt).congr_deriv
    norm_num
    ring
  apply antitoneOn_of_deriv_nonpos (convex_Icc a b)
  · exact fun r hr => (hprod r hr).continuousAt.continuousWithinAt
  · exact fun r hr => (hprod r (interior_subset hr)).differentiableAt.differentiableWithinAt
  · intro r hr
    have hi := interior_subset hr
    have hpos : 0 < r := lt_of_lt_of_le ha hi.1
    rw [(hprod r hi).deriv]
    exact mul_nonpos_of_nonneg_of_nonpos (by positivity) (hslope r hi)

/-- In a vacuum annulus outside a compact source with zero cosmological
constant, a flat circular-speed curve and a positive tilted phase can
coexist for less than one half in log radius. Evolve the metric exactly. -/
theorem flat_rotation_width (s width yin yout : ℝ) (hs : 0 < s)
    (hsteep : 1 ≤ (1+s)*yin) (hpos : yout < 1)
    (hevol : yout = Real.exp (2*s*width)*yin) : width < 1/2 := by
  have hexp : Real.exp (2*s*width) < 1+s := by
    have hpositive : 0 < 1+s := by linarith
    have he := mul_lt_mul_of_pos_left hpos hpositive
    rw [hevol] at he
    have hb := mul_le_mul_of_nonneg_left hsteep (Real.exp_pos (2*s*width)).le
    nlinarith
  have hlog := Real.strictMonoOn_log (Real.exp_pos _) (show 0 < 1+s by linarith) hexp
  rw [Real.log_exp] at hlog
  have ht := Real.log_lt_sub_one_of_pos (show 0 < 1+s by linarith)
    (show 1+s ≠ 1 by linarith)
  by_contra! hw
  nlinarith [mul_nonneg hs.le (sub_nonneg.mpr hw)]

/-- With an isotropic hydrostatic gas, the propagated rotation-curve gap
is affine in the outer pressure/energy ratio eta. Strict exclusion at
both endpoints extends to the whole dominant-energy interval. -/
theorem hydrostatic_pressure_interval (eta gap gap0 gap1 : ℝ)
    (h0 : 0 < gap0) (h1 : 0 < gap1) (hl : 0 ≤ eta) (hu : eta ≤ 1)
    (hgap : gap = (1-eta)*gap0 + eta*gap1) : 0 < gap := by
  rw [hgap]
  rcases eq_or_lt_of_le hl with h | h
  · simp [← h, h0]
  · exact add_pos_of_nonneg_of_pos (mul_nonneg (sub_nonneg.mpr hu) h0.le)
      (mul_pos h h1)

/-- An upper bound on the adiabatic slope in log-charge space sets an
upper bound on the gravitational redshift sustained by an aligned clock. -/
theorem log_charge_budget (l u cap : ℝ) (h : ℝ → ℝ) (hlu : l ≤ u)
    (hcont : ContinuousOn h (Icc l u))
    (hder : DifferentiableOn ℝ h (interior (Icc l u)))
    (hcap : ∀ x ∈ interior (Icc l u), deriv h x ≤ cap) :
    h u - h l ≤ cap * (u - l) := by
  exact (convex_Icc l u).image_sub_le_mul_sub_of_deriv_le hcont hder hcap l
    ⟨le_rfl, hlu⟩ u ⟨hlu, le_rfl⟩ hlu

/-- With I=K'(Q), dQ/dI=1/K'' and M²=Q² K''/2, the change
of -1/Q with charge is precisely 1/(2 M²). -/
theorem inverse_clock_derivative (Q : ℝ → ℝ) (I kpp massSq : ℝ)
    (hq : Q I ≠ 0) (hk : kpp ≠ 0) (hM : 2*massSq = (Q I)^2*kpp)
    (hder : HasDerivAt Q (1/kpp) I) :
    HasDerivAt (fun x => -(Q x)⁻¹) (1/(2*massSq)) I := by
  apply (hder.inv hq).neg.congr_deriv
  rw [hM]
  field_simp

/-- Integrate the clock susceptibility over a continuous mass-floor
interval. The hypotheses use charge I=K'(Q), in inverse length squared. -/
theorem inverse_clock_budget (i₀ i₁ m : ℝ) (hi : i₀ ≤ i₁) (hm : 0 < m)
    (Q M : ℝ → ℝ) (hc : ContinuousOn (fun i => -(Q i)⁻¹) (Icc i₀ i₁))
    (hd : ∀ i ∈ interior (Icc i₀ i₁),
       HasDerivAt (fun x => -(Q x)⁻¹) (1/(2*M i^2)) i)
    (hfloor : ∀ i ∈ interior (Icc i₀ i₁), m ≤ M i) :
    (Q i₀)⁻¹ - (Q i₁)⁻¹ ≤ 1/(2*m^2) * (i₁-i₀) := by
  have h := log_charge_budget i₀ i₁ (1/(2*m^2)) (fun i => -(Q i)⁻¹) hi hc
    (fun i h => (hd i h).differentiableAt.differentiableWithinAt) (by
      intro i h
      rw [(hd i h).deriv]
      have hmi := hfloor i h
      apply one_div_le_one_div_of_le (by positivity)
      nlinarith [sq_nonneg (M i - m), mul_nonneg hm.le (sub_nonneg.mpr hmi)])
  linarith

/-- A nonzero compressive Fourier mode has an induced polarized component
at finite positive mu in the weak-field linearized constraint. -/
theorem linear_polarization_share (k mu : ℝ) (hk : 0 < k) (hmu : 0 < mu) :
    0 < k^2/(k^2+mu^2) ∧ k^2/(k^2+mu^2) < 1 := by
  constructor
  · positivity
  · apply (div_lt_one (by positivity)).2
    linarith [sq_pos_of_pos hmu]

/-- Convexity of the clock energy, its rest-energy lower bound, and an
upper recombination abundance bound constrain the outer chemical potential. -/
theorem abundance_limits_clock (initial rec Q ein erec eps : ℝ) (h : initial < rec)
    (hrest : initial ≤ ein) (htangent : ein + Q*(rec-initial) ≤ erec)
    (hbudget : erec ≤ (1+eps)*rec) :
    Q ≤ 1 + (eps*rec)/(rec-initial) := by
  have hfrac : Q-1 ≤ (eps*rec)/(rec-initial) := by
    apply (le_div_iff₀ (sub_pos.mpr h)).2
    nlinarith
  linarith

end MixedHalo
#print axioms MixedHalo.twice_legendre
#print axioms MixedHalo.convex_force_energy
#print axioms MixedHalo.tilted_slope
#print axioms MixedHalo.convex_tilt_excludes_shallow
#print axioms MixedHalo.inner_law_shallow
#print axioms MixedHalo.radial_energy_monotone
#print axioms MixedHalo.flat_rotation_width
#print axioms MixedHalo.hydrostatic_pressure_interval
#print axioms MixedHalo.log_charge_budget
#print axioms MixedHalo.inverse_clock_derivative
#print axioms MixedHalo.inverse_clock_budget
#print axioms MixedHalo.linear_polarization_share
#print axioms MixedHalo.abundance_limits_clock
