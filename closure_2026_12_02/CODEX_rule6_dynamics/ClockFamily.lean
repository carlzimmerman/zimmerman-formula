import Mathlib

namespace ClockFamily
open Set
open scoped Interval

/- Here x=K'(Q)/(2μ²). These positive-density forms cover λ=0 exactly. -/
noncomputable def dbiMassSq (μ lam x : ℝ) : ℝ :=
  μ^2*(1+1/Real.sqrt (lam+1/x^2))^2 * (Real.sqrt (1+lam*x^2))^3

noncomputable def dbiEnergyFactor (lam x : ℝ) : ℝ :=
  1+1/(1/x+Real.sqrt (lam+1/x^2))

/-- The exact pure-sector response is nondecreasing for every λ ≥ 0. -/
theorem dbi_mass_order (s t lam μ : ℝ) (hs : 0 < s) (hst : s ≤ t) (hlam : 0 ≤ lam) :
    dbiMassSq μ lam s ≤ dbiMassSq μ lam t := by
  have ht : 0 < t := hs.trans_le hst
  have his : 0 < s^2 := sq_pos_of_pos hs
  have hst2 : s^2 ≤ t^2 := by gcongr
  have hsqt : 0 < Real.sqrt (lam+1/t^2) := by positivity
  have hinv : 1/t^2 ≤ 1/s^2 := one_div_le_one_div_of_le his hst2
  have hd : Real.sqrt (lam+1/t^2) ≤ Real.sqrt (lam+1/s^2) := by gcongr
  have hqst := one_div_le_one_div_of_le hsqt hd
  unfold dbiMassSq
  gcongr

theorem dbi_energy_order (s t lam : ℝ) (hs : 0 < s) (hst : s ≤ t) (hlam : 0 ≤ lam) :
    dbiEnergyFactor lam s ≤ dbiEnergyFactor lam t := by
  have ht : 0 < t := hs.trans_le hst
  have hs2 : 0 < s^2 := sq_pos_of_pos hs
  have hst2 : s^2 ≤ t^2 := by gcongr
  have hi := one_div_le_one_div_of_le hs hst
  have hi2 := one_div_le_one_div_of_le hs2 hst2
  unfold dbiEnergyFactor
  gcongr

/-- The normalized recombination abundance limits the energy at the
growth anchor because energy per unit rest charge is nondecreasing. -/
theorem energy_anchor_order (e₀ e₃ eRec n₀ : ℝ) (hn : 0 < n₀)
    (hnorm : n₀ ≤ e₀) (hav : e₃/(64*n₀) ≤ eRec/(1101^3*n₀))
    (hrec : eRec ≤ (1001/1000 : ℝ)*1101^3*n₀) :
    e₃ < (555/100 : ℝ)*27*e₀ := by
  have h1 : eRec/(1101^3*n₀) ≤ (1001/1000 : ℝ) := by
    apply (div_le_iff₀ (by positivity)).2
    linarith
  have h2 := (div_le_iff₀ (by positivity : 0 < 64*n₀)).1 (hav.trans h1)
  linarith

/-- A monotone local response mass satisfying R2 at the observed anchor
cannot satisfy the KR1 turnaround Jeans-length test at a higher density. -/
theorem incompatible_capture (M : ℝ → ℝ) (x y : ℝ) (hord : x ≤ y)
    (hmono : x ≤ y → M x ≤ M y) (hR2 : 630.957 ≤ M x) :
    2*Real.pi/(M y) < 0.234 := by
  have hmass := hmono hord
  have hpos : 0 < M y := by linarith
  apply (div_lt_iff₀ hpos).2
  linarith [Real.pi_lt_four]

/-- Three requirements instantiated with the exact DBI energy, response,
and physical turnaround energy (rather than a rest-density approximation).
The recombination abundance and R2 force failure of the GC length gate. -/
theorem dbi_no_all_gates (μ lam x₀ xta : ℝ) (hlam : 0 ≤ lam)
    (hx : 0 < x₀) (hta : 0 < xta)
    (hR : 630.957 ≤ Real.sqrt (dbiMassSq μ lam (64*x₀)))
    (hrec : dbiEnergyFactor lam (1101^3*x₀) ≤ 1001/1000)
    (hturn : xta*dbiEnergyFactor lam xta =
      (555/100 : ℝ)*27*(x₀*dbiEnergyFactor lam x₀)) :
    2*Real.pi/Real.sqrt (dbiMassSq μ lam xta) < 0.234 := by
  have h3pos : 0 < 64*x₀ := by positivity
  have h3 := (dbi_energy_order (64*x₀) (1101^3*x₀) lam h3pos (by linarith) hlam).trans hrec
  have hnorm : 1 ≤ dbiEnergyFactor lam x₀ := by
    unfold dbiEnergyFactor
    exact le_add_of_nonneg_right (by positivity)
  have hden : 64*x₀ ≤ xta := by
    by_contra! hbad
    have htae := (dbi_energy_order xta (64*x₀) lam hta hbad.le hlam).trans h3
    have h1 := mul_le_mul_of_nonneg_left htae hta.le
    have h2 := mul_le_mul_of_nonneg_left hnorm hx.le
    nlinarith
  exact incompatible_capture (fun x => Real.sqrt (dbiMassSq μ lam x))
    (64*x₀) xta hden (fun h => Real.sqrt_le_sqrt (dbi_mass_order _ _ _ _ h3pos h hlam)) hR

/-- The mass-overlap test also covers a nonmonotone function if the
growth gate covers every density in the intervening background interval. -/
theorem common_density_contradiction (M : ℝ → ℝ) (lo hi den : ℝ)
    (hmem : den ∈ Icc lo hi) (hfloor : ∀ d ∈ Icc lo hi, 630.957 ≤ M d) :
    ¬ (0.234 ≤ 2*Real.pi/M den) :=
  not_le.mpr (incompatible_capture M den den le_rfl (fun _ => le_rfl) (hfloor den hmem))

private theorem convex_negative_power (p : ℝ) (hp : p < 0) :
    ConvexOn ℝ (Ioi 0) (fun x : ℝ => x ^ p) := by
  have df (x : ℝ) (hx : x ∈ Ioi (0 : ℝ)) :=
    Real.hasDerivAt_rpow_const (p := p) (x := x) (Or.inl (ne_of_gt hx))
  apply convexOn_of_hasDerivWithinAt2_nonneg (convex_Ioi 0)
    (f' := fun x => p*x^(p-1))
    (f'' := fun x => p*((p-1)*x^((p-1)-1)))
  · intro x hx
    exact (df x hx).continuousAt.continuousWithinAt
  · intro x hx
    exact (df x (interior_subset hx)).hasDerivWithinAt
  · intro x hx
    have hpos : 0 < x := interior_subset hx
    exact ((Real.hasDerivAt_rpow_const (p := p-1)
      (Or.inl (ne_of_gt hpos))).const_mul p).hasDerivWithinAt
  · intro x hx
    have hpos : 0 < x := interior_subset hx
    exact mul_nonneg_of_nonpos_of_nonpos hp.le
      (mul_nonpos_of_nonpos_of_nonneg (by linarith) (Real.rpow_nonneg hpos.le _))

/-- The response between the constant and saturated limits is bounded by
their convex combination at every positive local density ratio squared. -/
theorem dbi_response_chord (d t : ℝ) (hd : 0 < d) (ht : 0 ≤ t) (ht1 : t ≤ 1) :
    (1-t+t*d)^(-(3/2 : ℝ)) ≤ (1-t) + t*d^(-(3/2 : ℝ)) := by
  have h := (convex_negative_power (-(3/2 : ℝ)) (by norm_num)).2
    (show (1:ℝ) ∈ Ioi 0 by norm_num) (show d ∈ Ioi 0 from hd)
    (sub_nonneg.mpr ht1) ht (show 1-t+t=1 by ring)
  simpa only [smul_eq_mul, mul_one, Real.one_rpow] using h

/-- The same shape parameter applies throughout the density integral. -/
theorem integrated_chord_bound (s b c t : ℝ) (ht : 0 ≤ t) (ht1 : t ≤ 1)
    (h : s ≤ (1-t)*b+t*c) : s ≤ max b c := by
  calc
    s ≤ (1-t)*b+t*c := h
    _ ≤ (1-t)*(max b c)+t*(max b c) := by gcongr <;> simp
    _ = max b c := by ring

/-- Integrate the actual normalized DBI response bound on an interval
with positive dimensionless density. The second endpoint kernel is d^(-3/2). -/
theorem response_integral_bound (d : ℝ → ℝ) (l u t : ℝ)
    (hlu : l ≤ u) (ht : 0 ≤ t) (ht1 : t ≤ 1)
    (hd : ∀ x ∈ Icc l u, 0 < d x)
    (hactual : IntervalIntegrable (fun x => (1-t+t*d x)^(-(3/2 : ℝ)))
      MeasureTheory.volume l u)
    (hlim : IntervalIntegrable (fun x => (d x)^(-(3/2 : ℝ))) MeasureTheory.volume l u) :
    (∫ x in l..u, (1-t+t*d x)^(-(3/2 : ℝ))) ≤
      max (u-l) (∫ x in l..u, (d x)^(-(3/2 : ℝ))) := by
  apply integrated_chord_bound _ _ _ t ht ht1
  have hc : IntervalIntegrable (fun _ : ℝ => 1-t) MeasureTheory.volume l u :=
    intervalIntegrable_const
  have hl := hlim.const_mul t
  calc
    _ ≤ ∫ x in l..u, (1-t)+t*(d x)^(-(3/2 : ℝ)) :=
      intervalIntegral.integral_mono_on hlu hactual (hc.add hl)
        (fun x hx => dbi_response_chord (d x) t (hd x hx) ht ht1)
    _ = _ := by
      rw [intervalIntegral.integral_add hc hl, intervalIntegral.integral_const,
        intervalIntegral.integral_const_mul]
      simp only [smul_eq_mul]
      ring

/-- A stationary single clock needs sufficient inner Lorentz boost to
span a given lapse ratio and outer kinetic chemical potential. -/
theorem stationary_tilt_bound (Nᵢ Nₒ Qᵢ Qₒ QiCap QoFloor γᵢ γₒ : ℝ)
    (hn : 0 < Nᵢ) (ho : 0 < Nₒ) (hc : 0 < QiCap) (hg : 0 < γᵢ)
    (hoq : 0 ≤ QoFloor) (hq : QoFloor ≤ Qₒ) (hqcap : Qᵢ ≤ QiCap)
    (hgo : 1 ≤ γₒ) (hclock : Nᵢ*Qᵢ*γᵢ = Nₒ*Qₒ*γₒ) :
    Nₒ*QoFloor/(Nᵢ*QiCap) ≤ γᵢ := by
  apply (div_le_iff₀ (mul_pos hn hc)).2
  have hqpos : 0 ≤ Qₒ := hoq.trans hq
  calc
    Nₒ*QoFloor ≤ Nₒ*Qₒ := by gcongr
    _ ≤ Nₒ*Qₒ*γₒ := le_mul_of_one_le_right (by positivity : 0 ≤ Nₒ*Qₒ) hgo
    _ = Nᵢ*Qᵢ*γᵢ := hclock.symm
    _ ≤ γᵢ*(Nᵢ*QiCap) := by nlinarith [mul_nonneg (mul_nonneg hn.le hg.le) (sub_nonneg.mpr hqcap)]

/-- A rate mismatch cannot persist while each instantaneous phase offset
between the two radii has absolute value at most span. -/
theorem phase_lifetime (delta T span off₀ off₁ : ℝ) (hd : 0 < delta)
    (hg : delta*T ≤ off₁-off₀) (hstart : -span ≤ off₀) (hend : off₁ ≤ span) :
    T ≤ 2*span/delta := by
  apply (le_div_iff₀ hd).2
  linarith

/-- The causal two-signal argument uses no internal velocity bound. -/
theorem two_signal_lifetime (b a T travel : ℝ) (hg : 0 < b-a)
    (hcausal : b*(T-travel) ≤ a*T) : T ≤ b*travel/(b-a) := by
  apply (le_div_iff₀ hg).2
  linarith

/-- For homologous pressureless initial data, mass scales cubically and
angular momentum per unit baryon mass quadratically in the seed radius.
Both contributions to the radial acceleration scale linearly. -/
theorem scale_radial_acceleration (s gM L r : ℝ) (hs : 0 < s) (hr : 0 < r) :
    -(s^3*gM)/(s*r)^2+(s^2*L)^2/(s*r)^3 = s*(-gM/r^2+L^2/r^3) := by
  field_simp

/-- The acceleration scale inferred from the native law on a homologous
pair of fields grows with the seed radius. -/
theorem scale_inferred_acceleration (s b g : ℝ) (hs : 0 < s) (hb : 0 < b) :
    (s*g)*(s*g-s*b)/(s*b) = s*(g*(g-b)/b) := by
  field_simp

theorem single_scale_match (s b g a₀ : ℝ) (hs : 0 < s) (hb : 0 < b) (ha : 0 < a₀)
    (hfit : g*(g-b)/b = a₀) (hother : (s*g)*(s*g-s*b)/(s*b) = a₀) : s = 1 := by
  rw [scale_inferred_acceleration s b g hs hb, hfit] at hother
  have h : (s-1)*a₀=0 := by nlinarith
  exact sub_eq_zero.mp ((mul_eq_zero.mp h).resolve_right (ne_of_gt ha))

#print axioms dbi_mass_order
#print axioms dbi_energy_order
#print axioms energy_anchor_order
#print axioms incompatible_capture
#print axioms dbi_no_all_gates
#print axioms common_density_contradiction
#print axioms dbi_response_chord
#print axioms integrated_chord_bound
#print axioms response_integral_bound
#print axioms stationary_tilt_bound
#print axioms phase_lifetime
#print axioms two_signal_lifetime
#print axioms scale_radial_acceleration
#print axioms scale_inferred_acceleration
#print axioms single_scale_match

end ClockFamily
