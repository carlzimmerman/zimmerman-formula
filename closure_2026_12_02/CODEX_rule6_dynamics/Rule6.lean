import Mathlib.Tactic

/-! Local algebraic consequences of the QX17 radial equations, in units c=1.
The differentiable action, geometric junction hypotheses and observed input
are specified in RESULT.md. This file works over the reals. -/

namespace FormBFormation

open Filter Topology

/-- On an open unpolarized tube E2 makes Q a function of the clock alone.
The positive-charge continuity equation fixes the expansion on each leaf. -/
theorem pure_expansion (q dq theta : ℝ) (hcharge : q ≠ 1)
    (hconserve : q * dq + (q - 1) * theta = 0) :
    theta = -(q * dq) / (q - 1) := by
  apply (eq_div_iff (sub_ne_zero.mpr hcharge)).2
  linear_combination hconserve

/-- Integrated charge preservation precludes physical volume collapse at a
regular endpoint with finite q, given nonzero initial charge times volume. -/
theorem pure_volume_nonzero (qInitial q volumeInitial volume : ℝ)
    (hcharge : qInitial ≠ 1) (hinitial : volumeInitial ≠ 0)
    (hconserve : (q - 1) * volume = (qInitial - 1) * volumeInitial) :
    volume ≠ 0 := by
  intro h
  rw [h, mul_zero] at hconserve
  exact mul_ne_zero (sub_ne_zero.mpr hcharge) hinitial hconserve.symm

/-- In the pure tube the expansion, its proper-time derivative and the
clock stress match the connected FLRW portion of the same leaf. Subtract
the geodesic Raychaudhuri equations to constrain the ordinary source. -/
theorem pure_active_density (base shearSq coupling source sourceFRW derivative : ℝ)
    (hG : 0 < coupling) (hs : 0 ≤ shearSq)
    (hlocal : derivative = base - shearSq - coupling * source)
    (hFRW : derivative = base - coupling * sourceFRW) :
    source ≤ sourceFRW := by
  apply le_of_not_gt
  intro h
  have hx := mul_pos hG (sub_pos.mpr h)
  linarith [show coupling * (source - sourceFRW) =
    coupling * source - coupling * sourceFRW by ring]

/-- Contraction of the radial energy, pressure and charge expressions. -/
theorem radial_enthalpy (e pr Q rho rhoDust clockP W pi gamma F Fp force P : ℝ)
    (he : e = Q * rhoDust - clockP + W + pi + gamma * F)
    (hp : pr = clockP - W + gamma * (pi * Fp - F))
    (hc : Q * rho = Q * rhoDust + (1 + gamma * Fp) * pi + force * P) :
    e + pr - Q * rho = -force * P := by
  rw [he, hp, hc]
  ring

/-- The physical Legendre law has a strict enthalpy deficit for 0 < p < a0. -/
theorem positive_deficit (a0 p absP : ℝ) (hp : 0 < p) (ha : p < a0)
    (hP : 0 < absP) : 0 < a0 * p / (a0 - p) * absP := by
  have : 0 < a0 := lt_trans hp ha
  positivity

/-- Advective current and energy matching at a sheet-free radial front.
Here h is enthalpy per unit charge, G is the boost, and j is through-flux. -/
theorem no_direct_deposition
    (ri ro hi ho qi qo Gi Go vi vo j deficit : ℝ)
    (hj : j ≠ 0) (hGi : Gi ≠ 0) (hdef : 0 < deficit)
    (hji : ri * Gi * vi = j) (hjo : ro * Go * vo = j)
    (henergy : (ri * hi) * Gi^2 * vi = (ro * ho) * Go^2 * vo)
    (hphase : qi * Gi = qo * Go) (hfall : ho = qo)
    (hstand : ri * (hi - qi) = -deficit) : False := by
  have he : (hi * Gi) * j = (ho * Go) * j := by
    calc
      (hi * Gi) * j = (ri * hi) * Gi^2 * vi := by rw [← hji]; ring
      _ = (ro * ho) * Go^2 * vo := henergy
      _ = (ho * Go) * j := by rw [← hjo]; ring
  have he' : hi * Gi = ho * Go := mul_right_cancel₀ hj he
  rw [hfall, ← hphase] at he'
  have hh : hi = qi := mul_right_cancel₀ hGi he'
  rw [hh, sub_self, mul_zero] at hstand
  linarith

/-- For general local radial evolution, retain the spatial clock current.
`tangentS` denotes the proper-time derivative of (1+gamma F')/Q along the front. -/
theorem moving_flux_defect
    (e pr rho Q P lam force G v energy current tangentS : ℝ)
    (henth : e + pr - Q * rho = -force * P)
    (henergy : energy = (e + pr) * G^2 * v)
    (hcurrent : Q * current = Q * rho * G * v - lam * P * G)
    (hderiv : Q * tangentS = G * (lam - v * force)) :
    energy - (Q * G) * current = (Q * G) * P * tangentS := by
  rw [henergy]
  linear_combination G^2 * v * henth - G * hcurrent - G * P * hderiv

/-- Matching to a pure exterior with zero flux defect fixes the trace derivative. -/
theorem trace_constant (energy current B P tangentS : ℝ)
    (hB : B ≠ 0) (hP : P ≠ 0)
    (hmixed : energy - B * current = B * P * tangentS)
    (hpure : energy - B * current = 0) : tangentS = 0 := by
  rw [hpure] at hmixed
  exact (mul_eq_zero.mp hmixed.symm).resolve_left (mul_ne_zero hB hP)

/-- The finite-volume bound behind the singular-layer test. If a layer
must supply at least L/2 in clock dust to cancel its polarization edge,
uniform energy bounds impose a nonzero lower bound on its proper volume V.
`a` is K/(2 mu_K^2) and Ymax bounds the magnitude of the edge term. -/
theorem layer_energy_bound (a L D V E Emax Ymax jump : ℝ)
    (ha : 0 < a) (hL : 0 < L) (hD : L / 2 ≤ D) (hV : 0 < V)
    (hjump : -Ymax ≤ jump) (hmax : E ≤ Emax)
    (henergy : D + a * D^2 / V + jump ≤ E) :
    a * (L / 2)^2 ≤ V * (Emax + Ymax) := by
  have hd : 0 ≤ D := by linarith
  have hsum : 0 ≤ D + L / 2 := by linarith
  have hsq : (L / 2)^2 ≤ D^2 := by
    nlinarith [mul_nonneg (sub_nonneg.mpr hD) hsum]
  have hquot : a * D^2 / V ≤ Emax + Ymax := by linarith
  have bound := (div_le_iff₀ hV).mp hquot
  nlinarith [mul_le_mul_of_nonneg_left hsq ha.le]

/-- A bounded-energy sequence cannot shrink to a sheet-free junction
with a nonzero negative jump in the weighted outward polarization. -/
theorem no_finite_energy_cancellation
    (a L Emax Ymax : ℝ) (V E H weightedJump jump : ℕ → ℝ)
    (ha : 0 < a) (hL : 0 < L) (hV : ∀ i, 0 < V i)
    (hvol : Tendsto V atTop (𝓝 0))
    (hsheet : Tendsto H atTop (𝓝 0))
    (hweight : Tendsto weightedJump atTop (𝓝 (-L)))
    (hj : ∀ i, -Ymax ≤ jump i) (he : ∀ i, E i ≤ Emax)
    (hbud : ∀ i, H i - weightedJump i + a * (H i - weightedJump i)^2 / V i
      + jump i ≤ E i) : False := by
  have hd : Tendsto (fun i => H i - weightedJump i) atTop (𝓝 L) := by
    simpa using hsheet.sub hweight
  have hlarge : ∀ᶠ i in atTop, L / 2 < H i - weightedJump i :=
    hd.eventually (lt_mem_nhds (show L / 2 < L by linarith))
  have hlim : Tendsto (fun i => V i * (Emax + Ymax)) atTop (𝓝 0) := by
    simpa using hvol.mul_const (Emax + Ymax)
  have hbound : a * (L / 2)^2 ≤ 0 := ge_of_tendsto hlim (by
    filter_upwards [hlarge] with i hi
    exact layer_energy_bound a L _ _ _ _ _ _ ha hL hi.le (hV i) (hj i) (he i) (hbud i))
  exact (not_lt_of_ge hbound) (by positivity)

/-- Final integrated inequality of the relativistic annulus test. With the
geometric, pressure and cosmological allowances included, a strictly
positive residual is incompatible with the stationary force budget. -/
theorem static_budget_incompatible (diffuse stiffness geom lambda : ℝ)
    (hbudget : diffuse - geom - lambda ≤ stiffness)
    (hobserved : stiffness + geom + lambda < diffuse) : False := by
  linarith

/-- A nonnegative static dust budget requires at least this much extra work
as a fraction of total positive gravitational work across the annulus. -/
theorem work_fraction (compact diffuse stiffness extra fraction : ℝ)
    (hgrav : 0 < compact + diffuse)
    (hbudget : diffuse ≤ stiffness + extra)
    (hsize : extra ≤ fraction * (compact + diffuse)) :
    (diffuse - stiffness) / (compact + diffuse) ≤ fraction := by
  apply (div_le_iff₀ hgrav).2
  linarith

end FormBFormation

#print axioms FormBFormation.radial_enthalpy
#print axioms FormBFormation.pure_expansion
#print axioms FormBFormation.pure_volume_nonzero
#print axioms FormBFormation.pure_active_density
#print axioms FormBFormation.positive_deficit
#print axioms FormBFormation.no_direct_deposition
#print axioms FormBFormation.moving_flux_defect
#print axioms FormBFormation.trace_constant
#print axioms FormBFormation.layer_energy_bound
#print axioms FormBFormation.no_finite_energy_cancellation
#print axioms FormBFormation.static_budget_incompatible
#print axioms FormBFormation.work_fraction
