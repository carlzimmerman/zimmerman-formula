/-
CHARGE_TOP: the topological no-selection theorem --- why no winding, discrete symmetry,
horizon integer or boundary term can fix the charge share of the one-object U(1) modulus.

This file certifies the ALGEBRA of the lane.  It does not certify a number, a label, or a data
comparison.  The model is the one of G0B_FIRST:

  Psi = (sigma/sqrt 2) exp(i theta),   J^mu = sigma^2 d^mu theta,   n = sigma^2 mu,
  V = mu^2 sigma^2 / 2   (the CMB-passing potential),   charge = sigma^2 mu.

The five statements:

  (1) the flat direction: the charge scales by lambda^2 under sigma -> lambda sigma;
  (2) TOPOLOGICAL BLINDNESS: at fixed theta --- hence at fixed winding, Maslov index, Chern
      number, any label built from the phase --- the charge takes every positive value.  So the
      charge is not a function of the topology;
  (3) the symmetry theorem: a multiplicative symmetry of the degree-one modulus equation is a
      scaling f(s) = c s; if it has a nonzero fixed point it is the identity.  A genuine scaling
      has no fixed point except s = 0 (the vacuum).  No discrete symmetry selects an amplitude;
  (4) the winding/null identity: X = -mu^2 + (w/R)^2, so the null caustic forces mu = w/R --- a
      label on the frequency, and a fixed (mu, w) selects exactly one radius;
  (5) the two-factor identity R = (n_d/n_b)(m_d/m_p): quantization constrains the first factor,
      and for every integer q there is a mass that reproduces any target share.  Plus the
      boundary-term and horizon identities that make the same point.

Axioms: none beyond {propext, Classical.choice, Quot.sound}.  No `sorry`.
kappa = 1/2 FITTED; 5.41 FITTED.  Adopts nothing; changes no gate word.
-/
import Mathlib

namespace ChargeTop

/-! ## 1. The flat direction -/

/-- The charge density `n = sigma^2 mu` scales by `lambda^2` under `sigma -> lambda sigma`. -/
theorem charge_scale (lam s mu : ℝ) : (lam * s) ^ 2 * mu = lam ^ 2 * (s ^ 2 * mu) := by
  ring

/-- Every positive charge is reachable: for any two positive charges there is a `lambda`. -/
theorem scale_reaches (Q0 Q : ℝ) (h0 : 0 < Q0) (hQ : 0 < Q) :
    ∃ lam : ℝ, 0 < lam ∧ lam ^ 2 * Q0 = Q := by
  refine ⟨Real.sqrt (Q / Q0), ?_, ?_⟩
  · exact Real.sqrt_pos.mpr (div_pos hQ h0)
  · rw [Real.sq_sqrt (le_of_lt (div_pos hQ h0))]
    field_simp

/-! ## 2. Topological blindness -/

/-- **The charge is not a function of the topology.**  Fix the phase `theta` (hence every
functional `T` of the phase: the winding, any topological label).  If the charge were `F (T)`
for a function `F` of the topological data, then two amplitudes `1` and `2` with the same
phase would have to carry the same charge.  They carry `mu` and `4 mu`.  Contradiction. -/
theorem charge_not_a_function_of_topology (mu T : ℝ) (hmu : mu ≠ 0) :
    ¬ ∃ F : ℝ → ℝ, ∀ s : ℝ, 0 < s → s ^ 2 * mu = F T := by
  rintro ⟨F, hF⟩
  have h1 : (1 : ℝ) ^ 2 * mu = F T := hF 1 (by norm_num)
  have h2 : (2 : ℝ) ^ 2 * mu = F T := hF 2 (by norm_num)
  have h3 : (1 : ℝ) ^ 2 * mu = (2 : ℝ) ^ 2 * mu := by rw [h1, h2]
  norm_num at h3
  exact hmu (by linarith)

/-- The same statement in the form the lane quotes: **no topological invariant fixes the
charge**, because at fixed phase (hence fixed topological data) every positive charge is
reachable by an amplitude. -/
theorem topology_does_not_fix (Q : ℝ) (hQ : 0 < Q) :
    ∃ s : ℝ, 0 < s ∧ s ^ 2 * 1 = Q := by
  exact ⟨Real.sqrt Q, Real.sqrt_pos.mpr hQ, by rw [mul_one, Real.sq_sqrt hQ.le]⟩

/-! ## 3. The symmetry theorem: no discrete symmetry selects an amplitude -/

/-- A multiplicative symmetry of the homogeneous (degree-one) modulus equation satisfies
`f (lambda s) = lambda * f s`.  Such an `f` is a scaling `f s = c s`. -/
theorem homog_sym_is_scaling (f : ℝ → ℝ)
    (hf : ∀ lam s : ℝ, 0 < lam → 0 < s → f (lam * s) = lam * f s) (c : ℝ)
    (hc : f 1 = c) :
    ∀ s : ℝ, 0 < s → f s = c * s := by
  intro s hs
  have h := hf s 1 hs (by norm_num)
  rw [mul_one, hc] at h
  rw [h]
  ring

/-- **If a multiplicative symmetry has a nonzero fixed point, it is the identity.**  So the only
amplitude a symmetry of the quadratic action can select is the fixed point, and a genuine
scaling has none on `s > 0`: the only fixed point of `s -> c s` with `c ≠ 1` is `s = 0`. -/
theorem homog_sym_fixed_is_id (f : ℝ → ℝ)
    (hf : ∀ lam s : ℝ, 0 < lam → 0 < s → f (lam * s) = lam * f s)
    (v : ℝ) (hv : 0 < v) (hfv : f v = v) :
    ∀ s : ℝ, 0 < s → f s = s := by
  intro s hs
  have hlam : 0 < s / v := div_pos hs hv
  have h := hf (s / v) v hlam hv
  rw [div_mul_cancel₀ s hv.ne', hfv] at h
  rw [h, div_mul_cancel₀ s hv.ne']

/-- **The pointwise symmetry of the CMB-passing potential is exactly `s -> +-s`.**  A field-space
symmetry must preserve `V (f s) = V s`, i.e. `(f s)^2 = s^2`.  Both branches leave `|s|` --- and
therefore the charge `s^2 mu` --- unchanged: the symmetry orbits, it does not select. -/
theorem potential_symmetry_is_Z2 (mu s : ℝ) (f : ℝ → ℝ) (hmu : mu ≠ 0)
    (h : mu ^ 2 * (f s) ^ 2 = mu ^ 2 * s ^ 2) : f s = s ∨ f s = -(s) := by
  have h2 : (f s) ^ 2 = s ^ 2 := by
    have hm2 : (0 : ℝ) < mu ^ 2 := by positivity
    nlinarith
  exact sq_eq_sq_iff_eq_or_eq_neg.mp h2

/-- The `Z_2` branch charge: `(-s)^2 mu = s^2 mu`, so a pointwise symmetry cannot move the charge. -/
theorem Z2_leaves_charge (s mu : ℝ) : (-s) ^ 2 * mu = s ^ 2 * mu := by
  ring

/-- A genuine scaling with `c ≠ 1` has no fixed point at `s > 0`. -/
theorem scaling_no_fixed_point (c s : ℝ) (hs : 0 < s) (hc : c ≠ 1) : c * s ≠ s := by
  intro h
  have : (c - 1) * s = 0 := by linarith
  rcases mul_eq_zero.mp this with h1 | h1
  · exact hc (by linarith)
  · exact hs.ne' h1

/-! ## 4. The winding/null identity -/

/-- On `theta = mu t + w phi` the clock norm is `X = -mu^2 + (w/r)^2`.  At the null caustic
`r = R`, `mu = w/R` is a solution exactly. -/
theorem null_at_winding (mu w R : ℝ) (h : mu = w / R) :
    -mu ^ 2 + (w / R) ^ 2 = 0 := by
  rw [h]
  ring

/-- A fixed pair `(mu, w)` selects exactly one radius: the winding identity pins the radius,
so a single winding number cannot hold across a range of caustic radii. -/
theorem one_radius (mu w R1 R2 : ℝ) (hmu : mu ≠ 0) (hR1 : R1 ≠ 0) (hR2 : R2 ≠ 0)
    (h1 : mu = w / R1) (h2 : mu = w / R2) : R1 = R2 := by
  have hw : w ≠ 0 := by
    intro hw
    rw [hw, zero_div] at h1
    exact hmu h1
  have h : w / R1 = w / R2 := by rw [← h1, ← h2]
  field_simp at h
  exact h.symm

/-- **The winding energy identity.**  A uniform-amplitude winding has
`E_grad = 2 pi sigma^2 w^2 R` and `M = (4 pi/3) sigma^2 mu^2 R^3`, hence
`E_grad/M = (3/2) w^2/(mu R)^2`.  This is the number that excludes `charge = winding`. -/
theorem winding_energy (s w mu R : ℝ) (hs : s ≠ 0) (hmu : mu ≠ 0) (hR : R ≠ 0) :
    (2 * Real.pi * s ^ 2 * w ^ 2 * R) /
        ((4 / 3 : ℝ) * Real.pi * s ^ 2 * mu ^ 2 * R ^ 3)
      = (3 / 2) * w ^ 2 / (mu * R) ^ 2 := by
  field_simp
  ring

/-- The CJ1 radius bound: if the caustic sets `mu = w/R` and `mu >= mu0`, then `R <= w/mu0`.
At `mu0 = 1.056e-24 eV` and `w = 1` this is `R <= 6.055 pc`. -/
theorem cj1_radius (mu0 w R : ℝ) (hmu0 : 0 < mu0) (hR : 0 < R) (h : mu0 ≤ w / R) :
    R ≤ w / mu0 := by
  rw [le_div_iff₀ hR] at h
  rw [le_div_iff₀ hmu0]
  linarith

/-! ## 5. The two-factor identity, the boundary term, the horizon -/

/-- **The two-factor identity.**  The share is a number ratio times a mass ratio:
`R = (n_d/n_b)(m_d/m_p)`. -/
theorem master_identity (nd nb md mp : ℝ) (hb : nb ≠ 0) (hmp : mp ≠ 0) :
    nd * md / (nb * mp) = (nd / nb) * (md / mp) := by
  field_simp

/-- **Quantization never over-determines the share.**  For every target share `R` and every
quantized number ratio `q` there is a mass ratio that reproduces it: `m = R mp / q`.  So a
quantized charge constrains nothing unless the mass ratio is independently fixed. -/
theorem quantization_insufficient (R q mp : ℝ) (hR : 0 < R) (hq : 0 < q) (hmp : 0 < mp) :
    ∃ m : ℝ, 0 < m ∧ q * m / mp = R := by
  refine ⟨R * mp / q, ?_, ?_⟩
  · positivity
  · field_simp

/-- The exact mirror (`q = 1`, `m_d = m_p`) gives share 1, not 5.407. -/
theorem mirror_share (mp : ℝ) (hmp : mp ≠ 0) : (1 : ℝ) * mp / mp = 1 := by
  field_simp
/-- The mirror share is not the measured share. -/
theorem mirror_is_not_the_share : (1 : ℝ) ≠ 5.407 := by norm_num

/-- **A boundary term re-labels the charge; it does not fix it.**  `alpha * Q` scales by
`lambda^2` exactly as `Q` does. -/
theorem boundary_scales (alpha lam s mu : ℝ) :
    alpha * ((lam * s) ^ 2 * mu) = lam ^ 2 * (alpha * (s ^ 2 * mu)) := by
  ring

/-- **The horizon identity.**  The ratio of the horizon's charge to its baryon number is
`(rho_q/rho_b)(m_p/mu)`: the share in quanta, i.e. the mass ratio again. -/
theorem horizon_ratio (rhoq rhob V mu mp : ℝ) (hV : V ≠ 0) (hmu : mu ≠ 0) (hrho : rhob ≠ 0) :
    (rhoq * V / mu) / (rhob * V / mp) = (rhoq / rhob) * (mp / mu) := by
  field_simp

end ChargeTop

/-! ## Axiom audit -/
#print axioms ChargeTop.charge_scale
#print axioms ChargeTop.scale_reaches
#print axioms ChargeTop.charge_not_a_function_of_topology
#print axioms ChargeTop.topology_does_not_fix
#print axioms ChargeTop.homog_sym_is_scaling
#print axioms ChargeTop.homog_sym_fixed_is_id
#print axioms ChargeTop.potential_symmetry_is_Z2
#print axioms ChargeTop.Z2_leaves_charge
#print axioms ChargeTop.scaling_no_fixed_point
#print axioms ChargeTop.null_at_winding
#print axioms ChargeTop.one_radius
#print axioms ChargeTop.winding_energy
#print axioms ChargeTop.cj1_radius
#print axioms ChargeTop.master_identity
#print axioms ChargeTop.quantization_insufficient
#print axioms ChargeTop.mirror_share
#print axioms ChargeTop.mirror_is_not_the_share
#print axioms ChargeTop.boundary_scales
#print axioms ChargeTop.horizon_ratio

-- kappa = 1/2 FITTED; 5.41 FITTED; G0b stays FAILS.  Adopts nothing.
