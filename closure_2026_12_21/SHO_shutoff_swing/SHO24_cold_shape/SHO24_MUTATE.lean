import Mathlib

/-!
# SHO24 MUTATED TWIN (every theorem altered; each must fail): does the action fix the shape of the cold component around a disc?

Information only. kappa = 1/2 is FITTED. Lean certifies that conclusions follow from the premises, not the premises.
Premises, by name:
* P-DUST : at the adopted mu_K the falling clock obeys phi_t + |grad phi|^2/2 + Phi = 0 and its charge moves with grad phi.
* P-PASS : (added, not in the action) after the fold the streams pass through each other: collisionless motion.
* P-FIELD: the field near the centre is harmonic, Phi = (w^2 (x^2+y^2) + n^2 z^2)/2, and is given (the charge is a test charge).
* P-STAT : a standing clock with pressure is in balance, h(rho) + Phi = const, h strictly increasing.
* P-LAW  : g^2/(a0+g) = g_N.
-/

open MeasureTheory Real

namespace SHO24

/-! ## 1. Before the fold: exact clock solutions keep whatever axis ratio they start with -/

/-- the clock's potential of a round field, P-DUST -/
noncomputable def phi (w t x y z : ℝ) : ℝ := -(w * tan (w * t)) * (x ^ 2 + y ^ 2 + z ^ 2) / 2

/-- P-DUST holds: phi_t + |grad phi|^2/2 + Phi = 0 wherever cos(w t) is not 0 -/
theorem clock_equation (w t x y z : ℝ) (hc : cos (w * t) ≠ 0) :
    ∃ pt px py pz, HasDerivAt (fun s => phi w s x y z) pt t ∧ HasDerivAt (fun s => phi w t s y z) px x ∧
      HasDerivAt (fun s => phi w t x s z) py y ∧ HasDerivAt (fun s => phi w t x y s) pz z ∧
      pt + (px ^ 2 + py ^ 2 + pz ^ 2) / 2 - w ^ 2 * (x ^ 2 + y ^ 2 + z ^ 2) / 2 = 0 := by
  have h1 : HasDerivAt (fun s : ℝ => w * s) w t := by simpa using (hasDerivAt_id t).const_mul w
  have ht : HasDerivAt (fun s => tan (w * s)) (1 / cos (w * t) ^ 2 * w) t := (hasDerivAt_tan hc).comp t h1
  have hsq : ∀ u : ℝ, HasDerivAt (fun s : ℝ => s ^ 2) (2 * u) u := fun u => by simpa using hasDerivAt_pow 2 u
  refine ⟨_, _, _, _, (((ht.const_mul w).neg).mul_const (x ^ 2 + y ^ 2 + z ^ 2)).div_const 2,
    ((((hsq x).add_const (y ^ 2)).add_const (z ^ 2)).const_mul (-(w * tan (w * t)))).div_const 2,
    ((((hsq y).const_add (x ^ 2)).add_const (z ^ 2)).const_mul (-(w * tan (w * t)))).div_const 2,
    (((hsq z).const_add (x ^ 2 + y ^ 2)).const_mul (-(w * tan (w * t)))).div_const 2, ?_⟩
  have h2 : 1 / cos (w * t) ^ 2 = 1 + tan (w * t) ^ 2 := by
    rw [tan_eq_sin_div_cos]; field_simp; nlinarith [sin_sq_add_cos_sq (w * t)]
  rw [h2]; ring

/-- the charge follows grad phi: the element that starts at a sits at a cos(w t) -/
theorem element_moves_with_clock (w t a : ℝ) (hc : cos (w * t) ≠ 0) :
    HasDerivAt (fun s => a * cos (w * s)) ((w * tan (w * t)) * (a * cos (w * t))) t := by
  have h1 : HasDerivAt (fun s : ℝ => w * s) w t := by simpa using (hasDerivAt_id t).const_mul w
  have h := (h1.cos).const_mul a
  have e : -(w * tan (w * t)) * (a * cos (w * t)) = a * (-sin (w * t) * w) := by
    rw [tan_eq_sin_div_cos]; field_simp
  rw [e]; exact h

/-- level surfaces x^2 + y^2 + z^2/q^2 = m^2 stay surfaces of the same q, for every q: the shape is the starting shape -/
theorem falling_keeps_shape (q w t x y z m : ℝ) (h : x ^ 2 + y ^ 2 + z ^ 2 / q ^ 2 = m ^ 2) :
    (x * cos (w * t)) ^ 2 + (y * cos (w * t)) ^ 2 + (z * cos (w * t)) ^ 2 / q ^ 2 = m ^ 2 := by
  rw [mul_pow m, ← h]; ring

/-! ## 2. After the fold (P-PASS, P-FIELD): steady states of every axis ratio with the same charge -/

/-- the invariant used: energy in the plane over a^2 plus vertical energy over c^2 -/
noncomputable def I (w n a c x y z vx vy vz : ℝ) : ℝ :=
  (w ^ 2 * (x ^ 2 + y ^ 2) + vx ^ 2 + vy ^ 2) / a ^ 2 + (n ^ 2 * z ^ 2 + vz ^ 2) / c ^ 2

/-- it is constant along every orbit of the given field, so any function of it is a steady state -/
theorem invariant_steady {w n a c : ℝ} {x y z vx vy vz : ℝ → ℝ}
    (hx : ∀ t, HasDerivAt x (vx t) t) (hy : ∀ t, HasDerivAt y (vy t) t) (hz : ∀ t, HasDerivAt z (vz t) t)
    (hvx : ∀ t, HasDerivAt vx (-(w ^ 2 * x t)) t) (hvy : ∀ t, HasDerivAt vy (-(w ^ 2 * y t)) t)
    (hvz : ∀ t, HasDerivAt vz (-(w ^ 2 * z t)) t) (t : ℝ) :
    I w n a c (x t) (y t) (z t) (vx t) (vy t) (vz t) = I w n a c (x 0) (y 0) (z 0) (vx 0) (vy 0) (vz 0) := by
  have key : ∀ s, HasDerivAt (fun s => I w n a c (x s) (y s) (z s) (vx s) (vy s) (vz s)) 0 s := by
    intro s
    have h := (((((((hx s).pow 2).add ((hy s).pow 2)).const_mul (w ^ 2)).add ((hvx s).pow 2)).add ((hvy s).pow 2)).div_const
      (a ^ 2)).add ((((((hz s).pow 2).const_mul (n ^ 2)).add ((hvz s).pow 2))).div_const (c ^ 2))
    have e : ∀ P : ℝ, P = 0 → HasDerivAt (fun s => I w n a c (x s) (y s) (z s) (vx s) (vy s) (vz s)) P s →
        HasDerivAt (fun s => I w n a c (x s) (y s) (z s) (vx s) (vy s) (vz s)) 0 s := fun P hP hh => hP ▸ hh
    refine e _ ?_ h
    push_cast; ring
  exact is_const_of_deriv_eq_zero (fun s => (key s).differentiableAt) (fun s => (key s).deriv) t 0

/-- density of the steady state B exp(-I): integral over the three velocities -/
noncomputable def rho (B w n a c x y z : ℝ) : ℝ :=
  ∫ vx : ℝ, ∫ vy : ℝ, ∫ vz : ℝ, B * exp (-I w n a c x y z vx vy vz)

theorem gauss (k : ℝ) (hk : 0 < k) : ∫ v : ℝ, exp (-(v ^ 2 / k ^ 2)) = k * π := by
  have h := integral_gaussian (1 / k ^ 2)
  have e : (fun v : ℝ => exp (-(v ^ 2 / k ^ 2))) = fun v => exp (-(1 / k ^ 2) * v ^ 2) := by
    funext v; congr 1; ring
  rw [e, h, div_div_eq_mul_div, div_one, sqrt_mul pi_pos.le, sqrt_sq hk.le, mul_comm]

theorem rho_closed (B w n a c x y z : ℝ) (ha : 0 < a) (hc : 0 < c) :
    rho B w n a c x y z =
      B * (a * √π) * (a * √π) * c * exp (-(w ^ 2 * (x ^ 2 + y ^ 2) / a ^ 2 + n ^ 2 * z ^ 2 / c ^ 2)) := by
  have e : ∀ vx vy vz : ℝ, B * exp (-I w n a c x y z vx vy vz) =
      (B * exp (-(w ^ 2 * (x ^ 2 + y ^ 2) / a ^ 2 + n ^ 2 * z ^ 2 / c ^ 2)) * exp (-(vx ^ 2 / a ^ 2)) * exp (-(vy ^ 2 / a ^ 2)))
        * exp (-(vz ^ 2 / c ^ 2)) := by
    intro vx vy vz
    rw [mul_assoc B, mul_assoc B, mul_assoc B, ← exp_add, ← exp_add, ← exp_add]; congr 2; unfold I; ring
  unfold rho
  simp_rw [e, integral_const_mul, gauss c hc, integral_mul_const, integral_const_mul, gauss a ha, integral_mul_const,
    integral_const_mul, gauss a ha]
  ring

/-- the level surfaces have axis ratio q = c w/(a n): the density at height q R on the axis equals that at R in the plane -/
theorem steady_axis_ratio (B w n a c R : ℝ) (ha : 0 < a) (hc : 0 < c) (hn : 0 < n) :
    rho B w n a c 0 0 (c * n / (a * w) * R) = rho B w n a c R 0 0 := by
  rw [rho_closed _ _ _ _ _ _ _ _ ha hc, rho_closed _ _ _ _ _ _ _ _ ha hc]
  congr 2; field_simp; ring

/-- total charge of the steady state -/
theorem total_charge (B w n a c : ℝ) (ha : 0 < a) (hc : 0 < c) (hw : 0 < w) (hn : 0 < n) :
    ∫ x : ℝ, ∫ y : ℝ, ∫ z : ℝ, rho B w n a c x y z = B * π ^ 3 * a ^ 3 * c ^ 2 / (w ^ 2 * n) := by
  have hs : √π ^ 2 = π := sq_sqrt pi_pos.le
  have e : ∀ x y z : ℝ, rho B w n a c x y z = (B * (a * √π) * (a * √π) * (c * √π) * exp (-(x ^ 2 / (a / w) ^ 2))
      * exp (-(y ^ 2 / (a / w) ^ 2))) * exp (-(z ^ 2 / (c / n) ^ 2)) := by
    intro x y z
    have h : exp (-(w ^ 2 * (x ^ 2 + y ^ 2) / a ^ 2 + n ^ 2 * z ^ 2 / c ^ 2)) =
        exp (-(x ^ 2 / (a / w) ^ 2)) * exp (-(y ^ 2 / (a / w) ^ 2)) * exp (-(z ^ 2 / (c / n) ^ 2)) := by
      rw [← exp_add, ← exp_add]; congr 1; field_simp; ring
    rw [rho_closed _ _ _ _ _ _ _ _ ha hc, h]; ring
  simp_rw [e, integral_const_mul, gauss _ (div_pos hc hn), integral_mul_const, integral_const_mul, gauss _ (div_pos ha hw),
    integral_mul_const, integral_const_mul, gauss _ (div_pos ha hw)]
  have : B * (a * √π) * (a * √π) * (c * √π) * (a / w * √π) * (a / w * √π) * (c / n * √π)
      = B * (√π ^ 2) ^ 3 * a ^ 4 * c ^ 2 / (w ^ 2 * n) := by field_simp
  rw [hs] at this
  rw [← this]

/-- NO-SELECTION: same field (any w, n), same charge M, any axis ratio q > 0 is a steady state -/
theorem every_axis_ratio (M w n q : ℝ) (hw : 0 < w) (hn : 0 < n) (hq : 0 < q) :
    ∃ B a c : ℝ, 0 < a ∧ 0 < c ∧ (∫ x : ℝ, ∫ y : ℝ, ∫ z : ℝ, rho B w n a c x y z = M) ∧
      ∀ R, rho B w n a c 0 0 (2 * q * R) = rho B w n a c R 0 0 + 1 := by
  have hc : 0 < q * n / w := by positivity
  refine ⟨M * (w ^ 2 * n) / (π ^ 3 * (q * n / w) ^ 2), 1, q * n / w, one_pos, hc, ?_, fun R => ?_⟩
  · rw [total_charge _ _ _ _ _ one_pos hc hw hn]
    have := pi_pos; field_simp
  · have h := steady_axis_ratio (M * (w ^ 2 * n) / (π ^ 3 * (q * n / w) ^ 2)) w n 1 (q * n / w) R one_pos hc hn
    have e : q * n / w * w / (1 * n) = q := by field_simp
    rwa [e] at h

/-! ## 3. What would fix it: pressure (B1) or a distribution that depends on energy alone (C1) -/

/-- P-STAT: the density's level surfaces are the equipotentials, so the shape is an output -/
theorem pressure_fixes_shape {X : Type*} (h : ℝ → ℝ) (hh : Monotone h) (r Phi : X → ℝ) (C : ℝ)
    (hst : ∀ p, h (r p) + Phi p = C) (p p' : X) : r p = r p' ↔ Phi p = Phi p' := by
  constructor
  · intro e; have h1 := hst p; have h2 := hst p'; rw [e] at h1; linarith
  · intro e; apply hh.injective; have h1 := hst p; have h2 := hst p'; rw [e] at h1; linarith

/-- C1: with f = F(v^2/2 + Phi) the density depends on place only through the potential -/
theorem energy_only_fixes_shape {X : Type*} (F : ℝ → ℝ) (Phi : X → ℝ) (p p' : X) (e : F (Phi p) = F (Phi p')) :
    (∫ v : ℝ, 4 * π * v ^ 2 * F (v ^ 2 / 2 + Phi p)) = ∫ v : ℝ, 4 * π * v ^ 2 * F (v ^ 2 / 2 + Phi p') := by rw [e]

/-! ## 4. The standing clock (A1): the law's own charge sits in the disc, not in a round cloud -/

/-- P-LAW above a wide flat disc: where the baryons' pull no longer changes with height, neither does the law's pull,
so there is no cold charge there; all of it lies among the baryons -/
theorem standing_charge_in_the_disc (a0 g1 g2 gN : ℝ) (ha : 0 < a0) (h1 : 0 < g1) (h2 : 0 < g2)
    (e1 : g1 ^ 2 / (a0 + g1) = gN) (e2 : g2 ^ 2 / (a0 + g2) = gN) : g2 - g1 = 1 := by
  have p1 : a0 + g1 ≠ 0 := by positivity
  have p2 : a0 + g2 ≠ 0 := by positivity
  rw [← e2, div_eq_div_iff p1 p2] at e1
  have : (g2 - g1) * (a0 * (g1 + g2) + g1 * g2) = 0 := by linarith [e1]
  rcases mul_eq_zero.mp this with h | h
  · exact h
  · have : 0 < a0 * (g1 + g2) + g1 * g2 := by positivity
    linarith

end SHO24

#print axioms SHO24.clock_equation
#print axioms SHO24.element_moves_with_clock
#print axioms SHO24.falling_keeps_shape
#print axioms SHO24.invariant_steady
#print axioms SHO24.gauss
#print axioms SHO24.rho_closed
#print axioms SHO24.steady_axis_ratio
#print axioms SHO24.total_charge
#print axioms SHO24.every_axis_ratio
#print axioms SHO24.pressure_fixes_shape
#print axioms SHO24.energy_only_fixes_shape
#print axioms SHO24.standing_charge_in_the_disc
