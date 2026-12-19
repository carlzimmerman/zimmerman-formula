/-
DSR1: Lean certificate for the quantum-group / kappa-Poincare audit of the
deformation-parameter route to kappa = 1/2.

Certified algebra (no physics assumption is smuggled into the arithmetic):
  * branch identity        a0 = xi c H,  H^2 = 8 pi G rho/3  =>  kappa = xi sqrt(8 pi/3);
  * exact target branch    kappa = 1/2  <=>  xi = 1/sqrt(32 pi/3) = 1/Z;
  * KMS temperature        T = kappa c^2/(d k_B), kappa = d hbar H/(2 pi c^2)  =>  T = hbar H/(2 pi k_B);
  * TVP-T                  a_T = c k_B T/hbar  =>  a_T = c H/(2 pi);
  * DSR-KMS alone          kappa = sqrt(2/(3 pi)) = 0.460659 < 1/2, gap > 1/100;
  * Maxwellian completion  a0 = (c H/(2 pi)) sqrt(3 pi/8) = (1/2) c sqrt(G rho);
  * necessity              kappa = 1/2  <=>  the moment ratio is exactly sqrt(3 pi/8);
  * robustness             any correction |delta| <= 1/100 cannot reach 1/2 from the KMS branch;
  * two parameters         kappa^{-1} = R log q is injective in q at fixed R (Lambda does not fix kappa);
  * Casimir period         the kappa-Poincare Casimir has imaginary period 2 pi i kappa;
  * DSR acceleration scale a_kappa = kappa c^3/hbar = d c H/(2 pi) for that kappa;
  * hierarchy              a0/a_kappa = hbar H/(Z kappa c^2) generally, = 2 pi/(d Z) at the horizon;
  * exclusion              kappa c^2 = hbar H (the maximum momentum energy is the dS scale);
  * natural branches       surface gravity, KMS circumference, and temperature root are all != 1/2.

NOT certified: that the kappa-Minkowski algebra is the correct horizon algebra, that
T = kappa c^2/(2 pi k_B) is the physical KMS temperature, that the velocity ensemble is
Maxwellian, or any measured number.  Those are physics/model statements.  Information only;
no gate word; frozen v3s kappa = 1/2 FITTED; footings never pooled.
-/

import Mathlib

namespace DSR1

open Real Complex

/-- sqrt(8 pi/3) * sqrt(3 pi/8) = pi. -/
theorem sqrt_83_mul_sqrt_38 :
    Real.sqrt (8 * Real.pi / 3) * Real.sqrt (3 * Real.pi / 8) = Real.pi := by
  rw [← Real.sqrt_mul (by positivity)]
  rw [show 8 * Real.pi / 3 * (3 * Real.pi / 8) = Real.pi ^ 2 by ring]
  rw [Real.sqrt_sq (le_of_lt Real.pi_pos)]

/-- The same identity with the argument order Lean produces after field_simp. -/
theorem sqrt_83_mul_sqrt_38' :
    Real.sqrt (8 * Real.pi / 3) * Real.sqrt (Real.pi * 3 / 8) = Real.pi := by
  rw [show Real.pi * 3 / 8 = 3 * Real.pi / 8 by ring]
  exact sqrt_83_mul_sqrt_38

/-- (sqrt(8 pi/3)/(2 pi)) * sqrt(3 pi/8) = 1/2. -/
theorem iso_div :
    Real.sqrt (8 * Real.pi / 3) / (2 * Real.pi) * Real.sqrt (3 * Real.pi / 8) = 1 / 2 := by
  rw [div_mul_eq_mul_div, sqrt_83_mul_sqrt_38]
  field_simp

/-- sqrt(8 pi/3) = 2 pi sqrt(2/(3 pi)). -/
theorem sqrt_83_eq :
    Real.sqrt (8 * Real.pi / 3) = 2 * Real.pi * Real.sqrt (2 / (3 * Real.pi)) := by
  rw [Real.sqrt_eq_iff_eq_sq (by positivity) (by positivity)]
  rw [mul_pow, Real.sq_sqrt (by positivity)]
  field_simp
  ring

/-- sqrt(8 pi/3)/(2 pi) = sqrt(2/(3 pi)). -/
theorem kms_kappa_key :
    Real.sqrt (8 * Real.pi / 3) / (2 * Real.pi) = Real.sqrt (2 / (3 * Real.pi)) := by
  rw [sqrt_83_eq]
  field_simp [Real.pi_ne_zero]

/-- Branch identity: a0 = xi * c * H with H = sqrt(8 pi G rho / 3) gives
kappa = xi * sqrt(8 pi / 3). -/
theorem kappa_branch (a0 xi c G rho H : ℝ)
    (hc : 0 < c) (hG : 0 < G) (hrho : 0 < rho)
    (hH : H = Real.sqrt (8 * Real.pi * G * rho / 3))
    (ha : a0 = xi * c * H) :
    a0 / (c * Real.sqrt (G * rho)) = xi * Real.sqrt (8 * Real.pi / 3) := by
  have hGr : 0 < G * rho := mul_pos hG hrho
  have hsq : Real.sqrt (G * rho) ≠ 0 := (Real.sqrt_pos.mpr hGr).ne'
  have hcne : c ≠ 0 := hc.ne'
  have hsplit : Real.sqrt (8 * Real.pi * G * rho / 3)
      = Real.sqrt (8 * Real.pi / 3) * Real.sqrt (G * rho) := by
    rw [show 8 * Real.pi * G * rho / 3 = (8 * Real.pi / 3) * (G * rho) by ring]
    rw [Real.sqrt_mul (by positivity)]
  rw [ha, hH, hsplit]
  field_simp [hcne, hsq]

/-- The exact branch coefficient that gives kappa = 1/2 is xi = 1/Z. -/
theorem half_iff_xi (xi : ℝ) :
    xi * Real.sqrt (8 * Real.pi / 3) = 1 / 2 ↔
      xi = 1 / Real.sqrt (32 * Real.pi / 3) := by
  have hs : 0 < Real.sqrt (8 * Real.pi / 3) := by positivity
  have h2s : 2 * Real.sqrt (8 * Real.pi / 3) = Real.sqrt (32 * Real.pi / 3) := by
    rw [show (32 : ℝ) * Real.pi / 3 = 4 * (8 * Real.pi / 3) by ring]
    rw [Real.sqrt_mul (by norm_num : (0 : ℝ) ≤ 4)]
    norm_num
  constructor
  · intro h
    have hxi : xi = (1 / 2) / Real.sqrt (8 * Real.pi / 3) :=
      (eq_div_iff hs.ne').mpr h
    rw [hxi, ← h2s]
    field_simp
  · intro h
    rw [h, ← h2s]
    field_simp [hs.ne']

/-- KMS temperature of the kappa-Minkowski algebra in d spatial dimensions:
T = kappa c^2/(d k_B).  The modular function of kappa-Minkowski is
exp(-d p_0/kappa), so the flow rate is d/kappa; with
kappa = d hbar H/(2 pi c^2) the temperature is the de Sitter temperature. -/
theorem kms_temperature_general (kappa hbar c kB T H d : ℝ)
    (hd : d ≠ 0) (hh : hbar ≠ 0) (hc : c ≠ 0) (hk : kB ≠ 0)
    (hT : T = kappa * c ^ 2 / (d * kB))
    (hkappa : kappa = d * hbar * H / (2 * Real.pi * c ^ 2)) :
    T = hbar * H / (2 * Real.pi * kB) := by
  rw [hT, hkappa]
  field_simp [hd, hh, hc, hk]

/-- The 4D case d = 3. -/
theorem kms_temperature_d3 (kappa hbar c kB T H : ℝ)
    (hh : hbar ≠ 0) (hc : c ≠ 0) (hk : kB ≠ 0)
    (hT : T = kappa * c ^ 2 / (3 * kB))
    (hkappa : kappa = 3 * hbar * H / (2 * Real.pi * c ^ 2)) :
    T = hbar * H / (2 * Real.pi * kB) := by
  rw [hT, hkappa]
  field_simp [hh, hc, hk]

/-- The thermal acceleration a_T = c k_B T / hbar at the de Sitter temperature
is a_T = c H / (2 pi), i.e. TVP-T. -/
theorem kms_acceleration (aT c hbar kB T H : ℝ)
    (hh : hbar ≠ 0) (hk : kB ≠ 0)
    (hT : T = hbar * H / (2 * Real.pi * kB))
    (ha : aT = c * kB * T / hbar) :
    aT = c * H / (2 * Real.pi) := by
  rw [ha, hT]
  field_simp [hh, hk]

/-- DSR-KMS alone (no Gaussian moment factor): kappa = sqrt(2 / (3 pi)). -/
theorem kms_kappa (a0 c G rho H : ℝ)
    (hc : 0 < c) (hG : 0 < G) (hrho : 0 < rho)
    (hH : H = Real.sqrt (8 * Real.pi * G * rho / 3))
    (ha : a0 = c * H / (2 * Real.pi)) :
    a0 / (c * Real.sqrt (G * rho)) = Real.sqrt (2 / (3 * Real.pi)) := by
  have hGr : 0 < G * rho := mul_pos hG hrho
  have hsq : Real.sqrt (G * rho) ≠ 0 := (Real.sqrt_pos.mpr hGr).ne'
  have hcne : c ≠ 0 := hc.ne'
  have hsplit : Real.sqrt (8 * Real.pi * G * rho / 3)
      = Real.sqrt (8 * Real.pi / 3) * Real.sqrt (G * rho) := by
    rw [show 8 * Real.pi * G * rho / 3 = (8 * Real.pi / 3) * (G * rho) by ring]
    rw [Real.sqrt_mul (by positivity)]
  calc
    a0 / (c * Real.sqrt (G * rho))
        = (c * H / (2 * Real.pi)) / (c * Real.sqrt (G * rho)) := by rw [ha]
    _ = (c * (Real.sqrt (8 * Real.pi / 3) * Real.sqrt (G * rho)) / (2 * Real.pi))
          / (c * Real.sqrt (G * rho)) := by rw [hH, hsplit]
    _ = Real.sqrt (8 * Real.pi / 3) / (2 * Real.pi) := by
      field_simp [hcne, hsq]
    _ = Real.sqrt (2 / (3 * Real.pi)) := kms_kappa_key

/-- The DSR-KMS branch is strictly below 1/2, with a gap larger than 1/100. -/
theorem kms_gap : Real.sqrt (2 / (3 * Real.pi)) < (49 : ℝ) / 100 := by
  rw [Real.sqrt_lt' (by norm_num : (0 : ℝ) < (49 : ℝ) / 100)]
  rw [div_lt_iff₀ (by positivity : (0 : ℝ) < 3 * Real.pi)]
  nlinarith [Real.pi_gt_d6]

theorem kms_ne_half : Real.sqrt (2 / (3 * Real.pi)) ≠ 1 / 2 := by
  have h := kms_gap
  linarith

/-- Adding the 3D Maxwellian moment ratio sqrt(3 pi / 8) lands exactly on 1/2. -/
theorem gaussian_completion (a0 aT c G rho H : ℝ)
    (hc : 0 < c) (hG : 0 < G) (hrho : 0 < rho)
    (hH : H = Real.sqrt (8 * Real.pi * G * rho / 3))
    (haT : aT = c * H / (2 * Real.pi))
    (ha0 : a0 = aT * Real.sqrt (3 * Real.pi / 8)) :
    a0 = (1 / 2) * c * Real.sqrt (G * rho) := by
  have hGr : 0 < G * rho := mul_pos hG hrho
  have hsq : Real.sqrt (G * rho) ≠ 0 := (Real.sqrt_pos.mpr hGr).ne'
  have hcne : c ≠ 0 := hc.ne'
  have hsplit : Real.sqrt (8 * Real.pi * G * rho / 3)
      = Real.sqrt (8 * Real.pi / 3) * Real.sqrt (G * rho) := by
    rw [show 8 * Real.pi * G * rho / 3 = (8 * Real.pi / 3) * (G * rho) by ring]
    rw [Real.sqrt_mul (by positivity)]
  calc
    a0 = aT * Real.sqrt (3 * Real.pi / 8) := ha0
    _ = (c * H / (2 * Real.pi)) * Real.sqrt (3 * Real.pi / 8) := by rw [haT]
    _ = (c * (Real.sqrt (8 * Real.pi / 3) * Real.sqrt (G * rho)) / (2 * Real.pi))
          * Real.sqrt (3 * Real.pi / 8) := by rw [hH, hsplit]
    _ = (1 / 2) * c * Real.sqrt (G * rho) := by
      field_simp [hcne, hsq]
      rw [show Real.sqrt (8 * Real.pi / 3) * Real.sqrt (Real.pi * 3 / 8)
          = Real.pi from sqrt_83_mul_sqrt_38']

/-- The Maxwellian moment ratio is necessary and sufficient for kappa = 1/2
on the DSR-KMS branch. -/
theorem kms_half_iff_ratio (a0 c G rho H r : ℝ)
    (hc : 0 < c) (hG : 0 < G) (hrho : 0 < rho)
    (hH : H = Real.sqrt (8 * Real.pi * G * rho / 3))
    (ha0 : a0 = (c * H / (2 * Real.pi)) * r) :
    a0 / (c * Real.sqrt (G * rho)) = 1 / 2 ↔
      r = Real.sqrt (3 * Real.pi / 8) := by
  have hGr : 0 < G * rho := mul_pos hG hrho
  have hsq : Real.sqrt (G * rho) ≠ 0 := (Real.sqrt_pos.mpr hGr).ne'
  have hcne : c ≠ 0 := hc.ne'
  have hsplit : Real.sqrt (8 * Real.pi * G * rho / 3)
      = Real.sqrt (8 * Real.pi / 3) * Real.sqrt (G * rho) := by
    rw [show 8 * Real.pi * G * rho / 3 = (8 * Real.pi / 3) * (G * rho) by ring]
    rw [Real.sqrt_mul (by positivity)]
  have hkappa : a0 / (c * Real.sqrt (G * rho))
      = r * Real.sqrt (2 / (3 * Real.pi)) := by
    calc
      a0 / (c * Real.sqrt (G * rho))
          = ((c * H / (2 * Real.pi)) * r) / (c * Real.sqrt (G * rho)) := by rw [ha0]
      _ = ((c * (Real.sqrt (8 * Real.pi / 3) * Real.sqrt (G * rho)) / (2 * Real.pi)) * r)
            / (c * Real.sqrt (G * rho)) := by rw [hH, hsplit]
      _ = r * (Real.sqrt (8 * Real.pi / 3) / (2 * Real.pi)) := by
        field_simp [hcne, hsq]
      _ = r * Real.sqrt (2 / (3 * Real.pi)) := by rw [kms_kappa_key]
  have hs : 0 < Real.sqrt (2 / (3 * Real.pi)) := by positivity
  have hsqrt : Real.sqrt (3 * Real.pi / 8) = 1 / (2 * Real.sqrt (2 / (3 * Real.pi))) := by
    rw [Real.sqrt_eq_iff_eq_sq (by positivity) (by positivity)]
    rw [div_pow, mul_pow, Real.sq_sqrt (by positivity)]
    field_simp
    ring
  rw [hkappa]
  constructor
  · intro h
    have hr : r = 1 / (2 * Real.sqrt (2 / (3 * Real.pi))) := by
      field_simp [hs.ne'] at h ⊢
      linarith
    rw [hr, ← hsqrt]
  · intro h
    rw [h, hsqrt]
    field_simp [hs.ne']

/-- Robust gap: any correction of size at most 1/100 cannot move the DSR-KMS
branch onto 1/2. -/
theorem robust_gap (δ : ℝ) (hδ : |δ| ≤ 1 / 100) :
    Real.sqrt (2 / (3 * Real.pi)) + δ ≠ 1 / 2 := by
  have hgap : 1 / 2 - Real.sqrt (2 / (3 * Real.pi)) > 1 / 100 := by
    have h := kms_gap
    linarith
  intro h
  have hδ' := abs_le.mp hδ
  have : δ = 1 / 2 - Real.sqrt (2 / (3 * Real.pi)) := by linarith
  linarith [hδ'.2]

/-- At a fixed de Sitter radius R, the contraction relation kappa^{-1} = R log q
is injective in q: Lambda does not fix the quantum deformation parameter. -/
theorem two_parameter_injective (R q1 q2 : ℝ)
    (hR : 0 < R) (hq1 : 0 < q1) (hq2 : 0 < q2)
    (hq1' : q1 ≠ 1) (hq2' : q2 ≠ 1)
    (h : 1 / (R * Real.log q1) = 1 / (R * Real.log q2)) :
    q1 = q2 := by
  have hl1 : Real.log q1 ≠ 0 := by
    intro h0
    apply hq1'
    rw [← Real.exp_log hq1, h0, Real.exp_zero]
  have hl2 : Real.log q2 ≠ 0 := by
    intro h0
    apply hq2'
    rw [← Real.exp_log hq2, h0, Real.exp_zero]
  have hlog : Real.log q1 = Real.log q2 := by
    field_simp [hR.ne', hl1, hl2] at h
    linarith
  calc q1 = Real.exp (Real.log q1) := (Real.exp_log hq1).symm
    _ = Real.exp (Real.log q2) := by rw [hlog]
    _ = q2 := Real.exp_log hq2

/-- The squared sinh form of the kappa-Poincare Casimir:
(2 kappa sinh(z/(2 kappa)))^2 = kappa^2 (e^(z/kappa) - 2 + e^(-z/kappa)). -/
theorem sinh_sq_form (κ z : ℂ) (hκ : κ ≠ 0) :
    (2 * κ * Complex.sinh (z / (2 * κ))) ^ 2
      = κ ^ 2 * (Complex.exp (z / κ) - 2 + Complex.exp (-(z / κ))) := by
  have hz : z / (2 * κ) = (1 / 2 : ℂ) * (z / κ) := by
    field_simp [hκ]
  have hw : Complex.exp ((1 / 2 : ℂ) * (z / κ))
      * Complex.exp ((1 / 2 : ℂ) * (z / κ)) = Complex.exp (z / κ) := by
    rw [← Complex.exp_add]
    congr 1
    ring
  have hw' : Complex.exp (-((1 / 2 : ℂ) * (z / κ)))
      * Complex.exp (-((1 / 2 : ℂ) * (z / κ))) = Complex.exp (-(z / κ)) := by
    rw [← Complex.exp_add]
    congr 1
    ring
  have hcross : Complex.exp ((1 / 2 : ℂ) * (z / κ))
      * Complex.exp (-((1 / 2 : ℂ) * (z / κ))) = 1 := by
    rw [← Complex.exp_add]
    have hzero : (1 / 2 : ℂ) * (z / κ) + -((1 / 2 : ℂ) * (z / κ)) = 0 := by ring
    rw [hzero, Complex.exp_zero]
  have hcross2 : 2 * Complex.exp ((1 / 2 : ℂ) * (z / κ))
      * Complex.exp (-((1 / 2 : ℂ) * (z / κ))) = 2 := by
    rw [mul_assoc, hcross, mul_one]
  have hmain : (Complex.exp ((1 / 2 : ℂ) * (z / κ))
      - Complex.exp (-((1 / 2 : ℂ) * (z / κ)))) ^ 2
      = Complex.exp (z / κ) - 2 + Complex.exp (-(z / κ)) := by
    rw [sub_sq, pow_two, pow_two, hw, hw', hcross2]
  calc
    (2 * κ * Complex.sinh (z / (2 * κ))) ^ 2
        = (κ * (Complex.exp ((1 / 2 : ℂ) * (z / κ))
            - Complex.exp (-((1 / 2 : ℂ) * (z / κ))))) ^ 2 := by
          unfold Complex.sinh
          rw [hz]
          field_simp [hκ]
    _ = κ ^ 2 * (Complex.exp ((1 / 2 : ℂ) * (z / κ))
          - Complex.exp (-((1 / 2 : ℂ) * (z / κ)))) ^ 2 := by ring
    _ = κ ^ 2 * (Complex.exp (z / κ) - 2 + Complex.exp (-(z / κ))) := by
      rw [hmain]

/-- The kappa-Poincare Casimir in the bicrossproduct basis, written in the
exponential form equivalent to (2 kappa sinh(P0/(2 kappa)))^2 - P^2 e^(P0/kappa). -/
noncomputable def kCasimir (κ P0 P : ℂ) : ℂ :=
  κ ^ 2 * (Complex.exp (P0 / κ) - 2 + Complex.exp (-(P0 / κ)))
    - P ^ 2 * Complex.exp (P0 / κ)

/-- The Casimir is periodic in P0 with imaginary period 2 pi i kappa. -/
theorem kCasimir_period (κ P0 P : ℂ) (hκ : κ ≠ 0) :
    kCasimir κ (P0 + 2 * (Real.pi : ℂ) * κ * Complex.I) P = kCasimir κ P0 P := by
  unfold kCasimir
  have h1 : (P0 + 2 * (Real.pi : ℂ) * κ * Complex.I) / κ
      = P0 / κ + 2 * (Real.pi : ℂ) * Complex.I := by
    field_simp [hκ]
  rw [h1]
  rw [show -(P0 / κ + 2 * (Real.pi : ℂ) * Complex.I)
      = -(P0 / κ) + -(2 * (Real.pi : ℂ) * Complex.I) by ring]
  have hplus : Complex.exp (2 * (Real.pi : ℂ) * Complex.I) = 1 :=
    Complex.exp_two_pi_mul_I
  have hminus : Complex.exp (-(2 * (Real.pi : ℂ) * Complex.I)) = 1 := by
    rw [Complex.exp_neg, hplus, inv_one]
  rw [Complex.exp_add, Complex.exp_add, hplus, hminus]
  ring

/-- The DSR deformation acceleration scale a_kappa = kappa c^3/hbar with
kappa = d hbar H/(2 pi c^2).  This is the scale at which the DSR correction is
O(1); it is not Caianiello's particle-mass maximum m c^3/hbar. -/
theorem dsr_acceleration_scale (akappa κ c hbar H d : ℝ)
    (hc : c ≠ 0) (hh : hbar ≠ 0) (hd : d ≠ 0)
    (ha : akappa = κ * c ^ 3 / hbar)
    (hκ : κ = d * hbar * H / (2 * Real.pi * c ^ 2)) :
    akappa = d * c * H / (2 * Real.pi) := by
  rw [ha, hκ]
  field_simp [hc, hh, hd]

/-- The 4D case d = 3: a_kappa = 3 c H/(2 pi). -/
theorem dsr_acceleration_scale_d3 (akappa κ c hbar H : ℝ)
    (hc : c ≠ 0) (hh : hbar ≠ 0)
    (ha : akappa = κ * c ^ 3 / hbar)
    (hκ : κ = 3 * hbar * H / (2 * Real.pi * c ^ 2)) :
    akappa = 3 * c * H / (2 * Real.pi) := by
  rw [ha, hκ]
  field_simp [hc, hh]

/-- a_T = c k_B T / hbar equals c H / (2 pi) iff the temperature is the de Sitter
temperature: this is the exact equivalence of the DSR-KMS chain with TVP-T. -/
theorem kms_equiv_tvpt (aT c hbar kB T H : ℝ)
    (hc : c ≠ 0) (hh : hbar ≠ 0) (hk : kB ≠ 0)
    (ha : aT = c * kB * T / hbar) :
    aT = c * H / (2 * Real.pi) ↔ T = hbar * H / (2 * Real.pi * kB) := by
  constructor
  · intro h
    have h' : c * kB * T / hbar = c * H / (2 * Real.pi) := by
      rw [← ha]
      exact h
    field_simp [hc, hh, hk] at h' ⊢
    linarith
  · intro h
    rw [ha, h]
    field_simp [hh, hk]

/-- sqrt(8 pi / 3) is greater than 2. -/
theorem sqrt_83_gt_two : 2 < Real.sqrt (8 * Real.pi / 3) := by
  rw [Real.lt_sqrt (by norm_num : (0 : ℝ) ≤ 2)]
  nlinarith [Real.pi_gt_d6]

theorem surface_gravity_ne_half : Real.sqrt (8 * Real.pi / 3) ≠ 1 / 2 := by
  have h := sqrt_83_gt_two
  linarith

theorem temperature_root_ne_half : 2 * Real.sqrt (8 * Real.pi / 3) ≠ 1 / 2 := by
  have h := sqrt_83_gt_two
  linarith

theorem pi_ne_half : (Real.pi : ℝ) ≠ 1 / 2 := by
  have h := Real.pi_gt_d6
  linarith

/-- The three natural DSR branches (surface gravity, KMS circumference, and the
Class-3 temperature root) are all different from 1/2. -/
theorem dsr_branches_ne_half :
    Real.sqrt (8 * Real.pi / 3) ≠ 1 / 2 ∧
      Real.sqrt (2 / (3 * Real.pi)) ≠ 1 / 2 ∧
      2 * Real.sqrt (8 * Real.pi / 3) ≠ 1 / 2 := by
  exact ⟨surface_gravity_ne_half, kms_ne_half, temperature_root_ne_half⟩

/-- The DSR hierarchy identity: a0 / a_max = hbar H / (Z kappa c^2) when
a0 = c H / Z and a_max = kappa c^3 / hbar. -/
theorem hierarchy_ratio (a0 amax κ c hbar H Z : ℝ)
    (hc : c ≠ 0) (hh : hbar ≠ 0) (hZ : 0 < Z)
    (ha0 : a0 = c * H / Z)
    (hamax : amax = κ * c ^ 3 / hbar) :
    a0 / amax = hbar * H / (Z * κ * c ^ 2) := by
  rw [ha0, hamax]
  field_simp [hc, hh, hZ.ne']

/-- Contrapositive form of the two-parameter theorem: distinct quantum deformation
parameters at the same radius give distinct kappa. -/
theorem two_parameter_family (R q1 q2 : ℝ)
    (hR : 0 < R) (hq1 : 0 < q1) (hq2 : 0 < q2)
    (hq1' : q1 ≠ 1) (hq2' : q2 ≠ 1) (hq : q1 ≠ q2) :
    1 / (R * Real.log q1) ≠ 1 / (R * Real.log q2) := by
  intro h
  exact hq (two_parameter_injective R q1 q2 hR hq1 hq2 hq1' hq2' h)

/-- The kappa-Poincare maximum momentum energy p_max c = kappa c^2 for the
horizon-KMS deformation kappa = d hbar H/(2 pi c^2): a Lambda-fixed deformation
has a Hubble-scale cutoff. -/
theorem pmax_energy (κ c hbar H d : ℝ) (hc : c ≠ 0) (hd : d ≠ 0)
    (hκ : κ = d * hbar * H / (2 * Real.pi * c ^ 2)) :
    κ * c ^ 2 = d * hbar * H / (2 * Real.pi) := by
  rw [hκ]
  field_simp [hc, hd]

/-- The horizon-KMS hierarchy: a0/a_kappa = 2 pi/(d Z) when a0 = c H/Z and
a_kappa = d c H/(2 pi).  For d = 3 this is 0.3619, i.e. the deformation is
O(1) at the horizon, not perturbative. -/
theorem hierarchy_at_horizon (a0 akappa c H Z d : ℝ)
    (hc : c ≠ 0) (hH : H ≠ 0) (hZ : 0 < Z) (hd : d ≠ 0)
    (ha0 : a0 = c * H / Z)
    (hak : akappa = d * c * H / (2 * Real.pi)) :
    a0 / akappa = 2 * Real.pi / (d * Z) := by
  rw [ha0, hak]
  field_simp [hc, hH, hZ.ne', hd]

/-- The "deformation length = dS radius" branch a_T = c H/3 (d = 3) gives
kappa = sqrt(8 pi/3)/3 = 0.964817, which is not 1/2 either. -/
theorem radius_branch_ne_half : Real.sqrt (8 * Real.pi / 3) / 3 ≠ 1 / 2 := by
  have h := sqrt_83_gt_two
  intro hh
  nlinarith

/-- The "deformation length = dS radius" branch a0 = c H/3 gives
kappa = sqrt(8 pi/3)/3 exactly. -/
theorem radius_branch_kappa (a0 c G rho H : ℝ)
    (hc : 0 < c) (hG : 0 < G) (hrho : 0 < rho)
    (hH : H = Real.sqrt (8 * Real.pi * G * rho / 3))
    (ha : a0 = c * H / 3) :
    a0 / (c * Real.sqrt (G * rho)) = Real.sqrt (8 * Real.pi / 3) / 3 := by
  have hGr : 0 < G * rho := mul_pos hG hrho
  have hsq : Real.sqrt (G * rho) ≠ 0 := (Real.sqrt_pos.mpr hGr).ne'
  have hcne : c ≠ 0 := hc.ne'
  have hsplit : Real.sqrt (8 * Real.pi * G * rho / 3)
      = Real.sqrt (8 * Real.pi / 3) * Real.sqrt (G * rho) := by
    rw [show 8 * Real.pi * G * rho / 3 = (8 * Real.pi / 3) * (G * rho) by ring]
    rw [Real.sqrt_mul (by positivity)]
  rw [ha, hH, hsplit]
  field_simp [hcne, hsq]

/-- At the d = 3 horizon-KMS point kappa = 3 hbar H/(2 pi c^2), the quantum-group
contraction parameter is q = exp(2 pi/3). -/
theorem q_d3 (q κ hbar c H : ℝ)
    (hc : c ≠ 0) (hh : hbar ≠ 0) (hH : H ≠ 0) (_hκ : κ ≠ 0)
    (hq : q = Real.exp (hbar * H / (κ * c ^ 2)))
    (hκeq : κ = 3 * hbar * H / (2 * Real.pi * c ^ 2)) :
    q = Real.exp (2 * Real.pi / 3) := by
  rw [hq, hκeq]
  congr 1
  field_simp [hc, hh, hH]

end DSR1

#print axioms DSR1.sqrt_83_mul_sqrt_38
#print axioms DSR1.sqrt_83_mul_sqrt_38'
#print axioms DSR1.iso_div
#print axioms DSR1.sqrt_83_eq
#print axioms DSR1.kms_kappa_key
#print axioms DSR1.kappa_branch
#print axioms DSR1.half_iff_xi
#print axioms DSR1.kms_temperature_general
#print axioms DSR1.kms_temperature_d3
#print axioms DSR1.kms_acceleration
#print axioms DSR1.kms_kappa
#print axioms DSR1.kms_gap
#print axioms DSR1.kms_ne_half
#print axioms DSR1.gaussian_completion
#print axioms DSR1.kms_half_iff_ratio
#print axioms DSR1.robust_gap
#print axioms DSR1.two_parameter_injective
#print axioms DSR1.sinh_sq_form
#print axioms DSR1.kCasimir_period
#print axioms DSR1.dsr_acceleration_scale
#print axioms DSR1.dsr_acceleration_scale_d3
#print axioms DSR1.kms_equiv_tvpt
#print axioms DSR1.sqrt_83_gt_two
#print axioms DSR1.surface_gravity_ne_half
#print axioms DSR1.temperature_root_ne_half
#print axioms DSR1.pi_ne_half
#print axioms DSR1.dsr_branches_ne_half
#print axioms DSR1.hierarchy_ratio
#print axioms DSR1.two_parameter_family
#print axioms DSR1.pmax_energy
#print axioms DSR1.hierarchy_at_horizon
#print axioms DSR1.radius_branch_ne_half
#print axioms DSR1.radius_branch_kappa
#print axioms DSR1.q_d3
