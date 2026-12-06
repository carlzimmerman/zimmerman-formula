import Mathlib
/-!
KLN1: the kappa chain in Lean with ONE postulate.

What this file certifies (formal algebra and special-relativity kinematics only):
* Part 1: the horizon of a uniformly accelerated observer at distance c^2 / a is a THEOREM of special
  relativity here (hyperbolic motion), not an assumption. The four-velocity normalisation and the
  proper-acceleration magnitude a are also checked from the derivatives of sinh and cosh.
* Part 2: the special-relativity figure gamma = 3/2, v^2 = (5/9) c^2 at alpha = c^2 / (2 L) over L.
* Part 3: the chain from ONE physical assumption, `Postulate` (the horizon distance c^2 / a0 equals twice
  the vacuum length c / sqrt(G rho)), to kappa = 1/2, and with Einstein's vacuum relation (hypothesis
  `EINSTEIN`) to Lambda = 32 pi a0^2 / c^4.
* The centrepiece `postulate_iff_half`: the postulate and kappa = 1/2 are the SAME statement in other words.
  The one half is NOT derived from first principles; it stays FITTED. The postulate is a hypothesis of
  the theorems, never an `axiom`. No proof assistant can certify that nature obeys the postulate.

No `sorry`, no `axiom`, no `admit`, no `native_decide`.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
-/
open Real

namespace KLN1

/-! ## Part 1: hyperbolic motion and its horizon (special relativity, checked, not assumed) -/

/-- coordinate time of the uniformly accelerated worldline, t(tau) = (c / a) sinh(a tau / c). -/
noncomputable def tW (c a τ : ℝ) : ℝ := (c / a) * sinh (a * τ / c)
/-- position of the uniformly accelerated worldline, x(tau) = (c^2 / a) cosh(a tau / c). -/
noncomputable def xW (c a τ : ℝ) : ℝ := (c ^ 2 / a) * cosh (a * τ / c)

/-- 1(a): the worldline is the hyperbola x^2 - c^2 t^2 = (c^2 / a)^2. -/
theorem worldline_hyperbola (c a τ : ℝ) :
    xW c a τ ^ 2 - c ^ 2 * tW c a τ ^ 2 = (c ^ 2 / a) ^ 2 := by
  have h := Real.cosh_sq_sub_sinh_sq (a * τ / c)
  have e : xW c a τ ^ 2 - c ^ 2 * tW c a τ ^ 2
      = (c ^ 2 / a) ^ 2 * (cosh (a * τ / c) ^ 2 - sinh (a * τ / c) ^ 2) := by
    unfold xW tW; ring
  rw [e, h, mul_one]

/-- 1(b): x - c t = (c^2 / a) exp(-a tau / c). -/
theorem worldline_null_coordinate (c a τ : ℝ) :
    xW c a τ - c * tW c a τ = (c ^ 2 / a) * exp (-(a * τ / c)) := by
  have h := Real.cosh_sub_sinh (a * τ / c)
  have e : xW c a τ - c * tW c a τ = (c ^ 2 / a) * (cosh (a * τ / c) - sinh (a * τ / c)) := by
    unfold xW tW; ring
  rw [e, h]

/-- 1(b): x - c t > 0 for every tau, so the worldline never reaches the null line x = c t. -/
theorem worldline_never_reaches_null_line (c a τ : ℝ) (hc : 0 < c) (ha : 0 < a) :
    0 < xW c a τ - c * tW c a τ := by
  rw [worldline_null_coordinate]; positivity

/-- 1(c), part one: a right-moving light signal (t0 + s, x0 + c s) keeps x - c t = x0 - c t0. -/
theorem light_signal_null_coordinate (c t0 x0 s : ℝ) :
    (x0 + c * s) - c * (t0 + s) = x0 - c * t0 := by ring

/-- 1(c): a right-moving light signal sent from any event with x0 <= c t0 never meets the worldline:
there is no tau with x(tau) - c t(tau) = x0 - c t0. -/
theorem horizon_light_never_arrives (c a t0 x0 : ℝ) (hc : 0 < c) (ha : 0 < a) (h0 : x0 ≤ c * t0) :
    ¬ ∃ τ : ℝ, xW c a τ - c * tW c a τ = x0 - c * t0 := by
  rintro ⟨τ, hτ⟩
  have := worldline_never_reaches_null_line c a τ hc ha
  linarith

/-- 1(d): at tau = 0 the observer is at (t, x) = (0, c^2 / a); the horizon point (0, 0) of the null line
x = c t is at distance c^2 / a. -/
theorem horizon_distance_at_rest (c a : ℝ) :
    tW c a 0 = 0 ∧ xW c a 0 = c ^ 2 / a ∧ xW c a 0 - 0 = c ^ 2 / a := by
  unfold tW xW; simp

/-! ### Part 1, optional: four-velocity and proper acceleration (checked) -/

lemma hasDerivAt_arg (c a τ : ℝ) : HasDerivAt (fun s => a * s / c) (a / c) τ := by
  have h : HasDerivAt (fun s => a * s / c) (a * 1 / c) τ := ((hasDerivAt_id τ).const_mul a).div_const c
  rwa [mul_one] at h

/-- dt/dtau = cosh(a tau / c). -/
theorem tW_deriv (c a τ : ℝ) (hc : c ≠ 0) (ha : a ≠ 0) :
    HasDerivAt (fun s => tW c a s) (cosh (a * τ / c)) τ := by
  have h := ((Real.hasDerivAt_sinh (a * τ / c)).comp τ (hasDerivAt_arg c a τ)).const_mul (c / a)
  have e : c / a * (cosh (a * τ / c) * (a / c)) = cosh (a * τ / c) := by field_simp
  rw [e] at h
  unfold tW; exact h

/-- dx/dtau = c sinh(a tau / c). -/
theorem xW_deriv (c a τ : ℝ) (hc : c ≠ 0) (ha : a ≠ 0) :
    HasDerivAt (fun s => xW c a s) (c * sinh (a * τ / c)) τ := by
  have h := ((Real.hasDerivAt_cosh (a * τ / c)).comp τ (hasDerivAt_arg c a τ)).const_mul (c ^ 2 / a)
  have e : c ^ 2 / a * (sinh (a * τ / c) * (a / c)) = c * sinh (a * τ / c) := by field_simp
  rw [e] at h
  unfold xW; exact h

/-- d^2 t / dtau^2 = (a / c) sinh(a tau / c). -/
theorem tW_deriv2 (c a τ : ℝ) :
    HasDerivAt (fun s => cosh (a * s / c)) ((a / c) * sinh (a * τ / c)) τ := by
  have h := (Real.hasDerivAt_cosh (a * τ / c)).comp τ (hasDerivAt_arg c a τ)
  rw [mul_comm] at h; exact h

/-- d^2 x / dtau^2 = a cosh(a tau / c). -/
theorem xW_deriv2 (c a τ : ℝ) (hc : c ≠ 0) :
    HasDerivAt (fun s => c * sinh (a * s / c)) (a * cosh (a * τ / c)) τ := by
  have h := ((Real.hasDerivAt_sinh (a * τ / c)).comp τ (hasDerivAt_arg c a τ)).const_mul c
  have e : c * (cosh (a * τ / c) * (a / c)) = a * cosh (a * τ / c) := by field_simp
  rw [e] at h; exact h

/-- the four-velocity (dt/dtau, dx/dtau) is unit-normalised: c^2 (dt/dtau)^2 - (dx/dtau)^2 = c^2. -/
theorem four_velocity_normalised (c a τ : ℝ) :
    c ^ 2 * cosh (a * τ / c) ^ 2 - (c * sinh (a * τ / c)) ^ 2 = c ^ 2 := by
  have h := Real.cosh_sq_sub_sinh_sq (a * τ / c)
  linear_combination c ^ 2 * h

/-- the four-acceleration has magnitude a: (d^2x/dtau^2)^2 - c^2 (d^2t/dtau^2)^2 = a^2. -/
theorem proper_acceleration_is_a (c a τ : ℝ) (hc : c ≠ 0) :
    (a * cosh (a * τ / c)) ^ 2 - c ^ 2 * ((a / c) * sinh (a * τ / c)) ^ 2 = a ^ 2 := by
  have h := Real.cosh_sq_sub_sinh_sq (a * τ / c)
  have e : (a * cosh (a * τ / c)) ^ 2 - c ^ 2 * ((a / c) * sinh (a * τ / c)) ^ 2
      = a ^ 2 * (cosh (a * τ / c) ^ 2 - sinh (a * τ / c) ^ 2) := by
    field_simp
  rw [e, h, mul_one]

/-! ## Part 2: the special-relativity figure -/

/-- gamma = 1 + alpha (x - x(0)) / c^2 on the worldline, with gamma = cosh(alpha tau / c). -/
theorem gamma_from_distance (c α τ : ℝ) (hc : c ≠ 0) (hα : α ≠ 0) :
    cosh (α * τ / c) = 1 + α * (xW c α τ - xW c α 0) / c ^ 2 := by
  unfold xW; simp; field_simp; ring

/-- with alpha = c^2 / (2 L) held from rest over the distance L: gamma = 3/2 and
v^2 = (c tanh(alpha tau / c))^2 = (5/9) c^2. -/
theorem sr_figure (c L τ : ℝ) (hc : 0 < c) (hL : 0 < L)
    (hx : xW c (c ^ 2 / (2 * L)) τ - xW c (c ^ 2 / (2 * L)) 0 = L) :
    cosh ((c ^ 2 / (2 * L)) * τ / c) = 3 / 2 ∧
      (c * tanh ((c ^ 2 / (2 * L)) * τ / c)) ^ 2 = 5 / 9 * c ^ 2 := by
  have hα : c ^ 2 / (2 * L) ≠ 0 := by positivity
  have hg := gamma_from_distance c (c ^ 2 / (2 * L)) τ hc.ne' hα
  rw [hx] at hg
  have h32 : cosh ((c ^ 2 / (2 * L)) * τ / c) = 3 / 2 := by
    rw [hg]; field_simp; ring
  refine ⟨h32, ?_⟩
  have hs := Real.cosh_sq_sub_sinh_sq ((c ^ 2 / (2 * L)) * τ / c)
  rw [h32] at hs
  rw [Real.tanh_eq_sinh_div_cosh, h32, mul_pow, div_pow]
  have : sinh ((c ^ 2 / (2 * L)) * τ / c) ^ 2 = 5 / 4 := by linarith
  rw [this]; ring

/-- v / c = sqrt(5) / 3 lies between 0.7453 and 0.7454 (the record's v = 0.7454 c, rounded). -/
theorem sr_speed_value : (0.7453 : ℝ) < √5 / 3 ∧ √5 / 3 < (0.7454 : ℝ) := by
  constructor
  · have : (2.2359 : ℝ) < √5 := by
      rw [Real.lt_sqrt (by norm_num)]; norm_num
    linarith
  · have : √5 < (2.2362 : ℝ) := by
      rw [Real.sqrt_lt' (by norm_num)]; norm_num
    linarith

/-! ## Part 3: the chain with ONE postulate -/

/-- the horizon distance of an observer with proper acceleration a (Part 1, `horizon_distance_at_rest`). -/
noncomputable def horizonDistance (c a : ℝ) : ℝ := c ^ 2 / a
/-- L is a vacuum length: L > 0 and G rho L^2 = c^2. -/
def IsVacuumLength (c G ρ L : ℝ) : Prop := 0 < L ∧ G * ρ * L ^ 2 = c ^ 2
/-- the vacuum length c / sqrt(G rho). -/
noncomputable def vacuumLength (c G ρ : ℝ) : ℝ := c / √(G * ρ)
/-- kappa := a0 / (c sqrt(G rho)). -/
noncomputable def kappa (a0 c G ρ : ℝ) : ℝ := a0 / (c * √(G * ρ))
/-- EINSTEIN (hypothesis): Einstein's vacuum relation Lambda = 8 pi G rho / c^2. -/
def EINSTEIN (Λ c G ρ : ℝ) : Prop := Λ = 8 * π * G * ρ / c ^ 2

/-- THE POSTULATE (the one physical assumption; NOT derived): the horizon distance of an observer with
acceleration a0 equals twice the vacuum length. -/
def Postulate (c G ρ a0 : ℝ) : Prop := horizonDistance c a0 = 2 * vacuumLength c G ρ

/-- the generalised postulate: the horizon at n times the vacuum length. -/
def PostulateN (n c G ρ a0 : ℝ) : Prop := horizonDistance c a0 = n * vacuumLength c G ρ

/-- the horizonDistance used in the postulate is the special-relativity horizon distance of Part 1. -/
theorem horizonDistance_is_sr (c a : ℝ) : horizonDistance c a = xW c a 0 - 0 :=
  ((horizon_distance_at_rest c a).2.2).symm

/-- the vacuum length c / sqrt(G rho) is the unique positive solution of G rho L^2 = c^2. -/
theorem vacuumLength_unique (c G ρ L : ℝ) (hc : 0 < c) (hG : 0 < G) (hρ : 0 < ρ) :
    IsVacuumLength c G ρ L ↔ L = vacuumLength c G ρ := by
  have hp : 0 < G * ρ := by positivity
  have hs : 0 < √(G * ρ) := Real.sqrt_pos.2 hp
  have hss : √(G * ρ) ^ 2 = G * ρ := Real.sq_sqrt hp.le
  constructor
  · rintro ⟨hL, h⟩
    have e : c = √(G * ρ) * L := by
      rw [← Real.sqrt_sq hc.le, ← h, Real.sqrt_mul hp.le, Real.sqrt_sq hL.le]
    unfold vacuumLength; rw [e]; field_simp
  · intro h
    refine ⟨by rw [h]; unfold vacuumLength; positivity, ?_⟩
    rw [h]; unfold vacuumLength; field_simp; rw [hss]

/-- kappa = k exactly when a0 = k c sqrt(G rho). -/
lemma kappa_eq_iff (k a0 c G ρ : ℝ) (hc : 0 < c) (hG : 0 < G) (hρ : 0 < ρ) :
    kappa a0 c G ρ = k ↔ a0 = k * c * √(G * ρ) := by
  have hs : 0 < √(G * ρ) := Real.sqrt_pos.2 (by positivity)
  unfold kappa
  rw [div_eq_iff (by positivity)]; constructor <;> intro h <;> linarith

/-- the generalised postulate is equivalent to a0 = c sqrt(G rho) / n. -/
lemma postulateN_iff (n c G ρ a0 : ℝ) (hn : 0 < n) (hc : 0 < c) (hG : 0 < G) (hρ : 0 < ρ)
    (ha : 0 < a0) : PostulateN n c G ρ a0 ↔ a0 = c * √(G * ρ) / n := by
  have hs : 0 < √(G * ρ) := Real.sqrt_pos.2 (by positivity)
  unfold PostulateN horizonDistance vacuumLength
  rw [div_eq_iff ha.ne', eq_div_iff hn.ne']
  constructor
  · intro h
    field_simp at h
    have h2 : c * (a0 * n) = c * (c * √(G * ρ)) := by linear_combination (-c) * h
    exact mul_left_cancel₀ hc.ne' h2
  · intro h
    field_simp
    linear_combination -h

/-- factor_generalised: with the horizon at n times the vacuum length, kappa = 1 / n
(n = 2 gives one half, n = 1 gives 1). Both directions. -/
theorem factor_generalised (n c G ρ a0 : ℝ) (hn : 0 < n) (hc : 0 < c) (hG : 0 < G) (hρ : 0 < ρ)
    (ha : 0 < a0) : PostulateN n c G ρ a0 ↔ kappa a0 c G ρ = 1 / n := by
  rw [postulateN_iff n c G ρ a0 hn hc hG hρ ha, kappa_eq_iff _ _ _ _ _ hc hG hρ]
  constructor <;> intro h <;> rw [h] <;> ring

/-- n = 1: the horizon at one vacuum length gives kappa = 1, not 1/2. -/
theorem factor_one_gives_one (c G ρ a0 : ℝ) (hc : 0 < c) (hG : 0 < G) (hρ : 0 < ρ) (ha : 0 < a0)
    (h : PostulateN 1 c G ρ a0) : kappa a0 c G ρ = 1 := by
  have := (factor_generalised 1 c G ρ a0 one_pos hc hG hρ ha).1 h
  rw [this]; norm_num

/-- CENTREPIECE: the postulate and kappa = 1/2 are the same statement in different words. -/
theorem postulate_iff_half (c G ρ a0 : ℝ) (hc : 0 < c) (hG : 0 < G) (hρ : 0 < ρ) (ha : 0 < a0) :
    Postulate c G ρ a0 ↔ kappa a0 c G ρ = 1 / 2 :=
  factor_generalised 2 c G ρ a0 two_pos hc hG hρ ha

/-- the postulate gives kappa = 1/2. -/
theorem postulate_gives_half (c G ρ a0 : ℝ) (hc : 0 < c) (hG : 0 < G) (hρ : 0 < ρ) (ha : 0 < a0)
    (hP : Postulate c G ρ a0) : kappa a0 c G ρ = 1 / 2 :=
  (postulate_iff_half c G ρ a0 hc hG hρ ha).1 hP

/-- the postulate with Einstein's vacuum relation gives Lambda = 32 pi a0^2 / c^4. -/
theorem postulate_gives_32pi (c G ρ a0 Λ : ℝ) (hc : 0 < c) (hG : 0 < G) (hρ : 0 < ρ) (ha : 0 < a0)
    (hP : Postulate c G ρ a0) (hE : EINSTEIN Λ c G ρ) : Λ = 32 * π * a0 ^ 2 / c ^ 4 := by
  have hp : 0 < G * ρ := by positivity
  have h1 := (postulateN_iff 2 c G ρ a0 two_pos hc hG hρ ha).1 hP
  have hsq : a0 ^ 2 = c ^ 2 * (G * ρ) / 4 := by
    rw [h1, div_pow, mul_pow, Real.sq_sqrt hp.le]; norm_num
  unfold EINSTEIN at hE
  rw [hE, hsq]; field_simp; ring

/-- the full-sky vacuum length with the field equations' own coupling 4 pi G: c / sqrt(4 pi G rho). -/
noncomputable def vacuumLength4pi (c G ρ : ℝ) : ℝ := c / √(4 * π * G * ρ)

/-- full_sky_gives_other: the same postulate with 4 pi G in place of G gives kappa = sqrt(pi),
and sqrt(pi) is not 1/2. -/
theorem full_sky_gives_other (c G ρ a0 : ℝ) (hc : 0 < c) (hG : 0 < G) (hρ : 0 < ρ) (ha : 0 < a0)
    (hP : horizonDistance c a0 = 2 * vacuumLength4pi c G ρ) :
    kappa a0 c G ρ = √π ∧ √π ≠ 1 / 2 := by
  have hp : 0 < G * ρ := by positivity
  have hs : 0 < √(G * ρ) := Real.sqrt_pos.2 hp
  have hsp : 0 < √π := Real.sqrt_pos.2 pi_pos
  have e4 : √(4 * π * G * ρ) = 2 * √π * √(G * ρ) := by
    rw [show 4 * π * G * ρ = 2 ^ 2 * π * (G * ρ) by ring, Real.sqrt_mul (by positivity),
      Real.sqrt_mul (by positivity), Real.sqrt_sq (by norm_num)]
  unfold horizonDistance vacuumLength4pi at hP
  rw [e4] at hP
  have h1 : a0 = √π * c * √(G * ρ) := by
    field_simp at hP
    have h2 : c * a0 = c * (√π * c * √(G * ρ)) := by linear_combination (-c) * hP
    exact mul_left_cancel₀ hc.ne' h2
  refine ⟨(kappa_eq_iff _ _ _ _ _ hc hG hρ).2 h1, ?_⟩
  intro h
  have hsq : √π ^ 2 = π := Real.sq_sqrt pi_pos.le
  rw [h] at hsq
  have := pi_gt_three
  linarith

end KLN1

/-! ## What Lean relied on -/
#print axioms KLN1.postulate_gives_half
#print axioms KLN1.postulate_gives_32pi
#print axioms KLN1.postulate_iff_half
#print axioms KLN1.horizon_light_never_arrives
#print axioms KLN1.worldline_hyperbola
#print axioms KLN1.horizon_distance_at_rest
#print axioms KLN1.horizonDistance_is_sr
#print axioms KLN1.four_velocity_normalised
#print axioms KLN1.proper_acceleration_is_a
#print axioms KLN1.tW_deriv
#print axioms KLN1.xW_deriv
#print axioms KLN1.tW_deriv2
#print axioms KLN1.xW_deriv2
#print axioms KLN1.sr_figure
#print axioms KLN1.sr_speed_value
#print axioms KLN1.vacuumLength_unique
#print axioms KLN1.factor_generalised
#print axioms KLN1.factor_one_gives_one
#print axioms KLN1.full_sky_gives_other
