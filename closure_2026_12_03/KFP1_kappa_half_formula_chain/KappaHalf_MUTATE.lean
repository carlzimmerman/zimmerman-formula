import Mathlib
/-!
KFP1 KappaHalf_MUTATE (criteria frozen dc97cb206f). ONE FACTOR CHANGED: theorem E2 uses 16 pi in place of 32 pi
(in its statement and its proof). MUST FAIL.

CONDITIONAL DERIVATION: kappa = 1/2 follows from premise A; premise A is not derived; kappa = 1/2 stays FITTED.

The one open premise is `VacuumSourcedPerSteradian a G ρ c` (premise A, word for word as LSR1 states it):
there is a length L at which the vacuum's Newtonian field counted over ONE steradian, (G ρ L) x (1 sr),
equals c^2 / L, and a is the uniform acceleration that carries a body from rest to c over that L.
It is a hypothesis of the theorems below, never an `axiom`. No `sorry`.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.
-/
open Real

namespace KFP1

/-! ## Definitions (D1-D4) -/

/-- D1: the law, a0 = kappa c sqrt(G rho). kappa is FITTED. -/
noncomputable def a0 (κ c G ρ : ℝ) : ℝ := κ * c * √(G * ρ)
/-- D2: the cosmological constant of a vacuum energy density rho_DE. -/
noncomputable def Lam (G ρ c : ℝ) : ℝ := 8 * π * G * ρ / c ^ 2
/-- D3: the length l = c / sqrt(G rho). -/
noncomputable def ell (c G ρ : ℝ) : ℝ := c / √(G * ρ)
/-- D4: xi, defined by a = c^2 / (2 xi l). -/
noncomputable def xi (a c l : ℝ) : ℝ := c ^ 2 / (2 * a * l)

/-- P1 (PREMISE A, part i, the factor): a is the uniform acceleration that takes a body from rest to c over L. -/
def FactorReading (a c L : ℝ) : Prop := c ^ 2 = 2 * a * L
/-- the length at which the field of rho counted over a solid angle Ω0 (in sr) equals c^2 / L. -/
def SolidAngleLength (Ω0 G ρ c L : ℝ) : Prop := 0 < L ∧ Ω0 * (G * ρ * L) = c ^ 2 / L
/-- P2 (PREMISE A, part ii, the length): the source counted over one steradian. -/
def PerSteradianLength (G ρ c L : ℝ) : Prop := SolidAngleLength 1 G ρ c L
/-- THE OPEN PREMISE (premise A): P1 and P2 for the same L. -/
def VacuumSourcedPerSteradian (a G ρ c : ℝ) : Prop := ∃ L, PerSteradianLength G ρ c L ∧ FactorReading a c L
/-- the full-sky counterpart (Ω0 = 4 pi), for comparison. -/
def VacuumSourcedFullSky (a G ρ c : ℝ) : Prop := ∃ L, SolidAngleLength (4 * π) G ρ c L ∧ FactorReading a c L

/-! ## Helpers -/

lemma half_iff (κ : ℝ) (hκ : 0 < κ) : κ = 1 / 2 ↔ 4 * κ ^ 2 = 1 := by
  constructor
  · intro h; subst h; norm_num
  · intro h
    have h2 : (2 * κ - 1) * (2 * κ + 1) = 0 := by ring_nf; linarith
    rcases mul_eq_zero.1 h2 with h3 | h3 <;> linarith

lemma sqrt_sq_eq (G ρ : ℝ) (hG : 0 < G) (hρ : 0 < ρ) : √(G * ρ) ^ 2 = G * ρ :=
  Real.sq_sqrt (by positivity)

lemma half_sqrt (x : ℝ) (_hx : 0 ≤ x) : (1 / 2) * √x = √(x / 4) := by
  rw [show x / 4 = (1 / 2) ^ 2 * x by ring, Real.sqrt_mul (by positivity), Real.sqrt_sq (by norm_num)]

lemma half_sqrt_eq_half_iff (lam : ℝ) (hl : 0 ≤ lam) : (1 / 2) * √lam = 1 / 2 ↔ lam = 1 := by
  constructor
  · intro h
    have h1 : √lam = 1 := by linarith
    exact (Real.sqrt_eq_one).1 h1
  · intro h; subst h; simp

/-! ## T2: S1, S2 and the equivalences E1, E2, E3 (IDENTITY) -/

theorem S1_c_over_ell (c G ρ : ℝ) (hc : 0 < c) (hG : 0 < G) (hρ : 0 < ρ) :
    c / ell c G ρ = √(G * ρ) := by
  have hs : 0 < √(G * ρ) := Real.sqrt_pos.2 (by positivity)
  unfold ell; field_simp

theorem S1_a0_over_ell (κ c G ρ : ℝ) (hc : 0 < c) (hG : 0 < G) (hρ : 0 < ρ) :
    a0 κ c G ρ = κ * c ^ 2 / ell c G ρ := by
  have hs : 0 < √(G * ρ) := Real.sqrt_pos.2 (by positivity)
  unfold a0 ell; field_simp

theorem S2_kappa_xi (κ c G ρ : ℝ) (hκ : 0 < κ) (hc : 0 < c) (hG : 0 < G) (hρ : 0 < ρ) :
    xi (a0 κ c G ρ) c (ell c G ρ) = 1 / (2 * κ) := by
  have hs : 0 < √(G * ρ) := Real.sqrt_pos.2 (by positivity)
  unfold xi a0 ell; field_simp

theorem E1_half_iff_xi_one (κ c G ρ : ℝ) (hκ : 0 < κ) (hc : 0 < c) (hG : 0 < G) (hρ : 0 < ρ) :
    κ = 1 / 2 ↔ xi (a0 κ c G ρ) c (ell c G ρ) = 1 := by
  rw [S2_kappa_xi κ c G ρ hκ hc hG hρ]
  constructor
  · intro h; subst h; norm_num
  · intro h; field_simp at h; linarith

lemma a0_sq (κ c G ρ : ℝ) (hG : 0 < G) (hρ : 0 < ρ) : (a0 κ c G ρ) ^ 2 = κ ^ 2 * c ^ 2 * (G * ρ) := by
  unfold a0; rw [mul_pow, mul_pow, sqrt_sq_eq G ρ hG hρ]

theorem E2_half_iff_Lambda (κ c G ρ : ℝ) (hκ : 0 < κ) (hc : 0 < c) (hG : 0 < G) (hρ : 0 < ρ) :
    κ = 1 / 2 ↔ Lam G ρ c = 16 * π * (a0 κ c G ρ) ^ 2 / c ^ 4 := by
  have key : 16 * π * (a0 κ c G ρ) ^ 2 / c ^ 4 = (4 * κ ^ 2) * Lam G ρ c := by
    rw [a0_sq κ c G ρ hG hρ]; unfold Lam; field_simp; ring
  have hL : 0 < Lam G ρ c := by unfold Lam; positivity
  rw [key, half_iff κ hκ]
  constructor
  · intro h; rw [h]; ring
  · intro h
    have : (4 * κ ^ 2 - 1) * Lam G ρ c = 0 := by linarith
    rcases mul_eq_zero.1 this with h1 | h1
    · linarith
    · linarith

theorem E3_half_iff_Grho (κ c G ρ : ℝ) (hκ : 0 < κ) (hc : 0 < c) (hG : 0 < G) (hρ : 0 < ρ) :
    κ = 1 / 2 ↔ G * ρ = 4 * (a0 κ c G ρ) ^ 2 / c ^ 2 := by
  have key : 4 * (a0 κ c G ρ) ^ 2 / c ^ 2 = (4 * κ ^ 2) * (G * ρ) := by
    rw [a0_sq κ c G ρ hG hρ]; field_simp
  have hp : 0 < G * ρ := by positivity
  rw [key, half_iff κ hκ]
  constructor
  · intro h; rw [h]; ring
  · intro h
    have : (4 * κ ^ 2 - 1) * (G * ρ) = 0 := by linarith
    rcases mul_eq_zero.1 this with h1 | h1
    · linarith
    · linarith

/-! ## T3: the kinematic identity and its two companions -/

/-- K1 (Newtonian kinematics, from rest): v = a t, x = a t^2 / 2 give v^2 = 2 a x. -/
theorem K1_newton_kinematics (a t : ℝ) : (a * t) ^ 2 = 2 * a * (a * t ^ 2 / 2) := by ring

/-- K2: with v = c over distance L, a = c^2 / (2 L). -/
theorem K2_factor_half (a c L : ℝ) (hL : L ≠ 0) (h : FactorReading a c L) : a = c ^ 2 / (2 * L) := by
  unfold FactorReading at h; rw [h]; field_simp

/-- K3a (special relativity, hyperbolic motion from rest): x = (c^2/a)(gamma - 1) gives gamma = 1 + a x / c^2. -/
theorem K3_hyperbolic (a c g : ℝ) (ha : a ≠ 0) (hc : c ≠ 0) :
    1 + a * ((c ^ 2 / a) * (g - 1)) / c ^ 2 = g := by
  field_simp; ring

/-- K3b: at a = c^2 / (2 L), after the distance L, gamma = 3/2 and (v/c)^2 = 1 - 1/gamma^2 = 5/9 < 1:
the reading v = c is Newtonian only. -/
theorem K3_gamma_three_halves (c L : ℝ) (hc : c ≠ 0) (hL : L ≠ 0) :
    1 + (c ^ 2 / (2 * L)) * L / c ^ 2 = 3 / 2 ∧ 1 - 1 / ((3 : ℝ) / 2) ^ 2 = 5 / 9 ∧ (5 : ℝ) / 9 < 1 := by
  refine ⟨by field_simp; ring, by norm_num, by norm_num⟩

/-- K4: Newtonian surface gravity G M / R^2 at the Schwarzschild radius R = 2 G M / c^2 is c^2 / (2 R). -/
theorem K4_schwarzschild_factor (G M c R : ℝ) (hc : c ≠ 0) (hR0 : R ≠ 0) (hR : R = 2 * G * M / c ^ 2) :
    G * M / R ^ 2 = c ^ 2 / (2 * R) := by
  have hGM : G * M = R * c ^ 2 / 2 := by rw [hR]; field_simp
  rw [hGM]; field_simp

/-! ## T5: per steradian and full sky -/

/-- C1 (Newton, thin cone): the integrand G rho r^2 dOmega / r^2 is G rho per sr (r != 0) ... -/
theorem C1_integrand (G ρ r : ℝ) (hr : r ≠ 0) : G * ρ * r ^ 2 / r ^ 2 = G * ρ := by
  field_simp

/-- ... and its integral along the cone's length L is dg/dOmega = G rho L. -/
theorem C1_cone (G ρ L : ℝ) : ∫ _r in (0 : ℝ)..L, G * ρ = G * ρ * L := by
  simp [intervalIntegral.integral_const]; ring

/-- C2: counting the source over Ω0 and setting Ω0 G rho L = c^2 / L gives L = c / sqrt(Ω0 G rho). -/
theorem C2_solid_angle_length (Ω0 G ρ c L : ℝ) (hΩ : 0 < Ω0) (hc : 0 < c) (hG : 0 < G) (hρ : 0 < ρ)
    (h : SolidAngleLength Ω0 G ρ c L) : L = c / √(Ω0 * (G * ρ)) := by
  obtain ⟨hL, h⟩ := h
  have h2 : Ω0 * (G * ρ) * L ^ 2 = c ^ 2 := by
    field_simp at h; nlinarith [h]
  have hs : 0 < √(Ω0 * (G * ρ)) := Real.sqrt_pos.2 (by positivity)
  have e : c = √(Ω0 * (G * ρ)) * L := by
    rw [← Real.sqrt_sq hc.le, ← h2, Real.sqrt_mul (by positivity), Real.sqrt_sq hL.le]
  rw [e]; field_simp

/-- P2 with one steradian: the length is exactly l. -/
theorem T5_per_steradian_is_ell (G ρ c L : ℝ) (hc : 0 < c) (hG : 0 < G) (hρ : 0 < ρ)
    (h : PerSteradianLength G ρ c L) : L = ell c G ρ := by
  have := C2_solid_angle_length 1 G ρ c L one_pos hc hG hρ h
  rw [one_mul] at this; exact this

/-- the per-steradian length exists for every c, G, rho > 0 (P2 alone fixes a length, not a0). -/
theorem T5_per_steradian_exists (G ρ c : ℝ) (hc : 0 < c) (hG : 0 < G) (hρ : 0 < ρ) :
    PerSteradianLength G ρ c (ell c G ρ) := by
  have hs : 0 < √(G * ρ) := Real.sqrt_pos.2 (by positivity)
  refine ⟨by unfold ell; positivity, ?_⟩
  unfold ell; field_simp; rw [sqrt_sq_eq G ρ hG hρ]

/-! ## T4: general kappa from a length, and every standard isotropic length -/

/-- G1: L = c / sqrt(lam G rho) and a = f c^2 / L give a = (f sqrt(lam)) c sqrt(G rho). -/
theorem G1_kappa_of_length (f lam c G ρ L a : ℝ) (hl : 0 < lam) (hc : 0 < c) (hG : 0 < G) (hρ : 0 < ρ)
    (hL : L = c / √(lam * (G * ρ))) (ha : a = f * c ^ 2 / L) : a = a0 (f * √lam) c G ρ := by
  have hs : 0 < √(G * ρ) := Real.sqrt_pos.2 (by positivity)
  have hsl : 0 < √lam := Real.sqrt_pos.2 hl
  rw [ha, hL, Real.sqrt_mul hl.le]; unfold a0; field_simp

/-- C3 (full sky, Ω0 = 4 pi): kappa = (1/2) sqrt(4 pi) = sqrt(pi), and that is not 1/2. -/
theorem C3_full_sky (κ c G ρ : ℝ) (hc : 0 < c) (hG : 0 < G) (hρ : 0 < ρ)
    (h : VacuumSourcedFullSky (a0 κ c G ρ) G ρ c) : κ = √π ∧ √π ≠ 1 / 2 := by
  obtain ⟨L, hS, hF⟩ := h
  have hL := C2_solid_angle_length (4 * π) G ρ c L (by positivity) hc hG hρ hS
  have hLpos : L ≠ 0 := hS.1.ne'
  have ha := K2_factor_half _ c L hLpos hF
  have hf : a0 κ c G ρ = (1 / 2) * c ^ 2 / L := by rw [ha]; ring
  have hg := G1_kappa_of_length (1 / 2) (4 * π) c G ρ L _ (by positivity) hc hG hρ hL hf
  have hs : 0 < √(G * ρ) := Real.sqrt_pos.2 (by positivity)
  have hc0 : c ≠ 0 := hc.ne'
  unfold a0 at hg
  have hk : κ = (1 / 2) * √(4 * π) := by
    have : (κ - (1 / 2) * √(4 * π)) * (c * √(G * ρ)) = 0 := by linarith [hg]
    rcases mul_eq_zero.1 this with h1 | h1
    · linarith
    · exfalso; have : 0 < c * √(G * ρ) := by positivity
      linarith
  have h4 : (1 / 2) * √(4 * π) = √π := by
    rw [half_sqrt _ (by positivity)]; congr 1; ring
  refine ⟨hk.trans h4, ?_⟩
  intro h
  have := pi_gt_three
  have hsq : √π ^ 2 = π := Real.sq_sqrt pi_pos.le
  rw [h] at hsq; linarith

/-- R1 Poisson 4 pi G: kappa = (1/2) sqrt(4 pi) = sqrt(pi) != 1/2. -/
theorem R1_poisson : (1 / 2) * √(4 * π) = √π ∧ (1 / 2) * √(4 * π) ≠ 1 / 2 := by
  have := pi_gt_three
  refine ⟨by rw [half_sqrt _ (by positivity)]; congr 1; ring, ?_⟩
  rw [Ne, half_sqrt_eq_half_iff _ (by positivity)]; intro h; linarith

/-- R2 Friedmann rate H^2 = 8 pi G rho / 3, L = c / H: kappa = sqrt(2 pi / 3) != 1/2. -/
theorem R2_friedmann : (1 / 2) * √(8 * π / 3) = √(2 * π / 3) ∧ (1 / 2) * √(8 * π / 3) ≠ 1 / 2 := by
  have := pi_gt_three
  refine ⟨by rw [half_sqrt _ (by positivity)]; congr 1; ring, ?_⟩
  rw [Ne, half_sqrt_eq_half_iff _ (by positivity)]; intro h; linarith

/-- R3 de Sitter horizon r = c / H_Lambda with its surface gravity c^2 / r (f = 1): kappa = sqrt(8 pi / 3) != 1/2. -/
theorem R3_de_sitter : 1 * √(8 * π / 3) = √(8 * π / 3) ∧ √(8 * π / 3) ≠ 1 / 2 := by
  have := pi_gt_three
  refine ⟨one_mul _, ?_⟩
  intro h
  have hsq : √(8 * π / 3) ^ 2 = 8 * π / 3 := Real.sq_sqrt (by positivity)
  rw [h] at hsq; linarith

/-- R4 free fall, t_ff = sqrt(3 pi / (32 G rho)), L = c t_ff: lam = 32 / (3 pi); kappa = sqrt(8 / (3 pi)) != 1/2. -/
theorem R4_free_fall_length (c G ρ : ℝ) (hc : 0 < c) (hG : 0 < G) (hρ : 0 < ρ) :
    c * √(3 * π / (32 * (G * ρ))) = c / √(32 / (3 * π) * (G * ρ)) := by
  have hp : 0 < G * ρ := by positivity
  rw [Real.sqrt_div' _ (by positivity : (0:ℝ) ≤ 32 * (G * ρ)), show 32 / (3 * π) * (G * ρ) = 32 * (G * ρ) / (3 * π) by ring,
    Real.sqrt_div' _ (by positivity : (0:ℝ) ≤ 3 * π)]
  have h1 : 0 < √(3 * π) := Real.sqrt_pos.2 (by positivity)
  have h2 : 0 < √(32 * (G * ρ)) := Real.sqrt_pos.2 (by positivity)
  field_simp

theorem R4_free_fall : (1 / 2) * √(32 / (3 * π)) = √(8 / (3 * π)) ∧ (1 / 2) * √(32 / (3 * π)) ≠ 1 / 2 := by
  have := pi_gt_three
  have := pi_lt_four
  refine ⟨by rw [half_sqrt _ (by positivity)]; congr 1; field_simp; ring, ?_⟩
  rw [Ne, half_sqrt_eq_half_iff _ (by positivity)]; intro h
  field_simp at h; linarith

/-- R5 Jeans wavelength with sound speed c, L = c sqrt(pi / (G rho)): lam = 1 / pi; kappa = 1 / (2 sqrt pi) != 1/2. -/
theorem R5_jeans : (1 / 2) * √(1 / π) = 1 / (2 * √π) ∧ (1 / 2) * √(1 / π) ≠ 1 / 2 := by
  have := pi_gt_three
  refine ⟨by rw [Real.sqrt_div' _ pi_pos.le, Real.sqrt_one]; ring, ?_⟩
  rw [Ne, half_sqrt_eq_half_iff _ (by positivity)]; intro h
  field_simp at h; linarith

/-- R6 uniform sphere at its own Schwarzschild radius: M = (4 pi / 3) rho R^3 and R = 2 G M / c^2
give R^2 = (3 / (8 pi)) c^2 / (G rho), i.e. J = 3 / (8 pi), lam = 1 / J = 8 pi / 3 (same kappa as R2). -/
theorem R6_uniform_sphere (G ρ c R : ℝ) (hc : 0 < c) (hG : 0 < G) (hρ : 0 < ρ) (hR : 0 < R)
    (h : R = 2 * G * ((4 * π / 3) * ρ * R ^ 3) / c ^ 2) : R ^ 2 = (3 / (8 * π)) * (c ^ 2 / (G * ρ)) := by
  have := pi_pos
  field_simp at h ⊢
  have h' : R * (c ^ 2 * 3 - 8 * π * G * ρ * R ^ 2) = 0 := by nlinarith [h]
  rcases mul_eq_zero.1 h' with h1 | h1
  · linarith
  · nlinarith [h1]

theorem R6_kappa : (1 / 2) / √(3 / (8 * π)) = √(2 * π / 3) ∧ (1 / 2) / √(3 / (8 * π)) ≠ 1 / 2 := by
  have := pi_gt_three
  have e : (1 / 2) / √(3 / (8 * π)) = (1 / 2) * √(8 * π / 3) := by
    rw [Real.sqrt_div' _ (by positivity : (0:ℝ) ≤ 8 * π), Real.sqrt_div' _ (by norm_num : (0:ℝ) ≤ 3)]
    have h1 : 0 < √(8 * π) := Real.sqrt_pos.2 (by positivity)
    have h2 : 0 < √(3 : ℝ) := Real.sqrt_pos.2 (by norm_num)
    field_simp
  rw [e]; exact R2_friedmann

/-- R7 Gauss-ball tidal, per-direction eigenvalue: lam = 4 pi / 3; kappa = sqrt(pi / 3) != 1/2. -/
theorem R7_tidal : (1 / 2) * √(4 * π / 3) = √(π / 3) ∧ (1 / 2) * √(4 * π / 3) ≠ 1 / 2 := by
  have := pi_gt_three
  refine ⟨by rw [half_sqrt _ (by positivity)]; congr 1; ring, ?_⟩
  rw [Ne, half_sqrt_eq_half_iff _ (by positivity)]; intro h; linarith

/-- R*: with f = 1/2, kappa = 1/2 exactly when lam = 1, i.e. the source counted per steradian. -/
theorem Rstar_only_lambda_one (lam : ℝ) (hl : 0 ≤ lam) : (1 / 2) * √lam = 1 / 2 ↔ lam = 1 :=
  half_sqrt_eq_half_iff lam hl

/-! ## T1 and T6: the conditional theorem and the final theorem -/

/-- T1: premise A's two parts (P1 factor, P2 per-steradian length, same L) give kappa = 1/2. -/
theorem T1_conditional (κ c G ρ L : ℝ) (hc : 0 < c) (hG : 0 < G) (hρ : 0 < ρ)
    (hP2 : PerSteradianLength G ρ c L) (hP1 : FactorReading (a0 κ c G ρ) c L) : κ = 1 / 2 := by
  have hL := T5_per_steradian_is_ell G ρ c L hc hG hρ hP2
  have hs : 0 < √(G * ρ) := Real.sqrt_pos.2 (by positivity)
  unfold FactorReading a0 at hP1
  rw [hL] at hP1; unfold ell at hP1
  field_simp at hP1
  have hc2 : 0 < c ^ 2 := by positivity
  nlinarith [hP1]

/-- T6 FINAL: the only hypothesis beyond the definitions and c, G, rho > 0 is the open premise
`VacuumSourcedPerSteradian`. It yields kappa = 1/2 and, with it, xi = 1, Lambda = 32 pi a0^2 / c^4 and
G rho = 4 a0^2 / c^2. A later rule R with R -> VacuumSourcedPerSteradian closes the chain with no other change. -/
theorem T6_kappa_half_from_open_premise (κ c G ρ : ℝ) (hc : 0 < c) (hG : 0 < G) (hρ : 0 < ρ)
    (hA : VacuumSourcedPerSteradian (a0 κ c G ρ) G ρ c) :
    κ = 1 / 2 ∧ xi (a0 κ c G ρ) c (ell c G ρ) = 1 ∧ Lam G ρ c = 32 * π * (a0 κ c G ρ) ^ 2 / c ^ 4 ∧
      G * ρ = 4 * (a0 κ c G ρ) ^ 2 / c ^ 2 := by
  obtain ⟨L, hP2, hP1⟩ := hA
  have hk := T1_conditional κ c G ρ L hc hG hρ hP2 hP1
  have hκ : (0 : ℝ) < κ := by rw [hk]; norm_num
  exact ⟨hk, (E1_half_iff_xi_one κ c G ρ hκ hc hG hρ).1 hk, (E2_half_iff_Lambda κ c G ρ hκ hc hG hρ).1 hk,
    (E3_half_iff_Grho κ c G ρ hκ hc hG hρ).1 hk⟩

/-- T6 discharge form: any rule that implies the open premise closes the chain. -/
theorem T6_discharge (Rule : Prop) (κ c G ρ : ℝ) (hc : 0 < c) (hG : 0 < G) (hρ : 0 < ρ)
    (hR : Rule) (hImp : Rule → VacuumSourcedPerSteradian (a0 κ c G ρ) G ρ c) : κ = 1 / 2 :=
  (T6_kappa_half_from_open_premise κ c G ρ hc hG hρ (hImp hR)).1

/-- T6 transparency: given the definitions, the open premise is EQUIVALENT to kappa = 1/2.
It is not weaker than the result; a rule that discharges it asserts kappa = 1/2 in other words. -/
theorem T6_premise_iff_half (κ c G ρ : ℝ) (hc : 0 < c) (hG : 0 < G) (hρ : 0 < ρ) :
    VacuumSourcedPerSteradian (a0 κ c G ρ) G ρ c ↔ κ = 1 / 2 := by
  constructor
  · intro h; exact (T6_kappa_half_from_open_premise κ c G ρ hc hG hρ h).1
  · intro hk
    refine ⟨ell c G ρ, T5_per_steradian_exists G ρ c hc hG hρ, ?_⟩
    have hs : 0 < √(G * ρ) := Real.sqrt_pos.2 (by positivity)
    unfold FactorReading a0 ell; rw [hk]; field_simp

end KFP1

/-! ## Statements and axioms -/
#check @KFP1.T6_kappa_half_from_open_premise
#check @KFP1.VacuumSourcedPerSteradian
#print axioms KFP1.S1_c_over_ell
#print axioms KFP1.S1_a0_over_ell
#print axioms KFP1.S2_kappa_xi
#print axioms KFP1.E1_half_iff_xi_one
#print axioms KFP1.E2_half_iff_Lambda
#print axioms KFP1.E3_half_iff_Grho
#print axioms KFP1.K1_newton_kinematics
#print axioms KFP1.K2_factor_half
#print axioms KFP1.K3_hyperbolic
#print axioms KFP1.K3_gamma_three_halves
#print axioms KFP1.K4_schwarzschild_factor
#print axioms KFP1.C1_integrand
#print axioms KFP1.C1_cone
#print axioms KFP1.C2_solid_angle_length
#print axioms KFP1.T5_per_steradian_is_ell
#print axioms KFP1.T5_per_steradian_exists
#print axioms KFP1.G1_kappa_of_length
#print axioms KFP1.C3_full_sky
#print axioms KFP1.R1_poisson
#print axioms KFP1.R2_friedmann
#print axioms KFP1.R3_de_sitter
#print axioms KFP1.R4_free_fall_length
#print axioms KFP1.R4_free_fall
#print axioms KFP1.R5_jeans
#print axioms KFP1.R6_uniform_sphere
#print axioms KFP1.R6_kappa
#print axioms KFP1.R7_tidal
#print axioms KFP1.Rstar_only_lambda_one
#print axioms KFP1.T1_conditional
#print axioms KFP1.T6_kappa_half_from_open_premise
#print axioms KFP1.T6_discharge
#print axioms KFP1.T6_premise_iff_half
