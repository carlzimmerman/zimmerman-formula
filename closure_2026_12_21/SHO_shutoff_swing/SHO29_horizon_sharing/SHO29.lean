import Mathlib

/-!
# SHO29: equal sharing over a horizon's count, and the volume law

Units c = hbar = k_B = 1, l_P^2 = G.  A surface of radius R carries nu * A / G degrees of freedom, each with energy e * T.
The temperature of a pull g is g / (2 pi) (premise E4).  Lean certifies that conclusions follow from premises, not the premises.
-/

open Real Filter Topology

noncomputable section
namespace SHO29

/-- Premises E1, E3: energy shared on a surface of radius R at temperature T. -/
def shared (e nu G R T : ℝ) : ℝ := e * (nu * (4 * π * R ^ 2) / G) * T

/-! ## 1. What fixes the count -/

/-- Newton: the shared energy at the temperature of the pull G M / R^2 is M exactly when e nu = 1/2. -/
theorem newton_fixes_count {e nu G M R : ℝ} (hG : 0 < G) (hM : 0 < M) (hR : 0 < R) :
    shared e nu G R (G * M / R ^ 2 / (2 * π)) = M ↔ e * nu = 1 / 2 := by
  have hp := Real.pi_pos
  have h : shared e nu G R (G * M / R ^ 2 / (2 * π)) = 2 * (e * nu) * M := by
    unfold shared; field_simp; ring
  rw [h]
  constructor
  · intro h1; have : (2 * (e * nu) - 1) * M = 0 := by linarith
    rcases mul_eq_zero.mp this with h2 | h2 <;> linarith
  · intro h1; rw [h1]; ring

/-- First law dM = T dS for a black hole, R = 2 G M, T = 1/(8 pi G M), entropy s * A / G: only s = 1/4. -/
theorem schwarzschild_first_law {s G M : ℝ} (hG : 0 < G) (hM : 0 < M) :
    1 / (8 * π * G * M) * deriv (fun m : ℝ => s * (4 * π * (2 * G * m) ^ 2) / G) M = 1 ↔ s = 1 / 4 := by
  have hp := Real.pi_pos
  have hd : deriv (fun m : ℝ => s * (4 * π * (2 * G * m) ^ 2) / G) M = 32 * s * π * G * M := by
    have e1 : (fun m : ℝ => s * (4 * π * (2 * G * m) ^ 2) / G) = fun m => (16 * s * π * G) * m ^ 2 := by
      funext m; field_simp; ring
    have h2 : HasDerivAt (fun m : ℝ => (16 * s * π * G) * m ^ 2) ((16 * s * π * G) * (2 * M)) M := by
      simpa using (hasDerivAt_pow 2 M).const_mul (16 * s * π * G)
    rw [e1, h2.deriv]; ring
  rw [hd]
  have : 1 / (8 * π * G * M) * (32 * s * π * G * M) = 4 * s := by field_simp; ring
  rw [this]; constructor <;> intro h <;> linarith

/-- First law with work term for de Sitter, per dR: d(R/2G) = -T dS + rho dV with T = 1/(2 pi R), rho = 3/(8 pi G R^2): only s = 1/4. -/
theorem deSitter_first_law {s G R : ℝ} (hG : 0 < G) (hR : 0 < R) :
    1 / (2 * G) = -(1 / (2 * π * R)) * (s * (8 * π * R) / G) + 3 / (8 * π * G * R ^ 2) * (4 * π * R ^ 2) ↔ s = 1 / 4 := by
  have hp := Real.pi_pos
  have h : -(1 / (2 * π * R)) * (s * (8 * π * R) / G) + 3 / (8 * π * G * R ^ 2) * (4 * π * R ^ 2) = (3 - 8 * s) / (2 * G) := by
    field_simp; ring
  rw [h, div_eq_div_iff (by positivity) (by positivity)]
  constructor
  · intro h1; have : (8 * s - 2) * (2 * G) = 0 := by linarith
    rcases mul_eq_zero.mp this with h2 | h2 <;> linarith
  · intro h1; rw [h1]; ring

/-- Friedmann in de Sitter: Komar energy 2 rho V with H^2 = 8 pi G rho/3 is shared on the horizon exactly when e nu = 1/2. -/
theorem friedmann_fixes_count {e nu G H : ℝ} (hG : 0 < G) (hH : 0 < H) :
    shared e nu G (1 / H) (H / (2 * π)) = 2 * (3 * H ^ 2 / (8 * π * G)) * (4 * π / (3 * H ^ 3)) ↔ e * nu = 1 / 2 := by
  have hp := Real.pi_pos
  have h1 : shared e nu G (1 / H) (H / (2 * π)) = 2 * (e * nu) / (G * H) := by unfold shared; field_simp; ring
  have h2 : 2 * (3 * H ^ 2 / (8 * π * G)) * (4 * π / (3 * H ^ 3)) = 1 / (G * H) := by field_simp; ring
  rw [h1, h2, div_left_inj' (by positivity)]
  constructor <;> intro h <;> linarith

/-- Expansion law dV/dt = k G (N_surface - N_bulk) for every matter content w = rho + 3p gives Hdot = -H^2 - 4 pi G w/3
only for nu = 1/k and e = k/2. With k = 1 (the published rate) nu = 1 and e = 1/2 separately. -/
theorem expansion_fixes_split {e nu k : ℝ} (he : e ≠ 0)
    (h : ∀ X w : ℝ, 0 < X → -(k * nu) * X - k / (2 * e) * w = -X - w) : k * nu = 1 ∧ k = 2 * e := by
  have h0 := h 1 0 one_pos
  have h1 := h 1 1 one_pos
  have a : k * nu = 1 := by linarith
  refine ⟨a, ?_⟩
  have b : k / (2 * e) = 1 := by linarith
  have : (2 * e) ≠ 0 := by simpa using he
  field_simp at b; linarith

/-! ## 2. What the fixed count gives -/

/-- With the count that gives Newton, the pull of the shared horizon energy is H. -/
theorem horizon_pull {e nu G H : ℝ} (hG : 0 < G) (hH : 0 < H) (h : e * nu = 1 / 2) :
    G * shared e nu G (1 / H) (H / (2 * π)) / (1 / H) ^ 2 = H := by
  have hp := Real.pi_pos
  have : G * shared e nu G (1 / H) (H / (2 * π)) / (1 / H) ^ 2 = 2 * (e * nu) * H := by unfold shared; field_simp; ring
  rw [this, h]; ring

/-- The value on record, cH/4, needs a count that makes Newton's pull carry only a quarter of the mass. -/
theorem quarter_count_breaks_newton {G M R : ℝ} (hG : 0 < G) (hM : 0 < M) (hR : 0 < R) :
    shared (1 / 2) (1 / 4) G R (G * M / R ^ 2 / (2 * π)) = M / 4 := by
  have hp := Real.pi_pos
  unfold shared; field_simp; ring

/-- kappa = C sqrt(8 pi/3) for a0 = C c H.  C >= 1 is above 2.8, far above the measured range. -/
theorem fixed_count_misses {C : ℝ} (hC : 1 ≤ C) : 2.8 < C * √(8 * π / 3) := by
  have hp := Real.pi_gt_d2
  have : (2.8 : ℝ) < √(8 * π / 3) := by
    apply Real.lt_sqrt_of_sq_lt; norm_num; linarith
  nlinarith

/-! ## 3. The count and the law -/

/-- Any law F with Newton's strong field limit: the count eta = 2 e nu must be 1. -/
theorem strong_field_fixes_count {F : ℝ → ℝ} {eta : ℝ} (hF : Tendsto (fun g => F g / g) atTop (𝓝 1)) :
    Tendsto (fun g => eta * F g / g) atTop (𝓝 1) ↔ eta = 1 := by
  have h : Tendsto (fun g => eta * F g / g) atTop (𝓝 eta) := by
    have := hF.const_mul eta
    simpa [mul_div_assoc] using this
  constructor
  · intro h1; exact tendsto_nhds_unique h h1
  · intro h1; rw [h1] at h ⊢; exact h

/-- In terms of the measured constant G/eta the count is gone from the law, whatever F is. -/
theorem count_drops_out {F : ℝ → ℝ} {eta G M R g : ℝ} (he : 0 < eta) :
    eta * F g = G * M / R ^ 2 ↔ F g = (G / eta) * M / R ^ 2 := by
  have : (G / eta) * M / R ^ 2 = (G * M / R ^ 2) / eta := by ring
  rw [this, eq_div_iff he.ne', mul_comm]

/-- Sharing only the energy above the horizon's floor h gives g^2 = gN^2 + 2 h gN, that is a0 = 2 h. -/
theorem floor_law {g gN h : ℝ} (hh : 0 < h) (hN : 0 ≤ gN) :
    √(g ^ 2 + h ^ 2) - h = gN ↔ g ^ 2 = gN ^ 2 + (2 * h) * gN := by
  constructor
  · intro h1
    have h2 : √(g ^ 2 + h ^ 2) = gN + h := by linarith
    have h3 := Real.sq_sqrt (show 0 ≤ g ^ 2 + h ^ 2 by positivity)
    rw [h2] at h3; nlinarith
  · intro h1
    have : g ^ 2 + h ^ 2 = (gN + h) ^ 2 := by rw [h1]; ring
    rw [this, Real.sqrt_sq (by linarith)]; ring

/-- The same sharing rule with a floor f, put on the horizon, gives Friedmann with Newton's G only for f = 0. -/
theorem friedmann_needs_no_floor {G H f : ℝ} (hG : 0 < G) (hH : 0 < H) :
    shared (1 / 2) 1 G (1 / H) (H / (2 * π) - f) = 2 * (3 * H ^ 2 / (8 * π * G)) * (4 * π / (3 * H ^ 3)) ↔ f = 0 := by
  have hp := Real.pi_pos
  have h1 : shared (1 / 2) 1 G (1 / H) (H / (2 * π) - f) = 1 / (G * H) - 2 * π / (G * H ^ 2) * f := by
    unfold shared; field_simp; ring
  have h2 : 2 * (3 * H ^ 2 / (8 * π * G)) * (4 * π / (3 * H ^ 3)) = 1 / (G * H) := by field_simp; ring
  rw [h1, h2]
  have h3 : 0 < 2 * π / (G * H ^ 2) := by positivity
  constructor
  · intro h; have : 2 * π / (G * H ^ 2) * f = 0 := by linarith
    rcases mul_eq_zero.mp this with h4 | h4
    · linarith
    · exact h4
  · intro h; rw [h]; ring

/-- Every law mu with every scale a0 is an equal sharing with energy T/2 * mu(2 pi T / a0) per degree: the family. -/
theorem every_law_every_scale (mu : ℝ → ℝ) {a0 G M R g : ℝ} (hG : 0 < G) (hR : 0 < R) :
    shared (1 / 2 * mu (2 * π * (g / (2 * π)) / a0)) 1 G R (g / (2 * π)) = M ↔ g * mu (g / a0) = G * M / R ^ 2 := by
  have hp := Real.pi_pos
  have e1 : 2 * π * (g / (2 * π)) = g := by field_simp
  rw [e1]
  have : shared (1 / 2 * mu (g / a0)) 1 G R (g / (2 * π)) = g * mu (g / a0) * R ^ 2 / G := by
    unfold shared; field_simp; ring
  rw [this, div_eq_iff hG.ne', eq_div_iff (by positivity)]
  constructor <;> intro h <;> linarith

/-- The floor law is not the adopted law: at the same a0 the adopted pull is larger. -/
theorem floor_law_below_adopted {a0 gN g1 g2 : ℝ} (ha : 0 < a0) (hN : 0 < gN) (h2 : 0 < g2)
    (f1 : g1 ^ 2 = gN ^ 2 + a0 * gN) (f2 : g2 * (g2 / a0 / (1 + g2 / a0)) = gN) : g1 < g2 := by
  have e : g2 ^ 2 = gN * g2 + a0 * gN := by field_simp at f2; nlinarith
  have h3 : gN < g2 := by
    by_contra hc; rw [not_lt] at hc
    nlinarith [mul_pos ha hN, mul_nonneg h2.le (sub_nonneg.mpr hc)]
  have : g1 ^ 2 < g2 ^ 2 := by rw [f1, e]; nlinarith
  exact lt_of_pow_lt_pow_left₀ 2 h2.le this

/-! ## 4. The ball with a volume term -/

/-- Area change (over -4 pi r^4) of a small ball of curvature R3; t = 0 fixed radius, t = 1 fixed volume. -/
def dA (r R3 t : ℝ) : ℝ := -(4 * π * r ^ 4 * R3) * (1 / 18 - t / 45)
/-- Volume change of the same ball. -/
def dV (r R3 t : ℝ) : ℝ := -(4 / 3 * π * r ^ 5 * R3) / 30 * (1 - t)

/-- Jacobson's balance with a volume entropy s >= 0 gives Einstein's equation with the G of the area term (R3 = 16 pi G T00)
only when the volume is held fixed. -/
theorem volume_must_be_fixed {G r s t T00 : ℝ} (hG : 0 < G) (hr : 0 < r) (hs : 0 ≤ s) (hT : 0 < T00) :
    dA r (16 * π * G * T00) t / (4 * G) + s * dV r (16 * π * G * T00) t + 2 * π * (4 * π * r ^ 4 / 15) * T00 = 0 ↔ t = 1 := by
  have hp := Real.pi_pos
  have h : dA r (16 * π * G * T00) t / (4 * G) + s * dV r (16 * π * G * T00) t + 2 * π * (4 * π * r ^ 4 / 15) * T00
      = (16 * π ^ 2 * r ^ 4 * T00 / 45 * (1 + 2 * G * r * s)) * (t - 1) := by
    unfold dA dV; field_simp; ring
  have h2 : 0 < 16 * π ^ 2 * r ^ 4 * T00 / 45 * (1 + 2 * G * r * s) := by positivity
  rw [h]
  constructor
  · intro h3; rcases mul_eq_zero.mp h3 with h4 | h4 <;> linarith
  · intro h3; rw [h3]; ring

/-- At fixed volume the volume entropy drops out, so its scale (and any a0 from it) is gone. -/
theorem volume_term_gone (s r R3 : ℝ) : s * dV r R3 1 = 0 := by unfold dV; ring

/-- Both changes at fixed radius, with s = 3/(4 G L): the ratio is 3 r/(5 L), not r/L. -/
theorem fixed_radius_ratio {G L r R3 : ℝ} (hG : 0 < G) (hL : 0 < L) (hr : 0 < r) (hR : 0 < R3) :
    3 / (4 * G * L) * dV r R3 0 = 3 * r / (5 * L) * (dA r R3 0 / (4 * G)) := by
  unfold dA dV; field_simp; ring

/-! ## 5. The elastic volume law -/

/-- Point mass, with horizon count nu in the volume law: gD^2 = a0/(24 nu) gB.  nu = 1/4 (first law) gives a0/6. -/
theorem elastic_point_mass {G M D r a0 nu : ℝ} (hr : 0 < r)
    (h : G * D ^ 2 / r ^ 2 = M * a0 / (24 * nu)) : (G * D / r ^ 2) ^ 2 = a0 / (24 * nu) * (G * M / r ^ 2) := by
  have : (G * D / r ^ 2) ^ 2 = G * D ^ 2 / r ^ 2 * (G / r ^ 2) := by field_simp
  rw [this, h]; ring

end SHO29

#print axioms SHO29.newton_fixes_count
#print axioms SHO29.schwarzschild_first_law
#print axioms SHO29.deSitter_first_law
#print axioms SHO29.friedmann_fixes_count
#print axioms SHO29.expansion_fixes_split
#print axioms SHO29.horizon_pull
#print axioms SHO29.quarter_count_breaks_newton
#print axioms SHO29.fixed_count_misses
#print axioms SHO29.strong_field_fixes_count
#print axioms SHO29.count_drops_out
#print axioms SHO29.floor_law
#print axioms SHO29.friedmann_needs_no_floor
#print axioms SHO29.every_law_every_scale
#print axioms SHO29.floor_law_below_adopted
#print axioms SHO29.volume_must_be_fixed
#print axioms SHO29.volume_term_gone
#print axioms SHO29.fixed_radius_ratio
#print axioms SHO29.elastic_point_mass
