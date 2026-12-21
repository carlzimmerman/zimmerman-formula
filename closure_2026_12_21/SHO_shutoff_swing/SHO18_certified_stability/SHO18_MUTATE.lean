import Mathlib
import ELV1.Domain3

/-!
# SHO18_MUTATE: every original theorem is kept, and after each main theorem stands a copy named `_MUTATE` with one
change in its STATEMENT and the same proof. Each copy must fail; the originals must not. Text of SHO18.lean follows.

Certifies the step that `SHO9.lean` left to algebra. Information only; `kappa = 1/2` is FITTED.

The action's density is `N sqrt(h) [(1-beta) K_ij K^ij - (1+lambda) K^2 + R3 - 2 J(Y)]`, `Y = a_i a^i`, `a_i = d_i ln N`
(overall factor `1/(16 pi G)` dropped), for the metric with lapse `N = exp Phi`, space metric `exp(-2 Psi) delta_ij`
and shift covector `S_i` (`dens`). Everything below is computed from that definition.

PREMISES (none of them is proved here)
* the action itself, and the restriction to this metric form (scalar disturbances only; vector and tensor parts are
  not treated);
* the static action `Sst` with its matter term (its gravity part is `static_weak_field`);
* `ShortWaveLagrangian`: what decides the fate of short waves is the limit of the second-order density, averaged over
  the phase and divided by `k^2`. That the limit EXISTS and equals `Lsw` is proved (`shortwave_limit`). That waves
  on the true, slowly varying background follow the limit's equations is the premise;
* `beta + lambda ≠ 0`.
Part 1 uses the lane ELV1's calculus of variations on open sets (`ELV1.Domain3`), itself certified.
-/

noncomputable section
namespace SHO18_MUTATE
open Set Filter Topology

/-! ## Part 2. The Hessian of a function of the length of a vector -/

/-- `F` has second derivative `d` at `0` (first derivative on a neighbourhood, differentiated once more). -/
def Second (F : ℝ → ℝ) (d : ℝ) : Prop :=
  ∃ F1 : ℝ → ℝ, (∀ᶠ t in 𝓝 (0:ℝ), HasDerivAt F (F1 t) t) ∧ HasDerivAt F1 d 0

/-- `Second` is the usual second derivative. -/
theorem Second.deriv_deriv {F : ℝ → ℝ} {d : ℝ} (h : Second F d) : deriv (deriv F) 0 = d := by
  obtain ⟨F1, h1, h2⟩ := h
  have e : deriv F =ᶠ[𝓝 0] F1 := h1.mono fun t ht => ht.deriv
  rw [e.deriv_eq, h2.deriv]

/-- Coefficient `A(theta)` of the clock's gradient term: `P` the pull, `D` its slope, `x` the background
acceleration in units of `a0`, `C = cos^2 theta`. (SHO9's function, same formula.) -/
def Aang (P D x C : ℝ) : ℝ := 2 * ((P / x) * (1 - C) + D * C)

/-- The extra pull that belongs to a response `mu`. -/
def pull (mu : ℝ → ℝ) (x : ℝ) : ℝ := x * (1 - mu x)

theorem pull_hasDeriv {mu : ℝ → ℝ} {m x : ℝ} (h : HasDerivAt mu m x) :
    HasDerivAt (pull mu) (1 - (mu x + x * m)) x := by
  have := (hasDerivAt_id' x).mul (h.const_sub 1)
  exact this.congr_deriv (by ring)

section inner
variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
open scoped RealInnerProductSpace

/-- Second derivative of `J(|a + t u|^2)` at `t = 0`: `2 J' |u|^2 + 4 J'' (a.u)^2`, in any inner product space. -/
theorem radial_second {J J1 : ℝ → ℝ} {j2 : ℝ} (a u : E)
    (h1 : ∀ᶠ s in 𝓝 (‖a‖ ^ 2), HasDerivAt J (J1 s) s) (h2 : HasDerivAt J1 j2 (‖a‖ ^ 2)) :
    Second (fun t => J (‖a + t • u‖ ^ 2)) (2 * J1 (‖a‖ ^ 2) * ‖u‖ ^ 2 + 4 * j2 * ⟪a, u⟫ ^ 2) := by
  have hq : ∀ t : ℝ, ‖a + t • u‖ ^ 2 = ‖a‖ ^ 2 + t * (2 * ⟪a, u⟫) + t ^ 2 * ‖u‖ ^ 2 := by
    intro t
    rw [norm_add_sq_real, inner_smul_right, norm_smul, mul_pow, Real.norm_eq_abs, sq_abs]; ring
  have hqd : ∀ t : ℝ, HasDerivAt (fun t => ‖a + t • u‖ ^ 2) (2 * ⟪a, u⟫ + 2 * t * ‖u‖ ^ 2) t := by
    intro t
    simp only [hq]
    have e1 := ((hasDerivAt_id' t).mul_const (2 * ⟪a, u⟫)).const_add (‖a‖ ^ 2)
    have e2 := ((hasDerivAt_pow 2 t).mul_const (‖u‖ ^ 2))
    exact (e1.add e2).congr_deriv (by push_cast; ring)
  have h0 : ‖a + (0:ℝ) • u‖ ^ 2 = ‖a‖ ^ 2 := by simp
  refine ⟨fun t => J1 (‖a + t • u‖ ^ 2) * (2 * ⟪a, u⟫ + 2 * t * ‖u‖ ^ 2), ?_, ?_⟩
  · have hc : Tendsto (fun t : ℝ => ‖a + t • u‖ ^ 2) (𝓝 0) (𝓝 (‖a‖ ^ 2)) := by
      have := (hqd 0).continuousAt.tendsto; rwa [h0] at this
    exact (hc.eventually h1).mono fun t ht => ht.comp t (hqd t)
  · have e1 : HasDerivAt (fun t : ℝ => J1 (‖a + t • u‖ ^ 2)) (j2 * (2 * ⟪a, u⟫ + 2 * 0 * ‖u‖ ^ 2)) 0 := by
      have h2' : HasDerivAt J1 j2 (‖a + (0:ℝ) • u‖ ^ 2) := by rw [h0]; exact h2
      exact h2'.comp (0:ℝ) (hqd 0)
    have e2 : HasDerivAt (fun t : ℝ => 2 * ⟪a, u⟫ + 2 * t * ‖u‖ ^ 2) (2 * ‖u‖ ^ 2) 0 := by
      have := (((hasDerivAt_id' (0:ℝ)).const_mul 2).mul_const (‖u‖ ^ 2)).const_add (2 * ⟪a, u⟫)
      exact this.congr_deriv (by ring)
    exact (e1.mul e2).congr_deriv (by rw [h0]; ring)

/-- MUTATED, must fail: `4 * j2 *` -> `2 * j2 *` -/
theorem radial_second_MUTATE {J J1 : ℝ → ℝ} {j2 : ℝ} (a u : E)
    (h1 : ∀ᶠ s in 𝓝 (‖a‖ ^ 2), HasDerivAt J (J1 s) s) (h2 : HasDerivAt J1 j2 (‖a‖ ^ 2)) :
    Second (fun t => J (‖a + t • u‖ ^ 2)) (2 * J1 (‖a‖ ^ 2) * ‖u‖ ^ 2 + 2 * j2 * ⟪a, u⟫ ^ 2) := by
  have hq : ∀ t : ℝ, ‖a + t • u‖ ^ 2 = ‖a‖ ^ 2 + t * (2 * ⟪a, u⟫) + t ^ 2 * ‖u‖ ^ 2 := by
    intro t
    rw [norm_add_sq_real, inner_smul_right, norm_smul, mul_pow, Real.norm_eq_abs, sq_abs]; ring
  have hqd : ∀ t : ℝ, HasDerivAt (fun t => ‖a + t • u‖ ^ 2) (2 * ⟪a, u⟫ + 2 * t * ‖u‖ ^ 2) t := by
    intro t
    simp only [hq]
    have e1 := ((hasDerivAt_id' t).mul_const (2 * ⟪a, u⟫)).const_add (‖a‖ ^ 2)
    have e2 := ((hasDerivAt_pow 2 t).mul_const (‖u‖ ^ 2))
    exact (e1.add e2).congr_deriv (by push_cast; ring)
  have h0 : ‖a + (0:ℝ) • u‖ ^ 2 = ‖a‖ ^ 2 := by simp
  refine ⟨fun t => J1 (‖a + t • u‖ ^ 2) * (2 * ⟪a, u⟫ + 2 * t * ‖u‖ ^ 2), ?_, ?_⟩
  · have hc : Tendsto (fun t : ℝ => ‖a + t • u‖ ^ 2) (𝓝 0) (𝓝 (‖a‖ ^ 2)) := by
      have := (hqd 0).continuousAt.tendsto; rwa [h0] at this
    exact (hc.eventually h1).mono fun t ht => ht.comp t (hqd t)
  · have e1 : HasDerivAt (fun t : ℝ => J1 (‖a + t • u‖ ^ 2)) (j2 * (2 * ⟪a, u⟫ + 2 * 0 * ‖u‖ ^ 2)) 0 := by
      have h2' : HasDerivAt J1 j2 (‖a + (0:ℝ) • u‖ ^ 2) := by rw [h0]; exact h2
      exact h2'.comp (0:ℝ) (hqd 0)
    have e2 : HasDerivAt (fun t : ℝ => 2 * ⟪a, u⟫ + 2 * t * ‖u‖ ^ 2) (2 * ‖u‖ ^ 2) 0 := by
      have := (((hasDerivAt_id' (0:ℝ)).const_mul 2).mul_const (‖u‖ ^ 2)).const_add (2 * ⟪a, u⟫)
      exact this.congr_deriv (by ring)
    exact (e1.mul e2).congr_deriv (by rw [h0]; ring)

/-- `mu = 1 + J'(Y)` read as a statement on `J`: slope `mu(sqrt Y / a0) - 1` for `Y > 0`. Its own derivative. -/
theorem J1_hasDeriv {mu : ℝ → ℝ} {m a0 Y : ℝ} (hY : 0 < Y)
    (hm : HasDerivAt mu m (Real.sqrt Y / a0)) :
    HasDerivAt (fun s => mu (Real.sqrt s / a0) - 1) (m * (1 / (2 * Real.sqrt Y) / a0)) Y := by
  have h1 := (Real.hasDerivAt_sqrt hY.ne').div_const a0
  exact (hm.comp Y h1).sub_const 1

/-- THE SECOND VARIATION OF THE J TERM IS `A(theta)`. Background acceleration `a` (any nonzero vector),
disturbance `u` at angle `theta`: the second derivative of `-2 J(|a + t u|^2)` is `2 A(theta) |u|^2`. -/
theorem hessian_is_Aang {J mu : ℝ → ℝ} {m a0 : ℝ} (ha0 : 0 < a0) {a : E} (ha : a ≠ 0) (u : E)
    (hJ : ∀ s, 0 < s → HasDerivAt J (mu (Real.sqrt s / a0) - 1) s) (hm : HasDerivAt mu m (‖a‖ / a0)) :
    Second (fun t => -2 * J (‖a + t • u‖ ^ 2))
      (2 * (Aang (pull mu (‖a‖ / a0)) (deriv (pull mu) (‖a‖ / a0)) (‖a‖ / a0)
        (Real.cos (InnerProductGeometry.angle a u) ^ 2) * ‖u‖ ^ 2)) := by
  have hn : 0 < ‖a‖ := norm_pos_iff.mpr ha
  have hY : 0 < ‖a‖ ^ 2 := by positivity
  have hs : Real.sqrt (‖a‖ ^ 2) = ‖a‖ := Real.sqrt_sq hn.le
  have h2 := J1_hasDeriv (mu := mu) (m := m) (a0 := a0) hY (by rw [hs]; exact hm)
  obtain ⟨F1, k1, k2⟩ := radial_second (J := J) a u ((lt_mem_nhds hY).mono fun s h => hJ s h) h2
  refine ⟨fun t => -2 * F1 t, k1.mono fun t ht => ht.const_mul (-2), (k2.const_mul (-2)).congr_deriv ?_⟩
  rw [(pull_hasDeriv hm).deriv, hs, ← InnerProductGeometry.cos_angle_mul_norm_mul_norm a u]
  simp only [Aang, pull]
  field_simp
  ring

/-- MUTATED, must fail: `(2 * (Aang (pull` -> `(1 * (Aang (pull` -/
theorem hessian_is_Aang_MUTATE {J mu : ℝ → ℝ} {m a0 : ℝ} (ha0 : 0 < a0) {a : E} (ha : a ≠ 0) (u : E)
    (hJ : ∀ s, 0 < s → HasDerivAt J (mu (Real.sqrt s / a0) - 1) s) (hm : HasDerivAt mu m (‖a‖ / a0)) :
    Second (fun t => -2 * J (‖a + t • u‖ ^ 2))
      (1 * (Aang (pull mu (‖a‖ / a0)) (deriv (pull mu) (‖a‖ / a0)) (‖a‖ / a0)
        (Real.cos (InnerProductGeometry.angle a u) ^ 2) * ‖u‖ ^ 2)) := by
  have hn : 0 < ‖a‖ := norm_pos_iff.mpr ha
  have hY : 0 < ‖a‖ ^ 2 := by positivity
  have hs : Real.sqrt (‖a‖ ^ 2) = ‖a‖ := Real.sqrt_sq hn.le
  have h2 := J1_hasDeriv (mu := mu) (m := m) (a0 := a0) hY (by rw [hs]; exact hm)
  obtain ⟨F1, k1, k2⟩ := radial_second (J := J) a u ((lt_mem_nhds hY).mono fun s h => hJ s h) h2
  refine ⟨fun t => -2 * F1 t, k1.mono fun t ht => ht.const_mul (-2), (k2.const_mul (-2)).congr_deriv ?_⟩
  rw [(pull_hasDeriv hm).deriv, hs, ← InnerProductGeometry.cos_angle_mul_norm_mul_norm a u]
  simp only [Aang, pull]
  field_simp
  ring

end inner

/-! ## Part 3b. Elimination of lapse and shift -/

/-- The short-wave quadratic Lagrangian of one scalar plane wave. `z` curvature amplitude, `v` its velocity divided by
`k`, `f` lapse amplitude, `c` = (shift potential amplitude) times `k`. That this IS the second-order expansion of the
action is `shortwave_limit` below. -/
def Lsw (β l A : ℝ) (z v f c : ℝ) : ℝ :=
  (1 - β) * (3 * v ^ 2 - 2 * v * c + c ^ 2) - (1 + l) * (3 * v - c) ^ 2 + (2 * z ^ 2 - 4 * f * z + A * f ^ 2)

/-- The same for a wave of wavenumber `k` in ordinary amplitudes: `z, zd = dz/dt, f, b` (shift potential `b`). -/
def Mk (Lag : ℝ → ℝ → ℝ → ℝ → ℝ) (k : ℝ) (z zd f b : ℝ) : ℝ := k ^ 2 * Lag z (zd / k) f (k * b)

/-- The Euler-Lagrange equations of a Lagrangian `M(z, zd, f, b)`: `f` and `b` carry no velocity. -/
def ELsys (M : ℝ → ℝ → ℝ → ℝ → ℝ) (z z1 f b : ℝ → ℝ) : Prop :=
  (∀ t, HasDerivAt z (z1 t) t) ∧
  (∀ t, deriv (fun q => M (z t) (z1 t) q (b t)) (f t) = 0) ∧
  (∀ t, deriv (fun q => M (z t) (z1 t) (f t) q) (b t) = 0) ∧
  (∀ t, HasDerivAt (fun τ => deriv (fun q => M (z τ) q (f τ) (b τ)) (z1 τ))
    (deriv (fun q => M q (z1 t) (f t) (b t)) (z t)) t)

/-- kinetic coefficient -/
def Zc (β l : ℝ) : ℝ := 2 * (1 - β) * (2 + β + 3 * l) / (β + l)
/-- gradient coefficient (times `k^2`) -/
def Gc (A : ℝ) : ℝ := 2 * (2 - A) / A

/-- Elimination by completing squares: the Lagrangian is `Z v^2 - G z^2` plus a square in the shift and a square in
the lapse. -/
theorem complete_squares {β l A : ℝ} (hbl : β + l ≠ 0) (hA : A ≠ 0) (z v f c : ℝ) :
    Lsw β l A z v f c = Zc β l * v ^ 2 - Gc A * z ^ 2
      - (β + l) * (c - (2 + β + 3 * l) / (β + l) * v) ^ 2 + A * (f - 2 * z / A) ^ 2 := by
  unfold Lsw Zc Gc
  field_simp
  ring

/-- MUTATED, must fail: `+ A * (f - 2 * z / A)` -> `+ A * (f - z / A)` -/
theorem complete_squares_MUTATE {β l A : ℝ} (hbl : β + l ≠ 0) (hA : A ≠ 0) (z v f c : ℝ) :
    Lsw β l A z v f c = Zc β l * v ^ 2 - Gc A * z ^ 2
      - (β + l) * (c - (2 + β + 3 * l) / (β + l) * v) ^ 2 + A * (f - z / A) ^ 2 := by
  unfold Lsw Zc Gc
  field_simp
  ring

/-- a quadratic polynomial's derivative -/
theorem quad_deriv (a b c q : ℝ) : HasDerivAt (fun q : ℝ => a * q ^ 2 + b * q + c) (2 * a * q + b) q := by
  have := (((hasDerivAt_pow 2 q).const_mul a).add ((hasDerivAt_id' q).const_mul b)).add_const c
  exact this.congr_deriv (by push_cast; ring)

theorem dM_f (β l A k z zd f b : ℝ) :
    deriv (fun q => Mk (Lsw β l A) k z zd q b) f = k ^ 2 * (2 * A * f - 4 * z) := by
  have h := quad_deriv (k ^ 2 * A) (k ^ 2 * (-4 * z))
    (k ^ 2 * ((1 - β) * (3 * (zd / k) ^ 2 - 2 * (zd / k) * (k * b) + (k * b) ^ 2)
      - (1 + l) * (3 * (zd / k) - k * b) ^ 2 + 2 * z ^ 2)) f
  rw [show (fun q => Mk (Lsw β l A) k z zd q b) = fun q => k ^ 2 * A * q ^ 2 + k ^ 2 * (-4 * z) * q
    + k ^ 2 * ((1 - β) * (3 * (zd / k) ^ 2 - 2 * (zd / k) * (k * b) + (k * b) ^ 2)
      - (1 + l) * (3 * (zd / k) - k * b) ^ 2 + 2 * z ^ 2) from by funext q; unfold Mk Lsw; ring, h.deriv]
  ring

theorem dM_b (β l A : ℝ) {k : ℝ} (hk : k ≠ 0) (z zd f b : ℝ) :
    deriv (fun q => Mk (Lsw β l A) k z zd f q) b
      = k ^ 2 * (2 * (2 + β + 3 * l) * zd - 2 * (β + l) * k ^ 2 * b) := by
  have h := quad_deriv (-(k ^ 2 * (β + l) * k ^ 2)) (k ^ 2 * (2 * (2 + β + 3 * l) * zd))
    (k ^ 2 * (-(3 * (2 + β + 3 * l)) * (zd / k) ^ 2 + (2 * z ^ 2 - 4 * f * z + A * f ^ 2))) b
  rw [show (fun q => Mk (Lsw β l A) k z zd f q) = fun q => -(k ^ 2 * (β + l) * k ^ 2) * q ^ 2
    + k ^ 2 * (2 * (2 + β + 3 * l) * zd) * q
    + k ^ 2 * (-(3 * (2 + β + 3 * l)) * (zd / k) ^ 2 + (2 * z ^ 2 - 4 * f * z + A * f ^ 2)) from by
      funext q; unfold Mk Lsw; field_simp; ring, h.deriv]
  ring

theorem dM_v (β l A : ℝ) {k : ℝ} (hk : k ≠ 0) (z zd f b : ℝ) :
    deriv (fun q => Mk (Lsw β l A) k z q f b) zd = -(6 * (2 + β + 3 * l)) * zd + 2 * (2 + β + 3 * l) * k ^ 2 * b := by
  have h := quad_deriv (-(3 * (2 + β + 3 * l))) (2 * (2 + β + 3 * l) * k ^ 2 * b)
    (k ^ 2 * (-(β + l) * (k * b) ^ 2 + (2 * z ^ 2 - 4 * f * z + A * f ^ 2))) zd
  rw [show (fun q => Mk (Lsw β l A) k z q f b) = fun q => -(3 * (2 + β + 3 * l)) * q ^ 2
    + 2 * (2 + β + 3 * l) * k ^ 2 * b * q
    + k ^ 2 * (-(β + l) * (k * b) ^ 2 + (2 * z ^ 2 - 4 * f * z + A * f ^ 2)) from by
      funext q; unfold Mk Lsw; field_simp; ring, h.deriv]
  ring

theorem dM_z (β l A k z zd f b : ℝ) :
    deriv (fun q => Mk (Lsw β l A) k q zd f b) z = k ^ 2 * (4 * z - 4 * f) := by
  have h := quad_deriv (k ^ 2 * 2) (k ^ 2 * (-4 * f))
    (k ^ 2 * ((1 - β) * (3 * (zd / k) ^ 2 - 2 * (zd / k) * (k * b) + (k * b) ^ 2)
      - (1 + l) * (3 * (zd / k) - k * b) ^ 2 + A * f ^ 2)) z
  rw [show (fun q => Mk (Lsw β l A) k q zd f b) = fun q => k ^ 2 * 2 * q ^ 2 + k ^ 2 * (-4 * f) * q
    + k ^ 2 * ((1 - β) * (3 * (zd / k) ^ 2 - 2 * (zd / k) * (k * b) + (k * b) ^ 2)
      - (1 + l) * (3 * (zd / k) - k * b) ^ 2 + A * f ^ 2) from by funext q; unfold Mk Lsw; ring, h.deriv]
  ring

/-- THE MODE EQUATION. The Euler-Lagrange system of the quadratic Lagrangian holds exactly when the lapse is `2z/A`,
the shift is `(2+beta+3 lambda) z'/((beta+lambda) k^2)`, and `Z z'' = -G k^2 z`. -/
theorem mode_equation {β l A k : ℝ} (hbl : β + l ≠ 0) (hA : A ≠ 0) (hk : k ≠ 0) (z z1 f b : ℝ → ℝ) :
    ELsys (Mk (Lsw β l A) k) z z1 f b ↔
      (∀ t, HasDerivAt z (z1 t) t) ∧ (∀ t, f t = 2 * z t / A) ∧
      (∀ t, b t = (2 + β + 3 * l) * z1 t / ((β + l) * k ^ 2)) ∧
      (∀ t, HasDerivAt (fun τ => Zc β l * z1 τ) (-(Gc A * k ^ 2 * z t)) t) := by
  unfold ELsys
  simp only [dM_f, dM_b β l A hk, dM_v β l A hk, dM_z]
  refine and_congr_right fun _ => ?_
  have hf : ∀ t, (k ^ 2 * (2 * A * f t - 4 * z t) = 0 ↔ f t = 2 * z t / A) := by
    intro t
    rw [mul_eq_zero, or_iff_right (pow_ne_zero 2 hk), eq_div_iff hA]
    constructor <;> intro h <;> linarith
  have hb : ∀ t, (k ^ 2 * (2 * (2 + β + 3 * l) * z1 t - 2 * (β + l) * k ^ 2 * b t) = 0 ↔
      b t = (2 + β + 3 * l) * z1 t / ((β + l) * k ^ 2)) := by
    intro t
    rw [mul_eq_zero, or_iff_right (pow_ne_zero 2 hk), eq_div_iff (mul_ne_zero hbl (pow_ne_zero 2 hk))]
    constructor <;> intro h <;> linarith
  simp only [hf, hb]
  refine and_congr_right fun Hf => and_congr_right fun Hb => ?_
  have e1 : (fun τ => -(6 * (2 + β + 3 * l)) * z1 τ + 2 * (2 + β + 3 * l) * k ^ 2 * b τ)
      = fun τ => 2 * (Zc β l * z1 τ) := by
    funext τ; rw [Hb τ]; unfold Zc; field_simp; ring
  rw [e1]
  refine forall_congr' fun t => ?_
  have e2 : k ^ 2 * (4 * z t - 4 * f t) = 2 * (-(Gc A * k ^ 2 * z t)) := by
    rw [Hf t]; unfold Gc; field_simp; ring
  rw [e2]
  constructor
  · intro h
    have := h.const_mul (1/2)
    simpa [← mul_assoc] using this
  · intro h; exact h.const_mul 2

/-- MUTATED, must fail: `(-(Gc A * k ^ 2 * z t))` -> `(Gc A * k ^ 2 * z t)` -/
theorem mode_equation_MUTATE {β l A k : ℝ} (hbl : β + l ≠ 0) (hA : A ≠ 0) (hk : k ≠ 0) (z z1 f b : ℝ → ℝ) :
    ELsys (Mk (Lsw β l A) k) z z1 f b ↔
      (∀ t, HasDerivAt z (z1 t) t) ∧ (∀ t, f t = 2 * z t / A) ∧
      (∀ t, b t = (2 + β + 3 * l) * z1 t / ((β + l) * k ^ 2)) ∧
      (∀ t, HasDerivAt (fun τ => Zc β l * z1 τ) (Gc A * k ^ 2 * z t) t) := by
  unfold ELsys
  simp only [dM_f, dM_b β l A hk, dM_v β l A hk, dM_z]
  refine and_congr_right fun _ => ?_
  have hf : ∀ t, (k ^ 2 * (2 * A * f t - 4 * z t) = 0 ↔ f t = 2 * z t / A) := by
    intro t
    rw [mul_eq_zero, or_iff_right (pow_ne_zero 2 hk), eq_div_iff hA]
    constructor <;> intro h <;> linarith
  have hb : ∀ t, (k ^ 2 * (2 * (2 + β + 3 * l) * z1 t - 2 * (β + l) * k ^ 2 * b t) = 0 ↔
      b t = (2 + β + 3 * l) * z1 t / ((β + l) * k ^ 2)) := by
    intro t
    rw [mul_eq_zero, or_iff_right (pow_ne_zero 2 hk), eq_div_iff (mul_ne_zero hbl (pow_ne_zero 2 hk))]
    constructor <;> intro h <;> linarith
  simp only [hf, hb]
  refine and_congr_right fun Hf => and_congr_right fun Hb => ?_
  have e1 : (fun τ => -(6 * (2 + β + 3 * l)) * z1 τ + 2 * (2 + β + 3 * l) * k ^ 2 * b τ)
      = fun τ => 2 * (Zc β l * z1 τ) := by
    funext τ; rw [Hb τ]; unfold Zc; field_simp; ring
  rw [e1]
  refine forall_congr' fun t => ?_
  have e2 : k ^ 2 * (4 * z t - 4 * f t) = 2 * (-(Gc A * k ^ 2 * z t)) := by
    rw [Hf t]; unfold Gc; field_simp; ring
  rw [e2]
  constructor
  · intro h
    have := h.const_mul (1/2)
    simpa [← mul_assoc] using this
  · intro h; exact h.const_mul 2

/-- In the marginal direction `A = 0` the lapse equation leaves no wave at all. -/
theorem marginal_no_wave {β l k : ℝ} (hk : k ≠ 0) {z z1 f b : ℝ → ℝ}
    (h : ELsys (Mk (Lsw β l 0) k) z z1 f b) : ∀ t, z t = 0 := by
  intro t
  have := h.2.1 t
  rw [dM_f, mul_eq_zero, or_iff_right (pow_ne_zero 2 hk)] at this
  linarith

/-- MUTATED, must fail: `z t = 0` -> `z t = 1` -/
theorem marginal_no_wave_MUTATE {β l k : ℝ} (hk : k ≠ 0) {z z1 f b : ℝ → ℝ}
    (h : ELsys (Mk (Lsw β l 0) k) z z1 f b) : ∀ t, z t = 1 := by
  intro t
  have := h.2.1 t
  rw [dM_f, mul_eq_zero, or_iff_right (pow_ne_zero 2 hk)] at this
  linarith

/-! ## Part 4. Bounded and growing solutions -/

/-- `z` solves `z'' = -r z` with velocity `z1`. -/
def Osc (r : ℝ) (z z1 : ℝ → ℝ) : Prop :=
  (∀ t, HasDerivAt z (z1 t) t) ∧ (∀ t, HasDerivAt z1 (-(r * z t)) t)

theorem const_of_deriv_zero {f : ℝ → ℝ} (h : ∀ t, HasDerivAt f 0 t) (t : ℝ) : f t = f 0 :=
  is_const_of_deriv_eq_zero (fun s => (h s).differentiableAt) (fun s => (h s).deriv) t 0

/-- `r > 0`: every solution stays bounded for all time. -/
theorem osc_bounded {r : ℝ} (hr : 0 < r) {z z1 : ℝ → ℝ} (h : Osc r z z1) : ∃ M, ∀ t, |z t| ≤ M := by
  have hE : ∀ t, HasDerivAt (fun t => z1 t ^ 2 + r * z t ^ 2) 0 t := by
    intro t
    have := ((h.2 t).pow 2).add (((h.1 t).pow 2).const_mul r)
    exact this.congr_deriv (by push_cast; ring)
  have hc := const_of_deriv_zero hE
  refine ⟨Real.sqrt ((z1 0 ^ 2 + r * z 0 ^ 2) / r), fun t => ?_⟩
  apply Real.abs_le_sqrt
  rw [le_div_iff₀ hr]
  have := hc t
  nlinarith [sq_nonneg (z1 t)]

/-- MUTATED, must fail: `(hr : 0 < r)` -> `(hr : r < 0)` -/
theorem osc_bounded_MUTATE {r : ℝ} (hr : r < 0) {z z1 : ℝ → ℝ} (h : Osc r z z1) : ∃ M, ∀ t, |z t| ≤ M := by
  have hE : ∀ t, HasDerivAt (fun t => z1 t ^ 2 + r * z t ^ 2) 0 t := by
    intro t
    have := ((h.2 t).pow 2).add (((h.1 t).pow 2).const_mul r)
    exact this.congr_deriv (by push_cast; ring)
  have hc := const_of_deriv_zero hE
  refine ⟨Real.sqrt ((z1 0 ^ 2 + r * z 0 ^ 2) / r), fun t => ?_⟩
  apply Real.abs_le_sqrt
  rw [le_div_iff₀ hr]
  have := hc t
  nlinarith [sq_nonneg (z1 t)]

/-- `r > 0`: a solution with any initial data. -/
theorem osc_exists {r : ℝ} (hr : 0 < r) (z0 v0 : ℝ) : ∃ z z1, Osc r z z1 ∧ z 0 = z0 ∧ z1 0 = v0 := by
  set w := Real.sqrt r
  have hw : 0 < w := Real.sqrt_pos.mpr hr
  have hw2 : w ^ 2 = r := Real.sq_sqrt hr.le
  have hl : ∀ t : ℝ, HasDerivAt (fun t => w * t) w t := fun t => by
    simpa using (hasDerivAt_id' t).const_mul w
  refine ⟨fun t => z0 * Real.cos (w * t) + v0 / w * Real.sin (w * t),
    fun t => -(z0 * w) * Real.sin (w * t) + v0 * Real.cos (w * t), ⟨fun t => ?_, fun t => ?_⟩, by simp, by simp⟩
  · have := ((hl t).cos.const_mul z0).add ((hl t).sin.const_mul (v0 / w))
    exact this.congr_deriv (by field_simp)
  · have := ((hl t).sin.const_mul (-(z0 * w))).add ((hl t).cos.const_mul v0)
    exact this.congr_deriv (by rw [← hw2]; field_simp; ring)

/-- `r < 0`: `exp(gamma t)`, `gamma = sqrt(-r)`, solves the equation. -/
theorem osc_growing {r : ℝ} (hr : r < 0) :
    Osc r (fun t => Real.exp (Real.sqrt (-r) * t)) (fun t => Real.sqrt (-r) * Real.exp (Real.sqrt (-r) * t)) := by
  have hw2 : Real.sqrt (-r) ^ 2 = -r := Real.sq_sqrt (by linarith)
  have hl : ∀ t : ℝ, HasDerivAt (fun t => Real.exp (Real.sqrt (-r) * t))
      (Real.sqrt (-r) * Real.exp (Real.sqrt (-r) * t)) t := fun t => by
    have h0 : HasDerivAt (fun t => Real.sqrt (-r) * t) (Real.sqrt (-r)) t := by
      simpa using (hasDerivAt_id' t).const_mul (Real.sqrt (-r))
    exact h0.exp.congr_deriv (by ring)
  refine ⟨hl, fun t => ((hl t).const_mul _).congr_deriv ?_⟩
  linear_combination (Real.exp (Real.sqrt (-r) * t)) * hw2

/-- `r < 0`: the data `(1, gamma)` have only the growing solution. -/
theorem osc_growing_unique {r : ℝ} (hr : r < 0) {z z1 : ℝ → ℝ} (h : Osc r z z1) (h0 : z 0 = 1)
    (h1 : z1 0 = Real.sqrt (-r)) : ∀ t, z t = Real.exp (Real.sqrt (-r) * t) := by
  set g := Real.sqrt (-r)
  have hg2 : g ^ 2 = -r := Real.sq_sqrt (by linarith)
  have he : ∀ s t : ℝ, HasDerivAt (fun t => Real.exp (s * t)) (Real.exp (s * t) * s) t := fun s t => by
    have h0 : HasDerivAt (fun t => s * t) s t := by simpa using (hasDerivAt_id' t).const_mul s
    exact h0.exp
  have a1 : ∀ t, HasDerivAt (fun t => (z1 t - g * z t) * Real.exp (g * t)) 0 t := fun t =>
    (((h.2 t).sub ((h.1 t).const_mul g)).mul (he g t)).congr_deriv
      (by simp only [Pi.sub_apply]; linear_combination (-(z t * Real.exp (g * t))) * hg2)
  have a2 : ∀ t, z1 t = g * z t := fun t => by
    have := const_of_deriv_zero a1 t
    simp only [h0, h1, mul_one, sub_self, zero_mul] at this
    rcases mul_eq_zero.mp this with h' | h'
    · linarith
    · exact absurd h' (Real.exp_pos _).ne'
  have a3 : ∀ t, HasDerivAt (fun t => z t * Real.exp (-g * t)) 0 t := fun t =>
    ((h.1 t).mul (he (-g) t)).congr_deriv (by rw [a2 t]; ring)
  intro t
  have := const_of_deriv_zero a3 t
  simp only [h0, mul_zero, Real.exp_zero, mul_one] at this
  calc z t = z t * (Real.exp (-g * t) * Real.exp (g * t)) := by rw [← Real.exp_add]; simp
    _ = Real.exp (g * t) := by rw [← mul_assoc, this, one_mul]

/-- MUTATED, must fail: `z t = Real.exp (Real.sqrt (-r) * t)` -> `z t = Real.exp (-Real.sqrt (-r) * t)` -/
theorem osc_growing_unique_MUTATE {r : ℝ} (hr : r < 0) {z z1 : ℝ → ℝ} (h : Osc r z z1) (h0 : z 0 = 1)
    (h1 : z1 0 = Real.sqrt (-r)) : ∀ t, z t = Real.exp (-Real.sqrt (-r) * t) := by
  set g := Real.sqrt (-r)
  have hg2 : g ^ 2 = -r := Real.sq_sqrt (by linarith)
  have he : ∀ s t : ℝ, HasDerivAt (fun t => Real.exp (s * t)) (Real.exp (s * t) * s) t := fun s t => by
    have h0 : HasDerivAt (fun t => s * t) s t := by simpa using (hasDerivAt_id' t).const_mul s
    exact h0.exp
  have a1 : ∀ t, HasDerivAt (fun t => (z1 t - g * z t) * Real.exp (g * t)) 0 t := fun t =>
    (((h.2 t).sub ((h.1 t).const_mul g)).mul (he g t)).congr_deriv
      (by simp only [Pi.sub_apply]; linear_combination (-(z t * Real.exp (g * t))) * hg2)
  have a2 : ∀ t, z1 t = g * z t := fun t => by
    have := const_of_deriv_zero a1 t
    simp only [h0, h1, mul_one, sub_self, zero_mul] at this
    rcases mul_eq_zero.mp this with h' | h'
    · linarith
    · exact absurd h' (Real.exp_pos _).ne'
  have a3 : ∀ t, HasDerivAt (fun t => z t * Real.exp (-g * t)) 0 t := fun t =>
    ((h.1 t).mul (he (-g) t)).congr_deriv (by rw [a2 t]; ring)
  intro t
  have := const_of_deriv_zero a3 t
  simp only [h0, mul_zero, Real.exp_zero, mul_one] at this
  calc z t = z t * (Real.exp (-g * t) * Real.exp (g * t)) := by rw [← Real.exp_add]; simp
    _ = Real.exp (g * t) := by rw [← mul_assoc, this, one_mul]

theorem exp_unbounded {g : ℝ} (hg : 0 < g) : ¬ ∃ M, ∀ t, 0 ≤ t → |Real.exp (g * t)| ≤ M := by
  rintro ⟨M, hM⟩
  have h1 := hM (|M| / g) (by positivity)
  rw [abs_of_pos (Real.exp_pos _), mul_div_cancel₀ _ hg.ne'] at h1
  linarith [Real.add_one_le_exp |M|, le_abs_self M]

/-- STABILITY CRITERION. For `Z z'' = -G k^2 z` (written `z'' = -(G k^2/Z) z`), every initial data set has a
solution bounded for `t >= 0` exactly when `G/Z > 0`. -/
theorem bounded_iff {Z G k : ℝ} (hk : k ≠ 0) :
    (∀ z0 v0, ∃ z z1, Osc (G * k ^ 2 / Z) z z1 ∧ z 0 = z0 ∧ z1 0 = v0 ∧ ∃ M, ∀ t, 0 ≤ t → |z t| ≤ M)
      ↔ 0 < G / Z := by
  have hk2 : 0 < k ^ 2 := by positivity
  have e : G * k ^ 2 / Z = G / Z * k ^ 2 := by ring
  rw [e]
  constructor
  · intro H
    by_contra hn
    rcases lt_or_eq_of_le (not_lt.mp hn) with hneg | hzero
    · have hr : G / Z * k ^ 2 < 0 := mul_neg_of_neg_of_pos hneg hk2
      obtain ⟨z, z1, h, h0, h1, M, hM⟩ := H 1 (Real.sqrt (-(G / Z * k ^ 2)))
      have hs := osc_growing_unique hr h h0 h1
      exact exp_unbounded (Real.sqrt_pos.mpr (neg_pos.mpr hr)) ⟨M, fun t ht => by rw [← hs t]; exact hM t ht⟩
    · obtain ⟨z, z1, h, h0, h1, M, hM⟩ := H 0 1
      rw [hzero, zero_mul] at h
      have a1 : ∀ t, z1 t = 1 := fun t => by
        rw [const_of_deriv_zero (fun s => (h.2 s).congr_deriv (by ring)) t, h1]
      have a2 : ∀ t, z t = t := fun t => by
        have := const_of_deriv_zero (f := fun s => z s - s)
          (fun s => ((h.1 s).sub (hasDerivAt_id' s)).congr_deriv (by rw [a1 s]; ring)) t
        simp only [h0, sub_zero] at this; linarith
      have := hM (|M| + 1) (by positivity)
      rw [a2, abs_of_pos (by positivity)] at this
      linarith [le_abs_self M]
  · intro H z0 v0
    have hr : 0 < G / Z * k ^ 2 := by positivity
    obtain ⟨z, z1, h, h0, h1⟩ := osc_exists hr z0 v0
    obtain ⟨M, hM⟩ := osc_bounded hr h
    exact ⟨z, z1, h, h0, h1, M, fun t _ => hM t⟩

/-- MUTATED, must fail: `↔ 0 < G / Z` -> `↔ G / Z < 0` -/
theorem bounded_iff_MUTATE {Z G k : ℝ} (hk : k ≠ 0) :
    (∀ z0 v0, ∃ z z1, Osc (G * k ^ 2 / Z) z z1 ∧ z 0 = z0 ∧ z1 0 = v0 ∧ ∃ M, ∀ t, 0 ≤ t → |z t| ≤ M)
      ↔ G / Z < 0 := by
  have hk2 : 0 < k ^ 2 := by positivity
  have e : G * k ^ 2 / Z = G / Z * k ^ 2 := by ring
  rw [e]
  constructor
  · intro H
    by_contra hn
    rcases lt_or_eq_of_le (not_lt.mp hn) with hneg | hzero
    · have hr : G / Z * k ^ 2 < 0 := mul_neg_of_neg_of_pos hneg hk2
      obtain ⟨z, z1, h, h0, h1, M, hM⟩ := H 1 (Real.sqrt (-(G / Z * k ^ 2)))
      have hs := osc_growing_unique hr h h0 h1
      exact exp_unbounded (Real.sqrt_pos.mpr (neg_pos.mpr hr)) ⟨M, fun t ht => by rw [← hs t]; exact hM t ht⟩
    · obtain ⟨z, z1, h, h0, h1, M, hM⟩ := H 0 1
      rw [hzero, zero_mul] at h
      have a1 : ∀ t, z1 t = 1 := fun t => by
        rw [const_of_deriv_zero (fun s => (h.2 s).congr_deriv (by ring)) t, h1]
      have a2 : ∀ t, z t = t := fun t => by
        have := const_of_deriv_zero (f := fun s => z s - s)
          (fun s => ((h.1 s).sub (hasDerivAt_id' s)).congr_deriv (by rw [a1 s]; ring)) t
        simp only [h0, sub_zero] at this; linarith
      have := hM (|M| + 1) (by positivity)
      rw [a2, abs_of_pos (by positivity)] at this
      linarith [le_abs_self M]
  · intro H z0 v0
    have hr : 0 < G / Z * k ^ 2 := by positivity
    obtain ⟨z, z1, h, h0, h1⟩ := osc_exists hr z0 v0
    obtain ⟨M, hM⟩ := osc_bounded hr h
    exact ⟨z, z1, h, h0, h1, M, fun t _ => hM t⟩

/-- A solution of the full system (curvature, lapse, shift) grows as `exp(g t)`. -/
def GrowsAt (M : ℝ → ℝ → ℝ → ℝ → ℝ) (g : ℝ) : Prop :=
  ∃ z1 f b, ELsys M (fun t => Real.exp (g * t)) z1 f b

/-- `G/Z < 0`: the full system has the growing wave, with rate `k sqrt(-G/Z)`. -/
theorem growing_mode {β l A k : ℝ} (hbl : β + l ≠ 0) (hA : A ≠ 0) (hk : 0 < k)
    (hneg : Gc A / Zc β l < 0) :
    GrowsAt (Mk (Lsw β l A) k) (k * Real.sqrt (-(Gc A / Zc β l))) := by
  have hZ : Zc β l ≠ 0 := by rintro h; rw [h, div_zero] at hneg; exact lt_irrefl _ hneg
  have hr : Gc A / Zc β l * k ^ 2 < 0 := mul_neg_of_neg_of_pos hneg (by positivity)
  have hs : Real.sqrt (-(Gc A / Zc β l * k ^ 2)) = k * Real.sqrt (-(Gc A / Zc β l)) := by
    rw [show -(Gc A / Zc β l * k ^ 2) = k ^ 2 * (-(Gc A / Zc β l)) by ring,
      Real.sqrt_mul (by positivity), Real.sqrt_sq hk.le]
  have h := osc_growing hr
  rw [hs] at h
  refine ⟨_, fun t => 2 * Real.exp (k * Real.sqrt (-(Gc A / Zc β l)) * t) / A, _,
    (mode_equation hbl hA hk.ne' _ _ _ _).mpr ⟨h.1, fun t => rfl, fun t => rfl, fun t => ?_⟩⟩
  refine ((h.2 t).const_mul (Zc β l)).congr_deriv ?_
  field_simp

/-- MUTATED, must fail: `Gc A / Zc β l < 0)` -> `0 < Gc A / Zc β l)` -/
theorem growing_mode_MUTATE {β l A k : ℝ} (hbl : β + l ≠ 0) (hA : A ≠ 0) (hk : 0 < k)
    (hneg : 0 < Gc A / Zc β l) :
    GrowsAt (Mk (Lsw β l A) k) (k * Real.sqrt (-(Gc A / Zc β l))) := by
  have hZ : Zc β l ≠ 0 := by rintro h; rw [h, div_zero] at hneg; exact lt_irrefl _ hneg
  have hr : Gc A / Zc β l * k ^ 2 < 0 := mul_neg_of_neg_of_pos hneg (by positivity)
  have hs : Real.sqrt (-(Gc A / Zc β l * k ^ 2)) = k * Real.sqrt (-(Gc A / Zc β l)) := by
    rw [show -(Gc A / Zc β l * k ^ 2) = k ^ 2 * (-(Gc A / Zc β l)) by ring,
      Real.sqrt_mul (by positivity), Real.sqrt_sq hk.le]
  have h := osc_growing hr
  rw [hs] at h
  refine ⟨_, fun t => 2 * Real.exp (k * Real.sqrt (-(Gc A / Zc β l)) * t) / A, _,
    (mode_equation hbl hA hk.ne' _ _ _ _).mpr ⟨h.1, fun t => rfl, fun t => rfl, fun t => ?_⟩⟩
  refine ((h.2 t).const_mul (Zc β l)).congr_deriv ?_
  field_simp

/-- `G/Z > 0`: every solution of the full system is bounded for all time, lapse included. -/
theorem all_bounded {β l A k : ℝ} (hbl : β + l ≠ 0) (hA : A ≠ 0) (hk : k ≠ 0)
    (hpos : 0 < Gc A / Zc β l) {z z1 f b : ℝ → ℝ} (h : ELsys (Mk (Lsw β l A) k) z z1 f b) :
    ∃ M, ∀ t, |z t| ≤ M ∧ |f t| ≤ 2 * M / |A| := by
  have hZ : Zc β l ≠ 0 := by rintro h; rw [h, div_zero] at hpos; exact lt_irrefl _ hpos
  obtain ⟨h1, h2, _, h4⟩ := (mode_equation hbl hA hk z z1 f b).mp h
  have ho : Osc (Gc A / Zc β l * k ^ 2) z z1 := by
    refine ⟨h1, fun t => ?_⟩
    have := (h4 t).const_mul (Zc β l)⁻¹
    have e : (fun τ => (Zc β l)⁻¹ * (Zc β l * z1 τ)) = z1 := by funext τ; field_simp
    rw [e] at this
    exact this.congr_deriv (by field_simp)
  obtain ⟨M, hM⟩ := osc_bounded (by positivity) ho
  refine ⟨M, fun t => ⟨hM t, ?_⟩⟩
  rw [h2 t, abs_div, abs_mul, abs_two]
  gcongr
  exact hM t

/-- MUTATED, must fail: `0 < Gc A / Zc β l` -> `Gc A / Zc β l < 0` -/
theorem all_bounded_MUTATE {β l A k : ℝ} (hbl : β + l ≠ 0) (hA : A ≠ 0) (hk : k ≠ 0)
    (hpos : Gc A / Zc β l < 0) {z z1 f b : ℝ → ℝ} (h : ELsys (Mk (Lsw β l A) k) z z1 f b) :
    ∃ M, ∀ t, |z t| ≤ M ∧ |f t| ≤ 2 * M / |A| := by
  have hZ : Zc β l ≠ 0 := by rintro h; rw [h, div_zero] at hpos; exact lt_irrefl _ hpos
  obtain ⟨h1, h2, _, h4⟩ := (mode_equation hbl hA hk z z1 f b).mp h
  have ho : Osc (Gc A / Zc β l * k ^ 2) z z1 := by
    refine ⟨h1, fun t => ?_⟩
    have := (h4 t).const_mul (Zc β l)⁻¹
    have e : (fun τ => (Zc β l)⁻¹ * (Zc β l * z1 τ)) = z1 := by funext τ; field_simp
    rw [e] at this
    exact this.congr_deriv (by field_simp)
  obtain ⟨M, hM⟩ := osc_bounded (by positivity) ho
  refine ⟨M, fun t => ⟨hM t, ?_⟩⟩
  rw [h2 t, abs_div, abs_mul, abs_two]
  gcongr
  exact hM t

/-- A FALLING PULL IS UNSTABLE, whatever the sign of `Z`, with no upper limit on the rate: for every `R` some
direction has a wave growing faster than `R k`, at every wavenumber `k`. -/
theorem falling_pull_unstable {β l P D x : ℝ} (hbl : β + l ≠ 0) (hZ : Zc β l ≠ 0) (hx : 0 < x) (hP : 0 < P)
    (hD : D < 0) (R : ℝ) :
    ∃ C ∈ Ioo (0:ℝ) 1, ∀ k, 0 < k → ∃ g, R * k < g ∧ 0 < g ∧ GrowsAt (Mk (Lsw β l (Aang P D x C)) k) g := by
  have hq : 0 < P / x := div_pos hP hx
  set q := P / x with hqdef
  have key : ∀ e : ℝ, 2 * D < e → e < 2 * q → ∃ C ∈ Ioo (0 : ℝ) 1, Aang P D x C = e := by
    intro e h1 h2
    have hs : 0 < q - D := by linarith
    refine ⟨(q - e / 2) / (q - D), ⟨div_pos (by linarith) hs, ?_⟩, ?_⟩
    · rw [div_lt_one hs]; linarith
    · simp only [Aang, ← hqdef]
      field_simp
      ring
  set Z := Zc β l
  have hZa : 0 < |Z| := abs_pos.mpr hZ
  set B := |Z| * (R ^ 2 + 1) + 2 with hB
  have hBpos : 0 < B := by positivity
  obtain ⟨d, hd0, hdq, hdD, hdB⟩ : ∃ d : ℝ, 0 < d ∧ d < 2 * q ∧ d < -(2 * D) ∧ d * B ≤ 4 := by
    refine ⟨min (min q (-D)) (4 / B), lt_min (lt_min hq (by linarith)) (by positivity), ?_, ?_, ?_⟩
    · have := (min_le_left (min q (-D)) (4 / B)).trans (min_le_left _ _); linarith
    · have := (min_le_left (min q (-D)) (4 / B)).trans (min_le_right _ _); linarith
    · calc _ ≤ 4 / B * B := mul_le_mul_of_nonneg_right (min_le_right _ _) hBpos.le
        _ = 4 := div_mul_cancel₀ _ hBpos.ne'
  have h4 : B ≤ 4 / d := by rw [le_div_iff₀ hd0]; linarith
  -- the value A = s d with s = -sign Z
  obtain ⟨A, hA1, hA2, hA0, hrate⟩ : ∃ A : ℝ, 2 * D < A ∧ A < 2 * q ∧ A ≠ 0 ∧ Gc A / Z < -(R ^ 2) := by
    rcases lt_or_gt_of_ne hZ with hneg | hpos
    · refine ⟨d, by linarith, hdq, hd0.ne', ?_⟩
      have e : Gc d = 4 / d - 2 := by unfold Gc; field_simp; ring
      rw [e, div_lt_iff_of_neg hneg]
      rw [abs_of_neg hneg] at hB
      nlinarith
    · refine ⟨-d, by linarith, by linarith, neg_ne_zero.mpr hd0.ne', ?_⟩
      have e : Gc (-d) = -(4 / d) - 2 := by unfold Gc; field_simp; ring
      rw [e, div_lt_iff₀ hpos]
      rw [abs_of_pos hpos] at hB
      nlinarith
  obtain ⟨C, hC, hAC⟩ := key A hA1 hA2
  refine ⟨C, hC, fun k hk => ⟨k * Real.sqrt (-(Gc A / Z)), ?_, ?_, ?_⟩⟩
  · rw [mul_comm]
    refine mul_lt_mul_of_pos_left ?_ hk
    exact Real.lt_sqrt_of_sq_lt (by linarith)
  · exact mul_pos hk (Real.sqrt_pos.mpr (by nlinarith [sq_nonneg R]))
  · rw [hAC]; exact growing_mode hbl hA0 hk (by nlinarith [sq_nonneg R])

/-- MUTATED, must fail: `(hD : D < 0)` -> `(hD : 0 < D)` -/
theorem falling_pull_unstable_MUTATE {β l P D x : ℝ} (hbl : β + l ≠ 0) (hZ : Zc β l ≠ 0) (hx : 0 < x) (hP : 0 < P)
    (hD : 0 < D) (R : ℝ) :
    ∃ C ∈ Ioo (0:ℝ) 1, ∀ k, 0 < k → ∃ g, R * k < g ∧ 0 < g ∧ GrowsAt (Mk (Lsw β l (Aang P D x C)) k) g := by
  have hq : 0 < P / x := div_pos hP hx
  set q := P / x with hqdef
  have key : ∀ e : ℝ, 2 * D < e → e < 2 * q → ∃ C ∈ Ioo (0 : ℝ) 1, Aang P D x C = e := by
    intro e h1 h2
    have hs : 0 < q - D := by linarith
    refine ⟨(q - e / 2) / (q - D), ⟨div_pos (by linarith) hs, ?_⟩, ?_⟩
    · rw [div_lt_one hs]; linarith
    · simp only [Aang, ← hqdef]
      field_simp
      ring
  set Z := Zc β l
  have hZa : 0 < |Z| := abs_pos.mpr hZ
  set B := |Z| * (R ^ 2 + 1) + 2 with hB
  have hBpos : 0 < B := by positivity
  obtain ⟨d, hd0, hdq, hdD, hdB⟩ : ∃ d : ℝ, 0 < d ∧ d < 2 * q ∧ d < -(2 * D) ∧ d * B ≤ 4 := by
    refine ⟨min (min q (-D)) (4 / B), lt_min (lt_min hq (by linarith)) (by positivity), ?_, ?_, ?_⟩
    · have := (min_le_left (min q (-D)) (4 / B)).trans (min_le_left _ _); linarith
    · have := (min_le_left (min q (-D)) (4 / B)).trans (min_le_right _ _); linarith
    · calc _ ≤ 4 / B * B := mul_le_mul_of_nonneg_right (min_le_right _ _) hBpos.le
        _ = 4 := div_mul_cancel₀ _ hBpos.ne'
  have h4 : B ≤ 4 / d := by rw [le_div_iff₀ hd0]; linarith
  -- the value A = s d with s = -sign Z
  obtain ⟨A, hA1, hA2, hA0, hrate⟩ : ∃ A : ℝ, 2 * D < A ∧ A < 2 * q ∧ A ≠ 0 ∧ Gc A / Z < -(R ^ 2) := by
    rcases lt_or_gt_of_ne hZ with hneg | hpos
    · refine ⟨d, by linarith, hdq, hd0.ne', ?_⟩
      have e : Gc d = 4 / d - 2 := by unfold Gc; field_simp; ring
      rw [e, div_lt_iff_of_neg hneg]
      rw [abs_of_neg hneg] at hB
      nlinarith
    · refine ⟨-d, by linarith, by linarith, neg_ne_zero.mpr hd0.ne', ?_⟩
      have e : Gc (-d) = -(4 / d) - 2 := by unfold Gc; field_simp; ring
      rw [e, div_lt_iff₀ hpos]
      rw [abs_of_pos hpos] at hB
      nlinarith
  obtain ⟨C, hC, hAC⟩ := key A hA1 hA2
  refine ⟨C, hC, fun k hk => ⟨k * Real.sqrt (-(Gc A / Z)), ?_, ?_, ?_⟩⟩
  · rw [mul_comm]
    refine mul_lt_mul_of_pos_left ?_ hk
    exact Real.lt_sqrt_of_sq_lt (by linarith)
  · exact mul_pos hk (Real.sqrt_pos.mpr (by nlinarith [sq_nonneg R]))
  · rw [hAC]; exact growing_mode hbl hA0 hk (by nlinarith [sq_nonneg R])

/-- With `Z > 0` the sign of the pull itself is not needed: a falling slope alone gives a growing wave. -/
theorem falling_slope_unstable_pos {β l P D x : ℝ} (hbl : β + l ≠ 0) (hZ : 0 < Zc β l) (hD : D < 0) :
    ∀ k, 0 < k → ∃ g, 0 < g ∧ GrowsAt (Mk (Lsw β l (Aang P D x 1)) k) g := by
  intro k hk
  have e : Aang P D x 1 = 2 * D := by unfold Aang; ring
  have hG : Gc (2 * D) / Zc β l < 0 :=
    div_neg_of_neg_of_pos (div_neg_of_pos_of_neg (by linarith) (by linarith)) hZ
  exact ⟨_, mul_pos hk (Real.sqrt_pos.mpr (neg_pos.mpr hG)), by
    rw [e]; exact growing_mode hbl (by linarith : 2 * D < 0).ne hk hG⟩

/-- MUTATED, must fail: `(hD : D < 0)` -> `(hD : 0 < D)` -/
theorem falling_slope_unstable_pos_MUTATE {β l P D x : ℝ} (hbl : β + l ≠ 0) (hZ : 0 < Zc β l) (hD : 0 < D) :
    ∀ k, 0 < k → ∃ g, 0 < g ∧ GrowsAt (Mk (Lsw β l (Aang P D x 1)) k) g := by
  intro k hk
  have e : Aang P D x 1 = 2 * D := by unfold Aang; ring
  have hG : Gc (2 * D) / Zc β l < 0 :=
    div_neg_of_neg_of_pos (div_neg_of_pos_of_neg (by linarith) (by linarith)) hZ
  exact ⟨_, mul_pos hk (Real.sqrt_pos.mpr (neg_pos.mpr hG)), by
    rw [e]; exact growing_mode hbl (by linarith : 2 * D < 0).ne hk hG⟩

/-- With `Z < 0` positivity of the pull IS needed: for a negative falling pull every wave in every direction stays
bounded (such a theory has a negative-energy wave instead). -/
theorem negative_pull_exception {β l P D x C k : ℝ} (hbl : β + l ≠ 0) (hZ : Zc β l < 0) (hx : 0 < x) (hP : P < 0)
    (hD : D < 0) (hC : C ∈ Icc (0:ℝ) 1) (hk : k ≠ 0) {z z1 f b : ℝ → ℝ}
    (h : ELsys (Mk (Lsw β l (Aang P D x C)) k) z z1 f b) : ∃ M, ∀ t, |z t| ≤ M := by
  have hq : P / x < 0 := div_neg_of_neg_of_pos hP hx
  have hA : Aang P D x C < 0 := by
    unfold Aang
    rcases eq_or_lt_of_le hC.1 with h0 | h0
    · rw [← h0]; linarith
    · nlinarith [mul_neg_of_neg_of_pos hD h0, mul_nonneg_of_nonpos_of_nonpos hq.le (by linarith [hC.2] : C - 1 ≤ 0)]
  have hG : Gc (Aang P D x C) < 0 := div_neg_of_pos_of_neg (by linarith) hA
  obtain ⟨M, hM⟩ := all_bounded hbl hA.ne hk (div_pos_of_neg_of_neg hG hZ) h
  exact ⟨M, fun t => (hM t).1⟩

/-- MUTATED, must fail: `(hZ : Zc β l < 0)` -> `(hZ : 0 < Zc β l)` -/
theorem negative_pull_exception_MUTATE {β l P D x C k : ℝ} (hbl : β + l ≠ 0) (hZ : 0 < Zc β l) (hx : 0 < x) (hP : P < 0)
    (hD : D < 0) (hC : C ∈ Icc (0:ℝ) 1) (hk : k ≠ 0) {z z1 f b : ℝ → ℝ}
    (h : ELsys (Mk (Lsw β l (Aang P D x C)) k) z z1 f b) : ∃ M, ∀ t, |z t| ≤ M := by
  have hq : P / x < 0 := div_neg_of_neg_of_pos hP hx
  have hA : Aang P D x C < 0 := by
    unfold Aang
    rcases eq_or_lt_of_le hC.1 with h0 | h0
    · rw [← h0]; linarith
    · nlinarith [mul_neg_of_neg_of_pos hD h0, mul_nonneg_of_nonpos_of_nonpos hq.le (by linarith [hC.2] : C - 1 ≤ 0)]
  have hG : Gc (Aang P D x C) < 0 := div_neg_of_pos_of_neg (by linarith) hA
  obtain ⟨M, hM⟩ := all_bounded hbl hA.ne hk (div_pos_of_neg_of_neg hG hZ) h
  exact ⟨M, fun t => (hM t).1⟩

/-! ## Part 5. Laws -/

/-- The adopted response. -/
def muAd (x : ℝ) : ℝ := x / (1 + x)

theorem muAd_hasDeriv {x : ℝ} (hx : 0 < x) : HasDerivAt muAd (1 / (1 + x) ^ 2) x := by
  have h1 : (1 + x) ≠ 0 := by positivity
  have := (hasDerivAt_id' x).div ((hasDerivAt_id' x).const_add 1) h1
  exact this.congr_deriv (by ring)

/-- The adopted extra pull is `x/(1+x)`, with slope `1/(1+x)^2`. -/
theorem adopted_pull {x : ℝ} (hx : 0 < x) :
    pull muAd x = x / (1 + x) ∧ deriv (pull muAd) x = 1 / (1 + x) ^ 2 := by
  have h1 : (1 + x) ≠ 0 := by positivity
  constructor
  · unfold pull muAd; field_simp; ring
  · rw [(pull_hasDeriv (muAd_hasDeriv hx)).deriv]; unfold muAd; field_simp; ring

/-- `0 < A(theta) < 2` for the adopted law, at every acceleration and every angle. -/
theorem adopted_A_range {x C : ℝ} (hx : 0 < x) (hC : C ∈ Icc (0:ℝ) 1) :
    0 < Aang (pull muAd x) (deriv (pull muAd) x) x C ∧ Aang (pull muAd x) (deriv (pull muAd) x) x C < 2 := by
  obtain ⟨e1, e2⟩ := adopted_pull hx
  have h1 : 0 < 1 + x := by linarith
  have e : Aang (pull muAd x) (deriv (pull muAd) x) x C = 2 * (1 + x * (1 - C)) / (1 + x) ^ 2 := by
    rw [e1, e2]; unfold Aang; field_simp; ring
  have hC1 : 0 ≤ 1 - C := by linarith [hC.2]
  rw [e]
  constructor
  · have := mul_nonneg hx.le hC1; positivity
  · rw [div_lt_iff₀ (by positivity)]
    nlinarith [mul_nonneg hx.le hC.1, sq_nonneg x, mul_pos hx hx]

/-- MUTATED, must fail: `x C < 2 :=` -> `x C < 1 :=` -/
theorem adopted_A_range_MUTATE {x C : ℝ} (hx : 0 < x) (hC : C ∈ Icc (0:ℝ) 1) :
    0 < Aang (pull muAd x) (deriv (pull muAd) x) x C ∧ Aang (pull muAd x) (deriv (pull muAd) x) x C < 1 := by
  obtain ⟨e1, e2⟩ := adopted_pull hx
  have h1 : 0 < 1 + x := by linarith
  have e : Aang (pull muAd x) (deriv (pull muAd) x) x C = 2 * (1 + x * (1 - C)) / (1 + x) ^ 2 := by
    rw [e1, e2]; unfold Aang; field_simp; ring
  have hC1 : 0 ≤ 1 - C := by linarith [hC.2]
  rw [e]
  constructor
  · have := mul_nonneg hx.le hC1; positivity
  · rw [div_lt_iff₀ (by positivity)]
    nlinarith [mul_nonneg hx.le hC.1, sq_nonneg x, mul_pos hx hx]

/-- THE ADOPTED LAW IS HEALTHY AT THIS ORDER: `Z > 0`, and every wave at every acceleration, angle and wavenumber
stays bounded. -/
theorem adopted_healthy {β l : ℝ} (hβ : β < 1) (hs : 0 < (2 + β + 3 * l) / (β + l)) :
    0 < Zc β l ∧ ∀ x, 0 < x → ∀ C ∈ Icc (0:ℝ) 1, ∀ k, k ≠ 0 → ∀ z z1 f b,
      ELsys (Mk (Lsw β l (Aang (pull muAd x) (deriv (pull muAd) x) x C)) k) z z1 f b → ∃ M, ∀ t, |z t| ≤ M := by
  have hbl : β + l ≠ 0 := by rintro h; rw [h, div_zero] at hs; exact lt_irrefl _ hs
  have hZ : 0 < Zc β l := by
    have e : Zc β l = 2 * (1 - β) * ((2 + β + 3 * l) / (β + l)) := by unfold Zc; ring
    rw [e]; exact mul_pos (by linarith) hs
  refine ⟨hZ, fun x hx C hC k hk z z1 f b h => ?_⟩
  obtain ⟨a1, a2⟩ := adopted_A_range hx hC
  have hG : 0 < Gc (Aang (pull muAd x) (deriv (pull muAd) x) x C) := div_pos (by linarith) a1
  obtain ⟨M, hM⟩ := all_bounded hbl a1.ne' hk (div_pos hG hZ) h
  exact ⟨M, fun t => (hM t).1⟩

/-- MUTATED, must fail: `(hβ : β < 1)` -> `(hβ : 1 < β)` -/
theorem adopted_healthy_MUTATE {β l : ℝ} (hβ : 1 < β) (hs : 0 < (2 + β + 3 * l) / (β + l)) :
    0 < Zc β l ∧ ∀ x, 0 < x → ∀ C ∈ Icc (0:ℝ) 1, ∀ k, k ≠ 0 → ∀ z z1 f b,
      ELsys (Mk (Lsw β l (Aang (pull muAd x) (deriv (pull muAd) x) x C)) k) z z1 f b → ∃ M, ∀ t, |z t| ≤ M := by
  have hbl : β + l ≠ 0 := by rintro h; rw [h, div_zero] at hs; exact lt_irrefl _ hs
  have hZ : 0 < Zc β l := by
    have e : Zc β l = 2 * (1 - β) * ((2 + β + 3 * l) / (β + l)) := by unfold Zc; ring
    rw [e]; exact mul_pos (by linarith) hs
  refine ⟨hZ, fun x hx C hC k hk z z1 f b h => ?_⟩
  obtain ⟨a1, a2⟩ := adopted_A_range hx hC
  have hG : 0 < Gc (Aang (pull muAd x) (deriv (pull muAd) x) x C) := div_pos (by linarith) a1
  obtain ⟨M, hM⟩ := all_bounded hbl a1.ne' hk (div_pos hG hZ) h
  exact ⟨M, fun t => (hM t).1⟩

/-- A pull that is lower at a later point falls somewhere in between WHILE STILL POSITIVE. -/
theorem falls_somewhere {p p' : ℝ → ℝ} {x1 x2 : ℝ} (h12 : x1 < x2)
    (hd : ∀ x ∈ Icc x1 x2, HasDerivAt p (p' x) x) (h1 : 0 < p x1) (h2 : p x2 < p x1) :
    ∃ x ∈ Ioo x1 x2, 0 < p x ∧ p' x < 0 := by
  have hc : ContinuousOn p (Icc x1 x2) := fun x hx => (hd x hx).continuousAt.continuousWithinAt
  set L := (p x1 + max (p x2) 0) / 2 with hL
  have hm : max (p x2) 0 < p x1 := max_lt h2 h1
  have hL0 : 0 < L := by have := le_max_right (p x2) 0; rw [hL]; linarith
  have hL1 : L < p x1 := by rw [hL]; linarith
  have hL2 : p x2 ≤ L := by have := le_max_left (p x2) 0; rw [hL]; linarith
  have hK : IsCompact (Icc x1 x2 ∩ p ⁻¹' Iic L) :=
    isCompact_Icc.of_isClosed_subset (hc.preimage_isClosed_of_isClosed isClosed_Icc isClosed_Iic) inter_subset_left
  obtain ⟨y, ⟨hyI, hyL⟩, hymin⟩ := hK.exists_isLeast ⟨x2, right_mem_Icc.mpr h12.le, hL2⟩
  have hyL' : p y ≤ L := hyL
  have hy1 : x1 < y := lt_of_le_of_ne hyI.1 (by rintro rfl; linarith)
  obtain ⟨x, hx, he⟩ := exists_hasDerivAt_eq_slope p p' hy1
    (hc.mono (Icc_subset_Icc_right hyI.2)) (fun x hx => hd x ⟨hx.1.le, hx.2.le.trans hyI.2⟩)
  refine ⟨x, ⟨hx.1, hx.2.trans_le hyI.2⟩, ?_, ?_⟩
  · by_contra hn
    have : y ≤ x := hymin ⟨⟨hx.1.le, hx.2.le.trans hyI.2⟩, show p x ≤ L by linarith⟩
    linarith [hx.2]
  · rw [he]; exact div_neg_of_neg_of_pos (by linarith) (by linarith)

/-- MUTATED, must fail: `p' x < 0 := by` -> `0 < p' x := by` -/
theorem falls_somewhere_MUTATE {p p' : ℝ → ℝ} {x1 x2 : ℝ} (h12 : x1 < x2)
    (hd : ∀ x ∈ Icc x1 x2, HasDerivAt p (p' x) x) (h1 : 0 < p x1) (h2 : p x2 < p x1) :
    ∃ x ∈ Ioo x1 x2, 0 < p x ∧ 0 < p' x := by
  have hc : ContinuousOn p (Icc x1 x2) := fun x hx => (hd x hx).continuousAt.continuousWithinAt
  set L := (p x1 + max (p x2) 0) / 2 with hL
  have hm : max (p x2) 0 < p x1 := max_lt h2 h1
  have hL0 : 0 < L := by have := le_max_right (p x2) 0; rw [hL]; linarith
  have hL1 : L < p x1 := by rw [hL]; linarith
  have hL2 : p x2 ≤ L := by have := le_max_left (p x2) 0; rw [hL]; linarith
  have hK : IsCompact (Icc x1 x2 ∩ p ⁻¹' Iic L) :=
    isCompact_Icc.of_isClosed_subset (hc.preimage_isClosed_of_isClosed isClosed_Icc isClosed_Iic) inter_subset_left
  obtain ⟨y, ⟨hyI, hyL⟩, hymin⟩ := hK.exists_isLeast ⟨x2, right_mem_Icc.mpr h12.le, hL2⟩
  have hyL' : p y ≤ L := hyL
  have hy1 : x1 < y := lt_of_le_of_ne hyI.1 (by rintro rfl; linarith)
  obtain ⟨x, hx, he⟩ := exists_hasDerivAt_eq_slope p p' hy1
    (hc.mono (Icc_subset_Icc_right hyI.2)) (fun x hx => hd x ⟨hx.1.le, hx.2.le.trans hyI.2⟩)
  refine ⟨x, ⟨hx.1, hx.2.trans_le hyI.2⟩, ?_, ?_⟩
  · by_contra hn
    have : y ≤ x := hymin ⟨⟨hx.1.le, hx.2.le.trans hyI.2⟩, show p x ≤ L by linarith⟩
    linarith [hx.2]
  · rw [he]; exact div_neg_of_neg_of_pos (by linarith) (by linarith)

/-- A LAW WITH AN END, or any law whose extra pull tends to zero: if the pull is positive somewhere, there is an
acceleration at which it is positive and falling. (A pull that is exactly zero beyond some `X` is included.) -/
theorem ending_pull_falls {p p' : ℝ → ℝ} (hd : ∀ x, 0 < x → HasDerivAt p (p' x) x) {x1 : ℝ} (hx1 : 0 < x1)
    (h1 : 0 < p x1) (hlim : Tendsto p atTop (𝓝 0)) : ∃ x, x1 < x ∧ 0 < p x ∧ p' x < 0 := by
  obtain ⟨x2, h2, h3⟩ := ((hlim.eventually (gt_mem_nhds h1)).and (eventually_gt_atTop x1)).exists
  obtain ⟨x, hx, h⟩ := falls_somewhere h3 (fun x hx => hd x (hx1.trans_le hx.1)) h1 h2
  exact ⟨x, hx.1, h⟩

/-- MUTATED, must fail: `p' x < 0 := by` -> `0 < p' x := by` -/
theorem ending_pull_falls_MUTATE {p p' : ℝ → ℝ} (hd : ∀ x, 0 < x → HasDerivAt p (p' x) x) {x1 : ℝ} (hx1 : 0 < x1)
    (h1 : 0 < p x1) (hlim : Tendsto p atTop (𝓝 0)) : ∃ x, x1 < x ∧ 0 < p x ∧ 0 < p' x := by
  obtain ⟨x2, h2, h3⟩ := ((hlim.eventually (gt_mem_nhds h1)).and (eventually_gt_atTop x1)).exists
  obtain ⟨x, hx, h⟩ := falls_somewhere h3 (fun x hx => hd x (hx1.trans_le hx.1)) h1 h2
  exact ⟨x, hx.1, h⟩

/-! ### The kernel `g = gN/(1 - exp(-sqrt(gN/a0)))` -/

/-- `x = g/a0` of the kernel as a function of `s = sqrt(gN/a0)`. -/
def xr (s : ℝ) : ℝ := s ^ 2 / (1 - Real.exp (-s))
/-- its derivative -/
def xr' (s : ℝ) : ℝ := (2 * s * (1 - Real.exp (-s)) - s ^ 2 * Real.exp (-s)) / (1 - Real.exp (-s)) ^ 2

theorem one_sub_exp_lower {s : ℝ} : s ≤ (1 + s) * (1 - Real.exp (-s)) := by
  have h1 : s + 1 ≤ Real.exp s := Real.add_one_le_exp s
  have h2 : Real.exp s * Real.exp (-s) = 1 := by rw [← Real.exp_add]; simp
  have h3 := mul_le_mul_of_nonneg_right h1 (Real.exp_pos (-s)).le
  nlinarith

theorem one_sub_exp_pos {s : ℝ} (hs : 0 < s) : 0 < 1 - Real.exp (-s) := by
  have : Real.exp (-s) < 1 := Real.exp_lt_one_iff.mpr (by linarith)
  linarith

theorem xr_hasDeriv {s : ℝ} (hs : 0 < s) : HasDerivAt xr (xr' s) s := by
  have h2 : HasDerivAt (fun x : ℝ => 1 - Real.exp (-x)) (-(Real.exp (-s) * -1)) s :=
    ((hasDerivAt_neg s).exp).const_sub 1
  have h1 : HasDerivAt (fun x : ℝ => x ^ 2) (2 * s) s := by simpa using hasDerivAt_pow 2 s
  exact (h1.div h2 (one_sub_exp_pos hs).ne').congr_deriv (by unfold xr'; ring)

theorem xr'_pos {s : ℝ} (hs : 0 < s) : 0 < xr' s := by
  have h1 := one_sub_exp_pos hs
  have h2 : s * Real.exp (-s) ≤ 1 - Real.exp (-s) := by linarith [one_sub_exp_lower (s := s)]
  unfold xr'
  apply div_pos _ (by positivity)
  nlinarith [mul_pos hs h1, mul_le_mul_of_nonneg_left h2 hs.le]

theorem xr_strictMono : StrictMonoOn xr (Ioi 0) := by
  apply strictMonoOn_of_deriv_pos (convex_Ioi 0)
  · exact fun s hs => (xr_hasDeriv hs).continuousAt.continuousWithinAt
  · intro s hs
    rw [interior_Ioi] at hs
    rw [(xr_hasDeriv hs).deriv]
    exact xr'_pos hs

theorem xr_surj {x : ℝ} (hx : 0 < x) : ∃ s, 0 < s ∧ xr s = x := by
  have hle : ∀ s, 0 < s → xr s ≤ s * (1 + s) := fun s hs => by
    unfold xr
    rw [div_le_iff₀ (one_sub_exp_pos hs)]
    nlinarith [mul_le_mul_of_nonneg_left (one_sub_exp_lower (s := s)) hs.le]
  have hge : ∀ s, 0 < s → s ^ 2 ≤ xr s := fun s hs => by
    unfold xr
    rw [le_div_iff₀ (one_sub_exp_pos hs)]
    nlinarith [mul_nonneg (sq_nonneg s) (Real.exp_pos (-s)).le]
  have hs1 : 0 < x / (2 * (1 + x)) := by positivity
  have h1 : x / (2 * (1 + x)) ≤ 1 := by rw [div_le_one (by positivity)]; linarith
  have hle1 : xr (x / (2 * (1 + x))) ≤ x := by
    refine (hle _ hs1).trans ?_
    have h2 : x / (2 * (1 + x)) ≤ x / 2 := div_le_div_of_nonneg_left hx.le (by norm_num) (by linarith)
    nlinarith
  have hle2 : x ≤ xr (1 + x) := le_trans (by nlinarith) (hge (1 + x) (by linarith))
  have hc : ContinuousOn xr (Icc (x / (2 * (1 + x))) (1 + x)) := fun s hs =>
    (xr_hasDeriv (lt_of_lt_of_le hs1 hs.1)).continuousAt.continuousWithinAt
  obtain ⟨s, hs, h⟩ := intermediate_value_Icc (by linarith) hc ⟨hle1, hle2⟩
  exact ⟨s, lt_of_lt_of_le hs1 hs.1, h⟩

/-- `sqrt(gN/a0)` as a function of `g/a0` -/
def sr (x : ℝ) : ℝ := Function.invFunOn xr (Ioi 0) x
/-- the kernel's response `mu = gN/g` as a function of `x = g/a0` -/
def muKer (x : ℝ) : ℝ := 1 - Real.exp (-(sr x))

theorem sr_spec {x : ℝ} (hx : 0 < x) : 0 < sr x ∧ xr (sr x) = x := by
  obtain ⟨s, hs, h⟩ := xr_surj hx
  have hm : ∃ a ∈ Ioi (0:ℝ), xr a = x := ⟨s, hs, h⟩
  exact ⟨Function.invFunOn_mem hm, Function.invFunOn_eq hm⟩

theorem sr_xr {s : ℝ} (hs : 0 < s) : sr (xr s) = s :=
  xr_strictMono.injOn.leftInvOn_invFunOn (show s ∈ Ioi (0:ℝ) from hs)

/-- `muKer` is the kernel: with `gN = mu g`, `g = gN/(1 - exp(-sqrt(gN/a0)))` (units `a0 = 1`). -/
theorem muKer_is_kernel {x : ℝ} (hx : 0 < x) :
    0 < x * muKer x ∧ x = (x * muKer x) / (1 - Real.exp (-Real.sqrt (x * muKer x))) := by
  obtain ⟨h0, h1⟩ := sr_spec hx
  have hp := one_sub_exp_pos h0
  have e : x * muKer x = sr x ^ 2 := by
    unfold muKer
    nth_rewrite 1 [← h1]
    unfold xr; field_simp
  rw [e, Real.sqrt_sq h0.le]
  exact ⟨by positivity, h1.symm⟩

/-- MUTATED, must fail: `Real.exp (-Real.sqrt` -> `Real.exp (Real.sqrt` -/
theorem muKer_is_kernel_MUTATE {x : ℝ} (hx : 0 < x) :
    0 < x * muKer x ∧ x = (x * muKer x) / (1 - Real.exp (Real.sqrt (x * muKer x))) := by
  obtain ⟨h0, h1⟩ := sr_spec hx
  have hp := one_sub_exp_pos h0
  have e : x * muKer x = sr x ^ 2 := by
    unfold muKer
    nth_rewrite 1 [← h1]
    unfold xr; field_simp
  rw [e, Real.sqrt_sq h0.le]
  exact ⟨by positivity, h1.symm⟩

theorem sr_hasDeriv {x : ℝ} (hx : 0 < x) : HasDerivAt sr (xr' (sr x))⁻¹ x := by
  obtain ⟨h0, h1⟩ := sr_spec hx
  have hmono : StrictMonoOn sr (Ioi 0) := by
    intro a ha b hb hab
    by_contra hn
    have ha' := sr_spec ha
    have hb' := sr_spec hb
    have := xr_strictMono.monotoneOn hb'.1 ha'.1 (not_lt.mp hn)
    rw [ha'.2, hb'.2] at this
    linarith
  have himg : sr '' Ioi 0 ∈ 𝓝 (sr x) := by
    refine mem_of_superset (Ioi_mem_nhds h0) fun s hs => ⟨xr s, ?_, sr_xr hs⟩
    exact div_pos (pow_pos hs 2) (one_sub_exp_pos hs)
  have hcont : ContinuousAt sr x := hmono.continuousAt_of_image_mem_nhds (Ioi_mem_nhds hx) himg
  exact HasDerivAt.of_local_left_inverse hcont (xr_hasDeriv h0) (xr'_pos h0).ne'
    ((lt_mem_nhds hx).mono fun y hy => (sr_spec hy).2)

theorem muKer_hasDeriv {x : ℝ} (hx : 0 < x) : HasDerivAt muKer (deriv muKer x) x := by
  have := ((sr_hasDeriv hx).neg.exp).const_sub 1
  exact this.differentiableAt.hasDerivAt

theorem ker_pull {s : ℝ} (hs : 0 < s) : pull muKer (xr s) = s ^ 2 / (Real.exp s - 1) := by
  have h2 : Real.exp s * Real.exp (-s) = 1 := by rw [← Real.exp_add]; simp
  have hp := one_sub_exp_pos hs
  have hq : 0 < Real.exp s - 1 := by linarith [Real.add_one_lt_exp hs.ne']
  unfold pull muKer
  rw [sr_xr hs, xr, div_mul_eq_mul_div, div_eq_div_iff hp.ne' hq.ne']
  linear_combination (s ^ 2) * h2

/-- THE USUAL GALAXY KERNEL FALLS: between `g = 4/(1-e^-2) a0` (about 4.63) and `g = 16/(1-e^-4) a0` (about 16.3)
there is an acceleration at which its extra pull is positive and falling. -/
theorem kernel_falls : ∃ x ∈ Ioo (xr 2) (xr 4), 0 < pull muKer x ∧ deriv (pull muKer) x < 0 := by
  have hpos : (0:ℝ) < xr 2 := div_pos (by norm_num) (one_sub_exp_pos (by norm_num))
  have he : 1 < Real.exp 2 := Real.one_lt_exp_iff.mpr (by norm_num)
  have he3 : 3 < Real.exp 2 := by have := Real.add_one_lt_exp (x := 2) (by norm_num); linarith
  have he4 : Real.exp 4 = Real.exp 2 ^ 2 := by rw [← Real.exp_nat_mul]; norm_num
  refine falls_somewhere (xr_strictMono (by norm_num) (by norm_num) (by norm_num))
    (fun x hx => (pull_hasDeriv (muKer_hasDeriv (hpos.trans_le hx.1))).differentiableAt.hasDerivAt) ?_ ?_
  · rw [ker_pull (by norm_num)]; exact div_pos (by norm_num) (by linarith)
  · rw [ker_pull (by norm_num), ker_pull (by norm_num), he4, div_lt_div_iff₀ (by nlinarith) (by linarith)]
    nlinarith


/-- MUTATED, must fail: `deriv (pull muKer) x < 0` -> `0 < deriv (pull muKer) x` -/
theorem kernel_falls_MUTATE : ∃ x ∈ Ioo (xr 2) (xr 4), 0 < pull muKer x ∧ 0 < deriv (pull muKer) x := by
  have hpos : (0:ℝ) < xr 2 := div_pos (by norm_num) (one_sub_exp_pos (by norm_num))
  have he : 1 < Real.exp 2 := Real.one_lt_exp_iff.mpr (by norm_num)
  have he3 : 3 < Real.exp 2 := by have := Real.add_one_lt_exp (x := 2) (by norm_num); linarith
  have he4 : Real.exp 4 = Real.exp 2 ^ 2 := by rw [← Real.exp_nat_mul]; norm_num
  refine falls_somewhere (xr_strictMono (by norm_num) (by norm_num) (by norm_num))
    (fun x hx => (pull_hasDeriv (muKer_hasDeriv (hpos.trans_le hx.1))).differentiableAt.hasDerivAt) ?_ ?_
  · rw [ker_pull (by norm_num)]; exact div_pos (by norm_num) (by linarith)
  · rw [ker_pull (by norm_num), ker_pull (by norm_num), he4, div_lt_div_iff₀ (by nlinarith) (by linarith)]
    nlinarith


/-! ## Part 3a. From the metric to the density -/

/-- Space. -/
abbrev X := Fin (2 + 1) → ℝ

open ELV1.D3 (pdi divV)

/-- Kronecker delta -/
def dl (i j : Fin (2 + 1)) : ℝ := if i = j then 1 else 0
/-- space metric `h_ij = exp(-2 Psi) delta_ij` -/
def hm (Ψ : X → ℝ) (i j : Fin (2 + 1)) (x : X) : ℝ := dl i j * Real.exp (-2 * Ψ x)
/-- its inverse -/
def hiv (Ψ : X → ℝ) (i j : Fin (2 + 1)) (x : X) : ℝ := dl i j * Real.exp (2 * Ψ x)
/-- Christoffel symbols, from the metric by the textbook formula -/
def Chr (Ψ : X → ℝ) (i j k : Fin (2 + 1)) (x : X) : ℝ :=
  1 / 2 * ∑ l, hiv Ψ i l x * (pdi (hm Ψ l j) k x + pdi (hm Ψ l k) j x - pdi (hm Ψ j k) l x)
/-- Ricci tensor, from the Christoffel symbols -/
def Ric (Ψ : X → ℝ) (j m : Fin (2 + 1)) (x : X) : ℝ :=
  ∑ i, (pdi (Chr Ψ i j m) i x - pdi (Chr Ψ i j i) m x
    + ∑ l, (Chr Ψ i i l x * Chr Ψ l j m x - Chr Ψ i m l x * Chr Ψ l j i x))
/-- space curvature `R3` -/
def Rsc (Ψ : X → ℝ) (x : X) : ℝ := ∑ j, ∑ m, hiv Ψ j m x * Ric Ψ j m x
/-- covariant derivative `D_i S_j` of the shift covector -/
def DS (Ψ : X → ℝ) (S : Fin (2 + 1) → X → ℝ) (i j : Fin (2 + 1)) (x : X) : ℝ :=
  pdi (S j) i x - ∑ k, Chr Ψ k i j x * S k x
/-- extrinsic curvature `K_ij = (dh_ij/dt - D_i S_j - D_j S_i)/(2N)`, lapse `N = exp Phi` -/
def Kx (Φ Ψ : ℝ → X → ℝ) (S : ℝ → Fin (2 + 1) → X → ℝ) (t : ℝ) (i j : Fin (2 + 1)) (x : X) : ℝ :=
  (deriv (fun τ => hm (Ψ τ) i j x) t - DS (Ψ t) (S t) i j x - DS (Ψ t) (S t) j i x) / (2 * Real.exp (Φ t x))
/-- acceleration of the clock's rest frame, `a_i = d_i ln N` -/
def acc (Φ : X → ℝ) (i : Fin (2 + 1)) (x : X) : ℝ := pdi (fun y => Real.log (Real.exp (Φ y))) i x
/-- THE ACTION'S DENSITY `N sqrt(h) [(1-beta) K_ij K^ij - (1+lambda) K^2 + R3 - 2 J(a_i a^i)]` -/
def dens (β l : ℝ) (J : ℝ → ℝ) (Φ Ψ : ℝ → X → ℝ) (S : ℝ → Fin (2 + 1) → X → ℝ) (t : ℝ) (x : X) : ℝ :=
  Real.exp (Φ t x) * Real.sqrt (Matrix.det (Matrix.of fun i j => hm (Ψ t) i j x)) *
    ((1 - β) * (∑ i, ∑ j, ∑ m, ∑ n, hiv (Ψ t) i m x * hiv (Ψ t) j n x * Kx Φ Ψ S t i j x * Kx Φ Ψ S t m n x)
      - (1 + l) * (∑ i, ∑ j, hiv (Ψ t) i j x * Kx Φ Ψ S t i j x) ^ 2
      + Rsc (Ψ t) x
      - 2 * J (∑ i, ∑ j, hiv (Ψ t) i j x * acc (Φ t) i x * acc (Φ t) j x))

theorem hiv_inverse (Ψ : X → ℝ) (x : X) (i k : Fin (2 + 1)) : ∑ j, hiv Ψ i j x * hm Ψ j k x = dl i k := by
  have e : Real.exp (2 * Ψ x) * Real.exp (-2 * Ψ x) = 1 := by rw [← Real.exp_add]; simp
  fin_cases i <;> fin_cases k <;> simp [hiv, hm, dl] <;> simpa using e

/-- MUTATED, must fail: `= dl i k` -> `= 2 * dl i k` -/
theorem hiv_inverse_MUTATE (Ψ : X → ℝ) (x : X) (i k : Fin (2 + 1)) : ∑ j, hiv Ψ i j x * hm Ψ j k x = 2 * dl i k := by
  have e : Real.exp (2 * Ψ x) * Real.exp (-2 * Ψ x) = 1 := by rw [← Real.exp_add]; simp
  fin_cases i <;> fin_cases k <;> simp [hiv, hm, dl] <;> simpa using e

theorem sqrt_det (Ψ : X → ℝ) (x : X) :
    Real.sqrt (Matrix.det (Matrix.of fun i j => hm Ψ i j x)) = Real.exp (-3 * Ψ x) := by
  have e : Matrix.det (Matrix.of fun i j => hm Ψ i j x) = Real.exp (-3 * Ψ x) ^ 2 := by
    rw [Matrix.det_fin_three, ← Real.exp_nat_mul]
    have h01 : (0 : Fin (2 + 1)) ≠ 1 := by decide
    have h02 : (0 : Fin (2 + 1)) ≠ 2 := by decide
    have h12 : (1 : Fin (2 + 1)) ≠ 2 := by decide
    simp only [Matrix.of_apply, hm, dl, ite_true, ite_eq_right h01, ite_eq_right h02, ite_eq_right h12, ite_eq_right h01.symm, ite_eq_right h02.symm,
      ite_eq_right h12.symm]
    simp only [zero_mul, mul_zero, sub_zero, add_zero, one_mul]
    rw [← Real.exp_add, ← Real.exp_add]; push_cast; ring_nf
  rw [e, Real.sqrt_sq (Real.exp_pos _).le]

/-- MUTATED, must fail: `(-3 * Ψ x)` -> `(-2 * Ψ x)` -/
theorem sqrt_det_MUTATE (Ψ : X → ℝ) (x : X) :
    Real.sqrt (Matrix.det (Matrix.of fun i j => hm Ψ i j x)) = Real.exp (-2 * Ψ x) := by
  have e : Matrix.det (Matrix.of fun i j => hm Ψ i j x) = Real.exp (-3 * Ψ x) ^ 2 := by
    rw [Matrix.det_fin_three, ← Real.exp_nat_mul]
    have h01 : (0 : Fin (2 + 1)) ≠ 1 := by decide
    have h02 : (0 : Fin (2 + 1)) ≠ 2 := by decide
    have h12 : (1 : Fin (2 + 1)) ≠ 2 := by decide
    simp only [Matrix.of_apply, hm, dl, ite_true, ite_eq_right h01, ite_eq_right h02, ite_eq_right h12, ite_eq_right h01.symm, ite_eq_right h02.symm,
      ite_eq_right h12.symm]
    simp only [zero_mul, mul_zero, sub_zero, add_zero, one_mul]
    rw [← Real.exp_add, ← Real.exp_add]; push_cast; ring_nf
  rw [e, Real.sqrt_sq (Real.exp_pos _).le]

theorem pdi_comp {g : ℝ → ℝ} {g' : ℝ} {Ψ : X → ℝ} {x : X} (hg : HasDerivAt g g' (Ψ x))
    (hΨ : DifferentiableAt ℝ Ψ x) (i : Fin (2 + 1)) : pdi (fun y => g (Ψ y)) i x = g' * pdi Ψ i x := by
  unfold ELV1.D3.pdi
  have h : HasFDerivAt (fun y => g (Ψ y)) (g' • fderiv ℝ Ψ x) x := hg.comp_hasFDerivAt x hΨ.hasFDerivAt
  rw [h.fderiv]; simp

theorem pdi_hm {Ψ : X → ℝ} {x : X} (h : DifferentiableAt ℝ Ψ x) (i j k : Fin (2 + 1)) :
    pdi (hm Ψ i j) k x = dl i j * (-2 * Real.exp (-2 * Ψ x)) * pdi Ψ k x := by
  have hg : HasDerivAt (fun s => dl i j * Real.exp (-2 * s)) (dl i j * (-2 * Real.exp (-2 * Ψ x))) (Ψ x) := by
    have := (((hasDerivAt_id' (Ψ x)).const_mul (-2)).exp).const_mul (dl i j)
    exact this.congr_deriv (by ring)
  exact pdi_comp hg h k

theorem Chr_closed {Ψ : X → ℝ} {x : X} (h : DifferentiableAt ℝ Ψ x) (i j k : Fin (2 + 1)) :
    Chr Ψ i j k x = -(dl i j * pdi Ψ k x + dl i k * pdi Ψ j x - dl j k * pdi Ψ i x) := by
  have e : Real.exp (2 * Ψ x) * Real.exp (-2 * Ψ x) = 1 := by rw [← Real.exp_add]; simp
  have e1 : ∀ l, hiv Ψ i l x * (pdi (hm Ψ l j) k x + pdi (hm Ψ l k) j x - pdi (hm Ψ j k) l x)
      = -2 * (dl i l * (dl l j * pdi Ψ k x + dl l k * pdi Ψ j x - dl j k * pdi Ψ l x)) := by
    intro l
    simp only [pdi_hm h, hiv]
    linear_combination (-2 * dl i l * (dl l j * pdi Ψ k x + dl l k * pdi Ψ j x - dl j k * pdi Ψ l x)) * e
  unfold Chr
  simp only [e1, ← Finset.mul_sum]
  have e2 : ∑ l, dl i l * (dl l j * pdi Ψ k x + dl l k * pdi Ψ j x - dl j k * pdi Ψ l x)
      = dl i j * pdi Ψ k x + dl i k * pdi Ψ j x - dl j k * pdi Ψ i x := by
    simp [dl]
  rw [e2]; ring

/-- MUTATED, must fail: `- dl j k * pdi Ψ i x)` -> `+ dl j k * pdi Ψ i x)` -/
theorem Chr_closed_MUTATE {Ψ : X → ℝ} {x : X} (h : DifferentiableAt ℝ Ψ x) (i j k : Fin (2 + 1)) :
    Chr Ψ i j k x = -(dl i j * pdi Ψ k x + dl i k * pdi Ψ j x + dl j k * pdi Ψ i x) := by
  have e : Real.exp (2 * Ψ x) * Real.exp (-2 * Ψ x) = 1 := by rw [← Real.exp_add]; simp
  have e1 : ∀ l, hiv Ψ i l x * (pdi (hm Ψ l j) k x + pdi (hm Ψ l k) j x - pdi (hm Ψ j k) l x)
      = -2 * (dl i l * (dl l j * pdi Ψ k x + dl l k * pdi Ψ j x - dl j k * pdi Ψ l x)) := by
    intro l
    simp only [pdi_hm h, hiv]
    linear_combination (-2 * dl i l * (dl l j * pdi Ψ k x + dl l k * pdi Ψ j x - dl j k * pdi Ψ l x)) * e
  unfold Chr
  simp only [e1, ← Finset.mul_sum]
  have e2 : ∑ l, dl i l * (dl l j * pdi Ψ k x + dl l k * pdi Ψ j x - dl j k * pdi Ψ l x)
      = dl i j * pdi Ψ k x + dl i k * pdi Ψ j x - dl j k * pdi Ψ i x := by
    simp [dl]
  rw [e2]; ring

theorem pdi_lin3 {a b c : X → ℝ} {x : X} (ha : DifferentiableAt ℝ a x) (hb : DifferentiableAt ℝ b x)
    (hc : DifferentiableAt ℝ c x) (A B C : ℝ) (m : Fin (2 + 1)) :
    pdi (fun y => -(A * a y + B * b y - C * c y)) m x = -(A * pdi a m x + B * pdi b m x - C * pdi c m x) := by
  unfold ELV1.D3.pdi
  have h := (((ha.hasFDerivAt.const_mul A).add (hb.hasFDerivAt.const_mul B)).sub (hc.hasFDerivAt.const_mul C)).neg
  have h' : HasFDerivAt (fun y => -(A * a y + B * b y - C * c y)) _ x := h
  rw [h'.fderiv]; simp

theorem pdi_differentiable {Ψ : X → ℝ} (h : ContDiff ℝ 2 Ψ) (i : Fin (2 + 1)) : Differentiable ℝ (pdi Ψ i) := by
  have : ContDiff ℝ 1 (fderiv ℝ Ψ) := h.fderiv_right (by norm_num)
  exact (this.clm_apply contDiff_const).differentiable one_ne_zero

theorem pdi_Chr {Ψ : X → ℝ} (h : ContDiff ℝ 2 Ψ) (x : X) (i j k m : Fin (2 + 1)) :
    pdi (Chr Ψ i j k) m x = -(dl i j * pdi (pdi Ψ k) m x + dl i k * pdi (pdi Ψ j) m x
      - dl j k * pdi (pdi Ψ i) m x) := by
  have e : Chr Ψ i j k = fun y => -(dl i j * pdi Ψ k y + dl i k * pdi Ψ j y - dl j k * pdi Ψ i y) := by
    funext y; exact Chr_closed (h.differentiable (by norm_num) y) i j k
  rw [e]
  exact pdi_lin3 (pdi_differentiable h k x) (pdi_differentiable h j x) (pdi_differentiable h i x) _ _ _ m

/-- THE SPACE CURVATURE, computed from the metric: `R3 = exp(2 Psi)(4 lap Psi - 2 |grad Psi|^2)`. -/
theorem curvature {Ψ : X → ℝ} (h : ContDiff ℝ 2 Ψ) (x : X) :
    Rsc Ψ x = Real.exp (2 * Ψ x) * (4 * ∑ i, pdi (pdi Ψ i) i x - 2 * ∑ i, pdi Ψ i x ^ 2) := by
  have hd := h.differentiable (by norm_num) x
  unfold Rsc Ric
  simp only [pdi_Chr h, Chr_closed hd, hiv]
  simp [Fin.sum_univ_succ, dl]
  ring

/-- MUTATED, must fail: `- 2 * ∑ i` -> `+ 2 * ∑ i` -/
theorem curvature_MUTATE {Ψ : X → ℝ} (h : ContDiff ℝ 2 Ψ) (x : X) :
    Rsc Ψ x = Real.exp (2 * Ψ x) * (4 * ∑ i, pdi (pdi Ψ i) i x + 2 * ∑ i, pdi Ψ i x ^ 2) := by
  have hd := h.differentiable (by norm_num) x
  unfold Rsc Ric
  simp only [pdi_Chr h, Chr_closed hd, hiv]
  simp [Fin.sum_univ_succ, dl]
  ring

/-- the flux whose divergence is dropped from the curvature term -/
def bflux (Φ Ψ : X → ℝ) (i : Fin (2 + 1)) (x : X) : ℝ := 4 * Real.exp (Φ x - Ψ x) * pdi Ψ i x

/-- `N sqrt(h) R3` is a divergence plus `exp(Phi - Psi)(2 |grad Psi|^2 - 4 grad Phi . grad Psi)`. Exact, not an
expansion. -/
theorem curvature_term {Φ Ψ : X → ℝ} (hΦ : Differentiable ℝ Φ) (hΨ : ContDiff ℝ 2 Ψ) (x : X) :
    Real.exp (Φ x) * Real.exp (-3 * Ψ x) * Rsc Ψ x = divV (bflux Φ Ψ) x
      + Real.exp (Φ x - Ψ x) * (2 * ∑ i, pdi Ψ i x ^ 2 - 4 * ∑ i, pdi Φ i x * pdi Ψ i x) := by
  have hd := hΨ.differentiable (by norm_num)
  have e1 : ∀ i, fderiv ℝ (bflux Φ Ψ i) x (Pi.single i 1)
      = 4 * Real.exp (Φ x - Ψ x) * pdi (pdi Ψ i) i x
        + 4 * Real.exp (Φ x - Ψ x) * (pdi Φ i x - pdi Ψ i x) * pdi Ψ i x := by
    intro i
    have h1 := (((hΦ x).hasFDerivAt.sub (hd x).hasFDerivAt).exp.const_mul 4).mul
      (pdi_differentiable hΨ i x).hasFDerivAt
    have h2 : HasFDerivAt (bflux Φ Ψ i) _ x := h1
    rw [h2.fderiv]
    simp [ELV1.D3.pdi]
    ring
  have e2 : Real.exp (Φ x) * Real.exp (-3 * Ψ x) * Real.exp (2 * Ψ x) = Real.exp (Φ x - Ψ x) := by
    rw [← Real.exp_add, ← Real.exp_add]; ring_nf
  rw [curvature hΨ, ← mul_assoc, e2]
  unfold ELV1.D3.divV
  simp only [e1]
  simp only [Fin.sum_univ_succ, Finset.univ_eq_empty, Finset.sum_empty]
  ring

/-- MUTATED, must fail: `- 4 * ∑ i` -> `+ 4 * ∑ i` -/
theorem curvature_term_MUTATE {Φ Ψ : X → ℝ} (hΦ : Differentiable ℝ Φ) (hΨ : ContDiff ℝ 2 Ψ) (x : X) :
    Real.exp (Φ x) * Real.exp (-3 * Ψ x) * Rsc Ψ x = divV (bflux Φ Ψ) x
      + Real.exp (Φ x - Ψ x) * (2 * ∑ i, pdi Ψ i x ^ 2 + 4 * ∑ i, pdi Φ i x * pdi Ψ i x) := by
  have hd := hΨ.differentiable (by norm_num)
  have e1 : ∀ i, fderiv ℝ (bflux Φ Ψ i) x (Pi.single i 1)
      = 4 * Real.exp (Φ x - Ψ x) * pdi (pdi Ψ i) i x
        + 4 * Real.exp (Φ x - Ψ x) * (pdi Φ i x - pdi Ψ i x) * pdi Ψ i x := by
    intro i
    have h1 := (((hΦ x).hasFDerivAt.sub (hd x).hasFDerivAt).exp.const_mul 4).mul
      (pdi_differentiable hΨ i x).hasFDerivAt
    have h2 : HasFDerivAt (bflux Φ Ψ i) _ x := h1
    rw [h2.fderiv]
    simp [ELV1.D3.pdi]
    ring
  have e2 : Real.exp (Φ x) * Real.exp (-3 * Ψ x) * Real.exp (2 * Ψ x) = Real.exp (Φ x - Ψ x) := by
    rw [← Real.exp_add, ← Real.exp_add]; ring_nf
  rw [curvature hΨ, ← mul_assoc, e2]
  unfold ELV1.D3.divV
  simp only [e1]
  simp only [Fin.sum_univ_succ, Finset.univ_eq_empty, Finset.sum_empty]
  ring

/-- the bracket `Q_ij` of the extrinsic curvature, `K_ij = - exp(-Phi) Q_ij` -/
def Qx (ψ ψd : ℝ) (dψ s : Fin (2 + 1) → ℝ) (ds : Fin (2 + 1) → Fin (2 + 1) → ℝ) (i j : Fin (2 + 1)) : ℝ :=
  dl i j * (ψd * Real.exp (-2 * ψ)) + (ds i j + ds j i) / 2 + s i * dψ j + s j * dψ i - dl i j * ∑ k, s k * dψ k

/-- The density without its divergence, as a function of the values and first derivatives of the fields at a point
(`ds i j = d_i S_j`). -/
def red (β l : ℝ) (J : ℝ → ℝ) (φ ψ ψd : ℝ) (dφ dψ s : Fin (2 + 1) → ℝ) (ds : Fin (2 + 1) → Fin (2 + 1) → ℝ) : ℝ :=
  Real.exp (ψ - φ) * ((1 - β) * (∑ i, ∑ j, Qx ψ ψd dψ s ds i j ^ 2) - (1 + l) * (∑ i, Qx ψ ψd dψ s ds i i) ^ 2)
    + Real.exp (φ - ψ) * (2 * ∑ i, dψ i ^ 2 - 4 * ∑ i, dφ i * dψ i)
    - 2 * (Real.exp (φ - 3 * ψ) * J (Real.exp (2 * ψ) * ∑ i, dφ i ^ 2))

theorem Kx_closed {Φ Ψ : ℝ → X → ℝ} {S : ℝ → Fin (2 + 1) → X → ℝ} {t ψd : ℝ} {x : X}
    (hΨ : DifferentiableAt ℝ (Ψ t) x) (ht : HasDerivAt (fun τ => Ψ τ x) ψd t) (i j : Fin (2 + 1)) :
    Kx Φ Ψ S t i j x = -(Real.exp (-(Φ t x)) *
      Qx (Ψ t x) ψd (fun i => pdi (Ψ t) i x) (fun i => S t i x) (fun i j => pdi (S t j) i x) i j) := by
  have h1 : deriv (fun τ => hm (Ψ τ) i j x) t = dl i j * (-2 * ψd * Real.exp (-2 * Ψ t x)) := by
    have := ((ht.const_mul (-2)).exp).const_mul (dl i j)
    exact (this.congr_deriv (by ring)).deriv
  have h2 : ∀ a b, ∑ k, Chr (Ψ t) k a b x * S t k x
      = -(S t a x * pdi (Ψ t) b x + S t b x * pdi (Ψ t) a x - dl a b * ∑ k, S t k x * pdi (Ψ t) k x) := by
    intro a b
    simp only [Chr_closed hΨ]
    fin_cases a <;> fin_cases b <;> simp [Fin.sum_univ_succ, dl] <;> ring
  have h3 : dl j i = dl i j := by unfold dl; simp only [eq_comm]
  unfold Kx DS Qx
  rw [h1, h2, h2, h3, Real.exp_neg]
  field_simp
  ring

/-- THE DENSITY FROM THE METRIC. For lapse `exp Phi`, space metric `exp(-2 Psi) delta` and any shift, the action's
density equals a divergence plus `red`. Exact. -/
theorem density_from_metric (β l : ℝ) (J : ℝ → ℝ) {Φ Ψ : ℝ → X → ℝ} {S : ℝ → Fin (2 + 1) → X → ℝ} {t ψd : ℝ} {x : X}
    (hΦ : Differentiable ℝ (Φ t)) (hΨ : ContDiff ℝ 2 (Ψ t)) (ht : HasDerivAt (fun τ => Ψ τ x) ψd t) :
    dens β l J Φ Ψ S t x = divV (bflux (Φ t) (Ψ t)) x
      + red β l J (Φ t x) (Ψ t x) ψd (fun i => pdi (Φ t) i x) (fun i => pdi (Ψ t) i x) (fun i => S t i x)
          (fun i j => pdi (S t j) i x) := by
  have hd := hΨ.differentiable (by norm_num) x
  have ha : ∀ i, acc (Φ t) i x = pdi (Φ t) i x := fun i => by simp only [acc, Real.log_exp]
  have hc := curvature_term hΦ hΨ x
  have e1 : Real.exp (Φ t x) * Real.exp (-3 * Ψ t x) * (Real.exp (2 * Ψ t x) ^ 2 * Real.exp (-(Φ t x)) ^ 2)
      = Real.exp (Ψ t x - Φ t x) := by
    rw [← Real.exp_nat_mul, ← Real.exp_nat_mul, ← Real.exp_add, ← Real.exp_add, ← Real.exp_add]
    push_cast; ring_nf
  have e2 : Real.exp (Φ t x) * Real.exp (-3 * Ψ t x) = Real.exp (Φ t x - 3 * Ψ t x) := by
    rw [← Real.exp_add]; ring_nf
  have hY : ∑ i, ∑ j, hiv (Ψ t) i j x * acc (Φ t) i x * acc (Φ t) j x
      = Real.exp (2 * Ψ t x) * ∑ i, pdi (Φ t) i x ^ 2 := by
    simp only [ha, hiv]; simp [Fin.sum_univ_succ, dl]; ring
  unfold dens red
  rw [sqrt_det, hY]
  simp only [Kx_closed hd ht]
  set Q := Qx (Ψ t x) ψd (fun i => pdi (Ψ t) i x) (fun i => S t i x) (fun i j => pdi (S t j) i x)
  have hK : ∑ i, ∑ j, ∑ m, ∑ n, hiv (Ψ t) i m x * hiv (Ψ t) j n x * -(Real.exp (-(Φ t x)) * Q i j)
        * -(Real.exp (-(Φ t x)) * Q m n)
      = Real.exp (2 * Ψ t x) ^ 2 * Real.exp (-(Φ t x)) ^ 2 * ∑ i, ∑ j, Q i j ^ 2 := by
    simp only [hiv]; simp [Fin.sum_univ_succ, dl]; ring
  have hT : (∑ i, ∑ j, hiv (Ψ t) i j x * -(Real.exp (-(Φ t x)) * Q i j)) ^ 2
      = Real.exp (2 * Ψ t x) ^ 2 * Real.exp (-(Φ t x)) ^ 2 * (∑ i, Q i i) ^ 2 := by
    simp only [hiv]; simp [Fin.sum_univ_succ, dl]; ring
  rw [hK, hT, ← e1, ← e2]
  linear_combination hc

/-- MUTATED, must fail: `= divV (bflux` -> `= -divV (bflux` -/
theorem density_from_metric_MUTATE (β l : ℝ) (J : ℝ → ℝ) {Φ Ψ : ℝ → X → ℝ} {S : ℝ → Fin (2 + 1) → X → ℝ} {t ψd : ℝ} {x : X}
    (hΦ : Differentiable ℝ (Φ t)) (hΨ : ContDiff ℝ 2 (Ψ t)) (ht : HasDerivAt (fun τ => Ψ τ x) ψd t) :
    dens β l J Φ Ψ S t x = -divV (bflux (Φ t) (Ψ t)) x
      + red β l J (Φ t x) (Ψ t x) ψd (fun i => pdi (Φ t) i x) (fun i => pdi (Ψ t) i x) (fun i => S t i x)
          (fun i j => pdi (S t j) i x) := by
  have hd := hΨ.differentiable (by norm_num) x
  have ha : ∀ i, acc (Φ t) i x = pdi (Φ t) i x := fun i => by simp only [acc, Real.log_exp]
  have hc := curvature_term hΦ hΨ x
  have e1 : Real.exp (Φ t x) * Real.exp (-3 * Ψ t x) * (Real.exp (2 * Ψ t x) ^ 2 * Real.exp (-(Φ t x)) ^ 2)
      = Real.exp (Ψ t x - Φ t x) := by
    rw [← Real.exp_nat_mul, ← Real.exp_nat_mul, ← Real.exp_add, ← Real.exp_add, ← Real.exp_add]
    push_cast; ring_nf
  have e2 : Real.exp (Φ t x) * Real.exp (-3 * Ψ t x) = Real.exp (Φ t x - 3 * Ψ t x) := by
    rw [← Real.exp_add]; ring_nf
  have hY : ∑ i, ∑ j, hiv (Ψ t) i j x * acc (Φ t) i x * acc (Φ t) j x
      = Real.exp (2 * Ψ t x) * ∑ i, pdi (Φ t) i x ^ 2 := by
    simp only [ha, hiv]; simp [Fin.sum_univ_succ, dl]; ring
  unfold dens red
  rw [sqrt_det, hY]
  simp only [Kx_closed hd ht]
  set Q := Qx (Ψ t x) ψd (fun i => pdi (Ψ t) i x) (fun i => S t i x) (fun i j => pdi (S t j) i x)
  have hK : ∑ i, ∑ j, ∑ m, ∑ n, hiv (Ψ t) i m x * hiv (Ψ t) j n x * -(Real.exp (-(Φ t x)) * Q i j)
        * -(Real.exp (-(Φ t x)) * Q m n)
      = Real.exp (2 * Ψ t x) ^ 2 * Real.exp (-(Φ t x)) ^ 2 * ∑ i, ∑ j, Q i j ^ 2 := by
    simp only [hiv]; simp [Fin.sum_univ_succ, dl]; ring
  have hT : (∑ i, ∑ j, hiv (Ψ t) i j x * -(Real.exp (-(Φ t x)) * Q i j)) ^ 2
      = Real.exp (2 * Ψ t x) ^ 2 * Real.exp (-(Φ t x)) ^ 2 * (∑ i, Q i i) ^ 2 := by
    simp only [hiv]; simp [Fin.sum_univ_succ, dl]; ring
  rw [hK, hT, ← e1, ← e2]
  linear_combination hc

/-- THE DIVERGENCE DROPS OUT. Two flux fields that agree outside a compact set have the same integrated divergence, so
the divergence in `density_from_metric` never enters a field equation (or a localised wave's Lagrangian). -/
theorem divergence_drops {V V0 : Fin (2 + 1) → X → ℝ} (hV : ∀ i, ContDiff ℝ 1 (V i)) (hV0 : ∀ i, ContDiff ℝ 1 (V0 i))
    {K : Set X} (hK : IsCompact K) (hoff : ∀ i, ∀ x ∉ K, V i x = V0 i x) :
    ∫ x, (divV V x - divV V0 x) = 0 := by
  have hW : ∀ i, ContDiff ℝ 1 (fun x => V i x - V0 i x) := fun i => (hV i).sub (hV0 i)
  have hs : ∀ i, HasCompactSupport (fun x => V i x - V0 i x) := fun i =>
    HasCompactSupport.intro hK fun x hx => by simp [hoff i x hx]
  have e : ∀ x, divV V x - divV V0 x = ∑ i, fderiv ℝ (fun y => V i y - V0 i y) x (Pi.single i 1) := by
    intro x
    unfold ELV1.D3.divV
    rw [← Finset.sum_sub_distrib]
    refine Finset.sum_congr rfl fun i _ => ?_
    rw [fderiv_fun_sub ((hV i).differentiable one_ne_zero x) ((hV0 i).differentiable one_ne_zero x)]
    simp
  simp only [e]
  have hi : ∀ i, MeasureTheory.Integrable (fun x => fderiv ℝ (fun y => V i y - V0 i y) x (Pi.single i 1)) := fun i =>
    ((hW i).continuous_fderiv_apply one_ne_zero |>.comp (continuous_id.prodMk continuous_const)).integrable_of_hasCompactSupport
      ((hs i).fderiv_apply ℝ _)
  rw [MeasureTheory.integral_finsetSum _ fun i _ => hi i]
  refine Finset.sum_eq_zero fun i _ => ?_
  have h := integral_mul_fderiv_eq_neg_fderiv_mul_of_integrable (μ := MeasureTheory.volume)
    (f := fun _ : X => (1:ℝ)) (g := fun y => V i y - V0 i y) (v := Pi.single i 1)
    (by simp) (by simpa using hi i)
    (by simpa using (hW i).continuous.integrable_of_hasCompactSupport (hs i))
    (fun x _ => differentiableAt_const _) (fun x _ => (hW i).differentiable one_ne_zero x)
  simpa using h

/-- MUTATED, must fail: `= 0 := by` -> `= 1 := by` -/
theorem divergence_drops_MUTATE {V V0 : Fin (2 + 1) → X → ℝ} (hV : ∀ i, ContDiff ℝ 1 (V i)) (hV0 : ∀ i, ContDiff ℝ 1 (V0 i))
    {K : Set X} (hK : IsCompact K) (hoff : ∀ i, ∀ x ∉ K, V i x = V0 i x) :
    ∫ x, (divV V x - divV V0 x) = 1 := by
  have hW : ∀ i, ContDiff ℝ 1 (fun x => V i x - V0 i x) := fun i => (hV i).sub (hV0 i)
  have hs : ∀ i, HasCompactSupport (fun x => V i x - V0 i x) := fun i =>
    HasCompactSupport.intro hK fun x hx => by simp [hoff i x hx]
  have e : ∀ x, divV V x - divV V0 x = ∑ i, fderiv ℝ (fun y => V i y - V0 i y) x (Pi.single i 1) := by
    intro x
    unfold ELV1.D3.divV
    rw [← Finset.sum_sub_distrib]
    refine Finset.sum_congr rfl fun i _ => ?_
    rw [fderiv_fun_sub ((hV i).differentiable one_ne_zero x) ((hV0 i).differentiable one_ne_zero x)]
    simp
  simp only [e]
  have hi : ∀ i, MeasureTheory.Integrable (fun x => fderiv ℝ (fun y => V i y - V0 i y) x (Pi.single i 1)) := fun i =>
    ((hW i).continuous_fderiv_apply one_ne_zero |>.comp (continuous_id.prodMk continuous_const)).integrable_of_hasCompactSupport
      ((hs i).fderiv_apply ℝ _)
  rw [MeasureTheory.integral_finsetSum _ fun i _ => hi i]
  refine Finset.sum_eq_zero fun i _ => ?_
  have h := integral_mul_fderiv_eq_neg_fderiv_mul_of_integrable (μ := MeasureTheory.volume)
    (f := fun _ : X => (1:ℝ)) (g := fun y => V i y - V0 i y) (v := Pi.single i 1)
    (by simp) (by simpa using hi i)
    (by simpa using (hW i).continuous.integrable_of_hasCompactSupport (hs i))
    (fun x _ => differentiableAt_const _) (fun x _ => (hW i).differentiable one_ne_zero x)
  simpa using h

/-! ## Part 1. The static action and `mu = 1 + J'` -/

open MeasureTheory
open ELV1.D3 (gsq IsTestU actionU first_variationK ibpU fundamental_lemmaU continuous_pdi pdi_var
  integrable_of_zero_off testU_zero_off flux)

/-- The static action of two potentials on a region `U`: lapse potential `φ`, space potential `ψ`, matter `ρ`
(overall factor `1/(16 pi G)` dropped). -/
def Sst (J : ℝ → ℝ) (G : ℝ) (ρ : X → ℝ) (U : Set X) (φ ψ : X → ℝ) : ℝ :=
  ∫ x in U, (2 * gsq ψ x - 4 * ∑ i, pdi φ i x * pdi ψ i x - 2 * J (gsq φ x) - 16 * Real.pi * G * ρ x * φ x)

/-- Both potentials are stationary: the derivative of the action along every `C^1` variation with compact support
inside `U` is zero, for each potential. -/
def StationaryBoth (J : ℝ → ℝ) (G : ℝ) (ρ : X → ℝ) (U : Set X) (φ ψ : X → ℝ) : Prop :=
  ∀ η, IsTestU U η → HasDerivAt (fun t => Sst J G ρ U (fun x => φ x + t * η x) ψ) 0 0 ∧
    HasDerivAt (fun t => Sst J G ρ U φ (fun x => ψ x + t * η x)) 0 0

theorem ionU' {U : Set X} (hUb : Bornology.IsBounded U) {f : X → ℝ} (hf : ContinuousOn f (closure U)) :
    IntegrableOn f U := (hf.integrableOn_compact hUb.isCompact_closure).mono_set subset_closure

theorem cont_gsq {f : X → ℝ} (hf : ContDiff ℝ 1 f) : Continuous (gsq f) := by
  unfold ELV1.D3.gsq; exact continuous_finsetSum _ fun i _ => (continuous_pdi hf i).pow 2

theorem int_eta_div {U : Set X} (hU : IsOpen U) {η : X → ℝ} (hη : IsTestU U η) {W : Fin (2 + 1) → X → ℝ}
    (hW : ∀ i, ContDiffOn ℝ 1 (W i) U) : IntegrableOn (fun x => η x * divV W x) U := by
  have hD : ContinuousOn (divV W) (tsupport η) := by
    unfold ELV1.D3.divV
    exact continuousOn_finsetSum _ fun i _ =>
      (((hW i).continuousOn_fderiv_of_isOpen hU le_rfl).clm_apply continuousOn_const).mono hη.2.2
  exact (integrable_of_zero_off hη.2.1 (hη.1.continuous.continuousOn.mul hD)
    (fun x hx => by simp [testU_zero_off hx])).integrableOn

/-- The flux of the lapse equation. -/
def Wphi (J1 : ℝ → ℝ) (φ ψ : X → ℝ) (i : Fin (2 + 1)) (x : X) : ℝ := -4 * (J1 (gsq φ x) * pdi φ i x) + -4 * pdi ψ i x

/-- first variation in the lapse potential, by differentiation under the integral -/
theorem var_phi {J J1 : ℝ → ℝ} {G : ℝ} {ρ φ ψ η : X → ℝ} {U : Set X} (hU : IsOpen U)
    (hUb : Bornology.IsBounded U) (hJ : ∀ s, HasDerivAt J (J1 s) s) (hJ1 : Continuous J1)
    (hρ : ContinuousOn ρ (closure U)) (hφ : ContDiff ℝ 1 φ) (hψ : ContDiff ℝ 1 ψ)
    (hW : ∀ i, ContDiffOn ℝ 1 (Wphi J1 φ ψ i) U) (hη : IsTestU U η) :
    HasDerivAt (fun t => Sst J G ρ U (fun x => φ x + t * η x) ψ)
      (∫ x in U, η x * (-(divV (Wphi J1 φ ψ) x) - 16 * Real.pi * G * ρ x)) 0 := by
  have hφd := hφ.differentiable one_ne_zero
  have hηd := hη.1.differentiable one_ne_zero
  have hgφ := continuous_pdi hφ
  have hgψ := continuous_pdi hψ
  have hgη := continuous_pdi hη.1
  have hηc := hη.1.continuous
  have hJc : Continuous J := continuous_iff_continuousAt.2 fun s => (hJ s).continuousAt
  have h1 := first_variationK (L := fun s => -2 * J s) (L' := fun s => -2 * J1 s)
    (ρ := fun x => -(16 * Real.pi * G) * ρ x) hU.measurableSet hUb.isCompact_closure subset_closure
    (fun s => (hJ s).const_mul (-2)) (hJ1.const_mul (-2)) (hρ.const_mul _) hφ hη.1
  have i0 : IntegrableOn (fun x => 2 * gsq ψ x - 4 * ∑ i, pdi φ i x * pdi ψ i x) U :=
    ionU' hUb (((cont_gsq hψ).const_mul 2).sub ((continuous_finsetSum _ fun i _ =>
      (hgφ i).mul (hgψ i)).const_mul 4)).continuousOn
  have i1 : IntegrableOn (fun x => ∑ i, (-4 * pdi ψ i x) * pdi η i x) U :=
    ionU' hUb (continuous_finsetSum _ fun i _ => ((hgψ i).const_mul (-4)).mul (hgη i)).continuousOn
  have i2 : ∀ t : ℝ, IntegrableOn (fun x => -2 * J (gsq (fun x => φ x + t * η x) x)
      + -(16 * Real.pi * G) * ρ x * (φ x + t * η x)) U := fun t => by
    have hc : ContDiff ℝ 1 (fun x => φ x + t * η x) := hφ.add (contDiff_const.mul hη.1)
    exact ionU' hUb (((hJc.comp (cont_gsq hc)).const_mul (-2)).continuousOn.add
      ((hρ.const_mul _).mul hc.continuous.continuousOn))
  have hfun : (fun t => Sst J G ρ U (fun x => φ x + t * η x) ψ) = fun t =>
      actionU (fun s => -2 * J s) (fun x => -(16 * Real.pi * G) * ρ x) U (fun x => φ x + t * η x)
        + ((∫ x in U, (2 * gsq ψ x - 4 * ∑ i, pdi φ i x * pdi ψ i x))
          + t * ∫ x in U, ∑ i, (-4 * pdi ψ i x) * pdi η i x) := by
    funext t
    rw [← integral_const_mul, ← integral_add i0 (i1.const_mul t)]
    unfold ELV1.D3.actionU Sst
    refine Eq.trans ?_ (integral_add (i2 t) (i0.add (i1.const_mul t)))
    congr 1; funext x
    simp only [pdi_var hφd hηd, Fin.sum_univ_succ, Finset.univ_eq_empty, Finset.sum_empty]
    ring
  rw [hfun]
  have h2 : HasDerivAt (fun t : ℝ => (∫ x in U, (2 * gsq ψ x - 4 * ∑ i, pdi φ i x * pdi ψ i x))
      + t * ∫ x in U, ∑ i, (-4 * pdi ψ i x) * pdi η i x) (∫ x in U, ∑ i, (-4 * pdi ψ i x) * pdi η i x) 0 := by
    simpa using ((hasDerivAt_id (0:ℝ)).mul_const (∫ x in U, ∑ i, (-4 * pdi ψ i x) * pdi η i x)).const_add
      (∫ x in U, (2 * gsq ψ x - 4 * ∑ i, pdi φ i x * pdi ψ i x))
  refine (h1.add h2).congr_deriv ?_
  have i3 : IntegrableOn (fun x => (∑ i, flux (fun s => -2 * J1 s) φ i x * pdi η i x)
      + -(16 * Real.pi * G) * ρ x * η x) U := by
    refine ionU' hUb (Continuous.continuousOn ?_ |>.add ((hρ.const_mul _).mul hηc.continuousOn))
    unfold ELV1.D3.flux
    exact continuous_finsetSum _ fun i _ =>
      ((((hJ1.comp (cont_gsq hφ)).const_mul (-2)).const_mul 2).mul (hgφ i)).mul (hgη i)
  have hibp := ibpU (subset_refl U) hU hη hW
  have iR : IntegrableOn (fun x => 16 * Real.pi * G * ρ x * η x) U :=
    ionU' hUb ((hρ.const_mul _).mul hηc.continuousOn)
  have iW : IntegrableOn (fun x => ∑ i, Wphi J1 φ ψ i x * pdi η i x) U := by
    refine (i3.add (i1.add iR)).congr_fun (fun x _ => ?_) hU.measurableSet
    simp only [Pi.add_apply, ELV1.D3.flux, Wphi, Fin.sum_univ_succ, Finset.univ_eq_empty, Finset.sum_empty]; ring
  calc _ = ∫ x in U, ((∑ i, Wphi J1 φ ψ i x * pdi η i x) - 16 * Real.pi * G * ρ x * η x) := by
        rw [← integral_add i3 i1]
        congr 1; funext x
        simp only [ELV1.D3.flux, Wphi, Fin.sum_univ_succ, Finset.univ_eq_empty, Finset.sum_empty]; ring
    _ = -(∫ x in U, η x * divV (Wphi J1 φ ψ) x) - ∫ x in U, 16 * Real.pi * G * ρ x * η x := by
        rw [integral_sub iW iR, hibp]
    _ = _ := by
        rw [← integral_neg]
        refine Eq.trans (integral_sub (int_eta_div hU hη hW).neg iR).symm ?_
        congr 1; funext x; simp only [Pi.neg_apply]; ring

/-- The flux of the space-potential equation. -/
def Wpsi (φ ψ : X → ℝ) (i : Fin (2 + 1)) (x : X) : ℝ := 4 * pdi ψ i x - 4 * pdi φ i x

/-- first variation in the space potential -/
theorem var_psi {J : ℝ → ℝ} {G : ℝ} {ρ φ ψ η : X → ℝ} {U : Set X} (hU : IsOpen U)
    (hUb : Bornology.IsBounded U) (hJc : Continuous J) (hρ : ContinuousOn ρ (closure U)) (hφ : ContDiff ℝ 1 φ)
    (hψ : ContDiff ℝ 1 ψ) (hW : ∀ i, ContDiffOn ℝ 1 (Wpsi φ ψ i) U) (hη : IsTestU U η) :
    HasDerivAt (fun t => Sst J G ρ U φ (fun x => ψ x + t * η x)) (∫ x in U, η x * -(divV (Wpsi φ ψ) x)) 0 := by
  have hψd := hψ.differentiable one_ne_zero
  have hηd := hη.1.differentiable one_ne_zero
  have hgφ := continuous_pdi hφ
  have hgψ := continuous_pdi hψ
  have hgη := continuous_pdi hη.1
  have i0 : IntegrableOn (fun x => 2 * gsq ψ x - 4 * ∑ i, pdi φ i x * pdi ψ i x - 2 * J (gsq φ x)
      - 16 * Real.pi * G * ρ x * φ x) U :=
    ionU' hUb ((((cont_gsq hψ).const_mul 2).sub ((continuous_finsetSum _ fun i _ =>
      (hgφ i).mul (hgψ i)).const_mul 4)).sub ((hJc.comp (cont_gsq hφ)).const_mul 2) |>.continuousOn.sub
      ((hρ.const_mul _).mul hφ.continuous.continuousOn))
  have i1 : IntegrableOn (fun x => ∑ i, Wpsi φ ψ i x * pdi η i x) U :=
    ionU' hUb (continuous_finsetSum _ fun i _ =>
      (((hgψ i).const_mul 4).sub ((hgφ i).const_mul 4)).mul (hgη i)).continuousOn
  have i2 : IntegrableOn (fun x => 2 * gsq η x) U := ionU' hUb ((cont_gsq hη.1).const_mul 2).continuousOn
  have hfun : (fun t => Sst J G ρ U φ (fun x => ψ x + t * η x)) = fun t =>
      (∫ x in U, (2 * gsq ψ x - 4 * ∑ i, pdi φ i x * pdi ψ i x - 2 * J (gsq φ x)
        - 16 * Real.pi * G * ρ x * φ x)) + (t * (∫ x in U, ∑ i, Wpsi φ ψ i x * pdi η i x)
        + t ^ 2 * ∫ x in U, 2 * gsq η x) := by
    funext t
    rw [← integral_const_mul, ← integral_const_mul, ← integral_add (i1.const_mul t) (i2.const_mul (t ^ 2))]
    refine Eq.trans ?_ (integral_add i0 ((i1.const_mul t).add (i2.const_mul (t ^ 2))))
    unfold Sst
    congr 1; funext x
    simp only [ELV1.D3.gsq, pdi_var hψd hηd, Wpsi, Fin.sum_univ_succ, Finset.univ_eq_empty, Finset.sum_empty]
    ring
  rw [hfun]
  have e : (∫ x in U, η x * -(divV (Wpsi φ ψ) x)) = ∫ x in U, ∑ i, Wpsi φ ψ i x * pdi η i x := by
    rw [ibpU (subset_refl U) hU hη hW, ← integral_neg]; congr 1; funext x; ring
  rw [e]
  have h1 := (hasDerivAt_id' (0:ℝ)).mul_const (∫ x in U, ∑ i, Wpsi φ ψ i x * pdi η i x)
  have h2 := (hasDerivAt_pow 2 (0:ℝ)).mul_const (∫ x in U, 2 * gsq η x)
  exact ((h1.add h2).const_add _).congr_deriv (by simp)

theorem divV_add {V W : Fin (2 + 1) → X → ℝ} {x : X} (hV : ∀ i, DifferentiableAt ℝ (V i) x)
    (hW : ∀ i, DifferentiableAt ℝ (W i) x) (a b : ℝ) :
    divV (fun i y => a * V i y + b * W i y) x = a * divV V x + b * divV W x := by
  unfold ELV1.D3.divV
  rw [Finset.mul_sum, Finset.mul_sum, ← Finset.sum_add_distrib]
  refine Finset.sum_congr rfl fun i _ => ?_
  have h : HasFDerivAt (fun y => a * V i y + b * W i y) _ x :=
    ((hV i).hasFDerivAt.const_mul a).add ((hW i).hasFDerivAt.const_mul b)
  rw [h.fderiv]; simp

theorem stationary_zero {U : Set X} (hU : IsOpen U) {f : X → ℝ} (hf : ContinuousOn f U)
    {F : (X → ℝ) → ℝ → ℝ} (hF : ∀ η, IsTestU U η → HasDerivAt (F η) (∫ x in U, η x * f x) 0) :
    (∀ η, IsTestU U η → HasDerivAt (F η) 0 0) ↔ ∀ x ∈ U, f x = 0 := by
  constructor
  · intro h
    exact fundamental_lemmaU hU hf fun η hη => (hF η hη).unique (h η hη)
  · intro h η hη
    refine (hF η hη).congr_deriv ?_
    rw [setIntegral_congr_fun hU.measurableSet (g := fun _ => (0:ℝ)) (fun x hx => by simp [h x hx])]
    simp

/-- `mu = 1 + J'(Y)` FROM THE STATIC ACTION, for a general potential in three dimensions. The two potentials are
stationary exactly when `lap ψ = lap φ` and `div[(1 + J'(|grad φ|^2)) grad φ] = 4 pi G ρ` at every point of `U`. -/
theorem static_law {J J1 : ℝ → ℝ} {G : ℝ} {ρ φ ψ : X → ℝ} {U : Set X} (hU : IsOpen U)
    (hUb : Bornology.IsBounded U) (hJ : ∀ s, HasDerivAt J (J1 s) s) (hJ1 : Continuous J1)
    (hρ : ContinuousOn ρ (closure U)) (hφ : ContDiff ℝ 2 φ) (hψ : ContDiff ℝ 2 ψ)
    (hfl : ∀ i, ContDiffOn ℝ 1 (fun x => J1 (gsq φ x) * pdi φ i x) U) :
    StationaryBoth J G ρ U φ ψ ↔
      (∀ x ∈ U, divV (pdi ψ) x = divV (pdi φ) x) ∧
      ∀ x ∈ U, divV (fun i y => (1 + J1 (gsq φ y)) * pdi φ i y) x = 4 * Real.pi * G * ρ x := by
  have hJc : Continuous J := continuous_iff_continuousAt.2 fun s => (hJ s).continuousAt
  have hc : ∀ {f : X → ℝ}, ContDiff ℝ 2 f → ∀ i, ContDiff ℝ 1 (pdi f i) := fun hf i =>
    (hf.fderiv_right (m := 1) (by norm_num)).clm_apply contDiff_const
  have hW1 : ∀ i, ContDiffOn ℝ 1 (Wphi J1 φ ψ i) U := fun i =>
    (contDiffOn_const.mul (hfl i)).add (contDiff_const.mul (hc hψ i)).contDiffOn
  have hW2 : ∀ i, ContDiffOn ℝ 1 (Wpsi φ ψ i) U := fun i =>
    ((contDiff_const.mul (hc hψ i)).sub (contDiff_const.mul (hc hφ i))).contDiffOn
  have hdc : ∀ {W : Fin (2 + 1) → X → ℝ}, (∀ i, ContDiffOn ℝ 1 (W i) U) → ContinuousOn (divV W) U := by
    intro W hW
    unfold ELV1.D3.divV
    exact continuousOn_finsetSum _ fun i _ =>
      ((hW i).continuousOn_fderiv_of_isOpen hU le_rfl).clm_apply continuousOn_const
  have a1 := stationary_zero hU (f := fun x => -(divV (Wphi J1 φ ψ) x) - 16 * Real.pi * G * ρ x)
    ((hdc hW1).neg.sub ((hρ.mono subset_closure).const_mul _))
    (F := fun η t => Sst J G ρ U (fun x => φ x + t * η x) ψ)
    (fun η hη => var_phi hU hUb hJ hJ1 hρ (hφ.of_le (by norm_num)) (hψ.of_le (by norm_num)) hW1 hη)
  have a2 := stationary_zero hU (f := fun x => -(divV (Wpsi φ ψ) x)) (hdc hW2).neg
    (F := fun η t => Sst J G ρ U φ (fun x => ψ x + t * η x))
    (fun η hη => var_psi hU hUb hJc hρ (hφ.of_le (by norm_num)) (hψ.of_le (by norm_num)) hW2 hη)
  have hdf : ∀ x ∈ U, ∀ i, DifferentiableAt ℝ (fun x => J1 (gsq φ x) * pdi φ i x) x := fun x hx i =>
    ((hfl i).differentiableOn one_ne_zero x hx).differentiableAt (hU.mem_nhds hx)
  have hp : ∀ {f : X → ℝ}, ContDiff ℝ 2 f → ∀ x i, DifferentiableAt ℝ (pdi f i) x := fun hf x i =>
    (hc hf i).differentiable one_ne_zero x
  have b1 : ∀ x ∈ U, divV (Wphi J1 φ ψ) x = -4 * divV (fun i x => J1 (gsq φ x) * pdi φ i x) x
      + -4 * divV (pdi ψ) x := fun x hx => divV_add (hdf x hx) (hp hψ x) (-4) (-4)
  have b2 : ∀ x, divV (Wpsi φ ψ) x = 4 * divV (pdi ψ) x + -4 * divV (pdi φ) x := fun x => by
    rw [← divV_add (hp hψ x) (hp hφ x) 4 (-4)]
    congr 1; funext i y; unfold Wpsi; ring
  have b3 : ∀ x ∈ U, divV (fun i y => (1 + J1 (gsq φ y)) * pdi φ i y) x
      = divV (pdi φ) x + divV (fun i x => J1 (gsq φ x) * pdi φ i x) x := fun x hx => by
    have := divV_add (hp hφ x) (hdf x hx) 1 1
    rw [one_mul, one_mul] at this
    rw [← this]; congr 1; funext i y; ring
  have split : StationaryBoth J G ρ U φ ψ ↔
      (∀ η, IsTestU U η → HasDerivAt (fun t => Sst J G ρ U (fun x => φ x + t * η x) ψ) 0 0) ∧
      (∀ η, IsTestU U η → HasDerivAt (fun t => Sst J G ρ U φ (fun x => ψ x + t * η x)) 0 0) :=
    ⟨fun h => ⟨fun η hη => (h η hη).1, fun η hη => (h η hη).2⟩, fun h η hη => ⟨h.1 η hη, h.2 η hη⟩⟩
  rw [split, a1, a2]
  constructor
  · rintro ⟨h1, h2⟩
    have h3 : ∀ x ∈ U, divV (pdi ψ) x = divV (pdi φ) x := fun x hx => by
      have := h2 x hx; rw [b2 x] at this; linarith
    refine ⟨h3, fun x hx => ?_⟩
    have := h1 x hx
    rw [b1 x hx] at this
    rw [b3 x hx, ← h3 x hx]; linarith
  · rintro ⟨h3, h4⟩
    refine ⟨fun x hx => ?_, fun x hx => ?_⟩
    · have := h4 x hx
      rw [b3 x hx, ← h3 x hx] at this
      rw [b1 x hx]; linarith
    · rw [b2 x, h3 x hx]; ring

/-- MUTATED, must fail: `= 4 * Real.pi * G` -> `= 8 * Real.pi * G` -/
theorem static_law_MUTATE {J J1 : ℝ → ℝ} {G : ℝ} {ρ φ ψ : X → ℝ} {U : Set X} (hU : IsOpen U)
    (hUb : Bornology.IsBounded U) (hJ : ∀ s, HasDerivAt J (J1 s) s) (hJ1 : Continuous J1)
    (hρ : ContinuousOn ρ (closure U)) (hφ : ContDiff ℝ 2 φ) (hψ : ContDiff ℝ 2 ψ)
    (hfl : ∀ i, ContDiffOn ℝ 1 (fun x => J1 (gsq φ x) * pdi φ i x) U) :
    StationaryBoth J G ρ U φ ψ ↔
      (∀ x ∈ U, divV (pdi ψ) x = divV (pdi φ) x) ∧
      ∀ x ∈ U, divV (fun i y => (1 + J1 (gsq φ y)) * pdi φ i y) x = 8 * Real.pi * G * ρ x := by
  have hJc : Continuous J := continuous_iff_continuousAt.2 fun s => (hJ s).continuousAt
  have hc : ∀ {f : X → ℝ}, ContDiff ℝ 2 f → ∀ i, ContDiff ℝ 1 (pdi f i) := fun hf i =>
    (hf.fderiv_right (m := 1) (by norm_num)).clm_apply contDiff_const
  have hW1 : ∀ i, ContDiffOn ℝ 1 (Wphi J1 φ ψ i) U := fun i =>
    (contDiffOn_const.mul (hfl i)).add (contDiff_const.mul (hc hψ i)).contDiffOn
  have hW2 : ∀ i, ContDiffOn ℝ 1 (Wpsi φ ψ i) U := fun i =>
    ((contDiff_const.mul (hc hψ i)).sub (contDiff_const.mul (hc hφ i))).contDiffOn
  have hdc : ∀ {W : Fin (2 + 1) → X → ℝ}, (∀ i, ContDiffOn ℝ 1 (W i) U) → ContinuousOn (divV W) U := by
    intro W hW
    unfold ELV1.D3.divV
    exact continuousOn_finsetSum _ fun i _ =>
      ((hW i).continuousOn_fderiv_of_isOpen hU le_rfl).clm_apply continuousOn_const
  have a1 := stationary_zero hU (f := fun x => -(divV (Wphi J1 φ ψ) x) - 16 * Real.pi * G * ρ x)
    ((hdc hW1).neg.sub ((hρ.mono subset_closure).const_mul _))
    (F := fun η t => Sst J G ρ U (fun x => φ x + t * η x) ψ)
    (fun η hη => var_phi hU hUb hJ hJ1 hρ (hφ.of_le (by norm_num)) (hψ.of_le (by norm_num)) hW1 hη)
  have a2 := stationary_zero hU (f := fun x => -(divV (Wpsi φ ψ) x)) (hdc hW2).neg
    (F := fun η t => Sst J G ρ U φ (fun x => ψ x + t * η x))
    (fun η hη => var_psi hU hUb hJc hρ (hφ.of_le (by norm_num)) (hψ.of_le (by norm_num)) hW2 hη)
  have hdf : ∀ x ∈ U, ∀ i, DifferentiableAt ℝ (fun x => J1 (gsq φ x) * pdi φ i x) x := fun x hx i =>
    ((hfl i).differentiableOn one_ne_zero x hx).differentiableAt (hU.mem_nhds hx)
  have hp : ∀ {f : X → ℝ}, ContDiff ℝ 2 f → ∀ x i, DifferentiableAt ℝ (pdi f i) x := fun hf x i =>
    (hc hf i).differentiable one_ne_zero x
  have b1 : ∀ x ∈ U, divV (Wphi J1 φ ψ) x = -4 * divV (fun i x => J1 (gsq φ x) * pdi φ i x) x
      + -4 * divV (pdi ψ) x := fun x hx => divV_add (hdf x hx) (hp hψ x) (-4) (-4)
  have b2 : ∀ x, divV (Wpsi φ ψ) x = 4 * divV (pdi ψ) x + -4 * divV (pdi φ) x := fun x => by
    rw [← divV_add (hp hψ x) (hp hφ x) 4 (-4)]
    congr 1; funext i y; unfold Wpsi; ring
  have b3 : ∀ x ∈ U, divV (fun i y => (1 + J1 (gsq φ y)) * pdi φ i y) x
      = divV (pdi φ) x + divV (fun i x => J1 (gsq φ x) * pdi φ i x) x := fun x hx => by
    have := divV_add (hp hφ x) (hdf x hx) 1 1
    rw [one_mul, one_mul] at this
    rw [← this]; congr 1; funext i y; ring
  have split : StationaryBoth J G ρ U φ ψ ↔
      (∀ η, IsTestU U η → HasDerivAt (fun t => Sst J G ρ U (fun x => φ x + t * η x) ψ) 0 0) ∧
      (∀ η, IsTestU U η → HasDerivAt (fun t => Sst J G ρ U φ (fun x => ψ x + t * η x)) 0 0) :=
    ⟨fun h => ⟨fun η hη => (h η hη).1, fun η hη => (h η hη).2⟩, fun h η hη => ⟨h.1 η hη, h.2 η hη⟩⟩
  rw [split, a1, a2]
  constructor
  · rintro ⟨h1, h2⟩
    have h3 : ∀ x ∈ U, divV (pdi ψ) x = divV (pdi φ) x := fun x hx => by
      have := h2 x hx; rw [b2 x] at this; linarith
    refine ⟨h3, fun x hx => ?_⟩
    have := h1 x hx
    rw [b1 x hx] at this
    rw [b3 x hx, ← h3 x hx]; linarith
  · rintro ⟨h3, h4⟩
    refine ⟨fun x hx => ?_, fun x hx => ?_⟩
    · have := h4 x hx
      rw [b3 x hx, ← h3 x hx] at this
      rw [b1 x hx]; linarith
    · rw [b2 x, h3 x hx]; ring

/-- FROM THE FULL DENSITY TO THE STATIC ACTION. At rest and without shift, scale both potentials by `ε` and let the
acceleration scale of the law scale with them (`J` replaced by `ε^2 J(·/ε^2)`, so that `g/a0` stays fixed). Then the
density (divergence removed) divided by `ε^2` tends to the integrand of `Sst`. -/
theorem static_weak_field (β l : ℝ) {J : ℝ → ℝ} (hJ : Continuous J) (φ ψ : ℝ) (dφ dψ : Fin (2 + 1) → ℝ) :
    Tendsto (fun ε : ℝ => red β l (fun Y => ε ^ 2 * J (Y / ε ^ 2)) (ε * φ) (ε * ψ) 0 (fun i => ε * dφ i)
        (fun i => ε * dψ i) (fun _ => 0) (fun _ _ => 0) / ε ^ 2) (𝓝[≠] 0)
      (𝓝 (2 * ∑ i, dψ i ^ 2 - 4 * ∑ i, dφ i * dψ i - 2 * J (∑ i, dφ i ^ 2))) := by
  set F : ℝ → ℝ := fun ε => Real.exp (ε * φ - ε * ψ) * (2 * ∑ i, dψ i ^ 2 - 4 * ∑ i, dφ i * dψ i)
    - 2 * (Real.exp (ε * φ - 3 * (ε * ψ)) * J (Real.exp (2 * (ε * ψ)) * ∑ i, dφ i ^ 2)) with hF
  have hc : Continuous F := by fun_prop
  have h0 : F 0 = 2 * ∑ i, dψ i ^ 2 - 4 * ∑ i, dφ i * dψ i - 2 * J (∑ i, dφ i ^ 2) := by simp [hF]
  have h1 : Tendsto F (𝓝[≠] 0) (𝓝 (F 0)) := hc.continuousAt.tendsto.mono_left nhdsWithin_le_nhds
  rw [h0] at h1
  refine h1.congr' ?_
  filter_upwards [self_mem_nhdsWithin] with ε hε
  have hε' : ε ≠ 0 := hε
  have e1 : ∑ i, (ε * dψ i) ^ 2 = ε ^ 2 * ∑ i, dψ i ^ 2 := by
    rw [Finset.mul_sum]; exact Finset.sum_congr rfl fun i _ => by ring
  have e2 : ∑ i, (ε * dφ i) ^ 2 = ε ^ 2 * ∑ i, dφ i ^ 2 := by
    rw [Finset.mul_sum]; exact Finset.sum_congr rfl fun i _ => by ring
  have e3 : ∑ i, ε * dφ i * (ε * dψ i) = ε ^ 2 * ∑ i, dφ i * dψ i := by
    rw [Finset.mul_sum]; exact Finset.sum_congr rfl fun i _ => by ring
  have e4 : Real.exp (2 * (ε * ψ)) * (ε ^ 2 * ∑ i, dφ i ^ 2) / ε ^ 2
      = Real.exp (2 * (ε * ψ)) * ∑ i, dφ i ^ 2 := by field_simp
  have e5 : ∀ i j, Qx (ε * ψ) 0 (fun i => ε * dψ i) (fun _ => 0) (fun _ _ => 0) i j = 0 := by
    intro i j; simp [Qx]
  simp only [red, e1, e2, e3, e4, e5, hF]
  field_simp
  simp
  ring

/-- MUTATED, must fail: `- 2 * J (∑` -> `+ 2 * J (∑` -/
theorem static_weak_field_MUTATE (β l : ℝ) {J : ℝ → ℝ} (hJ : Continuous J) (φ ψ : ℝ) (dφ dψ : Fin (2 + 1) → ℝ) :
    Tendsto (fun ε : ℝ => red β l (fun Y => ε ^ 2 * J (Y / ε ^ 2)) (ε * φ) (ε * ψ) 0 (fun i => ε * dφ i)
        (fun i => ε * dψ i) (fun _ => 0) (fun _ _ => 0) / ε ^ 2) (𝓝[≠] 0)
      (𝓝 (2 * ∑ i, dψ i ^ 2 - 4 * ∑ i, dφ i * dψ i + 2 * J (∑ i, dφ i ^ 2))) := by
  set F : ℝ → ℝ := fun ε => Real.exp (ε * φ - ε * ψ) * (2 * ∑ i, dψ i ^ 2 - 4 * ∑ i, dφ i * dψ i)
    - 2 * (Real.exp (ε * φ - 3 * (ε * ψ)) * J (Real.exp (2 * (ε * ψ)) * ∑ i, dφ i ^ 2)) with hF
  have hc : Continuous F := by fun_prop
  have h0 : F 0 = 2 * ∑ i, dψ i ^ 2 - 4 * ∑ i, dφ i * dψ i - 2 * J (∑ i, dφ i ^ 2) := by simp [hF]
  have h1 : Tendsto F (𝓝[≠] 0) (𝓝 (F 0)) := hc.continuousAt.tendsto.mono_left nhdsWithin_le_nhds
  rw [h0] at h1
  refine h1.congr' ?_
  filter_upwards [self_mem_nhdsWithin] with ε hε
  have hε' : ε ≠ 0 := hε
  have e1 : ∑ i, (ε * dψ i) ^ 2 = ε ^ 2 * ∑ i, dψ i ^ 2 := by
    rw [Finset.mul_sum]; exact Finset.sum_congr rfl fun i _ => by ring
  have e2 : ∑ i, (ε * dφ i) ^ 2 = ε ^ 2 * ∑ i, dφ i ^ 2 := by
    rw [Finset.mul_sum]; exact Finset.sum_congr rfl fun i _ => by ring
  have e3 : ∑ i, ε * dφ i * (ε * dψ i) = ε ^ 2 * ∑ i, dφ i * dψ i := by
    rw [Finset.mul_sum]; exact Finset.sum_congr rfl fun i _ => by ring
  have e4 : Real.exp (2 * (ε * ψ)) * (ε ^ 2 * ∑ i, dφ i ^ 2) / ε ^ 2
      = Real.exp (2 * (ε * ψ)) * ∑ i, dφ i ^ 2 := by field_simp
  have e5 : ∀ i j, Qx (ε * ψ) 0 (fun i => ε * dψ i) (fun _ => 0) (fun _ _ => 0) i j = 0 := by
    intro i j; simp [Qx]
  simp only [red, e1, e2, e3, e4, e5, hF]
  field_simp
  simp
  ring

/-- The adopted `J`, with vacuum constant `Lam`. The last term is zero for `Y >= 0`, the only values that occur; it
extends `J` to negative arguments with a continuous slope. -/
def Jad (Lam a : ℝ) (Y : ℝ) : ℝ :=
  Lam - 2 * a ^ 2 * (Real.sqrt Y / a - Real.log (1 + Real.sqrt Y / a)) - min Y 0

/-- `J' = mu - 1` for the adopted law, `mu = x/(1+x)` with `x = sqrt Y / a`, at every `Y` (one-sided data at 0 agree). -/
theorem Jad_hasDeriv {Lam a : ℝ} (ha : 0 < a) (Y : ℝ) :
    HasDerivAt (Jad Lam a) (-1 / (1 + Real.sqrt Y / a)) Y := by
  have hpos : ∀ s : ℝ, 0 < 1 + Real.sqrt s / a := fun s => by positivity
  have hne : ∀ Y, Y ≠ 0 → HasDerivAt (Jad Lam a) (-1 / (1 + Real.sqrt Y / a)) Y := by
    intro Y hY
    rcases lt_or_gt_of_ne hY with hn | hp
    · have h1 : HasDerivAt (fun s : ℝ => Lam - s) (-1) Y := by
        simpa using (hasDerivAt_id' Y).const_sub Lam
      have e : Jad Lam a =ᶠ[𝓝 Y] fun s => Lam - s := by
        filter_upwards [gt_mem_nhds hn] with s hs
        simp [Jad, Real.sqrt_eq_zero_of_nonpos hs.le, min_eq_left hs.le]
      refine (h1.congr_of_eventuallyEq e).congr_deriv ?_
      simp [Real.sqrt_eq_zero_of_nonpos hn.le]
    · have hs : 0 < Real.sqrt Y := Real.sqrt_pos.mpr hp
      have h1 := (Real.hasDerivAt_sqrt hY).div_const a
      have h2 := (h1.const_add 1).log (hpos Y).ne'
      have h3 := ((h1.sub h2).const_mul (2 * a ^ 2)).const_sub Lam
      have e : Jad Lam a =ᶠ[𝓝 Y] fun s => Lam - 2 * a ^ 2 * (Real.sqrt s / a - Real.log (1 + Real.sqrt s / a)) := by
        filter_upwards [lt_mem_nhds hp] with s hs
        simp [Jad, min_eq_right hs.le]
      refine (HasDerivAt.congr_of_eventuallyEq h3 e).congr_deriv ?_
      have := hpos Y
      field_simp
      ring
  by_cases hY : Y = 0
  · subst hY
    refine hasDerivAt_of_hasDerivAt_of_ne (g := fun Y => -1 / (1 + Real.sqrt Y / a)) hne ?_ ?_
    · have : Continuous (Jad Lam a) := by
        unfold Jad
        refine ((continuous_const.sub (continuous_const.mul ((Real.continuous_sqrt.div_const a).sub ?_))).sub
          (continuous_id.min continuous_const))
        exact (continuous_const.add (Real.continuous_sqrt.div_const a)).log fun s => (hpos s).ne'
      exact this.continuousAt
    · exact (continuous_const.div (continuous_const.add (Real.continuous_sqrt.div_const a))
        fun s => (hpos s).ne').continuousAt
  · exact hne Y hY

/-- MUTATED, must fail: `(-1 / (1` -> `(1 / (1` -/
theorem Jad_hasDeriv_MUTATE {Lam a : ℝ} (ha : 0 < a) (Y : ℝ) :
    HasDerivAt (Jad Lam a) (1 / (1 + Real.sqrt Y / a)) Y := by
  have hpos : ∀ s : ℝ, 0 < 1 + Real.sqrt s / a := fun s => by positivity
  have hne : ∀ Y, Y ≠ 0 → HasDerivAt (Jad Lam a) (-1 / (1 + Real.sqrt Y / a)) Y := by
    intro Y hY
    rcases lt_or_gt_of_ne hY with hn | hp
    · have h1 : HasDerivAt (fun s : ℝ => Lam - s) (-1) Y := by
        simpa using (hasDerivAt_id' Y).const_sub Lam
      have e : Jad Lam a =ᶠ[𝓝 Y] fun s => Lam - s := by
        filter_upwards [gt_mem_nhds hn] with s hs
        simp [Jad, Real.sqrt_eq_zero_of_nonpos hs.le, min_eq_left hs.le]
      refine (h1.congr_of_eventuallyEq e).congr_deriv ?_
      simp [Real.sqrt_eq_zero_of_nonpos hn.le]
    · have hs : 0 < Real.sqrt Y := Real.sqrt_pos.mpr hp
      have h1 := (Real.hasDerivAt_sqrt hY).div_const a
      have h2 := (h1.const_add 1).log (hpos Y).ne'
      have h3 := ((h1.sub h2).const_mul (2 * a ^ 2)).const_sub Lam
      have e : Jad Lam a =ᶠ[𝓝 Y] fun s => Lam - 2 * a ^ 2 * (Real.sqrt s / a - Real.log (1 + Real.sqrt s / a)) := by
        filter_upwards [lt_mem_nhds hp] with s hs
        simp [Jad, min_eq_right hs.le]
      refine (HasDerivAt.congr_of_eventuallyEq h3 e).congr_deriv ?_
      have := hpos Y
      field_simp
      ring
  by_cases hY : Y = 0
  · subst hY
    refine hasDerivAt_of_hasDerivAt_of_ne (g := fun Y => -1 / (1 + Real.sqrt Y / a)) hne ?_ ?_
    · have : Continuous (Jad Lam a) := by
        unfold Jad
        refine ((continuous_const.sub (continuous_const.mul ((Real.continuous_sqrt.div_const a).sub ?_))).sub
          (continuous_id.min continuous_const))
        exact (continuous_const.add (Real.continuous_sqrt.div_const a)).log fun s => (hpos s).ne'
      exact this.continuousAt
    · exact (continuous_const.div (continuous_const.add (Real.continuous_sqrt.div_const a))
        fun s => (hpos s).ne').continuousAt
  · exact hne Y hY

/-- For the adopted law the static equations are `div[ x/(1+x) grad φ ] = 4 pi G ρ`, `x = |grad φ|/a`, on any region
where `grad φ` does not vanish. -/
theorem adopted_static_law {Lam a G : ℝ} (ha : 0 < a) {ρ φ ψ : X → ℝ} {U : Set X} (hU : IsOpen U)
    (hUb : Bornology.IsBounded U) (hρ : ContinuousOn ρ (closure U)) (hφ : ContDiff ℝ 2 φ) (hψ : ContDiff ℝ 2 ψ)
    (hnull : ∀ x ∈ U, gsq φ x ≠ 0) (h : StationaryBoth (Jad Lam a) G ρ U φ ψ) :
    ∀ x ∈ U, divV (fun i y => muAd (Real.sqrt (gsq φ y) / a) * pdi φ i y) x = 4 * Real.pi * G * ρ x := by
  have hpos : ∀ s : ℝ, 0 < 1 + Real.sqrt s / a := fun s => by positivity
  have hc : ∀ i, ContDiff ℝ 1 (pdi φ i) := fun i =>
    (hφ.fderiv_right (m := 1) (by norm_num)).clm_apply contDiff_const
  have hg : ContDiff ℝ 1 (gsq φ) := by
    unfold ELV1.D3.gsq; exact ContDiff.sum fun i _ => (hc i).pow 2
  have hfl : ∀ i, ContDiffOn ℝ 1 (fun x => -1 / (1 + Real.sqrt (gsq φ x) / a) * pdi φ i x) U := fun i =>
    (contDiffOn_const.div (contDiffOn_const.add ((hg.contDiffOn.sqrt hnull).div_const a))
      fun x _ => (hpos _).ne').mul (hc i).contDiffOn
  have := ((static_law hU hUb (Jad_hasDeriv ha) (continuous_const.div (continuous_const.add
    (Real.continuous_sqrt.div_const a)) fun s => (hpos s).ne') hρ hφ hψ hfl).mp h).2
  intro x hx
  rw [← this x hx]
  congr 1; funext i y
  have hp := hpos (gsq φ y)
  unfold muAd
  congr 1
  field_simp
  ring

/-- MUTATED, must fail: `= 4 * Real.pi * G` -> `= 8 * Real.pi * G` -/
theorem adopted_static_law_MUTATE {Lam a G : ℝ} (ha : 0 < a) {ρ φ ψ : X → ℝ} {U : Set X} (hU : IsOpen U)
    (hUb : Bornology.IsBounded U) (hρ : ContinuousOn ρ (closure U)) (hφ : ContDiff ℝ 2 φ) (hψ : ContDiff ℝ 2 ψ)
    (hnull : ∀ x ∈ U, gsq φ x ≠ 0) (h : StationaryBoth (Jad Lam a) G ρ U φ ψ) :
    ∀ x ∈ U, divV (fun i y => muAd (Real.sqrt (gsq φ y) / a) * pdi φ i y) x = 8 * Real.pi * G * ρ x := by
  have hpos : ∀ s : ℝ, 0 < 1 + Real.sqrt s / a := fun s => by positivity
  have hc : ∀ i, ContDiff ℝ 1 (pdi φ i) := fun i =>
    (hφ.fderiv_right (m := 1) (by norm_num)).clm_apply contDiff_const
  have hg : ContDiff ℝ 1 (gsq φ) := by
    unfold ELV1.D3.gsq; exact ContDiff.sum fun i _ => (hc i).pow 2
  have hfl : ∀ i, ContDiffOn ℝ 1 (fun x => -1 / (1 + Real.sqrt (gsq φ x) / a) * pdi φ i x) U := fun i =>
    (contDiffOn_const.div (contDiffOn_const.add ((hg.contDiffOn.sqrt hnull).div_const a))
      fun x _ => (hpos _).ne').mul (hc i).contDiffOn
  have := ((static_law hU hUb (Jad_hasDeriv ha) (continuous_const.div (continuous_const.add
    (Real.continuous_sqrt.div_const a)) fun s => (hpos s).ne') hρ hφ hψ hfl).mp h).2
  intro x hx
  rw [← this x hx]
  congr 1; funext i y
  have hp := hpos (gsq φ y)
  unfold muAd
  congr 1
  field_simp
  ring

/-! ## Part 3c. The plane wave: second order in the amplitude, average over the phase, short-wave limit -/

/-- `F(ε) = a0 + a1 ε + a2 ε^2/2 + ...`: value and first two derivatives at 0. -/
def Jet2 (F : ℝ → ℝ) (a0 a1 a2 : ℝ) : Prop :=
  F 0 = a0 ∧ ∃ F1 : ℝ → ℝ, F1 0 = a1 ∧ (∀ᶠ t in 𝓝 (0:ℝ), HasDerivAt F (F1 t) t) ∧ HasDerivAt F1 a2 0

theorem Jet2.second {F : ℝ → ℝ} {a0 a1 a2 : ℝ} (h : Jet2 F a0 a1 a2) : Second F a2 := by
  obtain ⟨_, F1, _, h1, h2⟩ := h; exact ⟨F1, h1, h2⟩

theorem Jet2.val {F : ℝ → ℝ} {a0 a1 a2 b0 b1 b2 : ℝ} (h : Jet2 F a0 a1 a2) (e0 : a0 = b0) (e1 : a1 = b1)
    (e2 : a2 = b2) : Jet2 F b0 b1 b2 := by subst e0 e1 e2; exact h

theorem Jet2.add {F G : ℝ → ℝ} {a0 a1 a2 b0 b1 b2 : ℝ} (hF : Jet2 F a0 a1 a2) (hG : Jet2 G b0 b1 b2) :
    Jet2 (fun t => F t + G t) (a0 + b0) (a1 + b1) (a2 + b2) := by
  obtain ⟨f0, F1, f1, hF1, hF2⟩ := hF
  obtain ⟨g0, G1, g1, hG1, hG2⟩ := hG
  exact ⟨by simp only [f0, g0], fun t => F1 t + G1 t, by simp only [f1, g1],
    (hF1.and hG1).mono fun t h => h.1.add h.2, hF2.add hG2⟩

theorem Jet2.mul {F G : ℝ → ℝ} {a0 a1 a2 b0 b1 b2 : ℝ} (hF : Jet2 F a0 a1 a2) (hG : Jet2 G b0 b1 b2) :
    Jet2 (fun t => F t * G t) (a0 * b0) (a1 * b0 + a0 * b1) (a2 * b0 + 2 * a1 * b1 + a0 * b2) := by
  obtain ⟨f0, F1, f1, hF1, hF2⟩ := hF
  obtain ⟨g0, G1, g1, hG1, hG2⟩ := hG
  refine ⟨by simp only [f0, g0], fun t => F1 t * G t + F t * G1 t, by simp only [f0, f1, g0, g1],
    (hF1.and hG1).mono fun t h => h.1.mul h.2, ?_⟩
  exact ((hF2.mul hG1.self_of_nhds).add (hF1.self_of_nhds.mul hG2)).congr_deriv
    (by rw [f0, f1, g0, g1]; ring)

theorem Jet2.poly (a b c : ℝ) : Jet2 (fun t => a + b * t + c * t ^ 2) a b (2 * c) := by
  refine ⟨by simp, fun t => b + 2 * c * t, by simp, Eventually.of_forall fun t => ?_, ?_⟩
  · have := (((hasDerivAt_id' t).const_mul b).const_add a).add ((hasDerivAt_pow 2 t).const_mul c)
    exact this.congr_deriv (by push_cast; ring)
  · simpa using ((hasDerivAt_id' (0:ℝ)).const_mul (2 * c)).const_add b

theorem Jet2.const (a : ℝ) : Jet2 (fun _ => a) a 0 0 := by
  have := Jet2.poly a 0 0
  simpa using this

/-- composition with a function twice differentiable at the background value -/
theorem Jet2.comp {J J1 F : ℝ → ℝ} {j2 a0 a1 a2 : ℝ} (hJ : ∀ᶠ s in 𝓝 a0, HasDerivAt J (J1 s) s)
    (hJ1 : HasDerivAt J1 j2 a0) (hF : Jet2 F a0 a1 a2) :
    Jet2 (fun t => J (F t)) (J a0) (J1 a0 * a1) (j2 * a1 ^ 2 + J1 a0 * a2) := by
  obtain ⟨f0, F1, f1, hF1, hF2⟩ := hF
  have hd0 := hF1.self_of_nhds
  have hc : Tendsto F (𝓝 0) (𝓝 a0) := by have := hd0.continuousAt.tendsto; rwa [f0] at this
  refine ⟨by simp only [f0], fun t => J1 (F t) * F1 t, by simp only [f0, f1],
    ((hc.eventually hJ).and hF1).mono fun t h => h.1.comp t h.2, ?_⟩
  have h1 : HasDerivAt (fun t => J1 (F t)) (j2 * F1 0) 0 := by
    have hJ1' : HasDerivAt J1 j2 (F 0) := by rw [f0]; exact hJ1
    exact hJ1'.comp (0:ℝ) hd0
  exact (h1.mul hF2).congr_deriv (by rw [f0, f1]; ring)

theorem Jet2.exp (w : ℝ) : Jet2 (fun t => Real.exp (w * t)) 1 w (w ^ 2) := by
  have h0 : Jet2 (fun t => w * t) 0 w 0 := by simpa using Jet2.poly 0 w 0
  have := Jet2.comp (J := Real.exp) (J1 := Real.exp) (Eventually.of_forall Real.hasDerivAt_exp)
    (Real.hasDerivAt_exp 0) h0
  exact this.val (by simp) (by simp) (by simp)

theorem Jet2.sum {F : Fin (2 + 1) → ℝ → ℝ} {a0 a1 a2 : Fin (2 + 1) → ℝ}
    (h : ∀ i, Jet2 (F i) (a0 i) (a1 i) (a2 i)) :
    Jet2 (fun t => ∑ i, F i t) (∑ i, a0 i) (∑ i, a1 i) (∑ i, a2 i) := by
  have := (h 0).add ((h 1).add (h 2))
  have e : ∀ q : Fin (2 + 1) → ℝ, ∑ i, q i = q 0 + (q 1 + q 2) := fun q => by
    simp [Fin.sum_univ_succ]
  simp only [e]; exact this

/-- the square of something that vanishes at 0 -/
theorem Jet2.sq0 {F : ℝ → ℝ} {a1 a2 : ℝ} (h : Jet2 F 0 a1 a2) : Jet2 (fun t => F t ^ 2) 0 0 (2 * a1 ^ 2) := by
  have := h.mul h
  have e : (fun t => F t ^ 2) = fun t => F t * F t := by funext t; ring
  rw [e]; exact this.val (by ring) (by ring) (by ring)

/-- A plane-wave disturbance of a potential: `base + ε a cos(k n.x + α)`. -/
def wavePot (base : X → ℝ) (ε a k : ℝ) (n : Fin (2 + 1) → ℝ) (α : ℝ) (x : X) : ℝ :=
  base x + ε * a * Real.cos (k * ∑ i, n i * x i + α)

/-- The scalar shift covector `S_i = ε d_i B`, `B = b cos(k n.x + α)`. -/
def waveShift (ε b k : ℝ) (n : Fin (2 + 1) → ℝ) (α : ℝ) (i : Fin (2 + 1)) (x : X) : ℝ :=
  ε * pdi (fun y => b * Real.cos (k * ∑ i, n i * y i + α)) i x

theorem phase_hasFDeriv (k : ℝ) (n : Fin (2 + 1) → ℝ) (α : ℝ) (x : X) :
    HasFDerivAt (fun x : X => k * ∑ i, n i * x i + α)
      (k • ∑ i, n i • (ContinuousLinearMap.proj i : X →L[ℝ] ℝ)) x := by
  have h : HasFDerivAt (fun x : X => ∑ i, n i * x i) (∑ i, n i • (ContinuousLinearMap.proj i : X →L[ℝ] ℝ)) x :=
    HasFDerivAt.fun_sum fun i _ => ((ContinuousLinearMap.proj i : X →L[ℝ] ℝ).hasFDerivAt (x := x)).const_mul (n i)
  exact (h.const_mul k).add_const α

theorem pdi_phase {g : ℝ → ℝ} {g' k : ℝ} {n : Fin (2 + 1) → ℝ} {α : ℝ} {x : X}
    (hg : HasDerivAt g g' (k * ∑ i, n i * x i + α)) (i : Fin (2 + 1)) :
    pdi (fun x => g (k * ∑ i, n i * x i + α)) i x = g' * (k * n i) := by
  have h : HasFDerivAt (fun x => g (k * ∑ i, n i * x i + α)) _ x := hg.comp_hasFDerivAt x (phase_hasFDeriv k n α x)
  unfold ELV1.D3.pdi
  rw [h.fderiv]
  simp [Pi.single_apply]

theorem pdi_wavePot {base : X → ℝ} {x : X} (hb : DifferentiableAt ℝ base x) (ε a k : ℝ) (n : Fin (2 + 1) → ℝ) (α : ℝ)
    (i : Fin (2 + 1)) : pdi (wavePot base ε a k n α) i x
      = pdi base i x - ε * a * (k * n i) * Real.sin (k * ∑ i, n i * x i + α) := by
  have h1 := pdi_phase (n := n) ((Real.hasDerivAt_cos (k * ∑ i, n i * x i + α)).const_mul (ε * a)) i
  have hd : DifferentiableAt ℝ (fun x : X => ε * a * Real.cos (k * ∑ i, n i * x i + α)) x :=
    ((phase_hasFDeriv k n α x).cos.const_mul _).differentiableAt
  have h2 : pdi (wavePot base ε a k n α) i x
      = pdi base i x + pdi (fun x => ε * a * Real.cos (k * ∑ i, n i * x i + α)) i x := by
    unfold ELV1.D3.pdi
    have : HasFDerivAt (wavePot base ε a k n α) _ x := hb.hasFDerivAt.add hd.hasFDerivAt
    rw [this.fderiv]; simp
  rw [h2, h1]; ring

theorem waveShift_eq (ε b k : ℝ) (n : Fin (2 + 1) → ℝ) (α : ℝ) (i : Fin (2 + 1)) (x : X) :
    waveShift ε b k n α i x = ε * (-(b * (k * n i)) * Real.sin (k * ∑ i, n i * x i + α)) := by
  unfold waveShift
  rw [pdi_phase (n := n) ((Real.hasDerivAt_cos (k * ∑ i, n i * x i + α)).const_mul b) i]; ring

theorem pdi_waveShift (ε b k : ℝ) (n : Fin (2 + 1) → ℝ) (α : ℝ) (i j : Fin (2 + 1)) (x : X) :
    pdi (waveShift ε b k n α j) i x = -(ε * b * (k * n i) * (k * n j)) * Real.cos (k * ∑ i, n i * x i + α) := by
  have e : waveShift ε b k n α j = fun x => ε * (-(b * (k * n j)) * Real.sin (k * ∑ i, n i * x i + α)) := by
    funext x; exact waveShift_eq ε b k n α j x
  rw [e, pdi_phase (n := n) (((Real.hasDerivAt_sin (k * ∑ i, n i * x i + α)).const_mul (-(b * (k * n j)))).const_mul ε) i]
  ring

theorem wavePot_contDiff {base : X → ℝ} (hb : ContDiff ℝ 2 base) (ε a k : ℝ) (n : Fin (2 + 1) → ℝ) (α : ℝ) :
    ContDiff ℝ 2 (wavePot base ε a k n α) := by
  unfold wavePot
  refine hb.add (contDiff_const.mul (Real.contDiff_cos.comp ((contDiff_const.mul (ContDiff.sum fun i _ => ?_)).add
    contDiff_const)))
  exact contDiff_const.mul (contDiff_apply ℝ ℝ i)

/-- The action's density for the wave `(z, f, b)` on a static background whose two potentials are both `φ0`, with the
divergence removed. `z, f, b` are functions of time. -/
def waveDens (β l : ℝ) (J : ℝ → ℝ) (φ0 : X → ℝ) (n : Fin (2 + 1) → ℝ) (z f b : ℝ → ℝ) (k α : ℝ) (t : ℝ) (x : X)
    (ε : ℝ) : ℝ :=
  dens β l J (fun τ => wavePot φ0 ε (f τ) k n α) (fun τ => wavePot φ0 ε (z τ) k n α)
      (fun τ => waveShift ε (b τ) k n α) t x
    - divV (bflux (wavePot φ0 ε (f t) k n α) (wavePot φ0 ε (z t) k n α)) x

/-- shorthand: `Σ q_i^2`, `Σ g_i n_i` -/
def sq3 (g : Fin (2 + 1) → ℝ) : ℝ := ∑ i, g i ^ 2
def dot3 (g n : Fin (2 + 1) → ℝ) : ℝ := ∑ i, g i * n i

/-- first-order part of `Q_ij`: `c, s` are cos and sin of the phase -/
def q1 (g n : Fin (2 + 1) → ℝ) (zd b k c s : ℝ) (i j : Fin (2 + 1)) : ℝ :=
  dl i j * (zd * c) - b * k ^ 2 * c * (n i * n j) - b * k * s * (n i * g j + n j * g i - dl i j * dot3 g n)

/-- Second derivative in the amplitude `ε`, at fixed phase. -/
def D2 (β l : ℝ) (J0 J1 J2 : ℝ) (g n : Fin (2 + 1) → ℝ) (z zd f b k c s : ℝ) : ℝ :=
  2 * ((1 - β) * (∑ i, ∑ j, q1 g n zd b k c s i j ^ 2) - (1 + l) * (∑ i, q1 g n zd b k c s i i) ^ 2)
  + (((f - z) * c) ^ 2 * (-2 * sq3 g) + 2 * ((f - z) * c) * (4 * f * k * s * dot3 g n)
      + 2 * (2 * z ^ 2 - 4 * f * z) * k ^ 2 * s ^ 2)
  - 2 * (((f - 3 * z) * c) ^ 2 * J0 + 2 * ((f - 3 * z) * c) * (J1 * (2 * z * c * sq3 g - 2 * f * k * s * dot3 g n))
      + (J2 * (2 * z * c * sq3 g - 2 * f * k * s * dot3 g n) ^ 2
        + J1 * ((2 * z * c) ^ 2 * sq3 g + 2 * (2 * z * c) * (-2 * f * k * s * dot3 g n) + 2 * f ^ 2 * k ^ 2 * s ^ 2)))

theorem Jet2.lin2 {F : ℝ → ℝ} {a b c : ℝ} (h : ∀ t, F t = a + b * t + c * t ^ 2) : Jet2 F a b (2 * c) := by
  have e : F = fun t => a + b * t + c * t ^ 2 := funext h
  rw [e]; exact Jet2.poly a b c


theorem Jet2.congr {F G : ℝ → ℝ} {a0 a1 a2 : ℝ} (h : Jet2 F a0 a1 a2) (e : ∀ t, G t = F t) : Jet2 G a0 a1 a2 := by
  have : G = F := funext e
  rw [this]; exact h

/-- Expansion of `red` along the wave's jets: its second derivative in the amplitude is `D2`. -/
theorem red_wave_jet (β l : ℝ) {J J1 : ℝ → ℝ} {j2 : ℝ} (g n : Fin (2 + 1) → ℝ) (hn : sq3 n = 1)
    (hJ : ∀ᶠ s in 𝓝 (sq3 g), HasDerivAt J (J1 s) s) (hJ1 : HasDerivAt J1 j2 (sq3 g)) (z zd f b k c s : ℝ) :
    ∃ a1, Jet2 (fun ε => red β l J (ε * f * c) (ε * z * c) (ε * zd * c) (fun i => g i - ε * f * (k * n i) * s)
        (fun i => g i - ε * z * (k * n i) * s) (fun i => ε * (-(b * (k * n i)) * s))
        (fun i j => -(ε * b * (k * n i) * (k * n j)) * c))
      (-2 * sq3 g - 2 * J (sq3 g)) a1
      (D2 β l (J (sq3 g)) (J1 (sq3 g)) j2 g n z zd f b k c s) := by
  have hn' : n 0 ^ 2 + (n 1 ^ 2 + n 2 ^ 2) = 1 := by
    rw [← hn]; simp [sq3, Fin.sum_univ_succ]
  have E3 : ∀ q : Fin (2 + 1) → ℝ, ∑ i, q i = q 0 + (q 1 + q 2) := fun q => by simp [Fin.sum_univ_succ]
  have hexp : ∀ w : ℝ, Jet2 (fun ε => Real.exp (w * ε)) 1 w (w ^ 2) := Jet2.exp
  -- the extrinsic-curvature bracket vanishes at zeroth order; its first order is `q1`
  have hQ : ∀ i j, ∃ r, Jet2 (fun ε => Qx (ε * z * c) (ε * zd * c) (fun i => g i - ε * z * (k * n i) * s)
      (fun i => ε * (-(b * (k * n i)) * s)) (fun i j => -(ε * b * (k * n i) * (k * n j)) * c) i j)
      0 (q1 g n zd b k c s i j) r := by
    intro i j
    have h1 : Jet2 (fun ε => zd * c * ε) 0 (zd * c) (2 * 0) := Jet2.lin2 (c := 0) fun t => by ring
    have h2 : Jet2 (fun ε => (-(ε * b * (k * n i) * (k * n j)) * c + -(ε * b * (k * n j) * (k * n i)) * c) / 2
        + ε * (-(b * (k * n i)) * s) * (g j - ε * z * (k * n j) * s)
        + ε * (-(b * (k * n j)) * s) * (g i - ε * z * (k * n i) * s)
        - dl i j * ∑ m, ε * (-(b * (k * n m)) * s) * (g m - ε * z * (k * n m) * s)) 0
        (-(b * k ^ 2 * c * (n i * n j)) - b * k * s * (n i * g j + n j * g i - dl i j * dot3 g n))
        (2 * (2 * b * k ^ 2 * s ^ 2 * z * (n i * n j) - dl i j * (b * k ^ 2 * s ^ 2 * z * sq3 n))) :=
      Jet2.lin2 fun t => by simp only [dot3, sq3, E3]; ring
    have h3 := ((Jet2.const (dl i j)).mul (h1.mul (hexp (-2 * z * c)))).add h2
    refine ⟨_, (h3.congr fun ε => ?_).val (by ring) (by unfold q1; ring) rfl⟩
    unfold Qx
    rw [show -2 * (ε * z * c) = -2 * z * c * ε by ring]
    ring
  choose r hr using hQ
  have hKK := Jet2.sum fun i => Jet2.sum fun j => (hr i j).sq0
  have hTr := (Jet2.sum fun i => hr i i)
  simp only [Finset.sum_const_zero] at hKK hTr
  have hkin := (hexp ((z - f) * c)).mul
    (((Jet2.const (1 - β)).mul hKK).add ((Jet2.const (-(1 + l))).mul hTr.sq0))
  have hcurv := (hexp ((f - z) * c)).mul (Jet2.lin2
    (F := fun ε => 2 * ∑ i, (g i - ε * z * (k * n i) * s) ^ 2
      - 4 * ∑ i, (g i - ε * f * (k * n i) * s) * (g i - ε * z * (k * n i) * s))
    (a := -2 * sq3 g) (b := 4 * f * k * s * dot3 g n) (c := (2 * z ^ 2 - 4 * f * z) * k ^ 2 * s ^ 2 * sq3 n)
    fun t => by simp only [dot3, sq3, E3]; ring)
  have hY := (hexp (2 * z * c)).mul (Jet2.lin2
    (F := fun ε => ∑ i, (g i - ε * f * (k * n i) * s) ^ 2)
    (a := sq3 g) (b := -2 * f * k * s * dot3 g n) (c := f ^ 2 * k ^ 2 * s ^ 2 * sq3 n)
    fun t => by simp only [dot3, sq3, E3]; ring)
  have hY' := hY.val (one_mul _) (b1 := 2 * z * c * sq3 g - 2 * f * k * s * dot3 g n) (by ring)
    (b2 := (2 * z * c) ^ 2 * sq3 g + 2 * (2 * z * c) * (-2 * f * k * s * dot3 g n) + 2 * f ^ 2 * k ^ 2 * s ^ 2)
    (by rw [hn]; ring)
  have hJt := (Jet2.const (-2)).mul ((hexp ((f - 3 * z) * c)).mul (Jet2.comp hJ hJ1 hY'))
  refine ⟨_, (((hkin.add hcurv).add hJt).congr fun ε => ?_).val (by ring) rfl ?_⟩
  · unfold red
    rw [show ε * z * c - ε * f * c = (z - f) * c * ε by ring, show ε * f * c - ε * z * c = (f - z) * c * ε by ring,
      show ε * f * c - 3 * (ε * z * c) = (f - 3 * z) * c * ε by ring, show 2 * (ε * z * c) = 2 * z * c * ε by ring]
    ring
  · unfold D2
    rw [hn]
    simp only [← Finset.mul_sum]
    ring

/-- MUTATED, must fail: `(D2 β l` -> `(2 * D2 β l` -/
theorem red_wave_jet_MUTATE (β l : ℝ) {J J1 : ℝ → ℝ} {j2 : ℝ} (g n : Fin (2 + 1) → ℝ) (hn : sq3 n = 1)
    (hJ : ∀ᶠ s in 𝓝 (sq3 g), HasDerivAt J (J1 s) s) (hJ1 : HasDerivAt J1 j2 (sq3 g)) (z zd f b k c s : ℝ) :
    ∃ a1, Jet2 (fun ε => red β l J (ε * f * c) (ε * z * c) (ε * zd * c) (fun i => g i - ε * f * (k * n i) * s)
        (fun i => g i - ε * z * (k * n i) * s) (fun i => ε * (-(b * (k * n i)) * s))
        (fun i j => -(ε * b * (k * n i) * (k * n j)) * c))
      (-2 * sq3 g - 2 * J (sq3 g)) a1
      (2 * D2 β l (J (sq3 g)) (J1 (sq3 g)) j2 g n z zd f b k c s) := by
  have hn' : n 0 ^ 2 + (n 1 ^ 2 + n 2 ^ 2) = 1 := by
    rw [← hn]; simp [sq3, Fin.sum_univ_succ]
  have E3 : ∀ q : Fin (2 + 1) → ℝ, ∑ i, q i = q 0 + (q 1 + q 2) := fun q => by simp [Fin.sum_univ_succ]
  have hexp : ∀ w : ℝ, Jet2 (fun ε => Real.exp (w * ε)) 1 w (w ^ 2) := Jet2.exp
  -- the extrinsic-curvature bracket vanishes at zeroth order; its first order is `q1`
  have hQ : ∀ i j, ∃ r, Jet2 (fun ε => Qx (ε * z * c) (ε * zd * c) (fun i => g i - ε * z * (k * n i) * s)
      (fun i => ε * (-(b * (k * n i)) * s)) (fun i j => -(ε * b * (k * n i) * (k * n j)) * c) i j)
      0 (q1 g n zd b k c s i j) r := by
    intro i j
    have h1 : Jet2 (fun ε => zd * c * ε) 0 (zd * c) (2 * 0) := Jet2.lin2 (c := 0) fun t => by ring
    have h2 : Jet2 (fun ε => (-(ε * b * (k * n i) * (k * n j)) * c + -(ε * b * (k * n j) * (k * n i)) * c) / 2
        + ε * (-(b * (k * n i)) * s) * (g j - ε * z * (k * n j) * s)
        + ε * (-(b * (k * n j)) * s) * (g i - ε * z * (k * n i) * s)
        - dl i j * ∑ m, ε * (-(b * (k * n m)) * s) * (g m - ε * z * (k * n m) * s)) 0
        (-(b * k ^ 2 * c * (n i * n j)) - b * k * s * (n i * g j + n j * g i - dl i j * dot3 g n))
        (2 * (2 * b * k ^ 2 * s ^ 2 * z * (n i * n j) - dl i j * (b * k ^ 2 * s ^ 2 * z * sq3 n))) :=
      Jet2.lin2 fun t => by simp only [dot3, sq3, E3]; ring
    have h3 := ((Jet2.const (dl i j)).mul (h1.mul (hexp (-2 * z * c)))).add h2
    refine ⟨_, (h3.congr fun ε => ?_).val (by ring) (by unfold q1; ring) rfl⟩
    unfold Qx
    rw [show -2 * (ε * z * c) = -2 * z * c * ε by ring]
    ring
  choose r hr using hQ
  have hKK := Jet2.sum fun i => Jet2.sum fun j => (hr i j).sq0
  have hTr := (Jet2.sum fun i => hr i i)
  simp only [Finset.sum_const_zero] at hKK hTr
  have hkin := (hexp ((z - f) * c)).mul
    (((Jet2.const (1 - β)).mul hKK).add ((Jet2.const (-(1 + l))).mul hTr.sq0))
  have hcurv := (hexp ((f - z) * c)).mul (Jet2.lin2
    (F := fun ε => 2 * ∑ i, (g i - ε * z * (k * n i) * s) ^ 2
      - 4 * ∑ i, (g i - ε * f * (k * n i) * s) * (g i - ε * z * (k * n i) * s))
    (a := -2 * sq3 g) (b := 4 * f * k * s * dot3 g n) (c := (2 * z ^ 2 - 4 * f * z) * k ^ 2 * s ^ 2 * sq3 n)
    fun t => by simp only [dot3, sq3, E3]; ring)
  have hY := (hexp (2 * z * c)).mul (Jet2.lin2
    (F := fun ε => ∑ i, (g i - ε * f * (k * n i) * s) ^ 2)
    (a := sq3 g) (b := -2 * f * k * s * dot3 g n) (c := f ^ 2 * k ^ 2 * s ^ 2 * sq3 n)
    fun t => by simp only [dot3, sq3, E3]; ring)
  have hY' := hY.val (one_mul _) (b1 := 2 * z * c * sq3 g - 2 * f * k * s * dot3 g n) (by ring)
    (b2 := (2 * z * c) ^ 2 * sq3 g + 2 * (2 * z * c) * (-2 * f * k * s * dot3 g n) + 2 * f ^ 2 * k ^ 2 * s ^ 2)
    (by rw [hn]; ring)
  have hJt := (Jet2.const (-2)).mul ((hexp ((f - 3 * z) * c)).mul (Jet2.comp hJ hJ1 hY'))
  refine ⟨_, (((hkin.add hcurv).add hJt).congr fun ε => ?_).val (by ring) rfl ?_⟩
  · unfold red
    rw [show ε * z * c - ε * f * c = (z - f) * c * ε by ring, show ε * f * c - ε * z * c = (f - z) * c * ε by ring,
      show ε * f * c - 3 * (ε * z * c) = (f - 3 * z) * c * ε by ring, show 2 * (ε * z * c) = 2 * z * c * ε by ring]
    ring
  · unfold D2
    rw [hn]
    simp only [← Finset.mul_sum]
    ring

/-- THE WAVE'S SECOND-ORDER COEFFICIENT, FROM THE METRIC. At a point where the background potentials vanish (local
units) and have gradient `g`, the second derivative in the amplitude of the action's density is exactly `D2`. -/
theorem wave_second_order (β l : ℝ) {J J1 : ℝ → ℝ} {j2 : ℝ} {φ0 : X → ℝ} (h0 : ContDiff ℝ 2 φ0) {x : X}
    (hx : φ0 x = 0) (n : Fin (2 + 1) → ℝ) (hn : sq3 n = 1)
    (hJ : ∀ᶠ s in 𝓝 (sq3 fun i => pdi φ0 i x), HasDerivAt J (J1 s) s)
    (hJ1 : HasDerivAt J1 j2 (sq3 fun i => pdi φ0 i x)) {z f b : ℝ → ℝ} {zd t : ℝ} (hz : HasDerivAt z zd t) (k α : ℝ) :
    deriv (deriv (waveDens β l J φ0 n z f b k α t x)) 0
      = D2 β l (J (sq3 fun i => pdi φ0 i x)) (J1 (sq3 fun i => pdi φ0 i x)) j2 (fun i => pdi φ0 i x) n
          (z t) zd (f t) (b t) k (Real.cos (k * ∑ i, n i * x i + α)) (Real.sin (k * ∑ i, n i * x i + α)) := by
  obtain ⟨a1, h⟩ := red_wave_jet β l (fun i => pdi φ0 i x) n hn hJ hJ1 (z t) zd (f t) (b t) k
    (Real.cos (k * ∑ i, n i * x i + α)) (Real.sin (k * ∑ i, n i * x i + α))
  refine (h.congr fun ε => ?_).second.deriv_deriv
  have hd := h0.differentiable (by norm_num)
  have hzt : HasDerivAt (fun τ => wavePot φ0 ε (z τ) k n α x) (ε * zd * Real.cos (k * ∑ i, n i * x i + α)) t := by
    unfold wavePot
    exact ((hz.const_mul ε).mul_const _).const_add _
  unfold waveDens
  rw [density_from_metric β l J (Φ := fun τ => wavePot φ0 ε (f τ) k n α) (Ψ := fun τ => wavePot φ0 ε (z τ) k n α)
    (S := fun τ => waveShift ε (b τ) k n α) ((wavePot_contDiff h0 ε (f t) k n α).differentiable (by norm_num))
    (wavePot_contDiff h0 ε (z t) k n α) hzt]
  simp only [pdi_wavePot (hd x), pdi_waveShift, waveShift_eq]
  rw [add_sub_cancel_left]
  simp only [wavePot, hx, zero_add]

/-- MUTATED, must fail: `= D2 β l` -> `= 2 * D2 β l` -/
theorem wave_second_order_MUTATE (β l : ℝ) {J J1 : ℝ → ℝ} {j2 : ℝ} {φ0 : X → ℝ} (h0 : ContDiff ℝ 2 φ0) {x : X}
    (hx : φ0 x = 0) (n : Fin (2 + 1) → ℝ) (hn : sq3 n = 1)
    (hJ : ∀ᶠ s in 𝓝 (sq3 fun i => pdi φ0 i x), HasDerivAt J (J1 s) s)
    (hJ1 : HasDerivAt J1 j2 (sq3 fun i => pdi φ0 i x)) {z f b : ℝ → ℝ} {zd t : ℝ} (hz : HasDerivAt z zd t) (k α : ℝ) :
    deriv (deriv (waveDens β l J φ0 n z f b k α t x)) 0
      = 2 * D2 β l (J (sq3 fun i => pdi φ0 i x)) (J1 (sq3 fun i => pdi φ0 i x)) j2 (fun i => pdi φ0 i x) n
          (z t) zd (f t) (b t) k (Real.cos (k * ∑ i, n i * x i + α)) (Real.sin (k * ∑ i, n i * x i + α)) := by
  obtain ⟨a1, h⟩ := red_wave_jet β l (fun i => pdi φ0 i x) n hn hJ hJ1 (z t) zd (f t) (b t) k
    (Real.cos (k * ∑ i, n i * x i + α)) (Real.sin (k * ∑ i, n i * x i + α))
  refine (h.congr fun ε => ?_).second.deriv_deriv
  have hd := h0.differentiable (by norm_num)
  have hzt : HasDerivAt (fun τ => wavePot φ0 ε (z τ) k n α x) (ε * zd * Real.cos (k * ∑ i, n i * x i + α)) t := by
    unfold wavePot
    exact ((hz.const_mul ε).mul_const _).const_add _
  unfold waveDens
  rw [density_from_metric β l J (Φ := fun τ => wavePot φ0 ε (f τ) k n α) (Ψ := fun τ => wavePot φ0 ε (z τ) k n α)
    (S := fun τ => waveShift ε (b τ) k n α) ((wavePot_contDiff h0 ε (f t) k n α).differentiable (by norm_num))
    (wavePot_contDiff h0 ε (z t) k n α) hzt]
  simp only [pdi_wavePot (hd x), pdi_waveShift, waveShift_eq]
  rw [add_sub_cancel_left]
  simp only [wavePot, hx, zero_add]

/-- average over the phase of the wave -/
def phaseAvg (F : ℝ → ℝ) : ℝ := (1 / (2 * Real.pi)) * ∫ α in (0:ℝ)..(2 * Real.pi), F α

theorem avg_quad (σ A B C : ℝ) :
    phaseAvg (fun α => A * Real.cos (σ + α) ^ 2 + B * Real.sin (σ + α) ^ 2
      + C * (Real.sin (σ + α) * Real.cos (σ + α))) = (A + B) / 2 := by
  have hp := Real.pi_pos
  set H : ℝ → ℝ := fun α => (A + B) / 2 * α + (A - B) / 2 * (Real.sin (σ + α) * Real.cos (σ + α))
    + C / 2 * Real.sin (σ + α) ^ 2 with hH
  have hd : ∀ α ∈ uIcc (0:ℝ) (2 * Real.pi), HasDerivAt H (A * Real.cos (σ + α) ^ 2 + B * Real.sin (σ + α) ^ 2
      + C * (Real.sin (σ + α) * Real.cos (σ + α))) α := by
    intro α _
    have h1 : HasDerivAt (fun α => σ + α) 1 α := (hasDerivAt_id' α).const_add σ
    have hs := h1.sin
    have hc := h1.cos
    have := (((hasDerivAt_id' α).const_mul ((A + B) / 2)).add ((hs.mul hc).const_mul ((A - B) / 2))).add
      ((hs.pow 2).const_mul (C / 2))
    refine this.congr_deriv ?_
    push_cast
    linear_combination (-(A + B) / 2) * Real.sin_sq_add_cos_sq (σ + α)
  unfold phaseAvg
  rw [intervalIntegral.integral_eq_sub_of_hasDerivAt hd (Continuous.intervalIntegrable (by fun_prop) _ _)]
  have e1 : Real.sin (σ + 2 * Real.pi) = Real.sin σ := Real.sin_add_two_pi σ
  have e2 : Real.cos (σ + 2 * Real.pi) = Real.cos σ := Real.cos_add_two_pi σ
  simp only [hH, e1, e2, add_zero]
  field_simp
  ring

/-- MUTATED, must fail: `(A + B) / 2 :=` -> `(A + B) / 3 :=` -/
theorem avg_quad_MUTATE (σ A B C : ℝ) :
    phaseAvg (fun α => A * Real.cos (σ + α) ^ 2 + B * Real.sin (σ + α) ^ 2
      + C * (Real.sin (σ + α) * Real.cos (σ + α))) = (A + B) / 3 := by
  have hp := Real.pi_pos
  set H : ℝ → ℝ := fun α => (A + B) / 2 * α + (A - B) / 2 * (Real.sin (σ + α) * Real.cos (σ + α))
    + C / 2 * Real.sin (σ + α) ^ 2 with hH
  have hd : ∀ α ∈ uIcc (0:ℝ) (2 * Real.pi), HasDerivAt H (A * Real.cos (σ + α) ^ 2 + B * Real.sin (σ + α) ^ 2
      + C * (Real.sin (σ + α) * Real.cos (σ + α))) α := by
    intro α _
    have h1 : HasDerivAt (fun α => σ + α) 1 α := (hasDerivAt_id' α).const_add σ
    have hs := h1.sin
    have hc := h1.cos
    have := (((hasDerivAt_id' α).const_mul ((A + B) / 2)).add ((hs.mul hc).const_mul ((A - B) / 2))).add
      ((hs.pow 2).const_mul (C / 2))
    refine this.congr_deriv ?_
    push_cast
    linear_combination (-(A + B) / 2) * Real.sin_sq_add_cos_sq (σ + α)
  unfold phaseAvg
  rw [intervalIntegral.integral_eq_sub_of_hasDerivAt hd (Continuous.intervalIntegrable (by fun_prop) _ _)]
  have e1 : Real.sin (σ + 2 * Real.pi) = Real.sin σ := Real.sin_add_two_pi σ
  have e2 : Real.cos (σ + 2 * Real.pi) = Real.cos σ := Real.cos_add_two_pi σ
  simp only [hH, e1, e2, add_zero]
  field_simp
  ring

/-- `A(theta)` in terms of the background gradient and the wave direction. -/
def Adir (J1 J2 : ℝ) (g n : Fin (2 + 1) → ℝ) : ℝ := -2 * (J1 + 2 * J2 * dot3 g n ^ 2)

/-- SHORT-WAVE LIMIT. Phase average of the second-order coefficient, divided by `k^2`, with velocities of order `k`
and shift amplitude of order `1/k`: every term with the background field in it goes away except the one inside
`A(theta)`, and what is left is `Lsw`. -/
theorem D2_limit (β l J0 J1 J2 : ℝ) (g n : Fin (2 + 1) → ℝ) (hn : sq3 n = 1) (σ : ℝ → ℝ) (z v f c : ℝ) :
    Tendsto (fun k => phaseAvg (fun α => D2 β l J0 J1 J2 g n z (k * v) f (c / k) k (Real.cos (σ k + α))
      (Real.sin (σ k + α))) / k ^ 2) atTop (𝓝 (Lsw β l (Adir J1 J2 g n) z v f c)) := by
  have E3 : ∀ q : Fin (2 + 1) → ℝ, ∑ i, q i = q 0 + (q 1 + q 2) := fun q => by simp [Fin.sum_univ_succ]
  have hn' : n 0 ^ 2 + (n 1 ^ 2 + n 2 ^ 2) = 1 := by rw [← hn, sq3, E3]
  -- the shift terms with the background field
  set w : Fin (2 + 1) → Fin (2 + 1) → ℝ := fun i j => n i * g j + n j * g i - dl i j * dot3 g n with hw
  set K0 := (1 - β) * (∑ i, ∑ j, w i j ^ 2) - (1 + l) * (∑ i, w i i) ^ 2 with hK0
  set R := (f - z) ^ 2 * (-2 * sq3 g) + -2 * ((f - 3 * z) ^ 2 * J0 + 2 * (f - 3 * z) * (J1 * (2 * z * sq3 g))
    + (J2 * (2 * z * sq3 g) ^ 2 + J1 * ((2 * z) ^ 2 * sq3 g))) with hR
  have main : ∀ k : ℝ, k ≠ 0 → phaseAvg (fun α => D2 β l J0 J1 J2 g n z (k * v) f (c / k) k (Real.cos (σ k + α))
      (Real.sin (σ k + α))) / k ^ 2 = Lsw β l (Adir J1 J2 g n) z v f c + (c ^ 2 * K0 + R / 2) * (1 / k ^ 2) := by
    intro k hk
    have e : (fun α => D2 β l J0 J1 J2 g n z (k * v) f (c / k) k (Real.cos (σ k + α)) (Real.sin (σ k + α)))
        = fun α => (2 * k ^ 2 * ((1 - β) * (3 * v ^ 2 - 2 * v * c + c ^ 2) - (1 + l) * (3 * v - c) ^ 2) + R)
            * Real.cos (σ k + α) ^ 2
          + (2 * c ^ 2 * K0 + 2 * (2 * z ^ 2 - 4 * f * z) * k ^ 2
              - 2 * (J2 * (2 * f * k * dot3 g n) ^ 2 + 2 * J1 * f ^ 2 * k ^ 2)) * Real.sin (σ k + α) ^ 2
          + (-4 * k * c * ((1 - β) * (∑ i, ∑ j, (dl i j * v - c * (n i * n j)) * w i j)
                - (1 + l) * ((3 * v - c) * ∑ i, w i i))
              + 8 * (f - z) * f * k * dot3 g n
              - 2 * (-4 * (f - 3 * z) * J1 * f * k * dot3 g n - 8 * J2 * z * sq3 g * f * k * dot3 g n
                - 8 * J1 * z * f * k * dot3 g n)) * (Real.sin (σ k + α) * Real.cos (σ k + α)) := by
      funext α
      set C := Real.cos (σ k + α)
      set T := Real.sin (σ k + α)
      have hq : ∀ i j, q1 g n (k * v) (c / k) k C T i j = k * C * (dl i j * v - c * (n i * n j)) - c * T * w i j := by
        intro i j; simp only [q1, hw]; field_simp
      have h1 : ∑ i, (dl i i * v - c * (n i * n i)) = 3 * v - c := by
        rw [E3]; simp only [dl, ite_true]; linear_combination (-c) * hn'
      have h2 : ∑ i, ∑ j, (dl i j * v - c * (n i * n j)) ^ 2 = 3 * v ^ 2 - 2 * v * c + c ^ 2 := by
        have e' : ∑ i, ∑ j, (dl i j * v - c * (n i * n j)) ^ 2 = 3 * v ^ 2
            - 2 * v * c * (n 0 ^ 2 + (n 1 ^ 2 + n 2 ^ 2)) + c ^ 2 * (n 0 ^ 2 + (n 1 ^ 2 + n 2 ^ 2)) ^ 2 := by
          simp [Fin.sum_univ_succ, dl]; ring
        rw [e', hn']; ring
      have h3 : ∑ i, ∑ j, q1 g n (k * v) (c / k) k C T i j ^ 2 = k ^ 2 * C ^ 2 * (3 * v ^ 2 - 2 * v * c + c ^ 2)
          - 2 * k * C * c * T * (∑ i, ∑ j, (dl i j * v - c * (n i * n j)) * w i j)
          + c ^ 2 * T ^ 2 * ∑ i, ∑ j, w i j ^ 2 := by
        rw [← h2]; simp only [hq, E3]; ring
      have h4 : ∑ i, q1 g n (k * v) (c / k) k C T i i = k * C * (3 * v - c) - c * T * ∑ i, w i i := by
        rw [← h1]; simp only [hq, E3]; ring
      unfold D2
      rw [h3, h4, hK0, hR]
      ring
    rw [e, avg_quad]
    unfold Lsw Adir
    field_simp
    ring
  have hlim : Tendsto (fun k : ℝ => Lsw β l (Adir J1 J2 g n) z v f c + (c ^ 2 * K0 + R / 2) * (1 / k ^ 2)) atTop
      (𝓝 (Lsw β l (Adir J1 J2 g n) z v f c + (c ^ 2 * K0 + R / 2) * 0)) := by
    refine tendsto_const_nhds.add (tendsto_const_nhds.mul ?_)
    simpa using tendsto_pow_neg_atTop (𝕜 := ℝ) (n := 2) (by norm_num)
  rw [mul_zero, add_zero] at hlim
  refine hlim.congr' ?_
  filter_upwards [eventually_gt_atTop 0] with k hk
  exact (main k hk.ne').symm

/-- MUTATED, must fail: `g n) z v f c)) :=` -> `g n) z v f (2 * c))) :=` -/
theorem D2_limit_MUTATE (β l J0 J1 J2 : ℝ) (g n : Fin (2 + 1) → ℝ) (hn : sq3 n = 1) (σ : ℝ → ℝ) (z v f c : ℝ) :
    Tendsto (fun k => phaseAvg (fun α => D2 β l J0 J1 J2 g n z (k * v) f (c / k) k (Real.cos (σ k + α))
      (Real.sin (σ k + α))) / k ^ 2) atTop (𝓝 (Lsw β l (Adir J1 J2 g n) z v f (2 * c))) := by
  have E3 : ∀ q : Fin (2 + 1) → ℝ, ∑ i, q i = q 0 + (q 1 + q 2) := fun q => by simp [Fin.sum_univ_succ]
  have hn' : n 0 ^ 2 + (n 1 ^ 2 + n 2 ^ 2) = 1 := by rw [← hn, sq3, E3]
  -- the shift terms with the background field
  set w : Fin (2 + 1) → Fin (2 + 1) → ℝ := fun i j => n i * g j + n j * g i - dl i j * dot3 g n with hw
  set K0 := (1 - β) * (∑ i, ∑ j, w i j ^ 2) - (1 + l) * (∑ i, w i i) ^ 2 with hK0
  set R := (f - z) ^ 2 * (-2 * sq3 g) + -2 * ((f - 3 * z) ^ 2 * J0 + 2 * (f - 3 * z) * (J1 * (2 * z * sq3 g))
    + (J2 * (2 * z * sq3 g) ^ 2 + J1 * ((2 * z) ^ 2 * sq3 g))) with hR
  have main : ∀ k : ℝ, k ≠ 0 → phaseAvg (fun α => D2 β l J0 J1 J2 g n z (k * v) f (c / k) k (Real.cos (σ k + α))
      (Real.sin (σ k + α))) / k ^ 2 = Lsw β l (Adir J1 J2 g n) z v f c + (c ^ 2 * K0 + R / 2) * (1 / k ^ 2) := by
    intro k hk
    have e : (fun α => D2 β l J0 J1 J2 g n z (k * v) f (c / k) k (Real.cos (σ k + α)) (Real.sin (σ k + α)))
        = fun α => (2 * k ^ 2 * ((1 - β) * (3 * v ^ 2 - 2 * v * c + c ^ 2) - (1 + l) * (3 * v - c) ^ 2) + R)
            * Real.cos (σ k + α) ^ 2
          + (2 * c ^ 2 * K0 + 2 * (2 * z ^ 2 - 4 * f * z) * k ^ 2
              - 2 * (J2 * (2 * f * k * dot3 g n) ^ 2 + 2 * J1 * f ^ 2 * k ^ 2)) * Real.sin (σ k + α) ^ 2
          + (-4 * k * c * ((1 - β) * (∑ i, ∑ j, (dl i j * v - c * (n i * n j)) * w i j)
                - (1 + l) * ((3 * v - c) * ∑ i, w i i))
              + 8 * (f - z) * f * k * dot3 g n
              - 2 * (-4 * (f - 3 * z) * J1 * f * k * dot3 g n - 8 * J2 * z * sq3 g * f * k * dot3 g n
                - 8 * J1 * z * f * k * dot3 g n)) * (Real.sin (σ k + α) * Real.cos (σ k + α)) := by
      funext α
      set C := Real.cos (σ k + α)
      set T := Real.sin (σ k + α)
      have hq : ∀ i j, q1 g n (k * v) (c / k) k C T i j = k * C * (dl i j * v - c * (n i * n j)) - c * T * w i j := by
        intro i j; simp only [q1, hw]; field_simp
      have h1 : ∑ i, (dl i i * v - c * (n i * n i)) = 3 * v - c := by
        rw [E3]; simp only [dl, ite_true]; linear_combination (-c) * hn'
      have h2 : ∑ i, ∑ j, (dl i j * v - c * (n i * n j)) ^ 2 = 3 * v ^ 2 - 2 * v * c + c ^ 2 := by
        have e' : ∑ i, ∑ j, (dl i j * v - c * (n i * n j)) ^ 2 = 3 * v ^ 2
            - 2 * v * c * (n 0 ^ 2 + (n 1 ^ 2 + n 2 ^ 2)) + c ^ 2 * (n 0 ^ 2 + (n 1 ^ 2 + n 2 ^ 2)) ^ 2 := by
          simp [Fin.sum_univ_succ, dl]; ring
        rw [e', hn']; ring
      have h3 : ∑ i, ∑ j, q1 g n (k * v) (c / k) k C T i j ^ 2 = k ^ 2 * C ^ 2 * (3 * v ^ 2 - 2 * v * c + c ^ 2)
          - 2 * k * C * c * T * (∑ i, ∑ j, (dl i j * v - c * (n i * n j)) * w i j)
          + c ^ 2 * T ^ 2 * ∑ i, ∑ j, w i j ^ 2 := by
        rw [← h2]; simp only [hq, E3]; ring
      have h4 : ∑ i, q1 g n (k * v) (c / k) k C T i i = k * C * (3 * v - c) - c * T * ∑ i, w i i := by
        rw [← h1]; simp only [hq, E3]; ring
      unfold D2
      rw [h3, h4, hK0, hR]
      ring
    rw [e, avg_quad]
    unfold Lsw Adir
    field_simp
    ring
  have hlim : Tendsto (fun k : ℝ => Lsw β l (Adir J1 J2 g n) z v f c + (c ^ 2 * K0 + R / 2) * (1 / k ^ 2)) atTop
      (𝓝 (Lsw β l (Adir J1 J2 g n) z v f c + (c ^ 2 * K0 + R / 2) * 0)) := by
    refine tendsto_const_nhds.add (tendsto_const_nhds.mul ?_)
    simpa using tendsto_pow_neg_atTop (𝕜 := ℝ) (n := 2) (by norm_num)
  rw [mul_zero, add_zero] at hlim
  refine hlim.congr' ?_
  filter_upwards [eventually_gt_atTop 0] with k hk
  exact (main k hk.ne').symm

/-! ## Part 6. The chain -/

/-- `mu(x) = 1 + J'((a0 x)^2)`: the response read off the action (`static_law`). -/
def muOf (J1 : ℝ → ℝ) (a0 x : ℝ) : ℝ := 1 + J1 ((a0 * x) ^ 2)

theorem muOf_hasDeriv {J1 : ℝ → ℝ} {a0 x j2 : ℝ} (h : HasDerivAt J1 j2 ((a0 * x) ^ 2)) :
    HasDerivAt (muOf J1 a0) (j2 * (2 * a0 ^ 2 * x)) x := by
  have h1 : HasDerivAt (fun x => (a0 * x) ^ 2) (2 * a0 ^ 2 * x) x := by
    have := ((hasDerivAt_id' x).const_mul a0).pow 2
    exact this.congr_deriv (by push_cast; ring)
  exact (h.comp x h1).const_add 1

/-- The coefficient in the wave Lagrangian is `A(theta)` of the pull that the static law defines. -/
theorem Adir_is_Aang {J1 : ℝ → ℝ} {a0 j2 : ℝ} (ha : 0 < a0) {g : Fin (2 + 1) → ℝ} (hg : 0 < sq3 g)
    (h : HasDerivAt J1 j2 (sq3 g)) (n : Fin (2 + 1) → ℝ) :
    Adir (J1 (sq3 g)) j2 g n = Aang (pull (muOf J1 a0) (Real.sqrt (sq3 g) / a0))
      (deriv (pull (muOf J1 a0)) (Real.sqrt (sq3 g) / a0)) (Real.sqrt (sq3 g) / a0) (dot3 g n ^ 2 / sq3 g) := by
  have hs : 0 < Real.sqrt (sq3 g) := Real.sqrt_pos.mpr hg
  have hs2 : Real.sqrt (sq3 g) ^ 2 = sq3 g := Real.sq_sqrt hg.le
  have e : (a0 * (Real.sqrt (sq3 g) / a0)) ^ 2 = sq3 g := by rw [mul_div_cancel₀ _ ha.ne', hs2]
  have h' : HasDerivAt J1 j2 ((a0 * (Real.sqrt (sq3 g) / a0)) ^ 2) := by rw [e]; exact h
  rw [(pull_hasDeriv (muOf_hasDeriv h')).deriv]
  unfold Adir Aang pull
  rw [show muOf J1 a0 (Real.sqrt (sq3 g) / a0) = 1 + J1 (sq3 g) by unfold muOf; rw [e]]
  set r := Real.sqrt (sq3 g)
  rw [← hs2]
  field_simp
  ring

/-- MUTATED, must fail: `(dot3 g n ^ 2 / sq3 g)` -> `(2 * (dot3 g n ^ 2 / sq3 g))` -/
theorem Adir_is_Aang_MUTATE {J1 : ℝ → ℝ} {a0 j2 : ℝ} (ha : 0 < a0) {g : Fin (2 + 1) → ℝ} (hg : 0 < sq3 g)
    (h : HasDerivAt J1 j2 (sq3 g)) (n : Fin (2 + 1) → ℝ) :
    Adir (J1 (sq3 g)) j2 g n = Aang (pull (muOf J1 a0) (Real.sqrt (sq3 g) / a0))
      (deriv (pull (muOf J1 a0)) (Real.sqrt (sq3 g) / a0)) (Real.sqrt (sq3 g) / a0) (2 * (dot3 g n ^ 2 / sq3 g)) := by
  have hs : 0 < Real.sqrt (sq3 g) := Real.sqrt_pos.mpr hg
  have hs2 : Real.sqrt (sq3 g) ^ 2 = sq3 g := Real.sq_sqrt hg.le
  have e : (a0 * (Real.sqrt (sq3 g) / a0)) ^ 2 = sq3 g := by rw [mul_div_cancel₀ _ ha.ne', hs2]
  have h' : HasDerivAt J1 j2 ((a0 * (Real.sqrt (sq3 g) / a0)) ^ 2) := by rw [e]; exact h
  rw [(pull_hasDeriv (muOf_hasDeriv h')).deriv]
  unfold Adir Aang pull
  rw [show muOf J1 a0 (Real.sqrt (sq3 g) / a0) = 1 + J1 (sq3 g) by unfold muOf; rw [e]]
  set r := Real.sqrt (sq3 g)
  rw [← hs2]
  field_simp
  ring

/-- SHORT-WAVE LIMIT OF THE ACTION, from the metric: see `D2_limit`. The wave has curvature amplitude `z`, velocity
`k v`, lapse amplitude `f` and shift amplitude `c/k`, on a static background with gradient `g = grad φ0(x)`. -/
theorem shortwave_limit (β l : ℝ) {J J1 : ℝ → ℝ} {a0 : ℝ} (ha : 0 < a0) {φ0 : X → ℝ} (h0 : ContDiff ℝ 2 φ0) {x : X}
    (hx : φ0 x = 0) (hg : 0 < gsq φ0 x) (hJ : ∀ s, 0 < s → HasDerivAt J (J1 s) s)
    (hJ1 : DifferentiableAt ℝ J1 (gsq φ0 x)) (n : Fin (2 + 1) → ℝ) (hn : sq3 n = 1) (z v f c : ℝ) :
    Tendsto (fun k => phaseAvg (fun α => deriv (deriv (waveDens β l J φ0 n (fun τ => z + k * v * τ) (fun _ => f)
        (fun _ => c / k) k α 0 x)) 0) / k ^ 2) atTop
      (𝓝 (Lsw β l (Aang (pull (muOf J1 a0) (Real.sqrt (gsq φ0 x) / a0))
        (deriv (pull (muOf J1 a0)) (Real.sqrt (gsq φ0 x) / a0)) (Real.sqrt (gsq φ0 x) / a0)
        (dot3 (fun i => pdi φ0 i x) n ^ 2 / gsq φ0 x)) z v f c)) := by
  have hJ1' : HasDerivAt J1 (deriv J1 (gsq φ0 x)) (sq3 fun i => pdi φ0 i x) := hJ1.hasDerivAt
  have hA := Adir_is_Aang ha (g := fun i => pdi φ0 i x) hg hJ1' n
  have hz : ∀ k : ℝ, HasDerivAt (fun τ => z + k * v * τ) (k * v) 0 := fun k => by
    simpa using ((hasDerivAt_id' (0:ℝ)).const_mul (k * v)).const_add z
  have hlim := D2_limit β l (J (gsq φ0 x)) (J1 (gsq φ0 x)) (deriv J1 (gsq φ0 x)) (fun i => pdi φ0 i x) n hn
    (fun k => k * ∑ i, n i * x i) z v f c
  have e : ∀ k α : ℝ, deriv (deriv (waveDens β l J φ0 n (fun τ => z + k * v * τ) (fun _ => f) (fun _ => c / k) k α 0 x)) 0
      = D2 β l (J (gsq φ0 x)) (J1 (gsq φ0 x)) (deriv J1 (gsq φ0 x)) (fun i => pdi φ0 i x) n z (k * v) f (c / k) k
        (Real.cos (k * ∑ i, n i * x i + α)) (Real.sin (k * ∑ i, n i * x i + α)) := fun k α => by
    have := wave_second_order β l h0 hx n hn ((lt_mem_nhds hg).mono fun s hs => hJ s hs) hJ1' (f := fun _ => f)
      (b := fun _ => c / k) (hz k) k α
    simp only [mul_zero, add_zero] at this
    exact this
  simp only [e]
  change Tendsto _ _ (𝓝 (Lsw β l (Aang _ _ _ _) z v f c))
  rw [show Adir (J1 (gsq φ0 x)) (deriv J1 (gsq φ0 x)) (fun i => pdi φ0 i x) n = _ from hA] at hlim
  exact hlim

/-- MUTATED, must fail: `z v f c)) := by` -> `z v f (2 * c))) := by` -/
theorem shortwave_limit_MUTATE (β l : ℝ) {J J1 : ℝ → ℝ} {a0 : ℝ} (ha : 0 < a0) {φ0 : X → ℝ} (h0 : ContDiff ℝ 2 φ0) {x : X}
    (hx : φ0 x = 0) (hg : 0 < gsq φ0 x) (hJ : ∀ s, 0 < s → HasDerivAt J (J1 s) s)
    (hJ1 : DifferentiableAt ℝ J1 (gsq φ0 x)) (n : Fin (2 + 1) → ℝ) (hn : sq3 n = 1) (z v f c : ℝ) :
    Tendsto (fun k => phaseAvg (fun α => deriv (deriv (waveDens β l J φ0 n (fun τ => z + k * v * τ) (fun _ => f)
        (fun _ => c / k) k α 0 x)) 0) / k ^ 2) atTop
      (𝓝 (Lsw β l (Aang (pull (muOf J1 a0) (Real.sqrt (gsq φ0 x) / a0))
        (deriv (pull (muOf J1 a0)) (Real.sqrt (gsq φ0 x) / a0)) (Real.sqrt (gsq φ0 x) / a0)
        (dot3 (fun i => pdi φ0 i x) n ^ 2 / gsq φ0 x)) z v f (2 * c))) := by
  have hJ1' : HasDerivAt J1 (deriv J1 (gsq φ0 x)) (sq3 fun i => pdi φ0 i x) := hJ1.hasDerivAt
  have hA := Adir_is_Aang ha (g := fun i => pdi φ0 i x) hg hJ1' n
  have hz : ∀ k : ℝ, HasDerivAt (fun τ => z + k * v * τ) (k * v) 0 := fun k => by
    simpa using ((hasDerivAt_id' (0:ℝ)).const_mul (k * v)).const_add z
  have hlim := D2_limit β l (J (gsq φ0 x)) (J1 (gsq φ0 x)) (deriv J1 (gsq φ0 x)) (fun i => pdi φ0 i x) n hn
    (fun k => k * ∑ i, n i * x i) z v f c
  have e : ∀ k α : ℝ, deriv (deriv (waveDens β l J φ0 n (fun τ => z + k * v * τ) (fun _ => f) (fun _ => c / k) k α 0 x)) 0
      = D2 β l (J (gsq φ0 x)) (J1 (gsq φ0 x)) (deriv J1 (gsq φ0 x)) (fun i => pdi φ0 i x) n z (k * v) f (c / k) k
        (Real.cos (k * ∑ i, n i * x i + α)) (Real.sin (k * ∑ i, n i * x i + α)) := fun k α => by
    have := wave_second_order β l h0 hx n hn ((lt_mem_nhds hg).mono fun s hs => hJ s hs) hJ1' (f := fun _ => f)
      (b := fun _ => c / k) (hz k) k α
    simp only [mul_zero, add_zero] at this
    exact this
  simp only [e]
  change Tendsto _ _ (𝓝 (Lsw β l (Aang _ _ _ _) z v f c))
  rw [show Adir (J1 (gsq φ0 x)) (deriv J1 (gsq φ0 x)) (fun i => pdi φ0 i x) n = _ from hA] at hlim
  exact hlim

/-- every angle to a nonzero vector is reached by some unit direction -/
theorem direction_exists {g : Fin (2 + 1) → ℝ} (hg : 0 < sq3 g) {C : ℝ} (hC : C ∈ Icc (0:ℝ) 1) :
    ∃ n, sq3 n = 1 ∧ dot3 g n ^ 2 / sq3 g = C := by
  have E3 : ∀ q : Fin (2 + 1) → ℝ, ∑ i, q i = q 0 + (q 1 + q 2) := fun q => by simp [Fin.sum_univ_succ]
  have c1 : Real.sqrt C ^ 2 = C := Real.sq_sqrt hC.1
  have c2 : Real.sqrt (1 - C) ^ 2 = 1 - C := Real.sq_sqrt (by linarith [hC.2])
  have hG : sq3 g = g 0 ^ 2 + (g 1 ^ 2 + g 2 ^ 2) := by rw [sq3, E3]
  -- a unit vector orthogonal to g
  obtain ⟨u, hu, hgu⟩ : ∃ u, sq3 u = 1 ∧ dot3 g u = 0 := by
    by_cases h : g 0 ^ 2 + g 1 ^ 2 = 0
    · have h0 : g 0 = 0 := by nlinarith [sq_nonneg (g 0), sq_nonneg (g 1)]
      refine ⟨![1, 0, 0], ?_, ?_⟩
      · rw [sq3, E3]; simp
      · rw [dot3, E3]; simp [h0]
    · have hp : 0 < g 0 ^ 2 + g 1 ^ 2 := lt_of_le_of_ne (by positivity) (Ne.symm h)
      have hr := Real.sqrt_pos.mpr hp
      have hr2 : Real.sqrt (g 0 ^ 2 + g 1 ^ 2) ^ 2 = g 0 ^ 2 + g 1 ^ 2 := Real.sq_sqrt hp.le
      refine ⟨![-(g 1) / Real.sqrt (g 0 ^ 2 + g 1 ^ 2), g 0 / Real.sqrt (g 0 ^ 2 + g 1 ^ 2), 0], ?_, ?_⟩
      · rw [sq3, E3]
        simp only [Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val]
        rw [div_pow, div_pow, hr2]; field_simp; ring
      · rw [dot3, E3]
        simp only [Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val]
        field_simp; ring
  have hs := Real.sqrt_pos.mpr hg
  have hs2 : Real.sqrt (sq3 g) ^ 2 = sq3 g := Real.sq_sqrt hg.le
  set r := Real.sqrt (sq3 g)
  have hu' : u 0 ^ 2 + (u 1 ^ 2 + u 2 ^ 2) = 1 := by rw [← hu, sq3, E3]
  have hgu' : g 0 * u 0 + (g 1 * u 1 + g 2 * u 2) = 0 := by rw [← hgu, dot3, E3]
  have hG' : g 0 ^ 2 + (g 1 ^ 2 + g 2 ^ 2) = r ^ 2 := by rw [hs2, hG]
  refine ⟨fun i => Real.sqrt C / r * g i + Real.sqrt (1 - C) * u i, ?_, ?_⟩
  · have hq : (Real.sqrt C / r) ^ 2 * r ^ 2 = C := by rw [div_pow, c1]; field_simp
    rw [sq3, E3]
    linear_combination (Real.sqrt C / r) ^ 2 * hG' + 2 * (Real.sqrt C / r) * Real.sqrt (1 - C) * hgu'
      + Real.sqrt (1 - C) ^ 2 * hu' + hq + c2
  · have hd : dot3 g (fun i => Real.sqrt C / r * g i + Real.sqrt (1 - C) * u i) = Real.sqrt C * r := by
      rw [dot3, E3]
      have hq : Real.sqrt C / r * r ^ 2 = Real.sqrt C * r := by field_simp
      linear_combination (Real.sqrt C / r) * hG' + Real.sqrt (1 - C) * hgu' + hq
    rw [hd, mul_pow, c1, hs2]; field_simp

/-- MUTATED, must fail: `/ sq3 g = C` -> `/ sq3 g = C + 1` -/
theorem direction_exists_MUTATE {g : Fin (2 + 1) → ℝ} (hg : 0 < sq3 g) {C : ℝ} (hC : C ∈ Icc (0:ℝ) 1) :
    ∃ n, sq3 n = 1 ∧ dot3 g n ^ 2 / sq3 g = C + 1 := by
  have E3 : ∀ q : Fin (2 + 1) → ℝ, ∑ i, q i = q 0 + (q 1 + q 2) := fun q => by simp [Fin.sum_univ_succ]
  have c1 : Real.sqrt C ^ 2 = C := Real.sq_sqrt hC.1
  have c2 : Real.sqrt (1 - C) ^ 2 = 1 - C := Real.sq_sqrt (by linarith [hC.2])
  have hG : sq3 g = g 0 ^ 2 + (g 1 ^ 2 + g 2 ^ 2) := by rw [sq3, E3]
  -- a unit vector orthogonal to g
  obtain ⟨u, hu, hgu⟩ : ∃ u, sq3 u = 1 ∧ dot3 g u = 0 := by
    by_cases h : g 0 ^ 2 + g 1 ^ 2 = 0
    · have h0 : g 0 = 0 := by nlinarith [sq_nonneg (g 0), sq_nonneg (g 1)]
      refine ⟨![1, 0, 0], ?_, ?_⟩
      · rw [sq3, E3]; simp
      · rw [dot3, E3]; simp [h0]
    · have hp : 0 < g 0 ^ 2 + g 1 ^ 2 := lt_of_le_of_ne (by positivity) (Ne.symm h)
      have hr := Real.sqrt_pos.mpr hp
      have hr2 : Real.sqrt (g 0 ^ 2 + g 1 ^ 2) ^ 2 = g 0 ^ 2 + g 1 ^ 2 := Real.sq_sqrt hp.le
      refine ⟨![-(g 1) / Real.sqrt (g 0 ^ 2 + g 1 ^ 2), g 0 / Real.sqrt (g 0 ^ 2 + g 1 ^ 2), 0], ?_, ?_⟩
      · rw [sq3, E3]
        simp only [Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val]
        rw [div_pow, div_pow, hr2]; field_simp; ring
      · rw [dot3, E3]
        simp only [Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val]
        field_simp; ring
  have hs := Real.sqrt_pos.mpr hg
  have hs2 : Real.sqrt (sq3 g) ^ 2 = sq3 g := Real.sq_sqrt hg.le
  set r := Real.sqrt (sq3 g)
  have hu' : u 0 ^ 2 + (u 1 ^ 2 + u 2 ^ 2) = 1 := by rw [← hu, sq3, E3]
  have hgu' : g 0 * u 0 + (g 1 * u 1 + g 2 * u 2) = 0 := by rw [← hgu, dot3, E3]
  have hG' : g 0 ^ 2 + (g 1 ^ 2 + g 2 ^ 2) = r ^ 2 := by rw [hs2, hG]
  refine ⟨fun i => Real.sqrt C / r * g i + Real.sqrt (1 - C) * u i, ?_, ?_⟩
  · have hq : (Real.sqrt C / r) ^ 2 * r ^ 2 = C := by rw [div_pow, c1]; field_simp
    rw [sq3, E3]
    linear_combination (Real.sqrt C / r) ^ 2 * hG' + 2 * (Real.sqrt C / r) * Real.sqrt (1 - C) * hgu'
      + Real.sqrt (1 - C) ^ 2 * hu' + hq + c2
  · have hd : dot3 g (fun i => Real.sqrt C / r * g i + Real.sqrt (1 - C) * u i) = Real.sqrt C * r := by
      rw [dot3, E3]
      have hq : Real.sqrt C / r * r ^ 2 = Real.sqrt C * r := by field_simp
      linear_combination (Real.sqrt C / r) * hG' + Real.sqrt (1 - C) * hgu' + hq
    rw [hd, mul_pow, c1, hs2]; field_simp

/-- `cos^2` lies between 0 and 1 -/
theorem cos_sq_range {g n : Fin (2 + 1) → ℝ} (hg : 0 < sq3 g) (hn : sq3 n = 1) :
    dot3 g n ^ 2 / sq3 g ∈ Icc (0:ℝ) 1 := by
  refine ⟨by positivity, ?_⟩
  rw [div_le_one hg]
  have := Finset.sum_mul_sq_le_sq_mul_sq Finset.univ g n
  unfold sq3 dot3 at *
  rw [hn, mul_one] at this; exact this

/-- NAMED PREMISE: `Lag n` is the short-wave limit (second order in the amplitude, averaged over the phase, divided by
`k^2`) of the action's density for a scalar plane wave in the direction `n` on the background `φ0` at the point `x`. -/
def ShortWaveLagrangian (β l : ℝ) (J : ℝ → ℝ) (φ0 : X → ℝ) (x : X)
    (Lag : (Fin (2 + 1) → ℝ) → ℝ → ℝ → ℝ → ℝ → ℝ) : Prop :=
  ∀ n, sq3 n = 1 → ∀ z v f c, Tendsto (fun k => phaseAvg (fun α => deriv (deriv (waveDens β l J φ0 n
    (fun τ => z + k * v * τ) (fun _ => f) (fun _ => c / k) k α 0 x)) 0) / k ^ 2) atTop (𝓝 (Lag n z v f c))

/-- THE CHAIN, waves only. (i) the Lagrangian is `Lsw` with `A(theta)` of the static pull; (ii) where the pull is
positive and falling, waves grow at any rate asked for, for either sign of `Z`; (iii) where `Z > 0`,
`0 < mu < 1` and `0 < (x mu)' < 1`, every wave in every direction stays bounded. -/
theorem wave_chain {β l : ℝ} {J J1 : ℝ → ℝ} {a0 : ℝ} (ha : 0 < a0) (hbl : β + l ≠ 0) (hZ : Zc β l ≠ 0)
    (hJ : ∀ s, 0 < s → HasDerivAt J (J1 s) s) {φ0 : X → ℝ} (h0 : ContDiff ℝ 2 φ0) {x : X} (hx : φ0 x = 0)
    (hg : 0 < gsq φ0 x) (hJ1 : DifferentiableAt ℝ J1 (gsq φ0 x))
    {Lag : (Fin (2 + 1) → ℝ) → ℝ → ℝ → ℝ → ℝ → ℝ} (hLag : ShortWaveLagrangian β l J φ0 x Lag)
    {xa : ℝ} (hxa : xa = Real.sqrt (gsq φ0 x) / a0) :
    (∀ n, sq3 n = 1 → Lag n = Lsw β l (Aang (pull (muOf J1 a0) xa) (deriv (pull (muOf J1 a0)) xa) xa
      (dot3 (fun i => pdi φ0 i x) n ^ 2 / gsq φ0 x))) ∧
    (0 < pull (muOf J1 a0) xa → deriv (pull (muOf J1 a0)) xa < 0 →
      ∀ R : ℝ, ∃ n, sq3 n = 1 ∧ ∀ k, 0 < k → ∃ g, R * k < g ∧ 0 < g ∧ GrowsAt (Mk (Lag n) k) g) ∧
    (0 < Zc β l → 0 < muOf J1 a0 xa → muOf J1 a0 xa < 1 → 0 < deriv (pull (muOf J1 a0)) xa →
      deriv (pull (muOf J1 a0)) xa < 1 →
      ∀ n, sq3 n = 1 → ∀ k, k ≠ 0 → ∀ z z1 f b, ELsys (Mk (Lag n) k) z z1 f b → ∃ M, ∀ t, |z t| ≤ M) := by
  have hxa0 : 0 < xa := by rw [hxa]; exact div_pos (Real.sqrt_pos.mpr hg) ha
  have h1 : ∀ n, sq3 n = 1 → Lag n = Lsw β l (Aang (pull (muOf J1 a0) xa) (deriv (pull (muOf J1 a0)) xa) xa
      (dot3 (fun i => pdi φ0 i x) n ^ 2 / gsq φ0 x)) := by
    intro n hn
    funext z v f c
    rw [hxa]
    exact tendsto_nhds_unique (hLag n hn z v f c) (shortwave_limit β l ha h0 hx hg hJ hJ1 n hn z v f c)
  refine ⟨h1, fun hP hD R => ?_, fun hZp hm0 hm1 hd0 hd1 n hn k hk z z1 f b h => ?_⟩
  · obtain ⟨C, hC, H⟩ := falling_pull_unstable hbl hZ hxa0 hP hD R
    obtain ⟨n, hn, hCn⟩ := direction_exists (g := fun i => pdi φ0 i x) hg ⟨hC.1.le, hC.2.le⟩
    refine ⟨n, hn, fun k hk => ?_⟩
    rw [h1 n hn, show dot3 (fun i => pdi φ0 i x) n ^ 2 / gsq φ0 x = C from hCn]
    exact H k hk
  · rw [h1 n hn] at h
    have hC := cos_sq_range (g := fun i => pdi φ0 i x) hg hn
    change dot3 (fun i => pdi φ0 i x) n ^ 2 / gsq φ0 x ∈ _ at hC
    set C := dot3 (fun i => pdi φ0 i x) n ^ 2 / gsq φ0 x
    set D := deriv (pull (muOf J1 a0)) xa
    have hp : pull (muOf J1 a0) xa / xa = 1 - muOf J1 a0 xa := by unfold pull; field_simp
    have hA : Aang (pull (muOf J1 a0) xa) D xa C = 2 * ((1 - muOf J1 a0 xa) * (1 - C) + D * C) := by
      unfold Aang; rw [hp]
    have a1 : 0 < Aang (pull (muOf J1 a0) xa) D xa C := by
      rw [hA]
      rcases eq_or_lt_of_le hC.1 with h' | h'
      · rw [← h']; linarith
      · nlinarith [mul_pos hd0 h', mul_nonneg (by linarith : 0 ≤ 1 - muOf J1 a0 xa) (by linarith [hC.2] : 0 ≤ 1 - C)]
    have a2 : Aang (pull (muOf J1 a0) xa) D xa C < 2 := by
      rw [hA]
      rcases eq_or_lt_of_le hC.1 with h' | h'
      · rw [← h']; linarith
      · nlinarith [mul_pos (by linarith : 0 < 1 - D) h', mul_nonneg hm0.le (by linarith [hC.2] : 0 ≤ 1 - C)]
    obtain ⟨M, hM⟩ := all_bounded hbl a1.ne' hk (div_pos (div_pos (by linarith) a1) hZp) h
    exact ⟨M, fun t => (hM t).1⟩

/-- MUTATED, must fail: `xa < 0 →` -> `xa < 1 →` -/
theorem wave_chain_MUTATE {β l : ℝ} {J J1 : ℝ → ℝ} {a0 : ℝ} (ha : 0 < a0) (hbl : β + l ≠ 0) (hZ : Zc β l ≠ 0)
    (hJ : ∀ s, 0 < s → HasDerivAt J (J1 s) s) {φ0 : X → ℝ} (h0 : ContDiff ℝ 2 φ0) {x : X} (hx : φ0 x = 0)
    (hg : 0 < gsq φ0 x) (hJ1 : DifferentiableAt ℝ J1 (gsq φ0 x))
    {Lag : (Fin (2 + 1) → ℝ) → ℝ → ℝ → ℝ → ℝ → ℝ} (hLag : ShortWaveLagrangian β l J φ0 x Lag)
    {xa : ℝ} (hxa : xa = Real.sqrt (gsq φ0 x) / a0) :
    (∀ n, sq3 n = 1 → Lag n = Lsw β l (Aang (pull (muOf J1 a0) xa) (deriv (pull (muOf J1 a0)) xa) xa
      (dot3 (fun i => pdi φ0 i x) n ^ 2 / gsq φ0 x))) ∧
    (0 < pull (muOf J1 a0) xa → deriv (pull (muOf J1 a0)) xa < 1 →
      ∀ R : ℝ, ∃ n, sq3 n = 1 ∧ ∀ k, 0 < k → ∃ g, R * k < g ∧ 0 < g ∧ GrowsAt (Mk (Lag n) k) g) ∧
    (0 < Zc β l → 0 < muOf J1 a0 xa → muOf J1 a0 xa < 1 → 0 < deriv (pull (muOf J1 a0)) xa →
      deriv (pull (muOf J1 a0)) xa < 1 →
      ∀ n, sq3 n = 1 → ∀ k, k ≠ 0 → ∀ z z1 f b, ELsys (Mk (Lag n) k) z z1 f b → ∃ M, ∀ t, |z t| ≤ M) := by
  have hxa0 : 0 < xa := by rw [hxa]; exact div_pos (Real.sqrt_pos.mpr hg) ha
  have h1 : ∀ n, sq3 n = 1 → Lag n = Lsw β l (Aang (pull (muOf J1 a0) xa) (deriv (pull (muOf J1 a0)) xa) xa
      (dot3 (fun i => pdi φ0 i x) n ^ 2 / gsq φ0 x)) := by
    intro n hn
    funext z v f c
    rw [hxa]
    exact tendsto_nhds_unique (hLag n hn z v f c) (shortwave_limit β l ha h0 hx hg hJ hJ1 n hn z v f c)
  refine ⟨h1, fun hP hD R => ?_, fun hZp hm0 hm1 hd0 hd1 n hn k hk z z1 f b h => ?_⟩
  · obtain ⟨C, hC, H⟩ := falling_pull_unstable hbl hZ hxa0 hP hD R
    obtain ⟨n, hn, hCn⟩ := direction_exists (g := fun i => pdi φ0 i x) hg ⟨hC.1.le, hC.2.le⟩
    refine ⟨n, hn, fun k hk => ?_⟩
    rw [h1 n hn, show dot3 (fun i => pdi φ0 i x) n ^ 2 / gsq φ0 x = C from hCn]
    exact H k hk
  · rw [h1 n hn] at h
    have hC := cos_sq_range (g := fun i => pdi φ0 i x) hg hn
    change dot3 (fun i => pdi φ0 i x) n ^ 2 / gsq φ0 x ∈ _ at hC
    set C := dot3 (fun i => pdi φ0 i x) n ^ 2 / gsq φ0 x
    set D := deriv (pull (muOf J1 a0)) xa
    have hp : pull (muOf J1 a0) xa / xa = 1 - muOf J1 a0 xa := by unfold pull; field_simp
    have hA : Aang (pull (muOf J1 a0) xa) D xa C = 2 * ((1 - muOf J1 a0 xa) * (1 - C) + D * C) := by
      unfold Aang; rw [hp]
    have a1 : 0 < Aang (pull (muOf J1 a0) xa) D xa C := by
      rw [hA]
      rcases eq_or_lt_of_le hC.1 with h' | h'
      · rw [← h']; linarith
      · nlinarith [mul_pos hd0 h', mul_nonneg (by linarith : 0 ≤ 1 - muOf J1 a0 xa) (by linarith [hC.2] : 0 ≤ 1 - C)]
    have a2 : Aang (pull (muOf J1 a0) xa) D xa C < 2 := by
      rw [hA]
      rcases eq_or_lt_of_le hC.1 with h' | h'
      · rw [← h']; linarith
      · nlinarith [mul_pos (by linarith : 0 < 1 - D) h', mul_nonneg hm0.le (by linarith [hC.2] : 0 ≤ 1 - C)]
    obtain ⟨M, hM⟩ := all_bounded hbl a1.ne' hk (div_pos (div_pos (by linarith) a1) hZp) h
    exact ⟨M, fun t => (hM t).1⟩

/-- TOP THEOREM. From the action to the static law and to the fate of short waves.
Premises, all visible: `J` with continuous slope `J1`, twice differentiable at the background value; `a0 > 0`;
`beta + lambda ≠ 0`, `Z ≠ 0`; a region `U` with matter `ρ`, in which the two potentials (both `φ0`, `C^2`) are
stationary for the static action; a point of `U` where `grad φ0 ≠ 0` and, by choice of units, `φ0 = 0`; the premise
`ShortWaveLagrangian`; and, as meaning of the words, that short waves obey the Euler-Lagrange equations of `Lag`.
Conclusions: the law `div[mu(|grad φ0|/a0) grad φ0] = 4 pi G ρ` in `U` with `mu = 1 + J'`; and at the point, with
`p = x (1 - mu)`: if `p > 0` and `p' < 0`, for every `R` there is a direction in which a wave of every wavenumber `k`
grows faster than `exp(R k t)`; if `Z > 0`, `0 < mu < 1`, `0 < p' < 1`, every wave stays bounded. -/
theorem action_to_stability {β l : ℝ} {J J1 : ℝ → ℝ} {a0 G : ℝ} (ha : 0 < a0) (hbl : β + l ≠ 0) (hZ : Zc β l ≠ 0)
    (hJ : ∀ s, HasDerivAt J (J1 s) s) (hJ1c : Continuous J1)
    {U : Set X} (hU : IsOpen U) (hUb : Bornology.IsBounded U) {ρ φ0 : X → ℝ} (hρ : ContinuousOn ρ (closure U))
    (h0 : ContDiff ℝ 2 φ0) (hfl : ∀ i, ContDiffOn ℝ 1 (fun x => J1 (gsq φ0 x) * pdi φ0 i x) U)
    (hstat : StationaryBoth J G ρ U φ0 φ0)
    {x : X} (_hxU : x ∈ U) (hx : φ0 x = 0) (hg : 0 < gsq φ0 x) (hJ1 : DifferentiableAt ℝ J1 (gsq φ0 x))
    {Lag : (Fin (2 + 1) → ℝ) → ℝ → ℝ → ℝ → ℝ → ℝ} (hLag : ShortWaveLagrangian β l J φ0 x Lag)
    {xa : ℝ} (hxa : xa = Real.sqrt (gsq φ0 x) / a0) :
    (∀ y ∈ U, divV (fun i y => muOf J1 a0 (Real.sqrt (gsq φ0 y) / a0) * pdi φ0 i y) y = 4 * Real.pi * G * ρ y) ∧
    (0 < pull (muOf J1 a0) xa → deriv (pull (muOf J1 a0)) xa < 0 →
      ∀ R : ℝ, ∃ n, sq3 n = 1 ∧ ∀ k, 0 < k → ∃ g, R * k < g ∧ 0 < g ∧ GrowsAt (Mk (Lag n) k) g) ∧
    (0 < Zc β l → 0 < muOf J1 a0 xa → muOf J1 a0 xa < 1 → 0 < deriv (pull (muOf J1 a0)) xa →
      deriv (pull (muOf J1 a0)) xa < 1 →
      ∀ n, sq3 n = 1 → ∀ k, k ≠ 0 → ∀ z z1 f b, ELsys (Mk (Lag n) k) z z1 f b → ∃ M, ∀ t, |z t| ≤ M) := by
  refine ⟨?_, (wave_chain ha hbl hZ (fun s _ => hJ s) h0 hx hg hJ1 hLag hxa).2⟩
  intro y hy
  rw [← ((static_law hU hUb hJ hJ1c hρ h0 h0 hfl).mp hstat).2 y hy]
  congr 1; funext i w
  have hn : 0 ≤ gsq φ0 w := ELV1.D3.gsq_nonneg φ0 w
  unfold muOf
  rw [mul_div_cancel₀ _ ha.ne', Real.sq_sqrt hn]

/-- MUTATED, must fail: `= 4 * Real.pi * G` -> `= 8 * Real.pi * G` -/
theorem action_to_stability_MUTATE {β l : ℝ} {J J1 : ℝ → ℝ} {a0 G : ℝ} (ha : 0 < a0) (hbl : β + l ≠ 0) (hZ : Zc β l ≠ 0)
    (hJ : ∀ s, HasDerivAt J (J1 s) s) (hJ1c : Continuous J1)
    {U : Set X} (hU : IsOpen U) (hUb : Bornology.IsBounded U) {ρ φ0 : X → ℝ} (hρ : ContinuousOn ρ (closure U))
    (h0 : ContDiff ℝ 2 φ0) (hfl : ∀ i, ContDiffOn ℝ 1 (fun x => J1 (gsq φ0 x) * pdi φ0 i x) U)
    (hstat : StationaryBoth J G ρ U φ0 φ0)
    {x : X} (_hxU : x ∈ U) (hx : φ0 x = 0) (hg : 0 < gsq φ0 x) (hJ1 : DifferentiableAt ℝ J1 (gsq φ0 x))
    {Lag : (Fin (2 + 1) → ℝ) → ℝ → ℝ → ℝ → ℝ → ℝ} (hLag : ShortWaveLagrangian β l J φ0 x Lag)
    {xa : ℝ} (hxa : xa = Real.sqrt (gsq φ0 x) / a0) :
    (∀ y ∈ U, divV (fun i y => muOf J1 a0 (Real.sqrt (gsq φ0 y) / a0) * pdi φ0 i y) y = 8 * Real.pi * G * ρ y) ∧
    (0 < pull (muOf J1 a0) xa → deriv (pull (muOf J1 a0)) xa < 0 →
      ∀ R : ℝ, ∃ n, sq3 n = 1 ∧ ∀ k, 0 < k → ∃ g, R * k < g ∧ 0 < g ∧ GrowsAt (Mk (Lag n) k) g) ∧
    (0 < Zc β l → 0 < muOf J1 a0 xa → muOf J1 a0 xa < 1 → 0 < deriv (pull (muOf J1 a0)) xa →
      deriv (pull (muOf J1 a0)) xa < 1 →
      ∀ n, sq3 n = 1 → ∀ k, k ≠ 0 → ∀ z z1 f b, ELsys (Mk (Lag n) k) z z1 f b → ∃ M, ∀ t, |z t| ≤ M) := by
  refine ⟨?_, (wave_chain ha hbl hZ (fun s _ => hJ s) h0 hx hg hJ1 hLag hxa).2⟩
  intro y hy
  rw [← ((static_law hU hUb hJ hJ1c hρ h0 h0 hfl).mp hstat).2 y hy]
  congr 1; funext i w
  have hn : 0 ≤ gsq φ0 w := ELV1.D3.gsq_nonneg φ0 w
  unfold muOf
  rw [mul_div_cancel₀ _ ha.ne', Real.sq_sqrt hn]

/-- The premise `ShortWaveLagrangian` is met by an explicit Lagrangian, so the chain is not empty. -/
theorem shortwave_premise_holds (β l : ℝ) {J J1 : ℝ → ℝ} {a0 : ℝ} (ha : 0 < a0) {φ0 : X → ℝ} (h0 : ContDiff ℝ 2 φ0)
    {x : X} (hx : φ0 x = 0) (hg : 0 < gsq φ0 x) (hJ : ∀ s, 0 < s → HasDerivAt J (J1 s) s)
    (hJ1 : DifferentiableAt ℝ J1 (gsq φ0 x)) :
    ShortWaveLagrangian β l J φ0 x (fun n => Lsw β l (Aang (pull (muOf J1 a0) (Real.sqrt (gsq φ0 x) / a0))
        (deriv (pull (muOf J1 a0)) (Real.sqrt (gsq φ0 x) / a0)) (Real.sqrt (gsq φ0 x) / a0)
        (dot3 (fun i => pdi φ0 i x) n ^ 2 / gsq φ0 x))) :=
  fun n hn z v f c => shortwave_limit β l ha h0 hx hg hJ hJ1 n hn z v f c

/-- MUTATED, must fail: `n ^ 2 / gsq φ0 x)))` -> `n ^ 2 / gsq φ0 x * 2)))` -/
theorem shortwave_premise_holds_MUTATE (β l : ℝ) {J J1 : ℝ → ℝ} {a0 : ℝ} (ha : 0 < a0) {φ0 : X → ℝ} (h0 : ContDiff ℝ 2 φ0)
    {x : X} (hx : φ0 x = 0) (hg : 0 < gsq φ0 x) (hJ : ∀ s, 0 < s → HasDerivAt J (J1 s) s)
    (hJ1 : DifferentiableAt ℝ J1 (gsq φ0 x)) :
    ShortWaveLagrangian β l J φ0 x (fun n => Lsw β l (Aang (pull (muOf J1 a0) (Real.sqrt (gsq φ0 x) / a0))
        (deriv (pull (muOf J1 a0)) (Real.sqrt (gsq φ0 x) / a0)) (Real.sqrt (gsq φ0 x) / a0)
        (dot3 (fun i => pdi φ0 i x) n ^ 2 / gsq φ0 x * 2))) :=
  fun n hn z v f c => shortwave_limit β l ha h0 hx hg hJ hJ1 n hn z v f c

/-- A uniform field of any strength `a0 X` is a background of the kind used above. -/
theorem uniform_background (a0 xa : ℝ) (ha : 0 < a0) (hxa : 0 < xa) :
    ∃ φ0 : X → ℝ, ContDiff ℝ 2 φ0 ∧ φ0 0 = 0 ∧ Real.sqrt (gsq φ0 0) / a0 = xa := by
  refine ⟨fun y => a0 * xa * y 0, contDiff_const.mul (contDiff_apply ℝ ℝ 0), by simp, ?_⟩
  have h : HasFDerivAt (fun y : X => a0 * xa * y 0) ((a0 * xa) • (ContinuousLinearMap.proj 0 : X →L[ℝ] ℝ)) 0 :=
    ((ContinuousLinearMap.proj 0 : X →L[ℝ] ℝ).hasFDerivAt (x := (0:X))).const_mul (a0 * xa)
  have e : gsq (fun y : X => a0 * xa * y 0) 0 = (a0 * xa) ^ 2 := by
    unfold ELV1.D3.gsq ELV1.D3.pdi
    rw [h.fderiv]; simp [Pi.single_apply]
  rw [e, Real.sqrt_sq (by positivity)]; field_simp

theorem Jad_slope_diff {a s : ℝ} (hs : 0 < s) (ha : 0 < a) :
    DifferentiableAt ℝ (fun Y => -1 / (1 + Real.sqrt Y / a)) s := by
  have h : 1 + Real.sqrt s / a ≠ 0 := by positivity
  exact (differentiableAt_const _).div (((Real.hasDerivAt_sqrt hs.ne').differentiableAt.div_const a).const_add 1) h

/-- THE ADOPTED LAW, from the action: on any background with a nonzero field at the point, with `beta < 1` and
`(2+beta+3 lambda)/(beta+lambda) > 0`, every short wave in every direction stays bounded. -/
theorem adopted_from_action {β l Lam a0 : ℝ} (ha : 0 < a0) (hβ : β < 1) (hs : 0 < (2 + β + 3 * l) / (β + l))
    {φ0 : X → ℝ} (h0 : ContDiff ℝ 2 φ0) {x : X} (hx : φ0 x = 0) (hg : 0 < gsq φ0 x)
    {Lag : (Fin (2 + 1) → ℝ) → ℝ → ℝ → ℝ → ℝ → ℝ} (hLag : ShortWaveLagrangian β l (Jad Lam a0) φ0 x Lag) :
    ∀ n, sq3 n = 1 → ∀ k, k ≠ 0 → ∀ z z1 f b, ELsys (Mk (Lag n) k) z z1 f b → ∃ M, ∀ t, |z t| ≤ M := by
  have hbl : β + l ≠ 0 := by rintro h; rw [h, div_zero] at hs; exact lt_irrefl _ hs
  have hZ := (adopted_healthy hβ hs).1
  set xa := Real.sqrt (gsq φ0 x) / a0 with hxa
  have hx0 : 0 < xa := div_pos (Real.sqrt_pos.mpr hg) ha
  have hmu : ∀ y, 0 < y → muOf (fun Y => -1 / (1 + Real.sqrt Y / a0)) a0 y = muAd y := fun y hy => by
    unfold muOf muAd
    change 1 + -1 / (1 + Real.sqrt ((a0 * y) ^ 2) / a0) = y / (1 + y)
    rw [Real.sqrt_sq (by positivity), mul_div_cancel_left₀ _ ha.ne']
    have : 1 + y ≠ 0 := by positivity
    field_simp; ring
  have hpe : pull (muOf (fun Y => -1 / (1 + Real.sqrt Y / a0)) a0) =ᶠ[𝓝 xa] pull muAd :=
    (lt_mem_nhds hx0).mono fun y hy => by unfold pull; rw [hmu y hy]
  have h1 : 0 < 1 + xa := by linarith
  refine (wave_chain ha hbl hZ.ne' (fun s _ => Jad_hasDeriv ha s) h0 hx hg (Jad_slope_diff hg ha) hLag hxa).2.2 hZ
    ?_ ?_ ?_ ?_
  · rw [hmu xa hx0]; exact div_pos hx0 h1
  · rw [hmu xa hx0]; unfold muAd; rw [div_lt_one h1]; linarith
  · rw [hpe.deriv_eq, (adopted_pull hx0).2]; positivity
  · rw [hpe.deriv_eq, (adopted_pull hx0).2, div_lt_one (by positivity)]; nlinarith

/-- MUTATED, must fail: `(hβ : β < 1)` -> `(hβ : 1 < β)` -/
theorem adopted_from_action_MUTATE {β l Lam a0 : ℝ} (ha : 0 < a0) (hβ : 1 < β) (hs : 0 < (2 + β + 3 * l) / (β + l))
    {φ0 : X → ℝ} (h0 : ContDiff ℝ 2 φ0) {x : X} (hx : φ0 x = 0) (hg : 0 < gsq φ0 x)
    {Lag : (Fin (2 + 1) → ℝ) → ℝ → ℝ → ℝ → ℝ → ℝ} (hLag : ShortWaveLagrangian β l (Jad Lam a0) φ0 x Lag) :
    ∀ n, sq3 n = 1 → ∀ k, k ≠ 0 → ∀ z z1 f b, ELsys (Mk (Lag n) k) z z1 f b → ∃ M, ∀ t, |z t| ≤ M := by
  have hbl : β + l ≠ 0 := by rintro h; rw [h, div_zero] at hs; exact lt_irrefl _ hs
  have hZ := (adopted_healthy hβ hs).1
  set xa := Real.sqrt (gsq φ0 x) / a0 with hxa
  have hx0 : 0 < xa := div_pos (Real.sqrt_pos.mpr hg) ha
  have hmu : ∀ y, 0 < y → muOf (fun Y => -1 / (1 + Real.sqrt Y / a0)) a0 y = muAd y := fun y hy => by
    unfold muOf muAd
    change 1 + -1 / (1 + Real.sqrt ((a0 * y) ^ 2) / a0) = y / (1 + y)
    rw [Real.sqrt_sq (by positivity), mul_div_cancel_left₀ _ ha.ne']
    have : 1 + y ≠ 0 := by positivity
    field_simp; ring
  have hpe : pull (muOf (fun Y => -1 / (1 + Real.sqrt Y / a0)) a0) =ᶠ[𝓝 xa] pull muAd :=
    (lt_mem_nhds hx0).mono fun y hy => by unfold pull; rw [hmu y hy]
  have h1 : 0 < 1 + xa := by linarith
  refine (wave_chain ha hbl hZ.ne' (fun s _ => Jad_hasDeriv ha s) h0 hx hg (Jad_slope_diff hg ha) hLag hxa).2.2 hZ
    ?_ ?_ ?_ ?_
  · rw [hmu xa hx0]; exact div_pos hx0 h1
  · rw [hmu xa hx0]; unfold muAd; rw [div_lt_one h1]; linarith
  · rw [hpe.deriv_eq, (adopted_pull hx0).2]; positivity
  · rw [hpe.deriv_eq, (adopted_pull hx0).2, div_lt_one (by positivity)]; nlinarith

/-- A LAW WITH AN END, from the action: if the pull is positive somewhere and tends to zero, there is a field strength
`xa a0` such that on every background of that strength short waves grow at any rate asked for. -/
theorem ending_law_from_action {β l : ℝ} {J J1 : ℝ → ℝ} {a0 : ℝ} (ha : 0 < a0) (hbl : β + l ≠ 0) (hZ : Zc β l ≠ 0)
    (hJ : ∀ s, 0 < s → HasDerivAt J (J1 s) s) (hJ1 : ∀ s, 0 < s → DifferentiableAt ℝ J1 s)
    {x1 : ℝ} (hx1 : 0 < x1) (hpos : 0 < pull (muOf J1 a0) x1) (hend : Tendsto (pull (muOf J1 a0)) atTop (𝓝 0)) :
    ∃ xa, 0 < xa ∧ ∀ (φ0 : X → ℝ) (x : X), ContDiff ℝ 2 φ0 → φ0 x = 0 → Real.sqrt (gsq φ0 x) / a0 = xa →
      ∀ Lag, ShortWaveLagrangian β l J φ0 x Lag →
        ∀ R : ℝ, ∃ n, sq3 n = 1 ∧ ∀ k, 0 < k → ∃ g, R * k < g ∧ 0 < g ∧ GrowsAt (Mk (Lag n) k) g := by
  have hd : ∀ y, 0 < y → HasDerivAt (pull (muOf J1 a0)) (deriv (pull (muOf J1 a0)) y) y := fun y hy =>
    (pull_hasDeriv (muOf_hasDeriv (hJ1 ((a0 * y) ^ 2) (by positivity)).hasDerivAt)).differentiableAt.hasDerivAt
  obtain ⟨xa, h1, h2, h3⟩ := ending_pull_falls hd hx1 hpos hend
  have hxa : 0 < xa := hx1.trans h1
  refine ⟨xa, hxa, fun φ0 x h0 hx he Lag hLag => ?_⟩
  have hg : 0 < gsq φ0 x := by
    by_contra hn
    rw [Real.sqrt_eq_zero_of_nonpos (not_lt.mp hn), zero_div] at he
    linarith
  exact (wave_chain ha hbl hZ hJ h0 hx hg (hJ1 _ hg) hLag he.symm).2.1 h2 h3

/-- MUTATED, must fail: `atTop (𝓝 0)` -> `atTop (𝓝 1)` -/
theorem ending_law_from_action_MUTATE {β l : ℝ} {J J1 : ℝ → ℝ} {a0 : ℝ} (ha : 0 < a0) (hbl : β + l ≠ 0) (hZ : Zc β l ≠ 0)
    (hJ : ∀ s, 0 < s → HasDerivAt J (J1 s) s) (hJ1 : ∀ s, 0 < s → DifferentiableAt ℝ J1 s)
    {x1 : ℝ} (hx1 : 0 < x1) (hpos : 0 < pull (muOf J1 a0) x1) (hend : Tendsto (pull (muOf J1 a0)) atTop (𝓝 1)) :
    ∃ xa, 0 < xa ∧ ∀ (φ0 : X → ℝ) (x : X), ContDiff ℝ 2 φ0 → φ0 x = 0 → Real.sqrt (gsq φ0 x) / a0 = xa →
      ∀ Lag, ShortWaveLagrangian β l J φ0 x Lag →
        ∀ R : ℝ, ∃ n, sq3 n = 1 ∧ ∀ k, 0 < k → ∃ g, R * k < g ∧ 0 < g ∧ GrowsAt (Mk (Lag n) k) g := by
  have hd : ∀ y, 0 < y → HasDerivAt (pull (muOf J1 a0)) (deriv (pull (muOf J1 a0)) y) y := fun y hy =>
    (pull_hasDeriv (muOf_hasDeriv (hJ1 ((a0 * y) ^ 2) (by positivity)).hasDerivAt)).differentiableAt.hasDerivAt
  obtain ⟨xa, h1, h2, h3⟩ := ending_pull_falls hd hx1 hpos hend
  have hxa : 0 < xa := hx1.trans h1
  refine ⟨xa, hxa, fun φ0 x h0 hx he Lag hLag => ?_⟩
  have hg : 0 < gsq φ0 x := by
    by_contra hn
    rw [Real.sqrt_eq_zero_of_nonpos (not_lt.mp hn), zero_div] at he
    linarith
  exact (wave_chain ha hbl hZ hJ h0 hx hg (hJ1 _ hg) hLag he.symm).2.1 h2 h3

/-- THE USUAL GALAXY KERNEL, from the action: at a field strength between about 4.63 and 16.3 `a0` short waves grow at
any rate asked for. -/
theorem kernel_from_action {β l : ℝ} {J : ℝ → ℝ} {a0 : ℝ} (ha : 0 < a0) (hbl : β + l ≠ 0) (hZ : Zc β l ≠ 0)
    (hJ : ∀ s, 0 < s → HasDerivAt J (muKer (Real.sqrt s / a0) - 1) s) :
    ∃ xa ∈ Ioo (xr 2) (xr 4), ∀ (φ0 : X → ℝ) (x : X), ContDiff ℝ 2 φ0 → φ0 x = 0 → Real.sqrt (gsq φ0 x) / a0 = xa →
      ∀ Lag, ShortWaveLagrangian β l J φ0 x Lag →
        ∀ R : ℝ, ∃ n, sq3 n = 1 ∧ ∀ k, 0 < k → ∃ g, R * k < g ∧ 0 < g ∧ GrowsAt (Mk (Lag n) k) g := by
  obtain ⟨xa, hxm, h2, h3⟩ := kernel_falls
  have hxa : 0 < xa := lt_trans (div_pos (by norm_num) (one_sub_exp_pos (by norm_num))) hxm.1
  have hmu : ∀ y, 0 < y → muOf (fun s => muKer (Real.sqrt s / a0) - 1) a0 y = muKer y := fun y hy => by
    unfold muOf
    change 1 + (muKer (Real.sqrt ((a0 * y) ^ 2) / a0) - 1) = muKer y
    rw [Real.sqrt_sq (by positivity), mul_div_cancel_left₀ _ ha.ne']; ring
  have hpe : pull (muOf (fun s => muKer (Real.sqrt s / a0) - 1) a0) =ᶠ[𝓝 xa] pull muKer :=
    (lt_mem_nhds hxa).mono fun y hy => by unfold pull; rw [hmu y hy]
  refine ⟨xa, hxm, fun φ0 x h0 hx he Lag hLag => ?_⟩
  have hg : 0 < gsq φ0 x := by
    by_contra hn
    rw [Real.sqrt_eq_zero_of_nonpos (not_lt.mp hn), zero_div] at he
    linarith
  have hd := (J1_hasDeriv (mu := muKer) (a0 := a0) hg (by rw [he]; exact muKer_hasDeriv hxa)).differentiableAt
  exact (wave_chain ha hbl hZ hJ h0 hx hg hd hLag he.symm).2.1 (by rw [hpe.eq_of_nhds]; exact h2)
    (by rw [hpe.deriv_eq]; exact h3)
/-- MUTATED, must fail: `Ioo (xr 2) (xr 4)` -> `Ioo (xr 4) (xr 2)` -/
theorem kernel_from_action_MUTATE {β l : ℝ} {J : ℝ → ℝ} {a0 : ℝ} (ha : 0 < a0) (hbl : β + l ≠ 0) (hZ : Zc β l ≠ 0)
    (hJ : ∀ s, 0 < s → HasDerivAt J (muKer (Real.sqrt s / a0) - 1) s) :
    ∃ xa ∈ Ioo (xr 4) (xr 2), ∀ (φ0 : X → ℝ) (x : X), ContDiff ℝ 2 φ0 → φ0 x = 0 → Real.sqrt (gsq φ0 x) / a0 = xa →
      ∀ Lag, ShortWaveLagrangian β l J φ0 x Lag →
        ∀ R : ℝ, ∃ n, sq3 n = 1 ∧ ∀ k, 0 < k → ∃ g, R * k < g ∧ 0 < g ∧ GrowsAt (Mk (Lag n) k) g := by
  obtain ⟨xa, hxm, h2, h3⟩ := kernel_falls
  have hxa : 0 < xa := lt_trans (div_pos (by norm_num) (one_sub_exp_pos (by norm_num))) hxm.1
  have hmu : ∀ y, 0 < y → muOf (fun s => muKer (Real.sqrt s / a0) - 1) a0 y = muKer y := fun y hy => by
    unfold muOf
    change 1 + (muKer (Real.sqrt ((a0 * y) ^ 2) / a0) - 1) = muKer y
    rw [Real.sqrt_sq (by positivity), mul_div_cancel_left₀ _ ha.ne']; ring
  have hpe : pull (muOf (fun s => muKer (Real.sqrt s / a0) - 1) a0) =ᶠ[𝓝 xa] pull muKer :=
    (lt_mem_nhds hxa).mono fun y hy => by unfold pull; rw [hmu y hy]
  refine ⟨xa, hxm, fun φ0 x h0 hx he Lag hLag => ?_⟩
  have hg : 0 < gsq φ0 x := by
    by_contra hn
    rw [Real.sqrt_eq_zero_of_nonpos (not_lt.mp hn), zero_div] at he
    linarith
  have hd := (J1_hasDeriv (mu := muKer) (a0 := a0) hg (by rw [he]; exact muKer_hasDeriv hxa)).differentiableAt
  exact (wave_chain ha hbl hZ hJ h0 hx hg hd hLag he.symm).2.1 (by rw [hpe.eq_of_nhds]; exact h2)
    (by rw [hpe.deriv_eq]; exact h3)

end SHO18_MUTATE
end
