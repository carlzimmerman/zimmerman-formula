import DRV1.PPN
import Mathlib.Analysis.InnerProductSpace.Projection.Basic

/-!
# DRV1.Disc — the non-spherical (disc) field equation (addendum A1, step S10c; G10, G11, G12, G16)

Lane DRV1, addendum A1 (criteria FROZEN_CRITERIA_A1.md, origin eb88293e48). The strongest honest lemmas:
* `slab_exact` (a): in a plane-parallel slab QUMOND's equations reduce to g' = (nu g_N)' (curl g = 0 holds
  identically); with the symmetric boundary condition g(0) = g_N(0) = 0 the exact solution is the algebraic law
  g = nu(|g_N|/a0) g_N at every height. This is the vertical field near a disc (G16).
* `cylinder_exact` (b): for an infinite cylinder, (R g)' = (R nu g_N)' with R g differentiable through the axis (no
  line source) gives the law at every R != 0.
* `phantom_identity3`, `phantom_density3`, `phantom_negative_iff` (c): the pointwise product rule
  div[(nu - 1) g_N] = (nu - 1) div g_N + grad nu . g_N, the phantom density (nu - 1) rho - grad nu . g_N / (4 pi G),
  and, in vacuum, rho_ph < 0 iff grad y . g_N < 0 (y = |g_N|/a0, nu' < 0): the condition for a negative disc phantom.
* `qumond_projection` (d): if g lies in a closed subspace K (gradient fields) and nu g_N - g is orthogonal to K (the
  curl part), then g is the orthogonal projection of nu g_N on K, <g, nu g_N> = ||g||^2, ||g|| <= ||nu g_N|| and
  ||nu g_N||^2 = ||g||^2 + ||curl part||^2. Abstract Hilbert space; the Helmholtz split is a hypothesis.
RESIDUAL: existence / uniqueness of the 3-D QUMOND Poisson problem for a general axisymmetric disc and the
identification of K with the L^2 gradient fields on R^3. Mathlib has no Newtonian potential, no Poisson theory on
R^3 and no Helmholtz-Hodge decomposition of L^2(R^3).
-/

namespace DRV1

/-- The law as a signed vector component: nu(|x|/a0) x. -/
noncomputable def lawField (a0 x : ℝ) : ℝ := nuB (|x| / a0) * x

/-- Two functions with the same derivative everywhere differ by a constant. -/
theorem const_of_same_deriv (u v D : ℝ → ℝ) (hu : ∀ z, HasDerivAt u (D z) z) (hv : ∀ z, HasDerivAt v (D z) z)
    (z w : ℝ) : u z - v z = u w - v w := by
  have hd : Differentiable ℝ (fun t => u t - v t) := fun t => ((hu t).sub (hv t)).differentiableAt
  have h0 : ∀ t, deriv (fun t => u t - v t) t = 0 := fun t => by
    have h := ((hu t).sub (hv t)).deriv
    simp only [sub_self] at h
    exact h
  exact is_const_of_deriv_eq_zero hd h0 z w

/-- (a) Slab: g' = (nu g_N)' everywhere, with the symmetric boundary condition, gives the law at every height. -/
theorem slab_exact (a0 : ℝ) (g gN D : ℝ → ℝ) (hg : ∀ z, HasDerivAt g (D z) z)
    (hh : ∀ z, HasDerivAt (fun t => lawField a0 (gN t)) (D z) z) (hbc : g 0 = 0 ∧ gN 0 = 0) :
    ∀ z, g z = lawField a0 (gN z) := by
  intro z
  have := const_of_same_deriv g (fun t => lawField a0 (gN t)) D hg hh z 0
  simp only [lawField, hbc.1, hbc.2, mul_zero, sub_zero] at this
  simp only [lawField]; linarith

/-- (b) Cylinder: (R g)' = (R nu g_N)' with R g differentiable through the axis gives the law at every R != 0. -/
theorem cylinder_exact (a0 : ℝ) (g gN D : ℝ → ℝ) (hg : ∀ R, HasDerivAt (fun t => t * g t) (D R) R)
    (hh : ∀ R, HasDerivAt (fun t => t * lawField a0 (gN t)) (D R) R) :
    ∀ R, R ≠ 0 → g R = lawField a0 (gN R) := by
  intro R hR
  have := const_of_same_deriv _ _ D hg hh R 0
  simp only [zero_mul, sub_zero] at this
  have h2 : R * (g R - lawField a0 (gN R)) = 0 := by linarith
  have := (mul_eq_zero.mp h2).resolve_left hR
  linarith

/-- (c) The pointwise product rule along each axis, summed: div[(nu - 1) g_N] = (nu - 1) div g_N + grad nu . g_N.
n_i, f_i are the slices of nu - 1 and of the i-th component of g_N through the point (all equal to n0 at 0). -/
theorem phantom_identity3 (n1 n2 n3 f1 f2 f3 : ℝ → ℝ) (p1 p2 p3 q1 q2 q3 n0 : ℝ)
    (e1 : n1 0 = n0) (e2 : n2 0 = n0) (e3 : n3 0 = n0)
    (hn1 : HasDerivAt n1 p1 0) (hn2 : HasDerivAt n2 p2 0) (hn3 : HasDerivAt n3 p3 0)
    (hf1 : HasDerivAt f1 q1 0) (hf2 : HasDerivAt f2 q2 0) (hf3 : HasDerivAt f3 q3 0) :
    HasDerivAt (fun t => n1 t * f1 t) (p1 * f1 0 + n0 * q1) 0 ∧
    HasDerivAt (fun t => n2 t * f2 t) (p2 * f2 0 + n0 * q2) 0 ∧
    HasDerivAt (fun t => n3 t * f3 t) (p3 * f3 0 + n0 * q3) 0 ∧
    (p1 * f1 0 + n0 * q1) + (p2 * f2 0 + n0 * q2) + (p3 * f3 0 + n0 * q3)
      = n0 * (q1 + q2 + q3) + (p1 * f1 0 + p2 * f2 0 + p3 * f3 0) := by
  refine ⟨?_, ?_, ?_, by ring⟩
  · have := hn1.mul hf1; rw [e1] at this; exact this
  · have := hn2.mul hf2; rw [e2] at this; exact this
  · have := hn3.mul hf3; rw [e3] at this; exact this

/-- (c) The phantom density: from div g = nu div g_N + grad nu . g_N and div g_N = -4 pi G rho,
rho_ph = -div g /(4 pi G) - rho = (nu - 1) rho - grad nu . g_N / (4 pi G). -/
theorem phantom_density3 (G rho nu divgN gradNuGN divg : ℝ) (hG : 0 < G)
    (hdiv : divg = nu * divgN + gradNuGN) (hpois : divgN = -4 * Real.pi * G * rho) :
    -divg / (4 * Real.pi * G) - rho = (nu - 1) * rho - gradNuGN / (4 * Real.pi * G) := by
  have : 4 * Real.pi * G ≠ 0 := by positivity
  rw [hdiv, hpois]; field_simp; ring

/-- (c) In vacuum, with grad nu = nu'(y) grad y and nu' < 0, the phantom density is negative iff
grad y . g_N < 0. -/
theorem phantom_negative_iff (G nuD s : ℝ) (hG : 0 < G) (hnuD : nuD < 0) :
    (1 - 1) * 0 - nuD * s / (4 * Real.pi * G) < 0 ↔ s < 0 := by
  have hc : 0 < 4 * Real.pi * G := by positivity
  constructor
  · intro h
    have : 0 < nuD * s / (4 * Real.pi * G) := by linarith
    have := (div_pos_iff_of_pos_right hc).mp this
    nlinarith
  · intro h
    have : 0 < nuD * s := mul_pos_of_neg_of_neg hnuD h
    have : 0 < nuD * s / (4 * Real.pi * G) := div_pos this hc
    linarith

/-- (d) QUMOND as an L^2 projection: g in K (gradient fields), u - g orthogonal to K (u = nu g_N, u - g the curl
part). -/
theorem qumond_projection {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] (K : Submodule ℝ E)
    [K.HasOrthogonalProjection] (u g : E) (hg : g ∈ K) (hperp : ∀ w ∈ K, inner ℝ (u - g) w = 0) :
    K.starProjection u = g ∧ inner ℝ g u = ‖g‖ ^ 2 ∧ ‖u‖ ^ 2 = ‖g‖ ^ 2 + ‖u - g‖ ^ 2 ∧ ‖g‖ ≤ ‖u‖ := by
  have h0 : inner ℝ g (u - g) = 0 := by rw [real_inner_comm]; exact hperp g hg
  have hpy : ‖g + (u - g)‖ ^ 2 = ‖g‖ ^ 2 + ‖u - g‖ ^ 2 := by
    have := norm_add_sq_eq_norm_sq_add_norm_sq_real h0
    rw [sq, sq, sq, this]
  have hu : g + (u - g) = u := by abel
  rw [hu] at hpy
  refine ⟨Submodule.eq_starProjection_of_mem_of_inner_eq_zero hg hperp, ?_, hpy, ?_⟩
  · have : inner ℝ g u = inner ℝ g g + inner ℝ g (u - g) := by
      rw [← inner_add_right, hu]
    rw [this, h0, real_inner_self_eq_norm_sq]; ring
  · have h1 : ‖g‖ ^ 2 ≤ ‖u‖ ^ 2 := by rw [hpy]; nlinarith [sq_nonneg ‖u - g‖]
    exact (pow_le_pow_iff_left₀ (norm_nonneg _) (norm_nonneg _) two_ne_zero).mp h1

end DRV1
