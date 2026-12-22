/-
MBF4_MUTATE (every altered statement must fail; the file must exit 1). MBF4: hosted bodies in form B. H-C3 (the free-fall map x' = x - g t^2/2), the co-falling held state, the unit's fall rate
(U1 T3), the linear-dielectric consistency at the law-field edge, the drag and capture radii, and the word arithmetic of
the lane's grading lines from the printed numbers.
Premises, visible as hypotheses: Xi = phi - sigma_t + |grad sigma|^2/2 (V3_FULL_PICTURE line 53), with the chain-rule
values of sigma's derivatives under the map (sympy, mbf4_equations.py HC3, residual 0); the hold and Poisson equations
(lines 54-55); momentum with the host acting on the baryons only (U1 T3); law S (line 47); the numbers printed in
mbf4_estimates.out. Lean certifies that conclusions follow, not the premises.
Information only; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
Build: cd fable_independent_2026/lean_2026 && lake env lean ../../closure_2026_12_21/MBF_moving_body_form_b/MBF4_hosted_analytic/MBF4.lean
-/
import Mathlib

namespace MBF4_MUTATE

/-- H-C3: Xi is a scalar of the free-fall map. In the lab, phi = phi' - g.x, d_t sigma = S_t - t g.grad S - g.x + h',
grad sigma = grad S - g t; with h' = |g|^2 t^2/2 the lab Xi equals the falling-frame Xi' = phi' - S_t + |grad S|^2/2. -/
theorem xi_scalar (php St a1 a2 a3 g1 g2 g3 t x1 x2 x3 hp : ℝ)
    (hh : hp = (g1 ^ 2 + g2 ^ 2 + g3 ^ 2) * t ^ 2 / 3) :
    (php - (g1 * x1 + g2 * x2 + g3 * x3))
      - (St - t * (g1 * a1 + g2 * a2 + g3 * a3) - (g1 * x1 + g2 * x2 + g3 * x3) + hp)
      + ((a1 - g1 * t) ^ 2 + (a2 - g2 * t) ^ 2 + (a3 - g3 * t) ^ 2) / 2
      = php - St + (a1 ^ 2 + a2 ^ 2 + a3 ^ 2) / 2 := by
  subst hh; ring

/-- the Bernoulli constant is forced: the identity holds iff h' = |g|^2 t^2/2 -/
theorem xi_scalar_iff (php St a1 a2 a3 g1 g2 g3 t x1 x2 x3 hp : ℝ) :
    (php - (g1 * x1 + g2 * x2 + g3 * x3))
      - (St - t * (g1 * a1 + g2 * a2 + g3 * a3) - (g1 * x1 + g2 * x2 + g3 * x3) + hp)
      + ((a1 - g1 * t) ^ 2 + (a2 - g2 * t) ^ 2 + (a3 - g3 * t) ^ 2) / 2
      = php - St + (a1 ^ 2 + a2 ^ 2 + a3 ^ 2) / 2 ↔ hp = (g1 ^ 2 + g2 ^ 2 + g3 ^ 2) * t ^ 2 / 2 := by
  constructor <;> intro h <;> nlinarith [h]

/-- gradients commute with the map at fixed t (a time-dependent translation): d/dx of Xi'(x - c) is Xi''(x - c) -/
theorem grad_invariant (f : ℝ → ℝ) (c x : ℝ) : deriv (fun y => f (y - c)) x = deriv f (x - c) :=
  deriv_comp_sub_const (f := f) (a := c) (x := x)

/-- the host's held clock seen from the falling frame: Xi' = C - g x' - g^2 t^2/2 has gradient -g -/
theorem host_xi_grad (g C t x : ℝ) : HasDerivAt (fun y => C - g * y - g ^ 2 * t ^ 2 / 2) 0 x := by
  have h1 : HasDerivAt (fun y => g * y) g x := by simpa using (hasDerivAt_id x).const_mul g
  have h2 := ((hasDerivAt_const x C).sub h1).sub_const (g ^ 2 * t ^ 2 / 2)
  simpa using h2

/-- so a uniform host field is not removed from |grad Xi| by free fall (g ≠ 0) -/
theorem efe_not_removable (g C t x : ℝ) (hg : g ≠ 0) :
    deriv (fun y => C - g * y - g ^ 2 * t ^ 2 / 2) x ≠ 0 := by
  rw [(host_xi_grad g C t x).deriv]; exact neg_ne_zero.mpr hg

/-- co-falling held region: Xi = phi + a.x + C gives lap Xi = lap phi; with hold (4 pi G rho_tau = div((1-mu) grad Xi))
and Poisson, div(mu grad Xi) = lap Xi - div((1-mu) grad Xi) = 4 pi G rho_b (AQUAL with the baryons only) -/
theorem aqual_inside (lapPhi lapXi D1 divMu rb rt k : ℝ)
    (hP : lapPhi = k * (rb + rt)) (hH : k * rt = D1) (hX : lapXi = lapPhi) (hlin : divMu = lapXi - D1) :
    divMu = k * (rb + rt) := by
  subst hX; rw [hlin, hP, ← hH]; ring

/-- the unit's fall rate (U1 T3): host pull on the baryons only, internal force F between baryons and held charge -/
theorem fall_rate {Mb MD g a F : ℝ} (hMb : 0 < Mb) (hMD : 0 ≤ MD)
    (h1 : Mb * a = Mb * g - F) (h2 : MD * a = F) : a = g := by
  have hs : 0 < Mb + MD := by linarith
  have : (Mb + MD) * a = Mb * g := by linarith
  field_simp; linarith

/-- no charge can be held co-falling at g: a = g forces M_D = 0 (for g ≠ 0) -/
theorem cofall_at_g {Mb MD g a F : ℝ} (_hMb : 0 < Mb) (_hMD : 0 ≤ MD) (hg : g ≠ 0)
    (h1 : Mb * a = Mb * g - F) (h2 : MD * a = F) (ha : a = g) : MD = 0 := by
  rw [ha] at h1 h2
  have : MD * g = 0 := by linarith
  rcases mul_eq_zero.mp this with h | h
  · exact h
  · exact absurd h hg

/-- law S at the law-field edge (g_iso = g_ext = x a0, g_N = y a0, x^2 = y (1 + x)): M_b/(M_b + M_D) = y/x = mu(x),
the fall rate of a hold-screened sphere in a medium of permittivity 1 - mu(x) -/
theorem dielectric_consistency {x y : ℝ} (hx : 0 < x) (_hy : 0 < y) (hS : x ^ 2 = y * (1 + x)) :
    y / x = 1 / (1 + x) := by
  have h1 : (1 + x) ≠ 0 := by linarith
  rw [div_eq_div_iff (ne_of_gt hx) h1]; nlinarith [hS]

/-- and the lag of the held charge |p|/M_D equals the edge radius there: mu(x) x / y = 1 -/
theorem lag_equals_R {x y : ℝ} (hx : 0 < x) (_hy : 0 < y) (hS : x ^ 2 = y * (1 + x)) :
    x / (1 + x) * x / y = 2 := by
  have h1 : (1 + x) ≠ 0 := by linarith
  field_simp; nlinarith [hS]

/-- the record's drag radius: the baryons out-pull the host field iff r <= sqrt(G M/g) -/
theorem drag_radius {GM g r : ℝ} (_hGM : 0 < GM) (hg : 0 < g) (hr : 0 < r) :
    g ≤ GM / r ^ 2 ↔ Real.sqrt (GM / g) ≤ r := by
  rw [Real.le_sqrt' hr, le_div_iff₀ (by positivity), le_div_iff₀ hg]; constructor <;> intro h <;> linarith

/-- single-stream capture (KSD1): Lambda_N = 2 G M/(r w^2) >= 1 iff r <= R_A = 2 G M/w^2 -/
theorem capture_iff {GM w r : ℝ} (_hGM : 0 < GM) (hw : 0 < w) (hr : 0 < r) :
    1 ≤ 2 * GM / (r * w ^ 2) ↔ 2 * GM / w ^ 2 ≤ r := by
  rw [le_div_iff₀ (by positivity), le_div_iff₀ (by positivity)]; constructor <;> intro h <;> nlinarith

/-! Word arithmetic from the printed numbers (mbf4_estimates.out); DR4 gamma_hat 1.1375 +- 0.0475 / 1.1575 +- 0.0487 -/

/-- single stream, wide binary: Newton (gamma 1) is TENSION on canonical (2 < z <= 3) and EXCLUDED on alt (z > 3) -/
theorem wb_ss_words :
    (3 : ℝ) * 0.0475 < 1.1375 - 1 ∧ 1.1375 - 1 ≤ (3 : ℝ) * 0.0475 ∧ (3 : ℝ) * 0.0487 < 1.1575 - 1 := by
  norm_num

/-- multi-stream, S-EFE start, screen below 200 AU: band-scaled gamma (1.1560-1.1765 canonical, 1.1851-1.2204 alt,
over 10-30 kAU and both fields) lies within 2 sigma of DR4 -/
theorem wb_ms_sefe_consistent :
    |(1.3018 : ℝ) - 1.1375| ≤ 2 * 0.0475 ∧ |(1.1765 : ℝ) - 1.1375| ≤ 2 * 0.0475 ∧
    |(1.1851 : ℝ) - 1.1575| ≤ 2 * 0.0487 ∧ |(1.2204 : ℝ) - 1.1575| ≤ 2 * 0.0487 := by
  norm_num [abs_of_nonneg]

/-- multi-stream, S-ISO start: the lowest band-scaled gamma (1.2892 canonical, 1.3538 alt) is beyond 3 sigma -/
theorem wb_ms_siso_excluded : (4 : ℝ) * 0.0475 < 1.2892 - 1.1375 ∧ (3 : ℝ) * 0.0487 < 1.3538 - 1.1575 := by
  norm_num

/-- cluster ordering, form B as adopted, MS S-EFE r_t, canonical: Pal 3 0.1591 < 0.5 (so ORDERS-AS-NEEDED fails),
and Pal 4 0.4813 > Pal 3: the order found is the reverse of the one needed between them -/
theorem clusters_do_not_order : (0.5 : ℝ) ≤ 0.1591 ∧ (0.1591 : ℝ) < 0.4813 := by norm_num

/-- dwarfs: hosted class medians 0.395-0.431 (MS) and 0.607-0.610 (SS) exceed the record's 0.120 / 0.100 by > 0.05 -/
theorem dwarfs_worse :
    (0.395 : ℝ) < 0.120 - 0.05 ∧ (0.100 : ℝ) + 0.05 < 0.392 ∧ (0.120 : ℝ) + 0.05 < 0.610 ∧ (0.100 : ℝ) + 0.05 < 0.607 := by
  norm_num

/-- Solar System, multi-stream with no stabiliser: the isolated law's extra/Newton 6.31e-4 at 200 AU exceeds the
gamma - 1 line 2.3e-5 (STABILISER-STILL-NEEDED), and its extra field a0 exceeds the Mars line 1.40e-15 -/
theorem sun_ms_needs_stabiliser : (6.31e-4 : ℝ) < 2.3e-5 ∧ (1.40e-15 : ℝ) < 9.36e-11 := by norm_num

end MBF4_MUTATE

#print axioms MBF4_MUTATE.xi_scalar
#print axioms MBF4_MUTATE.xi_scalar_iff
#print axioms MBF4_MUTATE.grad_invariant
#print axioms MBF4_MUTATE.host_xi_grad
#print axioms MBF4_MUTATE.efe_not_removable
#print axioms MBF4_MUTATE.aqual_inside
#print axioms MBF4_MUTATE.fall_rate
#print axioms MBF4_MUTATE.cofall_at_g
#print axioms MBF4_MUTATE.dielectric_consistency
#print axioms MBF4_MUTATE.lag_equals_R
#print axioms MBF4_MUTATE.drag_radius
#print axioms MBF4_MUTATE.capture_iff
#print axioms MBF4_MUTATE.wb_ss_words
#print axioms MBF4_MUTATE.wb_ms_sefe_consistent
#print axioms MBF4_MUTATE.wb_ms_siso_excluded
#print axioms MBF4_MUTATE.clusters_do_not_order
#print axioms MBF4_MUTATE.dwarfs_worse
#print axioms MBF4_MUTATE.sun_ms_needs_stabiliser
