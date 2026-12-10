import Mathlib.Analysis.SpecialFunctions.Sqrt
import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Analysis.Calculus.MeanValue
import Mathlib.Analysis.Real.Pi.Bounds
import Mathlib.Tactic.LinearCombination

/-!
# DRV1.Law — form B's law from its AQUAL Lagrangian (steps S3, S4, S5, S6, S14)

Lane DRV1 (closure_2026_12_10/DRV1_derivation_spine/FROZEN_CRITERIA.md). Carl's decision (2026-12-10).
Information only; kappa = 1/2 and 5.41 FITTED.

The static sector's Lagrangian is written in AQUAL form, L = -(a0^2 / 8 pi G) F(|grad Phi|^2 / a0^2) - rho Phi, with

    F(s) = s - 2 sqrt s + 2 log(1 + sqrt s)          (POSTULATE P-action: the choice of F)

Proved here from that F, with no further premise:
* `F_hasDeriv`: F'(s) = sqrt s / (1 + sqrt s) for s > 0, i.e. mu(x) = F'(x^2) = x / (1 + x) (S3);
* `xmuB_strictMono`, `xmuB_cont`, `nuB_root`: x mu(x) is strictly increasing, continuous and onto (0, inf) (the
  explicit root), the fields of ChainCert's AQUAL premise `AqualAction.AqualMu`, here proved, not assumed;
* `muB_inv_iff`: x mu(x) = y iff x = nu(y) y with nu(y) = 1/2 + sqrt(1/4 + 1/y) (S4);
* `law_iff_nu`: g^2 / (a0 + g) = g_N iff g = nu(g_N / a0) g_N (rule 4's own statement of the law);
* `nuB_newton_bound`, `nuB_newton`: 1 <= nu(y) <= 1 + 1/y, nu -> 1 as y -> inf (S5);
* `nuB_deep`: nu(y) sqrt y -> 1 as y -> 0+ (S6), and `deep_form`: g = [nu(y) sqrt y] sqrt(g_N a0);
* health (S14): `F_prime_pos` (F' > 0, no ghost in the static kinetic term), `ellipticity` ((x mu)' > 0, the static
  operator is elliptic), `ynu_deriv_gt_one` ((y nu)' > 1 > 0, QUMOND well-posedness) and `nuB_deriv_neg` (nu' < 0).

So nu is DERIVED from the action in spherical symmetry; the action's F itself is POSTULATED (chosen so that the law
holds). Re-proved here, consistent with QX17B's `mu_from_P` (closure_2026_11_06/QX17B), whose W gives the same mu.
ChainCert (`ChainCert/Action.lean`, `Certificates.lean`) proves the same chain for a general AQUAL mu; DRV1 re-proves the
steps it needs for form B's mu instead of importing it, because ChainCert imports all of Mathlib (peak RSS 5.85 GB
against the lane's 6 GB cap; targeted imports 0.7 GB). See DEPARTURES.md D2.
-/

open Filter Topology Real

namespace DRV1

/-! ## S3: the Lagrangian F and mu = x/(1+x) -/

/-- form B's AQUAL function (POSTULATE P-action) -/
noncomputable def F (s : ℝ) : ℝ := s - 2 * Real.sqrt s + 2 * Real.log (1 + Real.sqrt s)

/-- form B's interpolating function, mu(x) = x / (1 + x) -/
noncomputable def muB (x : ℝ) : ℝ := x / (1 + x)

/-- form B's QUMOND kernel, nu(y) = 1/2 + sqrt(1/4 + 1/y) -/
noncomputable def nuB (y : ℝ) : ℝ := 1 / 2 + Real.sqrt (1 / 4 + 1 / y)

theorem F_hasDeriv {s : ℝ} (hs : 0 < s) :
    HasDerivAt F (Real.sqrt s / (1 + Real.sqrt s)) s := by
  have hq : 0 < Real.sqrt s := Real.sqrt_pos.mpr hs
  have hsq : HasDerivAt Real.sqrt (1 / (2 * Real.sqrt s)) s := Real.hasDerivAt_sqrt hs.ne'
  have h1 : HasDerivAt (fun t => 1 + Real.sqrt t) (1 / (2 * Real.sqrt s)) s := by
    simpa using hsq.const_add 1
  have hlog : HasDerivAt (fun t => Real.log (1 + Real.sqrt t))
      (1 / (2 * Real.sqrt s) / (1 + Real.sqrt s)) s := h1.log (by positivity)
  have hall : HasDerivAt (fun t => t - 2 * Real.sqrt t + 2 * Real.log (1 + Real.sqrt t))
      (1 - 2 * (1 / (2 * Real.sqrt s)) + 2 * (1 / (2 * Real.sqrt s) / (1 + Real.sqrt s))) s :=
    ((hasDerivAt_id' s).sub (hsq.const_mul 2)).add (hlog.const_mul 2)
  show HasDerivAt (fun t => t - 2 * Real.sqrt t + 2 * Real.log (1 + Real.sqrt t)) _ s
  refine hall.congr_deriv ?_
  field_simp
  ring

/-- mu(x) = F'(x^2) for x > 0 -/
theorem muB_eq_Fprime {x : ℝ} (hx : 0 < x) : muB x = Real.sqrt (x ^ 2) / (1 + Real.sqrt (x ^ 2)) := by
  rw [Real.sqrt_sq hx.le]; rfl

/-- S2/S3: the radial Lagrangian density (a0^2 / 8 pi G) F(g^2 / a0^2) has g-derivative mu(g/a0) g / (4 pi G): the
    flux whose divergence the field equation sets equal to rho (re-proof of ChainCert's `aqual_momentum` for form B's F) -/
theorem flux_from_F {G a0 g : ℝ} (hG : 0 < G) (ha : 0 < a0) (hg : 0 < g) :
    HasDerivAt (fun p => a0 ^ 2 / (8 * Real.pi * G) * F (p ^ 2 / a0 ^ 2))
      (muB (g / a0) * g / (4 * Real.pi * G)) g := by
  have hs : 0 < g ^ 2 / a0 ^ 2 := by positivity
  have hF := F_hasDeriv hs
  have key : Real.sqrt (g ^ 2 / a0 ^ 2) = g / a0 := by
    rw [← div_pow, Real.sqrt_sq (div_pos hg ha).le]
  rw [key] at hF
  have h1 : HasDerivAt (fun p : ℝ => p ^ 2 / a0 ^ 2) (2 * g / a0 ^ 2) g := by
    have := (hasDerivAt_pow 2 g).div_const (a0 ^ 2)
    refine this.congr_deriv ?_; norm_num
  have h2 := (hF.comp g h1).const_mul (a0 ^ 2 / (8 * Real.pi * G))
  refine h2.congr_deriv ?_
  unfold muB
  have hpi := Real.pi_pos
  field_simp
  ring

/-! ## S4: the inversion and the kernel -/

theorem xmuB {x : ℝ} (hx : 0 ≤ x) : x * muB x = x ^ 2 / (1 + x) := by
  unfold muB; field_simp

theorem sqrt_quarter_pos {y : ℝ} (hy : 0 < y) : 0 < Real.sqrt (1 / 4 + 1 / y) :=
  Real.sqrt_pos.mpr (by positivity)

theorem sq_sqrt_quarter {y : ℝ} (hy : 0 < y) : Real.sqrt (1 / 4 + 1 / y) ^ 2 = 1 / 4 + 1 / y :=
  Real.sq_sqrt (by positivity)

/-- S4 (both directions): for x, y > 0, x mu(x) = y iff x = nu(y) y -/
theorem muB_inv_iff {x y : ℝ} (hx : 0 < x) (hy : 0 < y) : x * muB x = y ↔ x = nuB y * y := by
  rw [xmuB hx.le]
  set s := Real.sqrt (1 / 4 + 1 / y) with hsdef
  have hs0 : 0 ≤ s := Real.sqrt_nonneg _
  have hs2 : s ^ 2 = 1 / 4 + 1 / y := sq_sqrt_quarter hy
  have h1x : 0 < 1 + x := by linarith
  unfold nuB
  rw [← hsdef]
  constructor
  · intro h
    have hq : x ^ 2 = y * (1 + x) := by field_simp at h; linarith
    -- (x/y - 1/2)^2 = s^2 and x/y - 1/2 >= 0
    have hxy : 1 / 2 ≤ x / y := by
      rw [le_div_iff₀ hy]; nlinarith
    have hsq : (x / y - 1 / 2) ^ 2 = s ^ 2 := by
      rw [hs2]; field_simp; nlinarith [hq]
    have : x / y - 1 / 2 = s := by
      have := (sq_eq_sq₀ (by linarith) hs0).mp hsq; exact this
    field_simp at this ⊢; linarith
  · intro h
    have hyy : y * (1 / y) = 1 := by field_simp
    rw [div_eq_iff h1x.ne', h]
    nlinarith [hs2, hyy]

/-- the explicit root: nu(y) y > 0 solves x mu(x) = y -/
theorem nuB_root {y : ℝ} (hy : 0 < y) : 0 < nuB y * y ∧ nuB y * y * muB (nuB y * y) = y := by
  have hpos : 0 < nuB y * y := mul_pos (by unfold nuB; positivity) hy
  exact ⟨hpos, (muB_inv_iff hpos hy).mpr rfl⟩

theorem xmuB_strictMono : StrictMonoOn (fun x => x * muB x) (Set.Ioi 0) := by
  intro a ha b hb hab
  simp only [Set.mem_Ioi] at ha hb
  simp only
  rw [xmuB ha.le, xmuB hb.le, div_lt_div_iff₀ (by linarith) (by linarith)]
  nlinarith [mul_pos ha hb, mul_pos ha ha, hab]

theorem xmuB_cont : ContinuousOn (fun x => x * muB x) (Set.Ioi 0) := by
  unfold muB
  apply ContinuousOn.mul continuousOn_id
  apply ContinuousOn.div continuousOn_id (continuousOn_const.add continuousOn_id)
  intro x hx
  simp only [Set.mem_Ioi] at hx
  have : (0 : ℝ) < 1 + x := by linarith
  simpa using this.ne'

/-- rule 4's statement: for g, g_N, a0 > 0, g^2/(a0 + g) = g_N iff g = nu(g_N/a0) g_N -/
theorem law_iff_nu {a0 gN g : ℝ} (ha : 0 < a0) (hg : 0 < g) (hgN : 0 < gN) :
    g ^ 2 / (a0 + g) = gN ↔ g = nuB (gN / a0) * gN := by
  have hx : 0 < g / a0 := div_pos hg ha
  have hy : 0 < gN / a0 := div_pos hgN ha
  have e1 : g ^ 2 / (a0 + g) = a0 * (g / a0 * muB (g / a0)) := by
    unfold muB; field_simp
  rw [e1]
  constructor
  · intro h
    have h' : g / a0 * muB (g / a0) = gN / a0 := by
      rw [eq_div_iff ha.ne']; linarith [h, mul_comm a0 (g / a0 * muB (g / a0))]
    have := (muB_inv_iff hx hy).mp h'
    field_simp at this; linarith
  · intro h
    have h' : g / a0 = nuB (gN / a0) * (gN / a0) := by rw [h]; ring
    have := (muB_inv_iff hx hy).mpr h'
    rw [this]; field_simp

/-- the AQUAL form: mu(g/a0) g = g_N iff g^2/(a0 + g) = g_N -/
theorem gauss_iff_law {a0 gN g : ℝ} (ha : 0 < a0) (hg : 0 < g) :
    muB (g / a0) * g = gN ↔ g ^ 2 / (a0 + g) = gN := by
  have : muB (g / a0) * g = g ^ 2 / (a0 + g) := by
    unfold muB; field_simp
  rw [this]

/-! ## S5: the Newtonian limit -/

theorem nuB_ge_one {y : ℝ} (hy : 0 < y) : 1 ≤ nuB y := by
  unfold nuB
  have : (1 : ℝ) / 2 ≤ Real.sqrt (1 / 4 + 1 / y) := by
    rw [show (1 : ℝ) / 2 = Real.sqrt (1 / 4) by
      rw [show (1 : ℝ) / 4 = (1 / 2) ^ 2 by norm_num, Real.sqrt_sq (by norm_num)]]
    exact Real.sqrt_le_sqrt (by have := one_div_pos.mpr hy; linarith)
  linarith

/-- S5 with an explicit bound: 0 <= nu(y) - 1 <= 1/y -/
theorem nuB_newton_bound {y : ℝ} (hy : 0 < y) : 0 ≤ nuB y - 1 ∧ nuB y - 1 ≤ 1 / y := by
  refine ⟨by linarith [nuB_ge_one hy], ?_⟩
  unfold nuB
  have hs := sq_sqrt_quarter hy
  have hs0 := Real.sqrt_nonneg (1 / 4 + 1 / y)
  have hiy : 0 < 1 / y := one_div_pos.mpr hy
  nlinarith [sq_nonneg (Real.sqrt (1 / 4 + 1 / y) - 1 / 2 - 1 / y)]

theorem nuB_newton : Tendsto nuB atTop (𝓝 1) := by
  have hinv : Tendsto (fun y : ℝ => 1 / y) atTop (𝓝 0) := by
    simpa using tendsto_inv_atTop_zero
  have hup : Tendsto (fun y : ℝ => 1 + 1 / y) atTop (𝓝 1) := by simpa using hinv.const_add 1
  refine tendsto_of_tendsto_of_tendsto_of_le_of_le' tendsto_const_nhds hup ?_ ?_
  · filter_upwards [eventually_gt_atTop 0] with y hy using nuB_ge_one hy
  · filter_upwards [eventually_gt_atTop 0] with y hy using by linarith [(nuB_newton_bound hy).2]

/-- S5 in physical variables: the law's fractional excess over Newton is at most a0/g_N -/
theorem newton_excess {a0 gN : ℝ} (ha : 0 < a0) (hgN : 0 < gN) :
    0 ≤ nuB (gN / a0) * gN - gN ∧ nuB (gN / a0) * gN - gN ≤ a0 := by
  have hy : 0 < gN / a0 := div_pos hgN ha
  obtain ⟨h0, h1⟩ := nuB_newton_bound hy
  refine ⟨by nlinarith, ?_⟩
  have : (nuB (gN / a0) - 1) * gN ≤ 1 / (gN / a0) * gN := mul_le_mul_of_nonneg_right h1 hgN.le
  have e : 1 / (gN / a0) * gN = a0 := by field_simp
  nlinarith

/-! ## S6: the deep limit -/

/-- nu(y) sqrt y = sqrt y / 2 + sqrt(y/4 + 1) for y > 0 -/
theorem nuB_mul_sqrt {y : ℝ} (hy : 0 < y) :
    nuB y * Real.sqrt y = Real.sqrt y / 2 + Real.sqrt (y / 4 + 1) := by
  unfold nuB
  rw [add_mul, ← Real.sqrt_mul (by positivity)]
  congr 1
  · ring
  · congr 1; field_simp

/-- S6: nu(y) sqrt(y) -> 1 as y -> 0+ (the deep-MOND limit, proved directly for form B's nu) -/
theorem nuB_deep : Tendsto (fun y => nuB y * Real.sqrt y) (𝓝[>] 0) (𝓝 1) := by
  have hc : ContinuousAt (fun y : ℝ => Real.sqrt y / 2 + Real.sqrt (y / 4 + 1)) 0 := by
    apply ContinuousAt.add
    · exact (Real.continuous_sqrt.continuousAt).div_const 2
    · exact (Real.continuous_sqrt.comp ((continuous_id.div_const 4).add continuous_const)).continuousAt
  have h0 : Real.sqrt (0 : ℝ) / 2 + Real.sqrt (0 / 4 + 1) = 1 := by simp
  have ht := hc.tendsto
  rw [h0] at ht
  refine (ht.mono_left nhdsWithin_le_nhds).congr' ?_
  filter_upwards [self_mem_nhdsWithin] with y hy
  exact (nuB_mul_sqrt hy).symm

/-- S6 in physical variables: g = nu(y) g_N equals [nu(y) sqrt y] sqrt(g_N a0) with y = g_N / a0, so
    g / sqrt(g_N a0) -> 1 in the deep regime -/
theorem deep_form {a0 gN : ℝ} (ha : 0 < a0) (hgN : 0 < gN) :
    nuB (gN / a0) * gN = (nuB (gN / a0) * Real.sqrt (gN / a0)) * Real.sqrt (gN * a0) := by
  rw [mul_assoc, ← Real.sqrt_mul (div_pos hgN ha).le]
  have : gN / a0 * (gN * a0) = gN ^ 2 := by field_simp
  rw [this, Real.sqrt_sq hgN.le]

/-! ## S14: health of the static law -/

/-- no ghost in the static kinetic term: F'(s) > 0 for s > 0 -/
theorem F_prime_pos {s : ℝ} (hs : 0 < s) : 0 < Real.sqrt s / (1 + Real.sqrt s) := by
  have := Real.sqrt_pos.mpr hs; positivity

/-- ellipticity of the AQUAL operator: d/dx [x mu(x)] = x (2 + x)/(1 + x)^2 > 0 for x > 0 -/
theorem ellipticity {x : ℝ} (hx : 0 < x) :
    HasDerivAt (fun t => t ^ 2 / (1 + t)) (x * (2 + x) / (1 + x) ^ 2) x ∧ 0 < x * (2 + x) / (1 + x) ^ 2 := by
  refine ⟨?_, by positivity⟩
  have h1 : (1 + x) ≠ 0 := by linarith
  have := ((hasDerivAt_pow 2 x).div ((hasDerivAt_id' x).const_add 1) h1)
  refine this.congr_deriv ?_
  norm_num
  field_simp
  ring

/-- y nu(y) = y/2 + sqrt(y^2/4 + y) -/
theorem ynu_eq {y : ℝ} (hy : 0 < y) : y * nuB y = y / 2 + Real.sqrt (y ^ 2 / 4 + y) := by
  unfold nuB
  have : Real.sqrt (y ^ 2 / 4 + y) = y * Real.sqrt (1 / 4 + 1 / y) := by
    rw [show y ^ 2 / 4 + y = y ^ 2 * (1 / 4 + 1 / y) by field_simp, Real.sqrt_mul (by positivity),
      Real.sqrt_sq hy.le]
  rw [this]; ring

/-- the derivative of y nu(y) -/
noncomputable def ynuDeriv (y : ℝ) : ℝ := 1 / 2 + (y / 2 + 1) / (2 * Real.sqrt (y ^ 2 / 4 + y))

theorem ynu_hasDeriv {y : ℝ} (hy : 0 < y) :
    HasDerivAt (fun t => t / 2 + Real.sqrt (t ^ 2 / 4 + t)) (ynuDeriv y) y := by
  have hq : 0 < y ^ 2 / 4 + y := by positivity
  have hin : HasDerivAt (fun t : ℝ => t ^ 2 / 4 + t) (y / 2 + 1) y := by
    have := ((hasDerivAt_pow 2 y).div_const 4).add (hasDerivAt_id' y)
    refine this.congr_deriv ?_
    norm_num
    try ring
  have := ((hasDerivAt_id y).div_const 2).add (hin.sqrt hq.ne')
  refine this.congr_deriv ?_
  unfold ynuDeriv; simp

/-- QUMOND well-posedness: (y nu(y))' > 1 for y > 0 (so the map g_N -> g is strictly increasing and invertible) -/
theorem ynu_deriv_gt_one {y : ℝ} (hy : 0 < y) : 1 < ynuDeriv y := by
  unfold ynuDeriv
  have hq : 0 < y ^ 2 / 4 + y := by positivity
  have hs : 0 < Real.sqrt (y ^ 2 / 4 + y) := Real.sqrt_pos.mpr hq
  have hs2 : Real.sqrt (y ^ 2 / 4 + y) ^ 2 = y ^ 2 / 4 + y := Real.sq_sqrt hq.le
  -- (y/2 + 1) > sqrt(y^2/4 + y) because (y/2+1)^2 = y^2/4 + y + 1
  have hlt : Real.sqrt (y ^ 2 / 4 + y) < y / 2 + 1 := by
    rw [Real.sqrt_lt' (by linarith)]; nlinarith
  have : 1 / 2 < (y / 2 + 1) / (2 * Real.sqrt (y ^ 2 / 4 + y)) := by
    rw [lt_div_iff₀ (by positivity)]; linarith
  linarith

/-- nu is strictly decreasing: nu'(y) = -1 / (2 y^2 sqrt(1/4 + 1/y)) < 0 -/
theorem nuB_hasDeriv {y : ℝ} (hy : 0 < y) :
    HasDerivAt nuB (-1 / (2 * y ^ 2 * Real.sqrt (1 / 4 + 1 / y))) y := by
  have hq : 0 < 1 / 4 + 1 / y := by positivity
  have hin : HasDerivAt (fun t : ℝ => 1 / 4 + 1 / t) (-1 / y ^ 2) y := by
    have := (hasDerivAt_inv hy.ne').const_add (1 / 4 : ℝ)
    refine (this.congr_deriv ?_).congr_of_eventuallyEq ?_
    · field_simp
    · filter_upwards with t; simp [one_div]
  have := (hin.sqrt hq.ne').const_add (1 / 2 : ℝ)
  refine this.congr_deriv ?_
  field_simp

theorem nuB_deriv_neg {y : ℝ} (hy : 0 < y) : -1 / (2 * y ^ 2 * Real.sqrt (1 / 4 + 1 / y)) < 0 := by
  have := sqrt_quarter_pos hy
  apply div_neg_of_neg_of_pos (by norm_num); positivity

end DRV1
