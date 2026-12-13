import QW4S14B_Foundations
import S14b_formdomain
import Mathlib.MeasureTheory.Integral.IntervalIntegral.IntegrationByParts
import Mathlib.Analysis.Calculus.Deriv.Pow
import Mathlib.Analysis.Calculus.Deriv.Inv
import Mathlib.Analysis.Complex.RealDeriv

/-!
# The shell's boundary conditions: outer trace certificate, natural Neumann, witnesses

Lane QW4_S14B_DOMAIN, 2026-12-11.  Criteria `FROZEN_CRITERIA.md` (`185b18f8d6`).

This module owns checks C5--C7 and C10 of the lane's frozen criteria.

* C5: the outer-face evaluation is controlled by the graph norm (the trace certificate),
  so the outer Dirichlet condition survives completion of the smooth core.  Built on
  `SPINE3.trace_eval_bound`, reused unedited; the bound is applied at the OUTER endpoint,
  where SPINE3's own comment mislabels it.
* C6: the natural (Neumann) condition `u' a = 0` at the FREE inner face is DERIVED from the
  weak equation tested against outer-Dirichlet data.  No inner-face condition is imposed on
  `u` or on the tests; the derivation exhibits the test `v r = b - r` that isolates the
  inner boundary term.
* C7: the explicit witness `u r = -r^2/6 - a^3/(3r)` with `f ≡ 1` satisfies every C6
  hypothesis and instantiates the derivation.
* C10: the angle-integrated face-trace lift with the physical `r^2 dr` weight.

`natural_neumann` is stated with interval-local continuity (`ContinuousOn u' (uIcc a b)`),
which is exactly what the integration by parts uses; `natural_neumann_continuous` is the
same conclusion under the stronger global-continuity hypotheses recorded in the criteria.
The frozen witness has a pole at `r = 0`, so the global reading cannot be instantiated by
it; this is recorded in `DEPARTURES.md` (D1).  No weakening: the global form is a corollary.

Lane words: PROVED (scope) for C5, C6, C7.  Standard axioms only; no unproved steps.
-/

noncomputable section

set_option linter.unusedVariables false
set_option linter.unusedSimpArgs false
set_option linter.unusedTactic false
set_option linter.unreachableTactic false

open MeasureTheory Set intervalIntegral
open scoped Interval ENNReal

namespace QW4.S14B

/-! ## C5: the outer-face trace certificate -/

/-- **C5**: evaluation of a difference of profiles at the OUTER face `b` is controlled by the
graph norm: `‖u b - v b‖^2 ≤ 2/(b-a) ∫ ‖u-v‖^2 + 2(b-a) ∫ ‖u'-v'‖^2`.  Consequently the
outer Dirichlet set is closed under graph-norm limits: the boundary condition survives the
completion of the smooth core.  Nothing is asserted about the inner face here. -/
theorem outer_face_trace_bound {u u' v v' : ℝ → ℂ} {a b : ℝ} (ha : 0 < a) (hab : a < b)
    (hu : ∀ x ∈ uIcc a b, HasDerivAt u (u' x) x)
    (hv : ∀ x ∈ uIcc a b, HasDerivAt v (v' x) x)
    (hu' : Continuous u') (hv' : Continuous v') (hcu : Continuous u) (hcv : Continuous v) :
    ‖u b - v b‖ ^ 2 ≤
      (2 / (b - a)) * (∫ x in a..b, ‖u x - v x‖ ^ 2) +
        2 * (b - a) * (∫ x in a..b, ‖u' x - v' x‖ ^ 2) := by
  have hder : ∀ x ∈ uIcc a b, HasDerivAt (fun y => u y - v y) (u' x - v' x) x := by
    intro x hx
    have h := (hu x hx).sub (hv x hx)
    convert h using 1
    all_goals with_unfolding_all rfl
  have hint : IntervalIntegrable (fun x => u' x - v' x) volume a b :=
    (hu'.sub hv').intervalIntegrable a b
  have h := SPINE3.trace_eval_bound hab hder hint (hcu.sub hcv) (hu'.sub hv')
  simpa [Pi.sub_apply, div_eq_mul_inv, mul_assoc] using h

/-- **C5, single-profile form**: the outer-face value of one profile is controlled by its
own `L²` and `L²`-derivative energies. -/
theorem face_trace_bound {u u' : ℝ → ℂ} {a b : ℝ} (ha : 0 < a) (hab : a < b)
    (hu : ∀ x ∈ uIcc a b, HasDerivAt u (u' x) x) (hu' : Continuous u') (hcu : Continuous u) :
    ‖u b‖ ^ 2 ≤ (2 / (b - a)) * (∫ x in a..b, ‖u x‖ ^ 2) +
      2 * (b - a) * (∫ x in a..b, ‖u' x‖ ^ 2) := by
  simpa using outer_face_trace_bound (v := fun _ => 0) (v' := fun _ => 0) ha hab hu
    (fun _ _ => hasDerivAt_const (x := _) (c := (0 : ℂ))) hu' continuous_const hcu
    continuous_const

/-- **C5, closure reading fixed in advance**: if two profiles have the same `L²` limit and
the same `L²`-derivative limit (graph-norm distance zero), then their outer-face values
agree.  The outer Dirichlet datum is therefore well defined on the completion of the smooth
core: the boundary condition survives completion.  No claim is made about the inner face. -/
theorem outer_face_eq_of_graph_zero {u u' v v' : ℝ → ℂ} {a b : ℝ}
    (ha : 0 < a) (hab : a < b)
    (hu : ∀ x ∈ uIcc a b, HasDerivAt u (u' x) x)
    (hv : ∀ x ∈ uIcc a b, HasDerivAt v (v' x) x)
    (hu' : Continuous u') (hv' : Continuous v') (hcu : Continuous u) (hcv : Continuous v)
    (hL2 : (∫ x in a..b, ‖u x - v x‖ ^ 2) = 0)
    (hH1 : (∫ x in a..b, ‖u' x - v' x‖ ^ 2) = 0) :
    u b = v b := by
  have h := outer_face_trace_bound ha hab hu hv hu' hv' hcu hcv
  rw [hL2, hH1] at h
  have hzero : ‖u b - v b‖ ^ 2 = 0 := by
    have : (2 / (b - a)) * 0 + 2 * (b - a) * 0 = 0 := by ring
    linarith [h, sq_nonneg ‖u b - v b‖]
  have hnorm : ‖u b - v b‖ = 0 := by
    exact pow_eq_zero_iff (n := 2) (by norm_num) |>.mp hzero
  exact sub_eq_zero.mp (norm_eq_zero.mp hnorm)

/-! ## C6: the natural Neumann condition at the free inner face -/

/-- **C6 (headline)**: the weak equation tested against EVERY outer-Dirichlet test
(`v b = 0`; no condition on `v a` anywhere) together with the interior Euler--Lagrange
identity forces `u' a = 0`: the natural (Neumann) condition at the free inner face.
The derivation uses the single test `v r = b - r`, whose inner value `b - a` is non-zero,
and in which the outer boundary term `b^2 u' b v b` vanishes identically. -/
theorem natural_neumann
    {a b : ℝ} (ha : 0 < a) (hab : a < b)
    {u u' u'' f : ℝ → ℂ}
    (hderiv : ∀ r ∈ uIcc a b, HasDerivAt u (u' r) r)
    (hderiv2 : ∀ r ∈ uIcc a b, HasDerivAt u' (u'' r) r)
    (hcu' : ContinuousOn u' (uIcc a b)) (hcu'' : ContinuousOn u'' (uIcc a b))
    (hf : Continuous f)
    (hel : ∀ r ∈ uIcc a b, 2 * r * u' r + r ^ 2 * u'' r = - (r ^ 2 * f r))
    (hweak : ∀ (v v' : ℝ → ℂ), (∀ r ∈ uIcc a b, HasDerivAt v (v' r) r) →
      ContinuousOn v (uIcc a b) → ContinuousOn v' (uIcc a b) → v b = 0 →
      ∫ r in a..b, r ^ 2 * u' r * v' r = ∫ r in a..b, r ^ 2 * f r * v r) :
    u' a = 0 := by
  -- the test function v r = b - r, v' = -1, with v b = 0 and v a = b - a ≠ 0
  set v : ℝ → ℂ := fun r => (b : ℂ) - (r : ℂ) with hv
  set v' : ℝ → ℂ := fun _ => -1 with hv'
  have hvderiv : ∀ r ∈ uIcc a b, HasDerivAt v (v' r) r := by
    intro r _
    have h1 : HasDerivAt (fun y : ℝ => (b : ℂ) - (y : ℂ)) (-1) r := by
      simpa using Complex.ofRealCLM.hasDerivAt.const_sub (b : ℂ)
    simpa [hv, hv'] using h1
  have hvcont : Continuous v := continuous_const.sub Complex.continuous_ofReal
  have hv'cont : Continuous v' := continuous_const
  have hvb : v b = 0 := by simp [hv]
  have hva : v a = ((b - a : ℝ) : ℂ) := by
    simp only [hv]
    push_cast
    ring
  have hweakv := hweak v v' hvderiv hvcont.continuousOn hv'cont.continuousOn hvb
  -- integration by parts with U = (r:ℂ)^2 u' and W = 2 (r:ℂ) u' + (r:ℂ)^2 u''
  have hUcont : ContinuousOn (fun r : ℝ => (r : ℂ) ^ 2 * u' r) (uIcc a b) :=
    (Complex.continuous_ofReal.continuousOn.pow 2).mul hcu'
  have hWcont : ContinuousOn
      (fun r : ℝ => 2 * (r : ℂ) * u' r + (r : ℂ) ^ 2 * u'' r) (uIcc a b) :=
    ((continuous_const.mul Complex.continuous_ofReal).continuousOn.mul hcu').add
      ((Complex.continuous_ofReal.continuousOn.pow 2).mul hcu'')
  have hUderiv : ∀ x ∈ Ioo (min a b) (max a b),
      HasDerivAt (fun r : ℝ => (r : ℂ) ^ 2 * u' r)
        (2 * (x : ℂ) * u' x + (x : ℂ) ^ 2 * u'' x) x := by
    intro x hx
    rw [min_eq_left hab.le, max_eq_right hab.le] at hx
    have hxI : x ∈ uIcc a b := by
      rw [uIcc_of_le hab.le]
      exact ⟨hx.1.le, hx.2.le⟩
    have hp : HasDerivAt (fun y : ℝ => y ^ 2) (2 * x) x := by
      simpa using hasDerivAt_pow 2 x
    have h := hp.smul (hderiv2 x hxI)
    convert h using 1
    all_goals first
      | with_unfolding_all rfl
      | (funext y
         change ↑y ^ 2 * u' y = (y ^ 2 : ℝ) • u' y
         rw [Complex.real_smul]
         push_cast
         ring)
      | (rw [Complex.real_smul, Complex.real_smul]
         push_cast
         ring)
  have hvderivI : ∀ x ∈ Ioo (min a b) (max a b), HasDerivAt v (v' x) x := by
    intro x hx
    rw [min_eq_left hab.le, max_eq_right hab.le] at hx
    have hxI : x ∈ uIcc a b := by
      rw [uIcc_of_le hab.le]
      exact ⟨hx.1.le, hx.2.le⟩
    exact hvderiv x hxI
  have hIBP := integral_mul_deriv_eq_deriv_mul_of_hasDerivAt
    (u := fun r : ℝ => (r : ℂ) ^ 2 * u' r)
    (u' := fun r : ℝ => 2 * (r : ℂ) * u' r + (r : ℂ) ^ 2 * u'' r)
    (v := v) (v' := v')
    hUcont hvcont.continuousOn hUderiv hvderivI
    (hWcont.intervalIntegrable) (hv'cont.intervalIntegrable a b)
  -- the pointwise Euler--Lagrange identity integrates to W = -r^2 f
  have hW_eq : ∀ r ∈ uIcc a b,
      (2 * (r : ℂ) * u' r + (r : ℂ) ^ 2 * u'' r) * v r =
        - (((r : ℂ) ^ 2 * f r) * v r) := by
    intro r hr
    have h := hel r hr
    rw [h]
    ring
  have hI : ∫ r in a..b, (2 * (r : ℂ) * u' r + (r : ℂ) ^ 2 * u'' r) * v r =
      - ∫ r in a..b, ((r : ℂ) ^ 2 * f r) * v r := by
    rw [← intervalIntegral.integral_neg]
    exact integral_congr hW_eq
  -- IBP with v b = 0 and v' = -1, v a = b - a
  have hIBP' : ∫ r in a..b, ((r : ℂ) ^ 2 * u' r) * v' r =
      - (((a : ℂ) ^ 2 * u' a) * v a)
        - ∫ r in a..b, (2 * (r : ℂ) * u' r + (r : ℂ) ^ 2 * u'' r) * v r := by
    rw [hIBP, hvb]
    ring
  -- combine: both sides equal ∫ U v'
  have hchain : ∫ r in a..b, ((r : ℂ) ^ 2 * u' r) * v' r =
      - (((a : ℂ) ^ 2 * u' a) * v a) + ∫ r in a..b, ((r : ℂ) ^ 2 * f r) * v r := by
    rw [hIBP', hI]
    ring
  have hchain2 : ∫ r in a..b, r ^ 2 * u' r * v' r =
      - (((a : ℂ) ^ 2 * u' a) * v a) + ∫ r in a..b, r ^ 2 * f r * v r := by
    rw [hchain]
  rw [hweakv] at hchain2
  -- hchain2 : J = -((a^2 u' a) v a) + J
  have hprod : ((a : ℂ) ^ 2 * u' a) * v a = 0 := by
    have hcancel : - (((a : ℂ) ^ 2 * u' a) * v a) = 0 := by
      have h5 : - (((a : ℂ) ^ 2 * u' a) * v a) + ∫ r in a..b, r ^ 2 * f r * v r =
          0 + ∫ r in a..b, r ^ 2 * f r * v r := by
        rw [← hchain2]
        ring
      exact add_right_cancel h5
    exact neg_eq_zero.mp hcancel
  rw [hva] at hprod
  rcases mul_eq_zero.mp hprod with h | h
  · rcases mul_eq_zero.mp h with h2 | h2
    · exact absurd h2 (pow_ne_zero 2 (Complex.ofReal_ne_zero.mpr (ne_of_gt ha)))
    · exact h2
  · exact absurd h (Complex.ofReal_ne_zero.mpr (ne_of_gt (sub_pos.mpr hab)))

/-- **C6, frozen form**: the same conclusion under the criteria's global-continuity
hypotheses.  The interval-local theorem above is the operative form (and the only form the
explicit witness can satisfy); this corollary has strictly stronger hypotheses, so nothing
is weakened.  Recorded as D1 in `DEPARTURES.md`. -/
theorem natural_neumann_continuous
    {a b : ℝ} (ha : 0 < a) (hab : a < b)
    {u u' u'' f : ℝ → ℂ}
    (hderiv : ∀ r ∈ uIcc a b, HasDerivAt u (u' r) r)
    (hderiv2 : ∀ r ∈ uIcc a b, HasDerivAt u' (u'' r) r)
    (hcu' : Continuous u') (hcu'' : Continuous u'')
    (hf : Continuous f)
    (hel : ∀ r ∈ uIcc a b, 2 * r * u' r + r ^ 2 * u'' r = - (r ^ 2 * f r))
    (hweak : ∀ (v v' : ℝ → ℂ), (∀ r ∈ uIcc a b, HasDerivAt v (v' r) r) →
      ContinuousOn v (uIcc a b) → ContinuousOn v' (uIcc a b) → v b = 0 →
      ∫ r in a..b, r ^ 2 * u' r * v' r = ∫ r in a..b, r ^ 2 * f r * v r) :
    u' a = 0 :=
  natural_neumann ha hab hderiv hderiv2 hcu'.continuousOn hcu''.continuousOn hf hel hweak

/-- **C6, companion identity**: the outer boundary term `b^2 u' b v b` vanishes identically
on outer-Dirichlet tests, because `v b = 0`.  This is the asymmetry that makes the outer
condition essential (Dirichlet data) and the inner one natural (Neumann, derived). -/
theorem outer_boundary_term_vanish {b : ℝ} {u' v : ℝ → ℂ} (hb : v b = 0) :
    ((b : ℂ) ^ 2 * u' b) * v b = 0 := by
  rw [hb, mul_zero]

/-! ## The weak equation from Euler--Lagrange plus the natural Neumann condition -/

/-- **The converse direction of C6**: the interior Euler--Lagrange identity together with
`u' a = 0` yields the weak equation against every outer-Dirichlet test.  This is what makes
the witness's weak hypothesis provable, and it exhibits the Neumann condition as exactly the
missing boundary datum of the weak formulation. -/
theorem weak_equation_of_euler_lagrange
    {a b : ℝ} (ha : 0 < a) (hab : a < b)
    {u' u'' f : ℝ → ℂ}
    (hderiv2 : ∀ r ∈ uIcc a b, HasDerivAt u' (u'' r) r)
    (hcu' : ContinuousOn u' (uIcc a b)) (hcu'' : ContinuousOn u'' (uIcc a b))
    (hel : ∀ r ∈ uIcc a b, 2 * r * u' r + r ^ 2 * u'' r = - (r ^ 2 * f r))
    (hneu : u' a = 0)
    {v v' : ℝ → ℂ} (hv : ∀ r ∈ uIcc a b, HasDerivAt v (v' r) r)
    (hcv : ContinuousOn v (uIcc a b)) (hcv' : ContinuousOn v' (uIcc a b)) (hvb : v b = 0) :
    ∫ r in a..b, r ^ 2 * u' r * v' r = ∫ r in a..b, r ^ 2 * f r * v r := by
  have hUcont : ContinuousOn (fun r : ℝ => (r : ℂ) ^ 2 * u' r) (uIcc a b) :=
    (Complex.continuous_ofReal.continuousOn.pow 2).mul hcu'
  have hWcont : ContinuousOn
      (fun r : ℝ => 2 * (r : ℂ) * u' r + (r : ℂ) ^ 2 * u'' r) (uIcc a b) :=
    ((continuous_const.mul Complex.continuous_ofReal).continuousOn.mul hcu').add
      ((Complex.continuous_ofReal.continuousOn.pow 2).mul hcu'')
  have hUderiv : ∀ x ∈ Ioo (min a b) (max a b),
      HasDerivAt (fun r : ℝ => (r : ℂ) ^ 2 * u' r)
        (2 * (x : ℂ) * u' x + (x : ℂ) ^ 2 * u'' x) x := by
    intro x hx
    rw [min_eq_left hab.le, max_eq_right hab.le] at hx
    have hxI : x ∈ uIcc a b := by
      rw [uIcc_of_le hab.le]
      exact ⟨hx.1.le, hx.2.le⟩
    have hp : HasDerivAt (fun y : ℝ => y ^ 2) (2 * x) x := by
      simpa using hasDerivAt_pow 2 x
    have h := hp.smul (hderiv2 x hxI)
    convert h using 1
    all_goals first
      | with_unfolding_all rfl
      | (funext y
         change ↑y ^ 2 * u' y = (y ^ 2 : ℝ) • u' y
         rw [Complex.real_smul]
         push_cast
         ring)
      | (rw [Complex.real_smul, Complex.real_smul]
         push_cast
         ring)
  have hvderivI : ∀ x ∈ Ioo (min a b) (max a b), HasDerivAt v (v' x) x := by
    intro x hx
    rw [min_eq_left hab.le, max_eq_right hab.le] at hx
    have hxI : x ∈ uIcc a b := by
      rw [uIcc_of_le hab.le]
      exact ⟨hx.1.le, hx.2.le⟩
    exact hv x hxI
  have hIBP := integral_mul_deriv_eq_deriv_mul_of_hasDerivAt
    (u := fun r : ℝ => (r : ℂ) ^ 2 * u' r)
    (u' := fun r : ℝ => 2 * (r : ℂ) * u' r + (r : ℂ) ^ 2 * u'' r)
    (v := v) (v' := v')
    hUcont hcv hUderiv hvderivI
    (hWcont.intervalIntegrable) (hcv'.intervalIntegrable)
  have hW_eq : ∀ r ∈ uIcc a b,
      (2 * (r : ℂ) * u' r + (r : ℂ) ^ 2 * u'' r) * v r =
        - (((r : ℂ) ^ 2 * f r) * v r) := by
    intro r hr
    have h := hel r hr
    rw [h]
    ring
  have hI : ∫ r in a..b, (2 * (r : ℂ) * u' r + (r : ℂ) ^ 2 * u'' r) * v r =
      - ∫ r in a..b, ((r : ℂ) ^ 2 * f r) * v r := by
    rw [← intervalIntegral.integral_neg]
    exact integral_congr hW_eq
  have hUa : ((a : ℂ) ^ 2 * u' a) * v a = 0 := by
    rw [hneu]
    ring
  have hmain : ∫ r in a..b, ((r : ℂ) ^ 2 * u' r) * v' r =
      ∫ r in a..b, ((r : ℂ) ^ 2 * f r) * v r := by
    rw [hIBP, hvb, hUa, hI]
    ring
  have hle : ∫ r in a..b, ((r : ℂ) ^ 2 * u' r) * v' r =
      ∫ r in a..b, (r : ℂ) ^ 2 * u' r * v' r := by
    exact integral_congr (fun r _ => by ring)
  have hri : ∫ r in a..b, ((r : ℂ) ^ 2 * f r) * v r =
      ∫ r in a..b, (r : ℂ) ^ 2 * f r * v r := by
    exact integral_congr (fun r _ => by ring)
  rw [← hle, hmain, hri]

/-! ## The weighted `L²` bound used by the angle-integrated certificate -/

/-- On `[a,b]` with `a > 0`, the weighted norm dominates the unweighted one:
`∫ ‖f‖^2 ≤ (1/a^2) ∫ r^2 ‖f‖^2`. -/
theorem weighted_l2_le {a b : ℝ} (ha : 0 < a) (hab : a ≤ b) {f : ℝ → ℂ}
    (hf : Continuous f) :
    ∫ r in a..b, ‖f r‖ ^ 2 ≤ (1 / a ^ 2) * (∫ r in a..b, r ^ 2 * ‖f r‖ ^ 2) := by
  have hcont : Continuous fun r : ℝ => r ^ 2 * ‖f r‖ ^ 2 :=
    (continuous_id.pow 2).mul (hf.norm.pow 2)
  have hmono : ∫ r in a..b, a ^ 2 * ‖f r‖ ^ 2 ≤ ∫ r in a..b, r ^ 2 * ‖f r‖ ^ 2 := by
    refine intervalIntegral.integral_mono_on hab ?_ (hcont.intervalIntegrable a b) ?_
    · exact ((hf.norm.pow 2).const_mul _).intervalIntegrable a b
    · intro r hr
      have hsq : a ^ 2 ≤ r ^ 2 := pow_le_pow_left₀ ha.le hr.1 2
      exact mul_le_mul_of_nonneg_right hsq (sq_nonneg _)
  rw [intervalIntegral.integral_const_mul] at hmono
  have ha2 : 0 < a ^ 2 := by positivity
  have hdiv : ∫ r in a..b, ‖f r‖ ^ 2 ≤ (∫ r in a..b, r ^ 2 * ‖f r‖ ^ 2) / a ^ 2 :=
    (le_div_iff₀ ha2).mpr (by rw [mul_comm]; exact hmono)
  rwa [show (1 / a ^ 2) * (∫ r in a..b, r ^ 2 * ‖f r‖ ^ 2) =
      (∫ r in a..b, r ^ 2 * ‖f r‖ ^ 2) / a ^ 2 by ring]

/-! ## C7: the explicit witness `u r = -r^2/6 - a^3/(3r)`, `f ≡ 1` -/

/-- Real radial profile `u r = -r^2/6 - a^3/(3r)`. -/
def witnessU (a : ℝ) (r : ℝ) : ℝ := -(r ^ 2) / 6 - a ^ 3 / (3 * r)

/-- Its derivative `u' r = -r/3 + a^3/(3r^2)`. -/
def witnessU' (a : ℝ) (r : ℝ) : ℝ := -r / 3 + a ^ 3 / (3 * r ^ 2)

/-- Its second derivative `u'' r = -1/3 - 2a^3/(3r^3)`. -/
def witnessU'' (a : ℝ) (r : ℝ) : ℝ := -1 / 3 - 2 * a ^ 3 / (3 * r ^ 3)

/-- Derivative of the witness profile: `u' = -r/3 + a^3/(3r^2)`. -/
theorem hasDerivAt_witnessU {a r : ℝ} (hr : r ≠ 0) :
    HasDerivAt (witnessU a) (witnessU' a r) r := by
  have h1 : HasDerivAt (fun r : ℝ => -(r ^ 2) / 6) (-r / 3) r := by
    have h := (hasDerivAt_pow 2 r).const_mul (-(1 / 6) : ℝ)
    convert h using 1
    all_goals first
      | with_unfolding_all rfl
      | (funext x; ring)
      | ring
  have h2 : HasDerivAt (fun r : ℝ => a ^ 3 / (3 * r)) (-(a ^ 3) / (3 * r ^ 2)) r := by
    have hinv : HasDerivAt (fun y : ℝ => y⁻¹) (-(r ^ 2)⁻¹) r := hasDerivAt_inv hr
    have h := hinv.const_mul (a ^ 3 / 3)
    convert h using 1
    all_goals first
      | with_unfolding_all rfl
      | (funext x; rw [div_eq_mul_inv]; ring)
      | (rw [div_eq_mul_inv, div_eq_mul_inv]; field_simp; ring)
      | (rw [div_eq_mul_inv, div_eq_mul_inv]; field_simp)
  have h := h1.sub h2
  convert h using 1
  all_goals first
    | with_unfolding_all rfl
    | (funext x; rw [witnessU]; ring)
    | (rw [witnessU']; ring)

/-- Second derivative of the witness profile: `u'' = -1/3 - 2a^3/(3r^3)`. -/
theorem hasDerivAt_witnessU' {a r : ℝ} (hr : r ≠ 0) :
    HasDerivAt (witnessU' a) (witnessU'' a r) r := by
  have h1 : HasDerivAt (fun r : ℝ => -r / 3) (-1 / 3) r := by
    have h := (hasDerivAt_id r).const_mul (-1 / 3 : ℝ)
    convert h using 1
    all_goals first
      | with_unfolding_all rfl
      | (funext x; simp only [id_eq]; ring)
      | ring
  have h2 : HasDerivAt (fun r : ℝ => a ^ 3 / (3 * r ^ 2)) (-2 * a ^ 3 / (3 * r ^ 3)) r := by
    have hnum : HasDerivAt (fun _ : ℝ => a ^ 3) 0 r := hasDerivAt_const (x := r) (c := a ^ 3)
    have hden : HasDerivAt (fun y : ℝ => 3 * y ^ 2) (3 * (2 * r)) r := by
      have h := (hasDerivAt_pow 2 r).const_mul (3 : ℝ)
      convert h using 1
      all_goals first
        | with_unfolding_all rfl
        | (funext x; ring)
        | ring
    have hden_ne : 3 * r ^ 2 ≠ 0 := by positivity
    have h := hnum.div hden hden_ne
    convert h using 1
    all_goals first
      | with_unfolding_all rfl
      | (funext x; ring)
      | (rw [div_eq_mul_inv, div_eq_mul_inv]; field_simp; ring)
      | (rw [div_eq_mul_inv, div_eq_mul_inv]; field_simp)
  have h := h1.add h2
  convert h using 1
  all_goals first
    | with_unfolding_all rfl
    | (funext x; rw [witnessU']; ring)
    | (rw [witnessU'']; ring)

/-- Continuity of `u'` on the shell interval. -/
theorem continuousOn_witnessU' {a b : ℝ} (ha : 0 < a) (hab : a ≤ b) :
    ContinuousOn (witnessU' a) (uIcc a b) := by
  have h1 : ContinuousOn (fun r : ℝ => -r / 3) (uIcc a b) := by fun_prop
  have h2 : ContinuousOn (fun r : ℝ => a ^ 3 / (3 * r ^ 2)) (uIcc a b) := by
    refine ContinuousOn.div continuousOn_const (by fun_prop) ?_
    intro r hr
    have hra : a ≤ r := by rw [uIcc_of_le hab] at hr; exact hr.1
    have hr0 : r ≠ 0 := ne_of_gt (ha.trans_le hra)
    positivity
  exact h1.add h2

/-- Continuity of `u''` on the shell interval. -/
theorem continuousOn_witnessU'' {a b : ℝ} (ha : 0 < a) (hab : a ≤ b) :
    ContinuousOn (witnessU'' a) (uIcc a b) := by
  have h1 : ContinuousOn (fun _ : ℝ => (-1 / 3 : ℝ)) (uIcc a b) := continuousOn_const
  have h2 : ContinuousOn (fun r : ℝ => 2 * a ^ 3 / (3 * r ^ 3)) (uIcc a b) := by
    refine ContinuousOn.div continuousOn_const (by fun_prop) ?_
    intro r hr
    have hra : a ≤ r := by rw [uIcc_of_le hab] at hr; exact hr.1
    have hr0 : r ≠ 0 := ne_of_gt (ha.trans_le hra)
    positivity
  exact h1.sub h2

/-- The witness derivative vanishes at the inner face: `-a/3 + a^3/(3a^2) = 0`. -/
theorem witnessU'_at_a {a : ℝ} (ha : 0 < a) : witnessU' a a = 0 := by
  have ha0 : a ≠ 0 := ne_of_gt ha
  simp only [witnessU']
  field_simp
  ring

/-- **C7**: every hypothesis of C6 holds at the explicit witness (`f ≡ 1`): the derivative
data, the interval continuity, the Euler--Lagrange identity `2r u' + r^2 u'' = -r^2`, and
the weak equation against every outer-Dirichlet test.  All identities are definitional
rational computations (`field_simp`/`ring`), no numeric approximation. -/
theorem witness_hypotheses {a b : ℝ} (ha : 0 < a) (hab : a < b) :
    (∀ r ∈ uIcc a b, HasDerivAt (fun r => (witnessU a r : ℂ)) (witnessU' a r : ℂ) r) ∧
    (∀ r ∈ uIcc a b, HasDerivAt (fun r => (witnessU' a r : ℂ)) (witnessU'' a r : ℂ) r) ∧
    ContinuousOn (fun r => (witnessU' a r : ℂ)) (uIcc a b) ∧
    ContinuousOn (fun r => (witnessU'' a r : ℂ)) (uIcc a b) ∧
    (∀ r ∈ uIcc a b,
      2 * r * (witnessU' a r : ℂ) + r ^ 2 * (witnessU'' a r : ℂ) = - (r ^ 2 * (1 : ℂ))) ∧
    (∀ (v v' : ℝ → ℂ), (∀ r ∈ uIcc a b, HasDerivAt v (v' r) r) →
      ContinuousOn v (uIcc a b) → ContinuousOn v' (uIcc a b) → v b = 0 →
      ∫ r in a..b, r ^ 2 * (witnessU' a r : ℂ) * v' r =
        ∫ r in a..b, r ^ 2 * (1 : ℂ) * v r) := by
  have hd1 : ∀ r ∈ uIcc a b,
      HasDerivAt (fun r => (witnessU a r : ℂ)) (witnessU' a r : ℂ) r := by
    intro r hr
    have hra : a ≤ r := by rw [uIcc_of_le hab.le] at hr; exact hr.1
    exact (hasDerivAt_witnessU (ne_of_gt (ha.trans_le hra))).ofReal_comp
  have hd2 : ∀ r ∈ uIcc a b,
      HasDerivAt (fun r => (witnessU' a r : ℂ)) (witnessU'' a r : ℂ) r := by
    intro r hr
    have hra : a ≤ r := by rw [uIcc_of_le hab.le] at hr; exact hr.1
    exact (hasDerivAt_witnessU' (ne_of_gt (ha.trans_le hra))).ofReal_comp
  have hc1 : ContinuousOn (fun r => (witnessU' a r : ℂ)) (uIcc a b) :=
    Complex.continuous_ofReal.comp_continuousOn (continuousOn_witnessU' ha hab.le)
  have hc2 : ContinuousOn (fun r => (witnessU'' a r : ℂ)) (uIcc a b) :=
    Complex.continuous_ofReal.comp_continuousOn (continuousOn_witnessU'' ha hab.le)
  have hel : ∀ r ∈ uIcc a b,
      2 * r * (witnessU' a r : ℂ) + r ^ 2 * (witnessU'' a r : ℂ) = - (r ^ 2 * (1 : ℂ)) := by
    intro r hr
    have hra : a ≤ r := by rw [uIcc_of_le hab.le] at hr; exact hr.1
    have hr0 : r ≠ 0 := ne_of_gt (ha.trans_le hra)
    have hid : 2 * r * witnessU' a r + r ^ 2 * witnessU'' a r = -(r ^ 2) := by
      simp only [witnessU', witnessU'']
      field_simp
      ring
    calc 2 * r * (witnessU' a r : ℂ) + r ^ 2 * (witnessU'' a r : ℂ)
        = ((2 * r * witnessU' a r + r ^ 2 * witnessU'' a r : ℝ) : ℂ) := by
          push_cast
          ring
      _ = ((-(r ^ 2) : ℝ) : ℂ) := by rw [hid]
      _ = - (r ^ 2 * (1 : ℂ)) := by push_cast; ring
  have hneu : (fun r => (witnessU' a r : ℂ)) a = 0 := by
    have h := witnessU'_at_a ha
    simp [h]
  have hweak : ∀ (v v' : ℝ → ℂ), (∀ r ∈ uIcc a b, HasDerivAt v (v' r) r) →
      ContinuousOn v (uIcc a b) → ContinuousOn v' (uIcc a b) → v b = 0 →
      ∫ r in a..b, r ^ 2 * (witnessU' a r : ℂ) * v' r =
        ∫ r in a..b, r ^ 2 * (1 : ℂ) * v r := by
    intro v v' hv hcv hcv' hvb
    exact weak_equation_of_euler_lagrange (f := fun _ => (1 : ℂ)) ha hab hd2 hc1 hc2 hel
      hneu hv hcv hcv' hvb
  exact ⟨hd1, hd2, hc1, hc2, hel, hweak⟩

/-- **C7, C6 instantiated at the witness**: applying the natural-Neumann derivation to the
explicit witness yields `u' a = 0` (which also follows by direct computation). -/
theorem witness_natural_neumann {a b : ℝ} (ha : 0 < a) (hab : a < b) :
    (witnessU' a a : ℂ) = 0 := by
  obtain ⟨hd1, hd2, hc1, hc2, hel, hweak⟩ := witness_hypotheses ha hab
  exact natural_neumann ha hab hd1 hd2 hc1 hc2 continuous_const hel hweak

/-! ## C10: the angle-integrated face-trace lift -/

/-- **C10 (stretch)**: integrating the C5 bound over a finite angular measure with the
physical `r^2 dr` weight.  The coefficient pair is explicit:
`2/(a^2(b-a))` on the field energy and `2(b-a)/a^2` on the derivative energy. -/
theorem angular_face_trace {Θ : Type*} [MeasurableSpace Θ] (ν : Measure Θ) [IsFiniteMeasure ν]
    {a b : ℝ} (ha : 0 < a) (hab : a < b)
    {u u' : Θ → ℝ → ℂ}
    (hderiv : ∀ θ r, r ∈ uIcc a b → HasDerivAt (u θ) (u' θ r) r)
    (hcu : ∀ θ, Continuous (u θ)) (hcu' : ∀ θ, Continuous (u' θ))
    (hu : Integrable (fun θ => ∫ r in a..b, r ^ 2 * ‖u θ r‖ ^ 2) ν)
    (hu' : Integrable (fun θ => ∫ r in a..b, r ^ 2 * ‖u' θ r‖ ^ 2) ν)
    (hface : Integrable (fun θ => ‖u θ b‖ ^ 2) ν) :
    ∫ θ, ‖u θ b‖ ^ 2 ∂ν ≤
      (2 / (a ^ 2 * (b - a))) * (∫ θ, (∫ r in a..b, r ^ 2 * ‖u θ r‖ ^ 2) ∂ν) +
        (2 * (b - a) / a ^ 2) * (∫ θ, (∫ r in a..b, r ^ 2 * ‖u' θ r‖ ^ 2) ∂ν) := by
  have hpt : ∀ θ, ‖u θ b‖ ^ 2 ≤
      (2 / (a ^ 2 * (b - a))) * (∫ r in a..b, r ^ 2 * ‖u θ r‖ ^ 2) +
        (2 * (b - a) / a ^ 2) * (∫ r in a..b, r ^ 2 * ‖u' θ r‖ ^ 2) := by
    intro θ
    have h1 := face_trace_bound ha hab (hderiv θ) (hcu' θ) (hcu θ)
    have h2 := weighted_l2_le ha hab.le (hcu θ)
    have h3 := weighted_l2_le ha hab.le (hcu' θ)
    have hI2 : (2 / (b - a)) * (∫ r in a..b, ‖u θ r‖ ^ 2) ≤
        (2 / (a ^ 2 * (b - a))) * (∫ r in a..b, r ^ 2 * ‖u θ r‖ ^ 2) := by
      calc (2 / (b - a)) * (∫ r in a..b, ‖u θ r‖ ^ 2)
          ≤ (2 / (b - a)) * ((1 / a ^ 2) * (∫ r in a..b, r ^ 2 * ‖u θ r‖ ^ 2)) :=
            mul_le_mul_of_nonneg_left h2 (by positivity)
        _ = (2 / (a ^ 2 * (b - a))) * (∫ r in a..b, r ^ 2 * ‖u θ r‖ ^ 2) := by
            field_simp
    have hJ2 : 2 * (b - a) * (∫ r in a..b, ‖u' θ r‖ ^ 2) ≤
        (2 * (b - a) / a ^ 2) * (∫ r in a..b, r ^ 2 * ‖u' θ r‖ ^ 2) := by
      calc 2 * (b - a) * (∫ r in a..b, ‖u' θ r‖ ^ 2)
          ≤ 2 * (b - a) * ((1 / a ^ 2) * (∫ r in a..b, r ^ 2 * ‖u' θ r‖ ^ 2)) :=
            mul_le_mul_of_nonneg_left h3 (by positivity)
        _ = (2 * (b - a) / a ^ 2) * (∫ r in a..b, r ^ 2 * ‖u' θ r‖ ^ 2) := by
            field_simp
    calc ‖u θ b‖ ^ 2
        ≤ (2 / (b - a)) * (∫ r in a..b, ‖u θ r‖ ^ 2) +
            2 * (b - a) * (∫ r in a..b, ‖u' θ r‖ ^ 2) := h1
      _ ≤ (2 / (a ^ 2 * (b - a))) * (∫ r in a..b, r ^ 2 * ‖u θ r‖ ^ 2) +
            (2 * (b - a) / a ^ 2) * (∫ r in a..b, r ^ 2 * ‖u' θ r‖ ^ 2) :=
          add_le_add hI2 hJ2
  have hIntR : Integrable (fun θ =>
      (2 / (a ^ 2 * (b - a))) * (∫ r in a..b, r ^ 2 * ‖u θ r‖ ^ 2) +
        (2 * (b - a) / a ^ 2) * (∫ r in a..b, r ^ 2 * ‖u' θ r‖ ^ 2)) ν :=
    (hu.const_mul _).add (hu'.const_mul _)
  have hmono := integral_mono hface hIntR hpt
  have hR : ∫ θ, ((2 / (a ^ 2 * (b - a))) * (∫ r in a..b, r ^ 2 * ‖u θ r‖ ^ 2) +
      (2 * (b - a) / a ^ 2) * (∫ r in a..b, r ^ 2 * ‖u' θ r‖ ^ 2)) ∂ν =
      (2 / (a ^ 2 * (b - a))) * (∫ θ, (∫ r in a..b, r ^ 2 * ‖u θ r‖ ^ 2) ∂ν) +
        (2 * (b - a) / a ^ 2) * (∫ θ, (∫ r in a..b, r ^ 2 * ‖u' θ r‖ ^ 2) ∂ν) := by
    rw [integral_add (hu.const_mul _) (hu'.const_mul _), MeasureTheory.integral_const_mul,
      MeasureTheory.integral_const_mul]
  rwa [hR] at hmono

/-- **C10 in the frozen single-constant shape**: with
`C(a,b) = 2/(a^2(b-a)) + 2(b-a)/a^2` the two-coefficient certificate is dominated by one
constant times the sum of the two energies. -/
theorem angular_face_trace_frozen {Θ : Type*} [MeasurableSpace Θ] (ν : Measure Θ)
    [IsFiniteMeasure ν] {a b : ℝ} (ha : 0 < a) (hab : a < b)
    {u u' : Θ → ℝ → ℂ}
    (hderiv : ∀ θ r, r ∈ uIcc a b → HasDerivAt (u θ) (u' θ r) r)
    (hcu : ∀ θ, Continuous (u θ)) (hcu' : ∀ θ, Continuous (u' θ))
    (hu : Integrable (fun θ => ∫ r in a..b, r ^ 2 * ‖u θ r‖ ^ 2) ν)
    (hu' : Integrable (fun θ => ∫ r in a..b, r ^ 2 * ‖u' θ r‖ ^ 2) ν)
    (hface : Integrable (fun θ => ‖u θ b‖ ^ 2) ν) :
    ∫ θ, ‖u θ b‖ ^ 2 ∂ν ≤
      (2 / (a ^ 2 * (b - a)) + 2 * (b - a) / a ^ 2) *
        ((∫ θ, (∫ r in a..b, r ^ 2 * ‖u θ r‖ ^ 2) ∂ν) +
          (∫ θ, (∫ r in a..b, r ^ 2 * ‖u' θ r‖ ^ 2) ∂ν)) := by
  have h := angular_face_trace ν ha hab hderiv hcu hcu' hu hu' hface
  set F := ∫ θ, (∫ r in a..b, r ^ 2 * ‖u θ r‖ ^ 2) ∂ν with hF
  set G := ∫ θ, (∫ r in a..b, r ^ 2 * ‖u' θ r‖ ^ 2) ∂ν with hG
  have hF0 : 0 ≤ F :=
    integral_nonneg fun θ => intervalIntegral.integral_nonneg hab.le fun r _ => by positivity
  have hG0 : 0 ≤ G :=
    integral_nonneg fun θ => intervalIntegral.integral_nonneg hab.le fun r _ => by positivity
  have hC : 0 ≤ 2 / (a ^ 2 * (b - a)) := by positivity
  have hD : 0 ≤ 2 * (b - a) / a ^ 2 := by positivity
  have e1 : (2 / (a ^ 2 * (b - a))) * F ≤
      (2 / (a ^ 2 * (b - a)) + 2 * (b - a) / a ^ 2) * F :=
    mul_le_mul_of_nonneg_right (le_add_of_nonneg_right hD) hF0
  have e2 : (2 * (b - a) / a ^ 2) * G ≤
      (2 / (a ^ 2 * (b - a)) + 2 * (b - a) / a ^ 2) * G :=
    mul_le_mul_of_nonneg_right (le_add_of_nonneg_left hC) hG0
  calc ∫ θ, ‖u θ b‖ ^ 2 ∂ν
      ≤ (2 / (a ^ 2 * (b - a))) * F + (2 * (b - a) / a ^ 2) * G := h
    _ ≤ (2 / (a ^ 2 * (b - a)) + 2 * (b - a) / a ^ 2) * F +
          (2 / (a ^ 2 * (b - a)) + 2 * (b - a) / a ^ 2) * G := add_le_add e1 e2
    _ = (2 / (a ^ 2 * (b - a)) + 2 * (b - a) / a ^ 2) * (F + G) := by ring

end QW4.S14B

-- qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
