import Mathlib.Analysis.Calculus.ParametricIntervalIntegral
import Mathlib.MeasureTheory.Integral.IntervalIntegral.IntegrationByParts
import Mathlib.Analysis.Calculus.BumpFunction.InnerProduct
import Mathlib.Analysis.Calculus.ContDiff.Deriv

/-!
# ELV1.Variation — the one-dimensional calculus of variations (step S2b, generic part)

Lane ELV1 (closure_2026_12_10/ELV1_variation_and_bianchi/FROZEN_CRITERIA.md). Carl's decision (2026-12-10).
Information only; kappa = 1/2 and 5.41 FITTED.

For the action  S[psi] = integral_a^b ( k(r) L(psi'(r)) + j(r) psi(r) ) dr :

* `first_variation` (E1a): for phi C^1 on [a, b] and eta C^1 on R, d/dt S[phi + t eta] at t = 0 exists and equals
  integral (k L'(phi') eta' + j eta). Differentiation under the integral sign by Mathlib's
  `intervalIntegral.hasDerivAt_integral_of_dominated_loc_of_deriv_le`, with the bound taken from compactness.
* `first_variation_EL` (E1b): if the flux J = k L'(phi') has a derivative J' on [a, b], continuous there, and eta
  vanishes at a and b, the first variation is integral eta (j - J') (Mathlib's integration by parts).
* `fundamental_lemma` (E1c): a function continuous on [a, b] whose integral against every C^1 eta vanishing at a and b
  is zero, is zero on [a, b]. Test functions: Mathlib's smooth bump functions `ContDiffBump`. (Mathlib has no
  fundamental lemma of the calculus of variations in this form; it is proved here.)
* `stationary_iff_EL` (E1d): phi is stationary (first variation zero for every such eta) iff J' = j on [a, b].

Regularity, stated as hypotheses: L differentiable at every real with L' continuous (L is C^1 on R); k, j
continuous on [a, b]; phi differentiable at every point of [a, b] with phi' continuous there; for E1b and E1d, the
flux J has a derivative at every point of [a, b] that is continuous on [a, b] (this is where phi C^2 enters).
-/

open Set Filter Topology MeasureTheory intervalIntegral

namespace ELV1

/-- the action S[psi] = integral_a^b ( k L(psi') + j psi ) -/
noncomputable def action (k j L : ℝ → ℝ) (a b : ℝ) (ψ : ℝ → ℝ) : ℝ :=
  ∫ r in a..b, (k r * L (deriv ψ r) + j r * ψ r)

/-- an admissible variation: C^1 on R, zero at both ends -/
def IsTest (a b : ℝ) (η η1 : ℝ → ℝ) : Prop :=
  (∀ r, HasDerivAt η (η1 r) r) ∧ Continuous η1 ∧ η a = 0 ∧ η b = 0

/-- phi is stationary for S on [a, b]: the first variation vanishes for every admissible variation -/
def Stationary (k j L : ℝ → ℝ) (a b : ℝ) (φ : ℝ → ℝ) : Prop :=
  ∀ η η1 : ℝ → ℝ, IsTest a b η η1 →
    HasDerivAt (fun t => action k j L a b (fun r => φ r + t * η r)) 0 0

theorem action_var_eq {k j L φ φ1 η η1 : ℝ → ℝ} {a b : ℝ}
    (hφ : ∀ r ∈ uIcc a b, HasDerivAt φ (φ1 r) r) (hη : ∀ r, HasDerivAt η (η1 r) r) (t : ℝ) :
    action k j L a b (fun r => φ r + t * η r) =
      ∫ r in a..b, (k r * L (φ1 r + t * η1 r) + j r * (φ r + t * η r)) := by
  unfold action
  refine integral_congr (fun r hr => ?_)
  have hd : HasDerivAt (fun r => φ r + t * η r) (φ1 r + t * η1 r) r := (hφ r hr).add ((hη r).const_mul t)
  simp only
  rw [hd.deriv]

theorem aesm_of_contOn {f : ℝ → ℝ} {a b : ℝ} (hf : ContinuousOn f (uIcc a b)) :
    AEStronglyMeasurable f (volume.restrict (Set.uIoc a b)) :=
  (hf.intervalIntegrable (μ := volume)).def'.aestronglyMeasurable

/-- E1a: the first variation, by differentiation under the integral sign -/
theorem first_variation {k j L L' φ φ1 η η1 : ℝ → ℝ} {a b : ℝ}
    (hL : ∀ p, HasDerivAt L (L' p) p) (hL' : Continuous L')
    (hk : ContinuousOn k (uIcc a b)) (hj : ContinuousOn j (uIcc a b))
    (hφ : ∀ r ∈ uIcc a b, HasDerivAt φ (φ1 r) r) (hφ1 : ContinuousOn φ1 (uIcc a b))
    (hη : ∀ r, HasDerivAt η (η1 r) r) (hη1 : Continuous η1) :
    HasDerivAt (fun t => action k j L a b (fun r => φ r + t * η r))
      (∫ r in a..b, (k r * L' (φ1 r) * η1 r + j r * η r)) 0 := by
  have hφc : ContinuousOn φ (uIcc a b) := fun r hr => (hφ r hr).continuousAt.continuousWithinAt
  have hηc : Continuous η := continuous_iff_continuousAt.2 fun r => (hη r).continuousAt
  have hL'c : Continuous L := continuous_iff_continuousAt.2 fun p => (hL p).continuousAt
  have hfun : (fun t => action k j L a b (fun r => φ r + t * η r)) =
      fun t => ∫ r in a..b, (k r * L (φ1 r + t * η1 r) + j r * (φ r + t * η r)) := by
    funext t; exact action_var_eq hφ hη t
  rw [hfun]
  set K : Set (ℝ × ℝ) := Metric.closedBall (0 : ℝ) 1 ×ˢ uIcc a b with hKdef
  have hKc : IsCompact K := (isCompact_closedBall _ _).prod isCompact_uIcc
  have h2 : MapsTo Prod.snd K (uIcc a b) := fun q hq => hq.2
  have hF'c : ContinuousOn
      (fun q : ℝ × ℝ => k q.2 * L' (φ1 q.2 + q.1 * η1 q.2) * η1 q.2 + j q.2 * η q.2) K := by
    have hk' : ContinuousOn (fun q : ℝ × ℝ => k q.2) K := hk.comp continuousOn_snd h2
    have hj' : ContinuousOn (fun q : ℝ × ℝ => j q.2) K := hj.comp continuousOn_snd h2
    have hφ1' : ContinuousOn (fun q : ℝ × ℝ => φ1 q.2) K := hφ1.comp continuousOn_snd h2
    have hη1' : ContinuousOn (fun q : ℝ × ℝ => η1 q.2) K :=
      (hη1.comp continuous_snd).continuousOn
    have hη' : ContinuousOn (fun q : ℝ × ℝ => η q.2) K := (hηc.comp continuous_snd).continuousOn
    have harg : ContinuousOn (fun q : ℝ × ℝ => φ1 q.2 + q.1 * η1 q.2) K :=
      hφ1'.add (continuousOn_fst.mul hη1')
    exact ((hk'.mul (hL'.comp_continuousOn harg)).mul hη1').add (hj'.mul hη')
  obtain ⟨C, hC⟩ := hKc.exists_bound_of_continuousOn hF'c
  have hFt : ∀ t : ℝ, ContinuousOn (fun r => k r * L (φ1 r + t * η1 r) + j r * (φ r + t * η r))
      (uIcc a b) := fun t =>
    (hk.mul (hL'c.comp_continuousOn (hφ1.add (continuousOn_const.mul hη1.continuousOn)))).add
      (hj.mul (hφc.add (continuousOn_const.mul hηc.continuousOn)))
  have hF't : ∀ t : ℝ, ContinuousOn (fun r => k r * L' (φ1 r + t * η1 r) * η1 r + j r * η r)
      (uIcc a b) := fun t =>
    ((hk.mul (hL'.comp_continuousOn (hφ1.add (continuousOn_const.mul hη1.continuousOn)))).mul
      hη1.continuousOn).add (hj.mul hηc.continuousOn)
  have key := hasDerivAt_integral_of_dominated_loc_of_deriv_le (μ := volume) (a := a) (b := b)
    (x₀ := (0 : ℝ)) (s := Metric.ball (0 : ℝ) 1) (bound := fun _ => C)
    (F := fun t r => k r * L (φ1 r + t * η1 r) + j r * (φ r + t * η r))
    (F' := fun t r => k r * L' (φ1 r + t * η1 r) * η1 r + j r * η r)
    (Metric.ball_mem_nhds 0 one_pos)
    (Eventually.of_forall fun t => aesm_of_contOn (hFt t))
    ((hFt 0).intervalIntegrable)
    (aesm_of_contOn (hF't 0))
    (Eventually.of_forall fun r hr x hx =>
      hC (x, r) ⟨Metric.ball_subset_closedBall hx, uIoc_subset_uIcc hr⟩)
    intervalIntegrable_const
    (Eventually.of_forall fun r _ x _ => by
      have h1 : HasDerivAt (fun x => φ1 r + x * η1 r) (η1 r) x := by
        simpa using ((hasDerivAt_id x).mul_const (η1 r)).const_add (φ1 r)
      have h3 : HasDerivAt (fun x => φ r + x * η r) (η r) x := by
        simpa using ((hasDerivAt_id x).mul_const (η r)).const_add (φ r)
      have h2 := (((hL _).comp x h1).const_mul (k r)).add (h3.const_mul (j r))
      refine h2.congr_deriv ?_
      ring)
  have e : (∫ r in a..b, k r * L' (φ1 r + 0 * η1 r) * η1 r + j r * η r) =
      ∫ r in a..b, (k r * L' (φ1 r) * η1 r + j r * η r) := by
    simp only [zero_mul, add_zero]
  rw [← e]
  exact key.2

/-- E1b: after integration by parts, the first variation is integral eta (j - J') -/
theorem first_variation_EL {k j L L' J' φ φ1 η η1 : ℝ → ℝ} {a b : ℝ}
    (hL : ∀ p, HasDerivAt L (L' p) p) (hL' : Continuous L')
    (hk : ContinuousOn k (uIcc a b)) (hj : ContinuousOn j (uIcc a b))
    (hφ : ∀ r ∈ uIcc a b, HasDerivAt φ (φ1 r) r) (hφ1 : ContinuousOn φ1 (uIcc a b))
    (hJ : ∀ r ∈ uIcc a b, HasDerivAt (fun s => k s * L' (φ1 s)) (J' r) r)
    (hJ' : ContinuousOn J' (uIcc a b))
    (hη : ∀ r, HasDerivAt η (η1 r) r) (hη1 : Continuous η1) (ha : η a = 0) (hb : η b = 0) :
    HasDerivAt (fun t => action k j L a b (fun r => φ r + t * η r))
      (∫ r in a..b, η r * (j r - J' r)) 0 := by
  refine (first_variation hL hL' hk hj hφ hφ1 hη hη1).congr_deriv ?_
  have hηc : Continuous η := continuous_iff_continuousAt.2 fun r => (hη r).continuousAt
  have ibp := integral_mul_deriv_eq_deriv_mul hJ (fun r _ => hη r) (hJ'.intervalIntegrable)
    (hη1.intervalIntegrable a b)
  rw [ha, hb, mul_zero, mul_zero, sub_zero, zero_sub] at ibp
  have hJc : ContinuousOn (fun s => k s * L' (φ1 s)) (uIcc a b) :=
    fun r hr => (hJ r hr).continuousAt.continuousWithinAt
  have i1 : IntervalIntegrable (fun r => k r * L' (φ1 r) * η1 r) volume a b :=
    (hJc.mul hη1.continuousOn).intervalIntegrable
  have i2 : IntervalIntegrable (fun r => j r * η r) volume a b :=
    (hj.mul hηc.continuousOn).intervalIntegrable
  have i3 : IntervalIntegrable (fun r => J' r * η r) volume a b :=
    (hJ'.mul hηc.continuousOn).intervalIntegrable
  rw [integral_add i1 i2, ibp]
  have : (∫ r in a..b, η r * (j r - J' r)) = (∫ r in a..b, j r * η r) - ∫ r in a..b, J' r * η r := by
    rw [← integral_sub i2 i3]
    congr 1; funext r; ring
  rw [this]; ring

/-- a smooth bump inside (a, b) where E > 0 gives a test function with a positive integral -/
theorem bump_test_pos {a b : ℝ} {E : ℝ → ℝ} (hE : ContinuousOn E (Icc a b)) {r0 : ℝ}
    (hr0 : r0 ∈ Ioo a b) (hpos : 0 < E r0) :
    ∃ η η1 : ℝ → ℝ, IsTest a b η η1 ∧ 0 < ∫ r in a..b, η r * E r := by
  have hEc : ContinuousAt E r0 := hE.continuousAt (Icc_mem_nhds hr0.1 hr0.2)
  obtain ⟨ε, hε, hεE⟩ := Metric.eventually_nhds_iff.1 (hEc.eventually (lt_mem_nhds hpos))
  set δ := min ε (min (r0 - a) (b - r0)) with hδdef
  have hδ : 0 < δ := lt_min hε (lt_min (by linarith [hr0.1]) (by linarith [hr0.2]))
  have hδε : δ ≤ ε := min_le_left _ _
  have hδa : a ≤ r0 - δ := by
    have h1 : δ ≤ min (r0 - a) (b - r0) := min_le_right _ _
    have h2 : min (r0 - a) (b - r0) ≤ r0 - a := min_le_left _ _
    linarith
  have hδb : r0 + δ ≤ b := by
    have h1 : δ ≤ min (r0 - a) (b - r0) := min_le_right _ _
    have h2 : min (r0 - a) (b - r0) ≤ b - r0 := min_le_right _ _
    linarith
  let f : ContDiffBump r0 := ⟨δ / 2, δ, by positivity, by linarith⟩
  have hfd : ContDiff ℝ 1 (f : ℝ → ℝ) := f.contDiff
  have hsupp : Function.support (f : ℝ → ℝ) = Metric.ball r0 δ := f.support_eq
  have hzero : ∀ r, r ∉ Metric.ball r0 δ → f r = 0 := by
    intro r hr
    rw [← hsupp] at hr
    simpa [Function.mem_support] using hr
  have hball : ∀ r, r ∈ Metric.ball r0 δ → 0 < f r ∧ 0 < E r := by
    intro r hr
    refine ⟨f.pos_of_mem_ball hr, hεE ?_⟩
    have := Metric.mem_ball.1 hr
    linarith
  have ha_out : a ∉ Metric.ball r0 δ := by
    rw [Metric.mem_ball, Real.dist_eq, abs_sub_comm, abs_of_pos (by linarith [hr0.1])]; linarith
  have hb_out : b ∉ Metric.ball r0 δ := by
    rw [Metric.mem_ball, Real.dist_eq, abs_of_pos (by linarith [hr0.2])]; linarith
  refine ⟨f, deriv f, ⟨fun r => ((hfd.differentiable one_ne_zero) r).hasDerivAt,
    hfd.continuous_deriv le_rfl, hzero a ha_out, hzero b hb_out⟩, ?_⟩
  set g : ℝ → ℝ := fun r => f r * E r with hgdef
  have hgc : ContinuousOn g (Icc a b) := f.continuous.continuousOn.mul hE
  have hint : ∀ c d, a ≤ c → c ≤ d → d ≤ b → IntervalIntegrable g volume c d := by
    intro c d hc hcd hd
    refine (hgc.mono ?_).intervalIntegrable
    rw [uIcc_of_le hcd]; exact Icc_subset_Icc hc hd
  have hnn : ∀ r, 0 ≤ g r := by
    intro r
    by_cases hr : r ∈ Metric.ball r0 δ
    · have := hball r hr; exact (mul_pos this.1 this.2).le
    · simp [hgdef, hzero r hr]
  have hδab : r0 - δ ≤ r0 + δ := by linarith
  have hsplit : (∫ r in a..b, g r) =
      (∫ r in a..(r0 - δ), g r) + (∫ r in (r0 - δ)..(r0 + δ), g r) + ∫ r in (r0 + δ)..b, g r := by
    rw [integral_add_adjacent_intervals (hint _ _ le_rfl hδa (by linarith))
        (hint _ _ (by linarith) hδab hδb),
      integral_add_adjacent_intervals (hint _ _ le_rfl (by linarith) (by linarith))
        (hint _ _ (by linarith) hδb le_rfl)]
  have hmid : 0 < ∫ r in (r0 - δ)..(r0 + δ), g r := by
    refine intervalIntegral_pos_of_pos_on (hint _ _ hδa hδab hδb) (fun r hr => ?_) (by linarith)
    have hrb : r ∈ Metric.ball r0 δ := by
      rw [Metric.mem_ball, Real.dist_eq, abs_lt]; constructor <;> linarith [hr.1, hr.2]
    have := hball r hrb
    exact mul_pos this.1 this.2
  have hl : 0 ≤ ∫ r in a..(r0 - δ), g r := integral_nonneg hδa (fun r _ => hnn r)
  have hr : 0 ≤ ∫ r in (r0 + δ)..b, g r := integral_nonneg hδb (fun r _ => hnn r)
  show 0 < ∫ r in a..b, g r
  rw [hsplit]; linarith

/-- E1c: THE FUNDAMENTAL LEMMA OF THE CALCULUS OF VARIATIONS (continuous integrand on [a, b]) -/
theorem fundamental_lemma {a b : ℝ} (hab : a < b) {E : ℝ → ℝ} (hE : ContinuousOn E (Icc a b))
    (h : ∀ η η1 : ℝ → ℝ, IsTest a b η η1 → ∫ r in a..b, η r * E r = 0) :
    ∀ r ∈ Icc a b, E r = 0 := by
  have hin : ∀ r ∈ Ioo a b, E r = 0 := by
    intro r hr
    rcases lt_trichotomy (E r) 0 with hlt | heq | hgt
    · exfalso
      have hE' : ContinuousOn (fun s => -E s) (Icc a b) := hE.neg
      obtain ⟨η, η1, hT, hpos⟩ := bump_test_pos hE' hr (by linarith)
      have h0 := h η η1 hT
      have : (∫ r in a..b, η r * -E r) = -∫ r in a..b, η r * E r := by
        rw [← intervalIntegral.integral_neg]; congr 1; funext s; ring
      rw [this, h0] at hpos; simp at hpos
    · exact heq
    · exfalso
      obtain ⟨η, η1, hT, hpos⟩ := bump_test_pos hE hr hgt
      rw [h η η1 hT] at hpos; exact lt_irrefl _ hpos
  have heq : EqOn E (fun _ => (0 : ℝ)) (Icc a b) :=
    Set.EqOn.of_subset_closure (s := Ioo a b) hin hE continuousOn_const Ioo_subset_Icc_self
      (by rw [closure_Ioo hab.ne])
  exact fun r hr => heq hr

/-- E1d: STATIONARY IFF EULER-LAGRANGE. phi is stationary for S on [a, b] iff the flux J = k L'(phi') obeys
    J' = j at every point of [a, b] -/
theorem stationary_iff_EL {k j L L' J' φ φ1 : ℝ → ℝ} {a b : ℝ} (hab : a < b)
    (hL : ∀ p, HasDerivAt L (L' p) p) (hL' : Continuous L')
    (hk : ContinuousOn k (Icc a b)) (hj : ContinuousOn j (Icc a b))
    (hφ : ∀ r ∈ Icc a b, HasDerivAt φ (φ1 r) r) (hφ1 : ContinuousOn φ1 (Icc a b))
    (hJ : ∀ r ∈ Icc a b, HasDerivAt (fun s => k s * L' (φ1 s)) (J' r) r)
    (hJ' : ContinuousOn J' (Icc a b)) :
    Stationary k j L a b φ ↔ ∀ r ∈ Icc a b, J' r = j r := by
  have e : uIcc a b = Icc a b := uIcc_of_le hab.le
  rw [← e] at hk hj hφ hφ1 hJ hJ'
  constructor
  · intro hst
    have hE : ContinuousOn (fun r => j r - J' r) (Icc a b) := by rw [← e]; exact hj.sub hJ'
    have := fundamental_lemma hab hE (fun η η1 hT =>
      (first_variation_EL hL hL' hk hj hφ hφ1 hJ hJ' hT.1 hT.2.1 hT.2.2.1 hT.2.2.2).unique
        (hst η η1 hT))
    intro r hr; have := this r hr; linarith
  · intro hEL η η1 hT
    have h := first_variation_EL hL hL' hk hj hφ hφ1 hJ hJ' hT.1 hT.2.1 hT.2.2.1 hT.2.2.2
    have h0 : (∫ r in a..b, η r * (j r - J' r)) = 0 := by
      rw [integral_congr (g := fun _ => (0 : ℝ)) (fun r hr => by
        rw [e] at hr; simp only; rw [hEL r hr, sub_self, mul_zero])]
      simp
    rwa [h0] at h

end ELV1
