import QW4LIFT_Defs

/-!
# QW4LIFT_Lift: the compact-support lift of the static A variation

Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and
L* FITTED.

Step 1 of SLP1's open list. Statements (frozen): `ared_hasDeriv` (the first variation formula, with no
`deriv δA`: the A slot is algebraic and carries no boundary term), `ared_stationary_iff` (stationarity under
every admissible variation iff the radial residual vanishes), `spvar_factor` (the time cutoff and the
angular localisation factor as scalars), `lift_pointwise`, `lift_iff` (the lift is exact: the equation is
SLP1's `Erad = 0`), `lift_no_correction` (its first-order residual is SLP1's `E1`), and `mean_not_pointwise`
(the refutation: dropping compact support loses the pointwise equation; witness `x^2 - 1/3`).
-/

noncomputable section
namespace QW4LIFT
open Set Filter MeasureTheory
open scoped ContDiff Topology

/-! ## Continuity of the density and of the radial residual along continuous data -/

/-- transport a `ContinuousOn` statement across a pointwise equal function. -/
lemma contOn_congr {α : Type*} [TopologicalSpace α] {S : Set α} {f g : α → ℝ}
    (h : ContinuousOn f S) (hfg : ∀ x, f x = g x) : ContinuousOn g S :=
  h.congr (fun x _ => (hfg x).symm)

/-- the law's `legH` of a continuous combination is continuous when the jet is admissible. -/
lemma continuousOn_legH_abs {α : Type*} [TopologicalSpace α] {a0 : ℝ} (ha0 : 0 < a0) {S : Set α}
    {n n1 a : α → ℝ} (hn : ContinuousOn n S) (hnpos : ∀ x ∈ S, 0 < n x) (hn1 : ContinuousOn n1 S)
    (ha : ContinuousOn a S) (hapos : ∀ x ∈ S, 0 < a x) :
    ContinuousOn (fun x => SRA1.legH (|n1 x| / (a0 * n x * a x))) S := by
  have hden : ContinuousOn (fun x => a0 * n x * a x) S :=
    ((continuousOn_const (c := a0)).mul hn).mul ha
  have hden0 : ∀ x ∈ S, a0 * n x * a x ≠ 0 := fun x hx => by
    have h0 : (0 : ℝ) < a0 * n x * a x := by
      have h1 := hnpos x hx
      have h2 := hapos x hx
      exact mul_pos (mul_pos ha0 h1) h2
    exact h0.ne'
  have hu : ContinuousOn (fun x => |n1 x| / (a0 * n x * a x)) S :=
    contOn_congr ((continuous_abs.comp_continuousOn hn1).div hden hden0) (fun x => rfl)
  have hu0 : ∀ x ∈ S, 0 ≤ |n1 x| / (a0 * n x * a x) := fun x hx => by
    have h0 : (0 : ℝ) < a0 * n x * a x := by
      have h1 := hnpos x hx
      have h2 := hapos x hx
      exact mul_pos (mul_pos ha0 h1) h2
    exact div_nonneg (abs_nonneg _) h0.le
  have h1u : ∀ x ∈ S, 1 + |n1 x| / (a0 * n x * a x) ≠ 0 := fun x hx => by
    have h := hu0 x hx
    have : (0 : ℝ) < 1 + |n1 x| / (a0 * n x * a x) := by linarith
    exact this.ne'
  have hlog : ContinuousOn (fun x => Real.log (1 + |n1 x| / (a0 * n x * a x))) S :=
    contOn_congr ((continuousOn_const.add hu).log h1u) (fun x => rfl)
  exact contOn_congr (hu.sub hlog) (fun x => by simp [SRA1.legH])

/-- the record density is continuous along continuous data with `N > 0`, `A > 0`. -/
lemma continuousOn_dbulk {α : Type*} [TopologicalSpace α] {a0 Lam mu : ℝ} (ha0 : 0 < a0) {S : Set α}
    {N N1 A R1 R : α → ℝ} (hN : ContinuousOn N S) (hNpos : ∀ x ∈ S, 0 < N x)
    (hN1 : ContinuousOn N1 S) (hA : ContinuousOn A S) (hApos : ∀ x ∈ S, 0 < A x)
    (hR1 : ContinuousOn R1 S) (hR : ContinuousOn R S) :
    ContinuousOn (fun x => SLP1.Dbulk a0 Lam mu (N x) (N1 x) (A x) (R1 x) (R x)) S := by
  have hleg := continuousOn_legH_abs ha0 hN hNpos hN1 hA hApos
  have hPn : ∀ x ∈ S, N x ≠ 0 := fun x hx => (hNpos x hx).ne'
  have hPa : ∀ x ∈ S, A x ≠ 0 := fun x hx => (hApos x hx).ne'
  have hbase : ContinuousOn (fun x => 1 / N x - 1) S :=
    contOn_congr (((continuousOn_const (c := (1 : ℝ))).div hN hPn).sub continuousOn_const)
      (fun x => rfl)
  have hsq : ContinuousOn (fun x => (1 / N x - 1) ^ 2) S :=
    contOn_congr (hbase.pow 2) (fun x => rfl)
  have hinner : ContinuousOn (fun x => mu ^ 2 * (1 / N x - 1) ^ 2
      + 2 * a0 ^ 2 * SRA1.legH (|N1 x| / (a0 * N x * A x))) S :=
    contOn_congr ((continuousOn_const.mul hsq).add (continuousOn_const.mul hleg))
      (fun x => rfl)
  have hR1sq : ContinuousOn (fun x => R1 x ^ 2) S :=
    contOn_congr (hR1.pow 2) (fun x => rfl)
  have hRsq : ContinuousOn (fun x => R x ^ 2) S :=
    contOn_congr (hR.pow 2) (fun x => rfl)
  have h1 : ContinuousOn (fun x => N x * (A x + R1 x ^ 2 / A x - Lam * A x * R x ^ 2)) S :=
    contOn_congr (hN.mul ((hA.add (hR1sq.div hA hPa)).sub
      ((continuousOn_const.mul hA).mul hRsq))) (fun x => rfl)
  have hNum : ContinuousOn (fun x => 2 * N1 x * R x * R1 x) S :=
    contOn_congr ((((continuousOn_const (c := (2 : ℝ))).mul hN1).mul hR).mul hR1) (fun x => rfl)
  have h2 : ContinuousOn (fun x => 2 * N1 x * R x * R1 x / A x) S :=
    contOn_congr (hNum.div hA hPa) (fun x => rfl)
  have hNA : ContinuousOn (fun x => N x * A x) S := contOn_congr (hN.mul hA) (fun x => rfl)
  have h3 : ContinuousOn (fun x => N x * A x * R x ^ 2
      * (mu ^ 2 * (1 / N x - 1) ^ 2 + 2 * a0 ^ 2 * SRA1.legH (|N1 x| / (a0 * N x * A x)))) S :=
    contOn_congr ((hNA.mul hRsq).mul hinner) (fun x => by simp only [Pi.mul_apply])
  exact contOn_congr ((h1.add h2).add h3) (fun x => by
    simp only [Pi.add_apply, Pi.sub_apply, Pi.mul_apply, Pi.div_apply]
    unfold SLP1.Dbulk
    ring)

/-- the radial residual `Erad` is continuous along continuous data with `N > 0`, `A > 0`. -/
lemma continuousOn_erad {α : Type*} [TopologicalSpace α] {a0 Lam mu : ℝ} (ha0 : 0 < a0) {S : Set α}
    {n n1 a r1 rr : α → ℝ} (hn : ContinuousOn n S) (hnpos : ∀ x ∈ S, 0 < n x)
    (hn1 : ContinuousOn n1 S) (ha : ContinuousOn a S) (hapos : ∀ x ∈ S, 0 < a x)
    (hr1 : ContinuousOn r1 S) (hrr : ContinuousOn rr S) :
    ContinuousOn (fun x => SLP1.Erad a0 Lam mu (n x) (n1 x) (a x) (r1 x) (rr x)) S := by
  have hPn : ∀ x ∈ S, n x ≠ 0 := fun x hx => (hnpos x hx).ne'
  have hPa : ∀ x ∈ S, a x ≠ 0 := fun x hx => (hapos x hx).ne'
  have hden : ContinuousOn (fun x => a0 * n x * a x) S :=
    ((continuousOn_const (c := a0)).mul hn).mul ha
  have hden0 : ∀ x ∈ S, a0 * n x * a x ≠ 0 := fun x hx => by
    have h0 : (0 : ℝ) < a0 * n x * a x := by
      have h1 := hnpos x hx
      have h2 := hapos x hx
      exact mul_pos (mul_pos ha0 h1) h2
    exact h0.ne'
  have hu : ContinuousOn (fun x => |n1 x| / (a0 * n x * a x)) S :=
    contOn_congr ((continuous_abs.comp_continuousOn hn1).div hden hden0) (fun x => rfl)
  have hu0 : ∀ x ∈ S, 0 ≤ |n1 x| / (a0 * n x * a x) := fun x hx => by
    have h0 : (0 : ℝ) < a0 * n x * a x := by
      have h1 := hnpos x hx
      have h2 := hapos x hx
      exact mul_pos (mul_pos ha0 h1) h2
    exact div_nonneg (abs_nonneg _) h0.le
  have h1u : ∀ x ∈ S, 1 + |n1 x| / (a0 * n x * a x) ≠ 0 := fun x hx => by
    have h := hu0 x hx
    have : (0 : ℝ) < 1 + |n1 x| / (a0 * n x * a x) := by linarith
    exact this.ne'
  have h1uc : ContinuousOn (fun x => 1 + |n1 x| / (a0 * n x * a x)) S :=
    contOn_congr (continuousOn_const.add hu) (fun x => rfl)
  have hquot : ContinuousOn (fun x => |n1 x| / (a0 * n x * a x)
      / (1 + |n1 x| / (a0 * n x * a x))) S :=
    contOn_congr (hu.div h1uc h1u) (fun x => rfl)
  have hlog : ContinuousOn (fun x => Real.log (1 + |n1 x| / (a0 * n x * a x))) S :=
    contOn_congr (h1uc.log h1u) (fun x => rfl)
  have hbase : ContinuousOn (fun x => 1 / n x - 1) S :=
    contOn_congr (((continuousOn_const (c := (1 : ℝ))).div hn hPn).sub continuousOn_const)
      (fun x => rfl)
  have hsq : ContinuousOn (fun x => (1 / n x - 1) ^ 2) S :=
    contOn_congr (hbase.pow 2) (fun x => rfl)
  have hlaw : ContinuousOn (fun x => 2 * a0 ^ 2 * (|n1 x| / (a0 * n x * a x)
      / (1 + |n1 x| / (a0 * n x * a x)) - Real.log (1 + |n1 x| / (a0 * n x * a x)))) S :=
    contOn_congr (continuousOn_const.mul (hquot.sub hlog)) (fun x => rfl)
  have hX : ContinuousOn (fun x => mu ^ 2 * (1 / n x - 1) ^ 2
      + 2 * a0 ^ 2 * (|n1 x| / (a0 * n x * a x) / (1 + |n1 x| / (a0 * n x * a x))
        - Real.log (1 + |n1 x| / (a0 * n x * a x)))) S :=
    contOn_congr ((continuousOn_const.mul hsq).add hlaw) (fun x => rfl)
  have hT1 : ContinuousOn (fun x => (r1 x / a x) ^ 2) S :=
    contOn_congr ((hr1.div ha hPa).pow 2) (fun x => rfl)
  have hT2 : ContinuousOn (fun x => 2 * (n1 x / n x) * rr x * r1 x / a x ^ 2) S := by
    have hnum : ContinuousOn (fun x => 2 * (n1 x / n x) * rr x * r1 x) S :=
      contOn_congr (((((continuousOn_const (c := (2 : ℝ))).mul (hn1.div hn hPn)).mul hrr).mul hr1))
        (fun x => rfl)
    have hasq : ContinuousOn (fun x => a x ^ 2) S := contOn_congr (ha.pow 2) (fun x => rfl)
    exact contOn_congr (hnum.div hasq (fun x hx => pow_ne_zero 2 (hPa x hx))) (fun x => rfl)
  have hT3 : ContinuousOn (fun x => Lam * rr x ^ 2) S :=
    contOn_congr (continuousOn_const.mul (hrr.pow 2)) (fun x => rfl)
  have h1 : ContinuousOn (fun x => 1 - (r1 x / a x) ^ 2
      - 2 * (n1 x / n x) * rr x * r1 x / a x ^ 2 - Lam * rr x ^ 2) S :=
    contOn_congr ((((continuousOn_const (c := (1 : ℝ))).sub hT1).sub hT2).sub hT3) (fun x => rfl)
  have hrr2 : ContinuousOn (fun x => rr x ^ 2) S := contOn_congr (hrr.pow 2) (fun x => rfl)
  exact contOn_congr (h1.add (hrr2.mul hX)) (fun x => by
    simp only [Pi.add_apply, Pi.sub_apply, Pi.mul_apply, Pi.div_apply]
    unfold SLP1.Erad
    ring)

/-! ## Differentiation under the integral on a ball -/

/-- differentiation under the integral for an integrand supported in a compact `Kc`, with the pointwise
`eps`-derivative and the continuity of the family required only on a ball around `0` (the record's
`TPS1.tv_dint` asks them for every `eps`; here the positivity of `A + eps * δA` is only available near
`eps = 0`). -/
lemma hasDerivAt_integral_ball {Kc : Set ℝ} (hKc : IsCompact Kc) {f F' : ℝ → ℝ → ℝ} {ε₁ : ℝ}
    (hε₁ : 0 < ε₁) (hoff : ∀ ε r, r ∉ Kc → f ε r = 0) (hF'off : ∀ ε r, r ∉ Kc → F' ε r = 0)
    (hfc : ∀ ε, ε ∈ Metric.ball (0 : ℝ) ε₁ → ContinuousOn (f ε) Kc)
    (hd : ∀ ε r, ε ∈ Metric.ball (0 : ℝ) ε₁ → HasDerivAt (fun e => f e r) (F' ε r) ε)
    (hF'c : ContinuousOn (fun z : ℝ × ℝ => F' z.1 z.2) (Metric.ball (0 : ℝ) ε₁ ×ˢ Kc)) :
    HasDerivAt (fun ε => ∫ r, f ε r) (∫ r, F' 0 r) 0 := by
  have hε₂ : 0 < ε₁ / 2 := by positivity
  have hε₂lt : ε₁ / 2 < ε₁ := by linarith
  have hsub : Metric.ball (0 : ℝ) (ε₁ / 2) ⊆ Metric.ball (0 : ℝ) ε₁ := by
    intro x hx
    simp only [Metric.mem_ball, Real.dist_eq, sub_zero] at hx ⊢
    exact lt_trans hx hε₂lt
  have hsubm : Metric.closedBall (0 : ℝ) (ε₁ / 2) ×ˢ Kc ⊆ Metric.ball (0 : ℝ) ε₁ ×ˢ Kc := by
    intro z hz
    simp only [Set.mem_prod, Metric.mem_closedBall, Metric.mem_ball, Real.dist_eq, sub_zero] at hz ⊢
    exact ⟨lt_of_le_of_lt hz.1 hε₂lt, hz.2⟩
  obtain ⟨M, hM⟩ := ((isCompact_closedBall (0 : ℝ) (ε₁ / 2)).prod hKc).exists_bound_of_continuousOn
    (hF'c.mono hsubm)
  have hF'0c : ContinuousOn (F' 0) Kc :=
    hF'c.comp (continuous_const.prodMk continuous_id).continuousOn
      (fun r hr => ⟨by simpa [Metric.mem_ball] using hε₁, hr⟩)
  have hbound : Integrable (Kc.indicator fun _ => M) :=
    (continuousOn_const.integrableOn_compact hKc).integrable_indicator hKc.measurableSet
  have hball : ∀ᶠ ε in nhds (0 : ℝ), ε ∈ Metric.ball (0 : ℝ) (ε₁ / 2) :=
    Metric.ball_mem_nhds 0 hε₂
  have key := hasDerivAt_integral_of_dominated_loc_of_deriv_le (μ := volume) (F := f) (F' := F')
    (x₀ := 0) (bound := Kc.indicator fun _ => M) (s := Metric.ball (0 : ℝ) (ε₁ / 2)) hball
    (hball.mono fun ε hε =>
      (TPS1.tv_int hKc (hfc ε (hsub hε)) (fun r hr => hoff ε r hr)).aestronglyMeasurable)
    (TPS1.tv_int hKc (hfc 0 (by simpa [Metric.mem_ball] using hε₁)) (fun r hr => hoff 0 r hr))
    (TPS1.tv_int hKc hF'0c (fun r hr => hF'off 0 r hr)).aestronglyMeasurable
    (Filter.Eventually.of_forall fun r ε hε => by
      by_cases hr : r ∈ Kc
      · rw [Set.indicator_of_mem hr]
        exact hM (ε, r) ⟨by
          rw [Metric.mem_ball, Real.dist_eq, sub_zero] at hε
          rw [Metric.mem_closedBall, Real.dist_eq, sub_zero]
          exact le_of_lt hε, hr⟩
      · rw [Set.indicator_of_notMem hr, hF'off ε r hr, norm_zero])
    hbound (Filter.Eventually.of_forall fun r ε hε => hd ε r (hsub hε))
  exact key.2

/-! ## The first variation formula (L1) -/

/-- the first variation formula: the reduced A-slot action difference has derivative
`∫ r, δA r * (N r * Erad ...)` at `eps = 0`, for every admissible variation. The derivative value contains
`δA` and no `deriv δA`: the A slot is algebraic, so no boundary term arises. -/
theorem ared_hasDeriv {a0 Lam mu : ℝ} (ha0 : 0 < a0) {U : Set ℝ} (hU : IsOpen U)
    {N N1 A R1 R δA : ℝ → ℝ} {Kc : Set ℝ} (hv : Avar U δA Kc)
    (hN : ContinuousOn N U) (hNpos : ∀ r ∈ U, 0 < N r) (hN1 : ContinuousOn N1 U)
    (hA : ContinuousOn A U) (hApos : ∀ r ∈ U, 0 < A r) (hR1 : ContinuousOn R1 U)
    (hR : ContinuousOn R U) :
    HasDerivAt (Ared a0 Lam mu N N1 A R1 R δA)
      (∫ r, δA r * (N r * SLP1.Erad a0 Lam mu (N r) (N1 r) (A r) (R1 r) (R r))) 0 := by
  classical
  rcases Kc.eq_empty_or_nonempty with hK0 | hKne
  · have hz : ∀ r, δA r = 0 := fun r => by
      by_contra h
      exact Set.notMem_empty r (hK0 ▸ hv.sA (subset_tsupport δA (Function.mem_support.mpr h)))
    have hfun : δA = fun _ => 0 := funext hz
    subst hfun
    have hint : (∫ r, (fun _ : ℝ => 0) r * (N r * SLP1.Erad a0 Lam mu (N r) (N1 r) (A r) (R1 r) (R r)))
        = (0 : ℝ) := by simp
    rw [hint]
    refine HasDerivAt.congr_of_eventuallyEq (hasDerivAt_const (0 : ℝ) 0)
      (Filter.Eventually.of_forall fun ε => ?_)
    simp [Ared]
  obtain ⟨r₀, hr₀K, hmin⟩ := hv.hK.exists_isMinOn hKne (hA.mono hv.hKU)
  have hcontK : ContinuousOn δA Kc := hv.cA.continuous.continuousOn
  obtain ⟨Mδ, hMδ⟩ : ∃ Mδ : ℝ, ∀ r ∈ Kc, |δA r| ≤ Mδ := by
    obtain ⟨M, hM⟩ := hv.hK.exists_bound_of_continuousOn hcontK
    exact ⟨M, fun r hr => by simpa [Real.norm_eq_abs] using hM r hr⟩
  have hcK : ContinuousOn (fun r => SLP1.Dbulk a0 Lam mu (N r) (N1 r) (A r) (R1 r) (R r)) Kc :=
    (continuousOn_dbulk ha0 hN hNpos hN1 hA hApos hR1 hR).mono hv.hKU
  have hmApos : 0 < A r₀ := hApos r₀ (hv.hKU hr₀K)
  have hMδ0 : 0 ≤ Mδ := by
    have h1 := hMδ r₀ hr₀K
    have h2 := abs_nonneg (δA r₀)
    linarith
  set ε₁ : ℝ := A r₀ / (2 * (Mδ + 1)) with hε₁def
  have hε₁ : 0 < ε₁ := by
    rw [hε₁def]
    positivity
  have hpos : ∀ ε r, ε ∈ Metric.ball (0 : ℝ) ε₁ → r ∈ Kc → 0 < A r + ε * δA r := by
    intro ε r hε hr
    have h1 : |ε| < ε₁ := by
      rw [Metric.mem_ball, Real.dist_eq, sub_zero] at hε
      exact hε
    have h2 : |δA r| ≤ Mδ := hMδ r hr
    have h3 : |ε * δA r| ≤ ε₁ * Mδ := by
      rw [abs_mul]
      exact mul_le_mul h1.le h2 (abs_nonneg _) hε₁.le
    have h4 : ε₁ * Mδ ≤ A r₀ / 2 := by
      have h1 : ε₁ * (Mδ + 1) = A r₀ / 2 := by
        rw [hε₁def]
        field_simp
      have h2 : ε₁ * Mδ ≤ ε₁ * (Mδ + 1) := by nlinarith [hε₁.le]
      linarith
    have h5 : A r₀ ≤ A r := hmin hr
    have h6 : ε * δA r ≤ |ε * δA r| := le_abs_self _
    have h7 : -(ε * δA r) ≤ |ε * δA r| := neg_le_abs _
    linarith
  have hd : ∀ ε r, ε ∈ Metric.ball (0 : ℝ) ε₁ →
      HasDerivAt (fun e => SLP1.Dbulk a0 Lam mu (N r) (N1 r) (A r + e * δA r) (R1 r) (R r)
        - SLP1.Dbulk a0 Lam mu (N r) (N1 r) (A r) (R1 r) (R r))
        (δA r * (N r * SLP1.Erad a0 Lam mu (N r) (N1 r) (A r + ε * δA r) (R1 r) (R r))) ε := by
    intro ε r hε
    by_cases hr : r ∈ Kc
    · have hAp : 0 < A r + ε * δA r := hpos ε r hε hr
      have hNp : 0 < N r := hNpos r (hv.hKU hr)
      have hbase := SLP1.dbulk_dA ha0 hNp hAp Lam mu (N1 r) (R1 r) (R r)
      have hinner : HasDerivAt (fun e : ℝ => A r + e * δA r) (δA r) ε := by
        simpa using ((hasDerivAt_id' ε).mul_const (δA r)).const_add (A r)
      have hcomp : HasDerivAt
          (fun e => SLP1.Dbulk a0 Lam mu (N r) (N1 r) (A r + e * δA r) (R1 r) (R r))
          ((N r * SLP1.Erad a0 Lam mu (N r) (N1 r) (A r + ε * δA r) (R1 r) (R r)) * δA r) ε := by
        have h := HasDerivAt.comp (x := ε) hbase hinner
        exact h
      refine (hcomp.sub_const (SLP1.Dbulk a0 Lam mu (N r) (N1 r) (A r) (R1 r) (R r))).congr_deriv ?_
      ring
    · have hz : δA r = 0 := (TPS1.tv_off hv.sA hr).1
      have hzero : (fun e => SLP1.Dbulk a0 Lam mu (N r) (N1 r) (A r + e * δA r) (R1 r) (R r)
          - SLP1.Dbulk a0 Lam mu (N r) (N1 r) (A r) (R1 r) (R r)) = fun _ => 0 := by
        funext e
        rw [hz]
        simp
      rw [hzero]
      have hz' : δA r * (N r * SLP1.Erad a0 Lam mu (N r) (N1 r) (A r + ε * δA r) (R1 r) (R r)) = 0 := by
        rw [hz]
        ring
      rw [hz']
      exact hasDerivAt_const ε 0
  have hfc : ∀ ε, ε ∈ Metric.ball (0 : ℝ) ε₁ →
      ContinuousOn (fun r => SLP1.Dbulk a0 Lam mu (N r) (N1 r) (A r + ε * δA r) (R1 r) (R r)
        - SLP1.Dbulk a0 Lam mu (N r) (N1 r) (A r) (R1 r) (R r)) Kc := by
    intro ε hε
    have hposK : ∀ r ∈ Kc, 0 < A r + ε * δA r := fun r hr => hpos ε r hε hr
    have hAe : ContinuousOn (fun r => A r + ε * δA r) Kc :=
      (hA.mono hv.hKU).add (continuousOn_const.mul hv.cA.continuous.continuousOn)
    exact (continuousOn_dbulk ha0 (hN.mono hv.hKU) (fun r hr => hNpos r (hv.hKU hr))
      (hN1.mono hv.hKU) hAe hposK (hR1.mono hv.hKU) (hR.mono hv.hKU)).sub hcK
  have hF'c : ContinuousOn (fun z : ℝ × ℝ =>
      δA z.2 * (N z.2 * SLP1.Erad a0 Lam mu (N z.2) (N1 z.2) (A z.2 + z.1 * δA z.2) (R1 z.2) (R z.2)))
      (Metric.ball (0 : ℝ) ε₁ ×ˢ Kc) := by
    have p2 : ∀ {g : ℝ → ℝ}, ContinuousOn g U →
        ContinuousOn (fun z : ℝ × ℝ => g z.2) (Metric.ball (0 : ℝ) ε₁ ×ˢ Kc) :=
      fun {g} hg => hg.comp continuous_snd.continuousOn (fun z hz => hv.hKU hz.2)
    have q2 : ∀ {g : ℝ → ℝ}, Continuous g →
        ContinuousOn (fun z : ℝ × ℝ => g z.2) (Metric.ball (0 : ℝ) ε₁ ×ˢ Kc) :=
      fun {g} hg => (hg.comp continuous_snd).continuousOn
    have hNe : ContinuousOn (fun z : ℝ × ℝ => N z.2) (Metric.ball (0 : ℝ) ε₁ ×ˢ Kc) := p2 hN
    have hN1e : ContinuousOn (fun z : ℝ × ℝ => N1 z.2) (Metric.ball (0 : ℝ) ε₁ ×ˢ Kc) := p2 hN1
    have hR1e : ContinuousOn (fun z : ℝ × ℝ => R1 z.2) (Metric.ball (0 : ℝ) ε₁ ×ˢ Kc) := p2 hR1
    have hRe : ContinuousOn (fun z : ℝ × ℝ => R z.2) (Metric.ball (0 : ℝ) ε₁ ×ˢ Kc) := p2 hR
    have hAe : ContinuousOn (fun z : ℝ × ℝ => A z.2) (Metric.ball (0 : ℝ) ε₁ ×ˢ Kc) := p2 hA
    have hδe : ContinuousOn (fun z : ℝ × ℝ => δA z.2) (Metric.ball (0 : ℝ) ε₁ ×ˢ Kc) :=
      q2 hv.cA.continuous
    have hAce : ContinuousOn (fun z : ℝ × ℝ => A z.2 + z.1 * δA z.2)
        (Metric.ball (0 : ℝ) ε₁ ×ˢ Kc) :=
      contOn_congr (hAe.add (continuous_fst.continuousOn.mul hδe)) (fun z => by simp only [Pi.add_apply, Pi.mul_apply])
    exact contOn_congr (hδe.mul (hNe.mul (continuousOn_erad ha0 hNe
      (fun z hz => hNpos z.2 (hv.hKU hz.2)) hN1e hAce
      (fun z hz => hpos z.1 z.2 hz.1 hz.2) hR1e hRe)))
      (fun z => by simp only [Pi.mul_apply]; ring)
  have hmain := hasDerivAt_integral_ball hv.hK hε₁
    (fun ε r hr => by simp [Ared, (TPS1.tv_off hv.sA hr).1])
    (fun ε r hr => by simp [(TPS1.tv_off hv.sA hr).1])
    hfc hd hF'c
  rw [show (∫ r, δA r * (N r * SLP1.Erad a0 Lam mu (N r) (N1 r) (A r + 0 * δA r) (R1 r) (R r)))
      = (∫ r, δA r * (N r * SLP1.Erad a0 Lam mu (N r) (N1 r) (A r) (R1 r) (R r))) from by
    congr 1
    funext r
    simp] at hmain
  exact hmain

/-! ## The stationarity equivalence (the lift, L2/L5) and the factorisation (L3) -/

/-- L2: stationarity of the reduced A-slot action under every admissible variation holds if and only if the
radial residual vanishes on the open radius set. -/
theorem ared_stationary_iff {a0 Lam mu : ℝ} (ha0 : 0 < a0) {U : Set ℝ} (hU : IsOpen U)
    {N N1 A R1 R : ℝ → ℝ} (hN : ContinuousOn N U) (hNpos : ∀ r ∈ U, 0 < N r)
    (hN1 : ContinuousOn N1 U) (hA : ContinuousOn A U) (hApos : ∀ r ∈ U, 0 < A r)
    (hR1 : ContinuousOn R1 U) (hR : ContinuousOn R U) :
    (∀ (δA : ℝ → ℝ) (Kc : Set ℝ), Avar U δA Kc → HasDerivAt (Ared a0 Lam mu N N1 A R1 R δA) 0 0)
      ↔ ∀ r ∈ U, SLP1.Erad a0 Lam mu (N r) (N1 r) (A r) (R1 r) (R r) = 0 := by
  constructor
  · intro hall
    have hg : ContinuousOn (fun r => N r * SLP1.Erad a0 Lam mu (N r) (N1 r) (A r) (R1 r) (R r)) U :=
      hN.mul (continuousOn_erad ha0 hN hNpos hN1 hA hApos hR1 hR)
    have h0 : ∀ r ∈ U, N r * SLP1.Erad a0 Lam mu (N r) (N1 r) (A r) (R1 r) (R r) = 0 := by
      refine TPS1.tv_fund hU hg ?_
      intro φ hφ hcs hsU
      have hv : Avar U φ (tsupport φ) := ⟨hφ, hcs.isCompact, hsU, subset_rfl⟩
      have h1 : HasDerivAt (Ared a0 Lam mu N N1 A R1 R φ)
          (∫ r, φ r * (N r * SLP1.Erad a0 Lam mu (N r) (N1 r) (A r) (R1 r) (R r))) 0 :=
        ared_hasDeriv ha0 hU hv hN hNpos hN1 hA hApos hR1 hR
      have huniq : (∫ r, φ r * (N r * SLP1.Erad a0 Lam mu (N r) (N1 r) (A r) (R1 r) (R r))) = 0 := by
        rw [← h1.deriv, (hall φ (tsupport φ) hv).deriv]
      simpa using huniq
    intro r hr
    exact (mul_eq_zero.mp (h0 r hr)).resolve_left (hNpos r hr).ne'
  · intro hE δA Kc hv
    have h1 : HasDerivAt (Ared a0 Lam mu N N1 A R1 R δA)
        (∫ r, δA r * (N r * SLP1.Erad a0 Lam mu (N r) (N1 r) (A r) (R1 r) (R r))) 0 :=
      ared_hasDeriv ha0 hU hv hN hNpos hN1 hA hApos hR1 hR
    have hz : (fun r => δA r * (N r * SLP1.Erad a0 Lam mu (N r) (N1 r) (A r) (R1 r) (R r)))
        = fun _ => 0 := by
      funext r
      by_cases hr : r ∈ U
      · rw [hE r hr]; ring
      · rw [(TPS1.tv_off hv.sA (fun h => hr (hv.hKU h))).1]; ring
    simpa [hz] using h1

/-- L3: the time cutoff and the angular localisation factor out of the product-variation integral: the
first variation is `(∫ chi) * ((∫ eta * sin) * ∫ psi * g)`. -/
theorem spvar_factor (g χ η ψ : ℝ → ℝ) :
    spvar g χ η ψ = (∫ t, χ t) * ((∫ θ, η θ * Real.sin θ) * (∫ r, ψ r * g r)) := by
  have h1 : ∀ t θ, (∫ r, χ t * (η θ * Real.sin θ) * (ψ r * g r))
      = χ t * (η θ * Real.sin θ) * (∫ r, ψ r * g r) := by
    intro t θ
    exact integral_const_mul _ _
  have h2 : ∀ t, (∫ θ, χ t * (η θ * Real.sin θ) * (∫ r, ψ r * g r))
      = χ t * ((∫ θ, η θ * Real.sin θ) * (∫ r, ψ r * g r)) := by
    intro t
    rw [show (fun θ => χ t * (η θ * Real.sin θ) * (∫ r, ψ r * g r))
          = (fun θ => (χ t * (∫ r, ψ r * g r)) * (η θ * Real.sin θ)) from by
      funext θ; ring]
    rw [integral_const_mul]
    ring
  simp only [spvar, h1, h2]
  rw [integral_mul_const]

/-- L4: if the product-variation first variation vanishes for every admissible radius profile and the time
and angle factors are non-zero, the radial residual vanishes pointwise. -/
theorem lift_pointwise {U : Set ℝ} (hU : IsOpen U) {g χ η : ℝ → ℝ} (hg : ContinuousOn g U)
    (hχ : (∫ t, χ t) ≠ 0) (hη : (∫ θ, η θ * Real.sin θ) ≠ 0) :
    (∀ (ψ : ℝ → ℝ) (Kc : Set ℝ), Avar U ψ Kc → spvar g χ η ψ = 0) → ∀ r ∈ U, g r = 0 := by
  intro hall
  refine TPS1.tv_fund hU hg ?_
  intro φ hφ hcs hsU
  have hv : Avar U φ (tsupport φ) := ⟨hφ, hcs.isCompact, hsU, subset_rfl⟩
  have h0 := hall φ (tsupport φ) hv
  rw [spvar_factor] at h0
  rcases mul_eq_zero.mp h0 with h | h
  · exact absurd h hχ
  · rcases mul_eq_zero.mp h with h' | h'
    · exact absurd h' hη
    · exact h'

/-- L5: the lift is exact — stationarity of the reduced spacetime action under every product variation is
equivalent to the radial residual vanishing on `U`, with the time and angle factors non-zero. -/
theorem lift_iff {U : Set ℝ} (hU : IsOpen U) {g χ η : ℝ → ℝ} (hg : ContinuousOn g U)
    (hχ : (∫ t, χ t) ≠ 0) (hη : (∫ θ, η θ * Real.sin θ) ≠ 0) :
    (∀ (ψ : ℝ → ℝ) (Kc : Set ℝ), Avar U ψ Kc → spvar g χ η ψ = 0) ↔ ∀ r ∈ U, g r = 0 := by
  constructor
  · exact lift_pointwise hU hg hχ hη
  · intro hg0 ψ Kc hv
    have hz : (fun r => ψ r * g r) = fun _ => 0 := by
      funext r
      by_cases hr : r ∈ U
      · rw [hg0 r hr]; ring
      · rw [(TPS1.tv_off hv.sA (fun h => hr (hv.hKU h))).1]; ring
    have hz0 : (∫ r, ψ r * g r) = 0 := by rw [hz, integral_zero]
    rw [spvar_factor, hz0, mul_zero, mul_zero]

/-- L5': with the radial residual `g = N * Erad`, `N > 0`: the lifted equation is SLP1's `Erad = 0`, so the
first-order residual is SLP1's `E1` and the lift corrects nothing. -/
theorem lift_iff_erad {a0 Lam mu : ℝ} (ha0 : 0 < a0) {U : Set ℝ} (hU : IsOpen U)
    {N N1 A R1 R : ℝ → ℝ} (hN : ContinuousOn N U) (hNpos : ∀ r ∈ U, 0 < N r)
    (hN1 : ContinuousOn N1 U) (hA : ContinuousOn A U) (hApos : ∀ r ∈ U, 0 < A r)
    (hR1 : ContinuousOn R1 U) (hR : ContinuousOn R U) {χ η : ℝ → ℝ}
    (hχ : (∫ t, χ t) ≠ 0) (hη : (∫ θ, η θ * Real.sin θ) ≠ 0) :
    (∀ (ψ : ℝ → ℝ) (Kc : Set ℝ), Avar U ψ Kc →
        spvar (fun r => N r * SLP1.Erad a0 Lam mu (N r) (N1 r) (A r) (R1 r) (R r)) χ η ψ = 0)
      ↔ ∀ r ∈ U, SLP1.Erad a0 Lam mu (N r) (N1 r) (A r) (R1 r) (R r) = 0 := by
  have hg : ContinuousOn (fun r => N r * SLP1.Erad a0 Lam mu (N r) (N1 r) (A r) (R1 r) (R r)) U :=
    hN.mul (continuousOn_erad ha0 hN hNpos hN1 hA hApos hR1 hR)
  constructor
  · intro hall r hr
    have h := lift_pointwise hU hg hχ hη hall r hr
    exact (mul_eq_zero.mp h).resolve_left (hNpos r hr).ne'
  · intro hE
    intro ψ Kc hv
    have hz2 : (fun r => ψ r * (N r * SLP1.Erad a0 Lam mu (N r) (N1 r) (A r) (R1 r) (R r)))
        = fun _ => 0 := by
      funext r
      by_cases hr : r ∈ U
      · rw [hE r hr]; ring
      · rw [(TPS1.tv_off hv.sA (fun h => hr (hv.hKU h))).1]; ring
    have hz0 : (∫ r, ψ r * (N r * SLP1.Erad a0 Lam mu (N r) (N1 r) (A r) (R1 r) (R r))) = 0 := by
      rw [hz2, integral_zero]
    rw [spvar_factor, hz0, mul_zero, mul_zero]

/-- the lift's first-order radial residual is SLP1's `E1` (restated in this namespace; the equation the
lift produces is literally SLP1's `Erad = 0`, so nothing is corrected at first order). -/
theorem lift_no_correction {a0 : ℝ} (ha0 : 0 < a0) (Lam mu r φ ψ φ1 ψ1 : ℝ) :
    HasDerivAt (fun ε => SLP1.weak a0 Lam mu r φ ψ φ1 ψ1 ε) (SLP1.E1 Lam r φ1 ψ1) 0 :=
  SLP1.weak_first_order ha0 Lam mu r φ ψ φ1 ψ1

/-- L6 (refutation): dropping compact support loses the pointwise equation. There is a continuous `g` with
vanishing mean on `(0,1)` and a non-zero point: `g x = x^2 - 1/3`. -/
theorem mean_not_pointwise :
    ∃ g : ℝ → ℝ, Continuous g ∧ (∫ x in (0 : ℝ)..1, g x = 0) ∧ ∃ x ∈ Ioo (0 : ℝ) 1, g x ≠ 0 := by
  refine ⟨fun x => x ^ 2 - 1 / 3, ?_, ?_, ⟨1 / 2, by norm_num, by norm_num⟩⟩
  · fun_prop
  · have h1 : IntervalIntegrable (fun x : ℝ => x ^ 2) volume 0 1 := (continuous_pow 2).intervalIntegrable _ _
    have h2 : IntervalIntegrable (fun _ : ℝ => (1 / 3 : ℝ)) volume 0 1 := intervalIntegrable_const
    rw [intervalIntegral.integral_sub h1 h2, integral_pow, intervalIntegral.integral_const]
    norm_num


end QW4LIFT
end
