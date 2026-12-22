import FEX1_Statement
import Mathlib

/-! FEX1, lane A1: a continuous source of compact support without total mass is the weak divergence of a
continuous vector field of compact support.

Route: one lemma for one direction (`step`), used three times. It leaves h = div H + C b(x0) b(x1) b(x2) with C a number.
Testing with a function that is 1 on all supports gives C = 0. No Fubini theorem is needed. -/
noncomputable section
open MeasureTheory Metric
open scoped ContDiff
namespace FEX1.A1
open Astra63.Gap (Space)

/-- the unit vector in direction i -/
def e (i : Fin 3) : Space := EuclideanSpace.single i (1 : ℝ)

/-- the point x with coordinate i replaced by t -/
def ln (i : Fin 3) (x : Space) (t : ℝ) : Space := x + (t - x i) • e i

/-- the integral over the line through x in direction i, cut at -R and R -/
def avg (R : ℝ) (i : Fin 3) (g : Space → ℝ) (x : Space) : ℝ := ∫ t in (-R)..R, g (ln i x t)

/-- h vanishes outside the open cube of half side R -/
def Box (R : ℝ) (h : Space → ℝ) : Prop := ∀ x, h x ≠ 0 → ∀ j, |x j| < R

lemma e_same (i : Fin 3) : (e i) i = 1 := by simp [e]
lemma e_ne {i j : Fin 3} (h : j ≠ i) : (e i) j = 0 := by simp [e, h]

lemma ln_same (i : Fin 3) (x : Space) (t : ℝ) : (ln i x t) i = t := by simp [ln, e_same]
lemma ln_ne {i j : Fin 3} (h : j ≠ i) (x : Space) (t : ℝ) : (ln i x t) j = x j := by simp [ln, e_ne h]
lemma ln_self (i : Fin 3) (x : Space) : ln i x (x i) = x := by simp [ln]

lemma ln_shift (i : Fin 3) (x : Space) (s t : ℝ) : ln i (x + s • e i) t = ln i x t := by
  ext j
  by_cases h : j = i
  · subst h; simp [ln_same]
  · simp [ln_ne h, e_ne h]

lemma ln_shift_ne {i j : Fin 3} (h : j ≠ i) (x : Space) (s t : ℝ) :
    ln i (x + s • e j) t = ln i x t + s • e j := by
  ext k
  by_cases hk : k = i
  · subst hk; simp [ln_same, e_ne h.symm]
  · simp [ln_ne hk]

lemma cont_coord (i : Fin 3) : Continuous (fun x : Space => x i) := by fun_prop

lemma cont_ln (i : Fin 3) : Continuous (fun p : Space × ℝ => ln i p.1 p.2) := by
  unfold ln
  exact continuous_fst.add ((continuous_snd.sub ((cont_coord i).comp continuous_fst)).smul continuous_const)

lemma avg_cont (R : ℝ) (i : Fin 3) {g : Space → ℝ} (hg : Continuous g) : Continuous (avg R i g) :=
  intervalIntegral.continuous_parametric_intervalIntegral_of_continuous'
    (f := fun x t => g (ln i x t)) (hg.comp (cont_ln i)) _ _

lemma avg_shift (R : ℝ) (i : Fin 3) (g : Space → ℝ) (x : Space) (s : ℝ) :
    avg R i g (x + s • e i) = avg R i g x := by simp [avg, ln_shift]

lemma avg_shift_ne (R : ℝ) {i j : Fin 3} (h : j ≠ i) {g : Space → ℝ}
    (hg : ∀ x (s : ℝ), g (x + s • e j) = g x) (x : Space) (s : ℝ) :
    avg R i g (x + s • e j) = avg R i g x := by simp [avg, ln_shift_ne h, hg]

lemma avg_mul (R : ℝ) (i : Fin 3) {w : Space → ℝ} (g : Space → ℝ) (hw : ∀ x t, w (ln i x t) = w x)
    (x : Space) : avg R i (fun y => w y * g y) x = w x * avg R i g x := by
  simp [avg, hw]

lemma avg_zero {R : ℝ} {i j : Fin 3} (hj : j ≠ i) {h : Space → ℝ} (hb : Box R h) {x : Space}
    (hx : R ≤ |x j|) (t : ℝ) : h (ln i x t) = 0 := by
  by_contra hne
  have := hb _ hne j
  rw [ln_ne hj] at this
  linarith

/-- the primitive in direction i -/
def prim (R : ℝ) (η : ℝ → ℝ) (i : Fin 3) (h : Space → ℝ) (x : Space) : ℝ :=
  ∫ t in (-R)..(x i), (h (ln i x t) - η t * avg R i h x)

lemma integrand_cont (R : ℝ) {η : ℝ → ℝ} (hη : Continuous η) (i : Fin 3) {h : Space → ℝ} (hc : Continuous h) :
    Continuous (fun p : Space × ℝ => h (ln i p.1 p.2) - η p.2 * avg R i h p.1) :=
  (hc.comp (cont_ln i)).sub ((hη.comp continuous_snd).mul ((avg_cont R i hc).comp continuous_fst))

lemma integrand_cont_t (R : ℝ) {η : ℝ → ℝ} (hη : Continuous η) (i : Fin 3) {h : Space → ℝ} (hc : Continuous h)
    (x : Space) : Continuous (fun t : ℝ => h (ln i x t) - η t * avg R i h x) :=
  (integrand_cont R hη i hc).comp (continuous_const.prodMk continuous_id)

lemma prim_cont (R : ℝ) {η : ℝ → ℝ} (hη : Continuous η) (i : Fin 3) {h : Space → ℝ} (hc : Continuous h) :
    Continuous (prim R η i h) :=
  intervalIntegral.continuous_parametric_intervalIntegral_of_continuous
    (f := fun x t => h (ln i x t) - η t * avg R i h x) (integrand_cont R hη i hc) (cont_coord i)

lemma prim_deriv (R : ℝ) {η : ℝ → ℝ} (hη : Continuous η) (i : Fin 3) {h : Space → ℝ} (hc : Continuous h)
    (x : Space) : HasLineDerivAt ℝ (prim R η i h) (h x - η (x i) * avg R i h x) x (e i) := by
  have hF := integrand_cont_t R hη i hc x
  have h1 : HasDerivAt (fun u : ℝ => ∫ t in (-R)..u, (h (ln i x t) - η t * avg R i h x))
      (h x - η (x i) * avg R i h x) (x i + 0) := by
    have := intervalIntegral.integral_hasDerivAt_right (hF.intervalIntegrable (-R) (x i))
      (hF.stronglyMeasurableAtFilter _ _) hF.continuousAt
    simpa [ln_self] using this
  have h2 := h1.comp_const_add (x i) 0
  unfold HasLineDerivAt
  refine h2.congr_of_eventuallyEq (Filter.Eventually.of_forall fun s => ?_)
  simp [prim, ln_shift, avg_shift, e_same]

lemma prim_box {R : ℝ} {η : ℝ → ℝ} (hη : Continuous η) (hηb : ∀ t, η t ≠ 0 → |t| < R)
    (hη1 : (∫ t in (-R)..R, η t) = 1) (i : Fin 3) {h : Space → ℝ} (hc : Continuous h) (hb : Box R h) :
    Box R (prim R η i h) := by
  intro x hx j
  by_contra hj
  push Not at hj
  apply hx
  by_cases hji : j = i
  · subst hji
    have hz : ∀ t : ℝ, R ≤ |t| → h (ln j x t) - η t * avg R j h x = 0 := by
      intro t ht
      have a : h (ln j x t) = 0 := by
        by_contra hne
        have := hb _ hne j
        rw [ln_same] at this
        linarith
      have b : η t = 0 := by
        by_contra hne
        have := hηb _ hne
        linarith
      simp [a, b]
    have hF := integrand_cont_t R hη j hc x
    rcases le_abs.1 hj with h1 | h1
    · have s : prim R η j h x = (∫ t in (-R)..R, (h (ln j x t) - η t * avg R j h x)) +
          ∫ t in R..(x j), (h (ln j x t) - η t * avg R j h x) :=
        (intervalIntegral.integral_add_adjacent_intervals (hF.intervalIntegrable _ _)
          (hF.intervalIntegrable _ _)).symm
      have s2 : (∫ t in R..(x j), (h (ln j x t) - η t * avg R j h x)) = 0 := by
        apply intervalIntegral.integral_zero_ae
        refine Filter.Eventually.of_forall fun t ht => hz t ?_
        rw [Set.uIoc_of_le h1] at ht
        exact ht.1.le.trans (le_abs_self t)
      have c1 : Continuous (fun t : ℝ => h (ln j x t)) :=
        hc.comp ((cont_ln j).comp (continuous_const.prodMk continuous_id))
      have c3 : Continuous (fun t : ℝ => η t * avg R j h x) := hη.mul continuous_const
      rw [s, s2, intervalIntegral.integral_sub (c1.intervalIntegrable _ _)
        (c3.intervalIntegrable _ _), intervalIntegral.integral_mul_const, hη1]
      simp [avg]
    · apply intervalIntegral.integral_zero_ae
      refine Filter.Eventually.of_forall fun t ht => hz t ?_
      rw [Set.uIoc_of_ge (by linarith)] at ht
      exact le_abs.2 (Or.inr (by linarith [ht.2]))
  · have a : avg R i h x = 0 := by simp [avg, avg_zero hji hb hj]
    simp [prim, a, avg_zero hji hb hj]

lemma next_box {R : ℝ} {η : ℝ → ℝ} (hηb : ∀ t, η t ≠ 0 → |t| < R) (i : Fin 3) {h : Space → ℝ} (hb : Box R h) :
    Box R (fun x => η (x i) * avg R i h x) := by
  intro x hx j
  by_cases hji : j = i
  · subst hji; exact hηb _ (left_ne_zero_of_mul hx)
  · by_contra hj
    push Not at hj
    exact right_ne_zero_of_mul hx (by simp [avg, avg_zero hji hb hj])

lemma box_norm {R : ℝ} {h : Space → ℝ} (hb : Box R h) {x : Space} (hx : h x ≠ 0) : ‖x‖ < 3 * R := by
  have h0 := hb x hx
  have hR : 0 < R := (abs_nonneg _).trans_lt (h0 0)
  have h1 : ‖x‖ ^ 2 < (3 * R) ^ 2 := by
    rw [EuclideanSpace.norm_sq_eq, Fin.sum_univ_three]
    simp only [Real.norm_eq_abs]
    have q : ∀ j, |x j| ^ 2 < R ^ 2 := fun j => pow_lt_pow_left₀ (h0 j) (abs_nonneg _) two_ne_zero
    nlinarith [q 0, q 1, q 2, sq_nonneg R]
  exact lt_of_pow_lt_pow_left₀ 2 (by positivity) h1

lemma box_compact {R : ℝ} {h : Space → ℝ} (hb : Box R h) : HasCompactSupport h :=
  HasCompactSupport.intro (isCompact_closedBall (0 : Space) (3 * R)) fun x hx => by
    by_contra hne
    exact hx (by simpa using (box_norm hb hne).le)

/-- one direction: the primitive tested against the derivative of a test function -/
lemma step {R : ℝ} {η : ℝ → ℝ} (hη : Continuous η) (hηb : ∀ t, η t ≠ 0 → |t| < R)
    (hη1 : (∫ t in (-R)..R, η t) = 1) (i : Fin 3) {h : Space → ℝ} (hc : Continuous h) (hb : Box R h)
    {φ : Space → ℝ} (hφ : Test φ) :
    (∫ x, prim R η i h x * fderiv ℝ φ x (e i)) = - ((∫ x, h x * φ x) - ∫ x, (η (x i) * avg R i h x) * φ x) := by
  have hpc := prim_cont R hη i hc
  have hps := box_compact (prim_box hη hηb hη1 i hc hb)
  have hnc : Continuous (fun x : Space => η (x i) * avg R i h x) :=
    (hη.comp (cont_coord i)).mul (avg_cont R i hc)
  have hφc := hφ.1.continuous
  have hdc : Continuous (fun x => fderiv ℝ φ x (e i)) :=
    (hφ.1.continuous_fderiv (by simp)).clm_apply continuous_const
  have I1 : Integrable (fun x => h x * φ x) := (hc.mul hφc).integrable_of_hasCompactSupport hφ.2.mul_left
  have I2 : Integrable (fun x : Space => (η (x i) * avg R i h x) * φ x) :=
    (hnc.mul hφc).integrable_of_hasCompactSupport hφ.2.mul_left
  have key := integral_bilinear_hasLineDerivAt_right_eq_neg_left_of_integrable (μ := (volume : Measure Space))
    (f := prim R η i h) (f' := fun x => h x - η (x i) * avg R i h x) (g := φ)
    (g' := fun x => fderiv ℝ φ x (e i)) (v := e i) (B := ContinuousLinearMap.mul ℝ ℝ)
    (((hc.sub hnc).mul hφc).integrable_of_hasCompactSupport hφ.2.mul_left)
    ((hpc.mul hdc).integrable_of_hasCompactSupport hps.mul_right)
    ((hpc.mul hφc).integrable_of_hasCompactSupport hφ.2.mul_left)
    (fun x _ => prim_deriv R hη i hc x)
    (fun x _ => ((hφ.1.differentiable (by simp)) x).hasFDerivAt.hasLineDerivAt (e i))
  simp only [ContinuousLinearMap.mul_apply'] at key
  rw [key, ← integral_sub I1 I2]
  simp only [sub_mul]

/-- a continuous bump on the line with support in (-R, R) and integral 1 -/
lemma exists_bump {R : ℝ} (hR : 0 < R) : ∃ η : ℝ → ℝ, Continuous η ∧ (∀ t, η t ≠ 0 → |t| < R) ∧
    (∫ t in (-R)..R, η t) = 1 ∧ (∀ t, 0 ≤ η t) ∧ η 0 ≠ 0 := by
  have hbc : Continuous (fun t : ℝ => max 0 (R - |t|)) := by fun_prop
  have hpos : 0 < ∫ t in (-R)..R, max 0 (R - |t|) := by
    apply intervalIntegral.intervalIntegral_pos_of_pos_on (hbc.intervalIntegrable _ _) _ (by linarith)
    intro t ht
    have : |t| < R := abs_lt.2 ht
    exact lt_max_of_lt_right (by linarith)
  refine ⟨fun t => (∫ t in (-R)..R, max 0 (R - |t|))⁻¹ * max 0 (R - |t|), by fun_prop, ?_, ?_, ?_, ?_⟩
  · intro t ht
    by_contra hn
    push Not at hn
    exact right_ne_zero_of_mul ht (max_eq_left (by linarith))
  · rw [intervalIntegral.integral_const_mul]
    exact inv_mul_cancel₀ hpos.ne'
  · intro t
    exact mul_nonneg (inv_nonneg.2 hpos.le) (le_max_left _ _)
  · simp [hpos.ne', hR.le, hR.ne']

lemma decomp (x : Space) : x = ((0 + x 0 • e 0) + x 1 • e 1) + x 2 • e 2 := by
  ext j
  fin_cases j <;> simp [e]

theorem vectorSource : FEX1.VectorSource := by
  intro h hc hs h0
  obtain ⟨R, hR, hb⟩ : ∃ R : ℝ, 0 < R ∧ Box R h := by
    obtain ⟨r, hr⟩ := hs.isCompact.isBounded.subset_ball (0 : Space)
    refine ⟨max r 1, by positivity, fun x hx j => ?_⟩
    have h1 : ‖x‖ < r := by simpa using hr (subset_tsupport h hx)
    have h2 : |x j| ≤ ‖x‖ := by simpa using PiLp.norm_apply_le x j
    exact (h2.trans_lt h1).trans_le (le_max_left _ _)
  obtain ⟨η, hη, hηb, hη1, hη0, hηne⟩ := exists_bump hR
  -- the three sources
  let h1 : Space → ℝ := fun x => η (x 0) * avg R 0 h x
  let h2 : Space → ℝ := fun x => η (x 1) * avg R 1 h1 x
  let h3 : Space → ℝ := fun x => η (x 2) * avg R 2 h2 x
  have c1 : Continuous h1 := (hη.comp (cont_coord 0)).mul (avg_cont R 0 hc)
  have c2 : Continuous h2 := (hη.comp (cont_coord 1)).mul (avg_cont R 1 c1)
  have b1 : Box R h1 := next_box hηb 0 hb
  have b2 : Box R h2 := next_box hηb 1 b1
  have p0 := prim_box hη hηb hη1 0 hc hb
  have p1 := prim_box hη hηb hη1 1 c1 b1
  have p2 := prim_box hη hηb hη1 2 c2 b2
  -- the last source is a number times the product bump
  let A : Space → ℝ := avg R 2 (avg R 1 (avg R 0 h))
  let P : Space → ℝ := fun x => η (x 0) * η (x 1) * η (x 2)
  have hA : ∀ x, A x = A 0 := by
    have s0 : ∀ x (s : ℝ), A (x + s • e 0) = A x :=
      avg_shift_ne R (by decide) (avg_shift_ne R (by decide) (avg_shift R 0 h))
    have s1 : ∀ x (s : ℝ), A (x + s • e 1) = A x := avg_shift_ne R (by decide) (avg_shift R 1 _)
    have s2 : ∀ x (s : ℝ), A (x + s • e 2) = A x := avg_shift R 2 _
    intro x
    rw [decomp x, s2, s1, s0]
  have h3eq : ∀ x, h3 x = A 0 * P x := by
    intro x
    have e2 : h2 = fun y => (η (y 1) * η (y 0)) * avg R 1 (avg R 0 h) y := by
      funext y
      change η (y 1) * avg R 1 (fun z => η (z 0) * avg R 0 h z) y = _
      rw [avg_mul R 1 (w := fun z => η (z 0)) _ (fun x t => by simp only [ln_ne (show (0 : Fin 3) ≠ 1 by decide)])]
      ring
    change η (x 2) * avg R 2 h2 x = _
    rw [e2, avg_mul R 2 (w := fun y => η (y 1) * η (y 0)) _ (fun x t => by
      simp only [ln_ne (show (0 : Fin 3) ≠ 2 by decide), ln_ne (show (1 : Fin 3) ≠ 2 by decide)]), ← hA x]
    simp only [A, P]
    ring
  have total : ∀ φ, Test φ → (∫ x, prim R η 0 h x * fderiv ℝ φ x (e 0)) +
      (∫ x, prim R η 1 h1 x * fderiv ℝ φ x (e 1)) + (∫ x, prim R η 2 h2 x * fderiv ℝ φ x (e 2)) =
      - (∫ x, h x * φ x) + A 0 * ∫ x, P x * φ x := by
    intro φ hφ
    have t0 := step hη hηb hη1 0 hc hb hφ
    have t1 := step hη hηb hη1 1 c1 b1 hφ
    have t2 := step hη hηb hη1 2 c2 b2 hφ
    have t3 : (∫ x, h3 x * φ x) = A 0 * ∫ x, P x * φ x := by
      rw [← integral_const_mul]
      simp only [h3eq, mul_assoc]
    rw [t0, t1, t2, ← t3]
    simp only [h1, h2, h3]
    ring
  -- the number is zero
  have hPc : Continuous P :=
    ((hη.comp (cont_coord 0)).mul (hη.comp (cont_coord 1))).mul (hη.comp (cont_coord 2))
  have hPb : Box R P := by
    intro x hx j
    have q := mul_ne_zero_iff.1 hx
    have q' := mul_ne_zero_iff.1 q.1
    fin_cases j
    exacts [hηb _ q'.1, hηb _ q'.2, hηb _ q.2]
  have hPpos : 0 < ∫ x, P x :=
    hPc.integral_pos_of_hasCompactSupport_nonneg_nonzero (box_compact hPb)
      (fun x => mul_nonneg (mul_nonneg (hη0 _) (hη0 _)) (hη0 _)) (x := 0) (by simp [P, hηne])
  have hA0 : A 0 = 0 := by
    let ψ : ContDiffBump (0 : Space) := ⟨3 * R, 3 * R + 1, by positivity, by linarith⟩
    have hψ : Test ψ := ⟨ψ.contDiff, ψ.hasCompactSupport⟩
    have one : ∀ g : Space → ℝ, Box R g → (∫ x, g x * ψ x) = ∫ x, g x := by
      intro g hg
      refine integral_congr_ae (Filter.Eventually.of_forall fun x => ?_)
      by_cases hx : g x = 0
      · simp [hx]
      · have : ψ x = 1 := ψ.one_of_mem_closedBall (by simpa using (box_norm hg hx).le)
        simp [this]
    have der : ∀ (g : Space → ℝ) (v : Space), Box R g → (∫ x, g x * fderiv ℝ ψ x v) = 0 := by
      intro g v hg
      rw [← integral_zero Space ℝ (μ := volume)]
      refine integral_congr_ae (Filter.Eventually.of_forall fun x => ?_)
      by_cases hx : g x = 0
      · simp [hx]
      · have hE : (ψ : Space → ℝ) =ᶠ[nhds x] fun _ => (1 : ℝ) :=
          ψ.eventuallyEq_one_of_mem_ball (by simpa using box_norm hg hx)
        simp [hE.fderiv_eq]
    have := total ψ hψ
    rw [der _ _ p0, der _ _ p1, der _ _ p2, one h hb, one P hPb, h0] at this
    simp only [add_zero, neg_zero, zero_add] at this
    exact (mul_eq_zero.1 this.symm).resolve_right hPpos.ne'
  -- the field
  have k0 := prim_cont R hη 0 hc
  have k1 := prim_cont R hη 1 c1
  have k2 := prim_cont R hη 2 c2
  refine ⟨fun x => prim R η 0 h x • e 0 + prim R η 1 h1 x • e 1 + prim R η 2 h2 x • e 2,
    ((k0.smul continuous_const).add (k1.smul continuous_const)).add (k2.smul continuous_const),
    (((box_compact p0).smul_right).add ((box_compact p1).smul_right)).add ((box_compact p2).smul_right), ?_⟩
  intro φ hφ
  have hg : ∀ x v, inner ℝ v (gradient φ x) = fderiv ℝ φ x v := by
    intro x v
    rw [real_inner_comm]
    simp [gradient]
  have I : ∀ (g : Space → ℝ) (v : Space), Continuous g → Box R g →
      Integrable (fun x => g x * fderiv ℝ φ x v) := fun g v hgc hgb =>
    (hgc.mul ((hφ.1.continuous_fderiv (by simp)).clm_apply continuous_const)).integrable_of_hasCompactSupport
      (box_compact hgb).mul_right
  have T := total φ hφ
  rw [hA0, zero_mul, add_zero] at T
  have I01 : Integrable (fun x => prim R η 0 h x * fderiv ℝ φ x (e 0) + prim R η 1 h1 x * fderiv ℝ φ x (e 1)) :=
    (I _ _ k0 p0).add (I _ _ k1 p1)
  rw [← T, ← integral_add (I _ _ k0 p0) (I _ _ k1 p1), ← integral_add I01 (I _ _ k2 p2)]
  simp only [hg, map_add, map_smul, smul_eq_mul]

end FEX1.A1

#print axioms FEX1.A1.vectorSource
