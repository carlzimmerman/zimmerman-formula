import SOB1.Torus
import DRV1.Lattice
import Mathlib.MeasureTheory.Constructions.HaarToSphere
import Mathlib.Analysis.SpecialFunctions.Integrals.Basic
import Mathlib.Analysis.InnerProductSpace.Calculus

/-!
# SOB1.R3 — A5: S2b on all of R^3, the variational exhaustion route

Criteria FROZEN_CRITERIA_A5.md (committed alone first). Energy density c fB(|w|/a0) (SOB1's form B, `Pf`),
fB(t) = t^2 - 2 t + 2 log(1 + t) (`DRV1.LAT.fB`), on E3 = EuclideanSpace R (Fin 3).

* `fB_bounds` (T1): fB nondecreasing on [0, inf), fB(t) <= (2/3) t^3, fB(t) >= t^3/3 on [0, 1].
* `tail_infinite_energy` (T2): a potential with |grad u| >= k/|x| outside R0 (the deep-MOND tail) has a
  non-integrable energy density: infinite energy.
* `unbounded_below` (T3): for a source of mass M > 0 supported in a ball, compactly supported Lipschitz potentials
  make the energy E(u) = int c fB(|grad u|/a0) + int rho u as negative as desired.
-/

open MeasureTheory Real Set Filter Topology Metric

namespace SOB1.R3

local notation "fB" => DRV1.LAT.fB

/-! ## T1 -/

theorem nonneg_of_hasDeriv {f f' : ℝ → ℝ} {T : ℝ} (h0 : f 0 = 0)
    (hd : ∀ t ∈ Icc 0 T, HasDerivAt f (f' t) t) (hp : ∀ t ∈ Ioo 0 T, 0 ≤ f' t) :
    ∀ t ∈ Icc 0 T, 0 ≤ f t := by
  have hmono : MonotoneOn f (Icc 0 T) := monotoneOn_of_deriv_nonneg (convex_Icc 0 T)
    (fun t ht => (hd t ht).continuousAt.continuousWithinAt)
    (fun t ht => by
      rw [interior_Icc] at ht; exact (hd t (Ioo_subset_Icc_self ht)).differentiableAt.differentiableWithinAt)
    (fun t ht => by
      rw [interior_Icc] at ht; rw [(hd t (Ioo_subset_Icc_self ht)).deriv]; exact hp t ht)
  intro t ht
  rw [← h0]; exact hmono ⟨le_refl 0, ht.1.trans ht.2⟩ ht ht.1

theorem fB_zero : fB 0 = 0 := by simp [DRV1.LAT.fB]

theorem fB_deriv {t : ℝ} (ht : 0 ≤ t) : HasDerivAt fB (2 * t ^ 2 / (1 + t)) t := by
  have h := DRV1.LAT.fB_hasDeriv (t := t) (by linarith)
  have h1 : (1 + t) ≠ 0 := by linarith
  convert h using 1
  field_simp; ring

/-- T1 -/
theorem fB_bounds :
    MonotoneOn fB (Ici 0) ∧ (∀ t, 0 ≤ t → fB t ≤ 2 / 3 * t ^ 3) ∧ (∀ t ∈ Icc (0 : ℝ) 1, t ^ 3 / 3 ≤ fB t) := by
  refine ⟨?_, ?_, ?_⟩
  · refine monotoneOn_of_deriv_nonneg (convex_Ici 0)
      (fun t ht => (fB_deriv ht).continuousAt.continuousWithinAt)
      (fun t ht => by
        rw [interior_Ici] at ht; exact (fB_deriv (le_of_lt ht)).differentiableAt.differentiableWithinAt)
      (fun t ht => by
        rw [interior_Ici] at ht
        have ht' : (0 : ℝ) < t := ht
        rw [(fB_deriv ht'.le).deriv]; positivity)
  · intro t ht
    have := nonneg_of_hasDeriv (f := fun s => 2 / 3 * s ^ 3 - fB s) (f' := fun s => 2 * s ^ 2 - 2 * s ^ 2 / (1 + s))
      (T := t) (by simp [fB_zero])
      (fun s hs => ((hasDerivAt_pow 3 s).const_mul (2 / 3)).sub (fB_deriv hs.1) |>.congr_deriv (by ring))
      (fun s hs => by
        have h1 : 0 < 1 + s := by linarith [hs.1]
        rw [sub_nonneg, div_le_iff₀ h1]; nlinarith [hs.1, sq_nonneg s])
      t ⟨ht, le_rfl⟩
    linarith
  · intro t ht
    have := nonneg_of_hasDeriv (f := fun s => fB s - s ^ 3 / 3) (f' := fun s => 2 * s ^ 2 / (1 + s) - s ^ 2)
      (T := 1) (by simp [fB_zero])
      (fun s hs => (fB_deriv hs.1).sub ((hasDerivAt_pow 3 s).div_const 3) |>.congr_deriv (by ring))
      (fun s hs => by
        have h1 : 0 < 1 + s := by linarith [hs.1]
        rw [sub_nonneg, le_div_iff₀ h1]; nlinarith [hs.1, hs.2, sq_nonneg s])
      t ht
    linarith

theorem fB_nonneg {t : ℝ} (ht : 0 ≤ t) : 0 ≤ fB t := by
  have := fB_bounds.1 (mem_Ici.2 le_rfl) (mem_Ici.2 ht) ht
  rwa [fB_zero] at this

/-! ## Radial integrals on E3 -/

/-- E3 -/
abbrev E3 := EuclideanSpace ℝ (Fin 3)

/-- 3 vol(B1) = 4 pi, kept symbolic -/
noncomputable def vB : ℝ := (volume : Measure E3).real (ball (0 : E3) 1)

theorem vB_pos : 0 < vB := by
  unfold vB; rw [measureReal_def]
  exact ENNReal.toReal_pos (measure_ball_pos _ _ one_pos).ne' measure_ball_lt_top.ne

/-- the radial integral of a function supported in [a, b] (0 < a) -/
theorem radial_integral (φ : ℝ → ℝ) {a b : ℝ} (ha : 0 < a) (hab : a ≤ b) :
    ∫ x : E3, (Icc a b).indicator φ ‖x‖ = 3 * vB * ∫ r in a..b, r ^ 2 * φ r := by
  have hint : ∫ y in Ioi (0 : ℝ), y ^ (3 - 1) • (Icc a b).indicator φ y = ∫ r in a..b, r ^ 2 * φ r := by
    have e : (fun y : ℝ => y ^ (3 - 1) • (Icc a b).indicator φ y) = (Icc a b).indicator (fun y => y ^ 2 * φ y) := by
      funext y; by_cases hy : y ∈ Icc a b <;> simp [hy]
    rw [e, setIntegral_indicator measurableSet_Icc,
      show Ioi (0 : ℝ) ∩ Icc a b = Icc a b from inter_eq_right.2 fun y hy => ha.trans_le hy.1,
      integral_Icc_eq_integral_Ioc, intervalIntegral.integral_of_le hab]
  have h := integral_fun_norm_addHaar (volume : Measure E3) ((Icc a b).indicator φ)
  rw [finrank_euclideanSpace_fin, hint] at h
  rw [h, vB, nsmul_eq_mul, smul_eq_mul]; push_cast; ring

/-! ## T2 -/

/-- T2: the deep-MOND tail has infinite energy -/
theorem tail_infinite_energy {c a0 k R0 : ℝ} (hc : 0 < c) (ha : 0 < a0) (hk : 0 < k) (hR0 : 0 < R0) (u : E3 → ℝ)
    (htail : ∀ x : E3, R0 ≤ ‖x‖ → k / ‖x‖ ≤ ‖fderiv ℝ u x‖) :
    ¬ Integrable (fun x : E3 => c * fB (‖fderiv ℝ u x‖ / a0)) := by
  intro hI
  set R1 := max R0 (k / a0)
  have hR1 : 0 < R1 := lt_max_of_lt_left hR0
  set I := ∫ x : E3, c * fB (‖fderiv ℝ u x‖ / a0)
  set A := c * k ^ 3 / (3 * a0 ^ 3)
  have hA : 0 < A := by positivity
  have key : ∀ R, R1 ≤ R → 3 * vB * (A * log (R / R1)) ≤ I := by
    intro R hR
    set φ : ℝ → ℝ := fun r => A * r⁻¹ ^ 3
    have hle : ∀ x : E3, (Icc R1 R).indicator φ ‖x‖ ≤ c * fB (‖fderiv ℝ u x‖ / a0) := by
      intro x
      by_cases hx : ‖x‖ ∈ Icc R1 R
      · rw [indicator_of_mem hx]
        have hxp : 0 < ‖x‖ := hR1.trans_le hx.1
        have h1 : k / ‖x‖ ≤ ‖fderiv ℝ u x‖ := htail x ((le_max_left _ _).trans hx.1)
        have h2 : k / (a0 * ‖x‖) ≤ 1 := by
          rw [div_le_one (by positivity)]
          have : k / a0 ≤ ‖x‖ := (le_max_right _ _).trans hx.1
          rw [div_le_iff₀ ha] at this; linarith
        have h3 : k / (a0 * ‖x‖) ≤ ‖fderiv ℝ u x‖ / a0 := by
          rw [div_le_div_iff₀ (by positivity) ha]
          have := (div_le_iff₀ hxp).1 h1
          nlinarith
        have h4 := fB_bounds.1 (mem_Ici.2 (by positivity)) (mem_Ici.2 (by positivity)) h3
        have h5 := fB_bounds.2.2 (k / (a0 * ‖x‖)) ⟨by positivity, h2⟩
        have e : φ ‖x‖ = c * ((k / (a0 * ‖x‖)) ^ 3 / 3) := by
          simp only [φ, A]; field_simp
        rw [e]
        exact mul_le_mul_of_nonneg_left (h5.trans h4) hc.le
      · rw [indicator_of_notMem hx]
        exact mul_nonneg hc.le (fB_nonneg (by positivity))
    have hmono := integral_mono_of_nonneg (Eventually.of_forall fun x => by
        by_cases hx : ‖x‖ ∈ Icc R1 R
        · rw [indicator_of_mem hx]; have : 0 < ‖x‖ := hR1.trans_le hx.1; positivity
        · rw [indicator_of_notMem hx]; simp) hI (Eventually.of_forall hle)
    rw [radial_integral φ hR1 hR] at hmono
    have e : ∫ r in R1..R, r ^ 2 * φ r = A * log (R / R1) := by
      have : ∫ r in R1..R, r ^ 2 * φ r = ∫ r in R1..R, A * r⁻¹ := by
        refine intervalIntegral.integral_congr fun r hr => ?_
        rw [uIcc_of_le hR] at hr
        have : 0 < r := hR1.trans_le hr.1
        simp only [φ]; field_simp
      rw [this, intervalIntegral.integral_const_mul, integral_inv_of_pos hR1 (hR1.trans_le hR)]
    rwa [e] at hmono
  have hv := vB_pos
  set R := R1 * exp (I / (3 * vB * A) + 1)
  have hR : R1 ≤ R := le_mul_of_one_le_right hR1.le (one_le_exp (by
    have : 0 ≤ I := integral_nonneg fun x => mul_nonneg hc.le (fB_nonneg (by positivity))
    positivity))
  have h := key R hR
  rw [show R / R1 = exp (I / (3 * vB * A) + 1) from mul_div_cancel_left₀ _ hR1.ne', log_exp] at h
  have : 3 * vB * (A * (I / (3 * vB * A) + 1)) = I + 3 * vB * A := by field_simp
  rw [this] at h
  have : 0 < 3 * vB * A := by positivity
  linarith

/-! ## T3 -/

/-- the trial profile: log(R/R0) on the ball, log(R/r) on the shell, 0 outside -/
noncomputable def psi (R0 R r : ℝ) : ℝ := if r ≤ R0 then log (R / R0) else if r ≤ R then log (R / r) else 0

/-- the AQUAL energy on R^3 -/
noncomputable def Efun (c a0 : ℝ) (ρ u : E3 → ℝ) : ℝ :=
  (∫ x, c * fB (‖fderiv ℝ u x‖ / a0)) + ∫ x, ρ x * u x

/-- the gradient of the trial on the open shell -/
theorem trial_grad {lam R0 R : ℝ} (hR0 : 0 < R0) (hlam : 0 < lam) {x : E3} (h1 : R0 < ‖x‖) (h2 : ‖x‖ < R) :
    ‖fderiv ℝ (fun y : E3 => -lam * psi R0 R ‖y‖) x‖ = lam / ‖x‖ := by
  have hx : 0 < ‖x‖ := hR0.trans h1
  set v : E3 → ℝ := fun y => -lam * (log R - (1 / 2) * log (‖y‖ ^ 2))
  have hev : (fun y : E3 => -lam * psi R0 R ‖y‖) =ᶠ[𝓝 x] v := by
    have ho : IsOpen {y : E3 | R0 < ‖y‖ ∧ ‖y‖ < R} :=
      (isOpen_lt continuous_const continuous_norm).inter (isOpen_lt continuous_norm continuous_const)
    filter_upwards [ho.mem_nhds ⟨h1, h2⟩] with y hy
    have hyp : 0 < ‖y‖ := hR0.trans hy.1
    simp only [psi, v, if_neg (not_le.2 hy.1), if_pos hy.2.le]
    rw [log_div (by linarith) hyp.ne', log_pow]; push_cast; ring
  have hn : ‖x‖ ^ 2 ≠ 0 := by positivity
  have hg := ((hasStrictFDerivAt_norm_sq x).hasFDerivAt.log hn)
  have hv : HasFDerivAt v ((lam * (‖x‖ ^ 2)⁻¹) • innerSL ℝ x) x := by
    have := ((hasFDerivAt_const (log R) x).sub (hg.const_mul (1 / 2))).const_mul (-lam)
    refine this.congr_fderiv ?_
    ext y; simp [smul_eq_mul]; ring
  rw [hev.fderiv_eq, hv.fderiv, norm_smul, innerSL_apply_norm, Real.norm_eq_abs,
    abs_of_pos (by positivity : (0 : ℝ) < lam * (‖x‖ ^ 2)⁻¹)]
  field_simp

/-- the gradient vanishes inside the ball and outside the support -/
theorem trial_grad_zero {lam R0 R : ℝ} {x : E3} (h : ‖x‖ < R0 ∨ R < ‖x‖) (hRR : R0 < R) :
    fderiv ℝ (fun y : E3 => -lam * psi R0 R ‖y‖) x = 0 := by
  rcases h with h | h
  · have hev : (fun y : E3 => -lam * psi R0 R ‖y‖) =ᶠ[𝓝 x] fun _ => -lam * log (R / R0) := by
      filter_upwards [(isOpen_lt continuous_norm continuous_const).mem_nhds h] with y hy
      simp only [psi, if_pos (le_of_lt (show ‖y‖ < R0 from hy))]
    rw [hev.fderiv_eq, fderiv_const_apply]
  · have hev : (fun y : E3 => -lam * psi R0 R ‖y‖) =ᶠ[𝓝 x] fun _ => (0 : ℝ) := by
      filter_upwards [(isOpen_lt continuous_const continuous_norm).mem_nhds h] with y hy
      have hy' : R < ‖y‖ := hy
      simp only [psi, if_neg (not_le.2 (hRR.trans hy')), if_neg (not_le.2 hy'), mul_zero]
    rw [hev.fderiv_eq, fderiv_const_apply]

theorem fB_cont {t : ℝ} (ht : 0 ≤ t) : ContinuousAt fB t := (fB_deriv ht).continuousAt

/-- T3: for mass M > 0 the R^3 energy is unbounded below on compactly supported trials -/
theorem unbounded_below {c a0 R0 M : ℝ} (hc : 0 < c) (ha : 0 < a0) (hR0 : 0 < R0) (hM : 0 < M)
    (ρ : E3 → ℝ) (hsupp : ∀ x : E3, R0 < ‖x‖ → ρ x = 0) (hmass : ∫ x, ρ x = M) (C : ℝ) :
    ∃ lam R : ℝ, 0 < lam ∧ R0 < R ∧ (∀ y : E3, R < ‖y‖ → -lam * psi R0 R ‖y‖ = 0) ∧
      Integrable (fun x : E3 => c * fB (‖fderiv ℝ (fun y : E3 => -lam * psi R0 R ‖y‖) x‖ / a0)) ∧
      Efun c a0 ρ (fun y : E3 => -lam * psi R0 R ‖y‖) ≤ -C := by
  have hv := vB_pos
  set lam := sqrt (M * a0 ^ 3 / (4 * vB * c))
  have hlam : 0 < lam := sqrt_pos.2 (by positivity)
  have hlam2 : lam ^ 2 = M * a0 ^ 3 / (4 * vB * c) := sq_sqrt (by positivity)
  set L := 2 * max C 0 / (lam * M) + 1
  have hL : 1 ≤ L := by have : 0 ≤ 2 * max C 0 / (lam * M) := by positivity
                        linarith
  set R := R0 * exp L
  have hRR : R0 < R := lt_mul_of_one_lt_right hR0 (one_lt_exp_iff.2 (by linarith))
  have hLR : log (R / R0) = L := by rw [show R / R0 = exp L from mul_div_cancel_left₀ _ hR0.ne', log_exp]
  set u : E3 → ℝ := fun y => -lam * psi R0 R ‖y‖
  set φ : ℝ → ℝ := fun r => c * fB (lam / (a0 * r))
  -- the density, a.e.
  have hae : (fun x : E3 => c * fB (‖fderiv ℝ u x‖ / a0)) =ᵐ[volume] fun x => (Icc R0 R).indicator φ ‖x‖ := by
    have s1 := measure_eq_zero_iff_ae_notMem.1 (Measure.addHaar_sphere (volume : Measure E3) 0 R0)
    have s2 := measure_eq_zero_iff_ae_notMem.1 (Measure.addHaar_sphere (volume : Measure E3) 0 R)
    filter_upwards [s1, s2] with x h1 h2
    simp only [mem_sphere_iff_norm, sub_zero] at h1 h2
    by_cases hx : ‖x‖ ∈ Icc R0 R
    · have hlo : R0 < ‖x‖ := lt_of_le_of_ne hx.1 (Ne.symm h1)
      have hhi : ‖x‖ < R := lt_of_le_of_ne hx.2 h2
      rw [indicator_of_mem hx, trial_grad hR0 hlam hlo hhi]
      simp only [φ]; congr 2; field_simp
    · rw [indicator_of_notMem hx]
      have : ‖x‖ < R0 ∨ R < ‖x‖ := by
        simp only [mem_Icc, not_and_or, not_le] at hx; exact hx
      rw [trial_grad_zero this hRR, norm_zero, zero_div, fB_zero, mul_zero]
  have hφc : ContinuousOn (fun r => r ^ 2 * φ r) (Icc R0 R) := fun r hr => by
    have hr0 : 0 < r := hR0.trans_le hr.1
    refine ((continuousAt_id.pow 2).mul (continuousAt_const.mul ?_)).continuousWithinAt
    exact (fB_cont (by positivity)).comp (continuousAt_const.div (continuousAt_const.mul continuousAt_id)
      (by positivity))
  have hint : Integrable (fun x : E3 => c * fB (‖fderiv ℝ u x‖ / a0)) := by
    refine Integrable.congr ?_ hae.symm
    rw [integrable_fun_norm_addHaar volume, finrank_euclideanSpace_fin]
    have e : (fun y : ℝ => y ^ (3 - 1) • (Icc R0 R).indicator φ y) = (Icc R0 R).indicator (fun y => y ^ 2 * φ y) := by
      funext y; by_cases hy : y ∈ Icc R0 R <;> simp [hy]
    rw [e]
    exact ((integrable_indicator_iff measurableSet_Icc).2 (hφc.integrableOn_Icc)).integrableOn
  -- the energy bound
  have hE1 : ∫ x : E3, c * fB (‖fderiv ℝ u x‖ / a0) ≤ 2 * vB * c * lam ^ 3 / a0 ^ 3 * L := by
    rw [integral_congr_ae hae, radial_integral φ hR0 hRR.le]
    have hb : ∫ r in R0..R, r ^ 2 * φ r ≤ ∫ r in R0..R, (2 / 3 * c * lam ^ 3 / a0 ^ 3) * r⁻¹ := by
      refine intervalIntegral.integral_mono_on hRR.le (hφc.intervalIntegrable_of_Icc hRR.le)
        (ContinuousOn.intervalIntegrable_of_Icc hRR.le (continuousOn_const.mul
          (continuousOn_inv₀.mono fun r hr => (hR0.trans_le hr.1).ne'))) fun r hr => ?_
      have hr0 : 0 < r := hR0.trans_le hr.1
      have h := fB_bounds.2.1 (lam / (a0 * r)) (by positivity)
      have e : (2 / 3 * c * lam ^ 3 / a0 ^ 3) * r⁻¹ = r ^ 2 * (c * (2 / 3 * (lam / (a0 * r)) ^ 3)) := by
        field_simp
      rw [e]
      exact mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left h hc.le) (sq_nonneg _)
    rw [intervalIntegral.integral_const_mul, integral_inv_of_pos hR0 (hR0.trans hRR), hLR] at hb
    have : 3 * vB * (2 / 3 * c * lam ^ 3 / a0 ^ 3 * L) = 2 * vB * c * lam ^ 3 / a0 ^ 3 * L := by ring
    nlinarith
  have hE2 : ∫ x : E3, ρ x * u x = -lam * L * M := by
    have e : (fun x : E3 => ρ x * u x) = fun x => ρ x * (-lam * L) := by
      funext x
      by_cases hx : ‖x‖ ≤ R0
      · simp only [u, psi, if_pos hx, hLR]
      · rw [hsupp x (not_le.1 hx), zero_mul, zero_mul]
    rw [e, integral_mul_const, hmass]; ring
  refine ⟨lam, R, hlam, hRR, fun y hy => ?_, hint, ?_⟩
  · simp only [psi, if_neg (not_le.2 (hRR.trans hy)), if_neg (not_le.2 hy), mul_zero]
  · unfold Efun
    rw [hE2]
    have h3 : 2 * vB * c * lam ^ 3 / a0 ^ 3 = lam * M / 2 := by
      rw [pow_succ, hlam2]; field_simp; ring
    rw [h3] at hE1
    have hL' : lam * M * L = 2 * max C 0 + lam * M := by
      simp only [L]; field_simp
    have hmx := le_max_left C 0
    nlinarith [mul_pos hlam hM]

end SOB1.R3
