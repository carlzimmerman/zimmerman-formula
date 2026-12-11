import Mathlib

/-!
# GRAVCERT_Jstress — the held clock's J-stress diverges at the Killing horizon

H4 of the GRAVCERT criteria.  On Schwarzschild (`Lambda = 0`) with a held clock (`h' = 0`,
`e^{2A} = e^{-2B} = f = 1 - 2M/r`), the clock acceleration is `sigma = f'/(2 sqrt f)`, which diverges
like `1/sqrt f` at `r = 2M`.  The law's `J(sigma) = (a0^2/K)(sigma/a0 - log(1 + sigma/a0))` therefore
diverges, and the J-stress term in the reduced `EL_A` is `r^2 J(sigma)` (the total-derivative part is
bounded).  This module proves

    Tendsto (fun r => r^2 * J(sigma(r))) (nhdsWithin (2M) (Ioi (2M))) atTop,

i.e. the J stress is unbounded at the horizon: the held clock cannot solve `EL_A` there.  BHS1's
recorded sharper leading term is `(2 M^2 a0^2/K) log(r - 2M)` (`bhs1_derive.out` lines 20-21); this
module proves the divergence (unboundedness), not the sharp constant.
-/

namespace GRAVCERT

open Filter Topology Real Set

noncomputable section

namespace Horizon

/-- the Schwarzschild lapse `f = 1 - 2M/r`. -/
def fSch (M r : ℝ) : ℝ := 1 - 2 * M / r

/-- the held clock's acceleration `sigma = f'/(2 sqrt f) = (M/r^2)/sqrt f`. -/
def sigHeld (M r : ℝ) : ℝ := (2 * M / r ^ 2) / (2 * Real.sqrt (fSch M r))

/-- the law's `J(sigma) = (a0^2/K)(sigma/a0 - log(1 + sigma/a0))`. -/
def Jlaw (a0 K x : ℝ) : ℝ := a0 ^ 2 / K * (x / a0 - Real.log (1 + x / a0))

/-- the J-stress term in the reduced `EL_A` on a held clock: `r^2 J(sigma)`. -/
def heldJStress (a0 K M r : ℝ) : ℝ := r ^ 2 * Jlaw a0 K (sigHeld M r)

/-- `log y <= y/2` for `y > 0`, from `log y = 2 log(sqrt y) <= 2(sqrt y - 1) <= y/2`. -/
lemma log_le_half {y : ℝ} (hy : 0 < y) : Real.log y ≤ y / 2 := by
  have hs : 0 < Real.sqrt y := Real.sqrt_pos.mpr hy
  have h1 : Real.log y = 2 * Real.log (Real.sqrt y) := by
    rw [Real.log_sqrt hy.le]; ring
  have h2 : Real.log (Real.sqrt y) ≤ Real.sqrt y - 1 := Real.log_le_sub_one_of_pos hs
  have h3 : 2 * (Real.sqrt y - 1) ≤ y / 2 := by
    nlinarith [sq_nonneg (Real.sqrt y - 2), Real.sq_sqrt hy.le]
  linarith

/-- the J law tends to `atTop` at large `sigma` (the linear term dominates the log). -/
lemma tendsto_Jlaw_atTop {a0 K : ℝ} (ha0 : 0 < a0) (hK : 0 < K) :
    Tendsto (fun x : ℝ => Jlaw a0 K x) atTop atTop := by
  have hcoef : 0 < a0 / (4 * K) := by positivity
  refine tendsto_atTop_mono' atTop ?_ (tendsto_id.const_mul_atTop hcoef)
  filter_upwards [eventually_ge_atTop (2 * a0)] with x hx
  have hx0 : 0 ≤ x := by linarith
  have hy : 0 < 1 + x / a0 := by positivity
  have hlog := log_le_half hy
  have hKpos : 0 < K := hK
  have ha0pos : 0 < a0 := ha0
  -- J >= (a0^2/K) * (x/a0 - (1 + x/a0)/2) = (a0^2/K) * (x/a0 - 1)/2 >= (a0/(4K)) x
  have h1 : a0 ^ 2 / K * (x / a0 - (1 + x / a0) / 2) ≤ Jlaw a0 K x := by
    unfold Jlaw
    have : 0 ≤ a0 ^ 2 / K := by positivity
    exact mul_le_mul_of_nonneg_left (by linarith) this
  have h2 : a0 / (4 * K) * x ≤ a0 ^ 2 / K * (x / a0 - (1 + x / a0) / 2) := by
    have hx2 : 2 * a0 ≤ x := by linarith
    have e : a0 ^ 2 / K * (x / a0 - (1 + x / a0) / 2) = a0 * (x - a0) / (2 * K) := by
      field_simp
      ring
    rw [e, show a0 / (4 * K) * x = a0 * x / (4 * K) by ring]
    rw [div_le_div_iff₀ (by positivity) (by positivity)]
    nlinarith [mul_nonneg ha0.le (by linarith : (0 : ℝ) ≤ x - 2 * a0)]
  exact le_trans h2 h1

/-- the held clock's acceleration tends to `atTop` at `r -> 2M+`. -/
lemma tendsto_sigHeld_atTop {M : ℝ} (hM : 0 < M) :
    Tendsto (fun r : ℝ => sigHeld M r) (𝓝[>] (2 * M)) atTop := by
  have hMne : M ≠ 0 := hM.ne'
  have h2M : (0 : ℝ) < 2 * M := by positivity
  -- f = (r - 2M)/r -> 0+
  have hf0 : Tendsto (fun r : ℝ => fSch M r) (𝓝[>] (2 * M)) (𝓝 0) := by
    have hnum : Tendsto (fun r : ℝ => r - 2 * M) (𝓝[>] (2 * M)) (𝓝 0) := by
      have h := (tendsto_id.sub_const (2 * M)).mono_left
        (nhdsWithin_le_nhds (a := 2 * M) (s := Ioi (2 * M)))
      simpa using h
    have hden : Tendsto (fun r : ℝ => r) (𝓝[>] (2 * M)) (𝓝 (2 * M)) :=
      tendsto_id.mono_left (nhdsWithin_le_nhds (a := 2 * M) (s := Ioi (2 * M)))
    have hdiv : Tendsto (fun r : ℝ => (r - 2 * M) / r) (𝓝[>] (2 * M)) (𝓝 0) := by
      have h := hnum.div hden h2M.ne'
      convert h using 1
      · ext r; rfl
      · simp
    refine hdiv.congr' ?_
    filter_upwards [self_mem_nhdsWithin] with r hr
    have hrgt : 2 * M < r := hr
    unfold fSch
    have hr0 : 0 < r := lt_trans h2M hrgt
    rw [show 1 - 2 * M / r = (r - 2 * M) / r by field_simp]
  -- sqrt f -> 0+
  have hsq0 : Tendsto (fun r : ℝ => Real.sqrt (fSch M r)) (𝓝[>] (2 * M)) (𝓝[>] 0) := by
    refine tendsto_nhdsWithin_of_tendsto_nhds_of_eventually_within
      (fun r : ℝ => Real.sqrt (fSch M r)) ?_ ?_
    · have h := (Real.continuous_sqrt.tendsto 0).comp hf0
      simpa [Function.comp_def, Real.sqrt_zero] using h
    · filter_upwards [self_mem_nhdsWithin] with r hr
      have hrgt : 2 * M < r := hr
      have hr0 : 0 < r := lt_trans h2M hrgt
      exact Real.sqrt_pos.mpr (by
        unfold fSch
        rw [show 1 - 2 * M / r = (r - 2 * M) / r by field_simp]
        exact div_pos (sub_pos.mpr hrgt) hr0)
  -- (sqrt f)^-1 -> atTop
  have hinv : Tendsto (fun r : ℝ => (Real.sqrt (fSch M r))⁻¹) (𝓝[>] (2 * M)) atTop :=
    tendsto_inv_nhdsGT_zero.comp hsq0
  -- sigHeld = (M/r^2) * (sqrt f)^-1, and M/r^2 >= 1/(16M) eventually
  have hsig_eq : ∀ᶠ r : ℝ in 𝓝[>] (2 * M),
      sigHeld M r = (M / r ^ 2) * (Real.sqrt (fSch M r))⁻¹ := by
    filter_upwards [self_mem_nhdsWithin] with r hr
    have hrgt : 2 * M < r := hr
    unfold sigHeld
    have hr0 : r ≠ 0 := (lt_trans h2M hrgt).ne'
    have hfpos : 0 < fSch M r := by
      unfold fSch
      rw [show 1 - 2 * M / r = (r - 2 * M) / r by field_simp]
      exact div_pos (sub_pos.mpr hrgt) (lt_trans h2M hrgt)
    have hs : Real.sqrt (fSch M r) ≠ 0 := (Real.sqrt_pos.mpr hfpos).ne'
    field_simp
  have hfactor : ∀ᶠ r : ℝ in 𝓝[>] (2 * M), (1 / (16 * M)) ≤ M / r ^ 2 := by
    have hlt : ∀ᶠ r : ℝ in 𝓝[>] (2 * M), r < 3 * M := by
      have hcont : Tendsto (fun r : ℝ => r) (𝓝[>] (2 * M)) (𝓝 (2 * M)) :=
        tendsto_id.mono_left (nhdsWithin_le_nhds (a := 2 * M) (s := Ioi (2 * M)))
      exact hcont.eventually (isOpen_Iio.mem_nhds (by linarith : 2 * M < 3 * M))
    filter_upwards [self_mem_nhdsWithin, hlt] with r hr hlt
    have hrgt : 2 * M < r := hr
    have hr0 : 0 < r := lt_trans h2M hrgt
    have hr2low : (2 * M) ^ 2 ≤ r ^ 2 := pow_le_pow_left₀ (by positivity) hrgt.le 2
    have hr2up : r ^ 2 ≤ (3 * M) ^ 2 := pow_le_pow_left₀ hr0.le hlt.le 2
    rw [div_le_div_iff₀ (by positivity) (by positivity)]
    nlinarith [hr2up, hM]
  refine tendsto_atTop_mono' _ ?_ (tendsto_const_mul_atTop_of_pos (by positivity : (0:ℝ) < 1 / (16 * M)) |>.2 hinv)
  filter_upwards [hsig_eq, hfactor, hinv.eventually_ge_atTop 0] with r he hf hge
  rw [he]
  have hMpos : 0 < M := hM
  have : (1 / (16 * M)) * (Real.sqrt (fSch M r))⁻¹ ≤ (M / r ^ 2) * (Real.sqrt (fSch M r))⁻¹ :=
    mul_le_mul_of_nonneg_right hf (by positivity)
  exact this

/-- **H4**: the held clock's J stress `r^2 J(sigma)` is unbounded at the Schwarzschild horizon
    `r -> 2M+`. -/
theorem held_J_stress_unbounded {a0 K M : ℝ} (ha0 : 0 < a0) (hK : 0 < K) (hM : 0 < M) :
    Tendsto (fun r : ℝ => heldJStress a0 K M r) (𝓝[>] (2 * M)) atTop := by
  have hJ : Tendsto (fun r : ℝ => Jlaw a0 K (sigHeld M r)) (𝓝[>] (2 * M)) atTop :=
    (tendsto_Jlaw_atTop ha0 hK).comp (tendsto_sigHeld_atTop hM)
  have h2M : (0 : ℝ) < 2 * M := by positivity
  have hc : (0 : ℝ) < (2 * M) ^ 2 := by positivity
  -- eventually (2M)^2 <= r^2, and J >= 0
  have hr2 : ∀ᶠ r : ℝ in 𝓝[>] (2 * M), (2 * M) ^ 2 ≤ r ^ 2 := by
    filter_upwards [self_mem_nhdsWithin] with r hr
    have hrgt : 2 * M < r := hr
    exact pow_le_pow_left₀ (by positivity) hrgt.le 2
  have hJnonneg : ∀ᶠ r : ℝ in 𝓝[>] (2 * M), 0 ≤ Jlaw a0 K (sigHeld M r) :=
    hJ.eventually_ge_atTop 0
  refine tendsto_atTop_mono' _ ?_ (Tendsto.const_mul_atTop hc hJ)
  filter_upwards [hr2, hJnonneg] with r h1 h2
  unfold heldJStress
  exact mul_le_mul_of_nonneg_right h1 h2

end Horizon

end

end GRAVCERT
