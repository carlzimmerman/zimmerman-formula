/-
CKC1 MUTATE twin (must FAIL to compile). Lane CKC1, folder closure_2026_11_28/CKC1_count_key_carrier.
Written on 2026-11-29, after the lane landed, for a deposit (disclosed). Same theorems and proofs as CKC1.lean with one
thing made false in each; it certifies nothing and no number, label or verdict.
  U1a end states swapped.          U1b switch cost claimed negative.     U1c tolerance inequality reversed.
  A1 e2 = u^2 (factor 1/2 lost).    A3 r = 1 + 1/Gamma.                    B1 dx/dq = 1 + D cos q.
  C1 Delta F = +3/4.                C3 mu_req inequality reversed.
kappa = 1/2 FITTED; not theory closed. Adopts nothing.
-/
import Mathlib

namespace CKC1_MUTATE

open intervalIntegral in
theorem U1a_any_path (mu mu' : ℝ → ℝ) (K n s0 s1 : ℝ)
    (hd : ∀ s ∈ Set.uIcc s0 s1, HasDerivAt mu (mu' s) s) (hne : ∀ s ∈ Set.uIcc s0 s1, mu s ≠ 0)
    (hint : IntervalIntegrable (fun s => -K * n * mu' s / mu s ^ 3) MeasureTheory.volume s0 s1) :
    ∫ s in s0..s1, -K * n * mu' s / mu s ^ 3 = K * n / (2 * mu s0 ^ 2) - K * n / (2 * mu s1 ^ 2) := by
  apply integral_eq_sub_of_hasDerivAt (f := fun s => K * n / (2 * mu s ^ 2)) _ hint
  intro s hs
  have h0 := hne s hs
  have hsq : HasDerivAt (fun y => 2 * mu y ^ 2) (2 * (2 * mu s * mu' s)) s := by
    have := ((hd s hs).mul (hd s hs)).const_mul 2
    refine (this.congr_deriv (by ring)).congr_of_eventuallyEq ?_
    exact Filter.Eventually.of_forall (fun y => by simp only [Pi.mul_apply]; ring)
  have hq := (hasDerivAt_const s (K * n)).div hsq (by positivity)
  refine hq.congr_deriv ?_
  field_simp
  ring

theorem U1b_switch_cost (K n mi mo : ℝ) (hKn : 0 < K * n) (hi : 0 < mi) (hio : mi < mo) :
    K * n / (2 * mi ^ 2) - K * n / (2 * mo ^ 2) = (K * n / 2) * (1 / mi ^ 2 - 1 / mo ^ 2) ∧
      K * n / (2 * mi ^ 2) - K * n / (2 * mo ^ 2) < 0 ∧
      n ^ 2 * (K / (2 * mi ^ 2)) = n * (K * n / (2 * mi ^ 2)) := by
  have ho : 0 < mo := by linarith
  have hsq : mi ^ 2 < mo ^ 2 := by nlinarith
  refine ⟨by ring, ?_, by ring⟩
  have h1 : K * n / (2 * mo ^ 2) < K * n / (2 * mi ^ 2) :=
    div_lt_div_of_pos_left hKn (by positivity) (by linarith)
  linarith

theorem U1c_tolerance (delta c B : ℝ) (hd : 0 ≤ delta) (hc : 0 < c) (hB : 0 ≤ B) :
    c * delta ^ 2 ≤ B ↔ Real.sqrt (B / c) ≤ delta := by
  have hq : 0 ≤ B / c := div_nonneg hB hc.le
  have hs := Real.sq_sqrt hq
  have hm : B / c * c = B := div_mul_cancel₀ _ hc.ne'
  constructor
  · intro h
    have h2 : delta ^ 2 ≤ B / c := by rw [le_div_iff₀ hc]; linarith
    calc delta = Real.sqrt (delta ^ 2) := (Real.sqrt_sq hd).symm
      _ ≤ Real.sqrt (B / c) := Real.sqrt_le_sqrt h2
  · intro h
    have h2 : delta ^ 2 ≤ B / c := by nlinarith [Real.sqrt_nonneg (B / c)]
    nlinarith

theorem A1_rankine_hugoniot (r1 r2 w1 w2 p2 e2 : ℝ) (hr1 : r1 ≠ 0) (hr2 : r2 ≠ 0) (hu : w1 - w2 ≠ 0)
    (hmass : r1 * w1 = r2 * w2) (hmom : r1 * w1 * w1 = p2 + r1 * w1 * w2)
    (hen : w1 ^ 2 / 2 = e2 + p2 / r2 + w2 ^ 2 / 2) :
    e2 = (w1 - w2) ^ 2 ∧ p2 / (r2 * e2) = 2 / (r2 / r1 - 1) := by
  have hp : p2 = r1 * w1 * (w1 - w2) := by linear_combination (-1 : ℝ) * hmom
  have hq : p2 / r2 = w2 * (w1 - w2) := by
    rw [hp, hmass]
    field_simp
  have he : e2 = (w1 - w2) ^ 2 / 2 := by linear_combination (-1 : ℝ) * hen - hq
  refine ⟨he, ?_⟩
  have he0 : e2 ≠ 0 := by rw [he]; positivity
  have hrr : r2 / r1 - 1 ≠ 0 := by
    intro h
    have h1 : r2 = r1 := by field_simp at h; linarith
    rw [h1] at hmass
    exact hu (by linarith [mul_left_cancel₀ hr1 hmass])
  rw [div_eq_div_iff (mul_ne_zero hr2 he0) hrr, hp, he]
  have hx : r1 * w1 * (w1 - w2) * (r2 / r1 - 1) = w1 * (w1 - w2) * (r2 - r1) := by
    field_simp
  linear_combination hx - (w1 - w2) * hmass

theorem A3_compression (Gam r Gmax T eres v : ℝ) (hG : 0 < Gam) (hr : 1 < r) (he : 0 < eres)
    (hv : 0 < v) (hGr : Gam = 2 / (r - 1)) :
    r = 1 + 1 / Gam ∧ (Gam ≤ Gmax → 1 + 2 / Gmax ≤ r) ∧
      (Gam * eres / (v ^ 2 / 2) ≤ T ↔ Gam ≤ T * (v ^ 2 / 2) / eres) := by
  have hr1 : r - 1 ≠ 0 := by linarith
  have hr' : 2 / Gam = r - 1 := by rw [hGr]; field_simp
  refine ⟨by linarith, ?_, ?_⟩
  · intro h
    have : 2 / Gmax ≤ 2 / Gam := div_le_div_of_nonneg_left (by norm_num) hG h
    linarith
  · have hv2 : 0 < v ^ 2 / 2 := by positivity
    rw [div_le_iff₀ hv2, le_div_iff₀ he]

theorem B1_zeldovich (D : ℝ) (hD0 : 0 ≤ D) (hD1 : D < 1) :
    (∀ q : ℝ, HasDerivAt (fun y => y - D * Real.sin y) (1 + D * Real.cos q) q) ∧
      (∀ q : ℝ, 0 < 1 - D * Real.cos q) ∧
      (∀ M : ℝ, 0 < M → ∃ D' : ℝ, 0 ≤ D' ∧ D' < 1 ∧ M < 1 / (1 - D')) := by
  refine ⟨?_, ?_, ?_⟩
  · intro q
    exact (hasDerivAt_id' q).sub ((Real.hasDerivAt_sin q).const_mul D)
  · intro q
    have hc := Real.cos_le_one q
    nlinarith
  · intro M hM
    refine ⟨1 - 1 / (M + 1), ?_, ?_, ?_⟩
    · have : 1 / (M + 1) ≤ 1 := by rw [div_le_one (by linarith)]; linarith
      linarith
    · have : 0 < 1 / (M + 1) := by positivity
      linarith
    · have : 1 - (1 - 1 / (M + 1)) = 1 / (M + 1) := by ring
      rw [this, one_div_one_div]
      linarith

theorem C1_spinodal (s : ℝ) (hs : s ^ 2 = 3) :
    (-s / 3) ^ 3 - (-s / 3) - 2 * s / 9 = 0 ∧ 3 * (-s / 3) ^ 2 - 1 = 0 ∧
      (2 * s / 3) ^ 3 - 2 * s / 3 - 2 * s / 9 = 0 ∧
      ((2 * s / 3) ^ 4 / 4 - (2 * s / 3) ^ 2 / 2 - 2 * s / 9 * (2 * s / 3))
        - ((-s / 3) ^ 4 / 4 - (-s / 3) ^ 2 / 2 - 2 * s / 9 * (-s / 3)) = 3 / 4 := by
  refine ⟨?_, ?_, ?_, ?_⟩
  · linear_combination (-s / 27) * hs
  · linear_combination hs / 3
  · linear_combination (8 * s / 27) * hs
  · linear_combination ((15 * s ^ 2 - 81) / 324) * hs

theorem C3_spike_bound (g rho mu KE : ℝ) (hg : 0 < g) (hKE : 0 < KE) (hmu : 0 ≤ mu) (hrho : 0 ≤ rho) :
    rho ≤ mu ^ 2 * KE / g ↔ mu ≤ Real.sqrt (g * rho / KE) := by
  have ha : 0 ≤ g * rho / KE := by positivity
  have hs := Real.sq_sqrt ha
  constructor
  · intro h
    have h2 : g * rho / KE ≤ mu ^ 2 := by
      rw [div_le_iff₀ hKE]; rw [le_div_iff₀ hg] at h; linarith
    calc Real.sqrt (g * rho / KE) ≤ Real.sqrt (mu ^ 2) := Real.sqrt_le_sqrt h2
      _ = mu := Real.sqrt_sq hmu
  · intro h
    have h2 : g * rho / KE ≤ mu ^ 2 := by nlinarith [Real.sqrt_nonneg (g * rho / KE)]
    rw [div_le_iff₀ hKE] at h2
    rw [le_div_iff₀ hg]
    linarith

end CKC1_MUTATE
