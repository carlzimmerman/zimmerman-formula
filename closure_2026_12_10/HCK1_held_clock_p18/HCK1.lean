/-
HCK1: DRV1's candidate P18 (held clock) graded on data. Lean certificate for the algebra and the numeric exclusion.
Criteria: FROZEN_CRITERIA.md section 3 (L1-L4). Information only; adopts nothing; changes no gate word.
Compile from fable_independent_2026/lean_2026:  lake env lean ../../closure_2026_12_10/HCK1_held_clock_p18/HCK1.lean
The field equations themselves (D1, D2) are sympy (hck1_derive.py); L4 states their read-off in polynomial form.
-/
import Mathlib.Analysis.Complex.Trigonometric
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Deriv

namespace HCK1

open Real

/-! ## L1: radial Helmholtz. For U = G M cos(mu r) / r, r U = G M cos(mu r) and (r U)'' = -mu^2 (r U). -/

theorem helmholtz_first (μ r : ℝ) :
    HasDerivAt (fun s => Real.cos (μ * s)) (-(μ * Real.sin (μ * r))) r := by
  have h : HasDerivAt (fun s : ℝ => μ * s) μ r := by simpa using (hasDerivAt_id r).const_mul μ
  exact h.cos.congr_deriv (by ring)

theorem helmholtz_second (μ r : ℝ) :
    HasDerivAt (fun s => -(μ * Real.sin (μ * s))) (-μ ^ 2 * Real.cos (μ * r)) r := by
  have h : HasDerivAt (fun s : ℝ => μ * s) μ r := by simpa using (hasDerivAt_id r).const_mul μ
  exact (h.sin.const_mul μ).neg.congr_deriv (by ring)

/-! ## L2: the held clock's excess factor f(x) = cos x + x sin x - 1 is between (9/20) x^2 and x^2 / 2 for
0 <= x <= 1/10 (delta g = (G M / r^2) f(mu r)). -/

theorem excess_lower (x : ℝ) (h0 : 0 ≤ x) (h1 : x ≤ 1 / 10) :
    (9 / 20) * x ^ 2 ≤ Real.cos x + x * Real.sin x - 1 := by
  have hx : |x| ≤ 1 := by rw [abs_of_nonneg h0]; linarith
  have hc := Real.cos_bound hx
  have hs := Real.sin_bound hx
  rw [abs_of_nonneg h0] at hc hs
  have hc' := (abs_le.mp hc).1
  have hs' := (abs_le.mp hs).1
  have hxs : x * (x - x ^ 3 / 6 - x ^ 5 / 100) ≤ x * Real.sin x :=
    mul_le_mul_of_nonneg_left (by linarith) h0
  have hx2 : x ^ 2 ≤ 1 / 100 := by nlinarith
  have hx4 : x ^ 4 ≤ x ^ 2 / 100 := by nlinarith [sq_nonneg x]
  have hx6 : x ^ 6 ≤ x ^ 2 / 10000 := by nlinarith [sq_nonneg x, pow_nonneg h0 4]
  nlinarith [sq_nonneg x, pow_nonneg h0 4, pow_nonneg h0 6]

theorem excess_upper (x : ℝ) (h0 : 0 ≤ x) (h1 : x ≤ 1 / 10) :
    Real.cos x + x * Real.sin x - 1 ≤ x ^ 2 / 2 := by
  have hx : |x| ≤ 1 := by rw [abs_of_nonneg h0]; linarith
  have hc := Real.cos_bound hx
  have hs := Real.sin_bound hx
  rw [abs_of_nonneg h0] at hc hs
  have hc' := (abs_le.mp hc).2
  have hs' := (abs_le.mp hs).2
  have hxs : x * Real.sin x ≤ x * (x - x ^ 3 / 6 + x ^ 5 / 100) :=
    mul_le_mul_of_nonneg_left (by linarith) h0
  have hx2 : x ^ 2 ≤ 1 / 100 := by nlinarith
  have hx6 : x ^ 6 ≤ x ^ 4 / 100 := by nlinarith [sq_nonneg x, pow_nonneg h0 4]
  nlinarith [sq_nonneg x, pow_nonneg h0 4, pow_nonneg h0 6]

/-! ## L3: numbers (SI). GM_sun = 1.32712440018e20 m^3/s^2, Mpc = 3.0857e22 m, AU = 149597870700 m,
Mars at 1.523679 AU, bound 1.4e-15 m/s^2 (record: prep_2026/planetary_doors/BOUNDS.md 1.2). The BBN floor on the
constant branch: 8.889e6 per Mpc (alt, the smaller of 8.890e6 / 8.889e6). -/

noncomputable def GM : ℝ := 132712440018 * 10 ^ 9
noncomputable def Mpc : ℝ := 30857 * 10 ^ 18
noncomputable def rMars : ℝ := 1523679 / 10 ^ 6 * 149597870700
noncomputable def muFloor : ℝ := 8889 * 10 ^ 3 / Mpc
noncomputable def boundMars : ℝ := 14 / 10 ^ 16
noncomputable def dgMars (μ : ℝ) : ℝ :=
  GM / rMars ^ 2 * (Real.cos (μ * rMars) + μ * rMars * Real.sin (μ * rMars) - 1)

lemma rMars_pos : 0 < rMars := by unfold rMars; norm_num

lemma dg_ge (μ : ℝ) (h0 : 0 ≤ μ) (h1 : μ * rMars ≤ 1 / 10) : (9 / 20) * GM * μ ^ 2 ≤ dgMars μ := by
  have hl := excess_lower (μ * rMars) (mul_nonneg h0 rMars_pos.le) h1
  have hr := rMars_pos
  have hGM : 0 < GM := by unfold GM; norm_num
  unfold dgMars
  have : (9 / 20) * GM * μ ^ 2 = GM / rMars ^ 2 * ((9 / 20) * (μ * rMars) ^ 2) := by
    field_simp
  rw [this]
  exact mul_le_mul_of_nonneg_left hl (by positivity)

lemma dg_le (μ : ℝ) (h0 : 0 ≤ μ) (h1 : μ * rMars ≤ 1 / 10) : dgMars μ ≤ GM * μ ^ 2 / 2 := by
  have hu := excess_upper (μ * rMars) (mul_nonneg h0 rMars_pos.le) h1
  have hr := rMars_pos
  have hGM : 0 < GM := by unfold GM; norm_num
  unfold dgMars
  have : GM * μ ^ 2 / 2 = GM / rMars ^ 2 * ((μ * rMars) ^ 2 / 2) := by
    field_simp
  rw [this]
  exact mul_le_mul_of_nonneg_left hu (by positivity)

/-- The constant branch is excluded by Mars for every mu_K from the BBN floor up to mu rMars = 1/10
(about 1.35e10 per Mpc; beyond, the oscillating regime is scanned numerically in hck1_grade.py). -/
theorem mars_excludes_constant_branch (μ : ℝ) (hf : muFloor ≤ μ) (h1 : μ * rMars ≤ 1 / 10) :
    boundMars < dgMars μ := by
  have hf0 : 0 ≤ muFloor := by unfold muFloor Mpc; norm_num
  have h0 : 0 ≤ μ := le_trans hf0 hf
  have hge := dg_ge μ h0 h1
  have hsq : muFloor ^ 2 ≤ μ ^ 2 := by nlinarith
  have hGM : 0 < GM := by unfold GM; norm_num
  have hnum : boundMars < (9 / 20) * GM * muFloor ^ 2 := by
    unfold boundMars GM muFloor Mpc; norm_num
  nlinarith

/-- The ceiling side: at mu_K <= 1.41e5 per Mpc Mars passes (delta g < 1.4e-15). -/
theorem mars_passes_below_ceiling (μ : ℝ) (h0 : 0 ≤ μ) (hc : μ ≤ 141 * 10 ^ 3 / Mpc) :
    dgMars μ < boundMars := by
  have hM : 0 < Mpc := by unfold Mpc; norm_num
  have h1 : μ * rMars ≤ 1 / 10 := by
    have : μ * rMars ≤ 141 * 10 ^ 3 / Mpc * rMars := mul_le_mul_of_nonneg_right hc rMars_pos.le
    have h2 : 141 * 10 ^ 3 / Mpc * rMars ≤ 1 / 10 := by unfold Mpc rMars; norm_num
    linarith
  have hle := dg_le μ h0 h1
  have hsq : μ ^ 2 ≤ (141 * 10 ^ 3 / Mpc) ^ 2 := by nlinarith
  have hGM : 0 < GM := by unfold GM; norm_num
  have hnum : GM * (141 * 10 ^ 3 / Mpc) ^ 2 / 2 < boundMars := by
    unfold boundMars GM Mpc; norm_num
  nlinarith

/-! ## L4: D1 / D2 read-off in polynomial form (the equations are sympy's, hck1_derive.out).
D1: the khronon equation on the held configuration is E_chi = 2 i k m_K2 v_z A_h00; the held clock is a solution of
its own equation only if m_K2 v_z = 0 (for k != 0 and a Newtonian amplitude A_h00 != 0). D2: the K(Q) term sources the
h00 equation with m_K2 A_h00, the holder with sigma / 2; the metric is GR iff they cancel, sigma = -2 m_K2 A_h00
(sympy's ratio -2). -/

theorem held_obstruction (k m v A : ℝ) (hk : k ≠ 0) (hA : A ≠ 0) (h : 2 * k * m * v * A = 0) :
    m = 0 ∨ v = 0 := by
  have : m * v = 0 := by
    have h' : (2 * k * A) * (m * v) = 0 := by linarith [h, show 2 * k * m * v * A = (2 * k * A) * (m * v) by ring]
    rcases mul_eq_zero.mp h' with h2 | h2
    · exfalso; have : (2:ℝ) * k * A ≠ 0 := by
        exact mul_ne_zero (mul_ne_zero two_ne_zero hk) hA
      exact this h2
    · exact h2
  exact mul_eq_zero.mp this

theorem holder_cancels (m A σ : ℝ) : m * A + σ / 2 = 0 ↔ σ = -2 * m * A := by
  constructor <;> intro h <;> linarith

end HCK1

#print axioms HCK1.helmholtz_first
#print axioms HCK1.helmholtz_second
#print axioms HCK1.excess_lower
#print axioms HCK1.excess_upper
#print axioms HCK1.dg_ge
#print axioms HCK1.dg_le
#print axioms HCK1.mars_excludes_constant_branch
#print axioms HCK1.mars_passes_below_ceiling
#print axioms HCK1.held_obstruction
#print axioms HCK1.holder_cancels
