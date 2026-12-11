import Mathlib.Analysis.SpecialFunctions.Sqrt
import Mathlib.Analysis.Calculus.Deriv.Pow
import Mathlib.Analysis.Calculus.Deriv.Inv
import Mathlib.Order.Monotone.Basic
import Mathlib.Tactic

/-!
# STV1 — the algebra of a clock-velocity-keyed stiffness

Lane STV1, criteria `FROZEN_CRITERIA.md` section 5 (commit e09eac0d2b). Carl's decision (2026-12-11).
Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.
The cold component is cold dark energy.

* L1 `delta_comoving`, `delta_nonneg`: Delta = -(u.u_m + 1) is 0 for comoving matter (u_m = u, u.u = -1, which
  covers FLRW), and gamma - 1 >= 0 for any relative speed |v| < 1.
* L2 `S_hasDerivAt_zero`, `S_antitone`: S p x = 1/(1 + x^p) has derivative 0 at 0 for p >= 2; S is antitone on
  x >= 0.
* L3 `no_velocity_key`: for ANY S antitone on [0, inf), a site that must be soft (mu0 S <= b) with
  Delta_soft <= Delta_stiff of a site that must be stiff (mu0 S >= a), b < a, admits no mu0 > 0.
* L4 `ratio_floor`, `brief_reading_empty`: S p (r x) r^p >= S p x for r >= 1; hence with r <= 1.78 and p = 2, 3
  no mu0 makes the brief's rows (stiff >= 198 at x, soft <= 1 at r x) hold.
* L5 `clock_coeff_pos`, `f2_formula`-family, `f2_neg`, `f2_pos`, `Sx2_neg`: the clock coefficient mu0^2 S/K > 0;
  for p = 2 the matter-inertia factors S_x = -2x/(1+x^2)^2 < 0 (transverse) and
  f = S_x + 2 x S_xx = 2x(5x^2 - 3)/(1+x^2)^3, negative on (0, 3/4], positive on [1, inf); the derivative
  formulas are proved as HasDerivAt statements, not assumed.
-/

namespace STV1

noncomputable section

/-- The key. -/
def S (p : ℕ) (x : ℝ) : ℝ := 1 / (1 + x ^ p)

/-! ## L1 -/

/-- Minkowski product, signature (-,+,+,+). -/
def mdot (a b : Fin 4 → ℝ) : ℝ := -(a 0 * b 0) + a 1 * b 1 + a 2 * b 2 + a 3 * b 3

/-- Delta_u for clock normal u and matter velocity um. -/
def Delta (u um : Fin 4 → ℝ) : ℝ := -(mdot u um + 1)

theorem delta_comoving (u : Fin 4 → ℝ) (hu : mdot u u = -1) : Delta u u = 0 := by
  unfold Delta; rw [hu]; ring

/-- In the clock's rest frame, u = (1,0,0,0) and um = gamma (1, v), so Delta = gamma - 1. -/
theorem delta_rest_frame (g v1 v2 v3 : ℝ) :
    Delta (![1, 0, 0, 0]) (![g, g * v1, g * v2, g * v3]) = g - 1 := by
  simp [Delta, mdot]; ring

theorem delta_nonneg (v : ℝ) (hv : v ^ 2 < 1) : 0 ≤ 1 / Real.sqrt (1 - v ^ 2) - 1 := by
  have hpos : 0 < Real.sqrt (1 - v ^ 2) := Real.sqrt_pos.mpr (by linarith)
  have hle : Real.sqrt (1 - v ^ 2) ≤ 1 := by
    rw [Real.sqrt_le_one]
    nlinarith [sq_nonneg v]
  have : 1 ≤ 1 / Real.sqrt (1 - v ^ 2) := by
    rw [le_div_iff₀ hpos]; linarith
  linarith

/-! ## L2 -/

theorem S_pos (p : ℕ) (x : ℝ) (hx : 0 ≤ x) : 0 < S p x := by
  unfold S; have := pow_nonneg hx p; positivity

theorem S_hasDerivAt_zero (p : ℕ) (hp : 2 ≤ p) : HasDerivAt (S p) 0 0 := by
  have h1 : HasDerivAt (fun x : ℝ => 1 + x ^ p) ((p : ℝ) * (0 : ℝ) ^ (p - 1)) 0 :=
    (hasDerivAt_pow p (0 : ℝ)).const_add 1
  have hne : (1 + (0 : ℝ) ^ p) ≠ 0 := by
    rw [zero_pow (by omega)]; norm_num
  have h2 := h1.inv hne
  have hz : (0 : ℝ) ^ (p - 1) = 0 := zero_pow (by omega)
  have hS : S p = fun x : ℝ => (1 + x ^ p)⁻¹ := by
    funext x; simp [S]
  rw [hS]
  simp only [hz, mul_zero, neg_zero, zero_div] at h2
  exact h2

theorem S_antitone (p : ℕ) : AntitoneOn (S p) (Set.Ici 0) := by
  intro x hx y hy hxy
  simp only [Set.mem_Ici] at hx hy
  unfold S
  have hp : x ^ p ≤ y ^ p := pow_le_pow_left₀ hx hxy p
  have h0 : 0 < 1 + x ^ p := by have := pow_nonneg hx p; linarith
  exact one_div_le_one_div_of_le h0 (by linarith)

/-! ## L3: no velocity key when a soft site is not faster than a stiff one (any antitone S) -/

theorem no_velocity_key (S : ℝ → ℝ) (hS : AntitoneOn S (Set.Ici 0))
    (mu0 a b dsoft dstiff : ℝ) (hmu : 0 < mu0) (hds : 0 ≤ dsoft) (hle : dsoft ≤ dstiff) (hba : b < a)
    (hsoft : mu0 * S dsoft ≤ b) (hstiff : a ≤ mu0 * S dstiff) : False := by
  have hmono : S dstiff ≤ S dsoft :=
    hS (Set.mem_Ici.mpr hds) (Set.mem_Ici.mpr (le_trans hds hle)) hle
  have := mul_le_mul_of_nonneg_left hmono hmu.le
  linarith

/-- The same, stated as: no mu0 > 0 exists. -/
theorem no_mu0 (S : ℝ → ℝ) (hS : AntitoneOn S (Set.Ici 0))
    (a b dsoft dstiff : ℝ) (hds : 0 ≤ dsoft) (hle : dsoft ≤ dstiff) (hba : b < a) :
    ¬ ∃ mu0 : ℝ, 0 < mu0 ∧ mu0 * S dsoft ≤ b ∧ a ≤ mu0 * S dstiff := by
  rintro ⟨mu0, hmu, h1, h2⟩
  exact no_velocity_key S hS mu0 a b dsoft dstiff hmu hds hle hba h1 h2

/-- Record instances (reading H, both footings): a held well with no bulk flow (Delta = 0) that must be soft
(KiDS hosts <= 1.00, groups <= 1.514) against the forest (>= 17.02 at Delta(80) > 0). -/
theorem kids_vs_forest (S : ℝ → ℝ) (hS : AntitoneOn S (Set.Ici 0)) (d80 : ℝ) (hd : 0 ≤ d80) :
    ¬ ∃ mu0 : ℝ, 0 < mu0 ∧ mu0 * S 0 ≤ 1 ∧ 17.02 ≤ mu0 * S d80 :=
  no_mu0 S hS 17.02 1 0 d80 le_rfl hd (by norm_num)

theorem groups_vs_forest (S : ℝ → ℝ) (hS : AntitoneOn S (Set.Ici 0)) (d80 : ℝ) (hd : 0 ≤ d80) :
    ¬ ∃ mu0 : ℝ, 0 < mu0 ∧ mu0 * S 0 ≤ 1.514 ∧ 17.02 ≤ mu0 * S d80 :=
  no_mu0 S hS 17.02 1.514 0 d80 le_rfl hd (by norm_num)

/-- SPARC's slowest graded disc (v_c(1e9) < 80 km/s, so Delta_soft <= Delta(80)) that must be soft
(<= 7.08 canonical, <= 5.62 alt) against the forest. -/
theorem sparc_vs_forest (S : ℝ → ℝ) (hS : AntitoneOn S (Set.Ici 0)) (d59 d80 : ℝ) (h0 : 0 ≤ d59)
    (hle : d59 ≤ d80) : ¬ ∃ mu0 : ℝ, 0 < mu0 ∧ mu0 * S d59 ≤ 7.08 ∧ 17.02 ≤ mu0 * S d80 :=
  no_mu0 S hS 17.02 7.08 d59 d80 h0 hle (by norm_num)

/-! ## L4: the brief's reading B at p = 2, 3 -/

theorem ratio_floor (p : ℕ) (r x : ℝ) (hr : 1 ≤ r) (hx : 0 ≤ x) : S p x ≤ S p (r * x) * r ^ p := by
  unfold S
  have hxp : 0 ≤ x ^ p := pow_nonneg hx p
  have hrp : 1 ≤ r ^ p := one_le_pow₀ hr
  have h1 : 0 < 1 + x ^ p := by linarith
  have h2 : 0 < 1 + r ^ p * x ^ p := by have := mul_nonneg (by linarith : (0:ℝ) ≤ r ^ p) hxp; linarith
  rw [mul_pow, div_mul_eq_mul_div, one_mul, div_le_div_iff₀ h1 h2]
  nlinarith

theorem brief_reading_empty (p : ℕ) (hp : p = 2 ∨ p = 3) (r x mu0 : ℝ) (hr1 : 1 ≤ r) (hr : r ≤ 1.78)
    (hx : 0 ≤ x) (hmu : 0 < mu0) (hstiff : 198 ≤ mu0 * S p x) (hsoft : mu0 * S p (r * x) ≤ 1) : False := by
  have hfl := ratio_floor p r x hr1 hx
  have hrp : r ^ p ≤ 6 := by
    rcases hp with rfl | rfl
    · nlinarith
    · nlinarith [mul_le_mul hr hr (by linarith) (by norm_num : (0:ℝ) ≤ 1.78)]
  have hSpos : 0 < S p (r * x) := S_pos p (r * x) (mul_nonneg (by linarith) hx)
  have hrp0 : 0 ≤ r ^ p := pow_nonneg (by linarith) p
  have h1 : mu0 * S p x ≤ mu0 * (S p (r * x) * r ^ p) := mul_le_mul_of_nonneg_left hfl hmu.le
  have h2 : mu0 * (S p (r * x) * r ^ p) ≤ 1 * r ^ p := by
    rw [← mul_assoc]; exact mul_le_mul_of_nonneg_right hsoft hrp0
  linarith

/-! ## L5: health signs -/

theorem clock_coeff_pos (p : ℕ) (x mu0 K : ℝ) (hx : 0 ≤ x) (hmu : mu0 ≠ 0) (hK : 0 < K) :
    0 < mu0 ^ 2 * S p x / K := by
  have := S_pos p x hx
  have : 0 < mu0 ^ 2 := by positivity
  positivity

/-- First derivative of S 2, proved. -/
theorem S2_deriv (x : ℝ) : HasDerivAt (S 2) (-2 * x / (1 + x ^ 2) ^ 2) x := by
  have h0 : HasDerivAt (fun x : ℝ => 1 + x ^ 2) (((2 : ℕ) : ℝ) * x ^ (2 - 1)) x :=
    (hasDerivAt_pow 2 x).const_add 1
  have h1 : HasDerivAt (fun x : ℝ => 1 + x ^ 2) (2 * x) x := h0.congr_deriv (by norm_num)
  have hne : (1 + x ^ 2) ≠ 0 := by positivity
  have h2 : HasDerivAt (fun y : ℝ => (1 + y ^ 2)⁻¹) (-(2 * x) / (1 + x ^ 2) ^ 2) x := h1.inv hne
  have hS : S 2 = fun x : ℝ => (1 + x ^ 2)⁻¹ := by funext y; simp [S]
  rw [hS]; exact h2.congr_deriv (by ring)

/-- Second derivative of S 2, proved. -/
theorem S2_deriv2 (x : ℝ) :
    HasDerivAt (fun y : ℝ => -2 * y / (1 + y ^ 2) ^ 2) ((6 * x ^ 2 - 2) / (1 + x ^ 2) ^ 3) x := by
  have hn0 : HasDerivAt (fun y : ℝ => -2 * y) (-2 * 1) x := (hasDerivAt_id' x).const_mul (-2)
  have hn : HasDerivAt (fun y : ℝ => -2 * y) (-2) x := hn0.congr_deriv (by norm_num)
  have h0 : HasDerivAt (fun x : ℝ => 1 + x ^ 2) (((2 : ℕ) : ℝ) * x ^ (2 - 1)) x :=
    (hasDerivAt_pow 2 x).const_add 1
  have hd0 : HasDerivAt (fun y : ℝ => 1 + y ^ 2) (2 * x) x := h0.congr_deriv (by norm_num)
  have hd1 : HasDerivAt (fun y : ℝ => (1 + y ^ 2) ^ 2) (((2 : ℕ) : ℝ) * (1 + x ^ 2) ^ (2 - 1) * (2 * x)) x :=
    hd0.pow 2
  have hd : HasDerivAt (fun y : ℝ => (1 + y ^ 2) ^ 2) (2 * (1 + x ^ 2) * (2 * x)) x :=
    hd1.congr_deriv (by norm_num)
  have hne : (1 + x ^ 2) ^ 2 ≠ 0 := by positivity
  have h := hn.div hd hne
  apply h.congr_deriv
  have h1 : (1 + x ^ 2) ≠ 0 := by positivity
  rw [div_eq_div_iff (by positivity) (by positivity)]
  ring

/-- The matter-inertia factors for p = 2 (from S2_deriv, S2_deriv2): S_x and f = S_x + 2 x S_xx. -/
def Sx2 (x : ℝ) : ℝ := -2 * x / (1 + x ^ 2) ^ 2
def f2 (x : ℝ) : ℝ := Sx2 x + 2 * x * ((6 * x ^ 2 - 2) / (1 + x ^ 2) ^ 3)

theorem f2_formula (x : ℝ) : f2 x = 2 * x * (5 * x ^ 2 - 3) / (1 + x ^ 2) ^ 3 := by
  unfold f2 Sx2
  have h1 : (1 + x ^ 2) ≠ 0 := by positivity
  field_simp
  ring

theorem Sx2_neg (x : ℝ) (hx : 0 < x) : Sx2 x < 0 := by
  unfold Sx2
  have : 0 < (1 + x ^ 2) ^ 2 := by positivity
  apply div_neg_of_neg_of_pos _ this; linarith

theorem f2_neg (x : ℝ) (hx : 0 < x) (hx1 : x ≤ 3 / 4) : f2 x < 0 := by
  rw [f2_formula]
  have hden : 0 < (1 + x ^ 2) ^ 3 := by positivity
  apply div_neg_of_neg_of_pos _ hden
  have : 5 * x ^ 2 - 3 < 0 := by nlinarith
  nlinarith

theorem f2_pos (x : ℝ) (hx : 1 ≤ x) : 0 < f2 x := by
  rw [f2_formula]
  have hden : 0 < (1 + x ^ 2) ^ 3 := by positivity
  apply div_pos _ hden
  have : 0 < 5 * x ^ 2 - 3 := by nlinarith
  nlinarith

/-- The decoupling-limit transverse matter coefficient rho + (mu0^2 q^2/2K) S'(Delta) is negative whenever
rho < (mu0^2 q^2/2K) |S'|: a ghost. -/
theorem transverse_ghost (rho c Sp : ℝ) (_hc : 0 < c) (_hSp : Sp < 0) (hrho : rho < c * (-Sp)) :
    rho + c * Sp < 0 := by nlinarith

end

end STV1
