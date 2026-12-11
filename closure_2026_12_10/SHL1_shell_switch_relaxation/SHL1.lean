import Mathlib.Analysis.Calculus.Deriv.Inv
import Mathlib.Analysis.Calculus.Deriv.Pow
import Mathlib.Analysis.Calculus.Deriv.Add
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.LinearCombination

/-!
# SHL1 — shell algebra of the held zone and the stiff limit

Lane SHL1, criteria `FROZEN_CRITERIA.md` section 2 (T1-T4). Carl's decision (2026-12-10).
Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.
The cold component is cold dark energy.

Real algebra and one-variable calculus only. Notation: a0 > 0, G > 0, r > 0, q the enclosed charge, M_c the cold
mass inside r, M_b the baryon mass inside r, u = G (q - M_c) / (a0 r^2) with 0 <= u < 1. The held field is
a0 u / (1 - u) (phantom field of the held zone); the Gauss field felt by baryons and light is G (M_b + q) / r^2.
Nothing is defined as its target: `acc` is the frozen stiff-limit acceleration formula written out, and
`stiff_link` proves it equals the T2 right-hand side at M_c = 0.

* T1 `law_of_held`, T2 `shell_accel`, T3 `rest_iff_law`, link `stiff_link`,
* T4 `stiff_rest_radius`, `stiff_restoring`, `stiff_frequency`.
-/

namespace SHL1

/-- T1: on the held branch g = a0 u / (1 - u) the law g_N = g^2 / (a0 + g) holds with g_N = g - a0 u, and
the phantom part is a0 u = a0 g / (a0 + g). -/
theorem law_of_held {a0 u g : ℝ} (ha : 0 < a0) (_hu0 : 0 ≤ u) (hu1 : u < 1) (hg : g = a0 * u / (1 - u)) :
    g - a0 * u = g ^ 2 / (a0 + g) ∧ a0 * u = a0 * g / (a0 + g) := by
  have h1 : (1 - u) ≠ 0 := by linarith
  have hag : a0 + g = a0 / (1 - u) := by rw [hg]; field_simp; ring
  have hag0 : a0 + g ≠ 0 := by rw [hag]; exact (div_pos ha (by linarith)).ne'
  constructor
  · rw [eq_div_iff hag0, hag, hg]; field_simp; ring
  · rw [eq_div_iff hag0, hag, hg]; field_simp

/-- T2: the shell acceleration (held field minus Gauss field) equals a0 u^2 / (1 - u) - G (M_b + M_c) / r^2. -/
theorem shell_accel {a0 G r q Mc Mb u : ℝ} (ha : 0 < a0) (hG : 0 < G) (hr : 0 < r)
    (hu : u = G * (q - Mc) / (a0 * r ^ 2)) (_hu0 : 0 ≤ u) (hu1 : u < 1) :
    a0 * u / (1 - u) - G * (Mb + q) / r ^ 2 = a0 * u ^ 2 / (1 - u) - G * (Mb + Mc) / r ^ 2 := by
  have h1 : (1 - u) ≠ 0 := by linarith
  have hr2 : r ^ 2 ≠ 0 := by positivity
  have hau : a0 * u = G * (q - Mc) / r ^ 2 := by rw [hu]; field_simp
  have e : a0 * u / (1 - u) - a0 * u ^ 2 / (1 - u) = a0 * u := by
    rw [div_sub_div_same, div_eq_iff h1]; ring
  have e2 : G * (Mb + q) / r ^ 2 - G * (Mb + Mc) / r ^ 2 = G * (q - Mc) / r ^ 2 := by field_simp; ring
  linarith

/-- T3: a shell is at rest (T2's acceleration vanishes) exactly where the law holds on baryons plus the cold mass
inside: g^2 / (a0 + g) = G (M_b + M_c) / r^2 with g = G (M_b + q) / r^2. -/
theorem rest_iff_law {a0 G r q Mc Mb u g : ℝ} (ha : 0 < a0) (hG : 0 < G) (hr : 0 < r)
    (hu : u = G * (q - Mc) / (a0 * r ^ 2)) (hu0 : 0 ≤ u) (hu1 : u < 1) (hbq : 0 ≤ Mb + q)
    (hgdef : g = G * (Mb + q) / r ^ 2) :
    a0 * u / (1 - u) - G * (Mb + q) / r ^ 2 = 0 ↔ g ^ 2 / (a0 + g) = G * (Mb + Mc) / r ^ 2 := by
  have h1 : (1 - u) ≠ 0 := by linarith
  have hr2 : r ^ 2 ≠ 0 := by positivity
  have hg0 : 0 ≤ g := by rw [hgdef]; positivity
  have hag0 : a0 + g ≠ 0 := by linarith
  have hau : a0 * u = G * (q - Mc) / r ^ 2 := by rw [hu]; field_simp
  have hgm : g - a0 * u = G * (Mb + Mc) / r ^ 2 := by rw [hgdef, hau]; field_simp; ring
  rw [← hgdef, ← hgm]
  constructor
  · intro h
    have hg : g = a0 * u / (1 - u) := by linarith
    exact (law_of_held ha hu0 hu1 hg).1.symm
  · intro h
    have k : a0 * u * (a0 + g) = a0 * g := by
      have : g - a0 * u = g ^ 2 / (a0 + g) := h.symm
      rw [eq_div_iff hag0] at this
      linear_combination -this
    have k2 : g * (1 - u) = a0 * u := by
      have : a0 * (g * (1 - u) - a0 * u) = 0 := by linear_combination -k
      have := (mul_eq_zero.mp this).resolve_left ha.ne'
      linarith
    have : a0 * u / (1 - u) = g := by rw [div_eq_iff h1]; linarith
    linarith

/-- The stiff-limit constant c = G q / a0. -/
noncomputable def cst (a0 G q : ℝ) : ℝ := G * q / a0

/-- T4's acceleration in the stiff limit (M_c = 0, constant M_b and q), written out as frozen:
acc(r) = a0 c^2 / (r^2 (r^2 - c)) - G M_b / r^2 with c = G q / a0. -/
noncomputable def acc (a0 G Mb q : ℝ) (r : ℝ) : ℝ :=
  a0 * cst a0 G q ^ 2 / (r ^ 2 * (r ^ 2 - cst a0 G q)) - G * Mb / r ^ 2

/-- Link T2 -> T4: with M_c = 0 and u = G q / (a0 r^2) (so r^2 > c), the T2 right-hand side
a0 u^2 / (1 - u) - G (M_b + 0) / r^2 is `acc`; hence `acc` is T2's shell acceleration at M_c = 0. -/
theorem stiff_link {a0 G r q Mb u : ℝ} (ha : 0 < a0) (hG : 0 < G) (hr : 0 < r)
    (hu : u = G * (q - 0) / (a0 * r ^ 2)) (hc : cst a0 G q < r ^ 2) :
    a0 * u ^ 2 / (1 - u) - G * (Mb + 0) / r ^ 2 = acc a0 G Mb q r := by
  unfold acc
  unfold cst at *
  have hr2 : r ^ 2 ≠ 0 := by positivity
  have hd : r ^ 2 - G * q / a0 ≠ 0 := by linarith
  have h1 : 1 - u ≠ 0 := by
    rw [hu]; intro h
    apply hd
    have : G * (q - 0) / (a0 * r ^ 2) = 1 := by linarith
    rw [div_eq_one_iff_eq (by positivity)] at this
    field_simp; linarith
  have hd' : r ^ 2 * a0 - G * q ≠ 0 := by
    intro h; apply hd; field_simp; linarith
  rw [hu]
  field_simp
  ring

/-- The numerator form: acc(r) = G M_b (c (1 + q / M_b) - r^2) / (r^2 (r^2 - c)), r > 0, r^2 > c. -/
theorem acc_eq {a0 G Mb q r : ℝ} (ha : 0 < a0) (hG : 0 < G) (hMb : 0 < Mb) (hr : 0 < r)
    (hc : cst a0 G q < r ^ 2) :
    acc a0 G Mb q r = G * Mb * (cst a0 G q * (1 + q / Mb) - r ^ 2) / (r ^ 2 * (r ^ 2 - cst a0 G q)) := by
  unfold acc
  have hr2 : r ^ 2 ≠ 0 := by positivity
  have hd : r ^ 2 - cst a0 G q ≠ 0 := by linarith
  have hca : a0 * cst a0 G q = G * q := by unfold cst; field_simp
  have hden : r ^ 2 * (r ^ 2 - cst a0 G q) ≠ 0 := mul_ne_zero hr2 hd
  rw [eq_div_iff hden, sub_mul, div_mul_cancel₀ _ hden]
  have e : G * Mb / r ^ 2 * (r ^ 2 * (r ^ 2 - cst a0 G q)) = G * Mb * (r ^ 2 - cst a0 G q) := by
    field_simp
  rw [e]
  field_simp
  linear_combination cst a0 G q * hca

/-- T4(a): in the stiff limit (M_c = 0, M_b > 0, q > 0) on r > 0, r^2 > c, acc(r) = 0 iff r^2 = c (1 + q / M_b). -/
theorem stiff_rest_radius {a0 G Mb q r : ℝ} (ha : 0 < a0) (hG : 0 < G) (hMb : 0 < Mb) (_hq : 0 < q)
    (hr : 0 < r) (hc : cst a0 G q < r ^ 2) :
    acc a0 G Mb q r = 0 ↔ r ^ 2 = cst a0 G q * (1 + q / Mb) := by
  rw [acc_eq ha hG hMb hr hc]
  have hr2 : r ^ 2 ≠ 0 := by positivity
  have hd : r ^ 2 - cst a0 G q ≠ 0 := by linarith
  rw [div_eq_zero_iff, or_iff_left (mul_ne_zero hr2 hd), mul_eq_zero,
    or_iff_right (mul_ne_zero hG.ne' hMb.ne')]
  constructor <;> intro h <;> linarith

/-- T4(b): the force is restoring: acc > 0 below the rest radius and acc < 0 above it, on r > 0, r^2 > c. -/
theorem stiff_restoring {a0 G Mb q r : ℝ} (ha : 0 < a0) (hG : 0 < G) (hMb : 0 < Mb) (_hq : 0 < q)
    (hr : 0 < r) (hc : cst a0 G q < r ^ 2) :
    (r ^ 2 < cst a0 G q * (1 + q / Mb) → 0 < acc a0 G Mb q r) ∧
    (cst a0 G q * (1 + q / Mb) < r ^ 2 → acc a0 G Mb q r < 0) := by
  rw [acc_eq ha hG hMb hr hc]
  have hden : 0 < r ^ 2 * (r ^ 2 - cst a0 G q) := mul_pos (by positivity) (by linarith)
  have hGM : 0 < G * Mb := mul_pos hG hMb
  constructor
  · intro h
    exact div_pos (mul_pos hGM (by linarith)) hden
  · intro h
    exact div_neg_of_neg_of_pos (mul_neg_of_pos_of_neg hGM (by linarith)) hden

/-- T4(c): at a rest radius r_e (r_e > 0, r_e^2 = c (1 + q / M_b)) acc has derivative
-(2 g_N / r_e) (1 + g / a0), g_N = G M_b / r_e^2, g = G (M_b + q) / r_e^2, and that number is negative. -/
theorem stiff_frequency {a0 G Mb q re gN g : ℝ} (ha : 0 < a0) (hG : 0 < G) (hMb : 0 < Mb) (hq : 0 < q)
    (hre : 0 < re) (hrest : re ^ 2 = cst a0 G q * (1 + q / Mb))
    (hgN : gN = G * Mb / re ^ 2) (hg : g = G * (Mb + q) / re ^ 2) :
    HasDerivAt (acc a0 G Mb q) (-(2 * gN / re) * (1 + g / a0)) re ∧
      -(2 * gN / re) * (1 + g / a0) < 0 := by
  set c := cst a0 G q with hcdef
  have hc0 : 0 < c := by rw [hcdef]; unfold cst; positivity
  have hca : a0 * c = G * q := by rw [hcdef]; unfold cst; field_simp
  have hre2 : re ^ 2 ≠ 0 := by positivity
  have hdd : re ^ 2 - c = c * q / Mb := by rw [hrest]; field_simp; ring
  have hdpos : 0 < re ^ 2 - c := by rw [hdd]; positivity
  have hd : re ^ 2 - c ≠ 0 := hdpos.ne'
  have hden : re ^ 2 * (re ^ 2 - c) ≠ 0 := mul_ne_zero hre2 hd
  -- derivative of the denominator r^2 (r^2 - c)
  have hp : HasDerivAt (fun r : ℝ => r ^ 2) (2 * re) re := by
    simpa using hasDerivAt_pow 2 re
  have hD : HasDerivAt (fun r : ℝ => r ^ 2 * (r ^ 2 - c)) (2 * re * (re ^ 2 - c) + re ^ 2 * (2 * re)) re :=
    hp.mul (hp.sub_const c)
  have h1 := (hasDerivAt_const re (a0 * c ^ 2)).div hD hden
  have h2 := (hasDerivAt_const re (G * Mb)).div hp hre2
  have hfun : acc a0 G Mb q = ((fun _ => a0 * c ^ 2) / fun r : ℝ => r ^ 2 * (r ^ 2 - c))
      - ((fun _ => G * Mb) / fun r : ℝ => r ^ 2) := by
    funext r; simp [acc, hcdef]
  have hfin : HasDerivAt (acc a0 G Mb q)
      ((0 * (re ^ 2 * (re ^ 2 - c)) - a0 * c ^ 2 * (2 * re * (re ^ 2 - c) + re ^ 2 * (2 * re))) /
          (re ^ 2 * (re ^ 2 - c)) ^ 2 - (0 * re ^ 2 - G * Mb * (2 * re)) / (re ^ 2) ^ 2) re := by
    rw [hfun]; exact HasDerivAt.sub h1 h2
  have hA : a0 * c ^ 2 = G * Mb * (re ^ 2 - c) := by
    rw [hdd, mul_div_assoc', eq_div_iff hMb.ne']; linear_combination (c * Mb) * hca
  have hMd : Mb * (re ^ 2 - c) = c * q := by rw [hdd]; field_simp
  have hkey : (re ^ 2 - c) * (a0 * re ^ 2 + G * (Mb + q)) = a0 * re ^ 2 * re ^ 2 := by
    linear_combination G * hMd - re ^ 2 * hca
  have h1g : 1 + G * (Mb + q) / re ^ 2 / a0 = re ^ 2 / (re ^ 2 - c) := by
    rw [eq_div_iff hd]
    field_simp
    linear_combination hkey
  constructor
  · convert hfin using 1
    rw [hgN, hg, h1g, hA]
    field_simp
    ring
  · rw [hgN, hg]
    have : 0 < 2 * (G * Mb / re ^ 2) / re * (1 + G * (Mb + q) / re ^ 2 / a0) := by positivity
    linarith

end SHL1

#print axioms SHL1.law_of_held
#print axioms SHL1.shell_accel
#print axioms SHL1.rest_iff_law
#print axioms SHL1.stiff_link
#print axioms SHL1.acc_eq
#print axioms SHL1.stiff_rest_radius
#print axioms SHL1.stiff_restoring
#print axioms SHL1.stiff_frequency
