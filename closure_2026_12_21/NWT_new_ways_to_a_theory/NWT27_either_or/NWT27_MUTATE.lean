/-
NWT27 TWIN, must fail (four altered statements): the law below one law speed, Newton plus the cold share above it (CANDIDATES.md). What is exact.
law M k = M/2 + sqrt(M^2/4 + M k), k = a0 r^2 / G > 0: the mass the law shows for the baryons M it reads.
Lean certifies that conclusions follow from these definitions, nothing about nature.  Build: ./compile.sh
-/
import Mathlib

namespace NWT27M

noncomputable def law (M k : ℝ) : ℝ := M / 2 + Real.sqrt (M ^ 2 / 4 + M * k)
/-- total mass shown at one radius: `b` baryons, `c` cold below the switch, `C` cold above it, `v` the law speed -/
noncomputable def total (vc v b c C k : ℝ) : ℝ := if v < vc then law b k + c else b + C

/-- below v_c with no cold the pull is the law's -/
theorem below {vc v b C k : ℝ} (h : vc ≤ v) : total vc v b 0 C k = law b k := by simp [total, h]

/-- above v_c it is Newton's with the share -/
theorem above {vc v b c X k : ℝ} (h : vc ≤ v) : total vc v b c (X * b) k = (2 + X) * b := by
  simp only [total, not_lt.mpr h, if_false]; ring

/-- above v_c neither a0 nor v_c enters: a pass there says nothing about the law -/
theorem above_blind {vc vc' v b c C k k' : ℝ} (h : vc ≤ v) (h' : vc' ≤ v) : total vc v b c C k = total vc' v b c C k' := by
  simp [total, not_lt.mpr h, not_lt.mpr h']

/-- the step does not tear a system exactly where the share equals the law's own excess, X (X + 1) b = k: one radius only, for each mass -/
theorem no_jump_iff {b X k : ℝ} (hb : 0 < b) (hX : 0 ≤ X) : law b k = (1 + X) * b ↔ k = X * (X + 2) * b := by
  unfold law
  have hp : 0 ≤ (1 / 2 + X) * b := by positivity
  constructor
  · intro h
    have h1 : Real.sqrt (b ^ 2 / 4 + b * k) = (1 / 2 + X) * b := by linarith
    have hnn : 0 ≤ b ^ 2 / 4 + b * k := by
      by_contra hn
      have h0 : Real.sqrt (b ^ 2 / 4 + b * k) = 0 := Real.sqrt_eq_zero_of_nonpos (not_le.mp hn).le
      have : 0 < (1 / 2 + X) * b := by positivity
      linarith
    have h2 : b ^ 2 / 4 + b * k = ((1 / 2 + X) * b) ^ 2 := by rw [← h1, Real.sq_sqrt hnn]
    have h3 : b * k = b * (X * (X + 1) * b) := by nlinarith
    exact mul_left_cancel₀ hb.ne' h3
  · intro h
    have : b ^ 2 / 4 + b * k = ((1 / 2 + X) * b) ^ 2 := by rw [h]; ring
    rw [this, Real.sqrt_sq hp]; ring

/-- step 2a: a potential V of the extra potential alone drops out of the second difference in K, so the kinetic form is the old one -/
theorem V_no_kinetic (lam xi : ℝ) (V : ℝ → ℝ) (K d e : ℝ) :
    let Lg := fun K e => -lam * K ^ 2 - xi * K ^ 2 * e ^ 2 - V e
    Lg (K + d) e + Lg (K - d) e - 2 * Lg K e = -2 * (lam + xi * e ^ 2 + V e) * d ^ 2 := by
  intro Lg; simp only [Lg]; ring

end NWT27M
