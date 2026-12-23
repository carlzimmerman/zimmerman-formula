import HEQ4
/-! Altered statements of HEQ4: all four must be refused. -/
namespace HEQ4
open Set
-- 1. at the limit the pull obeys the law too
example {D0 x D : ℝ} (hx : 0 ≤ x) (h : Rest D0 x D) (ov : D0 ≤ D) (pos : 0 ≤ D) : (x + D) ^ 2 = x * (1 + (x + D)) := rest_is_law hx h ov pos
-- 2. the charge that rests inside r falls with r
example {D0 m1 m2 r1 r2 D1 D2 : ℝ} (h0 : 0 < D0) (hm : 0 < m1) (mm : m1 ≤ m2) (hr : 0 < r1) (rr : r1 < r2)
    (h1 : Rest D0 (m1 / r1 ^ 2) D1) (h2 : Rest D0 (m2 / r2 ^ 2) D2) : D2 * r2 ^ 2 < D1 * r1 ^ 2 := cap_rises h0 hm mm hr rr h1 h2
-- 3. further in, a shell is pulled in
example {D0 q m : ℝ} (h0 : 0 < D0) (hq : 0 < q) (hm : 0 < m) :
    ∃ s0, 0 < s0 ∧ (∀ s, s0 < s → s * q < 1 → net D0 q m s < 0) ∧ (∀ s, 0 < s → s < s0 → s * q < 1 → 0 < net D0 q m s) := one_place h0 hq hm
-- 4. sticking keeps the energy
example {m1 m2 v1 v2 V : ℝ} (h1 : 0 < m1) (h2 : 0 < m2) (mom : (m1 + m2) * V = m1 * v1 + m2 * v2) :
    (m1 + m2) * V ^ 2 / 2 = m1 * v1 ^ 2 / 2 + m2 * v2 ^ 2 / 2 := sticking_loses h1 h2 mom
end HEQ4
