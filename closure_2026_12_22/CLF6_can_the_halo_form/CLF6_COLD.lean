import Mathlib

/-!
# CLF6 addendum A2: the cold rule

`a` is a0, `b` the pull of ordinary matter, `X = G q / (r^2 a0)` the charge's own pull over a0, `k` the pull that the streams' own motion needs.
The clock pushes with `a X / (1 - X)`. A settled halo has `b - a X^2/(1 - X) = k`. The total pull is `g = b + a X`. The law: `L ≥ 0` and `L^2 = y (a + L)`.
Lean certifies that the conclusions follow from the premises, not that nature uses form B.

1. `pushes_apart`: push less own gravity is `a X^2/(1-X)`, never inward. 2. `held_by_matter`: so `k ≤ b`. 3. `cold_rule`: `g - k` is the law's pull on `b - k`.
4. `at_rest`: streams at rest give the law. 5. `below_law`: any `k > 0` puts the pull below the law. 6. `far_bound`: a pull at least the share `c` of the law's needs `k ≤ (1 - c^2)(b + ...)`, stated without division. 7. `thirty_seven`: 0.1 dex is `1 - 10^(-0.2) < 0.37`, stated as `0.63^5 < 1/10`.
8. `cold_rule_general`: when the stiffness adds a flux `e` (so `u/(1+u) = X + e`), `g - k` is the law's pull on `b - k - a e`. 9. `below_law_general`: motion or added flux, either puts the pull below the law's on `b`.
-/

namespace CLF6Cold

/-- the law: pull `L` on ordinary pull `y` -/
def Law (a y L : ℝ) : Prop := 0 ≤ L ∧ L ^ 2 = y * (a + L)

theorem pushes_apart {a X : ℝ} (ha : 0 < a) (h1 : X < 1) :
    a * X / (1 - X) - a * X = a * X ^ 2 / (1 - X) ∧ 0 ≤ a * X ^ 2 / (1 - X) := by
  have h : 0 < 1 - X := by linarith
  constructor
  · field_simp
    ring
  · positivity

theorem held_by_matter {a b X k : ℝ} (ha : 0 < a) (h1 : X < 1) (hk : b - a * X ^ 2 / (1 - X) = k) :
    k ≤ b := by
  have := (pushes_apart ha h1).2
  linarith

theorem cold_rule {a b X k : ℝ} (ha : 0 < a) (h0 : 0 ≤ X) (h1 : X < 1)
    (hk : b - a * X ^ 2 / (1 - X) = k) : Law a (b - k) (b + a * X - k) := by
  have h : 0 < 1 - X := by linarith
  have e : b + a * X - k = a * X / (1 - X) := by
    have := (pushes_apart ha h1).1
    linarith
  have f : b - k = a * X ^ 2 / (1 - X) := by linarith
  rw [e, f]
  refine ⟨by positivity, ?_⟩
  field_simp
  ring

theorem at_rest {a b X : ℝ} (ha : 0 < a) (h0 : 0 ≤ X) (h1 : X < 1)
    (hk : b - a * X ^ 2 / (1 - X) = 0) : Law a b (b + a * X) := by
  have := cold_rule ha h0 h1 hk
  simpa using this

theorem below_law {a b k g L : ℝ} (ha : 0 < a) (hk : 0 < k) (hkb : k ≤ b)
    (hg : Law a (b - k) (g - k)) (hL : Law a b L) : g < L := by
  obtain ⟨g0, g1⟩ := hg
  obtain ⟨l0, l1⟩ := hL
  by_contra hn
  push_neg at hn
  -- with h = g - k: h^2 = (b-k)(a+h), and L ≤ h + k
  have hb : 0 < b := lt_of_lt_of_le hk hkb
  have s : (g - k + k) ^ 2 - b * (a + (g - k + k)) = -(k * (a + (b - k))) + k * (g - k) := by
    nlinarith [g1]
  have t : 0 ≤ (g - k + k) ^ 2 - b * (a + (g - k + k)) := by
    have hge : L ≤ g - k + k := by linarith
    have hLb : b < L := by
      by_contra hc
      push_neg at hc
      nlinarith [mul_pos hb ha, mul_nonneg l0 (sub_nonneg.mpr hc)]
    nlinarith [mul_nonneg (sub_nonneg.mpr hge) (by linarith : (0 : ℝ) ≤ (g - k + k) + L - b)]
  have u : a + (b - k) ≤ g - k := by
    have : 0 ≤ k * ((g - k) - (a + (b - k))) := by nlinarith [s, t]
    by_contra hc
    push_neg at hc
    nlinarith [mul_pos hk (sub_pos.mpr hc)]
  -- but h < a + (b - k), because h^2 = (b-k)(a+h)
  nlinarith [mul_nonneg (sub_nonneg.mpr hkb) ha.le, mul_nonneg g0 (sub_nonneg.mpr u), mul_pos ha ha]

theorem far_bound {b k c g2 L2 a : ℝ} (ha : 0 < a) (hg : g2 = a * (b - k)) (hL : L2 = a * b)
    (hc : c ^ 2 * L2 ≤ g2) : k ≤ (1 - c ^ 2) * b := by
  subst hg hL
  have : a * (c ^ 2 * b) ≤ a * (b - k) := by nlinarith
  have := le_of_mul_le_mul_left this ha
  linarith

theorem thirty_seven : (1 - 0.37 : ℝ) ^ 5 < 1 / 10 := by norm_num

theorem cold_rule_general {a b X e u k : ℝ} (ha : 0 < a) (hu : 0 ≤ u) (hf : u / (1 + u) = X + e)
    (hk : b + a * X - a * u = k) : Law a (b - k - a * e) (b + a * X - k) := by
  have h : (1 + u) ≠ 0 := by linarith
  have e1 : b + a * X - k = a * u := by linarith
  have e2 : b - k - a * e = a * u - a * (u / (1 + u)) := by rw [hf]; linarith
  rw [e1, e2]
  refine ⟨by positivity, ?_⟩
  field_simp
  ring

theorem below_law_general {a b k e g L : ℝ} (ha : 0 < a) (hk : 0 ≤ k) (he : 0 ≤ e)
    (hp : 0 < k + e) (hb : k + a * e ≤ b) (hg : Law a (b - k - a * e) (g - k)) (hL : Law a b L) :
    g < L := by
  obtain ⟨g0, g1⟩ := hg
  obtain ⟨l0, l1⟩ := hL
  have ae : 0 ≤ a * e := mul_nonneg ha.le he
  have hb0 : 0 ≤ b := by linarith
  by_contra hn
  have hc : L ≤ g - k + k := by linarith [not_lt.mp hn]
  have hLb : b ≤ L := by
    by_contra q
    have q' := not_le.mp q
    nlinarith [mul_nonneg l0 (sub_nonneg.mpr q'.le), mul_nonneg hb0 ha.le, mul_pos (lt_of_le_of_lt l0 q') ha]
  have t : 0 ≤ (g - k + k) ^ 2 - b * (a + (g - k + k)) := by
    nlinarith [mul_nonneg (sub_nonneg.mpr hc) (by linarith : (0 : ℝ) ≤ (g - k + k) + L - b)]
  have v : g - k ≤ a + (b - k - a * e) := by
    by_contra q
    have q' := not_le.mp q
    nlinarith [mul_nonneg g0 (sub_nonneg.mpr q'.le), mul_pos ha ha, mul_nonneg (sub_nonneg.mpr hb) ha.le]
  have s : (g - k + k) ^ 2 - b * (a + (g - k + k))
      = -(k * (a + (b - k - a * e) - (g - k))) - a * e * (a + (g - k)) - k * (a * e) := by
    nlinarith [g1]
  have p1 : 0 ≤ k * (a + (b - k - a * e) - (g - k)) := mul_nonneg hk (by linarith)
  have p2 : 0 ≤ a * e * (a + (g - k)) := mul_nonneg ae (by linarith)
  have p3 : 0 ≤ k * (a * e) := mul_nonneg hk ae
  have z2 : a * e * (a + (g - k)) = 0 := by linarith
  have z1 : k * (a + (b - k - a * e) - (g - k)) = 0 := by linarith
  have e0 : e = 0 := by
    rcases mul_eq_zero.mp z2 with q | q
    · rcases mul_eq_zero.mp q with q | q
      · linarith
      · exact q
    · linarith
  have k0 : 0 < k := by linarith
  have w : g - k = a + (b - k - a * e) := by
    rcases mul_eq_zero.mp z1 with q | q
    · linarith
    · linarith
  rw [e0] at w g1
  rw [w] at g1
  nlinarith [mul_pos ha ha, mul_nonneg (by nlinarith [e0] : (0 : ℝ) ≤ b - k) ha.le]

end CLF6Cold

#print axioms CLF6Cold.pushes_apart
#print axioms CLF6Cold.held_by_matter
#print axioms CLF6Cold.cold_rule
#print axioms CLF6Cold.at_rest
#print axioms CLF6Cold.below_law
#print axioms CLF6Cold.far_bound
#print axioms CLF6Cold.thirty_seven
#print axioms CLF6Cold.cold_rule_general
#print axioms CLF6Cold.below_law_general
