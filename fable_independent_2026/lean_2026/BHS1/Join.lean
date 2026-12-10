import BHS1.Stealth

/-!
# BHS1.Join — addendum A1: no falling core under a held law zone at C = 0 (weak field, mu_K = 0)

From `bhs1_a1_weak.out` (sympy, weak-field reduction of BHS1's Lagrangian): the clock equation is w * Ecal = C with
Ecal = -(r^2 P)' + mu_K^2 r^2 E/K, P = J'(E'), and the metric equation is (r^2 Phi'/K)' + Ecal = r^2 rho.
At C = 0, mu_K = 0, a free zone (w != 0) has (r^2 P)' = 0, so r^2 P = D there.
* `flux_vanishes`: if |D| <= c r^2 on (0, r_t) (P bounded: J' saturates at a0/K), then D = 0.
* `Jp_bound`: a0 s/(a0 + s) < a0 for s >= 0 (the saturation).
* `Jp_pos`: a0 g/(a0 + g) > 0 for g > 0: on the held side K P = g - g_N > 0.
* `no_join`: a free core reaching r = 0 cannot meet a held zone with g > 0 at r_t (r^2 P continuous).
* `junction_flux`: on the law g^2/(a0 + g) = G M/r^2, r^2 a0 g/(a0 + g) = G M a0/g: the flux a free core would need.
* `k0_painleve`: mu^2 E = 0 with mu != 0 forces E = 0, i.e. w^2 = -2 Phi = 2 G M/r.
-/

namespace BHS1

theorem flux_vanishes (D c rt : ℝ) (hrt : 0 < rt)
    (h : ∀ r : ℝ, 0 < r → r < rt → |D| ≤ c * r ^ 2) : D = 0 := by
  by_contra hD
  have hDp : 0 < |D| := abs_pos.mpr hD
  set k := |c| + 1 with hk
  have hk0 : 0 < k := by positivity
  set s := Real.sqrt (|D| / (2 * k)) with hs
  have hs0 : 0 < s := Real.sqrt_pos.mpr (by positivity)
  have hs2 : s ^ 2 = |D| / (2 * k) := Real.sq_sqrt (by positivity)
  set r := min (rt / 2) s with hr
  have hr0 : 0 < r := lt_min (by linarith) hs0
  have hrt' : r < rt := lt_of_le_of_lt (min_le_left _ _) (by linarith)
  have hrs : r ≤ s := min_le_right _ _
  have h1 := h r hr0 hrt'
  have hr2 : r ^ 2 ≤ s ^ 2 := by nlinarith
  have hc : c * r ^ 2 ≤ k * r ^ 2 := by
    have : c ≤ k := by rw [hk]; linarith [le_abs_self c]
    nlinarith [sq_nonneg r]
  have hks : k * s ^ 2 = |D| / 2 := by rw [hs2]; field_simp
  have : k * r ^ 2 ≤ k * s ^ 2 := by nlinarith
  linarith

theorem Jp_bound (a0 s : ℝ) (ha : 0 < a0) (hs : 0 ≤ s) : a0 * s / (a0 + s) < a0 := by
  rw [div_lt_iff₀ (by linarith)]; nlinarith

theorem Jp_pos (a0 g : ℝ) (ha : 0 < a0) (hg : 0 < g) : 0 < a0 * g / (a0 + g) := by positivity

/-- the no-go: free core with bounded P (so r^2 P = D = 0) against a held side with K P = a0 g/(a0 + g), g > 0 -/
theorem no_join (D c rt a0 g K : ℝ) (hrt : 0 < rt) (ha : 0 < a0) (hg : 0 < g) (hK : 0 < K)
    (hfree : ∀ r : ℝ, 0 < r → r < rt → |D| ≤ c * r ^ 2)
    (hmatch : D = rt ^ 2 * (a0 * g / (a0 + g)) / K) : False := by
  have hD := flux_vanishes D c rt hrt hfree
  have : 0 < rt ^ 2 * (a0 * g / (a0 + g)) / K := by
    have := Jp_pos a0 g ha hg; positivity
  linarith

theorem junction_flux (a0 g r GM : ℝ) (ha : 0 < a0) (hg : 0 < g) (hr : r ≠ 0)
    (hlaw : g ^ 2 / (a0 + g) = GM / r ^ 2) : r ^ 2 * (a0 * g / (a0 + g)) = GM * a0 / g := by
  have h1 : a0 + g ≠ 0 := by linarith
  have h2 : g ≠ 0 := ne_of_gt hg
  field_simp at hlaw ⊢
  nlinarith [hlaw]

theorem k0_painleve (mu E : ℝ) (hmu : mu ≠ 0) (h : mu ^ 2 * E = 0) : E = 0 := by
  rcases mul_eq_zero.mp h with h | h
  · exact absurd (pow_eq_zero_iff (by norm_num) |>.mp h) hmu
  · exact h

theorem k0_speed (GM r w : ℝ) (hr : r ≠ 0) (hE : -GM / r + w ^ 2 / 2 = 0) : w ^ 2 = 2 * GM / r := by
  field_simp at hE ⊢; linarith

/-- clock acceleration from the P flux (a0 = 1): p = s/(1 + s) iff s = p/(1 - p) -/
theorem sigma_of_p (p : ℝ) (hp : p < 1) : (p / (1 - p)) / (1 + p / (1 - p)) = p := by
  have : 1 - p ≠ 0 := by linarith
  field_simp; ring

/-- C != 0: the clock carries phantom charge into the centre, m' = 4 pi F / w with w^2 <= C1/r, so (in s = sqrt r)
m(s1^2) - m(s^2) >= c (s1^3 - s^3), c = (8 pi F/3)/sqrt C1 > 0. Unsaturated P needs |m| <= r^2 = s^4. Both cannot hold
on (0, s1] once s1 < c/2: P saturates at a finite radius for every F > 0. -/
theorem drain_saturates (c s1 : ℝ) (mf : ℝ → ℝ) (hc : 0 < c) (hs1 : 0 < s1) (hs1c : s1 < c / 2)
    (hdrain : ∀ s : ℝ, 0 < s → s ≤ s1 → mf s1 - mf s ≥ c * (s1 ^ 3 - s ^ 3))
    (hbound : ∀ s : ℝ, 0 < s → s ≤ s1 → |mf s| ≤ s ^ 4) : False := by
  have h1 := hdrain (s1 / 2) (by linarith) (by linarith)
  have h2 := hbound s1 hs1 le_rfl
  have h3 := hbound (s1 / 2) (by linarith) (by linarith)
  have a1 := le_abs_self (mf s1)
  have a2 := neg_abs_le (mf (s1 / 2))
  have key : c * (7 / 8 * s1 ^ 3) ≤ 17 / 16 * s1 ^ 4 := by nlinarith
  have hpos : 0 < s1 ^ 3 := by positivity
  nlinarith

end BHS1
