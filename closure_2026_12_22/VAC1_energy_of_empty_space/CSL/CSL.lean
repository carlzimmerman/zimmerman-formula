import Mathlib
/-! # CSL: one source for the cold part and the vacuum. What is proved (nothing here derives kappa or 5.41)
1. `no_link`: take any smooth expanding universe that obeys Friedmann's equation with ordinary matter `B/a^3`, cold part `C/a^3` and vacuum `v`. For EVERY `k > 0` and `R > 0` the same expansion obeys the same equation with the same vacuum, the same total matter, `a0 = k c sqrt (G v)` and cold to ordinary ratio `R`.
2. `one_clock`: a clock energy with one scale has curvature `4 A` where its vacuum energy is `A`.
3. `no_clump`: in the one-phase substance `sqrt (T^2 + n^2)` a body at rest, no deeper than one tenth of `c^2`, in surroundings no denser than `T`, is itself below `1.3 T`.
4. `born_late`: cold matter that is there at redshift 1100 had more than `5e8` times the vacuum's energy.
5. `drop_out`, `drop_out_ratio`: a vacuum thinning as `a^(-e)` that feeds cold matter gives cold to vacuum `e/(3-e)`.
6. `never_reached`: for `k^2 < 8 pi/3` the expansion always has `c H > a0`, so the law's scale marks no moment by itself.
Premises: general relativity's smooth universe, baryon number kept, `a0` absent from it. -/
open Real
namespace CSL

theorem no_link {a H : ℝ → ℝ} {G c B C v : ℝ} (hB : 0 < B) (hC : 0 < C)
    (hF : ∀ t, H t ^ 2 = 8 * π * G / 3 * (B / a t ^ 3 + C / a t ^ 3 + v)) (k R : ℝ) (hR : 0 < R) :
    ∃ a0 B' C' : ℝ, a0 = k * c * sqrt (G * v) ∧ 0 < B' ∧ 0 < C' ∧ C' / B' = R ∧ B' + C' = B + C ∧
      ∀ t, H t ^ 2 = 8 * π * G / 3 * (B' / a t ^ 3 + C' / a t ^ 3 + v) := by
  have h1 : (0:ℝ) < 1 + R := by linarith
  refine ⟨_, (B + C) / (1 + R), (B + C) * R / (1 + R), rfl, by positivity, by positivity, ?_, ?_, ?_⟩
  · field_simp
  · field_simp
  · intro t
    have hs : (B + C) / (1 + R) + (B + C) * R / (1 + R) = B + C := by field_simp
    rw [hF t, ← add_div, ← add_div, hs]

theorem one_clock (A Q : ℝ) :
    A * ((Q ^ 2 - 1) ^ 2 - 1) = -A + 4 * A * (Q - 1) ^ 2 + A * (Q - 1) ^ 3 * (Q + 3) := by ring

/-- rate squared inside is `x/(1+x)`, `x = (n/T)^2`; at rest `rate * lapse` is the same inside and outside. -/
theorem no_clump {xi xo d : ℝ} (_hi : 0 ≤ xi) (ho : 0 ≤ xo) (ho1 : xo ≤ 1) (hd : 0 ≤ d) (hd1 : d ≤ 1 / 10)
    (h : xi / (1 + xi) * (1 - d) ^ 2 = xo / (1 + xo)) : xi < (1.3:ℝ) ^ 2 := by
  have h2 : xo / (1 + xo) ≤ 1 / 2 := by rw [div_le_div_iff₀ (by linarith) (by norm_num)]; linarith
  by_contra hc; push Not at hc
  have h3 : (1.69:ℝ) / 2.69 ≤ xi / (1 + xi) := by
    rw [div_le_div_iff₀ (by norm_num) (by linarith)]; norm_num at hc ⊢; nlinarith
  have h4 : (81:ℝ) / 100 ≤ (1 - d) ^ 2 := by nlinarith
  have h5 : (1.69:ℝ) / 2.69 * (81 / 100) ≤ xi / (1 + xi) * (1 - d) ^ 2 :=
    mul_le_mul h3 h4 (by norm_num) (by positivity)
  norm_num at h5; linarith

theorem born_late {r : ℝ} (h : 0.38 ≤ r) : 5e8 < r * (1 + 1100) ^ 3 := by nlinarith [h]

theorem drop_out {e x : ℝ} (hx : 0 < x) (he : e < 3) :
    HasDerivAt (fun y : ℝ => e / (3 - e) * y ^ (3 - e)) (e * x ^ (2 - e)) x := by
  have h := (Real.hasDerivAt_rpow_const (p := 3 - e) (Or.inl hx.ne')).const_mul (e / (3 - e))
  refine h.congr_deriv ?_
  have h3 : (3:ℝ) - e ≠ 0 := by linarith
  rw [show (3:ℝ) - e - 1 = 2 - e by ring]; field_simp

theorem drop_out_ratio {e r : ℝ} (he : e < 3) (h : r = e / (3 - e)) : e = 3 * r / (1 + r) := by
  have h3 : (3:ℝ) - e ≠ 0 := by linarith
  have h1 : 1 + r = 3 / (3 - e) := by rw [h]; field_simp; ring
  rw [h1, h]; field_simp

theorem never_reached {G c v m H k : ℝ} (hG : 0 < G) (hc : 0 < c) (hv : 0 < v) (hm : 0 ≤ m) (hH : 0 < H)
    (hF : H ^ 2 = 8 * π * G / 3 * (m + v)) (hk : k ^ 2 < 8 * π / 3) : k * c * sqrt (G * v) < c * H := by
  have hs : sqrt (G * v) ^ 2 = G * v := sq_sqrt (by positivity)
  have hg : 0 < G * v := by positivity
  have h1 : (k * c * sqrt (G * v)) ^ 2 < (c * H) ^ 2 := by
    have e1 : (k * c * sqrt (G * v)) ^ 2 = c ^ 2 * (k ^ 2 * (G * v)) := by rw [mul_pow, mul_pow, hs]; ring
    rw [e1, mul_pow, hF]
    have h2 := mul_lt_mul_of_pos_right hk hg
    have h3 : 0 ≤ 8 * π * G / 3 * m := by positivity
    have h4 : k ^ 2 * (G * v) < 8 * π * G / 3 * (m + v) := by nlinarith
    exact mul_lt_mul_of_pos_left h4 (by positivity)
  exact lt_of_pow_lt_pow_left₀ 2 (by positivity) h1

end CSL
#print axioms CSL.no_link
#print axioms CSL.one_clock
#print axioms CSL.no_clump
#print axioms CSL.born_late
#print axioms CSL.drop_out
#print axioms CSL.drop_out_ratio
#print axioms CSL.never_reached
