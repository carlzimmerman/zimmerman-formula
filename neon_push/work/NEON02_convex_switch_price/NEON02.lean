/-
NEON02 algebra certificate (lane neon_push/work/NEON02_convex_switch_price). Written by Claude (Opus 5.5) on an idea
of Gemini's "Neon". It certifies only the elementary inequalities the lane uses, not the physics and no number.
  quad_upper   if K h >= k h^2/2 and k > 0, then N h - K h <= N^2/(2k)      (the "before" energy is at most N^2/(2k))
  quad_lower   if K(N/k) <= k (N/k)^2/2 and k > 0, then N^2/(2k) <= N (N/k) - K(N/k)   (the "after" energy is at least it)
  price_bound  together: sup_h [N h - Ka h] - sup_h [N h - Kb h] >= N^2/2 (1/ka - 1/kb)     (U1 as a class bound)
  order_rev    f <= g pointwise and the f-transform bounded above => sup (N h - g h) <= sup (N h - f h)  (Legendre)
  zp_value / zp_upper   the zero-point dust m (h - hs)^2/2 (h >= hs), 0 below: its transform at N >= 0 is N hs + N^2/(2m)
Cold dark energy is a gravitating field component, never a particle. kappa = 1/2 and 5.41 FITTED.
-/
import Mathlib

theorem quad_upper (k N h K : ℝ) (hk : 0 < k) (hK : k * h ^ 2 / 2 ≤ K) :
    N * h - K ≤ N ^ 2 / (2 * k) := by
  rw [le_div_iff₀ (by positivity)]
  nlinarith [sq_nonneg (N - k * h)]

theorem quad_lower (k N K : ℝ) (hk : 0 < k) (hK : K ≤ k * (N / k) ^ 2 / 2) :
    N ^ 2 / (2 * k) ≤ N * (N / k) - K := by
  have h1 : k * (N / k) ^ 2 / 2 = N ^ 2 / (2 * k) := by field_simp
  have h2 : N * (N / k) - N ^ 2 / (2 * k) = N ^ 2 / (2 * k) := by field_simp; ring
  linarith

theorem order_rev (f g : ℝ → ℝ) (N : ℝ) (hfg : ∀ h, f h ≤ g h)
    (hb : BddAbove (Set.range fun h => N * h - f h)) :
    (⨆ h, (N * h - g h)) ≤ ⨆ h, (N * h - f h) :=
  ciSup_le fun h => le_trans (by linarith [hfg h]) (le_ciSup hb h)

/-- U1 as a bound for the convex class: any "after" function lying below ka h^2/2 at h = N/ka, against any "before"
function lying above kb h^2/2 everywhere, costs at least N^2/2 (1/ka - 1/kb) at fixed charge N. -/
theorem price_bound (Ka Kb : ℝ → ℝ) (ka kb N : ℝ) (hka : 0 < ka) (hkb : 0 < kb)
    (hA : Ka (N / ka) ≤ ka * (N / ka) ^ 2 / 2) (hB : ∀ h, kb * h ^ 2 / 2 ≤ Kb h)
    (hbA : BddAbove (Set.range fun h => N * h - Ka h)) :
    N ^ 2 / (2 * ka) - N ^ 2 / (2 * kb) ≤
      (⨆ h, (N * h - Ka h)) - ⨆ h, (N * h - Kb h) := by
  have hup : (⨆ h, (N * h - Kb h)) ≤ N ^ 2 / (2 * kb) :=
    ciSup_le fun h => quad_upper kb N h (Kb h) hkb (hB h)
  have hlo : N ^ 2 / (2 * ka) ≤ ⨆ h, (N * h - Ka h) :=
    le_trans (quad_lower ka N (Ka (N / ka)) hka hA) (le_ciSup hbA (N / ka))
  linarith

theorem zp_value (m N hs : ℝ) (hm : 0 < m) :
    N * (hs + N / m) - m * ((hs + N / m) - hs) ^ 2 / 2 = N * hs + N ^ 2 / (2 * m) := by
  field_simp; ring

theorem zp_upper (m N hs h : ℝ) (hm : 0 < m) (hN : 0 ≤ N) :
    N * h - (if hs ≤ h then m * (h - hs) ^ 2 / 2 else 0) ≤ N * hs + N ^ 2 / (2 * m) := by
  have hq : 0 ≤ N ^ 2 / (2 * m) := by positivity
  split_ifs with hh
  · rw [← sub_nonneg]
    have : N * hs + N ^ 2 / (2 * m) - (N * h - m * (h - hs) ^ 2 / 2) = (N - m * (h - hs)) ^ 2 / (2 * m) := by
      field_simp; ring
    rw [this]; positivity
  · rw [not_le] at hh
    nlinarith [mul_le_mul_of_nonneg_left hh.le hN]
