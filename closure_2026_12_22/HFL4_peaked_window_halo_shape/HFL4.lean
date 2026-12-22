import Mathlib

/-! HFL4: what a stretched galaxy looks like to the peaked window law (closure_2026_12_22/PKW_peaked_windows).
A window of variance s sees a lone lump as a Gaussian g = exp(-r^2/(2 s)); a stretch of the lump adds a term f(r) P2 with f = r^2 g (times a constant).
c = -s Lap(rho)/(3 rho) is what the weight w(c) reads. Information only: adopts nothing; kappa = 1/2, 5.41 and L* are fitted. -/

namespace HFL4
open Real

noncomputable def g (s r : ℝ) : ℝ := exp (-(r ^ 2) / (2 * s))
noncomputable def f (s r : ℝ) : ℝ := r ^ 2 * g s r

theorem g_pos (s r : ℝ) : 0 < g s r := exp_pos _

theorem dg (s r : ℝ) (hs : s ≠ 0) : HasDerivAt (g s) (-(r / s) * g s r) r := by
  have h1 : HasDerivAt (fun x : ℝ => x ^ 2) (2 * r) r := by simpa using hasDerivAt_pow 2 r
  have h2 : HasDerivAt (fun x : ℝ => -(x ^ 2) / (2 * s)) (-(2 * r) / (2 * s)) r := (h1.neg).div_const (2 * s)
  have h3 : HasDerivAt (g s) (exp (-(r ^ 2) / (2 * s)) * (-(2 * r) / (2 * s))) r := h2.exp
  refine h3.congr_deriv ?_
  have e : -(2 * r) / (2 * s) = -(r / s) := by field_simp
  rw [e, mul_comm]
  rfl

theorem ddg (s r : ℝ) (hs : s ≠ 0) : HasDerivAt (fun r => -(r / s) * g s r) ((r ^ 2 / s ^ 2 - 1 / s) * g s r) r := by
  have h1 : HasDerivAt (fun r : ℝ => -(r / s)) (-(1 / s)) r := ((hasDerivAt_id r).div_const s).neg
  have h2 := h1.mul (dg s r hs)
  refine h2.congr_deriv ?_
  ring

theorem df (s r : ℝ) (hs : s ≠ 0) : HasDerivAt (f s) ((2 * r - r ^ 3 / s) * g s r) r := by
  have h1 : HasDerivAt (fun x : ℝ => x ^ 2) (2 * r) r := by simpa using hasDerivAt_pow 2 r
  have h2 : HasDerivAt (f s) (2 * r * g s r + r ^ 2 * (-(r / s) * g s r)) r := h1.mul (dg s r hs)
  refine h2.congr_deriv ?_
  ring

theorem ddf (s r : ℝ) (hs : s ≠ 0) :
    HasDerivAt (fun r => (2 * r - r ^ 3 / s) * g s r) ((2 - 5 * r ^ 2 / s + r ^ 4 / s ^ 2) * g s r) r := by
  have a : HasDerivAt (fun x : ℝ => 2 * x) 2 r := by simpa using (hasDerivAt_id r).const_mul (2 : ℝ)
  have b0 : HasDerivAt (fun x : ℝ => x ^ 3) (3 * r ^ 2) r := by simpa using hasDerivAt_pow 3 r
  have b : HasDerivAt (fun x : ℝ => x ^ 3 / s) (3 * r ^ 2 / s) r := b0.div_const s
  have h1 : HasDerivAt (fun x : ℝ => 2 * x - x ^ 3 / s) (2 - 3 * r ^ 2 / s) r := a.sub b
  have h2 := h1.mul (dg s r hs)
  refine h2.congr_deriv ?_
  ring

/-- T1: the Laplacian of the round part, (r^2/s^2 - 3/s) g -/
theorem T1_round (s r : ℝ) (hs : s ≠ 0) (hr : r ≠ 0) :
    (r ^ 2 / s ^ 2 - 1 / s) * g s r + 2 / r * (-(r / s) * g s r) = (r ^ 2 / s ^ 2 - 3 / s) * g s r := by
  field_simp
  ring

/-- T2: the Laplacian of the stretched part f(r) P2 (radial operator with l = 2), (r^2/s^2 - 7/s) f -/
theorem T2_stretch (s r : ℝ) (hs : s ≠ 0) (hr : r ≠ 0) :
    (2 - 5 * r ^ 2 / s + r ^ 4 / s ^ 2) * g s r + 2 / r * ((2 * r - r ^ 3 / s) * g s r) - 6 / r ^ 2 * f s r
      = (r ^ 2 / s ^ 2 - 7 / s) * f s r := by
  unfold f
  field_simp
  ring

/-- T3: for a lone lump c = 1 - r^2/(3 s): one at the centre, zero at r^2 = 3 s -/
theorem T3_lump (s r : ℝ) (hs : s ≠ 0) :
    -s * ((r ^ 2 / s ^ 2 - 3 / s) * g s r) / (3 * g s r) = 1 - r ^ 2 / (3 * s) := by
  have := (g_pos s r).ne'
  field_simp
  ring

/-- T4: a small stretch e f P changes c by (4/3) of the relative change of the density -/
theorem T4_dc (s r P : ℝ) (hs : s ≠ 0) :
    HasDerivAt (fun e : ℝ => -s * ((r ^ 2 / s ^ 2 - 3 / s) * g s r + e * ((r ^ 2 / s ^ 2 - 7 / s) * (f s r * P)))
      / (3 * (g s r + e * (f s r * P)))) (4 / 3 * (f s r * P / g s r)) 0 := by
  have hg := (g_pos s r).ne'
  generalize f s r * P = F
  generalize g s r = G at hg ⊢
  have hn : HasDerivAt (fun e : ℝ => -s * ((r ^ 2 / s ^ 2 - 3 / s) * G + e * ((r ^ 2 / s ^ 2 - 7 / s) * F)))
      (-s * ((r ^ 2 / s ^ 2 - 7 / s) * F)) 0 := by
    have := (((hasDerivAt_id (0:ℝ)).mul_const ((r ^ 2 / s ^ 2 - 7 / s) * F)).const_add ((r ^ 2 / s ^ 2 - 3 / s) * G)).const_mul (-s)
    simpa using this
  have hd : HasDerivAt (fun e : ℝ => 3 * (G + e * F)) (3 * F) 0 := by
    have := (((hasDerivAt_id (0:ℝ)).mul_const F).const_add G).const_mul (3:ℝ)
    simpa using this
  have h0 : (3 * (G + 0 * F)) ≠ 0 := by simpa using hg
  have h := hn.div hd h0
  refine h.congr_deriv ?_
  simp only [zero_mul, add_zero]
  field_simp
  ring

/-- T5: in the round far pull the slope of the weight drops out: only w itself counts, for any weight (window of variance one) -/
theorem T5_slope_drops (r w w1 : ℝ) :
    (3 / 2 * w - (1 - r ^ 2 / 3) * w1) - 1 / 3 * (r ^ 2 - 3) * w1 = 3 / 2 * w := by
  ring

/-- T6: in the middle of a flat Gaussian layer c = 1/3, on the axis of a thread 2/3, so w = c^3 is 1/27 and 8/27 -/
theorem T6_layer (s : ℝ) (hs : s ≠ 0) :
    -s * (-(1 / s)) / 3 = 1 / 3 ∧ -s * (-(2 / s)) / 3 = 2 / 3 ∧ (1 / 3 : ℝ) ^ 3 = 1 / 27 ∧ (2 / 3 : ℝ) ^ 3 = 8 / 27 := by
  refine ⟨by field_simp, by field_simp, by norm_num, by norm_num⟩

end HFL4

#print axioms HFL4.T2_stretch
#print axioms HFL4.T4_dc
#print axioms HFL4.T5_slope_drops
