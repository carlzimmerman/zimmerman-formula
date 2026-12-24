import LCC5_Solo
/-! The three universes of W4: still and empty, Lambda alone, cold matter alone. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC5
open LCC1 LCC2
open LCC3 hiding F1 F2 F3 F4 F5 not_f1 not_f2 not_f3 not_f4 not_f5
open LCC4 hiding F1 F2 F3 F4 F5 not_f1 not_f2 not_f3 not_f4 not_f5

lemma still_home {w : Law} (M m f : Fin 0 → ℝ) (thr : Continuous w.thr) (hL : w.Lam = 0) : Home w M m f univ (fun _ => 1) (fun _ => 0) (fun _ => 0) := by
  have r : rate (fun _ => 1) (fun _ => (1 : ℝ)) = fun _ => 0 := by funext t; simp [rate]
  refine ⟨isOpen_univ, fun _ _ => contDiffAt_const, fun _ _ => one_pos, thr, fun j => j.elim0, ⟨fun _ _ => rfl, fun _ _ => rfl, fun _ _ => by simp, fun _ _ => by simp, fun t _ => ?_, fun t _ => ?_⟩⟩
  · rw [r, hL]; simp
  · rw [r]; simp

section
variable {w : Law} (hk : 0 < 1 + 3 * w.lam / 2)
include hk
lemma pulse_pos (hL : 0 < w.Lam) : 0 < pulse w := Real.sqrt_pos.2 (by positivity)
lemma pulse_sq (hL : 0 < w.Lam) : (1 + 3 * w.lam / 2) * pulse w ^ 2 = w.Lam / 3 := by
  unfold pulse; rw [Real.sq_sqrt (by positivity)]
  have := hk.ne'
  generalize 1 + 3 * w.lam / 2 = L at *; field_simp
lemma lam_slope (t : ℝ) : HasDerivAt (fun t => Real.exp (pulse w * t)) (pulse w * Real.exp (pulse w * t)) t := by
  have := ((hasDerivAt_id t).const_mul (pulse w)).exp
  exact this.congr_deriv (by simp only [id]; ring)
lemma lam_hub (t : ℝ) : hub (fun t => Real.exp (pulse w * t)) t = pulse w := by unfold hub; rw [(lam_slope hk t).deriv]; field_simp
lemma lam_home (M m f : Fin 0 → ℝ) (thr : Continuous w.thr) (hL : 0 < w.Lam) : Home w M m f univ (fun t => Real.exp (pulse w * t)) (fun _ => 0) (fun _ => 0) := by
  have r : rate (fun _ => 1) (fun t => Real.exp (pulse w * t)) = fun _ => pulse w := by funext t; have := lam_hub hk t; unfold hub at this; unfold rate; rw [mul_one, this]
  refine ⟨isOpen_univ, fun _ _ => (show ContDiff ℝ ∞ fun t => Real.exp (pulse w * t) by fun_prop).contDiffAt, fun _ _ => Real.exp_pos _, thr, fun j => j.elim0, ⟨fun _ _ => rfl, fun _ _ => rfl, fun _ _ => by simp, fun _ _ => by simp, fun t _ => ?_, fun t _ => ?_⟩⟩
  · rw [r, pulse_sq hk hL]; simp
  · rw [r]; simp
end

/-! ### cold matter alone -/
section
variable {w : Law} {A : ℝ} (hk : 0 < 1 + 3 * w.lam / 2) (hA : 0 < A)
include hk hA
lemma big_pos : 0 < 6 * Real.pi * w.c.G * A / (1 + 3 * w.lam / 2) := by have := w.c.hG; have := Real.pi_pos; positivity
lemma grown_pos {t : ℝ} (ht : 0 < t) : 0 < grown w A t := mul_pos (Real.rpow_pos_of_pos (big_pos hk hA) _) (Real.rpow_pos_of_pos ht _)
lemma sight_pos {t : ℝ} (ht : 0 < t) : 0 < sight w A t := div_pos (mul_pos three_pos (Real.rpow_pos_of_pos ht _)) (Real.rpow_pos_of_pos (big_pos hk hA) _)
lemma grown_cube {t : ℝ} (ht : 0 < t) : grown w A t ^ 3 = 6 * Real.pi * w.c.G * A / (1 + 3 * w.lam / 2) * t ^ 2 := by
  have b := big_pos hk hA
  unfold grown
  rw [mul_pow, ← Real.rpow_natCast (_ ^ (1 / 3 : ℝ)), ← Real.rpow_mul b.le, ← Real.rpow_natCast (_ ^ (2 / 3 : ℝ)), ← Real.rpow_mul ht.le]
  norm_num
/-- light's reach times the size is three times the age -/
lemma sight_grown {t : ℝ} (ht : 0 < t) : sight w A t * grown w A t = 3 * t := by
  have b := (Real.rpow_pos_of_pos (big_pos hk hA) (1 / 3 : ℝ)).ne'
  have e : t ^ (1 / 3 : ℝ) * t ^ (2 / 3 : ℝ) = t := by rw [← Real.rpow_add ht]; norm_num
  unfold sight grown
  rw [div_mul_eq_mul_div, div_eq_iff b]
  linear_combination 3 * (6 * Real.pi * w.c.G * A / (1 + 3 * w.lam / 2)) ^ (1 / 3 : ℝ) * e
lemma grown_slope {t : ℝ} (ht : 0 < t) : HasDerivAt (grown w A) (2 / (3 * t) * grown w A t) t := by
  have := (Real.hasDerivAt_rpow_const (x := t) (p := 2 / 3) (Or.inl ht.ne')).const_mul ((6 * Real.pi * w.c.G * A / (1 + 3 * w.lam / 2)) ^ (1 / 3 : ℝ))
  refine this.congr_deriv ?_
  rw [Real.rpow_sub_one ht.ne']; unfold grown; field_simp
lemma sight_slope {t : ℝ} (ht : 0 < t) : HasDerivAt (sight w A) (grown w A t)⁻¹ t := by
  have := ((Real.hasDerivAt_rpow_const (x := t) (p := 1 / 3) (Or.inl ht.ne')).const_mul 3).div_const ((6 * Real.pi * w.c.G * A / (1 + 3 * w.lam / 2)) ^ (1 / 3 : ℝ))
  refine this.congr_deriv ?_
  have g := grown_pos hk hA ht
  have s := sight_grown hk hA ht
  have e : (grown w A t)⁻¹ = sight w A t / (3 * t) := by rw [← s]; field_simp [(sight_pos hk hA ht).ne']
  rw [e, Real.rpow_sub_one ht.ne']; unfold sight; field_simp
lemma grown_hub {t : ℝ} (ht : 0 < t) : hub (grown w A) t = 2 / (3 * t) := by have := (grown_pos hk hA ht).ne'; unfold hub; rw [(grown_slope hk hA ht).deriv]; field_simp
lemma grown_cn : Cn (Ioi 0) (grown w A) := fun _ ht => contDiffAt_const.mul (Real.contDiffAt_rpow_const_of_ne (ne_of_gt ht))
lemma sight_cn : Cn (Ioi 0) (sight w A) := fun _ ht => (contDiffAt_const.mul (Real.contDiffAt_rpow_const_of_ne (ne_of_gt ht))).div_const _
end

lemma matter_home {k : ℕ} {w : Law} {M m f : Fin k → ℝ} (thr : Continuous w.thr) (hk : 0 < 1 + 3 * w.lam / 2) (hL : w.Lam = 0) (hM : ∀ j, 0 < M j) (hA : 0 < ∑ j, M j) :
    Home w M m f (Ioi 0) (grown w (∑ j, M j)) (fun t => (∑ j, m j * f j) / grown w (∑ j, M j) t ^ 3) (fun t => (∑ j, m j) / grown w (∑ j, M j) t ^ 3) := by
  have g := w.c.hG
  have pi := Real.pi_pos
  have r : ∀ t ∈ Ioi (0 : ℝ), rate (fun _ => 1) (grown w (∑ j, M j)) t = 2 / 3 * t⁻¹ := fun t ht => by
    have h : (0 : ℝ) < t := ht
    have := grown_hub hk hA h
    unfold hub at this; unfold rate; rw [mul_one, this]; field_simp
  refine ⟨isOpen_Ioi, grown_cn hk hA, fun t ht => grown_pos hk hA ht, thr, hM, ⟨fun _ _ => rfl, fun _ _ => rfl, fun _ _ => rfl, fun _ _ => rfl, fun t ht => ?_, fun t ht => ?_⟩⟩
  · have h : (0 : ℝ) < t := ht
    rw [r t ht, grown_cube hk hA h, hL]; field_simp; ring
  · have h : (0 : ℝ) < t := ht
    have n : rate (fun _ => 1) (grown w (∑ j, M j)) =ᶠ[𝓝 t] fun t => 2 / 3 * t⁻¹ := by filter_upwards [isOpen_Ioi.mem_nhds ht] with s hs using r s hs
    rw [n.deriv_eq, ((hasDerivAt_inv h.ne').const_mul (2 / 3)).deriv, grown_cube hk hA h]; field_simp; ring
end LCC5
