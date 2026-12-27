import LCC17_S1
/-! THE WAVE HAS A SIZE: near the place (1, 0, 4/3) its shape is not small at the time 0. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC17
open LCC1 LCC2 LCC3 LCC16
open LCC14 hiding sl rate
section
variable (w : Iw) {r : ℝ}
lemma ta_low (h1 : 1656 / 1000 ≤ r) (h2 : r ≤ 1677 / 1000) : 4 / 1000 ≤ ta w r (Fs w r) := by
  have h : 0 < r := by linarith
  have E1 : 37 / 100 ≤ Er r := by unfold Er; rw [le_div_iff₀ (by linarith)]; linarith
  have E2 : Er r ≤ 377 / 1000 := by unfold Er; rw [div_le_iff₀ (by linarith)]; linarith
  have rE : r * Er r ≤ 62645 / 100000 := by unfold Er; rw [mul_one_div, div_le_iff₀ (by linarith)]; linarith
  have rE0 : 0 ≤ r * Er r := by have := E0 h; positivity
  have c : 1 / 5 ≤ Er r * √(Er r) := by
    have : (6 / 10 : ℝ) ≤ √(Er r) := Real.le_sqrt_of_sq_le (by linarith)
    calc (1 : ℝ) / 5 ≤ 37 / 100 * (6 / 10) := by norm_num
      _ ≤ _ := mul_le_mul E1 this (by norm_num) (E0 h).le
  obtain ⟨z0, z1, z2⟩ := lz w.2 h
  have a := F0_near w h c; have b := F1_near w h
  have S := Sz_low (z := w * xx r) (by linarith) (by linarith)
  have C := Cz_all z0
  have C' : |Cz (w * xx r)| ≤ 391 / 100 := by
    have i1 : 3 / (w * xx r) ≤ 1812 / 1000 := by rw [div_le_iff₀ z0]; linarith
    have i2 : 3 / (w * xx r) ^ 2 ≤ 1095 / 1000 := by rw [div_le_iff₀ (by positivity)]; nlinarith
    linarith
  have H : 25 / 1000 ≤ hp w r (Fs w r) := by
    unfold hp
    have p : 13 / 25 * (23 / 100) ≤ Fs w r 0 * Sz (w * xx r) := mul_le_mul a S (by norm_num) (by linarith)
    have b' : |Fs w r 1| ≤ 2 / 5 * (62645 / 100000) ^ 6 := b.trans (by gcongr)
    have q : |Fs w r 1 * Cz (w * xx r)| ≤ 2 / 5 * (62645 / 100000) ^ 6 * (391 / 100) := by
      rw [abs_mul]; exact mul_le_mul b' C' (abs_nonneg _) (by positivity)
    have := (abs_le.1 q).1; norm_num at this p ⊢; linarith
  have R := (R_b h).1; have Q := qa_b h
  have Q2 : qa r ≤ 101 / 100 := qa_u h
  have b5' : |Fs w r 5| ≤ 1 / 2000 := (Fs_b w h 5).trans (by
    change 2 * (1 / 4000 * (r ^ 5 * Er r ^ 5)) ≤ _; rw [← mul_pow]
    have := pow_le_one₀ (n := 5) rE0 (rE.trans (by norm_num)); linarith)
  have b3 := b_23 h zero_le_two (Fs_b w h)
  have w2 : 0 ≤ ((w : ℝ) ^ 2)⁻¹ ∧ ((w : ℝ) ^ 2)⁻¹ ≤ 1 := ⟨by positivity, inv_le_one_of_one_le₀ (one_le_pow₀ w.2.1)⟩
  have P : 4 / 100 ≤ PP w r (Fs w r) := by
    unfold PP
    have p : 1656 / 1000 * (25 / 1000) ≤ Rr r * hp w r (Fs w r) := mul_le_mul (h1.trans R) H (by norm_num) (by linarith)
    have q : |Fs w r 5 * Er r * ((w : ℝ) ^ 2)⁻¹| ≤ 1 / 2000 * (377 / 1000) * 1 := by
      rw [abs_mul, abs_mul, abs_of_nonneg w2.1, abs_of_pos (E0 h)]; gcongr; exact w2.2
    have := (abs_le.1 q).1; norm_num at p this ⊢; linarith
  have Y : 1 / 200 ≤ Yt w r (Fs w r) := by
    unfold Yt
    have q0 : 0 < qa r := by linarith
    have r4 : r ^ 4 ≤ (1677 / 1000) ^ 4 := by gcongr
    have k : 1 / 8 ≤ 2 / (qa r * r ^ 4) := by
      rw [div_le_div_iff₀ (by norm_num) (by positivity)]
      have : qa r * r ^ 4 ≤ 101 / 100 * (1677 / 1000) ^ 4 := mul_le_mul Q2 r4 (by positivity) (by norm_num)
      norm_num at this; linarith
    calc (1 : ℝ) / 200 = 1 / 8 * (4 / 100) := by norm_num
      _ ≤ _ := mul_le_mul k P (by norm_num) (by positivity)
  unfold ta
  have := (abs_le.1 b3).1; have c3 : Er r ^ 3 ≤ (377 / 1000) ^ 3 := by have := E0 h; gcongr
  norm_num at c3; linarith
end
lemma sw_ge {g : Al} {c : ℝ} (h : ∀ w, c ≤ g w) : c ≤ sw g := by
  rw [sw_e]
  have := intervalIntegral.integral_mono_on (μ := volume) (a := 1) (b := 2) (f := fun _ => c) (g := fun q => g (projIcc 1 2 l12 q)) one_le_two (by simp) ((acts g).intervalIntegrable _ _) fun q _ => h _
  rw [intervalIntegral.integral_const] at this; norm_num at this; exact this
/-- NEAR THE PLACE (1, 0, 4/3), at the time 0: the squares of the shape's parts add up to more than 5/1,000,000 -/
lemma s_low {x : Space} (h : ‖x - place spt‖ ≤ 1 / 100) : 5 / 1000000 ≤ ∑ i, ∑ l, (rip 0).s (pt 0 x) i l * (rip 0).s (pt 0 x) i l ∧ ‖x‖ ≤ 1677 / 1000 := by
  have n0 : ‖place spt‖ = 5 / 3 := by rw [← sq_far, spt_s]
  have n1 := abs_le.1 ((abs_norm_sub_norm_le x (place spt)).trans h)
  have r1 : 1656 / 1000 ≤ ‖x‖ := by linarith [n1.1]
  have r2 : ‖x‖ ≤ 1677 / 1000 := by linarith [n1.2]
  have cp : ∀ i, |x i - place spt i| ≤ 1 / 100 := fun i => (PiLp.norm_apply_le (x - place spt) i).trans h
  have x0 := abs_le.1 (cp 0); have x2 := abs_le.1 (cp 2)
  have s0 : place spt 0 = 1 := rfl
  have s2 : place spt 2 = 4 / 3 := rfl
  rw [s0] at x0; rw [s2] at x2
  have z : 13 / 10 ≤ zA 1 (pt 0 x) := by change _ ≤ x 2 * x 0; nlinarith [x0.1, x2.1]
  have u0 : 0 < far2 (pt 0 x) := by unfold far2; rw [place_pt]; positivity
  have su : √(far2 (pt 0 x)) = ‖x‖ := by rw [sq_far, place_pt]
  have A : 4 / 1000 ≤ sw (Tn 0 ((pt 0 x) 0) * (Vv (far2 (pt 0 x)) 0 + far2 (pt 0 x) • Vv (far2 (pt 0 x)) 1)) := by
    rw [pt_time, Tn_0, one_mul]
    refine sw_ge fun w => ?_
    have := ta_e u0 w; rw [su] at this
    change _ ≤ Vv (far2 (pt 0 x)) 0 w + far2 (pt 0 x) * Vv (far2 (pt 0 x)) 1 w; rw [this]; exact ta_low w r1 r2
  have so := s_out 0 (pt 0 x) 1
  set v : Fin 3 → ℝ := (rip 0).s (pt 0 x) 1 with hv
  have q : 4 / 1000 * (13 / 10) ≤ ∑ j, v j * x j := by
    have : ∑ j, v j * place (pt 0 x) j = ∑ j, v j * x j := by rw [place_pt]
    rw [← this, so]; exact mul_le_mul A z (by norm_num) (by linarith)
  have cs := Finset.sum_mul_sq_le_sq_mul_sq Finset.univ v fun j => x j
  have nx : ∑ j, x j ^ 2 = ‖x‖ ^ 2 := by rw [EuclideanSpace.real_norm_sq_eq]
  rw [nx] at cs
  have sq1 : (4 / 1000 * (13 / 10) : ℝ) ^ 2 ≤ (∑ j, v j * x j) ^ 2 := by gcongr
  have xx2 : ‖x‖ ^ 2 ≤ (1677 / 1000) ^ 2 := by gcongr
  have v0 : 0 ≤ ∑ j, v j ^ 2 := Finset.sum_nonneg fun _ _ => sq_nonneg _
  have m := mul_le_mul_of_nonneg_left xx2 v0
  have g : 5 / 1000000 ≤ ∑ j, v j ^ 2 := by norm_num at m sq1; linarith
  refine ⟨g.trans ?_, r2⟩
  have e : ∑ j, v j ^ 2 = ∑ l, (rip 0).s (pt 0 x) 1 l * (rip 0).s (pt 0 x) 1 l := Finset.sum_congr rfl fun l _ => sq _
  rw [e]; exact Finset.single_le_sum (f := fun i => ∑ l, (rip 0).s (pt 0 x) i l * (rip 0).s (pt 0 x) i l) (fun i _ => Finset.sum_nonneg fun l _ => mul_self_nonneg _) (Finset.mem_univ 1)
end LCC17
