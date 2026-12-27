import LCC17_Slope
import LCC17_Line
/-! How large the wave's six functions are: near the middle, and far away. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC17
open LCC1 LCC2 LCC3 LCC16
open LCC14 hiding sl rate
section
variable {r : ℝ} (w : Iw) (h : 0 < r)
include h
lemma z_al : |al w r (Fs w r)| ≤ 580 * Er r ^ 2 := by have := (b_al h zero_le_two (Fs_b w h) w w.2).1; linarith
lemma z_ta : |ta w r (Fs w r)| ≤ 138 * Er r ^ 3 := by have := (b_ta h zero_le_two (Fs_b w h) w w.2).1; linarith
lemma z_Yt : |Yt w r (Fs w r)| ≤ 136 * Er r ^ 3 := by have := (b_Yt h zero_le_two (Fs_b w h) w w.2).1; linarith
lemma z_2 : |Fs w r 2| ≤ 1 / 500 * Er r ^ 3 := by have : _ ≤ 2 * (1 / 1000 * Er r ^ 3) := Fs_b w h 2; linarith
lemma z_3 : |Fs w r 3| ≤ 1 / 500 * (r ^ 6 * Er r ^ 4) := by have : _ ≤ 2 * (1 / 1000 * (r ^ 6 * Er r ^ 4)) := Fs_b w h 3; linarith
lemma z_4 : |Fs w r 4| ≤ 1 / 2000 * Er r ^ 6 := by have : _ ≤ 2 * (1 / 4000 * Er r ^ 6) := Fs_b w h 4; linarith
lemma z_5 : |Fs w r 5 / r ^ 5| ≤ 1 / 2000 * Er r ^ 5 := by
  have : _ ≤ 2 * (1 / 4000 * (r ^ 5 * Er r ^ 5)) := Fs_b w h 5
  rw [abs_div, abs_of_pos (by positivity : 0 < r ^ 5), div_le_iff₀ (by positivity)]; linarith
omit w in
lemma qa_u : qa r ≤ 101 / 100 := by
  have a := ff_ge (r ^ 2); have b := ff_le (sq_nonneg r); have n := nn_ge (sq_nonneg r)
  unfold qa; rw [div_le_iff₀ (np r)]
  have := pow_le_pow_left₀ (by linarith) b 7
  norm_num at this n ⊢; nlinarith
omit w in
lemma E1p (m : ℕ) : Er r ^ m ≤ 1 := pow_le_one₀ (E0 h).le (E1 h)
lemma z_G : |Gg w r (Fs w r)| ≤ 140 * Er r ^ 3 := by
  have E := E0 h; have y := z_Yt w h; have t := z_ta w h; have f4 := z_4 w h; have f5 := z_5 w h; have q := qa_u h; have q1 := qa_b h; have e := ea_b h; have m := m0_E h
  have w2 : (w : ℝ) ^ 2 ≤ 4 := by nlinarith [w.2.1, w.2.2]
  have E3 : 0 < Er r ^ 3 := by positivity
  have k1 : |(w : ℝ) ^ 2 * qa r * Yt w r (Fs w r) / 2| ≤ 275 * Er r ^ 3 := by
    rw [abs_div, abs_mul, abs_mul, abs_of_nonneg (sq_nonneg _), abs_of_pos (by linarith : 0 < qa r), abs_two]
    have : (w : ℝ) ^ 2 * qa r * |Yt w r (Fs w r)| ≤ 4 * (101 / 100) * (136 * Er r ^ 3) := by gcongr
    linarith
  have k2 : |2 * m0 (r ^ 2) * ta w r (Fs w r)| ≤ 1 / 1000 * Er r ^ 3 := by
    rw [abs_mul, abs_mul, abs_two]
    have m' : |m0 (r ^ 2)| ≤ 3 / 100000000 := m.trans (by have := E1p h 8; linarith)
    have : 2 * |m0 (r ^ 2)| * |ta w r (Fs w r)| ≤ 2 * (3 / 100000000) * (138 * Er r ^ 3) := by gcongr
    linarith
  have k4 : |Fs w r 4 / 4| ≤ 1 / 1000 * Er r ^ 3 := by
    rw [abs_div, show |(4 : ℝ)| = 4 by norm_num]; have : Er r ^ 6 ≤ Er r ^ 3 := pow_le_pow_of_le_one E.le (E1 h) (by norm_num)
    linarith
  have k5 : |Fs w r 5 / r ^ 5| ≤ 1 / 1000 * Er r ^ 3 := by have : Er r ^ 5 ≤ Er r ^ 3 := pow_le_pow_of_le_one E.le (E1 h) (by norm_num); linarith
  unfold Gg; rw [abs_div, abs_of_pos (by linarith : 0 < 2 * ea r), div_le_iff₀ (by linarith)]
  have s : |-((w : ℝ) ^ 2 * qa r * Yt w r (Fs w r) / 2) + 2 * m0 (r ^ 2) * ta w r (Fs w r) - Fs w r 4 / 4 + Fs w r 5 / r ^ 5| ≤ 276 * Er r ^ 3 := by
    rw [abs_le] at *; constructor <;> linarith [k1.1, k1.2, k2.1, k2.2, k4.1, k4.2, k5.1, k5.2]
  nlinarith
/-! ### the middle -/
lemma mid3 : |Fs w r 3| ≤ 1 / 100 * r ^ 7 := by
  have H := sys6 w.2
  have e := Fs_e w h 3
  have D := (H.dens (Fs_ct w) zero_le_two (fun r h => Fs_b w h) 3 h).1
  have k := J_le (up := ups 3) (((g6_i 3 h).const_mul 2)) D
  rw [e, show F00 3 = 0 from rfl, zero_add]
  refine k.trans ?_
  change ∫ s in Ioc 0 r, 2 * (12 / 10000 * (s ^ 6 * Er s ^ 6)) ≤ _
  refine (up_le (q := fun s => 24 / 10000 * r ^ 6) h (continuousOn_const.mul cc3) continuousOn_const fun s hs l => ?_).trans ?_
  · have := E1p hs 6; have := pow_le_pow_left₀ hs.le l 6; have := E0 hs
    calc 2 * (12 / 10000 * (s ^ 6 * Er s ^ 6)) = 24 / 10000 * (s ^ 6 * Er s ^ 6) := by ring
      _ ≤ 24 / 10000 * (r ^ 6 * 1) := by gcongr
      _ = _ := by ring
  · rw [setIntegral_const, Real.volume_real_Ioc_of_le h.le, smul_eq_mul]; have : 0 < r ^ 7 := by positivity
    calc (r - 0) * (24 / 10000 * r ^ 6) = 24 / 10000 * r ^ 7 := by ring
      _ ≤ _ := by linarith
/-- the shape is round in the middle: along the axis and across it differ only by the distance squared -/
lemma midD : |Yt w r (Fs w r) - Xt w r (Fs w r)| ≤ 150 * r ^ 2 := by
  set f : ℝ → ℝ := fun r => r ^ 5 * (Yt w r (Fs w r) - Xt w r (Fs w r)) with hf
  have cf : ContinuousOn f (Ioi 0) := fun s hs => by
    have go : ∀ {g : ℝ × Iw → ℝ}, ContinuousAt g (s, w) → ContinuousAt (fun r => g (r, w)) s := fun {g} c => ContinuousAt.comp (g := g) (f := fun r : ℝ => (r, w)) (x := s) c (by fun_prop)
    exact ((continuousAt_id.pow 5).mul ((go (Yt_j w hs)).sub (go (Xt_j w hs)))).continuousWithinAt
  have dn' : NN'.Countable := NN_co
  have b : ∀ ε, 0 < ε → ε ≤ r → |f r - f ε| ≤ 150 * r ^ 6 * (r - ε) := fun ε e0 er => by
    refine bd_off (f' := fun s => -(s ^ 6 * (4 * Fs w s 2 * th w (s ^ 2) / qa s + Yt w s (Fs w s) * qd s / s + Gg w s (Fs w s)))) dn' er (cf.mono fun x hx => e0.trans_le hx.1) fun s hs n => ?_
    have s0 : 0 < s := e0.trans hs.1
    have n' : s ^ 2 ∉ Zs := n
    have d := fun i => Fs_d w s0 n' i
    refine ⟨((hasDerivAt_pow 5 s).fun_mul ((Yt_d w.2 s0 d).fun_sub (Xt_d w.2 s0 n' d))).congr_deriv ?_, ?_⟩
    · have := q0 s0; push_cast; field_simp; ring
    · have E := E0 s0
      have a1 : |4 * Fs w s 2 * th w (s ^ 2) / qa s| ≤ 1 := by
        rw [abs_div, abs_of_pos (by linarith [qa_b s0] : 0 < qa s)]; refine (div_le_self (abs_nonneg _) (qa_b s0)).trans ?_
        rw [abs_mul, abs_mul, show |(4 : ℝ)| = 4 by norm_num]
        have x1 := (z_2 w s0).trans (c := 1 / 500) (by linarith [E1p s0 3]); have x2 := (th_E s0 w.2).trans (c := 1) (by linarith [E1p s0 8])
        calc 4 * |Fs w s 2| * |th w (s ^ 2)| ≤ 4 * (1 / 500) * 1 := by gcongr
          _ ≤ 1 := by norm_num
      have a2 : |Yt w s (Fs w s) * qd s / s| ≤ 1 := by
        rw [abs_div, abs_of_pos s0, div_le_iff₀ s0, abs_mul]
        have x1 := (z_Yt w s0).trans (c := 136) (by linarith [E1p s0 3])
        have x2 : |qd s| ≤ 1761 / 100000000 * s := (qd_b s0).trans (by have := mul_le_mul_of_nonneg_left (E1p s0 3) s0.le; linarith)
        calc |Yt w s (Fs w s)| * |qd s| ≤ 136 * (1761 / 100000000 * s) := by gcongr
          _ ≤ 1 * s := by nlinarith
      have a3 := (z_G w s0).trans (c := 140) (by linarith [E1p s0 3])
      rw [abs_neg, abs_mul, abs_of_pos (by positivity : 0 < s ^ 6), mul_comm (150 : ℝ)]
      have : |4 * Fs w s 2 * th w (s ^ 2) / qa s + Yt w s (Fs w s) * qd s / s + Gg w s (Fs w s)| ≤ 150 := by rw [abs_le] at *; constructor <;> linarith [a1.1, a1.2, a2.1, a2.2, a3.1, a3.2]
      exact mul_le_mul (pow_le_pow_left₀ s0.le hs.2.le 6) this (abs_nonneg _) (by positivity)
  -- nothing stands in the middle itself
  have sm : ∀ ε, 0 < ε → |f ε| ≤ 900 * ε ^ 5 := fun ε e0 => by
    have x1 := (z_Yt w e0).trans (c := 136) (by linarith [E1p e0 3])
    have x2 := (z_al w e0).trans (c := 580) (by linarith [E1p e0 2]); have x3 := (z_2 w e0).trans (c := 1) (by linarith [E1p e0 3])
    have : Xt w ε (Fs w ε) = al w ε (Fs w ε) - Fs w ε 2 := by unfold al; ring
    rw [hf]; simp only; rw [abs_mul, abs_of_pos (by positivity : 0 < ε ^ 5), this, mul_comm]
    gcongr; rw [abs_le] at *; constructor <;> linarith [x1.1, x1.2, x2.1, x2.2, x3.1, x3.2]
  have T : Tendsto (fun ε : ℝ => 150 * r ^ 6 * (r - ε) + 900 * ε ^ 5) (𝓝[>] 0) (𝓝 (150 * r ^ 6 * r)) := by
    have : Continuous fun ε : ℝ => 150 * r ^ 6 * (r - ε) + 900 * ε ^ 5 := by fun_prop
    have := this.tendsto 0; simp only [sub_zero, ne_eq, OfNat.ofNat_ne_zero, not_false_eq_true, zero_pow, mul_zero, add_zero] at this
    exact this.mono_left nhdsWithin_le_nhds
  have k : |f r| ≤ 150 * r ^ 6 * r := by
    refine ge_of_tendsto T ?_
    filter_upwards [Ioc_mem_nhdsGT h] with ε he
    have x1 := b ε he.1 he.2; have x2 := sm ε he.1
    rw [abs_le] at *; constructor <;> linarith [x1.1, x1.2, x2.1, x2.2]
  rw [hf] at k; simp only at k; rw [abs_mul, abs_of_pos (by positivity : 0 < r ^ 5)] at k
  refine le_of_mul_le_mul_left ?_ (by positivity : 0 < r ^ 5)
  linarith [show 150 * r ^ 6 * r = r ^ 5 * (150 * r ^ 2) by ring]
/-- the six at all distances -/
lemma z_k : |ka' w r (Fs w r)| ≤ 3000 * Er r ^ 4 := by
  have E := E0 h
  rcases le_total r 1 with q | q
  · have e2 : 1 / 2 ≤ Er r := by unfold Er; rw [div_le_div_iff₀ (by norm_num) (by linarith)]; linarith
    have e4 : (1 / 2) ^ 4 ≤ Er r ^ 4 := pow_le_pow_left₀ (by norm_num) e2 4
    have k : ka' w r (Fs w r) = (Yt w r (Fs w r) - Xt w r (Fs w r)) / r ^ 2 + Fs w r 3 / r ^ 7 := by rw [XY h]; field_simp; ring
    have a1 : |(Yt w r (Fs w r) - Xt w r (Fs w r)) / r ^ 2| ≤ 150 := by rw [abs_div, abs_of_pos (by positivity : 0 < r ^ 2), div_le_iff₀ (by positivity)]; exact midD w h
    have a2 : |Fs w r 3 / r ^ 7| ≤ 1 / 100 := by rw [abs_div, abs_of_pos (by positivity : 0 < r ^ 7), div_le_iff₀ (by positivity)]; exact mid3 w h
    rw [k]; refine (abs_add_le _ _).trans ?_; norm_num at e4; linarith
  · have e2 : 1 ≤ 2 * Er r * r := by unfold Er; rw [show 2 * (1 / (1 + r)) * r = (2 * r) / (1 + r) by ring, le_div_iff₀ (by positivity)]; linarith
    unfold ka'; rw [abs_div, abs_of_pos (by positivity : 0 < r ^ 2), div_le_iff₀ (by positivity)]
    have a := z_al w h; have b := z_ta w h; have : Er r ^ 3 ≤ Er r ^ 2 := pow_le_pow_of_le_one E.le (E1 h) (by norm_num)
    have k : |ta w r (Fs w r) - al w r (Fs w r)| ≤ 718 * Er r ^ 2 := (abs_sub _ _).trans (by linarith)
    have s : 1 ≤ (2 * Er r * r) ^ 2 := one_le_pow₀ e2
    have : 0 < Er r ^ 2 := by positivity
    nlinarith
lemma z_B : |Fs w r 3 / (2 * r ^ 7)| ≤ 1 * Er r ^ 5 := by
  have E := E0 h
  rw [abs_div, abs_of_pos (by positivity : 0 < 2 * r ^ 7), div_le_iff₀ (by positivity)]
  rcases le_total r 1 with q | q
  · have e2 : 1 / 2 ≤ Er r := by unfold Er; rw [div_le_div_iff₀ (by norm_num) (by linarith)]; linarith
    have e4 : (1 / 2) ^ 5 ≤ Er r ^ 5 := pow_le_pow_left₀ (by norm_num) e2 5
    have := mid3 w h; have : 0 < r ^ 7 := by positivity
    norm_num at e4; nlinarith
  · have e2 : 1 ≤ 2 * Er r * r := by unfold Er; rw [show 2 * (1 / (1 + r)) * r = (2 * r) / (1 + r) by ring, le_div_iff₀ (by positivity)]; linarith
    have := z_3 w h; have p : 0 < r ^ 6 * Er r ^ 4 := by positivity
    calc _ ≤ 1 / 500 * (r ^ 6 * Er r ^ 4) * 1 := by linarith
      _ ≤ 1 * (r ^ 6 * Er r ^ 4) * (2 * Er r * r) := by gcongr; norm_num
      _ = _ := by ring
end
/-- how fast the six fall far away -/
def pw : Fin 6 → ℕ := ![2, 4, 3, 5, 5, 6]
theorem Vv_b {u : ℝ} (h : 0 < u) (i : Fin 6) : ‖Vv u i‖ ≤ 3000 * Er √u ^ pw i := by
  have s := Real.sqrt_pos.2 h; have E := E0 s
  refine (ContinuousMap.norm_le _ (by positivity)).2 fun w => ?_
  rw [Vv_e h, Real.norm_eq_abs]
  fin_cases i
  · exact (z_al w s).trans (by change _ ≤ 3000 * Er √u ^ 2; gcongr; norm_num)
  · exact z_k w s
  · exact (z_2 w s).trans (by change _ ≤ 3000 * Er √u ^ 3; gcongr; norm_num)
  · exact (z_B w s).trans (by change _ ≤ 3000 * Er √u ^ 5; gcongr; norm_num)
  · exact (z_5 w s).trans (by change _ ≤ 3000 * Er √u ^ 5; gcongr; norm_num)
  · exact (z_4 w s).trans (by change _ ≤ 3000 * Er √u ^ 6; gcongr; norm_num)
lemma Gv_b {u : ℝ} (h : 0 < u) : ‖Gv u (Vv u)‖ ≤ 140 * Er √u ^ 3 := by
  have s := Real.sqrt_pos.2 h; have E := E0 s
  refine (ContinuousMap.norm_le _ (by positivity)).2 fun w => ?_
  rw [Gv_e h, Real.norm_eq_abs]; exact z_G w s
end LCC17
