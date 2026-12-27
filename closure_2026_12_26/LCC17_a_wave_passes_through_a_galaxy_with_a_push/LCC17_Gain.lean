import LCC17_Part
/-! Far from the middle the swings run apart in place too: the sum over w falls one power of the distance faster. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC17
open LCC1 LCC2 LCC3 LCC16
open LCC14 hiding sl rate
noncomputable def SX (X : ℝ) : Al := ⟨fun w => Real.sin (w * X), by fun_prop⟩
noncomputable def CX (X : ℝ) : Al := ⟨fun w => Real.cos (w * X), by fun_prop⟩
lemma waves {M X : ℝ} {A B : Al} (hA : Ev M A) (hB : Ev M B) (hX : 0 < X) : |sw (A * SX X + B * CX X)| ≤ 10 * M / X := by
  have a := apart hA hX (-(Real.pi / 2)); have b := apart hB hX 0
  have e1 : sw (A * SX X) = ∫ q in (1 : ℝ)..2, A (projIcc 1 2 l12 q) * Real.cos (X * q + -(Real.pi / 2)) := by
    rw [sw_e]; refine intervalIntegral.integral_congr fun q hq => ?_
    rw [uIcc_of_le l12] at hq
    change A _ * Real.sin ((projIcc 1 2 l12 q : ℝ) * X) = A _ * _
    rw [pr_w q hq, ← sub_eq_add_neg, Real.cos_sub_pi_div_two, mul_comm X q]
  have e2 : sw (B * CX X) = ∫ q in (1 : ℝ)..2, B (projIcc 1 2 l12 q) * Real.cos (X * q + 0) := by
    rw [sw_e]; refine intervalIntegral.integral_congr fun q hq => ?_
    rw [uIcc_of_le l12] at hq
    change B _ * Real.cos ((projIcc 1 2 l12 q : ℝ) * X) = B _ * _
    rw [pr_w q hq, add_zero, mul_comm X q]
  rw [map_add, e1, e2]; refine (abs_add_le _ _).trans ((add_le_add a b).trans (le_of_eq (by ring)))
/-! ### amplitudes -/
noncomputable def a1 (X : ℝ) : Al := (3 * (X ^ 2)⁻¹) • (Wi * Wi) - 1
noncomputable def a2 (X : ℝ) : Al := (3 * X⁻¹) • Wi
noncomputable def b1 (X : ℝ) : Al := (-6 * (X ^ 3)⁻¹) • (Wi * Wi * Wi) + (3 * X⁻¹) • Wi
noncomputable def b2 (X : ℝ) : Al := (6 * (X ^ 2)⁻¹) • (Wi * Wi) - 1
section
variable {X : ℝ} (hX : 1 ≤ X)
include hX
lemma iX (n : ℕ) : 0 < (X ^ n)⁻¹ ∧ (X ^ n)⁻¹ ≤ 1 := ⟨by positivity, inv_le_one_of_one_le₀ (one_le_pow₀ hX)⟩
lemma ev_a1 : Ev 7 (a1 X) := by
  have p := iX hX 2
  exact (((ev_i.mul ev_i).smul (k := 3) (by rw [abs_of_pos (by linarith)]; linarith)).sub .one).mono (by norm_num)
lemma ev_a2 : Ev 3 (a2 X) := by
  have p := iX hX 1; rw [pow_one] at p
  exact (ev_i.smul (k := 3) (by rw [abs_of_pos (by linarith)]; linarith)).mono (by norm_num)
lemma ev_b1 : Ev 27 (b1 X) := by
  have p := iX hX 1; rw [pow_one] at p; have q := iX hX 3
  exact ((((ev_i.mul ev_i).mul ev_i).smul (k := 6) (by rw [abs_mul, abs_of_pos q.1]; norm_num; linarith)).add (ev_i.smul (k := 3) (by rw [abs_of_pos (by linarith)]; linarith))).mono (by norm_num)
lemma ev_b2 : Ev 13 (b2 X) := by
  have p := iX hX 2
  exact (((ev_i.mul ev_i).smul (k := 6) (by rw [abs_of_pos (by linarith)]; linarith)).sub .one).mono (by norm_num)
end
noncomputable def hpA (r : ℝ) : Al := (Fw 0 r * a1 (xx r) + Fw 1 r * a2 (xx r)) * SX (xx r) + (Fw 1 r * a1 (xx r) - Fw 0 r * a2 (xx r)) * CX (xx r)
noncomputable def hzA (r : ℝ) : Al := (Wa * (Fw 0 r * b1 (xx r) - Fw 1 r * b2 (xx r))) * SX (xx r) + (Wa * (Fw 0 r * b2 (xx r) + Fw 1 r * b1 (xx r))) * CX (xx r)
section
variable {r : ℝ} (h : 1 ≤ r)
include h
lemma x1 : 1 ≤ xx r := h.trans (xx_b (by linarith)).1
lemma hpA_e (w : Iw) : hpA r w = hp w r (Fs w r) := by
  have r0 : 0 < r := by linarith
  have X := x1 h; have w1 := w.2.1
  change (Fw 0 r w * ((3 * (xx r ^ 2)⁻¹) * ((w : ℝ)⁻¹ * (w : ℝ)⁻¹) - 1) + Fw 1 r w * (3 * (xx r)⁻¹ * (w : ℝ)⁻¹)) * Real.sin (w * xx r) + (Fw 1 r w * ((3 * (xx r ^ 2)⁻¹) * ((w : ℝ)⁻¹ * (w : ℝ)⁻¹) - 1) - Fw 0 r w * (3 * (xx r)⁻¹ * (w : ℝ)⁻¹)) * Real.cos (w * xx r) = _
  rw [Fw_e r0, Fw_e r0]; unfold hp Sz Cz
  have w0 : (w : ℝ) ≠ 0 := by linarith
  have X0 : xx r ≠ 0 := by linarith
  field_simp; ring
lemma hzA_e (w : Iw) : hzA r w = hz w r (Fs w r) := by
  have r0 : 0 < r := by linarith
  have X := x1 h; have w1 := w.2.1
  change ((w : ℝ) * (Fw 0 r w * ((-6 * (xx r ^ 3)⁻¹) * ((w : ℝ)⁻¹ * (w : ℝ)⁻¹ * (w : ℝ)⁻¹) + 3 * (xx r)⁻¹ * (w : ℝ)⁻¹) - Fw 1 r w * ((6 * (xx r ^ 2)⁻¹) * ((w : ℝ)⁻¹ * (w : ℝ)⁻¹) - 1))) * Real.sin (w * xx r)
    + ((w : ℝ) * (Fw 0 r w * ((6 * (xx r ^ 2)⁻¹) * ((w : ℝ)⁻¹ * (w : ℝ)⁻¹) - 1) + Fw 1 r w * ((-6 * (xx r ^ 3)⁻¹) * ((w : ℝ)⁻¹ * (w : ℝ)⁻¹ * (w : ℝ)⁻¹) + 3 * (xx r)⁻¹ * (w : ℝ)⁻¹))) * Real.cos (w * xx r) = _
  rw [Fw_e r0, Fw_e r0]; unfold hz Sd Cd
  have w0 : (w : ℝ) ≠ 0 := by linarith
  have X0 : xx r ≠ 0 := by linarith
  field_simp; ring
lemma ev_f0 : Ev 6 (Fw 0 r) := (ev_F (by linarith) 0).mono (by change 6 * (1 : ℝ) ≤ 6; norm_num)
lemma ev_f1 : Ev 12 (Fw 1 r) := (ev_F (by linarith) 1).mono (by
  have r0 : 0 < r := by linarith
  have E := E0 r0
  change 6 * (2 * (r ^ 5 * Er r ^ 5)) ≤ 12
  have : (r * Er r) ^ 5 ≤ 1 := pow_le_one₀ (by positivity) (by have := rE1 r0; linarith)
  rw [mul_pow] at this; linarith)
variable {M : ℝ} {g : Al} (hg : Ev M g)
include hg
lemma g_hp : |sw (g * hpA r)| ≤ 4080 * M / r := by
  have r0 : 0 < r := by linarith
  have X := x1 h; have M0 := hg.nn
  have A : Ev (408 * M) (g * (Fw 0 r * a1 (xx r) + Fw 1 r * a2 (xx r))) := (hg.mul (((ev_f0 h).mul (ev_a1 X)).add ((ev_f1 h).mul (ev_a2 X)))).mono (by linarith)
  have B : Ev (408 * M) (g * (Fw 1 r * a1 (xx r) - Fw 0 r * a2 (xx r))) := (hg.mul (((ev_f1 h).mul (ev_a1 X)).sub ((ev_f0 h).mul (ev_a2 X)))).mono (by linarith)
  have k := waves A B (by linarith : 0 < xx r)
  have e : g * hpA r = g * (Fw 0 r * a1 (xx r) + Fw 1 r * a2 (xx r)) * SX (xx r) + g * (Fw 1 r * a1 (xx r) - Fw 0 r * a2 (xx r)) * CX (xx r) := by unfold hpA; ring
  rw [e]; refine k.trans ?_
  rw [show 10 * (408 * M) = 4080 * M by ring]; exact div_le_div_of_nonneg_left (by positivity) r0 (xx_b r0).1
lemma g_hz : |sw (g * hzA r)| ≤ 64320 * M / r := by
  have r0 : 0 < r := by linarith
  have X := x1 h; have M0 := hg.nn
  have A : Ev (6432 * M) (g * (Wa * (Fw 0 r * b1 (xx r) - Fw 1 r * b2 (xx r)))) := (hg.mul (Ev.wa.mul (((ev_f0 h).mul (ev_b1 X)).sub ((ev_f1 h).mul (ev_b2 X))))).mono (by linarith)
  have B : Ev (6432 * M) (g * (Wa * (Fw 0 r * b2 (xx r) + Fw 1 r * b1 (xx r)))) := (hg.mul (Ev.wa.mul (((ev_f0 h).mul (ev_b2 X)).add ((ev_f1 h).mul (ev_b1 X))))).mono (by linarith)
  have k := waves A B (by linarith : 0 < xx r)
  have e : g * hzA r = g * (Wa * (Fw 0 r * b1 (xx r) - Fw 1 r * b2 (xx r))) * SX (xx r) + g * (Wa * (Fw 0 r * b2 (xx r) + Fw 1 r * b1 (xx r))) * CX (xx r) := by unfold hzA; ring
  rw [e]; refine k.trans ?_
  rw [show 10 * (6432 * M) = 64320 * M by ring]; exact div_le_div_of_nonneg_left (by positivity) r0 (xx_b r0).1
end
lemma r_E {r : ℝ} (h : 1 ≤ r) : 1 / r ≤ 2 * Er r := by unfold Er; rw [mul_one_div, div_le_div_iff₀ (by linarith) (by linarith)]; linarith
section
variable {u M : ℝ} {g : Al} (h : 0 < u) (hg : Ev M g)
include h hg
/-- THE SHEAR ALONG THE AXIS: a fourth power, where each swing has a third -/
theorem gain_Y : |sw (g * Yv u (Vv u))| ≤ 200000 * M * Er √u ^ 4 := by
  have s := Real.sqrt_pos.2 h; have E := E0 s; have M0 := hg.nn
  set r := √u with hr
  rcases le_total r 1 with q | q
  · have e2 : 1 ≤ 2 * Er r := by unfold Er; rw [mul_one_div, le_div_iff₀ (by linarith)]; linarith
    have k : Ev (2 * (M * (544 * Er r ^ 2))) (g * Yv u (Vv u)) := hg.mul (ev_y h)
    refine k.sw.trans ?_
    have : Er r ^ 2 ≤ 4 * Er r ^ 4 := by nlinarith [pow_pos E 2, mul_le_mul e2 e2 zero_le_one (by linarith)]
    nlinarith [mul_nonneg M0 (pow_pos E 4).le]
  · have qa1 := qa_b s; have R := R_b s
    have e : g * Yv u (Vv u) = (2 / (qa r * r ^ 4)) • (Rr r • (g * hpA r) + Er r • (g * (Fw 5 r * (Wi * Wi)))) := by
      ext w; rw [ContinuousMap.mul_apply, Yv_e h w]
      change _ = 2 / (qa r * r ^ 4) * (Rr r * (g w * hpA r w) + Er r * (g w * (Fw 5 r w * ((w : ℝ)⁻¹ * (w : ℝ)⁻¹))))
      rw [hpA_e q, Fw_e s]; unfold Yt PP; rw [sq, mul_inv]; ring
    have k1 := g_hp q hg
    have k2 : |sw (g * (Fw 5 r * (Wi * Wi)))| ≤ M := by
      have p5 : Ev 1 (Fw 5 r) := (ev_F s 5).mono (by
        change 6 * (1 / 4000 * (r ^ 5 * Er r ^ 5)) ≤ 1
        have : (r * Er r) ^ 5 ≤ 1 := pow_le_one₀ (by positivity) (by have := rE1 s; linarith)
        rw [mul_pow] at this; linarith)
      have p6 : Ev (24 / 4000) (Fw 5 r * (Wi * Wi)) := ((ev_F s 5).mul (ev_i.mul ev_i)).mono (by
        change 2 * (6 * (1 / 4000 * (r ^ 5 * Er r ^ 5)) * (2 * (1 * 1))) ≤ _
        have : (r * Er r) ^ 5 ≤ 1 := pow_le_one₀ (by positivity) (by have := rE1 s; linarith)
        rw [mul_pow] at this; linarith)
      exact (hg.mul p6).sw.trans (by linarith)
    rw [e, map_smul, map_add, map_smul, map_smul, smul_eq_mul, smul_eq_mul, smul_eq_mul, abs_mul]
    have i4 : (1 / r) ^ 4 ≤ (2 * Er r) ^ 4 := pow_le_pow_left₀ (by positivity) (r_E q) 4
    have a1 : |2 / (qa r * r ^ 4)| ≤ 2 * (1 / r) ^ 4 := by
      rw [abs_of_pos (by positivity), div_pow, one_pow, mul_one_div]
      exact div_le_div_of_nonneg_left zero_le_two (by positivity) (le_mul_of_one_le_left (by positivity) qa1)
    have a2 : |Rr r * sw (g * hpA r) + Er r * sw (g * (Fw 5 r * (Wi * Wi)))| ≤ 4090 * M := by
      refine (abs_add_le _ _).trans ?_
      rw [abs_mul, abs_mul, abs_of_pos (s.trans_le R.1), abs_of_pos E]
      have x1 : Rr r * |sw (g * hpA r)| ≤ 1001 / 1000 * r * (4080 * M / r) := mul_le_mul R.2 k1 (abs_nonneg _) (by positivity)
      have x2 : Er r * |sw (g * (Fw 5 r * (Wi * Wi)))| ≤ 1 * M := mul_le_mul (E1 s) k2 (abs_nonneg _) zero_le_one
      rw [show 1001 / 1000 * r * (4080 * M / r) = 1001 / 1000 * 4080 * M by field_simp] at x1; linarith
    calc _ ≤ 2 * (1 / r) ^ 4 * (4090 * M) := mul_le_mul a1 a2 (abs_nonneg _) (by positivity)
      _ ≤ 2 * (2 * Er r) ^ 4 * (4090 * M) := by gcongr
      _ ≤ _ := by
        have : 0 ≤ M * Er r ^ 4 := by positivity
        nlinarith
/-- THE SHAPE: a third power, where each swing has a second -/
theorem gain_0 : |sw (g * Vv u 0)| ≤ 400000 * M * Er √u ^ 3 := by
  have s := Real.sqrt_pos.2 h; have E := E0 s; have M0 := hg.nn
  have k3 : |sw (g * Vv u 2)| ≤ M * Er √u ^ 3 := (hg.mul (ev_2 h)).sw.trans (by
    have : 0 ≤ M * Er √u ^ 3 := by positivity
    linarith)
  set r := √u with hr
  rcases le_total r 1 with q | q
  · have e2 : 1 ≤ 2 * Er r := by unfold Er; rw [mul_one_div, le_div_iff₀ (by linarith)]; linarith
    have k : Ev (2 * (M * (2320 * Er r))) (g * Vv u 0) := hg.mul (ev_0 h)
    refine k.sw.trans ?_
    have : Er r ≤ 4 * Er r ^ 3 := by nlinarith [mul_le_mul e2 e2 zero_le_one (by linarith)]
    nlinarith [mul_nonneg M0 (pow_pos E 3).le]
  · have R := R_b s; have v := vw s
    have e : g * Vv u 0 = (1 / (2 * Rr r * r)) • (g * hzA r + (vv r * ww r) • (g * hpA r)) + g * Vv u 2 := by
      ext w; rw [ContinuousMap.mul_apply, Vv_e h 0 w]
      change g w * al w r (Fs w r) = 1 / (2 * Rr r * r) * (g w * hzA r w + vv r * ww r * (g w * hpA r w)) + g w * Vv u 2 w
      rw [hpA_e q, hzA_e q, Vv_e h 2 w]; change _ = _ + g w * Fs w r 2; unfold al Xt; ring
    have k1 := g_hp q hg; have k2 := g_hz q hg
    rw [e, map_add, map_smul, map_add, map_smul, smul_eq_mul, smul_eq_mul]
    have i3 : (1 / r) ^ 3 ≤ (2 * Er r) ^ 3 := pow_le_pow_left₀ (by positivity) (r_E q) 3
    have a1 : |1 / (2 * Rr r * r)| ≤ 1 / (2 * r * r) := by
      have : 0 < Rr r := s.trans_le R.1
      rw [abs_of_pos (by positivity)]; exact div_le_div_of_nonneg_left zero_le_one (by positivity) (by gcongr; exact R.1)
    have a2 : |sw (g * hzA r) + vv r * ww r * sw (g * hpA r)| ≤ 68400 * M / r := by
      refine (abs_add_le _ _).trans ?_
      rw [abs_mul, abs_of_nonneg v.1]
      have x2 : vv r * ww r * |sw (g * hpA r)| ≤ 1 * (4080 * M / r) := mul_le_mul (v.2.trans (by rw [div_le_one s]; exact q)) k1 (abs_nonneg _) zero_le_one
      calc _ ≤ 64320 * M / r + 1 * (4080 * M / r) := add_le_add k2 x2
        _ = _ := by ring
    have a3 : |1 / (2 * Rr r * r) * (sw (g * hzA r) + vv r * ww r * sw (g * hpA r))| ≤ 34200 * M * (2 * Er r) ^ 3 := by
      rw [abs_mul]
      calc _ ≤ 1 / (2 * r * r) * (68400 * M / r) := mul_le_mul a1 a2 (abs_nonneg _) (by positivity)
        _ = 34200 * M * (1 / r) ^ 3 := by field_simp; ring
        _ ≤ _ := by gcongr
    refine (abs_add_le _ _).trans ((add_le_add a3 k3).trans ?_)
    have : 0 ≤ M * Er r ^ 3 := by positivity
    nlinarith
end
end LCC17
