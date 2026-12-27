import LCC17_Rows
/-! The six equations, term by term, and how large each term is. -/
open MeasureTheory Set Filter Topology
namespace LCC17
open LCC1 LCC2 LCC3 LCC16
open LCC14 hiding sl rate
section
variable (w r : ℝ) (F : Fin 6 → ℝ)
/-- the wave's one function of r, from the two swings of empty space; its slope by light's clock -/
noncomputable def hp : ℝ := F 0 * Sz (w * xx r) + F 1 * Cz (w * xx r)
noncomputable def hz : ℝ := w * (F 0 * Sd (w * xx r) + F 1 * Cd (w * xx r))
noncomputable def Rr (r : ℝ) : ℝ := r * ff (r ^ 2) ^ 2
noncomputable def qa (r : ℝ) : ℝ := ff (r ^ 2) ^ 7 / nn (r ^ 2)
noncomputable def ea (r : ℝ) : ℝ := nn (r ^ 2) * ff (r ^ 2)
noncomputable def PP : ℝ := Rr r * hp w r F + F 5 * Er r * (w ^ 2)⁻¹
/-- how the shape is sheared: along the third axis (Yt), across (Xt) -/
noncomputable def Yt : ℝ := 2 / (qa r * r ^ 4) * PP w r F
noncomputable def Xt : ℝ := 1 / (2 * Rr r * r) * (hz w r F + vv r * ww r * hp w r F)
/-- the shape -/
noncomputable def ta : ℝ := Yt w r F + (F 2 + F 3 / r ^ 5)
noncomputable def al : ℝ := Xt w r F + F 2
noncomputable def Om : ℝ := F 4 + -8 * m1 (r ^ 2) * ta w r F
noncomputable def s1 : ℝ := vv r / Rr r * (2 * r ^ 5 * F 2 * th w (r ^ 2) + (r ^ 4 * Er r * Om w r F + -(F 5 * Er r ^ 2)) * (w ^ 2)⁻¹)
noncomputable def e2 : ℝ := 2 * F 5 * Er r / (qa r * r ^ 4) * (w ^ 2)⁻¹ + (F 5 * Er r / (2 * ea r * r ^ 3) - r ^ 2 * F 4 / (8 * ea r)) + r ^ 2 * m0 (r ^ 2) / ea r * ta w r F
noncomputable def f2 : ℝ := pot r * hp w r F + (2 * Rr r * vv r * e2 w r F + vv r * ww r * s1 w r F)
noncomputable def qd (r : ℝ) : ℝ := -(r * psi (r ^ 2) * (7 / ff (r ^ 2) + 1 / nn (r ^ 2)))
/-- how fast the six change with r -/
noncomputable def dd : Fin 6 → ℝ :=
  ![1 / vv r * (s1 w r F * Cd (w * xx r) + Cz (w * xx r) * f2 w r F * w⁻¹),
    -(1 / vv r) * (Sz (w * xx r) * f2 w r F * w⁻¹ + s1 w r F * Sd (w * xx r)),
    F 3 / r ^ 6,
    r ^ 5 * qd r * Yt w r F + 4 * r ^ 6 * F 2 / qa r * th w (r ^ 2),
    2 * r * (-4 * de (r ^ 2) * al w r F + 8 * m0d (r ^ 2) * ta w r F + 16 * (m1 (r ^ 2) / r ^ 2) * (al w r F + -1 * ta w r F) + 4 * F 2 * (w ^ 2 * th w (r ^ 2))),
    r ^ 4 * Om w r F]
end
/-- how large the six may be -/
noncomputable def pp6 (i : Fin 6) (r : ℝ) : ℝ := ![1, 2 * (r ^ 5 * Er r ^ 5), 1 / 1000 * Er r ^ 3, 1 / 1000 * (r ^ 6 * Er r ^ 4), 1 / 4000 * Er r ^ 6, 1 / 4000 * (r ^ 5 * Er r ^ 5)] i
/-- how fast they may change -/
noncomputable def gg6 (i : Fin 6) (r : ℝ) : ℝ := ![45 / 100 * (Er r ^ 2 * √(Er r)), 12 / 10 * (r ^ 5 * Er r ^ 5) * (Er r ^ 2 * √(Er r)), 1 / 1000 * Er r ^ 4, 12 / 10000 * (r ^ 6 * Er r ^ 6), 5 / 10000 * Er r ^ 8, 27 / 100000 * (r ^ 4 * Er r ^ 6)] i
/-- how fast, over (1 + r), they may change apart when w changes -/
noncomputable def GG6 (i : Fin 6) (r : ℝ) : ℝ := ![45 / 100 * (Er r ^ 2 * √(Er r)), 12 / 10 * (r ^ 5 * Er r ^ 5) * (Er r ^ 2 * √(Er r)), 0, 12 / 10000 * (r ^ 6 * Er r ^ 6), 5 / 10000 * Er r ^ 8, 2 / 100000 * (r ^ 4 * Er r ^ 11)] i
section
variable {r c : ℝ} {F : Fin 6 → ℝ} (h : 0 < r) (c0 : 0 ≤ c) (hF : ∀ j, |F j| ≤ c * pp6 j r)
include h
lemma R_b : r ≤ Rr r ∧ Rr r ≤ 1001 / 1000 * r := by
  have a := ff_ge (r ^ 2); have b := ff_le (sq_nonneg r); unfold Rr
  constructor
  · have := one_le_pow₀ (n := 2) a; nlinarith
  · have := pow_le_pow_left₀ (by linarith) b 2; norm_num at this; nlinarith
lemma qa_b : 1 ≤ qa r := by unfold qa; rw [le_div_iff₀ (np r), one_mul]; exact (nn_le _).trans (one_le_pow₀ (ff_ge _))
lemma ea_b : 999 / 1000 ≤ ea r := by have a := ff_ge (r ^ 2); have b := nn_ge (sq_nonneg r); unfold ea; norm_num at b; nlinarith
lemma vR : 0 ≤ vv r / Rr r ∧ vv r / Rr r ≤ 1 / r := by
  have a := (R_b h).1; have v := vv0 r; have : 0 < Rr r := h.trans_le a
  exact ⟨by positivity, div_le_div₀ zero_le_one (vv1 r) h a⟩
lemma vw : 0 ≤ vv r * ww r ∧ vv r * ww r ≤ 1 / r := by
  obtain ⟨a, b⟩ := ww_b h; have v := vv0 r
  exact ⟨by positivity, (mul_le_mul (vv1 r) b a zero_le_one).trans (le_of_eq (one_mul _))⟩
lemma iv : 0 < 1 / vv r ∧ 1 / vv r ≤ 1001 / 1000 := by
  have := (iv_b r).2; rw [iv_v, ← one_div] at this; exact ⟨by have := vv0 r; positivity, this.trans (by norm_num)⟩
lemma qd_b : |qd r| ≤ 1761 / 100000000 * (r * Er r ^ 3) := by
  have a := psi_E h; have p := (psi_pos (r ^ 2)).le; have f := ff_ge (r ^ 2); have n := np r; have n1 := nn_ge (sq_nonneg r); have E := E0 h
  have k1 : 7 / ff (r ^ 2) ≤ 7 := div_le_self (by norm_num) f
  have k2 : 1 / nn (r ^ 2) ≤ 1001 / 1000 := by rw [div_le_iff₀ n]; norm_num at n1; linarith
  have f0 := fp r
  unfold qd; rw [abs_neg, abs_of_nonneg (by positivity)]
  calc r * psi (r ^ 2) * (7 / ff (r ^ 2) + 1 / nn (r ^ 2)) ≤ r * (22 / 10000000 * Er r ^ 3) * (7 + 1001 / 1000) := by gcongr
    _ = 22 / 10000000 * (7 + 1001 / 1000) * (r * Er r ^ 3) := by ring
    _ ≤ _ := by gcongr; norm_num
include c0 hF
lemma b_hp : Bd r (c * (33 * (r ^ 3 * Er r ^ 3))) fun w => hp w r F := by
  have E := E0 h
  refine ((((bS h).smul h (hF 0)).add h ((bC h).smul h (hF 1)))).mono (le_of_eq ?_)
  change c * 1 * _ + c * (2 * (r ^ 5 * Er r ^ 5)) * _ = _; field_simp; ring
lemma b_hz : Bd r (c * (544 * (r ^ 2 * Er r ^ 2))) fun w => hz w r F := by
  have E := E0 h
  refine ((bw h).mul h (((bS' h).smul h (hF 0)).add h ((bC' h).smul h (hF 1)))).mono (le_of_eq ?_)
  change 2 * (2 * (c * 1 * _ + c * (2 * (r ^ 5 * Er r ^ 5)) * _)) = _; field_simp; ring
lemma b_PP : Bd r (c * (34 * (r ^ 4 * Er r ^ 3))) fun w => PP w r F := by
  have E := E0 h; have R := R_b h
  have a : |F 5 * Er r| ≤ c * (1 / 4000 * (r ^ 5 * Er r ^ 5)) * Er r := by rw [abs_mul, abs_of_pos E]; exact mul_le_mul_of_nonneg_right (hF 5) E.le
  refine (((b_hp h c0 hF).smul h (k := 1001 / 1000 * r) (by rw [abs_of_nonneg (by linarith)]; exact R.2)).add h ((bwi2 h).smul h a)).mono ?_
  have m : r ^ 5 * Er r ^ 6 ≤ r ^ 4 * Er r ^ 3 := mn h 4 3 1 2
  calc _ = c * (1001 / 1000 * 33 * (r ^ 4 * Er r ^ 3) + 2 / 4000 * (r ^ 5 * Er r ^ 6)) := by ring
    _ ≤ c * (34 * (r ^ 4 * Er r ^ 3)) := by gcongr; have : 0 < r ^ 4 * Er r ^ 3 := by positivity
                                            linarith
lemma b_Yt : Bd r (c * (68 * Er r ^ 3)) fun w => Yt w r F := by
  have E := E0 h; have q := qa_b h
  refine ((b_PP h c0 hF).smul h (k := 2 / r ^ 4) ?_).mono (le_of_eq (by field_simp; ring))
  rw [abs_of_nonneg (by positivity)]; exact div_le_div_of_nonneg_left zero_le_two (by positivity) (le_mul_of_one_le_left (by positivity) q)
lemma b_Xt : Bd r (c * (289 * Er r ^ 2)) fun w => Xt w r F := by
  have E := E0 h; have R := (R_b h).1; have R0 := h.trans_le R; obtain ⟨a, b⟩ := vw h
  refine (((b_hz h c0 hF).add h ((b_hp h c0 hF).smul h (k := 1 / r) (by rw [abs_of_nonneg a]; exact b))).smul h (k := 1 / (2 * r * r)) ?_).mono ?_
  · rw [abs_of_nonneg (by positivity)]; exact div_le_div_of_nonneg_left zero_le_one (by positivity) (by gcongr)
  · have m : r ^ 2 * Er r ^ 3 ≤ r ^ 2 * Er r ^ 2 := mn h 2 2 0 1
    calc 1 / (2 * r * r) * (c * (544 * (r ^ 2 * Er r ^ 2)) + 1 / r * (c * (33 * (r ^ 3 * Er r ^ 3)))) = 1 / (2 * r * r) * (c * (544 * (r ^ 2 * Er r ^ 2) + 33 * (r ^ 2 * Er r ^ 3))) := by field_simp
      _ ≤ 1 / (2 * r * r) * (c * (544 * (r ^ 2 * Er r ^ 2) + 33 * (r ^ 2 * Er r ^ 2))) := by gcongr
      _ ≤ 1 / (2 * r * r) * (c * (578 * (r ^ 2 * Er r ^ 2))) := by have m0 : 0 < r ^ 2 * Er r ^ 2 := by positivity
                                                                   exact mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left (by linarith) c0) (by positivity)
      _ = _ := by field_simp; ring
lemma b_23 : |F 2 + F 3 / r ^ 5| ≤ c * (2 / 1000 * Er r ^ 3) := by
  have E := E0 h; have a := hF 2; have b := hF 3; change _ ≤ c * (1 / 1000 * Er r ^ 3) at a; change _ ≤ c * (1 / 1000 * (r ^ 6 * Er r ^ 4)) at b
  have b' : |F 3 / r ^ 5| ≤ c * (1 / 1000 * (r ^ 1 * Er r ^ 4)) := by
    rw [abs_div, abs_of_pos (by positivity : 0 < r ^ 5), div_le_iff₀ (by positivity)]; exact b.trans (le_of_eq (by ring))
  have m : r ^ 1 * Er r ^ 4 ≤ r ^ 0 * Er r ^ 3 := mn h 0 3 1 0
  refine (abs_add_le _ _).trans ((add_le_add a b').trans ?_)
  rw [← mul_add]; gcongr; rw [pow_zero, one_mul] at m; linarith
lemma b_ta : Bd r (c * (69 * Er r ^ 3)) fun w => ta w r F := by
  have E := E0 h; have : 0 < Er r ^ 3 := by positivity
  refine ((b_Yt h c0 hF).add h (.const (b_23 h c0 hF))).mono ?_
  rw [← mul_add]; gcongr; linarith
lemma b_al : Bd r (c * (290 * Er r ^ 2)) fun w => al w r F := by
  have E := E0 h; have m : r ^ 0 * Er r ^ 3 ≤ r ^ 0 * Er r ^ 2 := mn h 0 2 0 1
  refine ((b_Xt h c0 hF).add h (.const (hF 2))).mono ?_
  change c * _ + c * (1 / 1000 * Er r ^ 3) ≤ _
  rw [← mul_add]; gcongr; rw [pow_zero, one_mul, one_mul] at m; have : 0 < Er r ^ 2 := by positivity
  linarith
/-- the part of Om that depends on w -/
lemma b_m1 : Bd r (c * (17 / 1000000 * Er r ^ 11)) fun w => -8 * m1 (r ^ 2) * ta w r F := by
  have E := E0 h
  refine ((b_ta h c0 hF).smul h (k := 8 * (3 / 100000000 * Er r ^ 8)) (by rw [abs_mul]; norm_num only [abs_neg, Nat.abs_ofNat]; exact mul_le_mul_of_nonneg_left (m1_E h) (by norm_num))).mono ?_
  calc _ = c * (8 * 3 / 100000000 * 69 * Er r ^ 11) := by ring
    _ ≤ _ := by gcongr; norm_num
lemma b_Om : Bd r (c * (27 / 100000 * Er r ^ 6)) fun w => Om w r F := by
  have E := E0 h; have m : r ^ 0 * Er r ^ 11 ≤ r ^ 0 * Er r ^ 6 := mn h 0 6 0 5
  refine ((Bd.const (hF 4)).add h (b_m1 h c0 hF)).mono ?_
  change c * (1 / 4000 * Er r ^ 6) + _ ≤ _
  rw [← mul_add]; gcongr; rw [pow_zero, one_mul, one_mul] at m; have : 0 < Er r ^ 6 := by positivity
  linarith
lemma b_s1 : Bd r (c * (11 / 10000 * (r ^ 3 * Er r ^ 6))) fun w => s1 w r F := by
  have E := E0 h; obtain ⟨a, b⟩ := vR h
  have k1 : |2 * r ^ 5 * F 2| ≤ 2 * r ^ 5 * (c * (1 / 1000 * Er r ^ 3)) := by rw [abs_mul, abs_of_pos (by positivity : 0 < 2 * r ^ 5)]; exact mul_le_mul_of_nonneg_left (hF 2) (by positivity)
  have k2 : |r ^ 4 * Er r| ≤ r ^ 4 * Er r := by rw [abs_of_pos (by positivity)]
  have k3 : |-(F 5 * Er r ^ 2)| ≤ c * (1 / 4000 * (r ^ 5 * Er r ^ 5)) * Er r ^ 2 := by rw [abs_neg, abs_mul, abs_of_pos (by positivity : 0 < Er r ^ 2)]; exact mul_le_mul_of_nonneg_right (hF 5) (by positivity)
  refine ((((bt h).smul h k1).add h ((((b_Om h c0 hF).smul h k2).add h (.const k3)).mul h (bwi2 h))).smul h (k := 1 / r) (by rw [abs_of_nonneg a]; exact b)).mono ?_
  have m1 : r ^ 4 * Er r ^ 11 ≤ r ^ 3 * Er r ^ 6 := mn h 3 6 1 4
  have e : r ^ 4 * Er r ^ 7 + r ^ 3 * Er r ^ 7 = r ^ 3 * Er r ^ 6 := by have := rE1 h; linear_combination (r ^ 3 * Er r ^ 6) * this
  have m0 : 0 ≤ r ^ 4 * Er r ^ 7 := by positivity
  calc _ = c * (2 / 1000 * 3 / 100000000 * (r ^ 4 * Er r ^ 11) + 4 * (27 / 100000 * (r ^ 3 * Er r ^ 7) + 1 / 4000 * (r ^ 4 * Er r ^ 7))) := by field_simp; ring
    _ ≤ _ := by gcongr; have : 0 < r ^ 3 * Er r ^ 6 := by positivity
                linarith
lemma b_e2 : Bd r (c * (12 / 10000 * (r * Er r ^ 5))) fun w => e2 w r F := by
  have E := E0 h; have q := qa_b h; have e := ea_b h; have e0 : 0 < ea r := by linarith
  have k1 : |2 * F 5 * Er r / (qa r * r ^ 4)| ≤ c * (2 / 4000 * (r * Er r ^ 6)) := by
    rw [abs_div, abs_mul, abs_mul, abs_of_pos E, abs_two, abs_of_pos (by positivity : 0 < qa r * r ^ 4), div_le_iff₀ (by positivity)]
    calc 2 * |F 5| * Er r ≤ 2 * (c * (1 / 4000 * (r ^ 5 * Er r ^ 5))) * Er r := by gcongr; exact hF 5
      _ = c * (2 / 4000 * (r * Er r ^ 6)) * (1 * r ^ 4) := by ring
      _ ≤ _ := by gcongr
  have ie : 1 / ea r ≤ 1002 / 1000 := by rw [div_le_iff₀ e0]; linarith
  have k2 : |F 5 * Er r / (2 * ea r * r ^ 3)| ≤ c * (1002 / 8000000 * (r ^ 2 * Er r ^ 6)) := by
    rw [abs_div, abs_mul, abs_of_pos E, abs_of_pos (by positivity : 0 < 2 * ea r * r ^ 3)]
    calc |F 5| * Er r / (2 * ea r * r ^ 3) = |F 5| * Er r / (2 * r ^ 3) * (1 / ea r) := by field_simp
      _ ≤ c * (1 / 4000 * (r ^ 5 * Er r ^ 5)) * Er r / (2 * r ^ 3) * (1002 / 1000) := by gcongr; exact hF 5
      _ = _ := by field_simp; ring
  have k3 : |r ^ 2 * F 4 / (8 * ea r)| ≤ c * (1002 / 32000000 * (r ^ 2 * Er r ^ 6)) := by
    rw [abs_div, abs_mul, abs_of_pos (by positivity : 0 < r ^ 2), abs_of_pos (by positivity : 0 < 8 * ea r)]
    calc r ^ 2 * |F 4| / (8 * ea r) = r ^ 2 * |F 4| / 8 * (1 / ea r) := by field_simp
      _ ≤ r ^ 2 * (c * (1 / 4000 * Er r ^ 6)) / 8 * (1002 / 1000) := by gcongr; exact hF 4
      _ = _ := by ring
  have k4 : |r ^ 2 * m0 (r ^ 2) / ea r| ≤ r ^ 2 * (3 / 100000000 * Er r ^ 8) * (1002 / 1000) := by
    rw [abs_div, abs_mul, abs_of_pos (by positivity : 0 < r ^ 2), abs_of_pos e0]
    calc r ^ 2 * |m0 (r ^ 2)| / ea r = r ^ 2 * |m0 (r ^ 2)| * (1 / ea r) := by ring
      _ ≤ _ := by gcongr; exact m0_E h
  refine ((((bwi2 h).smul h k1).add h (.const ((abs_sub _ _).trans (add_le_add k2 k3)))).add h ((b_ta h c0 hF).smul h k4)).mono ?_
  have m1 : r * Er r ^ 6 ≤ r * Er r ^ 5 := by have := mn h 1 5 0 1; rwa [pow_one] at this
  have m2 : r ^ 2 * Er r ^ 6 ≤ r * Er r ^ 5 := by have := mn h 1 5 1 0; rwa [pow_one] at this
  have m3 : r ^ 2 * Er r ^ 11 ≤ r * Er r ^ 5 := by have := mn h 1 5 1 5; rwa [pow_one] at this
  calc _ = c * (4 / 4000 * (r * Er r ^ 6) + (1002 / 8000000 + 1002 / 32000000) * (r ^ 2 * Er r ^ 6) + 3 / 100000000 * (1002 / 1000) * 69 * (r ^ 2 * Er r ^ 11)) := by ring
    _ ≤ _ := by gcongr; have : 0 < r * Er r ^ 5 := by positivity
                linarith
lemma b_f2 : Bd r (c * (128 / 10000 * (r ^ 2 * Er r ^ 2) * (Er r ^ 2 * √(Er r)))) fun w => f2 w r F := by
  have E := E0 h; have R := R_b h; have R0 := h.trans_le R.1; have v := vv0 r; have q := sE0 h; have qE := sE_E h; obtain ⟨a, b⟩ := vw h
  refine (((b_hp h c0 hF).smul h (pot_E h)).add h (((b_e2 h c0 hF).smul h (k := 2 * (1001 / 1000 * r) * 1) ?_).add h ((b_s1 h c0 hF).smul h (k := 1 / r) (by rw [abs_of_nonneg a]; exact b)))).mono ?_
  · rw [abs_of_pos (by positivity)]; have := vv1 r; have := R.2; gcongr
  have n1 : r ^ 3 * Er r ^ 3 ≤ r ^ 2 * Er r ^ 2 := mn h 2 2 1 0
  have n2 : r ^ 2 * Er r ^ 5 ≤ r ^ 2 * Er r ^ 2 * (Er r ^ 2 * √(Er r)) := by calc r ^ 2 * Er r ^ 5 = r ^ 2 * Er r ^ 2 * (Er r ^ 2 * Er r) := by ring
                                                                            _ ≤ _ := by gcongr
  have n3 : r ^ 2 * Er r ^ 6 ≤ r ^ 2 * Er r ^ 5 := mn h 2 5 0 1
  have n0 : 0 ≤ r ^ 2 * Er r ^ 6 := by positivity
  calc _ = c * (28 / 100000 * 33 * (r ^ 3 * Er r ^ 3) * (Er r ^ 2 * √(Er r)) + (2 * (1001 / 1000) * (12 / 10000) * (r ^ 2 * Er r ^ 5) + 11 / 10000 * (r ^ 2 * Er r ^ 6))) := by field_simp
    _ ≤ c * (28 / 100000 * 33 * (r ^ 2 * Er r ^ 2) * (Er r ^ 2 * √(Er r)) + (2 * (1001 / 1000) * (12 / 10000) * (r ^ 2 * Er r ^ 5) + 11 / 10000 * (r ^ 2 * Er r ^ 5))) := by gcongr
    _ ≤ _ := by gcongr; have : 0 < r ^ 2 * Er r ^ 2 * (Er r ^ 2 * √(Er r)) := by positivity
                linarith
/-- the two rows of the swings, that of the fall of the drift, and that of what is not balanced -/
theorem row0 : Bd r (c * gg6 0 r) fun w => dd w r F 0 := by
  have E := E0 h; have q := sE0 h; have qE := sE_E h; obtain ⟨a, b⟩ := iv h
  refine (((((b_s1 h c0 hF).mul h (bC' h)).add h (((bC h).mul h (b_f2 h c0 hF)).mul h (bwi h)))).smul h (k := 1001 / 1000) (by rw [abs_of_pos a]; exact b)).mono ?_
  have : Er r ^ 3 ≤ Er r ^ 2 * √(Er r) := by rw [show Er r ^ 3 = Er r ^ 2 * Er r by ring]; gcongr
  calc _ = c * (1001 / 1000 * (2 * (11 / 10000) * 19 * Er r ^ 3 + 4 * 7 * (128 / 10000) * (Er r ^ 2 * √(Er r)))) := by field_simp; ring
    _ ≤ c * (45 / 100 * (Er r ^ 2 * √(Er r))) := by have m0 : 0 < Er r ^ 2 * √(Er r) := by positivity
                                                    exact mul_le_mul_of_nonneg_left (by linarith) c0
theorem row1 : Bd r (c * gg6 1 r) fun w => dd w r F 1 := by
  have E := E0 h; have q := sE0 h; have qE := sE_E h; obtain ⟨a, b⟩ := iv h
  refine (((((bS h).mul h (b_f2 h c0 hF)).mul h (bwi h)).add h ((b_s1 h c0 hF).mul h (bS' h))).smul h (k := 1001 / 1000) (by rw [abs_neg, abs_of_pos a]; exact b)).mono ?_
  have : Er r ^ 3 ≤ Er r ^ 2 * √(Er r) := by rw [show Er r ^ 3 = Er r ^ 2 * Er r by ring]; gcongr
  calc _ = c * (r ^ 5 * Er r ^ 5 * (1001 / 1000 * (2 * (11 / 10000) * 98 * Er r ^ 3 + 4 * 19 * (128 / 10000) * (Er r ^ 2 * √(Er r))))) := by ring
    _ ≤ c * (r ^ 5 * Er r ^ 5 * (12 / 10 * (Er r ^ 2 * √(Er r)))) := by have m0 : 0 < Er r ^ 2 * √(Er r) := by positivity
                                                                        exact mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left (by linarith) (by positivity)) c0
    _ = c * (12 / 10 * (r ^ 5 * Er r ^ 5) * (Er r ^ 2 * √(Er r))) := by ring
theorem row3 : Bd r (c * gg6 3 r) fun w => dd w r F 3 := by
  have E := E0 h; have q := qa_b h
  have k1 : |r ^ 5 * qd r| ≤ r ^ 5 * (1761 / 100000000 * (r * Er r ^ 3)) := by rw [abs_mul, abs_of_pos (by positivity : 0 < r ^ 5)]; exact mul_le_mul_of_nonneg_left (qd_b h) (by positivity)
  have k2 : |4 * r ^ 6 * F 2 / qa r| ≤ 4 * r ^ 6 * (c * (1 / 1000 * Er r ^ 3)) := by
    rw [abs_div, abs_of_pos (by linarith : 0 < qa r)]; refine (div_le_self (abs_nonneg _) q).trans ?_
    rw [abs_mul, abs_of_pos (by positivity : 0 < 4 * r ^ 6)]; exact mul_le_mul_of_nonneg_left (hF 2) (by positivity)
  refine (((b_Yt h c0 hF).smul h k1).add h ((bt h).smul h k2)).mono ?_
  have m : r ^ 6 * Er r ^ 11 ≤ r ^ 6 * Er r ^ 6 := mn h 6 6 0 5
  calc _ = c * (1761 / 100000000 * 68 * (r ^ 6 * Er r ^ 6) + 4 / 1000 * (3 / 100000000) * (r ^ 6 * Er r ^ 11)) := by ring
    _ ≤ c * (12 / 10000 * (r ^ 6 * Er r ^ 6)) := by have m0 : 0 < r ^ 6 * Er r ^ 6 := by positivity
                                                    exact mul_le_mul_of_nonneg_left (by linarith) c0
theorem row4 : Bd r (c * gg6 4 r) fun w => dd w r F 4 := by
  have E := E0 h
  have k1 : |-4 * de (r ^ 2)| ≤ 4 * (3 / 100000000 * Er r ^ 8) := by rw [abs_mul]; norm_num only [abs_neg, Nat.abs_ofNat]; exact mul_le_mul_of_nonneg_left (de_E h) (by norm_num)
  have k2 : |8 * m0d (r ^ 2)| ≤ 8 * (3 / 100000000 * Er r ^ 8) := by rw [abs_mul]; norm_num only [Nat.abs_ofNat]; exact mul_le_mul_of_nonneg_left (m0d_E h) (by norm_num)
  have k3 : |16 * (m1 (r ^ 2) / r ^ 2)| ≤ 16 * (3 / 100000000 * Er r ^ 8) := by rw [abs_mul]; norm_num only [Nat.abs_ofNat]; exact mul_le_mul_of_nonneg_left (m1u_E h) (by norm_num)
  have k4 : |4 * F 2| ≤ 4 * (c * (1 / 1000 * Er r ^ 3)) := by rw [abs_mul]; norm_num only [Nat.abs_ofNat]; exact mul_le_mul_of_nonneg_left (hF 2) (by norm_num)
  have m1' : |(-1 : ℝ)| ≤ 1 := by norm_num
  refine ((((((b_al h c0 hF).smul h k1).add h ((b_ta h c0 hF).smul h k2)).add h (((b_al h c0 hF).add h ((b_ta h c0 hF).smul h m1')).smul h k3)).add h (((bw2 h).mul h (bt h)).smul h k4)).smul h (k := 2 * r) (by rw [abs_of_pos (by positivity)])).mono ?_
  have n1 : r * Er r ^ 10 ≤ Er r ^ 8 := by have := mn h 0 8 1 1; rwa [pow_zero, one_mul, zero_add, pow_one] at this
  have n2 : r * Er r ^ 11 ≤ Er r ^ 8 := by have := mn h 0 8 1 2; rwa [pow_zero, one_mul, zero_add, pow_one] at this
  calc _ = c * (2 * (3 / 100000000) * ((4 * 290 + 16 * 290) * (r * Er r ^ 10) + (8 * 69 + 16 * 69 + 32 / 1000) * (r * Er r ^ 11))) := by ring
    _ ≤ c * (5 / 10000 * Er r ^ 8) := by have m0 : 0 < Er r ^ 8 := by positivity
                                         exact mul_le_mul_of_nonneg_left (by linarith) c0
omit c0 in
lemma row2 (w : ℝ) : |dd w r F 2| ≤ c * gg6 2 r := by
  have E := E0 h
  change |F 3 / r ^ 6| ≤ c * (1 / 1000 * Er r ^ 4)
  rw [abs_div, abs_of_pos (by positivity : 0 < r ^ 6), div_le_iff₀ (by positivity)]; exact (hF 3).trans (le_of_eq (by change c * (1 / 1000 * _) = _; ring))
theorem row5 : Bd r (c * gg6 5 r) fun w => dd w r F 5 := by
  refine ((b_Om h c0 hF).smul h (a := r ^ 4) (k := r ^ 4) (by rw [abs_of_pos (by positivity)])).mono (le_of_eq ?_)
  change _ = c * (27 / 100000 * (r ^ 4 * Er r ^ 6)); ring
theorem row5' : Bd r (c * GG6 5 r) fun w => dd w r F 5 - r ^ 4 * F 4 := by
  have E := E0 h
  refine (((b_m1 h c0 hF).smul h (a := r ^ 4) (k := r ^ 4) (by rw [abs_of_pos (by positivity)])).congr fun w => ?_).mono ?_
  · change r ^ 4 * (F 4 + _) - _ = _; ring
  · change _ ≤ c * (2 / 100000 * (r ^ 4 * Er r ^ 11))
    calc _ = c * (17 / 1000000 * (r ^ 4 * Er r ^ 11)) := by ring
      _ ≤ _ := mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_right (by norm_num) (by positivity)) c0
end
end LCC17
