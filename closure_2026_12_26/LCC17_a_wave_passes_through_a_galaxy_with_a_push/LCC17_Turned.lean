import LCC17_Ans
/-! From the six sums to the wave's own functions of r: how the shape, the drift and what is not balanced change with r. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC17
open LCC1 LCC2 LCC3 LCC16
open LCC14 hiding sl rate
section
variable {w r : ℝ} {F : ℝ → Fin 6 → ℝ} (hw : w ∈ Icc (1 : ℝ) 2) (h : 0 < r) (n : r ^ 2 ∉ Zs) (d : ∀ i, HasDerivAt (fun r => F r i) (dd w r (F r) i) r)
include hw h d
lemma hp_d : HasDerivAt (fun r => hp w r (F r)) ((hz w r (F r) - s1 w r (F r)) / vv r) r := by
  have S : HasDerivAt (fun r => Sz (w * xx r)) (Sd (w * xx r) * (w * (vv r)⁻¹)) r := HasDerivAt.comp (h₂ := Sz) (h := fun r : ℝ => w * xx r) r (Sz_d (lz hw h).1.ne') ((xx_d r).const_mul w)
  have C : HasDerivAt (fun r => Cz (w * xx r)) (Cd (w * xx r) * (w * (vv r)⁻¹)) r := HasDerivAt.comp (h₂ := Cz) (h := fun r : ℝ => w * xx r) r (Cz_d (lz hw h).1.ne') ((xx_d r).const_mul w)
  have W := wron (lz hw h).1.ne'
  have v0 := (vv0 r).ne'; have w0 : w ≠ 0 := by linarith [hw.1]
  refine (((d 0).fun_mul S).fun_add ((d 1).fun_mul C)).congr_deriv ?_
  change 1 / vv r * (s1 w r (F r) * Cd (w * xx r) + Cz (w * xx r) * f2 w r (F r) * w⁻¹) * Sz (w * xx r) + F r 0 * (Sd (w * xx r) * (w * (vv r)⁻¹)) + (-(1 / vv r) * (Sz (w * xx r) * f2 w r (F r) * w⁻¹ + s1 w r (F r) * Sd (w * xx r)) * Cz (w * xx r) + F r 1 * (Cd (w * xx r) * (w * (vv r)⁻¹))) = _
  unfold hz; generalize Sz (w * xx r) = S0 at *; generalize Sd (w * xx r) = S1 at *; generalize Cz (w * xx r) = C0 at *; generalize Cd (w * xx r) = C1 at *
  field_simp; linear_combination (w * s1 w r (F r)) * W
lemma hz_d : HasDerivAt (fun r => hz w r (F r)) ((f2 w r (F r) + (6 / xx r ^ 2 - w ^ 2) * hp w r (F r)) / vv r) r := by
  have z0 := (lz hw h).1.ne'
  have S : HasDerivAt (fun r => Sd (w * xx r)) ((6 / (w * xx r) ^ 2 - 1) * Sz (w * xx r) * (w * (vv r)⁻¹)) r := HasDerivAt.comp (h₂ := Sd) (h := fun r : ℝ => w * xx r) r (Sd_d z0) ((xx_d r).const_mul w)
  have C : HasDerivAt (fun r => Cd (w * xx r)) ((6 / (w * xx r) ^ 2 - 1) * Cz (w * xx r) * (w * (vv r)⁻¹)) r := HasDerivAt.comp (h₂ := Cd) (h := fun r : ℝ => w * xx r) r (Cd_d z0) ((xx_d r).const_mul w)
  have W := wron (lz hw h).1.ne'
  have v0 := (vv0 r).ne'; have w0 : w ≠ 0 := by linarith [hw.1]
  have x0 := (xx_p h).ne'
  refine ((((d 0).fun_mul S).fun_add ((d 1).fun_mul C)).const_mul w).congr_deriv ?_
  change w * (1 / vv r * (s1 w r (F r) * Cd (w * xx r) + Cz (w * xx r) * f2 w r (F r) * w⁻¹) * Sd (w * xx r) + F r 0 * ((6 / (w * xx r) ^ 2 - 1) * Sz (w * xx r) * (w * (vv r)⁻¹)) + (-(1 / vv r) * (Sz (w * xx r) * f2 w r (F r) * w⁻¹ + s1 w r (F r) * Sd (w * xx r)) * Cd (w * xx r) + F r 1 * ((6 / (w * xx r) ^ 2 - 1) * Cz (w * xx r) * (w * (vv r)⁻¹)))) = _
  unfold hp; generalize Sz (w * xx r) = S0 at *; generalize Sd (w * xx r) = S1 at *; generalize Cz (w * xx r) = C0 at *; generalize Cd (w * xx r) = C1 at *
  field_simp; linear_combination (-(xx r ^ 2 * f2 w r (F r))) * W
lemma Rr_d : HasDerivAt Rr (Rr r * ww r) r := by
  refine ((hasDerivAt_id' r).fun_mul ((fr_d r).fun_pow 2)).congr_deriv ?_
  have := (fp r).ne'; unfold Rr ww; field_simp; ring
lemma qa_d : HasDerivAt qa (qa r * qd r) r := by
  refine (((fr_d r).fun_pow 7).fun_div (nr_d r) (np r).ne').congr_deriv ?_
  have := (fp r).ne'; have := (np r).ne'; unfold qa qd; field_simp; ring
lemma PP_d : HasDerivAt (fun r => PP w r (F r)) (2 * r ^ 3 * qa r * Xt w r (F r) - 2 * r ^ 5 * F r 2 * th w (r ^ 2)) r := by
  have v0 := (vv0 r).ne'; have w0 : w ≠ 0 := by linarith [hw.1]
  have R0 : Rr r ≠ 0 := by have := (R_b h).1; linarith
  refine (((Rr_d hw h d).fun_mul (hp_d hw h d)).fun_add (((d 5).fun_mul (Er_d h.le)).mul_const (w ^ 2)⁻¹)).congr_deriv ?_
  change _ + (r ^ 4 * Om w r (F r) * Er r + _) * _ = _
  have q : 2 * r ^ 3 * qa r * Xt w r (F r) = Rr r / vv r * (hz w r (F r) + vv r * ww r * hp w r (F r)) := by
    unfold Xt qa Rr vv; have := (fp r).ne'; have := (np r).ne'; field_simp
  rw [q]; unfold s1; field_simp; ring
lemma Yt_d : HasDerivAt (fun r => Yt w r (F r)) (4 * Xt w r (F r) / r - 4 * r * F r 2 * th w (r ^ 2) / qa r - Yt w r (F r) * (qd r + 4 / r)) r := by
  have q0 : qa r ≠ 0 := by have := qa_b h; linarith
  refine (((hasDerivAt_const r (2 : ℝ)).fun_div ((qa_d hw h d).fun_mul (hasDerivAt_pow 4 r)) (mul_ne_zero q0 (by positivity))).fun_mul (PP_d hw h d)).congr_deriv ?_
  unfold Yt; push_cast; field_simp; ring
/-- what is not balanced in the galaxy, over 2 n f -/
noncomputable def Gg (w r : ℝ) (F : Fin 6 → ℝ) : ℝ := (-(w ^ 2 * qa r * Yt w r F / 2) + 2 * m0 (r ^ 2) * ta w r F - F 4 / 4 + F 5 / r ^ 5) / (2 * ea r)
omit hw h d in
lemma ww_e (h : 0 < r) (n : r ^ 2 ≠ rr) : HasDerivAt (fun r => vv r * ww r) (r * psi (r ^ 2) * (ff (r ^ 2) + 3 * nn (r ^ 2)) / ff (r ^ 2) ^ 4 * ww r + vv r * ww' r) r := (vv_d r).fun_mul (ww_d h n)
include n in
lemma Xt_d : HasDerivAt (fun r => Xt w r (F r)) ((Yt w r (F r) - Xt w r (F r)) / r + r * Gg w r (F r)) r := by
  have v0 := (vv0 r).ne'; have w0 : w ≠ 0 := by linarith [hw.1]
  have R0 : Rr r ≠ 0 := by have := (R_b h).1; linarith
  have x0 := (xx_p h).ne'
  have f0 := (fp r).ne'; have n0 := (np r).ne'
  have nr : r ^ 2 ≠ rr := offr n (sq_nonneg r)
  refine (((hasDerivAt_const r (1 : ℝ)).fun_div (((Rr_d hw h d).const_mul 2).fun_mul (hasDerivAt_id' r)) (mul_ne_zero (mul_ne_zero two_ne_zero R0) h.ne')).fun_mul ((hz_d hw h d).fun_add ((ww_e h nr).fun_mul (hp_d hw h d)))).congr_deriv ?_
  -- the slope of light's speed drops out
  have k : (f2 w r (F r) + (6 / xx r ^ 2 - w ^ 2) * hp w r (F r)) / vv r + ((r * psi (r ^ 2) * (ff (r ^ 2) + 3 * nn (r ^ 2)) / ff (r ^ 2) ^ 4 * ww r + vv r * ww' r) * hp w r (F r) + vv r * ww r * ((hz w r (F r) - s1 w r (F r)) / vv r))
      = 2 * Rr r * e2 w r (F r) + ww r * (hz w r (F r) + vv r * ww r * hp w r (F r)) + (4 * vv r / r ^ 2 - w ^ 2 / vv r) * hp w r (F r) := by
    unfold f2 pot; generalize ww' r = a1; generalize r * psi (r ^ 2) * (ff (r ^ 2) + 3 * nn (r ^ 2)) / ff (r ^ 2) ^ 4 = a2; field_simp; ring
  rw [k]
  -- the wave's function told by the shear along the axis
  have p : hp w r (F r) = (Yt w r (F r) * qa r * r ^ 4 / 2 - F r 5 * Er r * (w ^ 2)⁻¹) / Rr r := by
    have q0 : qa r ≠ 0 := by have := qa_b h; linarith
    unfold Yt PP; field_simp; ring
  have x : hz w r (F r) + vv r * ww r * hp w r (F r) = 2 * Rr r * r * Xt w r (F r) := by unfold Xt; field_simp
  have xd : Xt w r (F r) = 1 / (2 * Rr r * r) * (hz w r (F r) + vv r * ww r * hp w r (F r)) := rfl
  rw [x, p]; unfold e2 Gg
  have E : Er r * (1 + r) = 1 := by unfold Er; field_simp
  have E' : Er r = 1 / (1 + r) := rfl
  generalize Yt w r (F r) = Y; generalize Xt w r (F r) = X; generalize ta w r (F r) = T; generalize m0 (r ^ 2) = M
  rw [E']; unfold qa ea Rr vv; have : (1 : ℝ) + r ≠ 0 := by positivity
  field_simp; ring
/-! ### the wave's own functions -/
/-- the shape across the axis; the way it differs along the axis, over the distance squared; how fast the drift falls; what is not balanced -/
noncomputable def ka' (w r : ℝ) (F : Fin 6 → ℝ) : ℝ := (ta w r F - al w r F) / r ^ 2
omit hw d in
lemma XY (F : Fin 6 → ℝ) : Yt w r F - Xt w r F = r ^ 2 * ka' w r F - F 3 / r ^ 5 := by unfold ka' ta al; field_simp; ring
lemma ta_d : HasDerivAt (fun r => ta w r (F r)) (-(4 * r * ka' w r (F r))) r := by
  have q0 : qa r ≠ 0 := by have := qa_b h; linarith
  refine ((Yt_d hw h d).fun_add ((d 2).fun_add ((d 3).fun_div (hasDerivAt_pow 5 r) (by positivity)))).congr_deriv ?_
  change _ + (F r 3 / r ^ 6 + ((r ^ 5 * qd r * Yt w r (F r) + 4 * r ^ 6 * F r 2 / qa r * th w (r ^ 2)) * _ - _) / _) = _
  unfold ka' ta al; push_cast; field_simp; ring
include n
lemma al_d : HasDerivAt (fun r => al w r (F r)) (r * (ka' w r (F r) + Gg w r (F r))) r := by
  refine ((Xt_d hw h n d).fun_add (d 2)).congr_deriv ?_
  rw [XY h]; change _ + F r 3 / r ^ 6 = _; field_simp; ring
lemma ka_d : HasDerivAt (fun r => ka' w r (F r)) (-(7 * ka' w r (F r) + Gg w r (F r)) / r) r := by
  refine (((ta_d hw h d).fun_sub (al_d hw h n d)).fun_div (sq_d r) (by positivity)).congr_deriv ?_
  have : ta w r (F r) - al w r (F r) = r ^ 2 * ka' w r (F r) := by unfold ka'; field_simp
  rw [this]; field_simp; ring
omit n
omit hw in
lemma be_d : HasDerivAt (fun r => F r 2) (2 * r * (F r 3 / (2 * r ^ 7))) r := (d 2).congr_deriv (by change F r 3 / r ^ 6 = _; field_simp)
omit hw in
lemma B_d : HasDerivAt (fun r => F r 3 / (2 * r ^ 7)) ((qd r * Yt w r (F r) / (2 * r) + 2 * F r 2 * th w (r ^ 2) / qa r - 7 * (F r 3 / (2 * r ^ 7))) / r) r := by
  have q0 : qa r ≠ 0 := by have := qa_b h; linarith
  refine ((d 3).fun_div ((hasDerivAt_pow 7 r).const_mul 2) (by positivity)).congr_deriv ?_
  change ((r ^ 5 * qd r * Yt w r (F r) + 4 * r ^ 6 * F r 2 / qa r * th w (r ^ 2)) * _ - _) / _ = _
  push_cast; field_simp; ring
omit hw in
lemma om_d : HasDerivAt (fun r => F r 5 / r ^ 5) ((F r 4 - 8 * m1 (r ^ 2) * ta w r (F r) - 5 * (F r 5 / r ^ 5)) / r) r := by
  refine ((d 5).fun_div (hasDerivAt_pow 5 r) (by positivity)).congr_deriv ?_
  change ((r ^ 4 * Om w r (F r)) * _ - _) / _ = _
  unfold Om; push_cast; field_simp; ring
omit hw in
lemma Oh_d : HasDerivAt (fun r => F r 4) (2 * r * (-4 * de (r ^ 2) * al w r (F r) + 8 * m0d (r ^ 2) * ta w r (F r) - 16 * m1 (r ^ 2) * ka' w r (F r) + 4 * F r 2 * (w ^ 2 * th w (r ^ 2)))) r := by
  refine (d 4).congr_deriv ?_
  change 2 * r * _ = _; unfold ka'; field_simp; ring
end
end LCC17
