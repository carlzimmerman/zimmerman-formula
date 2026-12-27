import LCC17_Coef
import LCC17_Swing
/-! How long light is under way from the middle to the distance r; how far that is from r; and what of the pull is left when the two swings of empty space are run by that clock. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC17
open LCC1 LCC2 LCC3 LCC16
open LCC14 hiding sl rate
variable {r : ℝ}
/-- light's speed at r -/
noncomputable def vv (r : ℝ) : ℝ := nn (r ^ 2) / ff (r ^ 2) ^ 3
noncomputable def xx (r : ℝ) : ℝ := ∫ s in (0 : ℝ)..r, ff (s ^ 2) ^ 3 / nn (s ^ 2)
lemma sq_d (r : ℝ) : HasDerivAt (fun r : ℝ => r ^ 2) (2 * r) r := by simpa using hasDerivAt_pow 2 r
lemma sqc {F : ℝ → ℝ} {F' : ℝ} (h : HasDerivAt F F' (r ^ 2)) : HasDerivAt (fun r : ℝ => F (r ^ 2)) (2 * r * F') r := by
  have := HasDerivAt.comp (h₂ := F) (h := fun r : ℝ => r ^ 2) r h (sq_d r)
  exact this.congr_deriv (by ring)
lemma fr_d (r : ℝ) : HasDerivAt (fun r => ff (r ^ 2)) (-(r * psi (r ^ 2))) r := (sqc (ff_d (r ^ 2))).congr_deriv (by ring)
lemma nr_d (r : ℝ) : HasDerivAt (fun r => nn (r ^ 2)) (r * psi (r ^ 2)) r := (sqc (nn_d (r ^ 2))).congr_deriv (by ring)
lemma np (r : ℝ) : 0 < nn (r ^ 2) := nn_pos (sq_nonneg r)
lemma fp (r : ℝ) : 0 < ff (r ^ 2) := ff_pos _
lemma vv0 (r : ℝ) : 0 < vv r := div_pos (np r) (pow_pos (fp r) 3)
lemma vv1 (r : ℝ) : vv r ≤ 1 := by unfold vv; rw [div_le_one (pow_pos (fp r) 3)]; exact (nn_le _).trans (one_le_pow₀ (ff_ge _))
lemma iv_b (r : ℝ) : 1 ≤ ff (r ^ 2) ^ 3 / nn (r ^ 2) ∧ ff (r ^ 2) ^ 3 / nn (r ^ 2) ≤ 1 + 3 / 1000000 := by
  have a := pow_le_pow_left₀ (fp r).le (ff_le (sq_nonneg r)) 3; have b := nn_ge (sq_nonneg r); have n := np r
  constructor
  · rw [le_div_iff₀ n, one_mul]; exact (nn_le _).trans (one_le_pow₀ (ff_ge _))
  · rw [div_le_iff₀ n]; norm_num at a b ⊢; nlinarith
lemma iv_v (r : ℝ) : ff (r ^ 2) ^ 3 / nn (r ^ 2) = (vv r)⁻¹ := by unfold vv; rw [inv_div]
lemma iv_ct : Continuous fun r : ℝ => ff (r ^ 2) ^ 3 / nn (r ^ 2) := ((ff_cont.comp (by fun_prop)).pow 3).div (nn_cont.comp (by fun_prop)) fun r => (np r).ne'
lemma xx_d (r : ℝ) : HasDerivAt xx (vv r)⁻¹ r := by
  rw [← iv_v]; exact intervalIntegral.integral_hasDerivAt_right (iv_ct.intervalIntegrable _ _) (iv_ct.stronglyMeasurableAtFilter _ _) iv_ct.continuousAt
lemma xx0 : xx 0 = 0 := intervalIntegral.integral_same
lemma vv_d (r : ℝ) : HasDerivAt vv (r * psi (r ^ 2) * (ff (r ^ 2) + 3 * nn (r ^ 2)) / ff (r ^ 2) ^ 4) r := by
  refine ((nr_d r).fun_div ((fr_d r).fun_pow 3) (pow_ne_zero 3 (fp r).ne')).congr_deriv ?_
  have := (fp r).ne'; field_simp; ring
/-- what starts at zero or above and does not fall stays above zero -/
lemma climb {g g' : ℝ → ℝ} (h : ∀ s, 0 ≤ s → HasDerivAt g (g' s) s) (b : ∀ s, 0 < s → 0 ≤ g' s) (g0 : 0 ≤ g 0) (hr : 0 ≤ r) : 0 ≤ g r :=
  g0.trans (monotoneOn_of_deriv_nonneg (convex_Ici 0) (fun s hs => (h s hs).continuousAt.continuousWithinAt) (fun s hs => (h s (interior_subset hs)).differentiableAt.differentiableWithinAt)
    (fun s hs => by rw [(h s (interior_subset hs)).deriv]; rw [interior_Ici] at hs; exact b s hs) self_mem_Ici hr hr)
section
variable (h : 0 < r)
include h
lemma xx_b : r ≤ xx r ∧ xx r ≤ (1 + 3 / 1000000) * r := by
  constructor
  · have := climb (g := fun s => xx s - s) (fun s _ => (xx_d s).sub (hasDerivAt_id s)) (fun s _ => by have := (iv_b s).1; rw [iv_v] at this; linarith) (by simp [xx0]) h.le
    linarith
  · have := climb (g := fun s => (1 + 3 / 1000000) * s - xx s) (fun s _ => ((hasDerivAt_id s).const_mul _).sub (xx_d s)) (fun s _ => by have := (iv_b s).2; rw [iv_v] at this; linarith) (by simp [xx0]) h.le
    linarith
lemma xx_p : 0 < xx r := h.trans_le (xx_b h).1
/-- the half power of E -/
lemma sE0 : 0 < √(Er r) := Real.sqrt_pos.2 (E0 h)
lemma sE_sq : √(Er r) * √(Er r) = Er r := Real.mul_self_sqrt (E0 h).le
lemma sE_1 : √(Er r) ≤ 1 := Real.sqrt_le_one.2 (E1 h)
lemma sE_E : Er r ≤ √(Er r) := by have := sE0 h; have := sE_1 h; nlinarith [sE_sq h]
end
lemma Er_d (h : 0 ≤ r) : HasDerivAt Er (-(Er r ^ 2)) r := by
  have p : 1 + r ≠ 0 := by positivity
  refine ((hasDerivAt_const r (1 : ℝ)).div ((hasDerivAt_id r).const_add 1) p).congr_deriv ?_
  unfold Er; simp; field_simp
lemma Er_p (h : 0 ≤ r) : 0 < Er r := by unfold Er; positivity
lemma sE_d (h : 0 ≤ r) : HasDerivAt (fun r => √(Er r)) (-(Er r * √(Er r)) / 2) r := by
  have p := Er_p h; have s := Real.sqrt_pos.2 p; have q := Real.mul_self_sqrt p.le
  refine ((Er_d h).sqrt p.ne').congr_deriv ?_
  rw [div_eq_div_iff (by positivity) (by positivity)]; nlinarith
/-- v x - r: how light's way differs from r -/
lemma way_b (h : 0 < r) : 0 ≤ vv r * xx r - r ∧ vv r * xx r - r ≤ 2 / 100000 * (r ^ 3 * (Er r ^ 2 * √(Er r))) := by
  have d : ∀ s, HasDerivAt (fun s => vv s * xx s - s) (s * psi (s ^ 2) * (ff (s ^ 2) + 3 * nn (s ^ 2)) / ff (s ^ 2) ^ 4 * xx s) s := fun s => by
    refine (((vv_d s).fun_mul (xx_d s)).fun_sub (hasDerivAt_id' s)).congr_deriv ?_
    rw [mul_inv_cancel₀ (vv0 s).ne']; ring
  have b : ∀ s, 0 < s → 0 ≤ s * psi (s ^ 2) * (ff (s ^ 2) + 3 * nn (s ^ 2)) / ff (s ^ 2) ^ 4 * xx s ∧ s * psi (s ^ 2) * (ff (s ^ 2) + 3 * nn (s ^ 2)) / ff (s ^ 2) ^ 4 * xx s ≤ 9 / 1000000 * (s ^ 2 * Er s ^ 3) := fun s hs => by
    have p := (psi_pos (s ^ 2)).le; have pE := psi_E hs; have x0 := xx_p hs; have x1 := (xx_b hs).2; have f := fp s; have f1 := ff_ge (s ^ 2); have f2 := ff_le (sq_nonneg s); have n := np s; have n1 := nn_le (s ^ 2); have E := E0 hs
    refine ⟨by positivity, ?_⟩
    have a : s * psi (s ^ 2) * (ff (s ^ 2) + 3 * nn (s ^ 2)) / ff (s ^ 2) ^ 4 ≤ s * (22 / 10000000 * Er s ^ 3) * (4001 / 1000) := (div_le_self (by positivity) (one_le_pow₀ f1)).trans (by gcongr; norm_num at f2 ⊢; linarith)
    calc _ ≤ s * (22 / 10000000 * Er s ^ 3) * (4001 / 1000) * ((1 + 3 / 1000000) * s) := by gcongr
      _ = (22 / 10000000 * (4001 / 1000) * (1 + 3 / 1000000)) * (s ^ 2 * Er s ^ 3) := by ring
      _ ≤ _ := by gcongr; norm_num
  constructor
  · exact climb (g := fun s => vv s * xx s - s) (fun s _ => d s) (fun s hs => (b s hs).1) (by simp [xx0]) h.le
  · have := climb (g := fun s => 2 / 100000 * (s ^ 3 * (Er s ^ 2 * √(Er s))) - (vv s * xx s - s)) (fun s hs => (((hasDerivAt_pow 3 s).fun_mul (((Er_d hs).fun_pow 2).fun_mul (sE_d hs))).const_mul (2 / 100000)).fun_sub (d s)) (fun s hs => ?_) (by simp [xx0]) h.le
    · linarith
    · have E := E0 hs; have q := sE0 hs; have k := sE_E hs; have o := rhE hs; have o' := rrh hs; have t := rh0 hs
      have c := (b s hs).2
      have m : s ^ 2 * Er s ^ 3 ≤ s ^ 2 * (Er s ^ 2 * √(Er s)) := by rw [show Er s ^ 3 = Er s ^ 2 * Er s by ring]; gcongr
      have e : 3 * s ^ 2 * (Er s ^ 2 * √(Er s)) + s ^ 3 * (2 * Er s * -(Er s ^ 2) * √(Er s) + Er s ^ 2 * (-(Er s * √(Er s)) / 2)) = s ^ 2 * (Er s ^ 2 * √(Er s)) * (3 - 5 / 2 * (s * Er s)) := by ring
      have l : 1 / 2 * (s ^ 2 * (Er s ^ 2 * √(Er s))) ≤ s ^ 2 * (Er s ^ 2 * √(Er s)) * (3 - 5 / 2 * (s * Er s)) := by
        rw [o', mul_comm (1 / 2 : ℝ)]; exact mul_le_mul_of_nonneg_left (by linarith) (by positivity)
      simp only [Nat.add_one_sub_one, Nat.cast_ofNat, pow_one] at *
      have a30 : 0 ≤ s ^ 2 * Er s ^ 3 := by positivity
      rw [e]
      generalize s ^ 2 * (Er s ^ 2 * √(Er s)) * (3 - 5 / 2 * (s * Er s)) = a1 at *
      generalize s ^ 2 * (Er s ^ 2 * √(Er s)) = a2 at *
      generalize s ^ 2 * Er s ^ 3 = a3 at *
      linarith [l, m, c]
/-! ### what is left of the pull -/
/-- the slope of ln(r f^2) by light's clock, over v -/
noncomputable def ww (r : ℝ) : ℝ := 1 / r - 2 * r * psi (r ^ 2) / ff (r ^ 2)
noncomputable def ww' (r : ℝ) : ℝ := -(1 / r ^ 2) - 2 * psi (r ^ 2) / ff (r ^ 2) - 4 * r ^ 2 * ps1 (r ^ 2) / ff (r ^ 2) - 2 * r ^ 2 * psi (r ^ 2) ^ 2 / ff (r ^ 2) ^ 2
lemma ww_d (h : 0 < r) (hr : r ^ 2 ≠ rr) : HasDerivAt ww (ww' r) r := by
  have p := sqc (ps1_d hr)
  have := ((hasDerivAt_const r (1 : ℝ)).fun_div (hasDerivAt_id' r) h.ne').fun_sub ((((hasDerivAt_id' r).const_mul 2).fun_mul p).fun_div (fr_d r) (fp r).ne')
  refine this.congr_deriv ?_
  have := (fp r).ne'; unfold ww'; field_simp; ring
lemma ww_b (h : 0 < r) : 0 ≤ ww r ∧ ww r ≤ 1 / r := by
  have a := psi_u h; have b := (psi_pos (r ^ 2)).le; have c := ff_ge (r ^ 2); have f := fp r
  have k : 0 ≤ 2 * r * psi (r ^ 2) / ff (r ^ 2) := by positivity
  unfold ww; refine ⟨?_, by linarith⟩
  have : 2 * r * psi (r ^ 2) / ff (r ^ 2) ≤ 1 / r := (div_le_self (by positivity) c).trans (by rw [le_div_iff₀ h]; nlinarith)
  linarith
/-- U - 6/x^2 -/
noncomputable def pot (r : ℝ) : ℝ := 4 * vv r ^ 2 / r ^ 2 + (vv r * ww r) ^ 2 - vv r * (r * psi (r ^ 2) * (ff (r ^ 2) + 3 * nn (r ^ 2)) / ff (r ^ 2) ^ 4 * ww r + vv r * ww' r) - 6 / xx r ^ 2
theorem pot_E (h : 0 < r) : |pot r| ≤ 28 / 100000 * (Er r ^ 2 * √(Er r)) := by
  have E := E0 h; have x0 := xx_p h; have x1 := (xx_b h).1; have v0 := vv0 r; have v1 := vv1 r; have f := fp r; have f1 := ff_ge (r ^ 2); have f2 := ff_le (sq_nonneg r); have n := np r; have n1 := nn_le (r ^ 2)
  have p := (psi_pos (r ^ 2)).le; have pE := psi_E h; have pu := psi_u h; have q := ps1_b (show 0 < r ^ 2 by positivity); have s := sE0 h; have sE := sE_E h
  obtain ⟨w0, w1⟩ := way_b h
  -- the flat part, by light's clock and by r
  have a : |6 * vv r ^ 2 / r ^ 2 - 6 / xx r ^ 2| ≤ 241 / 1000000 * (Er r ^ 2 * √(Er r)) := by
    have e : 6 * vv r ^ 2 / r ^ 2 - 6 / xx r ^ 2 = 6 * ((vv r * xx r - r) * (vv r * xx r + r)) / (r ^ 2 * xx r ^ 2) := by field_simp; ring
    have g : 0 < vv r * xx r + r := by positivity
    rw [e, abs_of_nonneg (by positivity), div_le_iff₀ (by positivity)]
    have g1 : vv r * xx r + r ≤ 2001 / 1000 * xx r := by nlinarith
    calc 6 * ((vv r * xx r - r) * (vv r * xx r + r)) ≤ 6 * (2 / 100000 * (r ^ 3 * (Er r ^ 2 * √(Er r))) * (2001 / 1000 * xx r)) := by gcongr
      _ = 6 * (2 / 100000) * (2001 / 1000) * (Er r ^ 2 * √(Er r)) * (r ^ 2 * (r * xx r)) := by ring
      _ ≤ 241 / 1000000 * (Er r ^ 2 * √(Er r)) * (r ^ 2 * (xx r * xx r)) := by gcongr; norm_num
      _ = _ := by ring
  -- the rest is small as the pull is
  set y := psi (r ^ 2) with hy; set g := ff (r ^ 2) with hg; set m := nn (r ^ 2) with hm; set z := ps1 (r ^ 2) with hz; set v := vv r with hv
  have b : |4 * v ^ 2 / r ^ 2 + (v * ww r) ^ 2 - v * (r * y * (g + 3 * m) / g ^ 4 * ww r + v * ww' r) - 6 * v ^ 2 / r ^ 2| ≤ 17 * y := by
    have e : 4 * v ^ 2 / r ^ 2 + (v * ww r) ^ 2 - v * (r * y * (g + 3 * m) / g ^ 4 * ww r + v * ww' r) - 6 * v ^ 2 / r ^ 2
        = v ^ 2 * (-(4 * (y / g)) + 4 * (y * r ^ 2) * (y / g ^ 2) + 2 * (y / g) + 4 * (r ^ 2 * z) / g + 2 * (y * r ^ 2) * (y / g ^ 2)) - v * (y * ((g + 3 * m) / g ^ 4) * (r * ww r)) := by
      unfold ww'; simp only [← hy, ← hg, ← hz]; have : ww r = 1 / r - 2 * r * y / g := rfl
      rw [this]; field_simp; ring
    have g2 : y / g ≤ y := div_le_self p f1
    have g3 : y / g ^ 2 ≤ y := div_le_self p (one_le_pow₀ f1)
    have g20 : 0 ≤ y / g := by positivity
    have g30 : 0 ≤ y / g ^ 2 := by positivity
    have g4 : |4 * (r ^ 2 * z) / g| ≤ 6 * y := by
      rw [abs_div, abs_mul, abs_of_pos f, abs_of_pos (by norm_num : (0 : ℝ) < 4)]; exact (div_le_self (by positivity) f1).trans (by linarith)
    have g5 : (g + 3 * m) / g ^ 4 ≤ 4001 / 1000 := (div_le_self (by positivity) (one_le_pow₀ f1)).trans (by norm_num at f2 ⊢; linarith)
    have g50 : 0 ≤ (g + 3 * m) / g ^ 4 := by positivity
    have wr : 0 ≤ r * ww r ∧ r * ww r ≤ 1 := by
      obtain ⟨c, d⟩ := ww_b h; refine ⟨by positivity, ?_⟩
      calc r * ww r ≤ r * (1 / r) := by gcongr
        _ = 1 := by field_simp
    have yr : 0 ≤ y * r ^ 2 := by positivity
    have t1 : y * ((g + 3 * m) / g ^ 4) * (r * ww r) ≤ y * (4001 / 1000) * 1 := by gcongr <;> first | exact wr.1 | exact wr.2
    have t10 : 0 ≤ y * ((g + 3 * m) / g ^ 4) * (r * ww r) := mul_nonneg (by positivity) wr.1
    have t2 : (y * r ^ 2) * (y / g ^ 2) ≤ 3 / 10000000 * y := by gcongr
    have t20 : 0 ≤ (y * r ^ 2) * (y / g ^ 2) := by positivity
    have v2 : v ^ 2 ≤ 1 := pow_le_one₀ v0.le v1
    obtain ⟨g6, g7⟩ := abs_le.1 g4
    have in1 : |-(4 * (y / g)) + 4 * (y * r ^ 2) * (y / g ^ 2) + 2 * (y / g) + 4 * (r ^ 2 * z) / g + 2 * (y * r ^ 2) * (y / g ^ 2)| ≤ 12 * y := by
      have : -(4 * (y / g)) + 4 * (y * r ^ 2) * (y / g ^ 2) + 2 * (y / g) + 4 * (r ^ 2 * z) / g + 2 * (y * r ^ 2) * (y / g ^ 2) = -(2 * (y / g)) + 6 * ((y * r ^ 2) * (y / g ^ 2)) + 4 * (r ^ 2 * z) / g := by ring
      rw [this, abs_le]; constructor <;> linarith
    rw [e]; refine (abs_sub _ _).trans ?_
    rw [abs_mul, abs_mul, abs_of_nonneg (sq_nonneg v), abs_of_pos v0, abs_of_nonneg t10]
    have := mul_le_mul v2 in1 (abs_nonneg _) zero_le_one
    have := mul_le_mul v1 t1 t10 zero_le_one
    linarith
  have tri : pot r = (4 * v ^ 2 / r ^ 2 + (v * ww r) ^ 2 - v * (r * y * (g + 3 * m) / g ^ 4 * ww r + v * ww' r) - 6 * v ^ 2 / r ^ 2) + (6 * v ^ 2 / r ^ 2 - 6 / xx r ^ 2) := by unfold pot; ring
  rw [tri]; refine (abs_add_le _ _).trans ((add_le_add b a).trans ?_)
  have : Er r ^ 3 ≤ Er r ^ 2 * √(Er r) := by rw [show Er r ^ 3 = Er r ^ 2 * Er r by ring]; gcongr
  linarith
end LCC17
