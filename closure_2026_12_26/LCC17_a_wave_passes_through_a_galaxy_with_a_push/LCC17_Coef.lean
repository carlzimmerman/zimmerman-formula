import LCC17_Statement
import LCC16_Own
/-! What of the galaxy enters the wave's equations, as functions of the distance r; how large it is; where it is smooth. E = 1/(1+r), so every bound is a number times powers of E and of rh = r/(1+r). -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC17
open LCC1 LCC2 LCC3 LCC16
open LCC14 hiding sl rate
variable {r u : ℝ}

noncomputable def Er (r : ℝ) : ℝ := 1 / (1 + r)
noncomputable def rh (r : ℝ) : ℝ := r / (1 + r)
section
variable (h : 0 < r)
include h
lemma E0 : 0 < Er r := by unfold Er; positivity
lemma E1 : Er r ≤ 1 := by unfold Er; rw [div_le_one (by positivity)]; linarith
lemma rh0 : 0 < rh r := by unfold rh; positivity
lemma rhE : rh r + Er r = 1 := by unfold rh Er; field_simp; ring
lemma rh1 : rh r ≤ 1 := by linarith [rhE h, E0 h]
lemma rrh : r * Er r = rh r := by unfold rh Er; ring
lemma Er_r : r = rh r / Er r := by unfold rh Er; field_simp
end
/-- inside matter E is no small number -/
lemma E_in (h : 0 < r) (l : r ≤ 17 / 5) : 5 / 22 ≤ Er r := by unfold Er; rw [le_div_iff₀ (by positivity)]; linarith
lemma r_rr (h : 0 < r) : r ^ 2 < rr ↔ r < 17 / 5 := by
  unfold rr; rw [show (289 / 25 : ℝ) = (17 / 5) ^ 2 by norm_num]; exact pow_lt_pow_iff_left₀ h.le (by norm_num) two_ne_zero
/-- what is a small number inside matter and nothing outside is small times E^8 -/
lemma ty_of {a : ℝ} (h : 0 < r) (i : r ^ 2 < rr → |a| ≤ 21 / 100000000000000) (o : rr ≤ r ^ 2 → a = 0) : |a| ≤ 3 / 100000000 * Er r ^ 8 := by
  rcases lt_or_ge (r ^ 2) rr with q | q
  · have := pow_le_pow_left₀ (by norm_num) (E_in h ((r_rr h).1 q).le) 8
    refine (i q).trans ?_; norm_num at this ⊢; linarith
  · rw [o q, abs_zero]; have := E0 h; positivity

/-! ### the pull -/
lemma psi_E (h : 0 < r) : psi (r ^ 2) ≤ 22 / 10000000 * Er r ^ 3 := by
  rcases le_or_gt r (17 / 5) with q | q
  · have := pow_le_pow_left₀ (by norm_num) (E_in h q) 3
    refine (psi_le _).trans ?_; unfold ga; norm_num at this ⊢; linarith
  · have g : rr ≤ r ^ 2 := by unfold rr; nlinarith
    rw [psi_out g, Real.sqrt_sq h.le]
    have k : (1 + r) ^ 3 ≤ (22 / 17 * r) ^ 3 := pow_le_pow_left₀ (by linarith) (by linarith) 3
    unfold Er ga rr; rw [div_pow, one_pow, mul_one_div, div_le_div_iff₀ (by positivity) (by positivity)]
    have := pow_pos h 3; rw [mul_pow] at k; norm_num at k ⊢; nlinarith
lemma psi_u (h : 0 < r) : psi (r ^ 2) * r ^ 2 ≤ 3 / 10000000 := by
  have := psi_far (sq_nonneg r); unfold ga rr at this; norm_num at this ⊢; linarith
/-- its slope in u -/
noncomputable def ps1 (u : ℝ) : ℝ := if u < rr then 0 else -(3 / 2) * psi u / u
lemma ps1_d (h : u ≠ rr) : HasDerivAt psi (ps1 u) u := by
  unfold ps1; rcases lt_or_gt_of_ne h with q | q
  · rw [ite_eq_left q]; exact psi_d_in q
  · rw [ite_eq_right (not_lt.2 q.le)]; exact psi_d_out q
lemma ps1_b (h : 0 < u) : |u * ps1 u| ≤ 3 / 2 * psi u := by
  have := psi_pos u; unfold ps1; split_ifs
  · simp; positivity
  · rw [show u * (-(3 / 2) * psi u / u) = -(3 / 2 * psi u) by field_simp, abs_neg, abs_of_pos (by positivity)]
lemma ps1_ct (h0 : 0 < u) (h : u ≠ rr) : ContinuousAt ps1 u := by
  rcases lt_or_gt_of_ne h with q | q
  · exact continuousAt_const.congr (f := fun _ => (0 : ℝ)) (by filter_upwards [Iio_mem_nhds q] with y hy; exact (ite_eq_left hy).symm)
  · refine ContinuousAt.congr (f := fun u => -(3 / 2) * psi u / u) ((continuousAt_const.mul (psi_lat u).cont).div continuousAt_id h0.ne') ?_
    filter_upwards [Ioi_mem_nhds q] with y hy; exact (ite_eq_right (not_lt.2 (le_of_lt hy))).symm
lemma psi_ct : Continuous psi := continuous_iff_continuousAt.2 fun u => (psi_lat u).cont
lemma phi_ct : Continuous phi := continuous_iff_continuousAt.2 fun u => (phi_lat u).cont

/-! ### the galaxy's own small terms -/
noncomputable def m0 (u : ℝ) : ℝ := phi u * psi u + 2 * u * psi u ^ 2
noncomputable def m0d (u : ℝ) : ℝ := if u < rr then 3 * psi u ^ 2 else 0
noncomputable def m1 (u : ℝ) : ℝ := ff u ^ 5 * nn u * cc.W (ll u)
noncomputable def de (u : ℝ) : ℝ := if u < rr then -12 * psi u ^ 2 + 4 * ff u ^ 5 * nn u * sl u * ll u / u else 0
lemma m0_out (h : rr ≤ u) : m0 u = 0 := by
  have p := rr0.trans_le h; have s := Real.sqrt_pos.2 p; have q : √u ^ 2 = u := Real.sq_sqrt p.le
  unfold m0; rw [phi_out h, psi_out h]; generalize √u = s at *; subst q; field_simp; ring
lemma m0_d (h : u ≠ rr) : HasDerivAt m0 (m0d u) u := by
  unfold m0d; rcases lt_or_gt_of_ne h with q | q
  · rw [ite_eq_left q]
    have a := psi_d_in q
    refine (((phi_d u).mul a).add (((hasDerivAt_id u).const_mul 2).mul (a.pow 2))).congr_deriv ?_; simp; ring
  · rw [ite_eq_right (not_lt.2 q.le)]
    exact (hasDerivAt_const u (0 : ℝ)).congr_of_eventuallyEq (by filter_upwards [Ioi_mem_nhds q] with y hy; exact m0_out (le_of_lt hy))
lemma m1_out (h : rr ≤ u) : m1 u = 0 := by unfold m1; rw [W_far h, mul_zero]
lemma m1_low (h : u < 1 / 4) : m1 u = 0 := by unfold m1; rw [W_low h, mul_zero]
lemma de_out (h : rr ≤ u) : de u = 0 := ite_eq_right (not_lt.2 h)
section
variable (h : 0 < r)
include h
lemma ff5 : ff (r ^ 2) ^ 5 * nn (r ^ 2) ≤ 10001 / 10000 ∧ 0 ≤ ff (r ^ 2) ^ 5 * nn (r ^ 2) := by
  have a := ff_ge (r ^ 2); have b := ff_le (sq_nonneg r); have c := nn_le (r ^ 2); have d := nn_pos (sq_nonneg r)
  have : ff (r ^ 2) ^ 5 ≤ (1 + 1 / 2000000) ^ 5 := pow_le_pow_left₀ (by linarith) b 5
  have p : 0 < ff (r ^ 2) ^ 5 := by positivity
  constructor
  · norm_num at this ⊢; nlinarith
  · positivity
lemma psi_sq : psi (r ^ 2) ^ 2 ≤ 625 / 1000000000000000000 ∧ 0 ≤ psi (r ^ 2) := by
  have a := psi_le (r ^ 2); have b := psi_pos (r ^ 2); unfold ga at a
  refine ⟨?_, b.le⟩; have := pow_le_pow_left₀ b.le a 2; norm_num at this ⊢; linarith
lemma m0_E : |m0 (r ^ 2)| ≤ 3 / 100000000 * Er r ^ 8 := ty_of h (fun q => by
  obtain ⟨a, b⟩ := psi_sq h; have c := phi_ge (sq_nonneg r); have d := phi_le (r ^ 2); have e := psi_le (r ^ 2)
  unfold ga at e; unfold rr at q
  have k1 : |phi (r ^ 2) * psi (r ^ 2)| ≤ 1 / 1000000 * (1 / 20000000 / 2) := by rw [abs_mul, abs_of_nonneg b, abs_of_nonpos d]; exact mul_le_mul (by linarith) e b (by norm_num)
  have k2 : |2 * r ^ 2 * psi (r ^ 2) ^ 2| ≤ 2 * (289 / 25) * (625 / 1000000000000000000) := by rw [abs_of_nonneg (by positivity)]; exact mul_le_mul (by linarith) a (by positivity) (by norm_num)
  unfold m0; refine (abs_add_le _ _).trans ((add_le_add k1 k2).trans (by norm_num))) m0_out
lemma m0d_E : |m0d (r ^ 2)| ≤ 3 / 100000000 * Er r ^ 8 := ty_of h (fun q => by
  unfold m0d; rw [ite_eq_left q, abs_of_nonneg (by positivity)]; have := (psi_sq h).1; norm_num at this ⊢; linarith) fun q => ite_eq_right (not_lt.2 q)
lemma m1_b : 0 ≤ m1 (r ^ 2) ∧ m1 (r ^ 2) ≤ 2 / 100000000000000 := by
  obtain ⟨a, b⟩ := ff5 h; obtain ⟨c, d⟩ := W_b (r ^ 2)
  exact ⟨mul_nonneg b c, (mul_le_mul a d c (by norm_num)).trans (by norm_num)⟩
lemma m1_E : |m1 (r ^ 2)| ≤ 3 / 100000000 * Er r ^ 8 := ty_of h (fun _ => by obtain ⟨a, b⟩ := m1_b h; rw [abs_of_nonneg a]; norm_num at b ⊢; linarith) m1_out
lemma m1u_E : |m1 (r ^ 2) / r ^ 2| ≤ 3 / 100000000 * Er r ^ 8 := ty_of h (fun _ => by
  obtain ⟨a, b⟩ := m1_b h
  rcases lt_or_ge (r ^ 2) (1 / 4) with q | q
  · rw [m1_low q]; norm_num
  · rw [abs_of_nonneg (by positivity), div_le_iff₀ (by positivity)]; norm_num at b ⊢; nlinarith) fun q => by rw [m1_out q, zero_div]
lemma de_E : |de (r ^ 2)| ≤ 3 / 100000000 * Er r ^ 8 := ty_of h (fun q => by
  obtain ⟨a, b⟩ := psi_sq h; obtain ⟨c, d⟩ := ff5 h
  unfold de; rw [ite_eq_left q]
  have k1 : |-12 * psi (r ^ 2) ^ 2| ≤ 1 / 100000000000000 := by rw [abs_mul, abs_of_nonneg (by positivity : 0 ≤ psi (r ^ 2) ^ 2)]; norm_num at a ⊢; linarith
  have k2 : |4 * ff (r ^ 2) ^ 5 * nn (r ^ 2) * sl (r ^ 2) * ll (r ^ 2) / r ^ 2| ≤ 15 / 100000000000000 := by
    rcases lt_or_ge (r ^ 2) (1 / 4) with q | q
    · rw [sl_low q]; norm_num
    · have s0 := sl_nonneg (r ^ 2); have s1 := sl_b (r ^ 2); have l0 := ll_nonneg (r ^ 2); have l1 := ll_b (r ^ 2)
      have sl' : sl (r ^ 2) * ll (r ^ 2) ≤ 21 / 200000000 * (17 / 200000000) := mul_le_mul s1 l1 l0 (by norm_num)
      have t : ff (r ^ 2) ^ 5 * nn (r ^ 2) * (sl (r ^ 2) * ll (r ^ 2)) ≤ 10001 / 10000 * (21 / 200000000 * (17 / 200000000)) := mul_le_mul c sl' (by positivity) (by norm_num)
      have t0 : 0 ≤ ff (r ^ 2) ^ 5 * nn (r ^ 2) * (sl (r ^ 2) * ll (r ^ 2)) := by positivity
      rw [show 4 * ff (r ^ 2) ^ 5 * nn (r ^ 2) * sl (r ^ 2) * ll (r ^ 2) = 4 * (ff (r ^ 2) ^ 5 * nn (r ^ 2) * (sl (r ^ 2) * ll (r ^ 2))) by ring, abs_of_nonneg (by positivity), div_le_iff₀ (by positivity)]
      norm_num at t ⊢; nlinarith
  refine (abs_add_le _ _).trans ((add_le_add k1 k2).trans (by norm_num))) de_out
end

/-! ### matter: how it is pulled when it is moved across -/
/-- the pull per rest mass and way: ordinary matter, calm charge -/
noncomputable def Kp (j : Fin 2) (u : ℝ) : ℝ := ![2 * psi u / ff u ^ 2, 2 * psi u / ff u ^ 2 - nn u * ff u * sl u / √u] j
noncomputable def ka (j : Fin 2) (u : ℝ) : ℝ := Kp j u * nn u / ff u ^ 5
noncomputable def Ma (j : Fin 2) (u : ℝ) : ℝ := ![mo u, mc u] j
/-- what matter does to the wave of w radians per unit of time -/
noncomputable def th (w u : ℝ) : ℝ := -∑ j, Ma j u * Kp j u / (w ^ 2 - ka j u)
lemma Ma_b (j : Fin 2) (h : 0 ≤ u) : 0 ≤ Ma j u ∧ Ma j u ≤ 16 / 100000000 := by
  have a := mo_b h; have b := mc_b u; unfold ga at a b
  fin_cases j
  · exact ⟨a.1, a.2.trans (by norm_num)⟩
  · exact ⟨b.1, b.2.trans (by norm_num)⟩
lemma Ma_out (j : Fin 2) (h : rr ≤ u) : Ma j u = 0 := by
  fin_cases j
  · exact mo_out h
  · exact mc_out (rr4.le.trans h)
lemma Kp_b (j : Fin 2) (h : 0 < u) : |Kp j u| ≤ 3 / 10000000 := by
  have a := psi_le u; have b := psi_pos u; have c := ff_ge u; unfold ga at a
  have d : 0 ≤ 2 * psi u / ff u ^ 2 := by positivity
  have e : 2 * psi u / ff u ^ 2 ≤ 1 / 20000000 := (div_le_self (by positivity) (one_le_pow₀ c)).trans (by linarith)
  fin_cases j
  · change |2 * psi u / ff u ^ 2| ≤ _; rw [abs_of_nonneg d]; linarith
  · change |2 * psi u / ff u ^ 2 - nn u * ff u * sl u / √u| ≤ _
    have k : |nn u * ff u * sl u / √u| ≤ 22 / 100000000 := by
      rcases lt_or_ge u (1 / 4) with q | q
      · rw [sl_low q]; norm_num
      · have s : 1 / 2 ≤ √u := by rw [show (1 / 2 : ℝ) = √(1 / 4) by rw [show (1 / 4 : ℝ) = (1 / 2) ^ 2 by norm_num, Real.sqrt_sq (by norm_num)]]; exact Real.sqrt_le_sqrt q
        have n0 := nn_pos h.le; have n1 := nn_le u; have f1 := ff_le h.le; have s0 := sl_nonneg u; have s1 := sl_b u
        have nf1 : nn u * ff u ≤ 1001 / 1000 := by norm_num at f1 ⊢; nlinarith
        have : nn u * ff u * sl u ≤ 1001 / 1000 * (21 / 200000000) := mul_le_mul nf1 s1 s0 (by norm_num)
        rw [abs_of_nonneg (by positivity), div_le_iff₀ (by linarith)]; norm_num at this ⊢; linarith
    refine (abs_sub _ _).trans ?_; rw [abs_of_nonneg d]; norm_num at e k ⊢; linarith
lemma ka_b (j : Fin 2) (h : 0 < u) : |ka j u| ≤ 1 / 1000000 := by
  have a := Kp_b j h; have b := nn_le u; have c := nn_pos h.le; have d := ff_ge u
  unfold ka; rw [abs_div, abs_mul, abs_of_pos c, abs_of_pos (by positivity : 0 < ff u ^ 5)]
  refine (div_le_self (by positivity) (one_le_pow₀ d)).trans ?_
  calc |Kp j u| * nn u ≤ 3 / 10000000 * 1 := mul_le_mul a b c.le (by norm_num)
    _ ≤ _ := by norm_num
section
variable {w w' : ℝ} (h : 0 < r) (hw : w ∈ Icc (1 : ℝ) 2) (hw' : w' ∈ Icc (1 : ℝ) 2)
include hw
lemma wk (j : Fin 2) (h0 : 0 < u) : 99 / 100 ≤ w ^ 2 - ka j u := by have := abs_le.1 (ka_b j h0); nlinarith [hw.1]
include h
lemma th_E : |th w (r ^ 2)| ≤ 3 / 100000000 * Er r ^ 8 := ty_of h (fun q => by
  have u0 : 0 < r ^ 2 := by positivity
  have one : ∀ j, |Ma j (r ^ 2) * Kp j (r ^ 2) / (w ^ 2 - ka j (r ^ 2))| ≤ 7 / 100000000000000 := fun j => by
    obtain ⟨a, b⟩ := Ma_b j u0.le; have c := Kp_b j u0; have d := wk hw j u0
    rw [abs_div, abs_mul, abs_of_nonneg a, abs_of_pos (by linarith : 0 < w ^ 2 - ka j (r ^ 2)), div_le_iff₀ (by linarith)]
    have := mul_le_mul b c (abs_nonneg _) (by norm_num); norm_num at this ⊢; linarith
  unfold th; rw [abs_neg, Fin.sum_univ_two]; refine (abs_add_le _ _).trans ((add_le_add (one 0) (one 1)).trans (by norm_num))) fun q => by
    unfold th; simp [Ma_out _ q]
include hw'
lemma th_L : |th w (r ^ 2) - th w' (r ^ 2)| ≤ 3 / 100000000 * Er r ^ 8 * |w - w'| := by
  have u0 : 0 < r ^ 2 := by positivity
  by_cases e : w = w'
  · rw [e]; simp
  have p : 0 < |w - w'| := abs_pos.2 (sub_ne_zero.2 e)
  have := ty_of (a := (th w (r ^ 2) - th w' (r ^ 2)) / (w - w')) h (fun q => ?_) fun q => by unfold th; simp [Ma_out _ q]
  · rwa [abs_div, div_le_iff₀ p] at this
  · have one : ∀ j, |Ma j (r ^ 2) * Kp j (r ^ 2) / (w ^ 2 - ka j (r ^ 2)) - Ma j (r ^ 2) * Kp j (r ^ 2) / (w' ^ 2 - ka j (r ^ 2))| ≤ 10 / 100000000000000 * |w - w'| := fun j => by
      obtain ⟨a, b⟩ := Ma_b j u0.le; have c := Kp_b j u0
      -- by the size of the slope: 2 w / (w^2 - k)^2, at most 5/4 times 1.02 at w >= 1 after dividing
      have d := wk hw j u0; have d' := wk hw' j u0
      have k := abs_le.1 (ka_b j u0)
      have s : |(w + w') / ((w ^ 2 - ka j (r ^ 2)) * (w' ^ 2 - ka j (r ^ 2)))| ≤ 205 / 100 := by
        have o := hw.1; have o' := hw'.1
        have a1 : 99 / 100 * w ≤ w ^ 2 - ka j (r ^ 2) := by nlinarith
        have a2 : 99 / 100 * w' ≤ w' ^ 2 - ka j (r ^ 2) := by nlinarith
        have a3 := mul_le_mul a1 a2 (by linarith) (by linarith)
        have a4 : 0 < (w ^ 2 - ka j (r ^ 2)) * (w' ^ 2 - ka j (r ^ 2)) := mul_pos (by linarith) (by linarith)
        rw [abs_of_nonneg (div_nonneg (by linarith) a4.le), div_le_iff₀ a4]
        nlinarith [mul_nonneg (sub_nonneg.2 o) (by linarith : 0 ≤ w'), mul_nonneg (sub_nonneg.2 o') (by linarith : 0 ≤ w)]
      have m : |Ma j (r ^ 2) * Kp j (r ^ 2)| ≤ 16 / 100000000 * (3 / 10000000) := by rw [abs_mul, abs_of_nonneg a]; exact mul_le_mul b c (abs_nonneg _) (by norm_num)
      have : Ma j (r ^ 2) * Kp j (r ^ 2) / (w ^ 2 - ka j (r ^ 2)) - Ma j (r ^ 2) * Kp j (r ^ 2) / (w' ^ 2 - ka j (r ^ 2)) = -(Ma j (r ^ 2) * Kp j (r ^ 2) * ((w + w') / ((w ^ 2 - ka j (r ^ 2)) * (w' ^ 2 - ka j (r ^ 2)))) * (w - w')) := by
        have e1 : w ^ 2 - ka j (r ^ 2) ≠ 0 := (by linarith : 0 < w ^ 2 - ka j (r ^ 2)).ne'
        have e2 : w' ^ 2 - ka j (r ^ 2) ≠ 0 := (by linarith : 0 < w' ^ 2 - ka j (r ^ 2)).ne'
        field_simp; ring
      rw [this, abs_neg, abs_mul, abs_mul]
      refine mul_le_mul_of_nonneg_right ((mul_le_mul m s (abs_nonneg _) (by norm_num)).trans ?_) p.le; norm_num
    rw [abs_div, div_le_iff₀ p]
    have e : th w (r ^ 2) - th w' (r ^ 2) = -((Ma 0 (r ^ 2) * Kp 0 (r ^ 2) / (w ^ 2 - ka 0 (r ^ 2)) - Ma 0 (r ^ 2) * Kp 0 (r ^ 2) / (w' ^ 2 - ka 0 (r ^ 2))) + (Ma 1 (r ^ 2) * Kp 1 (r ^ 2) / (w ^ 2 - ka 1 (r ^ 2)) - Ma 1 (r ^ 2) * Kp 1 (r ^ 2) / (w' ^ 2 - ka 1 (r ^ 2)))) := by unfold th; rw [Fin.sum_univ_two, Fin.sum_univ_two]; ring
    rw [e, abs_neg]; refine (abs_add_le _ _).trans ((add_le_add (one 0) (one 1)).trans ?_)
    rw [← add_mul]; exact mul_le_mul_of_nonneg_right (by norm_num) p.le
end
end LCC17
