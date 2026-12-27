import LCC17_Six
/-! The six sums have an answer for every w from 1 to 2, no larger than twice the sizes named, and it changes evenly with w. -/
open MeasureTheory Set Filter Topology
namespace LCC17
open LCC1 LCC2 LCC3 LCC16
open LCC14 hiding sl rate
/-- the distances where something sets in or ends -/
def NN' : Set ℝ := {r | r ^ 2 ∈ Zs}
lemma NN_cl : IsClosed NN' := Zs_cl.preimage (by fun_prop)
lemma NN_co : NN'.Countable := by
  refine ((Zs_co.image fun u => √u).union (Zs_co.image fun u => -√u)).mono fun r hr => ?_
  rcases le_total 0 r with q | q
  · exact .inl ⟨r ^ 2, hr, Real.sqrt_sq q⟩
  · exact .inr ⟨r ^ 2, hr, by change -√(r ^ 2) = r; rw [Real.sqrt_sq_eq_abs, abs_of_nonpos q]; ring⟩
/-! ### sums of the sizes -/
lemma Er_ct : ContinuousOn Er (Ici 0) := fun r hr => (Er_d hr).continuousAt.continuousWithinAt
lemma sE_ct : ContinuousOn (fun r => √(Er r)) (Ici 0) := fun r hr => (sE_d hr).continuousAt.continuousWithinAt
section
variable {r : ℝ} {g q Q : ℝ → ℝ}
lemma up_i (c : ContinuousOn g (Ici 0)) (r : ℝ) : IntegrableOn g (Ioc 0 r) := ((c.mono Icc_subset_Ici_self).integrableOn_Icc).mono_set Ioc_subset_Icc_self
lemma up_eq (h : 0 < r) (d : ∀ s, 0 ≤ s → HasDerivAt Q (q s) s) (c : ContinuousOn q (Ici 0)) : ∫ s in Ioc 0 r, q s = Q r - Q 0 := by
  rw [← intervalIntegral.integral_of_le h.le]
  exact intervalIntegral.integral_eq_sub_of_hasDerivAt (fun s hs => d s (by rw [uIcc_of_le h.le] at hs; exact hs.1)) ((c.mono (by rw [uIcc_of_le h.le]; exact Icc_subset_Ici_self)).intervalIntegrable)
lemma up_le (h : 0 < r) (cg : ContinuousOn g (Ici 0)) (cq : ContinuousOn q (Ici 0)) (l : ∀ s, 0 < s → s ≤ r → g s ≤ q s) : ∫ s in Ioc 0 r, g s ≤ ∫ s in Ioc 0 r, q s :=
  setIntegral_mono_on (up_i cg r) (up_i cq r) measurableSet_Ioc fun s hs => l s hs.1 hs.2
lemma rho_mono {s : ℝ} (h : 0 < s) (l : s ≤ r) : s * Er s ≤ r * Er r := by
  unfold Er; rw [mul_one_div, mul_one_div, div_le_div_iff₀ (by positivity) (by linarith)]; nlinarith
lemma rE4 (h : 0 < r) : r * Er r ^ 2 ≤ 1 / 4 := by unfold Er; rw [div_pow, one_pow, mul_one_div, div_le_div_iff₀ (by positivity) (by norm_num)]; nlinarith [sq_nonneg (1 - r)]
lemma i52 (h : 0 < r) : ∫ s in Ioc 0 r, Er s ^ 2 * √(Er s) ≤ 2 / 3 := by
  rw [up_eq (q := fun s => Er s ^ 2 * √(Er s)) (Q := fun s => -(2 / 3) * (Er s * √(Er s))) h (fun s hs => (((Er_d hs).fun_mul (sE_d hs)).const_mul (-(2 / 3))).congr_deriv (by ring)) ((Er_ct.pow 2).mul sE_ct)]
  have := Er_p h.le; have := sE0 h; have e0 : Er 0 = 1 := by unfold Er; norm_num
  rw [e0, Real.sqrt_one]; have : 0 < Er r * √(Er r) := by positivity
  linarith
lemma i32 (h : 0 < r) : ∫ s in Ioc 0 r, Er s * √(Er s) ≤ 2 := by
  rw [up_eq (q := fun s => Er s * √(Er s)) (Q := fun s => -2 * √(Er s)) h (fun s hs => ((sE_d hs).const_mul (-2)).congr_deriv (by ring)) (Er_ct.mul sE_ct)]
  have := sE0 h; have e0 : Er 0 = 1 := by unfold Er; norm_num
  rw [e0, Real.sqrt_one]; linarith
lemma dn_d (m : ℕ) {s : ℝ} (h : 0 ≤ s) : HasDerivAt (fun s => -(Er s ^ (m + 1) / (m + 1))) (Er s ^ (m + 2)) s := by
  refine (((Er_d h).fun_pow (m + 1)).div_const ((m : ℝ) + 1)).fun_neg.congr_deriv ?_
  have : (m : ℝ) + 1 ≠ 0 := by positivity
  push_cast; field_simp; ring_nf
lemma Er_lim : Tendsto Er atTop (𝓝 0) := by
  unfold Er; simp only [one_div]; exact tendsto_inv_atTop_zero.comp (tendsto_atTop_add_const_left _ _ tendsto_id)
lemma dn (m : ℕ) (h : 0 < r) : IntegrableOn (fun s => Er s ^ (m + 2)) (Ioi r) ∧ ∫ s in Ioi r, Er s ^ (m + 2) = Er r ^ (m + 1) / (m + 1) := by
  have l : Tendsto (fun s => -(Er s ^ (m + 1) / ((m : ℝ) + 1))) atTop (𝓝 0) := by
    have := ((Er_lim.pow (m + 1)).div_const ((m : ℝ) + 1)).neg; simpa using this
  have d : ∀ s ∈ Ici r, HasDerivAt (fun s => -(Er s ^ (m + 1) / ((m : ℝ) + 1))) (Er s ^ (m + 2)) s := fun s hs => dn_d m (h.le.trans hs)
  have i := integrableOn_Ioi_deriv_of_nonneg' d (fun s hs => by have := Er_p (h.le.trans (le_of_lt hs)); positivity) l
  exact ⟨i, by rw [integral_Ioi_of_hasDerivAt_of_tendsto' d i l]; ring⟩
end
/-- from the middle out: 0, 1, 3, 5; from far away in: 2, 4 -/
def ups : Fin 6 → Bool := ![true, true, false, true, false, true]
lemma Dm_t (r : ℝ) : Dm true r = Ioc 0 r := rfl
lemma Dm_f (r : ℝ) : Dm false r = Ioi r := rfl
section
variable {r : ℝ}
lemma idc : ContinuousOn (fun r : ℝ => r) (Ici 0) := continuousOn_id
lemma cc0 : ContinuousOn (fun r => 45 / 100 * (Er r ^ 2 * √(Er r))) (Ici 0) := continuousOn_const.mul ((Er_ct.pow 2).mul sE_ct)
lemma cc1 : ContinuousOn (fun r => 12 / 10 * (r ^ 5 * Er r ^ 5) * (Er r ^ 2 * √(Er r))) (Ici 0) := (continuousOn_const.mul ((idc.pow 5).mul (Er_ct.pow 5))).mul ((Er_ct.pow 2).mul sE_ct)
lemma cc3 : ContinuousOn (fun r => 12 / 10000 * (r ^ 6 * Er r ^ 6)) (Ici 0) := continuousOn_const.mul ((idc.pow 6).mul (Er_ct.pow 6))
lemma cc5 : ContinuousOn (fun r => 27 / 100000 * (r ^ 4 * Er r ^ 6)) (Ici 0) := continuousOn_const.mul ((idc.pow 4).mul (Er_ct.pow 6))
lemma g6_i (i : Fin 6) (h : 0 < r) : IntegrableOn (gg6 i) (Dm (ups i) r) := by
  fin_cases i
  · exact up_i cc0 r
  · exact up_i cc1 r
  · exact (dn 2 h).1.const_mul _
  · exact up_i cc3 r
  · exact (dn 6 h).1.const_mul _
  · exact up_i cc5 r
lemma g6_h (i : Fin 6) (h : 0 < r) : ∫ s in Dm (ups i) r, gg6 i s ≤ pp6 i r / 2 := by
  have E := E0 h
  fin_cases i
  · change ∫ s in Ioc 0 r, 45 / 100 * (Er s ^ 2 * √(Er s)) ≤ 1 / 2
    rw [integral_const_mul]; linarith [i52 h]
  · change ∫ s in Ioc 0 r, 12 / 10 * (s ^ 5 * Er s ^ 5) * (Er s ^ 2 * √(Er s)) ≤ 2 * (r ^ 5 * Er r ^ 5) / 2
    refine (up_le (q := fun s => 12 / 10 * (r ^ 5 * Er r ^ 5) * (Er s ^ 2 * √(Er s))) h cc1 (continuousOn_const.mul ((Er_ct.pow 2).mul sE_ct)) fun s hs l => ?_).trans ?_
    · have := E0 hs; have := sE0 hs; have := pow_le_pow_left₀ (by positivity) (rho_mono hs l) 5; rw [mul_pow, mul_pow] at this; gcongr
    · rw [integral_const_mul]; have := mul_le_mul_of_nonneg_left (i52 h) (by positivity : 0 ≤ 12 / 10 * (r ^ 5 * Er r ^ 5)); have : 0 < r ^ 5 * Er r ^ 5 := by positivity
      linarith
  · change ∫ s in Ioi r, 1 / 1000 * Er s ^ (2 + 2) ≤ 1 / 1000 * Er r ^ 3 / 2
    rw [integral_const_mul, (dn 2 h).2]; have : 0 < Er r ^ 3 := by positivity
    norm_num; linarith
  · change ∫ s in Ioc 0 r, 12 / 10000 * (s ^ 6 * Er s ^ 6) ≤ 1 / 1000 * (r ^ 6 * Er r ^ 4) / 2
    refine (up_le (q := fun _ => 12 / 10000 * (r ^ 6 * Er r ^ 6)) h cc3 continuousOn_const fun s hs l => ?_).trans ?_
    · have := E0 hs; have := pow_le_pow_left₀ (by positivity) (rho_mono hs l) 6; rw [mul_pow, mul_pow] at this; gcongr
    · rw [setIntegral_const, Real.volume_real_Ioc_of_le h.le, smul_eq_mul]
      have := mul_le_mul_of_nonneg_left (rE4 h) (by positivity : 0 ≤ r ^ 6 * Er r ^ 4); have : 0 < r ^ 6 * Er r ^ 4 := by positivity
      nlinarith
  · change ∫ s in Ioi r, 5 / 10000 * Er s ^ (6 + 2) ≤ 1 / 4000 * Er r ^ 6 / 2
    rw [integral_const_mul, (dn 6 h).2]; have a : Er r ^ 7 ≤ Er r ^ 6 := pow_le_pow_of_le_one E.le (E1 h) (by norm_num); have : 0 < Er r ^ 6 := by positivity
    norm_num; linarith
  · change ∫ s in Ioc 0 r, 27 / 100000 * (s ^ 4 * Er s ^ 6) ≤ 1 / 4000 * (r ^ 5 * Er r ^ 5) / 2
    rw [integral_const_mul, up_eq (q := fun s => s ^ 4 * Er s ^ 6) (Q := fun s => (s * Er s) ^ 5 / 5) h (fun s hs => ((((hasDerivAt_id' s).fun_mul (Er_d hs)).fun_pow 5).div_const 5).congr_deriv ?_) ((idc.pow 4).mul (Er_ct.pow 6))]
    · have : 0 < (r * Er r) ^ 5 := by positivity
      rw [← mul_pow]; norm_num; linarith
    · have : 1 - s * Er s = Er s := by have p := Er_p hs; unfold Er; field_simp; ring
      calc _ = (s * Er s) ^ 4 * (Er s * (1 - s * Er s)) := by push_cast; ring
        _ = _ := by rw [this]; ring
lemma p6_0 (i : Fin 6) (r : ℝ) (h : 0 < r) : 0 < pp6 i r := by have := E0 h; fin_cases i <;> (simp only [pp6]; first | exact one_pos | (change 0 < _ * _; positivity))
lemma p6_c (i : Fin 6) : ContinuousOn (pp6 i) (Ioi 0) := by
  have e : ContinuousOn Er (Ioi 0) := Er_ct.mono Ioi_subset_Ici_self
  have d : ContinuousOn (fun r : ℝ => r) (Ioi 0) := continuousOn_id
  fin_cases i
  · exact continuousOn_const
  · exact continuousOn_const.mul ((d.pow 5).mul (e.pow 5))
  · exact continuousOn_const.mul (e.pow 3)
  · exact continuousOn_const.mul ((d.pow 6).mul (e.pow 4))
  · exact continuousOn_const.mul (e.pow 6)
  · exact continuousOn_const.mul ((d.pow 5).mul (e.pow 5))
end
/-! ### the equations are linear and even -/
section
variable (w r : ℝ) (F F' : Fin 6 → ℝ)
lemma hp_s : hp w r (F - F') = hp w r F - hp w r F' := by unfold hp; simp only [Pi.sub_apply]; ring
lemma hz_s : hz w r (F - F') = hz w r F - hz w r F' := by unfold hz; simp only [Pi.sub_apply]; ring
lemma PP_s : PP w r (F - F') = PP w r F - PP w r F' := by unfold PP; rw [hp_s]; simp only [Pi.sub_apply]; ring
lemma Yt_s : Yt w r (F - F') = Yt w r F - Yt w r F' := by unfold Yt; rw [PP_s]; ring
lemma Xt_s : Xt w r (F - F') = Xt w r F - Xt w r F' := by unfold Xt; rw [hp_s, hz_s]; ring
lemma ta_s : ta w r (F - F') = ta w r F - ta w r F' := by unfold ta; rw [Yt_s]; simp only [Pi.sub_apply]; ring
lemma al_s : al w r (F - F') = al w r F - al w r F' := by unfold al; rw [Xt_s]; simp only [Pi.sub_apply]; ring
lemma Om_s : Om w r (F - F') = Om w r F - Om w r F' := by unfold Om; rw [ta_s]; simp only [Pi.sub_apply]; ring
lemma s1_s : s1 w r (F - F') = s1 w r F - s1 w r F' := by unfold s1; rw [Om_s]; simp only [Pi.sub_apply]; ring
lemma e2_s : e2 w r (F - F') = e2 w r F - e2 w r F' := by unfold e2; rw [ta_s]; simp only [Pi.sub_apply]; ring
lemma f2_s : f2 w r (F - F') = f2 w r F - f2 w r F' := by unfold f2; rw [hp_s, e2_s, s1_s]; ring
lemma dd_s : dd w r (F - F') = dd w r F - dd w r F' := by
  funext i; rw [Pi.sub_apply]
  fin_cases i
  · change 1 / vv r * (s1 w r (F - F') * _ + _ * f2 w r (F - F') * _) = 1 / vv r * (s1 w r F * _ + _ * f2 w r F * _) - 1 / vv r * (s1 w r F' * _ + _ * f2 w r F' * _); rw [s1_s, f2_s]; ring
  · change -(1 / vv r) * (_ * f2 w r (F - F') * _ + s1 w r (F - F') * _) = -(1 / vv r) * (_ * f2 w r F * _ + s1 w r F * _) - -(1 / vv r) * (_ * f2 w r F' * _ + s1 w r F' * _); rw [s1_s, f2_s]; ring
  · change (F 3 - F' 3) / r ^ 6 = F 3 / r ^ 6 - F' 3 / r ^ 6; ring
  · change r ^ 5 * qd r * Yt w r (F - F') + 4 * r ^ 6 * (F 2 - F' 2) / qa r * _ = r ^ 5 * qd r * Yt w r F + 4 * r ^ 6 * F 2 / qa r * _ - (r ^ 5 * qd r * Yt w r F' + 4 * r ^ 6 * F' 2 / qa r * _); rw [Yt_s]; ring
  · change 2 * r * (-4 * _ * al w r (F - F') + 8 * _ * ta w r (F - F') + 16 * _ * (al w r (F - F') + -1 * ta w r (F - F')) + 4 * (F 2 - F' 2) * _) = 2 * r * (-4 * _ * al w r F + 8 * _ * ta w r F + 16 * _ * (al w r F + -1 * ta w r F) + 4 * F 2 * _) - 2 * r * (-4 * _ * al w r F' + 8 * _ * ta w r F' + 16 * _ * (al w r F' + -1 * ta w r F') + 4 * F' 2 * _); rw [al_s, ta_s]; ring
  · change r ^ 4 * Om w r (F - F') = r ^ 4 * Om w r F - r ^ 4 * Om w r F'; rw [Om_s]; ring
end
end LCC17
