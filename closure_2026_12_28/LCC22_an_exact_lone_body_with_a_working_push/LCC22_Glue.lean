import LCC22_Shell
import LCC22_Prof
/-! THE WHOLE PROFILE: inside and outside glued at the matter's edge. It obeys every relation in `Prof`. -/
open MeasureTheory Set Filter Topology
namespace LCC22
section
variable {e d : ℝ} (n : Num e d)
include n
lemma Zo_eq (t : ℝ) : e * sk e d * Zo e d t = max (Qn e d / t ^ 2 - 1) 0 := by
  have := n.e0.ne'; have := (sk_pos n).ne'; unfold Zo; field_simp
lemma Zo_go (t : ℝ) : Zo e d t * (Qn e d / t ^ 2 - 1 - e * sk e d * Zo e d t) = 0 := by
  have h := Zo_eq n t
  rcases le_total (Qn e d / t ^ 2 - 1) 0 with q | q
  · rw [max_eq_right q] at h
    rw [(mul_eq_zero.1 h).resolve_left (mul_pos n.e0 (sk_pos n)).ne', zero_mul]
  · rw [max_eq_left q] at h; rw [h]; ring
lemma zo_D {t : ℝ} (h : d < t) (h2 : t ≠ √(Qn e d)) : ∃ z', HasDerivAt (zo e d) z' t ∧ e * sk e d * (zo e d t * z') = -(zo e d t * (Qn e d / t ^ 2 + 1)) := by
  have t0 : 0 < t := n.d0.trans h; have s0 := (sk_pos n).ne'; have e0 := n.e0.ne'; have h0 := t0.ne'
  rcases lt_or_gt_of_ne h2 with q | q
  · have a : HasDerivAt (fun v : ℝ => (Qn e d / v - v) / (e * sk e d)) ((-(Qn e d / t ^ 2) - 1) / (e * sk e d)) t := by
      have := (((hasDerivAt_id t).fun_inv h0).const_mul (Qn e d)).fun_sub (hasDerivAt_id t)
      refine (HasDerivAt.congr_deriv (f := fun v : ℝ => Qn e d / v - v) this ?_).div_const _
      simp only [id_eq]; ring
    refine ⟨_, a.congr_of_eventuallyEq ?_, by field_simp; ring⟩
    filter_upwards [Ioo_mem_nhds t0 q] with v hv
    have v2 : v ^ 2 < Qn e d := (Real.lt_sqrt hv.1.le).1 hv.2
    unfold zo; rw [max_eq_left]
    rw [sub_nonneg, le_div_iff₀ hv.1]; nlinarith
  · refine ⟨0, (hasDerivAt_const t (0 : ℝ)).congr_of_eventuallyEq ?_, ?_⟩
    · filter_upwards [Ioi_mem_nhds q] with v hv
      have v0 : 0 < v := (Real.sqrt_nonneg _).trans_lt hv
      have v2 : Qn e d < v ^ 2 := (Real.sqrt_lt' v0).1 hv
      unfold zo; rw [max_eq_right, zero_div]
      rw [sub_nonpos, div_le_iff₀ v0]; nlinarith
    · have v2 : Qn e d < t ^ 2 := (Real.sqrt_lt' t0).1 q
      have : zo e d t = 0 := by
        unfold zo; rw [max_eq_right, zero_div]; rw [sub_nonpos, div_le_iff₀ t0]; nlinarith
      rw [this]; ring
lemma al_Xo {t : ℝ} (h : d ≤ t) : al e d t = t * (2 * So e d t * t * Xo e d t + e * (t * Zo e d t) ^ 2) := by
  have t0 : 0 < t := n.d0.trans_le h
  have s0 := (So_pos n h).ne'; have h0 := t0.ne'
  rw [← zo_Zo t0]; unfold Xo; field_simp; ring
lemma Xo_D {t : ℝ} (h : d < t) (h2 : t ≠ √(Qn e d)) : HasDerivAt (Xo e d) (dXo e d t) t := by
  have t0 : 0 < t := n.d0.trans h; have s0 := (So_pos n h.le).ne'; have h0 := t0.ne'; have k0 := (sk_pos n).ne'
  obtain ⟨z', D, hz⟩ := zo_D n h h2
  have a := ((al_D n h).fun_div (hasDerivAt_id t) h0).fun_sub ((D.fun_pow 2).const_mul e)
  have b := ((So_D n h).const_mul 2).fun_mul (hasDerivAt_id t)
  refine HasDerivAt.congr_deriv (f := Xo e d) (a.fun_div b (mul_ne_zero (mul_ne_zero two_ne_zero s0) h0)) ?_
  have hA := al_Xo n h.le; have hg := Zo_go n t
  have hm : e * (((2 : ℕ) : ℝ) * zo e d t ^ (2 - 1) * z') = -(2 * t * (2 * Zo e d t + e * sk e d * Zo e d t ^ 2) / sk e d) := by
    rw [zo_Zo t0] at hz ⊢
    push_cast
    rw [eq_neg_iff_add_eq_zero, ← eq_neg_iff_add_eq_zero, ← neg_div, eq_div_iff k0]
    linear_combination 2 * hz - 2 * t * hg
  rw [hm, hA, zo_Zo t0]; unfold dXo
  simp only [id_eq]
  generalize So e d t = S at *; generalize Xo e d t = X at *; generalize Zo e d t = Z at *; generalize sk e d = s at *
  field_simp; ring
omit n in
lemma Oo_D {t : ℝ} (n : Num e d) (h : 0 < t) : HasDerivAt (Oo e d) (-2 * Oo e d t / t) t := by
  have k0 := (sk_pos n).ne'; have h0 := h.ne'
  refine HasDerivAt.congr_deriv (f := Oo e d) ((hasDerivAt_const t (Qn e d)).fun_div (((hasDerivAt_id t).fun_pow 2).const_mul (sk e d)) (mul_ne_zero k0 (pow_ne_zero 2 h0))) ?_
  unfold Oo; simp only [id_eq]; push_cast; field_simp; ring

/-! ### continuity from the edge on, and the values at the edge -/
omit n in
lemma id0 (n : Num e d) : ∀ t ∈ Ici d, (t : ℝ) ≠ 0 := fun _ h => (n.d0.trans_le h).ne'
lemma So_co : ContinuousOn (So e d) (Ici d) := (continuousOn_const.sub ((al_c n).continuousOn.div continuousOn_id (id0 n))).sqrt
lemma zo_co : ContinuousOn (zo e d) (Ici d) := (zo_c n).continuousOn.congr fun v hv => by simp only [max_eq_left (show d ≤ v from hv)]
lemma Xo_co : ContinuousOn (Xo e d) (Ici d) :=
  (((al_c n).continuousOn.div continuousOn_id (id0 n)).sub (continuousOn_const.mul ((zo_co n).pow 2))).div ((continuousOn_const.mul (So_co n)).mul continuousOn_id) fun t h => mul_ne_zero (mul_ne_zero two_ne_zero (So_pos n h).ne') (id0 n t h)
lemma so_co : ContinuousOn (so e d) (Ici d) := (continuousOn_const.sub (So_co n)).div continuousOn_id (id0 n)
lemma Zo_co : ContinuousOn (Zo e d) (Ici d) := by
  have a : ContinuousOn (fun t => zo e d t / t) (Ici d) := (zo_co n).div continuousOn_id (id0 n)
  exact a.congr fun t h => by
    show Zo e d t = zo e d t / t
    rw [zo_Zo (n.d0.trans_le h)]; have := id0 n t h; field_simp
lemma Oo_co : ContinuousOn (Oo e d) (Ici d) := continuousOn_const.div (continuousOn_const.mul (continuousOn_id.pow 2)) fun t h => mul_ne_zero (sk_pos n).ne' (pow_ne_zero 2 (id0 n t h))
lemma K_sk : Kn e d = e * sk e d ^ 2 := by rw [sk_sq n]; rfl
lemma Zo_d : Zo e d d = sk e d * ff (Kn e d) d := by
  have hK := Kn_ok n; have k0 := (sk_pos n).ne'; have e0 := n.e0.ne'; have d0 := n.d0.ne'
  have q : Qn e d / d ^ 2 - 1 = Kn e d * ff (Kn e d) d := by unfold Qn; field_simp; ring
  unfold Zo; rw [q, max_eq_left (mul_pos hK.1 (ff_pos hK d)).le]
  rw [div_eq_iff (mul_ne_zero e0 k0)]; nth_rw 1 [K_sk n]; ring
lemma Oo_d : Oo e d d = (1 + Kn e d * ff (Kn e d) d) / sk e d := by
  have k0 := (sk_pos n).ne'; have d0 := n.d0.ne'
  unfold Oo Qn; field_simp
lemma Xo_d : Xo e d d = xx (Kn e d) d := by
  have hK := Kn_ok n; have d0 := n.d0.ne'; have s0 := (Si_d n).ne'
  unfold Xo; rw [So_d n, al_d, zo_Zo n.d0, Zo_d n, mul_div_cancel_left₀ _ d0]
  have h := i_one hK d
  rw [div_eq_iff (by positivity)]
  have k := K_sk n
  linear_combination -h + (d ^ 2 * ff (Kn e d) d ^ 2) * k
lemma so_d : so e d d = si (Kn e d) d := by
  have d0 := n.d0.ne'
  unfold so; rw [So_d n, Si_si]; field_simp; ring

/-! ### all of it -/
noncomputable def gS (e d : ℝ) : ℝ → ℝ := glue d (Si (Kn e d)) (So e d)
noncomputable def gX (e d : ℝ) : ℝ → ℝ := glue d (xx (Kn e d)) (Xo e d)
noncomputable def gs (e d : ℝ) : ℝ → ℝ := glue d (si (Kn e d)) (so e d)
noncomputable def gZ (e d : ℝ) : ℝ → ℝ := glue d (fun t => sk e d * ff (Kn e d) t) (Zo e d)
noncomputable def gO (e d : ℝ) : ℝ → ℝ := glue d (fun t => (1 + Kn e d * ff (Kn e d) t) / sk e d) (Oo e d)
noncomputable def dS (e d t : ℝ) : ℝ := if t < d then t / hy t - (xx (Kn e d) t + t * dxx (Kn e d) t) else Xo e d t
noncomputable def dX (e d t : ℝ) : ℝ := if t < d then dxx (Kn e d) t else dXo e d t
noncomputable def dO (e d t : ℝ) : ℝ := if t < d then Kn e d * f1 (Kn e d) t / sk e d else -2 * Oo e d t / t
/-- what the rest mass, and the charge, are made of -/
noncomputable def pm (e d t : ℝ) : ℝ := 2 * xx (Kn e d) t + t * dxx (Kn e d) t - t / hy t
noncomputable def qm (e d t : ℝ) : ℝ := (2 * (1 + Kn e d * ff (Kn e d) t) + t * (Kn e d * f1 (Kn e d) t)) / sk e d
lemma t2_gt : d < √(Qn e d) := (Real.lt_sqrt n.d0.le).2 (Qn_gt n)
/-- pull on the rest mass and push on the charge hold each other inside -/
lemma pq (t : ℝ) (h : 0 ≤ t) : pm e d t * xx (Kn e d) t = qm e d t * (sk e d * ff (Kn e d) t) := by
  have hK := Kn_ok n; have k0 := (sk_pos n).ne'; have x0 := (xx_pos hK t).ne'; have y0 := (hy_pos t).ne'
  have a := xx_sq hK t; have r := root1 hK h
  have b : pm e d t * xx (Kn e d) t = 2 * xx (Kn e d) t ^ 2 + t * (Kn e d * ff (Kn e d) t * f1 (Kn e d) t) - 2 * (1 - ff (Kn e d) t) := by
    unfold pm dxx; field_simp; linear_combination r
  rw [b, a]; unfold qm; field_simp; ring
theorem prof : Prof e (1 / sk e d) (kn e d) d (√(Qn e d)) (gS e d) (gX e d) (gs e d) (gZ e d) (gO e d) (dS e d) (dX e d) (dO e d) (pm e d) (qm e d) := by
  have hK := Kn_ok n; have k0 := sk_pos n; have d0 := n.d0; have t2 := t2_gt n
  have fc := ff_c hK; have xc := xx_c hK; have yc := hy_c; have gc := f1_c hK
  have y0 : ∀ t, hy t ≠ 0 := fun t => (hy_pos t).ne'
  have x0 : ∀ t, xx (Kn e d) t ≠ 0 := fun t => (xx_pos hK t).ne'
  refine ⟨⟨one_div_pos.2 k0, kn_pos n, d0, t2⟩, glue_c (Si_c hK) (So_co n) (So_d n).symm, glue_c xc (Xo_co n) (Xo_d n).symm, glue_c (si_c hK) (so_co n) (so_d n).symm, glue_c (by fun_prop) (Zo_co n) (Zo_d n).symm,
    glue_c (by fun_prop) (Oo_co n) (Oo_d n).symm, by unfold pm dxx; fun_prop (disch := assumption), by unfold qm; fun_prop, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_⟩
  · intro t h
    rcases le_or_gt t d with q | q
    · unfold gS; rw [glue_lo q]; exact Si_pos hK h (q.trans n.d1)
    · unfold gS; rw [glue_hi q]; exact So_pos n q.le
  · intro t h
    rcases le_or_gt t d with q | q
    · unfold gS gs; rw [glue_lo q, glue_lo q]; exact Si_si t
    · unfold gS gs; rw [glue_hi q, glue_hi q]; unfold so; have := (d0.trans q).ne'; field_simp; ring
  · intro t h
    rcases le_or_gt t d with q | q
    · unfold gs; rw [glue_lo q]; exact si_nn hK h
    · unfold gs; rw [glue_hi q]; exact div_nonneg (by have := So_le n q.le; linarith) h
  · intro t h
    rcases le_or_gt t d with q | q
    · unfold gO; rw [glue_lo q]; exact div_pos (one_f hK t) k0
    · unfold gO; rw [glue_hi q]; exact div_pos (Qn_pos n) (by positivity)
  · intro t h h1 h2
    rcases lt_or_gt_of_ne h1 with q | q
    · unfold dS dX dO; rw [ite_eq_left q, ite_eq_left q, ite_eq_left q]
      exact ⟨glue_Dlo q (Si_D hK h), glue_Dlo q (xx_D hK h), glue_Dlo q ((((ff_D hK h).const_mul _).const_add 1).div_const _)⟩
    · unfold dS dX dO; rw [ite_eq_right (not_lt.2 q.le), ite_eq_right (not_lt.2 q.le), ite_eq_right (not_lt.2 q.le)]
      exact ⟨glue_Dhi q (So_D n q), glue_Dhi q (Xo_D n q h2), glue_Dhi q (Oo_D n h)⟩
  · intro t h
    rcases le_or_gt t d with q | q
    · unfold gS gX gZ; rw [glue_lo q, glue_lo q, glue_lo q]
      have a := i_one hK t; have b := K_sk n
      linear_combination a - (t ^ 2 * ff (Kn e d) t ^ 2) * b
    · unfold gS gX gZ; rw [glue_hi q, glue_hi q, glue_hi q]
      have a := al_Xo n q.le; have b := So_sq n q.le
      rw [a] at b; have h0 := h.ne'
      rw [b]; field_simp; ring
  · intro t h h1 h2
    rcases lt_or_gt_of_ne h1 with q | q
    · unfold gS gX gZ dS dX; rw [glue_lo q.le, glue_lo q.le, glue_lo q.le, ite_eq_left q, ite_eq_left q, Si_f hK h.le]
      have a := xx_sq hK t; have b := K_sk n; have y1 := y0 t; have k1 := k0.ne'
      rw [show hy t * (2 * ff (Kn e d) t - 1) * (xx (Kn e d) t + (t / hy t - (xx (Kn e d) t + t * dxx (Kn e d) t)) + t * dxx (Kn e d) t) = t * (2 * ff (Kn e d) t - 1) by field_simp; ring, a,
        show 2 * (1 / sk e d) * t * (sk e d * ff (Kn e d) t) = 2 * t * ff (Kn e d) t by field_simp]
      linear_combination (t * ff (Kn e d) t ^ 2) * b
    · unfold gS gX gZ dS dX; rw [glue_hi q, glue_hi q, glue_hi q, ite_eq_right (not_lt.2 q.le), ite_eq_right (not_lt.2 q.le)]
      have s0 := (So_pos n q.le).ne'; have h0 := h.ne'; have k1 := k0.ne'
      unfold dXo; field_simp; ring
  · intro t h
    rcases le_or_gt t d with q | q
    · unfold gZ gO; rw [glue_lo q, glue_lo q]
      have b := K_sk n; have k1 := k0.ne'
      have a : (1 + Kn e d * ff (Kn e d) t) / sk e d - 1 / sk e d = e * (sk e d * ff (Kn e d) t) := by
        rw [← sub_div, div_eq_iff k1]; linear_combination (ff (Kn e d) t) * b
      show e * (sk e d * ff (Kn e d) t) = max ((1 + Kn e d * ff (Kn e d) t) / sk e d - 1 / sk e d) 0
      rw [a, max_eq_left (mul_pos n.e0 (mul_pos k0 (ff_pos hK t))).le]
    · unfold gZ gO; rw [glue_hi q, glue_hi q]
      have k1 := k0.ne'; have h0 := h.ne'
      have a : Oo e d t - 1 / sk e d = 1 / sk e d * (Qn e d / t ^ 2 - 1) := by unfold Oo; field_simp
      rw [a, show (0 : ℝ) = 1 / sk e d * 0 by ring, ← mul_max_of_nonneg _ _ (one_div_pos.2 k0).le, ← Zo_eq n t]; field_simp
  · intro t h
    rcases le_or_gt t d with q | q
    · unfold gO; rw [glue_lo q]
      show (1 + Kn e d * ff (Kn e d) t) / sk e d < 1 / sk e d * (1 + e * kn e d)
      rw [one_div_mul_eq_div, div_lt_div_iff_of_pos_right k0]
      have := mul_lt_mul_of_pos_left (ff_lt hK h) hK.1
      show 1 + Kn e d * ff (Kn e d) t < 1 + Kn e d; linarith
    · unfold gO; rw [glue_hi q]
      show Qn e d / (sk e d * t ^ 2) < 1 / sk e d * (1 + e * kn e d)
      rw [one_div_mul_eq_div, div_lt_div_iff₀ (by positivity) k0]
      have a := mul_lt_mul_of_pos_left (ff_lt hK d0) hK.1
      have b : d ^ 2 ≤ t ^ 2 := pow_le_pow_left₀ d0.le q.le 2
      have c : Qn e d < (1 + Kn e d) * t ^ 2 := by
        unfold Qn
        have d2 := pow_pos d0 2
        calc d ^ 2 * (1 + Kn e d * ff (Kn e d) d) < d ^ 2 * (1 + Kn e d) := mul_lt_mul_of_pos_left (by linarith) d2
          _ ≤ t ^ 2 * (1 + Kn e d) := mul_le_mul_of_nonneg_right b (by linarith [hK.1])
          _ = _ := mul_comm _ _
      calc Qn e d * sk e d < (1 + Kn e d) * t ^ 2 * sk e d := mul_lt_mul_of_pos_right c k0
        _ = (1 + e * kn e d) * (sk e d * t ^ 2) := by unfold Kn; ring
  · intro t h q
    unfold gX gO dS dO; rw [glue_lo q.le, glue_lo q.le, ite_eq_left q, ite_eq_left q]
    have k1 := k0.ne'
    exact ⟨by unfold pm; ring, by unfold qm; field_simp⟩
  · intro t q h2
    unfold gX gO dS dO; rw [glue_hi q, glue_hi q, ite_eq_right (not_lt.2 q.le), ite_eq_right (not_lt.2 q.le)]
    have h0 := (d0.trans q).ne'
    exact ⟨sub_self _, by field_simp; ring⟩
  · intro t h q
    unfold gX gZ; rw [glue_lo q, glue_lo q]; exact pq n t h.le
/-- the push acts up to the edge t2, and no further -/
lemma acts_t {t : ℝ} (h : 0 < t) : 1 / sk e d < gO e d t ↔ t < √(Qn e d) := by
  have hK := Kn_ok n; have k0 := sk_pos n
  rcases le_or_gt t d with q | q
  · unfold gO; rw [glue_lo q, div_lt_div_iff_of_pos_right k0]
    have := mul_pos hK.1 (ff_pos hK t)
    exact ⟨fun _ => q.trans_lt (t2_gt n), fun _ => by linarith⟩
  · unfold gO; rw [glue_hi q, Real.lt_sqrt h.le]; unfold Oo
    rw [div_lt_div_iff₀ k0 (by positivity)]
    constructor
    · intro a; nlinarith
    · intro a; nlinarith
end
end LCC22
