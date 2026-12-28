import LCC22_In
/-! THE PROFILE OUTSIDE THE MATTER, where the push goes on for a while, and the two profiles glued at the matter's edge. -/
open MeasureTheory Set Filter Topology
namespace LCC22
/-- i up to d, o from there on -/
noncomputable def glue (d : ℝ) (i o : ℝ → ℝ) (t : ℝ) : ℝ := if t ≤ d then i t else o (max t d)
section
variable {d t v : ℝ} {i o : ℝ → ℝ}
lemma glue_lo (h : t ≤ d) : glue d i o t = i t := ite_eq_left h
lemma glue_hi (h : d < t) : glue d i o t = o t := by unfold glue; rw [ite_eq_right (not_le.2 h), max_eq_left h.le]
lemma glue_c (ci : Continuous i) (co : ContinuousOn o (Ici d)) (h : i d = o d) : Continuous (glue d i o) := by
  have c : Continuous fun t => o (max t d) := co.comp_continuous (continuous_id.max continuous_const) fun t => le_max_right t d
  exact Continuous.if_le ci c continuous_id continuous_const fun t ht => by
    have ht : t = d := ht
    rw [ht, max_self, h]
lemma glue_Dlo (h : t < d) (D : HasDerivAt i v t) : HasDerivAt (glue d i o) v t :=
  D.congr_of_eventuallyEq (by filter_upwards [Iio_mem_nhds h] with y hy using glue_lo (le_of_lt hy))
lemma glue_Dhi (h : d < t) (D : HasDerivAt o v t) : HasDerivAt (glue d i o) v t :=
  D.congr_of_eventuallyEq (by filter_upwards [Ioi_mem_nhds h] with y hy using glue_hi hy)
end

/-! ### inside -/
section
variable {K : ℝ} (hK : 0 < K ∧ K ≤ 5 / 4)
noncomputable def Si (K t : ℝ) : ℝ := hy t - t * xx K t
noncomputable def si (K t : ℝ) : ℝ := xx K t - t / (1 + hy t)
noncomputable def dxx (K t : ℝ) : ℝ := K * ff K t * f1 K t / xx K t
lemma hy_pos (t : ℝ) : 0 < hy t := zero_lt_one.trans_le (hy_one t)
include hK
lemma xx_pos (t : ℝ) : 0 < xx K t := zero_lt_one.trans_le (xx_one hK t)
lemma xx_D {t : ℝ} (h : 0 < t) : HasDerivAt (xx K) (dxx K t) t := by
  have a := (((ff_D hK h).fun_pow 2).const_mul K).const_add 1
  have p : 1 + K * ff K t ^ 2 ≠ 0 := by have := hK.1; positivity
  refine HasDerivAt.congr_deriv (f := xx K) (a.sqrt p) ?_
  have := (xx_pos hK t).ne'
  unfold dxx; change _ / (2 * xx K t) = _; push_cast; field_simp
lemma Si_c : Continuous (Si K) := by have := hy_c; have := xx_c hK; unfold Si; fun_prop
lemma si_c : Continuous (si K) := by
  have := hy_c; have := xx_c hK
  have n0 : ∀ t, 1 + hy t ≠ 0 := fun t => (by have := hy_pos t; positivity)
  unfold si; fun_prop (disch := assumption)
lemma Si_D {t : ℝ} (h : 0 < t) : HasDerivAt (Si K) (t / hy t - (xx K t + t * dxx K t)) t :=
  HasDerivAt.congr_deriv (f := Si K) ((hy_D t).fun_sub ((hasDerivAt_id t).fun_mul (xx_D hK h))) (by simp)
omit hK in
lemma Si_si (t : ℝ) : Si K t = 1 - t * si K t := by
  have a := hy_sq t; have b : 1 + hy t ≠ 0 := by have := hy_pos t; positivity
  unfold Si si; field_simp; linear_combination a
lemma si_nn {t : ℝ} (h : 0 ≤ t) : 0 ≤ si K t := by
  have a := hy_sq t; have b := hy_pos t; have c := xx_one hK t
  have : t / (1 + hy t) ≤ 1 := by rw [div_le_one (by positivity)]; nlinarith
  unfold si; linarith
lemma Si_f {t : ℝ} (h : 0 ≤ t) : Si K t = hy t * (2 * ff K t - 1) := by unfold Si; rw [← root1 hK h]; ring
lemma ff_ge {t : ℝ} (h : 0 ≤ t) : 1 - t ≤ ff K t := by
  have a := root1 hK h; have b := xx_le hK h; have c := hy_one t; have o := ff_one hK h
  nlinarith [mul_le_mul_of_nonneg_left b h]
lemma Si_pos {t : ℝ} (h : 0 ≤ t) (h1 : t ≤ 1 / 10) : 0 < Si K t := by
  rw [Si_f hK h]; exact mul_pos (hy_pos t) (by have := ff_ge hK h; linarith)
lemma i_one (t : ℝ) : Si K t ^ 2 + 2 * Si K t * t * xx K t + K * t ^ 2 * ff K t ^ 2 = 1 := by
  have a := hy_sq t; have b := xx_sq hK t
  unfold Si; linear_combination a - t ^ 2 * b
end

/-! ### outside -/
/-- the numbers of the ball: e = eps, d: how deep it is -/
structure Num (e d : ℝ) : Prop where
  e0 : 0 < e
  e1 : e ≤ 1 / 2
  d0 : 0 < d
  d1 : d ≤ 1 / 10
noncomputable def kn (e d : ℝ) : ℝ := 1 / ((1 - e) * (1 - d) ^ 2)
noncomputable def Kn (e d : ℝ) : ℝ := e * kn e d
noncomputable def sk (e d : ℝ) : ℝ := √(kn e d)
/-- the square of the size of the push's edge -/
noncomputable def Qn (e d : ℝ) : ℝ := d ^ 2 * (1 + Kn e d * ff (Kn e d) d)
noncomputable def zo (e d t : ℝ) : ℝ := max (Qn e d / t - t) 0 / (e * sk e d)
noncomputable def Zo (e d t : ℝ) : ℝ := max (Qn e d / t ^ 2 - 1) 0 / (e * sk e d)
noncomputable def Oo (e d t : ℝ) : ℝ := Qn e d / (sk e d * t ^ 2)
noncomputable def al (e d t : ℝ) : ℝ := d * (1 - Si (Kn e d) d ^ 2) + ∫ v in d..t, e * zo e d (max v d) ^ 2
noncomputable def So (e d t : ℝ) : ℝ := √(1 - al e d t / t)
noncomputable def Xo (e d t : ℝ) : ℝ := (al e d t / t - e * zo e d t ^ 2) / (2 * So e d t * t)
noncomputable def so (e d t : ℝ) : ℝ := (1 - So e d t) / t
noncomputable def dXo (e d t : ℝ) : ℝ := (2 / sk e d * Zo e d t + e * Zo e d t ^ 2 - Xo e d t ^ 2) / So e d t - 2 * Xo e d t / t
section
variable {e d : ℝ} (n : Num e d)
include n
lemma kn_pos : 0 < kn e d := by
  obtain ⟨e0, e1, d0, d1⟩ := n
  exact div_pos one_pos (mul_pos (by linarith) (pow_pos (by linarith) 2))
lemma kn_eq : kn e d * ((1 - e) * (1 - d) ^ 2) = 1 := by
  obtain ⟨e0, e1, d0, d1⟩ := n
  exact div_mul_cancel₀ _ (mul_pos (by linarith) (pow_pos (by linarith) 2)).ne'
lemma Kn_ok : 0 < Kn e d ∧ Kn e d ≤ 5 / 4 := by
  have k := kn_pos n; have q := kn_eq n
  obtain ⟨e0, e1, d0, d1⟩ := n
  refine ⟨mul_pos e0 k, ?_⟩
  unfold Kn kn
  rw [mul_one_div, div_le_iff₀ (mul_pos (by linarith) (pow_pos (by linarith) 2))]
  have : (81 / 100 : ℝ) ≤ (1 - d) ^ 2 := by nlinarith
  nlinarith [mul_le_mul_of_nonneg_left this (by linarith : (0 : ℝ) ≤ 1 - e)]
lemma sk_pos : 0 < sk e d := Real.sqrt_pos.2 (kn_pos n)
lemma sk_sq : sk e d ^ 2 = kn e d := Real.sq_sqrt (kn_pos n).le
lemma Qn_pos : 0 < Qn e d := mul_pos (pow_pos n.d0 2) (one_f (Kn_ok n) d)
lemma Qn_gt : d ^ 2 < Qn e d := by
  have := mul_pos (Kn_ok n).1 (ff_pos (Kn_ok n) d); have := pow_pos n.d0 2; unfold Qn; nlinarith
omit n in
lemma zo_Zo {t : ℝ} (h : 0 < t) : zo e d t = t * Zo e d t := by
  unfold zo Zo
  rw [← mul_div_assoc, mul_max_of_nonneg _ _ h.le, mul_zero]; congr 2; field_simp
lemma zo_c : Continuous fun v => zo e d (max v d) := by
  have n0 : ∀ v : ℝ, max v d ≠ 0 := fun v => (n.d0.trans_le (le_max_right v d)).ne'
  unfold zo; fun_prop (disch := assumption)
/-- the push outside is bounded -/
lemma zo_le {v : ℝ} (h : d ≤ v) : 0 ≤ zo e d v ∧ e * zo e d v ^ 2 ≤ 1 := by
  have hK := Kn_ok n; have s0 := sk_pos n; have s2 := sk_sq n; have f0 := ff_pos hK d; have f1 := ff_one hK n.d0.le
  have v0 : 0 < v := n.d0.trans_le h
  have m0 : 0 ≤ max (Qn e d / v - v) 0 := le_max_right _ _
  have m1 : max (Qn e d / v - v) 0 ≤ d * (Kn e d * ff (Kn e d) d) := by
    refine max_le ?_ (by have := n.d0; have := hK.1; positivity)
    have a : Qn e d / v ≤ Qn e d / d := div_le_div_of_nonneg_left (Qn_pos n).le n.d0 h
    have b : Qn e d / d = d * (1 + Kn e d * ff (Kn e d) d) := by unfold Qn; have := n.d0.ne'; field_simp
    rw [b] at a; linarith
  refine ⟨div_nonneg m0 (mul_pos n.e0 s0).le, ?_⟩
  have q : e * zo e d v ^ 2 = max (Qn e d / v - v) 0 ^ 2 / Kn e d := by
    unfold zo Kn; rw [← s2]; have := n.e0.ne'; have := s0.ne'; field_simp
  rw [q, div_le_one hK.1]
  have m2 : max (Qn e d / v - v) 0 ^ 2 ≤ (d * (Kn e d * ff (Kn e d) d)) ^ 2 := pow_le_pow_left₀ m0 m1 2
  refine m2.trans ?_
  have d2 : d ^ 2 ≤ 1 / 100 := by have := n.d0; have := n.d1; nlinarith
  have ff2 : ff (Kn e d) d ^ 2 ≤ 1 := by nlinarith
  have p1 : d ^ 2 * ff (Kn e d) d ^ 2 ≤ 1 / 100 * 1 := mul_le_mul d2 ff2 (sq_nonneg _) (by norm_num)
  have K0 := hK.1; have K1 := hK.2
  calc (d * (Kn e d * ff (Kn e d) d)) ^ 2 = Kn e d * (Kn e d * (d ^ 2 * ff (Kn e d) d ^ 2)) := by ring
    _ ≤ Kn e d * 1 := by
        refine mul_le_mul_of_nonneg_left ?_ K0.le
        calc Kn e d * (d ^ 2 * ff (Kn e d) d ^ 2) ≤ 5 / 4 * (1 / 100 * 1) := mul_le_mul K1 p1 (by positivity) (by norm_num)
          _ ≤ 1 := by norm_num
    _ = Kn e d := mul_one _
lemma al_c : Continuous (al e d) :=
  continuous_const.add (intervalIntegral.continuous_primitive (fun _ _ => (continuous_const.mul ((zo_c n).pow 2)).intervalIntegrable _ _) d)
lemma al_D {t : ℝ} (h : d < t) : HasDerivAt (al e d) (e * zo e d t ^ 2) t := by
  have a := ((Continuous.integral_hasStrictDerivAt (f := fun v => e * zo e d (max v d) ^ 2) (continuous_const.mul ((zo_c n).pow 2)) d t).hasDerivAt).const_add (d * (1 - Si (Kn e d) d ^ 2))
  rwa [max_eq_left h.le] at a
omit n in
lemma al_d : al e d d = d * (1 - Si (Kn e d) d ^ 2) := by unfold al; rw [intervalIntegral.integral_same, add_zero]
lemma Si_le : Si (Kn e d) d ≤ 1 := by
  rw [Si_si]; have := mul_nonneg n.d0.le (si_nn (Kn_ok n) n.d0.le); linarith
lemma Si_d : 0 < Si (Kn e d) d := Si_pos (Kn_ok n) n.d0.le n.d1
lemma al_bd {t : ℝ} (h : d ≤ t) : 0 ≤ al e d t ∧ al e d t ≤ t - d * Si (Kn e d) d ^ 2 := by
  have c : Continuous fun v => e * zo e d (max v d) ^ 2 := continuous_const.mul ((zo_c n).pow 2)
  have a0 : 0 ≤ ∫ v in d..t, e * zo e d (max v d) ^ 2 := intervalIntegral.integral_nonneg h fun v _ => mul_nonneg n.e0.le (sq_nonneg _)
  have a1 : ∫ v in d..t, e * zo e d (max v d) ^ 2 ≤ ∫ v in d..t, (1 : ℝ) :=
    intervalIntegral.integral_mono_on h (c.intervalIntegrable _ _) (continuous_const.intervalIntegrable _ _) fun v _ => (zo_le n (le_max_right v d)).2
  rw [intervalIntegral.integral_const, smul_eq_mul, mul_one] at a1
  have s0 := Si_d n; have s1 := Si_le n
  have b : 0 ≤ d * (1 - Si (Kn e d) d ^ 2) := mul_nonneg n.d0.le (by nlinarith)
  unfold al
  exact ⟨by linarith, by linarith⟩
lemma Wo {t : ℝ} (h : d ≤ t) : 0 < 1 - al e d t / t ∧ 1 - al e d t / t ≤ 1 := by
  have t0 : 0 < t := n.d0.trans_le h
  obtain ⟨a, b⟩ := al_bd n h
  have c := mul_pos n.d0 (pow_pos (Si_d n) 2)
  refine ⟨?_, by have := div_nonneg a t0.le; linarith⟩
  rw [sub_pos, div_lt_one t0]; linarith
lemma So_sq {t : ℝ} (h : d ≤ t) : So e d t ^ 2 = 1 - al e d t / t := Real.sq_sqrt (Wo n h).1.le
lemma So_pos {t : ℝ} (h : d ≤ t) : 0 < So e d t := Real.sqrt_pos.2 (Wo n h).1
lemma So_le {t : ℝ} (h : d ≤ t) : So e d t ≤ 1 := Real.sqrt_le_one.2 (Wo n h).2
lemma So_d : So e d d = Si (Kn e d) d := by
  unfold So; rw [al_d, mul_div_cancel_left₀ _ n.d0.ne', show 1 - (1 - Si (Kn e d) d ^ 2) = Si (Kn e d) d ^ 2 by ring, Real.sqrt_sq (Si_d n).le]
lemma So_D {t : ℝ} (h : d < t) : HasDerivAt (So e d) (Xo e d t) t := by
  have t0 : 0 < t := n.d0.trans h
  have a := (((al_D n h).fun_div (hasDerivAt_id t) t0.ne').const_sub 1).sqrt (Wo n h.le).1.ne'
  refine HasDerivAt.congr_deriv (f := So e d) a ?_
  have s0 := (So_pos n h.le).ne'
  unfold Xo; simp only [id_eq]; change _ / (2 * So e d t) = _; field_simp; ring
end
end LCC22
