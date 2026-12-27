import LCC17_Low
/-! Sums over a ball; how little matter moves against the slices, and how little it is moved. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC17
open LCC1 LCC2 LCC3 LCC16
open LCC14 hiding sl rate
open LCC10 (Shape)
lemma vol3 (x : Space) {r : ℝ} (h : 0 ≤ r) : (volume : Measure Space).real (Metric.closedBall x r) = r ^ 3 * (Real.pi * 4 / 3) := by
  have := EuclideanSpace.volume_closedBall_fin_three x r
  rw [Measure.real, this, ENNReal.toReal_mul, ENNReal.toReal_pow, ENNReal.toReal_ofReal h, ENNReal.toReal_ofReal (by positivity)]
/-- what is no more than C, and nothing beyond 3.4, sums to no more than 170 C -/
lemma sum_le {f : Space → ℝ} {C : ℝ} (C0 : 0 ≤ C) (I : Integrable f) (o : ∀ x, rr ≤ ‖x‖ ^ 2 → f x = 0) (b : ∀ x ∉ Z0, f x ≤ C) : ∫ x, f x ≤ 170 * C := by
  have nz : ∀ᵐ x : Space, x ∉ Z0 := by rw [ae_iff]; simpa using Z0_null
  have m : MeasurableSet (Metric.closedBall (0 : Space) (34 / 10)) := measurableSet_closedBall
  have fin : (volume : Measure Space) (Metric.closedBall (0 : Space) (34 / 10)) ≠ ⊤ := measure_closedBall_lt_top.ne
  have k : ∫ x, f x ≤ ∫ x, (Metric.closedBall (0 : Space) (34 / 10)).indicator (fun _ => C) x := by
    refine integral_mono_ae I ((integrable_indicator_iff m).2 (integrableOn_const fin)) (nz.mono fun x hx => ?_)
    by_cases q : x ∈ Metric.closedBall (0 : Space) (34 / 10)
    · rw [indicator_of_mem q]; exact b x hx
    · rw [indicator_of_notMem q, o x (by
        have : 34 / 10 < ‖x‖ := by simpa using q
        unfold rr; nlinarith)]
  refine k.trans ?_
  rw [integral_indicator m, setIntegral_const, vol3 _ (by norm_num), smul_eq_mul]
  refine mul_le_mul_of_nonneg_right ?_ C0
  have := Real.pi_lt_d2; norm_num at this ⊢; linarith
section
variable {e : Event} (h : place e ∉ Z0)
include h
lemma E3 (e : Event) : 0 ≤ Er ‖place e‖ ^ 3 := by have := (e_E e).1; positivity
lemma v2_b (w : Iw) : |Vv (far2 e) 2 w| ≤ 6 / 1000 * Er ‖place e‖ ^ 3 := by have := (ev_2 (up0 h)).1 w; rwa [sq_far] at this
/-- matter goes along with the drift, but for a millionth -/
lemma along_b (g : Fin 2) : ‖Xi g (far2 e) + Vv (far2 e) 2‖ ≤ 62 / 10000000000 * Er ‖place e‖ ^ 3 := (ContinuousMap.norm_le _ (by have := E3 h e; positivity)).2 fun w => by
  have p := up0 h; have k := ka_b g p; have v := v2_b h w; have w1 := wk (w := w) w.2 g p
  have i := (Iv_u (ka_b g p)).2 w
  have n : ((w : ℝ) ^ 2 - ka g (far2 e)) ≠ 0 := by linarith
  have e1 : (Xi g (far2 e) + Vv (far2 e) 2) w = -(ka g (far2 e)) / ((w : ℝ) ^ 2 - ka g (far2 e)) * Vv (far2 e) 2 w := by
    change -((w : ℝ) * w * (Iv (ka g (far2 e)) w * Vv (far2 e) 2 w)) + Vv (far2 e) 2 w = _
    rw [i]; field_simp; ring
  have q : |-(ka g (far2 e)) / ((w : ℝ) ^ 2 - ka g (far2 e))| ≤ 102 / 100000000 := by
    rw [abs_div, abs_neg, abs_of_pos (by linarith : 0 < (w : ℝ) ^ 2 - ka g (far2 e)), div_le_iff₀ (by linarith)]; linarith
  rw [e1, Real.norm_eq_abs, abs_mul]
  calc _ ≤ 102 / 100000000 * (6 / 1000 * Er ‖place e‖ ^ 3) := mul_le_mul q v (abs_nonneg _) (by norm_num)
    _ ≤ _ := by have := E3 h e; linarith
/-- the way matter is moved -/
lemma Xi_n (g : Fin 2) : ‖Xi g (far2 e)‖ ≤ 61 / 10000 * Er ‖place e‖ ^ 3 := by
  have p := up0 h
  have a := along_b h g; have b : ‖Vv (far2 e) 2‖ ≤ 6 / 1000 * Er ‖place e‖ ^ 3 := (ContinuousMap.norm_le _ (by have := E3 h e; positivity)).2 fun w => v2_b h w
  have : Xi g (far2 e) = (Xi g (far2 e) + Vv (far2 e) 2) - Vv (far2 e) 2 := by abel
  rw [this]; refine (norm_sub_le _ _).trans ((add_le_add a b).trans ?_); have := E3 h e; linarith
omit h in
lemma zA_2 (e : Event) : ∑ i, (zA i e * zA i e) ≤ ‖place e‖ ^ 4 := by
  have : ‖place e‖ ^ 2 = place e 0 * place e 0 + (place e 1 * place e 1 + place e 2 * place e 2) := by rw [LCC16.nsq, Fin.sum_univ_three]; ring
  rw [show ‖place e‖ ^ 4 = (‖place e‖ ^ 2) ^ 2 by ring, this, Fin.sum_univ_three]
  change place e 2 * -place e 1 * (place e 2 * -place e 1) + place e 2 * place e 0 * (place e 2 * place e 0) + place e 2 * 0 * (place e 2 * 0) ≤ _
  nlinarith [mul_self_nonneg (place e 0 * place e 0 + place e 1 * place e 1), mul_self_nonneg (place e 2 * place e 2), mul_nonneg (add_nonneg (mul_self_nonneg (place e 0)) (mul_self_nonneg (place e 1))) (mul_self_nonneg (place e 2))]
omit h in
/-- an arrow that turns, from what goes with it -/
lemma arrow {a C : ℝ} (C0 : 0 ≤ C) (b : |a| ≤ C * Er ‖place e‖ ^ 3) : ∑ i, (a * zA i e) * (a * zA i e) ≤ C ^ 2 := by
  obtain ⟨E, E', rE⟩ := e_E e
  have : ∑ i, (a * zA i e) * (a * zA i e) = a ^ 2 * ∑ i, zA i e * zA i e := by rw [Finset.mul_sum]; exact Finset.sum_congr rfl fun i _ => by ring
  have a2 : a ^ 2 ≤ (C * Er ‖place e‖ ^ 3) ^ 2 := by rw [← sq_abs]; gcongr
  rw [this]
  calc _ ≤ (C * Er ‖place e‖ ^ 3) ^ 2 * ‖place e‖ ^ 4 := mul_le_mul a2 (zA_2 e) (Finset.sum_nonneg fun i _ => mul_self_nonneg _) (by positivity)
    _ = C ^ 2 * ((‖place e‖ * Er ‖place e‖) ^ 4 * Er ‖place e‖ ^ 2) := by ring
    _ ≤ C ^ 2 * (1 * 1) := by gcongr; exact pow_le_one₀ (by positivity) rE; exact pow_le_one₀ E.le E'
    _ = _ := by ring
/-- how fast matter moves against the slices -/
lemma gait_b (g : Fin 2) : ∑ i, gait (rip 0) g e i * gait (rip 0) g e i ≤ (124 / 10000000000) ^ 2 := by
  simp only [gt_e h]
  refine arrow (by norm_num) ((sw_b 1 (e 0) _).trans ?_)
  have := along_b h g; linarith
lemma x_b (g : Fin 2) : ∑ i, (rip 0).x g e i * (rip 0).x g e i ≤ (61 / 10000) ^ 2 := by
  simp only [x_v h]
  refine arrow (by norm_num) ((sw_b 0 (e 0) _).trans ?_)
  rw [pow_zero, one_mul]; exact Xi_n h g
end
end LCC17
