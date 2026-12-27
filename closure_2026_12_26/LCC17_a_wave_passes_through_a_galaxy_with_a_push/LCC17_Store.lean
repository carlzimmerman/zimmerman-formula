import LCC17_Tide
import LCC17_Share
import LCC16_Keep
import LCC16_Bound
/-! S2: THE WAVE BRINGS ITS STORE FROM FAR AWAY AND TAKES IT FAR AWAY AGAIN. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC17
open LCC1 LCC2 LCC3 LCC16
open LCC14 hiding sl rate
open LCC10 (Shape)
/-- how the galaxy holds shifted matter -/
noncomputable def ln : ℝ := √(2 / 100000)
lemma ln2 : ln ^ 2 = 2 / 100000 := Real.sq_sqrt (by norm_num)
lemma W0n : Weak cc gk gs Z0 hw (1 / 100000) ln := weak0 weak_n
lemma mo0 : LCC16.Mo cc gk gs Z0 univ (rip 0) (LCC14.rate (rip 0)) := rip_kept.mo env0 isOpen_univ ordConnected_univ
lemma nz0 : ∀ᵐ x : Space, x ∉ Z0 := by rw [ae_iff]; simpa using Z0_null
lemma kp4 : kpi cc = 4 := by unfold kpi; linarith [cc_G]
lemma pt_fin (t : ℝ) (x : Space) : (Fin.cons t fun i => x i : Event) = pt t x := rfl
lemma store_s (t : ℝ) {x : Space} (h : x ∉ Z0) : store cc gk gs (rip 0) (pt t x) = stock cc gk gs x (jt (rip 0) (pt t x)) := by
  have := LCC16.stock_read env0 isOpen_univ mo0 (e := pt t x) trivial (by rwa [place_pt]); rw [place_pt] at this; exact this
lemma stock_i (t : ℝ) : Integrable fun x : Space => stock cc gk gs x (jt (rip 0) (pt t x)) := LCC16.sint env0 isOpen_univ (q := fun x j => stock cc gk gs x j) (LCC16.stock_De env0 isOpen_univ mo0) (mem_univ t)
lemma store_i (t : ℝ) : Integrable fun x : Space => store cc gk gs (rip 0) (Fin.cons t fun i => x i) := (stock_i t).congr (nz0.mono fun x h => (store_s t h).symm)
lemma total_e (t : ℝ) : total (store cc gk gs (rip 0)) t = su (rip 0) t fun x j => stock cc gk gs x j := integral_congr_ae (nz0.mono fun x h => store_s t h)
lemma total_c (t : ℝ) : total (store cc gk gs (rip 0)) t = total (store cc gk gs (rip 0)) 0 := LCC16.s3 2 gw gk gs Z0 hw _ ln univ (rip 0) rfl W0n isOpen_univ ordConnected_univ rip_kept t trivial 0 trivial

/-! ### (a) it is above zero, with a number -/
lemma mass_b (x : Space) : 0 ≤ mo (‖x‖ ^ 2) ∧ 0 ≤ mc (‖x‖ ^ 2) ∧ mo (‖x‖ ^ 2) + mc (‖x‖ ^ 2) ≤ 151 / 1000000000 := by
  have := both_b (nsq0 x); unfold ga at this
  exact ⟨(mo_b (nsq0 x)).1, (mc_b _).1, by norm_num at this ⊢; linarith⟩
/-- how shifted matter is held, summed, is next to nothing -/
lemma IX_b : (su (rip 0) 0 fun x => mX cc gk x ln) ≤ 77 / 1000000000000000 := by
  have i := LCC16.sint env0 isOpen_univ (q := fun x => mX cc gk x ln) (mX_De env0 mo0.fd.j) (mem_univ (0 : ℝ))
  refine (sum_le (C := 45 / 100000000000000000) (by norm_num) i (fun x hx => ?_) fun x hx => ?_).trans (by norm_num)
  · unfold mX; rw [Fin.sum_univ_two]
    change _ * (mo (‖x‖ ^ 2) * _ + mc (‖x‖ ^ 2) * _) = 0; rw [mo_out hx, mc_out (rr4.le.trans hx)]; ring
  · obtain ⟨a, b, c⟩ := mass_b x
    have q := fun g => x_b (e := pt 0 x) (by rwa [place_pt]) g
    unfold mX; rw [Fin.sum_univ_two, kp4, ln2]
    change 4 * (mo (‖x‖ ^ 2) * (2 / 100000 * ∑ i, (rip 0).x 0 (pt 0 x) i * (rip 0).x 0 (pt 0 x) i) + mc (‖x‖ ^ 2) * (2 / 100000 * ∑ i, (rip 0).x 1 (pt 0 x) i * (rip 0).x 1 (pt 0 x) i)) ≤ _
    calc _ ≤ 4 * (mo (‖x‖ ^ 2) * (2 / 100000 * (61 / 10000) ^ 2) + mc (‖x‖ ^ 2) * (2 / 100000 * (61 / 10000) ^ 2)) := by have := q 0; have := q 1; gcongr
      _ = 4 * (2 / 100000 * (61 / 10000) ^ 2) * (mo (‖x‖ ^ 2) + mc (‖x‖ ^ 2)) := by ring
      _ ≤ 4 * (2 / 100000 * (61 / 10000) ^ 2) * (151 / 1000000000) := by gcongr
      _ ≤ _ := by norm_num
/-- the shape's slopes, summed, are not next to nothing -/
lemma IS_b : 13 / 10000000000000 ≤ su (rip 0) 0 fun _ => mS := by
  obtain ⟨i, k⟩ := LCC16.ms_sum W0n isOpen_univ mo0 (mem_univ (0 : ℝ))
  have m : MeasurableSet (Metric.closedBall (place spt) (1 / 100)) := measurableSet_closedBall
  have fin : (volume : Measure Space) (Metric.closedBall (place spt) (1 / 100)) ≠ ⊤ := measure_closedBall_lt_top.ne
  have l : ∫ x, (Metric.closedBall (place spt) (1 / 100)).indicator (fun _ => (13 / 10000000 : ℝ)) x ≤ su (rip 0) 0 fun x => ms x hw := by
    refine integral_mono_ae ((integrable_indicator_iff m).2 (integrableOn_const fin)) i (.of_forall fun x => ?_)
    have h2 : 0 ≤ hw x ^ 2 := sq_nonneg _
    by_cases q : x ∈ Metric.closedBall (place spt) (1 / 100)
    · obtain ⟨a, b⟩ := s_low (by simpa [dist_eq_norm] using q)
      rw [indicator_of_mem q]
      have n := norm_nonneg x
      have w : 26 / 100 ≤ hw x ^ 2 := by
        rw [hw_2, ← one_div, le_div_iff₀ (by positivity)]; nlinarith
      calc (13 / 10000000 : ℝ) = 26 / 100 * (5 / 1000000) := by norm_num
        _ ≤ hw x ^ 2 * ∑ i, ∑ l, (rip 0).s (pt 0 x) i l * (rip 0).s (pt 0 x) i l := mul_le_mul w a (by norm_num) h2
    · rw [indicator_of_notMem q]; exact mul_nonneg h2 (ss00 _)
  rw [integral_indicator m, setIntegral_const, vol3 _ (by norm_num), smul_eq_mul] at l
  have := Real.pi_gt_d2; norm_num at this l; linarith
lemma E_low : 5 / 100000000000000 ≤ total (store cc gk gs (rip 0)) 0 := by
  rw [total_e]
  obtain ⟨IT, IS, Ig, IZ, IY, IX, ID, IA, IB, ⟨_, s, _, _, _, X⟩, _, ⟨p1, p2, p3, p4, p5, p6, _⟩, _, _, _, L, _⟩ := LCC16.sums W0n isOpen_univ ordConnected_univ mo0 (mem_univ (0 : ℝ))
  have a := IS_b; have b := IX_b
  rw [show (su (rip 0) 0 fun _ => mS) = IS from s.2] at a
  rw [show (su (rip 0) 0 fun x => mX cc gk x ln) = IX from X.2] at b
  rw [kp4] at L; norm_num at a b L ⊢; linarith

/-! ### (c) matter hardly moves against the slices -/
lemma stir_e (t : ℝ) (x : Space) : stir gk gs (rip 0) (pt t x) = q2 gk gs x (jt (rip 0) (pt t x)) := by
  unfold stir q2; rw [place_pt]
  exact Finset.sum_congr rfl fun j _ => by rw [nsq3]; rfl
lemma stir_i (t : ℝ) : Integrable fun x : Space => stir gk gs (rip 0) (Fin.cons t fun i => x i) := by
  have := LCC16.sint env0 isOpen_univ (q := fun x j => q2 gk gs x j) (env0.mat_De mo0.fd.j).1 (mem_univ t)
  exact this.congr (.of_forall fun x => (stir_e t x).symm)
lemma stir_b (t : ℝ) : total (stir gk gs (rip 0)) t ≤ 3 / 1000000000000000000000 := by
  refine (sum_le (C := 13 / 1000000000000000000000000) (by norm_num) (stir_i t) (fun x hx => ?_) fun x hx => ?_).trans (by norm_num)
  · change stir gk gs (rip 0) (pt t x) = 0
    unfold stir; rw [Fin.sum_univ_two, place_pt]
    change mo (‖x‖ ^ 2) * _ * _ + mc (‖x‖ ^ 2) * _ * _ = 0; rw [mo_out hx, mc_out (rr4.le.trans hx)]; ring
  · obtain ⟨a, b, c⟩ := mass_b x
    have q : ∀ g, ‖gait (rip 0) g (pt t x)‖ ^ 2 ≤ (124 / 10000000000) ^ 2 := fun g => by rw [nsq3]; exact gait_b (e := pt t x) (by rwa [place_pt]) g
    have u0 := nsq0 x
    have f := ff_pos (‖x‖ ^ 2); have f2 := ff_le u0; have n2 := nn_ge u0; have n0 := nn_pos u0
    have w0 : 0 ≤ ff (‖x‖ ^ 2) ^ 5 / (2 * nn (‖x‖ ^ 2)) := by positivity
    have w : ff (‖x‖ ^ 2) ^ 5 / (2 * nn (‖x‖ ^ 2)) ≤ 52 / 100 := by
      have : ff (‖x‖ ^ 2) ^ 5 ≤ (1001 / 1000) ^ 5 := by gcongr; norm_num at f2 ⊢; linarith
      rw [div_le_iff₀ (by positivity)]; norm_num at this n2 ⊢; linarith
    change stir gk gs (rip 0) (pt t x) ≤ _
    unfold stir; rw [Fin.sum_univ_two, place_pt]
    change mo (‖x‖ ^ 2) * (ff (‖x‖ ^ 2) ^ 5 / (2 * nn (‖x‖ ^ 2))) * _ + mc (‖x‖ ^ 2) * (ff (‖x‖ ^ 2) ^ 5 / (2 * nn (‖x‖ ^ 2))) * _ ≤ _
    calc _ ≤ mo (‖x‖ ^ 2) * (52 / 100) * (124 / 10000000000) ^ 2 + mc (‖x‖ ^ 2) * (52 / 100) * (124 / 10000000000) ^ 2 := by have := q 0; have := q 1; gcongr
      _ = 52 / 100 * (124 / 10000000000) ^ 2 * (mo (‖x‖ ^ 2) + mc (‖x‖ ^ 2)) := by ring
      _ ≤ 52 / 100 * (124 / 10000000000) ^ 2 * (151 / 1000000000) := by gcongr
      _ ≤ _ := by norm_num

/-! ### (b) the share within a ball -/
lemma share (R : ℝ) : Tendsto (fun t : ℝ => ∫ x in Metric.closedBall (0 : Space) R, |store cc gk gs (rip 0) (Fin.cons t fun i => x i)|) (cocompact ℝ) (𝓝 0) := by
  obtain ⟨C, C0, hC⟩ := all_bd R
  set V := (volume : Measure Space).real (Metric.closedBall (0 : Space) R) with hV
  have V0 : 0 ≤ V := measureReal_nonneg
  rw [Metric.tendsto_nhds]
  intro ε e0
  have K : 0 < C * V + 1 := by positivity
  set q := min 1 (ε / (2 * (C * V + 1))) with hq
  have q0 : 0 < q := lt_min one_pos (by positivity)
  obtain ⟨T, hT⟩ := jt_go R q q0
  have far : ∀ᶠ t : ℝ in cocompact ℝ, T ≤ |t| := by
    have := tendsto_norm_cocompact_atTop (E := ℝ); exact this.eventually_ge_atTop T
  refine far.mono fun t ht => ?_
  have fin : (volume : Measure Space) (Metric.closedBall (0 : Space) R) ≠ ⊤ := measure_closedBall_lt_top.ne
  have p0 : 0 ≤ ∫ x in Metric.closedBall (0 : Space) R, |store cc gk gs (rip 0) (Fin.cons t fun i => x i)| := integral_nonneg fun _ => abs_nonneg _
  have b : ∫ x in Metric.closedBall (0 : Space) R, |store cc gk gs (rip 0) (Fin.cons t fun i => x i)| ≤ ∫ _ in Metric.closedBall (0 : Space) R, C * q := by
    refine integral_mono_ae (store_i t).abs.integrableOn (integrableOn_const fin) ?_
    filter_upwards [ae_restrict_mem measurableSet_closedBall, ae_restrict_of_ae nz0] with x hx hz
    have xR : ‖x‖ ≤ R := by simpa using hx
    have j := hT (pt t x) (by rwa [place_pt]) (by rwa [place_pt]) (by rwa [pt_time])
    rw [abs_norm] at j
    change |store cc gk gs (rip 0) (pt t x)| ≤ _
    rw [store_s t hz]
    refine (hC x hz xR _).trans (mul_le_mul_of_nonneg_left ?_ C0)
    have q1 : q ≤ 1 := min_le_left _ _
    calc ‖jt (rip 0) (pt t x)‖ ^ 2 ≤ q ^ 2 := pow_le_pow_left₀ (norm_nonneg _) j 2
      _ ≤ q := by nlinarith
  rw [setIntegral_const, smul_eq_mul] at b
  rw [Real.dist_eq, sub_zero, abs_of_nonneg p0]
  refine b.trans_lt ?_
  have q2 : q ≤ ε / (2 * (C * V + 1)) := min_le_right _ _
  calc V * (C * q) = (C * V) * q := by ring
    _ ≤ (C * V + 1) * (ε / (2 * (C * V + 1))) := by gcongr; linarith
    _ = ε / 2 := by field_simp
    _ < ε := by linarith
theorem S2_true : S2 := by
  refine ⟨gw, gk, gs, Z0, hw, _, rip 0, galaxy weak_n, rip_passes, total (store cc gk gs (rip 0)) 0, ?_, fun t => ⟨store_i t, total_c t⟩, share, fun t => ⟨stir_i t, (stir_b t).trans ?_⟩⟩
  · linarith [E_low]
  · have := E_low; norm_num at this ⊢; linarith
end LCC17
