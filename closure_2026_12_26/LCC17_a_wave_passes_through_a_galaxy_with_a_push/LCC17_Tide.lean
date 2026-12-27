import LCC17_Ball
/-! HOW MATTER IS HELD, WITH A NUMBER: shifted from its place, matter of either kind is held by no more than 2/100000 of the shift's square. So the weight rule holds with la^2 = 2/100000. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC17
open LCC1 LCC2 LCC3 LCC16
open LCC14 hiding sl rate
section
variable {u : ℝ} {x v : Space}
lemma cin (x v : Space) : ⟪x, v⟫ ^ 2 ≤ ‖x‖ ^ 2 * ‖v‖ ^ 2 := by
  rw [← sq_abs, ← mul_pow]; exact pow_le_pow_left₀ (abs_nonneg _) (abs_real_inner_le_norm x v) 2
lemma two_b {A B q : ℝ} (h : 2 * |A| + 4 * |B| * ‖x‖ ^ 2 ≤ q) : |2 * A * ‖v‖ ^ 2 + 4 * B * ⟪x, v⟫ ^ 2| ≤ q * ‖v‖ ^ 2 := by
  refine (abs_add_le _ _).trans ?_
  rw [abs_mul, abs_mul, abs_mul, abs_mul, abs_of_nonneg (sq_nonneg ‖v‖), abs_of_nonneg (sq_nonneg ⟪x, v⟫), abs_of_pos (by norm_num : (0 : ℝ) < 2), abs_of_pos (by norm_num : (0 : ℝ) < 4)]
  calc _ ≤ 2 * |A| * ‖v‖ ^ 2 + 4 * |B| * (‖x‖ ^ 2 * ‖v‖ ^ 2) := by have := cin x v; gcongr
    _ = (2 * |A| + 4 * |B| * ‖x‖ ^ 2) * ‖v‖ ^ 2 := by ring
    _ ≤ _ := by gcongr
lemma N1_d (h : u < rr) : HasDerivAt N1 (psi u ^ 2 / ff u ^ 3) u := by
  have f := ff_pos u
  refine ((psi_d_in h).div ((ff_d u).pow 2) (pow_ne_zero _ f.ne')).congr_deriv ?_
  simp only [Pi.pow_apply]; field_simp; ring
lemma N1_s (u : ℝ) : 0 ≤ N1 u ∧ N1 u ≤ 1 / 40000000 ∧ 0 ≤ psi u ^ 2 / ff u ^ 3 ∧ psi u ^ 2 / ff u ^ 3 ≤ 1 / 1000000000000000 := by
  have a := psi_le u; have b := psi_pos u; have c := ff_ge u; have f := ff_pos u; unfold ga at a
  refine ⟨by unfold N1; positivity, (div_le_self b.le (one_le_pow₀ c)).trans (by linarith), by positivity, (div_le_self (by positivity) (one_le_pow₀ c)).trans ?_⟩
  have : psi u ^ 2 ≤ (1 / 20000000 / 2) ^ 2 := by gcongr
  norm_num at this ⊢; linarith
lemma root_b (h : 1 / 4 ≤ u) (h1 : u < 1) : 1 / 2 ≤ √u ∧ √u ≤ 1 := by
  refine ⟨?_, Real.sqrt_le_one.2 h1.le⟩
  rw [show (1 / 2 : ℝ) = √(1 / 4) by rw [show (1 / 4 : ℝ) = (1 / 2) ^ 2 by norm_num, Real.sqrt_sq (by norm_num)]]; exact Real.sqrt_le_sqrt h
/-- how fast the push sets in, times the distance -/
lemma sl_d (h : 1 / 4 ≤ u) (h1 : u < 1) (hU : ll u ∈ fine cc) : ∃ s', HasDerivAt sl s' u ∧ |s'| * √u ≤ 768 / 100000000 := by
  obtain ⟨s1, s2⟩ := root_b h h1
  have p : 0 < u := by linarith
  have s0 : 0 < √u := by linarith
  have q := Real.sq_sqrt p.le
  have f := ff_pos u; have f1 := ff_ge u; have b := psi_le u; have b0 := psi_pos u; unfold ga at b
  have p1 : 0 < ph 1 ∧ ph 1 ≤ 46 / 1000000000 := by have a := pp_le 1; have c := pp_pos 1; rw [pp_in le_rfl] at a c; unfold ga at a; exact ⟨c, a.trans (by norm_num)⟩
  have dl : HasDerivAt ll (ph 1 * (1 / (2 * √u) / ff u ^ 4 + 2 * √u * psi u / ff u ^ 5)) u := by
    have a := (((Real.hasDerivAt_sqrt p.ne').const_mul (ph 1)).div ((ff_d u).pow 4) (pow_ne_zero _ f.ne'))
    refine (a.congr_of_eventuallyEq ?_).congr_deriv ?_
    · filter_upwards [Iio_mem_nhds h1] with y hy; unfold ll; rw [pp_in (le_of_lt hy)]; rfl
    · simp only [Pi.pow_apply]; field_simp; ring
  have sd := (slope_cd cc cc_1 hU).differentiableAt (by simp)
  refine ⟨_, sd.hasDerivAt.comp u dl, ?_⟩
  have k : |deriv cc.slope (ll u)| ≤ 1000 / 3 := by
    have := norm_deriv_le_of_lipschitz (x₀ := ll u) cc.slope_lip
    rw [Real.norm_eq_abs] at this; refine this.trans ?_
    rw [Real.coe_toNNReal _ cc.K_pos.le]; change 4 * Real.pi * cc.G / cc.eps ≤ _; rw [cc_G, cc_e]; norm_num
  have l0 : 0 ≤ ph 1 * (1 / (2 * √u) / ff u ^ 4 + 2 * √u * psi u / ff u ^ 5) := by have := p1.1; positivity
  have l1 : ph 1 * (1 / (2 * √u) / ff u ^ 4 + 2 * √u * psi u / ff u ^ 5) * √u ≤ 2301 / 100000000000 := by
    have a1 : 1 / (2 * √u) / ff u ^ 4 ≤ 1 / (2 * √u) := div_le_self (by positivity) (one_le_pow₀ f1)
    have a2 : 2 * √u * psi u / ff u ^ 5 ≤ 2 * √u * psi u := div_le_self (by positivity) (one_le_pow₀ f1)
    have a3 : 2 * √u * psi u * √u ≤ 1 / 10000000 := by rw [show 2 * √u * psi u * √u = 2 * (√u ^ 2) * psi u by ring, q]; nlinarith
    have a4 : 1 / (2 * √u) * √u = 1 / 2 := by field_simp
    calc _ ≤ ph 1 * (1 / (2 * √u) + 2 * √u * psi u) * √u := by have := p1.1; gcongr
      _ = ph 1 * (1 / (2 * √u) * √u + 2 * √u * psi u * √u) := by ring
      _ ≤ 46 / 1000000000 * (1 / 2 + 1 / 10000000) := by rw [a4]; exact mul_le_mul p1.2 (by linarith) (by positivity) (by norm_num)
      _ ≤ _ := by norm_num
  rw [abs_mul, abs_of_nonneg l0, mul_assoc]
  exact (mul_le_mul k l1 (by positivity) (by norm_num)).trans (by norm_num)
/-- the push's pull on shifted calm charge -/
lemma Y1_d (h : 1 / 4 ≤ u) (h1 : u < 1) (hU : ll u ∈ fine cc) : ∃ F2, HasDerivAt Y1 F2 u ∧ |Y1 u| ≤ 11 / 100000000 ∧ 4 * |F2| * u ≤ 157 / 10000000 := by
  obtain ⟨s', d, b⟩ := sl_d h h1 hU
  obtain ⟨s1, s2⟩ := root_b h h1
  have p : 0 < u := by linarith
  have s0 : 0 < √u := by linarith
  have q := Real.sq_sqrt p.le
  have f := ff_pos u; have f1 := ff_ge u; have f2 := ff_le p.le; have n0 := nn_pos p.le; have n1 := nn_le u; have n2 := nn_ge p.le
  have b1 := psi_le u; have b0 := psi_pos u; unfold ga at b1
  have c0 := sl_nonneg u; have c1 := sl_b u
  have nf0 : 0 ≤ nn u * ff u := by positivity
  have nf1 : nn u * ff u ≤ 1000001 / 1000000 := by
    have : nn u * ff u ≤ 1 * ff u := mul_le_mul_of_nonneg_right n1 f.le
    norm_num at f2 ⊢; linarith
  have D : HasDerivAt Y1 (-(((psi u / 2 * ff u + nn u * -(psi u / 2)) * sl u + nn u * ff u * s') * (2 * √u) - nn u * ff u * sl u * (2 * (1 / (2 * √u)))) / (2 * √u) ^ 2) u :=
    ((((nn_d u).mul (ff_d u)).mul d).div ((Real.hasDerivAt_sqrt p.ne').const_mul 2) (by positivity : 2 * √u ≠ 0)).neg.congr_deriv (by simp only [Pi.mul_apply]; ring)
  refine ⟨_, D, ?_, ?_⟩
  · unfold Y1; rw [abs_neg, abs_of_nonneg (by positivity), div_le_iff₀ (by positivity)]
    have : nn u * ff u * sl u ≤ 1000001 / 1000000 * (21 / 200000000) := mul_le_mul nf1 c1 c0 (by norm_num)
    norm_num at this ⊢; linarith
  · rw [abs_div, abs_neg, abs_of_pos (by positivity : 0 < (2 * √u) ^ 2)]
    rw [show ∀ X : ℝ, 4 * (X / (2 * √u) ^ 2) * u = X * (u / √u ^ 2) by intro X; field_simp; ring, q, div_self p.ne', mul_one]
    have t1 : |(psi u / 2 * ff u + nn u * -(psi u / 2)) * sl u * (2 * √u)| ≤ 1 / 100000000 := by
      have e : psi u / 2 * ff u + nn u * -(psi u / 2) = psi u / 2 * (ff u - nn u) := by ring
      have e1 : 0 ≤ ff u - nn u := by linarith
      have e2 : ff u - nn u ≤ 1 / 10 := by linarith
      rw [e, abs_of_nonneg (by positivity)]
      calc psi u / 2 * (ff u - nn u) * sl u * (2 * √u) ≤ 1 / 20000000 / 2 / 2 * (1 / 10) * (21 / 200000000) * (2 * 1) := by gcongr
        _ ≤ _ := by norm_num
    have t2 : |nn u * ff u * s' * (2 * √u)| ≤ 1000001 / 1000000 * (2 * (768 / 100000000)) := by
      rw [abs_mul, abs_mul, abs_of_nonneg nf0, abs_of_pos (by positivity : 0 < 2 * √u), show nn u * ff u * |s'| * (2 * √u) = nn u * ff u * (2 * (|s'| * √u)) by ring]
      gcongr
    have t3 : |nn u * ff u * sl u * (2 * (1 / (2 * √u)))| ≤ 1000001 / 1000000 * (21 / 200000000) * 2 := by
      have : 2 * (1 / (2 * √u)) ≤ 2 := by rw [show 2 * (1 / (2 * √u)) = 1 / √u by field_simp, div_le_iff₀ s0]; linarith
      rw [abs_of_nonneg (by positivity)]; gcongr
    have := (abs_sub ((((psi u / 2 * ff u + nn u * -(psi u / 2)) * sl u + nn u * ff u * s') * (2 * √u))) (nn u * ff u * sl u * (2 * (1 / (2 * √u)))))
    refine this.trans ?_
    rw [show ∀ a b c : ℝ, (a + b) * c = a * c + b * c by intros; ring]
    refine (add_le_add_left (abs_add_le _ _) _).trans ?_
    norm_num at t1 t2 t3 ⊢; linarith
lemma NNt (h : ‖x‖ ^ 2 < rr) : twice (fun x => NN (‖x‖ ^ 2)) x v = 2 * N1 (‖x‖ ^ 2) * ‖v‖ ^ 2 + 4 * (psi (‖x‖ ^ 2) ^ 2 / ff (‖x‖ ^ 2) ^ 3) * ⟪x, v⟫ ^ 2 := rnd_twice (x := x) (F1 := N1) (F2 := fun u => psi u ^ 2 / ff u ^ 3) (.of_forall fun u => NN_d u) (N1_d h) v
lemma YYt {F2 : ℝ} (h : HasDerivAt Y1 F2 (‖x‖ ^ 2)) : twice (fun x => YY (‖x‖ ^ 2)) x v = 2 * Y1 (‖x‖ ^ 2) * ‖v‖ ^ 2 + 4 * F2 * ⟪x, v⟫ ^ 2 := rnd_twice (x := x) (F1 := Y1) (F2 := fun _ => F2) (.of_forall fun u => YY_d u) h v
lemma tide0 (h : ‖x‖ ^ 2 < rr) : |twice (fun x => NN (‖x‖ ^ 2)) x v| ≤ 2 / 100000 * ‖v‖ ^ 2 := by
  obtain ⟨a, b, c, d⟩ := N1_s (‖x‖ ^ 2)
  rw [NNt h]; refine two_b ?_
  rw [abs_of_nonneg a, abs_of_nonneg c]; unfold rr at h
  have : 4 * (psi (‖x‖ ^ 2) ^ 2 / ff (‖x‖ ^ 2) ^ 3) * ‖x‖ ^ 2 ≤ 4 * (1 / 1000000000000000) * (289 / 25) := by gcongr
  norm_num at b this ⊢; linarith
lemma tide1 (h : ‖x‖ ^ 2 < 4) (hz : ‖x‖ ^ 2 ∉ Zs) : |twice (fun x => NN (‖x‖ ^ 2)) x v + twice (fun x => YY (‖x‖ ^ 2)) x v| ≤ 2 / 100000 * ‖v‖ ^ 2 := by
  have u0 := nsq0 x
  have r : ‖x‖ ^ 2 < rr := h.trans rr4
  obtain ⟨a, b, c, d⟩ := N1_s (‖x‖ ^ 2)
  have n1 := off1 hz u0
  rcases lt_or_ge (‖x‖ ^ 2) (1 / 4) with l | l
  · have : HasDerivAt Y1 0 (‖x‖ ^ 2) := (hasDerivAt_const _ (0 : ℝ)).congr_of_eventuallyEq (by filter_upwards [Iio_mem_nhds l] with y hy; unfold Y1; rw [sl_low hy]; simp)
    rw [YYt this, show Y1 (‖x‖ ^ 2) = 0 by unfold Y1; rw [sl_low l]; simp]
    have := tide0 (v := v) r; rwa [mul_zero, zero_mul, mul_zero, zero_mul, add_zero, add_zero]
  rcases lt_or_gt_of_ne n1 with l1 | l1
  · have F : ll (‖x‖ ^ 2) ∈ fine cc := by
      rcases in_Us hz u0 with q | q
      · exact absurd q (not_lt.2 l)
      · exact q.2
    obtain ⟨F2, D, y1, y2⟩ := Y1_d l l1 F
    rw [NNt r, YYt D, show ∀ a b c d p q : ℝ, 2 * a * p + 4 * b * q + (2 * c * p + 4 * d * q) = 2 * (a + c) * p + 4 * (b + d) * q by intros; ring]
    refine two_b ?_
    have e1 : |N1 (‖x‖ ^ 2) + Y1 (‖x‖ ^ 2)| ≤ 1 / 40000000 + 11 / 100000000 := (abs_add_le _ _).trans (add_le_add (by rwa [abs_of_nonneg a]) y1)
    have e2 : 4 * |psi (‖x‖ ^ 2) ^ 2 / ff (‖x‖ ^ 2) ^ 3 + F2| * ‖x‖ ^ 2 ≤ 4 * (1 / 1000000000000000) * 1 + 157 / 10000000 := by
      calc _ ≤ 4 * (psi (‖x‖ ^ 2) ^ 2 / ff (‖x‖ ^ 2) ^ 3 + |F2|) * ‖x‖ ^ 2 := by gcongr; exact (abs_add_le _ _).trans_eq (by rw [abs_of_nonneg c])
        _ = 4 * (psi (‖x‖ ^ 2) ^ 2 / ff (‖x‖ ^ 2) ^ 3) * ‖x‖ ^ 2 + 4 * |F2| * ‖x‖ ^ 2 := by ring
        _ ≤ _ := by gcongr
    norm_num at e1 e2 ⊢; linarith
  · have D : HasDerivAt Y1 (-(psi (‖x‖ ^ 2) ^ 2 / ff (‖x‖ ^ 2) ^ 3)) (‖x‖ ^ 2) := (N1_d r).neg.congr_of_eventuallyEq (by
      filter_upwards [Ioi_mem_nhds l1, Iio_mem_nhds h] with y hy hy'; have := undo (le_of_lt hy) (le_of_lt hy'); change _ = -N1 y; linarith)
    rw [NNt r, YYt D, show Y1 (‖x‖ ^ 2) = -N1 (‖x‖ ^ 2) by have := undo l1.le h.le; linarith]
    rw [show ∀ a b p q : ℝ, 2 * a * p + 4 * b * q + (2 * -a * p + 4 * -b * q) = 0 by intros; ring, abs_zero]; positivity
end
/-- the galaxy is weak, with a number for how matter is held -/
theorem weak_n : Weak cc gk gs gz hw (1 / 100000) √(2 / 100000) := by
  obtain ⟨la, _, W⟩ := ball_weak
  have q : √(2 / 100000 : ℝ) ^ 2 = 2 / 100000 := Real.sq_sqrt (by norm_num)
  exact { W with
    la0 := Real.sqrt_nonneg _
    M1 := fun x => ⟨(W.M1 x).1, by
      have a := both_b (nsq0 x); unfold ga at a
      rw [q, cc_G, one_mul, show ∑ j, (gk j).M x = mo (‖x‖ ^ 2) + mc (‖x‖ ^ 2) from Fin.sum_univ_two _]; norm_num at a ⊢; linarith⟩
    tide := fun j x v hz => by
      rw [q]
      fin_cases j
      · change |mo (‖x‖ ^ 2) * twice (fun x => NN (‖x‖ ^ 2)) x v + 0 * 0 * _| ≤ mo (‖x‖ ^ 2) * _
        rcases lt_or_ge (‖x‖ ^ 2) rr with h | h
        · have a0 := (mo_b (nsq0 x)).1
          rw [mul_zero, zero_mul, add_zero, abs_mul, abs_of_nonneg a0]; exact mul_le_mul_of_nonneg_left (tide0 h) a0
        · rw [mo_out h]; simp
      · change |mc (‖x‖ ^ 2) * twice (fun x => NN (‖x‖ ^ 2)) x v + mc (‖x‖ ^ 2) * 1 * twice (fun x => YY (‖x‖ ^ 2)) x v| ≤ mc (‖x‖ ^ 2) * _
        rcases lt_or_ge (‖x‖ ^ 2) 4 with h | h
        · have a0 := (mc_b (‖x‖ ^ 2)).1
          rw [mul_one, ← mul_add, abs_mul, abs_of_nonneg a0]; exact mul_le_mul_of_nonneg_left (tide1 h hz) a0
        · rw [mc_out h]; simp }
end LCC17
