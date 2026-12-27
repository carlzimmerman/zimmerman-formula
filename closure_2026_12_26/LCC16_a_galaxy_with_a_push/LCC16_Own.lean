import LCC16_Ball
import LCC16_Statement
/-! The galaxy solves its own equations for clock, push and flux; the push carries the calm charge in the shell; and it is weak. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC16
open LCC1 LCC2 LCC3 LCC14
open LCC9 (stiff door carry slope_under dir lap)
variable {u : ℝ} {x v : Space} {e : Event}

lemma far_ge (e : Event) : 0 ≤ far2 e := sq_nonneg _
/-- the clock's rate against far away, as a function of u, and its slope -/
noncomputable def NN (u : ℝ) : ℝ := nn u / ff u
noncomputable def N1 (u : ℝ) : ℝ := psi u / ff u ^ 2
lemma NN_d (u : ℝ) : HasDerivAt NN (N1 u) u := by
  have := (nn_d u).div (ff_d u) (ff_pos u).ne'
  refine this.congr_deriv ?_
  unfold N1; rw [div_left_inj' (pow_ne_zero _ (ff_pos u).ne')]; linear_combination psi u / 2 * nf u
lemma N1_lat (u : ℝ) : Lat N1 u := (psi_lat u).div ((ff_lat u).pow 2) (pow_ne_zero _ (ff_pos u).ne')
lemma N1_cd (h : u ≠ rr) : ContDiffAt ℝ ∞ N1 u := (psi_cd h).div ((ff_cd h).pow 2) (pow_ne_zero _ (ff_pos u).ne')
/-- in the shell the push undoes the clock's pull -/
lemma undo (h1 : 1 ≤ u) (h4 : u ≤ 4) : N1 u + Y1 u = 0 := by
  have r := h4.trans rr4.le
  obtain ⟨a, b, c, d⟩ := band h1 h4
  have hn : 0 < nI u := by linarith
  have hf : 0 < fI u := by linarith
  have s : 0 < √u := by have := (root h1 h4).1; linarith
  unfold N1 Y1; rw [sl_mid h1 h4, psi_in r, nn_in r, ff_in r]; unfold EE ga; field_simp; ring

theorem ball_own : Own cc gk gs gz where
  clock e hz := by
    have o := offr hz (nsq0 _)
    have g2 : 2 * Real.pi * cc.G = 1 / 2 := by linarith [cc_G]
    have f0 := ff_pos (far2 e)
    change -lap (fun z => ff (far2 z)) e / (2 * Real.pi * cc.G) = _
    rw [g2, Fin.sum_univ_two, load_gs]
    change _ = (mo (far2 e) + mc (far2 e)) / ff (far2 e) + ff (far2 e) ^ 5 * cc.W (ll (far2 e))
    have o' : far2 e ≠ rr := o
    rcases lt_or_gt_of_ne o' with h | h
    · rw [rnd_lap (F1 := fun u => -(psi u / 2)) (F2 := fun _ => -(0 / 2)) (.of_forall fun u => ff_d u) ((psi_d_in h).div_const 2).neg, psi_in h.le, mo_in h]
      field_simp; ring
    · rw [rnd_lap (F1 := fun u => -(psi u / 2)) (F2 := fun u => -(-(3 / 2) * psi u / u / 2)) (.of_forall fun u => ff_d u) ((psi_d_out h).div_const 2).neg, mo_out h.le, mc_out (rr4.le.trans h.le), W_far h.le]
      have : far2 e ≠ 0 := (rr0.trans h).ne'
      field_simp; ring
  gauss e hz := by
    have o1 : far2 e ≠ 1 := off1 hz (nsq0 _)
    have o4 : far2 e ≠ 4 := off4 hz (nsq0 _)
    have k : ∀ {p1 : ℝ}, HasDerivAt pp p1 (far2 e) → ∑ i : Fin 3, D i.succ (fun z => gs.P (place z) i) e = -(3 * pp (far2 e) + 2 * far2 e * p1) := fun {p1} h => by
      have := rnd_div (F := fun u => -pp u) (F1 := fun _ => -p1) (e := e) h.neg
      refine Eq.trans ?_ (this.trans (by ring)); rfl
    rw [Fin.sum_univ_two]
    change _ = -((0 : ℝ) * 0 + mc (far2 e) * 1)
    rcases lt_or_gt_of_ne o1 with h | h
    · rw [k (p1 := 0) ((hasDerivAt_const _ (ph 1)).congr_of_eventuallyEq (by filter_upwards [Iio_mem_nhds h] with y hy; exact pp_in (le_of_lt hy))), pp_in h.le, mc_in h]; ring
    · rcases lt_or_gt_of_ne o4 with q | q
      · rw [k (p1 := ph1 (far2 e)) ((ph_d h.le q.le).congr_of_eventuallyEq (by filter_upwards [Ioi_mem_nhds h, Iio_mem_nhds q] with y hy hy'; exact pp_mid (le_of_lt hy) (le_of_lt hy'))), pp_mid h.le q.le, mc_mid h.le q]; ring
      · have p : 0 < far2 e := by linarith
        have s := Real.sqrt_pos.2 p
        have sq := Real.sq_sqrt p.le
        have d : HasDerivAt pp (-(3 / 2) * pp (far2 e) / far2 e) (far2 e) := by
          have m : HasDerivAt (fun y => y * √y) (1 * √(far2 e) + far2 e * (1 / (2 * √(far2 e)))) (far2 e) := (hasDerivAt_id _).mul (Real.hasDerivAt_sqrt p.ne')
          have a : HasDerivAt (fun y => ph 4 * 8 / (y * √y)) _ (far2 e) := (hasDerivAt_const _ (ph 4 * 8)).div m (show far2 e * √(far2 e) ≠ 0 by positivity)
          refine (a.congr_of_eventuallyEq ?_).congr_deriv ?_
          · filter_upwards [Ioi_mem_nhds q] with y hy; exact pp_out (le_of_lt hy)
          · rw [pp_out q.le]; clear a m k
            generalize √(far2 e) = s at *; rw [← sq]; field_simp; ring
        rw [k d, mc_out q.le]; field_simp; ring
  push x := by
    have a := (rnd_grad (F := YY) (F1 := Y1) (YY_d (‖x‖ ^ 2))).gradient
    change gradient (fun x => YY (‖x‖ ^ 2)) x = (nn (‖x‖ ^ 2) * ff (‖x‖ ^ 2) * cc.slope (load gs x)) • dir (-pp (‖x‖ ^ 2) • x)
    rw [a, load_gs]; change _ = (_ * _ * sl _) • _
    by_cases h : x = 0
    · subst h; simp [LCC9.dir]
    have n : 0 < ‖x‖ := norm_pos_iff.2 h
    have p := pp_pos (‖x‖ ^ 2)
    unfold LCC9.dir; rw [norm_smul, norm_neg, Real.norm_of_nonneg p.le, smul_smul, smul_smul]; congr 1
    unfold Y1; rw [Real.sqrt_sq n.le]; field_simp

lemma gk_carried (h1 : 1 ≤ ‖x‖ ^ 2) (h4 : ‖x‖ ^ 2 ≤ 4) : Carried gk gs 1 x := by
  have a := (rnd_grad (F := YY) (F1 := Y1) (YY_d (‖x‖ ^ 2))).gradient
  have b := (rnd_grad (F := NN) (F1 := N1) (NN_d (‖x‖ ^ 2))).gradient
  change mc (‖x‖ ^ 2) • gradient (fun x => NN (‖x‖ ^ 2)) x + (mc (‖x‖ ^ 2) * 1) • gradient (fun x => YY (‖x‖ ^ 2)) x = 0
  rw [a, b, mul_one, ← smul_add, ← add_smul, ← mul_add, undo h1 h4]; simp

/-! ### it is weak -/
lemma hw_u (x : Space) : hw x = (√(1 + ‖x‖ ^ 2))⁻¹ := by unfold hw; rw [sub_zero, one_pow]
lemma hw_2 (x : Space) : hw x ^ 2 = (1 + ‖x‖ ^ 2)⁻¹ := by rw [hw_u, inv_pow, Real.sq_sqrt (by positivity)]
/-- what is small times 1 + r^2 is small over r times the weight -/
lemma hw_ge {A ep : ℝ} (A0 : 0 ≤ A) (h : A * (1 + ‖x‖ ^ 2) ≤ ep) : A * ‖x‖ ≤ ep * hw x := by
  have s : 0 < √(1 + ‖x‖ ^ 2) := Real.sqrt_pos.2 (by positivity)
  have q : √(1 + ‖x‖ ^ 2) ^ 2 = 1 + ‖x‖ ^ 2 := Real.sq_sqrt (by positivity)
  have r : ‖x‖ ≤ √(1 + ‖x‖ ^ 2) := Real.le_sqrt_of_sq_le (by linarith)
  rw [hw_u, ← div_eq_mul_inv, le_div_iff₀ s]
  calc A * ‖x‖ * √(1 + ‖x‖ ^ 2) ≤ A * √(1 + ‖x‖ ^ 2) * √(1 + ‖x‖ ^ 2) := by gcongr
    _ = A * √(1 + ‖x‖ ^ 2) ^ 2 := by ring
    _ = A * (1 + ‖x‖ ^ 2) := by rw [q]
    _ ≤ ep := h
lemma psi_1 (h : 0 ≤ u) : psi u * (1 + u) ≤ 1 / 1000000 := by
  have a := psi_far h; have b := psi_le u; have g : ga = 1 / 20000000 := rfl; have r : rr = 289 / 25 := rfl
  rw [g] at a b; rw [r] at a; linarith
lemma psi_2 (h : 0 ≤ u) : psi u * √u * (1 + u) ≤ 1 / 10 := by
  have p := psi_pos u; have s0 := Real.sqrt_nonneg u
  have g : ga = 1 / 20000000 := rfl; have r : rr = 289 / 25 := rfl
  rcases le_total u rr with q | q
  · have s : √u ≤ 17 / 5 := rr_sq ▸ Real.sqrt_le_sqrt q
    have a := psi_1 h
    calc psi u * √u * (1 + u) = psi u * (1 + u) * √u := by ring
      _ ≤ 1 / 1000000 * (17 / 5) := mul_le_mul a s s0 (by norm_num)
      _ ≤ _ := by norm_num
  · have q0 := rr0.trans_le q
    have s := Real.sqrt_pos.2 q0
    rw [psi_out q, show ga * rr * (17 / 5) / (2 * (u * √u)) * √u * (1 + u) = ga * rr * (17 / 5) * (1 + u) / (2 * u) by field_simp, div_le_iff₀ (by positivity), g, r]
    rw [r] at q; linarith
lemma pp_2 (h : 0 ≤ u) : pp u * √u * (1 + u) ≤ 1 / 10 := by
  have p := pp_pos u; have s0 := Real.sqrt_nonneg u; have g : ga = 1 / 20000000 := rfl
  rcases le_total u 4 with q | q
  · have s : √u ≤ 2 := root4 ▸ Real.sqrt_le_sqrt q
    have a := pp_far h; rw [g] at a
    calc pp u * √u * (1 + u) = pp u * (1 + u) * √u := by ring
      _ ≤ 5 * (1 / 20000000) * 2 := mul_le_mul a s s0 (by norm_num)
      _ ≤ _ := by norm_num
  · have q0 : 0 < u := by linarith
    have s := Real.sqrt_pos.2 q0
    have f := ph4; rw [g] at f
    rw [pp_out q, show ph 4 * 8 / (u * √u) * √u * (1 + u) = ph 4 * 8 * (1 + u) / u by field_simp, div_le_iff₀ q0]
    nlinarith
lemma two_far (x : Space) {A : ℝ} (A0 : 0 ≤ A) (h : A * ‖x‖ * (1 + ‖x‖ ^ 2) ≤ 1 / 10) : A * ‖x‖ ≤ 1 / (1 + ‖x‖) ^ 2 := by
  rw [le_div_iff₀ (by positivity)]
  have a : (1 + ‖x‖) ^ 2 ≤ 2 * (1 + ‖x‖ ^ 2) := by nlinarith [sq_nonneg (‖x‖ - 1)]
  have : 0 ≤ A * ‖x‖ := by positivity
  nlinarith
lemma tide_b {F F1 : ℝ → ℝ} (d : ∀ u, HasDerivAt F (F1 u) u) (l : ∀ u, 0 ≤ u → Lat F1 u) : ∃ B, 0 ≤ B ∧ ∀ x v : Space, ‖x‖ ^ 2 ≤ rr → DifferentiableAt ℝ F1 (‖x‖ ^ 2) → |twice (fun x => F (‖x‖ ^ 2)) x v| ≤ B * ‖v‖ ^ 2 := by
  obtain ⟨B, B0, b⟩ := Lat.bd (isCompact_Icc (a := (0 : ℝ)) (b := rr)) fun u hu => l u hu.1
  refine ⟨2 * B + 4 * B * rr, by have := rr0; positivity, fun x v hx h => ?_⟩
  rw [rnd_twice (F1 := F1) (F2 := deriv F1) (.of_forall fun u => d u) h.hasDerivAt]
  obtain ⟨b1, b2⟩ := b _ ⟨nsq0 x, hx⟩
  rw [← norm_deriv_eq_norm_fderiv] at b2; rw [Real.norm_eq_abs] at b1 b2
  have c : ⟪x, v⟫ ^ 2 ≤ rr * ‖v‖ ^ 2 := by
    have := abs_real_inner_le_norm x v
    calc ⟪x, v⟫ ^ 2 = |⟪x, v⟫| ^ 2 := (sq_abs _).symm
      _ ≤ (‖x‖ * ‖v‖) ^ 2 := pow_le_pow_left₀ (abs_nonneg _) this 2
      _ = ‖x‖ ^ 2 * ‖v‖ ^ 2 := by ring
      _ ≤ _ := by gcongr
  refine (abs_add_le _ _).trans ?_
  rw [abs_mul, abs_mul, abs_mul, abs_mul, abs_of_nonneg (sq_nonneg ‖v‖), abs_of_nonneg (sq_nonneg ⟪x, v⟫), abs_of_pos (by norm_num : (0 : ℝ) < 2), abs_of_pos (by norm_num : (0 : ℝ) < 4)]
  have e1 : |deriv F1 (‖x‖ ^ 2)| * ⟪x, v⟫ ^ 2 ≤ B * (rr * ‖v‖ ^ 2) := mul_le_mul b2 c (sq_nonneg _) B0
  have e2 : |F1 (‖x‖ ^ 2)| * ‖v‖ ^ 2 ≤ B * ‖v‖ ^ 2 := by gcongr
  nlinarith
theorem ball_weak : ∃ la : ℝ, 0 < la ∧ Weak cc gk gs gz hw (1 / 100000) la := by
  obtain ⟨B, B0, b⟩ := tide_b NN_d fun u _ => N1_lat u
  obtain ⟨B', B0', b'⟩ := tide_b YY_d fun u _ => Y1_lat u
  have W : Holds hw := s2a 0 one_pos
  have w0 := W.2.1
  have q : √(B + B' + 1) ^ 2 = B + B' + 1 := Real.sq_sqrt (by positivity)
  have gn : ∀ x, ‖gradient gs.n x‖ = psi (‖x‖ ^ 2) * ‖x‖ := fun x => by
    have := (rnd_grad (F := nn) (F1 := fun u => psi u / 2) (nn_d (‖x‖ ^ 2))).gradient
    change ‖gradient (fun x => nn (‖x‖ ^ 2)) x‖ = _
    rw [this, norm_smul, Real.norm_of_nonneg (by have := psi_pos (‖x‖ ^ 2); positivity)]; ring
  have gf : ∀ x, ‖gradient gs.f x‖ = psi (‖x‖ ^ 2) * ‖x‖ := fun x => by
    have := (rnd_grad (F := ff) (F1 := fun u => -(psi u / 2)) (ff_d (‖x‖ ^ 2))).gradient
    change ‖gradient (fun x => ff (‖x‖ ^ 2)) x‖ = _
    rw [this, norm_smul, mul_neg, norm_neg, Real.norm_of_nonneg (by have := psi_pos (‖x‖ ^ 2); positivity)]; ring
  have gP : ∀ x, ‖gs.P x‖ = pp (‖x‖ ^ 2) * ‖x‖ := fun x => by
    change ‖-pp (‖x‖ ^ 2) • x‖ = _; rw [norm_smul, norm_neg, Real.norm_of_nonneg (pp_pos _).le]
  have sq : ∀ x : Space, √(‖x‖ ^ 2) = ‖x‖ := fun x => Real.sqrt_sq (norm_nonneg x)
  have g : ga = 1 / 20000000 := rfl
  have r : rr = 289 / 25 := rfl
  have S : ∀ x, ∑ j, (gk j).M x = mo (‖x‖ ^ 2) + mc (‖x‖ ^ 2) := fun x => Fin.sum_univ_two _
  refine ⟨√(B + B' + 1), Real.sqrt_pos.2 (by positivity), { home := ball_home, weight := W, ep0 := by norm_num, ep1 := by norm_num, ep2 := by rw [cc_e]; norm_num, eps1 := by rw [cc_e]; norm_num, la0 := Real.sqrt_nonneg _, n := fun x => ⟨?_, ?_⟩, f := fun x => ⟨?_, ?_⟩, P := fun x => ⟨?_, ?_⟩, M := fun j x => ?_, M1 := fun x => ⟨?_, ?_⟩, m := ⟨1, fun j x => ?_⟩, tide := fun j x v hz => ?_, far := ⟨1, fun x => ⟨?_, ?_, ?_⟩⟩ }⟩
  · change |nn (‖x‖ ^ 2) - 1| ≤ _; rw [abs_le]; constructor <;> linarith [nn_le (‖x‖ ^ 2), nn_ge (nsq0 x)]
  · rw [gn]; exact hw_ge (psi_pos _).le ((psi_1 (nsq0 x)).trans (by norm_num))
  · change |ff (‖x‖ ^ 2) - 1| ≤ _; rw [abs_le]; constructor <;> linarith [ff_ge (‖x‖ ^ 2), ff_le (nsq0 x)]
  · rw [gf]; exact hw_ge (psi_pos _).le ((psi_1 (nsq0 x)).trans (by norm_num))
  · rw [cc_G, one_mul, gP]; exact hw_ge (pp_pos _).le ((pp_far (nsq0 x)).trans (by rw [g]; norm_num))
  · rw [load_gs]; change sl (‖x‖ ^ 2) ≤ _
    rcases le_total rr (‖x‖ ^ 2) with h | h
    · rw [sl_far h]; have := w0 x; positivity
    · have s : 0 < √(1 + ‖x‖ ^ 2) := Real.sqrt_pos.2 (by positivity)
      have t : √(1 + ‖x‖ ^ 2) ≤ 4 := by rw [show (4 : ℝ) = √(4 ^ 2) by rw [Real.sqrt_sq (by norm_num)]]; exact Real.sqrt_le_sqrt (by rw [r] at h; linarith)
      rw [hw_u, ← div_eq_mul_inv, le_div_iff₀ s]
      have := sl_b (‖x‖ ^ 2); have := sl_nonneg (‖x‖ ^ 2); nlinarith
  · fin_cases j
    · exact (mo_b (nsq0 x)).1
    · exact (mc_b _).1
  · rw [cc_G, one_mul, S, hw_2, ← div_eq_mul_inv, le_div_iff₀ (by positivity)]
    rcases le_total rr (‖x‖ ^ 2) with h | h
    · rw [mo_out h, mc_out (rr4.le.trans h)]; norm_num
    · have a := both_b (nsq0 x); have a0 := (mo_b (nsq0 x)).1; have a1 := (mc_b (‖x‖ ^ 2)).1; have := nsq0 x
      rw [g] at a; rw [r] at h; nlinarith
  · rw [cc_G, one_mul, S, q]; have a := both_b (nsq0 x); rw [g] at a; linarith
  · fin_cases j
    · change |(0 : ℝ) * 0| ≤ 1 * mo (‖x‖ ^ 2); have := (mo_b (nsq0 x)).1; simpa using this
    · change |mc (‖x‖ ^ 2) * 1| ≤ 1 * mc (‖x‖ ^ 2); rw [mul_one, one_mul, abs_of_nonneg (mc_b _).1]
  · rw [q]
    have o := offr hz (nsq0 x)
    have v0 : 0 ≤ ‖v‖ ^ 2 := sq_nonneg _
    rcases lt_or_ge rr (‖x‖ ^ 2) with h | h
    · fin_cases j
      · change |mo (‖x‖ ^ 2) * _ + 0 * 0 * _| ≤ mo (‖x‖ ^ 2) * _; rw [mo_out h.le]; simp
      · change |mc (‖x‖ ^ 2) * _ + mc (‖x‖ ^ 2) * 1 * _| ≤ mc (‖x‖ ^ 2) * _; rw [mc_out (rr4.le.trans h.le)]; simp
    · have t1 := b x v h ((N1_cd o).differentiableAt (by simp))
      have t2 := b' x v h ((Y1_cd (in_Us hz (nsq0 x))).differentiableAt (by simp))
      fin_cases j
      · change |mo (‖x‖ ^ 2) * twice (fun x => NN (‖x‖ ^ 2)) x v + 0 * 0 * _| ≤ mo (‖x‖ ^ 2) * _
        have a0 := (mo_b (nsq0 x)).1
        rw [mul_zero, zero_mul, add_zero, abs_mul, abs_of_nonneg a0]
        refine mul_le_mul_of_nonneg_left (t1.trans ?_) a0; nlinarith
      · change |mc (‖x‖ ^ 2) * twice (fun x => NN (‖x‖ ^ 2)) x v + mc (‖x‖ ^ 2) * 1 * twice (fun x => YY (‖x‖ ^ 2)) x v| ≤ mc (‖x‖ ^ 2) * _
        have a0 := (mc_b (‖x‖ ^ 2)).1
        rw [mul_one, ← mul_add, abs_mul, abs_of_nonneg a0]
        refine mul_le_mul_of_nonneg_left (((abs_add_le _ _).trans (add_le_add t1 t2)).trans ?_) a0; nlinarith
  · rw [gn]; refine two_far x (psi_pos _).le ?_; have := psi_2 (nsq0 x); rwa [sq] at this
  · rw [gf]; refine two_far x (psi_pos _).le ?_; have := psi_2 (nsq0 x); rwa [sq] at this
  · rw [gP]; refine two_far x (pp_pos _).le ?_; have := pp_2 (nsq0 x); rwa [sq] at this
end LCC16
