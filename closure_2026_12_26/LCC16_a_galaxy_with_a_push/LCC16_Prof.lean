import LCC16_Round
/-! The galaxy written out: its fields as functions of the distance squared u. Units: c = 1, 4 pi G = 1. An even ball of matter out to r = 17/5; nothing beyond. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC16
open LCC1 LCC2 LCC3 LCC14
open LCC9 (stiff door carry slope_under)

/-- the law's numbers: a0 = 1/2,000,000, the threshold and the small number on record, 4 pi G = 1 -/
noncomputable def gw : Law := ⟨⟨(4 * Real.pi)⁻¹, 1 / 2000000, 741 / 10000, 3 / 1000, by positivity, by norm_num, by norm_num, by norm_num⟩, fun _ => 741 / 10000, fun _ => by norm_num, 1, 0⟩
noncomputable def cc : Par := gw.par 0
lemma cc_a : cc.a0 = 1 / 2000000 := rfl
lemma cc_D : cc.D0 = 741 / 10000 := rfl
lemma cc_e : cc.eps = 3 / 1000 := rfl
lemma cc_G : 4 * Real.pi * cc.G = 1 := by change 4 * Real.pi * (4 * Real.pi)⁻¹ = 1; have := Real.pi_pos; field_simp
lemma cc_1 : cc.D0 < 1 := by rw [cc_D]; norm_num
lemma cc_door : door cc = 741 / 20000000000 := by unfold door; rw [cc_G, cc_a, cc_D]; norm_num
lemma cc_carry (s : ℝ) : carry cc s = 1 / 2000000 * flux (741 / 10000) (3 / 1000) (s * 2000000) := by unfold carry; rw [cc_G, cc_a, cc_D, cc_e, div_one, show s / (1 / 2000000) = s * 2000000 by ring]
lemma cc_edge : cc.edge = 741 / 18518000000 := by unfold Par.edge; rw [cc_a, cc_D]; norm_num

/-- the pull at r = 1, a tenth of a0 -/
noncomputable def ga : ℝ := 1 / 20000000
/-- where matter ends, r^2 = (17/5)^2 -/
noncomputable def rr : ℝ := 289 / 25
lemma rr_sq : √rr = 17 / 5 := by rw [show rr = (17 / 5) ^ 2 by unfold rr; norm_num]; exact Real.sqrt_sq (by norm_num)
/-- the depth, and its slope in u -/
noncomputable def phi (u : ℝ) : ℝ := ga / 2 * (u - max u rr) - ga * rr * (17 / 5) / √(max u rr)
noncomputable def psi (u : ℝ) : ℝ := ga * rr * (17 / 5) / (2 * (max u rr * √(max u rr)))
variable {u : ℝ}
lemma phi_in (h : u ≤ rr) : phi u = ga / 2 * (u - 3 * rr) := by unfold phi; rw [max_eq_right h, rr_sq]; ring
lemma phi_out (h : rr ≤ u) : phi u = -(ga * rr * (17 / 5) / √u) := by unfold phi; rw [max_eq_left h]; ring
lemma psi_in (h : u ≤ rr) : psi u = ga / 2 := by unfold psi; rw [max_eq_right h, rr_sq]; unfold rr; ring
lemma psi_out (h : rr ≤ u) : psi u = ga * rr * (17 / 5) / (2 * (u * √u)) := by unfold psi; rw [max_eq_left h]
lemma rr0 : 0 < rr := by unfold rr; norm_num
lemma ga0 : 0 < ga := by unfold ga; norm_num
lemma out_d (h : 0 < u) : HasDerivAt (fun u => -(ga * rr * (17 / 5) / √u)) (ga * rr * (17 / 5) / (2 * (u * √u))) u := by
  have s0 : 0 < √u := Real.sqrt_pos.2 h
  have := ((Real.hasDerivAt_sqrt h.ne').inv s0.ne').const_mul (-(ga * rr * (17 / 5)))
  refine (this.congr_of_eventuallyEq (.of_forall fun u => ?_)).congr_deriv ?_
  · simp only [Pi.inv_apply]; ring
  · have q : √u ^ 2 = u := Real.sq_sqrt h.le
    rw [q]; field_simp
lemma phi_d (u : ℝ) : HasDerivAt phi (psi u) u := by
  have i : ∀ u, HasDerivAt (fun u => ga / 2 * (u - 3 * rr)) (ga / 2) u := fun u => by simpa using ((hasDerivAt_id u).sub_const (3 * rr)).const_mul (ga / 2)
  rcases lt_trichotomy u rr with h | h | h
  · rw [psi_in h.le]; exact (i u).congr_of_eventuallyEq (by filter_upwards [Iio_mem_nhds h] with y hy; exact phi_in (le_of_lt hy))
  · subst h
    have a : HasDerivWithinAt phi (psi rr) (Iic rr) rr := by
      rw [psi_in le_rfl]; exact (i rr).hasDerivWithinAt.congr (fun y hy => phi_in hy) (phi_in le_rfl)
    have b : HasDerivWithinAt phi (psi rr) (Ici rr) rr := by
      rw [psi_out le_rfl]; exact (out_d rr0).hasDerivWithinAt.congr (fun y hy => phi_out hy) (phi_out le_rfl)
    have := a.union b; rwa [Iic_union_Ici, hasDerivWithinAt_univ] at this
  · rw [psi_out h.le]; exact (out_d (rr0.trans h)).congr_of_eventuallyEq (by filter_upwards [Ioi_mem_nhds h] with y hy; exact phi_out (le_of_lt hy))
lemma psi_pos (u : ℝ) : 0 < psi u := by
  have : 0 < max u rr := lt_max_of_lt_right rr0
  have := Real.sqrt_pos.2 this; have := ga0; have := rr0; unfold psi; positivity
lemma psi_le (u : ℝ) : psi u ≤ ga / 2 := by
  have a : rr ≤ max u rr := le_max_right _ _
  have b : 17 / 5 ≤ √(max u rr) := rr_sq ▸ Real.sqrt_le_sqrt a
  have c := mul_le_mul a b (by norm_num) (rr0.le.trans a)
  have m : 0 < max u rr * √(max u rr) := lt_of_lt_of_le (mul_pos rr0 (by norm_num)) c
  unfold psi; rw [div_le_iff₀ (by linarith)]; nlinarith [ga0]
/-- the pull times 1 + r^2 is small everywhere -/
lemma psi_far (h : 0 ≤ u) : psi u * u ≤ ga * rr / 2 := by
  rcases le_total u rr with q | q
  · nlinarith [psi_le u, ga0]
  · rw [psi_out q]
    have b : 17 / 5 ≤ √u := rr_sq ▸ Real.sqrt_le_sqrt q
    have p := rr0.trans_le q; have s := Real.sqrt_pos.2 p
    rw [show ga * rr * (17 / 5) / (2 * (u * √u)) * u = ga * rr * (17 / 5) / (2 * √u) by field_simp, div_le_iff₀ (by positivity)]
    nlinarith [mul_pos ga0 rr0]
/-- and so is the pull times r^3, in the way a pull of 1/r^2 is -/
lemma phi_le (u : ℝ) : phi u ≤ 0 := by
  have a : 0 < max u rr := lt_max_of_lt_right rr0
  have := Real.sqrt_pos.2 a; have := ga0; have := rr0
  have b : u - max u rr ≤ 0 := by linarith [le_max_left u rr]
  have : 0 ≤ ga * rr * (17 / 5) / √(max u rr) := by positivity
  unfold phi; nlinarith
lemma phi_ge (h : 0 ≤ u) : -(1 / 1000000) ≤ phi u := by
  rcases le_total u rr with q | q
  · rw [phi_in q]; unfold ga rr; nlinarith
  · rw [phi_out q]
    have b : 17 / 5 ≤ √u := rr_sq ▸ Real.sqrt_le_sqrt q
    have : ga * rr * (17 / 5) / √u ≤ 1 / 1000000 := by rw [div_le_iff₀ (by linarith)]; unfold ga rr; nlinarith
    linarith
/-- clock and size -/
noncomputable def nn (u : ℝ) : ℝ := 1 + phi u / 2
noncomputable def ff (u : ℝ) : ℝ := 1 - phi u / 2
lemma nn_d (u : ℝ) : HasDerivAt nn (psi u / 2) u := ((phi_d u).div_const 2).const_add 1
lemma ff_d (u : ℝ) : HasDerivAt ff (-(psi u / 2)) u := ((phi_d u).div_const 2).const_sub 1
lemma ff_ge (u : ℝ) : 1 ≤ ff u := by unfold ff; linarith [phi_le u]
lemma ff_le (h : 0 ≤ u) : ff u ≤ 1 + 1 / 2000000 := by unfold ff; linarith [phi_ge h]
lemma nn_le (u : ℝ) : nn u ≤ 1 := by unfold nn; linarith [phi_le u]
lemma nn_ge (h : 0 ≤ u) : 1 - 1 / 2000000 ≤ nn u := by unfold nn; linarith [phi_ge h]
lemma nn_pos (h : 0 ≤ u) : 0 < nn u := by linarith [nn_ge h]
lemma ff_pos (u : ℝ) : 0 < ff u := by linarith [ff_ge u]
lemma ff_cont : Continuous ff := continuous_iff_continuousAt.2 fun u => (ff_d u).continuousAt
lemma nn_cont : Continuous nn := continuous_iff_continuousAt.2 fun u => (nn_d u).continuousAt
lemma nf (u : ℝ) : nn u + ff u = 2 := by unfold nn ff; ring
/-- smooth but where matter ends -/
lemma phi_cd (h : u ≠ rr) : ContDiffAt ℝ ∞ phi u := by
  rcases lt_or_gt_of_ne h with h | h
  · exact (by fun_prop : ContDiffAt ℝ ∞ (fun u => ga / 2 * (u - 3 * rr)) u).congr_of_eventuallyEq (by filter_upwards [Iio_mem_nhds h] with y hy; exact phi_in (le_of_lt hy))
  · have p := rr0.trans h
    refine ContDiffAt.congr_of_eventuallyEq (f := fun u => -(ga * rr * (17 / 5) / √u)) ?_ (by filter_upwards [Ioi_mem_nhds h] with y hy; exact phi_out (le_of_lt hy))
    exact (contDiffAt_const.div (Real.contDiffAt_sqrt p.ne') (Real.sqrt_pos.2 p).ne').neg
lemma psi_cd (h : u ≠ rr) : ContDiffAt ℝ ∞ psi u := by
  rcases lt_or_gt_of_ne h with h | h
  · exact contDiffAt_const.congr_of_eventuallyEq (by filter_upwards [Iio_mem_nhds h] with y hy; exact psi_in (le_of_lt hy))
  · have p := rr0.trans h; have s := Real.sqrt_pos.2 p
    refine ContDiffAt.congr_of_eventuallyEq (f := fun u => ga * rr * (17 / 5) / (2 * (u * √u))) ?_ (by filter_upwards [Ioi_mem_nhds h] with y hy; exact psi_out (le_of_lt hy))
    exact contDiffAt_const.div (contDiffAt_const.mul (contDiffAt_id.mul (Real.contDiffAt_sqrt p.ne'))) (show 2 * (u * √u) ≠ 0 by positivity)
lemma nn_cd (h : u ≠ rr) : ContDiffAt ℝ ∞ nn u := contDiffAt_const.add ((phi_cd h).div_const 2)
lemma ff_cd (h : u ≠ rr) : ContDiffAt ℝ ∞ ff u := contDiffAt_const.sub ((phi_cd h).div_const 2)
/-- the slope of psi beyond matter -/
lemma psi_d_in (h : u < rr) : HasDerivAt psi 0 u := (hasDerivAt_const u (ga / 2)).congr_of_eventuallyEq (by filter_upwards [Iio_mem_nhds h] with y hy; exact psi_in (le_of_lt hy))
lemma psi_d_out (h : rr < u) : HasDerivAt psi (-(3 / 2) * psi u / u) u := by
  have p := rr0.trans h; have s := Real.sqrt_pos.2 p
  have q : √u ^ 2 = u := Real.sq_sqrt p.le
  have m : HasDerivAt (fun y => y * √y) (1 * √u + u * (1 / (2 * √u))) u := (hasDerivAt_id u).mul (Real.hasDerivAt_sqrt p.ne')
  have a : HasDerivAt (fun y => ga * rr * (17 / 5) / (2 * (y * √y))) _ u := (hasDerivAt_const u (ga * rr * (17 / 5))).div (m.const_mul 2) (show 2 * (u * √u) ≠ 0 by positivity)
  refine (a.congr_of_eventuallyEq ?_).congr_deriv ?_
  · filter_upwards [Ioi_mem_nhds h] with y hy; exact psi_out (le_of_lt hy)
  · rw [psi_out h.le]
    clear a m
    generalize √u = s at *; subst q
    field_simp; ring
/-- they change no faster than distance times a number -/
lemma lat_max (a u : ℝ) : Lat (fun u => max u a) u := ⟨1, univ, univ_mem, (LipschitzWith.id.max_const a).lipschitzOnWith⟩
lemma lat_min (a u : ℝ) : Lat (fun u => min u a) u := ⟨1, univ, univ_mem, (LipschitzWith.id.min_const a).lipschitzOnWith⟩
lemma phi_lat (u : ℝ) : Lat phi u := by
  have a : 0 < max u rr := lt_max_of_lt_right rr0
  have b := (lat_max rr u).post (φ := fun v => √v) (Real.contDiffAt_sqrt a.ne')
  have c : Lat (fun u : ℝ => u) u := .of contDiffAt_id
  exact ((Lat.const (ga / 2)).mul (c.sub (lat_max rr u))).sub ((Lat.const (ga * rr * (17 / 5))).div b (Real.sqrt_pos.2 a).ne')
lemma psi_lat (u : ℝ) : Lat psi u := by
  have a : 0 < max u rr := lt_max_of_lt_right rr0
  have s := Real.sqrt_pos.2 a
  have b := (lat_max rr u).post (φ := fun v => √v) (Real.contDiffAt_sqrt a.ne')
  exact (Lat.const (ga * rr * (17 / 5))).div ((Lat.const 2).mul ((lat_max rr u).mul b)) (by positivity)
lemma nn_lat (u : ℝ) : Lat nn u := (Lat.const 1).add ((phi_lat u).div (Lat.const 2) two_ne_zero)
lemma ff_lat (u : ℝ) : Lat ff u := (Lat.const 1).sub ((phi_lat u).div (Lat.const 2) two_ne_zero)
end LCC16
