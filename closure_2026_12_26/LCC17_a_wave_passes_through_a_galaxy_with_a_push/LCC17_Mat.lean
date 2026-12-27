import LCC17_Shape2
/-! Matter's part, the drift's part, and what changes in time. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC17
open LCC1 LCC2 LCC3 LCC16
open LCC14 hiding sl rate
open LCC4 (HasD D_near D_comm)
open LCC9 (grad spread dir)
open LCC10 (hmul Shape)
/-! ### the galaxy's weights -/
noncomputable def Hh (e : Event) : ℝ := gs.f (place e) ^ 7 / (2 * gs.n (place e)) / kpi cc
noncomputable def Qg (g : Fin 2) (e : Event) : ℝ := (gk g).M (place e) * (gs.f (place e) ^ 5 / gs.n (place e))
lemma Hh_e (e : Event) : Hh e = qu (far2 e) / 8 := by
  unfold Hh qu; rw [cc_kpi, g_n, g_f, div_div, div_div]; congr 1; ring
lemma M_e (g : Fin 2) (e : Event) : (gk g).M (place e) = Ma g (far2 e) := by fin_cases g <;> rfl
lemma Qg_e (g : Fin 2) (e : Event) : Qg g e = Ma g (far2 e) * (ff (far2 e) ^ 5 / nn (far2 e)) := by unfold Qg; rw [M_e, g_n, g_f]
section
variable {e : Event} (h : place e ∉ Z0)
include h
lemma up0 : 0 < far2 e := (off_U.1 h).1
lemma Hh_cd : ContDiffAt ℝ ∞ Hh e := ((((home0.f.1 e trivial h).pow 7).div (contDiffAt_const.mul (home0.n.1 e trivial h)) (by have := home0.n0 (place e); positivity))).div_const _
lemma Qg_cd (g : Fin 2) : ContDiffAt ℝ ∞ (Qg g) e := ((home0.M g).1 e trivial h).mul (((home0.f.1 e trivial h).pow 5).div (home0.n.1 e trivial h) (home0.n0 _).ne')
lemma Hh_0 : D 0 Hh e = 0 := D_place' (fun x => gs.f x ^ 7 / (2 * gs.n x) / kpi cc) e ((Hh_cd h).differentiableAt (by simp))
lemma Qg_0 (g : Fin 2) : D 0 (Qg g) e = 0 := D_place' (fun x => (gk g).M x * (gs.f x ^ 5 / gs.n x)) e ((Qg_cd h g).differentiableAt (by simp))
/-! ### matter -/
lemma Y1_di : DifferentiableAt ℝ Y1 (far2 e) := by
  have q := off_U.1 h; have p := up0 h
  have a : ContDiffAt ℝ ∞ Y1 (far2 e) := (((((c_n q.2 p).mul (c_f q.2 p)).mul (c_sl q.2 p)).div (contDiffAt_const.mul (c_sq p)) (mul_ne_zero two_ne_zero (Real.sqrt_pos.2 p).ne'))).neg
  exact a.differentiableAt (by simp)
/-- a pull that depends on the distance, across the way out -/
lemma twi_a {F F1 : ℝ → ℝ} (d : ∀ u, HasDerivAt F (F1 u) u) (d1 : DifferentiableAt ℝ F1 (far2 e)) {v : Space} (o : ⟪place e, v⟫ = 0) (w : Space) : twi (fun x => F (‖x‖ ^ 2)) (place e) v w = 2 * F1 (far2 e) * ⟪v, w⟫ := by
  have t := fun v => rnd_twice (x := place e) (F := F) (F1 := F1) (F2 := deriv F1) (.of_forall fun u => d u) d1.hasDerivAt v
  unfold twi; rw [t, t, t, inner_add_right, o, norm_add_sq_real]; change _ = 2 * F1 (‖place e‖ ^ 2) * _; ring
omit h in
lemma in3 (v w : Space) : ⟪v, w⟫ = ∑ i, v i * w i := by
  rw [PiLp.inner_apply]; exact Finset.sum_congr rfl fun i _ => by simp [mul_comm]
lemma x_v (g : Fin 2) (i : Fin 3) : (rip 0).x g e i = lo 0 e (Xi g (far2 e)) * zA i e := by
  change offZ (Wv (Xi g) (zA i) 0) e = _; rw [offZ_o h, Wv_lo]
lemma x_o (g : Fin 2) : ⟪place e, (rip 0).x g e⟫ = 0 := by
  rw [in3]; simp only [x_v h]
  rw [show ∑ i, place e i * (lo 0 e (Xi g (far2 e)) * zA i e) = lo 0 e (Xi g (far2 e)) * ∑ i, place e i * zA i e by rw [Finset.mul_sum]; exact Finset.sum_congr rfl fun i _ => by ring, x_zA e, mul_zero]
/-- MATTER'S EQUATION, against any change -/
theorem mat_key (g : Fin 2) (w : Space) : (gk g).M (place e) * twi (fun x => gs.n x / gs.f x) (place e) ((rip 0).x g e) w + (gk g).m (place e) * (gk g).f * twi gs.Y (place e) ((rip 0).x g e) w = -∑ i, Qg g e * gait (rip 1) g e i * w i := by
  have p := up0 h; have s := Real.sqrt_pos.2 p; have q := off_U.1 h
  have a := twi_a h NN_d ((N1_cd (offr q.2 p.le)).differentiableAt (by simp)) (x_o h g) w
  have b := twi_a h YY_d (Y1_di h) (x_o h g) w
  rw [show (fun x => gs.n x / gs.f x) = fun x : Space => NN (‖x‖ ^ 2) from rfl, a, show gs.Y = fun x : Space => YY (‖x‖ ^ 2) from rfl, b, M_e]
  have K : Ma g (far2 e) * (2 * N1 (far2 e)) + (gk g).m (place e) * (gk g).f * (2 * Y1 (far2 e)) = Ma g (far2 e) * Kp g (far2 e) := by
    fin_cases g
    · change mo (far2 e) * (2 * (psi (far2 e) / ff (far2 e) ^ 2)) + 0 * 0 * _ = mo (far2 e) * (2 * psi (far2 e) / ff (far2 e) ^ 2); ring
    · change mc (far2 e) * (2 * (psi (far2 e) / ff (far2 e) ^ 2)) + mc (far2 e) * 1 * (2 * -(nn (far2 e) * ff (far2 e) * sl (far2 e) / (2 * √(far2 e)))) = mc (far2 e) * (2 * psi (far2 e) / ff (far2 e) ^ 2 - nn (far2 e) * ff (far2 e) * sl (far2 e) / √(far2 e))
      field_simp; ring
  have m := congrArg (lo 0 e) (matter1 q g)
  rw [lo_smul, lo_smul, lo_W] at m
  have r : ∀ i, Qg g e * gait (rip 1) g e i * w i = -(Ma g (far2 e) * Kp g (far2 e)) * ((rip 0).x g e i * w i) := fun i => by
    rw [gt_e h, Qg_e, x_v h]; linear_combination (-(zA i e * w i)) * m
  rw [Finset.sum_congr rfl fun i _ => r i, ← Finset.mul_sum, ← in3]; linear_combination ⟪(rip 0).x g e, w⟫ * K
/-! ### the drift -/
theorem drift_key (l : Fin 3) : 2 * ∑ i : Fin 3, D i.succ (fun z => Hh z * twist (rip 0) z i l) e + ∑ g, Qg g e * gait (rip 0) g e l = 0 := by
  have q := off_U.1 h; have p := up0 h
  set Fa : ℝ → Al := fun u => qu u • (Vv u 0 - Vv u 2) with hFa
  set Fc : ℝ → Al := fun u => qu u • (Vv u 1 - (2 : ℝ) • Vv u 3) with hFc
  have dc3 := (v3_d q).const_smul (2 : ℝ)
  have da := (qu_d p.le).smul ((v0_d q).sub (v2_d q)); have dc := (qu_d p.le).smul ((v1_d q).sub dc3)
  obtain ⟨A', hA⟩ : ∃ A', HasDerivAt Fa A' (far2 e) := ⟨_, da⟩
  obtain ⟨C', hC⟩ : ∃ C', HasDerivAt Fc C' (far2 e) := ⟨_, dc⟩
  have s : A' + (far2 e • C' + Fc (far2 e)) = -(2 * qu (far2 e)) • Vv (far2 e) 1 + (4 * qu (far2 e)) • Vv (far2 e) 3 - (2 : ℝ) • (Th (far2 e) * Vv (far2 e) 2) := by
    have a := hA.add ((hasDerivAt_id' (far2 e)).smul hC); rw [one_smul] at a
    refine a.unique ((qY_d q).congr_of_eventuallyEq (.of_forall fun u => ?_))
    change qu u • (Vv u 0 - Vv u 2) + u • qu u • (Vv u 1 - (2 : ℝ) • Vv u 3) = qu u • (Vv u 0 + u • Vv u 1 - Vv u 2 - (2 * u) • Vv u 3); module
  have near : ∀ i : Fin 3, D i.succ (fun z => Hh z * twist (rip 0) z i l) e = 1 / 8 * Tx (Fa (far2 e)) (Fc (far2 e)) A' C' 1 i l i e := fun i => by
    have a := (T2_d hA hC (off_0 h) 1 i l i).cmul (1 / 8)
    refine (D_near ?_ _).trans a.v
    filter_upwards [off_near h] with z hz
    rw [Hh_e, tw_e hz 0]; unfold T2; simp only [Wv_lo, hFa, hFc, lo_smul]; ring
  rw [Finset.sum_congr rfl fun i _ => near i, ← Finset.mul_sum, Tx_div]
  have g0 : ∑ g, Qg g e * gait (rip 0) g e l = lo 1 e (Th (far2 e) * Vv (far2 e) 2) * zA l e := by
    rw [← drift1 q, lo_sum, Finset.sum_mul]; exact Finset.sum_congr rfl fun g _ => by rw [gt_e h, Qg_e, lo_smul]; ring
  have t : (2 : ℝ) • A' + (6 : ℝ) • Fc (far2 e) + (2 * far2 e) • C' = (-4 : ℝ) • (Th (far2 e) * Vv (far2 e) 2) := by
    have : (2 : ℝ) • A' + (6 : ℝ) • Fc (far2 e) + (2 * far2 e) • C' = (2 : ℝ) • (A' + (far2 e • C' + Fc (far2 e))) + (4 : ℝ) • Fc (far2 e) := by module
    rw [this, s, hFc]; module
  rw [g0, t, lo_smul]; ring
/-! ### in time -/
lemma tw_t (n : ℕ) (i l : Fin 3) : HasD 0 (fun z => twist (rip n) z i l) (twist (rip (n + 1)) e i l) e := by
  have q := off_U.1 h
  have a := T2_0 (F := fun u => Vv u 0 - Vv u 2) (G := fun u => Vv u 1 - (2 : ℝ) • Vv u 3) ((v0_d q).sub (v2_d q)) ((v1_d q).sub ((v3_d q).const_smul (2 : ℝ))) (off_0 h) (n + 1) i l
  have k : (fun z => twist (rip n) z i l) =ᶠ[𝓝 e] T2 (fun u => Vv u 0 - Vv u 2) (fun u => Vv u 1 - (2 : ℝ) • Vv u 3) (n + 1) i l := by filter_upwards [off_near h] with z hz; exact tw_e hz n i l
  exact ⟨a.d.congr_of_eventuallyEq k, (D_near k _).trans (a.v.trans (tw_e h (n + 1) i l).symm)⟩
lemma gt_t (n : ℕ) (g : Fin 2) (i : Fin 3) : HasD 0 (fun z => gait (rip n) g z i) (gait (rip (n + 1)) g e i) e := by
  have q := off_U.1 h
  have d : HasDerivAt (fun u => Xi g u + Vv u 2) _ (far2 e) := (((cd_Xi g _ q).differentiableAt (by simp)).hasDerivAt).add (v2_d q)
  have a := Wv_D (n + 1) d (p_zA i) (off_0 h) 0
  have k : (fun z => gait (rip n) g z i) =ᶠ[𝓝 e] Wv (fun u => Xi g u + Vv u 2) (zA i) (n + 1) := by filter_upwards [off_near h] with z hz; exact gt_e hz n g i
  refine ⟨a.d.congr_of_eventuallyEq k, (D_near k _).trans (a.v.trans ?_)⟩
  rw [gt_e h]; rfl
/-- space does not grow in the wave -/
lemma sw_0 : swell gs (rip 0) e = 0 := by
  have l1 : spread (rip 0).l e = 0 := Finset.sum_eq_zero fun i _ => D00 _
  have bf : ⟪(rip 0).b e, gradient gs.f (place e)⟫ = 0 := by
    have g := (rnd_grad (x := place e) (F := ff) (F1 := fun u => -(psi u / 2)) (ff_d _)).gradient
    rw [show gradient gs.f (place e) = _ from g, inner_smul_right, real_inner_comm, in3]
    rw [show ∑ i, place e i * (rip 0).b e i = lo 1 e (Vv (far2 e) 2) * ∑ i, place e i * zA i e by rw [Finset.mul_sum]; exact Finset.sum_congr rfl fun i _ => by change _ * (lo 1 e _ * _) = _; ring, x_zA e, mul_zero, mul_zero]
  have d0 : D 0 (rip 0).d e = 0 := D00 _
  unfold LCC14.swell; simp only [d0, l1, b_sp h 0, bf]; simp
end
end LCC17
