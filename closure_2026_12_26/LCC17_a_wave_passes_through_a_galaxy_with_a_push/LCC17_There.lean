import LCC17_Leave
/-! The galaxy the wave is around; that the wave keeps the names; that it is there at the time 0, where the push works; and the swings it is made of. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC17
open LCC1 LCC2 LCC3 LCC16
open LCC14 hiding sl rate
open LCC4 (HasD D_near)
/-! ### LCC16's galaxy, its middle point counted among the places where a ripple need not be smooth -/
section
variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] {F : Event → E} {Z Z' : Set Space} {J : Set ℝ}
lemma soft_mono (h : Z ⊆ Z') (s : Soft Z J F) : Soft Z' J F := ⟨fun e he hz => s.1 e he fun q => hz (h q), s.2⟩
lemma jump_mono (h : Z ⊆ Z') (s : Jump Z J F) : Jump Z' J F := ⟨fun e he hz => s.1 e he fun q => hz (h q), s.2⟩
end
lemma home0 : Home cc gk gs Z0 := { ball_home with
  closed := Z0_cl
  thin := Z0_null
  n := soft_mono gz_Z0 ball_home.n
  f := soft_mono gz_Z0 ball_home.f
  Y := soft_mono gz_Z0 ball_home.Y
  P := jump_mono gz_Z0 ball_home.P
  M := fun j => jump_mono gz_Z0 (ball_home.M j)
  m := fun j => jump_mono gz_Z0 (ball_home.m j)
  door := fun x h => ball_home.door x fun q => h (gz_Z0 q)
  edge := fun x h => ball_home.edge x fun q => h (gz_Z0 q) }
lemma weak0 {la : ℝ} (W : Weak cc gk gs gz hw (1 / 100000) la) : Weak cc gk gs Z0 hw (1 / 100000) la := { W with
  home := home0
  tide := fun j x v h => W.tide j x v fun q => h (gz_Z0 q) }
lemma own0 : Own cc gk gs Z0 := ⟨fun e h => ball_own.clock e fun q => h (gz_Z0 q), fun e h => ball_own.gauss e fun q => h (gz_Z0 q), ball_own.push⟩
theorem galaxy {la : ℝ} (W : Weak cc gk gs gz hw (1 / 100000) la) : Galaxy gw gk gs Z0 hw la := by
  refine ⟨rfl, rfl, rfl, rfl, weak0 W, own0, fun _ => rfl, rfl, rfl, fun x hx => ?_, fun x h1 h2 => ?_⟩
  · have r : rr ≤ ‖x‖ ^ 2 := by have : (16 : ℝ) ≤ ‖x‖ ^ 2 := by nlinarith
                                unfold rr; linarith
    exact ⟨mo_out r, mc_out (rr4.le.trans r), by rw [load_gs]; exact sl_far r⟩
  · have u1 : 1 < ‖x‖ ^ 2 := by nlinarith
    have u4 : ‖x‖ ^ 2 < 4 := by nlinarith
    exact ⟨fun q => q.elim (fun q => by have q : ‖x‖ ^ 2 = 0 := q
                                        linarith) (shell_off u1 u4), lt_of_lt_of_le (by have := ga0; positivity) (mo_shell (nsq0 x) (u4.trans rr4)), mc_p ⟨u1, u4⟩, by rw [load_gs]; exact sl_edge u1.le u4.le, gk_carried u1.le u4.le⟩
/-! ### names kept -/
theorem rip_across (n : ℕ) (e : Event) (j : Fin 3) : ∑ i : Fin 3, D i.succ (fun z => (rip n).s z i j) e = 0 := by
  have o := isOpen_univ (X := ℝ)
  have ct : Continuous fun e => ∑ i : Fin 3, D i.succ (fun z => (rip n).s z i j) e := continuous_finset_sum _ fun i _ => kink_ct ((s_soft i j n).1.D o i.succ)
  have k := ext0 ct (continuous_const (y := (0 : ℝ))) (T := |e 0|) (fun e _ h => ?_) e le_rfl
  · exact abs_nonpos_iff.1 k
  have f := (far0 h).ne'
  have G : (2 : ℝ) • At (far2 e) + (6 : ℝ) • Vv (far2 e) 1 + (2 : ℝ) • Kh (far2 e) = 0 := by
    change (2 : ℝ) • ((1 / 2 : ℝ) • (Vv (far2 e) 1 + Gv (far2 e) (Vv (far2 e)))) + _ + (2 : ℝ) • ((-(1 / 2) : ℝ) • ((7 : ℝ) • Vv (far2 e) 1 + Gv (far2 e) (Vv (far2 e)))) = 0; module
  have G' := congrArg (fun g => sw (Tn n (e 0) * g)) G
  simp only [mul_add, map_add, mul_smul_comm, map_smul, smul_eq_mul, mul_zero, map_zero] at G'
  have z : ∑ i : Fin 3, D i.succ (fun z => (rip n).s z i j) e = 0 := by
    simp only [fun i => s_x i j i n h]
    have o := ax_out e; rw [Fin.sum_univ_three] at o
    have r : far2 e = place e 0 * place e 0 + (place e 1 * place e 1 + place e 2 * place e 2) := by unfold far2; rw [LCC16.nsq, Fin.sum_univ_three]; ring
    have c0 : cx 0 = 0 := rfl
    have c1 : cx 1 = 0 := rfl
    have c2 : cx 2 = 1 := rfl
    have p0 : place e 0 = e 1 := rfl
    have p1 : place e 1 = e 2 := rfl
    have p2 : place e 2 = e 3 := rfl
    have h1 : ∑ i : Fin 3, dQ1 i j i e = 0 := by fin_cases j <;> simp [Fin.sum_univ_three, dQ1, cx, Jx', axle]
    have h2 : ∑ i : Fin 3, place e i * Q1 i j e = zA j e := by
      rw [Fin.sum_univ_three]; unfold Q1 zA; rw [c0, c1, c2]
      linear_combination cx j * o
    have h3 : ∑ i : Fin 3, dQ2 i j i e = 6 * zA j e := by fin_cases j <;> simp [Fin.sum_univ_three, dQ2, zA, cx, Jx', ax, axle, p0, p1, p2] <;> ring
    have h4 : ∑ i : Fin 3, 2 * (place e i * Q2 i j e) / far2 e = 2 * zA j e := by
      rw [← Finset.sum_div, div_eq_iff f, r, Fin.sum_univ_three]; unfold Q2 zA
      linear_combination 2 * place e 2 * place e j * o
    unfold Wv; simp only [Finset.sum_add_distrib, ← Finset.mul_sum]
    rw [h1, h2, h3, h4]; linear_combination zA j e * G'
  rw [z, abs_zero]
/-! ### it is there -/
section
variable (w : Iw) {r : ℝ}
lemma E52 (h : 0 < r) (c : 1 / 5 ≤ Er r * √(Er r)) : ∫ s in Ioc 0 r, Er s ^ 2 * √(Er s) ≤ 8 / 15 := by
  rw [up_eq (q := fun s => Er s ^ 2 * √(Er s)) (Q := fun s => -(2 / 3) * (Er s * √(Er s))) h (fun s hs => (((Er_d hs).fun_mul (sE_d hs)).const_mul (-(2 / 3))).congr_deriv (by ring)) ((Er_ct.pow 2).mul sE_ct)]
  have e0 : Er 0 = 1 := by unfold Er; norm_num
  rw [e0, Real.sqrt_one]; linarith
/-- near r = 5/3 the wave is made of the swing that has no edge at the middle -/
lemma F0_near (h : 0 < r) (c : 1 / 5 ≤ Er r * √(Er r)) : 13 / 25 ≤ Fs w r 0 := by
  have d := (sys6 w.2).dens (Fs_ct w) zero_le_two (fun r h => Fs_b w h) 0 h
  have b := J_le ((((sys6 w.2).gi 0 r h).const_mul 2)) d.1
  rw [integral_const_mul] at b
  have g : ∫ s in Dm (ups 0) r, gg6 0 s ≤ 45 / 100 * (8 / 15) := by
    change ∫ s in Ioc 0 r, 45 / 100 * (Er s ^ 2 * √(Er s)) ≤ _
    rw [integral_const_mul]; have := E52 h c; linarith
  have e := Fs_e w h 0
  have f : F00 0 = 1 := rfl
  have := (abs_le.1 (b.trans (mul_le_mul_of_nonneg_left g zero_le_two))).1
  rw [e, f]; linarith
lemma F1_near (h : 0 < r) : |Fs w r 1| ≤ 2 / 5 * (r * Er r) ^ 6 := by
  have d := (sys6 w.2).dens (Fs_ct w) zero_le_two (fun r h => Fs_b w h) 1 h
  have b := J_le ((((sys6 w.2).gi 1 r h).const_mul 2)) d.1
  rw [integral_const_mul] at b
  have g : ∫ s in Dm (ups 1) r, gg6 1 s ≤ 12 / 10 * ((r * Er r) ^ 6 / 6) := by
    change ∫ s in Ioc 0 r, 12 / 10 * (s ^ 5 * Er s ^ 5) * (Er s ^ 2 * √(Er s)) ≤ _
    have cq : ContinuousOn (fun s => s ^ 5 * Er s ^ 7) (Ici 0) := (idc.pow 5).mul (Er_ct.pow 7)
    refine (up_le (q := fun s => 12 / 10 * (s ^ 5 * Er s ^ 7)) h cc1 (continuousOn_const.mul cq) fun s hs _ => ?_).trans ?_
    · have := E0 hs; have := sE_1 hs
      calc _ ≤ 12 / 10 * (s ^ 5 * Er s ^ 5) * (Er s ^ 2 * 1) := by gcongr
        _ = _ := by ring
    · rw [integral_const_mul, up_eq (q := fun s => s ^ 5 * Er s ^ 7) (Q := fun s => (s * Er s) ^ 6 / 6) h (fun s hs => ((((hasDerivAt_id' s).fun_mul (Er_d hs)).fun_pow 6).div_const 6).congr_deriv ?_) cq]
      · norm_num
      · have : 1 - s * Er s = Er s := by have p := Er_p hs; unfold Er; field_simp; ring
        calc _ = (s * Er s) ^ 5 * (Er s * (1 - s * Er s)) := by push_cast; ring
          _ = _ := by rw [this]; ring
  have e := Fs_e w h 1
  have f : F00 1 = 0 := rfl
  rw [e, f, zero_add]; linarith
lemma Sz_low {z : ℝ} (h1 : 33 / 20 ≤ z) (h2 : z ≤ 344 / 100) : 23 / 100 ≤ Sz z := by
  have z0 : 0 < z := by linarith
  have g := climb (r := z) (g := fun y => 3 * Real.sin y - 3 * y * Real.cos y - y ^ 2 * Real.sin y - (y ^ 5 / 15 - y ^ 7 / 210)) (g' := fun y => y * (Real.sin y - y * Real.cos y) - (y ^ 4 / 3 - y ^ 6 / 30)) (fun y _ => ?_) (fun y hy => ?_) (by simp) z0.le
  · have k : 0 ≤ 3 * Real.sin z - 3 * z * Real.cos z - z ^ 2 * Real.sin z - (z ^ 5 / 15 - z ^ 7 / 210) := g
    have e : Sz z = (3 * Real.sin z - 3 * z * Real.cos z - z ^ 2 * Real.sin z) / z ^ 2 := by unfold Sz; field_simp; ring
    rw [e, le_div_iff₀ (by positivity)]
    have q : 23 / 100 ≤ z ^ 3 * (1 / 15 - z ^ 2 / 210) := by
      have p : 0 ≤ 1 / 15 - z ^ 2 / 210 := by nlinarith
      rcases le_total z 3 with l | l
      · rcases le_total z 2 with m | m
        · have c1 : (33 / 20 : ℝ) ^ 3 ≤ z ^ 3 := by gcongr
          rcases le_total z (18 / 10) with n | n
          · have : 23 / 100 ≤ (33 / 20 : ℝ) ^ 3 * (1 / 15 - z ^ 2 / 210) ∨ z ≥ 1.7 := by
              rcases le_total z 1.7 with o | o
              · left; have : z ^ 2 ≤ 1.7 ^ 2 := by gcongr
                norm_num at this ⊢; linarith
              · exact .inr o
            rcases this with this | this
            · exact this.trans (mul_le_mul_of_nonneg_right c1 p)
            · have c2 : (1.7 : ℝ) ^ 3 ≤ z ^ 3 := by gcongr
              refine le_trans ?_ (mul_le_mul_of_nonneg_right c2 p)
              have : z ^ 2 ≤ (18 / 10) ^ 2 := by gcongr
              norm_num at this ⊢; linarith
          · have c2 : (18 / 10 : ℝ) ^ 3 ≤ z ^ 3 := by gcongr
            refine le_trans ?_ (mul_le_mul_of_nonneg_right c2 p)
            have : z ^ 2 ≤ 2 ^ 2 := by gcongr
            norm_num at this ⊢; linarith
        · have c2 : (2 : ℝ) ^ 3 ≤ z ^ 3 := by gcongr
          rcases le_total z (5 / 2) with n | n
          · refine le_trans ?_ (mul_le_mul_of_nonneg_right c2 p)
            have : z ^ 2 ≤ (5 / 2) ^ 2 := by gcongr
            norm_num at this ⊢; linarith
          · have c3 : (5 / 2 : ℝ) ^ 3 ≤ z ^ 3 := by gcongr
            refine le_trans ?_ (mul_le_mul_of_nonneg_right c3 p)
            have : z ^ 2 ≤ 3 ^ 2 := by gcongr
            norm_num at this ⊢; linarith
      · have c2 : (3 : ℝ) ^ 3 ≤ z ^ 3 := by gcongr
        refine le_trans ?_ (mul_le_mul_of_nonneg_right c2 p)
        have : z ^ 2 ≤ (344 / 100) ^ 2 := by gcongr
        norm_num at this ⊢; linarith
    calc 23 / 100 * z ^ 2 ≤ z ^ 3 * (1 / 15 - z ^ 2 / 210) * z ^ 2 := by gcongr
      _ = z ^ 5 / 15 - z ^ 7 / 210 := by ring
      _ ≤ _ := by linarith
  · have s := Real.hasDerivAt_sin y; have c := Real.hasDerivAt_cos y; have i := hasDerivAt_id' y
    exact (((s.const_mul 3).fun_sub ((i.const_mul 3).fun_mul c)).fun_sub ((i.fun_pow 2).fun_mul s) |>.fun_sub (((i.fun_pow 5).div_const 15).fun_sub ((i.fun_pow 7).div_const 210))).congr_deriv (by push_cast; ring)
  · have b := climb (r := y) (g := fun x => Real.sin x - x * Real.cos x - (x ^ 3 / 3 - x ^ 5 / 30)) (g' := fun x => x * Real.sin x - (x ^ 2 - x ^ 4 / 6)) (fun x _ => ?_) (fun x hx => ?_) (by simp) hy.le
    · have b : 0 ≤ Real.sin y - y * Real.cos y - (y ^ 3 / 3 - y ^ 5 / 30) := b
      nlinarith [mul_nonneg hy.le b]
    · have s := Real.hasDerivAt_sin x; have c := Real.hasDerivAt_cos x; have i := hasDerivAt_id' x
      exact ((s.fun_sub (i.fun_mul c)).fun_sub (((i.fun_pow 3).div_const 3).fun_sub ((i.fun_pow 5).div_const 30))).congr_deriv (by push_cast; ring)
    · have := Real.sin_ge_sub_cube hx.le
      nlinarith [mul_le_mul_of_nonneg_left this hx.le]
lemma ta_pos : 0 < ta w (5 / 3) (Fs w (5 / 3)) := by
  have h : (0 : ℝ) < 5 / 3 := by norm_num
  have E : Er (5 / 3) = 3 / 8 := by unfold Er; norm_num
  have c : 1 / 5 ≤ Er (5 / 3) * √(Er (5 / 3)) := by
    rw [E]; have : (6 / 10 : ℝ) ≤ √(3 / 8) := Real.le_sqrt_of_sq_le (by norm_num)
    linarith
  obtain ⟨z0, z1, z2⟩ := lz w.2 h
  have a := F0_near w h c; have b := F1_near w h
  have S := Sz_low (z := w * xx (5 / 3)) (by linarith) (by linarith)
  have C := Cz_all z0
  have C' : |Cz (w * xx (5 / 3))| ≤ 97 / 25 := by
    have i1 := inv_l h z1 1 3 (by norm_num); have i2 := inv_l h z1 2 3 (by norm_num)
    rw [pow_one, pow_one] at i1; norm_num at i1 i2; linarith
  have H : 27 / 1000 ≤ hp w (5 / 3) (Fs w (5 / 3)) := by
    unfold hp
    have p : 13 / 25 * (23 / 100) ≤ Fs w (5 / 3) 0 * Sz (w * xx (5 / 3)) := mul_le_mul a S (by norm_num) (by linarith)
    have q : |Fs w (5 / 3) 1 * Cz (w * xx (5 / 3))| ≤ 2 / 5 * (5 / 3 * (3 / 8)) ^ 6 * (97 / 25) := by
      rw [abs_mul]; rw [E] at b; exact mul_le_mul b C' (abs_nonneg _) (by norm_num)
    have := (abs_le.1 q).1; norm_num at this p ⊢; linarith
  have R := (R_b h).1; have Q := qa_b h
  have Q2 : qa (5 / 3) ≤ 2 := by
    have f := pow_le_pow_left₀ (fp (5 / 3)).le (ff_le (sq_nonneg (5 / 3))) 7; have n := nn_ge (sq_nonneg (5 / 3 : ℝ))
    unfold qa; rw [div_le_iff₀ (np _)]; norm_num at f n ⊢; linarith
  have b5 := Fs_b w h 5
  have b5' : |Fs w (5 / 3) 5| ≤ 1 / 2000 := b5.trans (by change 2 * (1 / 4000 * ((5 / 3) ^ 5 * Er (5 / 3) ^ 5)) ≤ _; rw [E]; norm_num)
  have b3 := b_23 h zero_le_two (Fs_b w h)
  have w2 : 0 ≤ ((w : ℝ) ^ 2)⁻¹ ∧ ((w : ℝ) ^ 2)⁻¹ ≤ 1 := ⟨by positivity, inv_le_one_of_one_le₀ (one_le_pow₀ w.2.1)⟩
  have P : 4 / 100 ≤ PP w (5 / 3) (Fs w (5 / 3)) := by
    unfold PP; rw [E]
    have p : 5 / 3 * (27 / 1000) ≤ Rr (5 / 3) * hp w (5 / 3) (Fs w (5 / 3)) := mul_le_mul R H (by norm_num) (by linarith)
    have q : |Fs w (5 / 3) 5 * (3 / 8) * ((w : ℝ) ^ 2)⁻¹| ≤ 1 / 2000 * (3 / 8) * 1 := by
      rw [abs_mul, abs_mul, abs_of_nonneg w2.1, abs_of_pos (by norm_num : (0 : ℝ) < 3 / 8)]; gcongr; exact w2.2
    have := (abs_le.1 q).1; norm_num at p this ⊢; linarith
  have Y : 1 / 200 ≤ Yt w (5 / 3) (Fs w (5 / 3)) := by
    unfold Yt
    have q0 : 0 < qa (5 / 3) := by linarith
    have k : 1 / 8 ≤ 2 / (qa (5 / 3) * (5 / 3) ^ 4) := by rw [div_le_div_iff₀ (by norm_num) (by positivity)]; norm_num; linarith
    calc (1 : ℝ) / 200 = 1 / 8 * (4 / 100) := by norm_num
      _ ≤ _ := mul_le_mul k P (by norm_num) (by positivity)
  unfold ta; rw [E] at b3
  have := (abs_le.1 b3).1; have c3 : (2 : ℝ) * (2 / 1000 * (3 / 8) ^ 3) ≤ 1 / 1000 := by norm_num
  linarith
end
lemma sw_pos {g : Al} (h : ∀ w, 0 < g w) : 0 < sw g := by
  rw [sw_e]; exact intervalIntegral.intervalIntegral_pos_of_pos ((acts g).intervalIntegrable _ _) (fun q => h _) one_lt_two
lemma Tn_0 : Tn 0 0 = 1 := by ext w; change (w : ℝ) ^ 0 * Real.cos (w * 0 + (0 : ℕ) * (Real.pi / 2)) = 1; simp
/-- a place in the shell -/
noncomputable def spt : Event := Fin.cons 0 ![1, 0, 4 / 3]
lemma spt_u : far2 spt = 25 / 9 := by unfold far2; rw [LCC16.nsq, Fin.sum_univ_three]; change (1 : ℝ) * 1 + 0 * 0 + 4 / 3 * (4 / 3) = _; norm_num
lemma spt_s : √(far2 spt) = 5 / 3 := by rw [spt_u, show (25 / 9 : ℝ) = (5 / 3) ^ 2 by norm_num]; exact Real.sqrt_sq (by norm_num)
lemma spt_z : zA 1 spt = 4 / 3 := by change (4 / 3 : ℝ) * 1 = _; norm_num
lemma spt_o : place spt ∉ Z0 := off_U.2 ⟨by rw [spt_u]; norm_num, by rw [spt_u]; exact shell_off (by norm_num) (by norm_num)⟩
lemma spt_t : 0 < sw (Vv (far2 spt) 0 + far2 spt • Vv (far2 spt) 1) := sw_pos fun w => by
  have u0 : 0 < far2 spt := by rw [spt_u]; norm_num
  have := ta_e u0 w; rw [spt_s] at this
  change 0 < Vv (far2 spt) 0 w + far2 spt * Vv (far2 spt) 1 w; rw [this]; exact ta_pos w
/-- the shape along the way from the middle -/
lemma s_out (n : ℕ) (e : Event) (i : Fin 3) : ∑ j : Fin 3, (rip n).s e i j * place e j = sw (Tn n (e 0) * (Vv (far2 e) 0 + far2 e • Vv (far2 e) 1)) * zA i e := by
  have o := ax_out e; rw [Fin.sum_univ_three] at o
  have r : far2 e = place e 0 * place e 0 + (place e 1 * place e 1 + place e 2 * place e 2) := by unfold far2; rw [LCC16.nsq, Fin.sum_univ_three]; ring
  have c0 : cx 0 = 0 := rfl
  have c1 : cx 1 = 0 := rfl
  have c2 : cx 2 = 1 := rfl
  have a : ∑ j : Fin 3, Q1 i j e * place e j = zA i e := by rw [Fin.sum_univ_three]; unfold Q1 zA; rw [c0, c1, c2]; linear_combination cx i * o
  have b : ∑ j : Fin 3, Q2 i j e * place e j = far2 e * zA i e := by rw [r, Fin.sum_univ_three]; unfold Q2 zA; linear_combination place e 2 * place e i * o
  change ∑ j : Fin 3, (sw _ * Q1 i j e + sw _ * Q2 i j e) * place e j = _
  simp only [add_mul, Finset.sum_add_distrib, mul_assoc, ← Finset.mul_sum]
  rw [a, b, mul_add, map_add, mul_smul_comm, map_smul, smul_eq_mul]; ring
/-- IT IS IN THE GALAXY at the time 0, where the push works, and the push's flux ripples there too -/
theorem rip_there : ∃ e, e 0 = 0 ∧ 1 < ‖place e‖ ∧ ‖place e‖ < 2 ∧ (rip 0).s e ≠ 0 ∧ (rip 0).p e ≠ 0 := by
  have t := spt_t
  refine ⟨spt, rfl, by rw [← sq_far, spt_s]; norm_num, by rw [← sq_far, spt_s]; norm_num, fun h => ?_, fun h => ?_⟩
  · have := s_out 0 spt 1
    rw [h, show spt 0 = 0 from rfl, Tn_0, one_mul, spt_z] at this
    simp only [Pi.zero_apply, zero_mul, Finset.sum_const_zero] at this; linarith
  · have := congrArg (fun v : Space => v 1) h
    change offZ (Wv Pw (zA 1) 0) spt = 0 at this
    rw [offZ_o spt_o] at this; unfold Wv Pw at this
    rw [show spt 0 = 0 from rfl, Tn_0, one_mul, map_smul, smul_eq_mul, spt_z] at this
    exact (mul_pos (mul_pos (pp_pos (far2 spt)) t) (by norm_num : (0 : ℝ) < 4 / 3)).ne' this
/-- THE SWINGS IT IS MADE OF: 1 to 2, all at their height at the time 0 -/
theorem rip_band : ∃ F : ℝ → Space → Fin 3 → Fin 3 → ℝ, ∀ e i j, (rip 0).s e i j = ∫ q in (1 : ℝ)..2, Real.cos (q * e 0) * F q (place e) i j := by
  refine ⟨fun q x i j => Vv (‖x‖ ^ 2) 0 (projIcc 1 2 l12 q) * Q1 i j (Fin.cons 0 fun i => x i) + Vv (‖x‖ ^ 2) 1 (projIcc 1 2 l12 q) * Q2 i j (Fin.cons 0 fun i => x i), fun e i j => ?_⟩
  have a : (rip 0).s e i j = sw (Tn 0 (e 0) * (Q1 i j e • Vv (far2 e) 0 + Q2 i j e • Vv (far2 e) 1)) := by
    change sw _ * _ + sw _ * _ = _; rw [mul_add, map_add, mul_smul_comm, mul_smul_comm, map_smul, map_smul, smul_eq_mul, smul_eq_mul]; ring
  rw [a, sw_e]; refine intervalIntegral.integral_congr fun q hq => ?_
  rw [uIcc_of_le l12] at hq
  change (projIcc 1 2 l12 q : ℝ) ^ 0 * Real.cos ((projIcc 1 2 l12 q : ℝ) * e 0 + (0 : ℕ) * (Real.pi / 2)) * (Q1 i j e * Vv (far2 e) 0 _ + Q2 i j e * Vv (far2 e) 1 _) = Real.cos (q * e 0) * (Vv (far2 e) 0 _ * Q1 i j e + Vv (far2 e) 1 _ * Q2 i j e)
  rw [pr_w q hq]; simp only [pow_zero, Nat.cast_zero, zero_mul, add_zero, one_mul]; ring
end LCC17
