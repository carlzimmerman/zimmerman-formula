import LCC11_Wave
import LCC10_False
/-! The altered statements F1 to F5 are false. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC11
open LCC1 LCC3
open LCC2 hiding one
open LCC4 (HasD D_near D_comm)
open LCC9 (dir stiff carry calm side phase spread grad lap Glued Fine cube carry_pos nb stiff_pos ratio inner_b dir_norm dir_self dir_smul big big_pos cw sw cw_t cw_x sw_t sw_x cw_lap cw_lap3 find sumsq tone tone_cd tone_d tone_dd tone_le ex bx qx bx0 bx_norm bx_dir qx_k qx_norm qx_side ex_edge ex_D0 off)
open LCC10

/-- the box in which the waves below fit -/
noncomputable def LL : ℝ := 2 * Real.pi
lemma LL_pos : 0 < LL := by unfold LL; positivity
/-- whole numbers of crests -/
def Whole (q : Space) : Prop := ∃ n : Fin 3 → ℤ, ∀ i, q i = n i
lemma Whole.fit {q : Space} (h : Whole q) : ∃ n : Fin 3 → ℤ, ∀ i, q i * LL = 2 * Real.pi * n i := by obtain ⟨n, hn⟩ := h; exact ⟨n, fun i => by rw [hn i]; unfold LL; ring⟩
variable {q : Space} {d : ℝ} {φ : ℝ → ℝ}
lemma glue_cw (h : Whole q) : Glued LL (cw q d φ) := fun e i => by
  have c := gw_glue (d := d) h.fit e i
  show φ ((e + LL • Pi.single i.succ 1 : Event) 0) * Real.cos (phase q (e + LL • Pi.single i.succ 1) + d) = φ (e 0) * Real.cos (phase q e + d)
  rw [show Real.cos (phase q (e + LL • Pi.single i.succ 1) + d) = _ from c]; simp [(Fin.succ_ne_zero i).symm]
lemma glue_sw (h : Whole q) : Glued LL (sw q d φ) := by
  have e : sw q d φ = cw q (d - Real.pi / 2) φ := funext fun z => by unfold LCC9.sw LCC9.cw; rw [← add_sub_assoc, Real.cos_sub_pi_div_two]
  rw [e]; exact glue_cw h
/-- a wave has no even part -/
lemma mean_cw (h : Whole q) (q0 : q ≠ 0) (hφ : ContDiff ℝ ∞ φ) (t : ℝ) : ∫ x in cube LL, cw q d φ (Fin.cons t x) = 0 := by
  have ex' : ∃ i, q i ≠ 0 := by by_contra k; push Not at k; exact q0 (by ext i; simpa using k i)
  obtain ⟨i, hi⟩ := ex'
  have M := LCC9.mk_smooth (q := q) (d := d) hφ hφ (contDiff_const (c := (0 : Space)))
  have k := cube_div (J := univ) (F := fun j e => (if j = i then (q i)⁻¹ else 0) * sw q d φ e) LL_pos isOpen_univ ordConnected_univ (fun j e _ => contDiffAt_const.mul M.Y.contDiffAt) (fun j e l => congrArg _ (glue_sw h e l)) (t := t) trivial
  rw [← k]; congr 1; funext x
  rw [Finset.sum_congr rfl fun j _ => ((sw_x (q := q) (d := d) (φ := φ) (e := Fin.cons t x) (hφ.differentiable (by simp) _) j).cmul (if j = i then (q i)⁻¹ else 0)).v]
  simp only [ite_mul, zero_mul, Finset.sum_ite_eq', Finset.mem_univ, ite_true]
  rw [← mul_assoc, inv_mul_cancel₀ hi, one_mul]

lemma qx_whole : Whole qx := ⟨![1, 1, 0], fun i => by fin_cases i <;> simp [LCC9.qx]⟩
lemma qx_ne : qx ≠ 0 := fun h => by have := qx_norm; rw [h] at this; norm_num at this

/-- the clock before this one had a ripple of its own -/
theorem f1 : ¬ F1 := fun h => by
  have hs : 0 < side bx qx := by rw [qx_side]; norm_num
  have o0 := om_pos (c := ex) (lam := 1) one_pos bx0 hs
  have w1 : √(om ex 1 bx qx) ≠ 0 := (Real.sqrt_pos.2 o0).ne'
  have H : ∀ t, deriv (deriv (tone (√(om ex 1 bx qx)) 1 0)) t = -(om ex 1 bx qx * tone (√(om ex 1 bx qx)) 1 0 t) := fun t => by rw [tone_dd w1, Real.sq_sqrt o0.le]
  have cA := tone_cd (√(om ex 1 bx qx)) 1 0
  have F : LCC10.Fits LL (go 0 ex 1 bx qx 0 (tone (√(om ex 1 bx qx)) 1 0)) := by
    refine ⟨glue_cw qx_whole, fun _ _ => rfl, fun e i => ?_, glue_sw (d := 0) (φ := fun t => ‖bx‖ / carry ex ‖bx‖ * (‖bx‖ * ⟪qx, dir bx⟫ / big ex bx qx) * tone (√(om ex 1 bx qx)) 1 0 t) qx_whole, fun e i => ?_⟩
    · show (2 * cw qx 0 _ (e + LL • Pi.single i.succ 1)) • _ = (2 * cw qx 0 _ e) • _
      rw [glue_cw qx_whole e i]
    · show Real.cos (phase qx (e + LL • Pi.single i.succ 1) + 0) • _ = Real.cos (phase qx e + 0) • _
      rw [show Real.cos (phase qx (e + LL • Pi.single i.succ 1) + 0) = _ from gw_glue qx_whole.fit e i]; simp [(Fin.succ_ne_zero i).symm]
  have k := h ex 1 LL bx _ ex_D0 one_pos LL_pos bx0 (go_smooth (k := 0) (c := ex) (lam := 1) (b := bx) (q := qx) (d := 0) cA) F (fun t => mean_cw qx_whole qx_ne cA t) (go_obeys (by norm_num) bx0 hs o0.ne' cA H) 0
  have : (go 0 ex 1 bx qx 0 (tone (√(om ex 1 bx qx)) 1 0)).a 0 = 1 := by show cw qx 0 _ 0 = 1; simp [LCC9.cw, LCC9.tone, LCC9.phase]
  rw [this] at k; exact one_ne_zero k

/-- if the expansion itself is merely forced to be even, the clock's rate rings on -/
theorem f2 : ¬ F2 := fun h => by
  have hs : 0 < side bx qx := by rw [qx_side]; norm_num
  have B := big_pos (c := ex) bx0 hs; have n := nb bx0; have g := ex.hG; have pi := Real.pi_pos
  have q0 : 0 < ‖qx‖ := norm_pos_iff.2 qx_ne
  let om' : ℝ := 4 / 3 * ‖qx‖ ^ 4 * big ex bx qx / (16 * Real.pi * ex.G * (‖bx‖ * (‖bx‖ * side bx qx)))
  have o0 : 0 < om' := by positivity
  have w1 : √om' ≠ 0 := (Real.sqrt_pos.2 o0).ne'
  let A := tone (√om') 1 0
  have cA : ContDiff ℝ ∞ A := tone_cd _ 1 0
  have H : ∀ t, deriv (deriv A) t = -(om' * A t) := fun t => by rw [tone_dd w1, Real.sq_sqrt o0.le]
  let X : ℝ → ℝ := fun t => om'⁻¹ * A t
  have cX : ContDiff ℝ ∞ X := contDiff_const.mul cA
  have HX : ∀ t, deriv (deriv X) t = -A t := fun t => by
    have d1 : deriv X = fun t => om'⁻¹ * deriv A t := funext fun t => ((sm_d cA t).const_mul _).deriv
    rw [d1, ((sm_d (sm' cA) t).const_mul _).deriv, H]; have := o0.ne'; field_simp
  let gg : ℝ → ℝ := fun t => ‖bx‖ / carry ex ‖bx‖ * (‖bx‖ * ⟪qx, dir bx⟫ / big ex bx qx) * A t
  have cg : ContDiff ℝ ∞ gg := contDiff_const.mul cA
  let hh : ℝ → Space := fun t => A t • ln ex bx qx
  have ch : ContDiff ℝ ∞ hh := cA.smul contDiff_const
  let W : LCC10.Rip 0 := wv 0 (1 / 3) qx 0 A X gg hh
  have cY := (LCC9.mk_smooth (q := qx) (d := 0) cA (contDiff_const.mul (sm' cX) : ContDiff ℝ ∞ fun t => 2 / 3 * deriv X t) ch).Y
  let G : Rip 0 := ⟨W.a, W.b, W.s, fun e => sw qx 0 (fun t => 2 / 3 * deriv X t) e • qx, W.u, W.p, W.x⟩
  have WS : LCC10.Smooth univ W := wv_smooth cA cX cg ch
  have S : Smooth univ G := ⟨WS.a, WS.b, WS.s, fun e _ => ContDiffAt.fun_smul (f := sw qx 0 (fun t => 2 / 3 * deriv X t)) (g := fun _ => qx) cY.contDiffAt contDiffAt_const, WS.u, WS.p, WS.x, WS.sym, WS.near⟩
  have rt : ∀ e i j, rate G e i j = lay (1 / 3) qx i j * cw qx 0 (deriv X) e := fun e i j => wv_rate (k := 0) (cc := 1 / 3) (q := qx) (d := 0) (A := A) (g := gg) (h := hh) cX e i j
  have tr : ∀ e, ∑ n, rate G e n n = 0 := fun e => by simp only [rt, ← Finset.sum_mul, tr_lay]; norm_num
  have sp : ∀ e, spread G.l e = 2 / 3 * ‖qx‖ ^ 2 * cw qx 0 (deriv X) e := fun e => by
    have p : ∀ i : Fin 3, D i.succ (fun z => G.l z i) e = qx i * (qx i * cw qx 0 (fun t => 2 / 3 * deriv X t) e) := fun i => by
      rw [show (fun z => G.l z i) = fun z => qx i * sw qx 0 (fun t => 2 / 3 * deriv X t) z from funext fun z => by simp [G]; ring]
      exact ((sw_x (((sm' cX).differentiable (by simp) _).const_mul _) i).cmul _).v
    unfold LCC9.spread; simp only [p, ← sumsq qx, Fin.sum_univ_three]; unfold LCC9.cw; ring
  have bnd : ∀ e i j, rate G e i j - one i j (∑ n, rate G e n n + spread G.l e) = (qx i * qx j - one i j (‖qx‖ ^ 2)) * cw qx 0 (deriv X) e := fun e i j => by
    rw [tr, sp, rt]; unfold lay one; split_ifs <;> ring
  have O : Forced ex bx G := {
    even := fun e i => by rw [show (fun z => ∑ n, rate G z n n) = fun _ => 0 from funext tr]; exact (HasD.const 0).v
    clock := fun e => by
      have b1 : bent G e = -(4 * (1 / 3) * ‖qx‖ ^ 4) * cw qx 0 X e := wv_bent (k := 0) (cc := 1 / 3) (q := qx) (d := 0) (A := A) (g := gg) (h := hh) cX e
      have p1 : ⟪G.p e, bx⟫ = A (e 0) * Real.cos (phase qx e + 0) * -(‖bx‖ * (‖bx‖ * side bx qx) / big ex bx qx) := by
        show ⟪Real.cos (phase qx e + 0) • A (e 0) • ln ex bx qx, bx⟫ = _
        rw [real_inner_smul_left, real_inner_smul_left, real_inner_comm, inner_b bx0, ln_n bx0]; ring
      rw [b1, p1]; show _ * (om'⁻¹ * A (e 0) * Real.cos (phase qx e + 0)) = _
      have : om'⁻¹ = 16 * Real.pi * ex.G * (‖bx‖ * (‖bx‖ * side bx qx)) / (4 / 3 * ‖qx‖ ^ 4 * big ex bx qx) := inv_div _ _
      rw [this]; have := B.ne'; have := q0.ne'; field_simp
    drift := fun e j => by
      have p : ∀ i : Fin 3, D i.succ (fun z => rate G z i j - one i j (∑ n, rate G z n n + spread G.l z)) e = (qx i * qx j - one i j (‖qx‖ ^ 2)) * (-(qx i) * sw qx 0 (deriv X) e) := fun i => by
        rw [show (fun z => rate G z i j - one i j (∑ n, rate G z n n + spread G.l z)) = _ from funext fun z => bnd z i j]
        exact ((cw_x ((sm' cX).differentiable (by simp) _) i).cmul _).v
      simp only [p, ← sumsq qx]; fin_cases j <;> simp [Fin.sum_univ_three, one] <;> ring
    shape := fun e i j => by
      rw [show (fun z => rate G z i j - one i j (∑ n, rate G z n n + spread G.l z)) = _ from funext fun z => bnd z i j]
      have dA : ∀ t ∈ (univ : Set ℝ), DifferentiableAt ℝ A t := fun t _ => cA.differentiable (by simp) t
      have hF : ∀ e : Event, e 0 ∈ (univ : Set ℝ) → G.a e = cw qx 0 A e := fun _ _ => rfl
      rw [((cw_t (sm_d (sm' cX) _)).cmul _).v, cw_lap isOpen_univ dA hF i j e trivial, cw_lap3 isOpen_univ dA hF e trivial]
      unfold LCC9.cw one; rw [HX]; split_ifs <;> ring
    charge := fun e => by
      have := LCC9.mk_spread (q := qx) (d := 0) (u := A) (v := gg) ch e
      show spread (LCC9.mk qx 0 A gg hh).P e = 0
      rw [this]; show -⟪qx, A (e 0) • ln ex bx qx⟫ * _ = 0; rw [real_inner_smul_right, ln_q]; ring
    push := fun e => by
      -- as in LCC10: the same clock's rate, flux and potential go with any lam
      have hl := om_pos (c := ex) (lam := 1) one_pos bx0 hs
      have k := (go_obeys (k := 0) (c := ex) (lam := 1) (b := bx) (q := qx) (d := 0) (m := fun _ => 0) (by norm_num) bx0 hs hl.ne' (tone_cd (√(om ex 1 bx qx)) (A (e 0)) 0) (fun t => by rw [tone_dd (Real.sqrt_pos.2 hl).ne', Real.sq_sqrt hl.le])).push (Fin.cons 0 fun i => e i.succ) trivial
      have t0 : tone (√(om ex 1 bx qx)) (A (e 0)) 0 0 = A (e 0) := by simp [LCC9.tone]
      have ph : phase qx (Fin.cons 0 fun i => e i.succ : Event) = phase qx e := by unfold LCC9.phase; simp
      have g1 : ∀ (g : ℝ → ℝ) (cg : ContDiff ℝ ∞ g) (e : Event), grad (sw qx 0 g) e = (g (e 0) * Real.cos (phase qx e + 0)) • qx := fun g cg e => LCC9.mk_Y (q := qx) (d := 0) (u := A) (h := fun _ => 0) cg e
      have k1 : grad (sw qx 0 fun t => ‖bx‖ / carry ex ‖bx‖ * (‖bx‖ * ⟪qx, dir bx⟫ / big ex bx qx) * tone (√(om ex 1 bx qx)) (A (e 0)) 0 t) (Fin.cons 0 fun i => e i.succ)
          = cw qx 0 (tone (√(om ex 1 bx qx)) (A (e 0)) 0) (Fin.cons 0 fun i => e i.succ) • bx + (stiff ex ‖bx‖ * ⟪Real.cos (phase qx (Fin.cons 0 fun i => e i.succ : Event) + 0) • (tone (√(om ex 1 bx qx)) (A (e 0)) 0 ((Fin.cons 0 fun i => e i.succ : Event) 0) • ln ex bx qx), dir bx⟫) • dir bx + (‖bx‖ / carry ex ‖bx‖) • (Real.cos (phase qx (Fin.cons 0 fun i => e i.succ : Event) + 0) • (tone (√(om ex 1 bx qx)) (A (e 0)) 0 ((Fin.cons 0 fun i => e i.succ : Event) 0) • ln ex bx qx) - ⟪Real.cos (phase qx (Fin.cons 0 fun i => e i.succ : Event) + 0) • (tone (√(om ex 1 bx qx)) (A (e 0)) 0 ((Fin.cons 0 fun i => e i.succ : Event) 0) • ln ex bx qx), dir bx⟫ • dir bx) := k
      rw [g1 _ (contDiff_const.mul (tone_cd _ _ _))] at k1
      simp only [LCC9.cw, Fin.cons_zero, t0, ph] at k1
      show grad (sw qx 0 gg) e = _
      rw [g1 _ cg]; exact k1 }
  have F : Fits LL univ G := by
    refine ⟨glue_cw qx_whole, fun _ _ => rfl, fun e i => ?_, fun e i => ?_, glue_sw qx_whole, fun e i => ?_, fun t _ => mean_cw qx_whole qx_ne cA t⟩
    · show (2 * cw qx 0 _ (e + LL • Pi.single i.succ 1)) • _ = (2 * cw qx 0 _ e) • _
      rw [glue_cw qx_whole e i]
    · show sw qx 0 _ (e + LL • Pi.single i.succ 1) • qx = sw qx 0 _ e • qx
      rw [glue_sw qx_whole e i]
    · show Real.cos (phase qx (e + LL • Pi.single i.succ 1) + 0) • hh ((e + LL • Pi.single i.succ 1 : Event) 0) = Real.cos (phase qx e + 0) • hh (e 0)
      rw [show Real.cos (phase qx (e + LL • Pi.single i.succ 1) + 0) = _ from gw_glue qx_whole.fit e i]; simp [(Fin.succ_ne_zero i).symm]
  have k := h ex LL bx G ex_D0 LL_pos bx0 S F O 0
  have : G.a 0 = 1 := by show cw qx 0 A 0 = 1; simp [LCC9.cw, A, LCC9.tone, LCC9.phase]
  rw [this] at k; exact one_ne_zero k

/-- the pace at which the slices are numbered is free -/
theorem f3 : ¬ F3 := fun h => by
  let G : Rip 0 := ⟨fun _ => 1, fun _ => 0, fun _ => 0, fun _ => 0, fun _ => 0, fun _ => 0, fun _ _ => 0⟩
  have z : ∀ (c : Fin 4) (a : ℝ), D c (fun _ : Event => a) = fun _ => 0 := fun c a => funext fun e => (HasD.const a).v
  have r0 : ∀ e i j, rate G e i j = 0 := fun e i j => by
    show (D 0 (fun _ => (0 : ℝ)) e - D i.succ (fun _ => (0 : ℝ)) e - D j.succ (fun _ => (0 : ℝ)) e) / 2 = 0; simp only [z]; norm_num
  have l0 : ∀ e, spread G.l e = 0 := fun e => Finset.sum_eq_zero fun i _ => congrFun (z _ 0) e
  have t0 : ∀ e i j, tied 0 0 G e i j = 0 := fun e i j => by simp only [tied, r0, l0, one]; simp
  have f0 : ∀ e i j, firm 0 0 G e i j = 0 := fun e i j => by simp only [firm, t0, one]; simp
  have dd : ∀ i j a l : Fin 4, ∀ (F : Event → ℝ) (c : ℝ), F = (fun _ => c) → D a (D l F) = fun _ => 0 := fun i j a l F c hF => by rw [hF, z, z]
  have sd : ∀ (i j : Fin 3) (a l : Fin 4) e, D a (D l fun z => G.s z i j) e = 0 := fun i j a l e => congrFun (dd 0 0 a l _ 0 rfl) e
  have b0 : ∀ e, bent G e = 0 := fun e => by unfold bent; simp only [sd]; simp
  have c0 : ∀ e i j, ricci G e i j = 0 := fun e i j => by unfold ricci; simp only [sd]; simp
  have a0 : ∀ (i j : Fin 4) e, D i (D j G.a) e = 0 := fun i j e => congrFun (dd 0 0 i j _ 1 rfl) e
  have O : Obeys ex 1 0 bx 0 (fun _ : Fin 0 => (0 : ℝ)) (fun _ => 0) univ G := {
    even := fun e _ i => by simp only [t0, Finset.sum_const_zero, z]
    clock := fun e _ => by rw [b0, zero_mul]
    drift := fun e _ j => by simp only [f0, z]; simp
    shape := fun e _ i j => by
      have l : lap G.a e = 0 := Finset.sum_eq_zero fun i _ => a0 _ _ e
      simp only [f0, z, a0, l, c0, b0, one]; simp
    charge := fun e _ => Finset.sum_eq_zero fun i _ => congrFun (z _ 0) e
    push := fun e _ => by
      have : grad G.u e = 0 := by ext i; exact congrFun (z _ 0) e
      rw [this]; simp [G]
    matter := fun e _ j => j.elim0 }
  have S : Smooth univ G := ⟨fun _ _ => contDiffAt_const, fun _ _ => contDiffAt_const, fun _ _ => contDiffAt_const, fun _ _ => contDiffAt_const, fun _ _ => contDiffAt_const, fun _ _ => contDiffAt_const, fun _ _ _ => contDiffAt_const, fun _ _ _ => rfl, fun j => j.elim0⟩
  exact one_ne_zero (h ex bx G ex_D0 S (fun _ _ => rfl) O 0)

/-! ### one gravity wave -/
noncomputable def q1 : Space := WithLp.toLp 2 ![1, 0, 0]
noncomputable def A1 : Shape := fun i j => if i = 1 ∧ j = 1 then 1 else if i = 2 ∧ j = 2 then -1 else 0
lemma q1_whole : Whole q1 := ⟨![1, 0, 0], fun i => by fin_cases i <;> simp [q1]⟩
lemma q1_sq : ‖q1‖ ^ 2 = 1 := by rw [← sumsq, Fin.sum_univ_three]; simp [q1]
lemma q1_ne : q1 ≠ 0 := fun h => by have := q1_sq; rw [h] at this; simp at this
lemma A1_mem : A1 ∈ shapes q1 := mem_shapes.2 ⟨fun i j => by fin_cases i <;> fin_cases j <;> simp [A1], by simp [A1, Fin.sum_univ_three], fun j => by fin_cases j <;> simp [A1, q1, Fin.sum_univ_three]⟩
noncomputable def G1 : Rip 0 := gw 0 q1 0 (hts 1 A1 0)
lemma G1_smooth : Smooth univ G1 := gw_smooth (hts_cd 1 A1 0) (hts_mem A1_mem (Submodule.zero_mem _))
lemma G1_obeys (c : Par) (b : Space) (m : Fin 0 → ℝ) (v : Fin 0 → Space) : Obeys c 1 0 b 0 m v univ G1 := gw_obeys (hts_cd 1 A1 0) (hts_mem A1_mem (Submodule.zero_mem _)) fun t i j => by
  have : ((1 : ℝ) * ‖q1‖) ^ 2 = 1 ^ 2 := by rw [one_mul, q1_sq]; norm_num
  rw [this]; exact tone_dd one_ne_zero _ _ _
lemma G1_fits : Fits LL univ G1 := by
  refine ⟨fun _ _ => rfl, fun _ _ => rfl, fun e i => ?_, fun _ _ => rfl, fun _ _ => rfl, fun _ _ => rfl, fun t _ => by show ∫ x in cube LL, (0 : ℝ) = 0; simp⟩
  show (2 * Real.cos (phase q1 (e + LL • Pi.single i.succ 1) + 0)) • hts 1 A1 0 ((e + LL • Pi.single i.succ 1 : Event) 0) = (2 * Real.cos (phase q1 e + 0)) • hts 1 A1 0 (e 0)
  rw [show Real.cos (phase q1 (e + LL • Pi.single i.succ 1) + 0) = _ from gw_glue q1_whole.fit e i]; simp [(Fin.succ_ne_zero i).symm]
lemma G1_rate (i j : Fin 3) : (fun z => rate G1 z i j) = cw q1 0 (tone 1 (A1 i j) 0) := funext fun z => by
  have d : deriv (fun t => hts 1 A1 0 t i j) = tone 1 (A1 i j) 0 := by
    show deriv (tone 1 (-((0 : Shape) i j / 1 ^ 2)) (A1 i j)) = _; rw [tone_d one_ne_zero]; simp
  exact (gw_rate (hts_cd 1 A1 0) z i j).trans (by rw [d])
lemma G1_at : rate G1 0 1 1 = 1 := by rw [congrFun (G1_rate 1 1) 0]; simp [LCC9.cw, LCC9.tone, LCC9.phase, A1]

/-- not at twice light's pace -/
theorem f4 : ¬ F4 := fun h => by
  have k := h ex LL bx G1 ex_D0 LL_pos G1_smooth G1_fits (G1_obeys _ _ _ _) 0 1 1
  have s := (s5 0 ex 1 0 LL bx 0 (fun _ => 0) (fun _ => 0) univ G1 ex_D0 zero_le_one le_rfl (by norm_num) LL_pos (fun j => j.elim0) isOpen_univ ordConnected_univ G1_smooth G1_fits (G1_obeys _ _ _ _)).1 0 trivial 1 1
  have l : lap (fun z => rate G1 z 1 1) 0 = -(‖q1‖ ^ 2) * cw q1 0 (tone 1 (A1 1 1) 0) 0 := by
    rw [G1_rate]; exact cw_lap3 isOpen_univ (φ := tone 1 (A1 1 1) 0) (fun t _ => (tone_cd _ _ _).differentiable (by simp) t) (fun _ _ => rfl) 0 trivial
  have a := G1_at; rw [congrFun (G1_rate 1 1) 0] at a
  rw [a, q1_sq] at l; rw [s, l] at k; norm_num at k

/-- there is a gravity wave -/
theorem f5 : ¬ F5 := fun h => by
  have k := h ex LL bx G1 ex_D0 LL_pos G1_smooth G1_fits (G1_obeys _ _ _ _) (fun t i j => by
    simp only [fun z => congrFun (G1_rate i j) z]; exact mean_cw q1_whole q1_ne (tone_cd _ _ _) t) 0 1 1
  rw [G1_at] at k; exact one_ne_zero k
end LCC11
