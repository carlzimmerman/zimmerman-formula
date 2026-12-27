import LCC17_Size
/-! Functions of the distance squared that stay bounded near the middle, their slopes times u too; places in powers of the distance; and the two together, as a field in space and time. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC17
open LCC1 LCC2 LCC3 LCC16
open LCC14 hiding sl rate
open LCC4 (HasD D_near)
open LCC10 (hmul)
/-! ### bounded near the middle -/
section
variable {E : Type} [NormedAddCommGroup E] [NormedSpace ℝ E]
def Bn (f : ℝ → E) : Prop := ∀ R : ℝ, ∃ C, 0 ≤ C ∧ ∀ u, 0 < u → u ≤ R → ‖f u‖ ≤ C
variable {f g : ℝ → E} {a : ℝ → ℝ}
lemma Bn.of (C : ℝ) (h : ∀ u, 0 < u → ‖f u‖ ≤ C) : Bn f := fun _ => ⟨max C 0, le_max_right _ _, fun u h0 _ => (h u h0).trans (le_max_left _ _)⟩
lemma Bn.add (h : Bn f) (h' : Bn g) : Bn fun u => f u + g u := fun R => by
  obtain ⟨C, c, k⟩ := h R; obtain ⟨C', c', k'⟩ := h' R
  exact ⟨C + C', by positivity, fun u h0 hR => (norm_add_le _ _).trans (add_le_add (k u h0 hR) (k' u h0 hR))⟩
lemma Bn.neg (h : Bn f) : Bn fun u => -f u := fun R => by
  obtain ⟨C, c, k⟩ := h R; exact ⟨C, c, fun u h0 hR => by rw [norm_neg]; exact k u h0 hR⟩
lemma Bn.sub (h : Bn f) (h' : Bn g) : Bn fun u => f u - g u := by simpa only [sub_eq_add_neg] using h.add h'.neg
lemma Bn.smul (h : Bn a) (h' : Bn f) : Bn fun u => a u • f u := fun R => by
  obtain ⟨C, c, k⟩ := h R; obtain ⟨C', c', k'⟩ := h' R
  exact ⟨C * C', by positivity, fun u h0 hR => by rw [norm_smul]; exact mul_le_mul (k u h0 hR) (k' u h0 hR) (norm_nonneg _) c⟩
lemma Bn.const (c : E) : Bn fun _ : ℝ => c := .of ‖c‖ fun _ _ => le_rfl
lemma Bn.mul {f g : ℝ → Al} (h : Bn f) (h' : Bn g) : Bn fun u => f u * g u := fun R => by
  obtain ⟨C, c, k⟩ := h R; obtain ⟨C', c', k'⟩ := h' R
  exact ⟨C * C', by positivity, fun u h0 hR => (norm_mul_le _ _).trans (mul_le_mul (k u h0 hR) (k' u h0 hR) (norm_nonneg _) c)⟩
lemma Bn.congr (h : Bn f) (e : ∀ u, 0 < u → g u = f u) : Bn g := fun R => by
  obtain ⟨C, c, k⟩ := h R; exact ⟨C, c, fun u h0 hR => by rw [e u h0]; exact k u h0 hR⟩
end
/-- a number that changes evenly from the middle on -/
structure Mild (a : ℝ → ℝ) : Prop where
  lat : ∀ u, 0 ≤ u → Lat a u
  cd : ∀ u ∈ Uo, ContDiffAt ℝ ∞ a u
namespace Mild
variable {a b : ℝ → ℝ}
lemma bn (h : Mild a) : Bn a ∧ Bn (deriv a) := by
  have k := fun R : ℝ => Lat.bd (isCompact_Icc (a := (0 : ℝ)) (b := R)) fun x hx => h.lat x hx.1
  refine ⟨fun R => ?_, fun R => ?_⟩
  · obtain ⟨B, B0, hB⟩ := k R; exact ⟨B, B0, fun u h0 hR => (hB u ⟨h0.le, hR⟩).1⟩
  · obtain ⟨B, B0, hB⟩ := k R; exact ⟨B, B0, fun u h0 hR => by rw [norm_deriv_eq_norm_fderiv]; exact (hB u ⟨h0.le, hR⟩).2⟩
lemma const (c : ℝ) : Mild fun _ => c := ⟨fun _ _ => .const c, fun _ _ => contDiffAt_const⟩
lemma id : Mild fun u => u := ⟨fun _ _ => .of contDiffAt_id, fun _ _ => contDiffAt_id⟩
lemma mul (h : Mild a) (h' : Mild b) : Mild fun u => a u * b u := ⟨fun u q => (h.lat u q).mul (h'.lat u q), fun u q => (h.cd u q).mul (h'.cd u q)⟩
lemma add (h : Mild a) (h' : Mild b) : Mild fun u => a u + b u := ⟨fun u q => (h.lat u q).add (h'.lat u q), fun u q => (h.cd u q).add (h'.cd u q)⟩
lemma pow (h : Mild a) (n : ℕ) : Mild fun u => a u ^ n := ⟨fun u q => (h.lat u q).pow n, fun u q => (h.cd u q).pow n⟩
lemma inv (h : Mild a) (z : ∀ u, 0 ≤ u → a u ≠ 0) : Mild fun u => (a u)⁻¹ := ⟨fun u q => (h.lat u q).inv (z u q), fun u q => (h.cd u q).inv (z u (le_of_lt q.1))⟩
end Mild
lemma mild_n : Mild nn := ⟨fun u _ => nn_lat u, fun _ q => c_n q.2 q.1⟩
lemma mild_f : Mild ff := ⟨fun u _ => ff_lat u, fun _ q => c_f q.2 q.1⟩
lemma mild_ps : Mild psi := ⟨fun u _ => psi_lat u, fun _ q => c_ps q.2 q.1⟩
lemma mild_ph : Mild phi := ⟨fun u _ => phi_lat u, fun _ q => c_ph q.2 q.1⟩
lemma mild_ni : Mild fun u => (nn u)⁻¹ := mild_n.inv fun _ h => (nn_pos h).ne'
lemma mild_fi : Mild fun u => (ff u)⁻¹ := mild_f.inv fun _ _ => (ff_pos _).ne'
lemma mild_q : Mild qu := (mild_f.pow 7).mul mild_ni
lemma mild_qi : Mild fun u => (qu u)⁻¹ := mild_q.inv fun _ h => (qu_p h).ne'
lemma mild_ei : Mild fun u => (2 * eu u)⁻¹ := ((Mild.const 2).mul (mild_n.mul mild_f)).inv fun _ h => (mul_pos two_pos (eu_p h)).ne'
lemma mild_m0 : Mild m0 := (mild_ph.mul mild_ps).add (((Mild.const 2).mul Mild.id).mul (mild_ps.pow 2))
/-- the state's kind of function -/
structure Tame (V : ℝ → Al) : Prop where
  ct : ContinuousOn V (Ioi 0)
  cd : ∀ u ∈ Uo, ContDiffAt ℝ ∞ V u
  b0 : Bn V
  b1 : ∃ D : ℝ → Al, Bn D ∧ ∀ u ∈ Uo, HasDerivAt V (u⁻¹ • D u) u
namespace Tame
variable {V V' : ℝ → Al} {a : ℝ → ℝ}
lemma add (h : Tame V) (h' : Tame V') : Tame fun u => V u + V' u := by
  obtain ⟨D, b, d⟩ := h.b1; obtain ⟨D', b', d'⟩ := h'.b1
  exact ⟨h.ct.add h'.ct, fun u q => (h.cd u q).add (h'.cd u q), h.b0.add h'.b0, _, b.add b', fun u q => ((d u q).fun_add (d' u q)).congr_deriv (by rw [smul_add])⟩
lemma smul (h : Mild a) (h' : Tame V) : Tame fun u => a u • V u := by
  obtain ⟨D, b, d⟩ := h'.b1
  refine ⟨fun u q => ((h.lat u (le_of_lt q)).cont.continuousWithinAt).smul (h'.ct u q), fun u q => (h.cd u q).smul (h'.cd u q), h.bn.1.smul h'.b0, _, (h.bn.1.smul b).add ((Mild.id.bn.1.smul (h.bn.2.smul h'.b0))), fun u q => ?_⟩
  have e : HasDerivAt a (deriv a u) u := ((h.cd u q).differentiableAt (by simp)).hasDerivAt
  refine (e.fun_smul (d u q)).congr_deriv ?_
  rw [smul_add, smul_smul u⁻¹ u, inv_mul_cancel₀ (ne_of_gt q.1), one_smul, smul_comm]
lemma csmul (c : ℝ) (h : Tame V) : Tame fun u => c • V u := smul (.const c) h
lemma neg (h : Tame V) : Tame fun u => -V u := by simpa using h.csmul (-1)
lemma sub (h : Tame V) (h' : Tame V') : Tame fun u => V u - V' u := by simpa only [sub_eq_add_neg] using h.add h'.neg
lemma cmul (c : Al) (h : Tame V) : Tame fun u => c * V u := by
  obtain ⟨D, b, d⟩ := h.b1
  exact ⟨continuousOn_const.mul h.ct, fun u q => contDiffAt_const.mul (h.cd u q), (Bn.const c).mul h.b0, _, (Bn.const c).mul b, fun u q => ((d u q).const_mul c).congr_deriv (by rw [mul_smul_comm])⟩
lemma const (c : Al) : Tame fun _ => c := ⟨continuousOn_const, fun _ _ => contDiffAt_const, .const c, _, .const 0, fun u _ => by simpa using hasDerivAt_const u c⟩
end Tame
/-! ### the six are of this kind -/
lemma bn_E {f : ℝ → ℝ} (h : ∀ {r : ℝ}, 0 < r → |f (r ^ 2)| ≤ 3 / 100000000 * Er r ^ 8) : Bn f := .of 1 fun u hu => by
  have s := Real.sqrt_pos.2 hu; have := h s; rw [Real.sq_sqrt hu.le] at this
  rw [Real.norm_eq_abs]; have := E1p s 8; linarith
lemma bn_Th : Bn Th := .of 1 fun u hu => (ContinuousMap.norm_le _ zero_le_one).2 fun w => by
  have s := Real.sqrt_pos.2 hu; have := th_E s w.2; rw [Real.sq_sqrt hu.le] at this
  rw [Th_e hu, Real.norm_eq_abs]; have := E1p s 8; linarith
lemma bn_V (i : Fin 6) : Bn fun u => Vv u i := .of 3000 fun u hu => (Vv_b hu i).trans (by have := E1p (Real.sqrt_pos.2 hu) (pw i); linarith)
lemma bn_G : Bn fun u => Gv u (Vv u) := .of 140 fun u hu => (Gv_b hu).trans (by have := E1p (Real.sqrt_pos.2 hu) 3; linarith)
lemma bn_T : Bn fun u => Vv u 0 + u • Vv u 1 := (bn_V 0).add (Mild.id.bn.1.smul (bn_V 1))
lemma bn_Y : Bn fun u => Yv u (Vv u) := (bn_T.sub (bn_V 2)).sub (((Mild.const 2).mul .id).bn.1.smul (bn_V 3))
lemma mild_k : Mild fun u => ku u / 4 := by
  have : (fun u => ku u / 4) = fun u => -(1 / 4) * (psi u * (7 * (ff u)⁻¹ + (nn u)⁻¹)) := funext fun u => by unfold ku; ring
  rw [this]; exact (Mild.const _).mul (mild_ps.mul (((Mild.const 7).mul mild_fi).add mild_ni))
lemma Vv_di {u : ℝ} (q : u ∈ Uo) (i : Fin 6) : HasDerivAt (fun u => Vv u i) (Ph (u, Vv u) i) u := hasDerivAt_pi.1 (Vv_d q) i
lemma tm_of (i : Fin 6) (D : ℝ → Al) (b : Bn D) (e : ∀ u, 0 < u → Ph (u, Vv u) i = u⁻¹ • D u) : Tame fun u => Vv u i :=
  ⟨Vv_ct i, fun u q => contDiffAt_pi.1 (Vv_cd q) i, bn_V i, D, b, fun u q => (Vv_di q i).congr_deriv (e u q.1)⟩
/-- how fast v 0 changes -/
noncomputable def At (u : ℝ) : Al := (1 / 2 : ℝ) • (Vv u 1 + Gv u (Vv u))
/-- u times how fast v 1 changes -/
noncomputable def Kh (u : ℝ) : Al := (-(1 / 2) : ℝ) • ((7 : ℝ) • Vv u 1 + Gv u (Vv u))
lemma uu {u : ℝ} (h : 0 < u) (g : Al) : g = u⁻¹ • u • g := by rw [smul_smul, inv_mul_cancel₀ h.ne', one_smul]
lemma bn_At : Bn At := (Bn.const _).smul ((bn_V 1).add bn_G)
theorem tame_v (i : Fin 6) : Tame fun u => Vv u i := by
  fin_cases i
  · exact tm_of 0 _ (Mild.id.bn.1.smul bn_At) fun u h => uu h _
  · refine tm_of 1 Kh ((Bn.const _).smul (((Bn.const _).smul (bn_V 1)).add bn_G)) fun u h => ?_
    change (-(2 * u)⁻¹) • _ = u⁻¹ • ((-(1 / 2) : ℝ) • _); rw [smul_smul]; congr 1; field_simp
  · exact tm_of 2 _ (Mild.id.bn.1.smul (bn_V 3)) fun u h => uu h _
  · exact tm_of 3 _ (((mild_k.bn.1.smul bn_Y).add (mild_qi.bn.1.smul (bn_Th.mul (bn_V 2)))).sub ((Bn.const _).smul (bn_V 3))) fun u h => rfl
  · exact tm_of 4 _ ((((Bn.const _).smul (bn_V 5)).sub (((Bn.const (4 : ℝ)).smul (bn_E m1_E)).smul bn_T)).sub ((Bn.const _).smul (bn_V 4))) fun u h => rfl
  · exact tm_of 5 _ (Mild.id.bn.1.smul ((((((Bn.const (-4 : ℝ)).smul (bn_E de_E)).smul (bn_V 0)).add (((Bn.const (8 : ℝ)).smul (bn_E m0d_E)).smul bn_T)).sub (((Bn.const (16 : ℝ)).smul (bn_E m1_E)).smul (bn_V 1))).add ((Bn.const _).smul ((Bn.const _).mul (bn_Th.mul (bn_V 2)))))) fun u h => uu h _
lemma tame_T : Tame fun u => Vv u 0 + u • Vv u 1 := (tame_v 0).add (.smul .id (tame_v 1))
lemma tame_Y : Tame fun u => Yv u (Vv u) := (tame_T.sub (tame_v 2)).sub (.smul ((Mild.const 2).mul .id) (tame_v 3))
lemma tame_G : Tame fun u => Gv u (Vv u) := by
  have hq : Mild fun u => qu u / 2 := by simpa only [div_eq_mul_inv] using mild_q.mul (.const 2⁻¹)
  exact .smul mild_ei ((((Tame.smul hq (tame_Y.cmul _)).neg.add (.smul ((Mild.const 2).mul mild_m0) tame_T)).sub ((tame_v 5).csmul _)).add (tame_v 4))
lemma tame_At : Tame At := ((tame_v 1).add tame_G).csmul _
lemma tame_Kh : Tame Kh := (((tame_v 1).csmul 7).add tame_G).csmul _
/-! ### the middle itself -/
lemma v0_lip : ∃ C, 0 ≤ C ∧ ∀ a b : ℝ, 0 < a → a ≤ b → b ≤ 1 → ‖Vv b 0 - Vv a 0‖ ≤ C * (b - a) := by
  obtain ⟨C, C0, hC⟩ := bn_At 1
  refine ⟨C, C0, fun a b a0 ab b1 => (ContinuousMap.norm_le _ (mul_nonneg C0 (by linarith))).2 fun w => ?_⟩
  refine bd_off (f := fun u => Vv u 0 w) (f' := fun u => Ph (u, Vv u) 0 w) Zs_co ab ?_ fun u hu n => ?_
  · exact ((continuous_eval_const w).comp_continuousOn (Vv_ct 0)).mono fun x hx => a0.trans_le hx.1
  · exact ⟨Vv_dw (a0.trans hu.1) w n 0, (ContinuousMap.norm_coe_le_norm (At u) w).trans (hC u (a0.trans hu.1) (hu.2.le.trans b1))⟩
lemma v0_mid : ∃ L : Al, ∃ C, ∀ u, 0 < u → ‖Vv u 0 - L‖ ≤ C * u := by
  obtain ⟨C, C0, hC⟩ := v0_lip
  have two : ∀ a b : ℝ, 0 < a → 0 < b → a ≤ 1 → b ≤ 1 → ‖Vv b 0 - Vv a 0‖ ≤ C * max a b := fun a b a0 b0 a1 b1 => by
    rcases le_total a b with q | q
    · exact (hC a b a0 q b1).trans (mul_le_mul_of_nonneg_left (by rw [max_eq_right q]; linarith) C0)
    · rw [norm_sub_rev]; exact (hC b a b0 q a1).trans (mul_le_mul_of_nonneg_left (by rw [max_eq_left q]; linarith) C0)
  let s : ℕ → ℝ := fun n => 1 / ((n : ℝ) + 1)
  have s0 : ∀ n, 0 < s n := fun n => Nat.one_div_pos_of_nat
  have s1 : ∀ n, s n ≤ 1 := fun n => by change 1 / ((n : ℝ) + 1) ≤ 1; rw [div_le_one (by positivity)]; have : (0 : ℝ) ≤ n := n.cast_nonneg; linarith
  have sm : ∀ {n m : ℕ}, n ≤ m → s m ≤ s n := fun h => Nat.one_div_le_one_div h
  have st : Tendsto s atTop (𝓝 0) := tendsto_one_div_add_atTop_nhds_zero_nat
  have cs : CauchySeq fun n => Vv (s n) 0 := cauchySeq_of_le_tendsto_0 (fun n => C * s n) (fun n m N hn hm => by
    rw [dist_eq_norm]; exact (two _ _ (s0 m) (s0 n) (s1 m) (s1 n)).trans (mul_le_mul_of_nonneg_left (max_le (sm hm) (sm hn)) C0)) (by simpa using st.const_mul C)
  obtain ⟨L, hL⟩ := cauchySeq_tendsto_of_complete cs
  have near : ∀ u, 0 < u → u ≤ 1 → ‖Vv u 0 - L‖ ≤ C * u := fun u u0 u1 => by
    refine le_of_tendsto (tendsto_const_nhds.sub hL).norm ?_
    filter_upwards [st.eventually (gt_mem_nhds u0)] with n hn
    exact (two _ _ (s0 n) u0 (s1 n) u1).trans (by rw [max_eq_right hn.le])
  refine ⟨L, C + (3000 + ‖L‖), fun u u0 => ?_⟩
  rcases le_total u 1 with q | q
  · exact (near u u0 q).trans (mul_le_mul_of_nonneg_right (by linarith [norm_nonneg L]) u0.le)
  · have a := (Vv_b u0 0).trans (b := _) (c := 3000) (by have := E1p (Real.sqrt_pos.2 u0) (pw 0); linarith)
    have b := (norm_sub_le (Vv u 0) L); have := norm_nonneg L
    nlinarith
/-- v 0 at the middle, and v 0 less that, over u -/
noncomputable def A0 : Al := v0_mid.choose
noncomputable def Ah (u : ℝ) : Al := u⁻¹ • (Vv u 0 - A0)
lemma Ah_e {u : ℝ} (h : 0 < u) : Vv u 0 = A0 + u • Ah u := by unfold Ah; rw [smul_smul, mul_inv_cancel₀ h.ne', one_smul]; abel
lemma bn_Ah : Bn Ah := by
  obtain ⟨C, hC⟩ := v0_mid.choose_spec
  refine .of C fun u h => ?_
  unfold Ah; rw [norm_smul, norm_inv, Real.norm_eq_abs, abs_of_pos h, inv_mul_le_iff₀ h, mul_comm]; exact hC u h
lemma Ah_d {u : ℝ} (q : u ∈ Uo) : HasDerivAt Ah (u⁻¹ • (At u - Ah u)) u := by
  have h : u ≠ 0 := ne_of_gt q.1
  refine ((hasDerivAt_inv h).fun_smul ((Vv_di q 0).sub_const A0)).congr_deriv ?_
  change u⁻¹ • At u + -(u ^ 2)⁻¹ • (Vv u 0 - A0) = _
  unfold Ah; rw [show (u ^ 2)⁻¹ = u⁻¹ * u⁻¹ by rw [sq, mul_inv]]; module
lemma tame_Ah : Tame Ah := by
  refine ⟨fun u h => ((continuousAt_inv₀ (ne_of_gt h)).continuousWithinAt).smul ((Vv_ct 0 u h).sub continuousWithinAt_const), fun u q => ?_, bn_Ah, _, bn_At.sub bn_Ah, fun u q => Ah_d q⟩
  exact (contDiffAt_inv ℝ (ne_of_gt q.1)).smul ((contDiffAt_pi.1 (Vv_cd q) 0).sub contDiffAt_const)
end LCC17
