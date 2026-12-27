import LCC17_Wave
/-! The swings run apart: far from the middle their sum falls one power faster than each of them, and everywhere it dies away in time. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC17
open LCC1 LCC2 LCC3 LCC16
open LCC14 hiding sl rate
namespace Ev
variable {M M' k a : ℝ} {g g' : Al}
lemma nn (h : Ev M g) : 0 ≤ M := (abs_nonneg _).trans (h.1 (Classical.arbitrary _))
lemma mono (h : Ev M g) (l : M ≤ M') : Ev M' g := ⟨fun w => (h.1 w).trans l, fun w w' => (h.2 w w').trans (mul_le_mul_of_nonneg_right l (abs_nonneg _))⟩
lemma add (h : Ev M g) (h' : Ev M' g') : Ev (M + M') (g + g') := ⟨fun w => (abs_add_le _ _).trans (add_le_add (h.1 w) (h'.1 w)), fun w w' => by
  rw [ContinuousMap.add_apply, ContinuousMap.add_apply, add_sub_add_comm, add_mul]; exact (abs_add_le _ _).trans (add_le_add (h.2 w w') (h'.2 w w'))⟩
lemma smul (h : Ev M g) (l : |a| ≤ k) : Ev (k * M) (a • g) := ⟨fun w => by
    rw [ContinuousMap.smul_apply, smul_eq_mul, abs_mul]; exact mul_le_mul l (h.1 w) (abs_nonneg _) ((abs_nonneg _).trans l), fun w w' => by
    rw [ContinuousMap.smul_apply, ContinuousMap.smul_apply, smul_eq_mul, smul_eq_mul, ← mul_sub, abs_mul, mul_assoc]; exact mul_le_mul l (h.2 w w') (abs_nonneg _) ((abs_nonneg _).trans l)⟩
lemma neg (h : Ev M g) : Ev M (-g) := ((h.smul (a := -1) (k := 1) (by simp)).mono (one_mul M).le) |> fun k => by rwa [neg_one_smul] at k
lemma sub (h : Ev M g) (h' : Ev M' g') : Ev (M + M') (g - g') := by rw [sub_eq_add_neg]; exact h.add h'.neg
lemma mul (h : Ev M g) (h' : Ev M' g') : Ev (2 * (M * M')) (g * g') := by
  have p := h.nn; have p' := h'.nn
  refine ⟨fun w => ?_, fun w w' => ?_⟩
  · rw [ContinuousMap.mul_apply, abs_mul]; have := mul_le_mul (h.1 w) (h'.1 w) (abs_nonneg _) p; linarith [mul_nonneg p p']
  · rw [ContinuousMap.mul_apply, ContinuousMap.mul_apply, show g w * g' w - g w' * g' w' = g w * (g' w - g' w') + (g w - g w') * g' w' by ring]
    refine (abs_add_le _ _).trans ?_
    have a1 : |g w * (g' w - g' w')| ≤ M * (M' * |(w : ℝ) - w'|) := by rw [abs_mul]; exact mul_le_mul (h.1 w) (h'.2 w w') (abs_nonneg _) p
    have a2 : |(g w - g w') * g' w'| ≤ (M * |(w : ℝ) - w'|) * M' := by rw [abs_mul]; exact mul_le_mul (h.2 w w') (h'.1 w') (abs_nonneg _) (by positivity)
    linarith
lemma one : Ev 1 (1 : Al) := ⟨fun w => by simp, fun w w' => by simp⟩
lemma wa : Ev 2 Wa := ⟨fun w => by change |(w : ℝ)| ≤ 2; rw [abs_of_nonneg (by linarith [w.2.1])]; exact w.2.2, fun w w' => by change |(w : ℝ) - w'| ≤ _; linarith [abs_nonneg ((w : ℝ) - w')]⟩
lemma sw (h : Ev M g) : |LCC17.sw g| ≤ M := (sw_le g).trans ((ContinuousMap.norm_le _ h.nn).2 h.1)
end Ev
/-- one over w -/
noncomputable def Wi : Al := ⟨fun w => (w : ℝ)⁻¹, continuous_subtype_val.inv₀ fun w => by have := w.2.1; exact (by linarith : (0 : ℝ) < w).ne'⟩
lemma ev_i : Ev 1 Wi := by
  have p : ∀ w : Iw, (0 : ℝ) < w := fun w => by linarith [w.2.1]
  refine ⟨fun w => ?_, fun w w' => ?_⟩
  · change |(w : ℝ)⁻¹| ≤ 1; rw [abs_of_pos (inv_pos.2 (p w))]; exact inv_le_one_of_one_le₀ w.2.1
  · change |(w : ℝ)⁻¹ - (w' : ℝ)⁻¹| ≤ _
    rw [inv_sub_inv (p w).ne' (p w').ne', abs_div, abs_of_pos (mul_pos (p w) (p w')), abs_sub_comm, div_le_iff₀ (mul_pos (p w) (p w')), one_mul]
    have : 1 ≤ (w : ℝ) * w' := by nlinarith [w.2.1, w'.2.1]
    nlinarith [abs_nonneg ((w : ℝ) - w')]
/-! ### in time -/
/-- the power of w -/
lemma ev_pow (n : ℕ) : ∃ M, 0 ≤ M ∧ Ev M (Wa ^ n) := by
  induction n with
  | zero => exact ⟨1, zero_le_one, by rw [pow_zero]; exact .one⟩
  | succ n ih => obtain ⟨M, M0, h⟩ := ih; exact ⟨2 * (M * 2), by positivity, by rw [pow_succ]; exact h.mul .wa⟩
lemma pr_w (q : ℝ) (h : q ∈ Icc (1 : ℝ) 2) : ((projIcc 1 2 l12 q : Iw) : ℝ) = q := by rw [projIcc_of_mem l12 h]
/-- IT DIES AWAY IN TIME, one over the time -/
theorem fade (n : ℕ) : ∃ C, 0 ≤ C ∧ ∀ (M : ℝ) (g : Al), Ev M g → ∀ t : ℝ, |sw (Tn n t * g)| * |t| ≤ C * M := by
  obtain ⟨K, K0, hK⟩ := ev_pow n
  refine ⟨5 * (2 * K), by positivity, fun M g h t => ?_⟩
  rcases eq_or_ne t 0 with t0 | t0
  · rw [t0, abs_zero, mul_zero]; have := h.nn; positivity
  have a := apart (hK.mul h) (abs_pos.2 t0) (if 0 < t then n * (Real.pi / 2) else -(n * (Real.pi / 2)))
  have e : sw (Tn n t * g) = ∫ q in (1 : ℝ)..2, (Wa ^ n * g) (projIcc 1 2 l12 q) * Real.cos (|t| * q + if 0 < t then n * (Real.pi / 2) else -(n * (Real.pi / 2))) := by
    rw [sw_e]; refine intervalIntegral.integral_congr fun q hq => ?_
    rw [uIcc_of_le l12] at hq
    change (projIcc 1 2 l12 q : ℝ) ^ n * Real.cos ((projIcc 1 2 l12 q : ℝ) * t + n * (Real.pi / 2)) * g _ = (projIcc 1 2 l12 q : ℝ) ^ n * g _ * _
    rw [pr_w q hq]
    have : Real.cos (q * t + n * (Real.pi / 2)) = Real.cos (|t| * q + if 0 < t then n * (Real.pi / 2) else -(n * (Real.pi / 2))) := by
      split_ifs with s
      · rw [abs_of_pos s, mul_comm]
      · rw [abs_of_nonpos (not_lt.1 s), ← Real.cos_neg]; congr 1; ring
    rw [this]; ring
  rw [← e, le_div_iff₀ (abs_pos.2 t0)] at a; linarith
/-- in w the swings change no faster than a number, on every stretch of time -/
lemma ev_T (n : ℕ) (T : ℝ) : ∃ M, 0 ≤ M ∧ ∀ t : ℝ, |t| ≤ T → Ev M (Tn n t) := by
  obtain ⟨K, K0, hK⟩ := ev_pow n
  have cs : ∀ t : ℝ, |t| ≤ T → Ev (1 + |T|) (⟨fun w : Iw => Real.cos (w * t + n * (Real.pi / 2)), by fun_prop⟩ : Al) := fun t ht => by
    refine ⟨fun w => (Real.abs_cos_le_one _).trans (by linarith [abs_nonneg T]), fun w w' => ?_⟩
    change |Real.cos _ - Real.cos _| ≤ _
    have l : LipschitzWith 1 Real.cos := Real.lipschitzWith_cos
    have := l.dist_le_mul (w * t + n * (Real.pi / 2)) (w' * t + n * (Real.pi / 2))
    rw [NNReal.coe_one, one_mul, Real.dist_eq, Real.dist_eq, add_sub_add_right_eq_sub, ← sub_mul, abs_mul] at this
    refine this.trans ?_; rw [mul_comm]; exact mul_le_mul_of_nonneg_right (by linarith [ht.trans (le_abs_self T)]) (abs_nonneg _)
  refine ⟨2 * (K * (1 + |T|)), by positivity, fun t ht => ?_⟩
  exact hK.mul (cs t ht)
/-! ### the six, evenly in w -/
/-- one of the six at r, for all w -/
noncomputable def Fw (i : Fin 6) (r : ℝ) : Al := open Classical in if h : 0 < r then ⟨fun w => Fs w r i, continuous_iff_continuousAt.2 fun w => ContinuousAt.comp (f := fun w : Iw => (r, w)) (x := w) (Fs_j w h i) (by fun_prop)⟩ else 0
section
variable {r : ℝ} (h : 0 < r)
include h
lemma Fw_e (i : Fin 6) (w : Iw) : Fw i r w = Fs w r i := by unfold Fw; rw [dite_eq_left h]; rfl
lemma ev_F (i : Fin 6) : Ev (6 * pp6 i r) (Fw i r) := by
  have p := p6_0 i r h
  refine ⟨fun w => ?_, fun w w' => ?_⟩
  · rw [Fw_e h]; exact (Fs_b w h i).trans (by linarith)
  · rw [Fw_e h, Fw_e h]; exact (Fs_l w w' h i).trans (by linarith)
end
/-- what is linear in the six and even in w -/
lemma ev_lin {r c : ℝ} (h : 0 < r) {m : ℝ → (Fin 6 → ℝ) → ℝ} {g : Al} (hg : ∀ w : Iw, g w = m w (Fs w r)) (s : ∀ w F F', m w (F - F') = m w F - m w F') (b : ∀ c' F, 0 ≤ c' → (∀ j, |F j| ≤ c' * pp6 j r) → Bd r (c' * c) fun w => m w F) : Ev (8 * c / Er r) g := by
  have E := E0 h; have E' := E1 h
  have k := fun w : Iw => b 2 (Fs w r) zero_le_two (Fs_b w h)
  have c0 : 0 ≤ c := by have := (k ⟨1, le_rfl, l12⟩).pos; linarith
  have i : c ≤ c / Er r := by rw [le_div_iff₀ E]; nlinarith
  refine ⟨fun w => ?_, fun w w' => ?_⟩
  · rw [hg]; have := (k w w w.2).1; rw [mul_div_assoc]; linarith
  · rw [hg, hg]
    have a1 := (k w w w.2).2 w' w'.2
    have a2 := (b (6 * |(w : ℝ) - w'|) (Fs w r - Fs w' r) (by positivity) (fun j => Fs_l w w' h j) w' w'.2).1
    simp only [s] at a2
    rw [show m w (Fs w r) - m w' (Fs w' r) = (m w (Fs w r) - m w' (Fs w r)) + (m w' (Fs w r) - m w' (Fs w' r)) by ring]
    refine (abs_add_le _ _).trans ?_
    rw [← le_div_iff₀ E] at a1
    have q := mul_le_mul_of_nonneg_right i (abs_nonneg ((w : ℝ) - w'))
    calc _ ≤ 2 * c * |(w : ℝ) - w'| / Er r + 6 * |(w : ℝ) - w'| * c := add_le_add a1 a2
      _ = 2 * (c / Er r * |(w : ℝ) - w'|) + 6 * (c * |(w : ℝ) - w'|) := by ring
      _ ≤ 8 * (c / Er r * |(w : ℝ) - w'|) := by linarith
      _ = _ := by ring
section
variable {u : ℝ} (h : 0 < u)
include h
lemma ev_0 : Ev (2320 * Er √u) (Vv u 0) := by
  have s := Real.sqrt_pos.2 h; have E := E0 s
  exact (ev_lin (c := 290 * Er √u ^ 2) s (m := fun w F => al w √u F) (fun w => Vv_e h 0 w) (fun w F F' => al_s _ _ _ _) fun c' F c0 hF => b_al s c0 hF).mono (by rw [div_le_iff₀ E]; exact le_of_eq (by ring))
lemma ev_t : Ev (552 * Er √u ^ 2) (Vv u 0 + u • Vv u 1) := by
  have s := Real.sqrt_pos.2 h; have E := E0 s
  exact (ev_lin (c := 69 * Er √u ^ 3) s (m := fun w F => ta w √u F) (fun w => ta_e h w) (fun w F F' => ta_s _ _ _ _) fun c' F c0 hF => b_ta s c0 hF).mono (by rw [div_le_iff₀ E]; exact le_of_eq (by ring))
lemma ev_y : Ev (544 * Er √u ^ 2) (Yv u (Vv u)) := by
  have s := Real.sqrt_pos.2 h; have E := E0 s
  exact (ev_lin (c := 68 * Er √u ^ 3) s (m := fun w F => Yt w √u F) (fun w => Yv_e h w) (fun w F F' => Yt_s _ _ _ _) fun c' F c0 hF => b_Yt s c0 hF).mono (by rw [div_le_iff₀ E]; exact le_of_eq (by ring))
lemma V_F2 : Vv u 2 = Fw 2 √u := by ext w; rw [Vv_e h, Fw_e (Real.sqrt_pos.2 h)]; rfl
lemma V_F5 : Vv u 5 = Fw 4 √u := by ext w; rw [Vv_e h, Fw_e (Real.sqrt_pos.2 h)]; rfl
lemma V_F4 : Vv u 4 = (√u ^ 5)⁻¹ • Fw 5 √u := by
  ext w; rw [Vv_e h, ContinuousMap.smul_apply, Fw_e (Real.sqrt_pos.2 h), smul_eq_mul, inv_mul_eq_div]; rfl
lemma V_F3 : Vv u 3 = (2 * √u ^ 7)⁻¹ • Fw 3 √u := by
  ext w; rw [Vv_e h, ContinuousMap.smul_apply, Fw_e (Real.sqrt_pos.2 h), smul_eq_mul, inv_mul_eq_div]; rfl
lemma ev_2 : Ev (6 / 1000 * Er √u ^ 3) (Vv u 2) := by rw [V_F2 h]; exact (ev_F (Real.sqrt_pos.2 h) 2).mono (le_of_eq (by change 6 * (1 / 1000 * Er √u ^ 3) = _; ring))
lemma ev_5 : Ev (6 / 4000 * Er √u ^ 6) (Vv u 5) := by rw [V_F5 h]; exact (ev_F (Real.sqrt_pos.2 h) 4).mono (le_of_eq (by change 6 * (1 / 4000 * Er √u ^ 6) = _; ring))
lemma ev_4 : Ev (6 / 4000 * Er √u ^ 5) (Vv u 4) := by
  have s := Real.sqrt_pos.2 h
  rw [V_F4 h]; exact ((ev_F s 5).smul (k := (√u ^ 5)⁻¹) (abs_of_pos (by positivity)).le).mono (le_of_eq (by change _ * (6 * (1 / 4000 * (√u ^ 5 * Er √u ^ 5))) = _; field_simp))
lemma ev_3 : Ev (3 / 1000 * Er √u ^ 4 / √u) (Vv u 3) := by
  have s := Real.sqrt_pos.2 h
  rw [V_F3 h]; exact ((ev_F s 3).smul (k := (2 * √u ^ 7)⁻¹) (abs_of_pos (by positivity)).le).mono (le_of_eq (by change _ * (6 * (1 / 1000 * (√u ^ 6 * Er √u ^ 4))) = _; field_simp; ring))
end
end LCC17
