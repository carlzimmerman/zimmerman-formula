import LCC17_Gain
/-! The wave fades far from the galaxy as a ripple should, and within every distance it fades in the past and in the future. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC17
open LCC1 LCC2 LCC3 LCC16
open LCC14 hiding sl rate
open LCC4 (HasD D_near)
open LCC9 (grad spread dir)
/-- the slope of the shape along the way, off the middle -/
lemma s_x (i j m : Fin 3) (n : ℕ) {e : Event} (h : place e ≠ 0) : D m.succ (fun e => (rip n).s e i j) e
    = Wv (fun u => Vv u 0) (dQ1 i j m) n e + Wv At (fun e => 2 * (place e m * Q1 i j e)) n e + (Wv (fun u => Vv u 1) (dQ2 i j m) n e + Wv Kh (fun e => 2 * (place e m * Q2 i j e) / far2 e) n e) := by
  rw [((s_soft i j n).2.2 m e).v]; congr 1
  have f := (far0 h).ne'
  unfold Wv; simp only [Ah_e (far0 h), mul_add, mul_sub, map_add, map_sub, mul_smul_comm, map_smul, smul_eq_mul]; field_simp; ring
/-- off the middle and so everywhere -/
lemma ext0 {F G : Event → ℝ} (cF : Continuous F) (cG : Continuous G) {T : ℝ} (h : ∀ e, |e 0| ≤ T → place e ≠ 0 → |F e| ≤ G e) (e : Event) (he : |e 0| ≤ T) : |F e| ≤ G e := by
  by_cases k : place e = 0
  · let u : Event := Pi.single 1 1
    have hu : place u ≠ 0 := fun h => by have := congrFun (congrArg (fun x : Space => (x : Fin 3 → ℝ)) h) 0; simp [u, place] at this
    have c : Continuous fun s : ℝ => e + s • u := by fun_prop
    have t : Tendsto (fun s : ℝ => e + s • u) (𝓝[≠] 0) (𝓝 e) := by have := c.tendsto 0; simp only [zero_smul, add_zero] at this; exact this.mono_left nhdsWithin_le_nhds
    refine le_of_tendsto_of_tendsto (((cF.tendsto e).comp t).abs) ((cG.tendsto e).comp t) ?_
    filter_upwards [self_mem_nhdsWithin] with s hs
    refine h _ (by simpa [u] using he) fun q => ?_
    have e1 : place (e + s • u) = place e + s • place u := rfl
    rw [e1, k, zero_add, smul_eq_zero] at q; exact q.elim hs hu
  · exact h e he k
/-! ### far away -/
/-- the sum over w falls with the k-th power of the distance -/
def Low (V : ℝ → Al) (n k : ℕ) : Prop := ∀ T : ℝ, ∃ B, 0 ≤ B ∧ ∀ t u : ℝ, |t| ≤ T → 0 < u → |sw (Tn n t * V u)| ≤ B * Er √u ^ k
namespace Low
variable {V V' : ℝ → Al} {n k l : ℕ} {a : ℝ → ℝ}
lemma of_n {C : ℝ} (h : ∀ u, 0 < u → ‖V u‖ ≤ C * Er √u ^ k) : Low V n k := fun T => ⟨2 ^ n * |C|, by positivity, fun t u _ hu => by
  have E := E0 (Real.sqrt_pos.2 hu)
  refine (sw_b n t _).trans ?_; rw [mul_assoc]; refine mul_le_mul_of_nonneg_left ((h u hu).trans ?_) (by positivity)
  exact mul_le_mul_of_nonneg_right (le_abs_self C) (by positivity)⟩
lemma mono (h : Low V n k) (hl : l ≤ k) : Low V n l := fun T => by
  obtain ⟨B, B0, hB⟩ := h T
  exact ⟨B, B0, fun t u ht hu => (hB t u ht hu).trans (mul_le_mul_of_nonneg_left (pow_le_pow_of_le_one (E0 (Real.sqrt_pos.2 hu)).le (E1 (Real.sqrt_pos.2 hu)) hl) B0)⟩
lemma add (h : Low V n k) (h' : Low V' n k) : Low (fun u => V u + V' u) n k := fun T => by
  obtain ⟨B, B0, hB⟩ := h T; obtain ⟨B', B0', hB'⟩ := h' T
  exact ⟨B + B', by positivity, fun t u ht hu => by rw [mul_add, map_add, add_mul]; exact (abs_add_le _ _).trans (add_le_add (hB t u ht hu) (hB' t u ht hu))⟩
/-- times a number that falls as the l-th power -/
lemma smul {C : ℝ} (h : Low V n k) (C0 : 0 ≤ C) (ha : ∀ u, 0 < u → |a u| ≤ C * Er √u ^ l) : Low (fun u => a u • V u) n (l + k) := fun T => by
  obtain ⟨B, B0, hB⟩ := h T
  refine ⟨C * B, by positivity, fun t u ht hu => ?_⟩
  have E := E0 (Real.sqrt_pos.2 hu)
  rw [mul_smul_comm, map_smul, smul_eq_mul, abs_mul]
  calc _ ≤ (C * Er √u ^ l) * (B * Er √u ^ k) := mul_le_mul (ha u hu) (hB t u ht hu) (abs_nonneg _) (by positivity)
    _ = _ := by ring
lemma csmul (c : ℝ) (h : Low V n k) : Low (fun u => c • V u) n k := by
  have := h.smul (a := fun _ => c) (l := 0) (abs_nonneg c) fun u _ => by simp
  rwa [zero_add] at this
lemma sub (h : Low V n k) (h' : Low V' n k) : Low (fun u => V u - V' u) n k := by
  have := h.add (h'.csmul (-1)); simpa only [neg_one_smul, ← sub_eq_add_neg] using this
lemma congr (h : Low V n k) (e : ∀ u, 0 < u → V' u = V u) : Low V' n k := fun T => by
  obtain ⟨B, B0, hB⟩ := h T; exact ⟨B, B0, fun t u ht hu => by rw [e u hu]; exact hB t u ht hu⟩
end Low
lemma low_0 (n : ℕ) : Low (fun u => Vv u 0) n 3 := fun T => by
  obtain ⟨M, M0, hM⟩ := ev_T n T; exact ⟨400000 * M, by positivity, fun t u ht hu => gain_0 hu (hM t ht)⟩
lemma low_v (i : Fin 6) (n : ℕ) : Low (fun u => Vv u i) n (pw i) := .of_n fun u hu => Vv_b hu i
lemma low_Y (n : ℕ) : Low (fun u => Wa * Wa * Yv u (Vv u)) n 4 := fun T => by
  obtain ⟨M, M0, hM⟩ := ev_T n T
  exact ⟨200000 * (2 * (M * (2 * (2 * 2)))), by positivity, fun t u ht hu => by rw [← mul_assoc]; exact gain_Y hu ((hM t ht).mul (Ev.wa.mul .wa))⟩
lemma low_t (n : ℕ) : Low (fun u => Vv u 0 + u • Vv u 1) n 3 := .of_n (C := 138) fun u hu => by
  have s := Real.sqrt_pos.2 hu; have E := E0 s
  refine (ContinuousMap.norm_le _ (by positivity)).2 fun w => ?_
  have := z_ta w s; rw [← ta_e hu w] at this; exact this
lemma u_E {u : ℝ} (h : 0 < u) : u * Er √u ^ 2 ≤ 1 := by
  have s := Real.sqrt_pos.2 h; have E := E0 s
  have : (√u * Er √u) ^ 2 ≤ 1 := pow_le_one₀ (by positivity) (by have := rE1 s; linarith)
  rwa [mul_pow, Real.sq_sqrt h.le] at this
lemma low_1 (n : ℕ) : Low (fun u => Vv u 1) n 5 := fun T => by
  obtain ⟨B, B0, hB⟩ := (low_t n).sub (low_0 n) T; obtain ⟨B', B0', hB'⟩ := low_v 1 n T
  refine ⟨4 * B + 2 * B', by positivity, fun t u ht hu => ?_⟩
  have s := Real.sqrt_pos.2 hu; have E := E0 s
  have a := hB t u ht hu; have b : _ ≤ B' * Er √u ^ 4 := hB' t u ht hu
  change |sw (Tn n t * (Vv u 0 + u • Vv u 1 - Vv u 0))| ≤ _ at a
  rw [add_sub_cancel_left, mul_smul_comm, map_smul, smul_eq_mul, abs_mul, abs_of_pos hu] at a
  rcases le_total √u 1 with q | q
  · have e2 : 1 ≤ 2 * Er √u := by unfold Er; rw [mul_one_div, le_div_iff₀ (by linarith)]; linarith
    refine b.trans ?_
    have : B' * Er √u ^ 4 * 1 ≤ B' * Er √u ^ 4 * (2 * Er √u) := by gcongr
    have : 0 ≤ B * Er √u ^ 5 := by positivity
    linarith [show B' * Er √u ^ 4 * (2 * Er √u) = 2 * B' * Er √u ^ 5 by ring]
  · have e2 : 1 ≤ 2 * Er √u * √u := by unfold Er; rw [show 2 * (1 / (1 + √u)) * √u = (2 * √u) / (1 + √u) by ring, le_div_iff₀ (by positivity)]; linarith
    have e4 : 1 ≤ 4 * Er √u ^ 2 * u := by have := one_le_pow₀ (n := 2) e2; rw [mul_pow, mul_pow, Real.sq_sqrt hu.le] at this; linarith
    have p := abs_nonneg (sw (Tn n t * Vv u 1))
    have k : |sw (Tn n t * Vv u 1)| ≤ 4 * Er √u ^ 2 * (B * Er √u ^ 3) := by
      calc _ ≤ 4 * Er √u ^ 2 * u * |sw (Tn n t * Vv u 1)| := le_mul_of_one_le_left p e4
        _ = 4 * Er √u ^ 2 * (u * |sw (Tn n t * Vv u 1)|) := by ring
        _ ≤ _ := by gcongr
    have : 0 ≤ B' * Er √u ^ 5 := by positivity
    linarith [show 4 * Er √u ^ 2 * (B * Er √u ^ 3) = 4 * B * Er √u ^ 5 by ring]
lemma low_G (n : ℕ) : Low (fun u => Gv u (Vv u)) n 4 := by
  have a : ∀ u, 0 < u → |(2 * eu u)⁻¹| ≤ 1 * Er √u ^ 0 := fun u hu => by
    have := ea_b (Real.sqrt_pos.2 hu); unfold ea at this; rw [Real.sq_sqrt hu.le] at this
    have e : eu u = nn u * ff u := rfl
    rw [pow_zero, mul_one, abs_of_pos (inv_pos.2 (by rw [e]; linarith))]; exact inv_le_one_of_one_le₀ (by rw [e]; linarith)
  have b : ∀ u, 0 < u → |-(qu u / 2)| ≤ 1 * Er √u ^ 0 := fun u hu => by
    have := qa_u (Real.sqrt_pos.2 hu); unfold qa at this; rw [Real.sq_sqrt hu.le] at this
    have q := qu_p hu.le; have e : qu u = ff u ^ 7 / nn u := rfl
    rw [pow_zero, mul_one, abs_neg, abs_of_pos (by linarith), e]; linarith
  have c : ∀ u, 0 < u → |2 * m0 u| ≤ 1 * Er √u ^ 1 := fun u hu => by
    have s := Real.sqrt_pos.2 hu; have := m0_E s; rw [Real.sq_sqrt hu.le] at this
    have q := pow_le_pow_of_le_one (E0 s).le (E1 s) (by norm_num : 1 ≤ 8); have := E0 s
    rw [abs_mul, abs_two]; linarith
  have k := (((((low_Y n).smul zero_le_one b).add (((low_t n).smul zero_le_one c))).sub (((low_v 5 n).mono (by decide : 4 ≤ pw 5)).csmul (1 / 4))).add ((low_v 4 n).mono (by decide : 4 ≤ pw 4))).smul zero_le_one a
  refine k.congr fun u _ => ?_
  unfold Gv; rw [neg_smul]
lemma low_At (n : ℕ) : Low At n 4 := (((low_v 1 n).add (low_G n)).csmul (1 / 2)).congr fun _ _ => rfl
lemma low_Kh (n : ℕ) : Low Kh n 4 := ((((low_v 1 n).csmul 7).add (low_G n)).csmul (-(1 / 2))).congr fun _ _ => rfl
lemma low_v3 (n : ℕ) : Low (fun u => u • Vv u 3) n 3 := .of_n (C := 3000) fun u hu => by
  have E := E0 (Real.sqrt_pos.2 hu)
  rw [norm_smul, Real.norm_eq_abs, abs_of_pos hu]
  have b : ‖Vv u 3‖ ≤ 3000 * Er √u ^ 5 := Vv_b hu 3
  calc _ ≤ u * (3000 * Er √u ^ 5) := by gcongr
    _ = 3000 * Er √u ^ 3 * (u * Er √u ^ 2) := by ring
    _ ≤ 3000 * Er √u ^ 3 * 1 := by have := u_E hu; gcongr
    _ = _ := mul_one _
lemma low_Pw (n : ℕ) : Low Pw n 4 := by
  refine ((low_t n).smul (C := 1) (l := 1) zero_le_one fun u hu => ?_).congr fun _ _ => rfl
  have s := Real.sqrt_pos.2 hu; have p := pp_pos u; have q := pp_far hu.le
  rw [abs_of_pos p, pow_one, one_mul]; unfold Er; rw [le_div_iff₀ (by positivity)]
  have r : 1 + √u ≤ 2 * (1 + u) := by nlinarith [Real.sq_sqrt hu.le, sq_nonneg (√u - 1)]
  have g : ga = 1 / 20000000 := rfl
  nlinarith
lemma sq_far (e : Event) : √(far2 e) = ‖place e‖ := Real.sqrt_sq (norm_nonneg _)
lemma e_E (e : Event) : 0 < Er ‖place e‖ ∧ Er ‖place e‖ ≤ 1 ∧ ‖place e‖ * Er ‖place e‖ ≤ 1 := by
  have r := norm_nonneg (place e); unfold Er
  refine ⟨by positivity, by rw [div_le_one (by positivity)]; linarith, by rw [mul_one_div, div_le_one (by positivity)]; linarith⟩
section
variable {V : ℝ → Al} {P : Event → ℝ} {n d j : ℕ}
/-- as a field -/
lemma low_pol (h : Low V n (d + j)) (hP : Pol d P) (T : ℝ) : ∃ B, 0 ≤ B ∧ ∀ e, |e 0| ≤ T → place e ≠ 0 → |Wv V P n e| ≤ B * Er ‖place e‖ ^ j := by
  obtain ⟨B, B0, hB⟩ := h T; obtain ⟨C, C0, hC, -⟩ := hP.bd
  refine ⟨B * C, by positivity, fun e he hp => ?_⟩
  obtain ⟨E, _, rE⟩ := e_E e
  have a := hB _ _ he (far0 hp); rw [sq_far] at a
  unfold Wv; rw [abs_mul]
  calc _ ≤ (B * Er ‖place e‖ ^ (d + j)) * (C * ‖place e‖ ^ d) := mul_le_mul a (hC e) (abs_nonneg _) (by positivity)
    _ = B * C * Er ‖place e‖ ^ j * (‖place e‖ * Er ‖place e‖) ^ d := by ring
    _ ≤ B * C * Er ‖place e‖ ^ j * 1 := by gcongr; exact pow_le_one₀ (by positivity) rE
    _ = _ := mul_one _
end
lemma E_ct (j : ℕ) (B : ℝ) : Continuous fun e : Event => B * Er ‖place e‖ ^ j := by
  unfold Er; exact continuous_const.mul ((continuous_const.div (continuous_const.add pl_ct.norm) fun e => (by have := norm_nonneg (place e); linarith : (0 : ℝ) < 1 + ‖place e‖).ne').pow j)
lemma E_pw (B : ℝ) (e : Event) (j : ℕ) : B * Er ‖place e‖ ^ j = B / (1 + ‖place e‖) ^ j := by unfold Er; rw [div_pow, one_pow, mul_one_div]
lemma st_T {t t' : ℝ} {e : Event} (h : e 0 ∈ Icc t t') : |e 0| ≤ max |t| |t'| := by
  rw [abs_le]; constructor
  · have := h.1; have := neg_abs_le t; have := le_max_left |t| |t'|; linarith
  · have := h.2; have := le_abs_self t'; have := le_max_right |t| |t'|; linarith
/-- a soft field that falls, with slopes that fall faster -/
lemma fades_of {F : Event → ℝ} (sF : Soft Z0 univ F) (h : ∀ T, ∃ B, 0 ≤ B ∧ ∀ e, |e 0| ≤ T → place e ≠ 0 → |F e| ≤ B * Er ‖place e‖ ^ 1) (h' : ∀ (m : Fin 3) T, ∃ B, 0 ≤ B ∧ ∀ e, |e 0| ≤ T → place e ≠ 0 → |D m.succ F e| ≤ B * Er ‖place e‖ ^ 2) : Fades univ F := fun t t' _ => by
  have o := isOpen_univ (X := ℝ)
  have ck : ∀ {F : Event → ℝ}, Kink Z0 univ F → Continuous F := fun k => continuous_iff_continuousAt.2 fun e => (k.lat o trivial).cont
  set T := max |t| |t'|
  obtain ⟨B, B0, hB⟩ := h T; choose C C0 hC using fun m => h' m T
  have S0 : 0 ≤ ∑ m, C m := Finset.sum_nonneg fun m _ => C0 m
  refine ⟨B + ∑ m, C m, fun e he => ⟨?_, ?_⟩⟩
  · have := ext0 (ck (sF.kink o)) (E_ct 1 B) hB e (st_T he); rw [E_pw, pow_one] at this
    exact this.trans (div_le_div_of_nonneg_right (by linarith) (by positivity))
  · refine (grad_le_sum F e).trans ((Finset.sum_le_sum fun m _ => (ext0 (ck (sF.D o m.succ)) (E_ct 2 (C m)) (hC m) e (st_T he)).trans (E_pw _ _ _).le).trans ?_)
    rw [← Finset.sum_div]; exact div_le_div_of_nonneg_right (by linarith) (by positivity)
lemma b_add {F G : Event → ℝ} {j : ℕ} {T : ℝ} (h : ∃ B, 0 ≤ B ∧ ∀ e, |e 0| ≤ T → place e ≠ 0 → |F e| ≤ B * Er ‖place e‖ ^ j) (h' : ∃ B, 0 ≤ B ∧ ∀ e, |e 0| ≤ T → place e ≠ 0 → |G e| ≤ B * Er ‖place e‖ ^ j) : ∃ B, 0 ≤ B ∧ ∀ e, |e 0| ≤ T → place e ≠ 0 → |F e + G e| ≤ B * Er ‖place e‖ ^ j := by
  obtain ⟨B, B0, hB⟩ := h; obtain ⟨B', B0', hB'⟩ := h'
  exact ⟨B + B', by positivity, fun e a b => by rw [add_mul]; exact (abs_add_le _ _).trans (add_le_add (hB e a b) (hB' e a b))⟩
lemma b_cg {F G : Event → ℝ} {j : ℕ} {T : ℝ} (h : ∃ B, 0 ≤ B ∧ ∀ e, |e 0| ≤ T → place e ≠ 0 → |F e| ≤ B * Er ‖place e‖ ^ j) (k : ∀ e, place e ≠ 0 → G e = F e) : ∃ B, 0 ≤ B ∧ ∀ e, |e 0| ≤ T → place e ≠ 0 → |G e| ≤ B * Er ‖place e‖ ^ j := by
  obtain ⟨B, B0, hB⟩ := h; exact ⟨B, B0, fun e a b => by rw [k e b]; exact hB e a b⟩
/-! ### the places that go with the slopes -/
lemma p_a (i j m : Fin 3) : Pol 2 fun e => 2 * (place e m * Q1 i j e) := ((Pol.of_x m).mul (p_Q1 i j)).cmul 2
lemma p_k (i j m : Fin 3) : Pol 2 fun e => 2 * (place e m * Q2 i j e) / far2 e := (((Pol.of_x m).mul (p_Q2 i j)).cmul 2).quo
lemma p_b (i m : Fin 3) : Pol 1 fun e => 2 * (place e m * zA i e) / far2 e := (((Pol.of_x m).mul (p_zA i)).cmul 2).quo
/-- THE WAVE FADES FAR AWAY, and so do all its rates -/
theorem rip_far (n : ℕ) : Far univ (rip n) where
  a := id0.fades _
  d := id0.fades _
  u := id0.fades _
  s i j := by
    refine fades_of (s_soft i j n).1 (fun T => b_add (low_pol (d := 1) (j := 1) ((low_0 n).mono (show 1 + 1 ≤ 3 by norm_num)) (p_Q1 i j) T) (low_pol (d := 3) (j := 1) ((low_1 n).mono (show 3 + 1 ≤ 5 by norm_num)) (p_Q2 i j) T)) fun m T => ?_
    exact b_cg (b_add (b_add (low_pol (d := 0) (j := 2) ((low_0 n).mono (show 0 + 2 ≤ 3 by norm_num)) (p_dQ1 i j m) T) (low_pol (d := 2) (j := 2) (low_At n) (p_a i j m) T))
      (b_add (low_pol (d := 2) (j := 2) ((low_1 n).mono (show 2 + 2 ≤ 5 by norm_num)) (p_dQ2 i j m) T) (low_pol (d := 2) (j := 2) (low_Kh n) (p_k i j m) T))) fun e he => s_x i j m n he
  s' i j := fun t t' _ => by
    obtain ⟨B, B0, hB⟩ := b_add (low_pol (d := 1) (j := 2) (low_0 (n + 1)) (p_Q1 i j) (max |t| |t'|)) (low_pol (d := 3) (j := 2) (low_1 (n + 1)) (p_Q2 i j) (max |t| |t'|))
    have o := isOpen_univ (X := ℝ)
    have ck : Continuous fun e => (rip (n + 1)).s e i j := continuous_iff_continuousAt.2 fun e => ((s_soft i j (n + 1)).1.lat o trivial).cont
    refine ⟨B, fun e he => ?_⟩
    rw [((s_soft i j n).2.1 e).v, ← E_pw]; exact ext0 ck (E_ct 2 B) hB e (st_T he)
  b i := by
    refine fades_of (b_soft i n).1 (fun T => low_pol (d := 2) (j := 1) (low_v 2 (n + 1)) (p_zA i) T) fun m T => ?_
    exact b_cg (b_add (low_pol (d := 1) (j := 2) (low_v 2 (n + 1)) (p_dzA i m) T) (low_pol (d := 1) (j := 2) (low_v3 (n + 1)) (p_b i m) T)) fun e _ => ((b_soft i n).2.2 m e).v
  p i := fun t t' _ => by
    obtain ⟨B, B0, hB⟩ := low_pol (d := 2) (j := 2) (low_Pw n) (p_zA i) (max |t| |t'|)
    refine ⟨B, fun e he => ?_⟩
    change |offZ (Wv Pw (zA i) n) e| ≤ _
    by_cases hz : place e ∈ Z0
    · rw [offZ_i hz, abs_zero]; positivity
    · rw [offZ_o hz, ← E_pw]; exact hB e (st_T he) (off_0 hz)
end LCC17
