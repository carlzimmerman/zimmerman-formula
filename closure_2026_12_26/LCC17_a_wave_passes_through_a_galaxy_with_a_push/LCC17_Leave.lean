import LCC17_Far
/-! IT LEAVES: within every distance from the middle the wave dies away as time runs back and as time runs on, no slower than one over the time. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC17
open LCC1 LCC2 LCC3 LCC16
open LCC14 hiding sl rate
open LCC4 (HasD D_near)
/-- even in w on every stretch of places -/
def Eb (V : ℝ → Al) : Prop := ∀ R : ℝ, ∃ M, 0 ≤ M ∧ ∀ u, 0 < u → u ≤ R → Ev M (V u)
namespace Eb
variable {V V' : ℝ → Al} {a : ℝ → ℝ}
lemma add (h : Eb V) (h' : Eb V') : Eb fun u => V u + V' u := fun R => by
  obtain ⟨M, M0, hM⟩ := h R; obtain ⟨M', M0', hM'⟩ := h' R; exact ⟨M + M', by positivity, fun u a b => (hM u a b).add (hM' u a b)⟩
lemma sub (h : Eb V) (h' : Eb V') : Eb fun u => V u - V' u := fun R => by
  obtain ⟨M, M0, hM⟩ := h R; obtain ⟨M', M0', hM'⟩ := h' R; exact ⟨M + M', by positivity, fun u a b => (hM u a b).sub (hM' u a b)⟩
lemma mul (h : Eb V) (h' : Eb V') : Eb fun u => V u * V' u := fun R => by
  obtain ⟨M, M0, hM⟩ := h R; obtain ⟨M', M0', hM'⟩ := h' R; exact ⟨2 * (M * M'), by positivity, fun u a b => (hM u a b).mul (hM' u a b)⟩
lemma smul (h : Eb V) (ha : Bn a) : Eb fun u => a u • V u := fun R => by
  obtain ⟨M, M0, hM⟩ := h R; obtain ⟨K, K0, hK⟩ := ha R
  exact ⟨K * M, by positivity, fun u p q => (hM u p q).smul (hK u p q)⟩
lemma csmul (c : ℝ) (h : Eb V) : Eb fun u => c • V u := h.smul (.const c)
lemma neg (h : Eb V) : Eb fun u => -V u := by have := h.csmul (-1); simpa only [neg_one_smul] using this
lemma const {A : Al} {M : ℝ} (h : Ev M A) : Eb fun _ => A := fun _ => ⟨M, h.nn, fun _ _ _ => h⟩
lemma congr (h : Eb V) (e : ∀ u, 0 < u → V' u = V u) : Eb V' := fun R => by
  obtain ⟨M, M0, hM⟩ := h R; exact ⟨M, M0, fun u a b => by rw [e u a]; exact hM u a b⟩
/-- a bound by powers of E -/
lemma of_E {c : ℝ} {k : ℕ} (c0 : 0 ≤ c) (h : ∀ u, 0 < u → Ev (c * Er √u ^ k) (V u)) : Eb V := fun _ => ⟨c, c0, fun u p _ => (h u p).mono (by
  have := pow_le_one₀ (n := k) (E0 (Real.sqrt_pos.2 p)).le (E1 (Real.sqrt_pos.2 p)); nlinarith)⟩
end Eb
lemma eb_0 : Eb fun u => Vv u 0 := .of_E (c := 2320) (k := 1) (by norm_num) fun u h => by rw [pow_one]; exact ev_0 h
lemma eb_t : Eb fun u => Vv u 0 + u • Vv u 1 := .of_E (by norm_num) fun u h => ev_t h
lemma eb_u1 : Eb fun u => u • Vv u 1 := (eb_t.sub eb_0).congr fun u _ => (add_sub_cancel_left _ _).symm
lemma eb_y : Eb fun u => Yv u (Vv u) := .of_E (by norm_num) fun u h => ev_y h
lemma eb_2 : Eb fun u => Vv u 2 := .of_E (by norm_num) fun u h => ev_2 h
lemma eb_4 : Eb fun u => Vv u 4 := .of_E (by norm_num) fun u h => ev_4 h
lemma eb_5 : Eb fun u => Vv u 5 := .of_E (by norm_num) fun u h => ev_5 h
lemma eb_u3 : Eb fun u => u • Vv u 3 := .of_E (c := 1) (k := 0) zero_le_one fun u h => by
  have s := Real.sqrt_pos.2 h; have E := E0 s; have E' := E1 s
  refine ((ev_3 h).smul (k := u) (abs_of_pos h).le).mono ?_
  have e : u * (3 / 1000 * Er √u ^ 4 / √u) = 3 / 1000 * Er √u ^ 3 * (√u * Er √u) := by
    nth_rw 1 [← Real.mul_self_sqrt h.le]; field_simp
  rw [e, pow_zero, mul_one]
  have a : √u * Er √u ≤ 1 := by have := rE1 s; linarith
  have b : Er √u ^ 3 ≤ 1 := pow_le_one₀ E.le E'
  have := mul_le_mul b a (by positivity) zero_le_one; nlinarith
lemma eb_G : Eb fun u => Gv u (Vv u) := by
  have a : Bn fun u => (2 * eu u)⁻¹ := .of 1 fun u hu => by
    have := ea_b (Real.sqrt_pos.2 hu); unfold ea at this; rw [Real.sq_sqrt hu.le] at this
    have e : eu u = nn u * ff u := rfl
    rw [Real.norm_eq_abs, abs_of_pos (inv_pos.2 (by rw [e]; linarith))]; exact inv_le_one_of_one_le₀ (by rw [e]; linarith)
  have b : Bn fun u => -(qu u / 2) := .of 1 fun u hu => by
    have := qa_u (Real.sqrt_pos.2 hu); unfold qa at this; rw [Real.sq_sqrt hu.le] at this
    have q := qu_p hu.le; have e : qu u = ff u ^ 7 / nn u := rfl
    rw [Real.norm_eq_abs, abs_neg, abs_of_pos (by linarith), e]; linarith
  have c : Bn fun u => 2 * m0 u := .of 1 fun u hu => by
    have s := Real.sqrt_pos.2 hu; have := m0_E s; rw [Real.sq_sqrt hu.le] at this
    have q := pow_le_one₀ (n := 8) (E0 s).le (E1 s)
    rw [Real.norm_eq_abs, abs_mul, abs_two]; linarith
  have k := ((((((Eb.const (Ev.wa.mul .wa)).mul eb_y).smul b).add (eb_t.smul c)).sub (eb_5.csmul (1 / 4))).add eb_4).smul a
  refine k.congr fun u _ => ?_
  unfold Gv; rw [neg_smul]
lemma bn_id : Bn fun u : ℝ => u := fun R => ⟨|R|, abs_nonneg R, fun u p q => by change |u| ≤ _; rw [abs_of_pos p]; exact q.trans (le_abs_self R)⟩
lemma eb_uA : Eb fun u => u • At u := ((eb_u1.add (eb_G.smul bn_id)).csmul (1 / 2)).congr fun u _ => by
  change u • ((1 / 2 : ℝ) • (Vv u 1 + Gv u (Vv u))) = _; module
lemma eb_uK : Eb fun u => u • Kh u := (((eb_u1.csmul 7).add (eb_G.smul bn_id)).csmul (-(1 / 2))).congr fun u _ => by
  change u • ((-(1 / 2) : ℝ) • ((7 : ℝ) • Vv u 1 + Gv u (Vv u))) = _; module
lemma eb_P : Eb Pw := (eb_t.smul mild_pp.bn.1).congr fun _ _ => rfl
lemma eb_I (j : Fin 2) : Eb fun u => Iv (ka j u) := fun _ => ⟨16, by norm_num, fun u hu _ => by
  have k := fun w : Iw => wk (w := w) w.2 j hu
  have e : ∀ w : Iw, Iv (ka j u) w = 1 / ((w : ℝ) ^ 2 - ka j u) := fun w => by have := (Iv_u (ka_b j hu)).2 w; exact this
  refine ⟨fun w => by rw [abs_of_pos (Iv_b j hu w).1]; linarith [(Iv_b j hu w).2], fun w w' => ?_⟩
  have a := k w; have b := k w'
  have a0 : 0 < (w : ℝ) ^ 2 - ka j u := by linarith
  have b0 : 0 < (w' : ℝ) ^ 2 - ka j u := by linarith
  rw [e, e, div_sub_div _ _ a0.ne' b0.ne', abs_div, abs_of_pos (mul_pos a0 b0), div_le_iff₀ (mul_pos a0 b0)]
  rw [show 1 * ((w' : ℝ) ^ 2 - ka j u) - ((w : ℝ) ^ 2 - ka j u) * 1 = ((w' : ℝ) + w) * (w' - w) by ring, abs_mul, abs_sub_comm (w' : ℝ)]
  have s : |(w' : ℝ) + w| ≤ 4 := by rw [abs_of_nonneg (by linarith [w.2.1, w'.2.1])]; linarith [w.2.2, w'.2.2]
  have m : 1 / 4 ≤ ((w : ℝ) ^ 2 - ka j u) * ((w' : ℝ) ^ 2 - ka j u) := by nlinarith
  have := abs_nonneg ((w : ℝ) - w')
  nlinarith⟩
lemma eb_X (j : Fin 2) : Eb (Xi j) := (((Eb.const (Ev.wa.mul .wa)).mul ((eb_I j).mul eb_2)).neg).congr fun _ _ => rfl
/-! ### as fields -/
/-- off the middle: no more than C over the time, within every distance -/
def Lv (F : Event → ℝ) : Prop := ∀ R : ℝ, ∃ C, 0 ≤ C ∧ ∀ e, ‖place e‖ ≤ R → place e ≠ 0 → |F e| * |e 0| ≤ C
namespace Lv
variable {F G : Event → ℝ}
lemma add (h : Lv F) (h' : Lv G) : Lv fun e => F e + G e := fun R => by
  obtain ⟨C, C0, hC⟩ := h R; obtain ⟨C', C0', hC'⟩ := h' R
  exact ⟨C + C', by positivity, fun e a b => by
    have := mul_le_mul_of_nonneg_right (abs_add_le (F e) (G e)) (abs_nonneg (e 0)); rw [add_mul] at this; exact this.trans (add_le_add (hC e a b) (hC' e a b))⟩
lemma congr (h : Lv F) (k : ∀ e, place e ≠ 0 → G e = F e) : Lv G := fun R => by
  obtain ⟨C, C0, hC⟩ := h R; exact ⟨C, C0, fun e a b => by rw [k e b]; exact hC e a b⟩
lemma of {V : ℝ → Al} {P : Event → ℝ} {d : ℕ} (hV : Eb V) (hP : Pol d P) (n : ℕ) : Lv (Wv V P n) := fun R => by
  obtain ⟨K, K0, hK⟩ := fade n; obtain ⟨M, M0, hM⟩ := hV (R ^ 2); obtain ⟨C, C0, hC, -⟩ := hP.bd
  refine ⟨K * M * (C * |R| ^ d), by positivity, fun e he hp => ?_⟩
  have r := norm_nonneg (place e)
  have a := hK M _ (hM _ (far0 hp) (by unfold far2; exact pow_le_pow_left₀ r he 2)) (e 0)
  have b : |P e| ≤ C * |R| ^ d := (hC e).trans (by gcongr; exact he.trans (le_abs_self R))
  unfold Wv; rw [abs_mul, mul_right_comm]
  exact mul_le_mul a b (abs_nonneg _) (by positivity)
/-- at the middle too, for a field with no jump there -/
lemma leaves (h : Lv F) (c : Continuous F) : Leaves F := fun R q q0 => by
  obtain ⟨C, C0, hC⟩ := h (max R 1)
  have k : ∀ e, ‖place e‖ ≤ max R 1 → C / q + 1 ≤ |e 0| → place e ≠ 0 → |F e| ≤ q := fun e a b p => by
    have t : 0 < |e 0| := lt_of_lt_of_le (by positivity) b
    have := hC e a p; rw [← le_div_iff₀ t] at this; refine this.trans ?_
    rw [div_le_iff₀ t]; have : C / q ≤ |e 0| := by linarith
    rw [div_le_iff₀ q0] at this; linarith
  refine ⟨C / q + 1, fun e he ht => ?_⟩
  by_cases p : place e = 0
  · let u : Event := Pi.single 1 1
    have hu : place u ≠ 0 := fun h => by have := congrFun (congrArg (fun x : Space => (x : Fin 3 → ℝ)) h) 0; simp [u, place] at this
    have nu : ‖place u‖ = 1 := by rw [EuclideanSpace.norm_eq]; simp [u, place, Fin.sum_univ_three]
    have cc : Continuous fun s : ℝ => e + s • u := by fun_prop
    have t : Tendsto (fun s : ℝ => e + s • u) (𝓝[≠] 0) (𝓝 e) := by have := cc.tendsto 0; simp only [zero_smul, add_zero] at this; exact this.mono_left nhdsWithin_le_nhds
    refine le_of_tendsto (((c.tendsto e).comp t).abs) ?_
    have n1 : ∀ᶠ s : ℝ in 𝓝[≠] 0, |s| < 1 := nhdsWithin_le_nhds (by have := Metric.ball_mem_nhds (0 : ℝ) one_pos; filter_upwards [this] with s hs; simpa using hs)
    filter_upwards [self_mem_nhdsWithin, n1] with s hs h1
    have e1 : place (e + s • u) = s • place u := by have : place (e + s • u) = place e + s • place u := rfl
                                                    rw [this, p, zero_add]
    refine k _ ?_ (by simpa [u] using ht) ?_
    · rw [e1, norm_smul, nu, mul_one]; exact h1.le.trans (le_max_right _ _)
    · rw [e1]; exact smul_ne_zero hs hu
  · exact k e (he.trans (le_max_left _ _)) ht p
/-- of the arrows cut at the edges -/
lemma vec {V : ℝ → Al} {n : ℕ} (hV : Eb V) : Leaves fun e => ‖(WithLp.toLp 2 fun i => offZ (Wv V (zA i) n) e : Space)‖ := fun R q q0 => by
  choose C C0 hC using fun i => (Lv.of hV (p_zA i) n) R
  have S : 0 ≤ ∑ i, C i := Finset.sum_nonneg fun i _ => C0 i
  refine ⟨(∑ i, C i) / q + 1, fun e he ht => ?_⟩
  have t : 0 < |e 0| := lt_of_lt_of_le (by positivity) ht
  rw [abs_of_nonneg (norm_nonneg _)]
  have a : ‖(WithLp.toLp 2 fun i => offZ (Wv V (zA i) n) e : Space)‖ ≤ ∑ i, |offZ (Wv V (zA i) n) e| := by
    rw [EuclideanSpace.norm_eq]
    refine (Real.sqrt_le_sqrt (Finset.sum_sq_le_sq_sum_of_nonneg fun i _ => norm_nonneg _)).trans ?_
    rw [Real.sqrt_sq (Finset.sum_nonneg fun i _ => norm_nonneg _)]; exact le_rfl
  have b : (∑ i, |offZ (Wv V (zA i) n) e|) * |e 0| ≤ ∑ i, C i := by
    rw [Finset.sum_mul]; refine Finset.sum_le_sum fun i _ => ?_
    by_cases hz : place e ∈ Z0
    · rw [offZ_i hz, abs_zero, zero_mul]; exact C0 i
    · rw [offZ_o hz]; exact hC i e he (off_0 hz)
  refine a.trans ?_
  rw [← le_div_iff₀ t] at b; refine b.trans ?_
  rw [div_le_iff₀ t]; have : (∑ i, C i) / q ≤ |e 0| := by linarith
  rw [div_le_iff₀ q0] at this; linarith
end Lv
/-- a factor of the distance squared goes from the place to the sum -/
lemma Wv_u (V : ℝ → Al) (P : Event → ℝ) (n : ℕ) {e : Event} (h : place e ≠ 0) : Wv V P n e = Wv (fun u => u • V u) (fun e => P e / far2 e) n e := by
  have f := (far0 h).ne'; unfold Wv; rw [mul_smul_comm, map_smul, smul_eq_mul]; field_simp
lemma lv_s (i j : Fin 3) (n : ℕ) : Lv fun e => (rip n).s e i j :=
  ((Lv.of eb_0 (p_Q1 i j) n).add (Lv.of eb_u1 (p_Q2 i j).quo n)).congr fun e h => by
    change Wv _ _ n e + Wv _ _ n e = _; rw [Wv_u (fun u => Vv u 1) _ n h]
lemma lv_sx (i j m : Fin 3) (n : ℕ) : Lv (D m.succ fun e => (rip n).s e i j) :=
  (((Lv.of eb_0 (p_dQ1 i j m) n).add (Lv.of eb_uA (p_a i j m).quo n)).add ((Lv.of eb_u1 (p_dQ2 i j m).quo n).add (Lv.of eb_uK (p_k i j m).quo n))).congr fun e h => by
    rw [s_x i j m n h, Wv_u At _ n h, Wv_u (fun u => Vv u 1) _ n h, Wv_u Kh _ n h]
lemma lv_b (i : Fin 3) (n : ℕ) : Lv fun e => (rip n).b e i := Lv.of eb_2 (p_zA i) (n + 1)
lemma lv_bx (i m : Fin 3) (n : ℕ) : Lv (D m.succ fun e => (rip n).b e i) :=
  ((Lv.of eb_2 (p_dzA i m) (n + 1)).add (Lv.of eb_u3 (p_b i m) (n + 1))).congr fun e _ => ((b_soft i n).2.2 m e).v
lemma kink_ct {F : Event → ℝ} (k : Kink Z0 univ F) : Continuous F := continuous_iff_continuousAt.2 fun e => (k.lat isOpen_univ trivial).cont
/-- IT LEAVES THE GALAXY, in the past and in the future -/
theorem rip_leaves : (∀ i j, (Leaves fun e => (rip 0).s e i j) ∧ ∀ m : Fin 4, Leaves (D m fun e => (rip 0).s e i j)) ∧ (∀ i, (Leaves fun e => (rip 0).b e i) ∧ ∀ m : Fin 3, Leaves (D m.succ fun e => (rip 0).b e i)) ∧
    (Leaves fun e => ‖(rip 0).p e‖) ∧ ∀ j, (Leaves fun e => ‖(rip 0).x j e‖) ∧ Leaves fun e => ‖(LCC14.rate (rip 0)).x j e‖ := by
  have o := isOpen_univ (X := ℝ)
  refine ⟨fun i j => ⟨(lv_s i j 0).leaves (kink_ct ((s_soft i j 0).1.kink o)), fun m => ?_⟩, fun i => ⟨(lv_b i 0).leaves (kink_ct ((b_soft i 0).1.kink o)), fun m => (lv_bx i m 0).leaves (kink_ct ((b_soft i 0).1.D o m.succ))⟩, Lv.vec eb_P, fun j => ⟨Lv.vec (eb_X j), ?_⟩⟩
  · refine Fin.cases ?_ (fun m => (lv_sx i j m 0).leaves (kink_ct ((s_soft i j 0).1.D o m.succ))) m
    rw [show (D 0 fun e => (rip 0).s e i j) = fun e => (rip 1).s e i j from funext fun e => ((s_soft i j 0).2.1 e).v]
    exact (lv_s i j 1).leaves (kink_ct ((s_soft i j 1).1.kink o))
  · rw [rip_rate]; exact Lv.vec (eb_X j)
end LCC17
