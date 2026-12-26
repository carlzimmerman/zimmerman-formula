import LCC14_Quiet
import LCC5_Cone
/-! A gravity wave that comes in, passes through itself and runs off, written out: third slopes of Re 1/(|x|^2 - (t - i)^2). -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace NNReal
namespace LCC14
open LCC1 LCC2 LCC3
open LCC4 (HasD D_near emb D_comm)
open LCC9 (dir stiff door spread grad lap)
open LCC10 (Shape mix hmul)
set_option linter.unusedSectionVars false
variable {e : Event} {F : Event → ℝ}

/-! ### the two functions, and what is made of them -/
noncomputable def ww (e : Event) : ℝ := 1 + (e 1 ^ 2 + e 2 ^ 2 + e 3 ^ 2) - e 0 ^ 2
noncomputable def qq (e : Event) : ℝ := ww e ^ 2 + 4 * e 0 ^ 2
noncomputable def g1 (e : Event) : ℝ := ww e * (qq e)⁻¹
noncomputable def g2 (e : Event) : ℝ := -(2 * e 0) * (qq e)⁻¹
lemma qq_pos (e : Event) : 0 < qq e := by
  unfold qq; by_cases h : e 0 = 0
  · have : 0 < ww e := by unfold ww; rw [h]; nlinarith [sq_nonneg (e 1), sq_nonneg (e 2), sq_nonneg (e 3)]
    positivity
  · positivity
/-- numbers, time, the two, and place times the two; sums and products -/
inductive Al : (Event → ℝ) → Prop
  | num (c : ℝ) : Al fun _ => c
  | time : Al fun e => e 0
  | g1 : Al g1
  | g2 : Al g2
  | x1 (i : Fin 3) : Al fun e => e i.succ * LCC14.g1 e
  | x2 (i : Fin 3) : Al fun e => e i.succ * LCC14.g2 e
  | add {F F' : Event → ℝ} : Al F → Al F' → Al fun e => F e + F' e
  | mul {F F' : Event → ℝ} : Al F → Al F' → Al fun e => F e * F' e
lemma Al.of {F' : Event → ℝ} (h : Al F) (q : ∀ e, F' e = F e) : Al F' := by rw [funext q]; exact h
lemma hp (h : HasD c F v e) : HasD c (fun z => F z ^ 2) (2 * F e * v) e := by
  have := hmul h h; have q : (fun z => F z ^ 2) = fun z => F z * F z := funext fun z => sq _
  rw [q]; convert this using 1; ring
lemma co (c d : Fin 4) (e : Event) : HasD c (fun z => z d) (if d = c then 1 else 0) e := LCC5.hasD_coord c d e
lemma ww_x (i : Fin 3) (e : Event) : HasD i.succ ww (2 * e i.succ) e := by
  have := (((HasD.const (c := i.succ) (e := e) 1).add (((hp (co i.succ 1 e)).add (hp (co i.succ 2 e))).add (hp (co i.succ 3 e)))).sub (hp (co i.succ 0 e)))
  refine ⟨this.d, this.v.trans ?_⟩; fin_cases i <;> simp [Fin.ext_iff]
lemma ww_t (e : Event) : HasD 0 ww (-(2 * e 0)) e := by
  have := (((HasD.const (c := 0) (e := e) 1).add (((hp (co 0 1 e)).add (hp (co 0 2 e))).add (hp (co 0 3 e)))).sub (hp (co 0 0 e)))
  refine ⟨this.d, this.v.trans ?_⟩; simp
lemma qq_x (i : Fin 3) (e : Event) : HasD i.succ qq (4 * ww e * e i.succ) e := by
  have := (hp (ww_x i e)).add ((hp (co i.succ 0 e)).cmul 4)
  refine ⟨this.d, this.v.trans ?_⟩; simp [(Fin.succ_ne_zero i).symm]; ring
lemma qq_t (e : Event) : HasD 0 qq (-(4 * ww e * e 0) + 8 * e 0) e := by
  have := (hp (ww_t e)).add ((hp (co 0 0 e)).cmul 4)
  refine ⟨this.d, this.v.trans ?_⟩; simp; ring
lemma g1_x (i : Fin 3) (e : Event) : HasD i.succ g1 (-2 * (e i.succ * g1 e * g1 e + -1 * (e i.succ * g2 e * g2 e))) e := by
  have q := (qq_pos e).ne'
  have := hmul (ww_x i e) (hinv (qq_x i e) q)
  refine ⟨this.d, this.v.trans ?_⟩; unfold g1 g2; field_simp; unfold qq; ring
lemma g2_x (i : Fin 3) (e : Event) : HasD i.succ g2 (-2 * (e i.succ * g1 e * g2 e + e i.succ * g2 e * g1 e)) e := by
  have q := (qq_pos e).ne'
  have := hmul ((co i.succ 0 e).cmul (-2)) (hinv (qq_x i e) q)
  have e' : g2 = fun z => -2 * z 0 * (qq z)⁻¹ := funext fun z => by unfold g2; ring
  rw [e']; refine ⟨this.d, this.v.trans ?_⟩; rw [ite_eq_right (Fin.succ_ne_zero i).symm]; unfold g1; field_simp; ring
lemma g1_t (e : Event) : HasD 0 g1 (2 * (e 0 * (g1 e * g1 e + -1 * (g2 e * g2 e)) + 2 * (g1 e * g2 e))) e := by
  have q := (qq_pos e).ne'
  have := hmul (ww_t e) (hinv (qq_t e) q)
  refine ⟨this.d, this.v.trans ?_⟩; unfold g1 g2; field_simp; unfold qq; ring
lemma g2_t (e : Event) : HasD 0 g2 (2 * (2 * (e 0 * (g1 e * g2 e)) + -1 * (g1 e * g1 e + -1 * (g2 e * g2 e)))) e := by
  have q := (qq_pos e).ne'
  have := hmul ((co 0 0 e).cmul (-2)) (hinv (qq_t e) q)
  have e' : g2 = fun z => -2 * z 0 * (qq z)⁻¹ := funext fun z => by unfold g2; ring
  rw [e']; refine ⟨this.d, this.v.trans ?_⟩; rw [ite_eq_left rfl]; unfold g1; field_simp; unfold qq; ring
lemma ww_cd : ContDiff ℝ ∞ ww := by unfold ww; fun_prop
lemma qq_cd : ContDiff ℝ ∞ qq := by unfold qq; have := ww_cd; fun_prop
lemma g1_cd : ContDiff ℝ ∞ g1 := ww_cd.mul (qq_cd.inv fun e => (qq_pos e).ne')
lemma g2_cd : ContDiff ℝ ∞ g2 := by unfold g2; exact (by fun_prop : ContDiff ℝ ∞ fun e : Event => -(2 * e 0)).mul (qq_cd.inv fun e => (qq_pos e).ne')
lemma Al.cd (h : Al F) : ContDiff ℝ ∞ F := by
  induction h with
  | num c => exact contDiff_const
  | time => fun_prop
  | g1 => exact g1_cd
  | g2 => exact g2_cd
  | x1 i => exact (by fun_prop : ContDiff ℝ ∞ fun e : Event => e i.succ).mul g1_cd
  | x2 i => exact (by fun_prop : ContDiff ℝ ∞ fun e : Event => e i.succ).mul g2_cd
  | add _ _ a b => exact a.add b
  | mul _ _ a b => exact a.mul b
lemma ofD {F F' : Event → ℝ} {c : Fin 4} (h : ∀ e, HasD c F (F' e) e) : D c F = F' := funext fun e => (h e).v
/-- what is made of them has slopes that are made of them -/
lemma g1_D (c : Fin 4) : ∃ A B, Al A ∧ Al B ∧ D c g1 = fun e => A e * g1 e + B e * g2 e := by
  refine Fin.cases ?_ (fun i => ?_) c
  · refine ⟨fun e => 2 * (e 0 * g1 e) + 4 * g2 e, fun e => -2 * (e 0 * g2 e), ((Al.num 2).mul (Al.time.mul .g1)).add ((Al.num 4).mul .g2), (Al.num _).mul (Al.time.mul .g2), ?_⟩
    rw [ofD g1_t]; funext e; ring
  · refine ⟨fun e => -2 * (e i.succ * g1 e), fun e => 2 * (e i.succ * g2 e), (Al.num _).mul (.x1 i), (Al.num _).mul (.x2 i), ?_⟩
    rw [ofD (g1_x i)]; funext e; ring
lemma g2_D (c : Fin 4) : ∃ A B, Al A ∧ Al B ∧ D c g2 = fun e => A e * g1 e + B e * g2 e := by
  refine Fin.cases ?_ (fun i => ?_) c
  · refine ⟨fun e => 4 * (e 0 * g2 e) + -2 * g1 e, fun e => 2 * g2 e, ((Al.num 4).mul (Al.time.mul .g2)).add ((Al.num _).mul .g1), (Al.num _).mul .g2, ?_⟩
    rw [ofD g2_t]; funext e; ring
  · refine ⟨fun e => -4 * (e i.succ * g2 e), fun _ => 0, (Al.num _).mul (.x2 i), .num 0, ?_⟩
    rw [ofD (g2_x i)]; funext e; ring
lemma Al.D (h : Al F) (c : Fin 4) : Al (D c F) := by
  have G1 : Al (LCC2.D c LCC14.g1) := by obtain ⟨A, B, a, b, q⟩ := g1_D c; rw [q]; exact (a.mul .g1).add (b.mul .g2)
  have G2 : Al (LCC2.D c LCC14.g2) := by obtain ⟨A, B, a, b, q⟩ := g2_D c; rw [q]; exact (a.mul .g1).add (b.mul .g2)
  have H : ∀ {F : Event → ℝ}, ContDiff ℝ ∞ F → ∀ e, HasD c F (LCC2.D c F e) e := fun h e => .of h.contDiffAt
  induction h with
  | num q => rw [ofD fun e => HasD.const q]; exact .num 0
  | time => rw [ofD (co c 0)]; exact .num _
  | g1 => exact G1
  | g2 => exact G2
  | x1 i => rw [ofD fun e => hmul (co c i.succ e) (H g1_cd e)]; revert G1; refine Fin.cases (fun _ => ?_) (fun l _ => ?_) c
            · rw [ofD g1_t]; exact Al.of (((Al.num 2).mul ((Al.time.mul (((Al.x1 i).mul .g1).add ((Al.num (-1)).mul ((Al.x2 i).mul .g2)))).add ((Al.num 2).mul ((Al.x1 i).mul .g2)))).add (Al.g1.mul (.num _))) fun e => by ring
            · rw [ofD (g1_x l)]; exact Al.of (((Al.num (-2)).mul (((Al.x1 l).mul (.x1 i)).add ((Al.num (-1)).mul ((Al.x2 l).mul (.x2 i))))).add (Al.g1.mul (.num _))) fun e => by ring
  | x2 i => rw [ofD fun e => hmul (co c i.succ e) (H g2_cd e)]; revert G2; refine Fin.cases (fun _ => ?_) (fun l _ => ?_) c
            · rw [ofD g2_t]; exact Al.of (((Al.num 2).mul (((Al.num 2).mul (Al.time.mul ((Al.x1 i).mul .g2))).add ((Al.num (-1)).mul (((Al.x1 i).mul .g1).add ((Al.num (-1)).mul ((Al.x2 i).mul .g2)))))).add (Al.g2.mul (.num _))) fun e => by ring
            · rw [ofD (g2_x l)]; exact Al.of (((Al.num (-2)).mul (((Al.x1 l).mul (.x2 i)).add ((Al.x2 l).mul (.x1 i)))).add (Al.g2.mul (.num _))) fun e => by ring
  | add a b a' b' => rw [ofD fun e => (H a.cd e).add (H b.cd e)]; exact a'.add b'
  | mul a b a' b' => rw [ofD fun e => hmul (H a.cd e) (H b.cd e)]; exact ((a.mul b').add (b.mul a')).of fun e => by ring

/-! ### they fade as 1/r^2, evenly in time -/
lemma far_low {T : ℝ} (h : |e 0| ≤ T) : (1 + ‖place e‖ ^ 2) ^ 2 ≤ 2 * (1 + T ^ 2) * qq e := by
  have r : ‖place e‖ ^ 2 = e 1 ^ 2 + e 2 ^ 2 + e 3 ^ 2 := by rw [EuclideanSpace.norm_sq_eq, Fin.sum_univ_three]; simp only [Real.norm_eq_abs, sq_abs]; rfl
  have t2 : e 0 ^ 2 ≤ T ^ 2 := by rw [← sq_abs]; exact pow_le_pow_left₀ (abs_nonneg _) h 2
  have q0 := qq_pos e
  refine le_trans ?_ (mul_le_mul_of_nonneg_right (by linarith : 2 * (1 + e 0 ^ 2) ≤ 2 * (1 + T ^ 2)) q0.le)
  unfold qq ww; rw [r]; set R := e 1 ^ 2 + e 2 ^ 2 + e 3 ^ 2 with hR; have R0 : 0 ≤ R := by positivity
  set s := e 0 ^ 2 with hs; have s0 : 0 ≤ s := by positivity
  nlinarith [sq_nonneg (1 + R - s), sq_nonneg (R - s - 1), mul_nonneg s0 (sq_nonneg (R - s)), mul_nonneg s0 (sq_nonneg (R - s - 1)), mul_nonneg s0 R0, mul_nonneg s0 s0, mul_nonneg s0 (sq_nonneg (R - s + 1)), sq_nonneg (R + 1 - 2 * s)]
lemma g_bd {T : ℝ} (h : |e 0| ≤ T) : |g1 e| ≤ 2 * (1 + T ^ 2) / (1 + ‖place e‖ ^ 2) ∧ |g2 e| ≤ 2 * (1 + T ^ 2) / (1 + ‖place e‖ ^ 2) := by
  have q := qq_pos e; have l := far_low h
  set N := 2 * (1 + T ^ 2) with hN; have N1 : 1 ≤ N := by nlinarith [sq_nonneg T]
  have r0 : 0 < 1 + ‖place e‖ ^ 2 := by positivity
  have a : g1 e ^ 2 + g2 e ^ 2 = (qq e)⁻¹ := by unfold g1 g2; field_simp; unfold qq; ring
  have b : (qq e)⁻¹ ≤ (N / (1 + ‖place e‖ ^ 2)) ^ 2 := by
    rw [div_pow, inv_le_comm₀ q (by positivity), inv_div, div_le_iff₀ (by positivity)]
    nlinarith [mul_le_mul_of_nonneg_right N1 (mul_pos (by linarith : 0 < N) q).le]
  exact ⟨abs_le_of_sq_le_sq (by nlinarith [sq_nonneg (g2 e)]) (by positivity), abs_le_of_sq_le_sq (by nlinarith [sq_nonneg (g1 e)]) (by positivity)⟩
lemma Al.bd (h : Al F) (T : ℝ) : ∃ B, 0 ≤ B ∧ ∀ e : Event, |e 0| ≤ T → |F e| ≤ B := by
  have N0 : 0 ≤ 2 * (1 + T ^ 2) := by positivity
  have one : ∀ e : Event, 2 * (1 + T ^ 2) / (1 + ‖place e‖ ^ 2) ≤ 2 * (1 + T ^ 2) := fun e => div_le_self N0 (by nlinarith [sq_nonneg ‖place e‖])
  have two : ∀ (e : Event) (i : Fin 3), |e i.succ| * (2 * (1 + T ^ 2) / (1 + ‖place e‖ ^ 2)) ≤ 2 * (1 + T ^ 2) := fun e i => by
    have a : |e i.succ| ≤ ‖place e‖ := vabs (place e) i
    have b : |e i.succ| ≤ 1 + ‖place e‖ ^ 2 := a.trans (by nlinarith [sq_nonneg (‖place e‖ - 1)])
    rw [mul_div_assoc', div_le_iff₀ (by positivity)]; nlinarith
  induction h with
  | num c => exact ⟨|c|, abs_nonneg _, fun _ _ => le_rfl⟩
  | time => exact ⟨|T|, abs_nonneg _, fun e he => he.trans (le_abs_self T)⟩
  | g1 => exact ⟨_, N0, fun e he => (g_bd he).1.trans (one e)⟩
  | g2 => exact ⟨_, N0, fun e he => (g_bd he).2.trans (one e)⟩
  | x1 i => exact ⟨_, N0, fun e he => by rw [abs_mul]; exact (mul_le_mul_of_nonneg_left (g_bd he).1 (abs_nonneg _)).trans (two e i)⟩
  | x2 i => exact ⟨_, N0, fun e he => by rw [abs_mul]; exact (mul_le_mul_of_nonneg_left (g_bd he).2 (abs_nonneg _)).trans (two e i)⟩
  | add _ _ a b => obtain ⟨B, B0, k⟩ := a; obtain ⟨B', B0', k'⟩ := b; exact ⟨B + B', by positivity, fun e he => (abs_add_le _ _).trans (add_le_add (k e he) (k' e he))⟩
  | mul _ _ a b => obtain ⟨B, B0, k⟩ := a; obtain ⟨B', B0', k'⟩ := b; exact ⟨B * B', by positivity, fun e he => by rw [abs_mul]; exact mul_le_mul (k e he) (k' e he) (abs_nonneg _) B0⟩
lemma grad_le_sum (F : Event → ℝ) (e : Event) : ‖grad F e‖ ≤ ∑ i : Fin 3, |LCC2.D i.succ F e| := by
  refine abs_le_of_sq_le_sq' (?_ : _ ^ 2 ≤ _ ^ 2) (Finset.sum_nonneg fun i _ => abs_nonneg _) |>.2
  rw [EuclideanSpace.norm_sq_eq]; simp only [Fin.sum_univ_three, Real.norm_eq_abs]
  change |LCC2.D (0 : Fin 3).succ F e| ^ 2 + |LCC2.D (1 : Fin 3).succ F e| ^ 2 + |LCC2.D (2 : Fin 3).succ F e| ^ 2 ≤ _
  nlinarith [abs_nonneg (LCC2.D (0 : Fin 3).succ F e), abs_nonneg (LCC2.D (1 : Fin 3).succ F e), abs_nonneg (LCC2.D (2 : Fin 3).succ F e), mul_nonneg (abs_nonneg (LCC2.D (0 : Fin 3).succ F e)) (abs_nonneg (LCC2.D (1 : Fin 3).succ F e)), mul_nonneg (abs_nonneg (LCC2.D (0 : Fin 3).succ F e)) (abs_nonneg (LCC2.D (2 : Fin 3).succ F e)), mul_nonneg (abs_nonneg (LCC2.D (1 : Fin 3).succ F e)) (abs_nonneg (LCC2.D (2 : Fin 3).succ F e))]
/-- made of them, and with one of them in every term -/
def Id' (F : Event → ℝ) : Prop := ∃ A B, Al A ∧ Al B ∧ F = fun e => A e * g1 e + B e * g2 e
namespace Id'
lemma al (h : Id' F) : Al F := by obtain ⟨A, B, a, b, q⟩ := h; rw [q]; exact (a.mul .g1).add (b.mul .g2)
lemma cd (h : Id' F) : ContDiff ℝ ∞ F := h.al.cd
lemma add {F' : Event → ℝ} (h : Id' F) (h' : Id' F') : Id' fun e => F e + F' e := by
  obtain ⟨A, B, a, b, q⟩ := h; obtain ⟨A', B', a', b', q'⟩ := h'
  exact ⟨_, _, a.add a', b.add b', by rw [q, q']; funext e; ring⟩
lemma mul {F' : Event → ℝ} (h' : Al F') (h : Id' F) : Id' fun e => F' e * F e := by
  obtain ⟨A, B, a, b, q⟩ := h; exact ⟨_, _, h'.mul a, h'.mul b, by rw [q]; funext e; ring⟩
lemma one : Id' g1 := ⟨_, _, .num 1, .num 0, by funext e; ring⟩
lemma two : Id' g2 := ⟨_, _, .num 0, .num 1, by funext e; ring⟩
lemma D (h : Id' F) (c : Fin 4) : Id' (D c F) := by
  have G1 : Id' (LCC2.D c g1) := g1_D c
  have G2 : Id' (LCC2.D c g2) := g2_D c
  obtain ⟨A, B, a, b, q⟩ := h
  have H : ∀ {F : Event → ℝ}, ContDiff ℝ ∞ F → ∀ e, HasD c F (LCC2.D c F e) e := fun h e => .of h.contDiffAt
  rw [q, ofD fun e => (hmul (H a.cd e) (H g1_cd e)).add (hmul (H b.cd e) (H g2_cd e))]
  have := ((mul a G1).add (mul (a.D c) one)).add ((mul b G2).add (mul (b.D c) two))
  convert this using 2
lemma bd (h : Id' F) (T : ℝ) : ∃ B, 0 ≤ B ∧ ∀ e : Event, |e 0| ≤ T → |F e| ≤ B / (1 + ‖place e‖) ^ 2 := by
  obtain ⟨A, B, a, b, q⟩ := h
  obtain ⟨M, M0, m⟩ := a.bd T; obtain ⟨N, N0, n⟩ := b.bd T
  refine ⟨2 * ((M + N) * (2 * (1 + T ^ 2))), by positivity, fun e he => ?_⟩
  obtain ⟨u, v⟩ := g_bd he
  have r := one_far (place e)
  have c : (1 : ℝ) / (1 + ‖place e‖ ^ 2) ≤ 2 / (1 + ‖place e‖) ^ 2 := by rw [div_le_div_iff₀ (by positivity) (by positivity)]; nlinarith [sq_nonneg (1 - ‖place e‖)]
  rw [q]; refine (abs_add_le _ _).trans ?_; rw [abs_mul, abs_mul]
  calc _ ≤ M * (2 * (1 + T ^ 2) / (1 + ‖place e‖ ^ 2)) + N * (2 * (1 + T ^ 2) / (1 + ‖place e‖ ^ 2)) := add_le_add (mul_le_mul (m e he) u (abs_nonneg _) M0) (mul_le_mul (n e he) v (abs_nonneg _) N0)
    _ = (M + N) * (2 * (1 + T ^ 2)) * (1 / (1 + ‖place e‖ ^ 2)) := by ring
    _ ≤ (M + N) * (2 * (1 + T ^ 2)) * (2 / (1 + ‖place e‖) ^ 2) := mul_le_mul_of_nonneg_left c (by positivity)
    _ = _ := by ring
lemma slab {t t' : ℝ} (h : e 0 ∈ Icc t t') : |e 0| ≤ |t| + |t'| := abs_le.2 ⟨by have := neg_abs_le t; have := abs_nonneg t'; linarith [h.1], by have := le_abs_self t'; have := abs_nonneg t; linarith [h.2]⟩
lemma drops (h : Id' F) (J : Set ℝ) : Drops J F := fun t t' _ => by
  obtain ⟨B, _, b⟩ := h.bd (|t| + |t'|); exact ⟨B, fun e he => b e (slab he)⟩
lemma fades (h : Id' F) (J : Set ℝ) : Fades J F := fun t t' _ => by
  obtain ⟨B, B0, b⟩ := h.bd (|t| + |t'|)
  choose C C0 c using fun i : Fin 3 => (h.D i.succ).bd (|t| + |t'|)
  have S0 : 0 ≤ ∑ i, C i := Finset.sum_nonneg fun i _ => C0 i
  refine ⟨B + ∑ i, C i, fun e he => ?_⟩
  have r := one_far (place e); have r1 : 1 ≤ 1 + ‖place e‖ := by linarith [norm_nonneg (place e)]
  constructor
  · refine (b e (slab he)).trans ?_
    rw [div_le_div_iff₀ (by positivity) r]
    nlinarith [mul_nonneg S0 (by positivity : 0 ≤ (1 + ‖place e‖) ^ 2), mul_le_mul_of_nonneg_left r1 (mul_nonneg B0 r.le)]
  · have n := grad_le_sum F e
    refine n.trans ((Finset.sum_le_sum fun i _ => c i e (slab he)).trans ?_)
    rw [← Finset.sum_div]; exact div_le_div_of_nonneg_right (by linarith) (by positivity)
end Id'
/-- the wave equation -/
lemma g1_wave : lap g1 = D 0 (D 0 g1) := by
  funext e
  have q := (qq_pos e).ne'
  have T : HasD 0 (fun e => 2 * (e 0 * (g1 e * g1 e + -1 * (g2 e * g2 e)) + 2 * (g1 e * g2 e))) _ e := (((hmul (co 0 0 e) ((hmul (g1_t e) (g1_t e)).add ((hmul (g2_t e) (g2_t e)).cmul (-1)))).add ((hmul (g1_t e) (g2_t e)).cmul 2)).cmul 2)
  have X : ∀ i : Fin 3, HasD i.succ (fun e => -2 * (e i.succ * g1 e * g1 e + -1 * (e i.succ * g2 e * g2 e))) _ e := fun i => (((hmul (hmul (co i.succ i.succ e) (g1_x i e)) (g1_x i e)).add ((hmul (hmul (co i.succ i.succ e) (g2_x i e)) (g2_x i e)).cmul (-1))).cmul (-2))
  unfold LCC9.lap; rw [ofD g1_t, T.v, Finset.sum_congr rfl fun i _ => by rw [ofD (g1_x i), (X i).v]]
  simp only [Fin.sum_univ_three, ite_true]
  have s1 : (0 : Fin 3).succ = (1 : Fin 4) := rfl; have s2 : (1 : Fin 3).succ = (2 : Fin 4) := rfl; have s3 : (2 : Fin 3).succ = (3 : Fin 4) := rfl
  rw [s1, s2, s3]
  have a : (e 1 ^ 2 + e 2 ^ 2 + e 3 ^ 2) = ww e - 1 + e 0 ^ 2 := by unfold ww; ring
  have b1 : ww e * g1 e - 2 * e 0 * g2 e = 1 := by unfold g1 g2; field_simp; unfold qq; ring
  have b2 : ww e * g2 e + 2 * e 0 * g1 e = 0 := by unfold g1 g2; field_simp; ring
  linear_combination 8 * (g1 e ^ 3 - 3 * g1 e * g2 e ^ 2) * a + 8 * (g1 e ^ 2 - g2 e ^ 2) * b1 - 16 * g1 e * g2 e * b2
end LCC14
