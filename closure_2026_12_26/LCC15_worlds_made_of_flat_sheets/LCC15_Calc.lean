import LCC15_Weak
/-! Sizes summed in squares; what is small beside squares; how a small part is taken over to the other side. -/
open MeasureTheory Set Filter Topology
namespace LCC15
variable {ι : Type*} {l : Filter ι} {e e' z o : ι → ℝ} {A : ℝ} {f g q R R' : ι → ℝ → ℝ}

/-- the root of the sum of f^2 round the circle is at most a fixed number times e -/
def O2 (A : ℝ) (l : Filter ι) (e : ι → ℝ) (f : ι → ℝ → ℝ) : Prop := ∃ C, 0 ≤ C ∧ ∀ᶠ i in l, Rd A (fun x => f i x ^ 2) ≤ (C * |e i|) ^ 2

lemma O2.congr (h : O2 A l e f) (k : ∀ i x, f i x = g i x) : O2 A l e g := by rwa [show g = f from funext fun i => funext fun x => (k i x).symm]
lemma O2.trans (h : O2 A l e f) (k : On l e' e) : O2 A l e' f := by
  obtain ⟨C, C0, h⟩ := h; obtain ⟨C', C0', k⟩ := k
  refine ⟨C * C', mul_nonneg C0 C0', ?_⟩
  filter_upwards [h, k] with i a b
  refine a.trans (pow_le_pow_left₀ (by positivity) ?_ 2)
  exact (mul_le_mul_of_nonneg_left b C0).trans_eq (by ring)
lemma O2.neg (h : O2 A l e f) : O2 A l e fun i x => -f i x := by obtain ⟨C, C0, h⟩ := h; exact ⟨C, C0, by simpa only [neg_sq] using h⟩
lemma Od.o2 (hA : 0 ≤ A) (h : Od l e f) : O2 A l e f := by
  obtain ⟨C, C0, h⟩ := h
  refine ⟨√A * C, by positivity, h.mono fun i hi => ?_⟩
  have := intervalIntegral.norm_integral_le_of_norm_le_const (a := 0) (b := A) (f := fun x => f i x ^ 2) (C := (C * |e i|) ^ 2) fun x _ => by
    rw [Real.norm_eq_abs, abs_pow]; exact pow_le_pow_left₀ (abs_nonneg _) (hi x) 2
  rw [Real.norm_eq_abs, sub_zero, abs_of_nonneg hA] at this
  refine (le_abs_self _).trans (this.trans_eq ?_)
  rw [mul_assoc (√A), mul_pow (√A), Real.sq_sqrt hA]; ring
lemma O2.add (hA : 0 ≤ A) (cf : ∀ i, Continuous (f i)) (cg : ∀ i, Continuous (g i)) (h : O2 A l e f) (h' : O2 A l e g) : O2 A l e fun i x => f i x + g i x := by
  obtain ⟨C, C0, h⟩ := h; obtain ⟨C', C0', h'⟩ := h'
  refine ⟨2 * (C + C'), by positivity, ?_⟩
  filter_upwards [h, h'] with i a b
  have c1 := cf i; have c2 := cg i
  refine (Rd_mono hA (by fun_prop) (g := fun x => 2 * f i x ^ 2 + 2 * g i x ^ 2) (by fun_prop) fun x => by nlinarith [sq_nonneg (f i x - g i x)]).trans ?_
  rw [Rd_add (by fun_prop) (by fun_prop), Rd_mul, Rd_mul]
  have n := abs_nonneg (e i)
  nlinarith [mul_nonneg C0 n, mul_nonneg C0' n, mul_nonneg (mul_nonneg C0 n) (mul_nonneg C0' n)]
lemma O2.sub (hA : 0 ≤ A) (cf : ∀ i, Continuous (f i)) (cg : ∀ i, Continuous (g i)) (h : O2 A l e f) (h' : O2 A l e g) : O2 A l e fun i x => f i x - g i x :=
  (h.add hA cf (g := fun i x => -g i x) (fun i => (cg i).neg) h'.neg).congr fun _ _ => (sub_eq_add_neg _ _).symm
lemma O2.od_mul (hA : 0 ≤ A) (cf : ∀ i, Continuous (f i)) (cg : ∀ i, Continuous (g i)) (h : Od l e f) (h' : O2 A l e' g) : O2 A l (fun i => e i * e' i) fun i x => f i x * g i x := by
  obtain ⟨C, C0, h⟩ := h; obtain ⟨C', C0', h'⟩ := h'
  refine ⟨C * C', mul_nonneg C0 C0', ?_⟩
  filter_upwards [h, h'] with i a b
  have c1 := cf i; have c2 := cg i
  refine (Rd_mono hA (by fun_prop) (g := fun x => (C * |e i|) ^ 2 * g i x ^ 2) (by fun_prop) fun x => ?_).trans ?_
  · rw [mul_pow, ← sq_abs (f i x)]; exact mul_le_mul_of_nonneg_right (pow_le_pow_left₀ (abs_nonneg _) (a x) 2) (sq_nonneg _)
  · rw [Rd_mul, abs_mul]
    calc (C * |e i|) ^ 2 * Rd A (fun x => g i x ^ 2) ≤ (C * |e i|) ^ 2 * (C' * |e' i|) ^ 2 := mul_le_mul_of_nonneg_left b (sq_nonneg _)
      _ = (C * C' * (|e i| * |e' i|)) ^ 2 := by ring
lemma O2.bd_mul (hA : 0 ≤ A) (cf : ∀ i, Continuous (f i)) (cg : ∀ i, Continuous (g i)) (h : Bd l f) (h' : O2 A l e g) : O2 A l e fun i x => f i x * g i x := by
  have := O2.od_mul hA cf cg h.od1 h'; simpa only [one_mul] using this
/-- Cauchy and Schwarz -/
lemma O2.mul (hA : 0 ≤ A) (cf : ∀ i, Continuous (f i)) (cg : ∀ i, Continuous (g i)) (h : O2 A l e f) (h' : O2 A l e' g) : O1 A l (fun i => e i * e' i) fun i x => f i x * g i x := by
  obtain ⟨C, C0, h⟩ := h; obtain ⟨C', C0', h'⟩ := h'
  refine ⟨C * C', mul_nonneg C0 C0', ?_⟩
  filter_upwards [h, h'] with i a b
  have c := Rd_cs hA (cf i).abs (cg i).abs
  simp only [sq_abs, ← abs_mul] at c
  have n : 0 ≤ Rd A fun x => |f i x * g i x| := Rd_nonneg hA fun x => abs_nonneg _
  have r : Rd A (fun x => |f i x * g i x|) ^ 2 ≤ (C * C' * |e i * e' i|) ^ 2 := by
    refine c.trans ((mul_le_mul a b (Rd_nonneg hA fun x => sq_nonneg _) (sq_nonneg _)).trans_eq ?_)
    rw [abs_mul]; ring
  exact (abs_le_of_sq_le_sq' r (by positivity)).2
lemma O2.o1 (hA : 0 ≤ A) (cf : ∀ i, Continuous (f i)) (h : O2 A l e f) : O1 A l e f := by
  have := O2.mul hA (f := fun _ _ => (1 : ℝ)) (fun _ => continuous_const) cf (e := fun _ => 1) (Od.o2 hA ⟨1, zero_le_one, .of_forall fun i x => by simp⟩) h
  simpa only [one_mul] using this
lemma hn_o2 (hA : 0 ≤ A) {φ φ' : ι → ℝ → ℝ} (T : ∀ i, Tst A (φ i) (φ' i)) : O2 A l (fun i => hn A (φ i) (φ' i)) φ ∧ O2 A l (fun i => hn A (φ i) (φ' i)) φ' := by
  constructor <;> refine ⟨1, zero_le_one, .of_forall fun i => ?_⟩ <;> rw [abs_of_nonneg hn_nonneg, one_mul, hn_sq hA] <;> have := (T i).cont <;> have := (T i).c
  · exact Rd_mono hA (by fun_prop) (by fun_prop) fun x => by nlinarith [sq_nonneg (φ' i x)]
  · exact Rd_mono hA (by fun_prop) (by fun_prop) fun x => by nlinarith [sq_nonneg (φ i x)]
lemma rt_o2 (hA : 0 ≤ A) (f : ι → ℝ → ℝ) : O2 A l (fun i => √(Rd A fun x => f i x ^ 2)) f := ⟨1, zero_le_one, .of_forall fun i => by
  rw [abs_of_nonneg (Real.sqrt_nonneg _), one_mul, Real.sq_sqrt (Rd_nonneg hA fun x => sq_nonneg _)]⟩

/-! ### small beside a weight q -/
/-- everywhere at most a fixed number times o times q -/
def Dq (l : Filter ι) (o : ι → ℝ) (q R : ι → ℝ → ℝ) : Prop := ∃ C, 0 ≤ C ∧ ∀ᶠ i in l, ∀ x, |R i x| ≤ C * |o i| * q i x
lemma Dq.congr (h : Dq l o q R) (k : ∀ i x, R i x = R' i x) : Dq l o q R' := by rwa [show R' = R from funext fun i => funext fun x => (k i x).symm]
lemma Dq.neg (h : Dq l o q R) : Dq l o q fun i x => -R i x := by obtain ⟨C, C0, h⟩ := h; exact ⟨C, C0, by simpa only [abs_neg] using h⟩
lemma Dq.add (h : Dq l o q R) (h' : Dq l o q R') : Dq l o q fun i x => R i x + R' i x := by
  obtain ⟨C, C0, h⟩ := h; obtain ⟨C', C0', h'⟩ := h'
  refine ⟨C + C', add_nonneg C0 C0', ?_⟩
  filter_upwards [h, h'] with i a b x
  refine (abs_add_le _ _).trans ((add_le_add (a x) (b x)).trans_eq (by ring))
lemma Dq.sub (h : Dq l o q R) (h' : Dq l o q R') : Dq l o q fun i x => R i x - R' i x := (h.add h'.neg).congr fun i x => by ring
lemma Dq.od_mul (h : Od l e f) (h' : Dq l o q R) : Dq l (fun i => e i * o i) q fun i x => f i x * R i x := by
  obtain ⟨C, C0, h⟩ := h; obtain ⟨C', C0', h'⟩ := h'
  refine ⟨C * C', mul_nonneg C0 C0', ?_⟩
  filter_upwards [h, h'] with i a b x
  rw [abs_mul, abs_mul]
  refine (mul_le_mul (a x) (b x) (abs_nonneg _) (by positivity)).trans_eq (by ring)
lemma Dq.bd_mul (h : Bd l f) (h' : Dq l o q R) : Dq l o q fun i x => f i x * R i x := by have := Dq.od_mul h.od1 h'; simpa only [one_mul] using this
/-- times what is small -/
lemma Dq.sm_mul (h : Od l o f) (h' : Dq l (fun _ => 1) q R) : Dq l o q fun i x => f i x * R i x := by have := Dq.od_mul h h'; simpa only [mul_one] using this
lemma Dq.two (h : ∀ i x, f i x ^ 2 ≤ q i x) (h' : ∀ i x, g i x ^ 2 ≤ q i x) : Dq l (fun _ => 1) q fun i x => f i x * g i x := ⟨1, zero_le_one, .of_forall fun i x => by
  rw [abs_one, one_mul, one_mul, abs_le]; constructor <;> nlinarith [h i x, h' i x, sq_nonneg (f i x + g i x), sq_nonneg (f i x - g i x)]⟩
lemma Dq.on (hA : 0 ≤ A) (cR : ∀ i, Continuous (R i)) (cq : ∀ i, Continuous (q i)) (h : Dq l o q R) (k : On l z fun i => Rd A (q i)) : On l (fun i => o i * z i) fun i => Rd A (R i) := by
  obtain ⟨C, C0, h⟩ := h; obtain ⟨C', C0', k⟩ := k
  refine ⟨C * C', mul_nonneg C0 C0', ?_⟩
  filter_upwards [h, k] with i a b
  refine (Rd_le hA (cR i) (g := fun x => C * |o i| * q i x) ((cq i).const_mul _) a).trans ?_
  rw [Rd_mul, abs_mul]
  calc C * |o i| * Rd A (q i) ≤ C * |o i| * (C' * |z i|) := mul_le_mul_of_nonneg_left ((le_abs_self _).trans b) (by positivity)
    _ = C * C' * (|o i| * |z i|) := by ring

/-! ### the powers of e of a small number -/
section exps
variable {β : ι → ℝ → ℝ}
lemma Od.small (h : Od l o β) (ho : Tendsto o l (𝓝 0)) {c : ℝ} (hc : 0 < c) : ∀ᶠ i in l, ∀ x, |β i x| ≤ c := by
  obtain ⟨C, C0, h⟩ := h
  have t : Tendsto (fun i => C * |o i|) l (𝓝 0) := by simpa using (ho.abs).const_mul C
  filter_upwards [h, t.eventually (gt_mem_nhds hc)] with i a b x
  exact (a x).trans b.le
lemma ex2 (h : Od l o β) (ho : Tendsto o l (𝓝 0)) (hq : ∀ i x, β i x ^ 2 ≤ q i x) (a : ℝ) : Dq l (fun _ => 1) q fun i x => Real.exp (a * β i x) - 1 - a * β i x := by
  refine ⟨a ^ 2, sq_nonneg _, ?_⟩
  filter_upwards [h.small ho (c := 1 / (|a| + 1)) (by positivity)] with i s x
  have le : |a * β i x| ≤ 1 := by
    rw [abs_mul]
    have := mul_le_mul_of_nonneg_left (s x) (abs_nonneg a)
    refine this.trans ?_
    rw [mul_one_div, div_le_one (by positivity)]; linarith
  rw [abs_one, mul_one]
  refine (Real.abs_exp_sub_one_sub_id_le le).trans ?_
  rw [mul_pow]; exact mul_le_mul_of_nonneg_left (hq i x) (sq_nonneg a)
lemma ex3 (h : Od l o β) (ho : Tendsto o l (𝓝 0)) (hq : ∀ i x, β i x ^ 2 ≤ q i x) (a : ℝ) : Dq l o q fun i x => Real.exp (a * β i x) - 1 - a * β i x - (a * β i x) ^ 2 / 2 := by
  obtain ⟨C, C0, hC⟩ := id h
  refine ⟨|a| ^ 3 * C, by positivity, ?_⟩
  filter_upwards [h.small ho (c := 1 / (|a| + 1)) (by positivity), hC] with i s b x
  have le : |a * β i x| ≤ 1 := by
    rw [abs_mul]
    have := mul_le_mul_of_nonneg_left (s x) (abs_nonneg a)
    refine this.trans ?_
    rw [mul_one_div, div_le_one (by positivity)]; linarith
  have k := Real.exp_bound le (n := 3) (by norm_num)
  simp only [Finset.sum_range_succ, Finset.sum_range_zero, Nat.factorial] at k
  norm_num at k
  have e1 : Real.exp (a * β i x) - 1 - a * β i x - (a * β i x) ^ 2 / 2 = Real.exp (a * β i x) - (1 + a * β i x + (a * β i x) ^ 2 / 2) := by ring
  rw [e1]
  refine k.trans ?_
  have q1 : (|a| * |β i x|) ^ 3 = |a| ^ 3 * (|β i x| * β i x ^ 2) := by rw [mul_pow, pow_succ (|β i x|), sq_abs]; ring
  have n3 : 0 ≤ |a| ^ 3 := by positivity
  have t : |β i x| * β i x ^ 2 ≤ C * |o i| * q i x := mul_le_mul (b x) (hq i x) (sq_nonneg _) (by positivity)
  have t0 : 0 ≤ |β i x| * β i x ^ 2 := by positivity
  rw [q1]
  calc |a| ^ 3 * (|β i x| * β i x ^ 2) * (2 / 9) ≤ |a| ^ 3 * (|β i x| * β i x ^ 2) := by nlinarith [mul_nonneg n3 t0]
    _ ≤ |a| ^ 3 * (C * |o i| * q i x) := mul_le_mul_of_nonneg_left t n3
    _ = |a| ^ 3 * C * |o i| * q i x := by ring
end exps

/-- a square at most what is of first order in it, and a small part of itself -/
lemma absorb {ν σ T : ι → ℝ} (ν0 : ∀ i, 0 ≤ ν i) (σ0 : ∀ i, 0 ≤ σ i) (ho : Tendsto o l (𝓝 0)) {c0 : ℝ} (hc : 0 < c0) (h : ∀ᶠ i in l, c0 * ν i ^ 2 ≤ T i)
    (k : On l (fun i => ν i * σ i + σ i * σ i + |o i| * (ν i * ν i)) T) : On l σ ν := by
  obtain ⟨C, C0, k⟩ := k
  have t : Tendsto (fun i => C * |o i|) l (𝓝 0) := by simpa using (ho.abs).const_mul C
  refine ⟨2 * C / c0 + 2, by positivity, ?_⟩
  filter_upwards [h, k, t.eventually (gt_mem_nhds (show 0 < c0 / 4 by positivity))] with i a b s
  have n := ν0 i; have m := σ0 i
  rw [abs_of_nonneg n, abs_of_nonneg m]
  rw [abs_of_nonneg (show 0 ≤ ν i * σ i + σ i * σ i + |o i| * (ν i * ν i) by positivity)] at b
  have a' := a.trans ((le_abs_self _).trans b)
  have s' := mul_le_mul_of_nonneg_right s.le (mul_nonneg n n)
  -- 3/4 c0 v^2 ≤ C v s + C s^2
  have key : 3 / 4 * c0 * ν i ^ 2 ≤ C * (ν i * σ i) + C * (σ i * σ i) := by nlinarith
  by_contra lt; push Not at lt
  have e1 : (2 * C / c0 + 2) * σ i * c0 = 2 * C * σ i + 2 * c0 * σ i := by field_simp
  have l1 : 2 * C * σ i + 2 * c0 * σ i ≤ ν i * c0 := by rw [← e1]; exact mul_le_mul_of_nonneg_right lt.le hc.le
  have l2 : σ i ≤ ν i := by nlinarith [mul_nonneg C0 m]
  have l3 : C * σ i ≤ c0 * ν i / 2 - c0 * σ i := by linarith
  have pos : 0 < ν i := by
    rcases n.lt_or_eq with h | h
    · exact h
    · rw [← h] at lt; nlinarith [mul_nonneg (show 0 ≤ 2 * C / c0 + 2 by positivity) m]
  nlinarith [mul_le_mul_of_nonneg_right l3 n, mul_le_mul_of_nonneg_right l3 m, mul_nonneg hc.le (mul_nonneg n m), mul_nonneg hc.le (mul_nonneg m m), mul_pos hc (mul_pos pos pos)]
end LCC15
