import LCC11_Statement
/-! Tools: functions of the height r that are known to second order, evenly over many events at once: a + b r + c r^2 + less, with one bound for all. -/
open MeasureTheory Set Filter Topology
namespace LCC14

/-- on A: f i r = a i + b i r + c i r^2 + less, and what is left after b is at most K r^2 for |r| ≤ d, for all i with the same K and d -/
structure Two {ι : Type*} (A : Set ι) (f : ι → ℝ → ℝ) (a b c : ι → ℝ) : Prop where
  bd : ∃ K d, 0 ≤ K ∧ 0 < d ∧ d ≤ 1 ∧ ∀ i ∈ A, |a i| ≤ K ∧ |b i| ≤ K ∧ ∀ r, |r| ≤ d → |f i r - a i - b i * r| ≤ K * r ^ 2
  lim : ∀ i ∈ A, Tendsto (fun r => (f i r - a i - b i * r) / r ^ 2) (𝓝[≠] 0) (𝓝 (c i))
/-- to first order only -/
structure One {ι : Type*} (A : Set ι) (f : ι → ℝ → ℝ) (a b : ι → ℝ) : Prop where
  bd : ∃ K d, 0 ≤ K ∧ 0 < d ∧ d ≤ 1 ∧ ∀ i ∈ A, |a i| ≤ K ∧ ∀ r, |r| ≤ d → |f i r - a i| ≤ K * |r|
  lim : ∀ i ∈ A, Tendsto (fun r => (f i r - a i) / r) (𝓝[≠] 0) (𝓝 (b i))

variable {ι : Type*} {A : Set ι} {f g : ι → ℝ → ℝ} {a b c a' b' c' : ι → ℝ}

lemma Two.congr (h : Two A f a b c) {d : ℝ} (hd : 0 < d) (e : ∀ i ∈ A, ∀ r, |r| ≤ d → g i r = f i r) (ea : ∀ i ∈ A, a i = a' i) (eb : ∀ i ∈ A, b i = b' i) (ec : ∀ i ∈ A, c i = c' i) : Two A g a' b' c' := by
  obtain ⟨K, δ, K0, δ0, δ1, h1⟩ := h.bd
  refine ⟨⟨K, min δ d, K0, lt_min δ0 hd, (min_le_left _ _).trans δ1, fun i hi => ?_⟩, fun i hi => ?_⟩
  · obtain ⟨x, y, z⟩ := h1 i hi
    rw [← ea i hi, ← eb i hi]
    exact ⟨x, y, fun r hr => by rw [e i hi r (hr.trans (min_le_right _ _))]; exact z r (hr.trans (min_le_left _ _))⟩
  · rw [← ea i hi, ← eb i hi, ← ec i hi]
    refine (h.lim i hi).congr' ?_
    filter_upwards [nhdsWithin_le_nhds (Metric.closedBall_mem_nhds (0 : ℝ) hd)] with r hr
    rw [e i hi r (by simpa using hr)]
lemma Two.mono {A' : Set ι} (h : Two A f a b c) (s : A' ⊆ A) : Two A' f a b c := by
  obtain ⟨K, δ, K0, δ0, δ1, h1⟩ := h.bd
  exact ⟨⟨K, δ, K0, δ0, δ1, fun i hi => h1 i (s hi)⟩, fun i hi => h.lim i (s hi)⟩
lemma Two.const (h : ∃ K, ∀ i ∈ A, |a i| ≤ K) : Two A (fun i _ => a i) a (fun _ => 0) fun _ => 0 := by
  obtain ⟨K, hK⟩ := h
  refine ⟨⟨max K 0, 1, le_max_right _ _, one_pos, le_rfl, fun i hi => ⟨(hK i hi).trans (le_max_left _ _), by simp, fun r _ => by simp; positivity⟩⟩, fun i _ => by simp⟩
/-- b r -/
lemma Two.lin (h : ∃ K, ∀ i ∈ A, |b i| ≤ K) : Two A (fun i r => r * b i) (fun _ => 0) b fun _ => 0 := by
  obtain ⟨K, hK⟩ := h
  refine ⟨⟨max K 0, 1, le_max_right _ _, one_pos, le_rfl, fun i hi => ⟨by simp, (hK i hi).trans (le_max_left _ _), fun r _ => ?_⟩⟩, fun i _ => ?_⟩
  · rw [show r * b i - 0 - b i * r = 0 by ring]; simp; positivity
  · refine tendsto_const_nhds.congr fun r => ?_; rw [show r * b i - 0 - b i * r = 0 by ring]; simp
lemma Two.add (h : Two A f a b c) (h' : Two A g a' b' c') : Two A (fun i r => f i r + g i r) (fun i => a i + a' i) (fun i => b i + b' i) fun i => c i + c' i := by
  obtain ⟨K, δ, K0, δ0, δ1, h1⟩ := h.bd
  obtain ⟨K', δ', K0', δ0', δ1', h1'⟩ := h'.bd
  refine ⟨⟨K + K', min δ δ', by positivity, lt_min δ0 δ0', (min_le_left _ _).trans δ1, fun i hi => ?_⟩, fun i hi => ?_⟩
  · obtain ⟨x, y, z⟩ := h1 i hi; obtain ⟨x', y', z'⟩ := h1' i hi
    refine ⟨(abs_add_le _ _).trans (add_le_add x x'), (abs_add_le _ _).trans (add_le_add y y'), fun r hr => ?_⟩
    have k := (abs_add_le _ _).trans (add_le_add (z r (hr.trans (min_le_left _ _))) (z' r (hr.trans (min_le_right _ _))))
    rw [← add_mul] at k; refine le_trans (le_of_eq ?_) k; congr 1; ring
  · refine ((h.lim i hi).add (h'.lim i hi)).congr fun r => ?_; rw [← add_div]; congr 1; ring
lemma Two.cmul (h : Two A f a b c) (m : ℝ) : Two A (fun i r => m * f i r) (fun i => m * a i) (fun i => m * b i) fun i => m * c i := by
  obtain ⟨K, δ, K0, δ0, δ1, h1⟩ := h.bd
  refine ⟨⟨|m| * K, δ, by positivity, δ0, δ1, fun i hi => ?_⟩, fun i hi => ?_⟩
  · obtain ⟨x, y, z⟩ := h1 i hi
    refine ⟨by rw [abs_mul]; gcongr, by rw [abs_mul]; gcongr, fun r hr => ?_⟩
    rw [show m * f i r - m * a i - m * b i * r = m * (f i r - a i - b i * r) by ring, abs_mul, mul_assoc]; gcongr; exact z r hr
  · refine ((h.lim i hi).const_mul m).congr fun r => ?_; rw [← mul_div_assoc]; congr 1; ring
lemma Two.neg (h : Two A f a b c) : Two A (fun i r => -f i r) (fun i => -a i) (fun i => -b i) fun i => -c i :=
  (h.cmul (-1)).congr one_pos (fun _ _ _ _ => by ring) (fun _ _ => by ring) (fun _ _ => by ring) fun _ _ => by ring
lemma Two.sub (h : Two A f a b c) (h' : Two A g a' b' c') : Two A (fun i r => f i r - g i r) (fun i => a i - a' i) (fun i => b i - b' i) fun i => c i - c' i :=
  (h.add h'.neg).congr one_pos (fun _ _ _ _ => sub_eq_add_neg _ _) (fun _ _ => (sub_eq_add_neg _ _).symm) (fun _ _ => (sub_eq_add_neg _ _).symm) fun _ _ => (sub_eq_add_neg _ _).symm
lemma Two.sum {κ : Type*} (s : Finset κ) {f : κ → ι → ℝ → ℝ} {a b c : κ → ι → ℝ} (h : ∀ k ∈ s, Two A (f k) (a k) (b k) (c k)) :
    Two A (fun i r => ∑ k ∈ s, f k i r) (fun i => ∑ k ∈ s, a k i) (fun i => ∑ k ∈ s, b k i) fun i => ∑ k ∈ s, c k i := by
  classical
  induction s using Finset.induction_on with
  | empty => simpa using Two.const (A := A) (a := fun _ => 0) ⟨0, by simp⟩
  | insert k s hk ih =>
    simp only [Finset.sum_insert hk]
    exact (h k (Finset.mem_insert_self _ _)).add (ih fun j hj => h j (Finset.mem_insert_of_mem hj))
/-- how far the value is from a + b r, and from a -/
lemma Two.near (h : Two A f a b c) : ∃ K d, 0 ≤ K ∧ 0 < d ∧ d ≤ 1 ∧ ∀ i ∈ A, |a i| ≤ K ∧ |b i| ≤ K ∧ ∀ r, |r| ≤ d → |f i r - a i - b i * r| ≤ K * r ^ 2 ∧ |f i r - a i| ≤ K * |r| ∧ |f i r| ≤ K := by
  obtain ⟨K, δ, K0, δ0, δ1, h1⟩ := h.bd
  refine ⟨3 * K, δ, by positivity, δ0, δ1, fun i hi => ?_⟩
  obtain ⟨x, y, z⟩ := h1 i hi
  refine ⟨x.trans (by linarith), y.trans (by linarith), fun r hr => ?_⟩
  have r1 : |r| ≤ 1 := hr.trans δ1
  have r2 : r ^ 2 ≤ |r| := by rw [← sq_abs]; nlinarith [abs_nonneg r]
  have k := z r hr
  have q0 := sq_nonneg r
  have m : |f i r - a i| ≤ 2 * K * |r| := by
    calc _ = |(f i r - a i - b i * r) + b i * r| := by congr 1; ring
      _ ≤ K * r ^ 2 + K * |r| := (abs_add_le _ _).trans (add_le_add k (by rw [abs_mul]; gcongr))
      _ ≤ _ := by nlinarith [mul_le_mul_of_nonneg_left r2 K0]
  refine ⟨k.trans (by nlinarith), m.trans (by nlinarith [abs_nonneg r]), ?_⟩
  calc _ = |(f i r - a i) + a i| := by congr 1; ring
    _ ≤ 2 * K * |r| + K := (abs_add_le _ _).trans (add_le_add m x)
    _ ≤ _ := by nlinarith [mul_le_mul_of_nonneg_left r1 K0]
lemma Two.to (h : Two A f a b c) {i : ι} (hi : i ∈ A) : Tendsto (fun r => f i r) (𝓝 0) (𝓝 (a i)) := by
  obtain ⟨K, δ, K0, δ0, δ1, h1⟩ := h.near
  rw [tendsto_iff_norm_sub_tendsto_zero]
  refine squeeze_zero' (.of_forall fun _ => norm_nonneg _) (g := fun r => K * |r|) ?_ (by simpa using (continuous_const.mul continuous_abs).tendsto (0 : ℝ) (f := fun r : ℝ => K * |r|))
  filter_upwards [Metric.closedBall_mem_nhds (0 : ℝ) δ0] with r hr
  exact ((h1 i hi).2.2 r (by simpa using hr)).2.1
lemma Two.one (h : Two A f a b c) : One A f a b := by
  obtain ⟨K, δ, K0, δ0, δ1, h1⟩ := h.near
  refine ⟨⟨K, δ, K0, δ0, δ1, fun i hi => ⟨(h1 i hi).1, fun r hr => ((h1 i hi).2.2 r hr).2.1⟩⟩, fun i hi => ?_⟩
  have k := (h.lim i hi).mul (show Tendsto (fun r : ℝ => r) (𝓝[≠] 0) (𝓝 0) from tendsto_id.mono_left nhdsWithin_le_nhds)
  have k' := k.add_const (b i)
  rw [mul_zero, zero_add] at k'
  refine k'.congr' ?_
  filter_upwards [self_mem_nhdsWithin] with r hr
  have : r ≠ 0 := hr
  field_simp; ring
lemma Two.mul (h : Two A f a b c) (h' : Two A g a' b' c') :
    Two A (fun i r => f i r * g i r) (fun i => a i * a' i) (fun i => a i * b' i + b i * a' i) fun i => a i * c' i + b i * b' i + c i * a' i := by
  obtain ⟨K, δ, K0, δ0, δ1, h1⟩ := h.near
  obtain ⟨K', δ', K0', δ0', δ1', h1'⟩ := h'.near
  have e : ∀ i r, f i r * g i r - a i * a' i - (a i * b' i + b i * a' i) * r = (f i r - a i - b i * r) * g i r + a i * (g i r - a' i - b' i * r) + b i * r * (g i r - a' i) := fun i r => by ring
  refine ⟨⟨3 * K * K', min δ δ', by positivity, lt_min δ0 δ0', (min_le_left _ _).trans δ1, fun i hi => ?_⟩, fun i hi => ?_⟩
  · obtain ⟨x, y, z⟩ := h1 i hi; obtain ⟨x', y', z'⟩ := h1' i hi
    refine ⟨?_, ?_, fun r hr => ?_⟩
    · rw [abs_mul]; have := mul_le_mul x x' (abs_nonneg _) K0; have : 0 ≤ K * K' := by positivity
      linarith
    · refine (abs_add_le _ _).trans ?_; rw [abs_mul, abs_mul]
      have := mul_le_mul x y' (abs_nonneg _) K0; have := mul_le_mul y x' (abs_nonneg _) K0; have : 0 ≤ K * K' := by positivity
      linarith
    · obtain ⟨p1, p2, p3⟩ := z r (hr.trans (min_le_left _ _)); obtain ⟨q1, q2, q3⟩ := z' r (hr.trans (min_le_right _ _))
      have r0 := abs_nonneg r
      rw [e]; refine (abs_add_three _ _ _).trans ?_; rw [abs_mul, abs_mul, abs_mul (b i * r), abs_mul (b i)]
      have a1 := mul_le_mul p1 q3 (abs_nonneg _) (by positivity)
      have a2 := mul_le_mul x q1 (abs_nonneg _) K0
      have a3 := mul_le_mul (mul_le_mul_of_nonneg_right y r0) q2 (abs_nonneg _) (by positivity)
      have : K * |r| * (K' * |r|) = K * K' * r ^ 2 := by rw [← sq_abs r]; ring
      linarith
  · have k1 := (h.lim i hi).mul ((h'.to hi).mono_left nhdsWithin_le_nhds)
    have k2 := (h'.lim i hi).const_mul (a i)
    have k3 := (h'.one.lim i hi).const_mul (b i)
    have k := (k1.add k2).add k3
    rw [show a i * c' i + b i * b' i + c i * a' i = c i * a' i + a i * c' i + b i * b' i by ring]
    refine k.congr' ?_
    filter_upwards [self_mem_nhdsWithin] with r hr
    have : r ≠ 0 := hr
    rw [e]; field_simp
/-- r times what is known to first order -/
lemma One.lift (h : One A f a b) : Two A (fun i r => r * f i r) (fun _ => 0) a b := by
  obtain ⟨K, δ, K0, δ0, δ1, h1⟩ := h.bd
  refine ⟨⟨K, δ, K0, δ0, δ1, fun i hi => ⟨by simpa, (h1 i hi).1, fun r hr => ?_⟩⟩, fun i hi => ?_⟩
  · rw [show r * f i r - 0 - a i * r = r * (f i r - a i) by ring, abs_mul, ← sq_abs]
    calc _ ≤ |r| * (K * |r|) := mul_le_mul_of_nonneg_left ((h1 i hi).2 r hr) (abs_nonneg _)
      _ = _ := by ring
  · refine (h.lim i hi).congr' ?_
    filter_upwards [self_mem_nhdsWithin] with r hr
    have : r ≠ 0 := hr
    field_simp; ring
/-- r^2 times what tends to its value -/
lemma Two.sq (h : ∃ K d, 0 < d ∧ ∀ i ∈ A, ∀ r, |r| ≤ d → |f i r| ≤ K) (l : ∀ i ∈ A, Tendsto (fun r => f i r) (𝓝[≠] 0) (𝓝 (c i))) : Two A (fun i r => r ^ 2 * f i r) (fun _ => 0) (fun _ => 0) c := by
  obtain ⟨K, d, d0, hK⟩ := h
  refine ⟨⟨max K 0, min d 1, le_max_right _ _, lt_min d0 one_pos, min_le_right _ _, fun i hi => ⟨by simp, by simp, fun r hr => ?_⟩⟩, fun i hi => ?_⟩
  · rw [show r ^ 2 * f i r - 0 - 0 * r = r ^ 2 * f i r by ring, abs_mul, abs_of_nonneg (sq_nonneg r), mul_comm]
    exact mul_le_mul_of_nonneg_right ((hK i hi r (hr.trans (min_le_left _ _))).trans (le_max_left _ _)) (sq_nonneg _)
  · refine (l i hi).congr' ?_
    filter_upwards [self_mem_nhdsWithin] with r hr
    have : r ≠ 0 := hr
    field_simp; ring

/-- through a function F of one number, whose slope is F1 and half whose second slope is F2 at the values met -/
lemma Two.comp (h : Two A f a b c) {F : ℝ → ℝ} {F1 F2 : ι → ℝ} (hF : ∃ K δ, 0 < δ ∧ ∀ i ∈ A, |F (a i)| ≤ K ∧ |F1 i| ≤ K ∧ ∀ t, |t| ≤ δ → |F (a i + t) - F (a i) - F1 i * t| ≤ K * t ^ 2)
    (l : ∀ i ∈ A, Tendsto (fun t => (F (a i + t) - F (a i) - F1 i * t) / t ^ 2) (𝓝[≠] 0) (𝓝 (F2 i))) :
    Two A (fun i r => F (f i r)) (fun i => F (a i)) (fun i => F1 i * b i) fun i => F1 i * c i + F2 i * b i ^ 2 := by
  obtain ⟨K, δ, K0, δ0, δ1, h1⟩ := h.near
  obtain ⟨M, d, d0, h2⟩ := hF
  have e : ∀ i r, F (f i r) - F (a i) - F1 i * b i * r = (F (a i + (f i r - a i)) - F (a i) - F1 i * (f i r - a i)) + F1 i * (f i r - a i - b i * r) := fun i r => by
    rw [show a i + (f i r - a i) = f i r by ring]; ring
  have M' : ∀ i ∈ A, 0 ≤ M := fun i hi => (abs_nonneg _).trans (h2 i hi).1
  refine ⟨⟨max M 0 * (1 + K + K ^ 2), min δ (d / (K + 1)), by positivity, lt_min δ0 (by positivity), (min_le_left _ _).trans δ1, fun i hi => ?_⟩, fun i hi => ?_⟩
  · obtain ⟨x, y, z⟩ := h1 i hi; obtain ⟨x', y', z'⟩ := h2 i hi
    have m0 := M' i hi
    rw [max_eq_left m0]
    refine ⟨x'.trans (by nlinarith [mul_nonneg m0 K0, mul_nonneg m0 (sq_nonneg K)]), ?_, fun r hr => ?_⟩
    · rw [abs_mul]; have := mul_le_mul y' y (abs_nonneg _) m0; nlinarith [mul_nonneg m0 (sq_nonneg K)]
    · obtain ⟨p1, p2, -⟩ := z r (hr.trans (min_le_left _ _))
      have r1 : |r| ≤ d / (K + 1) := hr.trans (min_le_right _ _)
      have t1 : |f i r - a i| ≤ d := p2.trans (by
        calc K * |r| ≤ (K + 1) * (d / (K + 1)) := mul_le_mul (by linarith) r1 (abs_nonneg _) (by positivity)
          _ = d := by field_simp)
      have q := z' _ t1
      have q2 : (f i r - a i) ^ 2 ≤ K ^ 2 * r ^ 2 := by rw [← sq_abs, ← sq_abs r, ← mul_pow]; exact pow_le_pow_left₀ (abs_nonneg _) p2 2
      rw [e]; refine (abs_add_le _ _).trans ?_; rw [abs_mul (F1 i)]
      have a1 := mul_le_mul y' p1 (abs_nonneg _) m0
      have a2 := mul_le_mul_of_nonneg_left q2 m0
      have a3 := mul_nonneg m0 (sq_nonneg r)
      nlinarith
  · -- what is left of F, over t^2, runs into F2
    let R : ℝ → ℝ := Function.update (fun t => (F (a i + t) - F (a i) - F1 i * t) / t ^ 2) 0 (F2 i)
    have Rc : ContinuousAt R 0 := continuousAt_update_same.2 (l i hi)
    have Rt : ∀ t, F (a i + t) - F (a i) - F1 i * t = R t * t ^ 2 := fun t => by
      by_cases ht : t = 0
      · subst ht; simp
      · simp only [R, Function.update_of_ne ht]; field_simp
    have t0 : Tendsto (fun r => f i r - a i) (𝓝[≠] 0) (𝓝 0) := by simpa using ((h.to hi).sub_const (a i)).mono_left nhdsWithin_le_nhds
    have k1 : Tendsto (fun r => R (f i r - a i)) (𝓝[≠] 0) (𝓝 (F2 i)) := by
      have := Rc.tendsto.comp t0; rw [show R 0 = F2 i by simp [R]] at this; exact this
    have k2 := ((h.one.lim i hi).pow 2)
    have k := (k1.mul k2).add ((h.lim i hi).const_mul (F1 i))
    rw [show F1 i * c i + F2 i * b i ^ 2 = F2 i * b i ^ 2 + F1 i * c i by ring]
    refine k.congr' ?_
    filter_upwards [self_mem_nhdsWithin] with r hr
    have : r ≠ 0 := hr
    rw [e, Rt]; field_simp

lemma Two.inv (h : Two A f a b c) {m : ℝ} (hm : 0 < m) (ha : ∀ i ∈ A, m ≤ a i) : Two A (fun i r => (f i r)⁻¹) (fun i => (a i)⁻¹) (fun i => -(b i / a i ^ 2)) fun i => b i ^ 2 / a i ^ 3 - c i / a i ^ 2 := by
  have k := h.comp (F := fun x => x⁻¹) (F1 := fun i => -(1 / a i ^ 2)) (F2 := fun i => 1 / a i ^ 3) ?_ ?_
  · refine k.congr one_pos (fun _ _ _ _ => rfl) (fun _ _ => rfl) (fun i hi => by ring) fun i hi => by ring
  · refine ⟨1 / m + 1 / m ^ 2 + 2 / m ^ 3, m / 2, by positivity, fun i hi => ?_⟩
    have p := ha i hi; have p0 : 0 < a i := hm.trans_le p
    have i1 : 1 / a i ≤ 1 / m := one_div_le_one_div_of_le hm p
    have i2 : 1 / a i ^ 2 ≤ 1 / m ^ 2 := one_div_le_one_div_of_le (by positivity) (pow_le_pow_left₀ hm.le p 2)
    have q1 : 0 < 1 / m := by positivity
    have q2 : 0 < 1 / m ^ 2 := by positivity
    have q3 : 0 < 2 / m ^ 3 := by positivity
    refine ⟨?_, ?_, fun t ht => ?_⟩
    · rw [abs_of_pos (inv_pos.2 p0), ← one_div]; linarith
    · rw [abs_neg, abs_of_pos (by positivity)]; linarith
    · have t1 := abs_le.1 ht
      have s0 : m / 2 ≤ a i + t := by linarith
      have s1 : 0 < a i + t := by linarith
      rw [show (a i + t)⁻¹ - (a i)⁻¹ - -(1 / a i ^ 2) * t = 1 / (a i ^ 2 * (a i + t)) * t ^ 2 by field_simp; ring, abs_mul, abs_of_nonneg (sq_nonneg t), abs_of_pos (by positivity)]
      refine mul_le_mul_of_nonneg_right ?_ (sq_nonneg _)
      have : 1 / (a i ^ 2 * (a i + t)) ≤ 1 / (m ^ 2 * (m / 2)) := one_div_le_one_div_of_le (by positivity) (mul_le_mul (pow_le_pow_left₀ hm.le p 2) s0 (by positivity) (by positivity))
      have e : 1 / (m ^ 2 * (m / 2)) = 2 / m ^ 3 := by field_simp
      linarith
  · intro i hi
    have p0 : 0 < a i := hm.trans_le (ha i hi)
    have k : Tendsto (fun t => 1 / (a i ^ 2 * (a i + t))) (𝓝[≠] 0) (𝓝 (1 / (a i ^ 2 * (a i + 0)))) :=
      ((continuousAt_const.div (continuousAt_const.mul (continuousAt_const.add continuousAt_id)) (by simp; positivity)).tendsto).mono_left nhdsWithin_le_nhds
    rw [show 1 / a i ^ 3 = 1 / (a i ^ 2 * (a i + 0)) by rw [add_zero]; ring]
    refine k.congr' ?_
    filter_upwards [self_mem_nhdsWithin, nhdsWithin_le_nhds (Ioi_mem_nhds (by linarith : -a i < 0))] with t ht hs
    have t0 : t ≠ 0 := ht
    have s1 : a i + t ≠ 0 := by have : -a i < t := hs; linarith
    field_simp; ring
lemma Two.sqrt (h : Two A f a b c) {m : ℝ} (hm : 0 < m) (ha : ∀ i ∈ A, m ≤ a i) : Two A (fun i r => √(f i r)) (fun i => √(a i)) (fun i => b i / (2 * √(a i))) fun i => c i / (2 * √(a i)) - b i ^ 2 / (8 * √(a i) ^ 3) := by
  obtain ⟨K, δ, K0, δ0, δ1, h1⟩ := h.near
  have E : ∀ x t : ℝ, 0 < x → 0 ≤ x + t → √(x + t) - √x - 1 / (2 * √x) * t = -(1 / (2 * √x * (√(x + t) + √x) ^ 2)) * t ^ 2 := fun x t hx ht => by
    have s0 := Real.sqrt_pos.2 hx; have s1 := Real.sqrt_nonneg (x + t)
    have e1 := Real.sq_sqrt hx.le; have e2 := Real.sq_sqrt ht
    have et : t = √(x + t) ^ 2 - √x ^ 2 := by rw [e1, e2]; ring
    generalize √(x + t) = u at *; generalize √x = v at *; subst et
    have : u + v ≠ 0 := by positivity
    field_simp; ring
  have k := h.comp (F := fun x => √x) (F1 := fun i => 1 / (2 * √(a i))) (F2 := fun i => -(1 / (2 * √(a i) * (√(a i) + √(a i)) ^ 2))) ?_ ?_
  · refine k.congr one_pos (fun _ _ _ _ => rfl) (fun _ _ => rfl) (fun i hi => by ring) fun i hi => ?_
    have s0 := Real.sqrt_pos.2 (hm.trans_le (ha i hi)); field_simp; ring
  · have sm := Real.sqrt_pos.2 hm
    refine ⟨√K + 1 / (2 * √m) + 1 / (2 * √m ^ 3), m, hm, fun i hi => ?_⟩
    have p := ha i hi; have p0 : 0 < a i := hm.trans_le p; have s0 := Real.sqrt_pos.2 p0; have sp := Real.sqrt_le_sqrt p
    have q1 : 0 ≤ √K := Real.sqrt_nonneg _
    have q2 : 0 < 1 / (2 * √m) := by positivity
    have q3 : 0 < 1 / (2 * √m ^ 3) := by positivity
    refine ⟨?_, ?_, fun t ht => ?_⟩
    · rw [abs_of_pos s0]; have := Real.sqrt_le_sqrt ((le_abs_self _).trans (h1 i hi).1); linarith
    · rw [abs_of_pos (by positivity)]; have : 1 / (2 * √(a i)) ≤ 1 / (2 * √m) := one_div_le_one_div_of_le (by positivity) (by linarith); linarith
    · have t1 := abs_le.1 ht
      rw [E _ t p0 (by linarith), abs_mul, abs_of_nonneg (sq_nonneg t), abs_neg, abs_of_pos (by positivity)]
      refine mul_le_mul_of_nonneg_right ?_ (sq_nonneg _)
      have : 1 / (2 * √(a i) * (√(a i + t) + √(a i)) ^ 2) ≤ 1 / (2 * √m ^ 3) := by
        refine one_div_le_one_div_of_le (by positivity) ?_
        have w : √m ≤ √(a i + t) + √(a i) := sp.trans (by linarith [Real.sqrt_nonneg (a i + t)])
        calc 2 * √m ^ 3 = 2 * √m * √m ^ 2 := by ring
          _ ≤ _ := mul_le_mul (by linarith) (pow_le_pow_left₀ sm.le w 2) (by positivity) (by positivity)
      linarith
  · intro i hi
    have p0 : 0 < a i := hm.trans_le (ha i hi)
    have s0 := Real.sqrt_pos.2 p0
    have k : Tendsto (fun t => -(1 / (2 * √(a i) * (√(a i + t) + √(a i)) ^ 2))) (𝓝[≠] 0) (𝓝 (-(1 / (2 * √(a i) * (√(a i + 0) + √(a i)) ^ 2)))) := by
      refine (ContinuousAt.tendsto ?_).mono_left nhdsWithin_le_nhds
      refine (continuousAt_const.div (continuousAt_const.mul (((Real.continuous_sqrt.comp (continuous_const.add continuous_id)).continuousAt.add continuousAt_const).pow 2)) ?_).neg
      show 2 * √(a i) * (√(a i + 0) + √(a i)) ^ 2 ≠ 0; rw [add_zero]; positivity
    rw [add_zero] at k
    refine k.congr' ?_
    filter_upwards [self_mem_nhdsWithin, nhdsWithin_le_nhds (Ioi_mem_nhds (by linarith : -a i < 0))] with t ht hs
    have t0 : t ≠ 0 := ht
    have hs' : -a i < t := hs
    rw [E _ t p0 (by linarith)]; field_simp

/-- the part even in r, over 2 r^2 -/
lemma Two.even (h : Two A f a b c) {i : ι} (hi : i ∈ A) : Tendsto (fun r => ((f i r - a i) + (f i (-r) - a i)) / (2 * r ^ 2)) (𝓝[≠] 0) (𝓝 (c i)) := by
  have n : Tendsto (fun r : ℝ => -r) (𝓝[≠] 0) (𝓝[≠] 0) := by
    refine tendsto_nhdsWithin_iff.2 ⟨by simpa using (continuous_neg.tendsto (0 : ℝ)).mono_left nhdsWithin_le_nhds, ?_⟩
    filter_upwards [self_mem_nhdsWithin] with r hr; simpa using hr
  have k := ((h.lim i hi).add ((h.lim i hi).comp n)).div_const 2
  rw [show (c i + c i) / 2 = c i by ring] at k
  refine k.congr' ?_
  filter_upwards [self_mem_nhdsWithin] with r hr
  have : r ≠ 0 := hr
  simp only [Function.comp_apply]; field_simp; ring
lemma Two.even_le (h : Two A f a b c) : ∃ K d, 0 ≤ K ∧ 0 < d ∧ ∀ i ∈ A, ∀ r, |r| ≤ d → |((f i r - a i) + (f i (-r) - a i)) / (2 * r ^ 2)| ≤ K := by
  obtain ⟨K, δ, K0, δ0, δ1, h1⟩ := h.bd
  refine ⟨K, δ, K0, δ0, fun i hi r hr => ?_⟩
  by_cases r0 : r = 0
  · subst r0; simpa using K0
  have p : 0 < 2 * r ^ 2 := by positivity
  rw [abs_div, abs_of_pos p, div_le_iff₀ p, show (f i r - a i) + (f i (-r) - a i) = (f i r - a i - b i * r) + (f i (-r) - a i - b i * -r) by ring]
  have := (abs_add_le _ _).trans (add_le_add ((h1 i hi).2.2 r hr) ((h1 i hi).2.2 (-r) (by rwa [abs_neg])))
  rw [neg_sq] at this; linarith
end LCC14
