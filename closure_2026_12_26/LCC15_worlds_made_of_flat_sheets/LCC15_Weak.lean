import LCC15_Test
/-! Families of numbers read of tests: at most a fixed number times e times the size of the test. Sums round the circle of what is small. -/
open MeasureTheory Set Filter Topology
namespace LCC15
variable {ι α : Type*} {l : Filter ι} {e e' z : ι → ℝ} {A : ℝ} {k : ℕ}

/-! ### one number per i -/
lemma On.zero : On l e fun _ => 0 := ⟨0, le_rfl, .of_forall fun i => by simp⟩
lemma On.congr {f g : ι → ℝ} (h : On l e f) (k : ∀ i, f i = g i) : On l e g := by rwa [show g = f from funext fun i => (k i).symm]
lemma On.add {f g : ι → ℝ} (h : On l e f) (h' : On l e g) : On l e fun i => f i + g i := (h.fn.add h'.fn).num (α := Unit)
lemma On.sub {f g : ι → ℝ} (h : On l e f) (h' : On l e g) : On l e fun i => f i - g i := (h.fn.sub h'.fn).num (α := Unit)
lemma On.neg {f : ι → ℝ} (h : On l e f) : On l e fun i => -f i := h.fn.neg.num (α := Unit)
lemma On.mul {f g : ι → ℝ} (h : On l e f) (h' : On l e' g) : On l (fun i => e i * e' i) fun i => f i * g i := (h.fn.mul h'.fn).num (α := Unit)
lemma On.bd_mul {f g : ι → ℝ} (h : On l (fun _ => 1) f) (h' : On l e g) : On l e fun i => f i * g i := (Od.bd_mul (h.fn.bd1) h'.fn).num (α := Unit)
lemma On.cmul {f : ι → ℝ} (c : ℝ) (h : On l e f) : On l e fun i => c * f i := (Od.bd_mul (.const c) h.fn).num (α := Unit)
lemma On.trans {f : ι → ℝ} (h : On l e f) (k : On l e' e) : On l e' f := (h.fn.trans k).num (α := Unit)
lemma On.self (e : ι → ℝ) : On l e e := ⟨1, zero_le_one, .of_forall fun i => by rw [one_mul]⟩
lemma On.le {f : ι → ℝ} (h : ∀ i, |f i| ≤ |e i|) : On l e f := ⟨1, zero_le_one, .of_forall fun i => by rw [one_mul]; exact h i⟩
lemma On.fin {κ : Type*} {s : Finset κ} {f : κ → ι → ℝ} (h : ∀ j, On l e (f j)) : On l e fun i => ∑ j ∈ s, f j i := (Od.fin fun j => (h j).fn).num (α := Unit)
/-- smaller scales -/
lemma On.left {f g : ι → ℝ} (hf : ∀ i, 0 ≤ f i) (hg : ∀ i, 0 ≤ g i) : On l (fun i => f i + g i) f := .le fun i => by rw [abs_of_nonneg (hf i), abs_of_nonneg (add_nonneg (hf i) (hg i))]; linarith [hg i]
lemma On.right {f g : ι → ℝ} (hf : ∀ i, 0 ≤ f i) (hg : ∀ i, 0 ≤ g i) : On l (fun i => f i + g i) g := .le fun i => by rw [abs_of_nonneg (hg i), abs_of_nonneg (add_nonneg (hf i) (hg i))]; linarith [hf i]

/-! ### summed sizes -/
/-- the sum of |f| round the circle is at most a fixed number times e -/
def O1 (A : ℝ) (l : Filter ι) (e : ι → ℝ) (f : ι → ℝ → ℝ) : Prop := ∃ C, 0 ≤ C ∧ ∀ᶠ i in l, Rd A (fun x => |f i x|) ≤ C * |e i|
variable {f g : ι → ℝ → ℝ}
lemma Od.o1 (hA : 0 ≤ A) (h : Od l e f) : O1 A l e f := by
  obtain ⟨C, C0, h⟩ := h
  refine ⟨A * C, by positivity, h.mono fun i hi => ?_⟩
  have := intervalIntegral.norm_integral_le_of_norm_le_const (a := 0) (b := A) (f := fun x => |f i x|) (C := C * |e i|) fun x _ => by rw [Real.norm_eq_abs, abs_abs]; exact hi x
  rw [Real.norm_eq_abs, sub_zero, abs_of_nonneg hA] at this
  exact (le_abs_self _).trans (this.trans_eq (by ring))
lemma O1.on (hA : 0 ≤ A) (h : O1 A l e f) : On l e fun i => Rd A (f i) := by obtain ⟨C, C0, h⟩ := h; exact ⟨C, C0, h.mono fun i hi => (Rd_abs hA _).trans hi⟩
lemma O1.trans (h : O1 A l e f) (k : On l e' e) : O1 A l e' f := by
  obtain ⟨C, C0, h⟩ := h; obtain ⟨C', C0', k⟩ := k
  refine ⟨C * C', mul_nonneg C0 C0', ?_⟩
  filter_upwards [h, k] with i a b
  exact a.trans ((mul_le_mul_of_nonneg_left b C0).trans_eq (by ring))
lemma O1.congr (h : O1 A l e f) (k : ∀ i x, f i x = g i x) : O1 A l e g := by rwa [show g = f from funext fun i => funext fun x => (k i x).symm]
lemma O1.add (hA : 0 ≤ A) (cf : ∀ i, Continuous (f i)) (cg : ∀ i, Continuous (g i)) (h : O1 A l e f) (h' : O1 A l e g) : O1 A l e fun i x => f i x + g i x := by
  obtain ⟨C, C0, h⟩ := h; obtain ⟨C', C0', h'⟩ := h'
  refine ⟨C + C', add_nonneg C0 C0', ?_⟩
  filter_upwards [h, h'] with i a b
  have c1 := cf i; have c2 := cg i
  refine (Rd_mono hA (by fun_prop) (g := fun x => |f i x| + |g i x|) (by fun_prop) fun x => abs_add_le _ _).trans ?_
  rw [Rd_add (cf i).abs (cg i).abs]; linarith
lemma O1.od_mul (hA : 0 ≤ A) (cf : ∀ i, Continuous (f i)) (cg : ∀ i, Continuous (g i)) (h : Od l e f) (h' : O1 A l e' g) : O1 A l (fun i => e i * e' i) fun i x => f i x * g i x := by
  obtain ⟨C, C0, h⟩ := h; obtain ⟨C', C0', h'⟩ := h'
  refine ⟨C * C', mul_nonneg C0 C0', ?_⟩
  filter_upwards [h, h'] with i a b
  have c1 := cf i; have c2 := cg i
  refine (Rd_mono hA (by fun_prop) (g := fun x => C * |e i| * |g i x|) (by fun_prop) fun x => ?_).trans ?_
  · rw [abs_mul]; exact mul_le_mul_of_nonneg_right (a x) (abs_nonneg _)
  · rw [Rd_mul, abs_mul]
    calc C * |e i| * Rd A (fun x => |g i x|) ≤ C * |e i| * (C' * |e' i|) := mul_le_mul_of_nonneg_left b (by positivity)
      _ = C * C' * (|e i| * |e' i|) := by ring
lemma O1.bd_mul (hA : 0 ≤ A) (cf : ∀ i, Continuous (f i)) (cg : ∀ i, Continuous (g i)) (h : Bd l f) (h' : O1 A l e g) : O1 A l e fun i x => f i x * g i x := by
  have := O1.od_mul hA cf cg h.od1 h'; simpa only [one_mul] using this
lemma O1.neg (h : O1 A l e f) : O1 A l e fun i x => -f i x := by obtain ⟨C, C0, h⟩ := h; exact ⟨C, C0, by simpa only [abs_neg] using h⟩

/-- the size of a test, and what it bounds -/
lemma hn_od (hA : 0 < A) {φ φ' : ι → ℝ → ℝ} (T : ∀ i, Tst A (φ i) (φ' i)) : Od l (fun i => hn A (φ i) (φ' i)) φ := ⟨big A, (big_pos hA).le, .of_forall fun i x => by rw [abs_of_nonneg hn_nonneg]; exact (sz_hn hA (T i)).1 x⟩
lemma hn_o1 (hA : 0 < A) {φ φ' : ι → ℝ → ℝ} (T : ∀ i, Tst A (φ i) (φ' i)) : O1 A l (fun i => hn A (φ i) (φ' i)) φ' := ⟨big A, (big_pos hA).le, .of_forall fun i => by rw [abs_of_nonneg hn_nonneg]; exact (sz_hn hA (T i)).2⟩
/-- the root of a sum of squares bounds the sum -/
lemma sq_o1 (hA : 0 ≤ A) {f : ι → ℝ → ℝ} (hf : ∀ i, Continuous (f i)) : O1 A l (fun i => √(Rd A fun x => f i x ^ 2)) f := ⟨√A, Real.sqrt_nonneg _, .of_forall fun i => by
  rw [abs_of_nonneg (Real.sqrt_nonneg _), ← Real.sqrt_mul hA]; exact Real.le_sqrt_of_sq_le (Rd_abs_sq hA (hf i))⟩

/-! ### read of every test -/
/-- a number per test, at most a fixed number times e times the size of the test -/
def Wk (A : ℝ) (l : Filter ι) (e : ι → ℝ) (L : ι → (ℝ → ℝ) → (ℝ → ℝ) → ℝ) : Prop := ∃ C, 0 ≤ C ∧ ∀ᶠ i in l, ∀ φ φ' M, Tst A φ φ' → Sz A φ φ' M → |L i φ φ'| ≤ C * |e i| * M
variable {L L' : ι → (ℝ → ℝ) → (ℝ → ℝ) → ℝ}
lemma Sz.nonneg {φ φ' : ℝ → ℝ} {M : ℝ} (h : Sz A φ φ' M) : 0 ≤ M := (abs_nonneg _).trans (h.1 0)
lemma Wk.add (h : Wk A l e L) (h' : Wk A l e L') : Wk A l e fun i φ φ' => L i φ φ' + L' i φ φ' := by
  obtain ⟨C, C0, h⟩ := h; obtain ⟨C', C0', h'⟩ := h'
  refine ⟨C + C', add_nonneg C0 C0', ?_⟩
  filter_upwards [h, h'] with i a b φ φ' M T S
  have := a φ φ' M T S; have := b φ φ' M T S
  calc _ ≤ |L i φ φ'| + |L' i φ φ'| := abs_add_le _ _
    _ ≤ (C + C') * |e i| * M := by linarith
lemma Wk.neg (h : Wk A l e L) : Wk A l e fun i φ φ' => -L i φ φ' := by obtain ⟨C, C0, h⟩ := h; exact ⟨C, C0, by simpa only [abs_neg] using h⟩
lemma Wk.congr (h : Wk A l e L) (k : ∀ i φ φ', Tst A φ φ' → L i φ φ' = L' i φ φ') : Wk A l e L' := by
  obtain ⟨C, C0, h⟩ := h; exact ⟨C, C0, h.mono fun i hi φ φ' M T S => by rw [← k i φ φ' T]; exact hi φ φ' M T S⟩
lemma Wk.sub (h : Wk A l e L) (h' : Wk A l e L') : Wk A l e fun i φ φ' => L i φ φ' - L' i φ φ' := (h.add h'.neg).congr fun i φ φ' _ => by ring
lemma Wk.trans (h : Wk A l e L) (k : On l e' e) : Wk A l e' L := by
  obtain ⟨C, C0, h⟩ := h; obtain ⟨C', C0', k⟩ := k
  refine ⟨C * C', mul_nonneg C0 C0', ?_⟩
  filter_upwards [h, k] with i a b φ φ' M T S
  refine (a φ φ' M T S).trans (mul_le_mul_of_nonneg_right ?_ S.nonneg)
  exact (mul_le_mul_of_nonneg_left b C0).trans_eq (by ring)
lemma Wk.zero (h : ∀ i φ φ', Tst A φ φ' → L i φ φ' = 0) : Wk A l e L := ⟨0, le_rfl, .of_forall fun i φ φ' M T _ => by rw [h i φ φ' T]; simp⟩
/-- of a family of tests -/
lemma Wk.at (h : Wk A l e L) {φ φ' : ι → ℝ → ℝ} (T : ∀ i, Tst A (φ i) (φ' i)) (a : Od l z φ) (b : O1 A l z φ') : On l (fun i => e i * z i) fun i => L i (φ i) (φ' i) := by
  obtain ⟨C, C0, h⟩ := h; obtain ⟨C1, p1, a⟩ := a; obtain ⟨C2, p2, b⟩ := b
  refine ⟨C * (C1 + C2), by positivity, ?_⟩
  filter_upwards [h, a, b] with i h a b
  have n := abs_nonneg (z i)
  refine (h _ _ ((C1 + C2) * |z i|) (T i) ⟨fun x => (a x).trans ?_, b.trans ?_⟩).trans_eq (by rw [abs_mul]; ring)
  · nlinarith [mul_nonneg p2 n]
  · nlinarith [mul_nonneg p1 n]
/-- what a slice reads is small when its weights are -/
lemma Wk.lin (hA : 0 ≤ A) {F G : ι → ℝ → ℝ} (cF : ∀ i, Continuous (F i)) (cG : ∀ i, Continuous (G i)) (hF : O1 A l e F) (hG : Od l e G) : Wk A l e fun i φ φ' => Lin A (F i) (G i) φ φ' := by
  obtain ⟨C, C0, hF⟩ := hF; obtain ⟨C', C0', hG⟩ := hG
  refine ⟨C + C', by positivity, ?_⟩
  filter_upwards [hF, hG] with i a b φ φ' M T S
  have cφ := T.cont; have c1 := T.c; have := cF i; have := cG i
  refine (Rd_le hA (by fun_prop) (g := fun x => |F i x| * M + C' * |e i| * |φ' x|) (by fun_prop) fun x => ?_).trans ?_
  · refine (abs_add_le _ _).trans (add_le_add ?_ ?_)
    · rw [abs_mul]; exact mul_le_mul_of_nonneg_left (S.1 x) (abs_nonneg _)
    · rw [abs_mul]; exact mul_le_mul_of_nonneg_right (b x) (abs_nonneg _)
  · rw [Rd_add (by fun_prop) (by fun_prop), Rd_mul, show (fun x => |F i x| * M) = fun x => M * |F i x| from funext fun x => mul_comm _ _, Rd_mul]
    have m0 := S.nonneg
    have h1 := mul_le_mul_of_nonneg_left a m0
    have h2 := mul_le_mul_of_nonneg_left S.2 (show 0 ≤ C' * |e i| by positivity)
    linarith
variable {m : Fin k → ℝ → ℝ}
/-- the bits that count: kind and number, where the weight is not zero -/
abbrev Bit (m : Fin k → ℝ → ℝ) := {p : Fin k × ℝ // m p.1 p.2 ≠ 0}
lemma Mat_le (hA : 0 ≤ A) (m0 : ∀ j q, 0 ≤ m j q) (mc : ∀ j, Continuous (m j)) {R X : Fin k → ℝ → ℝ} {φ : ℝ → ℝ} {C M : ℝ} (hR : ∀ p : Bit m, |R p.1.1 p.1.2| ≤ C) (C0 : 0 ≤ C) (hφ : ∀ x, |φ x| ≤ M) :
    |Mat A m R X φ| ≤ (∑ j, Rd A (m j)) * (C * M) := by
  have M0 : 0 ≤ M := (abs_nonneg _).trans (hφ 0)
  unfold Mat
  refine (Finset.abs_sum_le_sum_abs _ _).trans ?_
  rw [Finset.sum_mul]
  refine Finset.sum_le_sum fun j _ => ?_
  have := mc j
  rw [mul_comm (Rd A (m j)), ← Rd_mul]
  have key : ∀ q, ‖m j q * R j q * φ (X j q)‖ ≤ C * M * m j q := by
    intro q
    rw [Real.norm_eq_abs, abs_mul, abs_mul, abs_of_nonneg (m0 j q)]
    by_cases h : m j q = 0
    · simp [h]
    · calc m j q * |R j q| * |φ (X j q)| ≤ m j q * C * M := mul_le_mul (mul_le_mul_of_nonneg_left (hR ⟨(j, q), h⟩) (m0 j q)) (hφ _) (abs_nonneg _) (mul_nonneg (m0 j q) C0)
        _ = C * M * m j q := by ring
  exact intervalIntegral.norm_integral_le_of_norm_le hA (.of_forall fun q _ => key q) (ii (by fun_prop) _ _)
lemma Wk.mat (hA : 0 ≤ A) (m0 : ∀ j q, 0 ≤ m j q) (mc : ∀ j, Continuous (m j)) {R X : ι → Fin k → ℝ → ℝ} (hR : Od l e fun i (p : Bit m) => R i p.1.1 p.1.2) : Wk A l e fun i φ _ => Mat A m (R i) (X i) φ := by
  obtain ⟨C, C0, hR⟩ := hR
  have s0 : 0 ≤ ∑ j, Rd A (m j) := Finset.sum_nonneg fun j _ => Rd_nonneg hA (m0 j)
  refine ⟨(∑ j, Rd A (m j)) * C, by positivity, hR.mono fun i hi φ φ' M _ S => (Mat_le hA m0 mc hi (by positivity) S.1).trans_eq (by ring)⟩
/-- places near each other -/
lemma Wk.move (hA : 0 ≤ A) (m0 : ∀ j q, 0 ≤ m j q) (mc : ∀ j, Continuous (m j)) {R X1 X2 : ι → Fin k → ℝ → ℝ} (cR : ∀ i j, Continuous (R i j)) (c1 : ∀ i j, Continuous (X1 i j)) (c2 : ∀ i j, Continuous (X2 i j))
    (hR : Bd l fun i (p : Bit m) => R i p.1.1 p.1.2) (hX : Od l e fun i (p : Bit m) => X2 i p.1.1 p.1.2 - X1 i p.1.1 p.1.2)
    (dens : ∃ C, 0 ≤ C ∧ ∀ᶠ i in l, ∀ φ φ', Tst A φ φ' → (∀ x, 0 ≤ φ x) → ∑ j, Rd A (fun q => m j q * φ (X1 i j q)) ≤ C * Rd A φ) :
    Wk A l e fun i φ _ => Mat A m (R i) (X2 i) φ - Mat A m (R i) (X1 i) φ := by
  obtain ⟨C, C0, hR⟩ := hR; obtain ⟨C', C0', hX⟩ := hX; obtain ⟨D, D0, dens⟩ := dens
  refine ⟨C * (2 * C' * D), by positivity, ?_⟩
  filter_upwards [hR, hX, dens] with i a b d φ φ' M T S
  have cφ := T.cont
  have t := transport hA m0 mc (c1 i) (c2 i) (s := C' * |e i|) (by positivity) (fun j q h => b ⟨(j, q), h⟩) d T
  have s : |Mat A m (R i) (X2 i) φ - Mat A m (R i) (X1 i) φ| ≤ C * ∑ j, Rd A fun q => m j q * |φ (X2 i j q) - φ (X1 i j q)| := by
    unfold Mat
    rw [← Finset.sum_sub_distrib, Finset.mul_sum]
    refine (Finset.abs_sum_le_sum_abs _ _).trans (Finset.sum_le_sum fun j _ => ?_)
    have := mc j; have := cR i j; have := c1 i j; have := c2 i j
    rw [← Rd_sub (by fun_prop) (by fun_prop), ← Rd_mul]
    refine Rd_le hA (by fun_prop) (by fun_prop) fun q => ?_
    by_cases h : m j q = 0
    · simp [h]
    · rw [← mul_sub, abs_mul, abs_mul, abs_of_nonneg (m0 j q)]
      have := mul_le_mul_of_nonneg_right (a ⟨(j, q), h⟩) (mul_nonneg (m0 j q) (abs_nonneg (φ (X2 i j q) - φ (X1 i j q))))
      linarith
  have m1 := S.2
  calc _ ≤ C * (2 * (C' * |e i|) * D * Rd A fun x => |φ' x|) := s.trans (mul_le_mul_of_nonneg_left t C0)
    _ ≤ C * (2 * (C' * |e i|) * D * M) := by gcongr
    _ = C * (2 * C' * D) * |e i| * M := by ring
/-- WHAT IS SMALL AGAINST THE SLOPE OF EVERY TEST is one number per i, nearly -/
lemma Wk.osc (hA : 0 < A) {ρ : ι → ℝ → ℝ} (hc : ∀ i, Continuous (ρ i)) (hp : ∀ i, Function.Periodic (ρ i) A) (h : Wk A l e fun i _ φ' => Rd A fun x => ρ i x * φ' x) : Od l e fun i (p : ℝ × ℝ) => ρ i p.1 - ρ i p.2 := by
  obtain ⟨C, C0, h⟩ := h
  exact ⟨2 * C, by positivity, h.mono fun i hi p => (osc_weak hA (hc i) (hp i) (fun φ φ' T S => hi φ φ' 2 T S) p.1 p.2).trans_eq (by ring)⟩
end LCC15
