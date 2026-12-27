import LCC15_Round
/-! Sizes. A family of functions f i, i in ι, far along a filter l; e i a number for each i. `Od l e f`: f i is nowhere larger than a fixed number times |e i|. Rules, and a tactic that closes them. -/
open MeasureTheory Set Filter Topology
namespace LCC15
variable {ι α α' : Type*} {l : Filter ι} {e e' : ι → ℝ} {f g f' g' f1 f2 g1 g2 : ι → α → ℝ}

/-- nowhere larger than a fixed number times e, for i far along l -/
def Od (l : Filter ι) (e : ι → ℝ) (f : ι → α → ℝ) : Prop := ∃ C, 0 ≤ C ∧ ∀ᶠ i in l, ∀ x, |f i x| ≤ C * |e i|
/-- bounded -/
def Bd (l : Filter ι) (f : ι → α → ℝ) : Prop := ∃ C, 0 ≤ C ∧ ∀ᶠ i in l, ∀ x, |f i x| ≤ C
/-- above zero by a fixed number -/
def Lo (l : Filter ι) (f : ι → α → ℝ) : Prop := ∃ c, 0 < c ∧ ∀ᶠ i in l, ∀ x, c ≤ f i x
/-- the same for one number per i -/
def On (l : Filter ι) (e z : ι → ℝ) : Prop := ∃ C, 0 ≤ C ∧ ∀ᶠ i in l, |z i| ≤ C * |e i|

lemma On.fn {z : ι → ℝ} (h : On l e z) : Od l e fun i (_ : α) => z i := by obtain ⟨C, C0, h⟩ := h; exact ⟨C, C0, h.mono fun i hi _ => hi⟩
lemma Od.num [Nonempty α] {z : ι → ℝ} (h : Od l e fun i (_ : α) => z i) : On l e z := by obtain ⟨C, C0, h⟩ := h; exact ⟨C, C0, h.mono fun i hi => hi (Classical.arbitrary α)⟩
lemma Od.at (h : Od l e f) (X : ι → α' → α) : Od l e fun i q => f i (X i q) := by obtain ⟨C, C0, h⟩ := h; exact ⟨C, C0, h.mono fun i hi q => hi _⟩
lemma Bd.at (h : Bd l f) (X : ι → α' → α) : Bd l fun i q => f i (X i q) := by obtain ⟨C, C0, h⟩ := h; exact ⟨C, C0, h.mono fun i hi q => hi _⟩
lemma Lo.at (h : Lo l f) (X : ι → α' → α) : Lo l fun i q => f i (X i q) := by obtain ⟨C, C0, h⟩ := h; exact ⟨C, C0, h.mono fun i hi q => hi _⟩

/-! ### rules for `Od` -/
lemma Od.congr (h : Od l e f) (k : ∀ i x, f i x = g i x) : Od l e g := by rwa [show g = f from funext fun i => funext fun x => (k i x).symm]
lemma Od.zero : Od l e fun _ (_ : α) => (0 : ℝ) := ⟨0, le_rfl, .of_forall fun i _ => by simp⟩
lemma Od.add (h : Od l e f) (h' : Od l e g) : Od l e fun i x => f i x + g i x := by
  obtain ⟨C, C0, h⟩ := h; obtain ⟨C', C0', h'⟩ := h'
  refine ⟨C + C', add_nonneg C0 C0', ?_⟩
  filter_upwards [h, h'] with i a b x
  calc |f i x + g i x| ≤ |f i x| + |g i x| := abs_add_le _ _
    _ ≤ (C + C') * |e i| := by linarith [a x, b x]
lemma Od.neg (h : Od l e f) : Od l e fun i x => -f i x := by obtain ⟨C, C0, h⟩ := h; exact ⟨C, C0, by simpa only [abs_neg] using h⟩
lemma Od.sub (h : Od l e f) (h' : Od l e g) : Od l e fun i x => f i x - g i x := (h.add h'.neg).congr fun i x => by ring
lemma Od.mul (h : Od l e f) (h' : Od l e' g) : Od l (fun i => e i * e' i) fun i x => f i x * g i x := by
  obtain ⟨C, C0, h⟩ := h; obtain ⟨C', C0', h'⟩ := h'
  refine ⟨C * C', mul_nonneg C0 C0', ?_⟩
  filter_upwards [h, h'] with i a b x
  rw [abs_mul, abs_mul]
  calc |f i x| * |g i x| ≤ (C * |e i|) * (C' * |e' i|) := mul_le_mul (a x) (b x) (abs_nonneg _) (by positivity)
    _ = C * C' * (|e i| * |e' i|) := by ring
lemma Od.bd_mul (h : Bd l f) (h' : Od l e g) : Od l e fun i x => f i x * g i x := by
  obtain ⟨C, C0, h⟩ := h; obtain ⟨C', C0', h'⟩ := h'
  refine ⟨C * C', mul_nonneg C0 C0', ?_⟩
  filter_upwards [h, h'] with i a b x
  rw [abs_mul]
  calc |f i x| * |g i x| ≤ C * (C' * |e i|) := mul_le_mul (a x) (b x) (abs_nonneg _) C0
    _ = C * C' * |e i| := by ring
lemma Od.mul_bd (h : Od l e f) (h' : Bd l g) : Od l e fun i x => f i x * g i x := (Od.bd_mul h' h).congr fun _ _ => mul_comm _ _
lemma Od.trans (h : Od l e f) (k : On l e' e) : Od l e' f := by
  obtain ⟨C, C0, h⟩ := h; obtain ⟨C', C0', k⟩ := k
  refine ⟨C * C', mul_nonneg C0 C0', ?_⟩
  filter_upwards [h, k] with i a b x
  calc |f i x| ≤ C * |e i| := a x
    _ ≤ C * (C' * |e' i|) := mul_le_mul_of_nonneg_left b C0
    _ = C * C' * |e' i| := by ring
lemma Od.bd (h : Od l e f) (k : On l (fun _ => 1) e) : Bd l f := by
  obtain ⟨C, C0, h⟩ := h.trans k; exact ⟨C, C0, by simpa using h⟩
lemma Od.le {f g : ι → α → ℝ} (h : Od l e g) (k : ∀ i x, |f i x| ≤ |g i x|) : Od l e f := by obtain ⟨C, C0, h⟩ := h; exact ⟨C, C0, h.mono fun i hi x => (k i x).trans (hi x)⟩
lemma Od.fin {κ : Type*} {s : Finset κ} {f : κ → ι → α → ℝ} (h : ∀ j, Od l e (f j)) : Od l e fun i x => ∑ j ∈ s, f j i x := by
  classical
  induction s using Finset.induction_on with
  | empty => simpa using Od.zero
  | insert a s ha ih => exact ((h a).add ih).congr fun i x => by rw [Finset.sum_insert ha]

/-! ### rules for `Bd` -/
lemma Bd.const (c : ℝ) : Bd l fun _ (_ : α) => c := ⟨|c|, abs_nonneg _, .of_forall fun _ _ => le_rfl⟩
lemma Bd.congr (h : Bd l f) (k : ∀ i x, f i x = g i x) : Bd l g := by rwa [show g = f from funext fun i => funext fun x => (k i x).symm]
lemma Bd.od1 (h : Bd l f) : Od l (fun _ => 1) f := by obtain ⟨C, C0, h⟩ := h; exact ⟨C, C0, by simpa using h⟩
lemma Od.bd1 (h : Od l (fun _ => 1) f) : Bd l f := by obtain ⟨C, C0, h⟩ := h; exact ⟨C, C0, by simpa using h⟩
lemma Bd.add (h : Bd l f) (h' : Bd l g) : Bd l fun i x => f i x + g i x := (h.od1.add h'.od1).bd1
lemma Bd.neg (h : Bd l f) : Bd l fun i x => -f i x := h.od1.neg.bd1
lemma Bd.sub (h : Bd l f) (h' : Bd l g) : Bd l fun i x => f i x - g i x := (h.od1.sub h'.od1).bd1
lemma Bd.mul (h : Bd l f) (h' : Bd l g) : Bd l fun i x => f i x * g i x := (Od.bd_mul h h'.od1).bd1
lemma Bd.pow (h : Bd l f) (n : ℕ) : Bd l fun i x => f i x ^ n := by
  induction n with
  | zero => simpa using Bd.const (l := l) (α := α) 1
  | succ n ih => exact (ih.mul h).congr fun _ _ => (pow_succ _ _).symm
lemma Lo.inv (h : Lo l f) : Bd l fun i x => (f i x)⁻¹ := by
  obtain ⟨c, c0, h⟩ := h
  refine ⟨c⁻¹, by positivity, h.mono fun i hi x => ?_⟩
  rw [abs_of_nonneg (inv_nonneg.2 (c0.le.trans (hi x)))]; exact inv_anti₀ c0 (hi x)
lemma Bd.div (h : Bd l f) (h' : Lo l g) : Bd l fun i x => f i x / g i x := (h.mul h'.inv).congr fun _ _ => (div_eq_mul_inv _ _).symm
lemma Bd.exp (h : Bd l f) : Bd l fun i x => Real.exp (f i x) := by
  obtain ⟨C, C0, h⟩ := h
  exact ⟨Real.exp C, (Real.exp_pos _).le, h.mono fun i hi x => by rw [abs_of_pos (Real.exp_pos _)]; exact Real.exp_le_exp.2 ((le_abs_self _).trans (hi x))⟩
lemma Bd.abs (h : Bd l f) : Bd l fun i x => |f i x| := by obtain ⟨C, C0, h⟩ := h; exact ⟨C, C0, by simpa only [abs_abs] using h⟩
lemma Bd.le {f g : ι → α → ℝ} (h : Bd l g) (k : ∀ i x, |f i x| ≤ |g i x|) : Bd l f := by obtain ⟨C, C0, h⟩ := h; exact ⟨C, C0, h.mono fun i hi x => (k i x).trans (hi x)⟩

/-! ### rules for `Lo` -/
lemma Lo.const {c : ℝ} (h : 0 < c) : Lo l fun _ (_ : α) => c := ⟨c, h, .of_forall fun _ _ => le_rfl⟩
lemma Lo.exp (h : Bd l f) : Lo l fun i x => Real.exp (f i x) := by
  obtain ⟨C, C0, h⟩ := h
  exact ⟨Real.exp (-C), Real.exp_pos _, h.mono fun i hi x => Real.exp_le_exp.2 (neg_le_of_abs_le (hi x))⟩
lemma Lo.mul (h : Lo l f) (h' : Lo l g) : Lo l fun i x => f i x * g i x := by
  obtain ⟨c, c0, h⟩ := h; obtain ⟨c', c0', h'⟩ := h'
  refine ⟨c * c', by positivity, ?_⟩
  filter_upwards [h, h'] with i a b x
  exact mul_le_mul (a x) (b x) c0'.le (c0.le.trans (a x))
lemma Lo.pow (h : Lo l f) (n : ℕ) : Lo l fun i x => f i x ^ n := by
  induction n with
  | zero => simpa using Lo.const (l := l) (α := α) one_pos
  | succ n ih => obtain ⟨c, c0, k⟩ := ih.mul h; exact ⟨c, c0, k.mono fun i hi x => by simpa only [pow_succ] using hi x⟩
lemma Lo.pos (h : Lo l f) : ∀ᶠ i in l, ∀ x, 0 < f i x := by obtain ⟨c, c0, h⟩ := h; exact h.mono fun i hi x => c0.trans_le (hi x)

/-! ### two families that are near each other -/
/-- both bounded, and at most a fixed number times e apart -/
structure Tw (l : Filter ι) (e : ι → ℝ) (f g : ι → α → ℝ) : Prop where
  bl : Bd l f
  br : Bd l g
  d : Od l e fun i x => f i x - g i x
lemma Tw.self (h : Bd l f) : Tw l e f f := ⟨h, h, Od.zero.congr fun i x => by simp⟩
lemma Tw.const (c : ℝ) : Tw l e (fun _ (_ : α) => c) fun _ _ => c := .self (.const c)
lemma Tw.symm (h : Tw l e f g) : Tw l e g f := ⟨h.br, h.bl, h.d.neg.congr fun i x => by ring⟩
lemma Tw.at (h : Tw l e f g) (X : ι → α' → α) : Tw l e (fun i q => f i (X i q)) fun i q => g i (X i q) := ⟨h.bl.at X, h.br.at X, h.d.at X⟩
lemma Tw.trans (h : Tw l e f g) (k : On l e' e) : Tw l e' f g := ⟨h.bl, h.br, h.d.trans k⟩
lemma Tw.add (h : Tw l e f1 f2) (h' : Tw l e g1 g2) : Tw l e (fun i x => f1 i x + g1 i x) fun i x => f2 i x + g2 i x := ⟨h.bl.add h'.bl, h.br.add h'.br, (h.d.add h'.d).congr fun i x => by ring⟩
lemma Tw.sub (h : Tw l e f1 f2) (h' : Tw l e g1 g2) : Tw l e (fun i x => f1 i x - g1 i x) fun i x => f2 i x - g2 i x := ⟨h.bl.sub h'.bl, h.br.sub h'.br, (h.d.sub h'.d).congr fun i x => by ring⟩
lemma Tw.neg (h : Tw l e f1 f2) : Tw l e (fun i x => -f1 i x) fun i x => -f2 i x := ⟨h.bl.neg, h.br.neg, h.d.neg.congr fun i x => by ring⟩
lemma Tw.mul (h : Tw l e f1 f2) (h' : Tw l e g1 g2) : Tw l e (fun i x => f1 i x * g1 i x) fun i x => f2 i x * g2 i x :=
  ⟨h.bl.mul h'.bl, h.br.mul h'.br, ((h.d.mul_bd h'.bl).add (Od.bd_mul h.br h'.d)).congr fun i x => by ring⟩
lemma Tw.pow (h : Tw l e f1 f2) (n : ℕ) : Tw l e (fun i x => f1 i x ^ n) fun i x => f2 i x ^ n := by
  induction n with
  | zero => simpa using Tw.const (l := l) (α := α) (e := e) 1
  | succ n ih => have := ih.mul h; exact ⟨h.bl.pow _, h.br.pow _, this.d.congr fun i x => by rw [pow_succ, pow_succ]⟩
lemma Tw.div (h : Tw l e f1 f2) (h' : Tw l e g1 g2) (a : Lo l g1) (b : Lo l g2) : Tw l e (fun i x => f1 i x / g1 i x) fun i x => f2 i x / g2 i x := by
  refine ⟨h.bl.div a, h.br.div b, ?_⟩
  have k := ((h.d.mul_bd h'.br).sub (Od.bd_mul h.br h'.d)).mul_bd ((a.inv).mul b.inv)
  obtain ⟨C, C0, k⟩ := k
  refine ⟨C, C0, ?_⟩
  filter_upwards [k, a.pos, b.pos] with i hi pa pb x
  have := hi x
  rwa [show f1 i x / g1 i x - f2 i x / g2 i x = ((f1 i x - f2 i x) * g2 i x - f2 i x * (g1 i x - g2 i x)) * ((g1 i x)⁻¹ * (g2 i x)⁻¹) by
    have := (pa x).ne'; have := (pb x).ne'; field_simp; ring]
/-- through a function that is steep nowhere -/
lemma Tw.map (h : Tw l e f1 f2) {F : ℝ → ℝ} (H : ∀ R, ∃ L, 0 ≤ L ∧ ∀ x y : ℝ, |x| ≤ R → |y| ≤ R → |F x - F y| ≤ L * |x - y|) : Tw l e (fun i x => F (f1 i x)) fun i x => F (f2 i x) := by
  obtain ⟨C1, p1, a1⟩ := h.bl; obtain ⟨C2, p2, a2⟩ := h.br; obtain ⟨C, C0, d⟩ := h.d
  obtain ⟨L, L0, HL⟩ := H (max C1 C2)
  have big : ∀ {f : ι → α → ℝ} {C : ℝ}, C ≤ max C1 C2 → 0 ≤ C → (∀ᶠ i in l, ∀ x, |f i x| ≤ C) → Bd l fun i x => F (f i x) := fun {f} {C} hC C0 a => by
    refine ⟨|F 0| + L * C, by positivity, a.mono fun i hi x => ?_⟩
    have := HL (f i x) 0 ((hi x).trans hC) (by simpa using C0.trans hC)
    rw [sub_zero] at this
    have t := abs_sub_abs_le_abs_sub (F (f i x)) (F 0)
    have := mul_le_mul_of_nonneg_left (hi x) L0
    linarith
  refine ⟨big (le_max_left _ _) p1 a1, big (le_max_right _ _) p2 a2, L * C, by positivity, ?_⟩
  filter_upwards [a1, a2, d] with i h1 h2 h3 x
  calc _ ≤ L * |f1 i x - f2 i x| := HL _ _ ((h1 x).trans (le_max_left _ _)) ((h2 x).trans (le_max_right _ _))
    _ ≤ L * (C * |e i|) := mul_le_mul_of_nonneg_left (h3 x) L0
    _ = L * C * |e i| := by ring
lemma Tw.exp (h : Tw l e f1 f2) : Tw l e (fun i x => Real.exp (f1 i x)) fun i x => Real.exp (f2 i x) := h.map fun R => ⟨Real.exp R, (Real.exp_pos _).le, fun x y hx hy => by
  have key : ∀ x y : ℝ, |x| ≤ R → |y| ≤ R → y ≤ x → |Real.exp x - Real.exp y| ≤ Real.exp R * |x - y| := fun x y hx _ l => by
    rw [abs_of_nonneg (sub_nonneg.2 (Real.exp_le_exp.2 l)), abs_of_nonneg (sub_nonneg.2 l)]
    have a := Real.add_one_le_exp (y - x)
    have b : Real.exp y = Real.exp x * Real.exp (y - x) := by rw [← Real.exp_add]; ring_nf
    have c := Real.exp_le_exp.2 ((le_abs_self x).trans hx)
    have := Real.exp_pos x
    nlinarith [mul_le_mul_of_nonneg_left a (Real.exp_pos x).le, mul_le_mul_of_nonneg_right c (sub_nonneg.2 l)]
  rcases le_total y x with h | h
  · exact key x y hx hy h
  · rw [abs_sub_comm, abs_sub_comm x]; exact key y x hy hx h⟩

/-- closes "bounded", "above zero", "near" for what is made of families at hand -/
macro "sz" : tactic => `(tactic| repeat' first | assumption | with_reducible exact Bd.const _ | with_reducible exact Tw.const _ | with_reducible apply Bd.add | with_reducible apply Bd.sub | with_reducible apply Bd.mul | with_reducible apply Bd.neg | with_reducible apply Bd.pow | with_reducible apply Bd.div | with_reducible apply Bd.exp | with_reducible apply Bd.abs | with_reducible apply Tw.add | with_reducible apply Tw.sub | with_reducible apply Tw.mul | with_reducible apply Tw.neg | with_reducible apply Tw.pow | with_reducible apply Tw.div | with_reducible apply Tw.exp | with_reducible apply Lo.mul | with_reducible apply Lo.pow | with_reducible apply Lo.exp | (with_reducible refine Lo.const ?_; norm_num; done) | with_reducible apply Tw.self | with_reducible apply_assumption)
end LCC15
