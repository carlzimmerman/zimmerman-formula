import LCC14_Test
/-! Place by place: around a weak galaxy the ripple's store is nearly a sum of squares. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace NNReal
namespace LCC14
open LCC1 LCC2 LCC3
open LCC9 (dir stiff door spread grad lap)
open LCC10 (Shape mix)
set_option linter.unusedSectionVars false
variable {k : ℕ}

/-! ### tools -/
/-- a product is at most a mean of squares, with any weight -/
lemma yg {x p q C : ℝ} (μ : ℝ) (h : x ^ 2 ≤ C ^ 2 * (p * q)) (hp : 0 ≤ p) (hq : 0 ≤ q) (hC : 0 ≤ C) (hμ : 0 < μ) : |x| ≤ C * ((μ * p + q / μ) / 2) := by
  have a : 0 ≤ (μ * p + q / μ) / 2 := by positivity
  refine abs_le_of_sq_le_sq (h.trans ?_) (by positivity)
  rw [mul_pow]; refine mul_le_mul_of_nonneg_left ?_ (by positivity)
  have : ((μ * p + q / μ) / 2) ^ 2 = p * q + ((μ * p - q / μ) / 2) ^ 2 := by field_simp; ring
  rw [this]; linarith [sq_nonneg ((μ * p - q / μ) / 2)]
lemma cs {ι : Type*} (s : Finset ι) (a b : ι → ℝ) : (∑ i ∈ s, a i * b i) ^ 2 ≤ (∑ i ∈ s, a i * a i) * ∑ i ∈ s, b i * b i := by
  have := Finset.sum_mul_sq_le_sq_mul_sq s a b; simpa only [sq (a _), sq (b _)] using this
lemma ss0 {ι : Type*} (s : Finset ι) (a : ι → ℝ) : 0 ≤ ∑ i ∈ s, a i * a i := Finset.sum_nonneg fun i _ => mul_self_nonneg _
lemma ss00 (a : Fin 3 → Fin 3 → ℝ) : 0 ≤ ∑ i, ∑ l, a i l * a i l := Finset.sum_nonneg fun i _ => ss0 _ _
/-- a slope, a shape, a slope -/
lemma trb (c : Fin 3 → ℝ) (s : Fin 3 → Fin 3 → ℝ) (b : Fin 3 → ℝ) {C : ℝ} (hc : ∑ i, c i * c i ≤ C) : (∑ i, ∑ l, c i * (s i l * b l)) ^ 2 ≤ C * ((∑ i, ∑ l, s i l * s i l) * ∑ l, b l * b l) := by
  have a : ∑ i, ∑ l, c i * (s i l * b l) = ∑ i, c i * ∑ l, s i l * b l := Finset.sum_congr rfl fun i _ => by rw [Finset.mul_sum]
  rw [a]
  refine (cs _ _ _).trans (mul_le_mul hc ?_ (ss0 _ _) ((ss0 _ _).trans hc))
  rw [Finset.sum_mul]; exact Finset.sum_le_sum fun i _ => by rw [← sq]; exact cs _ _ _
/-- a slope against a shape times slopes of shapes -/
lemma trb' (c : Fin 3 → ℝ) (s : Fin 3 → Fin 3 → ℝ) (d : Fin 3 → Fin 3 → Fin 3 → ℝ) {C : ℝ} (hc : ∑ i, c i * c i ≤ C) : (∑ i, c i * ∑ m, ∑ l, s m l * d i m l) ^ 2 ≤ C * ((∑ i, ∑ l, s i l * s i l) * ∑ i, ∑ m, ∑ l, d i m l * d i m l) := by
  refine (cs _ _ _).trans (mul_le_mul hc ?_ (ss0 _ _) ((ss0 _ _).trans hc))
  rw [Finset.mul_sum]; refine Finset.sum_le_sum fun i _ => ?_
  rw [← sq]
  have := cs (Finset.univ : Finset (Fin 3 × Fin 3)) (fun p => s p.1 p.2) fun p => d i p.1 p.2
  simpa only [Fintype.sum_prod_type] using this

/-! ### a weak galaxy at one place, in numbers -/
structure Wk (n f w la κ W W' P r : ℝ) (dn df v : Fin 3 → ℝ) (M : Fin k → ℝ) : Prop where
  hn : |n - 1| ≤ 1 / 1000
  hf : |f - 1| ≤ 1 / 1000
  hdn : ∑ i, dn i * dn i ≤ (w / 1000) ^ 2
  hdf : ∑ i, df i * df i ≤ (w / 1000) ^ 2
  hv : ∑ i, v i * v i ≤ 1
  hw : 0 < w
  hla : 0 ≤ la
  k0 : 0 < κ
  W0 : 0 ≤ W
  W1 : W ≤ P * W'
  hW : 0 ≤ W'
  hP : 0 ≤ P
  hr : 0 ≤ r
  hq : W' = W' / P * P
  a1 : κ * (W' * P) ≤ 402 / 10 ^ 8 * w ^ 2
  a2 : (κ * W') ^ 2 ≤ 8 / 10 ^ 6 * w ^ 2 * (κ * r)
  a3 : κ * (r * P ^ 2) ≤ 405 / 10 ^ 5 * w ^ 2
  hM : ∀ h, 0 ≤ M h
  M1 : κ * ∑ h, M h ≤ 4 / 1000 * w ^ 2
  M2 : κ * ∑ h, M h ≤ 4 * la ^ 2

namespace Wk
variable {n f w la κ W W' P r : ℝ} {dn df v : Fin 3 → ℝ} {M : Fin k → ℝ} (H : Wk n f w la κ W W' P r dn df v M)
include H
lemma nb : 999 / 1000 ≤ n ∧ n ≤ 1001 / 1000 := by have := abs_le.1 H.hn; constructor <;> linarith [this.1, this.2]
lemma fb : 999 / 1000 ≤ f ∧ f ≤ 1001 / 1000 := by have := abs_le.1 H.hf; constructor <;> linarith [this.1, this.2]
lemma n0 : 0 < n := by linarith [H.nb.1]
lemma f0 : 0 < f := by linarith [H.fb.1]
lemma fp (m : ℕ) : (999 / 1000) ^ m ≤ f ^ m ∧ f ^ m ≤ (1001 / 1000) ^ m := ⟨pow_le_pow_left₀ (by norm_num) H.fb.1 m, pow_le_pow_left₀ H.f0.le H.fb.2 m⟩
lemma p1 : 2479 / 10000 ≤ f ^ 7 / (4 * n) ∧ f ^ 7 / (4 * n) ≤ 2521 / 10000 := by
  have a := H.fp 7; have b := H.nb; have := H.n0
  constructor
  · rw [le_div_iff₀ (by positivity)]; norm_num at a ⊢; linarith [a.1, b.2]
  · rw [div_le_iff₀ (by positivity)]; norm_num at a ⊢; linarith [a.2, b.1]
lemma p2 : 496 / 1000 ≤ f ^ 5 / (2 * n) ∧ f ^ 5 / (2 * n) ≤ 5041 / 10000 := by
  have a := H.fp 5; have b := H.nb; have := H.n0
  constructor
  · rw [le_div_iff₀ (by positivity)]; norm_num at a ⊢; linarith [a.1, b.2]
  · rw [div_le_iff₀ (by positivity)]; norm_num at a ⊢; linarith [a.2, b.1]
lemma p3 : 2494 / 10000 ≤ n * f / 4 ∧ n * f / 4 ≤ 2506 / 10000 := by
  have a := H.fb; have b := H.nb; have := H.n0; have := H.f0; constructor <;> nlinarith [a.1, a.2, b.1, b.2]
lemma fn (m : ℕ) (hm : m ≤ 5) : 9940 / 10000 ≤ f ^ m * n ∧ f ^ m * n ≤ 10061 / 10000 := by
  have a := H.fp m; have b := H.nb; have := H.n0; have := H.f0
  have c : (999 / 1000 : ℝ) ^ 5 ≤ (999 / 1000) ^ m := pow_le_pow_of_le_one (by norm_num) (by norm_num) hm
  have d : (1001 / 1000 : ℝ) ^ m ≤ (1001 / 1000) ^ 5 := pow_le_pow_right₀ (by norm_num) hm
  constructor
  · calc _ ≤ (999 / 1000 : ℝ) ^ 5 * (999 / 1000) := by norm_num
      _ ≤ _ := mul_le_mul (c.trans a.1) b.1 (by norm_num) (by positivity)
  · calc _ ≤ (1001 / 1000 : ℝ) ^ 5 * (1001 / 1000) := mul_le_mul (a.2.trans d) b.2 (by positivity) (by norm_num)
      _ ≤ _ := by norm_num
lemma fm (m : ℕ) (hm : m ≤ 5) : 0 < f ^ m ∧ f ^ m ≤ 10051 / 10000 := by
  have a := H.fp m; have := H.f0
  have d : (1001 / 1000 : ℝ) ^ m ≤ (1001 / 1000) ^ 5 := pow_le_pow_right₀ (by norm_num) hm
  exact ⟨by positivity, (a.2.trans d).trans (by norm_num)⟩
lemma u1 : 0 < f⁻¹ ∧ f⁻¹ ≤ 10011 / 10000 := by
  have a := H.fb; have := H.f0; exact ⟨by positivity, by rw [inv_le_comm₀ this (by norm_num)]; norm_num; linarith [a.1]⟩
lemma u2 : 0 < (f ^ 2)⁻¹ ∧ (f ^ 2)⁻¹ ≤ 10021 / 10000 := by
  have a := H.fp 2; have := H.f0; exact ⟨by positivity, by rw [inv_le_comm₀ (by positivity) (by norm_num)]; norm_num at a ⊢; linarith [a.1]⟩
lemma u3 : 0 < n / f ^ 2 ∧ n / f ^ 2 ≤ 10031 / 10000 := by
  have a := H.fp 2; have b := H.nb; have := H.f0; have := H.n0; exact ⟨by positivity, by rw [div_le_iff₀ (by positivity)]; norm_num at a ⊢; linarith [a.1, b.2]⟩
lemma u4 : 0 < n / f ^ 3 ∧ n / f ^ 3 ≤ 10042 / 10000 := by
  have a := H.fp 3; have b := H.nb; have := H.f0; have := H.n0; exact ⟨by positivity, by rw [div_le_iff₀ (by positivity)]; norm_num at a ⊢; linarith [a.1, b.2]⟩
/-- the slopes of n f -/
lemma cc : ∑ i, (dn i * f + n * df i) * (dn i * f + n * df i) ≤ (2002 / 10 ^ 6 * w) ^ 2 := by
  have a := H.hdn; have b := H.hdf; have f2 := H.fp 2; have nn := H.nb; have := H.n0
  have n2 : n ^ 2 ≤ (1001 / 1000) ^ 2 := pow_le_pow_left₀ this.le nn.2 2
  have s : ∑ i, (dn i * f + n * df i) * (dn i * f + n * df i) ≤ 2 * f ^ 2 * (∑ i, dn i * dn i) + 2 * n ^ 2 * ∑ i, df i * df i := by
    rw [Finset.mul_sum, Finset.mul_sum, ← Finset.sum_add_distrib]; exact Finset.sum_le_sum fun i _ => by nlinarith [sq_nonneg (dn i * f - n * df i)]
  have x0 := ss0 Finset.univ dn; have y0 := ss0 Finset.univ df
  have e1 : f ^ 2 * (∑ i, dn i * dn i) ≤ (1001 / 1000) ^ 2 * (w / 1000) ^ 2 := mul_le_mul f2.2 a x0 (by positivity)
  have e2 : n ^ 2 * (∑ i, df i * df i) ≤ (1001 / 1000) ^ 2 * (w / 1000) ^ 2 := mul_le_mul n2 b y0 (by positivity)
  calc _ ≤ _ := s
    _ ≤ 4 * ((1001 / 1000) ^ 2 * (w / 1000) ^ 2) := by linarith
    _ = _ := by ring
/-- the slopes of n / f^2, turned over -/
lemma cd : ∑ i, (dn i / f ^ 2 - 2 * n * df i / f ^ 3) * (dn i / f ^ 2 - 2 * n * df i / f ^ 3) ≤ (3011 / 10 ^ 6 * w) ^ 2 := by
  have a := H.hdn; have b := H.hdf; have u := H.u2; have v := H.u4
  have x0 := ss0 Finset.univ dn; have y0 := ss0 Finset.univ df
  have s : ∑ i, (dn i / f ^ 2 - 2 * n * df i / f ^ 3) * (dn i / f ^ 2 - 2 * n * df i / f ^ 3) ≤ 3 * (f ^ 2)⁻¹ ^ 2 * (∑ i, dn i * dn i) + 6 * (n / f ^ 3) ^ 2 * ∑ i, df i * df i := by
    rw [Finset.mul_sum, Finset.mul_sum, ← Finset.sum_add_distrib]
    refine Finset.sum_le_sum fun i _ => ?_
    have e : dn i / f ^ 2 - 2 * n * df i / f ^ 3 = (f ^ 2)⁻¹ * dn i - 2 * (n / f ^ 3 * df i) := by ring
    rw [e]; nlinarith [sq_nonneg (2 * ((f ^ 2)⁻¹ * dn i) + 2 * (n / f ^ 3 * df i)), sq_nonneg ((f ^ 2)⁻¹ * dn i + n / f ^ 3 * df i)]
  have u' : (f ^ 2)⁻¹ ^ 2 ≤ (10021 / 10000) ^ 2 := pow_le_pow_left₀ u.1.le u.2 2
  have v' : (n / f ^ 3) ^ 2 ≤ (10042 / 10000) ^ 2 := pow_le_pow_left₀ v.1.le v.2 2
  have e1 : (f ^ 2)⁻¹ ^ 2 * (∑ i, dn i * dn i) ≤ (10021 / 10000) ^ 2 * (w / 1000) ^ 2 := mul_le_mul u' a x0 (by positivity)
  have e2 : (n / f ^ 3) ^ 2 * (∑ i, df i * df i) ≤ (10042 / 10000) ^ 2 * (w / 1000) ^ 2 := mul_le_mul v' b y0 (by positivity)
  calc _ ≤ _ := s
    _ ≤ 3 * ((10021 / 10000) ^ 2 * (w / 1000) ^ 2) + 6 * ((10042 / 10000) ^ 2 * (w / 1000) ^ 2) := by linarith
    _ ≤ _ := by nlinarith [sq_nonneg w]

/-! ### the terms -/
variable (s : Fin 3 → Fin 3 → ℝ) (d a z : ℝ) (y b : Fin 3 → ℝ) (X : Fin k → Fin 3 → ℝ)
lemma w2 : 0 < w ^ 2 := pow_pos H.hw 2
/-- a slope of n or f, the shape, a slope -/
lemma t1 (c : Fin 3 → ℝ) (hc : ∑ i, c i * c i ≤ (w / 1000) ^ 2) : |∑ i, ∑ l, c i * (s i l * b l)| ≤ 1 / 16000 * (w ^ 2 * ∑ i, ∑ l, s i l * s i l) + 4 / 1000 * ∑ l, b l * b l := by
  have := yg (C := 1 / 1000) (1 / 8) ((trb c s b hc).trans (le_of_eq (by ring : _ = (1 / 1000 : ℝ) ^ 2 * ((w ^ 2 * ∑ i, ∑ l, s i l * s i l) * ∑ l, b l * b l)))) (mul_nonneg H.w2.le (ss00 s)) (ss0 _ b) (by norm_num) (by norm_num)
  linarith
/-- two slopes and the shape twice -/
lemma t2 : |-8 * (∑ i, ∑ l, dn i * df l * ∑ m, s i m * s m l) + 2 * (∑ i, dn i * df i) * ∑ i, ∑ l, s i l * s i l| ≤ 1 / 10 ^ 5 * (w ^ 2 * ∑ i, ∑ l, s i l * s i l) := by
  set s2 := ∑ i, ∑ l, s i l * s i l with hs
  have s0 : 0 ≤ s2 := ss00 s
  have wp := H.hw
  have e : ∑ i, ∑ l, dn i * df l * ∑ m, s i m * s m l = ∑ m, (∑ i, dn i * s i m) * ∑ l, df l * s m l := by
    simp only [Fin.sum_univ_three]; ring
  have x1 : ∑ m, (∑ i, dn i * s i m) * (∑ i, dn i * s i m) ≤ (w / 1000) ^ 2 * s2 := by
    have : ∀ m, (∑ i, dn i * s i m) * (∑ i, dn i * s i m) ≤ (w / 1000) ^ 2 * ∑ i, s i m * s i m := fun m => by rw [← sq]; exact (cs _ _ _).trans (mul_le_mul_of_nonneg_right H.hdn (ss0 _ _))
    refine (Finset.sum_le_sum fun m _ => this m).trans (le_of_eq ?_)
    rw [← Finset.mul_sum, hs, Finset.sum_comm]
  have x2 : ∑ m, (∑ l, df l * s m l) * (∑ l, df l * s m l) ≤ (w / 1000) ^ 2 * s2 := by
    have : ∀ m, (∑ l, df l * s m l) * (∑ l, df l * s m l) ≤ (w / 1000) ^ 2 * ∑ l, s m l * s m l := fun m => by rw [← sq]; exact (cs _ _ _).trans (mul_le_mul_of_nonneg_right H.hdf (ss0 _ _))
    exact (Finset.sum_le_sum fun m _ => this m).trans (le_of_eq (by rw [← Finset.mul_sum]))
  have A : |∑ m, (∑ i, dn i * s i m) * ∑ l, df l * s m l| ≤ (w / 1000) ^ 2 * s2 := by
    refine abs_le_of_sq_le_sq ((cs _ _ _).trans ?_) (by positivity)
    rw [sq]; exact mul_le_mul x1 x2 (ss0 _ _) (by positivity)
  have B : |∑ i, dn i * df i| ≤ (w / 1000) ^ 2 := by
    refine abs_le_of_sq_le_sq ((cs _ _ _).trans ?_) (by positivity)
    rw [sq]; exact mul_le_mul H.hdn H.hdf (ss0 _ _) (by positivity)
  rw [e]
  refine (abs_add_le _ _).trans ?_
  rw [abs_mul, abs_mul, abs_mul, abs_of_nonneg s0]
  have B' : |∑ i, dn i * df i| * s2 ≤ (w / 1000) ^ 2 * s2 := mul_le_mul_of_nonneg_right B s0
  norm_num; nlinarith
/-- the slopes of n f, the shape, and its slopes -/
lemma t3 (e : Fin 3 → Fin 3 → Fin 3 → ℝ) : |∑ i, (dn i * f + n * df i) * ∑ m, ∑ l, s m l * e i m l| ≤ 2002 / 10 ^ 6 * (1 / 4 * (w ^ 2 * ∑ i, ∑ l, s i l * s i l) + ∑ i, ∑ m, ∑ l, e i m l * e i m l) := by
  have e0 : 0 ≤ ∑ i, ∑ m, ∑ l, e i m l * e i m l := Finset.sum_nonneg fun i _ => ss00 _
  have := yg (C := 2002 / 10 ^ 6) (1 / 2) ((trb' _ s e H.cc).trans (le_of_eq (by ring : _ = (2002 / 10 ^ 6 : ℝ) ^ 2 * ((w ^ 2 * ∑ i, ∑ l, s i l * s i l) * ∑ i, ∑ m, ∑ l, e i m l * e i m l)))) (mul_nonneg H.w2.le (ss00 s)) e0 (by norm_num) (by norm_num)
  linarith
/-- energy W times anything squared -/
lemma kW : κ * W ≤ 402 / 10 ^ 8 * w ^ 2 := by
  have := mul_le_mul_of_nonneg_left H.W1 H.k0.le; have := H.a1; nlinarith
lemma kW0 : 0 ≤ κ * W := mul_nonneg H.k0.le H.W0
lemma kWP0 : 0 ≤ κ * (W' * P) := mul_nonneg H.k0.le (mul_nonneg H.hW H.hP)
/-- the flux along v, twice -/
lemma s1b : (∑ i, ∑ l, s i l * (v i * v l)) ^ 2 ≤ ∑ i, ∑ l, s i l * s i l := by
  have e : ∑ i, ∑ l, s i l * (v i * v l) = ∑ i, ∑ l, v i * (s i l * v l) := Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun l _ => by ring
  rw [e]; refine (trb v s v H.hv).trans ?_
  rw [one_mul]; exact mul_le_of_le_one_right (ss00 s) H.hv
/-- the ripple across the flux and the shape -/
lemma t5 : |κ * W' * ∑ i, ∑ l, v i * (s i l * y l)| ≤ 1003 / 10 ^ 6 * (κ * (W' / P * ∑ i, y i * y i) + w ^ 2 * ∑ i, ∑ l, s i l * s i l) := by
  have q0 : 0 ≤ W' / P := div_nonneg H.hW H.hP
  have y0 := ss0 Finset.univ y
  have h : (κ * W' * ∑ i, ∑ l, v i * (s i l * y l)) ^ 2 ≤ (2006 / 10 ^ 6) ^ 2 * ((κ * (W' / P * ∑ i, y i * y i)) * (w ^ 2 * ∑ i, ∑ l, s i l * s i l)) := by
    have a : (∑ i, ∑ l, v i * (s i l * y l)) ^ 2 ≤ (∑ i, ∑ l, s i l * s i l) * ∑ i, y i * y i := (trb v s y H.hv).trans (le_of_eq (one_mul _))
    have b : (κ * W') ^ 2 = (κ * (W' / P)) * (κ * (W' * P)) := by have := H.hq; calc _ = κ * (W' / P * P) * (κ * W') := by rw [← H.hq]; ring
                                                                                    _ = _ := by ring
    rw [mul_pow, b]
    calc _ ≤ (κ * (W' / P)) * (402 / 10 ^ 8 * w ^ 2) * ((∑ i, ∑ l, s i l * s i l) * ∑ i, y i * y i) := by
          refine mul_le_mul (mul_le_mul_of_nonneg_left H.a1 (mul_nonneg H.k0.le q0)) a (sq_nonneg _) (mul_nonneg (mul_nonneg H.k0.le q0) (by have := H.w2; positivity))
      _ = 402 / 10 ^ 8 * ((κ * (W' / P * ∑ i, y i * y i)) * (w ^ 2 * ∑ i, ∑ l, s i l * s i l)) := by ring
      _ ≤ _ := mul_le_mul_of_nonneg_right (by norm_num) (mul_nonneg (mul_nonneg H.k0.le (mul_nonneg q0 y0)) (mul_nonneg H.w2.le (ss00 s)))
  have := yg 1 h (mul_nonneg H.k0.le (mul_nonneg q0 y0)) (mul_nonneg H.w2.le (ss00 s)) (by norm_num) one_pos
  exact this.trans (le_of_eq (by ring))
/-- the ripple of the flux's size and any number g -/
lemma t6 (g : ℝ) : |κ * W' * (g * z)| ≤ 1415 / 10 ^ 6 * (κ * (r * (z * z)) + w ^ 2 * (g * g)) := by
  have h : (κ * W' * (g * z)) ^ 2 ≤ (2829 / 10 ^ 6) ^ 2 * ((κ * (r * (z * z))) * (w ^ 2 * (g * g))) := by
    rw [mul_pow]
    calc _ ≤ 8 / 10 ^ 6 * w ^ 2 * (κ * r) * (g * z) ^ 2 := mul_le_mul_of_nonneg_right H.a2 (sq_nonneg _)
      _ = 8 / 10 ^ 6 * ((κ * (r * (z * z))) * (w ^ 2 * (g * g))) := by ring
      _ ≤ _ := mul_le_mul_of_nonneg_right (by norm_num) (mul_nonneg (mul_nonneg H.k0.le (mul_nonneg H.hr (mul_self_nonneg z))) (mul_nonneg H.w2.le (mul_self_nonneg g)))
  have p0 := mul_nonneg H.k0.le (mul_nonneg H.hr (mul_self_nonneg z)); have q0 := mul_nonneg H.w2.le (mul_self_nonneg g)
  have := yg 1 h p0 q0 (by norm_num) one_pos
  linarith
/-- matter's place against a slope -/
lemma mat (c : Fin 3 → ℝ) : (κ * ∑ h, M h * ∑ i, X h i * c i) ^ 2 ≤ 2 ^ 2 * ((κ * ∑ h, M h * (la ^ 2 * ∑ i, X h i * X h i)) * ∑ i, c i * c i) := by
  have k0 := H.k0.le
  have a : (∑ h, M h * ∑ i, X h i * c i) ^ 2 ≤ (∑ h, M h) * ∑ h, M h * (∑ i, X h i * c i) ^ 2 := by
    have := cs Finset.univ (fun h => √(M h)) fun h => √(M h) * ∑ i, X h i * c i
    have e1 : ∀ h, √(M h) * (√(M h) * ∑ i, X h i * c i) = M h * ∑ i, X h i * c i := fun h => by rw [← mul_assoc, Real.mul_self_sqrt (H.hM h)]
    have e2 : ∀ h, √(M h) * (∑ i, X h i * c i) * (√(M h) * ∑ i, X h i * c i) = M h * (∑ i, X h i * c i) ^ 2 := fun h => by
      calc _ = √(M h) * √(M h) * (∑ i, X h i * c i) ^ 2 := by ring
        _ = _ := by rw [Real.mul_self_sqrt (H.hM h)]
    simpa only [e1, e2, Real.mul_self_sqrt (H.hM _)] using this
  have b : ∑ h, M h * (∑ i, X h i * c i) ^ 2 ≤ (∑ h, M h * ∑ i, X h i * X h i) * ∑ i, c i * c i := by
    rw [Finset.sum_mul]; exact Finset.sum_le_sum fun h _ => by rw [mul_assoc]; exact mul_le_mul_of_nonneg_left (cs _ _ _) (H.hM h)
  have x0 : 0 ≤ ∑ h, M h * ∑ i, X h i * X h i := Finset.sum_nonneg fun h _ => mul_nonneg (H.hM h) (ss0 _ _)
  have m0 : 0 ≤ ∑ h, M h := Finset.sum_nonneg fun h _ => H.hM h
  have e : ∑ h, M h * (la ^ 2 * ∑ i, X h i * X h i) = la ^ 2 * ∑ h, M h * ∑ i, X h i * X h i := by rw [Finset.mul_sum]; exact Finset.sum_congr rfl fun h _ => by ring
  rw [mul_pow, e]
  calc _ ≤ κ ^ 2 * ((∑ h, M h) * ((∑ h, M h * ∑ i, X h i * X h i) * ∑ i, c i * c i)) := mul_le_mul_of_nonneg_left (a.trans (mul_le_mul_of_nonneg_left b m0)) (sq_nonneg _)
    _ = (κ * ∑ h, M h) * (κ * ((∑ h, M h * ∑ i, X h i * X h i) * ∑ i, c i * c i)) := by ring
    _ ≤ (4 * la ^ 2) * (κ * ((∑ h, M h * ∑ i, X h i * X h i) * ∑ i, c i * c i)) := mul_le_mul_of_nonneg_right H.M2 (mul_nonneg k0 (mul_nonneg x0 (ss0 _ _)))
    _ = _ := by ring
lemma X0 : 0 ≤ κ * ∑ h, M h * (la ^ 2 * ∑ i, X h i * X h i) := mul_nonneg H.k0.le (Finset.sum_nonneg fun h _ => mul_nonneg (H.hM h) (mul_nonneg (sq_nonneg _) (ss0 _ _)))
lemma t10 (c : Fin 3 → ℝ) : |κ * ∑ h, M h * ∑ i, X h i * c i| ≤ 1 / 4 * (κ * ∑ h, M h * (la ^ 2 * ∑ i, X h i * X h i)) + 4 * ∑ i, c i * c i := by
  have := yg (1 / 4) (H.mat X c) (H.X0 X) (ss0 _ c) (by norm_num) (by norm_num); linarith
lemma t11 (g : ℝ) {C : ℝ} (hC : 0 ≤ C) (c : Fin 3 → ℝ) (hc : ∑ i, c i * c i ≤ (C * w) ^ 2) : |κ * ∑ h, M h * ∑ i, X h i * (c i * g)| ≤ C * (κ * ∑ h, M h * (la ^ 2 * ∑ i, X h i * X h i) + w ^ 2 * (g * g)) := by
  have e : ∑ i, c i * g * (c i * g) = (∑ i, c i * c i) * (g * g) := by rw [Finset.sum_mul]; exact Finset.sum_congr rfl fun i _ => by ring
  have h : (κ * ∑ h, M h * ∑ i, X h i * (c i * g)) ^ 2 ≤ (2 * C) ^ 2 * ((κ * ∑ h, M h * (la ^ 2 * ∑ i, X h i * X h i)) * (w ^ 2 * (g * g))) := by
    refine (H.mat X fun i => c i * g).trans ?_
    rw [e]
    calc _ ≤ 2 ^ 2 * ((κ * ∑ h, M h * (la ^ 2 * ∑ i, X h i * X h i)) * ((C * w) ^ 2 * (g * g))) := by have := H.X0 X; have := mul_self_nonneg g; gcongr
      _ = _ := by ring
  have := yg 1 h (H.X0 X) (mul_nonneg H.w2.le (mul_self_nonneg g)) (by positivity) one_pos; linarith
lemma km (g g' : ℝ) : |κ * (∑ h, M h) * (g * g')| ≤ 2 / 1000 * (w ^ 2 * (g * g) + w ^ 2 * (g' * g')) := by
  have m0 : 0 ≤ κ * ∑ h, M h := mul_nonneg H.k0.le (Finset.sum_nonneg fun h _ => H.hM h)
  rw [abs_mul, abs_of_nonneg m0]
  have a : |g * g'| ≤ (g * g + g' * g') / 2 := by rw [abs_le]; constructor <;> nlinarith [sq_nonneg (g + g'), sq_nonneg (g - g')]
  have b : 0 ≤ (g * g + g' * g') / 2 := by have := mul_self_nonneg g; have := mul_self_nonneg g'; positivity
  calc _ ≤ 4 / 1000 * w ^ 2 * ((g * g + g' * g') / 2) := mul_le_mul H.M1 a (abs_nonneg _) (by have := H.w2; positivity)
    _ = _ := by ring
lemma kp (g g' : ℝ) {u : ℝ} (u0 : 0 ≤ u) (hu : κ * u ≤ 402 / 10 ^ 8 * w ^ 2) : |κ * u * (g * g')| ≤ 201 / 10 ^ 8 * (w ^ 2 * (g * g) + w ^ 2 * (g' * g')) := by
  rw [abs_mul, abs_of_nonneg (mul_nonneg H.k0.le u0)]
  have a : |g * g'| ≤ (g * g + g' * g') / 2 := by rw [abs_le]; constructor <;> nlinarith [sq_nonneg (g + g'), sq_nonneg (g - g')]
  calc _ ≤ 402 / 10 ^ 8 * w ^ 2 * ((g * g + g' * g') / 2) := mul_le_mul hu a (abs_nonneg _) (by have := H.w2; positivity)
    _ = _ := by ring
end Wk
end LCC14
