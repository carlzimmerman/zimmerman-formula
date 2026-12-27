import Mathlib
/-! Sums once round a circle of length A: how they add, slopes sum to nothing, sizes of tests, what is small against every test is small. Nothing of physics in here. -/
open MeasureTheory Set Filter Topology intervalIntegral
namespace LCC15

/-- the sum once round -/
noncomputable def Rd (A : ℝ) (f : ℝ → ℝ) : ℝ := ∫ x in (0 : ℝ)..A, f x

/-- a test on the circle, with its slope -/
structure Tst (A : ℝ) (φ φ' : ℝ → ℝ) : Prop where
  d : ∀ x, HasDerivAt φ (φ' x) x
  c : Continuous φ'
  p : Function.Periodic φ A

/-- M bounds the test, and its slope summed -/
def Sz (A : ℝ) (φ φ' : ℝ → ℝ) (M : ℝ) : Prop := (∀ x, |φ x| ≤ M) ∧ Rd A (fun x => |φ' x|) ≤ M

section rd
variable {A : ℝ} {f g : ℝ → ℝ}
lemma ii (hf : Continuous f) (a b : ℝ) : IntervalIntegrable f volume a b := hf.intervalIntegrable a b
lemma Rd_add (hf : Continuous f) (hg : Continuous g) : Rd A (fun x => f x + g x) = Rd A f + Rd A g := intervalIntegral.integral_add (ii hf _ _) (ii hg _ _)
lemma Rd_sub (hf : Continuous f) (hg : Continuous g) : Rd A (fun x => f x - g x) = Rd A f - Rd A g := intervalIntegral.integral_sub (ii hf _ _) (ii hg _ _)
lemma Rd_mul (c : ℝ) (f : ℝ → ℝ) : Rd A (fun x => c * f x) = c * Rd A f := intervalIntegral.integral_const_mul c f
lemma Rd_neg (f : ℝ → ℝ) : Rd A (fun x => -f x) = -Rd A f := intervalIntegral.integral_neg
lemma Rd_congr (h : ∀ x, f x = g x) : Rd A f = Rd A g := by rw [funext h]
lemma Rd_const (c : ℝ) : Rd A (fun _ => c) = A * c := by simp [Rd]
lemma Rd_mono (hA : 0 ≤ A) (hf : Continuous f) (hg : Continuous g) (h : ∀ x, f x ≤ g x) : Rd A f ≤ Rd A g := intervalIntegral.integral_mono hA (ii hf _ _) (ii hg _ _) h
lemma Rd_nonneg (hA : 0 ≤ A) (h : ∀ x, 0 ≤ f x) : 0 ≤ Rd A f := intervalIntegral.integral_nonneg hA fun x _ => h x
lemma Rd_abs (hA : 0 ≤ A) (f : ℝ → ℝ) : |Rd A f| ≤ Rd A fun x => |f x| := intervalIntegral.abs_integral_le_integral_abs hA
/-- a bound at every place bounds the sum -/
lemma Rd_le (hA : 0 ≤ A) (hf : Continuous f) (hg : Continuous g) (h : ∀ x, |f x| ≤ g x) : |Rd A f| ≤ Rd A g := (Rd_abs hA f).trans (Rd_mono hA hf.abs hg h)
/-- slopes sum to nothing round the circle -/
lemma Rd_slope {φ φ' : ℝ → ℝ} (h : Tst A φ φ') : Rd A φ' = 0 := by
  rw [Rd, intervalIntegral.integral_eq_sub_of_hasDerivAt (fun x _ => h.d x) (ii h.c _ _)]
  have := h.p 0; rw [zero_add] at this; rw [this, sub_self]
/-- the sum may start anywhere -/
lemma Rd_shift (hp : Function.Periodic f A) (t : ℝ) : Rd A (fun x => f (x + t)) = Rd A f := by
  rw [Rd, intervalIntegral.integral_comp_add_right (fun x => f x) t, zero_add, add_comm A t, hp.intervalIntegral_add_eq t 0, zero_add]; rfl
end rd

namespace Tst
variable {A : ℝ} {φ φ' ψ ψ' : ℝ → ℝ}
lemma cont (h : Tst A φ φ') : Continuous φ := continuous_iff_continuousAt.2 fun x => (h.d x).continuousAt
/-- the slope goes round too -/
lemma p' (h : Tst A φ φ') : Function.Periodic φ' A := fun x => by
  have a := (h.d (x + A)).comp_add_const x A
  rw [show (fun x => φ (x + A)) = φ from funext h.p] at a
  exact a.unique (h.d x)
lemma const (c : ℝ) : Tst A (fun _ => c) fun _ => 0 := ⟨fun x => hasDerivAt_const x c, continuous_const, fun _ => rfl⟩
lemma add (h : Tst A φ φ') (h' : Tst A ψ ψ') : Tst A (fun x => φ x + ψ x) fun x => φ' x + ψ' x := ⟨fun x => (h.d x).add (h'.d x), h.c.add h'.c, fun x => by simp only [h.p x, h'.p x]⟩
lemma sub (h : Tst A φ φ') (h' : Tst A ψ ψ') : Tst A (fun x => φ x - ψ x) fun x => φ' x - ψ' x := ⟨fun x => (h.d x).sub (h'.d x), h.c.sub h'.c, fun x => by simp only [h.p x, h'.p x]⟩
lemma neg (h : Tst A φ φ') : Tst A (fun x => -φ x) fun x => -φ' x := ⟨fun x => (h.d x).neg, h.c.neg, fun x => by simp only [h.p x]⟩
lemma smul (c : ℝ) (h : Tst A φ φ') : Tst A (fun x => c * φ x) fun x => c * φ' x := ⟨fun x => (h.d x).const_mul c, h.c.const_mul c, fun x => by simp only [h.p x]⟩
lemma mul (h : Tst A φ φ') (h' : Tst A ψ ψ') : Tst A (fun x => φ x * ψ x) fun x => φ' x * ψ x + φ x * ψ' x :=
  ⟨fun x => (h.d x).mul (h'.d x), (h.c.mul h'.cont).add (h.cont.mul h'.c), fun x => by simp only [h.p x, h'.p x]⟩
lemma div (h : Tst A φ φ') (h' : Tst A ψ ψ') (z : ∀ x, ψ x ≠ 0) : Tst A (fun x => φ x / ψ x) fun x => (φ' x * ψ x - φ x * ψ' x) / ψ x ^ 2 :=
  ⟨fun x => (h.d x).div (h'.d x) (z x), ((h.c.mul h'.cont).sub (h.cont.mul h'.c)).div (h'.cont.pow 2) fun x => pow_ne_zero 2 (z x), fun x => by simp only [h.p x, h'.p x]⟩
lemma exp (h : Tst A φ φ') : Tst A (fun x => Real.exp (φ x)) fun x => Real.exp (φ x) * φ' x := ⟨fun x => (h.d x).exp, h.cont.rexp.mul h.c, fun x => by simp only [h.p x]⟩
lemma congr' (h : Tst A φ φ') (e : ∀ x, ψ' x = φ' x) : Tst A φ ψ' := by rwa [show ψ' = φ' from funext e]
end Tst

/-- summed by parts -/
lemma Rd_parts {A : ℝ} {φ φ' ψ ψ' : ℝ → ℝ} (h : Tst A φ φ') (h' : Tst A ψ ψ') : Rd A (fun x => φ' x * ψ x) = -Rd A fun x => φ x * ψ' x := by
  have := Rd_slope (h.mul h'); rw [Rd_add (f := fun x => φ' x * ψ x) (g := fun x => φ x * ψ' x) (h.c.mul h'.cont) (h.cont.mul h'.c)] at this; linarith

/-- Cauchy and Schwarz -/
lemma Rd_cs {A : ℝ} (hA : 0 ≤ A) {f g : ℝ → ℝ} (hf : Continuous f) (hg : Continuous g) : Rd A (fun x => f x * g x) ^ 2 ≤ Rd A (fun x => f x ^ 2) * Rd A fun x => g x ^ 2 := by
  have q : ∀ t : ℝ, 0 ≤ Rd A (fun x => g x ^ 2) * (t * t) + 2 * Rd A (fun x => f x * g x) * t + Rd A fun x => f x ^ 2 := fun t => by
    have a : 0 ≤ Rd A fun x => (f x + t * g x) ^ 2 := Rd_nonneg hA fun x => sq_nonneg _
    have b : Rd A (fun x => (f x + t * g x) ^ 2) = Rd A (fun x => f x ^ 2) + (2 * t * Rd A (fun x => f x * g x) + t * t * Rd A fun x => g x ^ 2) := by
      rw [← Rd_mul, ← Rd_mul, ← Rd_add (by fun_prop) (by fun_prop), ← Rd_add (by fun_prop) (by fun_prop)]
      exact Rd_congr fun x => by ring
    rw [b] at a; linarith
  have := discrim_le_zero q
  unfold discrim at this; nlinarith

/-- summed sizes against summed squares -/
lemma Rd_abs_sq {A : ℝ} (hA : 0 ≤ A) {f : ℝ → ℝ} (hf : Continuous f) : Rd A (fun x => |f x|) ^ 2 ≤ A * Rd A fun x => f x ^ 2 := by
  have := Rd_cs hA (f := fun _ => 1) (g := fun x => |f x|) continuous_const hf.abs
  simp only [one_mul, one_pow, sq_abs, Rd_const, mul_one] at this; exact this

/-- the size of a test by the sum of squares of itself and its slope -/
noncomputable def hn (A : ℝ) (φ φ' : ℝ → ℝ) : ℝ := √(Rd A fun x => φ x ^ 2 + φ' x ^ 2)
lemma hn_nonneg {A : ℝ} {φ φ' : ℝ → ℝ} : 0 ≤ hn A φ φ' := Real.sqrt_nonneg _
lemma hn_sq {A : ℝ} (hA : 0 ≤ A) {φ φ' : ℝ → ℝ} : hn A φ φ' ^ 2 = Rd A fun x => φ x ^ 2 + φ' x ^ 2 := Real.sq_sqrt (Rd_nonneg hA fun x => by positivity)

section sup
variable {A : ℝ} {φ φ' : ℝ → ℝ}
/-- how far apart the values of a test can be -/
lemma osc (h : Tst A φ φ') {x y : ℝ} (hx : x ∈ Icc 0 A) (hy : y ∈ Icc 0 A) : |φ x - φ y| ≤ Rd A fun x => |φ' x| := by
  wlog l : y ≤ x generalizing x y
  · rw [abs_sub_comm]; exact this hy hx (le_of_not_ge l)
  rw [← intervalIntegral.integral_eq_sub_of_hasDerivAt (fun x _ => h.d x) (ii h.c _ _)]
  refine (intervalIntegral.abs_integral_le_integral_abs l).trans ?_
  exact intervalIntegral.integral_mono_interval hy.1 l hx.2 (.of_forall fun x => abs_nonneg _) (ii h.c.abs _ _)
/-- every place has its like in the box -/
lemma inbox (hA : 0 < A) (hp : Function.Periodic φ A) (x : ℝ) : ∃ y ∈ Icc 0 A, φ x = φ y := by
  obtain ⟨y, hy, e⟩ := hp.exists_mem_Ico₀ hA x; exact ⟨y, ⟨hy.1, hy.2.le⟩, e⟩
lemma osc' (hA : 0 < A) (h : Tst A φ φ') (x y : ℝ) : |φ x - φ y| ≤ Rd A fun x => |φ' x| := by
  obtain ⟨x', hx, ex⟩ := inbox hA h.p x; obtain ⟨y', hy, ey⟩ := inbox hA h.p y
  rw [ex, ey]; exact osc h hx hy
/-- the largest value by the mean and the slope -/
lemma sup_mean (hA : 0 < A) (h : Tst A φ φ') (x : ℝ) : A * |φ x| ≤ Rd A (fun x => |φ x|) + A * Rd A fun x => |φ' x| := by
  have : Rd A (fun _ => |φ x|) ≤ Rd A fun y => |φ y| + Rd A fun x => |φ' x| := Rd_mono hA.le continuous_const (h.cont.abs.add continuous_const) fun y => by
    have := osc' hA h x y; have := abs_sub_abs_le_abs_sub (φ x) (φ y); linarith
  rw [Rd_add h.cont.abs continuous_const, Rd_const, Rd_const] at this; exact this
/-- a number of the box alone: a test is nowhere larger than it times its size -/
noncomputable def big (A : ℝ) : ℝ := (√A + A * √A) / A + √A
lemma big_pos (hA : 0 < A) : 0 < big A := by unfold big; positivity
lemma l1_hn (hA : 0 ≤ A) {f : ℝ → ℝ} (hf : Continuous f) (hφ : Continuous φ) (hφ' : Continuous φ') (l : ∀ x, f x ^ 2 ≤ φ x ^ 2 + φ' x ^ 2) : Rd A (fun x => |f x|) ≤ √A * hn A φ φ' := by
  rw [hn, ← Real.sqrt_mul hA]
  refine Real.le_sqrt_of_sq_le ((Rd_abs_sq hA hf).trans (mul_le_mul_of_nonneg_left (Rd_mono hA (by fun_prop) (by fun_prop) l) hA))
lemma sz_hn (hA : 0 < A) (h : Tst A φ φ') : Sz A φ φ' (big A * hn A φ φ') := by
  have a := l1_hn hA.le h.cont h.cont h.c fun x => by nlinarith [sq_nonneg (φ' x)]
  have b := l1_hn hA.le h.c h.cont h.c fun x => by nlinarith [sq_nonneg (φ x)]
  have n := hn_nonneg (A := A) (φ := φ) (φ' := φ')
  have s := Real.sqrt_nonneg A
  constructor
  · intro x
    have c := sup_mean hA h x
    have d : |φ x| ≤ (√A + A * √A) / A * hn A φ φ' := by
      rw [div_mul_eq_mul_div, le_div_iff₀ hA]; nlinarith [mul_le_mul_of_nonneg_left b hA.le]
    unfold big; nlinarith [mul_nonneg s n]
  · unfold big; have : 0 ≤ (√A + A * √A) / A * hn A φ φ' := by positivity
    nlinarith
end sup
end LCC15
