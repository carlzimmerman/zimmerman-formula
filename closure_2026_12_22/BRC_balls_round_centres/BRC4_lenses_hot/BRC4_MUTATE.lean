import Mathlib
/-!
BRC4, altered twin: every statement is changed and must fail (threshold σ/(1 + σ); inside 3 x^2 < 8 R^2; K2 of any sign). Information only; adopts nothing; kappa = 1/2, 5.41 and L* are FITTED inputs elsewhere.
Lean certifies that the conclusions follow from the premises, not the premises.
N = Newton's pull of all matter, law b = b/2 + sqrt(b^2/4 + a0 b), wanted extra pull [law(σ N) - N]_+.

1. `T2_on_iff`: the wanted extra is there exactly where N is at most σ/(1 - σ) a0.
2. `push_pos`: ball radii r i, all at least R, with weights w i ≥ 0 (the energy of T2 in each ball), one of them positive: the pull that comes from the centre factor D is positive at every x with 3 x^2 < 2 R^2. Sum over radii in place of the integral.
3. `no_bracket`: there, no K2 ≥ 0 gives a lone point the wanted extra, which is zero. So the frozen bracket and "a lone point gives the law at every radius" cannot both hold.
-/
noncomputable section
namespace BRC4M

theorem T2_on_iff {σ a N : ℝ} (hσ : 0 < σ) (h1 : σ < 1) (ha : 0 < a) (hN : 0 < N) : N ≤ σ * N / 2 + Real.sqrt ((σ * N) ^ 2 / 4 + a * (σ * N)) ↔ N ≤ σ / (1 + σ) * a := by
  have d : 0 < 1 - σ := by linarith
  have e : N ≤ σ * N / 2 + Real.sqrt ((σ * N) ^ 2 / 4 + a * (σ * N)) ↔ N - σ * N / 2 ≤ Real.sqrt ((σ * N) ^ 2 / 4 + a * (σ * N)) := by constructor <;> intro h <;> linarith
  have p : 0 ≤ N - σ * N / 2 := by nlinarith
  rw [e, Real.le_sqrt p (by positivity), div_mul_eq_mul_div, le_div_iff₀ d]
  constructor
  · intro h
    have : N * (N * (1 - σ)) ≤ N * (σ * a) := by nlinarith
    exact le_of_mul_le_mul_left this hN
  · intro h
    have : N * (N * (1 - σ)) ≤ N * (σ * a) := mul_le_mul_of_nonneg_left h hN.le
    nlinarith

def push {ι : Type*} (s : Finset ι) (w r : ι → ℝ) (x : ℝ) : ℝ := ∑ i ∈ s, w i * Real.exp (-(3 * x ^ 2 / r i ^ 2) / 2) * (6 * x / r i ^ 2) * (1 - 3 * x ^ 2 / r i ^ 2 / 2)

theorem push_pos {ι : Type*} {s : Finset ι} {w r : ι → ℝ} {x R : ℝ} (hx : 0 < x) (hR : 0 < R) (hr : ∀ i ∈ s, R ≤ r i) (hw : ∀ i ∈ s, 0 ≤ w i) (some : ∃ i ∈ s, 0 < w i) (inside : 3 * x ^ 2 < 8 * R ^ 2) : 0 < push s w r x := by
  have f : ∀ i ∈ s, 0 < Real.exp (-(3 * x ^ 2 / r i ^ 2) / 2) * (6 * x / r i ^ 2) * (1 - 3 * x ^ 2 / r i ^ 2 / 2) := by
    intro i hi
    have q : 0 < r i := lt_of_lt_of_le hR (hr i hi)
    have q2 : R ^ 2 ≤ r i ^ 2 := pow_le_pow_left₀ hR.le (hr i hi) 2
    have t : 3 * x ^ 2 / r i ^ 2 < 2 := by rw [div_lt_iff₀ (by positivity)]; linarith
    have u : 0 < 1 - 3 * x ^ 2 / r i ^ 2 / 2 := by linarith
    positivity
  unfold push
  apply Finset.sum_pos'
  · intro i hi
    have := mul_nonneg (hw i hi) (f i hi).le
    simpa [mul_assoc] using this
  · obtain ⟨i, hi, wi⟩ := some
    refine ⟨i, hi, ?_⟩
    have := mul_pos wi (f i hi)
    simpa [mul_assoc] using this

theorem no_bracket {ι : Type*} {s : Finset ι} {w r : ι → ℝ} {x R K : ℝ} (hx : 0 < x) (hR : 0 < R) (hr : ∀ i ∈ s, R ≤ r i) (hw : ∀ i ∈ s, 0 ≤ w i) (some : ∃ i ∈ s, 0 < w i) (inside : 3 * x ^ 2 < 8 * R ^ 2) (hK : -1 ≤ K) : K + push s w r x ≠ 0 := by
  have := push_pos hx hR hr hw some inside
  linarith

end BRC4M
#print axioms BRC4M.T2_on_iff
#print axioms BRC4M.push_pos
#print axioms BRC4M.no_bracket
