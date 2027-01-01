import Mathlib

/-!
# RFF1: a moving front across a fold of the cold streams, under the action on record

Algebra and finite sums only. Information only; adopts nothing; moves no gate word.
What is covered: the discrete form of charge conservation through any front (T1a, T1b, T1c); the discrete maximum
principle of the even clock's equation at a maximum (T2a, T2b); a stream's clock rate below one where the clock runs
slow (T3); the jump conditions at a fold with a pressureless standing state (T4a, T4b); the mass shell when a change
of state at fixed pi shifts the momentum along the clock's normal (T5); a front behind the fold, where two streams
run against each other (T6).
What is not covered: the derivation of the field equations from the action, Stokes' theorem in curved space-time,
the existence of solutions, the numbers of the programs.
-/

open Finset

namespace RFF1

/-- T1a. Flux form: the charge of a run of cells changes by what enters at its first face minus what leaves at its
last. With no flux through either face (both faces ride on uncrossed flow lines), it does not change at all. -/
theorem T1a (F : ℕ → ℝ) (n : ℕ) : ∑ i ∈ range n, (F i - F (i + 1)) = F 0 - F n :=
  Finset.sum_range_sub' F n

theorem T1b (m F : ℕ → ℝ) (n : ℕ) (h0 : F 0 = 0) (hn : F n = 0) :
    ∑ i ∈ range n, (m i + (F i - F (i + 1))) = ∑ i ∈ range n, m i := by
  rw [Finset.sum_add_distrib, T1a, h0, hn]; ring

/-- T1c. A front that changes the state of charges and keeps each charge's m keeps the charge of every region. -/
theorem T1c {ι : Type*} (s : Finset ι) (m m' : ι → ℝ) (h : ∀ i ∈ s, m' i = m i) :
    ∑ i ∈ s, m' i = ∑ i ∈ s, m i :=
  Finset.sum_congr rfl h

/-- T2a. The even clock's equation on a grid, -(N_l - 2N + N_r)/h^2 + Q N = C, at a point where N is largest.
If the source Q is at least its background value C > 0 there, then N <= 1 there. -/
theorem T2a (Nl N Nr Q C h2 : ℝ) (hC : 0 < C) (hQ : C ≤ Q) (hl : Nl ≤ N) (hr : Nr ≤ N) (hh : 0 < h2)
    (heq : (2 * N - Nl - Nr) + h2 * Q * N = h2 * C) : N ≤ 1 := by
  by_contra hN
  push_neg at hN
  have h1 : h2 * Q * N ≤ h2 * C := by linarith
  have h3 : Q * N ≤ C := le_of_mul_le_mul_left (by linarith [h1] : h2 * (Q * N) ≤ h2 * C) hh
  have h4 : C * N ≤ Q * N := by nlinarith
  nlinarith

/-- T2b. The same with Q > C: N < 1. -/
theorem T2b (Nl N Nr Q C h2 : ℝ) (hC : 0 < C) (hQ : C < Q) (hl : Nl ≤ N) (hr : Nr ≤ N) (hh : 0 < h2)
    (heq : (2 * N - Nl - Nr) + h2 * Q * N = h2 * C) : N < 1 := by
  by_contra hN
  push_neg at hN
  have h3 : Q * N ≤ C := le_of_mul_le_mul_left (by nlinarith : h2 * (Q * N) ≤ h2 * C) hh
  nlinarith

/-- T3. A stream's clock rate d tau/dt' = N sqrt(1 - w^2) is below one wherever 0 < N < 1, whatever its speed
w < 1. So where the clock runs slow, the falling branch cannot be at rate one or more. -/
theorem T3 (N w2 : ℝ) (hN0 : 0 < N) (hN1 : N < 1) (hw0 : 0 ≤ w2) (hw1 : w2 < 1) :
    N * Real.sqrt (1 - w2) < 1 := by
  have hs : Real.sqrt (1 - w2) ≤ 1 := by
    have := Real.sqrt_le_sqrt (show 1 - w2 ≤ 1 by linarith)
    simpa using this
  have hs0 : 0 ≤ Real.sqrt (1 - w2) := Real.sqrt_nonneg _
  nlinarith

/-- T4a. Jump conditions across a front x = V t with no surface layer, in the clock's frame: upstream, pressureless
matter moving with one velocity v /= 0 (a fold: both branches move together), T^tt = A, T^tx = A v, T^xx = A v^2,
A > 0; downstream, standing pressureless matter, T^tt = sigma, T^tx = T^xx = 0. Then V = v and sigma = 0. -/
theorem T4a (A v V σ : ℝ) (hA : 0 < A) (hv : v ≠ 0)
    (h1 : -V * (σ - A) + (0 - A * v) = 0) (h2 : -V * (0 - A * v) + (0 - A * v ^ 2) = 0) :
    V = v ∧ σ = 0 := by
  have hV : V = v := by
    have : A * v * (V - v) = 0 := by linarith [h2]
    rcases mul_eq_zero.mp this with h | h
    · rcases mul_eq_zero.mp h with h' | h'
      · exact absurd h' (ne_of_gt hA)
      · exact absurd h' hv
    · linarith
  refine ⟨hV, ?_⟩
  subst hV
  have : V * σ = 0 := by linarith [h1]
  rcases mul_eq_zero.mp this with h | h
  · exact absurd h hv
  · exact h

/-- T4b. The charge behind such a front: J^t = B, J^x = B v upstream, J^t = n', J^x = 0 downstream; with V = v the
standing charge n' is zero. No charge stands behind a front at a fold. -/
theorem T4b (B v n' : ℝ) (hv : v ≠ 0) (h : -v * (n' - B) + (0 - B * v) = 0) : n' = 0 := by
  have : v * n' = 0 := by linarith [h]
  rcases mul_eq_zero.mp this with h' | h'
  · exact absurd h' hv
  · exact h'

/-- T5. A change of state at fixed pi shifts p along the clock's normal by delta; the rest mass then obeys
M'^2 = M^2 + 2 delta E + delta^2 (E the energy in the clock's frame): the cost goes into the pools. -/
theorem T5 (E px d : ℝ) : (E + d) ^ 2 - px ^ 2 = (E ^ 2 - px ^ 2) + 2 * d * E + d ^ 2 := by ring

/-- T6. Behind the fold two streams can run against each other. With T^tt = 1 + 1, T^tx = 1/2 - 1/10,
T^xx = 1/4 + 1/100 (v1 = 1/2, v2 = -1/10, A1 = A2 = 1) a front at V = 13/20 satisfies both jump conditions with
sigma > 0, and the standing charge is positive for any positive charges B1, B2. -/
theorem T6 (B1 B2 : ℝ) (h1 : 0 < B1) (h2 : 0 < B2) :
    ∃ V σ : ℝ, |V| < 1 ∧ 0 < σ ∧
      -V * (σ - 2) + (0 - (1 / 2 - 1 / 10)) = 0 ∧
      -V * (0 - (1 / 2 - 1 / 10)) + (0 - (1 / 4 + 1 / 100)) = 0 ∧
      0 < B1 * (1 - (1 / 2) / V) + B2 * (1 - (-1 / 10) / V) := by
  refine ⟨13 / 20, 2 - (2 / 5) / (13 / 20), ?_, ?_, ?_, ?_, ?_⟩
  · rw [abs_lt]; constructor <;> norm_num
  · norm_num
  · norm_num
  · norm_num
  · have a : (0 : ℝ) < 1 - (1 / 2) / (13 / 20) := by norm_num
    have b : (0 : ℝ) < 1 - (-1 / 10) / (13 / 20) := by norm_num
    positivity

end RFF1

#print axioms RFF1.T1a
#print axioms RFF1.T1b
#print axioms RFF1.T1c
#print axioms RFF1.T2a
#print axioms RFF1.T2b
#print axioms RFF1.T3
#print axioms RFF1.T4a
#print axioms RFF1.T4b
#print axioms RFF1.T5
#print axioms RFF1.T6
