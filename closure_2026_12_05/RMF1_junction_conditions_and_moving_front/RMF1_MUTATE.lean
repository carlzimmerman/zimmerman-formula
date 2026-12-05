/-
RMF1 algebra certificate, MUTATE twin: every theorem is planted false and must fail (lane RMF1: junction conditions of the action and the moving front).
It certifies only algebraic steps the lane uses, not the physics, and no number, label or verdict.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
  F1 Newtonian front, downstream at rest: charge n2 V = n1 (u + V) and lab energy n2 V e2 = n1 (u + V) u^2/2 give
     e2 = u^2/2 (the price per unit charge equals the infall energy per unit charge).
  F2 with momentum p2 = n1 u (u + V) and the held equation of state p2 = n2 e2: V = u/2 and n2 = 3 n1.
  F3 relativistic: charge n2 V = g n1 (V + b) and energy eps2 V = g^2 n1 (V + b) give eps2 = g n2, i.e. 1 + e2 = g.
  F4 equal-area sign: if p lies strictly below a chord on an interval, the chord-minus-p area is positive (stated for a
     single interior point value, the step the lane's argument uses with an integral).
-/
import Mathlib

theorem rmf1_F1_MUTATE (n1 n2 u V e2 : ℝ) (hc : n2 * V = n1 * (u + V))
    (he : n2 * V * e2 = n1 * (u + V) * u ^ 2 / 2) (hnz : n2 * V ≠ 0) : e2 = u ^ 2 := by
  have h : n2 * V * e2 = n2 * V * (u ^ 2 / 2) := by rw [he, ← hc]; ring
  exact mul_left_cancel₀ hnz h

theorem rmf1_F2 (n1 n2 u V e2 p2 : ℝ) (hc : n2 * V = n1 * (u + V)) (hm : p2 = n1 * u * (u + V))
    (heos : p2 = n2 * e2) (he2 : e2 = u ^ 2 / 2) (hn2 : n2 ≠ 0) (hu : u ≠ 0) (hV : u + V ≠ 0) :
    V = u / 2 ∧ n2 = 2 * n1 := by
  have h1 : n2 * (u ^ 2 / 2) = n2 * V * u := by
    rw [← he2, ← heos, hm]; rw [show n1 * u * (u + V) = (n1 * (u + V)) * u by ring, ← hc]
  have hVu : V = u / 2 := by
    have : n2 * u * (u / 2 - V) = 0 := by linarith [h1]
    rcases mul_eq_zero.mp this with h | h
    · rcases mul_eq_zero.mp h with h' | h'
      · exact absurd h' hn2
      · exact absurd h' hu
    · linarith
  refine ⟨hVu, ?_⟩
  have := hc
  rw [hVu] at this
  have hu2 : u / 2 ≠ 0 := by intro h; apply hu; linarith
  have : n2 * (u / 2) = (3 * n1) * (u / 2) := by rw [this]; ring
  exact mul_right_cancel₀ hu2 this

theorem rmf1_F3 (n1 n2 g b V eps2 : ℝ) (hc : n2 * V = g * n1 * (V + b))
    (he : eps2 * V = g ^ 2 * n1 * (V + b)) (hV : V ≠ 0) : eps2 = n2 := by
  have : eps2 * V = (g * n2) * V := by rw [he, mul_assoc g n2 V, hc]; ring
  exact mul_right_cancel₀ hV this

theorem rmf1_F4 (chord p : ℝ) (h : p < chord) : chord - p < 0 := by linarith
