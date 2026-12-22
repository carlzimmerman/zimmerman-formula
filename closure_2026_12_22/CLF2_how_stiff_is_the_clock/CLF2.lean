import Mathlib

/-!
# CLF2: the clock field a neighbour's charge holds up, and why one stiffness cannot serve two places

Lean certifies that the conclusions follow from the premises. It does not certify that nature uses form B.
Between galaxies `lap Ξ - m² Ξ = 4πG ρ_τ`. `r Ξ = -G M e^{-m r}` away from the charge.

1. `tail_first`, `tail_second`: `(r Ξ)'' = m² (r Ξ)`, which is `lap Ξ = m² Ξ` for a round field. `tail_pull`: its pull is `(1 + m r) e^{-m r}/r²`.
2. `share_deriv`, `share_anti`, `share_le_one`: the share that gets through, `(1 + x) e^{-x}` with `x = m d`, is at most one and falls. `share_distance`, `share_stiffness`: with distance and with stiffness.
3. `extra_pull`: inside a standing halo (`Ξ ≤ 0`) stiffness only adds to the flux of the law. `deep_uniform`: an even pull crosses the law's deep region unchanged (exponent 1), and the other solution dies off.
4. `no_single`: a stiffness at most `U` and above `a` does not exist when `U ≤ a`. `today`: with the measured numbers.
-/

open Real

namespace CLF2

theorem tail_first (m r : ℝ) : HasDerivAt (fun x => exp (-(m * x))) (-(m * exp (-(m * r)))) r := by
  have h : HasDerivAt (fun x : ℝ => -(m * x)) (-(m * 1)) r := ((hasDerivAt_id' r).const_mul m).neg
  exact h.exp.congr_deriv (by ring)

theorem tail_second (m r : ℝ) : HasDerivAt (fun x => -(m * exp (-(m * x)))) (m ^ 2 * exp (-(m * r))) r := by
  have h : HasDerivAt (fun x : ℝ => -(m * x)) (-(m * 1)) r := ((hasDerivAt_id' r).const_mul m).neg
  exact ((h.exp.const_mul m).neg).congr_deriv (by ring)

theorem tail_pull (m r : ℝ) (hr : 0 < r) : HasDerivAt (fun x => -(exp (-(m * x)) / x)) ((1 + m * r) * exp (-(m * r)) / r ^ 2) r := by
  have h : HasDerivAt (fun x : ℝ => -(m * x)) (-(m * 1)) r := ((hasDerivAt_id' r).const_mul m).neg
  exact ((h.exp.div (hasDerivAt_id' r) hr.ne').neg).congr_deriv (by field_simp; ring)

theorem share_deriv (x : ℝ) : HasDerivAt (fun y => (1 + y) * exp (-y)) (-(x * exp (-x))) x := by
  have h : HasDerivAt (fun y : ℝ => -y) (-1) x := (hasDerivAt_id' x).neg
  have h1 : HasDerivAt (fun y : ℝ => 1 + y) 1 x := (hasDerivAt_id' x).const_add 1
  exact (h1.mul h.exp).congr_deriv (by ring)

theorem share_anti : StrictAntiOn (fun x : ℝ => (1 + x) * exp (-x)) (Set.Ici 0) := by
  refine strictAntiOn_of_deriv_neg (convex_Ici 0) (fun x _ => (share_deriv x).continuousAt.continuousWithinAt) ?_
  intro x hx
  rw [interior_Ici, Set.mem_Ioi] at hx
  rw [(share_deriv x).deriv]
  have := mul_pos hx (exp_pos (-x))
  linarith

theorem share_le_one (x : ℝ) : (1 + x) * exp (-x) ≤ 1 := by
  have h : 1 + x ≤ exp x := by linarith [add_one_le_exp x]
  calc (1 + x) * exp (-x) ≤ exp x * exp (-x) := mul_le_mul_of_nonneg_right h (exp_pos _).le
    _ = 1 := by rw [← exp_add]; simp

theorem share_distance (m d₁ d₂ : ℝ) (hm : 0 < m) (h0 : 0 ≤ d₁) (h : d₁ < d₂) :
    (1 + m * d₂) * exp (-(m * d₂)) < (1 + m * d₁) * exp (-(m * d₁)) :=
  share_anti (Set.mem_Ici.mpr (by positivity)) (Set.mem_Ici.mpr (mul_nonneg hm.le (h0.trans h.le))) (mul_lt_mul_of_pos_left h hm)

theorem share_stiffness (d m₁ m₂ : ℝ) (hd : 0 < d) (h0 : 0 ≤ m₁) (h : m₁ < m₂) :
    (1 + m₂ * d) * exp (-(m₂ * d)) < (1 + m₁ * d) * exp (-(m₁ * d)) :=
  share_anti (Set.mem_Ici.mpr (by positivity)) (Set.mem_Ici.mpr (mul_nonneg (h0.trans h.le) hd.le)) (mul_lt_mul_of_pos_right h hd)

theorem extra_pull (F m X V : ℝ) (hX : X ≤ 0) (hV : 0 ≤ V) : F ≤ F - m ^ 2 * X * V := by
  have : m ^ 2 * X * V ≤ 0 := mul_nonpos_of_nonpos_of_nonneg (mul_nonpos_of_nonneg_of_nonpos (sq_nonneg m) hX) hV
  linarith

theorem deep_uniform (p : ℝ) : 2 * p ^ 2 - 2 = 0 ↔ p = 1 ∨ p = -1 := by
  constructor
  · intro h
    have : (p - 1) * (p + 1) = 0 := by linarith [h, sq p]
    rcases mul_eq_zero.mp this with h1 | h1
    · left; linarith
    · right; linarith
  · rintro (h | h) <;> rw [h] <;> norm_num

theorem no_single (a U : ℝ) (h : U ≤ a) : ¬ ∃ m : ℝ, m ≤ U ∧ a < m := by
  rintro ⟨m, h1, h2⟩
  linarith

theorem today : (¬ ∃ m : ℝ, m ≤ 3.52 ∧ 6.3 < m) ∧ (¬ ∃ m : ℝ, m ≤ 3.35 ∧ 6.3 < m) :=
  ⟨no_single 6.3 3.52 (by norm_num), no_single 6.3 3.35 (by norm_num)⟩

end CLF2

#print axioms CLF2.tail_first
#print axioms CLF2.tail_second
#print axioms CLF2.tail_pull
#print axioms CLF2.share_deriv
#print axioms CLF2.share_anti
#print axioms CLF2.share_le_one
#print axioms CLF2.share_distance
#print axioms CLF2.share_stiffness
#print axioms CLF2.extra_pull
#print axioms CLF2.deep_uniform
#print axioms CLF2.no_single
#print axioms CLF2.today
