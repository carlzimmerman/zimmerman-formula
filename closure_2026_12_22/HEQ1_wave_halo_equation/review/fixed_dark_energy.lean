import HEQ1
open HEQ1

/-- Reviewer's check. At a FIXED dark energy the no-go does not hold: this class is `Numberless` in the file's own sense,
    and all its places at `L = L0` ask for exactly the a0 one likes (here `a * L0^(3/4)`, `a` a pure number of any size). -/
def Cc (a : ℝ) : ℝ → (ℝ → E → ℂ) → (ℝ → E → ℝ) → (ℝ → E → ℝ) → (ℝ → E → ℝ) → ℝ → E → Prop :=
  fun L _ V _ U t x => 0 < L ∧ asks V U t x = a * L ^ (3 / 4 : ℝ)

theorem fixed_de_numberless (a : ℝ) : Numberless (Cc a) := by
  intro L ψ V ρ U t x s hs ⟨hL, h⟩
  refine ⟨by positivity, ?_⟩
  rw [asks_copy V U hs t x, h, Real.mul_rpow (by positivity) hL.le]
  have : (s ^ 4) ^ (3 / 4 : ℝ) = s ^ 3 := by
    rw [← Real.rpow_natCast, ← Real.rpow_mul hs.le, ← Real.rpow_natCast]; norm_num
  rw [this]; ring


/-- a potential c * x_0 has pull |c| -/
theorem g_lin (c t : ℝ) (x : E) : g (fun _ y => c * y 0) t x = |c| := by
  unfold g d1
  rw [Fin.sum_univ_three]
  simp [Function.update, Real.sqrt_sq_eq_abs]

/-- and it is not empty: at L = 1 a place that asks for a0 = 1 -/
theorem fixed_de_not_empty : Cc 1 1 0 (fun _ y => 2 * y 0) 0 (fun _ y => (4 / 3 : ℝ) * y 0) 0 0 := by
  refine ⟨one_pos, ?_⟩
  unfold asks; rw [g_lin, g_lin]; norm_num [abs_of_pos]

#print axioms fixed_de_numberless
#print axioms fixed_de_not_empty
#print axioms HEQ1.wave_add
