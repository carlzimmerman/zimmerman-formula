import Mathlib

/-! HOD1, part A4: a law at rest that looks only at the place cannot spare the disc its layer. Algebra at a thin sheet, not physics.
b: pull of the ordinary matter, g: whole pull. "Round law": g = F b for every round body.
At a thin sheet the pull along it is the same on both sides; the pull across it is what the sheet's own matter makes (bn > 0).
Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled. -/

namespace HOD1

/-- First family: the whole pull g obeys div [M(|g|) g] = div b. For round bodies M(g) g = b. If this gives the round law F, then M is fixed at every
strength the round law reaches: M(F b) = b / F b. -/
theorem factor_is_fixed (F M : ℝ → ℝ) (hF : ∀ b, 0 < b → 0 < F b) (h : ∀ b, 0 < b → M (F b) * F b = b) (b : ℝ) (hb : 0 < b) : M (F b) = b / F b := by
  have := hF b hb
  rw [eq_div_iff this.ne']; exact h b hb

/-- So two such laws with the same round law give the same layer: across the sheet M(|g|) gn = bn, and the charge's part is gn - bn. -/
theorem same_layer (F M M' : ℝ → ℝ) (hF : ∀ b, 0 < b → 0 < F b) (h : ∀ b, 0 < b → M (F b) * F b = b) (h' : ∀ b, 0 < b → M' (F b) * F b = b)
    (b bn gn gn' : ℝ) (hb : 0 < b) (e : M (F b) * gn = bn) (e' : M' (F b) * gn' = bn) : gn - bn = gn' - bn := by
  have k : 0 < F b := hF b hb
  have m : M (F b) = b / F b := factor_is_fixed F M hF h b hb
  have m' : M' (F b) = b / F b := factor_is_fixed F M' hF h' b hb
  have p : 0 < b / F b := div_pos hb k
  rw [m] at e; rw [m'] at e'
  have : gn = gn' := mul_left_cancel₀ p.ne' (e.trans e'.symm)
  rw [this]

/-- Its size: the charge's part of the pull across the sheet, over the sheet's own, is the charge's share over the ordinary share in a round body of the same whole pull. -/
theorem layer_size (F M : ℝ → ℝ) (hF : ∀ b, 0 < b → 0 < F b) (h : ∀ b, 0 < b → M (F b) * F b = b) (b bn gn : ℝ) (hb : 0 < b) (hn : 0 < bn)
    (e : M (F b) * gn = bn) : (gn - bn) / bn = (F b - b) / b := by
  have k : 0 < F b := hF b hb
  rw [factor_is_fixed F M hF h b hb] at e
  have : gn = bn * F b / b := by field_simp at e ⊢; linarith
  rw [this]; field_simp

/-- Second family: the charge's own pull is c = N(|b|) b. The same size again, read at the ordinary pull b. -/
theorem layer_size_second (F N : ℝ → ℝ) (h : ∀ b, 0 < b → b + N b * b = F b) (b bn cn : ℝ) (hb : 0 < b) (hn : 0 < bn) (e : cn = N b * bn) :
    cn / bn = (F b - b) / b := by
  have : N b = (F b - b) / b := by rw [eq_div_iff hb.ne']; linarith [h b hb]
  rw [e, mul_div_assoc, div_self hn.ne', mul_one, this]

/-- Third family: the charge is held by the whole of its own pull c and only a part eta of the ordinary one, u = c + eta b, and div [P(|u|) u] = div (eta b).
With the round law c = F b - b, across the sheet the charge's part is once more the same, whatever eta. -/
theorem layer_size_third (F P : ℝ → ℝ) (eta : ℝ) (he : 0 < eta) (hF : ∀ b, 0 < b → b < F b)
    (h : ∀ b, 0 < b → P (F b - b + eta * b) * (F b - b + eta * b) = eta * b) (b bn cn : ℝ) (hb : 0 < b) (hn : 0 < bn)
    (e : P (F b - b + eta * b) * (cn + eta * bn) = eta * bn) : cn / bn = (F b - b) / b := by
  have k : 0 < F b - b + eta * b := by have := hF b hb; have := mul_pos he hb; linarith
  have m : P (F b - b + eta * b) = eta * b / (F b - b + eta * b) := by rw [eq_div_iff k.ne']; exact h b hb
  rw [m] at e
  have hb' := hb.ne'; have hn' := hn.ne'; have he' := he.ne'; have hk := k.ne'
  have e2 : b * (cn + eta * bn) = bn * (F b - b + eta * b) := by
    have : eta * b * (cn + eta * bn) = eta * bn * (F b - b + eta * b) := by field_simp at e; linear_combination eta * e
    have := mul_left_cancel₀ he' (by linear_combination this : eta * (b * (cn + eta * bn)) = eta * (bn * (F b - b + eta * b)))
    exact this
  rw [div_eq_div_iff hn' hb']; linarith

/-- The layer is there: where the round law asks for more than the ordinary pull, it is above zero. -/
theorem layer_is_there (F M : ℝ → ℝ) (hF : ∀ b, 0 < b → b < F b) (h : ∀ b, 0 < b → M (F b) * F b = b) (b bn gn : ℝ) (hb : 0 < b) (hn : 0 < bn)
    (e : M (F b) * gn = bn) : 0 < gn - bn := by
  have s := layer_size F M (fun b hb => hb.trans (hF b hb)) h b bn gn hb hn e
  have : 0 < (gn - bn) / bn := by rw [s]; exact div_pos (by linarith [hF b hb]) hb
  exact (div_pos_iff_of_pos_right hn).1 this

end HOD1
