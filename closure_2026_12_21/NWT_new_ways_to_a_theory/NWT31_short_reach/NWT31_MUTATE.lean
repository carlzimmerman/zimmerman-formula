import Mathlib

/-! NWT31 twin: altered statements. Every one must fail. -/

namespace NWT31M
open Real

noncomputable def extra (a g : ℝ) : ℝ := sqrt (g ^ 2 / 4 + a * g) - g / 2

/-- altered: strictly positive even at zero pull -/
theorem extra_pos (a g : ℝ) (ha : 0 ≤ a) (hg : 0 ≤ g) : 0 < extra a g := by
  have h : g / 2 ≤ sqrt (g ^ 2 / 4 + a * g) := by
    apply le_sqrt_of_sq_le; nlinarith [mul_nonneg ha hg]
  unfold extra; linarith

/-- altered: the overlap is not taken away -/
theorem yield_eq_sum (b e c : ℝ) : max (b + e) (b + c) = b + e + c := by
  rw [max_add_add_left]; have := max_add_min e c; linarith

/-- altered: needs no order between the two shares -/
theorem no_common_share (P Q : ℝ → Prop) (s1 s2 : ℝ) (hP : ∀ s, P s → s ≤ s1) (hQ : ∀ s, Q s → s2 ≤ s) :
    ¬ ∃ s, P s ∧ Q s := by
  rintro ⟨s, p, q⟩; linarith [hP s p, hQ s q]

/-- altered: the wrong way round -/
theorem needed_mono {S R : Type*} (pass : S → R → Prop) (P Q : R → Prop) (hPQ : ∀ r, Q r → P r)
    (h : ¬ ∃ n, ∀ r, P r → pass n r) : ¬ ∃ n, ∀ r, Q r → pass n r :=
  fun ⟨n, hn⟩ => h ⟨n, fun r hr => hn r (hPQ r hr)⟩

end NWT31M
