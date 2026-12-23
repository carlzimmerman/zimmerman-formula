import HEQ1

/-! HEQ1, altered statements: each must be REFUSED.  Compile after HEQ1.lean; the run must end with four errors. -/

open HEQ1

/-- dark energy stretched by s^2 instead of s^4 -/
theorem bad_copy {h k L : ℝ} {ψ V ρ} (H : Halo h k L ψ V ρ) (s : ℝ) :
    Halo h k (s ^ 2 * L) (cψ s ψ) (cV s V) (cρ s ρ) := halo_copy H s

/-- the asked-for a0 stretched by s^2 instead of s^3 -/
theorem bad_asks (V U : ℝ → E → ℝ) {s : ℝ} (hs : 0 < s) (t : ℝ) (x : E) :
    asks (cV s V) (cV s U) (t / s ^ 2) (s⁻¹ • x) = s ^ 2 * asks V U t x := asks_copy V U hs t x

/-- without the lower bound: a class with no pull beyond Newton's would be forbidden too -/
theorem bad_law {C} (hC : Numberless C) {lo hi : ℝ} (h0 : 0 ≤ lo)
    (law : ∀ ψ V ρ U t x, C 0 ψ V ρ U t x → lo ≤ asks V U t x ∧ asks V U t x ≤ hi) :
    ∀ ψ V ρ U t x, ¬ C 0 ψ V ρ U t x := no_law_in_the_equation hC h0 law

/-- two beams of ONE speed -/
theorem bad_speeds {m n v w : ℝ} (hm : 0 < m) (hn : 0 < n) :
    ((m * v + n * w) / (m + n)) ^ 2 < (m * v ^ 2 + n * w ^ 2) / (m + n) := two_speeds hm hn (by assumption)

/-- and the last one is false: equal speeds give equality -/
theorem bad_speeds_false : ¬ ∀ m n v w : ℝ, 0 < m → 0 < n →
    ((m * v + n * w) / (m + n)) ^ 2 < (m * v ^ 2 + n * w ^ 2) / (m + n) := by
  intro h; have := h 1 1 1 1 one_pos one_pos; norm_num at this

/-- the third is false as well: the empty universe is a class whose places all ask for a0 = 0 -/
theorem bad_law_false : ¬ ∀ (C : ℝ → (ℝ → E → ℂ) → (ℝ → E → ℝ) → (ℝ → E → ℝ) → (ℝ → E → ℝ) → ℝ → E → Prop),
    Numberless C → (∀ ψ V ρ U t x, C 0 ψ V ρ U t x → 0 ≤ asks V U t x ∧ asks V U t x ≤ 0) →
    ∀ ψ V ρ U t x, ¬ C 0 ψ V ρ U t x := by
  intro h
  refine h (fun _ _ V _ U _ _ => V = 0 ∧ U = 0) ?_ ?_ 0 0 0 0 0 0 ⟨rfl, rfl⟩
  · rintro L ψ V ρ U t x s _ ⟨rfl, rfl⟩
    constructor <;> (funext t x; simp [cV])
  · rintro ψ V ρ U t x ⟨rfl, rfl⟩
    have : g (0 : ℝ → E → ℝ) t x = 0 := by unfold g d1; simp
    unfold asks; rw [this]; simp

#print axioms bad_speeds_false
#print axioms bad_law_false
