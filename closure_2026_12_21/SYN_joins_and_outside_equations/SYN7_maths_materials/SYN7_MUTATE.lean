import Mathlib

/-!
# SYN7: a linear law whose hidden state sits at its energy minimum cannot give the cubic energy

`t` is the squared pull. At a fixed state `i` the energy is `a i * t + c i`. The state is chosen to make it least.
The lemma behind K753 / W4-23; restated here for candidate 8 (cracks, composites that adapt).
-/

/-- The minimum over states is concave on the points 0, 1, 4. -/
theorem least_over_states_concave {ι : Type*} (a c : ι → ℝ) (W : ℝ → ℝ)
    (hle : ∀ t i, W t ≤ a i * t + c i) (hat : ∀ t, ∃ i, W t = a i * t + c i) :
    (3 / 4) * W 0 + (1 / 4) * W 4 ≤ W 1 := by
  obtain ⟨i, hi⟩ := hat 1
  have h0 := hle 0 i
  have h4 := hle 4 i
  linarith

/-- The cubic energy (pull 0, 1, 2 gives 0, 1, 8) is therefore excluded. -/
theorem no_cubic {ι : Type*} (a c : ι → ℝ) (W : ℝ → ℝ)
    (hle : ∀ t i, W t ≤ a i * t + c i) (hat : ∀ t, ∃ i, W t = a i * t + c i)
    (h0 : W 0 = 0) (h1 : W 1 = 1) (h4 : W 4 = 2) : False := by
  have h := least_over_states_concave a c W hle hat
  linarith

#print axioms no_cubic
