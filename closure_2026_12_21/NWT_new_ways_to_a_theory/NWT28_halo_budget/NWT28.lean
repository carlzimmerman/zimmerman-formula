import Mathlib

/-!
# NWT28: the cold budget of a galaxy when the law reads baryons only

Lean certifies that the conclusions follow from the premises, not the premises (that lumps are matched to galaxies in rank, the counts, the data).
-/

namespace NWT28
open Real

/-- The law's pull for a Newtonian pull `g` of the baryons. -/
noncomputable def law (a g : ℝ) : ℝ := g / 2 + sqrt (g ^ 2 / 4 + a * g)

/-- **Matching in rank is monotone.** Fewer lumps above every mass, or more galaxies, can only give a lighter lump. -/
theorem matched_mass_falls (N N' : ℝ → ℝ) (hN : StrictAnti N) (hle : ∀ m, N' m ≤ N m) {M M' n n' : ℝ}
    (h : N M = n) (h' : N' M' = n') (hn : n ≤ n') : M' ≤ M := by
  by_contra hc
  have h1 := hN (not_le.mp hc)
  have h2 := hle M'
  linarith

/-- **Empty lumps, no ranking needed.** However galaxies are placed, at least `#lumps - #galaxies` lumps hold none. -/
theorem empty_lumps {α β : Type*} [DecidableEq β] (L : Finset β) (G : Finset α) (home : α → β) :
    L.card - G.card ≤ (L \ G.image home).card := by
  have h1 := Finset.le_card_sdiff (G.image home) L
  have h2 := Finset.card_image_le (s := G) (f := home)
  omega

/-- **The floor.** Baryons at most the fair share `M / 6.41` of the lump give `M ≥ 6.41 M_b`. -/
theorem fair_share_floor (Mb M : ℝ) (h : Mb ≤ M / 6.41) : 6.41 * Mb ≤ M := by
  rw [le_div_iff₀ (by norm_num)] at h; linarith

/-- **More cold mass always pulls more** at fixed baryons. -/
theorem cold_raises (a g c c' : ℝ) (h : c < c') : law a g + c < law a g + c' := by linarith

/-- **Baryons count more than cold.** Turning a pull `x` from cold into baryons, at the same total, never lowers the pull. -/
theorem gas_raises (a g c x : ℝ) (ha : 0 ≤ a) (hg : 0 ≤ g) (hx : 0 ≤ x) : law a g + c ≤ law a (g + x) + (c - x) := by
  have h0 : 0 ≤ g ^ 2 / 4 + a * g := by positivity
  have hs : sqrt (g ^ 2 / 4 + a * g) ≤ g / 2 + a := by
    rw [sqrt_le_left (by positivity)]; nlinarith [sq_nonneg a]
  have key : sqrt (g ^ 2 / 4 + a * g) + x / 2 ≤ sqrt ((g + x) ^ 2 / 4 + a * (g + x)) := by
    apply le_sqrt_of_sq_le
    nlinarith [sq_sqrt h0, mul_le_mul_of_nonneg_left hs hx]
  unfold law; linarith

/-- **The allowed share of the lump.** With the harness linear in mass, `chi2 s = C - 2 B s + A s^2`; for `s > 0` it is no worse than the law alone exactly up to `2B/A`. -/
theorem allowed_share (A B C s : ℝ) (hA : 0 < A) (hs : 0 < s) : C - 2 * B * s + A * s ^ 2 ≤ C ↔ s ≤ 2 * B / A := by
  rw [le_div_iff₀ hA]
  constructor
  · intro h
    by_contra hc
    nlinarith [mul_pos hs (sub_pos.mpr (not_le.mp hc))]
  · intro h; nlinarith [mul_nonneg hs.le (sub_nonneg.mpr h)]

end NWT28

#print axioms NWT28.matched_mass_falls
#print axioms NWT28.empty_lumps
#print axioms NWT28.fair_share_floor
#print axioms NWT28.cold_raises
#print axioms NWT28.gas_raises
#print axioms NWT28.allowed_share
