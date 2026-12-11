import BHS1.H.Interior

/-! BHS1 A9 MUTATE twin: two planted false statements on the wide domain. Each block must fail (one error each);
`lake env lean BHS1_A9_MUTATE.lean` must exit 1. -/

namespace BHS1H.A9.Mutate
open BHS1H.A5 BHS1H.A9

/-- FALSE: g_TT < 0 (d/dT timelike) at an interior point f < 0. -/
theorem mut_gTT_neg_inside {s M Lam : ℝ} (hs : s ^ 2 = 1) {x : X} (hx : x 1 ∈ US M Lam)
    (hf : fS M Lam (x 1) < 0) : g (vS s M Lam) 0 0 x < 0 := by
  rw [gTT_eq hs hx]; linarith

/-- FALSE: the clock's unit normal is null. -/
theorem mut_normal_null (v : ℝ → ℝ) (x : X) : ∑ a, ∑ b, g v a b x * nup v a x * nup v b x = 0 := by
  simp only [Fin.sum_univ_four, nup0, nup1, nup2, nup3, g, gcf]
  simp
  ring

end BHS1H.A9.Mutate
