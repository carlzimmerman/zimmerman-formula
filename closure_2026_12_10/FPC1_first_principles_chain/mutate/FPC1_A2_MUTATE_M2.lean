import FPC1_A2

/-!
FPC1 addendum A2, MUTATE twin A2-M2 (must FAIL). Carl's decision (2026-12-10). Information only; adopts nothing;
changes no gate word. Scope: isotropic one-fixed-m model statement (see FPC1_A2.lean).
Planted error: u with exp(+r/lam), uP(r) = (1 - exp(r/lam))/r, claimed to satisfy Y3(b):
uP'' + 2 uP'/r = -exp(-r/lam)/(lam^2 r). The derivative steps below are true (lam != 0 only); the false step is the
final identity (the growing exponential's Laplacian carries exp(+r/lam), not exp(-r/lam)).
-/

open Real Filter Topology FPC1A2

noncomputable def uP (lam r : ℝ) : ℝ := (1 - Real.exp (r / lam)) / r
noncomputable def uPp (lam r : ℝ) : ℝ := -(1 - (1 - r / lam) * Real.exp (r / lam)) / r ^ 2
noncomputable def uPpp (lam r : ℝ) : ℝ :=
  -Real.exp (r / lam) / (lam ^ 2 * r) + 2 * (1 - (1 - r / lam) * Real.exp (r / lam)) / r ^ 3

lemma hasDerivAt_Ep (lam r : ℝ) :
    HasDerivAt (fun r => Real.exp (r / lam)) (Real.exp (r / lam) / lam) r := by
  have e : (fun r : ℝ => Real.exp (r / lam)) = fun r => Real.exp (r * (1 / lam)) := by
    funext r; congr 1; ring
  rw [e]
  have h := (hasDerivAt_mul_const (1 / lam) (x := r)).exp
  exact h.congr_deriv (by rw [show r * (1 / lam) = r / lam by ring]; ring)

lemma uP_hasDerivAt (lam r : ℝ) (hl0 : lam ≠ 0) (hr : r ≠ 0) : HasDerivAt (uP lam) (uPp lam r) r := by
  have hN : HasDerivAt (fun r => 1 - Real.exp (r / lam)) (-(Real.exp (r / lam) / lam)) r :=
    (hasDerivAt_Ep lam r).const_sub 1
  have h := hN.div (hasDerivAt_id' r) hr
  unfold uP uPp
  refine h.congr_deriv ?_
  field_simp
  ring

lemma uPp_hasDerivAt (lam r : ℝ) (hl0 : lam ≠ 0) (hr : r ≠ 0) : HasDerivAt (uPp lam) (uPpp lam r) r := by
  have hlin : HasDerivAt (fun r => 1 - r / lam) (-(1 / lam)) r :=
    ((hasDerivAt_id' r).div_const lam).const_sub 1
  have hN : HasDerivAt (fun r => -(1 - (1 - r / lam) * Real.exp (r / lam)))
      (-(-(-(1 / lam) * Real.exp (r / lam) + (1 - r / lam) * (Real.exp (r / lam) / lam)))) r :=
    ((hlin.mul (hasDerivAt_Ep lam r)).const_sub 1).neg
  have hsq : HasDerivAt (fun r : ℝ => r ^ 2) (2 * r) r := by
    simpa using hasDerivAt_pow 2 r
  have h := hN.div hsq (pow_ne_zero 2 hr)
  unfold uPp uPpp
  refine h.congr_deriv ?_
  field_simp
  ring

theorem M2_growing_satisfies_Y3b (lam r : ℝ) (hl : 0 < lam) (hr : 0 < r) :
    deriv (deriv (uP lam)) r + 2 * deriv (uP lam) r / r = -Real.exp (-r / lam) / (lam ^ 2 * r) := by
  have hr0 : r ≠ 0 := ne_of_gt hr
  have hl0 : lam ≠ 0 := ne_of_gt hl
  have hev : deriv (uP lam) =ᶠ[𝓝 r] uPp lam := by
    filter_upwards [Ioi_mem_nhds hr] with y hy
    exact (uP_hasDerivAt lam y hl0 (ne_of_gt (show 0 < y from hy))).deriv
  rw [hev.deriv_eq, (uPp_hasDerivAt lam r hl0 hr0).deriv, (uP_hasDerivAt lam r hl0 hr0).deriv]
  unfold uPp uPpp
  field_simp
  ring
