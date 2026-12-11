import EGR1

/-! EGR1 MUTATE twin.
Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.
This file must FAIL to compile, on the planted claim (the import succeeds). -/

open EGR1

/-- M3 (planted): E7's bound claimed with lam D^2 in place of lam D, attempted from E7 by
identifying the two coefficients; the step lam D^2 = lam D fails (E8 shows the claim is false). -/
theorem M3_quadratic_bounded (K m lam Nb l2 Dmax : ℝ) (hK : 0 < K) (hm : 0 < m)
    (hlam : 0 < lam) (hNb : 0 ≤ Nb) (hl2 : 0 ≤ l2) (hDmax : 0 ≤ Dmax) :
    ∀ D, 0 ≤ D → D ≤ Dmax → ∀ k,
      G K m (K + D) Nb l2 (lam * D ^ 2) k
        ≤ max (l2 ^ 2 / (4 * lam)) (K * Nb + lam * m ^ 2 * (K + Dmax) ^ 2) := by
  intro D hD hDm k
  have hsame : lam * D ^ 2 = lam * D := by ring
  rw [hsame]
  exact law_keyed_bounded_uniform K m lam Nb l2 Dmax hK hm hlam hNb hl2 hDmax D hD hDm k
