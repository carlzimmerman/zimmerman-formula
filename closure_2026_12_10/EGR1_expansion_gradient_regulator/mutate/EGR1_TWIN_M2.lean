import EGR1

/-! EGR1 MUTATE twin.
Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.
This file must FAIL to compile, on the planted claim (the import succeeds). -/

open EGR1

/-- M2 (planted): E4's conclusion claimed where the law is on (W2 > K), attempted from E4 by
identifying W2 with K; the step W2 = K fails (E3 shows the claim is false). -/
theorem M2_unbounded_law_on (K m W2 Nb l2 c : ℝ) (hK : 0 < K) (hm : 0 < m) (hW : K < W2)
    (hNb : 0 ≤ Nb) (hl2 : 0 ≤ l2) (hc : 0 < c) : ∀ M, ∃ k, M < G K m W2 Nb l2 c k := by
  have hWK : W2 = K := by linarith
  subst hWK
  exact reg_unbounded_law_off W2 m Nb l2 c hK hm hc
