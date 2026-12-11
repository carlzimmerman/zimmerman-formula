import EGR1

/-! EGR1 MUTATE twin.
Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.
This file must FAIL to compile, on the planted claim (the import succeeds). -/

open EGR1

/-- M4 (planted): E5's conclusion claimed for c > 0, attempted from E5; the step c < 0 fails
(E3 shows the claim is false). -/
theorem M4_pos_unbounded_law_on (K m W2 Nb l2 c : ℝ) (hK : 0 < K) (hm : 0 < m) (hW : K < W2)
    (hNb : 0 ≤ Nb) (hl2 : 0 ≤ l2) (hc : 0 < c) : ∀ M, ∃ k, M < G K m W2 Nb l2 c k :=
  neg_reg_unbounded_law_on K m W2 Nb l2 c hK hm hW (by linarith)
