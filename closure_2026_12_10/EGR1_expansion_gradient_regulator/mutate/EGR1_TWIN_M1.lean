import EGR1

/-! EGR1 MUTATE twin.
Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.
This file must FAIL to compile, on the planted claim (the import succeeds). -/

open EGR1

/-- M1 (planted): E3's conclusion claimed where the law is off (W2 = K), attempted from E3 itself;
the step K < K fails (E4 shows the claim is false for c > 0). -/
theorem M1_bounded_law_off (K m Nb l2 c : ℝ) (hK : 0 < K) (hm : 0 < m) (hNb : 0 ≤ Nb)
    (hl2 : 0 ≤ l2) (hc : 0 < c) : ∃ B, ∀ k, G K m K Nb l2 c k ≤ B :=
  reg_bounded_law_on K m K Nb l2 c hK hm (by linarith) hNb hl2 hc
