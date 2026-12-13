import QW4_Symcrit_Main

/-! TWIN W1 — MUST FAIL TO COMPILE. "Symmetric criticality" invoked as a hypothesis to move from the reduced
B equation (which is the rr component) to the angular (theta-theta) component. The record's citation
(SRA1/TPS1) would license that step; nothing in this lane gives it, and the crude algebraic attempt fails.
The control `W1_control` states what the B equation actually gives (the rr component). -/
noncomputable section
namespace QW4SP
open BHS1.A5 BHS1.A6 HIL1

set_option linter.unusedVariables false

theorem symcrit_W1 (Lam mu K wv w1 r n n1 n2 b b1 b2 rr rr1 rr2 pp pp1 : ℝ)
    (hK : K ≠ 0) (hb : b ≠ 0) (hn : n ≠ 0) (hrr : rr ≠ 0)
    (hB : EB Lam mu K wv w1 r n n1 n2 b b1 b2 rr rr1 rr2 pp pp1 = 0) :
    proj22 Lam mu K wv w1 r n n1 n2 b b1 b2 rr rr1 rr2 pp pp1 = 0 := by
  simp only [EB, proj11, proj22] at hB ⊢
  ring_nf at hB
  linarith

end QW4SP
end
