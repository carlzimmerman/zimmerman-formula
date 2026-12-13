import QW4_Symcrit_Main
noncomputable section
namespace QW4SP
open BHS1.A5 BHS1.A6 HIL1
set_option linter.unusedVariables false

/-- CONTROL for W1: what the reduced B equation actually gives in the general static chart, the rr component
(no symmetric-criticality hypothesis needed). -/
theorem W1_control (Lam mu K wv w1 r n n1 n2 b b1 b2 rr rr1 rr2 pp pp1 : ℝ)
    (hK : K ≠ 0) (hb : b ≠ 0) (hn : n ≠ 0) (hrr : rr ≠ 0)
    (hB : EB Lam mu K wv w1 r n n1 n2 b b1 b2 rr rr1 rr2 pp pp1 = 0) :
    proj11 Lam mu K wv w1 r n n1 n2 b b1 b2 rr rr1 rr2 pp pp1 = 0 := by
  have h := EB_proj Lam mu K wv w1 r n n1 n2 b b1 b2 rr rr1 rr2 pp pp1 hK hb hn hrr
  rw [h] at hB
  have hc : (-2 / b ^ 3 : ℝ) ≠ 0 := div_ne_zero (by norm_num) (pow_ne_zero 3 hb)
  exact (mul_eq_zero.mp hB).resolve_left hc

end QW4SP
end
