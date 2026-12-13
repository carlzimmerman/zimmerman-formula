import QW4_Symcrit_Main
noncomputable section
namespace QW4SP
open BHS1.A5 BHS1.A6 HIL1
set_option linter.unusedVariables false

/-- CONTROL for W2: the corrected isotropic two-slot equation (the angular combination restored). -/
theorem W2_control (Lam mu K wv w1 r n n1 n2 b b1 b2 pp pp1 : ℝ)
    (hK : K ≠ 0) (hb : b ≠ 0) (hn : n ≠ 0) (hr : r ≠ 0) :
    EBiso Lam mu K wv w1 r n n1 n2 b b1 b2 pp pp1
      + (2 / b ^ 3) * (proj11 Lam mu K wv w1 r n n1 n2 b b1 b2 (b * r) (b + r * b1) (2 * b1 + r * b2) pp pp1
        + (b ^ 2 / (b * r) ^ 2) * (proj22 Lam mu K wv w1 r n n1 n2 b b1 b2 (b * r) (b + r * b1) (2 * b1 + r * b2) pp pp1
          + proj33p Lam mu K wv w1 r n n1 n2 b b1 b2 (b * r) (b + r * b1) (2 * b1 + r * b2) pp pp1)) = 0 :=
  EBiso_proj Lam mu K wv w1 r n n1 n2 b b1 b2 pp pp1 hK hb hn hr

end QW4SP
end
