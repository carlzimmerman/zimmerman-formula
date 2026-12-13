import QW4_Symcrit_Main

/-! TWIN W2 — MUST FAIL TO COMPILE. A slot varied only on the gauge-fixed slice: the claim that the isotropic
two-slot B equation (R = B r, only N and B varied) equals the rr component alone. It does not: it differs by the
angular combination `-(2/(B^3 r^2)) (proj22 + proj33p)` (`EBiso_naive_diff` in the main file). -/
noncomputable section
namespace QW4SP
open BHS1.A5 BHS1.A6 HIL1

set_option linter.unusedVariables false

theorem gauge_slice_W2 (Lam mu K wv w1 r n n1 n2 b b1 b2 pp pp1 : ℝ)
    (hK : K ≠ 0) (hb : b ≠ 0) (hn : n ≠ 0) (hr : r ≠ 0) :
    EBiso Lam mu K wv w1 r n n1 n2 b b1 b2 pp pp1
      = -(2 / b ^ 3) * proj11 Lam mu K wv w1 r n n1 n2 b b1 b2 (b * r) (b + r * b1) (2 * b1 + r * b2) pp pp1 := by
  simp only [EBiso, EB, ER, proj11]
  try (first | (field_simp [hK, hb, hn, hr]; ring1) | ring_nf)
  try ring_nf

end QW4SP
end
