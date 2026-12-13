import QW4_Symcrit_Main
noncomputable section
namespace QW4SP
open BHS1.A5 BHS1.A6 HIL1
set_option linter.unusedVariables false

/-- CONTROL for W3: the flux identity with every boundary term kept. -/
theorem W3_control (Lam mu K wv w1 r n n1 n2 b b1 b2 rr rr1 rr2 pp pp1 dn dn1 dn2 : ℝ)
    (hK : K ≠ 0) (hb : b ≠ 0) (hn : n ≠ 0) (hrr : rr ≠ 0) :
    pN0 Lam mu K wv w1 r n n1 n2 b b1 b2 rr rr1 rr2 pp * dn
      + pN1 Lam mu K wv w1 r n n1 n2 b b1 b2 rr rr1 rr2 pp * dn1
      + pN2 Lam mu K wv w1 r n n1 n2 b b1 b2 rr rr1 rr2 pp * dn2
    = EN Lam mu K wv w1 r n n1 n2 b b1 b2 rr rr1 rr2 pp pp1 * dn
      + (dFFN0 Lam mu K wv w1 r n n1 n2 b b1 b2 rr rr1 rr2 pp pp1 * dn
        + FFN0 Lam mu K wv w1 r n n1 n2 b b1 b2 rr rr1 rr2 pp pp1 * dn1)
      + (dFFN1 Lam mu K wv w1 r n n1 n2 b b1 b2 rr rr1 rr2 pp pp1 * dn1
        + pN2 Lam mu K wv w1 r n n1 n2 b b1 b2 rr rr1 rr2 pp * dn2) :=
  flux_N3 Lam mu K wv w1 r n n1 n2 b b1 b2 rr rr1 rr2 pp pp1 dn dn1 dn2 hK hb hn hrr

end QW4SP
end
