import QW4_Symcrit_Main

/-! TWIN W3 — MUST FAIL TO COMPILE. A boundary term dropped: the claim that the N-slot first variation equals
`EN * delta` alone, with the flux `dFFN0 * delta + FFN0 * delta' + dFFN1 * delta' + pN2 * delta''` omitted.
The flux identity (`flux_N3`) keeps it; dropping it changes the value. -/
noncomputable section
namespace QW4SP
open BHS1.A5 BHS1.A6 HIL1

set_option linter.unusedVariables false

theorem boundary_dropped_W3 (Lam mu K wv w1 r n n1 n2 b b1 b2 rr rr1 rr2 pp pp1 dn dn1 dn2 : ℝ)
    (hK : K ≠ 0) (hb : b ≠ 0) (hn : n ≠ 0) (hrr : rr ≠ 0) :
    pN0 Lam mu K wv w1 r n n1 n2 b b1 b2 rr rr1 rr2 pp * dn
      + pN1 Lam mu K wv w1 r n n1 n2 b b1 b2 rr rr1 rr2 pp * dn1
      + pN2 Lam mu K wv w1 r n n1 n2 b b1 b2 rr rr1 rr2 pp * dn2
    = EN Lam mu K wv w1 r n n1 n2 b b1 b2 rr rr1 rr2 pp pp1 * dn := by
  simp only [pN0, pN1, pN2, EN, dFFN0, FFN0, dFFN1]
  try (first | (field_simp [hK, hb, hn, hrr]; ring1) | ring_nf)
  try ring_nf

end QW4SP
end
