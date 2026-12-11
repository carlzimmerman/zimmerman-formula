import GCW1

/-! GCW1 twin T2: W3 without the hypothesis `0 < Mbh`. Must FAIL: `Mbh_pos` is a field of `GravPremises`.
Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED. -/

open Real Set

namespace GCW1

theorem twin_T2 (F : FPC1Full.FullPremises) (Mbh : ℝ) (Lam : ℝ) (hL : 0 ≤ Lam) -- planted (no hM)
    (s : ℝ) (hs : s ^ 2 = 1) (muK : ℝ) (hmu : 0 ≤ muK) (gam : ℝ) (W Fl : ℝ → ℝ) (dF0 : ℝ)
    (hW0 : W 0 = 0) (hW : HasDerivAt W 0 0) (hF0 : Fl 0 = 0) (hF : HasDerivAt Fl dF0 0) :
    ∃ P : GRAVCERT.GravPremises, P.toFullPremises = F ∧ P.Mbh = Mbh ∧ P.Lam = Lam ∧ P.s = s ∧
      P.muK = muK ∧ P.gam = gam ∧ P.W = W ∧ P.F = Fl ∧ P.dF0 = dF0 :=
  ⟨mkGrav F Mbh hM Lam hL s hs muK hmu gam W Fl dF0 hW0 hW hF0 hF,
    rfl, rfl, rfl, rfl, rfl, rfl, rfl, rfl, rfl⟩

end GCW1
