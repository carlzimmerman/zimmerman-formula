import FPC1_A4

/-!
FPC1 addendum A4, MUTATE twin A4-M1 (must FAIL to compile). Carl's decision (2026-12-10). Information only; adopts
nothing; changes no gate word. Imports the main file's olean (built into the scratch directory, see
`fpc1_a4_mutate.out`); every definition except the planted one is the main file's.
Planted error: the flux with the wrong sign, J = -xi_x N.
-/

open scoped ContDiff

namespace FPC1A4

theorem xi_conservation_1p1_M1 {f : Fld} (h : SmF f) (K mu : ℝ) (t x : ℝ) :
    dt (Nch K mu f) t x + dx (fun t x => -(dx f.xi t x) * Nch K mu f t x) t x + ELgen1 (Lag1 K mu) f t x = 0 := by
  have sxx := Sm_dx h.xi
  have sxxx := Sm_dx sxx
  have sp := Sm_psi h
  have sU := Sm_U h
  have sdU := Sm_dx sU
  have eN : dt (fun t x => dx (UF f) t x / K - mu ^ 2 * psiF f t x / K) t x
      = dt (dx (UF f)) t x / K - mu ^ 2 * dt (psiF f) t x / K :=
    (((hT sdU t x).div_const K).sub (((hT sp t x).const_mul (mu ^ 2)).div_const K)).deriv
  have eJ : dx (fun t x => -(dx f.xi t x) * (dx (UF f) t x / K - mu ^ 2 * psiF f t x / K)) t x
      = -(dx (dx f.xi) t x) * (dx (UF f) t x / K - mu ^ 2 * psiF f t x / K)
        + -(dx f.xi t x) * (dx (dx (UF f)) t x / K - mu ^ 2 * dx (psiF f) t x / K) :=
    ((hX sxx t x).neg.mul (((hX sdU t x).div_const K).sub
      (((hX sp t x).const_mul (mu ^ 2)).div_const K))).deriv
  have ea : dt (fun t x => -(mu ^ 2 / K) * psiF f t x) t x = -(mu ^ 2 / K) * dt (psiF f) t x :=
    ((hT sp t x).const_mul (-(mu ^ 2 / K))).deriv
  have eb : dx (fun t x => -(UF f t x * dx (dx f.xi) t x) / K - mu ^ 2 / K * (psiF f t x * dx f.xi t x)) t x
      = -(dx (UF f) t x * dx (dx f.xi) t x + UF f t x * dx (dx (dx f.xi)) t x) / K
        - mu ^ 2 / K * (dx (psiF f) t x * dx f.xi t x + psiF f t x * dx (dx f.xi) t x) :=
    ((((hX sU t x).mul (hX sxxx t x)).neg.div_const K).sub
      (((hX sp t x).mul (hX sxx t x)).const_mul (mu ^ 2 / K))).deriv
  have ec1 : dx (fun t x => -UF f t x / K) = fun t x => -dx (UF f) t x / K := by
    funext t x; exact ((hX sU t x).neg.div_const K).deriv
  have ec2 : dt (fun t x => -dx (UF f) t x / K) t x = -dt (dx (UF f)) t x / K :=
    ((hT sdU t x).neg.div_const K).deriv
  have ed1 : dx (fun t x => -(UF f t x * dx f.xi t x) / K)
      = fun t x => -(dx (UF f) t x * dx f.xi t x + UF f t x * dx (dx f.xi) t x) / K := by
    funext t x; exact (((hX sU t x).mul (hX sxx t x)).neg.div_const K).deriv
  have ed2 : dx (fun t x => -(dx (UF f) t x * dx f.xi t x + UF f t x * dx (dx f.xi) t x) / K) t x
      = -((dx (dx (UF f)) t x * dx f.xi t x + dx (UF f) t x * dx (dx f.xi) t x)
          + (dx (UF f) t x * dx (dx f.xi) t x + UF f t x * dx (dx (dx f.xi)) t x)) / K :=
    ((((hX sdU t x).mul (hX sxx t x)).add ((hX sU t x).mul (hX sxxx t x))).neg.div_const K).deriv
  simp only [ELgen1, Nch_form h, Pf_xi, Pf_xit, Pf_xix h, Pf_xixt h, Pf_xixx h, ec1, ed1]
  rw [eN, eJ, ea, eb, ec2, ed2]
  ring


end FPC1A4
