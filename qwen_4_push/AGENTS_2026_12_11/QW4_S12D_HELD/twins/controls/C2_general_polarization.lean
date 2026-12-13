/-
C2 — CONTROL for TW2.  The unmutated statements: the contracted Bianchi identity
and the reaction-divergence theorem hold at GENERAL polarization (ten perturbation
components, general wave covector).  Must compile.
-/
import S12dCov

namespace QW4S12D

theorem c2_bianchi_general (p : Covector)
    (h00 h01 h02 h03 h11 h12 h13 h22 h23 h33 : ℝ) (jj : Fin 4) :
    (∑ s, raised p s * einstein2 p (genTensor h00 h01 h02 h03 h11 h12 h13 h22 h23 h33) s jj) = 0 :=
  bianchi_general p h00 h01 h02 h03 h11 h12 h13 h22 h23 h33 jj

theorem c2_christoffel_ricci (p : Covector)
    (h00 h01 h02 h03 h11 h12 h13 h22 h23 h33 : ℝ) (ii jj : Fin 4) :
    ricci2 p (genTensor h00 h01 h02 h03 h11 h12 h13 h22 h23 h33) ii jj =
      ∑ s, (-p s * christoffel2 p (genTensor h00 h01 h02 h03 h11 h12 h13 h22 h23 h33) s ii jj
        + p jj * christoffel2 p (genTensor h00 h01 h02 h03 h11 h12 h13 h22 h23 h33) s ii s) :=
  ricci_from_christoffel_general p h00 h01 h02 h03 h11 h12 h13 h22 h23 h33 ii jj

end QW4S12D
