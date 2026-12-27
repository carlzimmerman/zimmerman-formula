import LCC18_Statement
import LCC15_Flat
/-! What a world made of flat sheets with straight axes holds, told by the time s and the height x alone. Names as in LCC15, b now the mean length along the sheets; new: psi, its beat Pi and its slope U. -/
open MeasureTheory Set
open scoped ContDiff
namespace LCC18
open LCC1 LCC2 LCC3 LCC13 LCC15

variable {k : ℕ}
section names
variable (S : Story k)
/-- the mean length along the sheets, b; r = a/b; B = log b; psi -/
noncomputable def Lb (s x : ℝ) : ℝ := side S (pt s x)
noncomputable def Lr (s x : ℝ) : ℝ := La S s x / Lb S s x
noncomputable def LB (s x : ℝ) : ℝ := Real.log (Lb S s x)
noncomputable def Lz (s x : ℝ) : ℝ := wave S (pt s x)
/-- the flux per coordinate area -/
noncomputable def LP (s x : ℝ) : ℝ := La S s x * Lb S s x ^ 2 * S.F.P (pt s x) 0
/-- how much faster it grows across than along on the mean: (k^1_1 - (k^2_2 + k^3_3)/2)/3, times b^3 -/
noncomputable def LQ (s x : ℝ) : ℝ := (S.mb (pt s x) 0 0 - (S.mb (pt s x) 1 1 + S.mb (pt s x) 2 2) / 2) / 3 * Lb S s x ^ 3
/-- the wave's beat Pi: (k^2_2 - k^3_3)/2, times b^3; the wave's slope U = psi'/r -/
noncomputable def LZ (s x : ℝ) : ℝ := (S.mb (pt s x) 1 1 - S.mb (pt s x) 2 2) / 2 * Lb S s x ^ 3
noncomputable def LU (s x : ℝ) : ℝ := deriv (Lz S s) x / Lr S s x
/-- the slice's volume over A^2 -/
noncomputable def LV (A s : ℝ) : ℝ := Rd A fun x => Lr S s x * Lb S s x ^ 3
/-- the momentum of a bit per rest mass, over r; its energy per rest mass -/
noncomputable def Lw (j : Fin k) (s q : ℝ) : ℝ := S.mom j (pt s q) 0 / Lr S s (LX S j s q)
noncomputable def Lg (j : Fin k) (s q : ℝ) : ℝ := √(1 + Lw S j s q ^ 2 / Lb S s (LX S j s q) ^ 2)
end names
end LCC18
