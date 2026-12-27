import LCC15_Statement
import LCC15_Round
import LCC13_Names
/-! What a world made of flat sheets holds, told by the time s and the height x alone. -/
open MeasureTheory Set
open scoped ContDiff
namespace LCC15
open LCC1 LCC2 LCC3 LCC13

variable {k : ℕ}

/-- the event at the time s and the height x -/
def pt (s x : ℝ) : Event := Fin.cons s fun i : Fin 3 => if i = 0 then x else 0
lemma lane_pt (e : Event) : lane e = pt (e 0) (e 1) := rfl
@[simp] lemma pt0 (s x : ℝ) : pt s x 0 = s := rfl
@[simp] lemma pt1 (s x : ℝ) : pt s x 1 = x := rfl

section names
variable (S : Story k)
/-- lengths across the sheets and along them, a and b; their ratio r; B = log b -/
noncomputable def La (s x : ℝ) : ℝ := √(S.h (pt s x) 0 0)
noncomputable def Lb (s x : ℝ) : ℝ := √(S.h (pt s x) 1 1)
noncomputable def Lr (s x : ℝ) : ℝ := La S s x / Lb S s x
noncomputable def LB (s x : ℝ) : ℝ := Real.log (Lb S s x)
/-- clock's rate, the push's potential, the flux per coordinate area -/
noncomputable def LN (s x : ℝ) : ℝ := S.N (pt s x)
noncomputable def LY (s x : ℝ) : ℝ := S.Y (pt s x)
noncomputable def LP (s x : ℝ) : ℝ := La S s x * Lb S s x ^ 2 * S.F.P (pt s x) 0
/-- how much faster it grows across than along: s = (k^1_1 - k^2_2)/3, times b^3 -/
noncomputable def LQ (s x : ℝ) : ℝ := (S.mb (pt s x) 0 0 - S.mb (pt s x) 1 1) / 3 * Lb S s x ^ 3
/-- the bending's trace, the same all over the slice -/
noncomputable def Lk (s : ℝ) : ℝ := S.grow (pt s 0)
/-- the slice's volume over A^2 -/
noncomputable def LV (A s : ℝ) : ℝ := Rd A fun x => Lr S s x * Lb S s x ^ 3
/-- where the bit with the number q stands; its momentum per rest mass, over r; its energy per rest mass -/
noncomputable def LX (j : Fin k) (s q : ℝ) : ℝ := q + S.F.v j (pt s q) 0
noncomputable def Lw (j : Fin k) (s q : ℝ) : ℝ := S.mom j (pt s q) 0 / Lr S s (LX S j s q)
noncomputable def Lg (j : Fin k) (s q : ℝ) : ℝ := √(1 + Lw S j s q ^ 2 / Lb S s (LX S j s q) ^ 2)
end names
/-- rest mass and charge of the bit with the number q -/
noncomputable def Km (K : Fin k → Kind) (j : Fin k) (q : ℝ) : ℝ := (K j).M (place (pt 0 q))
noncomputable def Kc (K : Fin k → Kind) (j : Fin k) (q : ℝ) : ℝ := (K j).m (place (pt 0 q))
end LCC15
