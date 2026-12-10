import FPC1_A14

/-!
FPC1 addendum A14, MUTATE twin G-M1 (must FAIL to compile). Carl's decision (2026-12-10). Information only; adopts
nothing; changes no gate word. Imports the main file's olean; every definition is A10's.
Planted error: charge constancy claimed across the two disjoint open intervals Ioo 0 1 and Ioo 2 3 WITHOUT
connectedness, "proved" by the main file's own G2 theorem (`charge_const_I`) with the connectedness premise filled
by the connectedness of one interval. (The claim is false: `charge_not_const_disconnected`.)
-/

open Set

namespace FPC1A14

open FPC1A10

theorem charge_const_disjoint_M1 {f f' f'' a a' tau v v' : ℝ → ℝ}
    (hf : ∀ q, HasDerivAt f (f' q) q) (hf' : ∀ q, HasDerivAt f' (f'' q) q)
    (ha : ∀ t ∈ Ioo (0 : ℝ) 1 ∪ Ioo 2 3, 0 < a t) (hda : ∀ t ∈ Ioo (0 : ℝ) 1 ∪ Ioo 2 3, HasDerivAt a (a' t) t)
    (htau : ∀ t ∈ Ioo (0 : ℝ) 1 ∪ Ioo 2 3, HasDerivAt tau (v t) t)
    (hv : ∀ t ∈ Ioo (0 : ℝ) 1 ∪ Ioo 2 3, HasDerivAt v (v' t) t)
    (hEL : ∀ t ∈ Ioo (0 : ℝ) 1 ∪ Ioo 2 3, ELtau (Lred f) a tau t = 0) :
    a (1 / 2) ^ 3 * nF f a tau (1 / 2) = a (5 / 2) ^ 3 * nF f a tau (5 / 2) :=
  charge_const_I hf hf' (isOpen_Ioo.union isOpen_Ioo) ha hda htau hv (by exact isPreconnected_Ioo (a := (0 : ℝ)) (b := 1)) hEL
    (Or.inl ⟨by norm_num, by norm_num⟩) (Or.inr ⟨by norm_num, by norm_num⟩)

end FPC1A14
