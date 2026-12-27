import LCC13_Weak3
/-! From changes that are zero outside a bounded piece of space-time to equations on every slice of a box with glued sides. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC13
open LCC1 LCC2 LCC3
open LCC9 (Glued cube)

/-- WHAT THE ACTION SAYS ON A SLICE. The action's first change with every smooth change f of a field that is zero outside a bounded piece of space-time is zero; then for every change f that fits the box and has one continuous slope, the sum over the box of b 0 (f) changes in time
as the rest of the action's first change says. v j e: the way from e to the place of the matter that belongs to e -/
theorem slices {k : ℕ} {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] [FiniteDimensional ℝ E] {J : Set ℝ} (hJ : IsOpen J) {A : ℝ} (hA : 0 < A)
    {a : Event → E →L[ℝ] ℝ} {b : Fin 4 → Event → E →L[ℝ] ℝ} {c : Fin k → Event → E →L[ℝ] ℝ} {v : Fin k → Event → Space}
    (ca : ∀ e, e 0 ∈ J → ContinuousAt a e) (cb : ∀ i e, e 0 ∈ J → ContinuousAt (b i) e) (cc : ∀ j e, e 0 ∈ J → ContinuousAt (c j) e) (cv : ∀ j e, e 0 ∈ J → ContinuousAt (v j) e)
    (ga : Glued A a) (gb : ∀ i, Glued A (b i)) (gc : ∀ j, Glued A (c j)) (gv : ∀ j, Glued A (v j))
    (W : ∀ f : Event → E, Bump J f → (∫ e, (a e (f e) + ∑ i, b i e (fderiv ℝ f e (Pi.single i 1)))) - ∑ j, ∫ e, c j e (f (spot (v j) e)) = 0)
    {f : Event → E} (hf : ∀ e, e 0 ∈ J → ContDiffAt ℝ 1 f e) (gf : Glued A f) {t : ℝ} (ht : t ∈ J) :
    HasDerivAt (fun t => ∫ x in cube A, b 0 (Fin.cons t x) (f (Fin.cons t x)))
      ((∫ x in cube A, (a (Fin.cons t x) (f (Fin.cons t x)) + ∑ i, b i (Fin.cons t x) (fderiv ℝ f (Fin.cons t x) (Pi.single i 1))))
        - ∑ j, ∫ x in cube A, c j (Fin.cons t x) (f (spot (v j) (Fin.cons t x)))) t := slices' hJ hA ca cb cc cv ga gb gc gv W hf gf ht
end LCC13
