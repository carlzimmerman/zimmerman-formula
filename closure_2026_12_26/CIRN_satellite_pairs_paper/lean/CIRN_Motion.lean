/-
CIRN_Motion: what the big galaxy's own motion does to pairs of its satellites (paper CIRN, sections 4 and 5).
Certifies the mathematics only: no measurement, no simulated sky, no fit and no verdict. All speeds are along the line of sight. The big galaxy's own motion w includes the error of its redshift, since both enter alike.
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* are FITTED.
-/
import Mathlib
import CIRN_Disc
open Real MeasureTheory Set ProbabilityTheory
open scoped RealInnerProductSpace
namespace CIRN
noncomputable section

/-- share of the counted cases in which `hit` holds -/
def shareOf {W : Type*} [MeasurableSpace W] (m : Measure W) (counted hit : Set W) : ℝ := m.real (counted ∩ hit) / m.real counted
/-- The motions behind one pair: p.1 the big galaxy's own, p.2.1 and p.2.2 those of its two companions. Counted: both companions differ from the big galaxy by more than lo and less than hi. -/
def Counted (lo hi : ℝ) : Set (ℝ × ℝ × ℝ) := {p | (lo < |p.2.1 - p.1| ∧ |p.2.1 - p.1| < hi) ∧ lo < |p.2.2 - p.1| ∧ |p.2.2 - p.1| < hi}
/-- seen from the big galaxy one comes nearer and the other goes away -/
def Against : Set (ℝ × ℝ × ℝ) := {p | (p.2.1 - p.1) * (p.2.2 - p.1) < 0}
def SameWay : Set (ℝ × ℝ × ℝ) := {p | 0 < (p.2.1 - p.1) * (p.2.2 - p.1)}

/-! ### It drops out of D where nothing circles -/
/-- If the motions have nothing to do with the angle, the share is the same at all angles. -/
theorem same_at_all_angles {W : Type*} [MeasurableSpace W] (al : Measure ℝ) [SFinite al] (mo : Measure W) [SFinite mo] {A : Set ℝ} (hA : al.real A ≠ 0) (counted hit : Set W) :
    shareOf (al.prod mo) (A ×ˢ counted) (univ ×ˢ hit) = shareOf mo counted hit := by
  unfold shareOf
  rw [Set.prod_inter_prod, inter_univ, measureReal_prod_prod, measureReal_prod_prod, mul_div_mul_left _ _ hA]

/-- D is zero for every law `mo` of the big galaxies' own motions, of the redshift errors and of the companions' speeds, and for every law `al` of the angles, as long as the two have nothing to do with each other. -/
theorem own_motion_drops_out (al : Measure ℝ) [SFinite al] (mo : Measure (ℝ × ℝ × ℝ)) [SFinite mo] {opposite across : Set ℝ} (h1 : al.real opposite ≠ 0) (h2 : al.real across ≠ 0) (lo hi : ℝ) :
    shareOf (al.prod mo) (opposite ×ˢ Counted lo hi) (univ ×ˢ Against) - shareOf (al.prod mo) (across ×ˢ Counted lo hi) (univ ×ˢ Against) = 0 := by
  rw [same_at_all_angles al mo h1, same_at_all_angles al mo h2, sub_self]

/-- Where satellites do circle, it cannot turn a direction round as long as it is smaller than the lowest speed counted (35.4 km/s in the paper). -/
theorem no_turning_round {v1 v2 w lo : ℝ} (hw : |w| ≤ lo) (h1 : lo < |v1 - w|) (h2 : lo < |v2 - w|) : (v1 - w) * (v2 - w) < 0 ↔ v1 * v2 < 0 := by
  obtain ⟨a, b⟩ := abs_le.1 hw
  rcases lt_abs.1 h1 with p | p <;> rcases lt_abs.1 h2 with q | q
  · exact ⟨fun h => absurd h (by nlinarith), fun h => absurd h (by nlinarith)⟩
  · exact ⟨fun _ => by nlinarith, fun _ => by nlinarith⟩
  · exact ⟨fun _ => by nlinarith, fun _ => by nlinarith⟩
  · exact ⟨fun h => absurd h (by nlinarith), fun h => absurd h (by nlinarith)⟩

/-! ### It lowers the share that move against each other, at every angle -/
theorem measurable_band {X : Type*} [MeasurableSpace X] {f : X → ℝ} (hf : Measurable f) (lo hi : ℝ) : MeasurableSet {x | lo < f x ∧ f x < hi} := hf measurableSet_Ioo
theorem measurable_counted (lo hi : ℝ) : MeasurableSet (Counted lo hi) :=
  (measurable_band (f := fun p : ℝ × ℝ × ℝ => |p.2.1 - p.1|) (by fun_prop) lo hi).inter (measurable_band (f := fun p : ℝ × ℝ × ℝ => |p.2.2 - p.1|) (by fun_prop) lo hi)
theorem measurable_against : MeasurableSet Against := measurableSet_lt (by fun_prop) (by fun_prop)
theorem measurable_sameway : MeasurableSet SameWay := measurableSet_lt (by fun_prop) (by fun_prop)

theorem products_below_squares (x y : ENNReal) : x * y + y * x ≤ x * x + y * y := by
  rcases le_total x y with h | h
  · obtain ⟨d, rfl⟩ := exists_add_of_le h
    calc x * (x + d) + (x + d) * x = x * x + x * x + x * d + d * x := by ring
      _ ≤ x * x + x * x + x * d + d * x + d * d := le_self_add
      _ = x * x + (x + d) * (x + d) := by ring
  · obtain ⟨d, rfl⟩ := exists_add_of_le h
    calc (y + d) * y + y * (y + d) = y * y + y * y + d * y + y * d := by ring
      _ ≤ y * y + y * y + d * y + y * d + d * d := le_self_add
      _ = (y + d) * (y + d) + y * y := by ring

/-- For one motion w of the big galaxy: two companions with speeds of one and the same law, each by itself. -/
theorem one_galaxy (mu : Measure ℝ) [IsProbabilityMeasure mu] {lo hi : ℝ} (h : 0 ≤ lo) (w : ℝ) :
    (mu.prod mu) (Prod.mk w ⁻¹' (Counted lo hi ∩ Against)) ≤ (mu.prod mu) (Prod.mk w ⁻¹' (Counted lo hi ∩ SameWay)) := by
  set U : Set ℝ := {v | lo < v - w ∧ v - w < hi} with hU
  set B : Set ℝ := {v | lo < w - v ∧ w - v < hi} with hB
  have e1 : Prod.mk w ⁻¹' (Counted lo hi ∩ Against) ⊆ U ×ˢ B ∪ B ×ˢ U := by
    rintro ⟨a, b⟩ ⟨⟨⟨a1, a2⟩, b1, b2⟩, k⟩
    change lo < |a - w| at a1; change |a - w| < hi at a2; change lo < |b - w| at b1; change |b - w| < hi at b2; change (a - w) * (b - w) < 0 at k
    rcases mul_neg_iff.1 k with ⟨p, q⟩ | ⟨p, q⟩
    · left; rw [abs_of_pos p] at a1 a2; rw [abs_of_neg q] at b1 b2
      exact ⟨⟨a1, a2⟩, by constructor <;> linarith⟩
    · right; rw [abs_of_neg p] at a1 a2; rw [abs_of_pos q] at b1 b2
      exact ⟨by constructor <;> linarith, ⟨b1, b2⟩⟩
  have e2 : U ×ˢ U ∪ B ×ˢ B ⊆ Prod.mk w ⁻¹' (Counted lo hi ∩ SameWay) := by
    rintro ⟨a, b⟩ (⟨⟨a1, a2⟩, b1, b2⟩ | ⟨⟨a1, a2⟩, b1, b2⟩)
    · simp only at a1 a2 b1 b2
      have pa : 0 < a - w := by linarith
      have pb : 0 < b - w := by linarith
      refine ⟨⟨⟨?_, ?_⟩, ?_, ?_⟩, mul_pos pa pb⟩ <;> simp only [abs_of_pos pa, abs_of_pos pb] <;> assumption
    · simp only at a1 a2 b1 b2
      have pa : a - w < 0 := by linarith
      have pb : b - w < 0 := by linarith
      refine ⟨⟨⟨?_, ?_⟩, ?_, ?_⟩, mul_pos_of_neg_of_neg pa pb⟩ <;> simp only [abs_of_neg pa, abs_of_neg pb] <;> linarith
  have dj : Disjoint (U ×ˢ U) (B ×ˢ B) := Set.disjoint_left.2 fun x p q => by
    have := p.1.1; have := q.1.1; linarith
  have mB : MeasurableSet B := measurable_band (f := fun v : ℝ => w - v) (by fun_prop) lo hi
  calc (mu.prod mu) (Prod.mk w ⁻¹' (Counted lo hi ∩ Against)) ≤ (mu.prod mu) (U ×ˢ B ∪ B ×ˢ U) := measure_mono e1
    _ ≤ (mu.prod mu) (U ×ˢ B) + (mu.prod mu) (B ×ˢ U) := measure_union_le _ _
    _ = mu U * mu B + mu B * mu U := by rw [Measure.prod_prod, Measure.prod_prod]
    _ ≤ mu U * mu U + mu B * mu B := products_below_squares _ _
    _ = (mu.prod mu) (U ×ˢ U ∪ B ×ˢ B) := by rw [measure_union dj (mB.prod mB), Measure.prod_prod, Measure.prod_prod]
    _ ≤ _ := measure_mono e2

/-- Whatever the law `nu` of the big galaxies' own motions and the law `mu` of the companions' speeds: against each other is never commoner than the same way. -/
theorem against_not_commoner (nu mu : Measure ℝ) [IsProbabilityMeasure nu] [IsProbabilityMeasure mu] {lo hi : ℝ} (h : 0 ≤ lo) :
    (nu.prod (mu.prod mu)) (Counted lo hi ∩ Against) ≤ (nu.prod (mu.prod mu)) (Counted lo hi ∩ SameWay) := by
  rw [Measure.prod_apply ((measurable_counted lo hi).inter measurable_against), Measure.prod_apply ((measurable_counted lo hi).inter measurable_sameway)]
  exact lintegral_mono fun w => one_galaxy mu h w

theorem two_ways (m : Measure (ℝ × ℝ × ℝ)) [IsFiniteMeasure m] {lo hi : ℝ} (h : 0 ≤ lo) : m.real (Counted lo hi) = m.real (Counted lo hi ∩ Against) + m.real (Counted lo hi ∩ SameWay) := by
  rw [← measureReal_union]
  · congr 1
    ext p
    constructor
    · intro q
      have a : p.2.1 - p.1 ≠ 0 := abs_pos.1 (lt_of_le_of_lt h q.1.1)
      have b : p.2.2 - p.1 ≠ 0 := abs_pos.1 (lt_of_le_of_lt h q.2.1)
      rcases lt_or_gt_of_ne (mul_ne_zero a b) with k | k
      · exact Or.inl ⟨q, k⟩
      · exact Or.inr ⟨q, k⟩
    · rintro (q | q) <;> exact q.1
  · exact Set.disjoint_left.2 fun p a b => absurd (show (p.2.1 - p.1) * (p.2.2 - p.1) < 0 from a.2) (not_lt.2 (show 0 < (p.2.1 - p.1) * (p.2.2 - p.1) from b.2).le)
  · exact (measurable_counted lo hi).inter measurable_sameway

/-- "A big galaxy that moves itself would lower all points alike": the share against each other is at most one half, at every angle. -/
theorem own_motion_lowers (nu mu : Measure ℝ) [IsProbabilityMeasure nu] [IsProbabilityMeasure mu] {lo hi : ℝ} (h : 0 ≤ lo) (hc : (nu.prod (mu.prod mu)).real (Counted lo hi) ≠ 0) :
    shareOf (nu.prod (mu.prod mu)) (Counted lo hi) Against ≤ 1 / 2 := by
  have a := ENNReal.toReal_mono (measure_ne_top _ _) (against_not_commoner nu mu (hi := hi) h)
  have b := two_ways (nu.prod (mu.prod mu)) (hi := hi) h
  have c : 0 < (nu.prod (mu.prod mu)).real (Counted lo hi) := lt_of_le_of_ne measureReal_nonneg hc.symm
  unfold shareOf
  rw [div_le_iff₀ c]
  change (nu.prod (mu.prod mu)).real _ ≤ (nu.prod (mu.prod mu)).real _ at a
  linarith

/-- "When it moves, they all seem to share a motion the other way": the share that move the same way is at least one half. -/
theorem own_motion_shared (nu mu : Measure ℝ) [IsProbabilityMeasure nu] [IsProbabilityMeasure mu] {lo hi : ℝ} (h : 0 ≤ lo) (hc : (nu.prod (mu.prod mu)).real (Counted lo hi) ≠ 0) :
    1 / 2 ≤ shareOf (nu.prod (mu.prod mu)) (Counted lo hi) SameWay := by
  have a := own_motion_lowers nu mu (hi := hi) h hc
  have b := two_ways (nu.prod (mu.prod mu)) (hi := hi) h
  unfold shareOf at *
  have : (nu.prod (mu.prod mu)).real (Counted lo hi ∩ SameWay) / (nu.prod (mu.prod mu)).real (Counted lo hi) = 1 - (nu.prod (mu.prod mu)).real (Counted lo hi ∩ Against) / (nu.prod (mu.prod mu)).real (Counted lo hi) := by
    rw [eq_sub_iff_add_eq, ← add_div, add_comm, ← b, div_self hc]
  rw [this]; linarith

end
end CIRN
