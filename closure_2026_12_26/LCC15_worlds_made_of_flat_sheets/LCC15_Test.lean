import LCC15_Size
/-! What is small against every test is small everywhere; what tests read at two sets of places that lie close to each other. -/
open MeasureTheory Set Filter Topology
namespace LCC15
variable {A : ℝ}

/-- a slope that sums to nothing round the circle is the slope of a test -/
lemma Tst.prim {φ' : ℝ → ℝ} (hc : Continuous φ') (hp : Function.Periodic φ' A) (h0 : Rd A φ' = 0) : Tst A (fun x => ∫ y in (0 : ℝ)..x, φ' y) φ' where
  d x := intervalIntegral.integral_hasDerivAt_right (ii hc _ _) (hc.stronglyMeasurableAtFilter _ _) hc.continuousAt
  c := hc
  p x := by
    show ∫ y in (0 : ℝ)..(x + A), φ' y = ∫ y in (0 : ℝ)..x, φ' y
    rw [← intervalIntegral.integral_add_adjacent_intervals (ii hc 0 x) (ii hc x (x + A)), hp.intervalIntegral_add_eq x 0, zero_add]
    unfold Rd at h0; rw [h0, add_zero]

/-- the sum of what is nowhere below zero and somewhere above -/
lemma Rd_pos (hA : 0 < A) {f : ℝ → ℝ} (hc : Continuous f) (h0 : ∀ x, 0 ≤ f x) {x : ℝ} (hx : x ∈ Icc 0 A) (h : 0 < f x) : 0 < Rd A f := by
  refine intervalIntegral.integral_pos hA hc.continuousOn (fun y _ => h0 y) ⟨x, hx, h⟩
/-- nowhere below zero, nothing in the sum: nothing anywhere -/
lemma Rd_zero (hA : 0 < A) {f : ℝ → ℝ} (hc : Continuous f) (hp : Function.Periodic f A) (h0 : ∀ x, 0 ≤ f x) (h : Rd A f = 0) (x : ℝ) : f x = 0 := by
  obtain ⟨y, hy, e⟩ := inbox hA hp x
  rw [e]; by_contra n
  exact absurd h (Rd_pos hA hc h0 hy (lt_of_le_of_ne (h0 y) (Ne.symm n))).ne'

/-- WHAT IS SMALL AGAINST THE SLOPE OF EVERY TEST IS ONE NUMBER, NEARLY: tests of size 2 are enough -/
lemma osc_weak (hA : 0 < A) {ρ : ℝ → ℝ} (hc : Continuous ρ) (hp : Function.Periodic ρ A) {K : ℝ} (h : ∀ φ φ', Tst A φ φ' → Sz A φ φ' 2 → |Rd A (fun x => ρ x * φ' x)| ≤ K) (x y : ℝ) : |ρ x - ρ y| ≤ K := by
  obtain ⟨a, ha, top⟩ := isCompact_Icc.exists_isMaxOn (nonempty_Icc.2 hA.le) hc.continuousOn (f := ρ)
  obtain ⟨b, hb, bot⟩ := isCompact_Icc.exists_isMinOn (nonempty_Icc.2 hA.le) hc.continuousOn (f := ρ)
  have up : ∀ z, ρ z ≤ ρ a := fun z => by obtain ⟨y, hy, e⟩ := inbox hA hp z; rw [e]; exact top hy
  have lo : ∀ z, ρ b ≤ ρ z := fun z => by obtain ⟨y, hy, e⟩ := inbox hA hp z; rw [e]; exact bot hy
  have key : ρ a - ρ b ≤ K := by
    refine le_of_forall_pos_le_add fun d d0 => ?_
    set u : ℝ → ℝ := fun z => max (ρ z - (ρ a - d / 2)) 0 with hu
    set v : ℝ → ℝ := fun z => max (ρ b + d / 2 - ρ z) 0 with hv
    have cu : Continuous u := (hc.sub continuous_const).max continuous_const
    have cv : Continuous v := (continuous_const.sub hc).max continuous_const
    have pu : Function.Periodic u A := fun z => by simp only [hu, hp z]
    have pv : Function.Periodic v A := fun z => by simp only [hv, hp z]
    have u0 : ∀ z, 0 ≤ u z := fun z => le_max_right _ _
    have v0 : ∀ z, 0 ≤ v z := fun z => le_max_right _ _
    have U : 0 < Rd A u := Rd_pos hA cu u0 ha (lt_max_of_lt_left (by linarith))
    have V : 0 < Rd A v := Rd_pos hA cv v0 hb (lt_max_of_lt_left (by linarith))
    have cφ : Continuous fun z => (Rd A u)⁻¹ * u z - (Rd A v)⁻¹ * v z := by fun_prop
    have T := Tst.prim (A := A) (φ' := fun z => (Rd A u)⁻¹ * u z - (Rd A v)⁻¹ * v z) cφ (fun z => by simp only [pu z, pv z])
      (by rw [Rd_sub (by fun_prop) (by fun_prop), Rd_mul, Rd_mul, inv_mul_cancel₀ U.ne', inv_mul_cancel₀ V.ne', sub_self])
    have s : Rd A (fun z => |(Rd A u)⁻¹ * u z - (Rd A v)⁻¹ * v z|) ≤ 2 := by
      refine (Rd_mono hA.le cφ.abs (g := fun z => (Rd A u)⁻¹ * u z + (Rd A v)⁻¹ * v z) (by fun_prop) fun z => ?_).trans ?_
      · have a1 : 0 ≤ (Rd A u)⁻¹ * u z := mul_nonneg (inv_nonneg.2 U.le) (u0 z)
        have a2 : 0 ≤ (Rd A v)⁻¹ * v z := mul_nonneg (inv_nonneg.2 V.le) (v0 z)
        rw [abs_le]; constructor <;> linarith
      · rw [Rd_add (by fun_prop) (by fun_prop), Rd_mul, Rd_mul, inv_mul_cancel₀ U.ne', inv_mul_cancel₀ V.ne']; norm_num
    have b1 := h _ _ T ⟨fun z => by
      obtain ⟨y, hy, e⟩ := inbox hA T.p z
      have o := osc T (x := y) (y := 0) hy ⟨le_rfl, hA.le⟩
      simp only [intervalIntegral.integral_same, sub_zero] at o
      exact (congrArg abs e).trans_le (o.trans s), s⟩
    have low : ρ a - d / 2 - (ρ b + d / 2) ≤ Rd A fun x => ρ x * ((Rd A u)⁻¹ * u x - (Rd A v)⁻¹ * v x) := by
      have e : ρ a - d / 2 - (ρ b + d / 2) = Rd A fun x => (ρ a - d / 2) * ((Rd A u)⁻¹ * u x) - (ρ b + d / 2) * ((Rd A v)⁻¹ * v x) := by
        rw [Rd_sub (by fun_prop) (by fun_prop), Rd_mul, Rd_mul, Rd_mul, Rd_mul, inv_mul_cancel₀ U.ne', inv_mul_cancel₀ V.ne', mul_one, mul_one]
      rw [e]
      refine Rd_mono hA.le (by fun_prop) (hc.mul cφ) fun z => ?_
      have q1 : 0 ≤ (ρ z - (ρ a - d / 2)) * u z := by
        rcases le_total (ρ z - (ρ a - d / 2)) 0 with k | k
        · simp only [hu, max_eq_right k, mul_zero, le_refl]
        · exact mul_nonneg k (u0 z)
      have q2 : 0 ≤ (ρ b + d / 2 - ρ z) * v z := by
        rcases le_total (ρ b + d / 2 - ρ z) 0 with k | k
        · simp only [hv, max_eq_right k, mul_zero, le_refl]
        · exact mul_nonneg k (v0 z)
      have r1 := mul_nonneg (inv_nonneg.2 U.le) q1
      have r2 := mul_nonneg (inv_nonneg.2 V.le) q2
      nlinarith
    have := le_abs_self (Rd A fun x => ρ x * ((Rd A u)⁻¹ * u x - (Rd A v)⁻¹ * v x))
    linarith
  rw [abs_le]; constructor <;> linarith [up x, up y, lo x, lo y]

/-- a sum of |f| over a window of half width s round y -/
noncomputable def win (f : ℝ → ℝ) (s y : ℝ) : ℝ := ∫ z in (y - s)..(y + s), f z
lemma win_eq {f : ℝ → ℝ} (hf : Continuous f) (s y : ℝ) : win f s y = (∫ z in (0 : ℝ)..(y + s), f z) - ∫ z in (0 : ℝ)..(y - s), f z := by
  unfold win; rw [intervalIntegral.integral_interval_sub_left (ii hf _ _) (ii hf _ _)]
lemma win_tst {f : ℝ → ℝ} (hf : Continuous f) (hp : Function.Periodic f A) (s : ℝ) : Tst A (win f s) fun y => f (y + s) - f (y - s) where
  d y := by
    rw [show win f s = fun y => (∫ z in (0 : ℝ)..(y + s), f z) - ∫ z in (0 : ℝ)..(y - s), f z from funext (win_eq hf s)]
    have a : ∀ x, HasDerivAt (fun u => ∫ z in (0 : ℝ)..u, f z) (f x) x := fun x => intervalIntegral.integral_hasDerivAt_right (ii hf _ _) (hf.stronglyMeasurableAtFilter _ _) hf.continuousAt
    exact (a (y + s)).comp_add_const y s |>.sub ((a (y - s)).comp_sub_const y s)
  c := by fun_prop
  p y := by
    unfold win
    have := intervalIntegral.integral_comp_add_right (a := y - s) (b := y + s) f A
    rw [show y + A - s = y - s + A by ring, show y + A + s = y + s + A by ring, ← this]
    exact intervalIntegral.integral_congr fun z _ => hp z
/-- a window's sums, summed round: the width times the sum -/
lemma win_sum {f : ℝ → ℝ} (hf : Continuous f) (hp : Function.Periodic f A) (s : ℝ) : Rd A (win f s) = 2 * s * Rd A f := by
  have e : ∀ y, win f s y = ∫ z in (-s)..s, f (z + y) := fun y => by
    unfold win; rw [intervalIntegral.integral_comp_add_right (fun z => f z) y]; congr 1 <;> ring
  have sw : Rd A (win f s) = ∫ z in (-s)..s, ∫ y in (0 : ℝ)..A, f (z + y) := by
    unfold Rd; simp only [e]
    refine MeasureTheory.intervalIntegral_intervalIntegral_swap (F := fun y z => f (z + y)) ?_
    have c : Continuous (Function.uncurry fun y z : ℝ => f (z + y)) := hf.comp (continuous_snd.add continuous_fst)
    exact (c.continuousOn.integrableOn_compact (isCompact_uIcc.prod isCompact_uIcc)).mono_set (Set.prod_mono uIoc_subset_uIcc uIoc_subset_uIcc)
  rw [sw]
  have : ∀ z, ∫ y in (0 : ℝ)..A, f (z + y) = Rd A f := fun z => by
    rw [show (fun y => f (z + y)) = fun y => f (y + z) from funext fun y => by rw [add_comm]]; exact Rd_shift hp z
  simp only [this, intervalIntegral.integral_const, smul_eq_mul]; ring

variable {k : ℕ}
/-- what the weights m, times R, read of a function at the places X -/
noncomputable def Mat (A : ℝ) (m R X : Fin k → ℝ → ℝ) (φ : ℝ → ℝ) : ℝ := ∑ j, Rd A fun q => m j q * R j q * φ (X j q)
/-- what a slice reads of a test -/
noncomputable def Lin (A : ℝ) (F G φ φ' : ℝ → ℝ) : ℝ := Rd A fun x => F x * φ x + G x * φ' x

/-- TWO SETS OF PLACES CLOSE TO EACH OTHER read nearly the same of a test, if the first is nowhere crowded: R times the sum of a test that is not below zero is at least what the weights read of it -/
lemma transport (hA : 0 ≤ A) {m X1 X2 : Fin k → ℝ → ℝ} (m0 : ∀ j q, 0 ≤ m j q) (mc : ∀ j, Continuous (m j)) (c1 : ∀ j, Continuous (X1 j)) (c2 : ∀ j, Continuous (X2 j)) {s R : ℝ} (s0 : 0 ≤ s)
    (near : ∀ j q, m j q ≠ 0 → |X2 j q - X1 j q| ≤ s) (dens : ∀ φ φ', Tst A φ φ' → (∀ x, 0 ≤ φ x) → ∑ j, Rd A (fun q => m j q * φ (X1 j q)) ≤ R * Rd A φ) {φ φ' : ℝ → ℝ} (h : Tst A φ φ') :
    ∑ j, Rd A (fun q => m j q * |φ (X2 j q) - φ (X1 j q)|) ≤ 2 * s * R * Rd A fun x => |φ' x| := by
  have cφ := h.cont
  have T := win_tst (A := A) h.c.abs (fun x => by simp only [h.p' x]) s
  have cw := T.cont
  have w0 : ∀ y, 0 ≤ win (fun x => |φ' x|) s y := fun y => intervalIntegral.integral_nonneg (by linarith) fun z _ => abs_nonneg _
  have a := dens _ _ T w0
  rw [win_sum h.c.abs (fun x => by simp only [h.p' x])] at a
  refine le_trans ?_ (a.trans_eq (by ring))
  refine Finset.sum_le_sum fun j _ => ?_
  have := mc j; have := c1 j; have := c2 j
  refine Rd_mono hA (by fun_prop) (by fun_prop) fun q => ?_
  by_cases z : m j q = 0
  · rw [z, zero_mul, zero_mul]
  refine mul_le_mul_of_nonneg_left ?_ (m0 j q)
  have n := abs_le.1 (near j q z)
  rw [← intervalIntegral.integral_eq_sub_of_hasDerivAt (fun x _ => h.d x) (ii h.c _ _)]
  unfold win
  rcases le_total (X1 j q) (X2 j q) with l | l
  · refine (intervalIntegral.abs_integral_le_integral_abs l).trans (intervalIntegral.integral_mono_interval (by linarith) l (by linarith) (.of_forall fun x => abs_nonneg _) (ii h.c.abs _ _))
  · rw [intervalIntegral.integral_symm, abs_neg]
    refine (intervalIntegral.abs_integral_le_integral_abs l).trans (intervalIntegral.integral_mono_interval (by linarith) l (by linarith) (.of_forall fun x => abs_nonneg _) (ii h.c.abs _ _))
end LCC15
