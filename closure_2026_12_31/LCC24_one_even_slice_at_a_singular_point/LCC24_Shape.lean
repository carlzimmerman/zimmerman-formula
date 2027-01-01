import LCC24_Point
import LCC24_Space

/-!
# LCC24, beyond the brief: the gap and the rule in terms of the shape of the slice alone

No tested equation is used to say what an even slice is: it is a surface t = f(x), twice smooth, with a slope below one and with the trace of
its bending zero, at every event that is not singular.
1. Each singular event pulls on such a slice with one number of its own. The rule is: all these numbers are zero.
2. Flat space-time with one singular event p: there are exactly two even slices for every far time but that of p, of whatever shape.
3. With the rule there is exactly one, for any finite set of singular events.
Information only; adopts nothing; moves no gate word.
-/

open MeasureTheory Set Filter Topology Metric
open scoped ContDiff NNReal Gradient InnerProductSpace

namespace LCC24

set_option linter.unusedSectionVars false

noncomputable section

section general

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E] [CompleteSpace E]
  [MeasurableSpace E] [BorelSpace E]

/-- An even slice of flat space-time without the events S: the graph of a continuous f, twice smooth with a slope below one and with the
trace of its bending zero at each of its events that is not in S. Nothing is said about its events in S. -/
structure EvenSlice (S : Set (E × ℝ)) (f : E → ℝ) : Prop where
  cont : Continuous f
  smooth : ∀ x, (x, f x) ∉ S → ContDiffAt ℝ 2 f x
  space : ∀ x, (x, f x) ∉ S → ‖∇ f x‖ < 1
  even : ∀ x, (x, f x) ∉ S → ∀ B, IsBending f x B → LinearMap.trace ℝ E B.toLinearMap = 0

/-- c lists the pulls on the slice f: div A(grad f) is the sum, over the places x in P, of c x times a unit source at x -/
def Pulls (P : Finset E) (f : E → ℝ) (c : E → ℝ) : Prop := ∀ φ : E → ℝ, ContDiff ℝ ∞ φ → HasCompactSupport φ →
  ∫ x, ⟪flux (∇ f x), ∇ φ x⟫_ℝ = -∑ x ∈ P, c x * φ x

theorem places_finite {S : Set (E × ℝ)} (hS : S.Finite) (f : E → ℝ) : {x | (x, f x) ∈ S}.Finite :=
  hS.preimage fun _ _ _ _ h => (Prod.ext_iff.mp h).1

theorem EvenSlice.slice {S : Set (E × ℝ)} {f : E → ℝ} (h : EvenSlice S f) (hP : {x | (x, f x) ∈ S}.Countable) : Slice S f :=
  ⟨h.cont, hP, fun x hx => (h.smooth x hx).differentiableAt (by norm_num), h.space⟩

/-- an even slice by shape is what part B calls even without the rule -/
theorem evenSlice_iff {S : Set (E × ℝ)} {f : E → ℝ} (hP : {x | (x, f x) ∈ S}.Finite) :
    EvenSlice S f ↔ Slice S f ∧ EvenWithoutRule S f ∧ ∀ x, (x, f x) ∉ S → ContDiffAt ℝ 2 f x := by
  constructor
  · intro h
    have h1 := h.slice hP.countable
    exact ⟨h1, (without_rule_iff h1 hP h.smooth).mpr h.even, h.smooth⟩
  · rintro ⟨h1, h2, h3⟩
    exact ⟨h1.cont, h3, h1.space, (without_rule_iff h1 hP h3).mp h2⟩

/-- a test that is one at x and zero at the other places -/
theorem test_bump (P : Finset E) (x : E) :
    ∃ χ : E → ℝ, ContDiff ℝ ∞ χ ∧ HasCompactSupport χ ∧ χ x = 1 ∧ ∀ y ∈ P, y ≠ x → χ y = 0 := by
  have h1 : ((P : Set E) \ {x})ᶜ ∈ 𝓝 x := (P.finite_toSet.sdiff).isClosed.isOpen_compl.mem_nhds fun h => h.2 rfl
  obtain ⟨χ, h2, h3, h4, -, h5⟩ := exists_contDiff_tsupport_subset (n := ⊤) h1
  exact ⟨χ, h4, h3, h5, fun y hy hne => image_eq_zero_of_notMem_tsupport fun h => h2 h ⟨hy, hne⟩⟩

theorem test_shift {F : E → E} (hF : LocallyIntegrable F volume) {φ χ : E → ℝ} (h1 : ContDiff ℝ ∞ φ) (h2 : HasCompactSupport φ)
    (h3 : ContDiff ℝ ∞ χ) (h4 : HasCompactSupport χ) (k : ℝ) :
    ∫ x, ⟪F x, ∇ (fun y => φ y + k * χ y) x⟫_ℝ = (∫ x, ⟪F x, ∇ φ x⟫_ℝ) + k * (∫ x, ⟪F x, ∇ χ x⟫_ℝ) := by
  have hI : ∀ ψ : E → ℝ, ContDiff ℝ ∞ ψ → HasCompactSupport ψ → Integrable fun x => fderiv ℝ ψ x (F x) := fun ψ h5 h6 => by
    obtain ⟨K, hK⟩ := h5.lipschitzWith_of_hasCompactSupport h6 (by simp)
    simpa using test_integrable hF (locallyIntegrable_const (0 : ℝ)) hK h6
  simp only [inner_grad]
  rw [← integral_const_mul]
  refine Eq.trans ?_ (integral_add (hI φ h1 h2) ((hI χ h3 h4).const_mul k))
  refine integral_congr_ae (ae_of_all _ fun x => ?_)
  have h5 := (h1.differentiable (by simp) x).hasFDerivAt.fun_add ((h3.differentiable (by simp) x).hasFDerivAt.const_mul k)
  simp only
  rw [h5.fderiv]; rfl

/-- **Each singular point pulls with a number of its own.** -/
theorem pulls_exist {S : Set (E × ℝ)} {f : E → ℝ} (e : EvenWithoutRule S f) {P : Finset E} (hP : ∀ x, (x, f x) ∈ S → x ∈ P) :
    ∃ c, Pulls P f c := by
  classical
  choose χ h1 h2 h3 h4 using test_bump P
  obtain ⟨c, hc⟩ : ∃ c : E → ℝ, ∀ x, ∫ y, ⟪flux (∇ f y), ∇ (χ x) y⟫_ℝ = -c x := ⟨fun x => -∫ y, ⟪flux (∇ f y), ∇ (χ x) y⟫_ℝ, by simp⟩
  have key : ∀ Q : Finset E, Q ⊆ P → ∀ φ : E → ℝ, ContDiff ℝ ∞ φ → HasCompactSupport φ → (∀ y ∈ P, y ∉ Q → φ y = 0) →
      ∫ x, ⟪flux (∇ f x), ∇ φ x⟫_ℝ = -∑ x ∈ Q, c x * φ x := fun Q => by
    induction Q using Finset.induction_on with
    | empty =>
      intro _ φ h5 h6 h7
      rw [Finset.sum_empty, neg_zero]
      exact e.tested φ h5 h6 fun x hx => h7 x (hP x hx) (Finset.notMem_empty x)
    | insert a Q ha ih =>
      intro hQ φ h5 h6 h7
      have haP : a ∈ P := hQ (Finset.mem_insert_self a Q)
      have h8 := ih ((Finset.subset_insert a Q).trans hQ) (fun y => φ y + -φ a * χ a y) (h5.add (contDiff_const.mul (h1 a)))
        (h6.add (h2 a).mul_left) fun y hy hyQ => by
          rcases eq_or_ne y a with rfl | hne
          · rw [h3]; ring
          · rw [h7 y hy (by rw [Finset.mem_insert, not_or]; exact ⟨hne, hyQ⟩), h4 a y hy hne]; ring
      have h9 : ∑ x ∈ Q, c x * (φ x + -φ a * χ a x) = ∑ x ∈ Q, c x * φ x := Finset.sum_congr rfl fun x hx => by
        rw [h4 a x (hQ (Finset.mem_insert_of_mem hx)) fun h => ha (h ▸ hx)]; ring
      have h10 := test_shift e.finite h5 h6 (h1 a) (h2 a) (-φ a)
      rw [hc a] at h10
      rw [h9] at h8
      rw [Finset.sum_insert ha]
      linarith [h8.symm.trans h10]
  exact ⟨c, fun φ h5 h6 => key P subset_rfl φ h5 h6 fun y hy hn => absurd hy hn⟩

theorem Pulls.at {P : Finset E} {f : E → ℝ} {c : E → ℝ} (h : Pulls P f c) {x : E} (hx : x ∈ P) {χ : E → ℝ} (h1 : ContDiff ℝ ∞ χ)
    (h2 : HasCompactSupport χ) (h3 : χ x = 1) (h4 : ∀ y ∈ P, y ≠ x → χ y = 0) : ∫ y, ⟪flux (∇ f y), ∇ χ y⟫_ℝ = -c x := by
  rw [h χ h1 h2, Finset.sum_eq_single_of_mem x hx fun y hy hne => by rw [h4 y hy hne, mul_zero], h3, mul_one]

/-- the numbers are fixed by the slice -/
theorem pulls_unique {P : Finset E} {f : E → ℝ} {c c' : E → ℝ} (h : Pulls P f c) (h' : Pulls P f c') : ∀ x ∈ P, c x = c' x := fun x hx => by
  obtain ⟨χ, h1, h2, h3, h4⟩ := test_bump P x
  exact neg_injective ((h.at hx h1 h2 h3 h4).symm.trans (h'.at hx h1 h2 h3 h4))

/-- **The rule says: no point pulls.** -/
theorem rule_iff_no_pulls {P : Finset E} {f : E → ℝ} {c : E → ℝ} (h : Pulls P f c)
    (hl : LocallyIntegrable (fun x => flux (∇ f x)) volume) : EvenWithRule f ↔ ∀ x ∈ P, c x = 0 := by
  constructor
  · intro e x hx
    obtain ⟨χ, h1, h2, h3, h4⟩ := test_bump P x
    have h5 := h.at hx h1 h2 h3 h4
    rw [e.tested χ h1 h2] at h5
    exact neg_eq_zero.mp h5.symm
  · intro h0
    refine ⟨hl, fun φ h1 h2 => ?_⟩
    rw [h φ h1 h2, Finset.sum_eq_zero fun x hx => by rw [h0 x hx, zero_mul], neg_zero]

/-- the flat slice is an even slice -/
theorem flat_evenSlice (S : Set (E × ℝ)) (T : ℝ) : EvenSlice S (fun _ : E => T) := by
  have h1 : ∀ x : E, ‖∇ (fun _ : E => T) x‖ < 1 := fun x => by rw [norm_grad, fderiv_const_apply]; simp
  refine ⟨continuous_const, fun x _ => contDiffAt_const, fun x _ => h1 x, fun x _ B hB => ?_⟩
  rw [trace_of_bending contDiffAt_const (h1 x) hB]
  have h2 : (fun y : E => flux (∇ (fun _ : E => T) y)) = fun _ => 0 := funext fun y => by
    have : ∇ (fun _ : E => T) y = 0 := by rw [← norm_eq_zero, norm_grad, fderiv_const_apply, norm_zero]
    rw [this, flux_zero]
  rw [expansion, h2, fderiv_const_apply]; simp

/-- **One slice at each moment, in terms of shape.** S: any finite set of singular events. For every far time T there is exactly one even
slice on which every singular event it passes has the pull zero: the flat one. -/
theorem one_by_shape [Nontrivial E] {S : Set (E × ℝ)} (hS : S.Finite) (T : ℝ) :
    ∃! f : E → ℝ, EvenSlice S f ∧ Tendsto f (cocompact E) (𝓝 T) ∧
      ∃ c : E → ℝ, Pulls (places_finite hS f).toFinset f c ∧ ∀ x, (x, f x) ∈ S → c x = 0 := by
  refine ⟨fun _ => T, ⟨flat_evenSlice S T, tendsto_const_nhds, 0, fun φ h1 h2 => ?_, fun _ _ => rfl⟩, ?_⟩
  · rw [(flat_is_even T).tested φ h1 h2]; simp
  · rintro f ⟨h1, h2, c, h3, h4⟩
    have h5 := (evenSlice_iff (places_finite hS f)).mp h1
    exact with_rule_flat h5.1 ((rule_iff_no_pulls h3 h5.2.1.finite).mpr fun x hx => h4 x (by simpa using hx)) h2

/-- **Flat if and only if nothing pulls.** An even slice with the far time T has one pull for each singular event it passes, and it is the
flat slice exactly when all of them are zero. -/
theorem flat_iff_no_pull [Nontrivial E] {S : Set (E × ℝ)} (hS : S.Finite) {f : E → ℝ} {T : ℝ} (h : EvenSlice S f)
    (far : Tendsto f (cocompact E) (𝓝 T)) :
    ∃ c : E → ℝ, Pulls (places_finite hS f).toFinset f c ∧ ((∀ x, (x, f x) ∈ S → c x = 0) ↔ f = fun _ => T) := by
  have h5 := (evenSlice_iff (places_finite hS f)).mp h
  obtain ⟨c, hc⟩ := pulls_exist h5.2.1 (P := (places_finite hS f).toFinset) fun x hx => by simpa using hx
  have h6 := rule_iff_no_pulls hc h5.2.1.finite
  have h7 : (∀ x, (x, f x) ∈ S → c x = 0) ↔ ∀ x ∈ (places_finite hS f).toFinset, c x = 0 := by simp
  refine ⟨c, hc, h7.trans ⟨fun h0 => with_rule_flat h5.1 (h6.mpr h0) far, fun h0 => h6.mp (h0 ▸ flat_is_even T)⟩⟩

/-- **How many without the rule.** At most 2^N even slices for each far time if there are N singular events. -/
theorem at_most_two_pow_by_shape [Nontrivial E] {S : Set (E × ℝ)} (hS : S.Finite) (T : ℝ) :
    {f : E → ℝ | EvenSlice S f ∧ Tendsto f (cocompact E) (𝓝 T)}.Finite ∧
      {f : E → ℝ | EvenSlice S f ∧ Tendsto f (cocompact E) (𝓝 T)}.ncard ≤ 2 ^ S.ncard := by
  have h := at_most_two_pow hS T
  have hsub : {f : E → ℝ | EvenSlice S f ∧ Tendsto f (cocompact E) (𝓝 T)}
      ⊆ {f : E → ℝ | Slice S f ∧ EvenWithoutRule S f ∧ Tendsto f (cocompact E) (𝓝 T)} := fun f hf => by
    have h5 := (evenSlice_iff (places_finite hS f)).mp hf.1
    exact ⟨h5.1, h5.2.1, hf.2⟩
  exact ⟨h.1.subset hsub, (ncard_le_ncard hsub h.1).trans h.2⟩

end general

/-! ## One singular event in space -/

theorem slope_contDiff (C : ℝ) : ContDiff ℝ 1 (slope C) := by
  rcases eq_or_ne C 0 with rfl | hC
  · have : slope 0 = fun _ => 0 := funext slope_zero
    rw [this]; exact contDiff_const
  · have h0 : ∀ r : ℝ, r ^ 4 + C ^ 2 ≠ 0 := fun r => by positivity
    exact contDiff_const.div (ContDiff.sqrt (by fun_prop) h0) fun r => (Real.sqrt_pos.mpr (by positivity)).ne'

theorem prof_contDiffAt (a C : ℝ) {r : ℝ} (hr : 0 < r) : ContDiffAt ℝ 2 (prof a C) r := by
  have h1 : ∀ s, HasDerivAt (fun r => a + ∫ s in (0 : ℝ)..r, slope C s) (slope C s) s := fun s =>
    ((slope_continuous C).integral_hasStrictDerivAt 0 s).hasDerivAt.const_add a
  have h2 : ContDiff ℝ 2 fun r => a + ∫ s in (0 : ℝ)..r, slope C s := by
    rw [show (2 : WithTop ℕ∞) = 1 + 1 by norm_num, contDiff_succ_iff_deriv]
    refine ⟨fun s => (h1 s).differentiableAt, by simp, ?_⟩
    rw [show deriv (fun r => a + ∫ s in (0 : ℝ)..r, slope C s) = slope C from funext fun s => (h1 s).deriv]
    exact slope_contDiff C
  refine h2.contDiffAt.congr_of_eventuallyEq ?_
  filter_upwards [lt_mem_nhds hr] with x hx using prof_of_pos a C hx

/-- the slice that hangs on p is an even slice by shape -/
theorem hang_evenSlice (T : ℝ) : EvenSlice {p} (around (hang T)) := by
  have hP : {x : Space | (x, around (hang T) x) ∈ ({p} : Set (Space × ℝ))}.Finite :=
    (finite_singleton (0 : Space)).subset fun x hx => ((passes_p _ x).mp hx).1
  refine (evenSlice_iff hP).mpr ⟨around_slice (hang_slice T) (hang_centre T), hanging_without_rule (hang_slice T) (hang_centre T),
    fun x hx => ?_⟩
  have hx0 : x ≠ 0 := fun h => hx ((passes_p _ x).mpr ⟨h, by rw [around, norm_zero, hang_centre]⟩)
  exact (prof_contDiffAt _ _ (norm_pos_iff.mpr hx0)).comp x (contDiffAt_norm ℝ hx0)

/-- **The gap, in terms of shape.** Flat space-time with the one singular event p. For every far time but that of p there are exactly two even
slices, of any shape. -/
theorem two_by_shape {T : ℝ} (hT : T ≠ 0) :
    {f : Space → ℝ | EvenSlice {p} f ∧ Tendsto f (cocompact Space) (𝓝 T)}.ncard = 2 := by
  have h : {f : Space → ℝ | EvenSlice {p} f ∧ Tendsto f (cocompact Space) (𝓝 T)} = {(fun _ => T), around (hang T)} := by
    refine Subset.antisymm ?_ ?_
    · rw [← without_rule_in_space T]
      intro f hf
      have h5 := (evenSlice_iff (places_finite (finite_singleton p) f)).mp hf.1
      exact ⟨h5.1, h5.2.1, hf.2⟩
    · rintro f (rfl | rfl)
      · exact ⟨flat_evenSlice _ T, tendsto_const_nhds⟩
      · exact ⟨hang_evenSlice T, around_far (hang_far T)⟩
  rw [h]; exact ncard_pair (flat_ne_hang_in_space hT)

/-- the pull of p on the slice that hangs on it: 4 pi times (T/A0)^2, with the sign of T -/
theorem hang_pulls (T : ℝ) : Pulls {(0 : Space)} (around (hang T)) fun _ => 4 * Real.pi * (T / A0 * |T / A0|) := fun φ h1 h2 => by
  rw [tested_in_space (hang_slice T).toRoundEven (fun r hr => hang_pull T hr) h1 h2, Finset.sum_singleton]; ring

end

end LCC24

#print axioms LCC24.places_finite
#print axioms LCC24.EvenSlice.slice
#print axioms LCC24.evenSlice_iff
#print axioms LCC24.test_bump
#print axioms LCC24.test_shift
#print axioms LCC24.pulls_exist
#print axioms LCC24.Pulls.at
#print axioms LCC24.pulls_unique
#print axioms LCC24.rule_iff_no_pulls
#print axioms LCC24.flat_evenSlice
#print axioms LCC24.one_by_shape
#print axioms LCC24.flat_iff_no_pull
#print axioms LCC24.at_most_two_pow_by_shape
#print axioms LCC24.slope_contDiff
#print axioms LCC24.prof_contDiffAt
#print axioms LCC24.hang_evenSlice
#print axioms LCC24.two_by_shape
#print axioms LCC24.hang_pulls
