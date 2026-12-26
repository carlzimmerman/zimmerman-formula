/-
CIRN_Paper: the sums the paper CIRN makes with discs: what is seen when only a share of the galaxies, or of the satellites, belongs to discs; how a limit is read off; and four numbers of the text that are pure mathematics.
Certifies the mathematics only: no measurement, no simulated sky, no fit and no verdict.
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* are FITTED.
-/
import Mathlib
open Real MeasureTheory Set ProbabilityTheory
namespace CIRN
noncomputable section

/-! ### Discs around some galaxies, or discs that hold a part of the satellites -/
/-- Every satellite lies on the disc of its galaxy with the same chance p, each by itself: a pair lies on it together with the chance p^2. -/
theorem both_on_disc {S : Type*} [MeasurableSpace S] (m : Measure S) [IsProbabilityMeasure m] (onDisc : Set S) {p : ℝ} (h : m.real onDisc = p) : (m.prod m).real (onDisc ×ˢ onDisc) = p ^ 2 := by
  rw [measureReal_prod_prod, h, sq]

/-- "If each satellite has an even chance to lie on the disc of its galaxy, then one pair in four lies on it together." -/
theorem half_gives_a_quarter {S : Type*} [MeasurableSpace S] (m : Measure S) [IsProbabilityMeasure m] (onDisc : Set S) (h : m.real onDisc = 1 / 2) : (m.prod m).real (onDisc ×ˢ onDisc) = 1 / 4 := by
  rw [both_on_disc m onDisc h]; norm_num

/-- share against at the angle a (degrees from opposite) when the share F of the galaxies has all its satellites turning, and in the others the share is h -/
def someGalaxies (F h a : ℝ) : ℝ := F * (1 - a / 180) + (1 - F) * h
/-- the same when in every galaxy each satellite turns with the chance p: pairs of two that turn, of one, of none (`CIRN_Disc.turned_pair_degrees`, `CIRN_Disc.mixed_pair`) -/
def partOfSatellites (p h a : ℝ) : ℝ := p ^ 2 * (1 - a / 180) + 2 * (p * (1 - p)) * (1 / 2) + (1 - p) ^ 2 * h
/-- D of the paper for pairs spread evenly in angle: the mean share against at 0 to 15 degrees, less the mean at 60 to 120 -/
def D (s : ℝ → ℝ) : ℝ := (∫ a in (0 : ℝ)..15, s a) / 15 - (∫ a in (60 : ℝ)..120, s a) / 60

theorem mean_line (u v lo hi : ℝ) (h : lo < hi) : (∫ a in lo..hi, (u + v * a)) / (hi - lo) = u + v * ((lo + hi) / 2) := by
  have : hi - lo ≠ 0 := by linarith
  rw [intervalIntegral.integral_add (by simp) (by apply Continuous.intervalIntegrable; fun_prop), intervalIntegral.integral_const, intervalIntegral.integral_const_mul, integral_id, smul_eq_mul]
  field_simp; ring

theorem D_line (u v : ℝ) : D (fun a => u + v * a) = -(165 / 2) * v := by
  have h1 := mean_line u v 0 15 (by norm_num); have h2 := mean_line u v 60 120 (by norm_num)
  norm_num at h1 h2
  unfold D; rw [h1, h2]; ring

/-- All satellites turning everywhere would give D = 11/24 = 0.458; what the others do at all angles alike drops out. -/
theorem D_some_galaxies (F h : ℝ) : D (someGalaxies F h) = 11 / 24 * F := by
  rw [show someGalaxies F h = fun a => (F + (1 - F) * h) + (-(F / 180)) * a by funext a; unfold someGalaxies; ring, D_line]; ring

/-- "A turning pattern given to one galaxy in four ... made as +0.11." -/
theorem one_in_four_made (h : ℝ) : 0.11 < D (someGalaxies (1 / 4) h) ∧ D (someGalaxies (1 / 4) h) < 0.115 := by
  rw [D_some_galaxies]; norm_num

theorem D_part_of_satellites (p h : ℝ) : D (partOfSatellites p h) = 11 / 24 * p ^ 2 := by
  rw [show partOfSatellites p h = fun a => (p ^ 2 + 2 * (p * (1 - p)) * (1 / 2) + (1 - p) ^ 2 * h) + (-(p ^ 2 / 180)) * a by funext a; unfold partOfSatellites; ring, D_line]; ring

/-- For places on the sky held fixed (the paper's second way of building discs), and whatever share h the pairs without a turning satellite show at all angles alike: a disc around every galaxy that holds the part p of its satellites looks, in D, like full discs around the share F of the galaxies just when p is the root of F. For both ways of building discs see `limit_is_the_root`. -/
theorem part_is_the_root {p F : ℝ} (hp : 0 ≤ p) (hF : 0 ≤ F) (h h' : ℝ) : D (partOfSatellites p h) = D (someGalaxies F h') ↔ p = √F := by
  rw [D_part_of_satellites, D_some_galaxies]
  constructor
  · intro q
    rw [show F = p ^ 2 by linarith, Real.sqrt_sq hp]
  · intro q
    rw [q, Real.sq_sqrt hF]

/-- the same difference of two shares for pairs spread in any way over the angles: `near` for the pairs near opposite, `right` for those near right angles -/
def DAny (near right : Measure ℝ) (s : ℝ → ℝ) : ℝ := (∫ a, s a ∂near) - ∫ a, s a ∂right

theorem DAny_line (near right : Measure ℝ) [IsProbabilityMeasure near] [IsProbabilityMeasure right] (h1 : Integrable (fun a : ℝ => a) near) (h2 : Integrable (fun a : ℝ => a) right) (u v : ℝ) :
    DAny near right (fun a => u + v * a) = v * ((∫ a, a ∂near) - ∫ a, a ∂right) := by
  unfold DAny
  rw [integral_add (integrable_const u) (h1.const_mul v), integral_add (integrable_const u) (h2.const_mul v), integral_const, integral_const, integral_const_mul, integral_const_mul]
  simp only [probReal_univ, smul_eq_mul, one_mul]; ring

/-- The root rule for pairs spread in any way over the angles, as real ones are; the two kinds of pairs only must not stand at the same angle in the mean. -/
theorem part_is_the_root_any (near right : Measure ℝ) [IsProbabilityMeasure near] [IsProbabilityMeasure right] (h1 : Integrable (fun a : ℝ => a) near) (h2 : Integrable (fun a : ℝ => a) right)
    (hn : (∫ a, a ∂near) ≠ ∫ a, a ∂right) {p F : ℝ} (hp : 0 ≤ p) (hF : 0 ≤ F) (h h' : ℝ) : DAny near right (partOfSatellites p h) = DAny near right (someGalaxies F h') ↔ p = √F := by
  rw [show partOfSatellites p h = fun a => (p ^ 2 + 2 * (p * (1 - p)) * (1 / 2) + (1 - p) ^ 2 * h) + (-(p ^ 2 / 180)) * a by funext a; unfold partOfSatellites; ring,
    show someGalaxies F h' = fun a => (F + (1 - F) * h') + (-(F / 180)) * a by funext a; unfold someGalaxies; ring, DAny_line near right h1 h2, DAny_line near right h1 h2]
  have k : (∫ a, a ∂near) - ∫ a, a ∂right ≠ 0 := sub_ne_zero.2 hn
  constructor
  · intro q
    have := mul_right_cancel₀ k q
    rw [show F = p ^ 2 by linarith, Real.sqrt_sq hp]
  · intro q
    rw [q, Real.sq_sqrt hF]

/-! ### The same however the discs are built -/
/-- The chance that a pair of satellites of one galaxy falls in the set A of pairs (A may say: within 15 degrees of opposite and going against each other), when each satellite lies on the disc of its galaxy by itself, with the chance `m onDisc`: that of `full`, the law of two satellites on the disc, if both lie on it, and that of `rest`, the law of pairs without discs, if not. -/
def partLaw {S T : Type*} [MeasurableSpace S] [MeasurableSpace T] (m : Measure S) (onDisc : Set S) (full rest : Measure T) (A : Set T) : ℝ :=
  ∫ s, ((onDisc ×ˢ onDisc).indicator (fun _ => full.real A) s + (onDisc ×ˢ onDisc)ᶜ.indicator (fun _ => rest.real A) s) ∂(m.prod m)
/-- The same when the share F of the galaxies has all its satellites on a disc and the other galaxies have no disc. -/
def someLaw {T : Type*} [MeasurableSpace T] (F : ℝ) (full rest : Measure T) (A : Set T) : ℝ := F * full.real A + (1 - F) * rest.real A
/-- D of the paper from the chances of all sets of pairs: the share against each other among the pairs near opposite, less the same share near right angles -/
def DOf {T : Type*} (L : Set T → ℝ) (near right against : Set T) : ℝ := L (near ∩ against) / L near - L (right ∩ against) / L right

/-- Discs around every galaxy on which each satellite lies with the chance p, by itself, are to all pairs what full discs around the share p^2 of the galaxies are, however pairs on a disc stand and move. -/
theorem part_like_some {S T : Type*} [MeasurableSpace S] [MeasurableSpace T] (m : Measure S) [IsProbabilityMeasure m] {onDisc : Set S} (hS : MeasurableSet onDisc) (full rest : Measure T) {p : ℝ} (h : m.real onDisc = p) :
    partLaw m onDisc full rest = someLaw (p ^ 2) full rest := by
  funext A
  have hm : MeasurableSet (onDisc ×ˢ onDisc) := hS.prod hS
  unfold partLaw someLaw
  rw [integral_add ((integrable_const _).indicator hm) ((integrable_const _).indicator hm.compl), integral_indicator hm, integral_indicator hm.compl, setIntegral_const, setIntegral_const, smul_eq_mul, smul_eq_mul, probReal_compl_eq_one_sub hm, both_on_disc m onDisc h]

/-- "... look in D like full discs around the share p^2 of the galaxies, however the discs are built." -/
theorem part_like_some_D {S T : Type*} [MeasurableSpace S] [MeasurableSpace T] (m : Measure S) [IsProbabilityMeasure m] {onDisc : Set S} (hS : MeasurableSet onDisc) (full rest : Measure T) {p : ℝ} (h : m.real onDisc = p) (near right against : Set T) :
    DOf (partLaw m onDisc full rest) near right against = DOf (someLaw (p ^ 2) full rest) near right against := by
  rw [part_like_some m hS full rest h]

/-- "How we turn one limit into the other": a test of the pairs seen that allows full discs around the shares F of the galaxies up to G, and no more, allows discs that hold the part p of the satellites of every galaxy up to the root of G, and no more. So 3 and 7 in 100 become 17 and 26 per cent. -/
theorem limit_is_the_root {S T : Type*} [MeasurableSpace S] [MeasurableSpace T] (m : Measure S) [IsProbabilityMeasure m] {onDisc : Set S} (hS : MeasurableSet onDisc) (full rest : Measure T) {p G : ℝ} (hG : 0 ≤ G) (h : m.real onDisc = p)
    (allowed : (Set T → ℝ) → Prop) (ht : ∀ F, 0 ≤ F → F ≤ 1 → (allowed (someLaw F full rest) ↔ F ≤ G)) : allowed (partLaw m onDisc full rest) ↔ p ≤ √G := by
  have p0 : 0 ≤ p := h ▸ measureReal_nonneg
  have p1 : p ≤ 1 := h ▸ measureReal_le_one
  rw [part_like_some m hS full rest h, ht _ (sq_nonneg p) (by nlinarith), Real.le_sqrt p0 hG]

/-- How a limit is read off: with s0 seen without discs and s1 with a disc around every galaxy, the share seen is s just when the share of galaxies with a disc is (s - s0)/(s1 - s0). -/
theorem limit_read_off {s s0 s1 F : ℝ} (h : s1 ≠ s0) : s = F * s1 + (1 - F) * s0 ↔ F = (s - s0) / (s1 - s0) := by
  have : s1 - s0 ≠ 0 := sub_ne_zero.2 h
  rw [eq_div_iff this]
  constructor <;> intro q <;> linarith

/-! ### Numbers of the text -/
/-- "If the true share were 0.87, five or fewer [of 12] would happen 3 times in 10,000." -/
theorem five_of_twelve : 0.00025 < ∑ k ∈ Finset.range 6, (Nat.choose 12 k : ℝ) * 0.87 ^ k * 0.13 ^ (12 - k) ∧ ∑ k ∈ Finset.range 6, (Nat.choose 12 k : ℝ) * 0.87 ^ k * 0.13 ^ (12 - k) < 0.00035 := by
  norm_num [Finset.sum_range_succ, Nat.choose]

/-- A galaxy's motion against the whole halo is its motion against the core and the core's own motion, one independent of the other: the squares of the spreads add. -/
theorem spreads_add {W : Type*} [MeasurableSpace W] {m : Measure W} [IsProbabilityMeasure m] {core own : W → ℝ} (h1 : MemLp core 2 m) (h2 : MemLp own 2 m) (h : IndepFun core own m) :
    √(Var[own; m]) = √(Var[core + own; m] - Var[core; m]) := by
  rw [IndepFun.variance_add h1 h2 h]; congr 1; ring

/-- "Put at 0.16 ...; without it, 0.22 and 0.27 are left." -/
theorem core_taken_out : (0.215 < √(0.27 ^ 2 - 0.16 ^ 2) ∧ √(0.27 ^ 2 - 0.16 ^ 2) < 0.225) ∧ (0.265 < √(0.31 ^ 2 - 0.16 ^ 2) ∧ √(0.31 ^ 2 - 0.16 ^ 2) < 0.275) := by
  refine ⟨⟨?_, ?_⟩, ?_, ?_⟩
  · exact Real.lt_sqrt_of_sq_lt (by norm_num)
  · rw [Real.sqrt_lt' (by norm_num)]; norm_num
  · exact Real.lt_sqrt_of_sq_lt (by norm_num)
  · rw [Real.sqrt_lt' (by norm_num)]; norm_num

/-- the speed limit of the 2014 claim as used here and in both recounts, km/s, R in kpc -/
def limitUsed (R : ℝ) : ℝ := 300 * exp (-(R / 300) ^ (0.8 : ℝ))
/-- the same with the fraction the other way round, as the 2014 paper prints it -/
def limitPrinted (R : ℝ) : ℝ := 300 * exp (-(300 / R) ^ (0.8 : ℝ))

theorem used_falls : StrictAntiOn limitUsed (Ici 0) := by
  intro a ha b _ h
  have : (a / 300) ^ (0.8 : ℝ) < (b / 300) ^ (0.8 : ℝ) := Real.rpow_lt_rpow (div_nonneg ha (by norm_num)) (by linarith) (by norm_num)
  unfold limitUsed
  have := Real.exp_lt_exp.2 (neg_lt_neg this)
  linarith

theorem printed_rises : StrictMonoOn limitPrinted (Ioi 0) := by
  intro a ha b hb h
  have a0 : (0 : ℝ) < a := ha
  have b0 : (0 : ℝ) < b := hb
  have : (300 / b) ^ (0.8 : ℝ) < (300 / a) ^ (0.8 : ℝ) := Real.rpow_lt_rpow (by positivity) (by gcongr) (by norm_num)
  unfold limitPrinted
  have := Real.exp_lt_exp.2 (neg_lt_neg this)
  linarith

/-- Nearer than 300 kpc the printed form always asks for a slower satellite than the form used: they part at 300/e. -/
theorem printed_is_lower {R : ℝ} (h0 : 0 < R) (h1 : R < 300) : limitPrinted R < 300 * exp (-1) ∧ 300 * exp (-1) < limitUsed R := by
  constructor
  · have h := printed_rises (show R ∈ Ioi 0 from h0) (show (300 : ℝ) ∈ Ioi 0 by norm_num) h1
    have e : limitPrinted 300 = 300 * exp (-1) := by unfold limitPrinted; norm_num
    rwa [e] at h
  · have h := used_falls (show R ∈ Ici 0 from h0.le) (show (300 : ℝ) ∈ Ici 0 by norm_num) h1
    have e : limitUsed 300 = 300 * exp (-1) := by unfold limitUsed; norm_num
    rwa [e] at h

end
end CIRN
