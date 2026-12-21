/-
SHO16 MUTATED TWIN (every theorem named *_bad is false and must fail; the others are the true lemmas): encoding of the 17 gate clauses (sources, quotes and lines in CLAUSES.md; reviews SHO8).
Accounting only: conditional on the clauses as encoded, says nothing about nature, moves no gate word.

Every gate that the record grades on two footings must pass on both. Three gates have more than one text on record, so the
reading is a parameter:
  G2   ara3  the theory's own prediction lies in the band            (ARA3 criteria, line 40)
       prx1  no PASS cell                                            (PRX1 section 3)
       qw13  label SCREENED_EXCLUDED and g in the band               (QW13 section 7.3, a lane file)
  G15  ara3  the label whose words are "bare law survives": SCREENED_EXCLUDED   (ARA3 criteria, line 53)
       prx1  label LAW_FIRST_EXCLUDED, |g - 1| < 2 sigma_tot         (PRX1 section 2, column "form B"; QW13 section 7.4)
       own   the label under which the graded theory's own prediction survives and its rival is excluded
  G11a gate  every radius group within 2 sigma and p >= 0.01         (PRX1 section 6)
       lane  0.90 F <= P with the lane's numbers                     (QW5_G11A_WITNESS, condition C2)
All other gates are free propositions `other`. `formB = true` adds the record's finding that G0b is closed for form B.
Not encoded: the scorer's robustness repeats and rule EC. They can only withhold a word, so the upper bounds are unaffected.
Build: cd fable_independent_2026/lean_2026 && lake env lean ../../closure_2026_12_21/SHO_shutoff_swing/SHO16_review_gates/SHO16_MUTATE.lean
-/
import Mathlib

namespace SHO16M

inductive Foot | can | alt

/-- Band floor (the scorer's anchor), band top, and the scorer's ceiling on the systematic error. -/
noncomputable def lo : Foot → ℝ | .can => 1.1614 | .alt => 1.1917
noncomputable def hi : Foot → ℝ | .can => 1.1814 | .alt => 1.2267
noncomputable def cap : Foot → ℝ | .can => 0.048 | .alt => 0.058

/-- One measurement on one footing: value, fit error, systematic error. -/
structure Meas where
  g : ℝ
  fit : ℝ
  sys : ℝ

noncomputable def sb (m : Meas) : ℝ := Real.sqrt (m.fit ^ 2 + m.sys ^ 2)
noncomputable def st (m : Meas) : ℝ := Real.sqrt (m.fit ^ 2 + 0.02 ^ 2)

/-- The scorer may give a verdict: floor and ceiling on `sys`, no guard zone, not sub-Newtonian. -/
def Verdict (f : Foot) (m : Meas) : Prop :=
  0.02 ≤ m.sys ∧ m.sys < cap f ∧ m.g ≤ 1.23 ∧ 1 - 3 * sb m < m.g

def BandOut (f : Foot) (m : Meas) : Prop := 3 * sb m ≤ lo f - m.g
def NewtonOut (m : Meas) : Prop := 3 * sb m ≤ m.g - 1

def LawFirstExcluded (f : Foot) (m : Meas) : Prop := Verdict f m ∧ BandOut f m ∧ ¬ NewtonOut m
def ScreenedExcluded (f : Foot) (m : Meas) : Prop := Verdict f m ∧ NewtonOut m ∧ ¬ BandOut f m

def InBand (f : Foot) (x : ℝ) : Prop := lo f ≤ x ∧ x ≤ hi f

inductive Gate
  | G0b | G1 | G2 | G3 | G4 | G5 | G6 | G7 | G8 | G9 | G10c | G11a | G12 | G13a | G14 | G15 | G16
  deriving DecidableEq

instance : Fintype Gate where
  elems := {.G0b, .G1, .G2, .G3, .G4, .G5, .G6, .G7, .G8, .G9, .G10c, .G11a, .G12, .G13a, .G14, .G15, .G16}
  complete := by intro x; cases x <;> decide

/-- A theory with the data that grade it. -/
structure Case where
  pred : Foot → ℝ                 -- the theory's own wide-binary prediction
  meas : Foot → Meas              -- the one wide-binary sample
  z : Foot → Fin 5 → ℝ            -- lensing: distance of each radius group from the theory, in sigma
  p : Foot → ℝ                    -- lensing: chi^2 p-value
  other : Gate → Prop             -- every other gate, free

inductive R2 | ara3 | prx1 | qw13
inductive R15 | ara3 | prx1 | own
inductive R11 | gate | lane

structure Reading where
  g2 : R2
  g15 : R15
  g11 : R11
  formB : Bool

/-- The lane's population fractions. -/
noncomputable def F : ℝ := 0.5617840865190561
noncomputable def P : ℝ := 0.4382159134809439

def C2 (c : Case) : R2 → Prop
  | .ara3 => ∀ f, InBand f (c.pred f)
  | .prx1 => False
  | .qw13 => ∀ f, ScreenedExcluded f (c.meas f) ∧ InBand f (c.meas f).g

def NewtonPass (f : Foot) (m : Meas) : Prop := LawFirstExcluded f m ∧ |m.g - 1| < 2 * st m

def C15 (c : Case) : R15 → Prop
  | .ara3 => ∀ f, ScreenedExcluded f (c.meas f)
  | .prx1 => ∀ f, NewtonPass f (c.meas f)
  | .own => (∀ f, InBand f (c.pred f) ∧ ScreenedExcluded f (c.meas f)) ∨
            (∀ f, |c.pred f - 1| ≤ 0.001 ∧ NewtonPass f (c.meas f))

def C11 (c : Case) : R11 → Prop
  | .gate => ∀ f, (∀ i, |c.z f i| ≤ 2) ∧ 0.01 ≤ c.p f
  | .lane => 0.90 * F ≤ P

/-- The clause of each gate under a reading. -/
def Clause (r : Reading) (c : Case) : Gate → Prop
  | .G0b => r.formB = false ∧ c.other .G0b
  | .G2 => C2 c r.g2
  | .G15 => C15 c r.g15
  | .G11a => C11 c r.g11
  | x => c.other x

/-- A scorecard is allowed if every PASS on it meets its clause. -/
def Allowed (r : Reading) (c : Case) (w : Gate → Bool) : Prop := ∀ x, w x = true → Clause r c x

def passes (w : Gate → Bool) : ℕ := (Finset.univ.filter fun x => w x = true).card

/-! ### Counting -/

theorem miss_one (w : Gate → Bool) (a : Gate) (ha : w a ≠ true) : passes w ≤ 16 := by
  have hs : (Finset.univ.filter fun x => w x = true) ⊆ Finset.univ.erase a := by
    intro x hx
    exact Finset.mem_erase.mpr ⟨fun h => ha (h ▸ (Finset.mem_filter.mp hx).2), Finset.mem_univ _⟩
  exact (Finset.card_le_card hs).trans (by clear hs ha; revert a; decide)

theorem miss_one_bad (w : Gate → Bool) (a : Gate) (ha : w a ≠ true) : passes w ≤ 15 := by
  have hs : (Finset.univ.filter fun x => w x = true) ⊆ Finset.univ.erase a := by
    intro x hx
    exact Finset.mem_erase.mpr ⟨fun h => ha (h ▸ (Finset.mem_filter.mp hx).2), Finset.mem_univ _⟩
  exact (Finset.card_le_card hs).trans (by clear hs ha; revert a; decide)

theorem miss_two (w : Gate → Bool) (a b : Gate) (hab : a ≠ b) (ha : w a ≠ true) (hb : w b ≠ true) :
    passes w ≤ 15 := by
  have hs : (Finset.univ.filter fun x => w x = true) ⊆ (Finset.univ.erase a).erase b := by
    intro x hx
    have hx' := (Finset.mem_filter.mp hx).2
    exact Finset.mem_erase.mpr ⟨fun h => hb (h ▸ hx'), Finset.mem_erase.mpr ⟨fun h => ha (h ▸ hx'), Finset.mem_univ _⟩⟩
  exact (Finset.card_le_card hs).trans (by clear hs ha hb; revert a b; decide)

theorem miss_two_bad (w : Gate → Bool) (a b : Gate) (hab : a ≠ b) (ha : w a ≠ true) (hb : w b ≠ true) :
    passes w ≤ 14 := by
  have hs : (Finset.univ.filter fun x => w x = true) ⊆ (Finset.univ.erase a).erase b := by
    intro x hx
    have hx' := (Finset.mem_filter.mp hx).2
    exact Finset.mem_erase.mpr ⟨fun h => hb (h ▸ hx'), Finset.mem_erase.mpr ⟨fun h => ha (h ▸ hx'), Finset.mem_univ _⟩⟩
  exact (Finset.card_le_card hs).trans (by clear hs ha hb; revert a b; decide)

theorem miss_three (w : Gate → Bool) (h0 : w .G0b ≠ true) (h2 : w .G2 ≠ true) (h11 : w .G11a ≠ true) :
    passes w ≤ 14 := by
  have hs : (Finset.univ.filter fun x => w x = true) ⊆ ((Finset.univ.erase Gate.G0b).erase .G2).erase .G11a := by
    intro x hx
    have hx' := (Finset.mem_filter.mp hx).2
    exact Finset.mem_erase.mpr ⟨fun h => h11 (h ▸ hx'), Finset.mem_erase.mpr ⟨fun h => h2 (h ▸ hx'),
      Finset.mem_erase.mpr ⟨fun h => h0 (h ▸ hx'), Finset.mem_univ _⟩⟩⟩
  exact (Finset.card_le_card hs).trans (by decide)

theorem miss_three_bad (w : Gate → Bool) (h0 : w .G0b ≠ true) (h2 : w .G2 ≠ true) (h11 : w .G11a ≠ true) :
    passes w ≤ 13 := by
  have hs : (Finset.univ.filter fun x => w x = true) ⊆ ((Finset.univ.erase Gate.G0b).erase .G2).erase .G11a := by
    intro x hx
    have hx' := (Finset.mem_filter.mp hx).2
    exact Finset.mem_erase.mpr ⟨fun h => h11 (h ▸ hx'), Finset.mem_erase.mpr ⟨fun h => h2 (h ▸ hx'),
      Finset.mem_erase.mpr ⟨fun h => h0 (h ▸ hx'), Finset.mem_univ _⟩⟩⟩
  exact (Finset.card_le_card hs).trans (by decide)

/-! ### G2 against G15 -/

/-- With the Newton-side G15 and the band-side G2, one sample cannot pass both: the two labels are
different. No property of the theory is used. -/
theorem band_newton_exclusive (c : Case) : ¬ (C2 c .qw13 ∧ C15 c .prx1) := by
  rintro ⟨h2, h15⟩
  obtain ⟨⟨_, hN, _⟩, _⟩ := h2 .can
  obtain ⟨⟨_, _, hnN⟩, _⟩ := h15 .can
  exact hnN hN

theorem band_newton_exclusive_bad (c : Case) : ¬ (C2 c .qw13 ∧ C15 c .ara3) := by
  rintro ⟨h2, h15⟩
  obtain ⟨⟨_, hN, _⟩, _⟩ := h2 .can
  obtain ⟨⟨_, _, hnN⟩, _⟩ := h15 .can
  exact hnN hN

/-- The exclusion does not depend on the scorer returning a single label: the two inequalities already conflict,
and any positive error does it; the size of the floor plays no part. -/
theorem band_newton_inequalities (f : Foot) (m : Meas) (hs : 0.02 ≤ m.sys) : ¬ (InBand f m.g ∧ BandOut f m) := by
  rintro ⟨⟨h1, _⟩, h2⟩
  have hpos : 0 < sb m := Real.sqrt_pos.mpr (by nlinarith [sq_nonneg m.fit])
  unfold BandOut at h2
  linarith

theorem band_newton_inequalities_bad (f : Foot) (m : Meas) (hs : 0 ≤ m.sys) : ¬ (InBand f m.g ∧ BandOut f m) := by
  rintro ⟨⟨h1, _⟩, h2⟩
  have hpos : 0 < sb m := Real.sqrt_pos.mpr (by nlinarith [sq_nonneg m.fit])
  unfold BandOut at h2
  linarith

/-! ### G11a -/

/-- The lane's supply line is false for the lane's numbers. -/
theorem lane_supply_false : ¬ (0.90 * F ≤ P) := by unfold F P; norm_num

theorem lane_supply_false_bad : ¬ (0.75 * F ≤ P) := by unfold F P; norm_num

/-- The same line holds for other fractions that add to one, so it is a fact about the lane's population, not about any gate. -/
theorem supply_depends_on_population : ∃ f p : ℝ, 0 < f ∧ f + p = 1 ∧ 0.90 * f ≤ p := ⟨0.5, 0.5, by norm_num, by norm_num, by norm_num⟩

theorem supply_depends_on_population_bad : ∃ f p : ℝ, 0.55 < f ∧ f + p = 1 ∧ 0.90 * f ≤ p := ⟨0.5, 0.5, by norm_num, by norm_num, by norm_num⟩

/-! ### Two explicit samples: fit 0.04, sys 0.03, so sigma_b = 0.05 -/

noncomputable def mk (g : ℝ) : Meas := ⟨g, 0.04, 0.03⟩

theorem sb_mk (g : ℝ) : sb (mk g) = 0.05 := by
  unfold sb mk
  rw [show ((0.04 : ℝ) ^ 2 + 0.03 ^ 2) = 0.05 ^ 2 by norm_num]
  exact Real.sqrt_sq (by norm_num)

theorem sb_mk_bad (g : ℝ) : sb (mk g) = 0.04 := by
  unfold sb mk
  rw [show ((0.04 : ℝ) ^ 2 + 0.03 ^ 2) = 0.05 ^ 2 by norm_num]
  exact Real.sqrt_sq (by norm_num)

/-- A boosted sample inside the band on both footings. -/
noncomputable def boost : Foot → Meas | .can => mk 1.17 | .alt => mk 1.21
/-- A Newtonian sample. -/
noncomputable def newton : Foot → Meas | _ => mk 1

theorem boost_label (f : Foot) : ScreenedExcluded f (boost f) ∧ InBand f (boost f).g := by
  cases f <;> simp only [ScreenedExcluded, Verdict, NewtonOut, BandOut, InBand, boost, sb_mk, lo, hi, cap] <;>
    norm_num [mk]

theorem boost_label_bad (f : Foot) : LawFirstExcluded f (boost f) ∧ InBand f (boost f).g := by
  cases f <;> simp only [ScreenedExcluded, Verdict, NewtonOut, BandOut, InBand, boost, sb_mk, lo, hi, cap] <;>
    norm_num [mk]

theorem newton_label (f : Foot) : NewtonPass f (newton f) := by
  have ht : 0 < st (mk 1) := Real.sqrt_pos.mpr (by norm_num [mk])
  refine ⟨?_, ?_⟩
  · cases f <;> simp only [LawFirstExcluded, Verdict, NewtonOut, BandOut, newton, sb_mk, lo, cap] <;> norm_num [mk]
  · have : (newton f).g - 1 = 0 := by simp [newton, mk]
    rw [this, abs_zero]
    have h : newton f = mk 1 := rfl
    rw [h]; linarith

theorem newton_label_bad (f : Foot) : NewtonPass f (boost f) := by
  have ht : 0 < st (mk 1) := Real.sqrt_pos.mpr (by norm_num [mk])
  refine ⟨?_, ?_⟩
  · cases f <;> simp only [LawFirstExcluded, Verdict, NewtonOut, BandOut, newton, sb_mk, lo, cap] <;> norm_num [mk]
  · have : (newton f).g - 1 = 0 := by simp [newton, mk]
    rw [this, abs_zero]
    have h : newton f = mk 1 := rfl
    rw [h]; linarith

/-- A band theory met by a boosted sample, and a Newtonian theory met by a Newtonian sample. Lensing fits; the rest is granted. -/
noncomputable def bandCase : Case := ⟨fun f => (boost f).g, boost, fun _ _ => 0, fun _ => 0.5, fun _ => True⟩
noncomputable def newtonCase : Case := ⟨fun _ => 1, newton, fun _ _ => 0, fun _ => 0.5, fun _ => True⟩

theorem lensing_fits (c : Case) (hz : c.z = fun _ _ => 0) (hp : c.p = fun _ => 0.5) : C11 c .gate := by
  intro f; rw [hz, hp]; exact ⟨fun _ => by norm_num, by norm_num⟩

theorem lensing_fits_bad (c : Case) (hz : c.z = fun _ _ => 0) (hp : c.p = fun _ => 0.005) : C11 c .gate := by
  intro f; rw [hz, hp]; exact ⟨fun _ => by norm_num, by norm_num⟩

/-! ### Strictest: G15 on the Newton side, the lane's supply line counted as G11a's clause (SHO8's reading) -/

theorem lane_max (g2 : R2) (hg : g2 ≠ .ara3) (b : Bool) (c : Case) (w : Gate → Bool)
    (h : Allowed ⟨g2, .prx1, .lane, b⟩ c w) : passes w ≤ 15 := by
  have h11 : w .G11a ≠ true := fun hw => lane_supply_false (h _ hw)
  by_cases h2 : w .G2 = true
  · refine miss_two w .G11a .G15 (by decide) h11 fun h15 => ?_
    have a2 := h _ h2
    have a15 := h _ h15
    cases g2
    · exact hg rfl
    · exact a2
    · exact band_newton_exclusive c ⟨a2, a15⟩
  · exact miss_two w .G11a .G2 (by decide) h11 h2

theorem lane_max_bad (g2 : R2) (hg : g2 ≠ .ara3) (b : Bool) (c : Case) (w : Gate → Bool)
    (h : Allowed ⟨g2, .prx1, .lane, b⟩ c w) : passes w ≤ 14 := by
  have h11 : w .G11a ≠ true := fun hw => lane_supply_false (h _ hw)
  by_cases h2 : w .G2 = true
  · refine miss_two w .G11a .G15 (by decide) h11 fun h15 => ?_
    have a2 := h _ h2
    have a15 := h _ h15
    cases g2
    · exact hg rfl
    · exact a2
    · exact band_newton_exclusive c ⟨a2, a15⟩
  · exact miss_two w .G11a .G2 (by decide) h11 h2

theorem lane_max_attained : ∃ c w, Allowed ⟨.qw13, .prx1, .lane, false⟩ c w ∧ passes w = 15 := by
  refine ⟨newtonCase, fun x => decide (x ≠ .G2 ∧ x ≠ .G11a), ?_, by decide⟩
  intro x hx
  cases x <;> first | exact newton_label | exact ⟨rfl, trivial⟩ | exact trivial | exact absurd hx (by decide)

theorem lane_max_attained_bad : ∃ c w, Allowed ⟨.qw13, .prx1, .lane, false⟩ c w ∧ passes w = 16 := by
  refine ⟨newtonCase, fun x => decide (x ≠ .G2 ∧ x ≠ .G11a), ?_, by decide⟩
  intro x hx
  cases x <;> first | exact newton_label | exact ⟨rfl, trivial⟩ | exact trivial | exact absurd hx (by decide)

/-- With the lane's line counted, no reading of G2 and G15 gives more than 16. -/
theorem lane_any_reading_max (g2 : R2) (g15 : R15) (b : Bool) (c : Case) (w : Gate → Bool)
    (h : Allowed ⟨g2, g15, .lane, b⟩ c w) : passes w ≤ 16 :=
  miss_one w .G11a fun hw => lane_supply_false (h _ hw)

theorem lane_any_reading_max_bad (g2 : R2) (g15 : R15) (b : Bool) (c : Case) (w : Gate → Bool)
    (h : Allowed ⟨g2, g15, .lane, b⟩ c w) : passes w ≤ 15 :=
  miss_one w .G11a fun hw => lane_supply_false (h _ hw)

/-! ### Gate files only: the lane's supply line is not a gate clause; G15 still on the Newton side for every theory -/

theorem gate_max (g2 : R2) (hg : g2 ≠ .ara3) (r11 : R11) (b : Bool) (c : Case) (w : Gate → Bool)
    (h : Allowed ⟨g2, .prx1, r11, b⟩ c w) : passes w ≤ 16 := by
  by_cases h2 : w .G2 = true
  · refine miss_one w .G15 fun h15 => ?_
    have a2 := h _ h2
    have a15 := h _ h15
    cases g2
    · exact hg rfl
    · exact a2
    · exact band_newton_exclusive c ⟨a2, a15⟩
  · exact miss_one w .G2 h2

theorem gate_max_bad (g2 : R2) (hg : g2 ≠ .ara3) (r11 : R11) (b : Bool) (c : Case) (w : Gate → Bool)
    (h : Allowed ⟨g2, .prx1, r11, b⟩ c w) : passes w ≤ 15 := by
  by_cases h2 : w .G2 = true
  · refine miss_one w .G15 fun h15 => ?_
    have a2 := h _ h2
    have a15 := h _ h15
    cases g2
    · exact hg rfl
    · exact a2
    · exact band_newton_exclusive c ⟨a2, a15⟩
  · exact miss_one w .G2 h2

/-- Sixteen is reached, so "at most 15" is not a consequence of the gate files. -/
theorem gate_max_attained : ∃ c w, Allowed ⟨.prx1, .prx1, .gate, false⟩ c w ∧ passes w = 16 := by
  refine ⟨newtonCase, fun x => decide (x ≠ .G2), ?_, by decide⟩
  intro x hx
  cases x <;> first | exact newton_label | exact lensing_fits _ rfl rfl | exact ⟨rfl, trivial⟩ | exact trivial |
    exact absurd hx (by decide)

theorem gate_max_attained_bad : ∃ c w, Allowed ⟨.prx1, .prx1, .gate, false⟩ c w ∧ passes w = 17 := by
  refine ⟨newtonCase, fun x => decide (x ≠ .G2), ?_, by decide⟩
  intro x hx
  cases x <;> first | exact newton_label | exact lensing_fits _ rfl rfl | exact ⟨rfl, trivial⟩ | exact trivial |
    exact absurd hx (by decide)

/-! ### Most generous honest reading -/

/-- The clauses as first written (2026-12-02), with the present G11a gate clause: all 17 can hold together. -/
theorem first_text_all : ∃ c w, Allowed ⟨.ara3, .ara3, .gate, false⟩ c w ∧ passes w = 17 := by
  refine ⟨bandCase, fun _ => true, ?_, by decide⟩
  intro x _
  cases x <;> first | exact fun f => (boost_label f).1 | exact fun f => (boost_label f).2 | exact lensing_fits _ rfl rfl |
    exact ⟨rfl, trivial⟩ | exact trivial

theorem first_text_all_bad : ∃ c w, Allowed ⟨.ara3, .ara3, .lane, false⟩ c w ∧ passes w = 17 := by
  refine ⟨bandCase, fun _ => true, ?_, by decide⟩
  intro x _
  cases x <;> first | exact fun f => (boost_label f).1 | exact fun f => (boost_label f).2 | exact lensing_fits _ rfl rfl |
    exact ⟨rfl, trivial⟩ | exact trivial

/-- G2 by the later data clause and G15 read for the graded theory's own prediction: all 17 can hold together. -/
theorem own_prediction_all : ∃ c w, Allowed ⟨.qw13, .own, .gate, false⟩ c w ∧ passes w = 17 := by
  refine ⟨bandCase, fun _ => true, ?_, by decide⟩
  intro x _
  cases x <;> first | exact boost_label | exact lensing_fits _ rfl rfl | exact ⟨rfl, trivial⟩ |
    exact Or.inl (fun f => ⟨(boost_label f).2, (boost_label f).1⟩) | exact trivial

theorem own_prediction_all_bad : ∃ c w, Allowed ⟨.qw13, .prx1, .gate, false⟩ c w ∧ passes w = 17 := by
  refine ⟨bandCase, fun _ => true, ?_, by decide⟩
  intro x _
  cases x <;> first | exact boost_label | exact lensing_fits _ rfl rfl | exact ⟨rfl, trivial⟩ |
    exact Or.inl (fun f => ⟨(boost_label f).2, (boost_label f).1⟩) | exact trivial

/-- A theory that predicts Newtonian binaries still misses at least one, under every reading of G2. -/
theorem newton_theory_max (g2 : R2) (r11 : R11) (b : Bool) (c : Case) (hN : ∀ f, |c.pred f - 1| ≤ 0.001)
    (w : Gate → Bool) (h : Allowed ⟨g2, .own, r11, b⟩ c w) : passes w ≤ 16 := by
  have hout : ¬ InBand .can (c.pred .can) := by
    rintro ⟨h1, _⟩
    have := (abs_le.mp (hN .can)).2
    norm_num [lo] at h1
    linarith
  by_cases h2 : w .G2 = true
  · refine miss_one w .G15 fun h15 => ?_
    have a2 := h _ h2
    cases g2
    · exact hout (a2 .can)
    · exact a2
    · rcases h _ h15 with hb | hn
      · exact hout (hb .can).1
      · exact band_newton_exclusive c ⟨a2, fun f => (hn f).2⟩
  · exact miss_one w .G2 h2

theorem newton_theory_max_bad (g2 : R2) (r11 : R11) (b : Bool) (c : Case) (hN : ∀ f, |c.pred f - 1| ≤ 0.001)
    (w : Gate → Bool) (h : Allowed ⟨g2, .own, r11, b⟩ c w) : passes w ≤ 15 := by
  have hout : ¬ InBand .can (c.pred .can) := by
    rintro ⟨h1, _⟩
    have := (abs_le.mp (hN .can)).2
    norm_num [lo] at h1
    linarith
  by_cases h2 : w .G2 = true
  · refine miss_one w .G15 fun h15 => ?_
    have a2 := h _ h2
    cases g2
    · exact hout (a2 .can)
    · exact a2
    · rcases h _ h15 with hb | hn
      · exact hout (hb .can).1
      · exact band_newton_exclusive c ⟨a2, fun f => (hn f).2⟩
  · exact miss_one w .G2 h2

/-! ### Form B itself: G0b closed, PRX1's table (no G2 PASS cell) -/

theorem formB_gate_max (r15 : R15) (r11 : R11) (c : Case) (w : Gate → Bool)
    (h : Allowed ⟨.prx1, r15, r11, true⟩ c w) : passes w ≤ 15 :=
  miss_two w .G0b .G2 (by decide) (fun hw => Bool.noConfusion (h _ hw).1) (fun hw => h _ hw)

theorem formB_gate_max_bad (r15 : R15) (r11 : R11) (c : Case) (w : Gate → Bool)
    (h : Allowed ⟨.prx1, r15, r11, true⟩ c w) : passes w ≤ 14 :=
  miss_two w .G0b .G2 (by decide) (fun hw => Bool.noConfusion (h _ hw).1) (fun hw => h _ hw)

theorem formB_gate_attained : ∃ c w, Allowed ⟨.prx1, .prx1, .gate, true⟩ c w ∧ passes w = 15 := by
  refine ⟨newtonCase, fun x => decide (x ≠ .G0b ∧ x ≠ .G2), ?_, by decide⟩
  intro x hx
  cases x <;> first | exact newton_label | exact lensing_fits _ rfl rfl | exact trivial | exact absurd hx (by decide)

theorem formB_gate_attained_bad : ∃ c w, Allowed ⟨.prx1, .prx1, .gate, true⟩ c w ∧ passes w = 16 := by
  refine ⟨newtonCase, fun x => decide (x ≠ .G0b ∧ x ≠ .G2), ?_, by decide⟩
  intro x hx
  cases x <;> first | exact newton_label | exact lensing_fits _ rfl rfl | exact trivial | exact absurd hx (by decide)

theorem formB_lane_max (r15 : R15) (c : Case) (w : Gate → Bool)
    (h : Allowed ⟨.prx1, r15, .lane, true⟩ c w) : passes w ≤ 14 :=
  miss_three w (fun hw => Bool.noConfusion (h _ hw).1) (fun hw => h _ hw) (fun hw => lane_supply_false (h _ hw))

theorem formB_lane_max_bad (r15 : R15) (c : Case) (w : Gate → Bool)
    (h : Allowed ⟨.prx1, r15, .lane, true⟩ c w) : passes w ≤ 13 :=
  miss_three w (fun hw => Bool.noConfusion (h _ hw).1) (fun hw => h _ hw) (fun hw => lane_supply_false (h _ hw))

end SHO16M
