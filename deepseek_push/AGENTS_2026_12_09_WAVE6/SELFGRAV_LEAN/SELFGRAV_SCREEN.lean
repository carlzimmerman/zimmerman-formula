/-
SELFGRAV_SCREEN: the self-gravity screen's conditional arithmetic and separation.

Scope. This file formalizes the WAVE6 candidate screen

    q       = g_self / g_ext                                        (the self-gravity ratio)
    S(q)    = 1 / (1 + (q/q*)^n)                                    (the transition function)

and proves the CONDITIONAL theorem the brief asks for: GIVEN the four systems' q-values
as stated bands and GIVEN one (q*, n) that clears the two binding endpoints, the four
screen amplitudes fall on the required sides of 0.02 / 0.98 and the four words follow
(WB Newtonian, 105 outer Newtonian, SPARC inner boosted, dwarf inner boosted).

WHAT THIS FILE DOES NOT DO. It does not compute q from any galaxy, does not check the
q-values against data, does not fit (q*, n), and does not prove the physical screen.
The q-values enter as hypotheses. A green build means: *if* the q-bands are right and
*if* the (q*, n) below is the screen's, *then* the arithmetic gives exactly those four
words - and the file says nothing about whether either "if" holds. It changes no gate
word: G2 and G10c read as they read on the record; the words below are the SCREEN's
words, not the gates'.

TWO DEFECTS IN THE LITERAL BRIEF, both proved here rather than assumed away.

  (1) ORIENTATION. The brief displays S(q) = 1/(1 + (q/q*)^n) *and* asks for S(WB) <= 0.02
      with q_WB ~ 0.1, and S(SPARC inner) >= 0.98 with q ~ 1-15. Those cannot both hold:
      the displayed form is DECREASING in q (for q, q* > 0), so it assigns the wide binary
      S >= 4/5 and the SPARC inner region S <= 1/3 - the two words exactly reversed.
      `disp_reverses_words` proves the reversal; `disp_WB_exceeds_newtonian` proves the
      displayed form at the brief's (q*, n) = (1/2, 1) puts the wide binary above 0.02.
      The fix used below is the same one-parameter family in its boost orientation,
      S_boost = 1 - S_disp = q^n/(q^n + q*^n) (identity proved in
      `Sboost_eq_one_sub_Sdisp`), which is INCREASING in q: 0 as q -> 0 (external-field
      dominated = Newtonian) and 1 as q -> infinity (self-gravitating = boosted). That is
      the physics the brief states in words: "a system feels the boost only where its own
      gravitational field dominates the external field at the radius being measured".

  (2) n = 1 CANNOT SEPARATE. Even in the corrected orientation, one q* and n = 1 cannot
      put S(3/10) <= 0.02 and S(1) >= 0.98: `n1_no_separation` proves that for EVERY
      q* > 0, S(3/10) <= 0.02 forces S(1) <= 10/157 < 0.98. So the brief's "q* = 0.5,
      n = 1" is arithmetically dead on its own stated q-windows, before any data are
      touched. What survives: q* = 1/2 with a steep enough slope. `eight_is_minimal`
      proves n <= 7 fails at the 105's top edge and n = 8 clears it, so (q*, n) =
      (1/2, 8) is the smallest integer-slope pair at the brief's own q* that separates
      the brief's own q-windows. That is a DERIVED value, not a fit and not an adoption.

The q-values (inputs, never derived here except the wide binary's, which follows from
the brief's two stated fields):
  WB          q in [1/10, 1/8]      <- g_self = 2.22e-11, g_ext = 1.78e-10..2.2e-10
                                       m/s^2 (WAVE6_BRIEF line 29); the band is PROVED
                                       from those g's in `qWB_band`.
  105 outer   q in [1/10, 3/10]     <- WAVE6_BRIEF line 10 / line 30 ("q ~ 0.1-0.3")
  SPARC inner q in [1, 15]          <- WAVE6_BRIEF line 10 ("q ~ 1-15")
  dwarf inner q in [10, 20]         <- WAVE6_BRIEF line 30 ("q ~ 10-20")
Lane 1 (SELFGRAV) had written no row-by-row q-values when this file was written; the
three bands above are therefore the brief's stated ranges carried as hypotheses, NOT
computed numbers. Nothing here replaces Lane 1, and nothing here is a gate word.

Sources, read only (nothing adopted):
  deepseek_push/AGENTS_2026_12_09_WAVE6/WAVE6_BRIEF.md
  deepseek_push/AGENTS_2026_12_09_WAVE2/LEAN_CLOSURE/CLOSURE_W2.lean   (style)
  deepseek_push/AGENTS_2026_12_09/NOGO2/NOGO2.lean                     (style)
  deepseek_push/AGENTS_2026_12_09/EXTFIELD/REPORT.md                   (MW field, context)

Zero proof-term sorry. Axiom audit at the foot; expected subset
{propext, Classical.choice, Quot.sound}.
-/

import Mathlib

namespace SelfGravScreen

/-! ## 0. The two functions and the identity between them -/

/-- The self-gravity ratio `q = g_self / g_ext`. -/
noncomputable def qOf (gSelf gExt : ℝ) : ℝ := gSelf / gExt

/-- The brief's displayed transition function, `S(q) = 1/(1 + (q/q*)^n)`. It is
DECREASING in `q` (see `Sdisp_antitone`): it is the *suppression* of the boost by the
external field, not the boost. -/
noncomputable def Sdisp (qstar q : ℝ) (n : ℕ) : ℝ := 1 / (1 + (q / qstar) ^ n)

/-- The boost amplitude in the same one-parameter family,
`S_boost(q) = q^n/(q^n + q*^n) = 1 - S_disp(q)`. It is INCREASING in `q`: 0 as
`q -> 0` (external-field dominated, Newtonian) and 1 as `q -> infinity`
(self-gravitating, boosted). This is the quantity the four words are read on. -/
noncomputable def Sboost (qstar q : ℝ) (n : ℕ) : ℝ := q ^ n / (q ^ n + qstar ^ n)

/-- **The identity.** For `q, q* > 0`, the boost amplitude is one minus the brief's
displayed form: the two are one family read on opposite sides of one half. -/
theorem Sboost_eq_one_sub_Sdisp {qstar q : ℝ} (hqs : 0 < qstar) (hq : 0 < q) (n : ℕ) :
    Sboost qstar q n = 1 - Sdisp qstar q n := by
  have hqsn : qstar ^ n ≠ 0 := pow_ne_zero n hqs.ne'
  have hqn : q ^ n ≠ 0 := pow_ne_zero n hq.ne'
  have hpos : (0 : ℝ) < (q / qstar) ^ n := by positivity
  have hD : (1 : ℝ) + (q / qstar) ^ n ≠ 0 := by positivity
  unfold Sboost Sdisp
  rw [div_pow]
  field_simp
  ring

/-- **Monotonicity.** `S_boost` is nondecreasing in `q` on `q > 0`, at every `q* > 0`
and every `n`. This is what lets one endpoint value stand for a whole band. -/
theorem Sboost_mono (qstar : ℝ) (hqs : 0 < qstar) (n : ℕ) :
    MonotoneOn (fun q => Sboost qstar q n) (Set.Ioi 0) := by
  intro q1 h1 q2 h2 hle
  have h1' : 0 < q1 := h1
  have h2' : 0 < q2 := h2
  have hp : q1 ^ n ≤ q2 ^ n := pow_le_pow_left₀ h1'.le hle n
  have hqn : (0 : ℝ) < qstar ^ n := pow_pos hqs n
  have hd1 : (0 : ℝ) < q1 ^ n + qstar ^ n := by positivity
  have hd2 : (0 : ℝ) < q2 ^ n + qstar ^ n := by positivity
  unfold Sboost
  rw [div_le_div_iff₀ hd1 hd2]
  nlinarith [mul_le_mul_of_nonneg_right hp hqn.le]

/-- `S_disp` is nonincreasing in `q` (every `q* > 0`, every `n`), since it is
`1 - S_boost`. This is defect (1) in general form: the brief's displayed form gives the
LARGEST value to the SMALLEST `q`. -/
theorem Sdisp_antitone (qstar : ℝ) (hqs : 0 < qstar) (n : ℕ) :
    AntitoneOn (fun q => Sdisp qstar q n) (Set.Ioi 0) := by
  intro q1 h1 q2 h2 hle
  have m := Sboost_mono qstar hqs n h1 h2 hle
  have e1 : Sdisp qstar q1 n = 1 - Sboost qstar q1 n := by
    rw [Sboost_eq_one_sub_Sdisp hqs h1 n]; ring
  have e2 : Sdisp qstar q2 n = 1 - Sboost qstar q2 n := by
    rw [Sboost_eq_one_sub_Sdisp hqs h2 n]; ring
  change Sdisp qstar q2 n ≤ Sdisp qstar q1 n
  rw [e1, e2]
  linarith

/-! ## 1. The four q-bands (inputs) -/

/-- A closed band `[lo, hi]` on the real line. -/
def InBand (lo hi q : ℝ) : Prop := lo ≤ q ∧ q ≤ hi

noncomputable def qWBlo : ℝ := 1 / 10
noncomputable def qWBhi : ℝ := 1 / 8
noncomputable def q105lo : ℝ := 1 / 10
noncomputable def q105hi : ℝ := 3 / 10
def qSPlo : ℝ := 1
def qSPhi : ℝ := 15
def qDWlo : ℝ := 10
def qDWhi : ℝ := 20

theorem qWBlo_pos : (0 : ℝ) < qWBlo := by unfold qWBlo; norm_num
theorem q105lo_pos : (0 : ℝ) < q105lo := by unfold q105lo; norm_num
theorem qSPlo_pos : (0 : ℝ) < qSPlo := by unfold qSPlo; norm_num
theorem qDWlo_pos : (0 : ℝ) < qDWlo := by unfold qDWlo; norm_num

/-- Bridge: the wide binary's top edge sits below the 105's. -/
theorem qWBhi_le : qWBhi ≤ (3 / 10 : ℝ) := by unfold qWBhi; norm_num
/-- Bridge: the SPARC band's floor is `1`. -/
theorem qSPlo_eq_one : qSPlo = (1 : ℝ) := by unfold qSPlo; norm_num
/-- Bridge: the dwarf band's floor is `10`, hence above `1`. -/
theorem one_le_qDWlo : (1 : ℝ) ≤ qDWlo := by unfold qDWlo; norm_num
/-- Bridge: the 105's top edge is `3/10`. -/
theorem q105hi_eq : q105hi = (3 / 10 : ℝ) := by unfold q105hi; norm_num

/-- The wide binary's stated self-field, `G(1.5 Msun)/(20 kAU)^2 = 2.22e-11 m/s^2`. -/
noncomputable def gSelfWB : ℝ := 222 / 10 ^ 13
/-- The wide binary's stated external field, low end: `1.78e-10 m/s^2`. -/
noncomputable def gExtWBlo : ℝ := 178 / 10 ^ 12
/-- The wide binary's stated external field, high end: `2.2e-10 m/s^2`. -/
noncomputable def gExtWBhi : ℝ := 22 / 10 ^ 11

theorem gSelfWB_pos : (0 : ℝ) < gSelfWB := by unfold gSelfWB; norm_num
theorem gExtWBlo_pos : (0 : ℝ) < gExtWBlo := by unfold gExtWBlo; norm_num
theorem gExtWBlo_le_hi : gExtWBlo ≤ gExtWBhi := by unfold gExtWBlo gExtWBhi; norm_num

theorem gExtWB_pos (g : ℝ) (h : gExtWBlo ≤ g) : (0 : ℝ) < g :=
  lt_of_lt_of_le gExtWBlo_pos h

/-- The numeric core of the wide binary's band: the two endpoint products. -/
theorem qWB_core :
    (1 / 10 : ℝ) * gExtWBhi ≤ gSelfWB ∧ gSelfWB ≤ (1 / 8) * gExtWBlo := by
  unfold gExtWBhi gSelfWB gExtWBlo
  constructor <;> norm_num

/-- **The wide binary's q-band, derived from its two stated fields.**
For any external field in the brief's stated range, `q_WB = g_self/g_ext` lies in
`[1/10, 1/8]` - i.e. the brief's stated q = 0.10-0.125 is what its own g's give. -/
theorem qWB_band (g : ℝ) (hlo : gExtWBlo ≤ g) (hhi : g ≤ gExtWBhi) :
    InBand qWBlo qWBhi (qOf gSelfWB g) := by
  have hg : 0 < g := gExtWB_pos g hlo
  have hc := qWB_core
  constructor
  · unfold qOf qWBlo
    rw [le_div_iff₀ hg]
    have h1 : (1 / 10 : ℝ) * g ≤ (1 / 10) * gExtWBhi :=
      mul_le_mul_of_nonneg_left hhi (by norm_num)
    linarith [h1, hc.1]
  · unfold qOf qWBhi
    rw [div_le_iff₀ hg]
    have h1 : (1 / 8 : ℝ) * gExtWBlo ≤ (1 / 8) * g :=
      mul_le_mul_of_nonneg_left hlo (by norm_num)
    linarith [h1, hc.2]

/-! ## 2. Defect (1): the brief's displayed form reverses the two words

At the brief's own `q* = 1/2`, `n = 1`: the wide binary's band gives `S_disp >= 4/5`
(so it reads BOOSTED, not Newtonian), and any `q >= 1` - the SPARC inner band's low end -
gives `S_disp <= 1/3` (so it reads NEWTONIAN, not boosted). The words come out swapped,
whatever the data. -/

/-- On the wide binary's band the displayed form is at least `4/5`. -/
theorem disp_WB_at_least (q : ℝ) (h1 : qWBlo ≤ q) (h2 : q ≤ qWBhi) :
    (4 / 5 : ℝ) ≤ Sdisp (1 / 2) q 1 := by
  have hq : (0 : ℝ) < q := lt_of_lt_of_le qWBlo_pos h1
  have hd : (0 : ℝ) < 1 + q / (1 / 2) := by positivity
  have hle : 1 + q / (1 / 2) ≤ 5 / 4 := by
    have hq2 : q / (1 / 2 : ℝ) = 2 * q := by ring
    rw [hq2]
    have h3 : q ≤ (1 / 8 : ℝ) := h2
    linarith
  have h3 : (1 : ℝ) / (5 / 4) ≤ 1 / (1 + q / (1 / 2)) :=
    one_div_le_one_div_of_le hd hle
  have h5 : (1 : ℝ) / (5 / 4) ≤ Sdisp (1 / 2) q 1 := by
    unfold Sdisp
    simpa using h3
  calc (4 / 5 : ℝ) = 1 / (5 / 4) := by norm_num
    _ ≤ Sdisp (1 / 2) q 1 := h5

/-- At `q >= 1` the displayed form is at most `1/3`. -/
theorem disp_inner_at_most (q : ℝ) (h : 1 ≤ q) :
    Sdisp (1 / 2) q 1 ≤ 1 / 3 := by
  have hq : (0 : ℝ) < q := by linarith
  have hd : (0 : ℝ) < 1 + q / (1 / 2) := by positivity
  have hle : (3 : ℝ) ≤ 1 + q / (1 / 2) := by
    have hq2 : q / (1 / 2 : ℝ) = 2 * q := by ring
    rw [hq2]; linarith
  have h3 : (1 : ℝ) / (1 + q / (1 / 2)) ≤ 1 / 3 :=
    one_div_le_one_div_of_le (by norm_num) hle
  unfold Sdisp
  simpa using h3

/-- **The reversal.** The displayed form ranks the wide binary ABOVE the SPARC inner
band, the exact opposite of the two words the brief requires. -/
theorem disp_reverses_words (qWB qIn : ℝ)
    (hWB1 : qWBlo ≤ qWB) (hWB2 : qWB ≤ qWBhi) (hIn : 1 ≤ qIn) :
    Sdisp (1 / 2) qIn 1 < Sdisp (1 / 2) qWB 1 := by
  have h1 := disp_WB_at_least qWB hWB1 hWB2
  have h2 := disp_inner_at_most qIn hIn
  linarith

/-- **Defect (1), at the brief's own `(q*, n) = (1/2, 1)`:** the wide binary's displayed
value exceeds the Newtonian threshold `0.02` everywhere on its band. -/
theorem disp_WB_exceeds_newtonian (q : ℝ) (h1 : qWBlo ≤ q) (h2 : q ≤ qWBhi) :
    (1 / 50 : ℝ) < Sdisp (1 / 2) q 1 :=
  lt_of_lt_of_le (by norm_num) (disp_WB_at_least q h1 h2)

/-! ## 3. Defect (2): no single `q*` works at `n = 1`

In the corrected orientation, `S_boost(q*, ·, 1) = q/(q + q*)`. Clearing the 105's top
edge `3/10` at `0.02` forces `q* >= 147/10`; then the SPARC inner floor `q = 1` reads at
most `10/157 = 0.064 < 0.98`. So `n = 1` cannot separate the brief's own q-windows with
any single `q*`. -/

theorem n1_no_separation (qstar : ℝ) (hqs : 0 < qstar)
    (h105 : Sboost qstar (3 / 10) 1 ≤ 1 / 50) : Sboost qstar 1 1 < 98 / 100 := by
  have hd : (0 : ℝ) < 3 / 10 + qstar := by linarith
  have h1 : (3 / 10 : ℝ) / (3 / 10 + qstar) ≤ 1 / 50 := by
    simpa [Sboost, pow_one] using h105
  rw [div_le_iff₀ hd] at h1
  have hq : (147 / 10 : ℝ) ≤ qstar := by nlinarith
  have h2 : (157 / 10 : ℝ) ≤ 1 + qstar := by linarith
  have h3 : (1 : ℝ) / (1 + qstar) ≤ 1 / (157 / 10) :=
    one_div_le_one_div_of_le (by norm_num) h2
  have h6 : Sboost qstar 1 1 = (1 : ℝ) / (1 + qstar) := by
    unfold Sboost
    norm_num
  calc Sboost qstar 1 1 = (1 : ℝ) / (1 + qstar) := h6
    _ ≤ 1 / (157 / 10) := h3
    _ = 10 / 157 := by norm_num
    _ < 98 / 100 := by norm_num

/-- The same statement with the hypotheses in the order the four words are read. -/
theorem n1_impossible (qstar : ℝ) (hqs : 0 < qstar) :
    ¬ (Sboost qstar (3 / 10) 1 ≤ 1 / 50 ∧ (98 / 100 : ℝ) ≤ Sboost qstar 1 1) := by
  rintro ⟨h1, h2⟩
  have h3 := n1_no_separation qstar hqs h1
  linarith

/-! ## 4. The endpoint evaluations at `(q*, n) = (1/2, 8)`

`q* = 1/2` is the brief's value. `n = 8` is the smallest integer slope at that `q*`
for which the brief's own q-windows separate; `eight_is_minimal` proves `n <= 7` fails
at the 105's top edge. Both are arithmetic facts about the stated bands, not fits. -/

/-- The 105's top edge, `q = 3/10`, clears the Newtonian threshold. -/
theorem S_3_10_le : Sboost (1 / 2) (3 / 10) 8 ≤ 1 / 50 := by
  unfold Sboost
  norm_num

/-- The wide binary's top edge, `q = 1/8`, clears it too. -/
theorem S_1_8_le : Sboost (1 / 2) (1 / 8) 8 ≤ 1 / 50 := by
  unfold Sboost
  norm_num

/-- The SPARC inner floor, `q = 1`, clears the boosted threshold. -/
theorem S_1_ge : (98 / 100 : ℝ) ≤ Sboost (1 / 2) 1 8 := by
  unfold Sboost
  norm_num

/-- The dwarf inner floor, `q = 10`, clears it too. -/
theorem S_10_ge : (98 / 100 : ℝ) ≤ Sboost (1 / 2) 10 8 := by
  unfold Sboost
  norm_num

/-- `1/50` is strictly below `98/100`: the two thresholds leave a 0.96 gap. -/
theorem thresholds_gap : (1 / 50 : ℝ) < 98 / 100 := by norm_num

/-- **The gap at `(1/2, 8)`, quantitatively:** at least `0.96` between the 105's top
edge and the SPARC inner floor. -/
theorem separation_gap :
    (96 / 100 : ℝ) ≤ Sboost (1 / 2) 1 8 - Sboost (1 / 2) (3 / 10) 8 := by
  linarith [S_1_ge, S_3_10_le]

/-- `n <= 7` fails at the 105's top edge, at `q* = 1/2`. -/
theorem seven_insufficient : ∀ n : ℕ, n ≤ 7 → (1 / 50 : ℝ) < Sboost (1 / 2) (3 / 10) n := by
  intro n hn
  interval_cases n <;> (unfold Sboost; norm_num)

/-- **`n = 8` is minimal at `q* = 1/2`:** seven slopes are not enough, eight is. -/
theorem eight_is_minimal :
    (1 / 50 : ℝ) < Sboost (1 / 2) (3 / 10) 7 ∧ Sboost (1 / 2) (3 / 10) 8 ≤ 1 / 50 :=
  ⟨seven_insufficient 7 (by norm_num), S_3_10_le⟩

/-! ## 5. The words -/

/-- The screen's word for a system. `undecided` is the honest third case: an amplitude
strictly inside `(0.02, 0.98)` reads neither Newtonian nor boosted. -/
inductive ScreenWord where
  | newtonian
  | boosted
  | undecided
  deriving DecidableEq, Repr

/-- The reading rule: `S <= 0.02` is Newtonian, `0.98 <= S` is boosted, otherwise
undecided. -/
noncomputable def wordOf (s : ℝ) : ScreenWord :=
  if s ≤ 1 / 50 then .newtonian else if 98 / 100 ≤ s then .boosted else .undecided

/-! ## 6. The conditional theorem

`screen_words_of_endpoints` is the theorem: GIVEN one `(q*, n)` whose two binding
endpoint values clear 0.02 and 0.98, and GIVEN the four q-bands, the four amplitudes and
the separation follow. `screen_separation` instantiates it at the brief's `q* = 1/2` and
the derived minimal slope `n = 8`. -/

/-- **The conditional theorem.** One `(q*, n)` that clears the 105's top edge and the
SPARC inner floor separates all four systems, at every q in the stated bands. -/
theorem screen_words_of_endpoints
    (qstar : ℝ) (hqs : 0 < qstar) (n : ℕ)
    (h105 : Sboost qstar (3 / 10) n ≤ 1 / 50)
    (hSP : (98 / 100 : ℝ) ≤ Sboost qstar 1 n)
    (qWB q105 qSP qDW : ℝ)
    (hWB : InBand qWBlo qWBhi qWB)
    (h105b : InBand q105lo q105hi q105)
    (hSPb : InBand qSPlo qSPhi qSP)
    (hDWb : InBand qDWlo qDWhi qDW) :
    Sboost qstar qWB n ≤ 1 / 50 ∧
    Sboost qstar q105 n ≤ 1 / 50 ∧
    (98 / 100 : ℝ) ≤ Sboost qstar qSP n ∧
    (98 / 100 : ℝ) ≤ Sboost qstar qDW n ∧
    Sboost qstar qWB n < Sboost qstar qSP n ∧
    Sboost qstar q105 n < Sboost qstar qSP n := by
  have hmono := Sboost_mono qstar hqs n
  have hWBpos : (0 : ℝ) < qWB := lt_of_lt_of_le qWBlo_pos hWB.1
  have h105pos : (0 : ℝ) < q105 := lt_of_lt_of_le q105lo_pos h105b.1
  have hSPpos : (0 : ℝ) < qSP := lt_of_lt_of_le qSPlo_pos hSPb.1
  have hDWpos : (0 : ℝ) < qDW := lt_of_lt_of_le qDWlo_pos hDWb.1
  have hWBtop : qWB ≤ (3 / 10 : ℝ) := le_trans hWB.2 qWBhi_le
  have h105top : q105 ≤ (3 / 10 : ℝ) := by
    rw [← q105hi_eq]; exact h105b.2
  have hSPbot : (1 : ℝ) ≤ qSP := by
    rw [← qSPlo_eq_one]; exact hSPb.1
  have hDWbot : (1 : ℝ) ≤ qDW := le_trans one_le_qDWlo hDWb.1
  have e1 : Sboost qstar qWB n ≤ Sboost qstar (3 / 10) n :=
    hmono (Set.mem_Ioi.mpr hWBpos) (Set.mem_Ioi.mpr (by norm_num)) hWBtop
  have e2 : Sboost qstar q105 n ≤ Sboost qstar (3 / 10) n :=
    hmono (Set.mem_Ioi.mpr h105pos) (Set.mem_Ioi.mpr (by norm_num)) h105top
  have e3 : Sboost qstar 1 n ≤ Sboost qstar qSP n :=
    hmono (Set.mem_Ioi.mpr (by norm_num)) (Set.mem_Ioi.mpr hSPpos) hSPbot
  have e4 : Sboost qstar 1 n ≤ Sboost qstar qDW n :=
    hmono (Set.mem_Ioi.mpr (by norm_num)) (Set.mem_Ioi.mpr hDWpos) hDWbot
  have h1 : Sboost qstar qWB n ≤ 1 / 50 := le_trans e1 h105
  have h2 : Sboost qstar q105 n ≤ 1 / 50 := le_trans e2 h105
  have h3 : (98 / 100 : ℝ) ≤ Sboost qstar qSP n := le_trans hSP e3
  have h4 : (98 / 100 : ℝ) ≤ Sboost qstar qDW n := le_trans hSP e4
  exact ⟨h1, h2, h3, h4, by linarith, by linarith⟩

/-- **The instance at the brief's `q* = 1/2` and the derived slope `n = 8`.** -/
theorem screen_separation
    (qWB q105 qSP qDW : ℝ)
    (hWB : InBand qWBlo qWBhi qWB)
    (h105b : InBand q105lo q105hi q105)
    (hSPb : InBand qSPlo qSPhi qSP)
    (hDWb : InBand qDWlo qDWhi qDW) :
    Sboost (1 / 2) qWB 8 ≤ 1 / 50 ∧
    Sboost (1 / 2) q105 8 ≤ 1 / 50 ∧
    (98 / 100 : ℝ) ≤ Sboost (1 / 2) qSP 8 ∧
    (98 / 100 : ℝ) ≤ Sboost (1 / 2) qDW 8 ∧
    Sboost (1 / 2) qWB 8 < Sboost (1 / 2) qSP 8 ∧
    Sboost (1 / 2) q105 8 < Sboost (1 / 2) qSP 8 :=
  screen_words_of_endpoints (1 / 2) (by norm_num) 8 S_3_10_le S_1_ge
    qWB q105 qSP qDW hWB h105b hSPb hDWb

/-! ### The four words, on the bands -/

theorem word_WB (q : ℝ) (h : InBand qWBlo qWBhi q) :
    wordOf (Sboost (1 / 2) q 8) = .newtonian := by
  have hq : (0 : ℝ) < q := lt_of_lt_of_le qWBlo_pos h.1
  have htop : q ≤ (3 / 10 : ℝ) := le_trans h.2 qWBhi_le
  have hle : Sboost (1 / 2) q 8 ≤ 1 / 50 :=
    le_trans (Sboost_mono (1 / 2) (by norm_num) 8
      (Set.mem_Ioi.mpr hq) (Set.mem_Ioi.mpr (by norm_num)) htop) S_3_10_le
  unfold wordOf
  split_ifs with h1
  · rfl
  · exfalso
    exact absurd hle h1

theorem word_105 (q : ℝ) (h : InBand q105lo q105hi q) :
    wordOf (Sboost (1 / 2) q 8) = .newtonian := by
  have hq : (0 : ℝ) < q := lt_of_lt_of_le q105lo_pos h.1
  have htop : q ≤ (3 / 10 : ℝ) := by rw [← q105hi_eq]; exact h.2
  have hle : Sboost (1 / 2) q 8 ≤ 1 / 50 :=
    le_trans (Sboost_mono (1 / 2) (by norm_num) 8
      (Set.mem_Ioi.mpr hq) (Set.mem_Ioi.mpr (by norm_num)) htop) S_3_10_le
  unfold wordOf
  split_ifs with h1
  · rfl
  · exfalso
    exact absurd hle h1

theorem word_SP (q : ℝ) (h : InBand qSPlo qSPhi q) :
    wordOf (Sboost (1 / 2) q 8) = .boosted := by
  have hq : (0 : ℝ) < q := lt_of_lt_of_le qSPlo_pos h.1
  have hbot : (1 : ℝ) ≤ q := by rw [← qSPlo_eq_one]; exact h.1
  have hge : (98 / 100 : ℝ) ≤ Sboost (1 / 2) q 8 :=
    le_trans S_1_ge (Sboost_mono (1 / 2) (by norm_num) 8
      (Set.mem_Ioi.mpr (by norm_num)) (Set.mem_Ioi.mpr hq) hbot)
  unfold wordOf
  split_ifs
  all_goals first
    | rfl
    | (exfalso; linarith)

theorem word_DW (q : ℝ) (h : InBand qDWlo qDWhi q) :
    wordOf (Sboost (1 / 2) q 8) = .boosted := by
  have hq : (0 : ℝ) < q := lt_of_lt_of_le qDWlo_pos h.1
  have h10 : (10 : ℝ) ≤ q := by
    have h' : qDWlo ≤ q := h.1
    unfold qDWlo at h'
    linarith
  have hm : Sboost (1 / 2) (10 : ℝ) 8 ≤ Sboost (1 / 2) q 8 :=
    Sboost_mono (1 / 2) (by norm_num) 8
      (Set.mem_Ioi.mpr (by norm_num : (0 : ℝ) < 10)) (Set.mem_Ioi.mpr hq) h10
  have hge : (98 / 100 : ℝ) ≤ Sboost (1 / 2) q 8 := le_trans S_10_ge hm
  unfold wordOf
  split_ifs
  all_goals first
    | rfl
    | (exfalso; linarith)

/-- **The four words, as one statement:** every q in the wide binary's band reads
Newtonian, every q in the 105's outer band reads Newtonian, every q in the SPARC inner
band reads boosted, every q in the dwarf inner band reads boosted. -/
theorem the_four_words :
    (∀ q : ℝ, InBand qWBlo qWBhi q → wordOf (Sboost (1 / 2) q 8) = .newtonian) ∧
    (∀ q : ℝ, InBand q105lo q105hi q → wordOf (Sboost (1 / 2) q 8) = .newtonian) ∧
    (∀ q : ℝ, InBand qSPlo qSPhi q → wordOf (Sboost (1 / 2) q 8) = .boosted) ∧
    (∀ q : ℝ, InBand qDWlo qDWhi q → wordOf (Sboost (1 / 2) q 8) = .boosted) :=
  ⟨word_WB, word_105, word_SP, word_DW⟩

/-! ## 7. The wide binary from its fields, and non-vacuity -/

/-- The whole wide-binary chain: from the two stated fields to the word. -/
theorem WB_from_fields (g : ℝ) (hlo : gExtWBlo ≤ g) (hhi : g ≤ gExtWBhi) :
    wordOf (Sboost (1 / 2) (qOf gSelfWB g) 8) = .newtonian :=
  word_WB (qOf gSelfWB g) (qWB_band g hlo hhi)

/-- **Non-vacuity.** The four bands are simultaneously inhabited (nominal values
`1/9`, `1/5`, `2`, `15`), and at those values the four words are the required ones, so
the conditional theorem is not vacuous on its own hypotheses. -/
theorem nonvacuous :
    InBand qWBlo qWBhi (1 / 9) ∧ InBand q105lo q105hi (1 / 5) ∧
    InBand qSPlo qSPhi 2 ∧ InBand qDWlo qDWhi 15 ∧
    wordOf (Sboost (1 / 2) (1 / 9) 8) = .newtonian ∧
    wordOf (Sboost (1 / 2) (1 / 5) 8) = .newtonian ∧
    wordOf (Sboost (1 / 2) 2 8) = .boosted ∧
    wordOf (Sboost (1 / 2) 15 8) = .boosted := by
  refine ⟨?_, ?_, ?_, ?_, word_WB (1 / 9) ?_, word_105 (1 / 5) ?_,
    word_SP 2 ?_, word_DW 15 ?_⟩ <;>
    norm_num [InBand, qWBlo, qWBhi, q105lo, q105hi, qSPlo, qSPhi, qDWlo, qDWhi]

/-- The same, read off the separation theorem directly. -/
theorem nonvacuous_separation :
    Sboost (1 / 2) (1 / 9) 8 ≤ 1 / 50 ∧
    Sboost (1 / 2) (1 / 5) 8 ≤ 1 / 50 ∧
    (98 / 100 : ℝ) ≤ Sboost (1 / 2) 2 8 ∧
    (98 / 100 : ℝ) ≤ Sboost (1 / 2) 15 8 := by
  have h := screen_separation (1 / 9) (1 / 5) 2 15
    (by norm_num [InBand, qWBlo, qWBhi])
    (by norm_num [InBand, q105lo, q105hi])
    (by norm_num [InBand, qSPlo, qSPhi])
    (by norm_num [InBand, qDWlo, qDWhi])
  exact ⟨h.1, h.2.1, h.2.2.1, h.2.2.2.1⟩

/-! ## 8. The state in one statement -/

/-- **The certificate.** (a) the boost amplitude is one minus the brief's displayed
form; (b) the wide binary's q-band follows from its two stated fields; (c) the brief's
displayed form puts the wide binary above the Newtonian threshold at its own
`(q*, n)`; (d) `n = 1` cannot separate the brief's q-windows for any `q*`; (e) at
`q* = 1/2`, `n = 8` the four amplitudes separate with a 0.96 gap; (f) `n = 8` is the
smallest integer slope at `q* = 1/2` that clears the 105's top edge. -/
theorem selfgrav_screen_state :
    (∀ (qstar q : ℝ) (n : ℕ), 0 < qstar → 0 < q →
      Sboost qstar q n = 1 - Sdisp qstar q n) ∧
    (∀ g : ℝ, gExtWBlo ≤ g → g ≤ gExtWBhi → InBand qWBlo qWBhi (qOf gSelfWB g)) ∧
    (∀ q : ℝ, InBand qWBlo qWBhi q → (1 / 50 : ℝ) < Sdisp (1 / 2) q 1) ∧
    (∀ qstar : ℝ, 0 < qstar →
      ¬ (Sboost qstar (3 / 10) 1 ≤ 1 / 50 ∧ (98 / 100 : ℝ) ≤ Sboost qstar 1 1)) ∧
    Sboost (1 / 2) (3 / 10) 8 ≤ 1 / 50 ∧
    (98 / 100 : ℝ) ≤ Sboost (1 / 2) 1 8 ∧
    (96 / 100 : ℝ) ≤ Sboost (1 / 2) 1 8 - Sboost (1 / 2) (3 / 10) 8 ∧
    (1 / 50 : ℝ) < Sboost (1 / 2) (3 / 10) 7 :=
  ⟨fun qstar q n hqs hq => Sboost_eq_one_sub_Sdisp hqs hq n,
   qWB_band,
   fun q h => disp_WB_exceeds_newtonian q h.1 h.2,
   n1_impossible,
   S_3_10_le,
   S_1_ge,
   separation_gap,
   seven_insufficient 7 (by norm_num)⟩

end SelfGravScreen

/-! ## 9. Axiom audit. Allowed set: propext, Classical.choice, Quot.sound. -/
#print axioms SelfGravScreen.qWBlo_pos
#print axioms SelfGravScreen.q105lo_pos
#print axioms SelfGravScreen.qSPlo_pos
#print axioms SelfGravScreen.qDWlo_pos
#print axioms SelfGravScreen.qWBhi_le
#print axioms SelfGravScreen.qSPlo_eq_one
#print axioms SelfGravScreen.one_le_qDWlo
#print axioms SelfGravScreen.q105hi_eq
#print axioms SelfGravScreen.gSelfWB_pos
#print axioms SelfGravScreen.gExtWBlo_pos
#print axioms SelfGravScreen.gExtWBlo_le_hi
#print axioms SelfGravScreen.gExtWB_pos
#print axioms SelfGravScreen.Sboost_eq_one_sub_Sdisp
#print axioms SelfGravScreen.Sboost_mono
#print axioms SelfGravScreen.Sdisp_antitone
#print axioms SelfGravScreen.qWBlo_pos
#print axioms SelfGravScreen.qWB_core
#print axioms SelfGravScreen.qWB_band
#print axioms SelfGravScreen.disp_WB_at_least
#print axioms SelfGravScreen.disp_inner_at_most
#print axioms SelfGravScreen.disp_reverses_words
#print axioms SelfGravScreen.disp_WB_exceeds_newtonian
#print axioms SelfGravScreen.n1_no_separation
#print axioms SelfGravScreen.n1_impossible
#print axioms SelfGravScreen.S_3_10_le
#print axioms SelfGravScreen.S_1_8_le
#print axioms SelfGravScreen.S_1_ge
#print axioms SelfGravScreen.S_10_ge
#print axioms SelfGravScreen.thresholds_gap
#print axioms SelfGravScreen.separation_gap
#print axioms SelfGravScreen.seven_insufficient
#print axioms SelfGravScreen.eight_is_minimal
#print axioms SelfGravScreen.screen_words_of_endpoints
#print axioms SelfGravScreen.screen_separation
#print axioms SelfGravScreen.word_WB
#print axioms SelfGravScreen.word_105
#print axioms SelfGravScreen.word_SP
#print axioms SelfGravScreen.word_DW
#print axioms SelfGravScreen.the_four_words
#print axioms SelfGravScreen.WB_from_fields
#print axioms SelfGravScreen.nonvacuous
#print axioms SelfGravScreen.nonvacuous_separation
#print axioms SelfGravScreen.selfgrav_screen_state
