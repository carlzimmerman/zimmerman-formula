/-
FINAL_CLOSURE: one certificate for the verified state of 2026-12-09 (wave 8).

Scope.  This file certifies, over the copied row words and the copied lane numbers,

  (1) the record tally: 10 PASSES / 5 FAILS / 2 NOT DECIDED, 10 + 5 + 2 = 17, with the
      exact row indices;

  (2) the one reachable improvement, as a CONDITIONAL: G2 moves via the TSS1/TWR1 tidal
      template - the wide binary at Delta = -0.013 inside the measured 8-16 % band,
      S_need = 0.89 of the full-law template, bracketed [0.46, 0.95] - and the same
      template keeps Pal 4 on the law (S ~ 1), so G6 does not pay.  Given those two
      words the table reads 11 / 4 / 2.  The words are computed from the numbers here;
      the numbers are inputs.  The theorem certifies the words and the arithmetic, not
      the template;

  (3) the 105 anomaly's arithmetic: the same-environment contrast -0.63 [-0.74, -0.55]
      dex over 100 vs 100 rows; AUC 0.714 (0.652 with the row errors) against the 0.95
      bar; the q error 0.52 dex (the quadrature of three 0.30-dex terms, 0.3 sqrt 3 =
      0.5196) against the 0.168-dex separation the screen needs (3.1x the error);

  (4) the G0b scale-symmetry no-go: V = mu^2 sigma^2/2 is exactly scale-invariant, the
      charge density scales as lambda^2, every positive share is reachable, and an
      amplitude-fixing quartic gives m_r^2 = -3 mu^2 and c_s^2 = -3, bounded out by the
      CJ1 line at b/mu^2 <= 4/2999997 < 1.334e-6.  5.41 is a boundary condition, not a
      prediction: G0b stays FAILS;

  (5) the G11a / G13a shortfalls: G11a's full charge sector leaves +0.052 dex (2.49
      sigma) where the 2 sigma line is 0.046, closes 63 % of the deficit, and its bin 1
      needs 3.4-3.8x the charge budget (~20 units of charge per region baryon against
      the CMB's 5.41); G13a's best charge profile delivers +11.3 % / +12.1 % against the
      +18.3 % / +27.3 % the line needs, its justified bracket tops at 1.211 against the
      1.2279 line, and the named 17 % ZN1 debt (which would cross) is not adopted.
      Both stay FAILS.

WHAT THIS FILE DOES NOT DO: it does not check the data, the codes, or any physical
screen.  The row words, the amplitudes, the sigmas, the AUCs and the percentages are
copied inputs; the pieces that are *results* - the tallies, the conditional word-to-table
step, the inequalities, the quadrature identity, the scale-symmetry algebra, the ratios -
are proved.  A green build means the arithmetic and the conditional words are right, not
that nature agrees.  It changes no gate word.

Sources, read only (nothing adopted):
  deepseek_push/AGENTS_2026_12_09_WAVE8/WAVE8_BRIEF.md
  deepseek_push/AGENTS_2026_12_09_WAVE2/LEAN_CLOSURE/CLOSURE_W2.lean   (10/5/2, the words)
  deepseek_push/AGENTS_2026_12_09/NOGO2/NOGO2.lean                     (the no-go context)
  deepseek_push/AGENTS_2026_12_09_WAVE6/SELFGRAV_SCREEN.lean           (the q bands, the 0.98 rule)
  deepseek_push/AGENTS_2026_12_09_WAVE6/SELFGRAV/REPORT.md             (0.52 = 32 % of 0.168)
  deepseek_push/AGENTS_2026_12_09_WAVE7/G0B_FIRST/G0B.lean             (the free charge)
  deepseek_push/AGENTS_2026_12_09_WAVE7/G10C_FIRST/G10C_FIRST.lean     (the band-pass core)
  deepseek_push/AGENTS_2026_12_09_WAVE7/G10C_FIRST/REPORT.md           (AUC 0.714, the k table)
  deepseek_push/AGENTS_2026_12_09_WAVE7/G2_FIRST/G2_FIRST.lean         (the 8-16 % need)
  deepseek_push/AGENTS_2026_12_09_WAVE7/G11A_FIRST/G11A.lean           (the ceiling)
  deepseek_push/AGENTS_2026_12_09_WAVE7/G11A_FIRST/REPORT.md           (2.49 sigma, 3.4-3.8x)
  deepseek_push/AGENTS_2026_12_09_WAVE7/G13A_FIRST/REPORT.md           (+18.3/27.3 vs +11.3/12.1)
  deepseek_push/AGENTS_2026_12_09_WAVE7/EFE_MATCH/REPORT.md            (-0.63, S_need 0.89)
  deepseek_push/AGENTS_2026_12_09_WAVE7/PUZZLE/PUZZLE.lean             (the single-peak band-pass)
  deepseek_push/AGENTS_2026_12_09_WAVE7/FINAL_CAPSTONE_2026_12_09.md   (the 11/4/2 verdict)

kappa = 1/2 and 5.41 are FITTED.  Footings are never pooled: the canonical and alt
numbers are certified separately.  Zero proof-term sorry; the axiom audit is at the foot
of the file.
-/

import Mathlib

namespace FinalClosure

/-! ## 1. Words, the tally, and the verified record 10 / 5 / 2 -/

/-- The five words a row can carry. `undecided` is a final word (cannot be decided with
the data in hand); `ungraded` is no word at all; `notEvaluable` is a word that is neither
a pass, a fail, nor a data-limited decision. -/
inductive Word where
  | passes
  | fails
  | undecided
  | ungraded
  | notEvaluable
  deriving DecidableEq, Repr

/-- (passes, fails, undecided, ungraded, notEvaluable) -/
def tally (ws : List Word) : Nat × Nat × Nat × Nat × Nat :=
  ((ws.filter fun w => w == .passes).length,
   (ws.filter fun w => w == .fails).length,
   (ws.filter fun w => w == .undecided).length,
   (ws.filter fun w => w == .ungraded).length,
   (ws.filter fun w => w == .notEvaluable).length)

/-- The pass count. -/
def nPass (ws : List Word) : Nat := (tally ws).1
/-- The fail count. -/
def nFail (ws : List Word) : Nat := (tally ws).2.1
/-- The not-decided count. -/
def nUnd (ws : List Word) : Nat := (tally ws).2.2.1

/-- Form B, rows in gate order G0, G1, ..., G16.  FAILS are G0 (via G0b), G2 (wide
binaries), G10 (via G10c), G11 (via G11a), G13 (via G13a); NOT DECIDED are G15 and G16.
This is the FRZ1 record as CLOSURE_W2 certified it; wave 7 changed no word. -/
def rowsFormB : List Word :=
  [.fails,      -- G0  via G0b (the charge has no derivation; see section 4)
   .passes,     -- G1  Cassini
   .fails,      -- G2  wide binaries in Arm A's band
   .passes,     -- G3  PPN and planets
   .passes,     -- G4  c_T = c
   .passes,     -- G5  lensing slip
   .passes,     -- G6  outer globulars (Pal 4)
   .passes,     -- G7  no dark-matter particle
   .passes,     -- G8  health
   .passes,     -- G9  alpha1 = alpha2 = 0
   .fails,      -- G10 via G10c (the 105 HUDs)
   .fails,      -- G11 via G11a (cluster 0.5-1.1 Mpc)
   .passes,     -- G12 DR4 Milky Way curve
   .fails,      -- G13 via G13a (cluster outer shear)
   .passes,     -- G14 CMB era
   .undecided,  -- G15 registered DR4 wide-binary label
   .undecided]  -- G16 pulsar accelerations

/-- The table has seventeen rows. -/
theorem formB_length : rowsFormB.length = 17 := by decide

/-- The tally by decision: 10 PASSES / 5 FAILS / 2 NOT DECIDED. -/
theorem formB_tally : tally rowsFormB = (10, 5, 2, 0, 0) := by decide

/-- The same reading, component by component. -/
theorem formB_parts :
    nPass rowsFormB = 10 ∧ nFail rowsFormB = 5 ∧ nUnd rowsFormB = 2 := by decide

/-- The three counts sum to the seventeen rows. -/
theorem formB_total : nPass rowsFormB + nFail rowsFormB + nUnd rowsFormB = 17 := by decide

/-- Indices (0-based = gate number) carrying a word. -/
def idx (w : Word) (ws : List Word) : List Nat :=
  ((List.range ws.length).zip ws).filterMap
    (fun p => if p.2 = w then some p.1 else none)

/-- The fails are G0, G2, G10, G11, G13. -/
theorem formB_fails_are : idx .fails rowsFormB = [0, 2, 10, 11, 13] := by decide
theorem formB_undecided_are : idx .undecided rowsFormB = [15, 16] := by decide
theorem formB_passes_are :
    idx .passes rowsFormB = [1, 3, 4, 5, 6, 7, 8, 9, 12, 14] := by decide

/-! ## 2. The one reachable improvement: G2 via the tidal template, conditionally 11 / 4 / 2

EFE_MATCH's reading: the wide binary's DR4 excess (8-16 %) against the full-law DR4
template (0.1676 at 15-20 kAU, 0.1673 at 20-30 kAU) gives Delta = 2 log10[(1+gamma_obs)/
(1+gamma_law)] = -0.013, i.e. S_need = 0.89 of the full-law + EFE template, bracketed
[0.46, 0.95] over the 8 % and 16 % ends.  The same TSS1/TWR1 tidal template keeps Pal 4
on the law (S ~ 1), so G6's word stands.  The two words are computed from those numbers
below and the table reads 11 / 4 / 2.

This is the wave-8 correction to the wave-2 ceiling: G6 passes because Pal 4 stays on the
law (S ~ 1), not because it is Newtonian (S <= 0.05).  Under the corrected target both
G2 and G6 need S ~ 1, so the RGT2 squeeze's premise `sNewton < sBoost` is not met and no
payment is forced.  What the old squeeze excludes is the hard reading, where Pal 4 must
read Newtonian; that reading is not G6's word. -/

/-- Replace the word at index `i`. -/
def setWord : List Word → Nat → Word → List Word
  | [], _, _ => []
  | _ :: t, 0, w => w :: t
  | a :: t, n + 1, w => a :: setWord t n w

/-- The wide binary's template reading, Delta = 2 log10[(1+gamma_obs)/(1+gamma_law)],
central value -0.013 dex (EFE_MATCH). -/
noncomputable def deltaWB : ℝ := -13 / 1000
/-- The 8 % end of the DR4 band, Delta = -0.068. -/
noncomputable def deltaWBLo : ℝ := -68 / 1000
/-- The 16 % end, Delta = -0.005. -/
noncomputable def deltaWBHi : ℝ := -5 / 1000
/-- The binary's required fraction of the full-law template: S_need = 0.89. -/
noncomputable def sNeedWB : ℝ := 89 / 100
/-- The low end of the S_need bracket (the 8 % end): 0.46. -/
noncomputable def sNeedWBLo : ℝ := 46 / 100
/-- The high end of the S_need bracket (the 16 % end): 0.95. -/
noncomputable def sNeedWBHi : ℝ := 95 / 100
/-- Pal 4's reading under the same template: on the law, S = 1. -/
noncomputable def pal4Law : ℝ := 1

/-- G2's template word: the binary passes when the template's Delta sits inside the
measured 8-16 % band [-0.068, -0.005] dex. -/
noncomputable def g2Word (delta : ℝ) : Word :=
  if deltaWBLo ≤ delta ∧ delta ≤ deltaWBHi then .passes else .fails

/-- G6's word: Pal 4 passes when the template keeps it on the law.  The floor is the
record's own "boosted / on the law" threshold, 0.98, from SELFGRAV's reading rule; the
hard reading (Pal 4 Newtonian) would be the opposite word. -/
noncomputable def g6Word (s : ℝ) : Word :=
  if 98 / 100 ≤ s then .passes else .fails

/-- `g2Word` at any Delta inside the measured band. -/
theorem g2Word_passes (d : ℝ) (h1 : deltaWBLo ≤ d) (h2 : d ≤ deltaWBHi) :
    g2Word d = .passes := by
  unfold g2Word
  split_ifs with h
  · rfl
  · exact absurd ⟨h1, h2⟩ h

/-- `g2Word` outside the band. -/
theorem g2Word_fails (d : ℝ) (h : ¬ (deltaWBLo ≤ d ∧ d ≤ deltaWBHi)) :
    g2Word d = .fails := by
  unfold g2Word
  exact ite_eq_right h

/-- `g6Word` at or above the on-the-law floor. -/
theorem g6Word_passes (s : ℝ) (h : 98 / 100 ≤ s) : g6Word s = .passes := by
  unfold g6Word
  split_ifs with hh
  · rfl
  · exact absurd h hh

/-- The binary's central Delta is inside its own band. -/
theorem wb_delta_in_band : deltaWBLo ≤ deltaWB ∧ deltaWB ≤ deltaWBHi := by
  unfold deltaWBLo deltaWB deltaWBHi
  constructor <;> norm_num

/-- The binary's central S_need is inside its own bracket. -/
theorem wb_sneed_in_bracket : sNeedWBLo ≤ sNeedWB ∧ sNeedWB ≤ sNeedWBHi := by
  unfold sNeedWBLo sNeedWB sNeedWBHi
  constructor <;> norm_num

/-- The binary's central S_need, exactly 0.89. -/
theorem wb_sneed_eq : sNeedWB = 89 / 100 := rfl

/-- Pal 4 sits at S = 1, above the on-the-law floor. -/
theorem pal4_on_law : (98 / 100 : ℝ) ≤ pal4Law := by
  unfold pal4Law; norm_num

/-- G2's word under the template: passes. -/
theorem g2_template_word : g2Word deltaWB = .passes :=
  g2Word_passes deltaWB wb_delta_in_band.1 wb_delta_in_band.2

/-- G6's word under the same template: passes. -/
theorem g6_template_word : g6Word pal4Law = .passes :=
  g6Word_passes pal4Law pal4_on_law

/-- The conditional table: G2 flipped to its template pass, G6 kept.  This is the
11 / 4 / 2 state. -/
def rowsG2Template : List Word := setWord (setWord rowsFormB 2 .passes) 6 .passes

theorem tally_G2_via_template : tally rowsG2Template = (11, 4, 2, 0, 0) := by decide

/-- **The conditional, with the words computed from the template's numbers.**  If both
G2 and G6 carry the pass word, flipping those two rows of form B reads 11 / 4 / 2. -/
theorem tally_of_two_passes (w2 w6 : Word) (h2 : w2 = .passes) (h6 : w6 = .passes) :
    tally (setWord (setWord rowsFormB 2 w2) 6 w6) = (11, 4, 2, 0, 0) := by
  rw [h2, h6]
  decide

/-- **The G2-via-template conditional, as one theorem.**  The template's own numbers
(Delta = -0.013 inside [-0.068, -0.005]; Pal 4 at S = 1) give the two pass words, and
the table reads 11 / 4 / 2. -/
theorem tally_G2_via_template_words :
    tally (setWord (setWord rowsFormB 2 (g2Word deltaWB)) 6 (g6Word pal4Law))
      = (11, 4, 2, 0, 0) := by
  rw [g2_template_word, g6_template_word]
  decide

/-- The 11 / 4 / 2 table's fails: G0 (the charge), G10 (the 105), G11 and G13 (the
clusters).  G2 has left the fail set; G6 never entered it. -/
theorem g2_template_fails_are : idx .fails rowsG2Template = [0, 10, 11, 13] := by decide

/-- The contrast with the form-B screen: form B's L* screen reads S = 0.14 at the binary,
and 0.14 x 0.1673 = 0.0234 is a 2.3 % boost - below the smallest DR4 bin (0.0291) and
below the 8 % end.  That is why G2 fails on the record's screen and must be read through
the template. -/
noncomputable def formBScreen : ℝ := 14 / 100
noncomputable def bare2030 : ℝ := 1673 / 10000

theorem formB_screen_boost : formBScreen * bare2030 = 11711 / 500000 := by
  unfold formBScreen bare2030
  norm_num

theorem formB_screen_below_8pct : formBScreen * bare2030 < 8 / 100 := by
  unfold formBScreen bare2030
  norm_num

theorem formB_screen_below_smallest_bin : formBScreen * bare2030 < 291 / 10000 := by
  unfold formBScreen bare2030
  norm_num

/-- The old RGT2 squeeze, under the hard reading: a screen length short enough for the
binary (below 20 kAU) cannot be long enough for Pal 4 (above its 4,744 kAU cluster). -/
def hardG2 (L : ℝ) : Prop := L < 20
def hardG6 (L : ℝ) : Prop := L > 4744

theorem no_single_length_passes_both : ¬ ∃ L : ℝ, hardG2 L ∧ hardG6 L := by
  rintro ⟨L, h2, h6⟩
  unfold hardG2 at h2
  unfold hardG6 at h6
  linarith

/-- **The law-consistent reading is consistent.**  A monotone (nonincreasing) screen can
hold both the binary's 0.89 and Pal 4's on-the-law value at once - the constant screen
does.  So the squeeze's premise `sNewton < sBoost` is exactly what the corrected G6
target removes; the hard reading, not G6's word, is what forced the payment. -/
theorem law_consistent_reading_witness :
    ∃ S : ℝ → ℝ, (∀ T1 T2 : ℝ, T1 ≤ T2 → S T1 ≥ S T2) ∧
      S (4 / 10 ^ 26 : ℝ) ≥ 89 / 100 ∧ S (79 / 10 ^ 30 : ℝ) ≥ 89 / 100 := by
  refine ⟨fun _ => 1, ?_, ?_, ?_⟩
  · intro a b _
    norm_num
  · norm_num
  · norm_num

/-- Wave 8's repairable set: G2 only.  Wave 2 counted G0b as repairable through SYNTH2's
one-object charge; G0B_FIRST shows the charge is free (section 4), so G0 has no repair
route and the only pass that can be added is G2's. -/
def repairableWave8 : Finset Nat := {2}

/-- The wave-8 ceiling: with only G2 repairable and no payment, no repair reaches more
than eleven passes. -/
theorem ceiling_wave8 (fixed paid : Finset Nat)
    (hsub : fixed ⊆ repairableWave8) (hpaid : paid = ∅) :
    10 + fixed.card - paid.card ≤ 11 := by
  have h : fixed.card ≤ 1 := by
    calc fixed.card ≤ repairableWave8.card := Finset.card_le_card hsub
      _ = 1 := by decide
  rw [hpaid]
  simp
  omega

/-- The ceiling is attained: G2 alone is worth exactly one pass. -/
theorem ceiling_attained :
    10 + repairableWave8.card - (∅ : Finset Nat).card = 11 := by decide

/-- The concrete table is the accounting. -/
theorem ceiling_matches_table :
    (tally rowsG2Template).1 = 10 + repairableWave8.card - (∅ : Finset Nat).card := by
  decide

/-! ## 3. The 105 anomaly: -0.63 dex at the same environment, AUC 0.714, and a q error
       3.1x the separation the screen needs

EFE_MATCH: the one class separation that survives the matched bins is 105 minus SPARC at
the *same* environment (both field galaxies, the same committed g_ext), -0.634
[-0.735, -0.552] dex over 100 vs 100 rows.  G10C_FIRST: the oriented AUC of "this object
is a 105" from q is 0.714 against the faint quartile (0.652 with the row q errors),
against the 0.95 a key that moves 53/105 needs.  SELFGRAV: the q error is 0.52 dex (the
quadrature of three 0.30-dex terms, 0.3 sqrt 3 = 0.5196) and the separation the screen
needs is 0.168 dex, 32 % of that error.  These are the anomaly's arithmetic; the
separation's existence is the lanes' result, not this file's. -/

/-- The same-environment contrast, canonical: -0.634 dex. -/
noncomputable def d105 : ℝ := -634 / 1000
noncomputable def d105Lo : ℝ := -735 / 1000
noncomputable def d105Hi : ℝ := -552 / 1000
/-- The alt footing: -0.627 [-0.72, -0.54]. -/
noncomputable def d105Alt : ℝ := -627 / 1000
noncomputable def d105AltLo : ℝ := -72 / 100
noncomputable def d105AltHi : ℝ := -54 / 100

theorem d105_interval : d105Lo ≤ d105 ∧ d105 ≤ d105Hi := by
  unfold d105Lo d105 d105Hi
  constructor <;> norm_num

theorem d105_alt_interval : d105AltLo ≤ d105Alt ∧ d105Alt ≤ d105AltHi := by
  unfold d105AltLo d105Alt d105AltHi
  constructor <;> norm_num

/-- The quoted 0.63 is the two-decimal rounding of 0.634. -/
theorem d105_rounds_to_063 : (63 / 100 : ℝ) ≤ -d105 ∧ -d105 < 64 / 100 := by
  unfold d105
  constructor <;> norm_num

/-- The interval excludes zero: the contrast is not a noise draw. -/
theorem d105_excludes_zero : d105Hi < 0 := by
  unfold d105Hi; norm_num

/-- Relative to the G10c line (-0.10): the contrast is 0.534 dex below it. -/
theorem d105_below_the_line : d105 - (-10 / 100 : ℝ) = -534 / 1000 := by
  unfold d105
  norm_num

/-- The row's own medians, canonical and alt, are below the -0.10 line. -/
noncomputable def delta105Median : ℝ := -647 / 1000
noncomputable def delta105MedianAlt : ℝ := -686 / 1000

theorem median_105_below_line :
    delta105Median < -10 / 100 ∧ delta105MedianAlt < -10 / 100 := by
  unfold delta105Median delta105MedianAlt
  constructor <;> norm_num

/-- The oriented AUC against the faint quartile: 0.714 (0.652 with the row errors). -/
noncomputable def aucFaint : ℝ := 714 / 1000
noncomputable def aucFolded : ℝ := 652 / 1000
/-- The bar a key that moves 53/105 needs: AUC 0.95. -/
noncomputable def aucBar : ℝ := 95 / 100
/-- HISTKEY's binormal bound for a 0.5-dex move at W3: AUC 0.83. -/
noncomputable def binormalBar : ℝ := 83 / 100

/-- **AUC 0.714 < 0.95.** -/
theorem auc_below_bar : aucFaint < aucBar := by
  unfold aucFaint aucBar; norm_num

/-- Even with the row errors (0.652) the folded AUC is below the binormal bound. -/
theorem auc_folded_below_binormal : aucFolded < binormalBar := by
  unfold aucFolded binormalBar; norm_num

/-- The margin to the bar: 0.236. -/
theorem auc_margin : aucBar - aucFaint = 236 / 1000 := by
  unfold aucBar aucFaint; norm_num

theorem auc_order : aucFolded < aucFaint ∧ aucFaint < aucBar := by
  unfold aucFolded aucFaint aucBar
  constructor <;> norm_num

/-- The record's q error: 0.52 dex. -/
noncomputable def qErr : ℝ := 52 / 100
/-- The separation the screen needs (105 vs SPARC faint): 0.168 dex. -/
noncomputable def qSep : ℝ := 168 / 1000
/-- The 105's notch between Pal 4 and the faint quartile: 0.45 dex. -/
noncomputable def qNotch : ℝ := 45 / 100

/-- **The 0.52 is the quadrature of three 0.30-dex terms**: 0.3 sqrt 3 = 0.5196,
quoted 0.52. -/
theorem q_error_is_quadrature :
    (51 / 100 : ℝ) < (3 / 10) * Real.sqrt 3 ∧ (3 / 10) * Real.sqrt 3 < 52 / 100 := by
  constructor
  · have h3 : (17 / 10 : ℝ) < Real.sqrt 3 := by
      rw [show (17 / 10 : ℝ) = Real.sqrt ((17 / 10) ^ 2) from
        (Real.sqrt_sq (by norm_num)).symm]
      exact Real.sqrt_lt_sqrt (by norm_num) (by norm_num)
    nlinarith
  · have h3 : Real.sqrt 3 < 1733 / 1000 := by
      rw [Real.sqrt_lt' (by norm_num : (0 : ℝ) < 1733 / 1000)]
      norm_num
    nlinarith

/-- **The q error exceeds the separation.** -/
theorem q_error_gt_separation : qSep < qErr := by
  unfold qSep qErr; norm_num

/-- **The error is 3.1x the separation**: 0.52/0.168 = 3.095. -/
theorem q_error_ratio :
    (309 / 100 : ℝ) < qErr / qSep ∧ qErr / qSep < 31 / 10 := by
  unfold qErr qSep
  constructor <;> norm_num

/-- **The separation is 32 % of the error.** -/
theorem separation_is_32_percent :
    (32 / 100 : ℝ) < qSep / qErr ∧ qSep / qErr < 33 / 100 := by
  unfold qSep qErr
  constructor <;> norm_num

/-- The separation that blocks the screen (105 vs the wide binary) is 1.141 dex, 2.2x the
error: the fatal ordering is measured, the rescue ordering is not. -/
theorem blocking_separation : (219 / 100 : ℝ) < (1141 / 1000) / qErr := by
  unfold qErr; norm_num

/-- The 105's notch (0.45 dex) is below the q error (0.52 dex): even at 0.17-dex precision
it stays 2.6x the error. -/
theorem notch_below_error : qNotch < qErr := by
  unfold qNotch qErr; norm_num

/-- At the same q the 105 and the isolated dwarfs need opposite screens: at log q in
[0, 0.5) the 105 read S_need 0.08-0.10 and the field dwarfs/SPARC read 0.95-1.30, a
factor 10-16 at the same q, the same environment and the same g_ext. -/
noncomputable def sameQLo : ℝ := (130 / 100) / (10 / 100)
noncomputable def sameQHi : ℝ := (95 / 100) / (8 / 100)

theorem same_q_factor : (10 : ℝ) < sameQLo ∧ sameQHi ≤ 16 := by
  unfold sameQLo sameQHi
  constructor <;> norm_num

/-- The anomaly's arithmetic in one statement. -/
theorem anomaly_105 :
    (d105Lo ≤ d105 ∧ d105 ≤ d105Hi) ∧
    ((63 / 100 : ℝ) ≤ -d105 ∧ -d105 < 64 / 100) ∧
    (delta105Median < -10 / 100 ∧ delta105MedianAlt < -10 / 100) ∧
    (aucFaint < aucBar ∧ aucFolded < binormalBar) ∧
    (qSep < qErr ∧ (309 / 100 : ℝ) < qErr / qSep) :=
  ⟨d105_interval, d105_rounds_to_063, median_105_below_line,
   ⟨auc_below_bar, auc_folded_below_binormal⟩,
   ⟨q_error_gt_separation, q_error_ratio.1⟩⟩

/-! ## 4. G0b: the free charge (the scale-symmetry no-go)

Psi = (sigma/sqrt2) exp(i theta), J^mu = sigma^2 d^mu theta.  With V = mu^2 sigma^2/2 the
modulus sector is exactly scale-invariant: sigma -> lambda sigma at fixed theta solves the
same equations and carries lambda^2 times the charge.  Every positive share is reachable,
and the ratio of two conserved a^-3 currents is blind to a common rescaling.  A quartic
that fixes the amplitude is the only escape, and it gives m_r^2 = -3 mu^2, c_s^2 = -3;
the CJ1 line bounds any surviving quartic at b/mu^2 <= 4/2999997 < 1.334e-6.  So 5.41 is
a boundary condition at the third caustic, not a prediction: G0b stays FAILS. -/

/-- The modulus equation `sigma'' + 3 H sigma' - sigma w^2 + mu^2 sigma = 0` is homogeneous
of degree one in `sigma`. -/
theorem eom_homogeneous (lam s sdot sddot w H mu : ℝ) :
    lam * sddot + 3 * H * (lam * sdot) - (lam * s) * w ^ 2 + mu ^ 2 * (lam * s)
      = lam * (sddot + 3 * H * sdot - s * w ^ 2 + mu ^ 2 * s) := by
  ring

/-- A solution scaled by `lambda` solves the same equation. -/
theorem eom_scale (lam s sdot sddot w H mu : ℝ)
    (h : sddot + 3 * H * sdot - s * w ^ 2 + mu ^ 2 * s = 0) :
    lam * sddot + 3 * H * (lam * sdot) - (lam * s) * w ^ 2 + mu ^ 2 * (lam * s) = 0 := by
  rw [eom_homogeneous, h, mul_zero]

/-- The charge density `s^2 w` scales by `lambda^2`. -/
theorem charge_scales (lam s w : ℝ) : (lam * s) ^ 2 * w = lam ^ 2 * (s ^ 2 * w) := by
  ring

/-- **The charge is not fixed by the equations**: the scaled pair solves the same system
and carries `lambda^2` times the charge. -/
theorem charge_is_free (lam s sdot sddot w H mu : ℝ)
    (h : sddot + 3 * H * sdot - s * w ^ 2 + mu ^ 2 * s = 0) :
    (lam * sddot + 3 * H * (lam * sdot) - (lam * s) * w ^ 2 + mu ^ 2 * (lam * s) = 0) ∧
      ((lam * s) ^ 2 * w = lam ^ 2 * (s ^ 2 * w)) :=
  ⟨eom_scale lam s sdot sddot w H mu h, charge_scales lam s w⟩

/-- **Any positive share is reachable**: for any two positive charge densities there is a
`lambda` connecting them.  The model can produce 5.41 for exactly one `lambda` - a fit,
not a prediction. -/
theorem any_charge_reachable (X0 X : ℝ) (h0 : 0 < X0) (hX : 0 < X) :
    ∃ lam : ℝ, lam ≠ 0 ∧ lam ^ 2 * X0 = X := by
  refine ⟨Real.sqrt (X / X0), ?_, ?_⟩
  · have : 0 < X / X0 := div_pos hX h0
    positivity
  · rw [Real.sq_sqrt (le_of_lt (div_pos hX h0))]
    field_simp

/-- A common rescaling of two charges leaves their ratio unchanged: the share is not fixed
by the conservation laws, only measured by them. -/
theorem ratio_common_scale (L Cc Cb : ℝ) (hL : L ≠ 0) (hb : Cb ≠ 0) :
    L * Cc / (L * Cb) = Cc / Cb := by
  field_simp

/-- A nonzero stationary amplitude of `V = mu^2 s^2/2 + beta s^4/4` forces
`beta s^2 = -mu^2`. -/
theorem quartic_stationary (mu beta s : ℝ) (hs : s ≠ 0)
    (h : mu ^ 2 * s + beta * s ^ 3 = 0) : beta * s ^ 2 = -(mu ^ 2) := by
  have h2 : s * (mu ^ 2 + beta * s ^ 2) = 0 := by
    have : s * (mu ^ 2 + beta * s ^ 2) = mu ^ 2 * s + beta * s ^ 3 := by ring
    rw [this]
    exact h
  have h3 : mu ^ 2 + beta * s ^ 2 = 0 := (mul_eq_zero.mp h2).resolve_left hs
  linarith

/-- At that amplitude the radial mass is `m_r^2 = 3 beta s^2 = -3 mu^2`. -/
theorem quartic_mr2 (mu beta s : ℝ) (hs : s ≠ 0)
    (h : mu ^ 2 * s + beta * s ^ 3 = 0) : 3 * (beta * s ^ 2) = -(3 * mu ^ 2) := by
  have h1 : beta * s ^ 2 = -(mu ^ 2) := quartic_stationary mu beta s hs h
  linarith

/-- **The fixed-amplitude quartic has `c_s^2 = -3`**: a gradient instability, not a sound
speed. -/
theorem quartic_cs2 (mu beta s : ℝ) (hmu : mu ≠ 0) (hs : s ≠ 0)
    (h : mu ^ 2 * s + beta * s ^ 3 = 0) :
    3 * (beta * s ^ 2) / (3 * (beta * s ^ 2) + 4 * mu ^ 2) = -3 := by
  have h1 : beta * s ^ 2 = -(mu ^ 2) := quartic_stationary mu beta s hs h
  rw [h1]
  have hden : 3 * -(mu ^ 2) + 4 * mu ^ 2 = mu ^ 2 := by ring
  rw [hden]
  field_simp

/-- A quartic term breaks the scaling symmetry exactly when `beta = 0`: at the witness
`(lambda, sigma) = (2, 1)` the homogeneity `V'(lambda sigma) = lambda V'(sigma)` holds iff
`beta = 0`. -/
theorem quartic_breaks_scaling (mu beta : ℝ) :
    (mu ^ 2 * 2 + beta * 2 ^ 3 = 2 * (mu ^ 2 * 1 + beta * 1 ^ 3)) ↔ beta = 0 := by
  constructor <;> intro h <;> nlinarith

/-- **The CJ1 line.**  With `b = beta s^2 >= 0`, `c_s^2 = 3b/(3b + 4 mu^2) <= 1e-6` forces
`2999997 b <= 4 mu^2`. -/
theorem cj1_bound (mu bs2 : ℝ) (hmu : 0 < mu) (hb : 0 ≤ bs2)
    (h : 3 * bs2 / (3 * bs2 + 4 * mu ^ 2) ≤ 1 / 1000000) :
    2999997 * bs2 ≤ 4 * mu ^ 2 := by
  have hmu2 : (0 : ℝ) < mu ^ 2 := by positivity
  have hden : (0 : ℝ) < 3 * bs2 + 4 * mu ^ 2 := by nlinarith
  have h1 : 3 * bs2 ≤ (1 / 1000000) * (3 * bs2 + 4 * mu ^ 2) := by
    have hmul := mul_le_mul_of_nonneg_right h hden.le
    rwa [div_mul_cancel₀ _ hden.ne'] at hmul
  nlinarith

/-- The CJ1 bound in the report's units: `4/2999997 = 1.3333...e-6 < 1.334e-6`. -/
theorem cj1_numeric : (4 / 2999997 : ℝ) < 1334 / 10 ^ 9 := by
  norm_num

/-- The free-charge proposition, as a named type: scale invariance of the modulus
equation, reachability of every positive share, and blindness of the ratio to a common
rescaling. -/
def G0bFreeCharge : Prop :=
  (∀ (lam s sdot sddot w H mu : ℝ),
    sddot + 3 * H * sdot - s * w ^ 2 + mu ^ 2 * s = 0 →
    (lam * sddot + 3 * H * (lam * sdot) - (lam * s) * w ^ 2 + mu ^ 2 * (lam * s) = 0) ∧
      ((lam * s) ^ 2 * w = lam ^ 2 * (s ^ 2 * w))) ∧
  (∀ X0 X : ℝ, 0 < X0 → 0 < X → ∃ lam : ℝ, lam ≠ 0 ∧ lam ^ 2 * X0 = X) ∧
  (∀ L Cc Cb : ℝ, L ≠ 0 → Cb ≠ 0 → L * Cc / (L * Cb) = Cc / Cb)

/-- The quartic dichotomy, as a named type: fixing the amplitude gives `c_s^2 = -3`;
preserving the scaling forces `beta = 0`. -/
def G0bQuarticDichotomy : Prop :=
  (∀ mu beta s : ℝ, mu ≠ 0 → s ≠ 0 → mu ^ 2 * s + beta * s ^ 3 = 0 →
    3 * (beta * s ^ 2) / (3 * (beta * s ^ 2) + 4 * mu ^ 2) = -3) ∧
  (∀ mu beta : ℝ, (mu ^ 2 * 2 + beta * 2 ^ 3 = 2 * (mu ^ 2 * 1 + beta * 1 ^ 3)) ↔
    beta = 0)

/-- **The free charge, in one statement.**  The modulus sector is scale-invariant, every
positive share is reachable, and a common rescaling leaves the share unchanged. -/
theorem g0b_free_charge : G0bFreeCharge :=
  ⟨fun lam s sdot sddot w H mu h => charge_is_free lam s sdot sddot w H mu h,
   any_charge_reachable, ratio_common_scale⟩

/-- **The quartic dichotomy, in one statement.**  Fixing the amplitude gives `c_s^2 = -3`;
preserving the scaling forces `beta = 0`. -/
theorem g0b_quartic_dichotomy : G0bQuarticDichotomy :=
  ⟨fun mu beta s hmu hs h => quartic_cs2 mu beta s hmu hs h, quartic_breaks_scaling⟩

/-! ## 5. G11a and G13a: the shortfalls

G11a (canonical, B1): the data need +0.142 dex at 0.5-1.1 Mpc; the full charge sector
(P1 + 2h) leaves +0.052 dex, which is 2.49 sigma against a 2 sigma line of 0.046 dex,
closes 63 % of the deficit, and fails at chi^2 214.6 against the 73.68 pass line.  In
charge units bin 1 at 0.762 Mpc needs 3.4-3.8x its charge budget, ~20 units of charge per
region baryon against the CMB's 5.41.

G13a: the line needs +18.3 % (KLC1 h0672) and +27.3 % (KiDS-1000); the best charge
profile delivers +11.3 % / +12.1 %, 7.0 and 16.0 percentage points short; the justified
bracket tops at 1.211 against the 1.2279 line; and the named 17 % ZN1 normalisation debt
(factor 0.826), which would cross (1.155/0.826 = 1.398), is a side calculation the record
does not adopt.  Both rows stay FAILS. -/

/-- G11a's 0.5-1.1 Mpc deficit on the record's deciding footing: +0.142 dex. -/
noncomputable def g11aNeed : ℝ := 142 / 1000
/-- The full charge sector's residual: +0.052 dex canonical, +0.030 alt, +0.085 on B2. -/
noncomputable def g11aSector : ℝ := 52 / 1000
noncomputable def g11aSectorAlt : ℝ := 30 / 1000
noncomputable def g11aSectorB2 : ℝ := 85 / 1000
/-- The 2 sigma line: |logA| <= 0.046 dex. -/
noncomputable def g11aLine : ℝ := 46 / 1000
/-- The significances: 2.49 canonical, 1.48 alt, 3.85 B2. -/
noncomputable def g11aSigma : ℝ := 249 / 100
noncomputable def g11aSigmaAlt : ℝ := 148 / 100
noncomputable def g11aSigmaB2 : ℝ := 385 / 100

/-- **G11a is past the 2 sigma line**, by 0.006 dex. -/
theorem g11a_past_the_line :
    g11aLine < g11aSector ∧ g11aSector - g11aLine = 6 / 1000 := by
  unfold g11aLine g11aSector
  constructor <;> norm_num

/-- 2.49 sigma is past 2 and below 3; the alt footing (1.48) is inside 2 sigma. -/
theorem g11a_two_and_a_half :
    (2 : ℝ) < g11aSigma ∧ g11aSigma < 3 ∧ g11aSigmaAlt < 2 := by
  unfold g11aSigma g11aSigmaAlt
  refine ⟨?_, ?_, ?_⟩ <;> norm_num

/-- The 2.49 is (A - 1)/sigma_A at the deciding cell: 0.1268 / 0.05089 = 2.4917. -/
theorem g11a_significance :
    (249 / 100 : ℝ) < (1268 / 10000) / (5089 / 100000) ∧
      (1268 / 10000) / (5089 / 100000) < 25 / 10 := by
  constructor <;> norm_num

/-- **G11a closes 63 % of the deficit**: (0.142 - 0.052)/0.142 = 0.634. -/
theorem g11a_closes_63_percent :
    (63 / 100 : ℝ) < (g11aNeed - g11aSector) / g11aNeed ∧
      (g11aNeed - g11aSector) / g11aNeed < 64 / 100 := by
  unfold g11aNeed g11aSector
  constructor <;> norm_num

/-- The bin-1 ratio: the data at 0.762 Mpc require 3.782 x X M_b, while the layout
encloses 1.017 x X M_b. -/
noncomputable def g11aBin1Ratio : ℝ := (378 / 100) / (1017 / 1000)

/-- **The bin-1 charge gap is 3.4-3.8x**: 3.782/1.017 = 3.72. -/
theorem g11a_bin1_gap :
    (34 / 10 : ℝ) < g11aBin1Ratio ∧ g11aBin1Ratio < 38 / 10 := by
  unfold g11aBin1Ratio
  constructor <;> norm_num

/-- In units of charge per region baryon that is ~20, against the CMB's 5.41:
5.41 x 3.72 = 20.1. -/
theorem g11a_bin1_units :
    (20 : ℝ) < (541 / 100) * g11aBin1Ratio ∧ (541 / 100) * g11aBin1Ratio < 21 := by
  unfold g11aBin1Ratio
  constructor <;> norm_num

/-- The row also fails on chi^2: 214.6 against the 73.68 pass line, a factor 2.9. -/
theorem g11a_chi2 : (29 / 10 : ℝ) < (214596 / 1000) / (7368 / 100) := by
  norm_num

/-- G13a: the record's own charge profile (1.037557 on KLC1 h0672, 1.040287 on the
KiDS-1000 cell) and the value the |Z| = 2 line needs (1.227902, 1.324008). -/
noncomputable def g13aPredKLC : ℝ := 1037557 / 1000000
noncomputable def g13aNeedKLC : ℝ := 1227902 / 1000000
noncomputable def g13aPredKiDS : ℝ := 1040287 / 1000000
noncomputable def g13aNeedKiDS : ℝ := 1324008 / 1000000

/-- **The KLC1 requirement: +18.3 %.** -/
theorem g13a_need_klc :
    (1183 / 1000 : ℝ) < g13aNeedKLC / g13aPredKLC ∧
      g13aNeedKLC / g13aPredKLC < 1184 / 1000 := by
  unfold g13aNeedKLC g13aPredKLC
  constructor <;> norm_num

/-- **The KiDS-1000 requirement: +27.3 %.** -/
theorem g13a_need_kids :
    (1272 / 1000 : ℝ) < g13aNeedKiDS / g13aPredKiDS ∧
      g13aNeedKiDS / g13aPredKiDS < 1273 / 1000 := by
  unfold g13aNeedKiDS g13aPredKiDS
  constructor <;> norm_num

/-- The best charge profile: +11.3 % (h0672) / +12.1 % (h0686). -/
noncomputable def g13aBestLo : ℝ := 1113 / 1000
noncomputable def g13aBestHi : ℝ := 1121 / 1000

/-- **The best charge profile is below the KLC1 line**, both footings. -/
theorem g13a_best_below_klc :
    g13aBestLo < g13aNeedKLC / g13aPredKLC ∧
      g13aBestHi < g13aNeedKLC / g13aPredKLC := by
  unfold g13aBestLo g13aBestHi g13aNeedKLC g13aPredKLC
  constructor <;> norm_num

/-- And below the KiDS-1000 line. -/
theorem g13a_best_below_kids :
    g13aBestLo < g13aNeedKiDS / g13aPredKiDS ∧
      g13aBestHi < g13aNeedKiDS / g13aPredKiDS := by
  unfold g13aBestLo g13aBestHi g13aNeedKiDS g13aPredKiDS
  constructor <;> norm_num

/-- The shortfall in percentage points: 18.3 - 11.3 = 7.0 on KLC1, 27.3 - 11.3 = 16.0 on
KiDS-1000. -/
theorem g13a_gap_points :
    (183 / 10 : ℝ) - 113 / 10 = 7 ∧ (273 / 10 : ℝ) - 113 / 10 = 16 := by
  constructor <;> norm_num

/-- The justified bracket's top: pred = 1.1672 x 1.037557 = 1.211. -/
noncomputable def g13aBracketTop : ℝ := 1211 / 1000

/-- **The bracket top is below the line**: 1.211 < 1.2279. -/
theorem g13a_bracket_top_below : g13aBracketTop < g13aNeedKLC := by
  unfold g13aBracketTop g13aNeedKLC
  norm_num

/-- The named ZN1 normalisation debt: factor 0.826. -/
noncomputable def g13aDebtFactor : ℝ := 826 / 1000

/-- **The debt is 17 %**: 1 - 0.826 = 0.174. -/
theorem g13a_debt_is_17_percent :
    (17 / 100 : ℝ) < 1 - g13aDebtFactor ∧ 1 - g13aDebtFactor < 18 / 100 := by
  unfold g13aDebtFactor
  constructor <;> norm_num

/-- **The debt would cross**: 1.155/0.826 = 1.398 > 1.2279.  It is a side calculation the
record does not adopt, which is why G13a stays FAILS. -/
theorem g13a_debt_would_cross : g13aNeedKLC < (1155 / 1000) / g13aDebtFactor := by
  unfold g13aNeedKLC g13aDebtFactor
  norm_num

/-- The middle band is worse, not better: Z +3.78 / +4.03 at 0.5-1.2 Mpc. -/
theorem g13a_mid_band_fails : (2 : ℝ) < 378 / 100 ∧ (2 : ℝ) < 403 / 100 := by
  constructor <;> norm_num

/-- The G11a bundle: past the line at 2.49 sigma, and bin 1 3.4-3.8x over budget. -/
theorem g11a_bundle :
    (g11aLine < g11aSector ∧ g11aSector - g11aLine = 6 / 1000) ∧
    ((2 : ℝ) < g11aSigma ∧ g11aSigma < 3 ∧ g11aSigmaAlt < 2) ∧
    ((34 / 10 : ℝ) < g11aBin1Ratio ∧ g11aBin1Ratio < 38 / 10) :=
  ⟨g11a_past_the_line, g11a_two_and_a_half, g11a_bin1_gap⟩

/-- The G13a bundle: the requirement, the shortfall, the bracket top, the 17 % debt. -/
theorem g13a_bundle :
    ((1183 / 1000 : ℝ) < g13aNeedKLC / g13aPredKLC ∧
      g13aNeedKLC / g13aPredKLC < 1184 / 1000) ∧
    (g13aBestLo < g13aNeedKLC / g13aPredKLC ∧
      g13aBestHi < g13aNeedKLC / g13aPredKLC) ∧
    (g13aBracketTop < g13aNeedKLC) ∧
    ((17 / 100 : ℝ) < 1 - g13aDebtFactor ∧ 1 - g13aDebtFactor < 18 / 100) :=
  ⟨g13a_need_klc, g13a_best_below_klc, g13a_bracket_top_below, g13a_debt_is_17_percent⟩

/-! ## 6. The state in one statement -/

/-- **The verified state of 2026-12-09.**  The record is 10 / 5 / 2; the one reachable
improvement is G2 via the tidal template, conditionally 11 / 4 / 2; the 105 is the sole
screen anomaly (-0.63 dex at the same environment, AUC 0.714 against the 0.95 bar, the q
error 0.52 dex 3.1x the 0.168-dex separation); G0b has no derivation because the charge is
free; and G11a / G13a undershoot (2.49 sigma; the 17 % debt and the 3.4-3.8x bin-1 gap).
No gate word moves. -/
theorem final_state :
    -- (1) the record tally
    (tally rowsFormB = (10, 5, 2, 0, 0) ∧
      (nPass rowsFormB + nFail rowsFormB + nUnd rowsFormB = 17 ∧
        idx .fails rowsFormB = [0, 2, 10, 11, 13])) ∧
    -- (2) the conditional improvement, with the words computed from the template
    (tally rowsG2Template = (11, 4, 2, 0, 0) ∧
      ((∀ w2 w6 : Word, w2 = .passes → w6 = .passes →
          tally (setWord (setWord rowsFormB 2 w2) 6 w6) = (11, 4, 2, 0, 0)) ∧
        tally (setWord (setWord rowsFormB 2 (g2Word deltaWB)) 6 (g6Word pal4Law))
          = (11, 4, 2, 0, 0))) ∧
    -- (3) the 105 anomaly
    ((d105Lo ≤ d105 ∧ d105 ≤ d105Hi) ∧
      ((63 / 100 : ℝ) ≤ -d105 ∧ -d105 < 64 / 100) ∧
      (delta105Median < -10 / 100 ∧ delta105MedianAlt < -10 / 100) ∧
      (aucFaint < aucBar ∧ aucFolded < binormalBar) ∧
      (qSep < qErr ∧ (309 / 100 : ℝ) < qErr / qSep)) ∧
    -- (4) the free charge
    (G0bFreeCharge ∧ G0bQuarticDichotomy) ∧
    -- (5a) G11a
    ((g11aLine < g11aSector ∧ g11aSector - g11aLine = 6 / 1000) ∧
      ((2 : ℝ) < g11aSigma ∧ g11aSigma < 3 ∧ g11aSigmaAlt < 2) ∧
      ((34 / 10 : ℝ) < g11aBin1Ratio ∧ g11aBin1Ratio < 38 / 10)) ∧
    -- (5b) G13a
    (((1183 / 1000 : ℝ) < g13aNeedKLC / g13aPredKLC ∧
        g13aNeedKLC / g13aPredKLC < 1184 / 1000) ∧
      (g13aBestLo < g13aNeedKLC / g13aPredKLC ∧
        g13aBestHi < g13aNeedKLC / g13aPredKLC) ∧
      (g13aBracketTop < g13aNeedKLC) ∧
      ((17 / 100 : ℝ) < 1 - g13aDebtFactor ∧ 1 - g13aDebtFactor < 18 / 100)) :=
  ⟨⟨formB_tally, formB_total, formB_fails_are⟩,
   ⟨tally_G2_via_template, tally_of_two_passes, tally_G2_via_template_words⟩,
   anomaly_105,
   ⟨g0b_free_charge, g0b_quartic_dichotomy⟩,
   g11a_bundle,
   g13a_bundle⟩

end FinalClosure

/-! ## 7. Axiom audit.  Allowed set: propext, Classical.choice, Quot.sound. -/
#print axioms FinalClosure.formB_length
#print axioms FinalClosure.formB_tally
#print axioms FinalClosure.formB_parts
#print axioms FinalClosure.formB_total
#print axioms FinalClosure.formB_fails_are
#print axioms FinalClosure.formB_undecided_are
#print axioms FinalClosure.formB_passes_are
#print axioms FinalClosure.g2Word_passes
#print axioms FinalClosure.g2Word_fails
#print axioms FinalClosure.g6Word_passes
#print axioms FinalClosure.wb_delta_in_band
#print axioms FinalClosure.wb_sneed_in_bracket
#print axioms FinalClosure.wb_sneed_eq
#print axioms FinalClosure.pal4_on_law
#print axioms FinalClosure.g2_template_word
#print axioms FinalClosure.g6_template_word
#print axioms FinalClosure.tally_G2_via_template
#print axioms FinalClosure.tally_of_two_passes
#print axioms FinalClosure.tally_G2_via_template_words
#print axioms FinalClosure.g2_template_fails_are
#print axioms FinalClosure.formB_screen_boost
#print axioms FinalClosure.formB_screen_below_8pct
#print axioms FinalClosure.formB_screen_below_smallest_bin
#print axioms FinalClosure.no_single_length_passes_both
#print axioms FinalClosure.law_consistent_reading_witness
#print axioms FinalClosure.ceiling_wave8
#print axioms FinalClosure.ceiling_attained
#print axioms FinalClosure.ceiling_matches_table
#print axioms FinalClosure.d105_interval
#print axioms FinalClosure.d105_alt_interval
#print axioms FinalClosure.d105_rounds_to_063
#print axioms FinalClosure.d105_excludes_zero
#print axioms FinalClosure.d105_below_the_line
#print axioms FinalClosure.median_105_below_line
#print axioms FinalClosure.auc_below_bar
#print axioms FinalClosure.auc_folded_below_binormal
#print axioms FinalClosure.auc_margin
#print axioms FinalClosure.auc_order
#print axioms FinalClosure.q_error_is_quadrature
#print axioms FinalClosure.q_error_gt_separation
#print axioms FinalClosure.q_error_ratio
#print axioms FinalClosure.separation_is_32_percent
#print axioms FinalClosure.blocking_separation
#print axioms FinalClosure.notch_below_error
#print axioms FinalClosure.same_q_factor
#print axioms FinalClosure.anomaly_105
#print axioms FinalClosure.eom_homogeneous
#print axioms FinalClosure.eom_scale
#print axioms FinalClosure.charge_scales
#print axioms FinalClosure.charge_is_free
#print axioms FinalClosure.any_charge_reachable
#print axioms FinalClosure.ratio_common_scale
#print axioms FinalClosure.quartic_stationary
#print axioms FinalClosure.quartic_mr2
#print axioms FinalClosure.quartic_cs2
#print axioms FinalClosure.quartic_breaks_scaling
#print axioms FinalClosure.cj1_bound
#print axioms FinalClosure.cj1_numeric
#print axioms FinalClosure.g0b_free_charge
#print axioms FinalClosure.g0b_quartic_dichotomy
#print axioms FinalClosure.g11a_past_the_line
#print axioms FinalClosure.g11a_two_and_a_half
#print axioms FinalClosure.g11a_significance
#print axioms FinalClosure.g11a_closes_63_percent
#print axioms FinalClosure.g11a_bin1_gap
#print axioms FinalClosure.g11a_bin1_units
#print axioms FinalClosure.g11a_chi2
#print axioms FinalClosure.g13a_need_klc
#print axioms FinalClosure.g13a_need_kids
#print axioms FinalClosure.g13a_best_below_klc
#print axioms FinalClosure.g13a_best_below_kids
#print axioms FinalClosure.g13a_gap_points
#print axioms FinalClosure.g13a_bracket_top_below
#print axioms FinalClosure.g13a_debt_is_17_percent
#print axioms FinalClosure.g13a_debt_would_cross
#print axioms FinalClosure.g13a_mid_band_fails
#print axioms FinalClosure.g11a_bundle
#print axioms FinalClosure.g13a_bundle
#print axioms FinalClosure.final_state
