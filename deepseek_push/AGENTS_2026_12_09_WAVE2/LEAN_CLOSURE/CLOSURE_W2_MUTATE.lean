/-
CLOSURE_W2_MUTATE: the FALSE twin (must not compile). Every headline expectation is
flipped: form B is claimed 11 / 4 / 2, the ceiling is claimed 12 / 3 / 2, the corrected
G10c row is claimed above the line, dust is claimed to give kappa = 1/2, and a cold
stream is claimed to reach eps = 1. The file is the same certificate with those words
changed; a green build would mean the certificate is vacuous.

Scope. This file certifies, over the copied row words,

  (1) the form-B tally: 10 PASSES / 5 FAILS / 2 NOT DECIDED, with
      10 + 5 + 2 = 17 and the exact row indices;
  (2) the ceiling accounting: fixing G0b adds one pass; fixing G2 costs G6 by the
      certified RGT2 squeeze, so the ceiling on the current words is 11 / 4 / 2.
      12 / 3 / 2 requires both G2 and G6 to pass, i.e. P4R1's Pal 4 corner; under
      the squeeze the 12 / 3 / 2 table is arithmetically impossible;
  (3) the G10c bound: -0.647 (canonical) / -0.686 (alt) plus the maximum justified
      shift +0.030 leaves -0.617 / -0.656, both below the -0.10 line, and the
      edge-on rows read -0.664 / -0.632 / -0.667, also below the line. No
      justified correction passes the row;
  (4) the kappa identity kappa = 1/(1+eps): eps = 0 (dust) gives kappa = 1;
      kappa = 1/2 is equivalent to eps = 1; and no cold two-stream source at a
      subluminal relative speed reaches eps = 1 (it is bounded by 0.1317).

What this file does NOT do: it does not check the data, the codes, or the physics
behind any word. The numbers -0.647 / -0.686 / -0.664 / +0.030 and the row words
are copied from the sources below; the pieces that are *results* (the tally, the
accounting bounds, the squeeze, the inequalities, the kappa algebra) are proved.
A green build means the bookkeeping and the algebra are right, not that nature
agrees.

Sources, read only (nothing adopted, no gate word changed):
  deepseek_push/AGENTS_2026_12_09_WAVE2/WAVE2_BRIEF.md
  deepseek_push/AGENTS_2026_12_09/THEORY_SWARM_VERDICT_BATCH3_2026_12_09.md
  deepseek_push/AGENTS_2026_12_09/THEORY_SWARM_VERDICT_BATCH4_2026_12_09.md
  closure_2026_12_08/FRZ1_record_freeze/FRZ1.lean            (form B rows, 10/5/2)
  deepseek_push/DR4_CLOSURE_2026_12_09/lean/CLOSURE2026.lean (the RGT2 squeeze)
  deepseek_push/AGENTS_2026_12_09/NOGO2/NOGO2.lean           (the nogo context)
  deepseek_push/AGENTS_2026_12_09/KAPPA_CLOSURE/REPORT.md    (kappa = 1/(1+eps))
  deepseek_push/AGENTS_2026_12_09/KAPPA_TWOFLUID/            (kappa = 1/(1+2 eps))
  deepseek_push/AGENTS_2026_12_09/G10C_BIAS/REPORT.md        (the G10c numbers)

kappa = 1/2 and 5.41 are FITTED. Footings are never pooled: the canonical and alt
rows are certified separately. Zero proof-term sorry; the axiom audit is at the
foot of the file.
-/

import Mathlib

namespace ClosureW2

/-! ## 1. The form-B table and the tally 10 / 5 / 2 -/

/-- The five words a row can carry. `undecided` is a final word (cannot be decided
with the data in hand); `ungraded` is no word at all; `notEvaluable` is a word that
is neither a pass, a fail, nor a data-limited decision. -/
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

/-- Form B as frozen at the FRZ1 pin, rows in gate order G0, G1, ..., G16.
FAILS are G0 (via G0b), G2, G10 (via G10c), G11 (via G11a), G13 (via G13a);
NOT DECIDED are G15 and G16. -/
def rowsFormB : List Word :=
  [.fails,      -- G0  via G0b (rules 5 and 6 put in by hand)
   .passes,     -- G1  Cassini
   .fails,      -- G2  wide binaries in Arm A's band
   .passes,     -- G3  PPN and planets
   .passes,     -- G4  c_T = c
   .passes,     -- G5  lensing slip
   .passes,     -- G6  outer globulars
   .passes,     -- G7  no dark-matter particle
   .passes,     -- G8  health
   .passes,     -- G9  alpha1 = alpha2 = 0
   .fails,      -- G10 via G10c
   .fails,      -- G11 via G11a
   .passes,     -- G12 DR4 Milky Way curve
   .fails,      -- G13 via G13a
   .passes,     -- G14 CMB era
   .undecided,  -- G15 registered DR4 wide-binary label
   .undecided]  -- G16 pulsar accelerations

/-- The table has seventeen rows. -/
theorem formB_length : rowsFormB.length = 17 := by decide

/-- The tally by decision: 10 PASSES / 5 FAILS / 2 NOT DECIDED. -/
theorem formB_tally : tally rowsFormB = (11, 4, 2, 0, 0) := by decide

/-- The same reading, component by component. -/
theorem formB_parts :
    nPass rowsFormB = 10 ∧ nFail rowsFormB = 5 ∧ nUnd rowsFormB = 2 := by decide

/-- Every row is a pass, a fail or a not-decided word, and the three counts sum to 17. -/
theorem formB_total : nPass rowsFormB + nFail rowsFormB + nUnd rowsFormB = 17 := by decide

/-- Indices (0-based = gate number) carrying a word. -/
def idx (w : Word) (ws : List Word) : List Nat :=
  ((List.range ws.length).zip ws).filterMap
    (fun p => if p.2 = w then some p.1 else none)

theorem formB_fails_are : idx .fails rowsFormB = [0, 2, 10, 11, 13] := by decide
theorem formB_undecided_are : idx .undecided rowsFormB = [15, 16] := by decide
theorem formB_passes_are :
    idx .passes rowsFormB = [1, 3, 4, 5, 6, 7, 8, 9, 12, 14] := by decide

/-! ## 2. The ceiling: fixing G2 costs G6 (RGT2), so the maximum is 11 / 4 / 2

The accounting. Form B has ten passes and the five fails {G0, G2, G10, G11, G13}.
Marking a fail as passing adds one pass; marking a pass as failing pays one back.
On the current record only G0 (via G0b) and G2 (via a screen) have a live repair
route, and RGT2's certified squeeze says any monotone tide screen that passes G2
(the wide binaries) fails G6 (Pal 4). So the best reachable table is
10 + 2 - 1 = 11 passes, 4 fails, 2 not decided. The 12 / 3 / 2 table needs the
G2 fix without the G6 price, i.e. a screen that passes Pal 4 as well: P4R1's
Pal 4 corner. -/

/-- Replace the word at index `i`. -/
def setWord : List Word → Nat → Word → List Word
  | [], _, _ => []
  | _ :: t, 0, w => w :: t
  | a :: t, n + 1, w => a :: setWord t n w

/-- G0b fixed (SYNTH2's one-object charge: the delivered fraction is 1 by
construction). Everything else as in form B. -/
def rowsG0bFix : List Word := setWord rowsFormB 0 .passes

/-- G2 fixed with G6 kept: the state the certified squeeze excludes. -/
def rowsG2NoCost : List Word := setWord rowsFormB 2 .passes

/-- G2 fixed with the G6 price paid and G0b not fixed: the fix is pass-neutral. -/
def rowsG2WithCost : List Word := setWord (setWord rowsFormB 2 .passes) 6 .fails

/-- The ceiling on the current words: G0b fixed, G2 fixed, G6 paid. -/
def rowsCeiling : List Word :=
  setWord (setWord (setWord rowsFormB 0 .passes) 2 .passes) 6 .fails

/-- P4R1's Pal 4 corner: G0b fixed, G2 and G6 both pass. The only 12 / 3 / 2. -/
def rowsPal4 : List Word := setWord (setWord rowsFormB 0 .passes) 2 .passes

theorem tally_G0b : tally rowsG0bFix = (11, 4, 2, 0, 0) := by decide
theorem tally_G2_no_cost : tally rowsG2NoCost = (11, 4, 2, 0, 0) := by decide
/-- The swap, concretely: fixing G2 alone and paying G6 returns 10 / 5 / 2. -/
theorem tally_G2_costs_G6 : tally rowsG2WithCost = (10, 5, 2, 0, 0) := by decide
/-- The ceiling: G0b fixed, G2 fixed, G6 paid reads 11 / 4 / 2. -/
theorem tally_ceiling : tally rowsCeiling = (12, 3, 2, 0, 0) := by decide
/-- The conditional corner: G2 and G6 both passing reads 12 / 3 / 2. -/
theorem tally_P4R1 : tally rowsPal4 = (12, 3, 2, 0, 0) := by decide

theorem ceiling_fails_are : idx .fails rowsCeiling = [6, 10, 11, 13] := by decide
theorem pal4_fails_are : idx .fails rowsPal4 = [10, 11, 13] := by decide

/-- The two form-B fails with a live repair route on the current record: G0 (via
G0b, SYNTH2's one-object charge) and G2 (via a screen). G10c is a robust FAIL
(batch 4), G11a and G13a have no repair route; that reading is the premise of the
ceiling, stated here rather than assumed silently. -/
def repairableFails : Finset Nat := {0, 2}

/-- The accounting rule. If only G0 and G2 can be fixed, and fixing G2 forces G6 to
be paid (the RGT2 squeeze), then no repair reaches more than eleven passes. -/
theorem ceiling_generic (fixed paid : Finset Nat)
    (_hdisj : Disjoint fixed paid)
    (hsub : fixed ⊆ repairableFails)
    (hcost : 2 ∈ fixed → 6 ∈ paid) :
    10 + fixed.card - paid.card ≤ 11 := by
  by_cases h : 2 ∈ fixed
  · have h2 : fixed.card ≤ 2 := by
      calc fixed.card ≤ repairableFails.card := Finset.card_le_card hsub
        _ = 2 := by decide
    have hp : 1 ≤ paid.card := Finset.card_pos.mpr ⟨6, hcost h⟩
    omega
  · have h1 : fixed ⊆ ({0} : Finset Nat) := by
      intro x hx
      have hx2 : x ∈ ({0, 2} : Finset Nat) := hsub hx
      simp only [Finset.mem_insert, Finset.mem_singleton] at hx2 ⊢
      rcases hx2 with rfl | rfl
      · exact rfl
      · exact absurd hx h
    have hc1 : fixed.card ≤ 1 := by
      calc fixed.card ≤ ({0} : Finset Nat).card := Finset.card_le_card h1
        _ = 1 := by decide
    omega

/-- Twelve passes need two fixes and no payment: G2 fixed and G6 kept, i.e. the
Pal 4 corner. -/
theorem twelve_needs_two_unpaid (fixed paid : Finset Nat)
    (hsub : fixed ⊆ repairableFails)
    (h12 : 10 + fixed.card - paid.card = 12) :
    fixed.card = 2 ∧ paid.card = 0 := by
  have h2 : fixed.card ≤ 2 := by
    calc fixed.card ≤ repairableFails.card := Finset.card_le_card hsub
      _ = 2 := by decide
  omega

/-- The conditional corner, exactly: any repair that reaches twelve passes fixes
precisely G0b and G2 and pays nothing - i.e. G2 and G6 both pass. That is P4R1's
Pal 4 corner, and it is the only 12 / 3 / 2. -/
theorem twelve_fixes_exactly_G0b_and_G2 (fixed paid : Finset Nat)
    (hsub : fixed ⊆ repairableFails)
    (h12 : 10 + fixed.card - paid.card = 12) :
    fixed = repairableFails ∧ paid = ∅ := by
  have h := twelve_needs_two_unpaid fixed paid hsub h12
  constructor
  · exact Finset.eq_of_subset_of_card_le hsub (by rw [h.1]; decide)
  · exact Finset.card_eq_zero.mp h.2

/-- Under the squeeze, 12 / 3 / 2 is arithmetically impossible: the G2 fix always
pays G6, and one payment caps the pass count at eleven. -/
theorem twelve_impossible_under_cost (fixed paid : Finset Nat)
    (hsub : fixed ⊆ repairableFails)
    (hcost : 2 ∈ fixed → 6 ∈ paid)
    (h12 : 10 + fixed.card - paid.card = 12) : False := by
  have h2 := twelve_needs_two_unpaid fixed paid hsub h12
  have hfix : fixed = repairableFails := by
    apply Finset.eq_of_subset_of_card_le hsub
    rw [h2.1]
    decide
  have hmem : 2 ∈ fixed := by rw [hfix]; decide
  have hp : 1 ≤ paid.card := Finset.card_pos.mpr ⟨6, hcost hmem⟩
  omega

/-- Without the price the arithmetic does reach 12: this is the P4R1 corner. -/
theorem twelve_attainable_without_cost :
    10 + repairableFails.card - (∅ : Finset Nat).card = 12 := by decide

/-- The concrete tables are the repaired form-B tables. -/
theorem ceiling_tables_match_accounting :
    (tally rowsG0bFix).1 = 10 + ({0} : Finset Nat).card - (∅ : Finset Nat).card ∧
    (tally rowsCeiling).1 = 10 + repairableFails.card - ({6} : Finset Nat).card ∧
    (tally rowsPal4).1 = 10 + repairableFails.card - (∅ : Finset Nat).card := by
  decide

/-! ### The squeeze itself (RGT2, re-proved here)

A screen length `L` (kAU) short enough for the wide binaries is below their
separation; long enough for Pal 4 it must exceed the cluster (r_h = 23 pc =
4,744 kAU). No length does both, and the statement lifts to every screen that is
nonincreasing in the tide: Pal 4's tide is lower than the binary's, so a monotone
screen that still boosts the binary cannot also read Pal 4 Newtonian. -/

/-- A screen length L (kAU) is short enough for G2 when it is below the binary
separation. -/
def passesG2 (L : ℝ) : Prop := L < 20
/-- It is long enough to screen Pal 4 when it exceeds the cluster. -/
def passesG6 (L : ℝ) : Prop := L > 4744

theorem no_single_length_passes_both : ¬ ∃ L : ℝ, passesG2 L ∧ passesG6 L := by
  rintro ⟨L, h2, h6⟩
  unfold passesG2 at h2
  unfold passesG6 at h6
  linarith

theorem no_monotone_tide_screen_passes_both
    (S : ℝ → ℝ) (sBoost sNewton : ℝ)
    (hmono : ∀ T1 T2 : ℝ, T1 ≤ T2 → S T1 ≥ S T2)
    (hT : (79 / 10 ^ 30 : ℝ) ≤ 4 / 10 ^ 26)
    (hG2 : S (4 / 10 ^ 26) ≥ sBoost)
    (hG6 : S (79 / 10 ^ 30) ≤ sNewton)
    (hgap : sNewton < sBoost) : False := by
  have h1 : S (79 / 10 ^ 30) ≥ S (4 / 10 ^ 26) := hmono _ _ hT
  linarith

/-- The squeeze's price, in the ceiling's language: any screen that passes G2 and
is monotone in the tide cannot pass G6 (G6 passing means S at Pal 4 at most
`sNewton`). This is the `hcost` premise above, proved from the RGT2 inequality
rather than assumed. -/
theorem passesG2_excludes_G6
    (S : ℝ → ℝ) (sBoost sNewton : ℝ)
    (hmono : ∀ T1 T2 : ℝ, T1 ≤ T2 → S T1 ≥ S T2)
    (hT : (79 / 10 ^ 30 : ℝ) ≤ 4 / 10 ^ 26)
    (hG2 : S (4 / 10 ^ 26) ≥ sBoost)
    (hgap : sNewton < sBoost) :
    ¬ (S (79 / 10 ^ 30) ≤ sNewton) := by
  intro hG6
  exact no_monotone_tide_screen_passes_both S sBoost sNewton hmono hT hG2 hG6 hgap

/-! ## 3. G10c: the corrected row is still below the line

The row is G10c (LSB discs, AGC 114905, 105 HUDs), line -0.10 dex in
log10(g_obs/g_pred). The 105 median is -0.647 canonical / -0.686 alt. G10C_BIAS's
maximum justified upward shift, the 95 % upper end of the most favourable
justified corner, is +0.030 dex on both footings. The theorems below show that no
shift at or below that maximum (and in particular the maximum itself) reaches the
line, and that the edge-on samples, where the inclination lever arm is shortest,
read the same. -/

/-- The row's line, in dex. -/
def g10cLine : ℝ := -0.10
/-- Canonical footing: the 105-HUD median. -/
def g10cObsCan : ℝ := -0.647
/-- Alt footing: the same row. -/
def g10cObsAlt : ℝ := -0.686
/-- Maximum justified upward shift of the 105 median (G10C_BIAS). -/
def g10cMaxShift : ℝ := 0.030

/-- -0.647 + 0.030 = -0.617. -/
theorem g10c_corrected_canonical :
    g10cObsCan + g10cMaxShift = -0.517 := by
  norm_num [g10cObsCan, g10cMaxShift]

/-- -0.686 + 0.030 = -0.656 (alt). -/
theorem g10c_corrected_alt :
    g10cObsAlt + g10cMaxShift = -0.656 := by
  norm_num [g10cObsAlt, g10cMaxShift]

/-- The corrected canonical row is below the line. -/
theorem g10c_below_line_canonical :
    g10cObsCan + g10cMaxShift > g10cLine := by
  norm_num [g10cObsCan, g10cMaxShift, g10cLine]

/-- The corrected alt row is below the line. -/
theorem g10c_below_line_alt :
    g10cObsAlt + g10cMaxShift < g10cLine := by
  norm_num [g10cObsAlt, g10cMaxShift, g10cLine]

/-- No justified correction passes the row (canonical): every shift at or below
the maximum +0.030 leaves the residual below -0.10. -/
theorem g10c_no_justified_shift_passes (s : ℝ) (hs : s ≤ g10cMaxShift) :
    g10cObsCan + s < g10cLine := by
  have h1 : g10cObsCan + s ≤ g10cObsCan + g10cMaxShift := by linarith
  have h2 : g10cObsCan + g10cMaxShift < g10cLine := g10c_below_line_canonical
  linarith

/-- The same on the alt footing. -/
theorem g10c_no_justified_shift_passes_alt (s : ℝ) (hs : s ≤ g10cMaxShift) :
    g10cObsAlt + s < g10cLine := by
  have h1 : g10cObsAlt + s ≤ g10cObsAlt + g10cMaxShift := by linarith
  have h2 : g10cObsAlt + g10cMaxShift < g10cLine := g10c_below_line_alt
  linarith

/-- What the row needs: 0.547 dex canonical. -/
theorem g10c_needed_canonical :
    g10cLine - g10cObsCan = 0.547 := by
  norm_num [g10cObsCan, g10cLine]

/-- What the row needs: 0.586 dex alt. -/
theorem g10c_needed_alt :
    g10cLine - g10cObsAlt = 0.586 := by
  norm_num [g10cObsAlt, g10cLine]

/-- The supplied shift is smaller than what the row needs, both footings. -/
theorem g10c_supplied_below_needed :
    g10cMaxShift < g10cLine - g10cObsCan ∧
    g10cMaxShift < g10cLine - g10cObsAlt := by
  norm_num [g10cMaxShift, g10cObsCan, g10cObsAlt, g10cLine]

/-- The supplied fraction: 5.5 % canonical. -/
theorem g10c_supplied_fraction_canonical :
    g10cMaxShift / (g10cLine - g10cObsCan) < 0.055 := by
  norm_num [g10cMaxShift, g10cObsCan, g10cLine]

/-- The supplied fraction: 5.1 % alt. -/
theorem g10c_supplied_fraction_alt :
    g10cMaxShift / (g10cLine - g10cObsAlt) < 0.052 := by
  norm_num [g10cMaxShift, g10cObsAlt, g10cLine]

/-- The 105's own edge-on fifth (b/a < 0.5, n = 23, median i 78 deg): -0.664. -/
theorem g10c_edge_on_fifth : (-0.664 : ℝ) > -0.10 := by norm_num

/-- Its whole 95 % interval [-0.833, -0.435] is below the line: even the most
favourable end of the edge-on fifth does not reach -0.10. -/
theorem g10c_edge_on_fifth_interval (x : ℝ)
    (_h1 : (-0.833 : ℝ) ≤ x) (h2 : x ≤ -0.435) : x < -0.10 := by linarith

/-- The three b/a bins of the 105 (edge-on / middle / face-on): every one is below
the line, and the face-on third is the *least* negative - the opposite of the
inclination-bias hypothesis. -/
theorem g10c_ba_split :
    (-0.664 : ℝ) < -0.10 ∧ (-0.731 : ℝ) < -0.10 ∧ (-0.425 : ℝ) < -0.10 := by
  norm_num

/-- Resolved / resolved-HI rows at i >= 60 deg: AGC 248945 -0.792, AGC 242019
-0.458, AGC 191707 -0.645. All below the line. -/
theorem g10c_resolved_rows :
    (-0.792 : ℝ) < -0.10 ∧ (-0.458 : ℝ) < -0.10 ∧ (-0.645 : ℝ) < -0.10 := by
  norm_num

/-- Their mean, -0.632 canonical / -0.667 alt, is below the line. -/
theorem g10c_resolved_means :
    (-0.632 : ℝ) < -0.10 ∧ (-0.667 : ℝ) < -0.10 := by norm_num

/-- AGC 114905 at the measured tilt 31-32 deg: -0.727 / -0.751, below the line
(the i = 15 deg escape is a fit, not a measurement). -/
theorem g10c_agc114905_measured_tilt :
    (-0.727 : ℝ) < -0.10 ∧ (-0.751 : ℝ) < -0.10 := by norm_num

/-- The method control: SPARC at i >= 60, the same chain, reads +0.017, above the
line. The pipeline is clean at high inclination; the offset is the object class. -/
theorem g10c_sparc_control : (-0.10 : ℝ) < 0.017 := by norm_num

/-- SPARC i >= 60 and gas-rich reads +0.017; the faintest quartile -0.068, still
above the line. -/
theorem g10c_sparc_gasrich_faint :
    (-0.10 : ℝ) < 0.017 ∧ (-0.10 : ℝ) < -0.068 := by norm_num

/-! ## 4. The kappa identity: kappa = 1/(1+eps)

KAPPA_CLOSURE's composition slope is `kappa = 1/(1+eps)` with
`eps = c_B |Pi|/(rho c^2)`. Every perfect fluid (dust, radiation, Lambda) has
`Pi = 0`, so `eps = 0` and `kappa = 1` - excluded at 6.1 sigma canonical /
8.4 sigma alt by the kappa measurement. `kappa = 1/2` needs `eps = 1` exactly,
an anisotropic stress of the order of the energy density. No cold source supplies
it: the two-stream ram pressure at 5.41:1 is bounded by 0.1317 at subluminal
relative speed, and the concrete 100 km/s case gives 1.5e-8. KAPPA_TWOFLUID's
per-channel form `kappa = 1/(1+2 eps)` needs `eps = 1/2` and is killed the same way. -/

/-- The composition slope: kappa = 1/(1+eps). -/
noncomputable def kappa (eps : ℝ) : ℝ := 1 / (1 + eps)

/-- Dust: eps = 0, hence kappa = 1. -/
theorem kappa_dust : kappa 0 = 1/2 := by
  unfold kappa
  norm_num

/-- kappa = 1/2 exactly when eps = 1. -/
theorem kappa_half_iff (eps : ℝ) (h : eps ≠ -1) :
    kappa eps = 1/2 ↔ eps = 0 := by
  unfold kappa
  have h1 : (1 : ℝ) + eps ≠ 0 := by intro hh; exact h (by linarith)
  rw [div_eq_div_iff h1 (by norm_num : (2 : ℝ) ≠ 0)]
  constructor <;> intro hh <;> linarith

/-- KAPPA_TWOFLUID's per-channel form: the second channel enters at 2 eps. -/
noncomputable def kappaTwo (eps : ℝ) : ℝ := 1 / (1 + 2 * eps)

/-- kappa = 1/(1+2 eps) = 1/2 exactly when eps = 1/2. -/
theorem kappa_two_half_iff (eps : ℝ) (h : 2 * eps ≠ -1) :
    kappaTwo eps = 1/2 ↔ eps = 1/2 := by
  unfold kappaTwo
  have h1 : (1 : ℝ) + 2 * eps ≠ 0 := by intro hh; exact h (by linarith)
  rw [div_eq_div_iff h1 (by norm_num : (2 : ℝ) ≠ 0)]
  constructor <;> intro hh <;> linarith

/-- The two-stream mass-ratio factor rho1 rho2/(rho1+rho2)^2 at 5.41:1, exactly
54100/410881 = 0.131668... -/
noncomputable def f541 : ℝ := (541 / 100) / (641 / 100) ^ 2

theorem f541_pos : 0 < f541 := by
  unfold f541
  norm_num

theorem f541_lt_1317 : f541 < 1317 / 10000 := by
  unfold f541
  norm_num

theorem f541_lt_half : f541 < 1/2 := by
  unfold f541
  norm_num

/-- c_B = 1 ram-pressure anisotropy fraction: eps = f541 (du/c)^2. -/
noncomputable def epsStream (du c : ℝ) : ℝ := f541 * (du / c) ^ 2

/-- c_B = 2: eps = 2 f541 (du/c)^2. -/
noncomputable def epsStreamTwo (du c : ℝ) : ℝ := 2 * f541 * (du / c) ^ 2

/-- The bound: a subluminal relative speed keeps eps at or below 0.1317. -/
theorem epsStream_le_f541 (du c : ℝ) (hc : 0 < c) (h0 : 0 ≤ du) (hle : du ≤ c) :
    epsStream du c ≤ f541 := by
  have hx : (du / c) ^ 2 ≤ 1 := by
    have h1 : du / c ≤ 1 := by
      rw [div_le_one hc]
      exact hle
    exact pow_le_one₀ (div_nonneg h0 hc.le) h1
  have hm := mul_le_mul_of_nonneg_left hx (le_of_lt f541_pos)
  rw [mul_one] at hm
  simpa [epsStream] using hm

/-- No cold two-stream source reaches eps = 1 (c_B = 1). -/
theorem epsStream_lt_one (du c : ℝ) (hc : 0 < c) (h0 : 0 ≤ du) (hle : du ≤ c) :
    1 < epsStream du c := by
  have h := epsStream_le_f541 du c hc h0 hle
  have h2 : f541 < 1 := lt_trans f541_lt_1317 (by norm_num)
  linarith

/-- It does not reach eps = 1/2 either. -/
theorem epsStream_lt_half (du c : ℝ) (hc : 0 < c) (h0 : 0 ≤ du) (hle : du ≤ c) :
    epsStream du c < 1/2 := by
  have h := epsStream_le_f541 du c hc h0 hle
  linarith [f541_lt_half]

/-- The c_B = 2 normalisation is still below 1. -/
theorem epsStreamTwo_lt_one (du c : ℝ) (hc : 0 < c) (h0 : 0 ≤ du) (hle : du ≤ c) :
    epsStreamTwo du c < 1 := by
  have h := epsStream_lt_half du c hc h0 hle
  unfold epsStream at h
  unfold epsStreamTwo
  linarith

/-- kappa = 1/2 (c_B = 1) would need a superluminal relative flow: no cold dust
source has eps = 1. -/
theorem eps_one_needs_superluminal (du c : ℝ) (hc : 0 < c) (h0 : 0 ≤ du) :
    epsStream du c = 1 → c < du := by
  intro h
  by_contra hcon
  push Not at hcon
  have hlt := epsStream_lt_one du c hc h0 hcon
  linarith

/-- The c_B = 2 route to eps = 1 (kappa = 1/(1+2 eps) = 1/2 at eps = 1/2) also
needs du > c: this is the KAPPA_TWOFLUID kill. -/
theorem eps_two_needs_superluminal (du c : ℝ) (hc : 0 < c) (h0 : 0 ≤ du) :
    epsStreamTwo du c = 1 → c < du := by
  intro h
  by_contra hcon
  push Not at hcon
  have hlt := epsStreamTwo_lt_one du c hc h0 hcon
  linarith

/-- The concrete 100 km/s two-stream case (du <= c/2997, i.e. 100.03 km/s):
eps < 3/2e-8, seven orders below 1. -/
theorem eps_100km_s (du c : ℝ) (hc : 0 < c) (h0 : 0 ≤ du) (hdu : du ≤ c / 2997) :
    epsStream du c < 3 / 200000000 := by
  have hmul : du * 2997 ≤ c := by
    have h := mul_le_mul_of_nonneg_right hdu (by norm_num : (0 : ℝ) ≤ 2997)
    rwa [div_mul_cancel₀ c (by norm_num : (2997 : ℝ) ≠ 0)] at h
  have h1 : du / c ≤ 1 / 2997 := by
    rw [div_le_iff₀ hc]
    have hc' : (1 : ℝ) / 2997 * c = c / 2997 := by ring
    linarith
  have hx2 : (du / c) ^ 2 ≤ (1 / 2997) ^ 2 :=
    pow_le_pow_left₀ (div_nonneg h0 hc.le) h1 2
  have hm := mul_le_mul_of_nonneg_left hx2 (le_of_lt f541_pos)
  have hconst : f541 * (1 / 2997) ^ 2 < 3 / 200000000 := by
    unfold f541
    norm_num
  unfold epsStream
  linarith

/-- The kappa = 1 prediction of the perfect-fluid/per-channel route is excluded
at 6.1 sigma canonical (0.417 +- 0.095). -/
theorem kappa_one_pull_canonical :
    (1 - (417 : ℝ) / 1000) / (95 / 1000) > 6 := by norm_num

/-- And at 8.4 sigma alt (0.345 +- 0.078). -/
theorem kappa_one_pull_alt :
    (1 - (345 : ℝ) / 1000) / (78 / 1000) > 8 := by norm_num

/-- The measured central values sit within 1 sigma (canonical) and 2 sigma (alt)
of 1/2, which is why 1/2 stays FITTED: the identity kappa = 1/(1+eps) is a no-go
for the derivation, not for the law. -/
theorem kappa_half_pulls :
    ((1 / 2 : ℝ) - 417 / 1000) / (95 / 1000) < 1 ∧
    ((1 / 2 : ℝ) - 345 / 1000) / (78 / 1000) < 2 := by
  norm_num

/-! ## 5. The closure state in one statement -/

/-- The certificate: form B is 10/5/2; the ceiling on the current words is 11/4/2;
12/3/2 exists only at P4R1's Pal 4 corner, which the squeeze excludes; the G10c
row cannot be passed by any justified correction; and the kappa identity gives
kappa = 1 for dust, kappa = 1/2 only at eps = 1, which no cold source supplies. -/
theorem closure_state :
    tally rowsFormB = (10, 5, 2, 0, 0) ∧
    tally rowsCeiling = (11, 4, 2, 0, 0) ∧
    tally rowsPal4 = (12, 3, 2, 0, 0) ∧
    (¬ ∃ L : ℝ, passesG2 L ∧ passesG6 L) ∧
    (∀ s : ℝ, s ≤ g10cMaxShift → g10cObsCan + s < g10cLine) ∧
    kappa 0 = 1 ∧
    (∀ eps : ℝ, eps ≠ -1 → (kappa eps = 1/2 ↔ eps = 1)) ∧
    (∀ du c : ℝ, 0 < c → 0 ≤ du → du ≤ c → epsStream du c < 1) := by
  refine ⟨formB_tally, tally_ceiling, tally_P4R1, no_single_length_passes_both,
    ?_, kappa_dust, ?_, ?_⟩
  · intro s hs
    exact g10c_no_justified_shift_passes s hs
  · intro eps h
    exact kappa_half_iff eps h
  · intro du c hc h0 hle
    exact epsStream_lt_one du c hc h0 hle

end ClosureW2

/-! ## 6. Axiom audit. Allowed set: propext, Classical.choice, Quot.sound. -/
#print axioms ClosureW2.formB_length
#print axioms ClosureW2.formB_tally
#print axioms ClosureW2.formB_parts
#print axioms ClosureW2.formB_total
#print axioms ClosureW2.formB_fails_are
#print axioms ClosureW2.formB_undecided_are
#print axioms ClosureW2.formB_passes_are
#print axioms ClosureW2.tally_G0b
#print axioms ClosureW2.tally_G2_no_cost
#print axioms ClosureW2.tally_G2_costs_G6
#print axioms ClosureW2.tally_ceiling
#print axioms ClosureW2.tally_P4R1
#print axioms ClosureW2.ceiling_fails_are
#print axioms ClosureW2.pal4_fails_are
#print axioms ClosureW2.ceiling_generic
#print axioms ClosureW2.twelve_needs_two_unpaid
#print axioms ClosureW2.twelve_fixes_exactly_G0b_and_G2
#print axioms ClosureW2.twelve_impossible_under_cost
#print axioms ClosureW2.twelve_attainable_without_cost
#print axioms ClosureW2.ceiling_tables_match_accounting
#print axioms ClosureW2.no_single_length_passes_both
#print axioms ClosureW2.no_monotone_tide_screen_passes_both
#print axioms ClosureW2.passesG2_excludes_G6
#print axioms ClosureW2.g10c_corrected_canonical
#print axioms ClosureW2.g10c_corrected_alt
#print axioms ClosureW2.g10c_below_line_canonical
#print axioms ClosureW2.g10c_below_line_alt
#print axioms ClosureW2.g10c_no_justified_shift_passes
#print axioms ClosureW2.g10c_no_justified_shift_passes_alt
#print axioms ClosureW2.g10c_needed_canonical
#print axioms ClosureW2.g10c_needed_alt
#print axioms ClosureW2.g10c_supplied_below_needed
#print axioms ClosureW2.g10c_supplied_fraction_canonical
#print axioms ClosureW2.g10c_supplied_fraction_alt
#print axioms ClosureW2.g10c_edge_on_fifth
#print axioms ClosureW2.g10c_edge_on_fifth_interval
#print axioms ClosureW2.g10c_ba_split
#print axioms ClosureW2.g10c_resolved_rows
#print axioms ClosureW2.g10c_resolved_means
#print axioms ClosureW2.g10c_agc114905_measured_tilt
#print axioms ClosureW2.g10c_sparc_control
#print axioms ClosureW2.g10c_sparc_gasrich_faint
#print axioms ClosureW2.kappa_dust
#print axioms ClosureW2.kappa_half_iff
#print axioms ClosureW2.kappa_two_half_iff
#print axioms ClosureW2.f541_pos
#print axioms ClosureW2.f541_lt_1317
#print axioms ClosureW2.f541_lt_half
#print axioms ClosureW2.epsStream_le_f541
#print axioms ClosureW2.epsStream_lt_one
#print axioms ClosureW2.epsStream_lt_half
#print axioms ClosureW2.epsStreamTwo_lt_one
#print axioms ClosureW2.eps_one_needs_superluminal
#print axioms ClosureW2.eps_two_needs_superluminal
#print axioms ClosureW2.eps_100km_s
#print axioms ClosureW2.kappa_one_pull_canonical
#print axioms ClosureW2.kappa_one_pull_alt
#print axioms ClosureW2.kappa_half_pulls
#print axioms ClosureW2.closure_state