# LEAN_CLOSURE (2026-12-09): the closure state in one compiled certificate

**Word: CERTIFIED (bookkeeping and algebra).** Form B reads **10 PASSES / 5 FAILS / 2 NOT
DECIDED**, the ceiling on the current words is **11 / 4 / 2**, 12 / 3 / 2 exists only at
P4R1's Pal 4 corner, the G10c row cannot be passed by any justified correction, and the
kappa identity gives `kappa = 1` for dust and `kappa = 1/2` only at `eps = 1`, which no cold
source supplies. This file certifies the *step from the copied words and numbers to the
conclusions*, not the data, the codes, or the physics behind any word. Adopts nothing;
changes no gate word; kappa = 1/2 and 5.41 stay FITTED; footings never pooled.

## Files

| file | what |
|---|---|
| `CLOSURE_W2.lean` | 59 theorems, zero proof-term `sorry` |
| `CLOSURE_W2_lean.out` | compile log: **EXIT 0**, 0 errors, 0 warnings, 0 `sorryAx` |
| `CLOSURE_W2_MUTATE.lean` | the FALSE twin, flipped expectations |
| `CLOSURE_W2_MUTATE_lean.out` | compile log: **EXIT 1**, 15 errors |

Reproduce from the Lean project:

```
cd <repo>/fable_independent_2026/lean_2026
lake env lean <repo>/deepseek_push/AGENTS_2026_12_09_WAVE2/LEAN_CLOSURE/CLOSURE_W2.lean
```

Warm compile about 35 s. Axiom audit: 59 `#print axioms` lines; 14 theorems depend on no
axioms, 45 on subsets of `{propext, Classical.choice, Quot.sound}`; no `sorryAx`; checked
programmatically against the log (empty set difference).

## 1. The tally (WAVE2 brief item 1)

- `formB_length : rowsFormB.length = 17`
- `formB_tally : tally rowsFormB = (10, 5, 2, 0, 0)`
- `formB_parts`, `formB_total : nPass + nFail + nUnd = 17`
- `formB_fails_are = [0,2,10,11,13]`, `formB_undecided_are = [15,16]`,
  `formB_passes_are = [1,3,4,5,6,7,8,9,12,14]`

The 17 words are copied from FRZ1's form B (`closure_2026_12_08/FRZ1_record_freeze/FRZ1.lean`);
the file proves only the step from the words to the counts.

## 2. The ceiling swap (item 2)

Concrete tables (rows in gate order; `setWord` rewrites one row):

| table | passes / fails / undecided | theorem |
|---|---|---|
| form B | 10 / 5 / 2 | `formB_tally` |
| + G0b fixed | 11 / 4 / 2 | `tally_G0b` |
| G2 fixed, G6 **not** paid (the state the squeeze excludes) | 11 / 4 / 2 | `tally_G2_no_cost` |
| G2 fixed, G6 paid, G0b not fixed (the fix is pass-neutral) | 10 / 5 / 2 | `tally_G2_costs_G6` |
| **ceiling**: G0b fixed, G2 fixed, G6 paid | **11 / 4 / 2** | `tally_ceiling` |
| P4R1's corner: G0b fixed, G2 and G6 both pass | 12 / 3 / 2 | `tally_P4R1` |

Generic accounting (`fixed` = fails turned to passes, `paid` = passes turned to fails):

- `ceiling_generic : fixed ⊆ {0,2} → (2 ∈ fixed → 6 ∈ paid) → 10 + |fixed| - |paid| ≤ 11`.
  The first premise is stated, not hidden: on the current record only G0 (via G0b) and G2
  (via a screen) have a live repair route; G10c is a robust FAIL (batch 4), G11a and G13a
  have no route.
- `twelve_needs_two_unpaid : 10 + |fixed| - |paid| = 12 → |fixed| = 2 ∧ |paid| = 0`.
- `twelve_fixes_exactly_G0b_and_G2 : ... → fixed = {0,2} ∧ paid = ∅` - 12 / 3 / 2 fixes
  precisely G0b and G2 and pays nothing, i.e. G6 must also pass: **the only route to
  12 / 3 / 2 is P4R1's Pal 4 corner**.
- `twelve_impossible_under_cost : (2 ∈ fixed → 6 ∈ paid) → 10 + |fixed| - |paid| = 12 → False`.
- `twelve_attainable_without_cost : 10 + |{0,2}| - |∅| = 12`.

The squeeze is re-proved over `ℝ` from RGT2 (copied result, credited):

- `no_single_length_passes_both : ¬ ∃ L, L < 20 ∧ L > 4744` (kAU);
- `no_monotone_tide_screen_passes_both`: a screen nonincreasing in the tide, boosting the
  binary (`S(4e-26) ≥ sBoost`) and leaving Pal 4 at most `sNewton`, with
  `sNewton < sBoost` and `7.9e-29 ≤ 4e-26`, is contradictory;
- `passesG2_excludes_G6`: such a screen cannot pass G6 once it passes G2.

**Conditional status, stated exactly.** The arithmetic says 12 / 3 / 2 requires G2 and G6
to pass together. The squeeze says no *monotone-tide / length* screen does that. Whether
P4R1's Pal 4 corner is physically justified is a reading, not a theorem; this file does not
assert it, it only fixes where the 12 / 3 / 2 table can live. It does not prove that no
non-monotone key exists (that is NOGO2/HALI2's separate ground).

## 3. G10c (item 3)

- `g10c_corrected_canonical : -0.647 + 0.030 = -0.617`;
- `g10c_corrected_alt : -0.686 + 0.030 = -0.656`;
- `g10c_below_line_canonical`, `g10c_below_line_alt : corrected < -0.10`;
- `g10c_no_justified_shift_passes (s ≤ 0.030) : -0.647 + s < -0.10` (and the alt form);
  this is the "no justified correction passes the row" statement;
- `g10c_needed_canonical = 0.547`, `g10c_needed_alt = 0.586`,
  `g10c_supplied_below_needed`, `g10c_supplied_fraction_canonical < 5.5 %`,
  `g10c_supplied_fraction_alt < 5.2 %`;
- edge-on fifth `-0.664 < -0.10`, and its whole 95 % interval `[-0.833,-0.435]` is below
  the line (`g10c_edge_on_fifth_interval`);
- the 105's three b/a bins all below the line, face-on third *least* negative
  (`g10c_ba_split`: -0.664, -0.731, -0.425);
- resolved rows at i ≥ 60: -0.792, -0.458, -0.645; means -0.632 / -0.667
  (`g10c_resolved_rows`, `g10c_resolved_means`);
- AGC 114905 at the measured tilt -0.727 / -0.751 (`g10c_agc114905_measured_tilt`);
- SPARC method control +0.017, gas-rich +0.017, faint quartile -0.068, all above the line
  (`g10c_sparc_control`, `g10c_sparc_gasrich_faint`).

The numbers are copied from `G10C_BIAS/REPORT.md`; what is proved is that the arithmetic
leaves the row below the line for every shift up to the stated maximum. That 0.030 is the
maximum justified shift is G10C_BIAS's Monte-Carlo result, taken as a premise (it is the
`hs : s ≤ g10cMaxShift` hypothesis of the theorem, not a proved bound).

## 4. Kappa (item 4)

- `kappa eps = 1/(1+eps)` (`kappa`);
- `kappa_dust : kappa 0 = 1` - eps = 0 for dust (a perfect fluid has `Pi = 0`);
- `kappa_half_iff : eps ≠ -1 → (kappa eps = 1/2 ↔ eps = 1)`;
- `kappaTwo eps = 1/(1+2 eps)` and `kappa_two_half_iff : ... ↔ eps = 1/2`
  (KAPPA_TWOFLUID's per-channel coefficient);
- `f541 = (5.41)/(6.41)^2 = 54100/410881 = 0.131668...`,
  `f541_pos`, `f541_lt_1317`, `f541_lt_half`;
- `epsStream du c = f541 (du/c)^2` (c_B = 1); `epsStream_le_f541` under `0 ≤ du ≤ c`:
  eps ≤ 0.1317 < 1; `epsStream_lt_one`, `epsStream_lt_half`;
- `epsStreamTwo` (c_B = 2) `lt_one`;
- `eps_one_needs_superluminal : epsStream du c = 1 → c < du`; likewise
  `eps_two_needs_superluminal : epsStreamTwo du c = 1 → c < du`. **No cold dust source
  reaches eps = 1**: at a subluminal relative speed the ram-pressure anisotropy is at most
  0.1317 (c_B = 1) or 0.2634 (c_B = 2);
- `eps_100km_s : du ≤ c/2997 (100.03 km/s) → epsStream du c < 3/2e-8`;
- `kappa_one_pull_canonical > 6σ`, `kappa_one_pull_alt > 8σ` (the perfect-fluid/per-channel
  prediction kappa = 1 is excluded); `kappa_half_pulls`: the measured central values sit
  within 1σ (canonical) and 2σ (alt) of 1/2 - why 1/2 stays FITTED rather than moving.

`eps = 3|Pi|/(rho c^2)` and `Pi = 0` for every perfect fluid are KAPPA_CLOSURE's statements,
copied; the algebra and the inequalities are proved.

## 5. Capstone

`closure_state` conjoins: form B 10/5/2; ceiling 11/4/2; the 12/3/2 table; no length passes
both G2 and G6; no justified G10c shift passes; `kappa 0 = 1`; `kappa eps = 1/2 ↔ eps = 1`;
and `epsStream < 1` for every subluminal cold two-stream source.

## What is premise, what is proved, what is left out

**Copied (not re-derived):** the 17 row words (FRZ1); the G10c numbers -0.647 / -0.686 /
-0.664 / -0.632 / -0.667 / +0.017 / -0.068 and the +0.030 maximum shift (G10C_BIAS); the
"only G0b and G2 are repairable" reading (batch 2/4; G10c robust FAIL); the RGT2 squeeze's
physical premise (a monotone tidal key / a length screen); `Pi = 0` for perfect fluids and
the two-stream ram formula (KAPPA_CLOSURE); the kappa measurements 0.417 ± 0.095 and
0.345 ± 0.078 (CFG493).

**Proved:** all counts; the accounting bound and its four corollaries; the squeeze
inequalities over the reals; every G10c inequality; the kappa algebra and the
"no subluminal source" implications.

**Left out (not assumed):** (i) that a median over 105 rows cannot be moved by an
inclination tail - a Monte Carlo result, not certified here; (ii) that P4R1's Pal 4 corner
is physically realised - a reading, not a result, and the reason the 12/3/2 statement is
conditional; (iii) that no non-monotone key exists - NOGO2/HALI2's ground, not this file's;
(iv) the derivation of `kappa = 1/2` - it is FITTED, and this file only proves the identity
that any such derivation must satisfy.

## Mutant

`CLOSURE_W2_MUTATE.lean` is the same file with the headline expectations flipped: form B
claimed 11/4/2, the ceiling claimed 12/3/2, the corrected G10c row claimed above the line,
dust claimed to give kappa = 1/2, and a cold stream claimed to reach eps = 1. It exits **1**
with 15 errors, including two `decide` proofs that the flipped tally propositions are false.
The certificate is therefore not vacuous.

kappa = 1/2 and 5.41 FITTED. Adopts nothing. Changes no gate word. Footings never pooled.
