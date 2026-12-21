# RHOC2 / G15 — the registered Gaia DR4 wide-binary label

**G15 — canonical: NEEDS DATA (D15: Gaia DR5 through the frozen builder, pipeline and scorer; ESA: not before the end of 2030); alt (critical density): NEEDS DATA (the same D15).**

With DR4 in hand there is no admissible pass on either footing, and the record's own label function proves it cannot
have one at the filed central values (a NO-GO for DR4 data, premises in QC; it does not close D15, so the row word is
NEEDS DATA, not NO-GO). No NEEDS DECISION route is offered as a faster path: every decision that would make G15 pass
on DR4 changes a rule after the DR4 label was known (priced in QC). Card word, unchanged: **NOT DECIDED / NOT DECIDED**
(`README.md:29`, `qwen_4_push/AGENTS_2026_12_12/FINAL_CLOSURE_2026_12_12.md:912`).

Check: `g15_check.py` (stored inputs only, imports the record's scorer `dr4_outcome_map.py` without editing it or
writing bytecode) → `g15_check.out`, **26 PASS / 0 FAIL, exit 0**. `G15_MUTATE=1` → `g15_check_MUTATE.out`, **exit 1**,
seven planted flips caught (below).

## 0. Which label is G15's pass, and a correction to the brief

The brief's pass condition is ARA3's row text, `closure_2026_12_03/ARA3_action_search_all_gates/FROZEN_CRITERIA.md:53`:
"the law-first reading's registered words on each footing are those of survival for Arm A ("bare law survives this
test")". Those words belong to **SCREENED_EXCLUDED**, not to the law-first label:
`dr4_push_2026_11_05/DP3_release_day/dr4_outcome_map.py:40` "SCREENED_EXCLUDED": "boost side: v3s EXCLUDED (screened /
medium-first reading); bare law survives this test" (same at `DP3_release_day/FROZEN_CRITERIA.md:39`). PRX1 grades that
label **FAILS** for form B (`closure_2026_12_08/PRX1_open_row_preregistration/PREREG_OPEN_ROWS.md:122`). The record
already says so: "read PASSES for form B only by excluding form B (above)."
(`closure_2026_12_03/ARA3_action_search_all_gates/formB_full_gates/TABLE.md:143`).

Form B's pass cell is the law-first label, by two texts: Carl's pre-data decision of 2026-11-15, "Form B's headline
score on Gaia DR4 wide binaries is the 11-05 reading." and "A Newton-side reading is survival for v3s and for form B on
this row" (`prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-11-15_DR4_FORM_B_READING.md:34,37`); and PRX1 §2(c),
"| LAW_FIRST_EXCLUDED (Newton side) | **PASSES**" (`PREREG_OPEN_ROWS.md:121`), adopted by Carl's decision 12-09b
(`closure_2026_12_08/CARLS_DECISION_2026-12-09b_PRX1_ADOPTED.md:9`). RHOC1's pinned edge A − 3σ_b is this reading.
This lane grades both. **Neither gives a pass with DR4 in hand** (§1 for law-first; §1 item E for ARA3:53 read literally).
Commit order: ARA3's row text (3b1e61673c, 2026-12-02 16:06) was committed 80 min **after** the registered fit put
γ̂ on record (f099fe2f8c, 14:46) and 13 min before the label commit (8dd8f50f84, 16:18). So the only pre-data mapping
for form B is Carl's 11-15 decision (2800e5d4ea), and it is the law-first one.

## 1. QA — is there an admissible reading under which G15 passes with DR4 in hand? **No, on either footing.**

**The label, reproduced** from `release_2026_12_02/{pipeline_dr4.log, sigma_sys_dr4.json}` with the scorer's own
`label()` (`g15_check.out` [A], max|d| = 0.00e+00 on six floats; words and robustness exact):

| | canonical | alt |
|---|---|---|
| γ̂ ± σ_fit (`pipeline_dr4.log:126`, `:155`) | 1.1375 ± 0.0475 | 1.1575 ± 0.0487 |
| σ_sys(b) (filed) | 0.04124999999999912 | 0.02999999999999936 |
| σ_b | 0.06291114766080752 | 0.05719868879616002 |
| LF edge A − 3σ_b / SC edge 1 + 3σ_b | 0.9726665570 / 1.1887334430 | 1.0201039336 / 1.1715960664 |
| z_N / z_A | +2.185622 / +0.379901 | +2.753560 / +0.597916 |
| robustness (a) / (e) / (g2) | UNDECIDED ×3 | UNDECIDED / **SCREENED_EXCLUDED** / UNDECIDED (`outcome_map_dr4.out:12`) |
| label | **UNDECIDED** | **UNDECIDED** |

**Why no σ_b gives a pass (algebra).** The frozen label (`DP3_release_day/FROZEN_CRITERIA.md:32`) gives
LAW_FIRST_EXCLUDED alone iff A − γ̂ ≥ 3σ_b and γ̂ − 1 < 3σ_b, i.e. iff σ_b lies in ((γ̂ − 1)/3, (A − γ̂)/3]. That interval
is non-empty iff γ̂ < (A + 1)/2. Two independent obstructions follow (`g15_check.out:16`, `:19`):

| | canonical | alt |
|---|---|---|
| (γ̂ − 1)/3 | 0.045833333333333316 | 0.05249999999999999 |
| (A − γ̂)/3 = the σ_b a law-first label needs | 0.007966666666666677 | 0.011400000000000002 |
| (A + 1)/2 against γ̂ | 1.0807 < 1.1375: **interval empty** | 1.09585 < 1.1575: **interval empty** |
| floor: σ_sys(b) = max(0.020, ½ spread) (`DP3 FROZEN_CRITERIA.md:15`) ⇒ σ_b ≥ 0.020 > (A − γ̂)/3 | LF impossible at every σ_b ≥ 0.020 | LF impossible at every σ_b ≥ 0.020 |
| smallest σ_b with DR4's own σ_fit, floor reached | 0.051539 | 0.052647 |

Numerically (`[C]`): 49,991 σ_b values from 1e-4 to 0.5 through the scorer's `rows()`: zero LAW_FIRST_EXCLUDED anywhere.
As σ_b falls the label runs UNDECIDED → SCREENED_EXCLUDED (from 0.04583 / 0.05249) → BOTH_EXCLUDED (from 0.00796 /
0.01140), both FAIL words under PRX1 §2(c) (`g15_check.out:35`, `:43`). The full label (gate and robustness, every
robustness definition set equal to (b), σ_fit → 0) and a 2-D grid (σ_fit 0 to filed × σ_sys(b) 0.020 to the gate × two
robustness sets, 40,602 labels per footing) also give zero. The label uses one k for both rows, and z_A < z_N on both
footings (0.380 < 2.186; 0.598 < 2.754), so no k gives z_A ≥ k > z_N (k-scan 0.001 to 10: 0 hits).

**An alt-only veto, found here ([B2]).** On alt the filed robustness definition (e) reads z_N = +3.111273 at the filed
γ̂ (`g15_check.out:28`), so SC fires under (e) whatever the anchor. Any law-first label from row (b) would therefore fail
step 5 (`DP3 FROZEN_CRITERIA.md:34`, "5. Robustness (A3.2): if step 4 gave a verdict…") and read UNDECIDED_ROBUSTNESS.
Mutation M2 shows it: moving the alt anchor past γ̂ + 3σ_b gives UNDECIDED_ROBUSTNESS, not a pass. Canonical has no
such veto.

**Every registered or recorded alternative, scored by the frozen rows** (`[D]`; anchor of the footing, k = 3):

| reading | status | canonical | alt |
|---|---|---|---|
| robustness (a), (e), (g2) | registered (DP3 step 5); veto only, cannot create a label | UNDECIDED ×3 | UNDECIDED / SC / UNDECIDED |
| A3 AQUAL anchors, both g_ext | registered information, no verdict weight (DP3 §2) | UNDECIDED, UNDECIDED | UNDECIDED, UNDECIDED |
| PREREG §1.5 / Arm C, z_N with σ_tot | G2's line; Arm C information for form B (`OWNER_DECISION_2026-11-15…md:40`); "Consistent with H" requires \|z_H\| < 2 (`PREREGISTRATION_DR4.md:626`) | +2.6679: not consistent | +2.9916: not consistent |
| ladder rungs V0–V3, NSS-off seed-mean entry | feed σ_sys(b) only; not labels | none LF (V1 reads SC) | none LF (V1 reads SC) |
| proj-PARALLEL sub-fit 1.0100 ± 0.0587 / 1.0825 ± 0.0662 (`pipeline_dr4.log:137,166`) | anisotropy split, not a label; frame defect (`NOTE_2026-12-02_ANISOTROPY_FRAME_DEFECT.md:1`) | UNDECIDED; floor σ_b 0.0620 > needed 0.0505 | UNDECIDED; 0.0692 > 0.0364 |
| DR4RVV2 RV-quiet list, 1,673 pairs, 1.0475 ± 0.100 / 1.0200 ± 0.095 | post hoc (criteria 2026-12-06), lane word NO WORD | UNDECIDED | UNDECIDED |
| RAW2 raw-astrometry estimator, 1.0683 / 1.0757 | post hoc (2026-12-09); "NOT ROBUST" (`RAW2…/RESULT.md:15`) | UNDECIDED | **LAW_FIRST_EXCLUDED** |
| DLC1, frozen estimator on Devine's in-domain Tier 1 pairs, 1.1700 / 1.1625 | post hoc DR4 sample | UNDECIDED | UNDECIDED |
| Devine T1 / T3; Bayraktar E2 (S4 arithmetic) | external DR4, BLOCKED | LF, LF; UNDECIDED | LF, LF; UNDECIDED |

Nothing registered before release day reads law-first. The only law-first readings on record are all post hoc on DR4:
RAW2 on alt, and Devine's tiers in the sweep's illustration. Each is inadmissible by name:
- PRX1 §2(a): "from DR4 data in hand is post hoc (DR4's gamma-hat is known) and reads as information only."
  (`PREREG_OPEN_ROWS.md:99`)
- QW13: "11. **No sample built from DR4 data in hand.**" (`QW13_DR5_PREREG/FROZEN_CRITERIA.md:513`)
- RAW2 is "CO-REGISTERED for D15 beside the registered estimator, never replacing it.", and under rule EC "EC can only
  withhold a word the registered estimator would give, never give one it would not."
  (`CARLS_DECISION_2026-12-09d_PRX1_A2_ADOPTED_RULE_EC.md:7,8`)

**ARA3:53 read literally (item E).** On the SC words there is no pass with DR4 in hand either:
- Canonical SC needs σ_b ≤ 0.045833, but σ_fit alone is 0.0475.
- Alt SC needs σ_sys ≤ 0.019610 at DR4's σ_fit. That is below the 0.020 floor.
- Only robustness definition (e), which is not the label, reads SC on alt.
- Under this reading a pass would be the exclusion of form B's sealed prediction.

**Commit order (`[G]`).** The pre-data texts come before the registered fit (f099fe2f8c, 2026-12-02 14:46):
- DP3 criteria: d66d012f57, 2026-11-05
- the scorer: 7b3d933e3f, 2026-11-05
- Carl's 11-15 decision: 2800e5d4ea

Every later reading follows the registered label (8dd8f50f84, 2026-12-02 16:18):
- DR4RVV2: 4c6fa28b97, 12-06
- PRX1: c80879dc2c, 12-08
- Carl's decision 12-09b: 09bcc0b94f
- RAW2: a9621ca71c, 12-09
- Carl's decision 12-09d: 933eaaa7a8
- QW13: 47d6f89882, 12-13

## 2. QB — is any datum in hand a D15? **No, on either footing.**

D15 is defined as follows (`PREREG_OPEN_ROWS.md:96-97`): "A wide-binary sample whose selection is frozen before its
astrometry is read: the frozen builder and cuts … applied to a Gaia release after DR4 (DR5)."

**Status of third-party DR4 analyses.** The 12-16 harvest found none, and the 12-18 arXiv-only sweep said "no DR4
wide-binary gravity test exists" (`FINAL_CLOSURE…md:1182-1183`). That line is out of date. The 12-19 sweep found two
analyses posted only on Zenodo (`FINAL_CLOSURE…md:1308-1311`; `deepseek_push/AGENTS_2026_12_19_DATA_WAIT_SWEEP/SWEEP_2026_12_19.md:55`):

| analysis | Zenodo record | status | sample, result |
|---|---|---|---|
| Devine | 10.5281/zenodo.24904470 | v1.0.0, 2026-12-06; still `is_last` on 2026-12-21 | Tier 1, N = 17,229: α_grav +0.076 ± 0.055; no numerical systematic budget; not blind |
| Bayraktar | 10.5281/zenodo.25416145 (v1.1) | **v1.2 published 2026-12-21** (record 25467061, `is_last`), headline unchanged | A = 0.15 ± 0.12 (stat.) ± 0.17 (syst.) on 1,125 pairs; "the registered outcome is inconclusive" |

Neither can be a D15:
- **Not D15 by definition.** Both are DR4.
  - PRX1: "applied to a Gaia release after DR4 (DR5)." (`PREREG_OPEN_ROWS.md:97`)
  - QW13 BLOCKED condition: "5. **The sample is not D15:** it is a Gaia release at or before DR4"
    (`QW13…/FROZEN_CRITERIA.md:536`)
- **They cannot produce the record's own fit numbers.** They are external estimators, so they cannot give R1–R4 (QW13 §11.1–2).
- **Devine.** His tiers read law-first in the sweep's illustration on both anchors (`g15_check.out:69`, `:88`). But on
  his in-domain Tier 1 pairs, the record's frozen estimator reads 1.1700 ± 0.0500 / 1.1625 ± 0.0525
  (`DLC1…/RESULT.md:13`, "HIS ESTIMATOR CARRIES THE DIFFERENCE"). The law-first shape comes from his estimator, not
  from his sample.
- **Bayraktar.** Its precision cannot reach the line: law-first at 1.054 needs σ ≤ 0.0358, and it has 0.075.

**In-repo DR4 sub-samples** (RAW2, DR4RVV2, the DR4CS1 shell, DLC1–4) are all built from DR4, so all are post hoc. The
DR4CS1 shell reads on the boost side (`FINAL_CLOSURE…md:173-176`).

**Gaia DR5.** ESA's release page, read 2026-12-21 (https://www.cosmos.esa.int/web/gaia/release), says: "Gaia DR5
(based on the complete 10.5 years of extended mission data) not before the end of 2030". The page still describes
DR4 as upcoming on 2 December 2026; that text has not been updated. Zenodo status was read the same day at
https://zenodo.org/api/records/24904470/versions/latest and https://zenodo.org/api/records/25416145/versions/latest.
No data file was fetched.

## 3. QC — what is missing, per footing

**NEW DATA (the row word, both footings).** The missing datum is **D15**: Gaia DR5 (ESA), run through the frozen
builder, the pipeline (sha256 7c884e0e…) and `dr4_outcome_map.py`, with:
- "same anchors (1.1614 / 1.1917) and k = 3" (`PREREG_OPEN_ROWS.md:102`);
- σ_sys(b) recomputed by O12;
- rule EC with RAW2 on D15 (Carl's decision 12-09d).

Earliest date on record: **not before the end of 2030** (`FINAL_CLOSURE…md:1053`; ESA page as above). To pass, D15
must move **γ̂, not only N**:
- γ̂ ≤ 1.1014 / 1.1317 even with σ_fit → 0 at the floor;
- γ̂ ≤ 1.006784 / 1.033759 at DR4's σ_fit (`g15_check.out:103`, `:107`).

If the truth is Newton, the threshold is σ_b ≤ (A − 1)/3 = 0.0538 / 0.0639. That is already met by the alt σ_b on
DR4 and not by the canonical one. The WB1 lane prices it at 14,027 / 5,525 pairs on the DR4 ladder (information,
`deepseek_push/AGENTS_2026_12_21_DR4_SWING/WB1_dr5_screen_band_prereg/RESULT.md:6`).

**CARL'S DECISION.** These are the decision routes, each written as "would need rule change X". All of them come after
the DR4 label (2026-12-02); none is a pass.
- **X1, the 0.020 floor** (`DP3 FROZEN_CRITERIA.md:15`; QW13 "3. **No re-tuning.**", `QW13…/FROZEN_CRITERIA.md:489-491`;
  PREREG §1.5 "no post-hoc shrinking of sigma_sys may be used", `PREREGISTRATION_DR4.md:645-646`). Even striking the
  floor gives **no pass** on either footing: the interval is empty, so a lower σ_b reads SC and then BOTH_EXCLUDED.
  QW10 finds the floor inactive anyway (σ_sys(b) is half the R_chance rung).
- **X2, the anchor** (`DP3 FROZEN_CRITERIA.md:25`; `PREREG_OPEN_ROWS.md:102`). A pass needs A ≥ 1.326233 / 1.329096 at
  the filed σ_b, or ≥ 1.292116 / 1.315441 at the floor (`g15_check.out:104`, `:108`). Both are above the guard 1.23
  (`DP3 FROZEN_CRITERIA.md:26`) and above every recorded anchor object (band tops 1.1814 / 1.2267). On alt the change
  is still not enough: the (e) robustness veto ([B2]) means σ_sys(e) would also have to change.
- **X3, k** (`DP3 FROZEN_CRITERIA.md:26`). No single k works. Separate multiples would need k_LF ≤ 0.38 / 0.60 on the
  law-first row: a sub-1σ "exclusion".
- **X4, the pass words.** Counting UNDECIDED as survival would pass both footings today. It would rewrite PRX1 §2(c)
  (`PREREG_OPEN_ROWS.md:124-125`), ARA3:53, and Carl's own pre-data line "UNDECIDED and NO VERDICT keep their meanings"
  (`OWNER_DECISION_2026-11-15…md:38-39`). Price: a post-hoc loosening made after the DR4 label was known. QW13 says
  "A change is a new dated registration before the data," (`QW13…/FROZEN_CRITERIA.md:491`), and the 12-19 decision
  pack lists it as not legitimate (`deepseek_push/AGENTS_2026_12_19_OWNER_PACK/OWNER_DECISION_PACK.md:621-631`).
- **X5, the sample.** Admitting a sample built from DR4 data would change `PREREG_OPEN_ROWS.md:96-99`,
  `QW13…/FROZEN_CRITERIA.md:513,536` and rule EC (`CARLS_DECISION_2026-12-09d…md:8`). Effect by sample:
  - RAW2 would pass **alt only**; canonical stays UNDECIDED, and the alt label is not robust.
  - Devine's tiers would pass both footings in the illustration, but they are not blind, have no R1–R4, and their law-first shape comes from his estimator.
  - All of these samples were built after the DR4 γ̂ was known.

**PROVEN NO-GO (DR4 in hand only; it does not close D15).** The proof is the midpoint theorem plus the floor plus the
single k: QW10's D2, reproduced here in [B] and [C]. Its premises:
- P1: the filed γ̂ (data, registered pipeline).
- P2: the DP3 label semantics (frozen 2026-11-05, before the data).
- P3: σ_sys(b) = max(0.020, ½ spread) (frozen 2026-11-05).
- P4: the pass cell is LAW_FIRST_EXCLUDED. This is **a decision**: Carl's 11-15 decision before the data, and PRX1
  §2(c) adopted on 12-09.
- P5: the anchors 1.1614 / 1.1917. This is **a decision**, registered in Amendment 10 and the D2 note before the data.

P4 and P5 could be revisited only as the post-hoc moves X4 and X2 above. There is no Lean file; the proof is
two-line algebra checked numerically.

## 4. Is the alt footing closer to a pass, and does it matter?

On the law-first side alone, **yes**:

| measure (alt vs canonical) | alt | canonical |
|---|---|---|
| z_A | +0.598 | +0.380 |
| needed σ_b | 0.0114 | 0.0080 |
| γ̂ move needed at the floor, σ_fit → 0 | 0.53 σ_fit | 0.76 σ_fit |
| z_A for a datum on form B's sealed value (γ − 1 = 8.16e-6) at today's σ_b | +3.351 → LAW_FIRST_EXCLUDED | +2.565 → UNDECIDED |

The last row is the frozen criterion's own asymmetry (QW9 D4), reproduced at `g15_check.out:109`.

**With DR4 in hand it does not matter.** Both footings sit on the empty side of (A + 1)/2, so the distance in σ_b is
one that no σ_b can cross. And alt is nearer the **fail** edge than the pass edge:
- the SC margin is 0.246 σ_b, against 0.814 on canonical;
- robustness (e) already reads SC on alt;
- (e) also vetoes any law-first label on alt ([B2]).

QW12 adds that the alt pass edge sits on Version A content, which the DR4 catalogue disfavours against Version B by
LR(B/A) = 79.26 (48.84 on canonical). Version B reads SCREENED_EXCLUDED (FAIL) on alt
(`QW12_G15_BOTH_READINGS/REPORT.md:27`). That head-to-head carries no gate weight: "4. **No use of the QW12
head-to-head as a DR5 input.**" (`QW13…/FROZEN_CRITERIA.md:493`). So it is information, not a reason to prefer either
footing.

**For D15 it matters in one direction only.** If DR5 lands at Newton with DR4-like precision, alt passes and canonical
does not. If DR5 lands near today's γ̂ with a smaller σ_b, alt fails first.

## 5. The §2 checks

1. **Reproduction.** The filed label and six floats are reproduced exactly per footing by the record's scorer function
   ([A], `outcome_map_dr4.out:6`, `:13`). QW9, QW10 and QW12 are cited, not re-run; their numbers match [A] and [B] at
   QW9 `REPORT.md:20,84,88` and QW10 `REPORT.md:62-63`.
2. **Frozen lines, verbatim.**
   - `DP3 FROZEN_CRITERIA.md:15` "computed as max(0.020,"
   - `:25` "law-first anchor = Arm A floor 1.1614 canonical / 1.1917 alt"
   - `:26` "k = 3."
   - `PREREG_OPEN_ROWS.md:81` "LAW_FIRST_EXCLUDED ("v3s survives", Newton side) if anchor - gamma-hat >= 3 sigma_b;"
   - `:121` "| LAW_FIRST_EXCLUDED (Newton side) | **PASSES**"
   - `:125` "| no D15 (today) | CANNOT BE DECIDED WITH DATA IN HAND"

   All 52 pins are checked at their lines ([H], 52/52).
3. **Admissibility by commit order.** See §1 and [G]. Both checks pass: the pre-data texts precede the fit, and every
   post-release reading follows the label.
4. **Mutations** (`g15_check_MUTATE.out`, exit 1):
   - M1: γ̂ moved past the law-first edge by margin × 1.1, to 0.956183 / 1.006364. The label goes UNDECIDED →
     LAW_FIRST_EXCLUDED on both footings, printed "FLIP: G15 would read PASSES (PRX1 2(c))".
   - M2, canonical: anchor moved to 1.345107. The label flips to LF.
   - M2, alt: anchor moved alone. The label goes to UNDECIDED_ROBUSTNESS, which is the (e) veto. M2b, which also moves
     σ_sys(e) past its SC line, flips to LF.
   - M3: γ̂ planted 0.01 below (A + 1)/2. The interval becomes non-empty, with 667 law-first hits at σ_b ≥ 0.020.
   - M4: a false pin is caught.

## 6. What would flip this row, on which footing, at what price

- **To PASS (either footing):** D15 with a law-first label that survives robustness and rule EC.
  - Price: Gaia DR5, not before the end of 2030.
  - γ̂ must land at or below about 1.10 / 1.13, not only N grow.
  - Alt passes more easily if DR5 reads Newton.
- **To FAIL (either footing):** D15 reading SCREENED_EXCLUDED or BOTH_EXCLUDED. Alt is closer to this edge: at the
  filed γ̂ only 0.246 σ_b separates alt from SC.
- **No decision flips G15 to PASS on DR4 data except a post-hoc loosening.** That means X4 (UNDECIDED counted as
  survival, both footings) or X5 (admit RAW2: alt only; or admit Devine's tiers). Each would change a rule written
  before the data after the data were seen. X1 (the floor) and X3 (k) cannot flip it at all. X2 (the anchor) needs
  A above the guard, and on alt a change to (e) as well.

## Files

- `g15_check.py` — the check; stored inputs only, one process, about 10 s.
- `g15_check.out` — normal run: 26 PASS / 0 FAIL, exit 0.
- `g15_check_MUTATE.out` — `G15_MUTATE=1`: 25 PASS / 7 FAIL, exit 1; the failures are the planted flips.

Not verified here:
- QW12's χ² head-to-head (cited only).
- The O12 ladder recomputation (taken as filed in `sigma_sys_dr4.json`).
- The Devine and Bayraktar conversions to γ (the 12-19 sweep's own `S4_DR4_WB_ARITHMETIC.json`, re-scored only).

Information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
