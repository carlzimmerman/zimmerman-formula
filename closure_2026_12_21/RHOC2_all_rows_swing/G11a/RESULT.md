# RHOC2 · G11a (KiDS galaxy-galaxy lensing at 0.5-1.1 Mpc)

**G11a — canonical: NEEDS DATA (D11a or D11a-S), plus NEEDS DECISION (which text sets the word); alt (critical density): NEEDS DATA (D11a or D11a-S), plus NEEDS DECISION (same)**

**Card word, unchanged:** FAILS, NO-GO (canonical) / FAILS, NO-GO (alt).

Criteria: `../FROZEN_CRITERIA.md` (394f129e73). Check: `g11a_check.py`. Normal run: 0 FAIL in 48 checks, exit 0
(`g11a_check.out`). `G11A_MUTATE=1`: exit 1. It catches 3 planted faults (`g11a_check_MUTATE.out`).
Nothing here was committed. Nothing outside this folder was written. No data file was downloaded.

## 0. The answer in short

1. **No reading lets the row pass today, on either footing.** The data in hand fail. KiDS-1000 / ISO1 under form
   B as adopted gives χ² 199.1 (canonical) / 195.8 (alt) against 73.68, and the 0.5-1.1 Mpc group is short by
   +0.185 / +0.181 dex. These are Carl's erratum numbers of 2026-12-10. They replace FBR1's +0.142 / +0.139 and
   χ² 319 / 317. No other datum in hand passes: not KLG1, not Li et al. v1 (LIP1), not LSI1, not RAW11's
   jackknife.
2. **The supply NO-GO closes the repair, not the row.** The repair is universally added cold charge in the
   `shells.json` shape. The row itself is decided by data. The row's gate texts carry no supply clause:
   - FBR1 FROZEN_CRITERIA.md:43
   - PRX1 :227-228
   - A3 :33-35
   Carl's decision of 12-16 (A3:41-42) says that D11a or D11a-S sets G11a's word. The NO-GO's own source says
   the same thing (QW11 REPORT:197-200).
3. **The closure record reads it the other way.** FINAL_CLOSURE:1172 and CLOSING_AUDIT:234 treat QW5's C2 as
   the row's clause, and C2 fails by arithmetic whatever the data. No dated decision of Carl's says C2 overrides
   A3. Which text governs is therefore a NEEDS DECISION item. It is a wording item, not a route to a pass.
4. **The alt 0.9 % miss cannot be closed without changing a frozen rule.** Closing it would also move no word:
   - C2's own PASS test is set at m = 0.90 and has no footing. 0.90 F = 0.5056 > A = 0.4382, so it fails on
     both footings.
   - The 0.787286 figure is the **c variant only**. The row's own pass line needs every R_3 variant. The fixed
     shape then needs **m ≥ 0.903110 on alt (1.158× the supply)** and ≥ 0.937992 on canonical (1.202×).
5. **Under A3's table, LIP1's SPLIT reads CANNOT BE DECIDED** (A3:35, A3:50). Li et al. v1 is also excluded as
   the cell's first grade (A3:22), so it sets no word. Even with the exclusion lifted, alt fails one group on each
   data form, so no pass is available on alt.
6. **The relocation reading of MGL13 and MGL19 is not admissible.** It appears in no frozen G11a text, and its
   criteria were committed after the numbers they grade. It would need rule changes X1 to X4 (§6).

## 1. What sets G11a's word: the record's readings, in commit order

| reading | text (file:line) | commit | status | word it gives |
|---|---|---|---|---|
| observational pass line | `closure_2026_12_03/FBR1_form_b_rows_at_p9/FROZEN_CRITERIA.md:43` "A grade passes when every radius group's amplitude A is within 2 sigma of 1 AND the chi^2 p-value is >= 0.01" | 0649e68bee, 12-03 07:12 | frozen gate file | FAILS on KiDS-1000 / ISO1 (χ² 199.1 / 195.8; erratum d45a3cc518) |
| PRX1 §6, D11a | `closure_2026_12_08/PRX1_open_row_preregistration/PREREG_OPEN_ROWS.md:222, 224, 227-228, 240` | c80879dc2c, 12-08 12:57; adopted by Carl's decision 12-09b (09bcc0b94f) | binding | data decide; today "`| no D11a (today) | | FAILS; SHARED FAIL |`" (:240) |
| supply clause C2, UNIVERSAL | `qwen_4_push/AGENTS_2026_12_12/QW5_G11A_WITNESS/FROZEN_CRITERIA.md:86-98, 157-158` | 8eea034487, 12-12 14:50 | a lane's frozen condition, chosen as "the gate's supply text" by QW11's own R2 rule (QW11 REPORT, f4e8d22aca, 12-13) | NO-GO, footing-free (C2) and per footing (K1) |
| table reading | `QW5_DONOR/FROZEN_CRITERIA.md` C6 | f7c244ed63, 12-12 15:12 | later; information only (QW11 R3) | aggregate PASS, spatially NO-GO |
| G11A-V2, authorised once by Carl (QW17 §0) | `QW17_ONE_SHOT/FROZEN_CRITERIA.md:21-22, 121-128` | d5b8a17aa7, 12-13 | run; **G11A-V2 FAIL** (1 of 4 conjuncts); spent | the word is unchanged (:247-248) |
| A3, D11a-S | `PRX1_ADDENDUM_A3_G11A_SPECTROSCOPIC_CELL.md:22, 33-35, 41-42` | 6d0c36c56c, 12-16 12:39 (Carl's decision, same commit) | binding; the latest dated decision on G11a | data decide: "If only one of D11a and D11a-S exists, it sets G11a's" word (:41) |
| closure record | `FINAL_CLOSURE_2026_12_12.md:35, 1172`; `CLOSING_AUDIT_6rows.md:234` "None can move it under the frozen text" | §52; e4dbf1e9f1 (12-18) | the record's adopted closing reading | NO-GO; "(G0b and G11a closed by their frozen rules;" (:1172) |

The last row and the A3 row conflict. QW11, the lane that named the NO-GO, says at REPORT:197-200:
"It does **not** change G11a's observational word." It also says the supply NO-GO "is a feasibility obstruction on
top of that data word". SHO16 (9c2539ee3b, today) reads the source the same way: "None of these has a supply
condition." (CLAUSES.md:88).

## 2. QA: is a pass admissible now?

**Canonical: no.**
- Every admissible text either fails on the data in hand or waits for data that does not yet exist:
  - FBR1:43 on ISO1: FAILS.
  - PRX1 :240 "no D11a (today)": FAILS.
  - A3: no qualifying D11a-S exists (G11A2-NONE-FOUND); Li v1 is excluded (A3:22).
  - C2: FAIL by arithmetic.
  - V2: FAIL.
- The table reading is later and information only. Its own demand is spatially NO-GO: 56/64 catalogs at
  z = 0.3, 64/64 at z = 0, min-cut 952.36 / 7000.34 Mpc³ (QW6, footing-free).

**Alt (critical density): no.**
- Every result above holds on alt too. The supply ceiling and the spatial cut are footing-free.
- On alt the fixed shape misses the ceiling by 1.0093× on the c variant and by **1.1578× on every variant**
  (§5).
- LIP1 on alt is SPLIT, which maps to CANNOT BE DECIDED under A3 (§3).

## 3. QB: does a datum in hand pass? No, on either footing

| datum in hand | canonical | alt | admissible as the decider? |
|---|---|---|---|
| KiDS-1000 B21 / ISO1, W1 CENTRAL (the gate's datum) | χ² 199.1; G1M +0.185 dex | χ² 195.8; G1M +0.181 dex | yes; FAILS (erratum `CARLS_DECISION_2026-12-10_FRZ1_G11A_ERRATUM.md:23-24`) |
| KLG1, the record's own stack of the public KiDS-Legacy shear | FAILS (G100 +2.14σ, G1M +2.41σ), FRAGILE | FAILS: G1M 1.209 ± 0.090, **+2.32σ** (`KLG1 RESULT.md:33`), FRAGILE | no: D11a must be "Produced by those survey teams." (PRX1:224) |
| Li et al. v1 (LIP1) | SPLIT: D-ABS G200 +2.919σ; D-SHAPE G300 −3.503σ, G3M −2.152σ | SPLIT: D-ABS G200 **+2.139σ**; D-SHAPE G300 **−2.779σ** | no: excluded as the first grade (A3:22; Carl's decision 12-16, line 10) |
| LSI1 (DESI × KiDS-Legacy) | NOT EVALUABLE (K3) | NOT EVALUABLE | — |
| RAW11 jackknife reading (GPC1) | G1M +0.113 (2.9σ) | G1M +0.131 (3.3σ) | no: not the gate's covariance; a departure only Carl can authorize (GPC1 RESULT:1-34). It fails the group test anyway |

**LIP1 under A3's own table (question 1).**
- A3 (b'): "- **PASSES** if LIP1's word is PASSES in every variant on both data forms;" (:33) and "- **CANNOT BE
  DECIDED** otherwise, SPLIT included." (:35).
- A3 prints the same mapping for this very dataset at :48-50, ending "CANNOT BE DECIDED."
- The script recomputes LIP1's word from `lip1.json` under LIP1's frozen rule (LIP1 FROZEN_CRITERIA.md:50-51):
  SPLIT on both footings. Variants m and p are also SPLIT, so A3 (b') gives **CANNOT BE DECIDED** on both
  (`g11a_check.out:84-87`).

**Is a pass available on alt from Li v1?** No, not even after rule changes.
- Lifting the exclusion would change A3:22 and Carl's decision of 12-16. Even then the word is CANNOT BE
  DECIDED.
- Grading D-ABS alone would change A3:33. D-ABS still fails 0.15-0.25 Mpc on alt by 0.139σ beyond the line.
- So a pass would need a third, post hoc change that drops that group. LIP1's D_l² weighting variant reads FAILS
  on both footings.

## 4. QC: what is missing, per footing

**Both footings (the word is the same; only the margins differ):**

**NEEDS DATA.** Either datum would decide the row under an admissible reading.
- **D11a (PRX1:222-224):** "A raw excess-surface-density profile, 0.08-2.7 Mpc, for isolated lenses binned as
  KRR1's", from KiDS-Legacy or Euclid, produced by those survey teams.
- **D11a-S (A3:13-20):** a new stacked ΔΣ around spectroscopically isolated centrals, published with its data
  and covariance, not Li v1.
- **Public status: neither exists.**
  - G11A2 (a74a6bc580, 2026-12-20; 17 arXiv queries, 11 web queries) reads G11A2-NONE-FOUND. Its log finds no
    KiDS-Legacy or Euclid isolated-lens ESD paper. The one candidate in progress (DESI Y1 BGS × HSC Y3, a
    conference abstract) has no covariance and no data, and no date is on record.
  - This lane's own check, on 2026-12-21, was one web search (no file fetched). The query was
    "KiDS-Legacy galaxy-galaxy lensing isolated galaxies excess surface density radial acceleration relation".
    It returned only the KiDS-1000 lensing RAR (https://arxiv.org/abs/2106.11677) and the KiDS DR4 follow-up
    (https://arxiv.org/abs/2406.09685). It found no KiDS-Legacy or Euclid isolated-lens profile.
  - The earliest date on record for either datum is none.
- **What the previews suggest (information):**
  - KLG1 (photo-z isolation on KiDS-Legacy) already fails the 0.5-1.1 Mpc group on alt at +2.32σ, so a
    photometric D11a leans FAIL.
  - D11a-S needs both D-ABS and D-SHAPE to pass. On Li v1 the shape test failed on both footings.

**NEEDS DECISION (wording; not a route to a pass).** Carl's dated choice of which text sets G11a's word once
D11a or D11a-S lands:
- **Option A:** A3 (c'), `PRX1_ADDENDUM_A3_G11A_SPECTROSCOPIC_CELL.md:41-42`, together with PRX1 §6 (c) and
  :240. Under this text the data decide.
- **Option B:** QW5's C2, `QW5_G11A_WITNESS/FROZEN_CRITERIA.md:92-98`, as read by FINAL_CLOSURE:1172 and
  CLOSING_AUDIT:234. Under this text no datum can move the row.

As the record stands, A3 is the later dated decision of Carl's, and C2's own lane states that it changes no gate
word (QW5:218).

**PROVEN NO-GO, scoped to the repair route on the data in hand.** The proof is QW11 §4a, with QW6 Test 2 for the
table demand. It is reproduced here in §5. Premises, with any that are themselves decisions marked:
- (P1) The repair is extra cold charge added on top of form B's counted-once layout. This rests on rule 5,
  `FORM_B_SIX_RULES.md:26`, Carl's adopted form. There is "no extra reservoir and no second copy of any exterior
  mass" (QW5 §9).
- (P2) The addition is UNIVERSAL (QW5:95). This is a lane's frozen reading, made binding on the row only by
  QW11's R2 rule. *A decision-type premise.*
- (P3) F and A come from FDP1's population accounting at z = 0.3 (QW5:88). They are computed from form B's
  layout, not measured. LENSING.md:60: another mass function "requires a new calculation".
- (P4) The demand comes from the fixed `shells.json` shape. That shape was an exploratory fit made "after seeing
  D1" (LENSING.md:30). *A post hoc input.*
- (P5) m_pass is the c variant only (QW5:158).
- (P6) The χ² line is 73.68263852; the record's m_min uses the relaxed 73.683 (LENSING.md:53).

The NO-GO does not reach form B as adopted on new data: A3 (b') grades `lip1.py` unchanged, with no shells.

## 5. The 0.9 % on alt (question 2)

**Reproduced from stored outputs.**
- **Ceiling.** A/F = 0.7800433013263706 from `fdp1.json`, at z = 0.3 (`g11a_check.out:9`). F and A are
  identical in the canonical and alt rows.
- **m_min, record values.** 0.836789 (canonical) / 0.787286 (alt). They are the lower roots of the stored c
  variant χ² polynomials (`astra_63_push/variants.json`) at the **relaxed** line 73.683.
- **m_min, exact line.** At 73.68263852 the roots are 0.836799 / 0.787294. Precision note: +1e-5; no word moves.
- **Ratios.** 1.07275× / 1.00928×, or 1.00930× at the exact line. Alt shortfall: +0.007243.
- **Independent re-grade.** The script re-graded from the raw B21 Fig-3 files (KRR1's reading) and the stored
  shell responses (`muse_glimmer_push/MGL3_g11a_shape_lp/resp/`):
  - base χ² 199.111759 / 195.826654, matching the stored values;
  - χ² polynomials to ≤ 3e-15 relative;
  - five-group z to ≤ 2e-14;
  - pass flags at m = 0.9 and 1.0 identical (`g11a_check.out:47-54`).

**Which inputs set m_min:**
- the fixed shape `shells.json` (post hoc, LENSING.md:30);
- X ≈ 59.5 at the frozen node;
- the CENTRAL corrections: a1 = W1 neighbours (counted once), c_F 0.013, EMR1 +0.095 / early +0.15;
- B21's data vector and covariance;
- R_3 variant c;
- the χ² line;
- the footing's a0.

The ceiling is set by F(z = 0.3) (FDP1).

**Does any registered admissible range already span the 0.9 %? No.**

| input | registered range (commit before the data) | effect on alt m_min | spans 0.9 %? | admissible as a pass? |
|---|---|---|---|---|
| host contamination c_F | 0.005-0.024 (KRR1 FROZEN_CRITERIA.md:42, 7261248f38, 11-29, before LENSING 24b957ae51) | 0.789398 / 0.787294 / **0.785481** → 1.01199× / 1.00930× / 1.00697× (`g11a_check.out:69-71`) | no: it closes 0.25 of the 0.93 points | no: its ends are the FAVOURABLE corner, and "Else the FAVOURABLE corner passes -> NOT DECIDED" (FBR1:41) |
| EMR1 IMF shift 0 to +0.24, two-halo (a2) | KRR1:36-49 | not computed (no stored responses) | unknown | no: FAVOURABLE → NOT DECIDED at best |
| R_3 variant | c, m, p, **all required** (PRX1:227-228; LENSING.md:66; QW17:124) | every variant: **0.903110** (set by variant m), interval [0.903110, ≈1.0053]; full grade including groups (`g11a_check.out:56`) | it moves the wrong way: **1.15777×** | — |
| redshift of F | none: frozen "at z = 0.3" (QW5:88); LENSING.md:57 | ceiling at the stack's z_eff 0.305597 = 0.78565807; alt c variant still 1.00208× over; alt needs z ≥ 0.3072 (c variant) or z ≥ 0.4151 (every variant) (`g11a_check.out:75-81`) | no | no: a change of QW5:88, after the data |
| shape | none: m_pass pinned to the fixed shape (QW5:158) | free shapes, MGL3 (information): no nonnegative shape passes alt's m variant at row sum 0.8 (χ²-only minimum 75.598239, lower bound 75.598224 > 73.6826; MGL3 RESULT.md:46-56), so alt needs > 0.8 / 0.78004 = 1.0256× for **any** shape | no | no: QW5:158 change, post hoc |

**Plainly: the alt 0.9 % is not closable without changing a frozen rule, and closing it would move nothing.**
- C2's PASS test at m = 0.90 has no footing: 0.90 F = 0.505606 (0.505602 with the frozen text's rounding)
  against A = 0.438216, a demand of 1.1538×. It fails on both footings (`g11a_check.out:32-34`).
- The row's own every-variant line needs 1.158× on alt with the fixed shape, and more than 1.026× with any
  shape.
- The shells are a repair. They are not form B as adopted, which fails the gate's datum at χ² 195.8 on alt.

The record's "1.0093×" (QW11 REPORT:28; RHOC1 G11a row) is correct as the frozen K1 number. It is the c variant
only (QW5:158), so it understates what the row's own pass line requires. This is a scope note; no word changes.

## 6. The relocation reading, MGL13 / MGL19 (question 1)

**Not in the frozen text.**
- The script searched QW5_G11A_WITNESS's criteria, FBR1's criteria, PRX1 §6 (:215-243) and A3 for "relocat",
  "f_min", "neighbour fraction" and "interpolation fraction". There are no hits (`g11a_check.out:119-122`).

**Committed after the numbers it grades:**
- MGL13's criteria: 805cfb56db, 12-21 05:37. That is after LENSING.md (24b957ae51, 12-11) and QW5 (8eea034487,
  12-12).
- MGL19's criteria: 49364129fa, 12-21 13:28. That is after MGL13's result (c63a5de5f9, 08:11), so f_min was
  already seen (`g11a_check.out:108-110`).
- These are another session's lanes: information only.

**What MGL19's alt pass rests on.** "**Primary (signed S): BASE-RELOCATION-PASSES alt, class (A) only" (MGL19
RESULT.md:3), with f_min in [0.09375, 0.109375]. It rests on:
- (i) free nonnegative shell shapes. The fixed shape (class C) and monotone density (class B) fail on both
  footings.
- (ii) the alt shell cap set at the z_eff ceiling 0.78565807, while canonical uses 0.7800433 (MGL19
  FROZEN_CRITERIA.md:33-35). The ceiling has no footing, so this asymmetry is itself a departure from QW5:88.
- (iii) moving part of each inside-r_ta neighbour's cold share off the lens's own counted-once halo.
- (iv) the repair shells added on top of form B, graded on the KiDS-1000 datum in hand.

**It would need rule changes:**
- **X1 (the layout):** `closure_2026_11_29/FORM6_form_b_six_rules_adopted/FORM_B_SIX_RULES.md:26-30` (rules 5-6).
  PRX1:242 says "**(d) Does not change.** G11b, G11c, rule 6's layout, P9, and the record's EMR1 / ISO1
  corrections."
- **X2 (the shape):** `QW5_G11A_WITNESS/FROZEN_CRITERIA.md:91-92, 158`, the fixed `shells.json` shape.
- **X3 (the ceiling's redshift):** QW5:88, "at `z = 0.3`".
- **X4 (form B as graded):** PRX1:226, "`fbr1_g11a.py` (form B) ... unchanged except the ESD". The shells are a
  new term of the theory.

Even with all four, it would give a repair-route pass on alt only. Form B as adopted would still read FAILS on
the gate's datum. muse_glimmer's own synthesis states this too: "Even success only demotes "FAILS, NO-GO" to plain
"FAILS"" (FINAL_SYNTHESIS.md:110).

## 7. §2 checks

1. **Reproduced.**
   - A/F, both c-variant m_min, the every-variant m_min and C2's arithmetic come from stored outputs.
   - The independent re-grade from raw B21 plus stored responses matches the record to ≤ 3e-15 (χ²) and ≤ 2e-14
     (group z).
   - LIP1's word is recomputed from `lip1.json`.
   - The values are printed beside the record's in `g11a_check.out`.
2. **Frozen lines quoted verbatim.** 51 excerpts are checked at file:line (Q0, 51/51 found), including:
   - QW5:86 "**C2 — the supply inequality at m = 0.90.**";
   - QW5:93 "`0.90 F <= A` (i.e. `0.505602 <= 0.43822`)";
   - QW5:95 "The frozen reading is a UNIVERSAL addition (P1 applies the same table to every";
   - QW5:158 "`m_pass` taken from the record (`0.836789 / 0.787286`, fixed shape)";
   - FBR1:43 (quoted in §1);
   - PRX1:227 "its covariance and the lens catalogue; CENTRAL corner graded; R_3 variants c, m, p. PASSES if
     every radius group lies";
   - PRX1:228 "within 2 sigma and chi^2 p >= 0.01 at CENTRAL in every R_3 variant";
   - A3:22, A3:33, A3:35, A3:41;
   - LENSING.md:53 "Even relaxing the line to 73.683 requires m ≥ 0.836789 / 0.787286 on this **fixed shape**.";
   - LENSING.md:66 "Require all five groups inside ±2 and p ≥ 0.01 separately per variant and footing."
3. **Admissibility by commit order** (S10, 9 orderings, all hold):
   - KRR1's c_F bracket (11-29) comes before LENSING's m_min (12-11).
   - PRX1 (12-08 12:57) comes before KLG1 (12-08 18:20), so KLG1 was registrable but fails PRX1:224's provenance.
   - LIP1's result (12:32) comes before A3 (12:39), hence Li v1 is excluded.
   - QW11 (12-13) comes before A3 (12-16), so A3 is the later dated decision.
   - QW5 (14:50) comes before QW5_DONOR (15:12).
   - MGL13 and MGL19 come after the data they grade.
4. **Planted mutations flip the words and are caught** (`g11a_check_MUTATE.out`, exit 1):
   - M1: ceiling moved past alt's c-variant m_min by the margin plus 10 %, to 0.788019. Alt's K1 flips to
     WITHIN CEILING (:32), but alt's every-variant word stays OVER CEILING (:61).
   - M2: ceiling moved past alt's every-variant m_min by the margin plus 10 %, to 0.915417. That word flips (:63).
   - M3: the pinned QW5:95 excerpt is changed to "TABLE". It is caught (:5).
   - 3 checks FAIL (:130).
   - Python 3.13 / numpy 1.26.4 on this machine raises spurious floating-point flags inside matmul, even for a
     random matrix. They are silenced inside `grade()`, and every result is checked finite.

## 8. What would flip this row, on which footing, at what price

| route | footing | price | would it give PASS? |
|---|---|---|---|
| D11a or D11a-S lands and form B as adopted passes every R_3 variant (D11a-S: both data forms, every variant) | each footing separately | **new data** (survey teams; none public, no date on record) + Carl's wording choice of A3 (c') over C2 (§4) | yes, under A3 (c') / PRX1 §6 (c): PASSES; like for like by LCDM's result |
| Li v1 graded as D11a-S | either | rule changes at A3:22 (with the 12-16 decision), A3:33, and dropping 0.15-0.25 Mpc; post hoc | no: CANNOT BE DECIDED as written; D-ABS still fails G200 on alt (+2.139σ) |
| KLG1 as D11a | either | rule change at PRX1:224 (provenance) | no: alt G1M +2.32σ, canonical two groups out |
| repair: universal shells | either | adopt a new term (PRX1:242, :226); C2 fails footing-free; every-variant 1.158× alt / 1.202× canonical (χ² bound) | no |
| repair at the table reading (V2) | either | spent (QW17, G11A-V2 FAIL): V2-B 56/64, 64/64 and V2-C no measured donor are not lensing data | no; a third re-registration would move a bar (CLOSING_AUDIT:258-260) |
| relocation (MGL13/MGL19) | alt only (free shapes) | X1-X4 (§6), post hoc | no: form B as adopted still FAILS the gate's datum |

## 9. Notes for the record (no word moves)

- **Erratum supersedes FBR1's numbers.** RHOC2's task text and PRX1:217-218 cite FBR1:104-105 (+0.142 / +0.139;
  χ² 319 / 317). Carl's erratum of 12-10 replaces them with ISO1's +0.185 / +0.181 and χ² 199.1 / 195.8
  (`CARLS_DECISION_2026-12-10_FRZ1_G11A_ERRATUM.md:23-24`).
- **The record's m_min uses the relaxed line.** The record's 0.836789 / 0.787286 are roots at the relaxed line
  73.683. At the frozen 73.68263852 they are 0.836799 / 0.787294.
- **The K1 ratio is the c variant only.** RHOC1's "alt needs 1.0093× the supply" is the frozen K1 (c-variant)
  ratio. Every variant on the fixed shape gives 1.158× (alt) and ≥ 1.202× (canonical).
- **MGL19's ceilings differ by footing.** MGL19 and MGL9 use a footing-dependent ceiling (canonical z = 0.3,
  alt z_eff). A/F has no footing.

## 10. Not verified

- **Canonical every-variant m_min.** It is graded on χ² only (0.937992, variant p). No canonical m or p responses
  are stored, so the group tests there were not re-run. MGL14 (information) prints 0.938 for it.
- **EMR1 IMF and two-halo (a2) ends.** Their effect on m_min was not computed (no stored responses). They could
  give at most NOT DECIDED (FBR1:41).
- **D11a's public status.** It was checked with one web search plus G11A2's record search. No archive was queried
  for unpublished survey products.

## Files

- `g11a_check.py`: the check script. It reads stored files only; read-only git log; no network.
- `g11a_check.out`: normal run, exit 0, 0 FAIL.
- `g11a_check_MUTATE.out`: `G11A_MUTATE=1`, exit 1, three faults caught.

Information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
