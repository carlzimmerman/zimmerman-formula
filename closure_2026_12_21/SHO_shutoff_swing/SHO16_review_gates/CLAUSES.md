# SHO16 CLAUSES: the 17 gates and their pass clauses, collected before SHO8 was opened

Written before any file of `SHO8_all_gates/` was read. Information only; no gate word moves. Footings never pooled.

Sources, in order of date (short names used below):

| short | file | date |
|---|---|---|
| ARA3 | `closure_2026_12_03/ARA3_action_search_all_gates/FROZEN_CRITERIA.md` (first commit 3b1e61673c) | 2026-12-02 |
| ARA2 | `closure_2026_12_03/ARA2_bare_law_relativistic_action/FROZEN_CRITERIA.md` (rows ARA3 refers to) | 2026-12-02 |
| FBR1 | `closure_2026_12_03/FBR1_form_b_rows_at_p9/FROZEN_CRITERIA.md` (0649e68bee) | 2026-12-03 |
| G8D | `closure_2026_12_04/OWNER_DECISION_2026-12-04_G8_PACKAGE.md` | 2026-12-04 |
| 12-07n | `closure_2026_12_07/OWNER_DECISION_2026-12-07n_G16_NOT_DECIDED_FOR_FORM_B.md` | 2026-12-07 |
| PRX1 | `closure_2026_12_08/PRX1_open_row_preregistration/PREREG_OPEN_ROWS.md` | 2026-12-08 |
| 12-09b | `closure_2026_12_08/CARLS_DECISION_2026-12-09b_PRX1_ADOPTED.md` (adopts PRX1; settles six open points) | 2026-12-09 |
| 12-09d | `closure_2026_12_08/CARLS_DECISION_2026-12-09d_PRX1_A2_ADOPTED_RULE_EC.md` | 2026-12-09 |
| 12-10 | `closure_2026_12_10/CARLS_DECISION_2026-12-10_5P41_READ_AS_FREE.md` | 2026-12-10 |
| QW5 | `qwen_4_push/AGENTS_2026_12_12/QW5_G11A_WITNESS/FROZEN_CRITERIA.md` (8eea034487), a lane file | 2026-12-12 |
| QW11 | `qwen_4_push/AGENTS_2026_12_12/QW11_G0B_ACTION_TERM/FROZEN_CRITERIA.md`, a lane file | 2026-12-12 |
| QW10 | `qwen_4_push/AGENTS_2026_12_12/QW10_HI_ARCHIVE/FROZEN_CRITERIA.md`, a lane file | 2026-12-12 |
| QW13 | `qwen_4_push/AGENTS_2026_12_12/QW13_DR5_PREREG/FROZEN_CRITERIA.md`, a lane file | 2026-12-12/13 |
| A3, A4 | `closure_2026_12_08/PRX1_open_row_preregistration/PRX1_ADDENDUM_A3_*.md`, `_A4_*.md` (signed decisions) | 2026-12-16 |

Two levels of authority matter. ARA3, PRX1 and the dated decisions are gate files: they define rows. QW5, QW10, QW11, QW13 are
lane files, and each says of itself that it adopts nothing and changes no gate word. PRX1:4: "After adoption, a change is a new
dated file, never an edit of this one."

ARA3:33-34 gives the general rule: "A row reading NOT EVALUATED is not a pass. "All gates passed" means every row below reads
PASSES on both footings."

## The gates

Score = the board of 2026-12-18 to 12-21 (11 PASS / 4 FAILS / 2 NOT DECIDED).

| gate | clause, quoted | where | later change | score | what could change the score |
|---|---|---|---|---|---|
| G0 (G0b) | "the action is written and its static weak-field limit is derived, not assumed" | ARA3:38 | see below | FAILS | theory |
| G1 | "\|Q2\| <= 5.2e-27 s^-2 (Park 2026, two sigma) on both footings at g_ext = 1.778e-10 m/s^2" | ARA3:39 | none | PASS | theory |
| G2 | "gamma_v through the frozen estimator [...] inside Arm A's registered band (1.1614-1.1814 canonical, 1.1917-1.2267 alt)" | ARA3:40 | see below | FAILS | theory (ARA3); data (PRX1); clause |
| G3 | "as ARA2 rows S1, S2": PPN below 2.3e-5 and 1e-4; Mars 1.4e-15, Saturn 7.0e-15 m/s^2 | ARA3:41, ARA2:50-51 | none | PASS | theory |
| G4 | "c_T = c within the GW170817 window, derived" | ARA3:42 | none | PASS | theory |
| G5 | "light and matter see one potential, derived" | ARA3:43 | none | PASS | theory |
| G6 | "the record's row [...] recomputed for the family's law, with the record's EFE treatment" | ARA3:44 | PRX1:169, data D6 | PASS | theory, data |
| G7 | "no particle species" | ARA3:45 | none for form B | PASS | theory |
| G8 | "as ARA2 rows H1-H3" | ARA3:46, ARA2:59-61 | G8D: causality by one global time | PASS | theory |
| G9 | "computed for the family's action, within published bounds" | ARA3:47 | none | PASS | theory |
| G10 (G10c) | "the record's own grader for the family's static law, both footings" | ARA3:48 | see below | FAILS | theory, data |
| G11 (G11a) | "the record's KiDS grader for the family's law" | ARA3:49 | see below | FAILS | theory, data |
| G12 | "PASSES iff no row reads EXCLUDED and LFL1 does not prefer the rival" | ARA3:50 | none | PASS | theory |
| G13 (G13a) | "X-COP and Bullet-class rows of the record, for the family's law and content" | ARA3:51 | PRX1:55-56 "PASSES if \|Z\| <= 2 in both cells, else FAILS"; A4 (inputs) | PASS, FRAGILE | theory, data |
| G14 | "the record's CMB rows for the family's content" | ARA3:52 | none | PASS | theory |
| G15 | "the law-first reading's registered words on each footing are those of survival for Arm A ("bare law survives this test")" | ARA3:53 | reversed for form B, see below | NOT DECIDED | data; clause |
| G16 | not in ARA3; added 2026-12-07 after it had been graded | 12-07n | PRX1:276; 12-09b item 3 | NOT DECIDED | theory and data together |

## The six open gates in detail

**G0b.** PRX1:284 "Theory only; no dataset can move it." PRX1:293 "G0b stays FAILS until a lane with criteria frozen first derives
rule 6's charge from the action's". Decision 12-10 records it as "NO-GO (PROVEN)" for form B, "the action cannot deliver rule 6's
charge from its own dynamics in the conserved-charge class". The lane rule QW11:113-115: "the word is **DERIVED** iff a Lean theorem
proves `FluxFun A Rs Rd != FluxFun 0 Rs Rd` with `A` fixed by the action's own data (no free parameter)". All of this is about rule 6
of form B. A theory without rule 6 is graded by ARA3:38.

**G2.** Three versions.
 1. ARA3:40 (12-02): the theory's own prediction lies in the band. No data enter. Records graded this way: RGT2 and MUT1 read G2
    PASSES for screens that predict the band.
 2. PRX1:138-148 (12-08, adopted): "D15 of section 2 (the same sample decides both rows). No other dataset is registered for G2."
    and "G2's own line is unchanged: gamma in Arm A's band. G2 is read from D15's label of section 2." The table is headed
    "G2, form B" and has no PASSES cell. Decision 12-09b item 2 picks G2-R: on a Newton-side label the row leaves the tally.
 3. QW13:322 (lane): "PASS iff L = SCREENED_EXCLUDED and IN". QW13 uses G2-K, against the adopted G2-R. No dated decision adopts it.

**G15.** Two versions, and the passing label changed sides.
 1. ARA3:53 (12-02): passes on the words "bare law survives this test". In the frozen scorer
    `dr4_push_2026_11_05/DP3_release_day/dr4_outcome_map.py` these are the words of SCREENED_EXCLUDED, the boost side.
    `closure_2026_12_03/CLOSING_STATEMENT.md:79` says so in terms.
 2. PRX1:121 (12-08, adopted): column "G15, form B": "LAW_FIRST_EXCLUDED (Newton side) | **PASSES** (form B predicts gamma_v - 1 =
    8.1e-6 at 20 kAU)". SCREENED_EXCLUDED and BOTH_EXCLUDED read FAILS. The reason given is form B's own prediction. The word for a
    theory that predicts the band is not written in PRX1.
 QW13:344 (lane) adds `|z_N| < 2`. Decision 12-09d (rule EC) can withhold either word, never give one.

**G10c.** PRX1:192-193 "at least 12 objects, plus AGC 114905's measured inclination and distance from such data"; PRX1:203 "G10c
PASSES only if both the HUD median and AGC 114905 reach the line" (-0.10 dex). Decision 12-09b item 6: "The G10c minimum count is
amended: FRIDA II's graded objects (i_HI >= 35 deg, FRD1's graded set of 8) count as D10c even though there are fewer than 12."
The lane QW10:166 requires "N >= 12 strict"; that word is not in PRX1. QW10:102 also rejects every FRIDA object as not one of
the 105, which the amendment of three days earlier admits.

**G11a.** Gate clause, PRX1:227-228 (same line as FBR1:43): "PASSES if every radius group lies within 2 sigma and chi^2 p >= 0.01 at CENTRAL in
every R_3 variant", on D11a, a new lensing profile (PRX1:222). A3 (2026-12-16) adds D11a-S: "PASSES if LIP1's word is PASSES in every
variant on both data forms". None of these has a supply condition. The supply condition is condition C2 of the lane QW5:88-93:
"PASS iff `0.90 F <= A` (i.e. `0.505602 <= 0.43822`)". There F is the "fraction of cosmic cold charge in the primary population above
the minimum mass", A = 1 - F, and the amount is a "UNIVERSAL addition" of m times form B's `X M_b`. So it tests one named prescription
(P*) for form B's cold layout. F and A are computed from that layout, not measured. QW11_G11A_READING calls the lane text the
gate's; the gate file adopted before it, and the addendum signed after it, both state another pass line and no supply line.

**G16.** 12-09b item 3: "A blind pass may give PASSES only once an equation of the record fixes the round reading's shape and that shape
is graded blind." So it needs theory (a fixed shape) and new data (D16).

## Which can pass together (own working, before SHO8)

Write g for the measured gamma-hat, s for sigma_b > 0, A for the band floor, U for the top, on one footing.

- QW13-G2 pass: g - 1 >= 3s and A <= g <= U. PRX1-G15 pass: A - g >= 3s. Together A - g >= 3s > 0 contradicts g >= A. The floor
  0.020 on s is in both (same scorer, same sample), but it is not needed: any s > 0 gives the contradiction. Without the band
  condition the scorer still returns a single label (BOTH_EXCLUDED), which fails both.
- Different samples or separations: closed by PRX1:138. DR4 is post hoc for both (PRX1:98-99).
- Original pair (ARA3 G2 and ARA3 G15): SCREENED_EXCLUDED with g in the band satisfies both. Example g = 1.17, s = 0.05 canonical;
  g = 1.21, s = 0.06 alt. The scorer's gate on sigma_sys(b) (0.048 / 0.058) allows these.
- G15 read for the graded theory's own registered prediction (the reason PRX1 prints): the same label gives a band theory PASSES.
- G11a gate clause: satisfiable by data that fit a theory's profile. The lane condition is false by arithmetic for any data.
