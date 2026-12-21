# RHOC2 lane G2 — wide binaries in Arm A's band

**G2 — canonical: NO-GO (form B, every admissible reading; premises are Carl's decisions) + NEEDS DECISION (a PASS cell in G2's word table, `PREREG_OPEN_ROWS.md:147,315`, before DR5) + NEEDS DATA (D15 = Gaia DR5, not before end-2030); alt (critical density): the same three words, and the DR4 pre-registration does not let this footing decide (`PREREGISTRATION_DR4.md:149,615`).**

Current card word, unchanged: **FAILS (standing) / WAITS (DR5)** on both footings (`qwen_4_push/AGENTS_2026_12_12/FINAL_CLOSURE_2026_12_12.md:908`; FRZ1 `CLOSURE_SHEET.md:38`).

Criteria: `closure_2026_12_21/RHOC2_all_rows_swing/FROZEN_CRITERIA.md` (read in full, not edited). Inputs: RHOC1 `RESULT.md` row G2 (line 42). Check: `g2_check.py` → `g2_check.out` (35 checks, 0 FAIL, exit 0); `G2_MUTATE=1` → `g2_check_MUTATE.out` (11 FAIL, exit 1). Lean: `G2_TABLE.lean` exit 0 (`G2_TABLE_lean.out`); `G2_TABLE_MUTATE.lean` exit 1 (`G2_TABLE_MUTATE_lean.out`). No download; one web page read (below). Footings never pooled.

## 0. The one thing to know about this row

The lead's question reads G2 through QW11's data-side rule (PASS iff γ̂ is in the band and z_N > 3). That rule gives the **data-decision state**, not the card word. The card word is form B's: G2's line asks the adopted theory for γ in Arm A's band (`ARA3 FROZEN_CRITERIA.md:40`), and form B is Newtonian at binaries (`CLOSURE_SHEET.md:38`; CQ2's seal). So:

- under the adopted table (PRX1 with Carl's decision of 2026-12-09b), **no D15 outcome gives G2 a PASS**. A boost-side label (the data-side "pass") reads FAILS for form B (`PREREG_OPEN_ROWS.md:147`). A Newton-side label reads RETIRED (Carl chose G2-R, `CARLS_DECISION_2026-12-09b_PRX1_ADOPTED.md:12`). Everything else reads FAILS (`:148`);
- G2 and G15 are complementary halves of one fork. **No sample can pass both, under either table on record** (`G2_TABLE.lean`: `adopted_no_joint_pass`, `qw13_no_joint_pass`; QW13 `FROZEN_CRITERIA.md:358-362`). The alt footing's z_N 2.9916 is therefore a near miss on one leg of a test. If that test passed, form B's own binary prediction (G15) would fail.

## 1. QA — admissible readings, per footing

| reading (admissibility) | canonical | alt (critical density) |
|---|---|---|
| R1 ARA3 G2 line, `closure_2026_12_03/ARA3_action_search_all_gates/FROZEN_CRITERIA.md:40` (model-side; the record's adopted reading via FRZ1 `CLOSURE_SHEET.md:38`, "form B as adopted"; calibration `:59` "Form B / v3s passes G1 and fails G2, reading Newtonian.") | form B γ_v − 1 = 1.985e-05 at 20 kAU (CQ2 `SEALED_PREDICTION.md:19`, L* floor; 8.1e-6 at 24 pc, `PREREG_OPEN_ROWS.md:132`) against floor 1.1614: short by 0.161380 → **FAILS** | 1.789e-05 (`:21`) against 1.1917: short by 0.191682 → **FAILS** |
| R2 PRX1 G2 table, `PREREG_OPEN_ROWS.md:140,146-148,314-315` (c80879dc2c, 2026-12-08). Adopted by Carl's decision 2026-12-09b (09bcc0b94f), item 2 = G2-R | today (no D15) **FAILS** (`:148`); over all D15 outcomes {FAILS, RETIRED}, no PASSES | same; PRX1 reads every row per footing (`:8-9`) |
| R3 DR4 pre-registration §1.5 (a553a4a663, 2026-10-15, before the DR4 catalogue f099fe2f8c, 2026-12-02): `:615` "(canonical footing decides; alt footing reported)", `:622` σ_tot, `:624-627` supports rule, band `:1094`. Its own reporting rule gives no verdict word on the arm (`:958-959` "never a single verdict word"). QW11 composes it with G2's line (`QW11 FROZEN_CRITERIA.md:245`) | γ̂ 1.1375 below the floor (z_L −0.463728), z_N +2.667892 → **WAITS** (data-side, not a card word) | γ̂ 1.1575 below the floor (z_L −0.649612), z_N +2.991632 → **WAITS**; and **this footing does not decide** under the pre-registration (`:149` "canonical decides, alt is always reported.") |
| R4 Carl's dated decisions before the DR4 data: 2026-11-15 (2800e5d4ea), `OWNER_DECISION_2026-11-15_DR4_FORM_B_READING.md:34`: form B's DR4 headline is the 11-05 reading (v3s = Newton); a boost counts against form B (`:38`) | gives no G2 PASS | same; the map's C5 ("canonical decides" against one verdict per footing) was left undecided (`:50`) |

**Not admissible, named:**
- QW8_BAND_TOP's BAND-IN (K-AQUAL full field, asymptote 1.177377080 / 1.212800198; 2026-12-13, after the label). It is barred by QW11 `FROZEN_CRITERIA.md:274` and QW13 `FROZEN_CRITERIA.md:483`, and it is SEED-FRAGILE (19/20 each footing).
- RGT2 form B-G (post hoc, at the edge, fails G6).
- QW13's PASS cell (`DECISION_TABLE.md:17`). It is committed before DR5 but no dated decision of Carl's adopts it (`FINAL_CLOSURE:1399`). It also fixes G2-K (`QW13 FROZEN_CRITERIA.md:166`), against Carl's G2-R.
- Any ladder rung used as the decision sample (§2).

**QA answer: no admissible reading passes G2 on either footing.**

## 2. QB — data in hand, per footing (no download)

- **Primary DR4 cell** (`outcome_map_dr4.json`; fit lines `pipeline_dr4.log:126,155`): WAITS on both footings. The record's scorer, imported read-only, gives UNDECIDED on both.
- **Registered strictness-ladder rungs** (`PREREGISTRATION_DR4.md:563-564`: "each run alongside the primary, never substituted for it"; stored in `sigma_sys_dr4.out`, `sigma_sys_dr4_ruwe_info.out`, committed f1e9d9db8d on DR4 day). **Only the alt V1 rung (R_chance < 0.001) meets both legs numerically**: γ̂ 1.2125 ± 0.0575 (`sigma_sys_dr4.out:7`), inside [1.1917, 1.2267], z_N 3.491 at σ_tot (3.562 in the RUWE-info run), label SCREENED_EXCLUDED at the filed σ_sys.
  - Canonical V1 (1.2225) sits above the canonical top.
  - Canonical V2 (3-20 kAU, 1.1675) is in band, but z_N is 2.463.
  - Using alt V1 as a pass would break four rules: the rung would replace the primary (`:563-564`); the alt footing would decide (`:615`); a DR4 sample would be used (`PREREG_OPEN_ROWS.md:98-99`; QW13 `:513,536`); and it would be chosen after its number was seen. A reading chosen that way is never admissible (RHOC2 §1). Even so, under the adopted table a boost-side label reads **FAILS** for form B (`:147`). Information only.
- **The alt z_N leg sits inside the pipeline's run-to-run scatter.** The same 7,416-pair base, re-fitted inside the two stored σ_sys runs, gives γ̂ 1.1525 ± 0.0462 / ± 0.0450, z_N(σ_tot) +3.029 / +3.097, below the alt floor in both. The 0.0084 shortfall is not a stable margin. The band leg fails in every run. The filed primary is the decision number.
- **Other DR4 samples.** None passes G2, and none is a decision sample:
  - DR4CS1 shell (`closure_2026_12_03/DR4CS1_shell_250_500pc/RESULT.md:17-18`): γ̂ 1.0525 / 1.0450, Newton side, its own word UNDECIDED.
  - VET1 / DR4NZ1 mass halves and RUWE thirds: post hoc additions or no verdict weight. The excess sits in the low-mass half, the way companions would act.
  - The two 2026-12-19 Zenodo DR4 results (γ 1.013; 1.054 ± 0.075): external, before DR5, blocked by QW13 `:513,536`, and below both floors.
- **MGL17's two unaudited assumptions** (`muse_glimmer_push/MGL17_fail_survey/RESULT.md:70-75`):
  - (1) Cut 13. Amendment 16(b), filed before DR4, makes the literal 5σ test primary and the orbit-aware bound a variant that is "never substituted" (`PREREGISTRATION_DR4.md:1606`). RAW2 A1 re-ran the frozen chain and matched release day (MGL17 `:68-69,76-78`).
  - (2) The DR4 error model. The pre-registration allows a mechanical swap to the published DR4 per-source errors (`:607-610`).
  - Neither was re-audited here (cut 13 needs the neighbour cones). Either could move only the data-side state. For alt, a pass would need σ_fit ≤ 0.048541 (−0.33 %) **and** γ̂ +0.0342. Neither can create a card PASS, because the adopted table has no PASS cell.

**QB answer: no datum in hand passes G2 under an admissible reading, on either footing.**

## 3. QC — what is missing, per footing (identical on both footings unless stated)

- **PROVEN NO-GO (by table and sealed number).**
  - Proof on record: `PREREG_OPEN_ROWS.lean` (formB on the G2 cases ∈ {CARLS_DECISION, FAILS}, exit 0), resolved by Carl's G2-R; FRZ1.lean (G2 FAILS / FAILS); CQ2's seal.
  - This lane's `G2_TABLE.lean` proves `adopted_no_g2_pass`, `adopted_g2_fails_or_retired`, `adopted_today`, both no-joint-pass theorems, `qw13_g2_pass_forces_g15_fail` and `tables_disagree_newton_side`. The MUTATE twin plants one PASSES cell and fails to compile.
  - Premises. Each is a decision of Carl's and could be revisited:
    - P1: form B as adopted, with the L* screen making binaries Newtonian (11-09 final form B; 11-15 DR4 reading).
    - P2: G2's line is Arm A's band (`ARA3:40`; `PREREG_OPEN_ROWS.md:140` "unchanged").
    - P3: the PRX1 table as adopted 2026-12-09b, with G2-R.
- **CARL'S DECISION**, the routes that could ever give a PASS:
  - **X1: add a PASS cell before DR5.** The cell: SCREENED_EXCLUDED and in band → PASSES. It changes `PREREG_OPEN_ROWS.md:147` and `:315`; the text exists in QW13 `DECISION_TABLE.md:17`, with a draft in `deepseek_push/AGENTS_2026_12_19_OWNER_PACK/OWNER_DECISION_PACK.md:298-337`. It must also settle G2-K (QW13 `:166`) against G2-R (12-09b `:12`). Price:
    - G15 reads FAILS on the same sample, and form B's sealed Newton prediction is excluded. The pass would belong to the band, not to form B.
    - It needs D15 to land band-side with σ_b < (A−1)/3 = 0.053800 / 0.063900.
    - On canonical, no in-band γ̂ passes at the filed σ_b: 1 + 3σ_b = 1.188733 > U 1.1814. That needs σ_b ≤ 0.060467, i.e. σ_fit ≤ 0.044211 at the filed (b).
    - The two bands are disjoint (gap 0.0103), against a footing offset of 0.0200 (Carl's decision pack `:352-356`).
  - **X2: replace form B's binary screen with a healthy in-band screen.** This is the record's own "what would move it", `CLOSURE_SHEET.md:38`. No candidate is on record: FRZ1 §3; QW8_G2_SCREEN 0 of 4,797 members; QW5_G8_SHAPE 0/672; ALT1, `PREREG_OPEN_ROWS.md:133-134`, finds no one-switch screen that passes G2 and G6 together. So this is also a theory gap. Price: G6's fitted L* and G15.
  - **X3: let the model-side BAND-IN count.** It would change QW11 `:274`, QW13 `:483` and `CLOSURE_SHEET.md:38`. It is a reading chosen after its number was seen, so it is never admissible here. It also contradicts form B's own sealed prediction. Information only.
  - **X4: re-word G2's line to "the theory's own prediction against D15".** It would change `PREREG_OPEN_ROWS.md:140` and `ARA3:40`. G2 would then duplicate G15. Noted, not recommended.
- **NEW DATA: D15.** D15 is a wide-binary sample with its selection frozen before its astrometry is read, built from a Gaia release after DR4 (`PREREG_OPEN_ROWS.md:96-99`). ESA Gaia DR5: "not before the end of 2030", read on 2026-12-21 at https://www.cosmos.esa.int/web/gaia/release; DR5 is not released (the record had the same date, `FINAL_CLOSURE:1053`). Under the adopted table, D15 alone can give only FAILS or RETIRED. RETIRED needs γ̂ ≤ A − 3σ_b, which is impossible at the filed central values for any σ_b (QW13 `:503-507`: γ̂ must fall below 1.0807 / 1.09585). D15 can give a PASS only together with X1.

## 4. How far each footing is from the data-side pass (both legs; `g2_check.out` §D)

| footing, error model | band leg (γ̂ must rise) | z_N leg | both legs |
|---|---|---|---|
| canonical, σ_tot 0.051539 (pre-reg) | +0.023900 (z_L −0.463728) | z_N 2.667892: γ̂ ≥ 1.154616 (+0.017116) or σ_fit ≤ 0.041239 | γ̂ ∈ [1.161400, 1.1814]: the band leg binds |
| canonical, σ_b 0.062911 (filed ladder) | +0.023900 | z_N 2.185622: γ̂ ≥ 1.188733 (+0.051233) | **empty** (1.188733 > U 1.1814) |
| alt, σ_tot 0.052647 (pre-reg) | **+0.034200** (z_L −0.649612) | **z_N 2.991632: short by 0.008368 in z = 0.000441 in γ̂**, or σ_fit ≤ 0.048541 (filed 0.0487) | γ̂ ∈ [1.191700, 1.2267]: the band leg binds |
| alt, σ_b 0.057199 (filed ladder) | +0.034200 | z_N 2.753560: γ̂ ≥ 1.171596 (+0.014096) | γ̂ ∈ [1.191700, 1.2267] |

On the critical-density footing the z_N leg is a hair short, and that margin sits inside the pipeline's run-to-run scatter. The band leg is 0.65 σ_tot short, farther than canonical (0.46 σ_tot). Neither leg is a card-word leg.

## 5. §2 checks (a fail is checked as hard as a pass)

1. **Reproduced.** From `outcome_map_dr4.json` (γ̂ 1.1375 / 1.1575, σ_fit 0.0475 / 0.0487):
   - σ_tot 0.051538820 / **0.052646842** and z_L, z_U, z_N equal QW11's results JSON to < 1e-9.
   - The printed values reproduce: `QW11 REPORT.md:36-39` ("**`+2.667892`** | **`+2.991632`**") and `DEPARTURES.md:58`. Alt z_N = 2.9916324178.
   - Filed-ladder σ_b and z_N equal the filed cell to < 1e-12.
   - The record's scorer (`dr4_outcome_map.label`, read-only, no bytecode written) gives UNDECIDED on both footings.
2. **Lines quoted verbatim.** 60 pins checked at file:line by `g2_check.py`, including:
   - `QW11 FROZEN_CRITERIA.md:245` "- **`PASS`** iff **both**: `L <= gamma_hat <= U` **and** `z_N > 3`."
   - `PREREG_OPEN_ROWS.md:148` "| no label, or no D15 (today) | FAILS | SHARED FAIL | |"
   - `:147` "| SCREENED_EXCLUDED or BOTH_EXCLUDED (law's size) | **FAILS** (unchanged) | SHARED FAIL |"
   - `PREREGISTRATION_DR4.md:615` "(canonical footing decides; alt footing reported)"
   - `ARA3 FROZEN_CRITERIA.md:40`
   - `CARLS_DECISION_2026-12-09b_PRX1_ADOPTED.md:12` (G2-R)
3. **Commit order** (`git log --format='%h %ad'`):
   - Before the DR4 catalogue (f099fe2f8c, 2026-12-02 14:46): the DR4 pre-registration a553a4a663 (2026-10-15); Carl's 11-15 decision 2800e5d4ea (2026-11-15); CQ2's seal 95303af61c (2026-11-04).
   - After DR4, before any D15: ARA3's criteria 3b1e61673c (2026-12-02 16:06; it grades the model, not data); PRX1 c80879dc2c (2026-12-08) and its adoption 09bcc0b94f.
   - After DR4: QW8_BAND_TOP d3ba3481ed, QW11 8d50fb8741 and QW13 47d6f89882 (all 2026-12-13).
   - `closure_2026_12_20/DR4_OVERLOOKED_REVIEW_2026-12-20.md` is an uncommitted local file. It is cited as information only.
4. **Planted mutations** (`g2_check.out` §M):
   - M1: the alt z_N leg alone moved past 3 by margin + 10 % (γ̂ 1.157985, z_N 3.000837). The word stays WAITS, because the band leg binds.
   - M2: both alt legs moved (γ̂ 1.195120, z_N 3.706). The data-side word flips WAITS → PASS, but the adopted card word stays FAILS (label SCREENED_EXCLUDED → `:147`).
   - M3: the QW13 cell is planted in the table. The card word flips to PASSES, and G15 reads FAILS on the same sample.
   - M4: canonical moved into the band. It is PASS at σ_tot and WAITS at the filed σ_b.
   - M5: the model γ_v is planted at 1.17. The model-side word flips on canonical.
   - `G2_MUTATE=1` (planted alt γ̂ and a planted PASS cell) is caught: 11 FAIL, exit 1. The Lean MUTATE twin fails at `adopted_no_g2_pass`.

## 6. What would flip this row, on which footing, at what price

1. **Retire, not pass.** D15 Newton-side → RETIRED on that footing (Carl's G2-R, already chosen). Price: DR5, not before end-2030, with γ̂ below 1.0807 / 1.09585. G15 then reads PASSES. The card becomes 16 rows.
2. **Pass, both footings.** X1 adopted before DR5, plus D15 band-side and in band on each footing, with σ_b < 0.0538 / 0.0639 (canonical also needs σ_b ≤ 0.060467). Price: G15 FAILS on the same sample, form B's sealed binary prediction is excluded, and the L* screen is what dies.
3. **Pass by theory.** X2: a healthy in-band screen adopted in place of form B's. No candidate exists; G6 is at risk.
4. **Nothing** on DR4 data, on either footing, under any admissible reading. The alt footing's 2.9916 cannot be promoted: alt does not decide under the DR4 pre-registration, its band leg fails by 0.034, and a boost-side reading counts against form B.

For the lead's synthesis: under every table on record, G2 and G15 cannot both pass on one sample. So 17/17 is out of reach on either footing unless P2 (G2's line) itself is changed.

Information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
