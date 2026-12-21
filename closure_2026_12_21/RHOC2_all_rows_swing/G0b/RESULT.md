G0b — canonical: NO-GO + NEEDS DECISION (QW11 word rule and D_3 target, changed together); alt (critical density): NO-GO + NEEDS DECISION (the same two rules)

# RHOC2 lane G0b: can the halo's cold dark energy amount pass, on either footing?

2026-12-21. Criteria: `../FROZEN_CRITERIA.md` (394f129e73), read in full, not edited. Stage 1 pins:
`closure_2026_12_21/RHOC1_critical_density_regrade/RESULT.md:40`. Footings: canonical a₀ = 9.360324825e-11 m/s²;
alt a₀ = 1.131203541e-10 m/s² = ½ c √(G ρ_crit) at H₀ = 67.4. They are never pooled. Read-only lane: no download,
no web page read (the record names no external datum for this row, so there was no public status to check), no
model re-run, no Lean build. Check: `g0b_check.py` gives 0 FAIL, exit 0 (`g0b_check.out`, 107 PASS lines).
`G0B_MUTATE=1` gives 5 FAIL, exit 1 (`g0b_check_MUTATE.out`). It catches the planted pin D_bar 0.25495 and the
planted rule input "A fixed by the action's own data".

**Plain answer.** G0b cannot pass on either footing unless a frozen rule changes. The letter needs two things: an
amplitude fixed by the action's own data, and a delivery of D_3 ≥ 1. The first is closed by theorems on record. The
second fails by 39.2× on canonical and 42.7× on alt. No datum can move the row (PRX1 §8). The only route on record is
a decision of Carl's that changes two frozen rules in one act. Even then the PASS is true by construction: its margin
is exactly 0.

## 1. Card word (unchanged)

**FAILS, POSTULATED / FAILS, POSTULATED.** Sources: RHOC1 `RESULT.md:40`, `README.md:25`, and `FINAL_CLOSURE_2026_12_12.md`
§50–§52. Printed beside it is Carl's decision of 2026-12-10, which records G0b as "**NO-GO (PROVEN)**", "on the letter,
FAILS / FAILS" (`closure_2026_12_10/CARLS_DECISION_2026-12-10_5P41_READ_AS_FREE.md:24-25`). Both words are fails. The
board has printed FAILS — POSTULATED since `FINAL_CLOSURE` §42 (2026-12-13). Nothing here moves either word.

## 2. The frozen texts that govern the row (with commit order)

| text | file:line (exact excerpt) | first commit |
|---|---|---|
| G0, the parent | `closure_2026_12_03/ARA3_action_search_all_gates/FROZEN_CRITERIA.md:38` "the action is written and its static weak-field limit is derived, not assumed" | 3b1e61673c 2026-12-02 |
| G0b, the letter | `closure_2026_12_08/FRZ1_record_freeze/CLOSURE_SHEET.md:36` "rule 6's charge derived from the action's own clock flow (now 1-7 % of it)" | e2ea58155d 2026-12-08 |
| PRX1 §8 | `closure_2026_12_08/PRX1_open_row_preregistration/PREREG_OPEN_ROWS.md:284` "Theory only; no dataset can move it."; `:293-294` "G0b stays FAILS until a lane with criteria frozen first derives rule 6's charge from the action's own clock flow … then Carl decides the word. No data row." | c80879dc2c 2026-12-08 |
| Carl's decision | `CARLS_DECISION_2026-12-10_5P41_READ_AS_FREE.md:23` reads 5.41 as "a free initial condition of the theory"; `:24-25` NO-GO (PROVEN), "on the letter, FAILS / FAILS" | 481a170ed3 2026-12-10, after ZBS2 (c291526267) |
| target | `qwen_4_push/AGENTS_2026_12_11/QW4_G0B_FLUX/FROZEN_CRITERIA.md:89` "Threshold `D_3 >= 1`. PASS iff the benchmark cell reaches it"; the charitable K6 at `:91-94` is marked "(Not the frozen target; …)" | 15d0440683 2026-12-11, before its result 165fc5740f |
| target, phase statistic | `qwen_4_push/AGENTS_2026_12_12/QW5_G0B_PHASE/FROZEN_CRITERIA.md:229` "`D_bar >= 1` on each footing separately"; `:233-236` charitable reading "printed beside; not the target … not as evidence" | 4fd218f7f0 2026-12-12, before its numbers 156e40edbf |
| word rule | `qwen_4_push/AGENTS_2026_12_12/QW11_G0B_ACTION_TERM/FROZEN_CRITERIA.md:113-116` "**The frozen rule (mechanical, no discretion):** the word is **DERIVED** iff a Lean theorem proves `FluxFun A Rs Rd != FluxFun 0 Rs Rd` with `A` fixed by the action's own data (no free parameter); otherwise **POSTULATED** …"; `:164-166` → "**POSTULATED (G0b stays FAIL as frozen)**" | aa0b6a9c03 2026-12-13, before its result 3c4e3935e2 |
| the postulate | `qwen_4_push/AGENTS_2026_12_12/QW17_ONE_SHOT/FROZEN_CRITERIA.md:61` "A postulate is not action data"; `:82` "**G0b's gate word does NOT move** under its own frozen criterion"; `:86-87` "…which a measured `A` can kill;" | d5b8a17aa7 2026-12-13 |
| Carl's standing rule | `qwen_4_push/instructions_from_claude/07_NO_DECISION_DRAFTS_DATA_DECIDES.md:3` "Carl is never asked to accept or reject a postulate, a candidate or a gate reading." | 5c980f4410 2026-12-13 |

PRX1 §8 leaves the word to Carl. QW11's later text makes the rule mechanical. The record flags the conflict
(`deepseek_push/AGENTS_2026_12_19_OWNER_PACK/OWNER_DECISION_PACK.md:804`, I31). Under either text the precondition is
unmet: no lane has derived the charge from the action's own clock flow.

## 3. QA — is there an admissible reading under which G0b passes?

**Canonical: no. Alt: no.** Every candidate on record was checked:

| reading | admissible? | canonical | alt | result |
|---|---|---|---|---|
| frozen target, phase average at the fold surface (QW5_G0B_PHASE) | yes (frozen, before the numbers) | D_bar 0.025495, 39.223× short | 0.023443, 42.656× short | fails |
| frozen target, R_3 benchmark (QW4 K5) | yes | D_3 0.085697 (11.669× short) | 0.077701 (12.870× short) | fails |
| other delivery records: ZBS2 S-seed (`ZBS2…/RESULT.md:47`); TFD3 median and max (`TFD3…/README.md:3`) | numbers on record | 0.0095–0.0681; 16.5 % (max 24.3 %) | 0.0086–0.0616; 15.1 % (max 22.1 %) | all below 1 |
| charitable K6 at R_3 (QW4 `:91-94`; the same formula the 12-19 decision pack drafts) | written, but "Not the frozen target" | line 0.39676; the flow gives 0.08570, 4.630× short | line 0.45352; the flow gives 0.07770, 5.837× short | not a pass reading, and it fails anyway |
| charitable reading at the fold (QW5_G0B_PHASE `:233-236`) | written, "not the target … not as evidence" | required −4.148364: met by any delivery | required −3.476384 | vacuous, not evidence |
| PRX1 §8, "then Carl decides the word" | yes | precondition unmet | unmet | no route |
| Carl's 2026-12-10 decision (5.41 free) | yes, a dated decision | records NO-GO, letter FAILS; it does not cover the amount inside R_3 (SHO17 §4) | same | fails |
| QW17 POSTULATE-DECLARED (P = τ*) | yes, the one authorised postulate | its own frozen text: "G0b's gate word does NOT move" | same | fails |
| single phases and pins (z = 0.3 phase; pericentre pin 0.443054 / 0.444610; 2 of 1521 outputs ≥ 1 on canonical, 0 on alt) | no: QW5_G0B_PHASE turned pins down as statistics ("a pin can be made to read …", `REPORT.md:43`) | — | — | not admissible |

**The deciding fact is the rule, not the size of the delivery.** Under QW11 `:113-116` the word is POSTULATED for
every delivery value while A is not fixed by the action's own data. Mutation M1 below moves D_bar past 1 by
margin + 10 %. The delivery clause flips, but the row word stays FAILS, POSTULATED on both footings.

## 4. QB — a datum in hand that measures A?

**Canonical: none. Alt: none.**

- **The record names no observation.** "A measured A" appears in five places, none of which gives an observation,
  a producer or a date: `qwen_4_push/closure_plan_2026_12_14/STEPS.md:36`, the flagship
  `kappa_half_flagship_2026.tex:1014, 1262-1263, 1421`, and `README.md:129-130`.
- **A is an internal quantity.** A = Q_req/τ* is an exchange rate at the formation surface, in M_b per dimensionless
  τ unit. The τ unit is √(r_M/a₀) (`QW14_CLOCK_PERIOD/REPORT.md:24`). No survey catalogues it.
- **The one "measured" input is already in hand and already ruled out.** QW14 §8 (`:347`) calls τ* the measured
  input: a simulated fold time, 2.720 % / 2.721 %. It is already used: A = 0.01692958116 / 0.01853029632, reproduced
  inside QW17's P7 bracket. QW14 (W2/W3) and QW17 P8 already show it is not action data.
- **The in-hand delivery numbers measure something else.** D_bar, D_3, ZBS2, TFD3 and SHO17's E5/E8 all measure the
  frozen flow. Its flux at a material surface is exactly zero (`QW11_G0B_ACTION_TERM/REPORT.md:14`). None of them
  measures the amplitude of the added term. No run on record includes S_Σ.
- **Even a measured A would not pass the row under the frozen text.** PRX1 `:284` says "no dataset can move it". QW11
  requires action data. QW17 `:86-87` says a measured A "can kill" the postulate. P_DON's falsifier works the same
  way: it is "a measured outer population" (`QW11…/REPORT.md:296-297`).

## 5. QC — what is missing (the same on both footings)

**NEW DATA:** not applicable. Under the frozen text no datum decides the row (PRX1 `:284`). A measured A or a
measured donor depletion could only falsify P_EX or P_DON.

**CARL'S DECISION: two frozen rules, changed in one act.** The drafted wording is in the 12-19 decision pack §2.1(e)
(`OWNER_DECISION_PACK.md:211-236`). It is unsigned and not a decision. It matches `FINAL_CLOSURE` §6's priced move
(`:91`, "G0b target re-read … 1 clause + the term").
- **X1** amends QW11 `FROZEN_CRITERIA.md:113-116` so that the declared postulate counts as the action's own data
  fixing A. This reverses the physical reading of `QW17.postulate_not_action_data` (QW17 `:61`, `:82`).
- **X2** replaces the target QW4 `FROZEN_CRITERIA.md:89` (and QW5_G0B_PHASE `:229`) by the K6 line
  1 − 5.41/(C_law/M_b) = 0.39676 / 0.45352.
- **Each alone fails** (`g0b_check.out` M2, M4):
  - X2 alone: the frozen flow is 4.630× / 5.837× short.
  - X1 alone: A is fixed, but delivery is Q_req/C_law = 0.396764 / 0.453524 < 1.
- **Both together pass only by construction.** The term delivers Q_req = C_law − 5.41 exactly, so
  Q_req/C_law ≡ 1 − 5.41/(C_law/M_b). The margin is 5.6e-17 on canonical and 0 on alt.
- **Costs that remain:**
  - P_DON's stock: the record's layout holds 0.000000 M_b outside R_3 (`QW11…/REPORT.md:157`).
  - PRX1 `:294`: "then Carl decides the word".
  - The authorisation is new. The two moves QW17 authorised are spent (`FINAL_CLOSURE` §49).
  - Carl's standing rule (07 `:3`) allows this only as a rule change that the frozen grader then grades, as in the
    A4 G13a re-registration. It does not allow a word declared outright.

**Different action: another decision.** A pass would also follow from an action whose own data fix A and whose flow
delivers D_3 ≥ 1 at R_3. QW14 §8 names the kind: a θ kinetic term with a potential that sets a period. That means
replacing form B as frozen, which is Carl's decision and a derivation no one has made. SHO6 (ed2349ce21) tried 24
added terms and none selects A. SHO16 `:61` says "G0b is recorded as closed for form B only"; for a general theory
it is not impossible.

**PROVEN NO-GO (form B's frozen action, under the frozen word rule).** The proof and its premises; **[D]** marks a
premise that is a decision and could be revisited.

| result | proof | premises |
|---|---|---|
| frozen flux is zero; nonzero ⇔ A ≠ 0; shift symmetry admits every A | QW11, `FluxFun_zero_fun`, `FluxFun_eq_zero_iff`, `amplitude_admissible_set_univ`, `g0b_action_term_postulated` (standard axioms, `qw11_axioms.out`, tracked) | the reduced action has no θ (the record's reading of THEORY.md, made a theorem at the parent level only at Q = 1 by QW15 `thetaEq_zero_of_unit_clock`, which takes the clock normalisation as a convention); the label picture (`hsame`, `hXl_eq` = the record's dQ/dx = 4πx²N, a C¹ worldline, stated, not derived); the box window [Rs, Rd] |
| the junction fixes only A·Δ; no period | QW13; QW14 `period_set_univ`, `fixedByData_iff`; QW15 `no_period_functional` (tracked) | **[D]** what counts as action data: ActionData = (η, Rs, Rd, Q); QW13 T2 says "not a supplied record number"; the parent θ equation is reconstructed from the record's clock term |
| a postulate is not action data | QW17 `postulate_not_action_data`, `gate_G0b_criterion_unchanged` | **[D]** the word rule QW11 `:113-116`. **Provenance:** the QW17 Lean files, `qw17_axioms.out` and the results JSON are **untracked** in git (only `FROZEN_CRITERIA.md` is committed). G0b's word does not depend on them, because QW11's committed theorems already give POSTULATED. |
| no added term selects A | SHO6 (24 terms; `every_amplitude_realised`, `no_selected_amplitude`, 28 theorems) | cold spherical shells; that every term is conserving, source or constraint "is an argument here, not a theorem" (`SHO6…/RESULT.md:94`) |
| delivery short | QW5_G0B_PHASE, QW4, ZBS2, TFD3, SHO17 E5/E8 | spherical S-cos device; R_3 is the record's construction, not a solution of the action; TFD3's prescribed central baryons (unaudited, `MGL17…/RESULT.md:45-49`) |
| nothing outside the class (the basis of Carl's 12-10 NO-GO) | OCS1 (`RESULT.md:41`, Lean exit 0) | the 13-clue set is complete (unaudited, MGL17 `RESULT.md:43-45`) |
| D_3 ≥ 1 is "conservation-impossible" (`FINAL_CLOSURE` §3) | QW11 §7, N5 0.603236 / 0.546476 | assumes F_b = 1, i.e. every baryon brought is still counted. SHO6 §6 (ed2349ce21) shows it fails for an open donor region. SHO17 (another session's lane, **uncommitted**) finds the benchmark C_law/M_b overstated by 13.8 % against the shell files' own z = 0.3 output (7.88 / 8.70). Neither moves a word. |
| the row's frame | — | **[D]** form B frozen as v3s; **[D]** target D_3 ≥ 1 at R_3 (QW4 `:89`); **[D]** 5.41 FITTED / free (Carl, 12-10); **[D]** PRX1 `:284` |

The two unaudited premises in MGL17 bear only on the delivery and outside-the-class lines. They cannot move the word
under QW11: if a clue were missing, or baryon backreaction closed TFD3's budget, A would still have to come from the
action's own data.

## 6. §2 checks (numbers reproduced beside the record)

Source: `g0b_check.out` (48 pins found at their file:line; every reproduction listed).

| quantity | canonical: reproduced / record | alt: reproduced / record | source |
|---|---|---|---|
| D_bar (fold, phase average) | 0.025495183807590457 / 0.025495 | 0.023443169850174583 / 0.023443 | `QW5_G0B_PHASE_results.json`; `REPORT.md:7` |
| 1/D_bar | 39.223× / 39.223× | 42.656× / 42.656× | QW7D `REPORT.md:11` |
| D_3, R_3 benchmark | 0.085697 / 0.08570 | 0.077701 / 0.07770 | QW7D S1; QW4 `REPORT.md:42` |
| C_law(R_3)/M_b; A5 | 8.968268; 0.603238 | 9.899789; 0.546476 | QW7D `REPORT.md:16` |
| Q_req = N1 − 5.41 | 3.5583 / 3.5583 | 4.4898 / 4.4898 | QW11 FROZEN `:149`; QW17 `:70` |
| A = Q_req/τ* | 0.016929581164 / 0.01692958116 | 0.018530296320 / 0.01853029632 | `FINAL_CLOSURE:1083`; QW17 P7 bracket |
| τ* half-width | 2.7201 % | 2.7206 % | QW17 `:68` |
| K6 line; flow shortfall | 0.39676; 4.630× | 0.45352; 5.837× | QW4 `REPORT.md:42` |
| fold charitable required | −4.148364 | −3.476384 | `QW5_G0B_PHASE_results.json` |
| word re-derived from the rule | FAILS, POSTULATED (= card) | FAILS, POSTULATED (= card) | QW11 `:113-116` |

**Planted mutations** (printed in `g0b_check.out` §4; the same result on both footings):
- **M1**, D_bar past 1 by margin + 10 % (1.097450 / 1.097656): the delivery clause flips; the row word does **not**.
- **M2**, "A fixed by action data" set to True: the lane word goes POSTULATED → DERIVED, and the row reads FAILS on
  delivery.
- **M3** = M1 + M2: the row becomes PASS-ELIGIBLE, after which PRX1 says Carl decides the word.
- **M4**, the 12-19 decision pack's drafted act: a pass with margin exactly 0, and FAILS on the frozen flow alone.
- **M5**, the line moved to the fold's charitable value: met vacuously; the row word does not move.

**Commit order** (9 pairs PASS). Each criterion was committed before the numbers it grades. Carl's 12-10 decision
came after ZBS2's numbers and before QW11's rule. No signed re-read of G0b exists after 12-10: the 12-13 proposed card
is RETIRED, the 12-15 sheet says "G0b — nothing to sign", and the 12-19 pack is "a draft template, not an act".

**Lean captures.** QW11 `g0b_action_term_postulated`, `amplitude_admissible_set_univ`, `FluxFun_zero_fun` and QW15
`no_period_functional` carry the standard axioms in tracked captures. QW17 `postulate_not_action_data` does too, but
its capture is untracked (local file only).

## 7. Is anything different on the alt (critical-density) footing?

**Nothing that changes the word.**

| | canonical | alt |
|---|---|---|
| D_bar | 0.025495 (39.2× short) | 0.023443 (42.7× short) |
| C_law/share | 1.6577 | 1.8299 |
| Q_req | 3.5583 | 4.4898 |
| τ* | 210.1824 | 242.2951 |
| A | 0.01693 | 0.01853 |
| K6 line | 0.39676 | 0.45352 |
| shortfall against K6 | 4.630× | 5.837× |

- Alt is farther from the line in every case. QW17 shows no single amplitude serves both footings (twin TW2).
- On alt, a₀ is a calibration number that the action's background cannot produce (RHOC1 Q2 class (c): β = 0.21,
  excluded by BBN). On both footings, a₀ is not a field of ActionData (QW14 W3). So the alt footing gives the word
  rule no extra action data.
- **Two footing splits exist only in inadmissible readings.**
  - The z = 0.3 single phase reads 0.0935 on canonical and 0.0042 on alt (the phase lottery).
  - Setting the fold's pericentre pin against the R_3 K6 line gives 0.443054 ≥ 0.39676 on canonical (+0.0463) but
    0.444610 < 0.45352 on alt (−0.0089).
  - That second reading mixes two surfaces: the matching line at the fold is negative. It is a pin, which the
    criteria turn down, and it is chosen after the numbers. It is printed so that nobody quotes it as an alt-only
    fail or a canonical pass.

## 8. What would flip this row, on which footing, at what price

1. **Both footings: Carl's act X1 + X2**, in one act, as in the 12-19 decision pack §2.1(e).
   - Changes: QW11 `FROZEN_CRITERIA.md:113-116` (a postulate counts as action data) and QW4 `FROZEN_CRITERIA.md:89`
     (target → the K6 line).
   - Price: two frozen-rule changes, and a disclosed reversal of the reading of `QW17.postulate_not_action_data`.
   - Price: the PASS is true by identity (margin 0), so the row would then test nothing. It rests on P = τ*
     (2.720 % / 2.721 %) and on P_DON's donor, of which the record's layout holds 0.000000 M_b.
   - Then Carl decides the word (PRX1 `:294`). The board would read 12 / 3 / 2 (the pack's count).
2. **Both footings: a new action** whose own data fix A and whose flow delivers D_3 ≥ 1 at R_3.
   - Price: replacing form B as frozen (Carl's decision) and a derivation no one has made. No candidate exists on
     record (SHO6's 24 terms; QW13/QW14/QW15).
3. **Data: none.** PRX1 `:284` says no dataset can move the row. A measured A or a measured donor depletion could
   only kill P_EX or P_DON.

There is no footing-specific flip.

## 9. Record discrepancies found (information; nothing edited)

1. `README.md:129-130` ("G0b moves only on a measured amplitude") and the flagship
   (`kappa_half_flagship_2026.tex:1014, 1262-1263, 1421`) are looser than the frozen text they summarise.
   - `STEPS.md:36` adds "the word itself cannot move under its frozen rule". QW17 `:86-87` says a measured A "can
     kill" the postulate.
   - Under the frozen text, a measured A can falsify the postulate but cannot move G0b to PASS.
2. The 12-19 decision pack's template (`OWNER_DECISION_PACK.md:224`) presents clause (2), the re-read, as the change.
   - With the record's flow, the re-read alone fails (4.630× / 5.837×). The +1 comes only from clause (1), and then
     only by identity.
   - The template does not mention the A5 half of QW5_PACKAGE's requirement string ("… and A5 = 5.41/(C_law/M_b) >= 1",
     `QW5_PACKAGE/package.json` G0). A5 at R_3 is 0.603 / 0.546 whatever arrives (SHO17 `a5_wording_blocks`).
   - A5 is a lane diagnostic, not a frozen clause (`QW5_FORMATION_NORM/FROZEN_CRITERIA.md:168`, "reported beside the
     word, never used to upgrade it"). Any registration should still say which text it amends.
3. QW17_ONE_SHOT's Lean sources, `qw17_axioms.out` and the results JSON are untracked. `FINAL_CLOSURE` §49 boards
   POSTULATE-DECLARED from them.
4. SHO6 §6 makes two corrections (committed); SHO17 adds one more (uncommitted).
   - The "unreachable by any conserving transport" sentence holds only at F_b = 1 (SHO6).
   - Q_req assumes the 5.41 share is already inside R_3; the flow has 0.77 M_b there (SHO6).
   - The benchmark C_law is 13.8 % high (SHO17).
   - None moves the word.

Files: `RESULT.md`, `g0b_check.py`, `g0b_check.out`, `g0b_check_MUTATE.out` (this folder only).

Information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
