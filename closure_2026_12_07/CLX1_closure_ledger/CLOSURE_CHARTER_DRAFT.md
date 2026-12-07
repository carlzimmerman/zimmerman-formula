# CLX1 DRAFT: a closure charter (exit conditions for "retire" and "complete survival"). NOT ADOPTED

**A draft for the owner's dated decision. It adopts nothing, changes no word and sets no threshold by itself.** Every
threshold below is either QUOTED from a committed file (file and short hash of the last commit touching it beside it)
or marked **PROPOSED**. Footings canonical (a0 = 9.3603e-11 m/s^2) / alt (1.1312e-10 m/s^2), graded separately, never
pooled. kappa = 1/2 and the share 5.41 are FITTED. Form B, rule 6 and P9 are ADOPTED. Cold dark energy is a gravitating
field component, never a particle. Nothing here says the data favour the framework or LCDM.

Neon's step 3 asks for exit conditions. The record already has three standing statements that say most of what a
charter needs; this file puts them side by side, names the gaps, and proposes the missing pieces for the owner to accept,
amend or reject. Record read at HEAD 510dd39f32 (2026-12-07).

## 0. Sources the charter is built from

| source | file | last commit | what it already fixes |
|---|---|---|---|
| BCS1, the bounded closure statement, ADOPTED 2026-11-15 | `closure_2026_11_15/BCS1_bounded_closure_statement/BOUNDED_CLOSURE_STATEMENT.md` | 41eb929f95 | the seven frozen kill lines (section 5), what a derived closure would need (section 6), the statement (section 7) |
| JCL1, the joint closure statement | `closure_2026_11_28/JCL1_joint_closure_statement/JOINT_CLOSURE_STATEMENT.md` | 05e0721a71 | rule 6 is not constructible inside form B's action family, in the member sense |
| ARA3's sixteen gates and their table | `closure_2026_12_03/ARA3_action_search_all_gates/FROZEN_CRITERIA.md` (3b1e61673c), `.../formB_full_gates/TABLE.md` (27126ce5b1) | | the PASSES-iff line of every gate G0-G15 |
| G8 decision, 2026-12-04 | `closure_2026_12_04/OWNER_DECISION_2026-12-04_G8_PACKAGE.md` | 42a4ac212d | G8 moves to PASSES; the light-cone FAILS stays printed beside it |
| GTL1, the gate table in Lean | `closure_2026_12_04/GTL1_gate_table_in_lean/RESULT.md` | 6f9dea643b | 19 of 36 rows per footing certified, 17 not arithmetic, 0 mismatches |
| LCG1, LCDM on the same gates | `closure_2026_12_05/LCG1_lcdm_on_the_same_gates/RESULT.md` | 423ef7d741 | the current count for form B, with G8 by the decision |
| STANDING Revision 13 | `STANDING.md` | 146b8ca2b9 | "Form B is not a complete relativistic theory" (item 3) |
| owner's standing rule of 2026-12-03 | `closure_2026_12_03/OWNER_DECISION_2026-12-03d_ADOPT_P9_STIFFNESS.md` | e02cac81c8 | "i would like our theory to follow the data" |

## 1. Where the record stands today (quoted, not re-graded)

- **The statement in force.** BCS1 section 7: "The record closes, bounded, on this." and, from PAPER72, "The candidate is
  NOT ADOPTED. The theory is not closed."
- **The joint.** JCL1: "The joint is CLOSED in the member sense: it is NOT CONSTRUCTIBLE in form B's action family." It
  is "not a theorem about every term anyone could ever write."
- **The gates.** LCG1: "COUNT all16 form B canonical: PASSES 10, FAILS 5, NOT DECIDED 1" (alt the same). The five FAILS
  are G0 (one covariant action, because rule 5 and rule 6 are rules: G0b "FAILS"), G2 (the bare law's wide-binary band),
  G10 (rotation curves: G10b canonical, G10c, G10d), G11 (KiDS outer lensing, G11a) and G13 (outer cluster shear, G13a).
  The one NOT DECIDED is G15, the registered Gaia DR4 wide-binary label, UNDECIDED on both footings.
  - Note: `TABLE.md` (27126ce5b1, 2026-12-02) still prints G8 FAILS; the 2026-12-04 decision moved it. See the
    reconciliation draft, item G-1.
- **Predictions.** BCS1 section 3: "No registered prediction has come true."
- **Rule for data-decidable choices.** Owner, 2026-12-03: "i would like our theory to follow the data". The record's
  practice since: such a choice ends in a frozen-rule RECOMMENDATION, adopted only by the owner's dated decision.

So the record today is in a third state that Neon's two-way split leaves out: **BOUNDED SURVIVAL** (not retired, not
complete). The charter below keeps that state explicit.

## 2. The three end states

| state | meaning | who declares it |
|---|---|---|
| RETIRE | form B is withdrawn as the record's candidate; the record is kept as written, nothing deleted | owner, dated decision |
| BOUNDED SURVIVAL (today) | BCS1 section 7 stands, with its dated notes | already adopted 2026-11-15 |
| COMPLETE SURVIVAL | a single covariant action, rules derived, every gate graded, no standing fail unexplained | owner, dated decision |

## 3. Exit to RETIRE

### 3a. Conditions already frozen on the record (QUOTED)

BCS1 section 5, "What would kill it". A result on the law's side is "worded as survival, never as confirmation."

| # | test | frozen line (quoted) | where it stands now |
|---|---|---|---|
| K1 | Wide binaries, Gaia DR4 | "Screened (medium-first) excluded iff γ̂ − 1.000 ≥ 3σ, and γ̂ is not below the law-first anchor by ≥ 3σ." | DR4 registered word UNDECIDED / UNDECIDED: gamma-hat 1.1375 (sigma 0.0629) / 1.1575 (sigma 0.0572) (`closure_2026_12_03/GAIA_DR4_VERDICT_PAGE_2026-12-03.md`, 219708c46b). Not crossed. |
| K2 | Baryons around groups to turnaround | "a census that falls short falsifies it" (PAPER72, quoted in BCS1) | Not reached: GO1, GO2 NOT EVALUABLE (row 18). |
| K3 | Richest clusters, two-sided | "RB1's frozen ceiling 1 and floor 0.85 on the retained fraction" | "1.095 [0.885, 1.259]", inside both lines. |
| K4 | Euclid strong lenses at the law's ceiling | "hold line 0.15 and fail line 0.25 on the median boost" | between the lines (EUC17); more certified source redshifts decide it. |
| K5 | a0 flat with redshift | "RIVAL FAVOURED (\|d_R\| ≤ 2 and d_T ≥ 3) or NEITHER (\|d_T\| > 3 and \|d_R\| > 3) at a powered z*" | not decided; since 12-06 A0ZB1-A0ZB4 and MDS1 ("NOT DECIDABLE") bear on it, none at a powered z* |
| K6 | Lensing equals dynamics | "FAIL iff D1 is more than 2σ_tot from 1, or D2 is more than 3σ_tot from 1." | "Measured, passes, weak power." |
| K7 | Rule 6's four sealed high-z disc predictions (PRJ1) | "A SURVIVES is a hit and a KILLED reading counts only after an independent blind re-grade" | no qualifying disc graded |

Already on the wrong side of their lines, per BCS1: outer cluster shear (row 20) and DF2 / DF4 / NGC 147 / IC 1613
(row 36). BCS1 did **not** make either a retire trigger: it states them as standing fails of a bounded statement.

### 3b. PROPOSED retire rules (the record has none; each is the owner's to accept, amend or reject)

- **PROPOSED R1 (a frozen kill line crossed).** Form B is retired on a footing when any of K1-K7 reads its kill word as
  frozen on that footing **and** an independent blind re-grade (K7's own rule, here extended to K1-K6) reads the same.
  The footings are retired separately; if only one is crossed, that footing is retired and the other stays in BOUNDED
  SURVIVAL.
- **PROPOSED R2 (standing fails survive a red team).** Form B is retired if, after each standing fail (today: G2, G10,
  G11, G13 and their scorecard rows 20, 25, 36, and on alt 21) has had a red team of its data-side assumptions (the
  owner's rule of 2026-11-13), **N or more** remain FAILS on both footings. The record has no N. **PROPOSED options: N =
  1 (strict), N = 3, or no count rule (the BCS1 practice: fails are stated, not counted to a verdict).** RTG10 and RTG13
  are the first two red teams on disk (G10: G10c still FAILS; G13: "FAILS / FAILS").
- **PROPOSED R3 (no route to a complete theory).** Form B is retired as a *candidate for a complete theory* (not as a
  phenomenology) if JCL1's member-sense closure is extended to every family the owner names, and no named family yields
  a constructible rule 6. Today JCL1 covers form B's family only; form C (FCL1) and form D0 (D0PN1-3) are on the record
  as separate attempts.
- **PROPOSED R4 (time box).** If none of R1-R3 fires and none of section 4 is met by **[owner to set: e.g. Euclid's
  calibrated shear (June 2027, STANDING item 9) or Gaia DR5]**, the record states BOUNDED SURVIVAL as its final word and
  stops opening theory lanes. This is a stopping rule, not a verdict.

## 4. Exit to COMPLETE SURVIVAL

### 4a. Conditions already frozen on the record (QUOTED)

- **G0 PASSES.** ARA3: "the action is written and its static weak-field limit is derived, not assumed". Today G0
  FAILS because G0b (rules 5 and 6) FAILS: "rule 6's layout is drawn: the clock's own flow delivers 1-7 % (2-12 % when
  seeded) of the charge the law's halo needs" (TABLE.md).
- **BCS1 section 6, "What a derived closure would need"** (none exists, "and no lane on the record points at one"):
  1. "An equation for the clock behind a fold";
  2. "A flow of the action that carries the charge into the standing state, across a transition of finite width, with
     the conserved current's interface condition met";
  3. "A derivation of kappa and of the share: "no data row can grade them; a derivation would.""
- **Every ARA3 gate graded by its own frozen PASSES-iff line**, with G8 by the 2026-12-04 package (light-cone FAILS
  printed beside it permanently, as the decision requires).

### 4b. PROPOSED completion rules

- **PROPOSED C1.** COMPLETE SURVIVAL requires G0 PASSES with rules 5 and 6 *derived* from one frozen action (not drawn),
  checked by an independent re-derivation. By JCL1 this needs an action outside form B's family, i.e. a new form; the
  owner would first have to adopt that form by a dated decision (step 22 of the plan).
- **PROPOSED C2.** On that action, every one of G1-G15 is re-graded by its frozen line. The completion needs: no FAILS
  that has not been ruled a data-side failure by a red team (R2's procedure) **and** G15 not crossed (K1).
- **PROPOSED C3.** kappa and the share: either derived (BCS1 section 6, item 3), or carried explicitly as FITTED inputs
  in the completion's statement. **Owner to choose** whether a completion may keep fitted constants. (CAP1, 12-07:
  "a0 INPUT" in every mechanism class found; NIS1: L* stays fitted.)
- **PROPOSED C4.** At least one registered, distinctive prediction scored and not failed (today "No registered
  prediction has come true"; DPR1 "found no dated distinctive prediction for form B as adopted").
- **PROPOSED C5.** Both footings graded; if they disagree, the completion is stated per footing (FTG2: frozen word
  "NO WORD", the tally reads LEVEL).

## 5. Procedure (PROPOSED, built on the record's own practice)

1. A data-decidable exit (R1, R2, C2) ends in a frozen-rule RECOMMENDATION lane; nothing changes until the owner's
   dated decision file, committed alone.
2. A theory exit (R3, C1, C3) ends in a statement lane like JCL1 / BCS1 with a quote audit and a biting wrong twin.
3. Neither RETIRE nor COMPLETE SURVIVAL is deposited without the owner's explicit "publish".
4. Retiring form B retires no lane: every lane, word and deposit stays as written; STANDING gets a dated block.

## 6. Questions for the owner (yes / no)

1. Adopt the three-state frame (RETIRE / BOUNDED SURVIVAL / COMPLETE SURVIVAL) as the charter's frame?
2. Adopt R1 (kill line crossed and confirmed blind, per footing) as the retire trigger?
3. For R2, set a count N of surviving red-teamed fails (and if yes, which N), or keep BCS1's practice of stating fails
   without a count?
4. Adopt a time box (R4), and if yes, which date or data release?
5. May a COMPLETE SURVIVAL keep kappa and 5.41 as FITTED inputs (C3)?

kappa = 1/2 FITTED. Not theory closed. Adopts nothing.
