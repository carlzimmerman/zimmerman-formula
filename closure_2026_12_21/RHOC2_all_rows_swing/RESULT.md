# RHOC2 RESULT — can all seventeen rows pass, on either footing?

**Verdict: no, on neither footing.** Under the frozen rules, with the data in hand and the data on record as coming,
the card cannot reach 17/17 on the canonical footing or on the critical-density footing (alt, a₀ = ½ c √(G ρ_crit)).
The critical-density footing changes no row's word. It sits nearer the line in three rows (G2, G11a, G15), and none of
the three can turn on that. It sits farther in two (G0b, G10c). Off the card it carries one live fail that canonical
does not (R21). Today both footings read 11 PASS / 4 FAILS / 2 NOT DECIDED. On the adopted rules the most either can
reach is **13/17**, and that needs Gaia DR5 and an equation the record does not have. The "reachable 14/17" printed in
the closure file's later sections and the flagship counts G2, which the adopted table can never pass (the same file's
§10 says so).

Criteria: `FROZEN_CRITERIA.md` (394f129e73), committed alone after RHOC1 (origin 8ad4750bb0) and before any lane ran.
Nine lanes, one folder each, each written by its own agent. The lead re-ran every lane's check script, got identical
output each time (G8's differs only in the HEAD hash it prints), and saw every `*_MUTATE=1` run exit 1. The lead
spot-checked the deciding pins against the record. Information only: adopts nothing, changes no gate word. κ = ½, 5.41
and L* FITTED; footings never pooled.

## The seventeen rows

Words in the RHOC2 columns are the frozen §3 words: PASS-AVAILABLE, NEEDS DATA, NEEDS DECISION, NO-GO.

| row | card word (canonical / alt) | RHOC2, canonical | RHOC2, alt (critical density) | what would flip it (each footing unless stated) | lane |
|---|---|---|---|---|---|
| G0b | FAILS, POSTULATED / same | NO-GO + NEEDS DECISION | same (delivers 0.0234 of the target against canonical 0.0255) | Two of Carl's rule changes together: QW11's word rule (`FROZEN_CRITERIA.md:113-116`, POSTULATED unless A is fixed by the action's own data) and the D_3 ≥ 1 target. The row then passes only by construction, with margin 0 and P_DON's donor stock still 0. The alternative is a new action; none is on record. No datum can move it (PRX1:284). | `G0b/` |
| G1 | PASS / PASS | (no lane) | | Q₂ 3.6e-8 / 3.0e-8 of Park's line | RHOC1 |
| G2 | FAILS (standing), waits DR5 / same | NO-GO + NEEDS DECISION + NEEDS DATA | same; the DR4 pre-registration does not let alt decide (`PREREGISTRATION_DR4.md:615`) | PRX1's adopted G2 table has **no PASS outcome**: boost-side D15 → FAILS (`PREREG_OPEN_ROWS.md:147`), Newton-side → RETIRED (Carl's G2-R, decision 2026-12-09b item 2), no D15 → FAILS. A pass needs a PASS cell added before DR5 (QW13's text, not adopted), and then G15 fails on the same sample. The other route is a new healthy binary screen (none on record). Either way it needs Gaia DR5, which ESA says will come no earlier than the end of 2030. Alt's z_N 2.9916 sits inside run-to-run scatter; its band leg is short by 0.0342 in γ̂. | `G2/` |
| G3 | PASS / PASS | (no lane) | | γ−1 ≤ 9.8e-14 / 1.3e-13 against 2.3e-5 | RHOC1 |
| G4 | PASS / PASS | (no lane) | | \|Δv/c\| ≤ 5.1e-32 / 6.2e-32 against 7e-16 | RHOC1 |
| G5 | PASS / PASS | (no lane) | | structural (Ψ₁ = Φ₁, pure-trace stress) | RHOC1 |
| G6 | PASS / PASS (by construction) | (no lane) | | L* 21.7 / 22.9 against floors 21.68 / 22.85 pc; L* is fitted to this row | RHOC1 |
| G7 | PASS / PASS | (no lane) | | structural (no particle) | RHOC1 |
| G8 | PASS (decision row) / same | PASS-AVAILABLE (criterion B) | PASS-AVAILABLE (criterion B) | Admissible but not clean. Criterion B (one global time) has been Carl's dated rule since 2026-09-26 (`CRISPY_FRIED_CHICKEN_RECIPE.md:44`, 9092fc0fd0), before any v3s causality number; it was applied to this row after the criterion-A grade. Under criterion A (light cone) G8 is a NO-GO for frozen form B / v3s on both footings, because the constraints act instantaneously (\|Δv\| 3.6e-67 to 9.7e-67 / 9.2e-67 to 7.8e-66 m/s, AC18 re-run identical). The only named escape is CONE1's window, a different action, which Cherenkov radiation closes unless the coupling is cut off below about 1 TeV. | `G8/` |
| G9 | PASS / PASS | (no lane) | | leaf tilt 1.7e-7 of the α₂ bound | RHOC1 |
| G10c | FAILS, NO-DATA / same | NEEDS DATA (more than D10c) + NEEDS DECISION (post hoc only) | same, 0.037-0.039 dex farther below the line | The offset binds, not the count: with D10c the row would read "D10c reads STANDS" and still fail. A pass needs 13 / 16 HUD rows above the line, plus AGC 114905 at a measured inclination ≤ 19.4° / 18.5° (25-37.7° on record) or a measured distance ≤ 32.7 / 29.9 Mpc (78.7 Mpc from flow). The count of 12 was kept by Carl's decision 2026-12-09b. Only two post hoc decisions together would pass it. | `G10c/` |
| G11a | FAILS, NO-GO / same | NEEDS DATA (D11a or D11a-S) + NEEDS DECISION (which text sets the word) | same | The gate's own datum fails: χ² 199.1 / 195.8 against 73.68 (Carl's erratum of 12-10). The supply NO-GO blocks the shell fix, not the row. Addendum A3 says new data set the word, while FINAL_CLOSURE:1172 treats QW5's C2 as binding; that conflict is Carl's to settle. Alt's 0.9 % is the c variant only: every R₃ variant needs m ≥ 0.903110, 1.158× the supply. The MGL13 / MGL19 relocation is not admissible: it needs four rule changes. LIP1's SPLIT reads CANNOT BE DECIDED under A3. A pass needs a survey-team excess-surface-density profile that passes; none is public (checked 2026-12-21). | `G11a/` |
| G12 | PASS / PASS | (no lane) | | Δχ² −0.48 / +0.23 against the rival line −9 | RHOC1 |
| G13a | PASSES, FRAGILE / same | NEEDS DECISION (post hoc A4) + NEEDS DATA (survey-team D13-B) | same | The pass reproduces (worst cell +1.5456 / +1.5450; grader re-run byte-identical), but it holds only under addendum A4 (a77c6ba9e3), committed 46.9 h after the result it grades (3391c3f220). A4 changed PRX1's frozen D13-B text (`PREREG_OPEN_ROWS.md:55`, `:46-47`). PRX1 as registered fails (+3.663 / +3.662). The ARF crosses at ×1.0997 / ×1.0998, inside the record's ±10 % sweep. For a clean pass: a survey-team D13-B graded under A4's gas, plus a gas/ARF calibration to about ±0.01 dex registered before it is read. | `G13a/` |
| G14 | PASS / PASS (by construction) | (no lane) | | 5.41 fitted to the CMB; likelihood 3732.7558 against ΛCDM 3732.7550 | RHOC1 |
| G15 | NOT DECIDED / same | NEEDS DATA (D15) | NEEDS DATA (D15) | Gaia DR5 run through the frozen builder, pipeline and scorer, and it must move γ̂ to about 1.10 / 1.13, not just add pairs. ESA says no earlier than the end of 2030. No decision route on DR4: every one is post hoc. Form B's pass label is LAW_FIRST_EXCLUDED (Newton side, PRX1:121); "bare law survives" is SCREENED_EXCLUDED, which grades FAILS. On alt, robustness check (e) reads the boost side (z_N 3.111) and vetoes any law-first label. | `G15/` |
| G16 | NOT DECIDED / same | NEEDS DATA (D16) | NEEDS DATA (D16) | Under G16-P (adopted by Carl, 2026-12-09b), a pass needs three things: an equation of the record fixing one round shape (none exists), D16 graded blind on that shape, and a PASS line written before D16 is opened. Today's round-reading decision moves no G16 word. Khoperskov is not D16. RKZ3's alt exclusion covers one reading of three, so alt does not read FAILS. | `G16/` |

**Off the card, the price of the critical-density footing:**

| row | record word (canonical / alt) | RHOC2, canonical | RHOC2, alt | what would flip it | lane |
|---|---|---|---|---|---|
| R21, Lyman-α forest at matter level (the older gate) | PASSES / FAILS | PASS-AVAILABLE | NO-GO under the frozen rules; NEEDS DECISION only | Δχ² 2.87212 / 6.36842 against 4 on DESI DR1 P1D, reproduced three ways (`closure_2026_11_10/FRZ1_forest_redistribution_at_z/FROZEN_CRITERIA.md:60`). It is a model-minus-reference difference in the data's error units, so better data can only hold it or raise it. It is live: Carl was offered retiring row 21 on 11-29 and kept it, and his 12-03d decision lists it as still failing. Flip: retire row 21, or change rule 6's caustic count k (both Carl's). | `R21/` |

## Can all seventeen pass, on which footing, and at what price?

No, on neither footing. The critical-density footing is not an easier footing. Today it gives the same 11 PASS / 4 FAILS
/ 2 NOT DECIDED as canonical.

Two of its eleven passes carry admissibility notes:
- G8 passes by criterion B, Carl's own rule of 09-26, applied after the light-cone grade.
- G13a passes only under a re-registration made 47 hours after its numbers.

Its three near-misses are not levers:
- G2: alt's z_N of 2.99 cannot decide under the pre-registration, and its band leg fails.
- G11a: alt's 0.9 % shortfall is one variant of three; every variant together needs 1.158×.
- G15: no admissible σ_b closes alt's gap, and alt's own robustness check vetoes the pass label.

Off the card the critical-density footing carries one live fail of its own, R21, the older matter-level forest gate.
Its "P3 excluded at ≈ 8σ" is a different claim: the action cannot produce ρ_crit as its own vacuum (RHOC1).

The full seventeen are out of reach on either footing for three reasons, each a rule rather than a margin:
- **G2 has no PASS outcome** in the adopted table, so 17/17 needs Carl to add one before DR5. Even then G2 and G15 cannot
  both pass on one sample.
- **G0b can pass only if Carl rewrites two rules together**, and then only by construction.
- **G16 needs an equation the record does not have.**

The rest is data, some of it years away and some of it needing the data to reverse what is measured now:
- G15 and G2 need Gaia DR5, no earlier than the end of 2030.
- G16 needs a blind, independent pulsar sample.
- G10c needs resolved HI and a distance that would undo a −0.4 dex offset.
- G11a needs a survey-team lensing profile that passes where KiDS-1000 fails by χ² 199 against 74.
- G13a, for a clean pass, needs a survey-team cluster-shear profile and a ±0.01 dex gas calibration.

On the adopted rules the most either footing can reach is 13/17: the present 11, plus G15 if DR5 lands on the Newton side,
plus G16 if the missing equation is found and a blind D16 agrees. That is one fewer than the 14/17 the record prints,
because it counts G2. With the present theory and no new rule, the ceiling is 12/17, after DR5. The price of 17/17 is at
least four rule changes by Carl:
- two for G0b;
- a PASS cell for G2 plus a way out of its conflict with G15;
- a choice of which text sets G11a's word;
- and, for the critical-density footing off the card, retiring R21 or changing k.

It also needs a new equation for G16 and data the record does not expect before 2030.

## Corrections to the record found on the way (none applied; information)

1. G13a's "+1.256 / +1.546" (FINAL_CLOSURE §50, PRX1 A4, the flagship's gate table) are the two h cells on canonical,
   not canonical / alt (RHOC1).
2. G11a's deciding numbers since Carl's erratum of 12-10 are χ² 199.1 / 195.8 and +0.185 / +0.181 dex, not FBR1's
   319 / 317 and +0.142 / +0.139 (`G11a/RESULT.md`).
3. The "reachable 14/17" printed in FINAL_CLOSURE §50-§52 (lines 1129, 1161, 1172) and in the flagship's gate-card
   paragraph counts G2 as reachable. The same file's §10 already says "G2 therefore has no PASS route: D15 retirement is
   its only future", and the adopted PRX1 table agrees (no PASS outcome). On the adopted rules the reachable maximum is
   13/17 (`G2/RESULT.md`).
4. G16-P is adopted (Carl's decision 2026-12-09b, 09bcc0b94f), though addendum A1 (committed three minutes earlier)
   still calls it open (`G16/RESULT.md`).
5. G10c's minimum count of 12 is settled by Carl's decision 2026-12-09b, not "PROPOSED"; FRIDA II's 8 graded objects may
   count but are not rows of the 105 (`G10c/RESULT.md`).
6. G15's pass words: form B passes on LAW_FIRST_EXCLUDED (Newton side); the "bare law survives" words quoted at ARA3
   `FROZEN_CRITERIA.md:53` belong to SCREENED_EXCLUDED, which PRX1 grades FAILS (`G15/RESULT.md`).
7. G8's criterion B predates the grade (Carl's recipe, 2026-09-26, 9092fc0fd0); neither the 12-03 memo nor the 12-04
   decision cites it (`G8/RESULT.md`).

Termination line: RHOC2; information only; changes no gate word; κ = ½, 5.41 and L* FITTED; footings never pooled.
