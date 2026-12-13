# QW5_PACKAGE · DEPARTURES

Every departure from a frozen line, dated and reasoned. The frozen criteria (`FROZEN_CRITERIA.md`,
commit `53caa06d45`) is not edited; each entry below says what the frozen text says, what the lane
did, and why no threshold or word moved.

## D1 · The IMPOSSIBLE set is split into strict and conditional

**Frozen (§6).** "IMPOSSIBLE (scope): a row whose `requirement` column is unreachable by every
subset, for a named structural reason with a number."

**What happened.** Under that definition exactly **one** row qualifies: G10c. The other three
baseline failures (G0b, G2, G11a) *are* credited by some subset — but only by changing the row's
own frozen requirement (G0b's target re-read; G11a's supply reading) or by retiring it (G2), never
by delivering the frozen requirement. Reporting them inside the strict set would have made the
frozen definition false of its own document.

**What the lane did.** The strict list `impossible` carries G10c alone; the three others are
reported in a second list `conditional`, each with its frozen requirement, the factor by which it
is missed, and the named change that would reach it. The checker (rule T7) requires that no stored
combination credits a row in the strict list, and requires exactly three rows in the conditional
list. No threshold moved; no gate word changed; the verdict sentence prints all four rows, since
the owner's decision is about all four.

## D2 · I2 is scored twice (strict and generous)

**Frozen (§3.3).** I2 credits G11a "see §3.3, post-hoc flag".

**What happened.** The record's compensated table genuinely clears the six W1 CENTRAL rows
(`70.5911 / 68.4094 / 72.3518 / 71.8533 / 72.9159 / 68.4512`, max `|z| 1.88`), but the gate rule
(`QW5_GATE_PATHS` FROZEN_CRITERIA §4) says a row counts as moved only if the path delivers the
requirement "not a control, not a post-hoc fit". The table is a fit.

**What the lane did.** Both maxima are printed. **Generous** counts the row (14/17); **strict**
does not (13/17, `package_build.out` section 5, `STRICT-I2`). The headline uses the generous
reading because the task names the table-vs-universal reading as an adoptable item, and the strict
reading is printed one line below it. No other item is scored twice.

## D3 · Aggregation convention A and B

**The record's own text is in tension.** `closure_2026_12_08/FRZ1_record_freeze/CLOSURE_SHEET.md`
§2 states "A parent row FAILS if any sub-row FAILS", while its own tally (10 / 5 / 2, with the
five fails G0b, G2, G10c, G11a, G13a) counts the carried sub-rows and does not aggregate G11b or
G13b-d into their parents. The adopted tally `10 / 4 / 2 / 1` (`astra_63_push/README.md` line 9)
matches the carried-row count.

**What the lane did.** Convention A (parent = carried sub-row) is primary, because it reproduces
the record's adopted tally exactly. Convention B (every sub-row must pass) is computed for every
subset and printed: under B the ceiling is **12/17 with 4 NOT DECIDED** (`101000001` = I1, I10, I3;
`package_build.out` section 5). The difference is exactly three rows (G10, G11, G13), and the owner
is asked to settle it in open step 7 of the report.

## D4 · G0b's two clauses are not equal

**What the record says.** The G0b row's pass line has two parts: "`D_3 >= 1`" and "delivered charge
`>= 5.41 x M_b` inside R3", "equivalently `A5 = 5.41/(C_law/M_b) >= 1`".

**What happened.** The two are not equivalent. `D_3` is normalised by `C_law`, so `D_3 >= 1` needs
`8.9683 M_b` inside `R_3` (canonical), while the share is `5.41 M_b`; the second clause needs
`5.41 M_b`. The ratio is `C_law/share = 1.6577x` canonical / `1.8299x` alt — exactly `A5`'s
shortfall (`QW5_FORMATION_NORM` A5; `QW5_ACTION_TERM` D2).

**What the lane did.** The **stricter** clause (`D_3 >= 1`) is used as the frozen requirement, so
G0b is impossible under it and `I10` is needed to re-read the target to the charitable
`Q_req = C_law - 5.41 M_b`. Both clauses and both factors are printed. The record's conflation is
reported, not repaired.

## D5 · The G11a ceiling has three values, and one lane's cross-check differs

**What the record says.** `QW5_DONOR` (section 4) evaluates three ceilings for three recipient
sets: universal `0.7800433013263706` (`F = 0.5617840865190561`), the W1 four-bin `Supply.lean`
clause `1.6115852635194199` (`S = 0.2483780872238889`), and all non-recipient charge
`3.0261200622686020`.

**What the lane did.** The frozen reading is the **universal** one (`0.7800433013`), because that
is the reading under which `QW5_G11A_WITNESS`'s K1 fired and G11a reads FAILS. The table reading
(`1.6115852635`) is the item's content. The third ceiling is reported in `QW5_DONOR` and not used.

**Beside it, a foreign-lane discrepancy** (`QW5_ACTION_TERM` D5): `QW5_G11A_WITNESS`'s REPORT
prints `C_law/M_b` at `R_fold` as `0.104806` (can) / `2.356269` (alt), while its own JSON carries
`0.10619842` / `2.35856279` — a 1.3% / 0.08% difference. This lane uses the JSON value nowhere: it
cites only the `R_3` value `8.9683 / 9.8998`, where both files agree.

## D6 · The marginal is taken over all subsets, not only the admissible ones

**Frozen (§6).** "OWNER DECISION ... ranking of packages ... passes descending, postulates
ascending, conflicts ascending".

**What happened.** Two items (I4, I6) put a row-level pass at risk; every subset containing either
is therefore inadmissible, and a marginal computed only over admissible subsets would read `-14`
for both (an empty maximum set) and carry no information.

**What the lane did.** `marginal` is the maximum tally over **all** subsets containing the item
minus the maximum without it (I4: 0; I6: -3). The pass-breaking cost is carried where it belongs:
in the `violations`/`breaks` lists and in the conflicts column. The frozen package ranking is
unaffected.

## D7 · G10c's two clauses are read as conjunctive

**What the record says.** The G10c requirement has two parts joined by "and": the HUD/AGC upper
95% end `>= -0.10` dex, **and** a central dark fraction matching the SLACS median (60.5% Chabrier
/ 31.0% Salpeter).

**What the lane did.** Both are treated as required, because the record's own sentence joins them.
If the owner read the row disjunctively, the row would still fail: the LSB clause is `0.322 / 0.359`
dex short and **no** item on the roster addresses it. The central clause is the one the carrier
class and the aperture bound close.

## D8 · No Lean, no theorem

This lane states no theorem and builds no Lean module. Its "PROVED" is the arithmetic of the
enumeration (512 subsets, every cell recomputed, every total 17) and the arithmetic of the
impossible rows, all printed by `package_build.py` and recomputed by `package_check.py`. Stating it
as PROVED (scope) without a Lean certificate is deliberate: nothing here is a statement about the
continuum, only about the record's own words and numbers.

## D9 · `twins/twins.json` is excluded from the checker's glob

The manifest of the twin/control set sits inside `twins/` and would otherwise be validated as if it
were a document (it is not one). The checker excludes it by name and validates every `T*.json` and
every `twins/controls/C*.json`. Deleting or moving it was not an option (no file deletion in this
repo).

## D10 · The report's "eight subsets at 14/17" correction

An earlier draft of `REPORT.md` (before the result commit) said the 14/17 maximum was reached by
four subsets. The enumeration prints **eight**: four clean at 14/1/1/0/1 (`111010001` and its I7/I8
variants) and four at 14/2/0/0/1 with `I4` trading G12 for G16 (`111110001` and its variants). The
text was corrected against `package_build.out` before the commit; the JSON was never wrong. This
entry records the correction because the dossier's central number is the maximum.

## D11 · What this lane did not do

It did not derive a term, solve a profile, re-run a solver, regrade a row, retire a row, choose a
reading for the owner, adjudicate D3/D4/D7, or adopt anything. It copied every gate word from the
record and every item cost from the lane that produced it. kappa = 1/2, the share 5.41 and L* stay
FITTED; rule 6 stays ADOPTED.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
