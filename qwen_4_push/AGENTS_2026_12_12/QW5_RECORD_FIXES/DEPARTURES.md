# QW5_RECORD_FIXES — DEPARTURES (D1..D10)

Lane `qwen_4_push/AGENTS_2026_12_12/QW5_RECORD_FIXES`, wave 2026-12-12. Information only:
applies no correction, edits no record file, adopts nothing, changes no gate word.
kappa = 1/2, 5.41 and L* FITTED; footings never pooled. FROZEN_CRITERIA.md (committed alone
first) is not edited; every deviation from its frozen text is recorded here.

## D1 — the dossier is generated from a frozen roster, not hand-assembled per item

`FROZEN_CRITERIA.md` §3 fixes 16 items and §4 fixes six rules. Each item's prose, quotes,
numbers, diff and gate-word field live in `scripts/build_items.py` and are written to
`corrections_items.json`; `scripts/build_dossier.py` renders `CORRECTIONS_2026_12_12.md` from
that file. The quotes are **extracted** from the source files by line number or marker slice at
build time, so a hand-typing slip cannot enter a quote. The consequence is disclosed: the
dossier is a rendering, and the authority is the roster + the checker, both committed.

## D2 — R14 is CONTRADICTED: the lane's departure is wrong, and the dossier declines it

`QW5_P_ELIM` D5 says `THEORY.md`'s `F[C,Q]` has the opposite EL sign to its printed radial
equation. The algebra and the checker say the opposite: `∂L/∂C = -W'(p)`, so the EL is
`C_xx - 2 C_x/x = -eta² x² W'(p)`, which **is** the printed radial equation. The finite-
difference check gives `eta² x² EL = -(A + eta² x² W')` to `4.7e-11`, while the lane's `+`
reading misses by `2A`. R14 therefore carries the word **CONTRADICTED** and its proposed patch
*declines* D5 (it adds the sign to the sentence instead). This is the one roster item whose
departure text is wrong; the frozen word list anticipated it (`CONTRADICTED`). The wave-5 status
row repeats D5 as "a finding for the owner" and is itself wrong on this point — reported, not
edited.

## D3 — R4's side-claim is CONTRADICTED beside its verified main claim

R4's main claim (REPORT `0.104806` vs JSON `0.10619842`) is verified. The departure's own
sentence "`1.3%` canonical / `0.08%` alt" is not: the alt difference recomputes to `0.097%`
(`9.7348e-4`). The dossier prints the main claim as VERIFIED and the side-claim as
CONTRADICTED in the same entry. No word and no conclusion depend on either number.

## D4 — one candidate item found **after** the freeze is not carried

`QW5_TWO_LENGTH` D6 reports two committed values of the same external field (`1.9e-10` vs
`1.778e-10 m/s²`) giving `r_e` 6.84313 vs 7.07401 kAU. The `1.778e-10` figure is **not** in the
cited `rebuild_2026_10_22/AX1_action_for_law/v3s/README.md`, so the item fails the frozen rule
"checked against the file that reported it". It was found after the roster was committed; adding
it would have been a post-freeze roster change. It is reported in `REPORT.md` §5 as unverified
and left out of the dossier. The owner should source the field value before carrying it.

## D5 — the numbers are recomputed, not re-measured

Every number in an item either appears verbatim in a cited file or is arithmetic on such numbers
(`C_law/share`, the relative differences, the ratios, the tallies). The only numbers this lane
produced are the two sign checks: the RK4 energy/EL residual and the finite-difference EL. They
are re-derivations of algebra the record already prints, not new measurements, and they are
reported as such.

## D6 — the checker re-reads the sources independently

`check_corrections.py` does not consume the dossier's quotes as ground truth: for each item it
re-opens the cited file and tests the quote byte-for-byte, re-evaluates each number expression,
and re-reads the departure marker. A quote that fails is fixed **in the dossier** (by quoting
more of the file), never in the source. The build-time extraction (D1) makes a failure unlikely,
which is exactly why the independent re-read is kept.

## D7 — the first checker pass failed 4 of 16 items on V3, and the fix was to quote more

First pass: 12 PASS, 4 FAIL (R3, R5, R8, R14). Causes, all in the dossier: R3 and R14 cited a
number from a line they did not quote; R5 and R8 pointed a token at a file where the value is
printed at lower precision or not at all. Fixes: R3 now quotes lines 13-15 (the EL statement),
R14 quotes lines 54-61 (the whole D5 paragraph), R5's floor number carries no token (it is
recomputed), R8's zero quote now extends through `sigma_min(B) = 1.11e-17`. No threshold,
tolerance or rule moved. The final pass is captured in `check_final.out`; the first-pass capture
was overwritten by a later re-run under the same file name, so it is **not** claimed — the 12/16
reading is recorded in `REPORT.md` §4.

## D8 — the "12 shell edges" candidate is criteria-side, not carried

`QW5_Q2NEG` D5 says the frozen Z7 text calls "the record's 12 shell edges"; the record file
`astra_63_push/compensated.json` has six (`[0.12, 0.2, 0.3, 0.42, 0.6, 0.8]`). The correction is
to the lane's criteria wording, not to a record file, so it is listed in the dossier's §4 ledger
of non-carried departures and not as an item.

## D9 — no Lean, no theorem, no lane re-run

This lane states no theorem and builds no Lean module. It re-runs no lane; every lane number is
quoted, and the checker's two sign checks are the only executed physics. Its "VERIFIED" is a
statement about document agreement, not about the record's truth; the frozen words say so and
the report repeats it.

## D10 — provenance and the status column

Each item's status in the dossier's summary table is filled from `QW5_RECORD_FIXES_results.json`
(the checker's first pass), and the dossier is then re-checked on the final file. The second
run's only difference from the first is the status column itself; both runs PASS. `SOURCES.md`
pins every file read; `twins/twins.json` records the five twins and three controls. No absolute
repository path appears in any committed output.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
