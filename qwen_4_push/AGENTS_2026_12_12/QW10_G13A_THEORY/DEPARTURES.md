# QW10_G13A_THEORY · DEPARTURES (D1..D6)

Lane `qwen_4_push/AGENTS_2026_12_12/QW10_G13A_THEORY`, qwen_4_push wave 2026-12-12.
Frozen criteria `FROZEN_CRITERIA.md`, commit **31155124ad**, committed alone before any script,
number or output existed in the lane. Every entry below is a departure from that file, written
before the affected number was read or immediately after the addition it records. **No threshold,
closure bar, word rule or acceptance rule moved. Adopts nothing; changes no gate word.**

## D1 · `V3qi` (`q := 1/q`) added to the projection/h-cell family, after the freeze

The frozen V3 family carried one distance-conversion test, `V3q` (`q := 1`), which is one-sided: it
can show that a *wrong* convention is worse, but it cannot bound the convention's two-sided span.
After the freeze and before any variant was read, `V3qi` — the exact reversal of the same
substitution (`q := 1/q`, model evaluated at the data's radius divided by the record's conversion) —
was added to `qw10_chain.py` and to the table. It uses no value from outside the record, is flagged
`record_fixed = False`, and enters no word. **Effect: `L_out = +0.321620` (dL +0.082384), i.e. the
record's own `q` is the most favourable member of the family and the frozen conclusion is
strengthened, not changed.**

## D2 · `MAXFAVg111` added after the freeze, reported only

The frozen envelope `MAXFAV` holds the four conventions at their most favourable record-permitted
settings. `MAXFAVg111` adds X-COP's gas scale (`+0.111`) to it. It is printed because it is the only
combination in the lane's menu that bears on the question "could anything at all close it", it is
flagged `record_fixed = False`, it enters no word, and it is printed with `GS4`'s measurement
(`+0.005 +- 0.017`, X-COP's value over 5 SE away). **Effect: `L_out = +0.076603` (2.75 sigma_L) —
still outside the frozen bar `|L| <= 0.055652074` in both h cells.**

## D3 · `VX7` (share `X = 7.0`) implemented as a variant

`FROZEN_CRITERIA` §7 names the finite-difference points `X = 5.271456, 5.41, 7.0`. The chain
implements the third point as a table variant so that the same code path computes it. It is not a
candidate normalization: flagged `record_fixed = False`, excluded from the word and from `MAXFAV`.
**No criterion moved; the sensitivity is `dL/dlog10 X = -1.01497` per decade with the two finite
differences agreeing to 0.14 %.**

## D4 · the anchor-band level (`L_anc`) printed beside

`FROZEN_CRITERIA` §4 freezes the primary statistic as `L_out` (1.9-3.05 Mpc). Every cell also stores
`L_anc` (0.5-1.4 Mpc) and the table prints it, because it is part of `ESH1`'s own grade
(`A = L_out - L_anc`) and because it is the diagnostic that identifies the offset as a **level**
rather than a shape. **No bar, no word and no rule depends on it.**

## D5 · the control-id mapping (K0-K7 → C1-C11)

The frozen criteria list seven controls `K0..K7`; `qw10_check.py` implements them as eleven checks
`C1..C11`. The mapping is printed in REPORT §7 and in the checker's own output: `K0 -> C7`,
`K1 -> C8`, `K2 -> C10` (one-substitution audit), `K3 -> C3/C5/C6`, `K4 -> C10` (footing),
`K5 -> C5`, `K6 -> C10` (tercile trend), `K7 -> the controls suite`. **No bar moved; two checks
(C1, C2) are stricter than the frozen list because they rebuild every cell and every combination
from its own primitives.**

## D6 · `qw10_projconv.py`, a machinery probe added after the freeze

Not a variant and not a graded number: it re-runs X2's line-of-sight projection with 20 and 200
quadrature nodes on five clusters, because the projection is the one numerical step an offset of
this size could hide in. **Effect: the worst single-point change at the two data radii is 5.60e-02
(0.024 dex) on one cluster and the band-median change is 8.18e-04; the offset is 73.5 %, so it is
not a quadrature artefact.** It enters no word.

## D7 · the reconciliation with `QW12_SHARE_NINE` (§9) added after the result commit

`QW12_SHARE_NINE` landed while this lane was being committed; its report reads this lane's chain and
reproduces `L0` exactly. REPORT §9 records that reconciliation (its cells, its the CMB/G11a/G0b
readings, attributed and not adopted) and the corrected both-cell `X_req` (8.227 / 7.435, from the
per-cell formula that `FROZEN_CRITERIA` §7 already fixed). **No number of this lane moved, no bar
moved, no word moved; the correction is a precision of the already-frozen formula applied to the
second h cell.**

## No twin passed

Six twins were written and all six are caught by the checker (`twins: 6/6 FAIL on content`); three
controls pass (`controls: 3/3 PASS`). No criterion had to be revised after seeing a number, and no
number was retuned.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing;
changes no gate word.
