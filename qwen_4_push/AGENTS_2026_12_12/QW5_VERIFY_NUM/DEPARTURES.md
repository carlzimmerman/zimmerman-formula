# QW5_VERIFY_NUM — DEPARTURES (D1..D10)

Every deviation from the frozen protocol (`FROZEN_CRITERIA.md`) or from the lane's own
declared invocation, numbered. No threshold was moved; no lane was edited; no lane was
re-run to pass. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

**D1. QW4_BOLTZ: the frozen command lacked the lane's `--fast` flag.**
The protocol froze `python3 qw4_boltz_checks.py`. The script's defaults are Nk=120/L=500
(high 240/800); the committed `checks.out` and the phase JSONs were produced with
`--fast` (Nk=80/L=350, high 140/500), the flag shown in REPORT.md's reproduction block
(`[--fast]`). The first rerun used the defaults and gave different numbers (flatness 1.15,
L1 ratio 76.80, l_peak 234, C1 177.0, M1 1.40). The lane was then run once with `--fast`,
which reproduces `checks.out` byte-for-byte and every committed phase JSON modulo `wall`.
Both runs are kept in `rerun/QW4_BOLTZ/`; the default-vs-capture mismatch is recorded as
finding N1. The reported numbers verify against the documented invocation; the default
invocation does not reproduce them.

**D2. Capture-column fallback for rows the named `.out` does not print.**
Some frozen rows named a `.out` that prints the quantity at fewer significant figures than
the REPORT (e.g. CARRIER K5/K6/K7 summaries, HCK1 ladder ratios, A1 anchor table) or does
not print it at all (GRID A/B bounds; LENS unit conversions and percentages; BOLTZ eta_rec).
Per comparison rule R1/R4 the comparison fell back to (i) the results JSON, which is
committed and was deep-equal between the committed and fresh runs, or (ii) a recomputation
from primaries printed by the fresh run. Every such row carries the fallback in its `note`
column in `verify_results.json` / `VERIFY_REPORT.md`. No fallback changed a verdict from
DIFF to MATCH without an explicit value shown.

**D3. BOLTZ-03 capture.** The frozen capture for `eta_rec` was `checks.out`, which does not
print it; the lane's own `recomb.out` prints `eta_rec = 247.99 Mpc` and the results JSON
carries 247.98609824814557. Compared against those.

**D4. HCK1 log overwrite.** The harness redirected both `qw4_counts.py` runs to
`qw4_counts.log`, so the first run's stdout log was overwritten by the MUTATE run's. Both
`.out` captures (`qw4_counts.out`, `qw4_counts_MUTATE.out`) are present, were regenerated,
and are compared; the evidence is intact. `rerun/HCK1...` carries the surviving log plus the
two `.out` files.

**D5. A4-09 hash row compared as an exact string (R2).** It is a DIFF: the REPORT string
is 63 hex characters, the run's 64-character digest is in the `.out` and the JSON. Finding
F1; no join number is affected.

**D6. LENS-35/LENS-38.** The canonical 30 kpc K4(v) row in the REPORT does not match the
lane's own capture (ratio 1.7676). Reported as finding F4; the other five rows of that
table match. No gate consumes this descriptive row.

**D7. Numeric-only scope.** The Lean artefacts inside QW4_A1_CENTRES (`QW4A1.lean`,
`qw4a1_build/axioms/twins/anchors.out`) and the Lean-facing claims of QW4_CARRIER_BUILD are
not rebuilt here; they belong to QW5_VERIFY_LEAN_A/B. The A1 numeric scripts were rerun and
`a1_assembly.py` was rerun over the existing Lean captures, which is what the lane's own
results JSON consumes.

**D8. BOLTZ M2_nooct is a `nan` run in both the committed and the fresh execution.**
The comparison is textual (`nan` vs `nan`) and the results-JSON deep-compare treats
`nan == nan` as equal for this lane's purpose; the lane reports the mutation as NOT
EVALUATED. No number is claimed.

**D9. GRID interval widths.** `GRID-18` (largest composite width) is printed only in the
uncommitted `_scratch_widths.out`; it was recomputed from the committed results-JSON interval
bounds (`max hi - lo = 1.281919e-34`, matching `1.282e-34`). Recorded as note N5.

**D10. JSON normalisation.** Per R4, these key families were dropped before the deep
compare: `wall`, `wall_s`, `peak_rss_mb`, and per-phase `wall` fields. Concretely:
QW4_FORMATION `results.json` (`wall_s` per run + `peak_rss_mb` + total `wall_s`), QW4_BOLTZ
`results.json`/phase JSONs (`wall`), QW4_HCK1 phase JSONs (`wall`), QW4_GRID
`certify_six_cases.out` peak-RSS line (not JSON). All other keys were compared; 30/30 JSON
documents MATCH. No key carrying a result number was dropped.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
