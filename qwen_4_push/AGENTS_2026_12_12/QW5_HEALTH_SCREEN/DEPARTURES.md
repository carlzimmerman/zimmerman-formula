# QW5_HEALTH_SCREEN — DEPARTURES

Lane QW5_HEALTH_SCREEN, qwen_4_push wave 2026-12-12. Information only; adopts nothing; changes no
gate word. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled. Criteria commit `9dc3102b37`
(untouched); rescued as found at `1c9fe3ac10` (no word claimed there).

Every departure below is a statement of the delivered work versus the frozen criteria, with its
effect on the frozen thresholds named. No threshold was loosened; no check was dropped; no check
was added to replace a failed one.

## D1. Frozen L22's names are not the delivered names

Frozen (section 5, L22): `not_pos_def_on_branch1`, `not_pos_def_on_branch2` — "the 2x2 principal
minors that rule out positive definiteness on both healthy components".

Delivered: `form_indefinite_branch1` (for eps > 0, alpha > 0, k != 0: `0 < Q(e0)` and
`Q(e1) < 0`, since `Q(e0) = M00 = 2 alpha k^2` and `Q(e1) = M11 = -2 eps k^2`) and
`form_indefinite_branch2_sample` (at (-1, 1/2, k=1, omega=1): `Q(2,0,1) = -2` and `Q(e1) = 2`).
Indefiniteness entails not-positive-definiteness, so the frozen conclusion is delivered and is
stronger; the proof evaluates diagonal entries and printed sample vectors rather than 2x2 principal
minors, and the L20 `form_witness_pos` / `form_witness_neg` requirement is folded into the same two
theorems plus `qform_e2_sample` (`M22 = -26` at (1,1,k=1,omega=1)). Content preserved, names differ.

## D2. `det_dispersion_iff` carries one hypothesis the frozen L2 did not list

Frozen L2: hypotheses `eps != 0`, `alpha != 0`, `2 + 3 eps != 0`. Delivered: the same three plus
`hk : k != 0`. At k = 0 the equivalence is trivially true (both sides vanish), so the added
hypothesis narrows the Lean statement to the dispersion setting that section 2 fixes globally for
the whole class. It is a scope narrowing, not a weakening of the proved content, and no threshold
depends on it. Printed here because every hypothesis set must be printed.

## D3. The section-5 witness clause is met in Lean at one of the five L15 points, and in exact arithmetic at all five

Frozen (section 5, closing paragraph): "Every hypothesis set carries a witness: L8-L13 are
instantiated at the K14 values; L15 at (1,1), (1/10,1), (-1,1), (-1/3,1), (1,3); L17 at (1,1),
(1,1/10), (-1,1), (-3,1/2)".

Delivered: L8-L13 are universal iff theorems; their hypothesis sets (`eps != 0`, `alpha != 0`) are
inhabited by the exact sample-value theorems `A_one`, `A_neg_one`, `A_neg_third`, `B_one`,
`B_tenth`, `B_neg_one`, and by every K6 / K7 grid row. L15 is instantiated in Lean at (1,1) only
(`record_instance_at_one`); the other four points are exact-rational K14 checks, not separate Lean
instances. L17 is universal on H; its four named instances are exact-rational K10 grid checks, not
separate Lean theorems. Non-vacuity is established for every hypothesis set; the five distinct Lean
L15 instantiations that the clause's wording suggests are not all present as declarations.

## D4. Descriptive counts corrected in `qw5hs_paths.py` (text only; no measured value changed)

The frozen criteria's thresholds are unchanged and every measured value is unchanged; what changed
is three descriptive strings that over- or under-counted their own grids. The corrections were made
before this report and the whole exact script was rerun; it still ends `QW5HS COMPLETE: 14/14 checks
PASS.`

- **(a) K10.** The threshold string said "9/9 grid points MATCH on H". The loop considers nine
  candidate points, of which eight lie in H; the ninth, (-1/2, 1), lies in the ghost band
  (`-2/3 < eps < 0`) and is correctly skipped by the H test. Corrected to "8/8 grid points that lie
  in H MATCH", with the skipped candidate named. Mismatches remain 0.
- **(b) K8.** The threshold string said "undefined set exactly the three lines". The fitted grid has
  169 points: 36 flagged undefined, 133 defined. The isolated point (-2/3, 2) is NOT flagged: the
  record's own arithmetic totalizes all three coefficients there to 0 (K11), so the script counts it
  as a defined point where H is false — which matches the predicted predicate. Corrected to say that
  every FLAGGED point lies on eps = 0, alpha = 0 or eps = -2/3 and to state the double-zero
  exception. The one-directional check (no undefined point off the three lines) is unchanged and
  passes with 0 mismatches.
- **(c) K7.** The frozen grid list has eleven alpha values including 0; alpha = 0 is undefined
  (B and c_s^2), so the script's grid has ten and the report says 10/10, not 11/11. No count claim
  was ever made for 11.
- **(d) Display truncation.** The K8 `undefined` list in the capture and the JSON is truncated to
  its first 12 entries while `undefined_points` records 36. This is a display limit, not a measured
  count; the count and the mismatch test use the full list.

## D5. The rescue build capture lacked the total-wall line; the refreshed build has it

`build_qw5hs.py` always appends `# total wall` before the verdict line. The rescued
`qw5hs_build.out` did not contain that line (31 lines, ending at peak RSS and the verdict), so the
rescue capture was not produced by the committed script byte-for-byte. The rebuild of record adds
the line: `# total wall: 58.3 s`. Peak child RSS moved from 3241.8 MiB (rescue) to 3243.7 MiB
(refreshed), a run-to-run load difference of the same order as QW4_HEALTH_CONST's four-run spread
(3240.8-3242.7 MiB); this lane's module set and Mathlib load are the same. The results JSON's
`wall_seconds_total` stays `null` because the script does not parse the wall line. No statement,
threshold or measured value of the map changed.

## D6. Provenance: the word is claimed here for the first time

The lane's deliverables reached `main` in the rescue commit `1c9fe3ac10` ("as found", no word
claimed), after the criteria commit `9dc3102b37`. This pass rebuilt from source, reran the exact
script, confirmed the twins and controls, and writes REPORT.md / DEPARTURES.md / SOURCES.md; the
result commit lands on top. FROZEN_CRITERIA.md is untouched by this pass. The word SCREEN DOMAIN
MAPPED (numbers) and the scoped NO-GO are earned by the captures of this pass, not by the rescue.

## D7. Twin / control counts

Frozen: four Lean twins (T1-T4) and four controls (C1-C4). Delivered: four and four. Each twin
fails with exit 1 and the error inside the twin file (no import or object-file error), on the
mutated content; each control compiles with exit 0 and 0 errors. A twin that compiled would have
meant the criteria were wrong; none did.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
