# QW4_HEALTH_CONST — SOURCES

Every record file this lane read, with the commit pin of the blob it read
(`git log -1 --format=%H -- <path>` at run time, branch `main`, 2026-12-11).
Read-only: no record file was edited; the build's SHA-256 anchors over the 14 record
modules in the import closure are identical before and after (`qw4hc_anchors.out`).

## The lane's own frozen file

| file | pin | use |
|---|---|---|
| qwen_4_push/AGENTS_2026_12_11/QW4_HEALTH_CONST/FROZEN_CRITERIA.md | 3b39241092e0ac940f2f38b4ae88c3bc9092894c | the frozen question, verdict space V1/V2/V3, arithmetic F1-F6, Lean certificates C-A..C-I, thresholds T1-T10, words. Committed before any script/number/Lean file existed in the folder; byte-identical to HEAD when this session resumed (verified with `git diff HEAD -- <path>`, empty). |

## Wave brief and the question

| file | pin | use |
|---|---|---|
| qwen_4_push/AGENTS_2026_12_11/BRIEF.md | 1fbf00cdc666b561f334c4748ad6943216801f86 | house style, commit discipline, deliverables, build pattern, doors closed |
| qwen_4_push/instructions_from_claude/01_OPEN_QUESTIONS.md | 2e87fa3096964f15a817cfbe2feff85bf7db40e8 | §B5, the question in Claude's own words ("prove health at the action's actual constants, or prove it fails there") |

## The predicate and its record

| file | pin | use |
|---|---|---|
| fable_independent_2026/lean_2026/DRV1/Scalar.lean | 87d1a222746abe4e907b87ea52d366500de4997e | `km1M` (:24-33), `reduced_scalar` (:82), `scalar_healthy` (:90, hypotheses `0 < eps`, `0 < alpha < 2`, conclusion A, B, ratio, c_s^2), `dispersion_is_det` (:100), `ghost_if_eps_neg` (:113). The matrix is transcribed by K10 and compared entry by entry. |
| closure_2026_12_10/DRV1_derivation_spine/RESULT.md | d1ed594f3e2b130b41889d8676a09033cb5f17db | the spine's own S14b status: OPEN under A9 for R^3, `scalar_healthy` listed as the (A2) item; the word this lane does not change |
| closure_2026_12_10/DRV1_derivation_spine/SPINE.md | d1ed594f3e2b130b41889d8676a09033cb5f17db | row S14b: the exact range statement of the health row and the PROVED (PARTIAL) word with its residuals |
| closure_2026_12_10/DRV1_derivation_spine/DEPARTURES.md | d1ed594f3e2b130b41889d8676a09033cb5f17db | A2-D1: the record's own S14b MUTATE twin history (eps > 0 -> eps < 0); cited, not re-run |
| closure_2026_12_11/NVA1_nonvacuity_audit/NVA1_B.md | 0653989d318f569345491e48a2d938a7c18efa85 | row 103: `Scalar.scalar_healthy` classified PARAMETERS ONLY (no witness at any concrete point); the independent audit that first flagged the vacuity surface |

## The placement premise (cited, not re-derived)

| file | pin | use |
|---|---|---|
| real_research/khronon_momentum_2026/KM1_khronon_carries_phantom.py | d4947932f53bf51199846cf079b616574a0e00d4 | header lines 11-12: `lambda - 1 = eps = c2`, `alpha = c14`, window `c14 in [1e-5, 2.5e-5]` for the earlier L297 khronon |
| real_research/khronon_momentum_2026/KM1_khronon_carries_phantom.out | d4947932f53bf51199846cf079b616574a0e00d4 | C2 (lines 19-21): at `lambda = 1` and `alpha = 0` there is no solution (`solutions []`), the moving phantom does not gravitate; C3's 1/eps pieces |
| real_research/khronon_momentum_2026/KM1_khronon_carries_phantom_results.json | d4947932f53bf51199846cf079b616574a0e00d4 | C2's machine word `ok: true`, measured `alpha = 0: []` |
| closure_2026_12_10/PNX1_pn_from_action/RESULT.md | 3ec8c8693943b3be78fa56899614b00b26d74dc5 | "The action" section: form (A), no c1/c2/c3 aether kinetic term, no constant alpha_c a^2 term; "the action's c14 = 0", "the action's c2 = lambda = 0" (lines 19, 23) |
| closure_2026_12_10/PNX1_pn_from_action/pnx1_derive.py | 3ec8c8693943b3be78fa56899614b00b26d74dc5 | the (c14, c2) parametrisation the RESULT reads (`alpha_c = c14, lambda = c2`, line ~245); `fj_undefined_at_action` |
| closure_2026_12_11/SPN2_spine_note_v2/CHANGES_FROM_V1.md | 76ceed6d00433a5056f0a93793a2cbc5402b3b99 | row 61: the published v2 S14b sentence that states the gap ("a range that by the record's computer algebra excludes the action's constants, eps = alpha = 0" ... "The scalar sector's health at the action's own constants is therefore not a statement of the spine; the placement ... is the record's computer algebra, not Lean") |
| closure_2026_12_11/SPN2_spine_note_v2/README.md | af5bd4ad35838c8f6302b078d0c36dd581ea7664 | line 23: "PNX1's reading of the action's constants put the action at eps = alpha = 0, outside the scalar-health range" |

## Adjacent record statements on the same point (read for the word "healthy")

| file | pin | use |
|---|---|---|
| qwen4_push/05_THE_FOUR_CONDITIONS.md | 3a96d79f2a6c7d35978b9bea2232b1fc9d08de11 | PAPER70 Eq. A reading; "Only c14 = 0 exactly is healthy (a tuning, c4 = -c1)" — a DIFFERENT health criterion (spin-0 pole avoidance 2C/(2-C), AEK1), not DRV1's sign test; recorded in REPORT §6 so the word is not silently conflated |
| qwen4_push/QW4IDEA_113_IDEAS.md | a47aff281646bb2c004c02cd23d943cdc532a2f6 | line 88: "the only healthy choice c14 = 0 is a tuning. CONTROL: AEK1." — same AEK1 sense, cited only for the disambiguation |

## Build pattern

| file | pin | use |
|---|---|---|
| closure_2026_12_11/SLP1_radial_slip/build_slp1.py | 5e1eaeef71f450176813b9949295ed1935d738ab | the build pattern copied by build_qw4hc.py: compile the import closure from source, one process at a time, record lake build folder off LEAN_PATH, axiom walk over the namespace, twins fail / controls compile, anchors, `BUILD OK` line |

## Not read / not used

- No file under astra_63_push/, no lakefile, no root ELV1.lean, no other lane's folder was
  read for content or edited. No network call was made. Every number in this lane comes from
  `qw4hc_paths.py` (exact rational/sympy) or from the Lean `norm_num` instances; nothing is
  quoted from a fitted or footing-dependent quantity, and this lane prints none.

qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;
adopts nothing; changes no gate word.
