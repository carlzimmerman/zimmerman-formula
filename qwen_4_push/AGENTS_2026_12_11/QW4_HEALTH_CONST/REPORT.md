# QW4_HEALTH_CONST — REPORT

Carl's decision wave, 2026-12-11. Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* FITTED. Footings never pooled: canonical a0 = 9.3603e-11 m/s^2,
alt a0 = 1.1312e-10 m/s^2. This lane prints no footing-dependent quantity; every number below
is an exact rational, an integer count, or a symbolic identity, each with its source file.

Question (Claude's open question B5): `DRV1.scalar_healthy`'s parameter range does not contain
the action's own constants (KM1's map, PNX1's reading). Prove health at the action's actual
constants, or prove it fails there.

**Answer in one paragraph.** It fails there — in the record's own arithmetic — and, outside
that arithmetic, the health expressions are not defined at all: the placed point (eps, alpha) =
(0, 0) is the singular boundary of the KM1 parametrisation, where both coefficients the
constraint elimination divides by vanish, the 3×3 coefficient matrix is singular for every
(k, omega, r) with an explicit zero mode, and c_s^2 has no continuous extension. There is
nothing at that point for `scalar_healthy` to grade: its hypotheses are unsatisfiable (so the
record's theorem is vacuously true there and says nothing), its instantiated conclusion is
false under total division, and no limit from inside the proved range recovers health. **The
spine's S14b health row therefore says nothing about the theory form B actually uses** — this
lane turns the published v2 sentence that states that gap into machine-checked certificates and
locates the obstruction exactly, but it does not prove form B unhealthy, and it does not prove
form B healthy.

## 1. The placement premise (cited, not re-derived)

Under KM1's header map, `lambda - 1 = eps = c2` and `alpha = c14`
(real_research/khronon_momentum_2026/KM1_khronon_carries_phantom.py:11-12). PNX1 reads form
(A) as having no c1, c2, c3 aether kinetic term and no constant alpha_c a^2 term, i.e. `c14 = 0`
and `c2 = 0` (closure_2026_12_10/PNX1_pn_from_action/RESULT.md, "The action"). With `c2 = 0`,
KM1's map gives `lambda = 1` and therefore **eps = 0**; with `c14 = 0`, **alpha = 0**. The
published v2 note states the same placement and marks it as the record's computer algebra, not
Lean (closure_2026_12_11/SPN2_spine_note_v2/CHANGES_FROM_V1.md row 61; README.md:23).
This lane accepts that premise as a citation; turning it into Lean is OPEN (§9 (i)). It is not
a Lean hypothesis anywhere and is never silently turned into one.

## 2. What is proved (Lean, namespace QW4HC, standard axioms only, zero sorry)

All 13 declarations named in FROZEN_CRITERIA.md §4 compile from source; the axiom walk prints
`AUDIT QW4HC: theorems 16, non-standard 0` (`qw4hc_axioms.out`; 16 = 13 named theorems + the
3 `kerVec` equation lemmas). Hypothesis sets are printed with each entry; "none" means a closed
or fully universally quantified statement.

| # | declaration | hypotheses | content | word |
|---|---|---|---|---|
| C-A | `not_healthy_at_action_constants` | none (closed) | the four-conjunct conclusion of `scalar_healthy` instantiated at (0,0) is **false**: A, B, c_s^2 all totalise to 0, so `0 < A`, `0 < B`, `0 < c_s^2` are `0 < 0` (the ratio conjunct is trivially true: 0/0 = 0 = 0) | **STATEMENT FALSE** (total-division reading) |
| C-B | `healthy_hypotheses_fail_at_action_constants` | none | `¬ (0 < 0)` and `¬ (0 < 0 ∧ 0 < 2)`: the record's hypotheses are unsatisfiable at the placed point, so `scalar_healthy` is vacuous there | **PROVED (scope: the hypotheses)** |
| C-C | `action_not_in_ghost_band` | none | `¬ (-2/3 < 0 ∧ 0 < 0)`: the placed point lies in neither the health region nor the proved ghost band; it is the singular boundary | **PROVED (scope: the ghost band)** |
| C-D | `det_km1M_factorization` | none (∀ eps k omega r) | `det km1M = -16 eps k^4 (eps k^2 r + 3 eps omega^2 r - 2 k^2 + 2 omega^2 r)`; the second factor is exactly `dispersion_is_det`'s Delta | **PROVED** |
| C-E | `det_km1M_vanishes_at_eps_zero` | none | the same determinant at eps = 0 is 0 for every (k, omega, r): the system has no mode-selecting dispersion surface at the action's constants | **PROVED** |
| C-F | `km1M_kernel_at_eps_zero` (+ `kerVec`) | none | the explicit vector `kerVec = (-omega, k, 0)` is annihilated by all three rows of `km1M` at eps = 0, for every (k, omega, r); nontrivial whenever (omega,k) ≠ (0,0) | **PROVED** (zero mode) |
| C-G | `reduced_scalar_conclusion_false_at_action_constants` | none (witness (eps,k,omega,r) = (0,1,0,1)) | the Schur complement totalises to **4**, the A·omega^2 − B·k^2 expression to **0**; the identity `reduced_scalar` proves (under k ≠ 0, eps ≠ 0, r ≠ 0) collapses exactly where the action sits | **STATEMENT FALSE** (the elimination identity at the point) |
| C-H | `cs2_diagonal_identity` | eps ≠ 0 | `eps(2−eps)/(eps(2+3eps)) = (2−eps)/(2+3eps)`: on the diagonal alpha = eps the limit is 1 | **PROVED (scope: eps ≠ 0)** |
| C-H | `cs2_diagonal_at_tenth`, `cs2_fixed_alpha_at_tenth` | none | exact values at eps = 1/10: **19/23** on the diagonal, **1/23** at alpha = 1 | **PROVED** |
| C-I | `family_member_witness`, `family_member_values`, `family_member_record_instance` | none (witness (1,1)) | at the family member (eps,alpha) = (1,1): A = **20**, B = **4**, c_s^2 = **1/5**, all positive, and the record's own full conclusion holds there | **PROVED** (non-vacuity) |

The instantiated-conclusion statements (C-A, C-G) are about the record's own arithmetic, in
which division is total (`x/0 = 0`, Mathlib `div_zero`). In ordinary arithmetic those
expressions are undefined at (0,0); that reading is **NOT EVALUATED**, and §4 shows no limit
rescues it. Both readings are reported; neither is hidden behind the other.

## 3. The exact obstruction (named)

1. **The elimination divides by the vanishing constants.** The reduced coefficients A and B are
   produced by eliminating two constraints from KM1's 3×3 system:
   `M22 − M02²/M00 − M12²/M11`. At eps = 0, `M00 = 2 r eps k^2` and `M11 = −2 eps k^2` both
   vanish, and the right-hand side divides by `eps` and by `r eps`. The identity is unavailable
   there (C-G: 4 ≠ 0) — this is the structural reason the health coefficients do not exist at
   the action's constants.
2. **The system is singular for every mode.** `det km1M` carries the factor `−16 eps k^4` (C-D),
   so at eps = 0 it vanishes identically; the explicit zero mode `(−omega, k, 0)` (C-F) shows
   the kernel is not an artifact of a bad coordinate choice. There is no single propagating
   scalar to whose kinetic and gradient coefficients a sign test could be applied. This is the
   Lean counterpart of KM1's own C2 control: at `lambda = 1` and `alpha = 0` the moving phantom
   has no solution at all (`KM1_khronon_carries_phantom.out` lines 19-21, `solutions []`).
3. **No limit recovers health.** `c_s^2 = eps(2−alpha)/(alpha(2+3eps))` approaches **1** along
   `alpha = eps` and **0** along `alpha = 1`, both paths inside the proved health region
   (exact table, §5). A continuous extension to the origin therefore does not exist, so "health
   at the action's constants" cannot be obtained as a limit of health at family members.
4. **The predicate's own range is strict.** `scalar_healthy` assumes `0 < eps` and
   `0 < alpha < 2`; the placed point is excluded by both strict inequalities (C-B, C-C), so the
   theorem cannot be instantiated there at all. The `ghost_if_eps_neg` band `−2/3 < eps < 0`
   does not contain it either. The point is the singular boundary between the two regimes the
   record analyses, not a member of either.

## 4. Numbers (exact; every one from qw4hc_paths.py or a Lean `norm_num` instance)

| quantity | value | source (hypothesis set) |
|---|---|---|
| A(0,0) = (8+12·0)/0 | 0 | K1, total division (F1) |
| B(0,0) = 4(2−0)/0 | 0 | K1 (F1) |
| c_s^2(0,0) = 0·2/(0·2) | 0 | K1 (F1); ratio conjunct 0/0 = 0 is true |
| instantiated conclusion at (0,0) | **False** | K1; C-A |
| Schur LHS at (eps,k,omega,r)=(0,1,0,1) | **4** | K3 (F3); C-G |
| A·omega^2 − B·k^2 at the same point | **0** | K3 (F3); C-G |
| det km1M at eps = 0, any (k,omega,r) | 0 | K4 (F4a); C-D, C-E |
| kernel vector | (−omega, k, 0) | K5 (F4b); C-F, symbolic and 3 rational spot checks |
| c_s^2 at eps = 1/10, alpha = eps | **19/23** | K6 (F5); C-H |
| c_s^2 at eps = 1/10, alpha = 1 | **1/23** | K6 (F5); C-H |
| gap at eps = 1/10 | 18/23 | K6; diag − 1 = −4/23 exactly |
| c_s^2 at eps = 10^-6, alpha = eps | 1999999/2000003 | K6 (F5), exact table eps = 10^-1..10^-6 |
| c_s^2 at eps = 10^-6, alpha = 1 | 1/2000003 | K6 (F5) |
| A, B, c_s^2 at (1,1) | 20, 4, 1/5 | K7 (F6); C-I |
| Schur − (A omega^2 − B k^2), generic eps | 0 (symbolic) | K8; corroborates `reduced_scalar` |
| A omega^2 − B k^2 at eps = 0 vs Delta at (1,0,1) | 0 vs −2 | K9; `dispersion_is_det` also degenerates at the point |
| km1M entries matched against DRV1/Scalar.lean | 9/9 at 3 rational points each | K10 (transcription anchor) |

`qw4hc_paths.out` ends `QW4HC COMPLETE: 10/10 checks PASS.`; `QW4_HEALTH_CONST_results.json`
records every check with measured value, threshold and source.

## 5. The path table (F5), exact rationals, printed in full

eps = 1/10, 1/100, 1/10^3, 1/10^4, 1/10^5, 1/10^6, both paths:

- diagonal `alpha = eps`: 19/23, 199/203, 1999/2003, 19999/20003, 199999/200003, 1999999/2000003
  — each within `4 eps/(2+3 eps)` of 1 (exact identity `diag − 1 = −4eps/(2+3eps)`).
- fixed `alpha = 1`: 1/23, 1/203, 1/2003, 1/20003, 1/200003, 1/2000003 — equal to
  `eps/(2+3eps)` exactly.

The two paths differ at every tabulated eps; the LIMIT readings (1 and 0) are table-reads, as
frozen; the cancellation identity and the two instance values are Lean-certified (C-H).

## 6. What this does and does not say about form B

**Does not say:** that form B's scalar sector is unhealthy, or that the theory is ruled out by
this predicate. Form B's action (A) is not the khronometric action: `km1M` is the quadratic
form of the khronometric family at the parameter point where its aether kinetic terms vanish,
and form (A) has no such terms at all (PNX1). A sign test on a member family's reduced scalar
is not a statement about (A)'s own scalar sector.

**Does say:** the spine's S14b (A2) health item — `scalar_healthy` for `eps > 0`,
`0 < alpha < 2` — quantifies over a set that excludes the action's constants; at the placed
point its hypotheses fail, its conclusion's expressions are undefined in ordinary arithmetic and
false under the record's total division, and the reduction that defines them collapses. The
spine row's PROVED (PARTIAL) word therefore carries **no** information about form B at its own
constants. That is exactly the sentence the published v2 note states
(SPN2_spine_note_v2/CHANGES_FROM_V1.md row 61); this lane supplies the machine-checked
certificates the note marks as "computer algebra, not Lean".

**A second, different use of "healthy" in the record.** `qwen4_push/05_THE_FOUR_CONDITIONS.md:21`
(and QW4IDEA_113_IDEAS.md:88) says "Only c14 = 0 exactly is healthy (a tuning, c4 = -c1)".
That sentence is about the spin-0 kinetic coefficient `2C/(2−C)` and its pole at `C = 2`
(AEK1's criterion), not about the signs of the reduced scalar. It records that `c14 = 0` avoids
a pole, at the price of a tuning and of a degenerate nonlinear wave that forms a gradient
catastrophe at the centre. It is **not** evidence for `scalar_healthy` at the action's
constants and is not used as such here. The two senses of the word are recorded in DEPARTURES
D6 so a synthesis cannot conflate them.

## 7. Twins and controls (frozen T-1..T-3, C-1..C-3)

`qw4hc_twins.out`:

- **T-1 widened-range** (health conclusion under `0 ≤ eps`, `0 ≤ alpha`, `alpha ≤ 2`) — exit 1,
  error inside the twin file: "failed to prove strict positivity, but it would be possible to
  prove nonnegativity if desired" (three conjuncts). The widened set contains (0,0), where the
  conclusion is false (C-A), so no proof exists.
- **T-2 family-substitution** (`DRV1.scalar_healthy 0 0 (by norm_num) (by norm_num) ...`) —
  exit 1, the obligations reduce to `⊢ False`: the `0 < 0` proofs demanded by the record's own
  hypotheses cannot be supplied.
- **T-3 elimination-at-zero** (the `reduced_scalar` identity asserted without k ≠ 0, eps ≠ 0,
  r ≠ 0) — exit 1, three errors at exactly the three missing nonzero proofs; the universal
  claim is false at eps = 0 (4 vs 0, C-G).
- **Controls C-1, C-2, C-3** (strict hypotheses via `scalar_healthy`; the same predicate at
  (1,1); `reduced_scalar` with its hypotheses at eps = 1) — all exit 0, no errors.
- Counts 3/3 twins fail, 3/3 controls compile. A twin that passed would have meant the criteria
  were wrong; none did.

## 8. Build facts (T1-T10)

`qw4hc_build.out`: record modules in the import closure **14**, lane modules **1**; every one
exit 0, 0 errors, 0 sorry-warnings; source scan 0 code lines with
sorry/admit/axiom/native_decide/unsafe/implemented_by; axiom walk over namespace QW4HC
**16 theorems, non-standard 0**; anchors **14 record sources, unchanged**; frozen path checks
**10/10**; twins **3/3** fail, controls **3/3** compile; peak child RSS **3242.5 MB**
(getrusage RUSAGE_CHILDREN, macOS bytes = 3400056832); total wall **118.1 s** (the log's own
timer; four runs of the same build on this machine ranged 63.5-127.2 s and 3240.8-3242.7 MB,
so both numbers are load-dependent and the artifact's line is the authoritative one). Toolchain
Lean 4.34.0-rc2, Mathlib revision 85e3a25e006c, record lake build folder off `LEAN_PATH`, output
folder empty and outside the repository. The run ends `QW4_HEALTH_CONST BUILD OK`, immediately
followed by the mandated lane note.

**Commit topology.** The 18 deliverable files first reached `main` inside a sibling's commit
**f584195264** ("QW4_MOVING_ACTION hygiene"), when that session committed the shared index while
this lane's files were staged for its result commit. No file content was altered by that sweep.
This lane's result commit on top carries the mandated termination lines appended to the captured
`.out` files and Lean twins, the D10 record of the sweep, and the rerun that regenerated the
captures from the final sources — no number, statement or word changed. DEPARTURES D10 records
the incident.

**First kill.** The inherited Lean file (previous session, uncommitted) did not compile: C-F's
third row left an unsolved ring goal. The proof was repaired (`<;> ring`); no statement
changed. This fired before the build, on the inherited file, not on the frozen criteria
(DEPARTURES D2).

## 9. Open steps, named

- **(i) The placement as Lean.** eps = c2 = 0 and alpha = c14 = 0 is the record's computer
  algebra (KM1 header, PNX1's reading). Mechanising the map is not this lane's target and
  remains OPEN. DEPARTURES D7 records the one textual reconciliation it needs.
- **(ii) Form B's own scalar sector at its own constants.** The question this predicate cannot
  answer: derive the quadratic action of form (A) itself (the `(Q−1)^2`, `P·A`, `W`, `γ_L F(Π)`
  sector) and test its signs. Blocked by the same residual as spine row S12d(a): Mathlib has no
  Lorentzian curvature calculus of a general metric, and the covariant variation is
  KM1/PNX1's sympy. NOT EVALUATED here; OPEN.
- **(iii) Repair of the KM1 reduction at eps = 0.** The singular locus admits no elimination as
  written. No repair is proposed by this lane, and none is on the record.
- **(iv) A health criterion that would speak at c14 = 0.** The AEK1/pole-avoidance sense of
  `05_THE_FOUR_CONDITIONS.md` is a different predicate; whether it can be turned into a Lean
  health statement at the action's constants is OPEN and not attempted here.
- **(v) The spine row's word.** S14b stays as the record has it (OPEN under A9); this lane
  changes no gate word. If the parent wants the spine to state the scope limit explicitly, that
  is a record edit outside this folder and outside this lane's remit.

qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;
adopts nothing; changes no gate word.
