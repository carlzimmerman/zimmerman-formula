# QW4_HEALTH_CONST — DEPARTURES (D1..D9)

Carl's decision wave, 2026-12-11. Information only; adopts nothing; changes no gate word.
Every departure below is declared, not silent. A departure that changes a frozen threshold
would void the run; none does.

## D1. The frozen criteria commit carried a sibling lane's file (pre-existing, not authored here)

The brief's rule 1 is "FROZEN_CRITERIA.md committed ALONE first". It was committed before this
session's work existed, at **3b39241092** — but that commit's file list is two files:

- `qwen_4_push/AGENTS_2026_12_11/QW4_HEALTH_CONST/FROZEN_CRITERIA.md` (191 lines, this lane)
- `qwen_4_push/AGENTS_2026_12_11/QW4_ELV1_CENTER/FROZEN_CRITERIA.md` (115 lines, a sibling lane)

The lane's own file is byte-identical to HEAD (`git diff HEAD -- <path>` is empty). The
bundling happened outside this session and cannot be undone without rewriting shared history,
which the brief forbids. Recorded here so the parent's verification sees it. No other lane's
file was read, edited or staged by this session, and the result commit is pathspec-only over
this folder.

## D2. The inherited Lean file did not compile; one proof repaired, statements unchanged

The previous session left `QW4HC_HealthConst.lean` (13 KB, uncommitted). On first compile,
**C-F** (`km1M_kernel_at_eps_zero`) failed with an unsolved goal at the third row
(`4*k^2*omega + -(omega*k*4*k) = 0`): the `simp` left a ring obligation. Fixed by
`simp [Fin.sum_univ_three, km1M, kerVec] <;> ring`. **No statement changed** — only the tactic
proof of C-F. This is the run's first kill: it fired before the build, on the inherited file,
not on the frozen criteria.

## D3. Two checks added beyond F1-F6 (K9, K10)

`qw4hc_paths.py` runs the frozen F1-F6 as K1-K7, and adds two corroborations that print no new
physical number:

- **K9**: `dispersion_is_det` also degenerates at eps = 0 (the identity
  `A omega^2 - B k^2 = 4/(r eps) Delta` holds off the point; at eps = 0 the totalised left side
  is 0 while Delta is -2 at (k,omega,r) = (1,0,1), so the iff fails). An arithmetic remark, not
  a Lean statement in this lane.
- **K10**: transcription anchor — all nine `km1M` entries are extracted from
  `DRV1/Scalar.lean` and compared with the script's matrix at three exact rational points.
  This is what makes "the script's matrix is the record's matrix" a checked fact rather than a
  claim.

Neither changes a frozen threshold. The frozen ten thresholds T1-T10 are all still the ones
enforced by `build_qw4hc.py`.

## D4. Twin T-3's proof attempt was changed to name the missing hypotheses

T-3 (frozen: "the reduced_scalar conclusion asserted UNIVERSALLY, without eps != 0") is the
universal statement as frozen. Its first proof attempt (`simp only [km1M]; field_simp; ring`)
failed on a residual goal with `eps⁻¹`, `r⁻¹` — a content failure, but the display was opaque.
It was rewritten to apply `DRV1.reduced_scalar` with three `by positivity` discharges, so the
build log now shows the failure at exactly the three obligations `k != 0`, `eps != 0`,
`r != 0`. The twin still FAILS on content (exit 1, errors inside the twin file); the control
still compiles. No twin was weakened or allowed to pass.

## D5. Total division is the load-bearing semantics; both readings are reported

C-A and C-G are statements about the record's own arithmetic, where Lean/Mathlib division is
TOTAL (`x / 0 = 0`, `div_zero`). That is why the instantiated conclusion at (0,0) is FALSE
(`0 < 0`) rather than undefined. The mathematical (unstripped) reading is different and is
reported separately, in the lane words the criteria fixed: **NOT EVALUATED** — `0/0` has no
value in ordinary arithmetic, and no continuous extension exists (C-H). No record file is
edited; no gate word is changed. If the parent reads only one line, it should read both: the
predicate's conclusion is refuted *inside the record's own convention*, and the expressions are
undefined *outside* it.

## D6. The word "healthy" is not univocal in the record; the other use is not evidence for V1

`qwen4_push/05_THE_FOUR_CONDITIONS.md:21` says "Only c14 = 0 exactly is healthy (a tuning,
c4 = -c1)", and `qwen4_push/QW4IDEA_113_IDEAS.md:88` repeats it. That sentence is about the
spin-0 kinetic coefficient `2C/(2-C)` and its pole at `C = 2` (AEK1's criterion), **not** about
DRV1's sign test on the reduced scalar. It says c14 = 0 avoids a pole, at the price of a tuning
and of a degenerate nonlinear wave with a gradient catastrophe at the centre. It is therefore
**not** a proof of `scalar_healthy` at the action's constants, and this lane does not use it as
one. Recorded so the two senses are not silently conflated by a later synthesis.

## D7. The placement (eps, alpha) = (0, 0) is a citation, not a derivation

The lane takes KM1's header map (`lambda - 1 = eps = c2`, `alpha = c14`) together with PNX1's
reading of form (A) (`c14 = 0`, `c2 = 0`) as its premise. They are consistent: with `c2 = 0`,
KM1's map gives `lambda = 1` and `eps = 0`. PNX1's phrase "the action's c2 = lambda = 0"
(RESULT.md:23) uses `lambda` for the `c2` slot of its `(c14, c2)` parametrisation
(`pnx1_derive.py` line ~245: "alpha_c = c14, lambda = c2"); it is not KM1's `lambda` of
`lambda - 1 = eps`. This reconciliation is textual, not a Lean derivation, and converting the
placement to Lean stays OPEN (REPORT §9 (i)). If the placement is wrong, the target point moves
and this lane's verdict moves with it; the certificates C-D..C-F would still hold at eps = 0.

## D8. Build cost (reported, no cap was frozen)

From-source build of the 14-module import closure + the lane module + the axiom walk + 3 twins
+ 3 controls: **118.1 s wall** in the artifact-producing run (the log's own timer), peak child
RSS **3242.5 MB** (`getrusage RUSAGE_CHILDREN`, macOS bytes = 3400056832). Four runs of the same
build took 63.5 s (shell `time`), then 118.1-127.2 s under machine load, with peak
3240.8-3242.7 MB; `qw4hc_build.out` carries the authoritative pair. The criteria asked for the
peak to be printed; they set no cap. The record's lake build folder was off `LEAN_PATH`;
Mathlib and its dependencies came from the lake environment.

## D9. No REFUTED word, no gate word, no record edit

No record claim was earned false by a certificate, so **REFUTED** is not used. The spine's
S14b word (OPEN under A9) and every other gate word are unchanged. No file outside this lane
folder was written. The 14 record source SHA-256 anchors are identical before and after the
build (`qw4hc_anchors.out`).

## D10. A sibling's commit swept this lane's staged files into `main` (cross-lane index sweep)

At 2026-12-11 23:5x the 18 deliverable files were `git add`-ed explicitly (never `git add -A`;
the staged list was checked with `git diff --cached --name-status`, and a sibling's staged
`QW4_MOVING_ACTION/**` files were present and were to be unstaged first). While the unstage was
blocked by the shared `index.lock`, the sibling session committed the **whole index** at
**f584195264** ("QW4_MOVING_ACTION hygiene ..."), and this lane's 18 staged files went with it.
Verified at HEAD: the lane's 18 files are present, and their contents are byte-identical to the
artifacts this lane produced (the working tree is clean against HEAD for the lane folder).

What this lane did about it:
- No history rewrite (forbidden by the brief, and the branch is shared).
- The result commit on top re-adds only what was genuinely missing after the sweep: the mandated
  termination lines appended to the captured `.out` files and the Lean twins/controls
  (comment-only), the D10 record, and a rerun of `qw4hc_paths.py` + `build_qw4hc.py` so every
  capture is reproducible from the final sources. No number, statement or word changed; the
  rerun's peak/wall are in `qw4hc_build.out` (D8).
- Recorded here so the parent's verification sees the topology: the substance of the result
  lives in f584195264; the lane's own commit is the one above it.

qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;
adopts nothing; changes no gate word.
