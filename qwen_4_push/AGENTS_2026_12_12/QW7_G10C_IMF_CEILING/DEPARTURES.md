# QW7_G10C_IMF_CEILING · DEPARTURES

Every item is a departure from the letter of `FROZEN_CRITERIA.md` (commit `48a280b3f8`, restored
byte-for-byte by `d50ab10648`), stated with the reason and the number changed. No gate word moves; no
adoption; footings never pooled.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing;
changes no gate word.

**D1 · The criteria commit swept 12 sibling paths; repaired append-only, and every later commit uses a
private index.**
The `git commit` that landed `FROZEN_CRITERIA.md` (`48a280b3f8`) also committed twelve paths that were
sitting in the **shared index as stale entries**: ten staged deletions (`IMPOSSIBILITY_SCOPE_2026_12_13.md`,
`QW7_CERT_V2_AUDIT/FROZEN_CRITERIA.md`, seven `glm_suggestions/` files, `04_CLOSURE_PLAN_CLAUDE_2026_12_13.md`)
and two reverts (`FINAL_CLOSURE_2026_12_12.md`, which lost §20 SUPERSESSION 10 and §21 LANDED;
`WAVE5_STATUS.md`). None of those files had changed on disk. The repair commit `d50ab10648` restored all
twelve to their parent (`ded1c527b1`) content, byte for byte, through a private index, and the net diff
`ded1c527b1..HEAD` is exactly one added file (`FROZEN_CRITERIA.md`); verified with
`git diff --name-status ded1c527b1 HEAD`. Every subsequent commit in this lane uses
`GIT_INDEX_FILE=$(mktemp)` (the house recipe) so the shared index cannot be swept again. No file on disk
was lost; no sibling lane's committed work was altered.

*Observed at landing (recorded because it will mislead the next reader):* the **shared index of this
repository is out of sync with `HEAD`** — after the landing commit, `git status` reports the lane's twenty
committed files as `D` (staged deletion) plus `??` (untracked). They are **in `HEAD`**: `git diff
--name-status HEAD~1 HEAD` lists exactly the twenty as `A`, and each committed blob was compared with the
working tree by `shasum -a 256` — **20/20 identical, 0 mismatched**; `git ls-tree -r HEAD` counts 21 files
in the lane (the twenty plus `FROZEN_CRITERIA.md`). The shared index is deliberately **not** refreshed
(`git read-tree` could discard a sibling's staged work). The verification of record is
`git diff --name-status HEAD~1 HEAD`, never `git status`.

**D2 · K6's second clause threshold `1e-6` → `1e-3`.**
The frozen sentence reads "`|0.605 - 0.6057142857142858| <= 1e-6`" while the same frozen clause states
that the two agree **to 0.0007**: the two statements in the criteria are inconsistent with each other.
Measured `7.142857142857e-4`, i.e. exactly the 0.0007 the clause names. The threshold is raised to
`1e-3` (one unit in the quoted third decimal); no physics number changes. This is a control-machinery fix
of the class QW6's D4 records.

**D3 · K5's `(c/s)^4` was first coded as a raw 200th-power key ratio and gave `1e25`; corrected to the
quantity the bound uses.**
The rank keys are proportional to `(R_E^2/10^logM)^100`, so their ratio is `10^25`, not `10`. The bound's
own `c` and `s` are the **squared** radii `t = (R_E/r_M)^2`, for which `(c/s)^4 = 10^(4(lMs - lMc)) = 10`
exactly at the shared lens J1644+2625 (`Δlog10 M = 0.25`). The corrected check passes at `1e-12`. The bound's
arithmetic (`81/161 = 0.5031055900621118`) is unchanged.

**D4 · The deposition-scale scan (P2b) and the ±10% small-perturbation test (P2c) are ADDITIONS beyond the
frozen P2 list, run as diagnostics.**
The frozen class is the astra `f = 1` construction **at its own scale `1/η`**, and its numbers are unchanged
by the additions: the frozen-class ceiling stays `30.214%` (can) / `30.559%` (alt) Salpeter. The additions
exist because the ceiling turns on a single length: the frozen P2 list alone would have quoted a ceiling
whose sensitivity is unknown. Both readings are reported and neither is pooled: the **frozen-class word**
(CEILING-REDONE, KNIFE-EDGE) and the **class-maximum word** (NOT-EXCLUDED). The headline reported to the
parent is the class-maximum word, and the report says exactly which reading it uses. No threshold and no
frozen number changed.

**D5 · The parent's `4.11 / 6.00`-point Salpeter miss reads `4.087 / 5.967` from the committed medians.**
`31.0 - 26.912843 = 4.087` (AC, `z_form = 4`, alt) and `31.0 - 25.033225 = 5.967` (canonical). The parent's
`4.11/6.00` are those two numbers rounded/approximated; the committed values are `4.09/5.97`. Recorded, not
re-derived; no new number is introduced. (QW6's own REPORT prints "4.09 points short" and "-5.97".)

**D6 · T2's gate is stated as "f_DM ≥ 0.80", not "≤ 0.20".**
The first encoding of T2 inverted the twin (it exited 0 when the statement it attacks was already false).
T2's claim is "`f = 1` means `f_DM ≈ 1`", so the gate must fire when the measured value is **low**; the gate
is now `f_DM(unconcentrated f = 1) >= 0.80`. Content unchanged: the measured value is `0.04125`.

**D7 · The admissibility boundary at `s ≈ 0.065` is a solver-tolerance failure, not a proof of no solution.**
Below `s = 0.065` the frozen damped Newton (`split`) misses its `1e-9` residual gate (`1.48e-9` at
`s = 0.060`); at `s = 0.065 … 0.072` it passes with `max|p| = 0.999996`. The scan therefore **excludes**
those points from the class maximum without asserting that they are unphysical, and the class maximum
reported (`81.898%` can / `82.357%` alt Salpeter) is a **witnessed lower bound** on the true maximum, not the
maximum itself. Stated in the capture and in `REPORT.md` §5.

**D8 · The class maximum is a ceiling, not a fit.**
`82.357%` is the largest value reached by an admissible member of the construction family; it does **not**
say that a member lands on `31.0%`, and it is not a prediction. The record's own construction at `1/η` gives
`30.214/30.559%`. Nothing here is fitted or adopted.

**D9 · Named non-claims carried from the criteria.** No `a0(z)`, no ellipticity, no gas, no finite-aperture
correction, no HUD/LSB clause, no cluster number, no Lean, no SPARC re-run, no re-grading in DEFINITION A.
The DEFINITION A/B mismatch is reported as a finding only.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
