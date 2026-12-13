# QW5_CARRIER_STATIONARY · DEPARTURES

Every departure from the frozen text (`FROZEN_CRITERIA.md`, commit `230edb8584`), with the reason and the
measured consequence. **No frozen threshold and no frozen failure rule was weakened or changed. No twin
passed.** The frozen order (S0 before every number; S1 control before any downstream number) was kept. This
lane resumes from the rescued on-disk state of commit `e0608507d7`; the rescue claimed no word, and every
number below is from the rerun in this lane.

## D1 · The rescued scripts did not run as committed; the stale import is removed

`scripts/qw5cs_res.py` imported `ok` from `qw5cs_common`, but the committed `qw5cs_common.py` does not define
`ok` (it defines the member, the charge, the instruments and the test functions; `qw5cs_res.py` itself defines
`ok` immediately above the import). As committed, the script stopped at `ImportError: cannot import name 'ok'`
before any number. The import is removed; the local `ok` is used. `scripts/qw5cs_derive.py` wrote its capture
to the current working directory instead of the lane folder; it now writes `QW5CS_DERIVE.out` to the lane.
No identity, number or threshold is affected.

## D2 · The rescued Lean module did not compile; it does now, 15/15 theorems, standard axioms only

The rescued `QW5CarrierStationary.lean` imported `Mathlib.Topology.Instances.Real`, which does not exist in
the pinned Mathlib revision `85e3a25e00` (the tree has `Mathlib/Topology/Instances/Real/Lemmas.lean`, no
`Instances/Real.lean`); the import is replaced by `Mathlib.Topology.Algebra.Polynomial`, which supplies the
polynomial continuity used by `origin_flux_tendsto`. Two proofs also failed: `inv_den` ended at
`u^2 + |B| - |B| = u^2` after `field_simp` (a `ring` is added), and the `key` identity in `euler_iff_flux`
carried a `ring` after `field_simp` had already closed the goal (the `ring` is removed). No statement,
hypothesis or conclusion changed. The module now compiles with 0 errors and 0 `sorry` warnings; all fifteen
theorems report only `[propext, Classical.choice, Quot.sound]`; four Lean twins fail on content and four
controls compile (`QW5CS_LEAN.out`, `QW5CS_LEAN_AXIOMS.out`, `QW5CS_LEAN_TWINS.out`).

## D3 · The rescued S8 quadrature decomposition was under-resolved; repaired, thresholds unchanged

This is the substantive departure and it is recorded in full.

- **The support-endpoint bug.** `support_endpoints` reconstructed each `cp` test function's support from its
  two-decimal *name*. The fourth `cp` test is actually supported on `[1.20 x_ta, 2.60 x_ta]` =
  `[134.5497, 291.5243] u`, but its label `cp_0.34_0.74` rounds those fractions to `[133.43, 290.40] u`. The
  integrand `f, f_u` jumps to zero at the true endpoint, which fell inside an element of the common
  decomposition; the quadrature error was element-sized.
- **The other unresolved kinks.** The `|·|` in `A[φ] = ∫(|base·φ_u| + |W′(p)·φ|)` has kinks at the sign
  changes of the two pieces (zeros of `C_u`, of `φ_u`, of `W′(p)`, of `φ`), and the record's charge has its
  own kinks at `xset`, `x_ta` and `x_t = sqrt(X(X+1))` (the `M3` `min` break); none was a breakpoint.
- **Measured before the repair** (the rescued capture): 10-vs-20-node drift `1.52e-08` for `dF` relative to
  `A` and up to `~1e-06` for `A` itself, both above the frozen `1e-9`; the rescued code gated the `dF` drift
  at `1e-3` (the frozen `TH_S8_QUAD = 1e-9` was defined but unused). The worst `|dF|/A` was `1.36e-08`,
  dominated by a quadrature artifact of the fourth piecewise-polynomial bump, not by the member.
- **The repair (implementation only).** Each test function carries its exact support `(a, b)` on the function
  object; the base decomposition adds the charge's kinks; and each test function's decomposition adds every
  sign change of `base·φ_u` and `W′(p)·φ` (Brent-refined; sign changes whose bracketing values are below
  `1e-13` of the scan's own scale are skipped as roundoff). The same decomposition is used at 5, 10 and 20
  nodes for each test function. The frozen thresholds are unchanged: `|dF|/A <= 1e-5`, 10-vs-20 convergence
  `<= 1e-9`.
- **Measured after the repair.** 10-vs-20 drift `1.58e-13 .. 3.27e-13` (`A`) and `1.68e-13 .. 3.27e-13`
  (`dF`), PASS on all six cells; worst `|dF|/A = 6.64e-12 .. 7.18e-12`, PASS. The fourth piecewise-polynomial
  bump's `dF` collapses from the quadrature artifact `~1e-06` to `~1e-12`; the worst ratio falls from
  `1.36e-08` to `6.6e-12`-scale. The tightened-solve comparison is `2.111e-12 <= 6.719e-12`, PASS. The
  conclusion (S8 PASS) is unchanged; the numbers now rest on a converged quadrature instead of an
  under-resolved one.

The frozen S8 gate is a statement about the member, not about a particular quadrature bug. The repaired
measurement is strictly more demanding: it resolves every non-smooth point of the integrand and reproduces
the same qualitative conclusion with the defect `~2e3` times smaller.

## D4 · The Lean twins/controls required by S9 were absent; added

The rescued state had five numeric twins and three numeric controls (`twins/T1..T5`, `twins/controls/C1..C3`)
and no Lean twins. S9 requires four Lean twins (each must fail to compile) and four Lean controls (the same
statements with the mutation undone; each must compile). Added `twins/LT1..LT4` and
`twins/controls/LC1..LC4`, plus `scripts/qw5cs_build.py`, which compiles the lane module from source into an
empty folder **outside** the repository with the record's own lake build folder off `LEAN_PATH`, audits the
axioms, scans the source, runs the twins/controls one process at a time, and anchors the module's SHA-256.
Result: twins 4/4 fail on content (errors in the twin files: `linarith` failures, `unsolved goals`), controls
4/4 compile. The numeric half was rerun: 5/5 twins fire, 3/3 controls pass.

## D5 · The S8 quadrature-convergence quantity was measured for `dF` only and gated loosely

The rescued code computed `quad_drift` only on `dF`, relative to `A`, and gated it at `1e-3`; the frozen
`TH_S8_QUAD = 1e-9` was unused. The rerun measures the 10-vs-20 convergence of **both** `dF` and `A` and gates
both at the frozen `1e-9`. The looser `1e-3` working gate is removed; no frozen threshold is changed.

## D6 · `S3(c)` was flagged only on the representative cell in the results JSON

The rescued results JSON stored all six tightened-solve gates in the top-level `tight` object but set
`cells[key].S3.tight_pass` only for `c|canonical`. The script now writes the flag on every cell; the JSON is
refreshed. No measured value changed.

## D7 · Compute and reproducibility

`scripts/qw5cs_res.py`: **330.1 s wall, peak RSS 2586.5 MB** on the final run (an earlier run under lighter
load: 103.2 s, 2817 MB); six annulus solves, six tightened solves at `tol = 1e-12` (267098-280926 nodes each),
four tolerance ladder runs, twelve test functions at three node counts. `scripts/qw5cs_derive.py`: ~1 s
(sympy 1.13.1). `scripts/qw5cs_twins.py`: ~20 s. `scripts/qw5cs_build.py`: ~60 s (the lane module compiles in
2-4 s against the cached Mathlib oleans; the eight twins/controls dominate). Python 3.13.9, numpy 1.26.4,
scipy 1.14.1. No network. `_scratch/` is untracked and not committed. The annulus solve is deterministic and
mesh/initial-guess independent (C(0.8x) and C(x) agree to `2.8e-12` or better against the stored member);
the root scan is the frozen 20001-point bracket + Brent rule; the S8 decomposition is deterministic.

## D8 · Honest limitations stated so they cannot be misread

These are not threshold changes; they are the actual content of the numbers.

- The annulus member is a collocation representation: `max|R4| = 2.842e-14` at its own nodes but
  `4.0e-9` between nodes on the 40001-node grid; the latter falls under refinement
  (`8.168e-05 -> 8.906e-07 -> 4.352e-09 -> 1.579e-10`). The word "STATIONARY PROVED (scope)" is the frozen
  gate word; it does not assert an exact closed-form annulus solution.
- The join is continuous to `2.3e-9` (`[C_u]`), so the delta coefficient is `1.38e-12` (canonical) /
  `1.14e-12` (alt), below the `1e-8` gate; an exact member would have `[C_u] = 0` exactly.
- The inner charge `Q_in` on `[0, 0.20 x_ta]` is the carrier-first inverse of the member, a **data input the
  record does not supply**; stationarity is scoped to `Q` = the member's own enclosed charge.
- The `Q` slot is nonzero (`max|W′(p)| = 1.27e-03 .. 1.54e-03`): the member is not stationary under a
  variation of `Q`. The record holds `Q` fixed; no minimisation over `Q` is claimed.
- The free-end probes are diagnostic, not gates: they measure the boundary slots exactly (`dF` equals the
  slot with the bulk part `~1e-15`).
- The two footings are never pooled; every table is per footing and per variant.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
