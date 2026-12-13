# QW5_FORMATION_TAU — DEPARTURES

Lane qwen_4_push/AGENTS_2026_12_12/QW5_FORMATION_TAU, wave 2026-12-12. Information only;
adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
Every item below is a place where the lane's execution differs from a literal reading of
FROZEN_CRITERIA.md, with what was done instead and why. None of them changes a threshold, a
gate or a word.

## 1. The rescued capture was produced by a pre-fix core; the ladder was re-run in full

`qw5_tau_ladder_prefx.out` (committed as found at fc15888157) was written by a process whose
`qw5_tau_core.py` predates the bit-exact node-label fix now on disk. Its node family was not
the frozen instrument: N=120 gave tau_stop = 119.4843614 in 3431 steps against the frozen
engine's 119.4840688 in 3433 steps, and its G0 failed at 2.19e-06 relative against the
published 4-decimal table.

- What was done: the stale run store was moved to `_scratch/runs_prefx/` (untracked, kept as
  found) and the **entire 39-run ladder was re-run** from the current, committed core. The
  refreshed capture is `qw5_tau_ladder.out`.
- What changed: every cell- and edge-family value is identical to 4 dp (e.g. edge canonical
  N=120 212.2940, N=3840 210.3010; cell alt N=3840 235.8876). The node values move at most
  2.9e-04 (N=120: 119.4844 -> 119.4841; N=1920: 189.4244 -> 189.4243); N=480 alt gains 2
  steps (15069 -> 15067).
- Why it is not a threshold change: the frozen G0 target is the predecessor's raw stop times.
  With the current core the reproduction is bit-identical (0.0 relative at all five points,
  checked against the predecessor's stored ladder), and the 4-dp published table is matched
  to 2.62e-07, its rounding floor.
- The pre-fix capture remains in the repository as found. No number from it is used in
  REPORT.md or in the results JSON.

## 2. Twin T1's literal planting is degenerate at the initial condition

T1 is frozen as "rerun the edge family with the innermost label reset to D". Literally that
sets lambda_0 = D on the edge grid, where the next shell is **already** at D: two shells share
one label and one position (`labels_of("edge_defect")`), the label map is singular at t = 0,
and the frozen SHELL_CROSSING monitor fires at steps = 0 with an empty audit. The run's
`tau_zero` is therefore `None`, and the twin script as committed crashed with a TypeError.

- What was done: the twin now reports the planted fold time as **tau = 0.0** when the monitor
  fires at the initial condition, prints the degeneracy explicitly, and adds the
  **non-degenerate** realisation of the same planting — the record's own node family at
  N=960, whose innermost shell carries the O(D) core charge without duplicating a label.
- Result, unchanged in content: planted family 0.0000 vs edge 210.6054 / 242.7826, relative
  shift **1.000** (gate 5%); non-degenerate node-vs-edge shift **0.172** on both footings.
  Both reject the pair; T1 fails as required (G5 PASS).
- Reading: the record's core charge is not a harmless relabeling — it either destroys the
  sampling (literal planting) or moves the fold time by 17% at N=960 (node family). The inner
  boundary is doing the work, which is what T1 was written to test.

## 3. G1/G2 are evaluated on the fit runs; the N=7680 check is reported separately

The frozen ladder is 36 runs (3 families x 6 rungs x 2 footings) plus two G3 control runs plus
one **extra** N=7680 edge/canonical run that section 4 states "is NOT used in any primary fit".
That extra run stops at the 200000-step cap with J_min = +2.01e-05 > 0, i.e. it never reaches
its fold (it is grinding at the dt floor).

- What was done: G1 ("every run stops at SHELL_CROSSING") and G2 ("no foreign stop") are
  evaluated over the **38 fit runs**; the extra run is printed in its own block, is excluded
  from every fit by construction, and is entered in the JSON under `data.extra` /
  `data.extra_check`. It is not counted as a G2 exclusion because it was never a fit point.
- Consequence: G1 and G2 pass with 0 violations and 0 exclusions over the runs that enter a
  fit. If the extra run had been counted as a violation, G1 would fail on a run the criteria
  exclude from the ladder's gates — that reading is not taken.
- The extra run is not wasted: its own linear J_min(tau) extrapolation (210.2504) is compared
  with the L1 law's prediction at D = 100/7680 (210.2564), agreement 2.9e-05, in REPORT
  section 3.

## 4. The results JSON is assembled from a twin tally file

`twins/run_all.py` now writes `twins/qw5_tau_twins.json` (name, kind, RESULT, exit code and a
14-line tail for each of the four twins and four controls). `qw5_tau_analyze.py` reads it for
G5 and copies the items into the results JSON's `twins` array. Before this, the JSON's `twins`
array was empty and G5 could not be recorded in the machine-readable result.

- This adds a capture and a JSON field. It changes no twin, no threshold and no gate: each
  twin still decides its own verdict and prints its own RESULT line, and `run_all.py` only
  tallies them.
- G5 is a gating condition of the frozen word (section 6). With the tally wired in, G5 is
  evaluated from the capture rather than asserted.

## 5. G0 has a supplementary full-precision cross-check

The frozen G0 target is the five published values at 4 decimal places, which cannot resolve
1e-6 relative for tau ~ 120 at the printed precision in one direction only (a value identical
to the true one would still land within 5e-5 absolute, 4.2e-07 relative, so the gate is well
posed; the point is only that 4 dp is coarse). A supplementary check compares the lane's raw
stop times with the predecessor's **stored full-precision** ladder
(`../QW5_FORMATION_CONT/QW5_FORMATION_CONT_results.json`).

- Result: 0.0 relative deviation at all five points — the lane's engine is the frozen engine
  to the last bit.
- This is printed inside the G0 block but is **not** the gate; the gate remains the frozen
  4-dp comparison (2.62e-07 <= 1e-6, PASS).

## 6. What is deliberately not done

- No footing is pooled anywhere; every fit, every limit, every uncertainty is computed per
  footing and printed per footing.
- No number is taken from the pre-fix capture, from a rounded print, or from a rerun outside
  the frozen scripts.
- Nothing here touches a gate word, adopts a value, or measures G0b / D_3 / 5.41 / L*.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
pooled; adopts nothing; changes no gate word.
