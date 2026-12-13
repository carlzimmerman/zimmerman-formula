# DEPARTURES — lane QW4_S14B_DOMAIN

D1–D3 are statement-shape decisions, each printed in the Lean statement it affects; D4–D6 are
file-format and repository-hygiene decisions. All are repeated in REPORT.md. None weakens a
frozen claim, none edits a record file, and none changes a word for any row of the record.

## D1 — C6's continuity is interval-local in the operative theorem; the frozen global form is a corollary

`natural_neumann` (the theorem from which C7's witness and `weak_equation_of_euler_lagrange`
are derived) assumes `ContinuousOn u' (uIcc a b)` and `ContinuousOn u'' (uIcc a b)` instead of
global `Continuous u'`, `Continuous u''`. Reason, checked by computation in the criteria's own
witness: `u' r = -r/3 + a^3/(3r^2)` and `u'' r = -1/3 - 2a^3/(3r^3)` have poles at `r = 0`, so
no globally continuous function can realise the frozen C7 witness. Integration by parts uses
only interval continuity (`ContinuousOn f [[a,b]]`), so the interval-local hypotheses are
exactly the ones the derivation needs. **No weakening:** `natural_neumann_continuous` restates
the frozen C6 hypotheses verbatim — `Continuous u'`, `Continuous u''`, `Continuous f` — and
derives `u' a = 0` from `natural_neumann` by `Continuous.continuousOn`. A user of the frozen
form gets the frozen form.

## D2 — C10 (stretch) carries one extra printed hypothesis: face-family integrability

The frozen C10 writes `∫ θ, ‖u θ b‖² dν`, which requires `θ ↦ ‖u θ b‖²` to be integrable;
the per-ray hypotheses (`∀ θ, Continuous (u θ)`) do not imply it. `angular_face_trace`
therefore carries the printed hypothesis `hface : Integrable (fun θ => ‖u θ b‖²) ν`. Without
it the integral is not defined; with it the frozen inequality (and its single-constant form
`angular_face_trace_frozen`) is proved. C10 is a stretch credit item; C1–C9 stand alone.

## D3 — C5 is delivered as the inequality plus its closure corollary

C5 asks for the trace certificate and the reading "the outer Dirichlet set is closed under
graph-norm limits". `outer_face_trace_bound` is the inequality (SPINE3's `trace_eval_bound`
reused unedited, applied at the OUTER endpoint `b`, where SPINE3's own comment mislabels the
endpoint). The reading is realised as `outer_face_eq_of_graph_zero`: profiles with zero
`L²` and zero `L²`-derivative distance have equal outer-face values, i.e. the outer Dirichlet
datum is well defined on the completion. No stronger claim is made, and nothing is asserted
about the inner face by this certificate.

## D4 — record sources without a commit pin are pinned by content hash

The SPINE4 Lean tree (`closure_2026_12_11/SPINE4_lean_foundations/**`) and
`fable_independent_2026/lean_2026/SOB1/Torus.lean` are **untracked in the shared working
tree** at this base: `git log -1 -- <path>` returns nothing, and the SPINE4 README's integrity
section records the same state for the SOB1 files. This lane read them from the worktree,
never edited them, and pins them by the SHA-256 of the exact bytes read (SOURCES.md; the
build's `qw4s14b_anchors.out` re-hashes all 22 record modules before and after). The tracked
record files are pinned by commit and content hash together.

## D5 — Lean files carry the termination line as a `--` comment

A bare prose line is not a valid Lean command, not a valid Python statement, and not valid
JSON. The `.lean` deliverables (`QW4S14B_Foundations`, `QW4S14B_Boundary`, the three twins and
three controls) end with the termination line as a `-- ` line comment; the two Python scripts
end with it as a `# ` comment; the JSON carries it as its final `termination_line` field. Its
content is verbatim in every case. The captured `.out` files carry `QW4_S14B_DOMAIN BUILD OK`
as the run's result and then the line after a one-line note (`# appended after the run (lane
note, no number changed):`), the same convention as `QW4_HEALTH_CONST`; `REPORT.md`,
`DEPARTURES.md` and `SOURCES.md` end with the bare line.

## D6 — absolute-path scrub and post-scrub scan

The committed `FROZEN_CRITERIA.md` carried one absolute machine path in its header
(the `Repo:` field). A separate path-scrub commit `537a73bb2e` rewrote that phrase
repo-relatively ("the shared repository root (all paths below repo-relative)"); the diff is
one line, and no threshold, statement, hypothesis or lane word changed. Before staging the
result commit, every file of this lane outside `_scratch/` (scratch is not committed) was
scanned for absolute machine-path prefixes (Unix user-home trees and Windows drive roots):
**files scanned: 19; files with absolute machine paths: 0**. The captured build outputs are written with the repository
prefix and `$HOME` rewritten to `<home>`, and the scan confirms no match.

## Not departures, recorded for clarity

- **Zero-space defect.** `defect_exclusion` prints `Nontrivial E` as a hypothesis; the
  zero-space corollaries (`zero_space_no_dense_range`, `zero_space_not_chain_on_shell`) print
  every hypothesis and state the exclusion. `S14b_formdomain.lean` is imported only because it
  holds `trace_eval_bound`; its zero-space witness `SPINE3.formDomain_zero` is never used as a
  hypothesis, and C4's conclusion conjoins `Nontrivial W` with the record's chain.
- **C4's `Nontrivial W`.** It is a conjunct of the conclusion (proved from C2+C3), not an extra
  assumption on the chain; the chain itself is invoked unedited.
- **C6's `hweak` test regularity.** The tests are quantified over profiles with `HasDerivAt`
  data on `uIcc a b`, `ContinuousOn` on `uIcc a b`, and `v b = 0`; no condition on `v a`
  appears anywhere. This matches the frozen "tests v with FTC data and v b = 0".

qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
