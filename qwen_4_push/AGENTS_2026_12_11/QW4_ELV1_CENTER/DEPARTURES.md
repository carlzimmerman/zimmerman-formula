# QW4_ELV1_CENTER — DEPARTURES (QD1..QD4)

Lane QW4_ELV1_CENTER, wave 2026-12-11. Under the committed frozen criteria `FROZEN_CRITERIA.md`
(commit 3b39241092 — see QD4). Carl's decision (2026-12-11). Information only: adopts nothing, changes
no gate word. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

**QD1 — Item 1 (C-d) delivered as OPEN (step), not PROVED.** The frozen criteria's frozen route has
three stages: (a) slice differentiation with the medium held at the fixed spatial point, (b) the
pointwise conservation law off the centre and an a.e. congruence, (c) the excision of the centre from
the divergence integral. Stage (c) is proved in this lane in full generality (`flux_integral_zero`,
`QW4EC_Centr.lean`), including the cutoff, the two error estimates and the eps → 0 limit; the
slice-differentiation lemma in the form C-d needs it is also proved (`hasDerivAt_sliceIntI_cont`), as
is the continuity of the formal time derivative `dEdt` (which contains no derivative of the medium).
The two lemmas that connect them — `hasDerivAt_eDen_gal` (the pointwise slice derivative equals
`dEdt`) and `pdi_eDen_zero` (the formal ∂_t formula) — were written and repeatedly revised but did not
compile within this run's budget; the failures were Lean tactic failures in the derivative bookkeeping
(a `pow (2-1)` normal form and a `simp` that reorders the factor 1/2), not a mathematical obstruction.
They were removed from the delivered modules rather than left as `sorry`. The energy-conservation
hypothesis `hcons` of `growth_bound_galaxy` is therefore NOT supplied; A6's word (galaxy energy
conservation OPEN at the centre) stands.

**QD2 — The k = 0 witness (W1) was not attempted.** The criteria list it as a byproduct; the run's
budget went to item 1's excision and to the twins. The witness's ingredients (a smooth compactly
supported bump, `SuppKI`, time-independence) are standard, but the Lean certificate is not written.
Word: NOT EVALUATED.

**QD3 — M-c outcome B is script-exact only; its Lean certificate is OPEN.** `explore_bulk.py`
refutes four candidate radial families at explicit rational parameter sets and grid points with
sympy (all numbers in `explore_bulk.out`, each with its hypothesis set), and the structural reason is
identified (the radial-derivative term's sign tracks p′ and q′, which change sign at r = R0; a second
failure of the ψ² coefficient appears at large r because the medium decays like 1/r). The frozen M-c
asks additionally for a Lean certificate of a strictly negative `bulkG` at an off-centre point with
explicit jet data. That needs the derivative tensor of `galG` at an axis point (differentiating the
explicit C-a form), which this run did not write. No bulk value is asserted in Lean. The lane therefore
reports "outcome B at script level; Lean certificate OPEN (step)" rather than claiming M-c as frozen.

**QD4 — Provenance observation, not an edit.** `FROZEN_CRITERIA.md` is committed (it is tracked and no
untracked copy exists), but `git log -- <folder>/FROZEN_CRITERIA.md` shows it inside commit 3b39241092,
whose message belongs to a sibling lane (QW4_HEALTH_CONST). The file's own text states it was
committed alone before any script, number, Lean file or build output existed here; this lane kept that
ordering (FROZEN_CRITERIA.md existed and was committed before `QW4EC_Form.lean` etc. were created).
No sibling file was edited; the lane's result commit is pathspec-only over this folder.

**Non-departures.** No hypothesis was added to any frozen statement; no record file, lakefile, root
`ELV1.lean`, DRV1 file or other lane's folder was touched; no number was fabricated; the four twins
each fail on content and their controls compile (captures in `qw4ec_twins.out`). `explore_bulk.py` is
declared a search instrument: nothing enters the record on its authority alone.

qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never
pooled; adopts nothing; changes no gate word.

**QD5 — Peak-memory label in `qw4ec_build.out` (format string only).** The captured line prints the
Darwin `ru_maxrss` value (BYTES on macOS) with a "(%.3f GB)" factor computed as bytes/1e6 in this
run's script, so the capture reads "3148201984 bytes (3148.202 GB)". The measured value is
3,148,201,984 bytes = 3.148 GB; the byte count is correct and is the number to quote. The script is
corrected (bytes/1e9, and the unit is printed) for any rerun; the capture was not edited after the
fact.

qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never
pooled; adopts nothing; changes no gate word.

**QD6 — Commit provenance: the lane's files landed inside a sibling's commit.** This lane staged its
full pathspec list (23 files, listed explicitly, `_scratch/` excluded) and, before it could commit,
the shared index was committed by a sibling: `189b35c0c3` carries the QW4_CHART_DENSITY result message
and, because it took the whole index, it also carries this lane's staged files. Verified afterwards:
`git ls-tree -r HEAD` lists all 23 lane files and their content matches the working tree
(`git status` shows only `_scratch/` untracked here), so nothing of this lane is missing or altered;
no sibling file was edited and the sibling's own files are theirs. This lane's result commit is made
on top of that commit, pathspec-only over this folder, and re-states the verdicts; it changes no
number. The same mechanism explains QD4 (FROZEN_CRITERIA.md's pin being a sibling-messaged commit).

qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never
pooled; adopts nothing; changes no gate word.
