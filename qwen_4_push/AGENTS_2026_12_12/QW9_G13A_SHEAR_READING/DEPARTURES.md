# DEPARTURES — QW9_G13A_SHEAR_READING

Each entry names the departure, when it was written, what it changes and what it does not. No departure
changes a threshold, a cell, a word or an acceptance rule. `kappa = 1/2`, 5.41 and `L*` FITTED; footings
never pooled; adopts nothing; changes no gate word.

## D1 · FROZEN_CRITERIA wording clarification (commit `d2726c7334`, before any script or number)

The §5 table prints **seven rows for five tests**: A1 and A2 are each split into two parts. The
clarification adds "(part 1 of test A1)" to the A1a row and one sentence after the table ("the five
tests are A1, A2, A3, A4, A5; A1 and A2 are each split into two parts and every part must pass").
Written and committed **before** any script, candidate row, number or output existed in the folder.
No pass condition, threshold, cell, word or acceptance rule changes; the original freeze commit is
`190454f247`.

## D2 · ESH1 stores one form B cell set (written before the label run)

`esh1_results.json` carries `HZ_combined/formB` for **canonical only** (`canonical|0.034|0.672`,
`canonical|0.034|0.686`, `canonical|0.0615|…`). ESH1's own check says the alt form-B profile is
identical: `checks.footing_alt_vs_canonical_maxrel = 0.0` (read by `se_label.py` and printed in
`se_label.out`), and its RESULT states "form B is identical on both footings". The lane prints **one**
ESH1 row and says so; it does not invent an alt cell and does not pool anything.

## D3 · ZN4's committed run stores canonical cells only (written before the label run)

`zn4_results.json`'s `runs` block has no alt cell set. The **alt KiDS-1000** cells used in the label
(`+4.407494 / +4.069612`) are read from `klc1.json`'s `primary.alt.kids1000`, which KLC1 itself
reproduced from the RTG13 cache to `|dZ| 0` (KLC1 K0, `KLC1` RESULT "Controls"). The canonical cells are
recomputed here from ZN4's own `meas/pred/s` (K0, exact). No alt cell was recomputed in this lane; the
provenance is printed in `se_label.out`.

## D4 · Scan counts drift with concurrent sibling commits (written before the scan ran)

Several sessions commit to `main` while this lane runs, so the hit counts and the `G-OUT-M3` file list
change between two runs. Control C6 therefore compares **config sha256** (identical) and attributes
every added path by `mtime >= started_unix` of the first scan, and forbids removals (nothing is deleted).
The committed numbers are those of the run recorded in `se_scan.json` (`started_unix`); a different run
number is not an error and is not repaired.

## D5 · Independent lanes' numbers stay in their own statistics (standing)

ESH1, CAG4, OCS1R, SPL1 and CAG2 are quoted in **their own** statistic and cells (dex levels, r_out,
L_S, shape r). None is converted into a G-OUT-M3 `Z`, and none is pooled with another. Where ESH1's
cells are run through "the same `|Z| <= 2` rule", that is a rule application to **its own** Z, printed
as information (`se_label.out`); it is not a G-OUT-M3 label.

## D6 · The candidate table is curated by reading (standing)

The frozen token scan only navigates; the graded artifact is `se_candidates.json`, where every graded
field carries a quote that must be found verbatim. Consequence, stated: the printed navigation subset
(`se_scan.out`, 46 files) does not contain `ESH1` or `CAG4` because those files write "row 20"/"M3" and
not "G-OUT-M3". They are in the graded table because they were read, not because a token found them.
No row is in the table without a validated quote, and no row is out of it because a token missed it.

## D7 · RT20's physical bin numbers are quoted, not recomputed (standing)

The 2.06-3 Mpc bin values (39.2 ± 3.8 M_sun/pc² data, 22.6 form B) are read from RT20's committed
RESULT. This lane holds no shear data and re-extracts nothing; only the arithmetic on those quoted
numbers (the PASS edge 30.2, the 8.3 error, the 4.37σ gap) is computed here, by `se_absence.py`.

## D8 · `closure_2026_11_19/LEAD_CALL_2026-11-19.md` is untracked (found while writing SOURCES)

`git ls-files` does not know that file: it is untracked in the worktree. It was read for orientation
(the ESH1/CAG4 pointers) and is **not relied on for any number, quote or graded field**; every claim it
suggests is carried by a committed file (ESH1, CAG4, OCS1R, SPL1, CAG2 RESULT files, all pinned in
`SOURCES.md`). It is listed in `SOURCES.md` as untracked, and nothing was done to it.

## D9 · Stale shared index: pathspec-only repair inside this lane (after the result commit `32ba15ea39`)

The shared `.git/index` is stale relative to `HEAD`: after this lane's result commit it held **365**
staged deletions across the repo (other lanes' recent commits included, e.g.
`QW10_CLOSURE_MACHINE.md`, `QW7D_EFE_BINARY/…`), because commits land through private
`GIT_INDEX_FILE`s while the shared index is never refreshed. For **this lane's paths only** the index was
restored from `HEAD` with `git reset -q -- qwen_4_push/AGENTS_2026_12_12/QW9_G13A_SHEAR_READING`
(pathspec only; no other path touched; no `index.lock` deleted; one retry loop, succeeded on the first
free attempt). No file content, number, word or record file changes. The other 364 stale entries are
**not** this lane's to repair and are left exactly as found; a sibling committing through the shared
index would sweep them (and would have swept this lane's folder too), which is the known shared-index
hazard, not this lane's finding. Worktree copies of the committed artifacts were left byte-identical to
`HEAD` (`se_check.json` was restored from `HEAD` after the post-commit re-run changed only its
`checked_unix` timestamp).

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing;
changes no gate word.
