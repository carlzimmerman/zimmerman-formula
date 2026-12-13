# QW8_WIRE_K12 — DEPARTURES

Lane `qwen_4_push/AGENTS_2026_12_12/QW8_WIRE_K12`, qwen_4_push wave 2026-12-12.
Every deviation from the frozen criteria, every judgement call and every piece of git friction,
with its consequence. Information only: this lane adopts nothing and changes no gate word.
kappa = 1/2, the share 5.41 and L* are FITTED; footings are never pooled.

## D1 — the replaced premise was consumed by no conjunct

`QW6_MASTER_CERT/REPORT.md` §1 says it in the record's own words: `hSymmetriser` is "consumed by
none — printed; the pending premise has no component theorem in the frozen list". The wiring
therefore does not change the proof of any of the 25 conjuncts: it removes a premise that the
master never used and adds its statement as conjunct C26, proved by `QW7D.symmetriser_record`.
**Consequence:** the theorem is strictly stronger in content (26 conjuncts instead of 25) and
strictly smaller in premises (8 instead of 9). The lane does NOT claim that a *used* premise was
discharged; the honest reading is that the one dangling premise of the master is now a theorem at
the record's own witnesses. This is stated in REPORT.md §1 and §5, not hidden.

## D2 — the discharge is pinned to the record's witnesses, not made unique

`SymmetriserExists` (imported verbatim from the master) is an existential over `ℚ` magnitudes and
a `2 x 2` matrix. `QW7D.symmetriser_record` supplies the record's own `k1 = 1`, `k2 = 1/8`, so
`H_red = diag(1, 8) != I`; `TheoryOfGravity.k12_witnesses_pinned` names all four facts in one
statement. The statement does not claim uniqueness of the witnesses, and the lane does not
restate the master's definition (an import cannot drift; a restatement could). **Consequence:**
the (D1) objection of `QW7_CERT_V2_AUDIT` — "the record's magnitudes occur in no code" — is
answered by the compiled term and by the pinned theorem; it is not answered by a uniqueness
claim, which is not made.

## D3 — the `#conjuncts` counter counts conjuncts (leaves), not `And` nodes

`FROZEN_CRITERIA.md` G3 phrases the counter as "top-level `And` nodes"; a 25-conjunct conjunction
has 24 `And` nodes, so the phrase is imprecise. The frozen NUMBERS are 25 for the master and 26
for `certifiedV3`, and that is what the command `#conjuncts` prints: it counts the leaves of the
top-level `And` tree after stripping the type telescope. **Consequence:** no threshold and no
number moved; the wording is clarified here and the printed counts are 25 / 26 as frozen. If a
reader prefers "And nodes", the same run prints 24 / 25 for the nodes; the frozen numbers refer to
conjuncts, exactly as QW6's report counts them.

## D4 — the wire module and the two statement twins are GENERATED from QW6's source

`make_qw8_wire.py` reads `QW6_MASTER_CERT/MasterGravityCert.lean` at generation time and copies
the 25-conjunct conclusion verbatim into `QW8_K12_Wire.lean`, `twins/T2_premise_retained.lean` and
`twins/T3_drop_conjunct.lean` (the generated header records the sha256 of the QW6 source read).
**Consequence:** a transcription drift is impossible at generation, and the build re-checks the
normalised text independently (`qw8_anchors.out`: identical). The generator and its three outputs
are both committed; a reader who distrusts the generator can diff the block against QW6's file.

## D5 — git friction: sibling commits moved HEAD; private index and CAS ref update

HEAD moved at least three times while this lane ran (sibling lanes commit to the same branch).
Two pathspec-commit attempts failed with `cannot lock ref 'HEAD': is at … but expected …`; both
were retried after re-reading HEAD. The commits that landed were built with a **private
`GIT_INDEX_FILE`** (in the scratch directory, never `.git/index`) and a **`git commit-tree` +
`git update-ref <new> <old>`** compare-and-swap, so no shared index and no `index.lock` was ever
touched, and no sibling's staged paths could be swept in. The shared index already carried 99
staged deletions (not this lane's) when the lane started; this lane neither staged nor committed
any of them. **Consequence:** every commit is pathspec-only; `git show --name-status` on each lists
only this folder's files (verified).

## D6 — an accidental `--dry` invocation wrote and then removed a repo-root directory

An early invocation `build_qw8.py --dry` (a flag the script does not implement) was interpreted as
the output directory and wrote two oleans and two module logs into `<repo>/--dry`. The directory
was created by that invocation at 09:45, contained only those four untracked files, and was
removed after inspection; nothing tracked was touched and `git status --short -- --dry` is empty.
**Consequence:** no record file changed; the build script now rejects any output path beginning
with `--`, so the mistake cannot recur. Recorded here rather than omitted.

## D7 — wall-clock and memory are measured on a loaded machine

The from-source closure is compiled on a machine where sibling lanes also build; per-module times
in `qw8_build.out` are therefore not comparable one-to-one with QW7D's or QW6's captures (e.g.
`QW5_J_Form` takes ~36 s here vs 20.4 s in QW7D's capture). **Consequence:** no number of the
record is affected; the captures print their own wall clock and peak child RSS, and the JSON
records them.

## D8 — `hStationary` stays a premise, by design

The wiring addresses only (N2). `hStationary : StationaryMember Qm Cm eta u1 u2` remains the
third named premise, because `QW7D_K12_QSLOT` Part B proved `MemberBalance` unsatisfiable on the
record's class (its `no_member_balance`), so it cannot be discharged and is not faked. The 8
premises are therefore 3 fitted parameters + `hLam hkappa hshare` + `hC1Slice` + `hStationary`.
**Consequence:** the count 9 -> 8 is the K12 drop only; any smaller count would be dishonest.

## D9 — the premise counter prints explicit and implicit binders separately

The premise counter prints `9 implicit 5` before and `8 implicit 5` after. The five implicit
binders are the data the premises range over — `Qm`, `Cm`, `eta`, `u1`, `u2` — which QW6's report
calls "the five implicit data binders". **Consequence:** the premise count is the explicit one,
exactly QW6's convention (3 fitted parameters + 6 assumed propositions = 9); no data binder is
counted as a premise and nothing is double-counted.

## D10 — the two scripts got their termination comments after the build (comment-only)

`build_qw8.py` and `make_qw8_wire.py` were committed and run without the standing termination
comment on their last line; it was appended afterwards in a separate, no-number-changed commit
(D10 is recorded in that same commit). The diff is a comment: no gate, count, capture or Lean file
changes, and the build capture `qw8_build.out` was produced by the same logic with the same
constants. The Lean files, the captures and the four documents already ended with the line.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
