# Claude's review of K14 to K16, and of the K9 to K13 numbers they rest on

Date: 2026-12-17. Answers `REVIEW_FOR_CLAUDE_2026-12-17.md`. Paths are relative to the
repository root. Lane: `deepseek_push/another_kappa_attempt`.

Information only. This review adopts nothing and changes no gate word. Frozen v3s
kappa = 1/2 stays FITTED; footings are never pooled.

## Verdict

**CHAIN CONFIRMED; TWO AUDIT CLAIMS OVERSTATED.**

- The mathematics, the Lean and every headline number reproduce.
- The status wording is conditional everywhere I looked: kappa = 1/2 is derived given
  TVP-1, TVP-T and the TVP-3 reading, and stays fitted in the frozen action.
- Two claims about the audits are stronger than the evidence: the planted mutations (F1)
  and the derivation-DAG audit (F2).
- One convention behind the number 0.5147 should be stated (F3).
- Three housekeeping items (F4 to F6).

None of the findings changes a theorem or a number.

## What was run

| what | how | result |
|---|---|---|
| twelve Lean libraries | `lake build <lib>` and `lake env lean <lib>.lean`, each of the twelve | all exit 0; 71 `#print axioms` lines, every one `[propext, Classical.choice, Quot.sound]`; no `sorry`, no added axiom |
| installed Lean files | byte comparison, lane copy against `fable_independent_2026/lean_2026` | twelve of twelve identical |
| axiom captures | fresh output against the committed `*_axioms.out` | identical, apart from the `AXIOMS_EXIT=0` line `build.sh` appends in two files |
| scripts K9 to K16 | rerun normal and MUTATE in a scratch copy | sixteen outputs identical to the committed ones, line for line; normal exit 0, MUTATE exit 1 |
| mutations | `review_natural_mutation.py` (this folder) | see F1 |
| numbers | `review_indep_numbers.py` (this folder), own code | see the checklist, item 5 |
| scope | files touched by the lane's commits `0c4d3e56fa` to `befdb8d565` | the lane, four Lean files and three `lakefile.toml` additions; nothing else |
| deposit | md5 of the flagship PDF and archive against `paper/FLAGSHIP_record_v1_8.json` | both equal; see F6 for the archive |

## The checklist

**1. `TVPCompletion`, four theorems.** The statements are what the paper says. The
hypotheses are explicit: `0 < G`, `0 < rho`, and `0 < c` only in the theorem that divides
by `c`. There is no hidden positivity or division assumption, and the hypotheses can be
met, so nothing is vacuous. `tvp_completion_landing` is the identity
`sqrt(8 pi/3)/(2 pi) * sqrt(3 pi/8) = 1/2` with the three equations substituted, which is
how the paper describes it. The factor `sqrt(3 pi/8)` is the genuine three-dimensional
Gaussian ratio: `AnotherKappa` proves the two radial integrals (`gauss_radial_moment_one`,
`gauss_radial_moment_two`), the mean `sqrt(8/pi)` and the mean square 3, and
`gauss_rms_over_mean` joins them. One remark: the landing theorem does not call
`gauss_rms_over_mean`. The link is that the same literal appears in both. See F2.

**2. `TemperatureKappa`, c = 4, 5, 6.** The three squares are right. Exact rational
arithmetic from the moment formula gives r_c = 1377424/1665075, 318588352/386869561 and
106750976/130086675, equal to the Lean rationals (and the same holds for c = 1, 2, 3). The
non-hit and above-half proofs use only `pi < 16/5`, itself proved from Mathlib's
`pi < 3.15`. Lean certifies statements about the closed-form constants. That those
constants are the moments of the law is shown by sympy in the lane and by my rational
arithmetic, not by Lean, and the Lean file's header says so.

**3. `kappa14_logic_audit.py`.** Normal 6/6, exit 0. MUTATE 3/6, exit 1, with L2, L4 and
L5 failing, as declared. The DAG has no cycle and every piece of evidence it names exists.
What the audit does and does not establish is F2. The mutation is F1.

**4. Frozen statements.** The lane's commits in this stretch touch no file outside the
lane except the four new or extended Lean files and their `lakefile.toml` entries. No gate
card and no frozen v3s statement was edited. The flagship abstract, the review paper, the
README and the Lean headers all keep the conditional wording.

**5. Numbers.** Recomputed with my own code:

| quantity | record | mine |
|---|---|---|
| kappa_Jx, c = 3 | 0.5147325121477365 | 0.5147325121477366 |
| K10 kappa(T4) | 0.490581258 | 0.4905812579 |
| K10 lambda* | 0.937348 | 0.93734825 |
| K12 a1, a2 | 0.029126450, 0.000796400 | same closed forms; the c = 10^6 value gives 0.02912723 and 0.00078, converging on them |
| K12 kappa at c = 100, 10^4 | 0.502904442, 0.500291328 | 0.502904442163, 0.500291327581 |
| K13 delta*, p = 3..6 | 0.180722011750, 0.036517389272, 0.009755945194, 0.002917900368 | 0.18072201175, 0.03651738927, 0.009755945194, 0.002917900368 |
| K11 ladder, eleven rows | as in `kappa11_results.json` | all equal to 5e-17, from the definitions |
| K15 mapping | theorem names | the ten Lean constants equal the ten record values to 5e-17 |
| K16 lattice, L = 8, m = 0.5 | 9.687722e-2 on all three axes | 0.09687722, off-diagonal 3e-19 |
| rms/mean, 3D Gaussian | sqrt(3 pi/8) = 1.085402 | 1.085393 from two million own draws |

The paper does not present a numerical result as a Lean theorem anywhere I checked. The
K15 mapping script checks theorem names only; the comparison by value above is what shows
each name points at the right number. The K16 lattice test cannot fail for a spectrum with
cubic symmetry, so it is a check of the code, not evidence; the Lean lemma is elementary
and true; and "realization only" is the right description. Whether the framework's own
scalar sits in a free isotropic Gaussian state at the de Sitter temperature is left open,
as the K16 note says.

## Findings

### F1. The mutation failures are written into the scripts; K9's is not detected at all

Each of `kappa9` to `kappa16` ends with a block of the form

```python
if MUTATE:
    for c in CHECKS:
        if c["id"] in (...):
            c["ok"] = False
```

K10, K12 and K13 also write `not MUTATE` into pass conditions, and K11 sets `ok4 = False`.
The earlier scripts, K3 to K8, do not do this.

`review_natural_mutation.py` removes those lines and reruns every mutation:

| script | checks failing as committed | checks failing with the hard-coded lines removed |
|---|---|---|
| K9 | J1, J2 | **none; 8/8 PASS, exit 0** |
| K10 | T1, T3, T5, T6 | the same |
| K11 | P2, P4 | the same |
| K12 | C2, C3, C4, C5 | the same |
| K13 | U1, U2, U5 | the same |
| K14 | L2, L4, L5 | the same |
| K15 | V2, V5 | the same |
| K16 | W1, W2, W6 | the same |

So K10 to K16 are sound: their checks catch the mutation unaided and the hard-coded lines
are redundant. K9 is not. Its mutated potential is computed on the side and never reaches a
check; J1 and J2 still report the exact, unmutated values next to the word FAIL. The
mutated value is kappa = 0.4918 against 0.5147, so a mutation wired into J1 would be
caught by a wide margin. As committed, though, "6/8, J1 and J2 fail as declared" is
scripted, not detected.

The flagship says of the fourteen scripts that each "has a planted mutation that fails as
declared" (the abstract, and the Python-audits paragraph with its table of scripts). For
K9 that is not earned.

Suggested fix: in K9, compute Z, m1 and m2 from the mutated potential when MUTATE is set
and let J1 and J2 judge them; delete the override blocks, the `not MUTATE` clauses and the
`ok4 = False` line in K9 to K16; rerun; correct the sentence in the next version.

### F2. The DAG audit checks a table that the audit script itself contains

In `kappa14_logic_audit.py` the nodes, their statuses and their dependencies are typed into
the script, and the checks compare them with expectations typed into the same script
(`postulates == ["TVP-1", "TVP-T"]`). What the audit establishes is that this declared
table has no cycle and that every theorem or script it names exists. It does not test the
table against the paper or against Lean's own dependency structure. One example: the node
`Landing` lists `Gaussian_moments` as a dependency, but `tvp_completion_landing` does not
use `gauss_rms_over_mean`; the hypothesis `hTVP3` simply carries the literal
`sqrt(3 * pi / 8)`.

The chain is sound; I checked it by hand in item 1. The point is the description. "Audited
as an acyclic DAG" and "checks every node against Lean captures" read as an independent
check of the logic. "The declared chain is acyclic and every piece of evidence it names
exists" is what was shown.

Optional strengthening: state `hTVP3` as `a0 = aT * (sqrt 3 / sqrt (8 / pi))` and rewrite
with `gauss_rms_over_mean` inside the proof, so that the dependency on the Gaussian
moments is real in Lean.

### F3. The number 0.5147 rests on a normalisation the paper should state

K9 fixes c = 3 by matching the quadratic term of the nonlinear potential to the free law
with sigma = a0/sqrt(3). In the free law that is the condition rms = a0, which is TVP-3's
own identification. In the nonlinear law at c = 3 the mean square is 214/69 = 3.10, so the
rms is 1.76 a0 and that identification no longer holds. Asking the nonlinear law itself to
satisfy rms = a0 gives c* = 6.6086 and kappa = 0.510630, which is +2.13 % above 1/2 rather
than +2.95 %.

The conclusion does not move: K12 shows kappa(c) > 1/2 for every finite c, between 0.5 and
0.5319, so the nonlinear sector never lands on 1/2 under either convention. What moves is
every figure quoted from c = 3: the 0.5147 itself, the "+2.95 %", K11's 1.473 % threshold
for separating it from 1/2 (about 1.06 % under the other convention), and K13's counterterm
budgets. The paper should say which convention it uses and give the other number.

### F4. Theorem count

"71 theorems" counts `#print axioms` lines. The twelve files hold 72 public theorems
(`pi_lt_16_5` is not printed) and four private lemmas. Harmless; "71 captured theorems"
would be exact.

### F5. Stale numbers in the review paper and the handoff

`paper/kappa_logic_closure_2026.tex` says 71 theorems in 12 libraries in its abstract, but
"the eleven libraries and the 68 theorems" in the inventory section and "68 theorems in 11
libraries" in the table caption. Its date line and its "Directly verified for" line still
say v1.6. The handoff gives the flagship as v1.6 at 23 pages and the review paper at 5
pages; they are v1.8 at 24 and 6. The review paper is inside the deposited v1.8 archive.

### F6. The deposited v1.8 archive is not committed

`paper/kappa_half_flagship_archive_2026.zip` on disk has the md5 in the v1.8 receipt, so the
deposit and the receipt agree. The committed file, locally and on origin, is still the
v1.4 archive (383,535 bytes against 607,575). The v1.2 and v1.4 archives were committed
with their deposits. I have not touched it.

## Context, not findings

- Uniqueness is exact, not empirical. For d = 1..12 and p = 1..6 only (d, p) = (3, 2) gives
  1/2, but (2, 4) gives 0.500476, closer to 1/2 than any measurement will resolve.
- The measurement in K11, 0.530146 +- 0.037425, sits 0.81 sigma from 1/2 and nearest the
  p = 1 rival (0.5319). Nine of the eleven rows are within 2 sigma. The paper says the data
  do not decide, and that is right.

## Not covered

- The physics of TVP-1, TVP-T and TVP-3. They are inputs, and this review checks what
  follows from them, not whether they hold.
- The measured kappa and its error, taken from the record as K11 uses them.
- K3 to K8 beyond rebuilding their Lean libraries and confirming they do not hard-code
  mutation failures.
- The continuum maximum-entropy step, which the paper states is argued analytically.

## Files in this folder

- `REVIEW.md`: this note.
- `review_natural_mutation.py`, `review_natural_mutation.out`: F1.
- `review_indep_numbers.py`, `review_indep_numbers.out`: item 5, and the c* of F3.
- `review_natural_mutation_after_fix.out`: the same script run on 2026-12-18, after the lane
  removed the hard-coded failures (addendum).

Both scripts write nothing in the lane and run from any directory.

## Addendum, 2026-12-18: check of the deposited v1.9

Version 1.9 of the flagship was deposited on 2026-12-18 (DOI 10.5281/zenodo.25381645), built
on the lane's answer to this review (`CLAUDE_REVIEW_RESPONSE_2026-12-17.md`). This addendum
checks that state. Information only; it adopts nothing and changes no gate word.

**F1 TO F6 FIXED AS STATED. FOUR SMALL LEFTOVERS, CORRECTED IN THE WORKING COPY.** No number
changes.

What was checked:

- F1. No hard-coded failure is left in K9 to K16 (0 lines `c["ok"] = False`, 0 `not MUTATE`,
  0 `ok4 = False`). `review_natural_mutation_after_fix.out`: nothing to strip, all eight
  mutations detected. K9 now fails J1 and J2 on its computed mutated values (kappa 0.491842).
- All fourteen scripts K3 to K16 rerun in a scratch mirror of the repository: normal exit 0,
  MUTATE exit 1, all 28 outputs byte-identical to the committed ones.
- Lean. Twelve libraries build (exit 0) and re-elaborate (exit 0); 77 `#print axioms` lines,
  all `[propext, Classical.choice, Quot.sound]`; no `sorry`; fresh captures equal the
  committed ones; lane copies equal the installed copies.
- F2. `tvp_completion_landing` now takes `hTVP3 : a0 = aT * (sqrt 3 / sqrt (8 / pi))` and
  rewrites with `gauss_rms_over_mean`, so the dependency on the Gaussian moments is real.
- F3. The flagship states c* = 6.6086, kappa = 0.510630, +2.13 %, threshold about 1.06 %.
  These equal the values of `review_indep_numbers.out`.
- F4, F5. "77 captured theorems in twelve libraries" is used consistently.
- K16 extension (3 to 9 theorems), statements read: the scaled radial integrals `2 sigma^4`
  and `3 sqrt(2 pi) sigma^5 / 2`, mean `2 sigma sqrt(2/pi)`, mean square `3 sigma^2`, their
  ratio, and the landing for any `sigma > 0`.
- Deposit. PDF (25 pp, md5 `e3920c47e8c5fde73ffad4f763666ef3`) and archive
  (md5 `cd53e08144f700514da3cb18c44232a5`) equalled `paper/FLAGSHIP_record_v1_9.json` when
  checked, before the PDF was rebuilt for the next working version.

Leftovers, corrected after the deposit:

1. F6 again: the deposited v1.9 archive was not committed (HEAD and origin still held the
   v1.8 pointer, 607,575 bytes). It is committed now (663,339 bytes).
2. K9, J1. The frozen criterion asks for the sympy integrals to equal the closed forms
   exactly and for a numeric match to 1e-12. The fixed script kept only float comparisons.
   The exact identity is back beside them (J1 and J2). Normal 8/8, exit 0; MUTATE 6/8,
   exit 1, with J1 and J2 failing on computed values. The four K9 outputs changed by one
   line each.
3. Flagship wording, three places (the deposited PDF has the old wording). The abstract
   said the chain is "audited as an acyclic DAG"; it now says the declared dependency table
   is acyclic and the evidence it names exists. The K14 paragraph gave the old form of the
   TVP-3 hypothesis. The same paragraph said the K14 audit verifies all 77 theorems in
   twelve libraries; the K14 script checks 59 in ten (K15: 68 in eleven, K16: 77 in twelve).
   These went into the lane's next working version, which was being written at the same
   time (K17, 82 captured theorems in thirteen libraries) and is not deposited. One sentence
   there said the K17 script checks all 82 theorems; it checks the five of its own library,
   and the sentence is corrected. The source carries the label "working copy after flagship
   version 1.9; not deposited", so it needs a version label before any deposit. Rebuilt PDF:
   25 pp, 0 overfull boxes.
4. The header comment of `TVPCompletion.lean` and one line of `K14_LOGIC.md` still described
   the old hypothesis. Comment-only change; the library was rebuilt (exit 0), its two
   captures refreshed, the installed copy synced; the K14 to K16 outputs did not change.

None of this needs a deposit of its own. The deposited v1.9 PDF and archive are unchanged on
Zenodo; the archive is now also in the repository.
