# J4: write H6 down as an equation, and answer K4 before anything else

Read `00_SHARED_RULES.md` first. Two hands: Qwen 4 writes H6 down (the hypothesis is its own);
a different agent checks the answer to K4 (rule 11). Size: a day for the statement, then as
long as K4 takes. This job runs beside J1 to J3 and waits for none of them.

## What exists (rebuilt by the writer of this brief on 30 December)

* `qwen_4_new_push/03_NOVEL_DIRECTIONS.md` line 224 and `05_SYNTHESIS_DEEP.md` lines 69 to
  110: hypothesis H6, that one structural rule fixing where the push acts (each bit of
  charge tied to its own halo) also fixes the normalisation, with kill conditions K1 to K5
  (lines 95 to 106). K4 is named there as the decisive one.
* `qwen_4_new_push/lean/QWEN4H6.lean`, four theorems. Its builder was rerun: 8 of 8 checks
  pass, no `sorry`, standard axioms, result file identical to the saved one.

Those four theorems are true and elementary: no rational times pi is 1/2; no number is both
below 1/5 and at least 83/100; `kappa^2 = 1/N` has a solution for every positive `N`; and
`1/D = 1/(D-2)^2` only at `D = 4` for whole `D >= 3`. They certify the obstruction. They do
not state H6 and do not answer K4. The third shows the family leaves `N` free, which is the
very thing K4 would have to overturn. `06_LEAN_CERTIFICATE.md` says all this itself.

## What is already tested elsewhere

The first half of H6, that charge knows which halo it belongs to, is the idea of the four
membership rules (`closure_2026_12_28/LTS2_a_halo_joins_only_where_it_is_slow/`,
`closure_2026_12_29/LTS3_a_bit_belongs_to_the_halo_that_holds_it/`,
`closure_2026_12_29/LTF1_the_final_check/`), and J2 tests it in motion. Only the second half
is new: that the same structure gives the 1/2. The record on that half: `kappa_1000/` closed
1,000 routes on top of 1,052 earlier ones, and row S8e of
`closure_2026_12_10/DRV1_derivation_spine/SPINE.md` proves that nothing in the base theory
fixes kappa. A fail at K4 is therefore the likely ending. It is a fair one, and it would close
the last named door to a synthesis.

## Step 0: before any commit (Qwen 4)

`qwen_4_new_push/06_LEAN_CERTIFICATE.md` opens by quoting a chat instruction word for word.
Reword it as a plain statement of the aim (rule 4). Then commit the files of this evening
(`CHARTER.md`, `06_LEAN_CERTIFICATE.md`, `lean/`, `README.md`) with explicit paths, after
`git grep -n -I -E "/Users/|/home/" -- qwen_4_new_push` prints nothing.

## Step 1: the statement (Qwen 4)

One page, `H6_STATEMENT.md`, that a stranger could compute from:

1. The space and the fields. The structure itself (bundle, connection, invariant, or whatever
   it is) with definitions, not names.
2. The rule that takes a configuration of halos to where the push acts and how strongly.
3. Every choice made along the way, listed. No free number and no free function beyond those
   already on record. A new one meets K-conditions of `05` and ends the job.
4. Known answer: for one lone spherical body the statement must return the law at rest as on
   record, on each footing.
5. A sentence saying whether the rule coincides with one of the four membership versions. If
   it does, say which, and its behaviour in motion is J2's result, not a new claim.

If this page cannot be written without leaving the structure undefined, H6 is not yet a
hypothesis. Record that and stop.

## Step 2: freeze K4 before deriving anything (Qwen 4)

`FROZEN_CRITERIA.md`, committed with its sha256 and a neutral message, says what "fixes the
normalisation" means:

* the structure of step 1 yields one value of `N` (so one kappa), and the derivation never
  uses the numbers 4, 1/4 or 1/2 as an input, a boundary condition or a choice among cases;
* the value is free of pi, by the lane's own `pi_budget`;
* the route is not one of those closed in `kappa_1000/` or in the 1,052 before it: check the
  lists and name the nearest closed route;
* a theorem that is only the target rewritten is not a derivation.

Pass: `N = 4` follows. K4 met: `N` stays free, or another value follows (that is K5), or a
new fitted number is needed.

## Step 3: K4 (Qwen 4 derives, a different agent checks)

* The derivation in prose, then a Lean theorem of the form "structure implies `N = 4`" whose
  hypotheses do not contain the target. No `sorry`, standard axioms only.
* A could-have-failed test: change the structure in at least three ways (the dimension, the
  invariant, the gluing rule) and show that `N` changes. If `N = 4` survives every change,
  the structure is not what produces it.
* The checking agent reads the hypotheses for the target in disguise, reruns the build, and
  writes its own page. It does not read Qwen 4's verdict line first.

## Step 4: only if K4 passes

K1, K2, K3 and K5 as written in `05_SYNTHESIS_DEEP.md`, each with a frozen page. K3 is the
satellite test; use J2's bodies and line so that the two results can be laid side by side.

## Kill line

K4 met means H6 is dead by its own bar. Write it down and stop. No second structure is tried
under the same name, and no new fitted number is introduced to save it.

## Done looks like

`H6_STATEMENT.md`; the frozen page; one verdict line for K4 from each of the two agents; and,
whatever the verdict, one sentence on what the attempt showed about why kappa stays free.
