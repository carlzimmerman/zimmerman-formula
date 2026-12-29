# The Push Must Beat the Weight by s^2/a0: files of the proof

Beside the note of the same name (version 1.0, Carl P. Zimmerman, Briar Creek Tech). AI-assisted research programme; not peer reviewed.

**What is proved.** For round galaxies at rest in Einstein's gravity, filled with a cold fluid that pushes harder than it weighs: v^4 = G M a0 holds, as closely as one likes at weak enough pull and slow enough stars, exactly if s - Q(s) = s^2/a0, but for smaller terms, as s goes to 0. In Lean: `law_iff_equal` in `proof/NCC1_Main.lean`; the definitions are in `proof/NCC1_Statement.lean`.

| folder or file | what is in it |
|---|---|
| `proof/` | the 18 Lean files, `NCC1_MUTATE.lean` (seven wrong proofs and a planted gap, all of which must be caught), `build.py`, the logs of 25 December, the frozen criteria, the result page, the 19 checks outside Lean (`ncc1_known.py`) |
| `lean_2026/` | the versions of Lean and of its library Mathlib |
| `note/` | the source of the note, and a script that checks its numbers and names |
| `rebuild.out` | the compile made for the note, 28 December, with the sha256 of every file compiled |
| `SHA256SUMS` | the sha256 of every file here |

**To check the proof yourself.** Install Lean through `elan`. Copy `lean_2026/` to a new folder and run `lake exe cache get` in it (this fetches Mathlib already compiled). Then, from the top of this archive:

    python3 -I proof/build.py whole PATH_TO_THAT_FOLDER

It compiles every file from source into an empty folder, looks for gaps, prints the axioms of every theorem, tries the wrong proofs and runs Lean's separate checker. It must end with `ACCEPTED: whole`. `changed` in place of `whole` alters premises and targets in twelve places; each time the same proof must no longer go through.

**To check the numbers of the note:** `python3 -I note/ncc1n_check.py`. With `mutate` behind it, one check must fail.

The page `proof/RESULT.md` was written for the repository https://github.com/carlzimmerman/zimmerman-formula, so its links lead out of this archive. Licence: CC BY 4.0.
