# work/: where new work goes

Everything you produce goes in this folder. Nothing under `../sources/` is edited: those files are copies of the record,
and the record never rewrites a landed file (a change is a new dated file).

## One folder per attempt

`work/NEON01_short_name/`, `work/NEON02_short_name/`, and so on. The prefix NEON is unused in the record, so the ids
cannot collide with an existing lane.

Each attempt holds, in this order of writing:

1. `CRITERIA.md`, written before any number is computed. It states the question, the inputs with their source files,
   the gate lines the answer will be graded on (take them from `../03_THE_OPEN_PUZZLE.md`), the verdict words that can
   come out, at least one known answer the code must reproduce, and one wrong twin (a deliberately broken version that
   must fail). Say what you had already seen when you wrote it.
2. The script or derivation. Constants in SI. Both footings, canonical a0 = 9.3603e-11 and alt 1.1312e-10 m/s^2, run
   side by side and never averaged.
3. `RESULT.md`. First the verdict word on each footing, then the numbers, then what was not computed. Anything decided
   after seeing numbers is marked POST HOC and kept apart from the frozen reading.

## What a result may say

- A verdict is one of the words frozen in the criteria. NO VERDICT and NOT EVALUABLE are honest outcomes and are not
  fails. A CANDIDATE is never a result.
- A proposal that works is stated with the gates it passes, the gates it fails, and the gates it was not run on.
- A negative is as useful as a positive, if it is exact: name the class of terms it covers and the hypothesis each
  step uses, so that it can be checked and so that the next attempt knows which hypothesis to drop.
- Nothing says the data favour the framework over LCDM, or the reverse, unless a frozen test says so.

## What is not allowed

- A dark-matter particle, or any second cold carrier beside the clock's charge.
- LCDM-processed numbers used as raw data. Use measurements, or numbers re-derived inside the framework.
- A new fitted constant per problem. An attempt that derives an existing constant is wanted; one that adds a constant
  must say so in its first line.
- Calling the cold component "cold dark matter". The record's name is cold dark energy: a gravitating field component,
  never a particle.
- Reusing a key, term or route that `../02_RULED_OUT.md` lists as closed, without saying which hypothesis of that
  closure you are dropping and why the closure then no longer applies.

## Checks the record expects

- Units checked independently in SI (re-running a source's own unit chain repeats its errors).
- A shape check, not one amplitude: a route that fixes one number is checked bin by bin before it is called a hit.
- A fail is checked as hard as a win.
- If a published bound is quoted from memory (GW170817, PPN, BBN, pulsars), it is marked PROVISIONAL until read from
  the paper.

kappa = 1/2 and the share 5.41 are FITTED. Rule 5 and rule 6 are rules, not solutions of the action.
