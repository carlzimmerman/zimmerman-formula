# HBM5 frozen criteria: why do the two programs differ on the 44 galaxies of sample C?

2026-12-26. Committed alone, before any program of this lane exists. Follows HBM4 (CONFIRMED on both footings; canonical FRAGILE; sample C alone 0.105 lower in the second program on canonical, 0.054 on alt, cause not found). HBM4's page asks that the cause be looked for in both programs with the same care. Information only; adopts nothing; no gate word moves. kappa = 1/2, 5.41 and L* are FITTED. Footings never pooled. No download.

## Known before (not blind)
Both programs and all their fitted numbers have been read. Seen in them, in A, C and A + C alike: the second program has less turbulence (sig0 lower by 0.4 to 0.9 km/s) and a slower rise (rt0 0.67 to 0.92 against 0.33 to 0.59). Seen in the code of the first program, nothing computed yet:
1. the line's centre is summed in steps of 4 km/s and its lopsidedness in steps of 0.25, whatever the brightness;
2. V sin i is tabled in steps of 9.6 per cent, read with straight lines;
3. the galaxy-to-galaxy scatter in speed is added AFTER pressure support is taken off; the brief adds it before;
4. scatter below 0.4 of a table step is widened to that;
5. short chains of a sampler with no convergence test beyond one drift number (0.54 of the spread in the canonical joint fit).
In the second program: V sin i above 300 km/s is given likelihood 0; tables averaged over hat cells; lines more than 45 below the best in ln L are dropped.
Guess: 1 and 5 matter, 3 a little, and the second program is nearer the brief. Written down so that it can be wrong.

## Steps, on C alone, both footings
1. **Sampler.** Each program's own likelihood is sampled by one and the same sampler, at least four chains, R-hat of D below 1.01. What moves is the sampler's part of the gap.
2. **Likelihood.** Both likelihoods at the same points (draws of both programs), galaxy by galaxy, constants taken off.
3. **Referee.** A third calculation of the pieces that differ, straight from the brief, with no table where that can be avoided and with steps halved until ln L of a galaxy moves by less than 0.05. It says which program is nearer. It is settled BEFORE any refit, and never by looking at D.
4. **Repair and refit.** The faulty piece, and only that, is put right in the program that has it. Then C alone is fitted again.

## Words
- **CAUSE FOUND**: after the repair the two programs' middles for C alone differ by at most 0.03 on both footings, each fit by the common sampler.
- **HALF FOUND**: the gap shrinks to at most half on both footings, but stays above 0.03 on one.
- **NOT FOUND**: anything else.

## What follows, fixed now
- HBM3's and HBM4's pages stay as they are; corrections are added, never written over.
- If a fault is found in a program, A and A + C and all eight counted rows are fitted again with the repaired program, and its words are read by the unchanged rules. The control of 16 planted skies is owed for a repaired program before its number is quoted alone.
- If the repaired main word differs from LOW on a footing, HBM4's CONFIRMED is withdrawn on that footing. If the repaired joint middle differs from the other program's by more than 0.06, likewise.
- If both programs have a fault, both are repaired and both faults are reported with the same weight.
- This tests code, not the shared model.
