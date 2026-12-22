# WFI2 amendment A1

Written 2026-12-22 after the checks were run and **before any speed was read by real colour**. Committed alone, before the numbers it asks for.

**Check 2 failed as worded.** With real colours shuffled, the weighted mean offset on the sky is +0.0177 +- 0.0027 (40 shuffles); the frozen line was 3 errors of the mean. Check 1 passed on both footings (IN 40 of 40, KIND 38 and 39 of 40).

**Why the line was wrong.** All 40 shuffles use the same sky. Their error of the mean counts only the shuffling and shrinks without end; it does not count the luck of the one sky, nor the small departure of real classes from a smooth curve. A single shuffle scatters by 0.017 already. The offset itself is small: IN and KIND (N 2.0) lie 0.1 to 0.35 apart.

**Check 2, corrected.** 200 simulated skies of the real size, colours drawn at random at fixed star mass (no link to anything), same weights. The check passes if the sky's +0.0177 lies within 2 standard deviations of their mean. If it does not, the lane is NOT EVALUABLE.

**One row is added that can make the word FRAGILE: "null taken out".** From every class's offset on the sky its own mean offset with shuffled colours is subtracted, and from every simulated line the simulation's own offset with random colours.

Nothing else changes. Known when this was written: the lines, the checks, the shuffled offsets by class (+0.021 +0.002 -0.003, +0.039 +0.012 +0.018, +0.007 +0.018 +0.014). A positive offset pushes toward IN, so leaving it in would not have favoured the law.

Termination line: WFI2; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
