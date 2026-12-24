# WBM4 departures

1. **The line for "THE PUBLISHED ONES HOLD" was badly built.** It compares the two curves on the fresh pairs over their whole range, 0.3 to 30 thousand au, though the question is about the widest pairs. The line is met, and only because
   the fresh pairs closer than 2 thousand au are rounder than our own close ones. The word is given as the rules say; the same lines on pairs beyond 2 thousand au alone are shown beside it. They were computed in the same run but chosen for display after the
   result was seen.
2. **Line-of-sight speed.** WBM2's made-up pairs take it as removed everywhere. Here it is left in for pairs where neither star has a measured one (3 per cent of near pairs, 8 and 4 per cent of close ones, all fresh ones), in both real and made-up pairs.
3. **Few pairs a hair outside the bins** after the parallax correction are put into the nearest bin. The first run of the checks stopped on them, before any real angle was read.
4. **K4 was widened** with two rows that start from the published shapes, before a real angle was read, because noise cannot show where alpha is near 1 anyway. It shows nothing there either: the split by motion error has little power.
5. **Splits.** The line-of-sight split has 114 pairs on one side only. The size of the frame error, ecliptic latitude and line-of-sight split were not made on fresh pairs.
6. **Published recipe.** Every step was read both from the full angle and from the mean of cos 2 psi, instead of the full angle as a separate step. Extra rows (main sequence, 200 and 500 pc) were added in the same run.
7. **The pull that is not round** (part 4c) was integrated three times. The first two runs gave nothing usable: the extra pull was kept at full strength near the star, where the scheme fails. Now it fades inwards. The tide's numbers are from the same program; a first run with
   1,500 orbits was too noisy and is replaced by 12,000.
8. **`wbm4_after.py` and the control of the integrator** are afterwards and carry no vote.
9. **Processes.** Made-up pairs ran at first with three processes, later with one. This changes no number: every sky has its own seed.
10. The made-up skies of part 5 are drawn by weight from 96 stored skies, not made afresh. With WBM2's shapes this gives 0.15 +- 0.24 and 0.15 +- 0.20, against WBM3's 0.13 +- 0.25 and 0.14 +- 0.21.
11. **A flaw in `wbm4_after.py`, part 1.** Its made-up skies are drawn from the same store that serves as the template, so each kind of orbit is favoured on its own skies even below 2 thousand au, where the two kinds are the same. The comparison there means
    nothing and no preference is read from it. The same self-drawing sits in K1 and K2; there it can hide template noise (about 1 to 4 per cent of the data's variance), not a shift.
