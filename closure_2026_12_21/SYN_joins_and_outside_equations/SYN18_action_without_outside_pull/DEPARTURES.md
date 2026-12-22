# SYN18: departures and additions, in order

**D1 (2026-12-22, after R2 and R3 were seen, before any measured number was read).** The frozen line of R2 (1 per cent for D >= 10 r) was missed: the
direction-averaged extra pull changes by up to 7.2 per cent at D = 10 r and 1.1 per cent at 30 r. That line stays missed and decides the frozen word.
The line was set without working out what a near neighbour does: sizes l beyond about D/2 are shared by the two bodies, so a body loses the part
of its own halo that lies out there. This falls as (r/D)^2 at a FIXED host pull, down to 0.05 to 0.13 per cent at 100 r. An outside pull does not
fall with D at all (the one-point law beside it: 77 and 90 per cent at every D). So a second rule is added, marked post hoc wherever it is used:

- **R2b:** with the host's pull at the body held fixed, the change of the average falls at least as (r/D)^1.5 from D = 10 r to 100 r in every row,
  and is at most 1 per cent at 100 r.
- **R9 becomes a vote of the post hoc word:** the host's part of the field at the body's sizes, form A, relative to what the one-point law reads,
  must be below 1/10 at D = 10 r (then SYN15's discs, 17 to 18 errors against the full effect, see less than 2 errors of it).

Both words are printed in RESULT.md: the frozen one, and the one with R2b and R9 in place of R2.

**D2.** In R2 the host's own field (its halo's density inside r) is taken off before the change is read; the numbers with it left in are printed
beside it. The frozen text did not say which. With it left in the largest change at D = 10 r is 6.0 per cent and the line is missed as well.

**D3.** R3b's "small correction from m itself" is taken as (2/3) sqrt(m/M) of the extra pull, the two-body formula's own; m/M = 0.0001 is run beside it.

**D4 (2026-12-22, after R5).** Two faults in `syn18_mw.py`, both shown by its own control (law switched off must return Newton). The first run of the
second filter used kernels written for the first filter (control 9.3 instead of 55.1): thrown away, repaired, run again. The cell at the mid-plane was
counted whole instead of half (control 1.1 per cent high): repaired, every row run again. R5 moved from 80.9 / 86.6 to 80.8 / 86.4; no word moved.

**D5, after the fact, no votes.** `syn18_sheet.py` (is the strong vertical pull a matter of the filter?), `syn18_column.out` (how light the matter near the
Sun would have to be), the sibling law's sheet value, and the blind repeat of R5's number on a plain disc, asked for once R5 had decided the word.

**D6.** R6 and R7 were not run with the second filter (the round solver has the first only). The Galaxy's share in R8 is an upper bound, not a solution.

**D7 (2026-12-22, later the same day).** Lane PKW found that QX8's gas ring fit for UGC02953 runs away (about 5e7 times too much gas). In R4 that switched this law off in that galaxy. With its gas repaired the grades read
0.0610 / 0.0618 (printed: 0.0615 / 0.0621), second filter 0.0622 / 0.0637 (0.0626 / 0.0638): still PASS, still FRAGILE, no word moves. Without that galaxy they are 0.0658 / 0.0673, second filter 0.0670 / 0.0692: on alt, and on both
footings with the second filter, that is over the line. So the pass leans on one galaxy. (`../SYN20_peaks/syn20_gate.out`.)
