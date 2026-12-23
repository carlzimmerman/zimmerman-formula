# WFI19 amendment A1, 2026-12-22, 23:36. Before any combined fit, and before WFI14 and WFI15 have reported. WFI16, WFI17 and WFI18 have been read

## Why

The criteria let RESOLVED stand if WFI16 "does not say LIGHT SEES LESS or LIGHT SEES MORE". WFI16 found, after its result, that its line could never give LIGHT SEES LESS: it counts errors on S = 1/F, whose error grows as 1/F^2. Checked here with its own errors: at most 2.5 errors at any size of the gap. A condition that cannot fail is no condition.

## What replaces it (stricter)

WFI16's second number is used, light over motion F, sky over box, **counted on F**, at the share of orphans the combined fit itself chooses, times WFI17's mean factor on light:

F19 = F(share) x 1.05, F(share) from `wfi16_orphans_share.out`: 0.95, 0.83, 0.76, 0.71, 0.67 for 0, 0.25, 0.5, 0.75, 1 of the orphans kept; error 0.10 (WFI16) and 15 per cent (WFI17) added in squares.

- **RESOLVED and ALLOWED both need F19 within 2 errors of 1 in all four pairings.**
- Shown beside it, no vote: the same with WFI17's error left out, and with its factor set to 1 (then the test is sharper, about 0.10).

## Inputs fixed now, so that they are not chosen later

- **WFI17:** its frozen line by class, 1.14, 1.04, 0.97, errors 0.17, 0.16, 0.15, taken as common to the three classes. Its post hoc line (1.26, 1.14, 1.02), and factor 1 with error 0.03, as rows.
- WFI17's factor already holds a correction for the shape of the simulated halo. If WFI15 hands in a range for halo shape, it is left out of the main fit and put in as a row.
- **WFI18:** its word is CANNOT TELL, so no candidate enters the first fit. In the second fit only a slip near galaxies enters (one factor on light), the only candidate it left standing.
- WFI14: middle value and ends as handed in, in dex on the box's scale. WFI15: ranges as in its criteria.

Termination line: WFI19 A1; information only; adopts nothing; changes no gate word.
