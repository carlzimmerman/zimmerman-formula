# WBM27, second program

Written from `FROZEN_CRITERIA.md` alone, with its own code (`second27.py`, `second27.out`). The first program's numbers were not seen. Information only; adopts nothing; no gate word moves.

**Word: CANNOT TELL, FRAGILE.** S = 0.551 +- 0.097 by the count section 4 asks for (K2 fails), 0.556 +- 0.104 by the law. The error is mostly the rows, not the number of companions.

Stars 57,276, as on the page. Companions 68, 632, 1,230, 1,492, 878 (page: 68, 632, 1,229, 1,492, 877).

Stars of 0.4 to 1.0 suns. S = share over 0.5 of companions between 0.1 and 1. Errors: fit, then rows.

| au | n | S, law | g | t | S, counted bin by bin | seen in the five bins of q |
|---|---|---|---|---|---|---|
| 25 to 100 | 376 | 0.556 +- 0.029 +- 0.100 | -0.12 +- 0.13 | 0.065 +- 0.021 | 0.551 +- 0.026 +- 0.093 | 39, 114, 86, 70, 67 |
| 100 to 200 | 699 | 0.488 +- 0.021 +- 0.061 | -0.36 +- 0.09 | 0.046 +- 0.014 | 0.476 +- 0.018 +- 0.063 | 103, 227, 146, 121, 102 |
| 200 to 500 | 938 | 0.422 +- 0.018 +- 0.056 | -0.58 +- 0.08 | 0.027 +- 0.010 | 0.436 +- 0.017 +- 0.049 | 191, 277, 197, 166, 107 |
| 500 to 1,000 | 564 | 0.433 +- 0.024 +- 0.068 | -0.56 +- 0.10 | 0.034 +- 0.014 | 0.429 +- 0.021 +- 0.053 | 104, 186, 109, 95, 70 |
| 100 to 500 | 1,637 | 0.450 +- 0.014 +- 0.058 | -0.49 +- 0.06 | 0.035 +- 0.008 | 0.453 +- 0.012 +- 0.055 | 294, 504, 343, 287, 209 |

Run with separation, S(25 to 100) - S(100 to 500): +0.106, 3.4 fit errors, 0.9 total errors (the rows are counted there as if independent; most are shared).

## Checks

- **K1 passes:** planted laws come back within 0.004.
- **K2 fails:** chance 0.0013. The law asks for 54 and 89 companions in the two lowest bins; 39 and 114 are seen. It also fails at 100 to 200, 500 to 1,000 and 100 to 500 au.
- **K3 passes:** 0.415 +- 0.032 under 40 pc, 0.457 +- 0.015 beyond, 1.2 errors apart.

## Rows, 25 to 100 au

| row | n | S, law | S, counted |
|---|---|---|---|
| 2 arcsec or more | 70 | 0.408 +- 0.067 | 0.425 +- 0.061 |
| no white-dwarf-looking companions | 370 | 0.569 | 0.563 |
| under 5 mag fainter | 334 | 0.482 +- 0.043 | 0.546 +- 0.044 |
| companions 10 per cent heavier | 376 | 0.608 | 0.611 |
| companions 10 per cent lighter | 375 | 0.483 | 0.482 |
| all masses | 695 | 0.627 | 0.639, HEAVY |
| 0.2 to 0.4 suns | 270 | 0.780, HEAVY | 0.807 |
| 50 to 100 au | 341 | 0.550 | 0.543 |

Rows with no word beside them say CANNOT TELL.

## A count that does not use the law

Bin by bin: five bins, companions spread evenly inside each; each bin is raised by the part of it the stars' own limits leave open, all bins solved together. No star shows companions under q = 0.18, so what lies between 0.1 and 0.18 is assumed (flat in the bin, or the law), never seen. With nothing assumed, only the share over 0.5 of companions over 0.18 can be counted: 0.592 +- 0.024 (product-limit count). A plain power law with S = 0.35 would show 0.45 of the seen companions over 0.5, one with S = 0.59 would show 0.64; seen 0.593.

## Unclear on the page, and what was done

- **One companion near two brighter stars.** Not said. My first run counted it for both and gave 635, 1,243, 1,517, 920. Counting it once, for the nearest star, gives the page's counts, so that was taken. This was after S had been seen; S moved by 0.002.
- **The bin-by-bin count.** Not spelled out. I first used the product-limit count as S (0.592), then saw that it starts at 0.18, not 0.1, and replaced it. The word is CANNOT TELL with either; the rows that change it differ.
- **t:** taken as a share of companions between 0.1 and 1. As a share of those over each star's own limit, S is 0.559.
- **Error of a row:** its own fit error with the main sample's rows term.
- **10 per cent up:** q is capped at 1, and the 7 mag limit moves with it.
- **Companions without a colour** (469 of all) are kept, also in the row without white dwarfs.
- **The slope g** is left free from -4 to 5; no fit ends on an edge. In the row "10 per cent lighter" t is 0 by construction.
- **Moved by one degree** (north only): 0, 0, 0, 1, 0; page 0, 0, 0, 3, 2.
- **Loss at 1.3 to 1.5 arcsec** for faint companions is not corrected in the main number.
