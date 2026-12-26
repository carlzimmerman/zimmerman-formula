# CIR1, blind second program

Written from FROZEN_CRITERIA.md alone. No number from the first program was seen. Information only.

Order to run, from the repo root: `blind_list.py`, `blind_a.py main`, `blind_a.py ibata`, `blind_a2014.py`, `blind_a.py fair 0` and `fair 1`, `blind_b.py main` and `fair`, `blind_checks.py`, `blind_bflag.py`. The first makes the lists again (about 185 MB, not kept here).

## Words
| | word | why |
|---|---|---|
| Claim A | NOT REPEATED | 0.4412 +- 0.0614; needed below 0.591 and below 0.627. The same word in the 8 other choices I ran |
| Wide form | NONE SEEN | D = +0.0051 +- 0.0103, s = 0.0119. The same in all 8 |
| Claim B | CANNOT TELL, FRAGILE | 0.5912 +- 0.0123; REPEATED needs above 0.605, NOT REPEATED needs below 0.565. DESI redshifts only gives 0.6129 and the word REPEATED |

## New pairs
| | share | error | pairs |
|---|---|---|---|
| A within 8, against | 0.4412 | 0.0614 | 68 (66 hosts) |
| Wide D | +0.0051 | 0.0103 | 2,948 and 11,551 |
| wide 0-15, against | 0.4586 | 0.0098 | 2,948 |
| 15-30 | 0.4780 | 0.0097 | 2,883 |
| 30-60 | 0.4645 | 0.0079 | 5,675 |
| 60-120 | 0.4536 | 0.0048 | 11,551 |
| 120-150 | 0.4472 | 0.0070 | 6,066 |
| 150-180 | 0.4136 | 0.0063 | 6,530 |
| B within 90, the same way | 0.5912 | 0.0123 | 2,128 of 5,196 systems |
| B 0-40 | 0.5847 | 0.0174 | 956 |
| B 40-90 | 0.5964 | 0.0160 | 1,172 |
| B 60-120 | 0.5914 | 0.0126 | 1,488 |
| B 90-180 | 0.6336 | 0.0086 | 3,068 |
| B 140-180 | 0.6530 | 0.0116 | 1,709 |

## Old pairs
| | share | error | pairs |
|---|---|---|---|
| A within 8, against | 0.6190 | 0.1102 | 21 |
| Wide D | +0.0065 | 0.0174 | 1,087 and 3,945 |
| wide 0-15, 15-30, 30-60 | 0.4701, 0.4484, 0.4651 | 0.0161, 0.0166, 0.0114 | 1,087, 950, 2,034 |
| wide 60-120, 120-150, 150-180 | 0.4636, 0.4517, 0.4191 | 0.0082, 0.0121, 0.0106 | 3,945, 2,227, 2,422 |
| B within 90, the same way | 0.6154 | 0.0487 | 91 of 234 systems |
| B 0-40, 40-90, 60-120 | 0.5952, 0.6327, 0.6393 | 0.0775, 0.0687, 0.0706 | 42, 49, 61 |
| B 90-180, 140-180 | 0.6643, 0.6962 | 0.0412, 0.0507 | 143, 79 |

## Known answers
- Signs by lot, 300 goes: A 0.5000 (spread 0.0581), D -0.0003 (0.0099), B 0.5008 (0.0110). PASS.
- 2014 pairs, SDSS redshifts alone, nothing dropped, any sky: 18 of the 22 found (rows 1, 5, 9, 11 missing), 16 of them against. HALF PASS: my rules take 39 pairs, and the 21 that are not in the paper's table go 9 against, 12 the same way. All: 0.6410 +- 0.0735 (25 of 39). With pieces of discs dropped: 13 of the 22 found, 11 against; all 0.6800 +- 0.0930 (25).
- Claim B's rules on SDSS alone, z 0.02 to 0.065: 0.5769 +- 0.0257 (546 pairs), not 0.649. NOT PASSED: 2.0 errors below the paper's number.
- Signs of a turning disc given to 5, 10, 25 per cent of hosts, places of companions left as they are: D = +0.028, +0.052, +0.122.

## Other choices, new pairs
A within 8 / D: host ellipse x1 0.4304 / +0.0040; x2 0.4821 / +0.0108; x3 0.4889 / +0.0130; any sky 0.4605 / +0.0066; no heavier galaxy in 1 Mpc 0.4643 / 0.0000; hosts from 10.3 0.4375 / +0.0027; hosts to 11.0 0.4651 / +0.0263 +- 0.0153; companions 0.8 dex lighter 0.4561 / +0.0033; pieces left in (no vote) 0.4860 / +0.0126; masses from the two lists only 0.4314 (51) / +0.0059.

B: see `b_fair.txt`. The simulated skies were not put through these choices here, so the words of the other rows are by the page's main numbers.
