PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.

# PA8 result: self-interacting dark medium (DS) re-graded on SPARC half A with a shared D / DS path

Criteria `CRITERIA.md` (030315b4d9, committed alone first; PA7's information-only DS numbers were seen before it, POST HOC
in that sense). Stages: Z 3b362f4067, MC 9e21f5e1eb, then INFO and this file. `pa8.py` -> `pa8_A.out` / `pa8_A.json`.
Lean `PA8.lean` exit 0, `PA8_MUTATE.lean` exit 1. kappa = 1/2 FITTED. Form B, rule 6 and P9 stay ADOPTED. Adopts nothing.

## DS class word: NOT EVALUABLE (grader not trusted)

- Every one of the 16 rows (2 cross-section sets x 4 relation combos x 2 responses) breaks the registered convergence
  rule: 4.5 to 15.7 % of galaxy cases (zero scatter) and 5.7 to 15.8 % of galaxy-by-draw cases (Monte Carlo) have at
  least one Upsilon value where neither Newton start converges, against 2 %. The failures sit in baryon-dominated discs at
  high Upsilon (for DS2 M-Du none: 11 galaxies, 437 of 8099 points, e.g. UGC02487 and NGC7814 at every Upsilon).
- KA4 (ii) missed: the DS mock's injected 0.20 dex scatter (0.232 on these galaxies) came back as 0.290, outside the
  registered [0.15, 0.25].
- Half B stays unread. PA6's T2.SPARC cell for DS stays NOT EVALUABLE.

Passed: KA1 (form B 0.056047 / 0.055826 full, 0.050746 / 0.051658 half A), KA2 (PA7's four D cells reproduced exactly),
KA3 (cross-section 0 returns D, difference 0.0, none and AC, by construction), KA4 (i) (rms 0, U 0.50). Twins on DS2 M-Du
none (0.0968) all bite: shuffled 0.1622, cross-section x 100 0.0849, G x 1e3 2.606.

## Table, half A (89 galaxies), information only (every word NOT EVALUABLE). Line 0.0660, U in [0.50, 0.80]

Z = zero scatter with NFW fallback for unconverged points [unconverged galaxies excluded]; MC = median of 20 draws [16, 84 %].
Form B law-only beside every row: 0.050746 / U 0.57 canonical, 0.051658 / U 0.52 alt (subset g_b < 0.1 a0: 0.0769 / 0.0788).

| row | Z rms / U [excl] | MC median [16, 84] / U | unconverged Z / MC % | high branch distinct (Z rms) | max jump dex | subset can / alt |
|---|---|---|---|---|---|---|
| DS1 M-DM none | 0.1135 / 0.42 [0.1098] | 0.1206 [0.1019, 0.1273] / 0.42 | 11.2 / 11.5 | 131 (0.1132) | 1.22 | 0.1651 / 0.1630 |
| DS1 M-DM AC | 0.1220 / 0.30 [0.1213] | 0.1298 [0.1143, 0.1401] / 0.30 | 15.7 / 15.8 | 343 (0.1223) | 2.25 | 0.1873 / 0.1861 |
| DS1 M-Du none | 0.0979 / 0.56 [0.0967] | 0.1036 [0.0902, 0.1116] / 0.57 | 10.1 / 9.8 | 33 (0.0979) | 1.46 | 0.1348 / 0.1318 |
| DS1 M-Du AC | 0.0981 / 0.34 [0.1011] | 0.1050 [0.0905, 0.1159] / 0.34 | 14.6 / 14.4 | 205 (0.1033) | 2.00 | 0.1523 / 0.1505 |
| DS1 B-DM none | 0.1204 / 0.41 [0.1236] | 0.1270 [0.1088, 0.1362] / 0.40 | 10.1 / 11.1 | 76 (0.1202) | 1.76 | 0.1643 / 0.1666 |
| DS1 B-DM AC | 0.1251 / 0.30 [0.1398] | 0.1336 [0.1155, 0.1432] / 0.30 | 14.6 / 15.4 | 263 (0.1277) | 2.51 | 0.1853 / 0.1885 |
| DS1 B-Du none | 0.1066 / 0.54 [0.1082] | 0.1109 [0.0983, 0.1169] / 0.56 | 10.1 / 9.7 | 25 (0.1066) | 1.85 | 0.1324 / 0.1328 |
| DS1 B-Du AC | 0.1029 / 0.35 [0.1155] | 0.1091 [0.0916, 0.1173] / 0.35 | 13.5 / 14.4 | 143 (0.1049) | 2.52 | 0.1488 / 0.1505 |
| DS2 M-DM none | 0.1119 / 0.44 [0.1108] | 0.1163 [0.1044, 0.1277] / 0.43 | 7.9 / 8.1 | 0 | 0.95 | 0.1650 / 0.1630 |
| DS2 M-DM AC | 0.1140 / 0.30 [0.1084] | 0.1281 [0.1104, 0.1395] / 0.30 | 5.6 / 6.6 | 0 | 1.03 | 0.1868 / 0.1857 |
| DS2 M-Du none | 0.0968 / 0.57 [0.1002] | 0.1020 [0.0910, 0.1083] / 0.59 | 12.4 / 11.2 | 0 | 0.94 | 0.1366 / 0.1334 |
| DS2 M-Du AC | 0.0911 / 0.36 [0.0877] | 0.0990 [0.0883, 0.1092] / 0.36 | 4.5 / 6.0 | 0 | 0.29 | 0.1522 / 0.1503 |
| DS2 B-DM none | 0.1188 / 0.43 [0.1109] | 0.1233 [0.1128, 0.1336] / 0.42 | 6.7 / 8.4 | 0 | 0.99 | 0.1648 / 0.1675 |
| DS2 B-DM AC | 0.1197 / 0.30 [0.1073] | 0.1321 [0.1139, 0.1430] / 0.30 | 5.6 / 6.6 | 0 | 1.05 | 0.1850 / 0.1890 |
| DS2 B-Du none | 0.1026 / 0.56 [0.1025] | 0.1077 [0.0985, 0.1124] / 0.58 | 12.4 / 10.8 | 0 | 0.95 | 0.1346 / 0.1352 |
| DS2 B-Du AC | 0.0948 / 0.35 [0.0857] | 0.1016 [0.0898, 0.1114] / 0.35 | 4.5 / 5.7 | 0 | 0.29 | 0.1489 / 0.1514 |

No number in the table is under 0.0660, with the fallback or with the unconverged galaxies removed; the large max jumps
are the NFW fallback switching in at unconverged Upsilon values. POST HOC oracle (M200 from the galaxy's own Vflat, then
the DS core): DS1 c-DM 0.0511 / U 0.44, DS1 c-Du 0.0513 / 0.62, DS2 c-DM 0.0523 / 0.51, DS2 c-Du 0.0505 / 0.66. The
per-galaxy fitted DS row was not computed (cost); PA7's fitted D is 0.0249.

Verified: every number above (one run, fixed seeds). Inferred, not checked: that the unconverged points are matchings
with no isothermal solution rather than a solver weakness (not diagnosed); relation coefficients PROVISIONAL as in PA7.
Open: a grader that either finds or proves absent the Jeans solution in baryon-dominated discs, and a mock test that
recovers the scatter, before DS can carry a SPARC word.

kappa = 1/2 FITTED. Form B, rule 6 and P9 stay ADOPTED. A pass would not be an adoption. Adopts nothing.
