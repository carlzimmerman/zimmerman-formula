# LCT1 departures (append-only; each entry committed alone before it is used)

## D1 (2026-12-05): two more rows in the map, at the coordinator's request

The coordinator relayed that the owner's pasted lists hold two more tests no other lane covers. MAP.md gains rows 9 and
10, with the same four status words, the same tagging and the same excerpt checker, and **no data run**:
- (9) the asymmetry between the leading and trailing tidal tails of nearby open clusters (the Hyades and similar) in
  Gaia data;
- (10) the outer velocity-dispersion profiles of distant halo globular clusters (where the external field is weak).
For each: what the record holds (tidal tails, Hyades, Pal 5 via `closure_2026_12_05/P5T1*`, globular clusters, MVG1
and its Milky Way satellite rows), what form B predicts as distinct from the bare law (the screen below about 25 pc and
the frame question; where the adopted theory gives Newton it is said plainly), what the standard picture predicts
(FROM THE LITERATURE, PROVISIONAL), and whether the data are on disk; if not, the row goes in NEEDS.md.

Rows 9 and 10 are not candidates for Part B (no data run). **No Part B number depends on this departure.**

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.

## D2 (2026-12-05): Part B frozen pieces for test 6 (committed alone, before any Part B script or number)

The map's choice rule leaves one row: test 6 (RAR residuals against galaxy properties). Test 5 (tidal dwarfs) and
test 7 (bars) have data on disk but already carry frozen words on the same data (CFG936; CFG560 and h29), so they are not
re-run. No second test is run. Everything below completes FROZEN_CRITERIA.md's Part B; nothing there changes.

**Sample.** Every galaxy QX8's `load_sparc()` returns that has at least 3 masked points at the evaluated Upsilon and a
finite residual (the grader's own sample, no further cut). Sensitivity beside, no word: the same with Q <= 2 and
Inc >= 30 deg.

**Properties** (from `SPARC_Lelli2016c.mrt` through QX8's loader, and CFG393's `cfg393_match_table.csv`; read-only):

| id | property | kind |
|---|---|---|
| P1 | log10 SBdisk (central disc surface brightness at 3.6 um, L/pc^2) | physical |
| P2 | gas fraction 1.33 M_HI / (1.33 M_HI + 0.5 L_[3.6]) | physical |
| P3 | log10 Rdisk (disc scale length, kpc) | physical |
| P4 | log10 L_[3.6] | physical |
| P5 | Hubble type T | physical |
| P6 | satellite of a log M_h >= 12.5 group (CFG393's rule: flag OK, logMh_lum >= 12.5, PGC not the group's PGC1) = 1, field (logMh_lum < 12.5) = 0; centrals and unmatched left out | physical (environment) |
| P7 | logMh_lum of the galaxy's group (flag OK) | physical (environment) |
| M1 | inclination Inc | measurement |
| M2 | log10 D | measurement |
| M3 | distance method fD = 1 (Hubble flow) = 1, else 0 | measurement |
| M4 | quality flag Q (1, 2, 3) | measurement |

Family per footing: 11 properties x 3 residuals (E0, A0, EB) = 33 tests; Holm at 0.05 over the 33. The K2 planted test
runs per property on E0 (and is printed for A0); K1 on all 33.

**What each side predicts (frozen here, before any number).**
- **Bare law** [PREDICTION]: P1-P5: no correlation beyond errors, selection and the spread of stellar M/L. P6 negative
  (satellites below the isolated law by the external-field effect) and P7 negative (stronger fields in richer groups).
  Through the exact field (form B's prediction for the bare law's misses): A0 residuals low where QX8's T is most
  negative, i.e. a positive correlation of A0 with P1 (low surface brightness low).
- **Form B** [PREDICTION given kappa; the grader's EB carries one FIT Upsilon per galaxy]: E0: no correlation with P1-P5
  beyond errors and M/L spread (the exact field is in the prediction). P6, P7: not fixed by an adopted line (the frame
  question): a static hosted state gives the bare law's negative sign; under MOVE (HSG2 reading L) members lose their
  boost (large negative); under KFR2's text they are NOT GRADED.
- **LCDM** [FROM THE LITERATURE (PROVISIONAL)]: no per-property prediction is stated in the record or was found in one
  web search. What the literature states, found in that search (generic query, HTML only): abundance-matching mocks
  over-predict the scatter of the mass-discrepancy relation (Desmond 2017, arXiv:1607.01800); simulations give an
  intrinsic RAR scatter of about 0.06-0.08 dex (Stone and Courteau 2019, arXiv:1908.06105). Those are point-level RAR
  scatters, not the per-galaxy-mean scatter s computed here; they are quoted beside s, not compared with it as a word.
  The record's LNG1 line (DMO haloes fail the scatter, DC14 passes) is quoted as the record holds it.
- **Measurement properties M1-M4**: no physical prediction on either side; a correlation is a MEASUREMENT CORRELATION.

**Words** as FROZEN_CRITERIA.md. One addition fixed now: for P6 and P7 the word also states the sign (BELOW / ABOVE the
field), since the bare law predicts a sign.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
