# ZUD1 AVAILABILITY (2026-12-18): what was fetched and which published column feeds which input

Written after the download and before any residual or model number. Checks behind every line:
`python3 -I -B zud1_table.py` -> `zud1_availability.out` (column checks only). Hashes: `MANIFEST.sha256`.

## What was fetched (Carl's GO, 2026-12-18)

| file | from | size |
|---|---|---|
| arXiv e-print source of 2608.24225 | arxiv.org/e-print | 5.9 MB (only `main_arxiv.tex` extracted) |
| article landing page | iopscience.iop.org, via doi.org/10.3847/1538-4357/ae99dc | 0.4 MB |
| `apjae99dct2_mrt.txt`, Table 2, properties of the 160 galaxies | content.cld.iop.org | 57 kB |
| `apjae99dct1_mrt.txt`, Table 1, SMUDGes candidates of earlier HI studies | content.cld.iop.org | 2 kB |

The journal pages were served plainly; no challenge page was met. The paper is ApJ 1009, 5 (online 2026-09-10).
Everything sits in the git-ignored `raw/`. Nothing was installed and nothing downloaded was executed.

## Notes

- **A-1, the arXiv table is not the journal table.** The arXiv source prints eight rows. Its W50 values for rows
  4 to 8 read 59.49, 60.49, 61.49, 62.49, 63.49, a series rising by exactly 1.00, and one exceeds its own W20. The
  journal's machine-readable table gives 39.32, 59.87, 48.88, 59.86, 105.11 for the same five galaxies and the same
  W20. The journal table is the one used; it shows no such series.
- **A-2, counts.** 160 rows: 112 ultra-diffuse (67 FASHI, 45 ALFALFA) and 48 low-surface-brightness (19 FASHI,
  29 ALFALFA). No needed column has a blank.
- **A-3, one row without W20.** SMDG1014080+032042 (ultra-diffuse, ALFALFA) has W20 = 0.00 and W50 = 44.00. Zero is
  read as "not measured": the row is graded in chains that use W50 and is not evaluable in chains that use W20
  (Z, C1, C2).
- **A-4, duplicated magnitudes.** All 19 low-surface-brightness FASHI rows have an r magnitude identical to the g
  magnitude. Magnitudes are not used here (the stellar mass is published), but the published stellar mass of those
  rows may carry the duplicated colour. They are comparison rows only.
- **A-5, the paper's own H0 is not stated.** The median of V_helio / Dist beyond 40 Mpc is 71.0 (FASHI rows) and 67.7
  (ALFALFA rows). Corners C9 and C10 take 70 as the paper's own H0 for every row (decided here, before any number).
- **A-6, independence inputs.** The record's Leisman table has AGC numbers and J2000 positions; the paper's Table 1
  names the SMUDGes candidates it removed as already studied.

## Column map (frozen rules applied; no departure from the criteria)

| input | column | note |
|---|---|---|
| W50 (W-a) | `W50`, `e_W50` | published, so the W20 - 19 fallback is not used. Information: the table's own median W20 - W50 is 15.2 km/s for the ultra-diffuse rows |
| W20 (W-b, W-c) | `W20`, `e_W20` | A-3 |
| b/a (I-b, I-c) | `b/a` | its quoted errors are not used; the frozen +- 0.10 is |
| distance | `Dist` | |
| r_h | `Reff` (kpc) | equals `reff` x `Dist` to 0.3 % in every row |
| M_HI | 10^`logMHI` | |
| M* | 10^`logM*` | published, so the magnitude recipe is not used |
| class | `Type` | UDG / LSB and FASHI / ALFALFA |
| position | `RAdegOC`, `DEdegOC`, `ID` | for control K4 |
