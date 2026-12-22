# NWT32 DEPARTURES

- **D1. The word of part B came in two steps.** By the order fixed in CANDIDATES.md the letter is NOT SETTLED: this lane's own points show nothing, a case the order had not foreseen. NWT30's points were opened after that commit; the final word FAULT OF
  THE POINTS follows the definition in the frozen criteria and was committed before any model was loaded. Someone who trusts only the first letter should read NOT SETTLED with a random signal of zero.
- **D2. Control C5 failed as planned.** 5e-4 added in the north is not seen in the signal of the points (1.4 sigma in the fit). Only the plain mean ellipticity sees it (3.0 errors, a line added after the failure). The criteria ask that part B
  see it; that holds only through that added line.
- **D3. Patch errors are too large for evenly spread points.** Found after the first numbers; measured with four fresh rotations of all ellipticities (`nwt32_d.py`). The words keep the patch errors.
- **D4. Legacy run stopped and restarted.** The first run reached 6.1 GB, above the limit, and was stopped before it gave a number; the catalogue is now mapped from disk, without the rotated and PSF columns. No rotated row for Legacy.
  The run reads 4.7 GB resident, 1.3 GB of it its own. For a few minutes the cache held 3.7 GB (limit 3).
- **D5. Legacy sources are cut at Z_B 1.2 and use the DR4.1 mean 1/k**, since no Legacy n(z) is on disk. Its level may be a few per cent off; a zero stays a zero.
- **D6. The "rings normal" rule (P2, P4) was a poor idea** and is not used: it chooses surroundings. It also keeps only 53 per cent of the points.
- **D7. Lens masses in part C** were fixed in WORDS.md before any model. The check with 0.095 dex added changes chi2 by 23 to 45, more than anything else tried.
- **D8.** Part C was run twice; the second run only replaces one information line that printed "nan". All grades are the same.
- **D9.** The harness fills blank masses for the recount (as SYN13); the W10 vectors beside it use the stored counts.
- **D10.** The first run of part A printed false numerical warnings of this machine's matrix product; they are switched off in `nwt32_lib.py`, numbers unchanged. No Lean: nothing exact is claimed.
- **D11. A slip in WORDS_ADDENDUM.md:** a circle of 0.5 arcmin holds about 1.7 of the thinned sources, not 1.5. The share of sky lost, about a fifth, stands.
- **Counted tries.** Part A: 4 estimators and 1 mutated run. Part B: 5 choices of points, 2 catalogues, 6 splits (each on P1 and P3), 2 further sets of points; addendum: 4 sets and 10 thinned ones. Part C: 3 models x 2 footings x 8 rows, and 6 more rows for the law alone.
