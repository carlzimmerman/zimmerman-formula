# SUP2 addendum A1: a third set of pairs, from SDSS redshifts, on DECADE sky that DESI has not covered

2026-12-22. Committed alone, before any DECADE lensing of any kind was read (at this moment about 1 million of 44 million sources are on disk, none used). Information only; adopts nothing; no gate word moves. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled.

**Why.** Part B's first half was read (KiDS groups, Q 1.202 +- 0.481, CANNOT TELL): groups help less than hoped. Near pairs carry more: at z 0.09 one pair weighs as much as about 2.8 DESI pairs at z 0.27. Counted, no shear: 584 lone SDSS pairs outside DESI DR1's cells on DECADE sky, together worth about 1,630 such DESI pairs; part A on DECADE is worth about 4,400.

**Part C.**
- Galaxies: Wisconsin PCA catalogue (SDSS), star masses moved to DESI's scale and colours by the spectral index, both as MSS1 did it (`mss1_build.py`, `mss1_label.py`). 0.04 < z < 0.2. Repeats within 1.5 arcsec dropped.
- Sky: DECADE sky in HEALPix cells (NSIDE 64) with fewer than 60 rows of the DESI group catalogue, outside SUP1's KiDS cells. No pair is shared with part A.
- SDSS is shallow, so "lone" can only be trusted where a neighbour would have been seen: a galaxy is used only if at least 80 per cent of DESI's galaxies 0.2 dex lighter at its redshift are brighter than r 17.6. All else as in SUP1: mass 10.5 to 11.4, less than 0.4 dex apart, 20 to 300 kpc, 500 km/s, nobody else above a member less 0.4 dex within 1 Mpc and 1000 km/s.
- There is no list of targets that SDSS missed (about 6 per cent, more among close pairs). Singles with a hidden partner lower Q by a few per cent. Stated, not corrected; it works against "adds up".
- Forecasts, rings, weights, five draws, random points, words, checks: as part A. Stress rows: neighbours complete to 0.4 dex instead of 0.2; those of `sup1_grade.py` that exist.

**The joined pair number** is now KiDS, DECADE with DESI pairs (A) and DECADE with SDSS pairs (C), weighted by their errors; the join without C is given beside it. Lambda takes this one. If the three differ by more than chi-square 11.8 for 2 (3 errors): NOT EVALUABLE.

**More data:** the same table and columns as before, for about 2,450 more cells, about 33 million rows, 1.4 GB.

**Expected:** error of C alone about 0.3; joined about 0.115.

SUP2; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
