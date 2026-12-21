# SHO31 departures

1. **The binary boost routine was rewritten after `sho25.py` and `sfa1.py` had been opened.** The first version of `boost` in `own.py` under-resolved the filter at separations far above the length (seen in its own test, 3.6e-7 where the limit is 0.38). The formula is the same; only the integration grid changed. The Sun and planet routines were not touched and predate the opening.
2. The Pal 4 step loads P4R1's likelihood the way SHO25 did (same source slices). The field and the dispersions are this lane's.
3. The dwarf test was also printed for mass-to-light 4 and for dwarfs over 60 pc, and the clusters without Pal 14 and Pal 15. The split Pal 3 + Crater + Pyxis was made after the cluster table was seen, because NGC 2419 dominates the total and fits no reading. All splits are printed.
4. `sho31_extra.py` (a0 tolerance, field range of the window) was written after the G2 runs were read. It reads this lane's tables and recomputes only Saturn.
5. The G2 mutation was run on canonical only.
6. **Corrected by the lead at the rebuild.** The saved `sho31.out` had read the wide-binary tables just before their last row (a0 +1 sigma, length 8.5) was written. With the full tables the canonical refit for a0 +1 sigma gives 7.68 to 8.24 kAU, not 8.17; the alt line moves by 0.001 in gamma and stays "none". `sho31.out` is replaced by the rerun; every other line and all of `sho31_tables.json` are identical. No conclusion changes.
