# NWT28 DEPARTURES

- **D1, before any grade.** The scattered relation was first solved by repeated deconvolution. It missed the galaxy counts by up to 130 per cent above lg M_b 11.5 and rippled, because a
  galaxy function that falls exponentially cannot be the 0.2 dex blur of anything. Replaced by a smooth rising relation (nine nodes) fitted to the counts from 8.8 to 11.65; largest miss 9 per
  cent. Budget (a) moved by under 6 per cent up to lg M_b 11.0, from 44.6 to 36.0 at 11.3 and from 41.9 to 27.3 at 11.5. With 0.3 dex the counts are missed by up to 94 per cent, so the
  "scatter" error is overstated above lg M_b 11; it was kept, because it lowers the budget.
- **D2.** The stacked 2 sigma errors take the ratio to 1.6 to 3.6, below the fair share, so the clip announced in CANDIDATES.md is used at every mass: the lowest budget *is* budget (c), whose
  grades were known before this lane. No new freedom was used, but the canonical word therefore rests on numbers on record.
- **D3, after the numbers.** `nwt28_raw.py` added, to find out why the raw stack accepts budget (a) while KRR rejects it: the raw grader fits a free level per lens bin. No word uses it.
- **D4.** The frozen MUTATE (budget (a) divided by 10) changes the canonical word (to BUDGET FITS) but not the alt one: on alt even about 3 M_b makes G11a worse by 12. A second mutation, no cold at all, gives
  BUDGET FITS on both. The run exits 1.
- **D5.** The Milky Way control first missed MGR1's -6.11 / +2.02 by 0.2 because R0 was set to 8.122 instead of the file's 8.178 kpc. Corrected; the control then passes. The bin scan of s was
  rewritten when the root finder stopped on a bin whose law-alone rms is already above the line.
- **D6.** CANDIDATES.md quoted G10a 0.1535 for the standard halo without the law (RVL1). With this lane's counted halo Newton gives 0.0688. Checked: RVL1's relation in the same script returns 0.1535.
  It ignores scatter, which makes heavy galaxies' lumps heavier: 10^13.0 and 10^13.5 at lg M_b 11.0 and 11.3, against 10^12.6 and 10^12.9 here. DCS1's R1 row (0.2198) carries the same excess.
