# HBM1 departures

**D1, 2026-12-24, before any number of the real samples was seen.** The first 16 planted skies FAILED control 1: no bias (-0.008 +- 0.014) but error bars too small (truth inside the 68 per cent interval in 31 per cent; `hbm1_control_plant_v1_FAIL.out`). Cause (`hbm1_grid_check.py`): the line fits were tabulated at 5 turbulences and 4 rises of the curve and joined by straight lines. Between nodes that undervalues the likelihood, and over 211 galaxies the fit sat on the nodes (8.0 or 10.0 km/s, 0.25) whatever the truth. Now: 9 x 9 nodes, splined to 33 x 33, and longer chains. Same seeds, same pass lines, no other change.

**D2, a detail of control 1, harder than the page asks.** The planted sources are found by limits that differ from what the fit assumes (A: 6.5, or 4.5 for the survey's second class; B: 0.08 to 0.15 dex deeper), since the fit must guess that limit from each source.
