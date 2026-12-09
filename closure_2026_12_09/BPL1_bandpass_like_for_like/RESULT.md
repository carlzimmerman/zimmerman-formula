# BPL1 RESULT (2026-12-09): RHI_MEASURE's G10c pass is a CONSTRUCTION ARTEFACT

**Word (frozen): CONSTRUCTION ARTEFACT.** Key both samples the same way and G10C_FIRST's band-pass has
**0 feasible points** in every reading, primary and bracket. The best HUD median with the SPARC words held is
-0.49 to -0.61, against the -0.10 line. The by-hand guess was right.

- Criteria: `FROZEN_CRITERIA.md`, committed alone before any number (a89669e195). No departures.
- Code: `bpl1.py` imports RHI_MEASURE's scan, words, grid, W3 and MC unchanged; only the key q moves.
  Numbers: `bpl1.out`, `bpl1.json`. Runtime 4 s. No network.
- Information only. Adopts nothing, changes no gate word: **G10c stays FAILS / FAILS**. kappa = 1/2 and 5.41 FITTED.

## Numbers

SPARC's key radius R_meas (mean of the outer three tabulated radii) sits at a median **0.92 RHI** (16-84:
0.72-1.31, 149 rows with RHI). RHI_MEASURE keyed the HUDs at **3 R_HI**, about 3.3 times further out relative
to their own HI disc.

| reading | HUD key | SPARC key | HUD q med | SPARC-faint q med | AUC | feasible | best 105 |
|---|---|---|---|---|---|---|---|
| K0 record | 3 r_h | R_meas | 1.729 | 2.588 | 0.714 | 0 | -0.566 |
| K0 RHI_MEASURE | 3 R_HI | R_meas | 0.158 | 2.588 | **1.000** | **3,915** | +0.190 |
| **L1** | 0.923 R_HI | R_meas | 1.675 | 2.588 | 0.866 | **0** | -0.587 |
| L1lo / L1hi | 0.723 / 1.314 R_HI | R_meas | 2.73 / 0.83 | 2.588 | 0.43 / 0.95 | 0 / 0 | -0.609 / -0.488 |
| **L2** | 3 R_HI | 3 RHI | 0.158 | 0.218 | 0.829 | **0** | -0.566 |
| L3 | 1 R_HI | 1 RHI | 1.426 | 1.935 | 0.770 | 0 | -0.585 |

K0 reproduces RHI_MEASURE exactly (0 and 3,915). MC pass is 0.000 in every like-for-like reading.

## What it means

The AUC of 1.000 came from keying the HUDs at three HI radii and SPARC at about one. That puts every HUD at a
lower q than any faint SPARC galaxy, and the band-pass then switches the HUDs off. When both samples are keyed at
the same multiple of their own HI radius, whichever multiple is used, the HUDs and SPARC overlap in q, and no
window lowers one without the other. This is the same failure as SR_LAW's label leak (erratum E3): samples built
differently, then separated by the difference in how they were built.

This agrees with RAW10, where the HUDs sit at -0.51 / -0.55 under the law alone on raw spectra and images. It
also agrees with the direct check that moving the HUDs' key radius from 3 to 10 r_h shifts the law's own offset
by only 0.02 dex (-0.698 to -0.679), because they sit deep in the low-acceleration regime. **G10c's HUD deficit is
not a radius convention.** DeepSeek's "11/4/2 once the survey lands" has no support from this test. A resolved HI
survey of the 105 would still be useful data, but it would not change this result: the radius cancels when both
samples are keyed alike.
