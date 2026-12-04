# QAC2 DEPARTURES (append-only; each entry written when it happens and before the number it affects)

## D1 (2026-12-04, written while the forecast ran, before any path-2 value of the data exists): path 2 uses the mock universe

Criteria section 11 says the second path uses no clipping ("cells average outliers"). That is not true for gross
outliers: a cell holds about 560 sources weighted 1/sigma^2, so one source with a whitened residual of several hundred
(the frozen fit clips 262 such sources in the full sample) would move its cell mean by many times the cell's own noise.
Path 2 is therefore applied, on data and on mocks alike, to the mock universe of criteria section 5 (whitened residual
about the l_max-6 truth within 4.1 x its median; 2,150,2xx of 2,150,487). This is not a fit to any subsample; it is the
same source set the mocks use. Nothing else in path 2 changes.

## D2 (2026-12-04, forecast only): paired-test power uses residuals about zero

Criteria section 8 builds the paired mocks about the fitted Delta model with its glide set to zero. The forecast must
not fit Delta (that would form the paired number), so `qac2_forecast.py` draws the paired power and twin TWP from
Rademacher flips of the whitened Delta itself (truth = 0). The coherent part of Delta (microarcsec/yr) is tiny next to
the per-source noise (hundreds of microarcsec/yr), so the forecast sd is at most slightly larger. The run uses the
criteria's construction and that sd governs.

## D3 (2026-12-04, after the forecast and before any split value of the data exists): a supplementary joint-fit design, information only

The committed forecast (`qac2_forecast.out`) shows that the frozen design (each part fitted alone with glide + spin +
l = 2, 3) has power >= 0.80 at 0.5e-10 in only 4 of 17 comparisons. On a hemisphere or a band the l = 1 glide is nearly
degenerate with the l = 2, 3 spheroidal terms (sd of D: 4.4e-10 for north / south, 2.7e-10 for the ecliptic
hemispheres, 1.3e-10 for |b| < 20). Three twins fail their frozen pass lines (TW2 0 of 10, TW3b 0 of 10, TWP 6 of 10).
**Under the frozen criteria the lane's word is therefore NO WORD, and this departure does not change that.**

Added as information only, fixed here before any data value: **J (joint fit).** For each of the 16 baseline comparisons,
one fit over the whole mock universe with the frozen model (glide + spin + spheroidal and toroidal l = 2, 3) plus three
extra columns, the glide multiplied by the part's indicator. The l = 2, 3 field and the spin are shared by the whole
sky; the extra glide is the part's glide minus the complement's, and its g_R is D. This is what "a true acceleration is
the same everywhere" predicts, with the frame's large-scale field common to all sources. Linear estimator on the mock
universe (no further clipping), the same 500 mocks and seed, z_J = (D - mock mean) / mock sd, the same z_K = 2.974
(K = 17 kept, conservative), the same power line (0.80 at 0.5e-10), the same twins TW1 / TW2 / TW3b with the same pass
lines, run through J before its data values are printed. U (a different source population) is not in J. J's word uses
the rules of criteria section 12 (H needs no second path in J; its path-2 check stays with the frozen design) and is
printed as **"supplementary J word (information only)"**, never as the lane's word.
