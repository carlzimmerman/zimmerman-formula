# KND1 departures (criteria 5f2a1a67c0)
Written before any companion speed or weighed star mass was split by the real properties.
- **D1. Check KA2 as worded fails, and the check is at fault, not the program.** S shuffled within colour and mass cells gave a slope of 0.075 +- 0.015, not 0. The cells keep their own mean S, which rises with star mass, and that alone must leave 0.053 to 0.086 (computed from the share of the variance of S between cells). With the cells' means taken off the slope is -0.006 +- 0.014. The same effect could sit in the real slope if N changes with star mass, so a stress row is added that can make word 1 FRAGILE: S less its common trend with star mass.
- **D2.** The error of the calibration of S enters as the shift of the red hosts' mean against the blue ones' in each redraw. In the stress rows the law's table comes from the row's own sample once; the scatter of the companions' number profile is taken from the main run's draws.
- **D3.** Mocks: 100 per truth, 40 per shuffle; the error compared with the scatter is the mean of three mocks with 100 host draws each.
- **D4.** The size used on the light side is KiDS' half-light radius as measured, with the seeing in it.
- **D5.** Outliers beyond 4 robust standard deviations are left out of the fit of ln W.

Written after the words were read.
- **D6.** The reported line on age against central speed in `knd1_real.out` is no number (its grid was coarser than the errors). `knd1_after.py age` repeats it on a finer grid; the frozen words do not use it.
- **D7.** Post hoc and without a word: room for gas in thirds of central speed, and the star-mass scale of the weighed galaxies against the hosts' (`knd1_after.py rest`).
- **D8.** The check outputs first went into the neighbouring lane's folder through a wrong path; moved, path fixed, before the real split was run.
