# KTG1 addendum B, frozen: does the paper behind 66.4 share the fault of addendum A?

2026-12-22. Committed alone, after reading the paper and before any run of the reading below. Information only; adopts nothing; no gate word moves. kappa = 1/2, 5.41 and L* FITTED; footings canonical / alt never pooled. A test of methods, no evidence for or against form B.

## What the paper says (Bovy & Rix 2013, arXiv:1309.0809v3, read in full where it bears on this)
- 66.4 +- 2.2 is not printed there. It is this record's own exponential fit to the paper's 43 rows (CFG514: 5 per cent added to each row). Refitted today: 66.39 +- 2.18; without the 5 per cent 66.68 +- 1.97. The paper gives 67 with a formal error of about 2.5 per cent (its eq. 28).
- Fast stars: each of 43 populations, split by chemistry, is fitted alone with its own spread, plus a free share of halo-like stars (spread 100 km/s, 200 for the thickest). The paper reports no link between that share and the pull, and warns that a mixture of thin and thick stars read as one would overestimate the surface density by a factor of 3 or more. That mixing is the fault addendum A found in my own reading.
- Its own changes of assumption move the 67 between 63 and 69 (rotation speed 210 / 250, slope of the rotation curve, distances, disc height). Not in the 2.2.
- It assumes a disc that is settled and the same all round. All 43 populations are seen from one place, so an unsettled disc shifts them together. Not in the 2.2 either.

## The reading (the paper's way, simplified to the vertical motion)
At a place (R within 1 kpc of 8.2, 15 degrees either side, twelve places): one population has density exp(-Phi/s^2) and a Gaussian of spread s at every height, 0.3 < |z| < 3 kpc, plus a free share of outliers (even in height, spread 100 km/s; 200 if the population's mean |z| in the window is above 0.9). Phi: a disc of height 0.4 kpc and an even dark part, both free. Likelihood on a grid of |z| and |v_z|. Middle plane: median z of stars within 1 kpc.
- **P (populations):** h277's own stars, split by age (1-3, 3-5, 5-7, 7-9, 9-14 Gyr) and each age by the median metal content; the ten pulls averaged by number of stars.
- **M (mixture):** all stars at once, three populations plus outliers sharing one Phi; for the star files of h277, m12i and the settled control, which carry no ages.

## Checks
- BK1 stars drawn from the model itself (pull 60, 3000 per place): mean of twelve within 3 per cent. BK2 the settled control by M: mean of twelve within 5 per cent of its own value in `ktg1_checks`, scatter with noise off at most 4 per cent. If BK1 fails no word; if BK2 fails no word from M.

## Words
- **B1:** mean of the twelve P readings within 5 per cent of h277's true 53.8: THE PAPER'S WAY READS TRUE; else THE PAPER'S WAY READS HIGH / LOW with the number.
- **B2:** s = rms from the truth over the twelve places, noise off: h277 from P, m12i from M (only if M's mean there is within 5 per cent of 71.1, else m12i is left out). Bar = sqrt(2.2^2 + (66.4 s)^2). Per law and footing, as in FROZEN_CRITERIA.md: STILL FAILS (3 or more in every galaxy used) / NO LONGER FAILS (below 3 in all) / DEPENDS ON THE GALAXY / DID NOT FAIL BEFORE.
- Beside it, no word: the same with the paper's own range as a further +- 3; h277 by M.
