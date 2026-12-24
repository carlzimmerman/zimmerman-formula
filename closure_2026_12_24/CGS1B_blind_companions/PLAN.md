# CGS1B plan: blind second program, choices written before b is looked at

2026-12-24. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled. Cold dark energy, never a particle.

## Read and not read
Of the folder CGS1 only FROZEN_CRITERIA.md was opened. No number of the first program beyond that page is known here. Read as well: the builders of GSH1, DSC2 and LSP1 (made before), the halo tables of DSC1.

## Known already when this was written (b not printed, not seen)
- Counts: 27,920 lone hosts, 10,299 companions round 6,811 of them, 8,663 within 400 km/s (page: 27,874 / 10,446 / 6,893 / 8,743).
- Forecasts, true slopes: law +0.006; lensing -0.063, Moster -0.078, Behroozi -0.069; halos set by ordinary mass +0.011 (page: +0.004; -0.063, -0.078, -0.070; +0.006). Same on both footings.
- Checks 1 to 4 pass on both footings (`cgs1b_checks_*.out`): shuffles +0.0013 +- 0.0011, spread 0.0188; speed with mass 0.221 +- 0.015; planted skies back within 0.007; sabotage -0.049 (all companions) or -0.062 (those within 400 km/s).
- Error of b from the curvature of the fit: 0.014. Five redrawn samples were printed as differences from b, not b itself.
- Simba: my reading line is read = 0.78 (0.77 to 0.80) x true + 0.000 (-0.004 to +0.007), not 0.91 and +0.012. Members of the host's own halo are 0.65 of the companions there; the rest are strangers that are not flat in speed.

## Choices where the page leaves room
1. FASHI first, ALFALFA only where no FASHI source of that signal to noise sits on the same atlas galaxy. ALFALFA's atlas galaxy is found again by place and proved by its listed shape and size.
2. Host redshift: the merged list's entry within 8 arcsec and 500 km/s of the hydrogen one (DESI, then SDSS, atlas, 2MRS), else hydrogen. If only another redshift sits there, the host is left out (84).
3. One list of galaxies: entries within 8 arcsec and 500 km/s joined in chains. Star mass: atlas, then DESI, then 2MRS.
4. Kpc across: listed distance x (1 - 0.225 z) / (1 + z).
5. Neighbours inside max(12 arcsec, 1.2 disc radii) are taken for pieces of the host, for loneliness and companions alike.
6. The law's speed s0: Jeans equation for a point, companions as r^-2.2 out to 1 Mpc, isotropic, looked up at each R.
7. The Gaussian is cut to the window and made whole again; the 25 km/s are added in quadrature. Floor shares through a logit with a very weak pull (0.02) to keep empty cells finite.
8. b to compare = b + slope of log s0 on x inside the mass steps (-0.0017).
9. Error of b: largest of 200 redraws of hosts, 200 redraws of 40 Mpc cubes, 200 shuffles of x among all lone hosts inside 0.1 dex of ordinary mass.
10. Words by the page's rules, with MY forecasts through the PAGE'S line (this is the word). Beside it the same with my own line, and with the page's own forecasts. Forecast errors: mine after the reading (law 0.013, lensing 0.015, Moster 0.018, Behroozi 0.015).
11. The calm-charge form is skipped: it needs halo runs. Only its reading as given on the page (-0.027 / -0.031) is set beside b, for information.
12. Counted rows: each has its own sample or fit, its own forecast at its own places, its own error by 60 redraws of hosts and 60 shuffles (the largest, not less than the curvature's). The page does not say whether a row's error is taken anew; I take it anew.

## Unclear in the page
- Whether the shuffle is among all lone hosts or only those with companions: I use all, and show the other.
- Rows "one weight per host" and "one floor share per ring": the reading line was made for the base fit only.
- Sabotage: whether strangers are multiplied too. Both ways pass.

## Attacks planned after the word
Blended hydrogen (by arcmin, by speed); sky and depth by gas share (telescope lists, distance); star-mass error in x and in ordinary mass (forward skies); hosts that are satellites; colour against gas share; the floor (shares by gas share, window, a floor that is not flat).
