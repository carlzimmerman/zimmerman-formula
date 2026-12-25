# HBM1 frozen criteria: how slow are the gas-rich ultra-diffuse galaxies, with every uncertainty in one number?

2026-12-24. Committed alone, before any fit of this lane. TEST lane. Information only; adopts nothing; no gate word moves (G10c stays as it is; moving it is Carl's decision). kappa = 1/2, 5.41 and L* are FITTED. Footings canonical (a0 9.3603e-11) and alt (1.1312e-10 m/s^2), never pooled. Cold dark energy, never a particle. No download, no install.

## 1. Why
The record holds many readings of the same miss, each with one choice made by hand: -0.65 (one tilt for all), -0.51 (RAW10), -0.20 / -0.41 / -0.66 (ORI1: gas tilted like the stars / half / not at all), -0.42 (GPB1 centre, best corner -0.21), -0.58 (FMX1, no word), -0.63 or -0.17 (ZUD1, by recipe). No lane has let every nuisance float at once and given one number with one error. This lane does.

## 2. What is new
1. **The line is fitted, not its width.** A rotating disc with turbulence is fitted to each raw Arecibo spectrum with the noise as it is correlated between channels. No W50, no W20, no step at a share of the peak. At a middle peak of 5.5 times the noise, 20 per cent of the peak is about the noise itself.
2. **Conditioned on the observed surface brightness, the cut at 24 mag drops out.** What is left is a weight q(i)^g on the tilts with one free slope g, which the observed axis ratios constrain themselves.
3. **Share of gas discs that follow the star disc's tilt (f), turbulence, thickness, shape noise, spread and rise of the curve are free** and averaged over.
4. **Two samples without a galaxy in common**, fitted apart first.

## 3. Known before (not blind)
All numbers in section 1; ORI1's trend of width with axis ratio (-0.33). Looked at for this page: counts, the noise's correlation (0.67, 0.17, 0.00 at 1, 2, 3 channels), column names. By-hand guess for the joint number: -0.40 +- 0.08 canonical, alt 0.04 lower.

## 4. Samples
- **A**, the record's 105: every one with a raw spectrum and a usable image in RAW10 (its axis ratio, its baryon mass, its radius of 3 half-light radii), also those RAW10 dropped for a weak line. Expected 99.
- **B**, Zhou et al. 2026: the 112 ultra-diffuse rows. Published W50 with its error (at least 5 per cent), axis ratio, masses, distance; radius and mass as ZUD1's.

## 5. The model
D = log10 of (pull read / pull of the law on ordinary matter at the same radius), a shift common to the sample. For galaxy j:
- outer speed V = V_law,j x 10^((D + s n)/2), n normal; V(x) = V [1 - exp(-x / rt)] with x in half-mass radii of the gas; the law's speed is met at the radius used (ORI1's rule);
- gas disc: middle profile of FRIDA's twelve (HIW1); pressure support V_rot^2 = V^2 - k sig^2, k the mass-weighted -dlnSigma/dlnR of that profile;
- line: rings, turbulence sig, spectrometer 11 km/s FWHM (A only), lopsided term a cos(phi), a normal 0 +- 0.25; centre free within 40 km/s; flux and a straight baseline free, averaged over;
- star disc: tilt weight q(i)^g on random tilts; axis ratio with thickness q0; shape noise e_q in both components of the ellipticity (Rice);
- gas tilt: the star disc's with probability f, else random on its own;
- a source must be found: signal to noise falls as the root of the width at given flux; line 6.5 (or the source's own if lower), noise 1. For B the ALFALFA 90 per cent flux line is used, or the source's own width if larger. The likelihood is divided by the chance to be found.

| parameter | prior |
|---|---|
| D | flat -1.6 to 0.8 |
| s (dex in pull) | half-normal 0.2, 0.02 to 0.8 |
| f | flat 0 to 1 |
| g (each sample its own) | flat -1 to 3 |
| sig, km/s | normal 7.5 +- 1.5, 4 to 12 |
| rt | flat 0.02 to 0.8 |
| q0 | flat 0.15 to 0.5 |
| e_q (each sample its own) | flat 0.02 to 0.20 |

**Outside the fit, added in quadrature:** star masses x / 1.5; hydrogen fluxes 10 per cent; Hubble constant 70 +- 3; disc instead of point mass (ORI1 T2, -0.025, taken as an error).

## 6. Controls (no word if one of 1 to 3 fails)
1. **Planted skies.** Whole made-up samples on the real galaxies: nuisances drawn from the priors, D = 0 and D = -0.5, A's lines laid on real line-free stretches of the same spectra. At least 12 skies. Mean of (posterior middle - truth) within 0.06; truth inside the 68 per cent interval in 40 to 95 per cent of them.
2. **Real discs with known tilts.** The same line fit on SPARC galaxies with a raw Arecibo spectrum: middle of 2 log (V sin i of the line / outer measured V sin i) within 0.10.
3. **Sabotage.** a0 x 10 must move D by -0.4 to -0.6.
4. Shown: RAW10's own row by its own recipe, -0.507 / -0.545, from the same inputs.

## 7. Words, one per footing
95 per cent interval with the outside errors added.
- **LOW**: A and B apart agree within 2 of their joint errors, and the joint upper end is below -0.10.
- **REACHES THE LINE**: they agree and the joint upper end is at or above -0.10.
- **TWO ANSWERS**: they do not agree.

**FRAGILE** if a counted row changes the word: every gas disc follows the stars (f = 1); no pressure support; q0 fixed at 0.2 or 0.5; no weight for being found; turbulence 10 +- 1.5; B read from W20; A or B alone.
**Shown, not counted:** f = 0; g = 0; A without its weak lines.

**Beside it, no word:** ordinary halos on the same galaxies through the same fit, LCU1's lowest and highest recipes (R1 + NFW, R2 + DC14).

## 8. What would make it better
Whatever the word, the page states how the error splits, and how many galaxies with a gas tilt from resolved maps would halve it (planted skies with f known).

One program. A second, blind one is not part of this page and would be named as owed.
