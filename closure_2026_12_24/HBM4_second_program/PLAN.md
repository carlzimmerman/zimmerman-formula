# HBM4: plan of the second writer, committed before any real fit

Written from `BRIEF.md` alone. So far only the input tables, the masses and radii and the noise of line-free channels
have been looked at. No line has been fitted.

## Reading of points the brief leaves open
1. **Noise.** Channel rms from channels more than 300 km/s from cz, cut at 3.5 sigma until stable. The correlation is the
   pooled one of all 143 spectra: 0.659 at one channel, 0.165 at two, zero beyond (measured below 0.01 out to lag 9).
   The 3 per cent term is added in quadrature to the rms of every channel in the window, with the same correlation.
2. **Line.** Rings at the 232 radii x of the table; the exact speed distribution of each ring; gaussian of sig_j and of
   11 km/s FWHM. Templates have unit area, so "flux flat" means flat in the total flux. The model is read at the channel
   centres. The flux (above zero) and the straight baseline (flat, no limits) are integrated by formula, the centre and
   the lopsidedness a on grids whose steps are at most 0.6 of the peak's own width.
3. **Limits.** Vrot sin i above 300 km/s has likelihood 0: such a line leaves the window.
   If Vflat^2 - k sig^2 is below 1, Vrot = 1 km/s.
4. **"Cut to"** means a truncated distribution, normalised again, for priors and for sig_j, rt_j, a.
5. **Star disc.** Density of cos i proportional to q(i)^gg, normalised. Rice density of 1 - q as written, not normalised
   again at q = 0.
6. **Chance to be found.** W is the full width between the outermost half-peak points of the line with a = 0. The average
   runs over n, sig_j, rt_j and the gas tilt: f times the star disc's tilt density (with q^gg) plus (1 - f) times flat.
   S, rms and dv are the galaxy's own. The chance at its own W50 uses the table's W50.
   The row "no division" drops the whole factor; the part left would hold only tA, dA, wA.
7. **Which footing** changes only the speed of the law at R.

## Numbers
- V_R grid: step 0.06 in ln V, 4 to 600 km/s. Tilt: 30 cells of 3 degrees. sig_j: 11 nodes, 4 to 12. rt_j: 12 nodes, 0.02
  to 1.46. Between nodes the likelihood is integrated on finer points (4 x in ln V, 3 x in tilt, 4 x in sig_j and rt_j).
  Line table: Vrot sin i every 2 km/s with cubic interpolation.
- Finer version for control 2: ln V 0.04, 45 cells, 17 and 18 nodes, Vrot sin i every 1.5 km/s.
- Sampler: Metropolis steps with proposals that learn during the burn-in only; steps on all parameters, plus several on
  the cheap ones (D, s, f, q0, gg, e) in between. At least two chains per fit; the split R-hat of D must be below 1.03,
  otherwise the run is made longer. Middle = median; interval = 16 to 84 per cent.

## Controls
- Control 1: 16 planted skies (8 at D = 0, 8 at -0.5), canonical. Each sky draws one set of nuisances from the priors and
  keeps each galaxy's own S, masses, radius, rms. Speeds, tilts, sig_j, rt_j are drawn from the model and accepted with
  the model's chance to be found; the star axis ratio is drawn from the Rice law; centre flat within 40 km/s; a from its
  prior; the 3 per cent term as noise. The line is laid on a stretch of real line-free channels of the same spectrum where
  there is room, else of another spectrum scaled to the same rms. The planted W50 is the model's W.
  The words of control 1 are read on the joint fit (A + C). A alone and C alone are fitted too and shown beside.
- Controls 2, 3, 4 are read on the joint canonical fit (control 3: a0 x 10 against a0 x 1).
- Before control 1: parts tested on known answers (line shape against random particles; the marginal line likelihood
  against direct integration; the galaxy likelihood and the chance against random draws; densities integrate to 1).

## Outside errors
- Own calibration error of a sample: the larger of 0.034 and x, where x^2 = scatter^2 of (middle - truth) minus mean
  squared half-interval, over the joint planted fits, 0 if negative.
- Own error of A or C: calibration, stars 0.0125, gas flux 0.020, in quadrature. Common: 0.018 and 0.025.
- For A - C: both fit errors and both own errors. The common ones cancel.
- For A + C: own error x sqrt(wA^2 + wC^2), with wA + wC = 1 set by the inverse squares of the two samples' fit errors
  (its calibration part never below x), and the common ones.
- "Joint 95 per cent upper end": median + sqrt[(97.5th percentile - median)^2 + (1.96 x outside error)^2].

## Rows
As in the brief, for both footings, A, C and A + C fitted anew. The row without C's bright galaxies uses SN(W50) of the
formula for A with C's own S, rms and dv.

If a step must change, the change and its reason go to `DEPARTURES.md`, and the failed output is kept.
