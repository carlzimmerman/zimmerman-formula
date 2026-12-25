# WBM17, second program: what the rules leave open and how I chose (written before the reading)

Independent of the first program: none of its files, outputs or numbers was opened, only FROZEN_CRITERIA.md. That page quotes the first program's counts and its known answers, so those were seen.

**Pairs** (`pairs.py`)
- Both finder lists are joined and doubles taken out. Distance = weighted mean of the two parallaxes plus 0.060 mas (the middle correction quoted in WBJ1's rules), the same for all stars.
- "Distances agreeing": within 4 errors and 8 pc (the registered cut). "Two-peaked": Gaia's percentage at most 2 for both stars. Total mass 0.464 to 4.31, as registered.
- Solved, kind 1: a row of type Orbital or AstroSpectroSB1 and no RUWE in the main table. Kind 2: every orbit row under 100 days and RUWE below 1.4. Neither if on the lists of accelerations, drifts, several orbits or movers with variability. Other rows in the orbit table of a kind 1 star are allowed.
- Error of the speed: root mean square of the two axes, both stars, over the circular speed.
- Result: 4,677 pairs (rules 4,597, 1.7 per cent more); 760 weak on canonical (750); near 365, far 395 (355, 395). The small rest is my masses and the constant parallax correction.
- No cut on radial speeds and none on third stars nearby: the rules do not name them.
- Masses: my own table of absolute magnitude against mass for dwarfs. White dwarfs and giants are not taken out.
- The common motion of the pair (needs the radial speed; the ordinary star's counts more) is taken off star by star, in space.

**Skies** (`sky.py`)
- Orbits as WBM8 defines them: e up to 0.99, shape taken at the projected separation, sizes by the three slopes. Orbits carry weights instead of being drawn from the law.
- With e capped at 0.99, thermal orbits give mean cos 2 psi = -0.02, not 0; with no cap it is 0. WBM8's cap is kept, since its shapes were measured with it.
- Masses scattered by 5 per cent (12 for solved stars), log-normal, star by star.
- Hidden star: in either star with equal chance; mass share even from 0.08 Suns to equal; size even in log from 0.1 au to the limit of stability; thermal; motion of the light's centre over 5.5 years; it also adds its mass. No test whether Gaia would have seen it; a version with that test is shown without a vote.
- Pairs with no radial speed get an error of 30 km/s for it. Depth of the orbit is in. The finder's cut acts on every sky.

**Fit** (`fit.py`): counts in steps of 0.1 in ln x, against made-up spreads for boosts of -1, 0, 1, 2, joined by a cubic in beta. Free: beta (-1.5 to 2.5), scale, h (0 to 0.8). A share of 0.0001 is spread evenly, so that no step is empty.

**Reading** (`read.py`)
- Skies: 100 per gravity and footing, shapes and sizes drawn anew within WBM8's errors, with the share h that the first fit gives on that footing.
- G2: near, far and together are each fitted. The skies of the nearer gravity decide; both are printed.
- G3: WBM8's bins are not in the rules. Mine: 2, 3.5, 6, 10, 17, 30 thousand au, near and far apart: 10 means, with the spread of the skies.
- G4: skies of the nearer gravity.
- Second way: the registered pipeline's own functions and its own made-up population; share = place between the mean gamma of the Newton and of the law skies. The 0.10 is not added to the error of the difference.
- Row 7: e^1.3 at every separation (WBJ1's words). Row 10: weights from a logistic fit on distance, both brightnesses and period, for pairs above 4 a0 to look like those below a0, cut at the 99th percentile. Row 11: close pairs with error below 0.15; no chance number asked for, because the far list has none there.
- LEANS also covers 2 to 3 errors on one footing and more on the other.
- Old and new together: WBM8's 0.03 +- 0.24 and 0.02 +- 0.23, with my shape error taken as shared.

**Known answers** (made-up skies, 40 each, `known_first.out`): Newton -0.01 / -0.01, the law 0.95 / 0.96, each +- 0.03 (canonical / alt). Lean below 0.1, nothing mended.

**Fixed after the rehearsal on a planted sky (`read_try.out`, 20 skies), before the reading:** G2 fails when the data lie above 99 or more of the 100 skies. The rehearsal's NO FIT is what 20 skies give now and then.
All known answers (`known_first.out`): with h 0 or 0.25, or solved errors 1.4 times larger, beta moves by 0.04 at most. If the true shapes were the published ones, Newton would read -0.22 / -0.19 and the law 0.72 / 0.75.

**After the reading** (the text above, and all programs but two, are as in `frozen_before_reading.sha256`): `own_shapes.py` and `directions_check.py` were written once G3 had failed. Nothing in the first reading was changed; only numpy's warning lines were taken out of `read.out` and `read_try.out`.
