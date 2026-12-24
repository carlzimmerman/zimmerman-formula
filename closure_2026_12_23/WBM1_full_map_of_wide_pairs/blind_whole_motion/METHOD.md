# R2 method, fixed before any real B was computed
1. Relative velocity vector: 3-D difference of the two space motions, both at one distance (error-weighted mean parallax, offset removed) and one radial velocity
   (error-weighted mean; takes out perspective), projected on the sky at the midpoint, split into part along / across the joining line, over vc.
2. Masses: own table absolute G -> mass (main sequence), evolved stars and white dwarfs by place in the colour-magnitude diagram; 8 per cent random mass scatter in the model; common mass scale free, prior ln M +-0.10.
3. Orbits: Kepler, random orientation and phase, a^-1.6 law (weight (s/a)^0.6 at given s), eccentricity bins of 1/8, density of (along, across) on a grid per bin. p(e)=(1+alpha)e^alpha,
   alpha linear in log s, parameters = its value at 3 and at 12 kAU, held inside -0.95..6.
4. Speed factor q = sqrt(mass scale)*(1+B f(y)), y with the projected s. 
5. Likelihood per pair (vector, given s): mixture of clean orbit, orbit + fast hidden star (P<30 yr), orbit + slow hidden star (P>30 yr), chance pair (flat in velocity, share ~ s^1.6, half-normal prior 0.01 at 10 kAU).
   Convolved with own 2x2 error (extra factor n, prior ln n +-0.3), the line-of-sight-depth term, mass scatter and kicks by Monte Carlo; divided by chance to pass the pair finder's cut on the raw proper-motion difference.
6. Hidden stars: log-normal periods (10^5.0 d, 2.3 dex; M hosts peak 10^4.6, 1.8 dex), mass ratio flat 0.05..1, thermal-ish inner e (flat 0..0.95), light by the mass table, photocentre orbit, straight line fitted over 5.5 yr;
   rejected if residual wobble makes RUWE>1.4, if resolved, if inner a > s_wide/5 (3-body stability), if RV wobble breaks the RV cut. Shares hf, hs = share among pairs that survive these but before the speed cut.
7. Fit: maximum posterior, B profile (delta chi2 = 1) = error; made-up skies tell whether that error is honest.
8. Fit quality: counts in cells of (speed, direction, separation) vs mean of made-up skies from best fit; chi2 and lnL against those of the made-up skies.
Main: offset off, all pairs; near/far apart; canonical/alt apart. Rows as in brief + mass-dependent mass error free (extra).
## Notes made after the first real run
- alpha in the fit is that of pairs AT GIVEN SEPARATION; the first made-up skies drew e before the separation weight, which makes the fitted alpha read about 0.15 higher (B not touched).
  The first quality test had the same mismatch; it was redone (gof2.py) with e drawn at given separation.
- Extra rows: slow share free with separation, main sequence only, halves, other hidden population, second low-eccentricity family (mix.py).
- During set-up (before any fit) a pkill by script name (t1.py) may have hit another worker's program of the same name (22:15).
