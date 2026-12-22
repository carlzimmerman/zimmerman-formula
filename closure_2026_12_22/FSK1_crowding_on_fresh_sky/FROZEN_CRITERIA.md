# FSK1 FROZEN CRITERIA: does the need for extra mass round red galaxies climb with crowding on sky nobody has looked at?

2026-12-22. Committed alone, before any script of this lane and before any shear round any lens of this lane was computed. TEST lane, information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings canonical (a0 9.3603e-11) and alt (1.1312e-10 m/s^2), never pooled.

## Why
RGX1 found, after its word was read, that red KiDS galaxies of log star mass 10.9 to 11.3 need 2.4, 3.3, 4.3 and 7.9 star masses under the law from the loneliest to the most crowded quarter (climb +0.51 +- 0.08 in A per quarter). Its own page says the climb needs a frozen test. CGL1 and CGL2 build on it.

## The fresh sky
KiDS-Legacy cells of 0.1 degree (at least 60 weighted sources) north of declination -5 that hold no source of the KiDS-1000 catalogue: 182 square degrees, at the northern and southern edges of the old strip. The old sky (444 square degrees) is the part RGX1 saw.
**Known before:** all of RGX1, GAP1, RBS1. LSI1 kept to the old footprint. KLC1 read shear round X-ray clusters on all of KiDS-Legacy, so a few clusters of the fresh sky have been seen, no galaxy sample. Scouting for this file used positions, redshifts, magnitudes and star masses only (numbers below), no ellipticity.

## Lenses (both skies alike)
- DESI DR1 bright-galaxy group catalogue v1.0, measured redshift (flag 0 or -1), 0.1 < z < 0.5, LOGMSTAR 10.9 to 11.3. Red = QUIESCENT 1.
- Central: no brighter galaxy (absolute r) of the catalogue, whatever its flag, within 1 Mpc and |dz| < 0.005 (1 + z).
- Scouted: fresh 9,698 red and 3,784 blue, old 24,535 and 9,825.
- **Crowding Lambda** = galaxies within 500 kpc less the background from 2 to 4 Mpc, brighter than r_lim(z) = distance modulus - 20.3 + 1.2 z (at most 22.6), as in RGX1. Counted: DESI rows (r < 19.5) with |dz| < 0.04 (1 + z), and KiDS-Legacy galaxies (r 20 to 22.6) with |Z_B - z| < 0.08 (1 + z).
  Both counts are divided by the usable share of circle and ring. Chosen on positions alone: of five recipes this one ranks the old sky's lenses most like RGX1's count (rank correlation 0.72). Galaxies between r 19.5 and 20 are missing from it.
- Quarters: ranks among the red lenses inside redshift slices of 0.05, separately on each sky.

## Signal
KiDS-Legacy shapes and weights, sources with Z_B > z + 0.2, rings 60 to 100, 100 to 160, 160 to 250 kpc, random points taken off (3 per lens), GAP1's compiled loop. A = signal over the law's at N = 1 (stars only, LOGMSTAR as it is), ring weights from the jackknife covariance of all red lenses of that sky
(20 patches in right ascension), the same weights for every quarter. **Climb s** = slope of red A per quarter, error from the jackknife. N by GAP1's fit.

## Order
1. Old sky, open: same program, gives s_old. **KA1: s_old must be above 3 of its errors.** If not, this program cannot see what RGX1 saw and the lane is NOT EVALUABLE.
2. Controls on the fresh sky without any tangential signal: cross shear, planted signals, power.
3. The fresh sky, once.

## Words, per footing
- **CLIMB REPEATS:** s - 2 sigma > 0. Add WEAKER THAN BEFORE if s_old - s is above 2 joint errors.
- **NO CLIMB:** s - 2 sigma <= 0 and s + 2 sigma < s_old.
- **NOT SETTLED** otherwise.
- **FRAGILE** if a stress row changes the word. NOT EVALUABLE if a known answer or a twin fails.

## Known answers and twins
KA2 the loop returns GAP1's stored sums for its own check lenses to 1e-9 (shared code) and a planted N = 1 gives A = 1 within 0.01 in every quarter. KA3 Lambda at random points averages zero within 3 errors, on each sky. KA4 cross-shear climb and cross shear p > 0.001. KA5 crowding shuffled inside cells of mass (0.1) and redshift (0.05), 300 draws: mean climb within 0.03 of zero.
**Twin C** (planted climb equal to s_old, real cross shear as noise, 200 noise draws from the jackknife covariance) must read CLIMB REPEATS more often than any other word; **twin F** (every quarter at the mean A) must never read CLIMB REPEATS in more than 5 per cent. The shares are the power and are printed before step 3.

## Stress rows
DESI count with |dz| < 0.005 (1 + z); sources Z_B > z + 0.3; red weighted to one mass histogram across quarters; lenses within 1 Mpc of an eRASS1, eFEDS or PSZ2 group taken out; mass 10.6 to 11.3; halves instead of quarters scaled to the same slope; flag 0 only; each ring left out in turn.

## Reported, no word
N by quarter with the supply lines (2.8 lonelier half, 4.4 crowded quarter); blue climb; red less blue; both skies together; z below and above 0.3.

## Blind repeat
A separate agent with its own code, given this file and the catalogues only, on the fresh sky. A word it does not get is reported as NOT REPEATED.

## Expectation, written now
CLIMB REPEATS 0.75, NOT SETTLED 0.2, NO CLIMB 0.05.

## What may be said
REPEATS: red galaxies with more company need more mass beyond their stars under the law, also on sky not used to find it. Standard cosmology expects that too, so it does not favour the law; it says where the law on stars runs short. NO CLIMB: RGX1's climb was at least partly luck of its sample.
