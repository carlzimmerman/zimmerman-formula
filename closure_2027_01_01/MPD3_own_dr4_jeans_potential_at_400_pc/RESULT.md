# MPD3 result: our own Gaia DR4 vertical Jeans measurement of the potential between 100 and 400 pc is too loose to test ODF1's flattened shape (ALLOWS by the rule, n = 1.4 and 1.6), though its central value sits low, below even stars and gas alone

2027-01-01. [Frozen page](FROZEN_CRITERIA.md) 2fbbb717b0, committed alone before any program and before any DR4 star
below |z| = 0.2 kpc was read. [Departures](DEPARTURES.md) D1 to D3, D1 and D2 written before the data were read.
**INFORMATION ONLY.** Self-built from KZD1's DR4 rows; not independent of the theory's author; not blind under G16-P.
This lane moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings are canonical / alt, never pooled. Cold dark
energy, never a particle.

## The words

| | canonical | alt |
|---|---|---|
| **As frozen** (the page's estimator) | **NOT SOUND**: it fails its mocks (-8.9 %, -5.9 %, -25 % with D1's volume; -10.8 %, -7.8 % as first run) | same |
| **With D1 and D2** (segment 100 to 400 pc, form-free) | **OUR JEANS MEASUREMENT ALLOWS THE FLATTENED SHAPE**, n_J = +1.37 | **ALLOWS**, n_J = +1.63 |
| Mocks (D2 estimator, five seeds each of three potentials) | mean bias -0.8 %, +3.5 %, +7.4 %: PASS | |
| Rows (KZD1's 48 files by hash, 825,362 rows) | PASS | |
| Sabotages S1, S2, S3 (on the D2 estimator) | all bite (+76 to +81 %; -320 to -460 %; +50 to +66 %) | |

**In plain words.** Our own measurement gives Phi(400 pc) - Phi(100 pc) = **236.7 +- 13.7 (stat) +- 76.4 (total)
km^2/s^2** at the Sun. ODF1's flattened shape needs at least 341.6 (canonical) and 361.1 (alt) on its most generous
count. That is 7.7 and 9.1 statistical sigma above our value, but only 1.4 and 1.6 total sigma, because the systematics
are large (73 km^2/s^2 in quadrature). The rule says ALLOWS when n < 2, so the word is ALLOWS. It means the test is too
loose to exclude, not that the data favour the flattened shape. The central value points the other way: it is below
stars and gas alone on McMillan's count (280.8), and below what Widmark+2021's 301.8 would give over the same segment
(about 274 for a potential of mock A's shape).

So this second method neither confirms nor overturns MPD2. Widmark+2021's phase spiral (301.8 +- 6.0) remains the one
measurement strong enough to exclude the shape.

## 1. The measurement (COMPUTED, `mpd3.py`, `mpd3.out`)

Tracers: KZD1's luminous red giants (|b| >= 20 deg, G <= 15, -1 <= M_G <= 1), annulus R0 +- 0.5 kpc, folded in |z|.
The lowest slice (0 to 50 pc) holds 330 stars; 100 to 400 pc holds about 6,000 per 50-pc slice.
<v_z^2>^0.5 is 18.5 km/s at 0.1 kpc and 22.9 at 0.4 kpc.

| systematic | values | shift |
|---|---|---|
| (a) parallax bias x0 / x2 | 252.0 / 234.4 | 15.3 |
| (b) abs(b) >= 30 deg | 260.2 | 23.5 |
| (c) M_G [-1, 0] / [0, 1] | 209.6 / 238.5 | 27.1 |
| (d) z_sun 0 / 27 pc | 266.0 / 236.1 | 29.3 |
| (e) sextic s2 / quadratic ln nu | 213.1 / 235.6 | 23.6 |
| (f) s2 fitted to 0.6 / 1.2 kpc | 213.5 / 261.6 | 24.9 |
| (g) tilt off | 228.8 | 7.9 |
| (h) north / south | 276.6 / 206.5 | **39.9** |
| (i) half-width 0.3 kpc | 248.3 | 11.6 |
| bootstrap (200) | | 13.7 |
| mock floor 7.37 % | | 17.5 |
| **total** | | **76.4** |

Every variant lies between 206.5 and 276.6, all below ODF1's smallest segment (341.6). The largest term is the north-south
difference (70 km^2/s^2), larger than any other; the Sun's height and the magnitude window come next. The rule adds
each shift in quadrature, which is conservative when several shifts share a cause.

Information: the frozen two-sech^2 estimator gives a full Phi400 of 236.4 (its mock floor is 25 %, so this is not
scored). It gives K_z / 2 pi G = 47.5 Msun/pc^2 at 0.5 kpc, beside KZD1's 46.56 +- 4.03 at R = 8.0 kpc from slices
above 0.2 kpc: the two programs agree there.

## 2. Model side (`mpd3_models.py`, MPD2's program imported unchanged, f = 1)

| | segment Phi(0.4) - Phi(0.1), smallest of 25 counts | on McMillan's own count |
|---|---|---|
| ODF1 canonical | 341.6 ("high" row on McKee's count, whole galaxy) | 419.1 |
| ODF1 alt | 361.1 (same) | 440.0 |
| baryons alone | 211.2 to 280.8 over all counts | 280.8 |

## 3. What went wrong on the way, and what it means for the method

- **The page's estimator failed its own mocks** before the data were read, for two reasons found on the mocks only.
  (1) KZD1's Monte Carlo volume is too coarse below 0.1 kpc (about 36 points in the lowest slice). KZD1 never used
  those slices. (2) A smooth two-sech^2 fit cannot follow a potential that rises fast within 100 pc. D1 fixed (1);
  D2 changed the scored quantity to the segment 100 to 400 pc with a form-free estimator. Both were written before
  any DR4 star below 0.2 kpc was read, but after the mock numbers were seen. So the reading with D1 and D2 is not the
  page's estimator, and the page's word is NOT SOUND.
- **|b| >= 20 deg is the limit.** The sample (KZD1's, built for 1 to 2 kpc) has few stars near the plane, and the
  north and south halves disagree by 70 km^2/s^2. A sample built for the first 400 pc would need low latitudes
  (dust and crowding), as the phase-spiral and local-volume studies use.

## 4. Tags and limits

- COMPUTED: `mpd3.py`, `mpd3_models.py` (sha256 in `SHA256SUMS`). Quoted: Widmark+2021, KZD1's 46.56 +- 4.03.
  FITTED: kappa = 1/2, 5.41, L*.
- The mock potentials are one family (Kuijken-Gilmore form with three isothermal populations, no errors, no tilt). The
  floor covers their biases only. The diagnostic scripts behind D1 and D2 are not in the lane (mocks only); the lane's
  program repeats the D2 mock families before reading data.
- One data run (1,283 s). No Lean file. Nothing deposited; nothing graded.

## Files

[`FROZEN_CRITERIA.md`](FROZEN_CRITERIA.md), [`DEPARTURES.md`](DEPARTURES.md), [`mpd3.py`](mpd3.py), [`mpd3.out`](mpd3.out),
[`mpd3_results.json`](mpd3_results.json), [`mpd3_models.py`](mpd3_models.py), [`mpd3_models.out`](mpd3_models.out),
`mpd3_models.json`, `mpd3_mocks_AS_FROZEN.out`, `mpd3_mocks_D1_volume_only.out`, `mpd3_mocks_SABOTAGE_{S1,S2,S3}.out`,
`SHA256SUMS`.
