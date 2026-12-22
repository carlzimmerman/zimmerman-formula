# SGT1 FROZEN CRITERIA: does the Sagittarius stream turn where form B's flat curve says?

Written 2026-12-22, committed alone, before any program of this lane exists in the repository and before any stream was computed in any model. TEST lane. INFORMATION ONLY:
adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. The footings (canonical a0 = 9.36e-11, alt 1.13e-10 m/s^2) are never pooled.

## 1. Question

Form B's Milky Way has an almost flat circular speed: 187.8 / 178.0 / 174.0 km/s at 20 / 50 / 100 kpc (canonical), 194.8 / 185.8 / 181.9 (alt). FHS1 and FHS2 (closure_2026_12_22) ask about the pull at 80 to 120 kpc
through the speeds of halo stars, and their largest error is how steeply the stars thin out. The torn-off stars of the Sagittarius dwarf galaxy give the shape of the pull from 15 to 100 kpc without any star count.
The leading arm turns back at about 48 kpc, the trailing arm at about 100 kpc, and the angle between the two turning points, seen from the Galactic centre, depends on how fast the pull falls outward.
**Does a stream made in form B's field turn at the observed places?** The repository has never tested this (searched 2026-12-22).

## 2. Known before freezing (read today)

- Belokurov et al. 2014 (arXiv:1301.7069; BHB and giants): turning points at 47.8 +- 0.5 and 102.5 +- 2.5 kpc, angle 93.2 +- 3.5 deg. A flat curve gives about 120 deg, they say, so the pull must fall faster.
- Hernitschek et al. 2017 (arXiv:1710.09436; PS1 RR Lyrae): stream longitudes 63.2 +- 1.2 and 167.6 +- 0.4 deg at 50.9 +- 0.5 and 91.1 +- 0.1 kpc from the Sun; angle printed 96.8 +- 1.3 deg. My own conversion of their two points: 45.9 and 98.4 kpc from the centre, 99.0 deg.
- Gibbons et al. 2014 (arXiv:1406.2243), no Magellanic Cloud: mass inside 50 / 100 kpc 2.9 +- 0.4 / 4.1 +- 0.7 e11 Msun. Vasiliev et al. 2021 (arXiv:2009.10726), with the Cloud (1.3 +- 0.3e11): 3.85 +- 0.1 / 5.6 +- 0.4 e11. Form B: 3.68 / 7.04 (canonical), 4.01 / 7.69 (alt).
- Thomas et al. 2017 (arXiv:1705.01552): a MOND simulation (5.6e10 Msun of ordinary matter, a0 = 1.2e-10) reaches just past 100 kpc and matches the arms on the sky; the angle is not given.
**Expectation:** the angle comes out too large on both footings, so LEANS or FAILS. No stream has been computed here yet.

## 3. Data

PS1 RR Lyrae (Sesar et al. 2017; S3ab > 0.9, distances good to 3 per cent) within 9 deg of the stream's plane. In bins of 5 deg of stream longitude the distance spread is fitted with a Gaussian (the stream) on a power-law background
(the smooth halo), as Hernitschek et al. did. Each bin's mean distance is turned into Galactocentric radius r and angle phi in the debris plane (pole l = 275, b = -14 deg). The turning point of each arm is the top of a parabola through r(phi)
within 25 deg of its largest value. Leading arm: longitudes 30 to 110 deg, 30 to 70 kpc from the Sun. Trailing arm: 130 to 200 deg, 60 to 130 kpc.
Three numbers: r_L, r_T, and the angle psi. The same steps are applied to every computed stream. Errors: 1000 resamplings of the stars, plus 3 per cent of r for the distance scale (shared by r_L and r_T and by the dwarf's own distance), plus the
accuracy of the stream program from section 6. If my numbers differ from both published sets by more than 5 kpc or 6 deg: NO VERDICT until explained.

## 4. Streams

Gibbons et al.'s recipe: the dwarf is followed back from where it is today; stars are let go at its two tidal points with its own velocity plus a random part sigma, and then feel the Galaxy and the dwarf (a Plummer sphere). Added: the Large Magellanic Cloud as a
moving body that also pulls the Galaxy off its place. Every body carries its own pull and the pulls add up; form B's rules have no effect of outside pulls on a body's inner pull.
Fields: form B from FHS1's field table (census baryons, Rule 6 beyond 99.5 kpc), continued inside 10 kpc with the same law; spherical. Comparators: H (DESI's halo), N (Newton, ordinary matter only), NFW2 (census baryons plus an NFW halo with free mass and
concentration: the like-for-like rival, two free numbers), TF (Gibbons' curve v0, rs, alpha: a free curve, three numbers).
Free within priors, for every field alike: Sgr's distance 26.5 +- 1.0 kpc, radial velocity 142 +- 2 km/s, proper motion (-2.692, -1.359) +- 0.03 mas/yr, the Sun's rotation speed 245.6 +- 3 km/s; the dwarf's mass 1e8 to 5e9 Msun (flat in the logarithm), its size 0.2 to 2 kpc, sigma 0.5 to 20 km/s, start 1.5 to 5 Gyr ago;
the Cloud's mass 0 to 2e11 Msun (Hernquist, scale 8.5 kpc x (M / 1e11)^0.6), its distance 49.6 kpc and motion as measured (1.91, 0.23 mas/yr; 262 km/s).
Sun: R0 = 8.122 kpc, z = 20.8 pc, (12.9, 245.6, 7.78) km/s.

## 5. Words, for each footing by itself

Lowest chi^2 over the free numbers: three data plus the Gaussian priors, compared with 3 degrees of freedom. Probability p.
**PASSES** p >= 0.05; **LEANS AGAINST** 0.0027 <= p < 0.05; **FAILS** p < 0.0027; **NO VERDICT** if KA1 or KA2 below fails.
FRAGILE is added if a variant changes the word: v1 no Cloud; v2 the Cloud fixed at 1.5e11; v3 Belokurov's three numbers, v4 Hernitschek's (my conversion); v5 all stream distances x 0.95; v6 stars let go only near the closest passages; v7 disc-shaped ordinary matter with the law applied at every point; v8 the dwarf's distance free from 24 to 29 kpc.
**Reading rule:** if NFW2 passes and form B fails, the stream speaks for a falling curve and against form B's flat one, like for like. If NFW2 fails too, the test says nothing about form B alone. H is printed, not graded.

## 6. Known answers, before the real stream is compared

- KA1: Gibbons' own N-body test. TF field with v0 = 210 km/s, rs = 12 kpc, alpha = 0.45; Plummer dwarf 6.4e8 Msun, 0.85 kpc; orbit between 17 and 75 kpc, 2.5 periods: their N-body stream turns at 54.6 +- 1.0 and 90.5 +- 1.2 kpc with psi = 85.8 +- 1.3 deg.
  Passed if mine agrees within 3 kpc, 5 kpc and 5 deg. The differences found (at least 1.5 kpc, 3 kpc, 3 deg) are the program's accuracy.
- KA2: angle between successive turning points of plain orbits: 0 in a point-mass field; in a flat curve the numerical integral of the standard formula to 0.5 deg.
- KA3 (printed, FRAGILE if missed): TF fitted to the data without the Cloud gives the mass inside 100 kpc within 2 errors of 4.1 +- 0.7e11, and with a Cloud of 1.3e11 within 2 errors of 5.6 +- 0.4e11.
- Mutations after the run: M1 the dwarf's proper motion with its sign flipped; M2 the two arms' data swapped. Each must raise chi^2 by more than 9 for the best field.

## 7. What would mend it (information, no word)

One change at a time to form B, the free number scanned: (a) no more cold dark energy beyond a radius r_end (the enclosed mass stays constant outside); (b) an outside pull of size e x a0 acting as in the law's one-dimensional formula; (c) the ordinary mass. For each: the value
the stream prefers, its range (chi^2 + 1), and whether that value is allowed by what is already on record.
Also printed: the speeds of DESI's RR Lyrae labelled Sgr along both arms against the best stream of each field. They have not been looked at.

## 8. Order

This file alone; programs and known answers; the data's three numbers; the fits, once; mutations; a blind repeat by an agent that gets this file and no number. Departures into DEPARTURES.md. Limits named now: a rigid Galaxy and Cloud, no friction on the dwarf, one dwarf of fixed mass, a spherical field.
