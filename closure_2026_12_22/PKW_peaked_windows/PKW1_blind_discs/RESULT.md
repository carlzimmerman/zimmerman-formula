# PKW1 RESULT: blind repeat of the peaked window law on discs, at the Sun and on the Milky Way curve

2026-12-22. Information only; adopts nothing; moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Canonical and alt are never pooled.

| m = 3 | canonical | alt |
|---|---|---|
| **word, all frozen tests** | **FAILS AT G12** | **FAILS AT G12** |
| discs and Sun alone | G10a AND SUN ONLY | DISCS AND SUN FIT |
| Milky Way curve (G12's rule) | FAILS | FAILS |

m = 4 has the same words. m = 0: FAILS AT THE SUN, G12 on both footings.

**Which word the frozen criteria call for.** G12 was not added later: PKW1's frozen paragraph lists the Milky Way curve by MGR1's G12 rule among the tests, next to SPARC and the Sun. It gives three words and does not spell out how a G12 fail enters them. NOTES.md, committed before any number, fixed the reading used here: a FAILS at G12 gives FAILS AT G12, with the word from discs and Sun printed beside it. Only the explanation of the G12 fail (`mw_context.py`) was added afterwards.

## In plain words
- **Galaxies:** the law follows the 175 rotation curves about as well as the record's own exact field (AQUAL). On canonical it needs heavier stars in slow galaxies than in fast ones by 0.17 to 0.25, more than the 0.15 allowed; AQUAL misses the same line.
- **The Sun:** the pull toward the disc is allowed by the rule. That is because the four counts of ordinary matter are far apart, not because every count fits: on two to three of the four the law is 3 or more errors off.
- **Milky Way curve:** it is too slow for the published speeds. The windows are not the cause: the plain law does the same on the same matter.
- **The plain window (m = 0) pulls far too hard toward the disc.** The peak is what cures that.

## Numbers

SPARC (lines: rms at most 0.0660 with median U 0.50 to 0.80; tilt within 0.15). First value: QX8's ring gas; second: smooth gas, the run that passes the grid check.

| | rms | median U | tilt | G10a | G10b |
|---|---|---|---|---|---|
| canonical m = 3 | 0.0561 / 0.0555 | 0.59 / 0.59 | +0.170 +- 0.122 / +0.250 +- 0.111 | PASS | FAIL |
| canonical m = 4 | 0.0546 / 0.0549 | 0.59 / 0.59 | +0.190 +- 0.125 / +0.280 +- 0.115 | PASS | FAIL |
| canonical m = 0 | 0.0628 / 0.0603 | 0.62 / 0.61 | +0.270 +- 0.138 / +0.280 +- 0.134 | PASS | FAIL |
| alt m = 3 | 0.0557 / 0.0548 | 0.52 / 0.52 | +0.130 +- 0.094 / +0.130 +- 0.084 | PASS | PASS |
| alt m = 4 | 0.0546 / 0.0547 | 0.52 / 0.52 | +0.100 +- 0.095 / +0.130 +- 0.086 | PASS | PASS |
| alt m = 0 | 0.0659 / 0.0633 | 0.55 / 0.54 | +0.200 +- 0.126 / +0.220 +- 0.117 | PASS | FAIL |
| control AQUAL, canonical / alt | 0.0560 / 0.0558 | 0.58 / 0.52 | +0.170 / +0.090 | PASS / PASS | FAIL / PASS |
| control algebraic law, canonical / alt | 0.0541 / 0.0537 | 0.52 / 0.44 | +0.020 / -0.020 | | |

The tilt's error is larger than its distance from the line in every m = 3 row (0.02 to 0.10), so G10b is weak evidence either way. Without UGC02953 no word for m = 3 or 4 changes.

Pull toward the disc at the Sun, 1.1 kpc, Msun/pc^2, by census row, against 66.4 +- 2.2 (d = distance of the measured value from the band over the rows, in errors; 3 or more fails):

| | low | middle lower | middle upper | high | d | rows 3 or more errors off |
|---|---|---|---|---|---|---|
| canonical m = 3 | 57.1 | 59.0 | 70.4 | 72.7 | 0 | 2 of 4 |
| canonical m = 4 | 49.7 | 53.5 | 63.9 | 67.5 | 0 | 2 of 4 |
| canonical m = 0 | 86.3 | 91.6 | 105.0 | 109.4 | 9.0 | 4 of 4 |
| alt m = 3 | 59.8 | 61.4 | 73.1 | 75.3 | 0 | 3 of 4 |
| alt m = 4 | 51.4 | 55.2 | 65.8 | 69.4 | 0 | 2 of 4 |
| alt m = 0 | 92.6 | 98.1 | 112.2 | 116.8 | 11.9 | 4 of 4 |

Milky Way curve, km/s, lightest to heaviest stars:

| | at the Sun | 20 kpc | 50 kpc |
|---|---|---|---|
| canonical m = 3 | 207.8 to 224.1 | 189.6 to 200.5 | 176.0 to 184.4 |
| canonical m = 4 | 206.4 to 222.8 | 190.4 to 201.2 | 177.2 to 185.5 |
| alt m = 3 | 213.1 to 229.4 | 196.7 to 207.7 | 183.8 to 192.4 |
| alt m = 4 | 211.5 to 227.9 | 197.6 to 208.6 | 185.1 to 193.7 |

- **Canonical fails at 20 kpc.** All votes there go against it (Monari et al. 217.9 +- 2.8, Dillamore et al. 214.9 +- 3.5), with or without Brooks et al.
- **Alt fails at 50 kpc** by Brooks et al. alone (169.5 +- 3.0), the vote that already fails form B there; without it, NOT DECIDED.
- **Context, after the result** (`mw_context.out`). In the plane the law is within about 1 km/s of AQUAL and of the algebraic law on the same matter. The algebraic law and the sealed disc-hugging field both get the same words from the rule. Form B's sealed round curve is about 10 km/s faster at the Sun and 4 at 20 kpc, and it reads NOT DECIDED on canonical.

## Where it misses (m = 3)
- **Against the algebraic law** the pull is weaker in the inner parts of discs, most in faint ones: median -0.08 dex at 0.5 to 1 disc length, and -0.37 dex or lower in the worst 5 per cent of points inside half a disc length. Beyond 3 disc lengths it agrees within 0.01 dex in the median.
- **Most of the misfit is not the law's own.** UGC06787 (12 to 16 per cent of it on canonical), UGC02953, UGC06786 and DDO161 miss about as badly under the algebraic law.
- **Made worse by this law:** UGC00128, NGC5371, NGC6015 and NGC5985 (predicted slightly too fast on average); UGC05764, UGC06667 and UGC00731 (predicted too slow, by 0.18, 0.25 and 0.08 dex in pull on canonical, UGC05764 at the upper edge of the star mass).
- **Overall** it predicts too much pull inside one disc length (about 0.03 dex canonical, 0.02 alt) and where the pull of ordinary matter is above 3 a0 (0.03 dex); between a0/10 and a0 it predicts 0.01 to 0.02 dex too little.

## e(u)
Solved by a Mellin transform, not fitted. For small u, e goes to C / sqrt(u) with C = 1.7214 (m = 3), 2.1881 (m = 4), 0.3868 (m = 0); for large u to 0.2716 / u (m = 3) and 0.2901 / u (m = 4). It is positive and smooth, and no zero of the transform was seen on the real strip, where one would make it ambiguous.

## Checks
- Point mass, g_N/a0 = 1e-5 to 1e3: 4e-9 (line 1e-3). Small ball seen by the disc program: 9e-5. Gaussian lump against a separate round program: 3e-5.
- With e = w = 1 the disc program returns Newton, and with w = c uncut Newton/3, on the lump (3e-4, 3e-7). On real galaxies the third is right to 0.6 per cent at 95 per cent of points. Newton at the Sun equals RKZ2's table to 0.01.
- **Grid line (0.005 dex): FAILS with QX8's ring gas (0.056), PASSES with smooth gas (0.0013) and on unchanged matter (under 0.0001).** See DEPARTURES.md, 4.
- Milky Way: doubling changes the numbers at the Sun by 0.06 per cent; the rest of the curve was not doubled.
- Masses (`gas_check.out`): stars 1.00 of the catalogue light in the median; gas 0.88 of 1.33 M_HI in the median (rings stop at 1.1 times the last radius). The upper-half trap does not apply, since full densities are used.
- Points set to 0 by the guard: 10 of 16955 for m = 3 and 4 with ring gas (UGC01281, UGC07577, UGCA444), 0 with smooth gas.
- Mutation (deep constant times 2/3): the point-mass check is off by 33 per cent, G10a fails for every m and footing (rms 0.067 to 0.078, median U 0.78 to 0.86), both programs exit 1.

## Limits
- Every planned run ended. Not done: doubling of the Milky Way curve away from the Sun.
- Not fully blind (DEPARTURES.md, 1). m is chosen by hand.
- Nothing is tested here on growth, gas, lenses, or a body in motion or in an outside field.

## Files
`eofu.py`, `disc.py`, `checks.py`, `gas_check.py`, `sparc.py` (solves; `PKW1_FIX=1`, `PKW1_SMOOTH=1` or `2`, `PKW1_MUTATE=1` for the other runs), `grade.py`, `mw.py`, `mw_context.py`, their `.out` and `.json`; `parts*` hold the solved pulls. The parts of the mutation and of the seven-galaxy run are not stored; `sparc.py` makes them again.
