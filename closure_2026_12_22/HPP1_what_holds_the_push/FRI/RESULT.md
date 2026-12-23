# FRI: **HELD BY HAND canonical / HELD BY HAND alt.** Friction of growing space can hold a0, and galaxies do not disturb it, but the field's mass must be chosen by hand below about 1e-33 eV, and nothing cancels an added constant

2026-12-22. Not blind (`PLAN.md`). No independent review yet. Information only; adopts nothing; kappa = 1/2, 5.41 and L* stay FITTED. Footings are never pooled; pairs are canonical / alt. M is the reduced Planck mass, H0 today's growth rate, c = hbar = 1.
Program: `fri.py` (all pass, `fri.out`); with friction of the wrong sign it fails (`fri_MUTATE.out`).

**What alt means here.** The field carries the dark energy only. On alt, 1.1312e-10 is taken as today's a0. If alt meant that a0 follows the critical density at all times, a0 would be 1.79 times larger at z = 1 and friction could not hold it: DOES NOT HOLD.

## (a) Does it hold?

Field at rest early on, energy m^2 x^2/2, 0.685 of the total today, matter 0.315:

| m/H0 | 1+w today | 1+w, mean z < 1 | a0(z)/a0 at 0.5, 1, 2 | x today / M |
|---|---|---|---|---|
| 0.3 | 0.013 | 0.008 | 1.007, 1.010, 1.012 | 6.7 |
| 0.5 | 0.036 | 0.022 | 1.021, 1.028, 1.033 | 4.0 |
| 0.7 | 0.070 | 0.042 | 1.041, 1.056, 1.065 | 2.8 |
| 1.0 | 0.143 | 0.085 | 1.085, 1.117, 1.138 | 1.95 |
| **1.09, the edge of H1** | 0.170 | 0.100 | 1.102, 1.141, 1.165 | 1.8 |

The w condition sets the edge. The 20 per cent condition alone would allow 1.29 H0. The table is the same on both footings. My guess before the program, 0.6 H0, was too low.

**The exact links** (checked in the program):
- [a0(z)/a0(0)]^2 = rho_DE(z) (1 - w(z)) / [rho_DE(0) (1 - w(0))]. So a0^2 follows the dark energy up to the factor (1 - w)/2, which is 1 minus the share of motion.
- d ln a0/d ln a = -(m/H) sqrt[(1 + w)/(1 - w)]. A held a0 and w near -1 are the same statement.

**Against data.**

| | says | for this field |
|---|---|---|
| DESI DR2 + microwave background, constant w ([2503.14738](https://arxiv.org/abs/2503.14738), Table 5, copied from FDE1's page) | -1.055 +- 0.036; with supernovae -0.995 +- 0.023, -0.997 +- 0.027, -0.971 +- 0.021 | w can only lie above -1. The mean at the edge, -0.90, is over 3 errors off in all four; m up to about 0.7 is within 2 errors of the last. Rough: the field's w is not constant |
| DESI DR2 + microwave background + recalibrated DES supernovae ([2511.07517](https://arxiv.org/abs/2511.07517), abstract) | w0 = -0.803 +- 0.054, wa = -0.72 +- 0.21 | w below -1 before z about 0.4. **This field can never do that.** With the same w today it has rho(z=1)/rho(0) = 1.25, the fit has 0.99 |
| DESI's own test of thawing fields ([2503.14743](https://arxiv.org/abs/2503.14743), Table 3, through a page reader) | chi^2 better than a constant by 1.6, 2.5, 7.1; free w0, wa by 10.7, 17.4, 21.0 | such fields gain little |
| A0ZB3, slope of log a0 per unit z | -0.24 (-0.66 to +0.21), graded NON-DIAGNOSTIC | at most +0.057: inside, no test |

## (b) Does the balance still cancel constants?

**A plain light field: no.** One can add any constant to m^2 x^2/2. Friction does not see it.

**The self-tuning vacuum** ([0711.3170](https://arxiv.org/abs/0711.3170) for the idea; [0806.2805](https://arxiv.org/abs/0806.2805), sections II to V read in full text). Its equations give, for small swings,
swing rate^2 = (16 pi G/3) (1/chi)/p^2, with 1/chi the vacuum's stiffness and p = d ln(1/G)/d ln q. (For p = 1 this is the paper's result, eq. 5.6b, in its units.)

1. With G constant, q does not swing. A conserved number (their mu) fixes it. That number would hold the push, not friction, and it is a constant of integration.
2. A swing at the edge of H1 needs a stiffness of 0.6 p^2 times the *critical* density. The natural one is the Planck density: **1e-123 of it.** That is the vacuum problem again, moved into the stiffness. The other way out, p = 3e61, is as extreme.
3. **A slow version breaks a limit.** The paper's vacuum has no kinetic term of its own (they note it equals an f(R) theory). When it is light over the solar system it bends light too little: gamma = 1/2 ([Chiba](https://arxiv.org/abs/astro-ph/0307338), read through a search summary). Measured: gamma - 1 = (2.1 +- 2.3)e-5 ([Cassini](https://www.doi.org/10.1038/NATURE01997), abstract). So this version is VOID, unless something screens it; I did not work out screening.
4. *Two fields, one to cancel and one to push?* If mu is fixed once for all, a constant that appears later is not cancelled: the paper itself then ends in steady growth. If mu can readjust, it cancels the held push as well, because a push that stands still looks like a constant. This is an argument, not a theorem.

**Loops: better than expected.** Both the energy and a0 contain x only as m x. For m = 0 the shift symmetry is exact, so gravity's corrections to m^2 are proportional to m^2. The law has its own strong scale sqrt(M a0) = 0.71 / 0.78 meV (0.28 / 0.25 mm). Its loops give about (M a0)^2, again a square of the push; they move m^2 by about 1e-4 of itself. A known build is an axion mixed with a four-form, energy (q + m x)^2/2 ([Kaloper and Sorbo](https://arxiv.org/abs/0811.1989), abstract). So **the tiny mass is protected once it is there; nothing explains it.** This is an estimate by size only. The law must be replaced by something else above that scale without spoiling it.

## (c) What a galaxy does to the push

Form B's energy depends on a0, so x is pulled: lap(d) - m^2 d = -(kappa^2 m^2/8 pi) h(y), with d the relative shift of a0, y = g/a0, h = y + y/(1+y) - 2 ln(1+y). The tie itself makes the pull go as m^2. On alt kappa is taken on the dark energy alone, 0.604.

| at the centre, m at the edge, kappa = 1/2 | canonical | alt |
|---|---|---|
| galaxy, 6e10 suns, counted out to 1 Mpc | 1e-13 | 1e-13 |
| cluster, 1e14 suns, out to 5 Mpc | 1.4e-10 | 1.6e-10 |
| Sun, without form B's screen | 1e-23 | 1e-23 |

H3 passes by eight powers of ten or more. A gradient so small makes no fifth force that matters.

**For the other routes:** this success comes from lightness. A holder that can move at each place by itself (its reach is shorter than a galaxy; corrected wording 2026-12-22, it said "stiff over a galaxy") shifts by kappa^2 h/(8 pi), whatever its mass: 0.1 per cent at 1 a0, 6 / 9 per cent at 10 a0, **24 / 35 per cent at 30 a0**. It fails H3 above 8.7 / 6.6 a0, if its energy is a plain square and a0 is proportional to it.

## (d) The number

m and x drop out: kappa = s sqrt(16 pi). Choices named in `PLAN.md` first:

| s | canonical | alt |
|---|---|---|
| A: 1 | 7.09 | 5.87 |
| B: 1/sqrt(8 pi) | 1.41 | 1.17 |
| **C: 1/sqrt 6, gravity's own coupling to a scalar; best founded** | **2.89** | **2.40** |
| D: sqrt(2/3) | 5.79 | 4.79 |
| E: C/(2 pi), the horizon's heat | 0.461 | 0.381 |
| F: a0 = c m, m at the edge | 3.81 | 3.16 |
| F: the same, m = H0 | 3.50 | 2.89 |

Fourteen values, two in the window. Both are E, the known a0 = cH/(2 pi), written down with that knowledge. No mechanism here gives the 2 pi. Needed for 1/2: s = 0.0705 / 0.0852; for the measured kappa 0.064 +- 0.008 on both.

**Does anything fix s?**
- *Shift symmetry:* it says a0 may contain only the push. It leaves s free.
- *Bounds from gravity:* they limit x or the slope, not s. Examples of string theory keep such ranges below M ([Banks and others](https://arxiv.org/abs/hep-th/0303252), abstract); here x must be above 1.8 M. A slope bound |V'|/V >= 1/M (K640) means x below 2 M, so only m from about 0.97 to 1.09 H0 is left, in the corner the w data dislike.
- *Friction only just holds:* that fixes m, not s. With F, 1/2 would need m = 0.14 / 0.17 H0, well inside the held range, not at its edge.

## (e) Who put it there, and why now?

- **Nobody here says.** In inflation a field this light keeps the value it has. Quantum jumps add at most about 1e-5 M, so a0 would be the same everywhere to about 1e-5 (my estimate).
- **It cannot have been much larger early on.** While friction holds, a0 stays put all the way back: at z = 999 it is 1.15 times today's for m = H0. A much larger push would need m above H, and then it swings and thins like matter.
- **Why now** is not explained. m x = 2.03 M H0 must be put in, one number for the size of the dark energy; m below H0 is a second one. That m is near H0 is not needed: smaller works better.
- Later, friction loses and a0 falls to zero together with the dark energy.

## Gates

| | canonical | alt |
|---|---|---|
| H0 reason | pass: growing space slows a light field so much that it stays put | pass |
| H1 holds | pass for m < 1.09 H0, chosen by hand | pass for today's a0; **fail** (1.79) if a0 follows the critical density |
| H2 constants | **fail** | **fail** |
| H3 galaxies | pass | pass |
| H4 square | pass, up to the factor (1 - w)/2 | pass, measured on the dark energy |
| H5 limits | pass for m up to about 0.7 H0 (rough); the self-tuning version **fails** (gamma) | the same |
| H6 number | **fail**, s free; best founded choice 2.89 | **fail**, 2.40 |
| H7 new test | pass: w never below -1, tied to a0(z) by the link above. A confirmed w below -1 ends the route | the same |

## Not checked

- No fit to DESI's distances; only published summaries were compared, and some through page readers.
- Loops only by size. Screening of the slow self-tuning vacuum. The law's full moving equations with a changing a0.
- The sharp edge of the law (rule 6) enters only as the outer radius.
- Nearest rows: K602, K640, K089, K594, K871. None tests friction as the holder.
