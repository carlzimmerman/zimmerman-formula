# BLW1: the window law on disc galaxies

**Canonical: G10a ONLY.** The ball fits with scatter 0.0622 (line 0.0660) and star mass 0.60, but slow galaxies need more star mass than fast ones: tilt +0.24 (line 0.15).
**Alt: DISCS FAIL, ON THE LINE.** Scatter 0.0668, tilt +0.19. With the gas laid in flat rings, as first planned, the scatter is 0.0650 and the word would be G10a ONLY.
**No window shape passes both lines on either footing.**

2026-12-22. Criteria 0bf01b267b, candidates 53d00d9a83 (before any disc number of this lane). Not blind: the coordinator's rough run was known. Not reviewed. Information only; adopts nothing; moves no gate word.
kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

## In plain words

The law was applied to the matter inside balls of every size instead of point by point. For one lone mass that gives the galaxy law exactly. For a real galaxy it does not: the pull comes out too weak in the inner part and a little too strong far out.
Small, slow galaxies are seen mostly in their inner part, so they ask for extra stars to make up for it; big ones do not. That mismatch is the tilt. Softer windows shrink the outer error a lot and the inner one only a little, so changing the shape does not cure it.
In the Milky Way the law also pulls too hard toward the disc and spins too fast far out.

## SPARC, 175 galaxies

| window | canonical: rms, median U, tilt (bootstrap sd) | word | alt | word |
|---|---|---|---|---|
| **P-ball** | 0.0622, 0.60, +0.240 (0.138) | **G10a ONLY** | 0.0668, 0.54, +0.190 (0.108) | **DISCS FAIL** |
| L-ball (Newton below 24 pc) | 0.0622, 0.60, +0.330 (0.147) | G10a ONLY | 0.0668, 0.54, +0.190 (0.108) | DISCS FAIL |
| S-gauss | 0.0606, 0.60, +0.220 (0.129) | G10a ONLY | 0.0639, 0.53, +0.170 (0.105) | G10a ONLY |
| S-poisson | 0.0595, 0.59, +0.230 (0.119) | G10a ONLY | 0.0621, 0.53, +0.160 (0.103) | G10a ONLY |
| AQUAL, for comparison | 0.0560, 0.58, +0.170 | | 0.0558, 0.52, +0.090 | |

L-gauss and L-poisson read as their P forms (`grade.out`). **No tilt here is resolved:** its sd is 0.10 to 0.15, as large as the line. None of the fails on the tilt is a measurement of a fail, and AQUAL itself misses the line on canonical.

**How firm are the words?**
- *Gas shape.* Flat rings: 0.0609, +0.25 (canonical), 0.0650, +0.20 (alt). The word changes on alt only.
- *Thickness.* Both scale heights doubled: 0.0625, +0.32 and 0.0670, +0.25. No change.
- *One galaxy.* UGC02953 holds 17.5 per cent of all the weight. Without it every scatter rises: ball 0.0676 / 0.0724, gauss 0.0658 / 0.0696, poisson 0.0645 / 0.0676, AQUAL 0.0596 / 0.0602. The ball would then miss the scatter line on both footings.
- *A fault in QX8's stored fields.* Its gas fit for that galaxy runs away (5e7 times 1.33 M_HI), so its AQUAL T is 0, i.e. the algebraic law. This lane's fit is sound (0.94 times). Refitted, AQUAL reads 0.0558, +0.170 and 0.0556, +0.090: nothing moves. The other 174 stored galaxies were not checked for it.

## What drives the tilt

T = log10 of the pull over the algebraic law, at U 0.6, canonical, slow | fast galaxies (alt within 0.01):

| R / R_d | AQUAL | ball | gauss | poisson |
|---|---|---|---|---|
| 0 to 1 | -0.138 / -0.006 | -0.248 / -0.032 | -0.232 / -0.021 | -0.225 / -0.017 |
| 1 to 2 | -0.060 / -0.012 | -0.119 / -0.038 | -0.110 / -0.029 | -0.104 / -0.025 |
| 5 to 8 | -0.003 / +0.002 | +0.029 / +0.045 | +0.023 / +0.031 | +0.018 / +0.023 |
| beyond 8 | -0.005 / +0.003 | +0.022 / +0.056 | +0.017 / +0.037 | +0.013 / +0.024 |

- **Radii.** Inside 2 R_d alone gives a ball tilt of +0.26 / +0.15; outside alone +0.06 / 0.00. **Galaxies.** The slow ones alone give +0.24 / +0.21; the fast ones alone +0.02 / -0.04.
- Raised most: UGC01281, DDO064, NGC3741, UGC07524, UGC05716, UGC12632, UGCA444, F574-1. Median star mass of the slow ones, algebraic law to ball: 0.55 to 0.77 (canonical), 0.44 to 0.67 (alt); the fast ones stay at 0.53, and 0.46 to 0.48.
- The outer excess works the other way on the tilt but costs scatter: UGC00128, NGC5371, UGC09133, DDO161 and NGC3198 carry 57 per cent of the ball's extra over AQUAL on canonical, 39 on alt.
- **Why no shape cures it.** Every window averages the mass smoothly, so near the centre of a body the pull must grow in step with radius. The law asks for the square root of radius. The deficit therefore deepens toward every centre, by half a dex per dex, whatever the window:
  in a round cored body (Plummer, weak pulls) T at 0.1 b is -0.47 (ball), -0.44 (gauss), -0.43 (poisson), where the algebraic law and AQUAL are exact (`centre.out`). Outside, a softer window forgets the body's size sooner: at 15 b +0.040, +0.014, +0.007.
  So the shape can remove the outer error, not the inner one. This is argued and checked on examples, not proved in Lean.
- A consequence worth remembering: **the window law is not the galaxy law for round bodies either**, only for a point.

## The Milky Way (information)

**Pull toward the disc 1.1 kpc above the Sun** (K_z / 2 pi G, Msun/pc^2, over the five census rows, canonical; alt):

| ball | gauss | poisson | AQUAL | measured, as quoted by lane SYN18 |
|---|---|---|---|---|
| 85 to 115; 91 to 122 | 86 to 116; 93 to 123 | 81 to 108; 86 to 115 | 72 to 92; 75 to 97 | 66.4 +- 2.2 (this record's fit to the 43 rows of Bovy & Rix 2013, who print 67; read in KTG1) |

**Pulsars, graded as PSR1 graded AQUAL:** HALO PREFERRED on both footings for every window. chi2 halo minus chi2 window is -130 to -89 / -132 to -87 for the ball, against -100 to -65 / -96 to -57 for AQUAL. No model describes these data well (chi2 per pulsar 30 to 40).
**Curve (G12, MGR1's rule):** FAILS on both footings for every window, because of the mass inside 50 kpc (Brooks et al.; all three cuts vote against). Speed at 50 kpc with the census stars: ball 193 / 202, gauss 188 / 196, poisson 184 / 192 km/s, against 168 to 170 +- 3 measured.
That vote is known to be fragile (Carl's decision of 22 December). At the Sun Khoperskov et al. also vote against, because the window curve is low there (214 / 219 for the ball).

## Controls

| control | ball | gauss | poisson |
|---|---|---|---|
| N: Newton through the windows within 2 per cent of the direct pull (needs 95 per cent of cases) | 99.98 | 97.35 | 96.87 |
| P: a point mass obeys the law, largest miss (dex) | 0.0002 | 0.0005 | 0.0002 |
| Q: sums 1.5 times finer, 12 galaxies, change of T at the 95 per cent point, largest (dex) | 0.0006, 0.004 | 0.003, 0.013 | 0.003, 0.014 |

- A: the grader returns AQUAL's 0.0560 / +0.170 and 0.0558 / +0.090. Milky Way: Newton through the windows within 0.4 per cent of PSR1's table at the Sun and of the direct sum in the plane; PSR1's own D values and the G12 card words come back.
- A few radii with nearly cancelling Newton pulls miss by much more (worst ratio 1.17 ball, 2.9 poisson).
- MUTATE (deep constant 3/4 to 1/2): the point-mass control fails (exit 1) and the ball's words change (exit 1). On alt the word moves up to G10a ONLY, because the weaker law is made up with more stars (tilt +0.58).

## Not checked

- No blind repeat and no Lean. The refined run covers 12 galaxies. The flat-ring gas was run for the ball only, and without its own refined run.
- Distances and inclinations are held at SPARC's values; SPD1's H0-free distances were not used.
- The Sun's vertical pull has no line in the criteria and gets no word; the measured value was taken from the record.
- This lane's algebraic curve is not CFG553's sealed one: that uses another interpolating function (217 against 226 km/s at the Sun, canonical), so the G12 rows compare laws as well as fields.

## Files

`windows.py` (H for each window), `blw1.c`, `blwlib.py` (sums), `sparc_solve.py`, `grade.py`, `mw.py`, `t_controls.py`, `centre.py`, `gascheck.py`, `ringcheck.py`, their `.out`, `sparc_T*.npz`, `DEPARTURES.md`.
