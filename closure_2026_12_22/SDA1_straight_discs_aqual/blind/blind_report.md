# Blind repeat for SDA1: report of the second program

2026-12-22. Information only. a0 = 9.3603e-11 m/s^2 throughout; one footing.

## Numbers

### Part A: rings of an exponential disc, height 0.1 R_d, pull along the axis

Heights are in R_d for an outside pull of 1 a0 (multiply by the pull in a0). **Minus means the outer disc hangs back, away from the side that pulls.** T is for R_d = 3 kpc.

**1. Settled shape, Z(R) - Z(0)**

| q | R = 1 | 2 | 3 | 5 |
|---|---|---|---|---|
| 0.3 | -0.320 | -1.289 | -3.006 | -9.057 |
| 1.4 | -0.0923 | -0.404 | -1.015 | -3.374 |
| 7.5 | -0.0132 | -0.0689 | -0.206 | -0.868 |

Good to about 0.3 per cent (1 per cent at R = 1) against mesh, number of ring functions and outer edge.

**2. Lowest five frequencies squared, a0/R_d. These are not a property of the disc.** They belong to the outermost rings and move with the radius where the ring set stops:

| q | rings to 8 R_d (16 intervals) | rings to 10 R_d (30) | rings to 14 R_d (28) |
|---|---|---|---|
| 0.3 | .0101 .0174 .0214 .0254 .0319 | .0057 .0082 .0090 .0098 .0109 | .0027 .0033 .0035 .0038 .0042 |
| 1.4 | .0226 .0390 .0481 .0572 .0721 | .0127 .0182 .0201 .0218 .0244 | .0060 .0073 .0078 .0084 .0092 |
| 7.5 | .0569 .0993 .1227 .1470 .1867 | .0316 .0454 .0502 .0545 .0613 | .0147 .0178 .0190 .0206 .0226 |

The lowest is close to sqrt(q)/R_edge^2, the pull of the whole disc on its last ring; an endless disc has no lowest one. A comparison with the first program only makes sense at the same edge and the same number of rings. The shape and the ratios below do not depend on the edge.

One number that does not depend on the edge: for slow pulls, Z(3 R_d) - Z(0) answers like a single spring of frequency squared 0.103, 0.232 and 0.599 a0/R_d (q = 0.3, 1.4, 7.5), periods 0.62, 0.41 and 0.26 Gyr.

**3. Z(3 R_d) - Z(0) over its settled value, pull growing as exp(t/T)**

| q | T = 0.1 Gyr | 0.25 | 0.5 | 1 | 2 |
|---|---|---|---|---|---|
| 0.3 | 0.557 | 0.874 | 0.964 | 0.990 | 0.998 |
| 1.4 | 0.729 | 0.938 | 0.983 | 0.996 | 0.999 |
| 7.5 | 0.868 | 0.975 | 0.993 | 0.998 | 0.9996 |

**It never changes sign**, for T from 1 Myr to 10 Gyr and any R from 0.25 to 8 R_d. For very small T it goes to zero from the same side, because the outer rings are always pushed less than the centre.

**4. Is there a way out for a freely falling galaxy?** I tried to break the claim and **did not, for a weak pull that grows smoothly.**
- The equation has no time in it. Its energy is strictly convex, so the matter and the edge at one moment fix the field at that moment: nothing is left over that could remember, or fall along.
- Going to the falling frame does not remove the pull g: it stays inside mu(|grad phi' - g|). It drops out only where mu is constant.
- As worded ("no part of the equation") the claim is too strong. Three cases weaken, remove or reverse the bend:
  1. **Outside pull larger than the disc's own field.** Push at 3 R_d minus push at the centre, over the mean: q = 0.3: -0.51 (weak), -0.57 (0.1 a0), -0.39 (0.3 a0), -0.011 (1 a0). q = 7.5: -0.21, -0.22, -0.24, -0.25 (1 a0), -0.0065 (10 a0). The neighbours here pull with 0.002 to 0.055 a0, so this does not apply to them; at 0.03 a0 and q = 0.3 the push difference is 9 per cent *larger* than the weak limit.
  2. **A pull that swings to and fro faster than the rings.** The part in step with the pull first changes sign at a period of 0.4 to 0.5 Gyr (q = 0.3), 0.3 to 0.4 (1.4), 0.1 to 0.2 (7.5); for faster pulls its sign is mixed (computed with 10 per cent damping, and there the outer edge matters). A single passage of width 0.1 Gyr leaves ringing down to -0.8 (q = 0.3) of the settled bend; of width 0.5 Gyr, none.
  3. **Very dense discs** (own field far above a0): the bend shrinks steadily with q, but keeps its sign.
- Without friction a pull switched on at once overshoots to 1.7 times the settled bend; the average over 1 to 3 Gyr is 0.99 to 1.00 of it.

### Part B: pull of the real neighbours, all 24

AQUAL: energy minimised on a stretched Cartesian grid, 129 nodes a side, half-width 120 Mpc, Newton steps; pull from the stress round the galaxy; mean of three orientations of the grid. QUMOND: direct integral over the exact Newtonian sum. Beyond 25 Mpc: no matter and no subtracted density; edge value = field of the net mass alone.

| | median | 16 to 84 per cent | smallest, largest |
|---|---|---|---|
| **size AQUAL / QUMOND** | **0.975** | **0.900 to 0.999** | 0.831, 1.019 |
| **along the disc's axis** | **0.978** | **0.869 to 1.013** | 0.836, 1.099 |
| angle between them, degrees | 1.5 | 0.6 to 2.1 | 0.2, 3.8 |

Best single factor along the axis (sum of A_x Q_x over sum of Q_x^2): 0.979.

The low ratios are not scatter from the grid. They come where the net mass inside 25 Mpc nearly cancels: the 11 discs with net mass under 0.3 of the total have median 0.917, the other 13 have 0.983. I saw this after the fact.

| disc | AQUAL, a0 | QUMOND, a0 | size ratio | angle, deg | x ratio | x share of QUMOND | grid scatter, % | net / total mass |
|---|---|---|---|---|---|---|---|---|
| 0 | 0.01394 | 0.01434 | 0.972 | 0.8 | 0.983 | 0.67 | 0.6 | +0.53 |
| 1 | 0.03488 | 0.03513 | 0.993 | 0.4 | 0.970 | 0.22 | 0.4 | +0.38 |
| 2 | 0.00189 | 0.00198 | 0.954 | 3.8 | 0.873 | 0.61 | 0.7 | -0.54 |
| 3 | 0.00929 | 0.00937 | 0.992 | 1.4 | 1.031 | 0.50 | 0.5 | +0.12 |
| 4 | 0.01002 | 0.01004 | 0.999 | 1.9 | 0.972 | 0.63 | 0.3 | -0.60 |
| 5 | 0.02376 | 0.02375 | 1.000 | 0.8 | 1.017 | 0.49 | 0.6 | -1.19 |
| 6 | 0.01247 | 0.01258 | 0.991 | 0.8 | 1.001 | 0.78 | 0.4 | -2.06 |
| 7 | 0.03006 | 0.03083 | 0.975 | 0.2 | 0.973 | 0.72 | 0.1 | +0.64 |
| 8 | 0.01451 | 0.01478 | 0.981 | 0.7 | 0.979 | 0.86 | 0.6 | +0.51 |
| 9 | 0.00624 | 0.00617 | 1.010 | 2.0 | 1.011 | 1.00 | 1.0 | -0.11 |
| 10 | 0.01051 | 0.01234 | 0.851 | 1.8 | 0.862 | 0.87 | 0.2 | +0.06 |
| 11 | 0.00704 | 0.00755 | 0.932 | 2.4 | 1.099 | 0.20 | 0.2 | +0.14 |
| 12 | 0.00985 | 0.01106 | 0.890 | 1.5 | 0.836 | 0.41 | 0.1 | +0.01 |
| 13 | 0.00698 | 0.00774 | 0.902 | 1.6 | 0.969 | 0.15 | 0.2 | +0.16 |
| 14 | 0.01670 | 0.01712 | 0.976 | 0.8 | 0.897 | 0.11 | 0.3 | +0.62 |
| 15 | 0.00682 | 0.00710 | 0.960 | 1.9 | 0.977 | 0.85 | 0.2 | -0.49 |
| 16 | 0.01262 | 0.01408 | 0.896 | 2.0 | 0.924 | 0.74 | 0.3 | +0.19 |
| 17 | 0.01119 | 0.01155 | 0.969 | 0.9 | 0.980 | 0.76 | 0.3 | -0.13 |
| 18 | 0.01552 | 0.01588 | 0.977 | 1.4 | 0.839 | 0.09 | 0.2 | +0.24 |
| 19 | 0.01420 | 0.01548 | 0.917 | 1.7 | 1.045 | 0.18 | 0.3 | +0.25 |
| 20 | 0.00571 | 0.00686 | 0.831 | 3.6 | 0.845 | 0.60 | 0.2 | -0.00 |
| 21 | 0.00167 | 0.00163 | 1.019 | 3.5 | 0.994 | 0.91 | 0.2 | -5.52 |
| 22 | 0.01231 | 0.01252 | 0.983 | 0.2 | 0.985 | 0.17 | 0.2 | +0.67 |
| 23 | 0.05460 | 0.05391 | 1.013 | 0.2 | 1.006 | 0.50 | 0.3 | +0.68 |

### Numerical error, my estimate

**AQUAL pull: about 0.5 per cent scatter per disc (1 at worst), and about 0.4 per cent too low overall. QUMOND integral: 0.2 per cent. Medians above: about +- 0.005 from numerics.** The sample of 24 itself matters more. From:
- three orientations: scatter 0.3 per cent median, 1.0 worst (disc 9);
- 97, 129 and 161 nodes: mean size 0.997, 1, 1.002. **Mesh 161 has discs 0 to 11 only; 12 to 23 are missing** (stopped). Its median ratio on those 12 is 0.987 against 0.985 on mesh 129 for the same 12; do not set it beside the 24-disc median;
- half-width 300 Mpc instead of 120: change 0.25 per cent median, 1.2 worst (disc 21); **discs 12 and 20 are missing**. Half-width 60 Mpc: discs 10 and 12 only, 0.7 and 0.9 per cent (the grid's own QUMOND, not used for the results, moves by 3 to 4 per cent there);
- three stress windows: 0.08 per cent; QUMOND integral at two resolutions: 0.2 per cent at worst, 8 discs;
- QUMOND solved on the AQUAL grid against the integral: 0.995 median, 0.991 to 0.999.

## Known answers

| test | result | word |
|---|---|---|
| two lone masses, QUMOND integral, mass ratios 0.01 to 1000, weak limit | 0.9995 to 1.002 of exact | pass |
| the same, AQUAL, 129 nodes, ratios 0.01 to 100 | 0.985 to 1.009, by direction | pass |
| **AQUAL, mass ratio 1000, windows as first set** | size 1.002 and 1.014, **direction off by 15 degrees** | **FAIL** |
| the same with the window inside the small body's own domain (rerun) | 0.993 to 0.995, sideways 0.2 per cent | pass |
| **AQUAL, 1e10 with a 1e12 Msun mass at 3 Mpc, wide window** | 1.046 (narrow window 1.007) | **FAIL**, same cause |
| **pull differenced at the galaxy's own grid node, AQUAL** | 0.91 | **FAIL**, not used anywhere |
| Newtonian ring stiffness against Bessel integrals | within 0.4 per cent | pass |
| Newtonian push on the rings is even | 1.0000 | pass |
| settled shape put back into the nonlinear field | 1.008 (q 0.3), 1.0001 (q 7.5) | pass |
| **ring mode 3 against the nonlinear field, first run** | size 0.92 and 0.91 | **FAIL** |
| the same, q 0.3, small bend at every radius, finer mesh | frequency 0.02137 against 0.02137 | pass |
| **mean fall = outside pull, smallest pull 0.001 a0** | 1.04 (q 0.3), 1.23 (q 7.5); 1.000 to 1.008 from 0.01 a0 up | **FAIL** at 0.001 |

The last failure is my edge condition: at 1000 R_d the disc's own field is still half (q 0.3) to three times (q 7.5) that pull. The first mode 3 run had bends that were large at the outer edge and a coarser mesh; I changed both at once, so I cannot say which mattered. It was not redone for q = 7.5. Two 1e10 Msun galaxies 0.2 Mpc apart exceed the formula by 1.7 per cent in both forms: that is not the weak limit, not an error. On the real discs the windows agree to 0.08 per cent, so the window fault is not present there.

## What could be wrong, and what I would not trust

- **The frequencies in item 2**, for the reason given there.
- **Discs 10, 12 and 20** (ratios 0.85, 0.89, 0.83). Their net mass is 6, 1 and 0 per cent of the total, so the far field is almost empty and the answer leans on what one assumes beyond 25 Mpc. The grids agree; the assumption is not tested. More widely, the lower end of the range depends on the subtracted mean density. A run without it, and one with its edge cut to the shape of the survey, were written but **not run**.
- The sources stop at 22.4 Mpc from the third axis, not 25 in every direction, while the subtracted density fills the whole ball, as the brief says. Effect not measured.
- Neighbours are smeared over about 0.15 of their distance. Refinement covers this, but close pairs far away are never resolved.
- The core of the grid (20 kpc) was not varied; that run was stopped.
- Part A takes its static ring matrices from `fem.py` of the SYN15 repeat, as allowed. The dynamics and checks are mine. If the first program shares that solver's assumptions (rings rigid in height, no sideways motion, no gas, straight pull along the axis), this is no check of them.
- 24 discs only; the 16 to 84 per cent range rests on about four discs at each end.

## Blindness and housekeeping

- I opened none of the barred files. Three things did reach me: FROZEN_CRITERIA.md (allowed) states an expected ratio of 0.8 to 1.1; the start-up commit list says the first program meets the two-mass force within 1 per cent; and one directory listing of a shared scratch folder showed names and sizes of what look like its logs, not contents.
- Never more than two number-crunching processes, `nice -n 10`, one thread. **The five-minute limit was broken in wall time by several runs** (the longest, disc 12 on mesh 161, was stopped after more than 17 minutes, about 3 of them processor time).
- Build: `clang -O3 -ffast-math -mcpu=native -shared -fPIC -o blind_kern.so blind_kern.c`, then set `BLINDSO`. Per-disc numbers: `blind_pulls.tsv` (`nan` in the mesh-limit column = no mesh 161 run); every run: `raw/`.
