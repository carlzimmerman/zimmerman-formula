# MBF15 addendum: does a steady flow through the layer close the open loophole? (ESTIMATE, not a theorem; POST HOC)

`RESULT.md` left one question open: could a steady flow of charge through D's edge take the place of a layer at rest?
This addendum answers it as an estimate, using record densities only and no new run. The coordinating session supplied
the argument, and it is checked here. The addendum was added after RESULT, so it is flagged POST HOC.

Information only, and only for mu_K = 0. No word in `RESULT.md` changes. The footings are never pooled.

## The argument

**1. No through-flow under uniform acceleration.** Take D's frame while D falls at A and the host's held charge stays
at rest in the host's frame. The charge then streams past at a speed that grows as A t, so no flow pattern is steady.
A steady through-flow can only arise where the relative speed is steady, that is on a circular orbit at speed w.

**2. Column count.** MBF4's layer needs a peak surface density

    Sigma_need = 3 (1 - mu_e) g_ext / (4 pi G)

A layer of thickness l can hold at most rho_G l, where rho_G is the host's held charge density at the body. In MBF5's
record value (`mbf5_systems.json`) it is the law's phantom density at R_GC. The thickness is taken generously as
l = R = r_t,law, a point-mass estimate, and also as R/10.

**3. No compression.** A collisionless stream passing the body is focused by about 1 + (v_M/w)^2, which is close to 1
for every system here. That holds for the multi-stream reading. In the single-stream reading, any pile-up moves with
the stream, not with the body.

## Numbers (`mbf15_column.py` writes `mbf15_column.out` and `.json`)

| system, footing | x_e | R = r_t,law | Sigma_need (Msun/pc^2) | needed / available, l = R | l = R/10 | shortcut 3 R_GC / R | (v_M/w)^2 |
|---|---|---|---|---|---|---|---|
| wide binary, canonical | 1.8995 / 2.4786 | 8,740 / 7,336 AU | 105 / 114 | 4.4e5 / 5.7e5 | 4.4e6 / 5.7e6 | 5.8e5 / 6.9e5 | 2.6e-6 |
| wide binary, alt | 1.5718 / 2.0509 | 9,049 / 7,553 AU | 118 / 130 | 4.2e5 / 5.6e5 | 4.2e6 / 5.6e6 | 5.6e5 / 6.7e5 | 2.8e-6 |
| Pal 4, canonical / alt | 0.0920 / 0.0840 | 54.2 / 53.8 pc | 13.5 / 15.0 | 5.4e3 / 5.5e3 | 5.4e4 / 5.5e4 | 5.8e3 | 6.0e-4 / 6.6e-4 |
| Pal 3, canonical / alt | 0.0979 / 0.0887 | 56.2 pc | 14.3 / 15.8 | 4.9e3 | 4.9e4 | 5.2e3 | 6.7e-4 / 7.4e-4 |
| Draco, canonical / alt | 0.1176 / 0.1064 | 268.8 pc | 16.9 / 18.6 | 840 / 844 | 8.4e3 | 915 | 2.6e-3 / 2.8e-3 |

The ratio from the record's own densities tracks the isothermal shortcut 3 d/l to within 25 per cent. The supplied
argument quoted 8e5 for a star and 1.5e4 for Pal 4. Those used thinner layers (6.7 kAU and 20 pc); the generous
thickness R used here lowers them.

## Reading (estimate, not a theorem)

**Closed by this estimate** for stars at the Sun's place, Pal 4, Pal 3 and Draco, on both footings. The available
column falls short by 840 to 570,000 times even at the most generous thickness. Focusing gains less than one part in
300, which is far below what is missing. The criterion was set when writing this: the shortfall must still exceed 100
after focusing, to allow for order-unity factors.

**Not closed by this estimate** for galaxies. A galaxy about 500 kpc from a group centre, with a layer of order
100 kpc, has 3 d/l of about 15. That is within reach of the estimate's order-unity factors and of modest pile-up, so for
galaxies the loophole stays open here.

**What this does not cover:**
- a flow whose density is built up over many orbits, which is a time-dependent question for MBF7 to MBF10;
- any reading with mu_K not equal to 0.
