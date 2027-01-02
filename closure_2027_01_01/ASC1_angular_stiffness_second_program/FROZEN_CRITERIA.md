# ASC1: the angular stiffness of the cold field (AMS1, AMS2) in a second, independent program; galaxy curves; satellites

2 January 2027, 09:42 EST. Committed alone before any program of this lane and before any of its runs. **Information only; adopts nothing; moves no gate word.** kappa = 1/2, 5.41 and L\* are FITTED; the coefficient lambda = 1/8 is FITTED (chosen from ten values on Milky Way measurements, AMS1's follow-up); footings canonical / alt, never pooled. Cold dark energy, never a particle. **Not blind:** every measurement is public and seen; AMS2's numbers are known to me (I re-ran its joint point and read 234.16, 204.43, 187.57 km/s, 70.49, 291.62, 0.01044 off its field).

## What is checked

A second fix for the Milky Way near the Sun exists beside the stiffness length (STF1B): the work in `codex_gravity/fable_jobs/AMS1_angular_stiffness` and `AMS2_canonical`. It adds to the cold field's energy a cost for varying in angle about the body's centre,

    (lambda / 8 pi G) sum_i |grad L_i psi|^2,   L_i = (r x grad)_i,   psi the cold field's potential,

which gives, with w = Phi_b + (1 - lambda K) psi, K = -(angular Laplacian) and d = (1 - mu(|grad w|/a0)) grad w,

    lap psi = div d,        mu(x) = x/(1+x) - 0.003 min(1, (x/0.08)^2)        (ODF1's law and its continuation),

all potentials zero on one outer sphere; a star feels -grad(Phi_b + psi). It has no length, and it is zero in a round body. So far it has been solved by one family of programs (a modal solver and a sparse solver that share grid and source sums). This lane solves it again and asks three things.

## Part 1: a second program

Written from the equation above alone, by someone who has not read the solvers of AMS1 or AMS2: its own grid, its own sums of the ordinary matter, its own way to the solution, its own outer radius. It takes the ordinary matter's density as AMS2 defines it (the mass model's functions), nothing else.

**Points.** (a) AMS2's joint point on canonical with separate star lengths (`split_inputs.json`, "joint"); (b) AMS2's four-number point on alt. At each: the speed at 8.122, 20 and 50 kpc, the vertical pull at 1.1 kpc over 2 pi G, the rise of the potential to 400 pc, and the cold density at the Sun in the plane.

**Lines.** The two programs agree within 0.5 per cent in the three speeds, 1 per cent in the vertical pull and in the rise of the potential, 3 per cent in the cold density.

**Word:** CONFIRMED on a footing if every line holds there; NOT CONFIRMED (which) otherwise; NO READING if a known answer fails.

**Known answers of the second program.** K1: a round body (Plummer, 1e10 Msun, 0.3 kpc) obeys g_b = g^2/(a0 + g) - 0.003 g from 1 to 50 kpc within 0.5 per cent, with lambda = 1/8 and with lambda = 0. K2: with the cold field switched off, the speed in the plane of a thin exponential disc agrees with the textbook formula (Freeman) within 1 per cent from 1 to 5 lengths. K3: with a constant susceptibility b in place of 1 - mu and a source that is a pure quadrupole, the cold potential over the ordinary one is b/(1 - b + 6 lambda b) within 1 per cent. K4: halving the grid spacing moves none of the six numbers at point (a) by more than half its line, and so does doubling the outer radius. **Sabotage:** with the sign of lambda turned, and with lambda = 0, at least one of the six numbers at point (a) must leave its line.

## Part 2: numbers the fit did not use (information, no word)

At point (a), from the second program: the vertical pull at 0.35, 0.5 and 1.0 kpc and the rise of the potential to 0.5 kpc, beside Bienayme 2014 (44.2; 68.5 +- 1.0), Li & Widrow 2022 (48.8 +- 0.4), Li & Widrow 2021 (376.1 +- 4.6), Guo 2020 (74.7 +- 1.4), Xia 2016 (78.7 +3.9/-4.7), and beside the stiffness length's numbers in STC1.

## Part 3: galaxy curves

Six discs, on each footing, lambda = 1/8, each an exponential star disc (height a fifth of its length) plus an exponential gas disc of twice the length and 0.15 kpc height:

| | stars, Msun | length, kpc | gas, Msun |
|---|---|---|---|
| D1 gas-rich dwarf | 3e7 | 0.8 | 3e8 |
| D2 dwarf | 3e8 | 1.2 | 6e8 |
| D3 low surface brightness | 3e9 | 5.0 | 3e9 |
| D4 spiral | 1e10 | 2.5 | 5e9 |
| D5 bright spiral | 5e10 | 3.0 | 1e10 |
| D6 massive spiral | 1.5e11 | 4.5 | 2e10 |

Read the pull in the plane at 1, 2, 3, 4 and 5 star lengths. **(i)** The second program and AMS1's agree within 1 per cent at every one of the 30 radii per footing (AGREE / DO NOT AGREE). **(ii)** The pull with the term against the law's own pull from the ordinary matter's pull there, g with g^2/(a0 + g) - 0.003 g = g_b: **KEPT** if every radius is within 0.10 dex and the mean of the absolute differences is under 0.05 dex; **NOT KEPT (which discs)** otherwise. The same with lambda = 0 is printed beside it, so that what the term adds to the known difference between a disc and the law is seen. AMS1's own figure for 153 SPARC galaxies is quoted as AMS1's, not run again.

## Part 4: satellites

The term needs a centre, and for a body inside another there are two readings.

- **Own centre.** A round body's own field pays nothing (K1), so a satellite is as on record (FLS1: not carried; STF1B's own-length reading gave the same).
- **The host's centre.** A round body on the Milky Way's axis keeps the problem axisymmetric, so the second program can solve it exactly: point (a) plus a Plummer body of 1e8 Msun and 2 kpc at 40 kpc on the axis. Read the body's own pull at its scale radius, along the axis, as the difference between the run with the body and the run without, with lambda = 1/8 and with lambda = 0. **THE HOST'S CENTRE BREAKS THEM** if the ratio of the two differences is under 0.75 (STF1B's line for the host's length); **THE HOST'S CENTRE KEEPS THEM** otherwise. Beside it, the estimate for the 26 satellites from the transfer of K3 at l = pi times distance over half-light radius (information).

## What I expect

Part 1 CONFIRMED on both (0.8): I reproduced AMS2's numbers with its own solver, and its two solvers agree; a program from the equation alone should land there unless the source sums or the outer branch differ. Part 3 (i) AGREE (0.75), (ii) KEPT (0.7). Part 4: the host's centre breaks them (0.9), by a wide margin.

## Limits

At rest, isolated, axisymmetric. The second program takes AMS2's density of ordinary matter as given, so an error in the mass model would be shared. Nothing here says what the term is in motion, how centres are chosen for mergers or nested bodies, or why lambda is 1/8.

ASC1; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41, L\* and lambda FITTED; footings never pooled.
