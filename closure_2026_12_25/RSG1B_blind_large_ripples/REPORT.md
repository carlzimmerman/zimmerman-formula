# RSG1B: do large ripples stop growing? Second worker, blind

2026-12-25. Worked from the brief and RFM3's criteria page only. Information only; adopts nothing. kappa = 1/2, 5.41 FITTED. Canonical and alt are never pooled: in units of the small ripple's own e-folding time (called T1 here) the two give the same numbers, because a0 drops out; the days differ.

## 1. Results

**No, they do not stop.** No ripple settles, rings or comes back. It runs, faster and faster, into a point where the equations have no further solution: the slope of the push along the ripple, Dy_z, reaches zero at the place where the clock's lapse N is largest.

**The asked start has no end time that belongs to the theory.** The finer the cells, the sooner it ends, roughly as 1/(number of modes kept). More digits do not cure this, so it is not rounding: the start itself holds tiny shorter ripples (harmonic m of order 0.005^m), and harmonic m grows m^2 times faster.

Asked start (1 per cent, N = 1 at rest, x0 = 0.3), time to the end in T1, 50 digits or more:

| modes kept | 1 | 2 | 3 | 4 | 6 | 8 | 12 | 16 |
|---|---|---|---|---|---|---|---|---|
| A = 0 | 4.30 | 2.23 | 1.50 | 1.13 | 0.75 | 0.56 | 0.37 | 0.28 |
| A = 45 | 4.22 | 2.19 | 1.48 | 1.11 | 0.74 | 0.55 | 0.37 | 0.28 |

| cells on half a wave | 2 | 3 | 4 | 6 | 8 | 12 | 16 | 32 |
|---|---|---|---|---|---|---|---|---|
| A = 0 | 5.59 | 3.34 | 2.37 | 1.50 | 1.11 | 0.73 | 0.55 | 0.34 |
| A = 45 | 5.48 | 3.27 | 2.33 | 1.47 | 1.08 | 0.72 | 0.54 | 0.33 |

**One start does give an answer that settles with the cells:** a ripple grown out of nothing, with no loose short ripples in it. It differs from the asked start by a second harmonic of only 1e-4 of the resting slope. From 1 per cent to the end:
- **A = 0: 4.45 T1** (for 10 kpc: canonical 5.8 days, alt 7.0 days)
- **A = 45: 4.46 T1** (canonical 3.8 days, alt 4.6 days)
- Good to about 0.1: other last shapes of the ripple move it by that much. 8, 16 and 24 cells give 4.44, 4.40, 4.39 (A = 0, up to a ripple of 90 per cent).

**What ends it**
- A = 0: Dy falls to 0.08 a0 (the threshold corner), then to zero shortly after. N stays finite: **largest N = 3.13** = D(x0)/D0. Dy_z heads through zero at a finite rate.
- A = 45: Dy_z goes to zero while Dy across stays 0.21 a0. **N grows without limit**, as 1/Dy_z. The runs were stopped at Dy_z = 0.001 of its resting value, N about 950.
- On the other side of the wave Dy only rises to about 0.4 to 0.6 a0 (three runs looked at for each angle).
- The solution cannot be carried on past the end (section 3).

**Rough starts** (a random number in each cell, 1 per cent, whole periodic box): the end comes after 3.9 to 5.0 e-folding times of the shortest ripple the cells allow, for boxes of 4, 8 and 16 waves. Halving the cells makes it end about four times sooner. One smooth random start (waves of length 2 to 1/2), 50 digits: A = 0 ends at 1.17, 0.79, 0.59, 0.40 T1 for 8, 12, 16, 24 cells per wave; A = 45 at 1.14, 0.77, 0.57, 0.39.

**Control:** with lam of the opposite sign the same program rings to the end of the run (60 T1, 19 crossings). At 1 per cent the period agrees with the small-ripple one within 0.1 per cent. At 30 per cent it still rings, between 0.61 and 1.71 of the resting slope, 1 to 2 per cent slower.

**Known answer:** 1.303 days (canonical, 10 kpc, A = 0); the brief says 1.3. That number is the brief's formula evaluated; the programs, run on ripples of 1e-6, reproduce the formula's rate for modes 1 to 3 at A = 0, 45 and 70 to 8 digits.

## 2. Equations

Let t number the slices, z run along a slice, T(t, z) be ordinary time there. Then N = T_t and theta = T_zz, up to terms of order (k T1)^2. The action per area is

  N [ Q(Dy) - lam theta^2/(16 pi G) ],  Q = P.Dy - W, and dQ = P_z dDy_z while Dy across is constant.

Varying y and T gives

1. N P_z = F, the same through every layer. F constant in time is only the choice of how slices are numbered (matched to N = 1 outside).
2. theta_t = N_zz.
3. **Q_t = -(lam/8 pi G) (1/N) d_z( N^2 theta_z )**, the same as F d_t(Dy_z) = -(lam/8 pi G) d_z( N^2 theta_z ).

Equation 3 was found three ways: from this action (computer algebra), by hand from the energy balance of clock and push, and from Einstein's momentum and lapse equations with the metric's answer kept (by hand down to two equations, the last step by computer algebra). In the third way the metric's answer (rate -lam N theta/2) carries the whole of equation 3, though its own size is only about 5e-16. Small ripples give the brief's rate.

**What is left out, for 10 kpc, canonical**

| left out | size |
|---|---|
| **change of the flux across one ripple (charge density, roundness), 3/(k r) at r = 59 kpc** | **8 per cent; 0.8 per cent at 1 kpc, 0.08 per cent at 0.1 kpc** |
| rest mass of the charge moved by the ripple, against the push's energy | 2.5e-6 |
| K_ij^2 against N_zz, tilt of slices, drift: (k T1)^2 | 5e-13 |
| weight and stress of the push: (a0/k c^2)^2 | 3e-15 |
| metric's own ripple | 5e-16 |

Alt: 9 per cent, 3.3e-6, 7e-13, 4e-15, 7e-16. The first line is for charge spread evenly; 59 kpc is where 5.41e11 Msun gives x = 0.3. Shorter ripples, which win, make all of these smaller. These are sizes by order of magnitude, not runs with the terms put in.

## 3. What can be proved (within these equations, periodic smooth ripples)

- **Kept:** the mean of Dy_z, and the mean of e = Q - lam theta^2/(16 pi G). So the clock's part and the push's part grow together; this balance sets no limit.
- **No standing ripple:** if Dy_z stands still, N^2 theta_z is constant, so theta is uniform, so N_zz = 0 and N is uniform.
- **No small ripple rings on any smooth state:** the two local rates are always real and of opposite sign.
- **No ringing, no settling.** Take V = mean of (T - mean T) e, and ebar = mean e. Then
  V' = mean[ N (Q - ebar) ] - (3 lam/16 pi G) mean[ N theta^2 ].
  N W(F/N) is convex in N, so the first part is at most (mean N)(Q(mean Dy_z) - ebar). That is zero or negative if ebar >= Q(mean Dy_z). This holds for a ripple grown from nothing, for the asked starts (checked in numbers), and for every start with no clock ripple. Then V always falls, so a motion that comes back, or that settles at a finite ripple, is impossible. The one way out is a ripple that dies away exactly, the mirror image of the growing one.
- **It ends in a finite time.** While |Dy| stays below any chosen bound S, V' <= -const V^2, so once V is negative (as in a growing ripple) it would reach minus infinity in a finite time. So the solution ends, or Dy passes S. With eps = 0 no bound S is needed.
  Steps: Dy_z > 0 and its mean is fixed; P_z <= a constant times (1 + eps |Dy|/a0), so mean(1/N) is bounded and mean[N theta^2] >= const (mean |theta|)^2; |T - mean T| <= const mean |theta|; mean |e - ebar| <= 2 mean Q, bounded.
- **No going on past Dy_z = 0.** A = 45: Dy_z < 0 would need N < 0. A = 0: in a patch with Dy = 0 theta must be uniform; the patch spreads into larger theta, so N_zz > 0 inside while N = 3.13 at its edges, so N < 3.13 inside. But Dy = 0 needs N >= 3.13. (Shown for a ripple even about the point and theta continuous, not for every rough solution.)
- **The start does not decide the future.** The rate goes as k^2 with no limit, so for a general start one should expect no solution for any time, however short. The tables show that behaviour; I did not prove it.

Checked along runs: V falls at every step for three kinds of start at both angles; V' agrees with the formula within 0.3 per cent; the cell program keeps both kept quantities to about 1e-9 or better.

## 4. Failed or weak

- **My first equation 3 was wrong.** I used Q_t = -(lam/8 pi G) theta_zz, without the factors of N, which matter once N changes by order one. I noticed because it changed when the slices were renumbered. Programs and output are kept in `first_attempt_wrong_equation/` (two of its runs were stopped by me and are incomplete). The word was the same (one mode: 4.00 and 3.89 instead of 4.30 and 4.22).
- The mode program keeps mean e only within 0.1 to 7 per cent at the end, worst with few points per mode. The cell program does not have this fault and gives the same behaviour.
- The boundary solver for the grown ripple did not converge below a slope of 5 per cent (16 cells) or 10 per cent (24 cells) of rest at A = 0, past the threshold corner. The last 0.02 to 0.07 T1 there are carried over from the 8-cell run. The very last step to zero is estimated at both angles.
- With 16 digits, runs with 16 cells are spoiled by rounding (0.37 instead of 0.55) and runs with 8 modes slightly (0.548 instead of 0.562). Rough starts were run with 16 digits: there the start itself is far above rounding. The boundary solver also has 16 digits, but it does not march, so rounding is not blown up.
- How fast N grows in the last instant at A = 45 depends on the cells. Not a result.
- Whole round galaxy: not done.

## 5. What could still be wrong

- Everything rests on plane layers with Dy across held constant. A ripple of finite width, or one that bends, was not followed.
- The programs share one core file, so an error in the law P(Dy) would be in all of them; the small-ripple check tests only its value and slope at x = 0.3.
- The proof is by hand and has had no second reader.
- An N that differs by order one from place to place for days also pushes on stars and charge with c^2 dN/dz. They move by about 1e-12 of a wave before the end, so it does not alter these runs.

## 6. Files

`core.jl` equations and marching; `main.jl` asked starts, digits, cells; `grown.jl`, `grown_shape.jl` the ripple grown from nothing; `rough.jl` rough starts, control, start sizes; `proofcheck.jl` V; `checks.py` algebra and sizes; the `.out` files are their prints.

Two headings printed in `rough.out` were wrong and are corrected in `rough.jl` without a new run: the smooth random start has waves of length 2 to 1/2 (not 1/4), and the starts through zero size used 6 cells (not 8).
