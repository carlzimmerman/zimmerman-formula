# BLW2 RESULT: GROWTH FAILS, canonical. GROWTH FAILS, alt.

**P fails growth outright. T(D) fails because two lines exclude each other: gas needs D above about 36 / 39, past discs need D below 12.5 / 13.1** (canonical / alt).
The growth line itself is met, for D above about 4.7 / 4.8. **The fail is FRAGILE:** the gas number it rests on is made in collapsed lumps, not in the thin gas the
line was written for, and it moves with the patch of universe simulated. Unreviewed.

2026-12-22. Information only; adopts nothing; moves no gate word. kappa = 1/2, 5.41 and L* FITTED; footings never pooled. D is one more chosen number.

## In plain words

The window law pulls too hard on the thin matter between galaxies if it is always on. Switching it on only in places denser than some limit cures that: while the universe is
still nearly even the law does exactly nothing, and large-scale clumping today comes out right. The trouble is at smaller sizes. Once lumps form, the law
makes ordinary matter fall into them faster than it should. Setting the limit higher calms this, but then galaxies in the young universe lose part of the extra
pull they are supposed to have. By the lines fixed beforehand no limit does both. If one looks only at the thin gas that quasar light really tests, a limit of about 7 to 12 does
both. That second reading is mine and needs its own test. The price is short reach: a big galaxy keeps nearly the whole law only out to some 0.1 Mpc, which matters for lensing.

## The lines (per cent over standard; canonical / alt)

| D | matter today, k 0.2 (line 2) | gas k 3 at z 4.2, 3, 2.2, fine mesh (line 5) | past discs, worst case (line 0.90) |
|---|---|---|---|
| 0 (P) | +23 / +26 (linear; k 0.05: +8 / +10) | gas growth x2.5 / x2.7 at z 3 (linear) | 1 |
| 3 | +3.9 / +4.1 | +27, +35, +26 / +30, +38, +26 (coarser mesh) | 0.937 / 0.939 |
| **5.55** (turnaround) | +1.5 / +1.6 | +7.7, +15, +20 / +8.4, +17, +21 | 0.923 / 0.925 |
| D_c(z) (critical density) | +0.6 / +0.6 | +6.0, +12, +17 / +6.5, +14, +18 | 0.918 / 0.920 |
| **12.5** | +0.5 / +0.6 | +2.0, +5.1, +10 / +2.2, +5.6, +11 | 0.900 / 0.901 |
| 50 | +0.2 / +0.2 | +0.3, +1.1, +4.1 / +0.3, +1.2, +4.3 | 0.843 / 0.845 |
| 200 | +0.1 / +0.1 | +0.2, +0.8, +3.3 / +0.2, +0.9, +3.6 (coarser mesh) | 0.755 / 0.758 |

At z = 2 and at k = 0.05 matter is within 0.1 per cent for D of 5.55 and up.

**No natural D passes.** 5.55 and D_c(z) pass growth and discs and fail gas; 178 and 200 fail discs.

## How sharp the fail is

- **By patch of universe.** Gas at D = 12.5, z = 2.2, coarser mesh, three random patches: +13.3, +7.1, +5.7 / +14.8, +7.6, +5.9. The third misses by less than one point.
- **By mesh.** At D = 12.5, z 2.2: +4.8 (64 cells), +13.3 (128), +10.0 (256). Not converged; the gas edge moves from 83 to 36 (canonical). Twice the time steps or half the ball step change it by less than 0.5.
- **By redshift.** z 4.2 alone asks D above 7.2 / 7.6; z 3 alone 12.7 / 13.8, a near touch with the discs. The word hangs mostly on z = 2.2.
- **By statistic (mine, sets no word).** With the forest's flux in place of density, 5 per cent line, fine mesh: D above 6.5 / 7.0, so all three would hold for **D in [6.5, 12.5] / [7.0, 13.1]**.
  The flux effect is a LOSS of clumping and grows with the mesh (D = 5.55, z 2.2: -1.4, -3.3, -5.7 at 64, 128, 256 cells), so the lower edge will probably rise. At 5.55 it
  misses (-5.7 / -6.1); D_c(z) misses by a hair (-5.1 / -5.5).
- **By the disc line.** Asked for 0.95 instead of 0.90, D must be below 1.5; asked for 0.80, below 106 / 111 and a window opens (36 to 106 / 39 to 111). Lone point masses; other matter in the balls would help a little.

## Is the switch silent in linear theory? Yes, exactly, and only there

- **Proved (Lean `silent`, `every_derivative_zero`):** for D > 1, as long as no ball is denser than D times the mean, the extra energy is exactly zero together with all its derivatives. A
  weak-wave run gives the same numbers as the standard run, bit for bit. Not true for D <= 1 (`not_silent_at_or_below_mean`).
- **Refuted as a statement about the real universe:** small balls pass D early (first ones at z 20 to 26 for D 5.55, earlier on a finer mesh) and push long waves a little, about as (ball size times k) squared.
- **The cosmic mean** never feels T(D > 1). Under P the mean sits inside every ball, so P has no clean even universe.

## Thin gas and filaments (contrast 2.5 to 30, z 2 to 5)

A cloud below D feels nothing. An even cloud above D feels an extra pull of 0.4 to 8 times the ordinary one (canonical, D 5.55 to 20, 0.05 to 0.3 Mpc); filaments get 10 to 20 per cent less than
round clouds. At z 3, 0.1 Mpc, D 5.55, contrast 7: 3.5 / 3.8 times. So the law is far from gentle where it is on; the flux barely sees it, probably because such gas is already nearly opaque (not tested).
**Cannot tell:** gas pressure (only a 0.1 Mpc smoothing), heating, line widths, feedback, redshift-space motions. Line widths of strong absorbers look like the best real test.

## The sharp switch

- **Point masses and pairs:** no jump. The pull goes to zero as the square of the distance to the edge (1.77 Mpc for 1e11 Msun at D 5.55, z 0). At a merger the energy is continuous and the pull smooth.
- **An even cloud: a real jump.** All its balls switch together. At z 2, 0.1 Mpc, D 5.55, the extra pull goes from 0 to about 4.2 / 4.6 times the ordinary one at once. The slope of the energy jumps
  (Lean `slope_jumps`), so near contrast D a tiny ripple gets a finite push. No blow-up, but not a smooth theory; the mesh did not look for break-up into pieces.
- **Collapse starts no earlier but ends earlier.** Time to fall in, share of standard, for a ball due at z 0 (1e12 Msun): D 3: 0.53 / 0.52; 5.55: 0.69 / 0.68; 20: 0.87 / 0.87; 200: 0.98 / 0.98. For 1e9 Msun
  at D 5.55: 0.59 / 0.59. Small things feel it most. Only the baryon ball is sped up.
- The energy of the law depends on the cosmic mean, so it is not conserved in time.

## Reach: where a lone galaxy keeps 90 / 50 per cent of the law's extra pull, Mpc (canonical; alt equal within 0.002)

| D | 1e10, z 0 | 1e11, z 0 | 3e11, z 0 | 1e10, z 0.27 | 1e11, z 0.27 | 3e11, z 0.27 |
|---|---|---|---|---|---|---|
| 5.55 | 0.053 / 0.28 | 0.112 / 0.61 | 0.160 / 0.88 | 0.041 / 0.22 | 0.087 / 0.48 | 0.124 / 0.69 |
| 10 | 0.043 / 0.23 | 0.091 / 0.50 | 0.130 / 0.72 | 0.034 / 0.18 | 0.071 / 0.39 | 0.100 / 0.57 |
| 20 | 0.034 / 0.19 | 0.071 / 0.40 | 0.101 / 0.57 | 0.026 / 0.15 | 0.055 / 0.31 | 0.077 / 0.45 |
| D_c(z) | 0.034 / 0.18 | 0.071 / 0.40 | 0.100 / 0.57 | 0.031 / 0.17 | 0.064 / 0.36 | 0.090 / 0.52 |

The 90 per cent reach is only about a seventh of the switching radius (Lean `reach`, weak-pull limit). NWT26's lens line, 90 per cent at 1 Mpc, is missed by eight times or more at every D run.
At 1 Mpc a 1e11 Msun lens at z 0.27 keeps 0.11 for D 5.55 and nothing for D 20.

## Checks

Point mass from the balls: 9e-10. Cut law, closed form against integration: 7e-12. Even ball: 0.9999 of Newton. Mesh: Newton from the balls 0.985 and 0.983; point mass within 6 per cent; weak waves under P 1.158
against 1.157 linear. MUTATE (deep constant 3/4 to 1/2): controls trip in both scripts, exit 1. Lean exit 0, no sorry, standard axioms; the twin's three altered statements fail, exit 1. A
lognormal estimate for D 5.55 gives +1.5, +4.4, +9.2 for the gas and +0.7 for matter at k 0.2, about half the mesh: same direction, sets nothing. Hand estimate was "fits for some D", 0.5: wrong by the frozen line.

**Not done:** a real gas simulation, more patches on the fine mesh, balls that read all matter, P with the mean taken off, cosmic microwave background peaks, a blind review.
**Biggest doubt:** whether raw density at k = 3 and z 2.2 is a fair stand-in for "gas". It decides the word. A frozen test with a real gas code, on the forest's flux and line widths, for D 6.5 to 13, would settle it.
