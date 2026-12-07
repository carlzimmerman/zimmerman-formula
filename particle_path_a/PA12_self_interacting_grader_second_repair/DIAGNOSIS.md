PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.

# PA12 diagnosis and fix (departure-style note, PRE-RESULT)

Written and committed with `CRITERIA.md` and `pa12.py`, alone, before any DS residual from the repaired grader is
computed on real SPARC galaxies. Lane id PA12 checked free (PA13 is another session's lane; untouched). Owner decision
`closure_2026_12_07/OWNER_DECISION_2026-12-07f_PA12_PA13_OPEN.md`. kappa = 1/2 and 5.41 FITTED. Adopts nothing.

What was run before this note: model curves and solver statistics only (no residual of a DS curve against SPARC data),
the PA10 planted mocks (DS2 M-Du none, seeds 9400) graded both ways, and solver comparisons. No form B fixed-Upsilon
number was computed before freezing. PA7, PA8 and PA10 numbers were all known (not blind).

## PA10's three failures and why they happened

### T2 (18-86 % solved): three faults in the matching solver, one of them in the grid

The Jeans matching asks for (rho0, sigma0) with M_iso(r1) = M_out(r1) and rho_iso(r1) = rho_out(r1), r1 set by the
interaction rate. In the (sigma0, ln rho0) plane the mass condition's zero set is a curve that **folds**: below a
sigma0 near 0.6 V_peak the low-density branch disappears, and above it the low branch and a descending branch exist
side by side. A far, collapsed branch at ln rho0 about 24 above the outer density always exists, with ln-density
residual of order -1e4.

- **Fault 1, branch mixing.** PA10 took, per sigma0 column, the first upward crossing of the mass condition. Near the
  fold the coarse table (24 rows) missed the narrow low branch, so the "first crossing" was the collapsed one, and the
  density condition's "sign change along sigma0" was taken between a collapsed root (residual about -7000) in one
  column and a low-branch root (+0.1) in the next. The polish from that midpoint either moved more than the 0.5 limit
  or did not converge, so the D halo was used. Example, DDO154, DS2 M-Du AC, Upsilon 0.5: PA10's solver fails at all
  91 Upsilon values; the true cored root sits at sigma0 / V_peak = 0.644 on the low branch.
  On DS2 M-Du AC across half A, PA10's solver left 5634 of 8099 cases unsolved, and the fixed solver below leaves 0.
- **Fault 2, the radial grid.** PA10 cut the radial grid at 100 kpc. With DS1 (constant 1 cm^2/g) in massive haloes
  the rate radius r1 lies at 50 to more than 100 kpc and was clipped to the grid edge.
- **Fault 3, no validity check on roots.** With nothing to stop it, Newton can converge to spurious roots: in an
  exhaustive search, 7 of 160 random cases had a "root" with sigma0 26 to 41 x V_peak, r1 pinned at the grid edge, and a
  sub-grid point mass of 1e11 to 1e12 Msun inside 0.01 kpc.

**Fix (`pa12.py` `solve12`).**
- *Bracketing.* A 32 x 105 table over sigma0 / V_peak (0.08 to 3.0, geometric) and ln rho0 offsets -4 to 22 in steps of
  0.25 above ln rho_out(r1) + Phi_b(r1) / sigma0^2. A cell is a candidate when BOTH residuals change sign among its four
  corners (|density residual| < 5 at all corners, both columns cored). This is a two-dimensional bracket, so branches
  are never mixed.
- *Solving.* Damped 2-D Newton (step capped at 0.3, r1 updated every step, 40 steps) from the 6 lowest-rho0 candidate
  cells.
- *Acceptance.* A root is accepted if max residual < 1e-6, r1 <= r200, 0.04 <= sigma0 / V_peak <= 4, and the
  isothermal mass inside 0.01 kpc is < 1 % of M(r1). The lowest-rho0 accepted root is adopted (PA8's cored-branch rule).
- *Grid.* Radial grid 1e-3 to 1000 kpc with 145 points, the same 24 per decade as PA10.
- *Unsolved cases.* They keep PA10's frozen fallback (the D halo) and are counted, with a reason: a root rejected
  because r1 > r200, a root rejected for the other two filters, or no converged root.

Pre-freeze statistics (counts only):
- With the r1 <= r200 rule, DS2 rows solve 99.89 to 100 %, DS1 rows 87.1 to 94.5 % (from a run before the r200 rule
  replaced a provisional "r1 < 500 kpc" filter).
- The DS1 failures are concentrated in bulge- or baryon-dominated discs at high Upsilon: NGC7814, UGC03546, NGC3521,
  NGC2903, NGC5033, UGC06973, UGC08699 and, in Behroozi rows, massive discs such as NGC0801 and UGC02885.
- Least-squares minimisation from every candidate cell leaves max residual 2e-3 to 0.18 there (NGC7814 DS1 U 0.5: 0.087),
  so the two conditions' zero curves run side by side without crossing. This reads as **no isothermal matching for
  these inputs**, not a miss; it is not proved.
- Fast solver vs exhaustive search (96 x 641 grid, Newton from every candidate cell, same acceptance), 160 random
  cases: 160 / 160 agree. An independent ODE integration (DOP853, rtol 1e-10) at 40 adopted roots: worst residual
  0.0065.

Consequence for T2 (unchanged): DS1 rows will probably fail T2 and be NOT EVALUABLE row by row, because the class has no
matching there, not because the solver misses it. T2's 99 % rule is kept as written; the count of "no matching" cases
is printed beside it.

### T5 (planted fail still passed): the free per-galaxy Upsilon absorbs a +0.5 dex halo mass

The PA10 planted fail graded both ways (PA10's own solver and mocks, seed 9400):

| case | Upsilon free (T2.SPARC) | Upsilon fixed at 0.5 |
|---|---|---|
| planted pass | 0.0189, U 0.50 | 0.0193 |
| planted fail (halo +0.5 dex) | 0.0521, U 0.74, PASSES | 0.1182 |

In the planted fail, 24 % of galaxies run to the upper bound Upsilon = 1.2: more stellar mass makes up for the heavier
halo's extra inner mass, and in massive galaxies a larger Upsilon also raises the abundance-matched halo mass. The U
window 0.50-0.80 lets this through.

**Fix: the joint gate G*.** A row PASSES only if both hold:
- T2.SPARC, unchanged: free Upsilon, rms <= 0.0660 and 0.50 <= U_median <= 0.80;
- the rms at the fixed SPARC standard Upsilon_disk = 0.5 (bulge 0.7, the grader's 1.4 x Upsilon) is <= 0.0660.

Form B is graded by exactly the same G* beside every row, on both footings.

Disclosed:
- G* was chosen after seeing the T5 numbers above.
- The 0.0660 line was set for the free-Upsilon fit and is reused, not re-tuned, for the fixed component.
- Fixed Upsilon 0.5 is the SPARC / RAR convention (and was PA10's own suggestion), not a fitted value.
- G* can only turn a T2.SPARC pass into a fail, never a fail into a pass.

### T6 (cross section x 10 moved the rms 0.3 %): the twin was on the fallback

At Upsilon 0.5 on DS2 M-Du none, PA10's solver solved the base but failed the sigma x 10 twin in essentially every
galaxy: 89 fallbacks in 178 (base + twin) cases. So the twin compared the D halo with a DS halo that is near D.
With the fixed solver there are 8 fallbacks in 178, r1 moves outward by about x 3 (for example 3.9 -> 12.7 kpc), and the
halo mass at the data radii changes by a median 0.06 dex (more than 0.05 dex in 56 % of galaxies). No residual was
computed. T6 stays as PA10 wrote it (free-Upsilon rms, 5 % rule).

## What is unchanged

- Physics inputs (PA7 / PA8).
- PA10's T1-T6 definitions, mocks, seeds and thresholds, and its fallback rule.
- The grader's per-galaxy fit (PA5 `fit_mean` / `pool`).
- The deconvolved scatter estimator of T3.

The changes are the three solver fixes and the gate G*. "The grader" in T4 / T5 and in the words means G*; the free-only
T2.SPARC word is printed beside it.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
