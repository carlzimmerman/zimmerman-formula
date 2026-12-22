# GAP: premises, written before any program ran

2026-12-22. Hand algebra came first, so this is not blind. Guess before the programs: NO SELECTION, on both footings.

## The question
Does a galaxy inside de Sitter space, in the adopted action and at full nonlinear order, allow only some values of a0/(c^2 sqrt(Lambda))?

## Premises
1. The adopted action, restricted to static round space-times: general relativity with Lambda, the law's part J of the clock's acceleration, ordinary matter. a0 and Lambda are two free positive constants.
2. The clock's own stiffness mu_K is 0 where the clock is held. The record needs this for the law to hold at all (FPC1 A5, BHS1 4c). Where the clock is free, any mu_K is allowed if Q = 1.
3. The space stiffness (gamma_L) is left out where the law acts. Where the clock falls freely it drops out by itself (BHS1 A3).
4. "Regular" means: finite lapse and metric out to and through the cosmological horizon, one-sided slopes allowed, no singularity stronger than the one the bare law itself has where its pull is zero.
5. A real condition must hold for galaxies of every mass. One that depends on mass gives a limit, not a value.

## Discrete choices allowed (all three are run, none is picked by its number)
- (a) the clock is at rest with the galaxy everywhere, out to the horizon;
- (b) the clock flows with the expansion everywhere;
- (c) at rest inside a radius r_j, flowing outside.

## What would count
- A value: the same kappa for every mass. A limit: a bound on kappa that a real body forces.
- NO SELECTION: for every kappa and every mass below the largest that fits (Nariai) a regular solution exists.

## By hand before the programs
- (a) should be singular at the horizon for every a0 > 0. (b) should be exactly Schwarzschild-de Sitter, with no law. (c) should exist for every kappa, with r_j near r_0, where the pull of the mass and the repulsion balance.
- The largest product G M a0/c^4 for a flat rotation curve is about 1. With the largest mass this is kappa < about 15. It is no strict bound, because a body may be large. (Number tried: 1.)

## Later changes (2026-12-22, after the first runs)
- Added: the question where the held clock may let go (`gap_join.py`), with HLT1's sign rule (extra density not negative) as a second demand.
- Added: a construction that starts from the lapse and reads the matter off, because the first test ball was too compact for masses near the largest.
- Wrong by hand: I expected an infinite temperature at the horizon in choice (a). It is finite. What has no bound is the curvature, and it grows only as a logarithm.
- Repairs of my own programs: method B had the sign of its stopping rule reversed; the horizon program started slightly off the constraint and so missed the first law by 2 per cent; the control of `gap_join.py` was switched off by mistake.
