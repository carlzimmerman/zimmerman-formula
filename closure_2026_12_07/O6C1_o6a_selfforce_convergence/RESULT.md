# O6C1 RESULT: FPP2's O6a all-space self-force, carried to convergence

kappa = 1/2 and 5.41 FITTED. Footings never pooled: canonical a0 = 9.3603e-11, alt a0 = 1.1312e-10 m/s^2. Form B, rule 6
and P9 stay ADOPTED. **Adopts nothing.** The word covers FPP2's representative O6a only: GRT field phantom
rho_ph = -div[(nu - 1) g_N] / (4 pi G), at Newtonian order, on FPP2's two-Plummer set-up.

- Criteria: `FROZEN_CRITERIA.md`, committed and pushed alone before any script (local 6b7919ce25, origin da2c1db2f1).
- Departure: `DEPARTURE_D1.md`, POST RESULT, committed and pushed alone before its script ran (local a10f2a4d83,
  origin a4959fe47c).
- Runs: `o6c1.py` -> `o6c1.out` / `o6c1.json` (exit 0: M1 bites); `o6c1_d1.py` -> `o6c1_d1.out` / `o6c1_d1.json`.
  Checkpoints are in `o6c1_parts.json` and `o6c1_d1_parts.json`. One thread, nice 15, about 14 + 29 minutes.
- Lean: `O6C1.lean` exit 0. `O6C1_MUTATE.lean` exit 1: the planted claim "D1's R6 reaches 0.01" is refused.

## Words

| footing | frozen rule (N = 384 / 512 / 768) | D1, post result (N0 = 1280 / 1536 / 2048, same rule) |
|---|---|---|
| canonical | **NOT CONVERGED**: R_inf = +2.2e-4 +- 1.05e-2 | **SURVIVES**: R6 = -3.2e-5 +- 2.1e-4 |
| alt | **NOT CONVERGED**: R_inf = +2.3e-4 +- 1.10e-2 | **SURVIVES**: R6 = -3.3e-5 +- 2.1e-4 |

Both columns are printed beside FPP2's frozen O6a word (CLOSED on its 128^3 grader) and FPP2 D1's word (UNDECIDED). The
frozen O6C1 word is NOT CONVERGED. For the steps, the frozen ladder oscillates and the Richardson fit fails, so
sigma = 3 x the last step, which straddles the line. D1 runs the same rule on a finer inner cube and closes it: both last
steps (1.9e-4 and 6.9e-5) are below 10 % of the 0.01 gap, and |R| + sigma is about 2.4e-4, about 40x below the line.

**What O6a means now.** Neon's predicted self-force kill does not fire for O6a. Its net self-force is zero to 2e-4, and it
is analytically zero (see below). At Newtonian order O6a is QUMOND, so it inherits QUMOND's record rows rather than a
self-force fail: the K8 thin-disc tilt (QMD1 / G10b) and the unscreened Solar System (K15, Cassini). It is distinct from
QUMOND only at post-Newtonian order, which is not graded here.

## Ladders (R6 = F_x,net / |F_A|, signed; |F_A| = FPP2's frozen FA_x)

| N (inner 200 kpc cube) | 128 | 192 | 256 | 384 | 512 | 768 | 1024 | 1280 | 1536 | 2048 |
|---|---|---|---|---|---|---|---|---|---|---|
| all-space, analytic rho_ph (canonical) | -0.297 | -0.0089 | +0.0285 | +6.9e-4 | -3.3e-3 | +2.2e-4 | +2.2e-4 | -1.5e-4 | +3.7e-5 | -3.2e-5 |
| all-space, analytic rho_ph (alt) | -0.325 | -0.0094 | +0.0305 | +7.4e-4 | -3.4e-3 | +2.3e-4 | +2.3e-4 | -1.6e-4 | +3.8e-5 | -3.3e-5 |
| D1-style finite differences (canonical) | +0.0047* | +0.0047 | -0.0080 | +4.9e-4 | | | | | | |
| FPP2 frozen FFT grader, box only (canonical) | 0.0208 | 0.0010 | 0.0096 | | | | | | | |

*FPP2's D1 recipe (192^3 inner cube, 128^3 shells).

- The shells beyond 200 kpc are converged: they agree to about 1e-6 between N = 512 and 768.
- The far-field tail beyond 12.8 Mpc is 1.6e-10. The box ladder (tail taken at 800 kpc to 12.8 Mpc) spreads by 2e-10.
- The whole N-dependence comes from the inner cube. There, rho_ph is huge and antisymmetric about each Plummer core,
  because each core holds a null of g_N, where nu ~ |g|^-1/2. The midpoint rule converges erratically there until
  h << eps = 2 kpc.

## Controls

- K1: FPP2's frozen grader, executed from `fpp2.py` unchanged, gives 0.020789 / 0.022005: exact. **PASS**
- K2: FPP2 D1's `shell` gives 0.004747 / 0.004858: exact. **PASS**
- K3: O6b point-mass form gives 0.6596 / 0.6619. **PASS**
- K4: analytic rho_ph matches finite differences to <= 9e-11 relative. P'(y) is checked to 3e-8. **PASS**
- K5: doubling the surface panels changes the tail by < 1e-5 at every L. **PASS**
- K6: the analytic volume sum over the 200 kpc cube matches the exact surface value F_S(200 kpc) = -3.092e-3 / -3.126e-3:
  - at N = 768: -2.872e-3 / -2.898e-3 (inside the 1e-3 tolerance);
  - at N = 2048: -3.124e-3 / -3.159e-3. **PASS**
- MUTATE M1: the per-body phantom (O6b's reading) on the same grader gives R_inf = 0.661 / 0.663, read **CLOSED** (O6b frozen:
  0.660 / 0.662). The grader can see a real self-force.

## Why the frozen box number and the all-space number differ, and which one is physical

Identity (exact, and the by-hand expectation). Take g = -grad Phi_N and W = (nu - 1) g. Then W_j d_j g_i = d_i P(|g|^2),
with P(s) = int_0^s (nu - 1)/2 ds'. So the force of the phantom inside any volume V on all the baryons is a pure surface
(stress) term:

  F_V = (1/4 pi G) oint [(W.n) g - P n] dS.

With the origin at the barycentre, the odd (net-force) part of that surface term is monopole x octupole. It falls as L^-4:
the measured log-slopes are -4.00 / -4.07, or -4.03 / -4.05 over all seven cubes. Over all space, F_net = 0 exactly. This is
QUMOND's momentum conservation.

- **The physical quantity is the all-space one.** The theory's phantom does not stop at a grid edge. Cutting it at the box
  drops the outside phantom's force, which is equal and opposite to the box's surface term.
- **The frozen 0.0208 / 0.0220 was mostly grid error.** The frozen grader measures the in-box phantom's force. Its
  continuum value is the surface term on the 200 kpc cube, 0.0031 / 0.0031. On its own ladder the grader reads 0.0208,
  0.0010, 0.0096: at h ~ eps it is not resolving the cores.
- **FPP2 D1's 0.0047 / 0.0049 was finite-difference error.** It came from np.gradient at h ~ 1 kpc across the same cores.
  It was not a self-force, and it was not a far-field tail: D1's FD ladder goes +0.0047, -0.0080, +0.0005.

## Information row (Neon, relayed by the sending session; not graded)

- Neon's analytic claims, checked here:
  - The field phantom is QUMOND's phantom. Agreed.
  - The net self-force is a pure surface term. Agreed: it is the identity above, and Neon's stress form is the same one.
  - R6 -> 0. Agreed: the D1 word is SURVIVES.
- **Neon's 1/R_box tail is not what the numbers show.** The magnitude of each surface piece scales like r^-3 x r^2 ~ 1/R.
  But the net force needs the parity-odd part, which falls as L^-4. A 1/R fit to the box-only continuum values misses by a
  factor of about 2e5 at the extremes (relative residual).
- **Neon's "1/R tail explains 0.021 -> 0.005" does not hold.** Both of those numbers were resolution errors, as above. The
  true box-only value at 200 kpc is 0.0031, and the all-space value is 0.

## What this does not do

- It grades O6a at Newtonian order only. The hydrostatic stress sigma^{ij} and every post-Newtonian or relativistic piece
  are not graded.
- It closes no FPP cell for the theory. O6a now sits with QUMOND's record rows (K8, K15).
- The frozen word is NOT CONVERGED. SURVIVES is the post-result D1 reading on the same rule.
