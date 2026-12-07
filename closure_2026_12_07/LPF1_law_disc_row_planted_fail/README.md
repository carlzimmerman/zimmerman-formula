# LPF1: the law's own SPARC disc row under a planted fail (adopts nothing)

Criteria frozen first (LPF1_CRITERIA.md). Same grader as PA5 / PA7 / PA10 / PA13: per-galaxy Upsilon on 0.30-1.20, gate
pooled rms <= 0.0660 AND median U in [0.50, 0.80]. Half A (89 galaxies). Standing law nu = 1/2 + sqrt(1/4 + 1/y), with
a0 scaled by s.

Controls: K1 exact field at s = 1 reproduces 0.050746 / U 0.57 (canonical) and 0.051658 / U 0.52 (alt) exactly. K3 Newton
alone gives 0.2418. K2 (algebraic law at s = 1 must pass) passes on canonical (0.0485 / U 0.53). It FAILS on alt: 0.0493
with U 0.44, below the window, so **every alt word is NOT EVALUABLE**. On alt the exact-field correction is what keeps U in
the window.

## Canonical words
| planted | rms | median U | word |
|---|---|---|---|
| a0 x 2 | 0.0677 | 0.31 | **PLANTED FAIL CAUGHT (BOTH)** |
| a0 x 1/2 | 0.0708 | 0.80 | **PLANTED FAIL CAUGHT (RMS)** |

Window (D1: interpolated in log s; lpf1_edges.out):
- **Gate window:** s in [0.551, 1.084], i.e. kappa in [0.276, 0.542]. It contains kappa = 1/2 (s = 1) and CFG493's 0.417.
- **Low end:** set by rms (s = 0.551).
- **High end:** set by the U window (s = 1.084). The rms alone would allow s up to 1.94.
- **Mutation (U gate removed):** the window widens to [0.574, 1.910] on grid values (rms-only interpolated [0.551, 1.938]).
  So above s = 1.08 it is the stellar mass-to-light prior, not the curve shapes, that rejects a larger a0.

Reading:
- **Unlike the halo graders**, the law's disc row does catch a factor-2 error in a0 (PA10 and PA13 could not catch +0.5 dex
  in halo mass).
- **The two sides are caught differently.** A smaller a0 fails on curve shape (rms). A larger a0 passes on shape up to
  about 1.9x and fails only through the U window.
- **The row is not a two-sided measurement of a0 by shape alone.** On canonical, the shape-only window is kappa 0.28 to 0.97.
- **The by-hand expectation was half wrong.** I expected U to fail on both sides; the low side fails on rms.

Alt (information only, K2 failed): rms-only window s in [0.456, 1.603].

Lean: LPF1.lean exit 0 (s = 2 and s = 1/2 caught, s = 1 passes); LPF1_MUTATE.lean exit 1.
Files: lpf1.py, lpf1.out, lpf1_MUTATE.out, lpf1_edges.py / .out, the departure, Lean files and outputs.
Not covered: the exact field at s != 1, half B, distance / inclination freedom.
