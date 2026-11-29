# QSG3R AMENDMENT A1 (before any KA2 / KA4 or reading-I number)

kappa = 1/2 FITTED; not theory closed. Adopts nothing. NOT ADOPTED candidate. BLIND twin.

**What was seen first.** The first stage-2 run crashed before printing any number. A debug count on one 128^3
realization (32 Mpc box, Gaussian R_f = 1 Mpc) found 165 local maxima, 24 with nu >= 2.5, and no Lagrangian patch
(connected region above half the peak height) contained in a cube of half-width 3 R_f (1 of 24 at 6 R_f, 4 at 10 R_f;
median patch 8.5e3 to 1.8e4 cells). On these scales the spectrum is steep, so the half-height region is not a compact
patch. No lambda, e or capture number was computed.

**Change (KA2 patch definition and sample size; the frozen line [0.02, 0.10] is unchanged).**
- Patch = connected region with delta_s >= 0.8 delta_s(peak) around each nu >= 2.5 peak, inside a cube of half-width
  6 R_f; patches touching the cube edge are skipped. This is the peak's own curvature ellipsoid, the classic
  peak-patch reading of tidal torque theory, and it uses the same shape object as the BBKS sampler.
- Independent realizations (seeds 20261119 + i) are added until at least 150 contained patches (at most 30
  realizations). KA4 compares on the same peaks.
- Disclosed limit: modes longer than the 32 Mpc box are missing, which lowers the tidal shear somewhat (lambda biased
  low); reported, not corrected.

Nothing else changes. Written before the numbers it affects.
