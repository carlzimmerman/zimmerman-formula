# O6C1 departure D1 (POST RESULT; committed alone before o6c1_d1.py is run)

**What was seen.** The frozen run (`o6c1.out`) reads **NOT CONVERGED** on both footings. All-space R6 on N = 128..768:
-0.297, -0.0089, +0.0285, +0.00069, -0.0033, +0.00022 (canonical; alt alike). The Richardson fit fails (the steps change
sign), so sigma = 3 x |R(768) - R(512)| = 0.0105 / 0.0110, which straddles 0.01. Every control passes (K1-K6), M1 bites
(per-body phantom 0.661 / 0.663 -> CLOSED), and the tail falls as L^-4.00. The whole spread sits in the inner 200 kpc cube.
The shells k >= 1 agree to about 1e-6 between N = 512 and 768. The inner cube has integrable g_N null points at the
Plummer cores (rho_ph ~ |g|^-1/2), and the midpoint rule converges erratically around them while h ~ eps. That word stands
as printed.

**D1 (frozen now, before its number).** Same analytic integrand, same rule (`rule()` in `o6c1.py`, unchanged), applied to
an extended ladder on the inner cube only. N0 = 1024, 1280, 1536, 2048 for the 200 kpc cube; shells k = 1..6 are taken at
N = 768 (from the checkpoint), and the tail is the exact surface term at 12.8 Mpc. The rule runs on the last three rungs
(1280 / 1536 / 2048). Box-ladder and K6 conditions are the same as frozen. Word per footing: SURVIVES / CLOSED /
NOT CONVERGED by the frozen thresholds.

Also printed (information, at Neon's request through the sending session): a 1/R_box fit and an L^-p fit of the box-only
continuum value F_S(L) / |F_A|, with the surface-term reading.

D1 changes no frozen word. It is printed beside it, as the record does with post-result readings.
