# NFS1 AMENDMENT A1 (2026-11-19, before any graded number)

Forced by solver smoke tests (lone lens and an equal pair at 1 Mpc, 96^3-256^3; only residuals and timings looked at, no
flux, DeltaSigma or s value computed):
1. Damping beta 0.7 (frozen) makes the iteration stall at a residual of about 1e-2 (beta 1 diverges near body centres).
   beta = 0.3 converges. Changed to beta = 0.3, cap 400 iterations.
2. The frozen residual rms|P_L[mu g] - g_N| / rms|g_N| over the whole box is dominated by the cells at each body's centre,
   where g_N = 0 by symmetry and nu is singular. The residual is now taken over cells farther than 3 sigma from every
   body centre (the stack's radii start at R_lo >= 3 h = 2 sigma; flux masses at r < 3 sigma are not used for any
   graded number except SC1, whose window starts at 3 h). Tolerance stays 1e-4. A tol = 1e-5 rerun of one headline
   configuration is reported beside it as a convergence check.
Nothing else changes.
