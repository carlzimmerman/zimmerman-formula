# MLE1 FROZEN CRITERIA: the mechanism's own KiDS lensing (law inside the energy edge, falling-state envelope outside)
Written 2026-11-23 before any MLE1 number. Scratch, untracked. Adopts nothing. kappa = 1/2 FITTED; not theory closed.
## Model per lens (ILC1's pipeline, data, nodes, stack, jackknife covariance and amplitude fit reused unchanged by exec)
4 G DeltaSigma = point baryons + the law's halo (ILC1's point-mass law profile, h(x) = (sqrt(1+4x^2)-1)/2) TRUNCATED at
x_e = R_e/r_M + an NFW envelope with its inner sphere r < R_e removed (+ ILC1's two-halo term when w2h = 1).
Edge: x_e (1 + h(x_e)) = R_ta/r_M, R_ta = XJ1's law-off zero-velocity radius (FLD1 R_ta) at the lens's log M_b and z
(interpolated; footing-matched files). Envelope mass and concentration: ILC1's SHMR halos (Moster13 / Behroozi13, shifts
-0.15 / 0 / +0.15, Dutton-Maccio c) -- BORROWED (LCDM-calibrated); the mechanism's own supply-based envelope is not built here.
Projection tables (truncated law, inner-truncated NFW) by quadrature; known answers: (K1) x_e -> infinity reproduces ILC1's law
cells to 1e-3; (K2) R_e -> 0 reproduces ILC1's LCDM cells to 1e-3; (K3) injected mechanism x 1.3 recovered.
## Samples: host-free late (10,282), host-free early (30,385), host-free all; bins 1-14 (LTP1's primary) and all 15.
## Words per sample and footing (bins 1-14, central variant Moster13 shift 0 with two-halo):
FITS if |A - 1| <= 2 sigma_A; else HIGH / LOW. Lane word ONE MODEL FITS BOTH TYPES if late and early are FITS on both footings
for the central variant; reported for every variant beside, with Delta chi2 against the law alone and against ILC1's LCDM.
