# SKA2 FROZEN CRITERIA: stabiliser scan (wide coefficients) for the held energy, Newtonian, spherical
Written 2026-11-23 before any SKA2 number. Scratch, untracked. Units a0 = 1 (footing-free). Adopts nothing. kappa = 1/2 FITTED.
Follows SKA1 (local terms, |c| <= 2: NO TERM PASSES) and SKV1 (velocity coupling: NO TERM PASSES).
## Class
e = R + c1 M1 + c2 M2, R in {R0 = w(s_h), R1 = w(s_h+s_d) - w(s_d)}, M = s_h^a s_d^b with a, b in {1, 2, 3} (G4 and G2 hold
by construction), c in +-10^k, k in {-1, -0.75, ..., 3} (17 magnitudes, both signs), one or two monomials.
## Gates (all)
- G1: SKA1's grid and line (|log10 g_obs/g_law| <= 0.02, unique root in (0,1)).
- G3r: static stiffness along the gravity-silent direction (1,-1), e_hh - 2 e_hd + e_dd >= 0, on SKA1's G3 grid (s_h >= 1e-3).
- G3h: held stiffness e_hh > 0 on that grid.
- G3m: e-folds per in-and-out transit <= 1 on SKV1's halo model (dust 0.1 s_law, s_h from the held equilibrium, growth^2 =
  max(0, -k_rel) 16 pi^2 rho_law, v^2 = u0 v_c^2, u0 in {0.5, 1, 2, 4}).
## Word
FOUND (Stage A) -> formation next (own frozen stage). Else NO TERM PASSES with per-gate counts. Order-of-magnitude halo model stated.
