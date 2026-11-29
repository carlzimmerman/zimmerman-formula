# SKV1 FROZEN CRITERIA: velocity-dependent coupling of the held state to in-transit dust (Newtonian, spherical)

Written 2026-11-22 before any SKV1 number. Scratch, untracked. Units G = a0 = M_b = 1 (footing-free gates). Cold dark energy
is a gravitating field component, never a particle. Adopts nothing. kappa = 1/2 FITTED; not theory closed.

## 1. Class
e = w(s_h + s^) - w(s^), s^ = Sum_{dust below} dq chi(u_i) / r^2, u = v^2 / (c_u v_c^2) (dust speed over circular), plus an
optional dust inertia L += 1/2 mu(s_h) v_d^2 inside held regions. chi = 1 is SKA1's R1; chi = 0 is the adopted action.
Families: chi in {const 1/4, 1/2, 3/4, 1; u/(1+u); u^2/(1+u^2); 1-exp(-u); 1-exp(-u^2); tanh u; sqrt(u)/(1+sqrt(u));
min(1,u)}, c_u in {1/4, 1/2, 1, 2, 4} (u-dependent forms only); mu in {0; m s_h; m s_h/(1-s_h); m (w''(s_h) - 1)}, m in
{1/2, 1, 2, 4, 10, 30, 100}.

## 2. Gates (all must hold)
- V-G1 law on baryons: SKA1's G1 grid (y 41 log points in [1e-3, 10], s_d 8 points in [0, min(3y, 0.3)], s_law - s_d >=
  0.02) for in-transit speeds u0 in {0.5, 1, 2, 4} (u = u0 / c_u... i.e. v^2/v_c^2 = u0): held equilibrium
  w'(s_h + chi s_d) = y + s_h + s_d, unique root, |log10(g_obs/g_law)| <= 0.02, g_obs = y + s_h + s_d.
- V-G3s static health (dust at rest, u = 0): stiffness along the gravity-silent direction (delta s_h = -delta s_d) >= 0:
  k_rel = w''(s_h + chi0 s_d)(1 - chi0)^2 - w''(chi0 s_d) chi0^2 >= 0 on SKA1's G3 grid (chi0 = chi(0)). (The full-Hessian
  version of SKA1 is reported beside, not graded.)
- V-G3m moving health: e-folds of the relative mode during one in-and-out transit of in-transit dust through a law halo
  (Plummer b 0.3, R_k 20, dust s_d = 0.1 s_law, held s_h = s_law - chi s_d), growth^2 = max(0, -k_rel) 16 pi^2 rho_law /
  (1 + mu), rho_law = (dQ_law/dr)/(4 pi r^2), speed v^2 = u0 v_c^2, u0 in {0.5, 1, 2, 4}: N = 2 Int_{0.3}^{20} growth/v dr <= 1.
- V-G0 no ghost: 1 + mu - Psi (2/v_c^2/c_u) [chi'(u) + 2 u chi''(u)] > 0 for u in [0, 10] (200 points) on that halo,
  Psi(r) = Int_r^{20} [w'(s_h + s^) - w'(s^)] dr.
- V-D delivery: sqrt(1 + mu) <= 1.25 everywhere on that halo (in-galaxy dust inertia up by at most 56 %).
## 3. Word
FOUND (Stage A) if any (chi, c_u, mu) passes all five -> formation in SKE1's harness next (own frozen stage). Else NO TERM
PASSES, with each gate's pass count. The growth-rate and halo model are order-of-magnitude (stated, not hidden).
