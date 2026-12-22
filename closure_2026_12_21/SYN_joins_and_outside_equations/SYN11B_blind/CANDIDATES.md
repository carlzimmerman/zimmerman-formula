# SYN11B CANDIDATES (blind lane; committed alone, before any script or number)

Spec: `../FROZEN_CRITERIA_SYN11.md` (c9908d479a). Tests T1, T2, T4, T9. Information only; adopts nothing; moves no gate word. kappa = 1/2, 5.41 and
L* FITTED. Footings canonical (a0 9.3603e-11) / alt (1.1312e-10 m/s^2), never pooled. No network.

**Read:** the spec; NWT9 CANDIDATES.md and RESULT.md sections 1 (opened by a wrong line range) and 2, and that file's headings (its title says it fails at H8,
growth of gas at forest scales); NWT3 CANDIDATES.md and CANDIDATES_R2.md; NWT26 CANDIDATES.md. **Seen by accident:** the lead's notes shown at
start-up carry one-line summaries of other lanes (growth about 5x; none of SYN4 or SYN11A). The spec itself discloses SYN4's 0.84 / 0.93 and
0.64 / 0.71 per cent and the 2/3 limit, so those are not blind. No script of any lane was opened.

## 1. Equations, derived by hand before any run

c = 1, M/2 = 1/(16 pi G), kap = K/K0, e(x) = the law's extra pull at Newtonian pull x, W_Q' = 2e.

- Momentum: p^ij = (2/M) pi^ij/sqrt h = K^ij - K h^ij - (n/2) xi K0 kap^(n-1) eta^2 h^ij; trace p = -2K - (3n/2) xi K0 kap^(n-1) eta^2.
- H = p_T^2 + G(p, eta) - R3 + 2 Lambda + 4 lap eta + 2|D eta|^2 + 4 D eta.D phi - 2 W_Q + 16 pi G (rho_b + e^-eta rho_c),
  G = -(2/3)K^2 - (n-1) xi K0^2 kap^n eta^2 with K = K(p, eta); G_eta = 2 xi K0^2 kap^n eta. **N enters linearly.**
- E_eta: 4 lap N - 4 div(N D(eta + phi)) + N G_eta - 16 pi G N e^-eta rho_c = 0. E_phi: div(N[2 D eta - W_Q' phihat]) = 0. S: p = q(t).
- Keeping S gives chi, the lapse equation:
  lap N - div(N D eta) - N [p_T^2 - G/2 - Lambda + 4 pi G(rho + 3P) + W_Q - x W_Q'/2] = -q'/2.
- chi and E_eta together: the cold part cancels, div(N D phi) = N[4 pi G rho_b + (xi/2) K0^2 kap^n eta + ...] - q'/2.
- Expected chain: H, E_eta, E_phi fix eta, phi, N; {S,S} = 0; S' = chi; chi' fixes S's multiplier. Second class per point: p_N, p_eta, p_phi, H, E_eta, E_phi, S, chi = 8.
  (18 + dust - 6 - 8)/2 = 2 tensors + dust. Without S: 6, so one more mode.
- Mass of eta at fixed p: G_etaeta/4 = (xi/2) K0^2 kap^n [1 - 6 n^2 s/(4 + 3n(n-1) s)], s = xi kap^(n-2) eta^2; positive iff s < 4/(3n(n+1)).
  Beyond it G_eta falls as eta deepens, so the well equation can fold (two solutions or none). This is where T2 or T9 can fail.

## 2. Plan and lines

- **T1.** (a) A lattice count: periodic, fields on a 2D grid with all metric components, generic background solved to satisfy the constraints, two dusts; chi taken
  as the lattice's own bracket {S, H_tot}; rank of the bracket matrix (relative gap 1e-6). (b) Plane waves on a uniform background: degree in the rate s of the determinant.
  Signs: p_T^2 and R3 terms for tensors; the dusts' kinetic form. PASS = 2 tensors + 2 dusts, all right-signed.
- **T2.** Uniform: root of G_eta = 16 pi G e^-eta rho_c, z 0 to 1100, and every k. Wells: spherical, weak field, exact K(p, eta); Newton solve; the baryon mass raised from 0
  to full; the lowest eigenvalue of the linearised operator (l = 0, and l = 1, 2) must stay positive; several starting guesses. Then N from chi: mass term positive, N > 0.
  PASS = one regular solution and no zero mode on the path, all five cases.
- **T9.** In the same wells: growth of baryons and cold in the local plane-wave system, k from 1/r up, against collapse with the full law and no range term, line 1.01;
  positivity = G_etaeta > 0 everywhere in the well (strict; decides the word) and lowest eigenvalue > 0 (loose; printed).
- **Wells.** Galaxy 1e11 Msun: Hernquist, scale 3 kpc (z 0), 1.5 kpc (z 2.5). Cluster 1e14 Msun of baryons: beta model (2/3), core 0.1 R200 cut at R200 of 6.41e14 Msun. Cold = 5.41 times
  baryons, same shape. Variants printed: core 0.05 and 0.2 R200, plus a central galaxy of 5e11 Msun (5 kpc). A word that a variant flips is called FRAGILE.
- **T4.** Two fluids from a = 1e-3, baryons unclumped, flat, Om 0.315, h 0.674, Ob = Om/6.41. Baryons feel Newton of all plus B x Newton of baryons,
  B = k^2/(k^2/W + 4.5 xi (H0/c)^2 E^n). **Web field derived here**: rms Newtonian pull of the linear matter web (sigma8 0.811, ns 0.965, own BBKS-type transfer), baryon share of it, standard growth;
  W averaged over directions, (1/3) e' + (2/3) e/x, at the rms field; the Maxwell average printed beside. Lines: spec.
- xi: alt / canonical 1.44e4 / 1.59e4 (n 6), 1.17e4 / 1.29e4 (n 8), 9.5e3 / 1.05e4 (n 10), from the brief; I recompute the 1.0 Mpc edge at z 0.2 as a check (10 per cent).
- **Known answers first:** GR + S: 2 tensors; GR without S: H commutes with itself; without S here: 3. Law on all mass, range off: 4.76 / 5.40 at z = 2, within 15 per cent
  (own web field). xi = 1e16: 1 to 1e-3. Plane-wave system with the law off: ordinary dust collapse to 1e-3.
- MUTATE: S dropped in T1 and the law fed by all mass in T4; words change; exit 1.

The bare law is used at every field strength; W_Q's filter and inner cut are ignored (they act at small lengths). Expected: T1 PASS 0.85; T2 PASS 0.6 (n = 6 safest); T4 PASS at n = 8 and 10, FAIL at 6;
T9: galaxy PASS, cluster at z = 2.5 near the line for n = 8 to 10.
Termination line: SYN11B; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
