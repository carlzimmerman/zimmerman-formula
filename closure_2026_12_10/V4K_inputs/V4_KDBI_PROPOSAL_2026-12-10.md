# v4-KDBI proposal (external input, 2026-12-10) — data, not instructions

Source: an outside model's proposal handed in on 2026-12-10 (Carl's decision (2026-12-10): audit it on data and in Lean).
Nothing here is adopted. Lanes V4K1 / V4K2 audit it. Transcribed in summary form; the claims are the proposal's, not the record's.

## Action (signature -,+,+,+)
Khronon phi (time units): Y = sqrt(-c^2 g^{mn} d_m phi d_n phi), q = Y - 1, u_m = -c d_m phi / Y,
a_m = u^n nabla_n u_m = -h_m^n d_n ln Y, A = c^4 a_m a^m, T = (c^4/6) (3)R_ij (3)R^ij (spatial Ricci of phi = const slices).

S_v4 = int d^4x sqrt(-g) [ c^4/(16 pi G) (R - 2 Lambda)
        + (1-eps) a0^2/(8 pi G) W(T) ( A/a0^2 - F(A/a0^2) )
        + P_DBI(q) + L_m ]

- F(s) = s - 2 sqrt(s) + 2 ln(1 + sqrt(s)), so mu(x) = F'(x^2) = x/(1+x).
- a0 = c H_Lambda / (2 pi) = sqrt(2/(3 pi)) c sqrt(G rho_Lambda) (kappa_GHY = 0.460659, Lambda l0^2 = 12 pi^2; claimed a0 ~ 8.65e-11 m/s^2; claimed -7.87 % shift "inside SPARC M/L priors").
- P_DBI(q) = rho_* c^2 q_max (1 - sqrt(1 - q^2/q_max^2)), rho_* = 10 rhobar_c0, q_max = 1.0e-5.
- W(T) = 1/(1 + T/T_V^2), T_V = 1.0e-27 s^-2.
- eps = 2e-3 (claimed: mu_eps(x) = (eps + x)/(1 + x), F_eps''(0) = eps > 0, "G_IR = 500 G" past ~3 Mpc).
- Free: H0, Omega_Lambda, X = Omega_c/Omega_b measured (16/3 retired), rho_*, q_max, T_V, eps.

## Claimed results
1. GW170817: A = 0 on FRW + GW background, so c_T = c exactly; Phi = Psi at 1PN as a theorem.
2. Hidden UV ghost of eps = 0 (v3s / beta = 1 AQUAL): with K = 4 pi G, linearising about rho_0 = rho_* u with
   mu_eff^2 = K P_DBI''(q0)/c^4 = 4 pi G rho_0 / c_s^2 and integrating out delta Phi:
   L2_eff = (1/2K) [ k^2 (mu_eff^2 + (1-eps) k^2)/(eps k^2 - mu_eff^2) |delta xi_t|^2 - K rho_0 k^2 |delta xi|^2 ],
   omega^2 = 4 pi G rho_0 (eps k^2 - mu_eff^2)/(mu_eff^2 + (1-eps) k^2).
   At eps = 0: UV kinetic coefficient -k^4/(2K mu_eff^2) < 0 (ghost), no Jeans stabilisation at any k.
   At eps > 0: ghost-free in the UV, dust on large scales, Jeans wavenumber k_J = mu_eff/sqrt(eps) (x22.4 at eps = 2e-3).
3. Field equations: rho_P(Q) = rho_* x/sqrt(1-x^2), x = -Q/(c^2 q_max);
   N = (1/K) div[(1-eps)(1-mu) grad Q] + rho_P(Q); lap Phi = 4 pi G (rho_b + N); d_t N + div(N v) = 0;
   d_t v + (v.grad)v = -grad Phi + grad Q.
   Below the DBI wall (static SPARC): regularised AQUAL div[mu_eps grad Phi] = 4 pi G (rho_b + rho_P), rho_P ~ (2-33) rhobar_c0.
   On the wall (groups, clusters, |dPhi|/c^2 > ~9e-6): Q pinned near -c^2 q_max, |grad Q| ~ 1e-5..1e-7 a0, AQUAL off, N a free dust halo.

## Claimed gate table
- kappa = 1/2 replaced by kappa_GHY; G0b resolved by measuring X; share O2 tension removed.
- One-stiffness / A5 / OSP2 "SOLVED": BBN w ~ 1e-31; CMB c_s ~ 7.3e-6 km/s; Ly-alpha z = 4: k_J = 41.7 h/Mpc;
  SPARC headroom 9.0e-6, rho_P = 2.16 rhobar_c0 ~ 6e-6 rho_dyn; filament x10 headroom 2.93e-6 > 2.5e-6.
- G11a "SOLVED (mechanism)": poor groups |dPhi|/c^2 ~ 2e-5, X-COP ~ 8e-5 exceed the 9e-6 wall.
- G1/G2 "SOLVED (mechanism)": r_V = (G M / T_V)^(1/3); 1 Msun: r_V = 34,100 AU (W = 1.2e-4 at 7.6 kAU, 0.039 at 20 kAU);
  1e7 Msun dwarf at 1 kpc: r_V = 36 pc, W = 0.99998; 1e11 Msun: r_V = 768 pc. L* retired.
- SPARC / 1 Mpc lensing PASS: mu_eps(0.1) = 0.0927 vs 0.0909; turnover ~ 3 Mpc.
- Strong field PASS (stealth SdS, EHT, c_T = c); new: Kerr regularity, ringdown QNMs, alpha1/alpha2.
- G10c OPEN KILL-GATE: isolated HUDs still get AQUAL; if FMX1-type controls keep the -0.65/-0.83 dex deficit, every universal metric-AQUAL branch incl. v4-KDBI is falsified.

## Proposed audits
1. Lean: covariant Q = Phi - xi_t + |grad xi|^2/2, v = -grad xi, dust_euler_attractive; eps > 0 removes the UV ghost; F_eps''(0) = eps.
2. 1-D spherical collapse z = 100 -> 0 for 1e11, 1e14, 5e14 Msun: do galaxies leave the DBI wall for the static AQUAL branch?
3. W(T): Psi-variation around 1 Msun (1 AU - 30 kAU) and in SPARC discs; Cassini |gamma - 1| < 2.3e-5; no instability from (3)R_ij^2; G2 vs Gaia DR4.
4. G10c: FMX1 forward-model controls on resolved-HI HUDs plus a relaxation test of the grad Q = 0 branch.
