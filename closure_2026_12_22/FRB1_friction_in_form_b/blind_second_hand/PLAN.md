# FRB1 blind second hand: plan

2026-12-22. Committed alone, before any program or number of this folder. Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings canonical (a0 9.3603e-11) and alt (1.1312e-10 m/s^2), never pooled. The charge is cold dark energy, never a particle.

## What was read, and how blind this is

Read: FRB1's FROZEN_CRITERIA.md, FORM_B_SIX_RULES.md, V3_FULL_PICTURE.md (action and weak-field system), CLF1, CLF4, OPR5 with A1, WGH1, SSC1, MBF synthesis and hosted result.
Not read: FRB1's RESULT, DEPARTURES, programs, outputs, cells.
**Not fully blind.** The criteria state the author's hand estimate (charge answers in about 1/(Omega sqrt(x))), and the order that started this work named the lane's three claims, among them "in-step answer -0.1 to 0". No other number of the lane is known to me.

## Equations

Weak-field system, mu_K = 0 (3.5 per Mpc as a check), no screening:
Xi = phi - sigma_t + |grad sigma|^2/2; 4 pi G rho_tau = div( grad Xi/(1+|grad Xi|/a0) ) - mu_K^2 Xi; lap phi = 4 pi G (rho_b + rho_tau); rho_tau conserved with velocity v = -grad sigma; dv/dt = -grad(phi - Xi).
Around a round galaxy at rest (Xi = phi, v = 0, rho_e = the law's halo): q = 4 pi G delta rho_tau, K_r = 1/(1+x)^2, K_t = 1/(1+x),
q = div(K grad xi), lap dphi = q + 4 pi G rho_c, q_tt = 4 pi G div( rho_e grad(dphi - xi) ).
Expected plane-wave result: q = q_static / (1 - omega^2/omega_0^2), omega_0^2 = 4 pi G rho_e (M-1), M between 1+x and (1+x)^2.

## Method (my own)

1. `sh_local.py`: plane waves. omega_0 along and across the pull against Omega = V/r at 0.5, 1, 2 projected half-light radii. In-step ratio at one point: the charge's pull potential at the cluster, principal value over all directions, over its static value, wavelengths from r down to 10 pc. Straight-line friction in closed form.
2. `sh_shells.py`: the whole round galaxy in shells, spherical harmonics l = 1 to Lmax, equatorial orbits. The charge becomes a set of independent oscillators (symmetric eigenproblem). (c) at frequency m Omega with slow switch-on; sums over m not 0, and per m, printed apart. (d) energy given to the charge on circular and elongated orbits (farthest to nearest 3 to 1), cluster switched on over one orbit, orbits 1 to 10.
3. Cold halo with random speeds: Chandrasekhar's formula, density rho_e, isotropic Jeans speeds in the full pull, the same inner cut as the shells.

Galaxies: A 1.2e8 Msun, 1.9 kpc, Sersic 0.61; C 1e7 Msun, 0.7 kpc, Sersic 0.8. Clusters 1e5 and 1e6 Msun (first order: friction goes as mass squared).
The stars of the galaxy are held; only the charge answers. The l = 1 part carries the fall of the whole system, so sums with and without l = 1 are both given.

## Known answers (a failure: no number is used until repaired)

- S1 static limit = the law: plane-wave kernel by sympy against d g_N/d g of g^2/(a0+g) = g_N; shells: static charge answer against a direct solve of the law's linear equation, 1e-6.
- S2 shift test: if the stars are moved by a small step, the static charge moves by the same step (l = 1), 2 per cent.
- S3 clock off (K = 0): omega^2 = -4 pi G rho in a uniform ball region, i.e. free cold matter under Newton, 2 per cent.
- S4 no clock, no self-pull: a cluster passing cold matter at rest on a straight line loses 4 pi G^2 M^2 rho ln(Lambda)/V, checked by the closed form (sympy).
- S5 half the shells, half the time step: 5 per cent.
- Planted error: K_r set equal to K_t (the second-derivative term forgotten). S2 must fail.

## Words I will use for (c)

0.75 or more: the law holds for the moving cluster. 0.25 to 0.75: partly. -0.25 to 0.25: no answer in step. Below -0.25: out of step.

## Expected beforehand

omega_0/Omega 0.2 to 0.6 (0.8). In-step between -0.3 and 0.1 everywhere (0.8). Circular orbit: little steady loss to the charge (0.65), because m Omega lies above every omega_0; elongated orbit: within a factor 3 of the cold halo (0.65).
