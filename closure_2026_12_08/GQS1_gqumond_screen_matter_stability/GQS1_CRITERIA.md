# GQS1 frozen criteria: does real pressure or velocity dispersion remove KT40's matter-sector high-k growth for TSS1's soft tidal screen written as generalised QUMOND?

Written 2026-12-08 at about 05:40 UTC (clock read first: 05:37) and committed alone, before any script or number of this
lane. Lane run for the session coordinating TSS1 / SGS1 / TWA1 under Carl's focus of 12-08c (close all gates). Decision
12-08b fixes only the core: the law nu = 1/2 + sqrt(1/4 + 1/y) and a0 = kappa c sqrt(G rho_DE) on two footings
(canonical 9.3603e-11, alt 1.1312e-10 m/s^2, never pooled). kappa = 1/2 and 5.41 FITTED. Form B, rule 6 and P9 stay
adopted. **Information only. Changes no gate word. Adopts nothing.**

## 1. Question

TSS1 / SGS1 A1 found that the soft tidal screen S = 1/(1 + T/T*) (n = 1) meets every G2 data line at T* about 3-4e-26
s^-2. A tide-keyed screen in a relativistic action is a ghost (TWA1). The generalised-QUMOND triangular form (Milgrom
2023, arXiv 2305.01589) has no field ghost, but KT40's theorem (`rebuild_2026_10_22/KT40_mechanism/dynamics/
GENERAL_OBSTRUCTION.md`) gives a pressureless matter-sector growth gamma ~ k c*, c*^2 = 4 pi G rho0 N(n), whenever
f(h) = E(g0, h nn) has a finite limit approached from above. **Does real pressure (fluid) or velocity dispersion
(collisionless) remove that growth in the media where T ~ T*?**

## 2. The energy (frozen)

    E(g, H) = |g|^2 + S(T) W_Q(g),   S(T) = 1/(1 + T/T*)  (n = 1),
    W_Q(g)  = a0^2 Q(x) - |g|^2,     x = |g|^2/a0^2,  Q(0) = 0,  Q'(z) = nu(sqrt z),
    Delta psi = 4 pi G rho,  Delta Phi = (1/2) div E_g - (1/2) d_i d_j E_H,ij   (KT40's field equations).

At S = 1 this is QUMOND with the law. **The key T** is TSS1's Newtonian tide written as a function of the local jet:
T = T_F + T_host with T_F = sqrt((2/3) H:H) and T_host = 9.078628914060305e-30 s^-2 (TSS1's constant). On a point-mass
tide H = (GM/r^3)(I - 3 r r) this is exactly TSS1's 2GM/r^3 + T_host. (Information beside it, not graded: the key
T = max |eigenvalue of H|, equal on Kepler tides.)

Frozen symbol (DERIVATION.md section 1 and 3): delta Phi_hat = [K(n) + N(n) k^2] delta psi_hat with
N(n) = (1/2) E_HH[nn, nn], K(n) = (1/2) E_gg[n, n]; fluid: omega^2 = k^2 (c_s^2 - c*^2) - 4 pi G rho0 K, c*^2 =
4 pi G rho0 N(n). With several responding components i, c*_i^2 = 4 pi G rho_i N(n), and the leading-order instability
line is sum_i c*_i^2 / c_i^2 > 1 (DERIVATION section 5). rho_i is the **responding** density; T and the direction
weight q = (n.H.n)^2 / H:H come from the full local H, whose trace is 4 pi G times the total density.

**Collisionless kinetic criterion (frozen).** At high k the screen term is a k-independent contact potential
delta Phi = -(c*^2 / rho0) delta rho. For a Maxwellian of 1D dispersion sigma along k the linear Vlasov response gives
1 = (c*^2 / sigma^2) [1 + zeta Z(zeta)], zeta = omega / (sqrt 2 k sigma). Growing roots (zeta = i y, y > 0) exist iff
c*^2 > sigma^2 (several species: sum c*_i^2 / sigma_i^2 > 1); the growth rate is sqrt 2 k sigma y with y solving
(c*^2/sigma^2)(1 - sqrt(pi) y erfcx(y)) = 1, which tends to k c* as sigma -> 0. So the kinetic line is the fluid line
with c_s -> sigma (1D, along k), and the rate is computed from that root, not from the fluid formula.

## 3. Rows (each footing separately, never pooled)

- canonical (a0 9.3603e-11): T* = 3.65e-26 and 4.22e-26 s^-2;
- alt (a0 1.1312e-10): T* = 2.98e-26 and 3.16e-26 s^-2.

Constants: G 6.6743e-11, M_sun 1.98892e30 kg, AU 1.495978707e11 m, pc 3.0857e16 m, k_B 1.380649e-23, m_H 1.6735575e-27
kg, local Galactic field g_ext = GCAS = 2.32e-10 m/s^2 (TWR1's), local total density 0.1 M_sun/pc^3.

### (a) N on a general jet, and c*^2 maxima

Derive N(n) on a general jet (g0, H) with sympy (second variation of E along delta H = nn) and print its closed form.
Report **c*^2_max(g0, T) = max over unit n and over symmetric H with trace >= 0 and T_F + T_host = T of
tr(H) N(n)** (the responding density taken equal to the total, the most unstable case), on g0/a0 in {0.1, 0.3, 1, 3,
10} x T/T* in {0.01, 0.1, 0.3, 1, 3, 10, 100}, per row. Information, not part of the word.

### (b) Media where T ~ T* (graded)

- **M1 dense molecular core (fluid).** rho0 = T*/(4 pi G) per row (n_H2 about 1e7 cm^-3); isothermal 10 K, mu = 2.33,
  c_s = sqrt(k_B 10 K / (mu m_H)). Three geometries, each graded: sphere interior H = (4 pi G rho0 / 3) I; filament
  (cylinder) interior H = 2 pi G rho0 diag(1, 1, 0); sheet (slab) interior H = 4 pi G rho0 diag(1, 0, 0). g0 = g_ext
  (the core's own field, under 1e-11, neglected). Size L = 0.1 pc; graded wavenumber k = 10 / L (the longest wave for
  which the frozen-coefficient WKB reading is used); t_ff = sqrt(3 pi / (32 G rho0)); t_sc = L / c_s; age 1 Myr.
- **M2 wide-binary shell at 15 kAU around a 1.5 M_sun pair.** H = Kepler tide of 1.5 M_sun at 15 kAU plus
  (4 pi G 0.1 M_sun/pc^3 / 3) I; g0 = |g_pair| + g_ext (aligned: W_Q grows with g, so this is the worst case). Responding
  components: field stars rho 0.04 M_sun/pc^3, sigma_1D 20 km/s (collisionless); warm ISM n_H 0.2 cm^-3, 7000 K,
  mu 1.3, rho = 1.4 m_H n_H (fluid); cold neutral ISM n_H 30 cm^-3, 80 K, mu 1.3 (fluid); comets bound to the pair
  rho 1e-22 kg/m^3 (a generous upper value), sigma_1D = sqrt(G M / (3 r)) (collisionless). L = r; dynamical time = the
  pair's orbital period at r; age 5 Gyr.
- **M3 the Solar System near the screen's half point.** r_h from 2 G M_sun / r_h^3 + T_host = T* per row; H = Kepler tide
  of 1 M_sun at r_h plus the local density term; g0 = g_sun(r_h) + g_ext. Components: Oort-cloud comets (rho 1e-22 kg/m^3
  upper, sigma_1D = sqrt(G M_sun / (3 r_h))), the local warm cloud (n_H 0.2 cm^-3, 7000 K, mu 1.3), field stars (as M2).
  L = r_h; dynamical time = orbital period at r_h; age 4.6 Gyr.
- **M4 globular-cluster cores (collisionless stars).** Two isotropic Plummer spheres: P-loose M 1e5 M_sun, a 3 pc;
  P-dense M 1e6 M_sun, a 1 pc. Exact Plummer Hessian and density, sigma_1D^2(r) = G M / (6 sqrt(r^2 + a^2)),
  g0 = g_int(r) + 1.0e-10 m/s^2 (a halo cluster's Galactic field, aligned). Read on r/a in 0 to 20 (401 points), n
  radial and tangential (the exact endpoints of q). The cluster's row is its worst radius. k = 10 / a; dynamical time
  a / sigma_1D(0); age 12 Gyr.

**Per medium row:** the combined ratio Xi = sum_i c*_i^2 / c_i^2 (c_i = c_s or sigma_1D), maximised over the frozen
geometries / directions / radii; c* per component; if Xi > 1, the growth time t_g = 1/gamma at the graded k (fluid:
gamma = k sqrt(c*^2 - c_s^2) single-component, the positive eigenvalue of the growth matrix k^2 M with several; kinetic:
the Maxwellian root) and the line t_line = min(age, dynamical time). For M1 also t_g against t_ff and t_sc.

**A medium is UNSTABLE on a footing** if at either of its T* rows Xi > 1 **and** t_g < t_line.

### (c) KT40's MW rows under this screen (by scaling, information)

A = S (nu - 1) g and B_ij = (1/2) W_Q S'(T) dT/dH_ij = (1/2) W_Q S' (2/3) H_ij / T_F. At R 12 kpc, z 0.3 kpc and in
Draco's Plummer core (KT40's dwarf-virial row) T/T* is about 1e-5. Report: |B_GQS| / |B_KT40| at representative jets
(g in 5e-11 to 1.5e-10 m/s^2, T_F in 1e-31 to 1e-29 s^-2; KT40's B = p ell^2 s^(p-1) x R'(z) H at p 9/8, ell 3 kpc),
the scaled B term in d Phi / dz against KT40's Newton + A (601.3 / 640.6 (km/s)^2/kpc), whether the vertical force stays
toward the plane, and the homology scaling of the screen's virial term. "B negligible" means |scaled B term| < 1 % of
Newton + A.

## 4. Words, per footing

- **STABILISED IN EVERY MEDIUM:** no graded medium is UNSTABLE.
- **UNSTABLE IN <list>:** the media (M1-M4, M1 with its failing geometry named) that are UNSTABLE.
- **NOT EVALUABLE:** any control of section 5 fails.

## 5. Controls (any failure: NOT EVALUABLE)

- **KT40:** the generic sympy second-variation code reproduces KT40's explicit jet (a0 = ell = 1, p 9/8, g (1,0,0),
  H diag(-1.99, 1.01, 1.01)): Nrad +0.0153524100137, Ntan -0.0161826587081, Krad 1.34354314758, Ktan 1.41464745151,
  to 1e-9 relative.
- **KX:** this lane's closed-form N equals the sympy second variation on 20 seeded random jets (1e-10 relative) and a
  Richardson finite difference of E(g, H + eps nn) (1e-6 relative).
- **KQ:** the closed-form Q equals the quadrature of nu(sqrt z) to 1e-10 at 8 points; W_Q > 0 there.
- **KK:** the kinetic root: threshold at c* = sigma (no growing root at 0.999 sigma, one at 1.001 sigma); cold limit
  gamma / (k c*) -> 1 within 1e-3 at sigma = 1e-3 c*.
- **KP (planted convex screen):** S_lin = 1 - T/(100 T*) (linear in the convex T, so f'' <= 0 on every line): max N <= 0
  on the (a) grid and no medium reads UNSTABLE.
- **MUTATE:** W_Q -> -W_Q (the screen adds energy). Must change at least one medium-geometry verdict (Xi > 1 vs < 1) on
  each footing. Separate output file.
- **KR:** nice, one thread, under 1 GB, seconds.
- **Lean:** a certificate over the integer-rounded medium rows proves each footing's word; a mutant with one row's
  verdict flipped must fail (exit 1).

## 6. By-hand expectation (may be wrong)

On a rank-one jet (q = 1) the bracket is positive at every T, so N > 0 there: the theorem bites. For q <= 1/2 and
T < T* the S' T'' term (the key's convexity) wins and N < 0 (stabilising). Magnitude: c*^2 ~ tr(H) (2/3) W_Q /
(T*^2 (1 + tau)^3) x (geometry factor), W_Q ~ 2 a0 g for g > a0. So c* ~ sqrt(W_Q/T*) / few **only where the responding
density itself is ~ T*/(4 pi G)**. Carl's lead's guess (c* ~ sqrt(W_Q/T*) ~ 0.5 km/s at 15 kAU) uses that density; at
15 kAU the responding media are 1e-3 to 1e-8 of it, so I expect c* of order 0.01-10 m/s there, far below 20 km/s
(stars), 0.7-7 km/s (gas) and about 0.2 km/s (comets): STABLE in M2, M3. GCs: 4 pi G rho ~ T* near a few-pc radius but
sigma ~ 3-10 km/s against c* ~ 0.1-0.3 km/s: STABLE. Dense cores: sphere and filament N < 0 at tau < 1; the sheet
(q = 1, tau 0.82) gives c* ~ 0.3-0.4 km/s against c_s 0.19 km/s, growth time at kL = 10 of a few 1e4 yr against
t_ff ~ 0.3 Myr. **Guess: UNSTABLE IN M1 (sheet) on both footings**, every other medium stabilised. MW rows: B_GQS
~ 1e-4 of KT40's B, so the vertical force stays toward the plane and the dwarf virial stays positive.

## 7. Limits stated before the result

Linear, frozen-coefficient, leading order in k (WKB, kL >= 10); local nonrelativistic field equations; T is a scalar
of H only (the screen's choice, TSS1's on Kepler tides). Magnetic support, turbulence and non-Maxwellian distributions
not included (magnetic pressure does not act along B). The media parameters are frozen representative values, not
fits. The triangular form's own consistency (TWA1's ghost) is not re-examined. Not blind: TSS1, SGS1 and KT40 known.

## 8. Order

This file alone. Then `gqs1.py` (one process: controls, (a), (b), (c), grade), `gqs1.py --mutate`, the Lean
certificate and mutant, RESULT.md, push.
