# NEON04 criteria: a dust stiffness keyed on the relative speed of the clock and the law's frame (frozen 2026-11-29, before any number of this lane)

Written by Claude (Opus 5.5), acting on an idea proposed by Gemini's model "Neon"; not Neon's own work. The lane adds a
new constant, alpha (with the switch's shape: a function G and at least one more number), to AEK1's branch. Cold dark
energy is a gravitating field component, never a particle. Footings canonical a0 = 9.3603e-11 / alt 1.1312e-10 m/s^2,
side by side, never pooled. kappa = 1/2 and 5.41 FITTED. Adopts nothing. Not blind.

## What I had seen when writing this

`neon_push/01_THEORY.md`, `03_THE_OPEN_PUZZLE.md`, `02_RULED_OUT.md` (2.1-2.8), `work/README.md`, NEON01 (all files);
AEK1 RESULT, FROZEN_CRITERIA, AMENDMENTS and the three scripts, and the per-cell rows of `aek1_numbers.json` (s_gal per
cell: min 184.5 / 201.6 km/s; s_web 308.6 km/s; I(z 0.25, m 2) = 0.3653); FLH1 RESULT; SKV1 RESULT; TDK1 RESULT and the
head of `tdk1_numbers.py` (its EH power spectrum and sigma8 0.8449 / 0.8448); SLR1 REQUIREMENTS; the structure of
`out1_numbers.json` and `mdf1_numbers.json`, and OUT1's v_k 163-577 / 171-605 km/s (z 0). No script of this lane has run.

Hand work done before writing, by hand only (to be checked by the scripts, not assumed):
- D1 (below) at C = 2: the frame falls in the Newtonian potential of matter, the dust in the full potential, so their
  relative velocity is the velocity the phantom gives the dust.
- Hand estimates: web relative speed in that limit 50-110 km/s; the full linear peculiar speed (frame left in the
  cosmic frame) about 300-350 km/s rms today, about 250 at z 2.5; galaxy 163-606 km/s. If so the window is open in the
  derived limit with a switch log-slope m of about 5, and closed in the other limit.
- Dust-alone principal symbol for a power-law switch: hyperbolic for alpha > 0; for alpha < 0 the transverse sound speed
  squared is c_s^2 (1 - beta^2 m), negative for beta = c_s / V > m^-1/2.
- The disformal form shifts the clock's zero point by about half its key epsilon (defined in Part D).
- A settled (hydrostatic) cold part at rest in a standing frame has gamma_rel = 1 exactly.

## The construct (fixed here)

AEK1's C_u+ (FLH1's C_u plus Einstein-aether terms on the law's frame u; c13 = 0, c14 = 0, c123 c^2 = s^2, c1 free),
with the clock's dust term replaced by Neon's form

    L_dust = (mu_K^2 / 2K) (Q - 1)^2 f(x),   f(x) = 1 - alpha G(x),   x = gamma_rel - 1,   gamma_rel = -g_mn u^m n^n

In the Newtonian reduction: x = |v_d - v_u|^2 / (2 c^2), where v_d = grad theta is the clock's (dust's) flow velocity and
v_u the frame's tilt. The Lagrangian of the dust is p(h, x) = (c^4 mu_K^2 / 8 pi G) h^2 f(x) with h = Q - 1. Then
rho = c^2 mu_K^2 h f / (4 pi G), c_s^2 = c^2 h and the Jeans wavenumber is mu_eff = mu_K sqrt(f) at any density (FLH1 L1
carried). The switch is described by its log-slopes L1 = d ln f / d ln x and L2 = x^2 f'' / f.

**The minimal switch.** The stiffness must fall by R_mu = (198 / mu_gal)^2 in mu^2 between the web's key value x_web and
the galaxy's x_gal: R_mu = 39204 (canonical, mu_gal = 1.00 per Mpc) and 66988 (alt, 0.765), as the brief asks. A power
law f proportional to x^-m between them has the smallest largest slope any shape can have:
m = ln R_mu / ln(x_gal,min / x_web,max), L1 = -m, L2 = m (m + 1) (alpha > 0). The other sign of alpha at the same
strength: L1 = +m, L2 = m (m - 1). The forest line 17.0 per Mpc (FLH1) gives R_mu,F = 289 / 494 and m_F, reported only.

## Part D1 (sympy lemma): how AEK1's frame moves on the linear web

Linearise AEK1's 1D reduced Lagrangian (aek1_derive.py A1) with the law's term at small a (J = C_law a^2 / 16 pi G,
C = c14 + C_law). Claim: Poisson gives grad Phi = grad Phi_N + (C/2) a, so a (1 - C/2) = v_u,t + grad Phi_N, and at
C = 2 (c14 = 0, a -> 0, q < 1/2 on the web) the frame obeys v_u,t = -grad Phi_N exactly, while the dust obeys
v_d,t = -grad Phi = -grad Phi_N - a. So (v_u - v_d),t = a, the phantom's acceleration; a relative velocity set at early
times decays as 1/a (Hubble drag). If D1 holds, the derived limit L1 governs part A; the limit L2 (frame left in the
cosmic frame, v_rel = full dust peculiar velocity) is reported. If D1 fails, both limits are graded and the window is
CLOSED only if both close (one closing, one not: NO VERDICT for part A).

## Part A: the window (both footings)

Inputs: MDF1's 24 cells (`closure_2026_11_22/MDF1_mass_defect_payment/mdf1_numbers.json`: footing, z 0 / 0.3, k 2 / 3,
log M_b 9.4 / 10.45 / 11.5, x_k, x_ta); baryons a Plummer sphere of scale 0.3 r_M; the law g = [g_N + sqrt(g_N^2 +
4 g_N a0)]/2. Cosmology: QX15 main fit per footing (`closure_2026_11_06/QX15_cmb_primary_likelihood/qx15.json`: h,
omega_b, omega_d, ln 1e10 A_s, n_s), flat, Omega_r h^2 = 4.18e-5, the Eisenstein-Hu no-wiggle transfer function as TDK1.
SI constants as OUT1 / NEON01. Frame speed per cell s_gal from `aek1_numbers.json` (read only).

Key values, each x = gamma - 1 = 1/sqrt(1 - v^2/c^2) - 1 at a stated relative speed v:
- **FRW, z 3400 and BBN.** On the background, x = 0 exactly (both frames are the cosmic frame). Perturbative bound:
  the rms dust speed of radiation-era modes, v = c Phi_p U, Phi_p = (10 / (15 + 4 x 0.405)) sqrt(A_s), U from the
  radiation-era equation theta' + theta / tau = k^2 Phi (Newtonian gauge), integrated over ln(k tau). In L1 the early
  relative speed is the phantom's and smaller still; the L2 bound is quoted for both.
- **Web.** Linear velocity spectrum Delta_v^2(k, z) = (100 f E / ((1 + z) k_h))^2 Delta^2(k_h, z) (km/s)^2, k_h in h/Mpc,
  integrated over 1e-4 <= k_h <= k_max: forest z 2 and z 3 with k_max = 2 pi / 0.42; today (z 0) with k_max = 1.
  - L1 (derived): v_rel^2 = int Delta_v^2 min(R_v, 1)^2 d ln k, with R_v = v_rel / v_N from AEK1's A4 equation,
    R_v = (s k_h / 100)^2 [int_0^a J(a') / (a'^2 E(a')) da'] / (2 f a^2 E D), J(a) = int_0^a a' D'(a') da'. Governing
    s = the smallest s_gal of the footing (184.5 / 201.6 km/s, most favourable to the key); reported at s = 308.6 and
    per cell. Uncapped R_v reported.
  - L2: v_rel = the full dust peculiar velocity, rms of the same spectrum.
  - The graded web value is the median speed of an isotropic Gaussian field, 0.8880 x the 3D rms (50 % of the volume
    has a key at least this large).
- **Galaxy.** x_gal(cell) at v_k = sqrt(2 int_{R_k}^{R_ta} g dr), the clock's infall speed through the standing frame
  at R_k (the smallest it has inside R_k on first infall).

**Lines.** x_web,max = the largest of the three web regimes' median key values in the governing limit;
x_gal,min = the smallest over the footing's 12 cells.
- **KEY WINDOW CLOSED** if x_web,max >= x_gal,min (window lemma, TDK1: a nonincreasing f that is soft in every cell is
  then soft over at least half the web volume). The count of cells with x_gal <= x_web,max is reported.
- Window OPEN otherwise; then r_x = x_gal,min / x_web,max and the minimal slope m are printed.
- Reported beside: the early bound against x_gal,min; L2 numbers; s = 308.6 numbers; forest-line m_F.

## Part B: health (both footings, both signs of alpha)

Quadratic action in Fourier space for the dust potential phi, the frame tilt w (three components) and the Newtonian
potential (eliminated; its coefficient has no time derivative), around a homogeneous background in the frame's rest
frame: the frame standing with acceleration a_bg = g_law(R_k) along the stream, the dust streaming at V. The law's P is
integrated out with gamma_L kept: C-matrix = [diag(1/C_L, 1/C_T, 1/C_T) + (Lstar^2 / 4) k k^T]^-1, C_L = 2 t^2,
C_T = 2 t, t = a0 / (a0 + a_bg), Lstar = 21.7 / 22.9 pc (OUT1, AEK1). Frame gradients (1/16 pi G) [s^2 |k.w|^2 +
c1 c^2 (k^2 |w|^2 - |k.w|^2)]. Dust terms, from p(h, x) to second order (to be checked in sympy):

    (rho/2c_s^2) (D_t phi + Phi)^2 - (rho/2) |grad phi|^2 + (rho c_s^2 L1 / 2V^2) |grad phi - w|^2
    - (2 rho L1 / V^2) (D_t phi + Phi) V.(grad phi - w) + (rho c_s^2 L2 / V^4) (V.(grad phi - w))^2

The term linear in w, -(rho c_s^2 L1 / V) w_par, is a drag on the frame (the background is not static); it is dropped
from the quadratic analysis and its size reported as drag time over transit time.

Operating point per cell (the soft end of the minimal switch): V = v_k; mu_eff = mu_gal (1.00 / 0.765 per Mpc);
c_s^2 = 4 pi G rho_d / mu_eff^2; two densities, rho_hi = F rho_law(R_k) with F = 0.345 / 0.215 (FLH1's keep-out line,
used here as a local density ratio) and rho_lo = the mean cold density at the cell's z; s = s_gal(cell); c1 c^2 in
{s^2, 2 c^2}; m from part A (governing); if part A is CLOSED, m = 10 nominal (reported only). Grid: k R_k from 1 to 1e5
(241 log points) and the angle between k and V from 0 to 180 degrees (61 points); UV checks at k R_k = 1e6 and 1e7.

Lines (each per footing; "any" = any cell, either density):
- **HEALTH FAILS (ghost)**: the kinetic matrix (coefficient of omega^2, gravity eliminated) has a negative eigenvalue
  at any grid k, any angle, either c1.
- **HEALTH FAILS (gradient)**: the UV roots are complex: Im omega / (k V) > 1e-6 at k R_k = 1e6 and 1e7 with the two
  values within 10 % of each other (growth proportional to k), at any angle, either c1.
- **HEALTH FAILS (two-stream)**: N_tr >= 1, with N_tr = (max over k and angle of Im omega) x R_k / v_k, taking for each
  cell the smaller of the two c1 values (favourable to the key).
- **HEALTH PASSES** if none of these, and N_tr < 0.1 in every cell at both densities. Otherwise NO VERDICT.
- The graded sign is alpha > 0 (f falling with the key) when part A is open; alpha < 0 is reported. A key-off control
  (L1 = L2 = 0, same operating point) is reported, so that a failure can be assigned to the key or to AEK1's frame.

## Part D: Neon's disformal alternative (reported beside the lane word)

(beta_D / 2K) (g~^mn d_m tau d_n tau + 1)^2 with g~^mn = g^mn + B u^m u^n gives (beta_D / 2K) (1 - Q^2 Lambda)^2,
Lambda = 1 - B gamma_rel^2. With Q = Q_0 (1 + h), Q_0^2 = 1 / (1 - B): the zero point moves to h_eq(eps) with
eps = B (gamma^2 - 1) / (1 - B), and the stiffness at the moved zero point is S(eps) times the FRW one (sympy). B is
set so that S = 1 / R_mu at x_gal,min.
- **DISFORMAL FAILS AT ITS ZERO POINT** if Z = h_eq(eps_web) / h_c >= 1 in any web regime, h_c = 4 pi G rho_c(z) /
  (mu^2 c^2) the cold component's own offset at the mean cold density with mu = 198 per Mpc (largest h_c allowed).
- **DISFORMAL BAND TOO NARROW** if the speeds with S <= 1 / R_mu span a ratio below v_k,max / v_k,min of the cells.

## Lemma S1 (exact, reported beside the lane word)

In a static region where the frame stands and the cold part is hydrostatic (n = u along the Killing vector),
gamma_rel = 1 identically, so f = f(0), the FRW stiffness. **NO SETTLED KEEP-OUT** is printed if sympy confirms it:
FLH1's keep-out caps are for hydrostatic cold mass, so a relative-speed key can only act on cold dust that keeps moving.

## Lane word (per footing)

**KEY WINDOW CLOSED** if part A is closed; else **HEALTH FAILS (<modes>)** if part B fails for the graded sign; else
**CANDIDATE SURVIVES BOTH CHECKS** (a candidate, not a result) if part B passes; else **NO VERDICT**. Both parts' words
are printed whatever the lane word.

## Known answers

- KA1 (sympy): alpha = 0, V = 0, no frame: omega^2 = c_s^2 k^2 - 4 pi G rho, so the Jeans wavenumber is mu_eff (FLH1 L1).
- KA2 (sympy): no dust: the frame's spin-0 kinetic coefficient 2C/(2 - C) and c_S^2 = s^2 (1 - C/2)/C (AEK1 A2).
- KA3 (sympy): the second-order expansion of p(h, x) equals the five dust terms above (residual 0).
- KA4: AEK1's I(z 0.25, m 2) = 0.3653 and s_web = 308.6 km/s to 0.5 %; R_v / (p/g_N) -> 0.6 in the matter era to 1 %.
- KA5: v_k against OUT1's v_k_kms at z 0, 1e-3 relative.
- KA6: sigma8 = 0.8449 / 0.8448 (TDK1) to 0.2 %.
- KA7 (numeric scan code): key off, frame dropped: roots omega = k_x V +- sqrt(c_s^2 k^2 - 4 pi G rho) to 1e-6; key off,
  dust density 1e-12 of rho_lo: the frame's spin-0 root equals AEK1's c_S at C_par(k) to 1e-6.

## Wrong twins (separately named outputs; each must flip its part's word)

- MT1a: web relative speeds x 10: part A must read KEY WINDOW CLOSED.
- MT1b: web relative speeds x 0.01: part A must read OPEN.
- MT2: the dust's kinetic coefficient rho / 2c_s^2 with its sign flipped: part B must read HEALTH FAILS (ghost).

## Priors (before numbers)

Part A in the derived limit: OPEN 65 %, CLOSED 25 %, NO VERDICT 10 %; the L2 limit reads closed 85 %. Part B, alpha > 0:
two-stream 55 %, gradient 10 %, ghost 5 %, PASSES 15 %, NO VERDICT 15 %; alpha < 0: gradient 70 %. Lane: HEALTH FAILS
55 %, KEY WINDOW CLOSED 25 %, CANDIDATE 10 %, NO VERDICT 10 %. Disformal zero point fails 95 %.

## Compute

One process at a time, nice 19, sympy and numpy / scipy, minutes, under 1 GB. Nothing downloaded. Any change after this
file goes in AMENDMENTS.md, marked POST HOC if made after a number was seen.
