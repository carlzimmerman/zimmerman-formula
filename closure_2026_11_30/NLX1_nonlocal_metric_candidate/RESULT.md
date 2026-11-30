# NLX1: Neon's purely metric nonlocal candidate ("Exit B") is DEAD AT T0 on both footings

Written by Claude (Opus) on a proposal from Gemini's Neon; not Neon's work.

Cold dark energy is a gravitating field component, never a particle. Footings never pooled. kappa = 1/2 and 5.41
FITTED. Adopts nothing.

## Words

| gate | canonical | alt |
|---|---|---|
| **T0** background psi_bar in a galaxy today | **BACKGROUND KILLS THE LAW** | **BACKGROUND KILLS THE LAW** |
| **T1** Neon's static-limit claims | **FALSE** (a)-(d); the KA1 identity itself holds | **FALSE** |
| **T2** Phi = Psi under the projector (W3) | **PASSES** (3.7e-7 at 310 kpc, line 6.5e-5) | **PASSES** (4.1e-7) |
| **T3** still wells at z = 1100 (W1), report-level | **FAILS** | **FAILS** |
| **T4** planets / Cassini with x_* (static limit) | **PASSES** (window exists) | **PASSES** |
| **T5** localising Box_ret^-1 (W2), report-level | **FAILS** (ghost) | **FAILS** (ghost) |
| **lane** | **DEAD AT T0** | **DEAD AT T0** |

- Criteria: CRITERIA.md, sha256 87ac4b98...a606, frozen 2026-11-30T02:42:17Z, committed alone (4377fc056c) before any
  script or number.
- Script: nlx1.py, one process, nice 10, 4.5 s wall, 0.1 GB peak footprint.
- Outputs: nlx1.json / nlx1.out. Twins: nlx1_MT0 to nlx1_MT4 (.json / .out).
- Lean: NLX1.lean (11 theorems) exits 0. NLX1_MUTATE.lean exits 1, with an error in each of its 7 theorems.

## What this lane adds to FA3

FA3 closed three memory candidates. Two of them, I1 (a retarded kernel acting on the law's phantom along the khronon
flow) and I3 (an a0 memory), sit on the khronon action. The third, I4, is a conserved history charge. All three fail the
web row W1.

NLX1 is a different class:
- It is purely metric and has no khronon.
- Its memory is of the curvature R - 4 Lambda, not of the phantom.

That structure brings a failure FA3 could not see. The cosmological part of the memory, psi_bar, is not small in a
galaxy today, and through X_NL it enters exactly the quantity that is supposed to read the galaxy's own field.

## T0: the background part of psi (graded on the QX15 background)

**Derivation.** On FRW, with radiation traceless,

    R_m = 8 pi G rho_m / c^2
    Box psi = -(1/(c^2 a^3)) d/dt (a^3 psi_dot)

so a^3 psi_bar_dot = -8 pi G rho_m0 t exactly under the retarded condition. Today:

    psi_bar_dot(t0) = -3 H0^2 Omega_m t0

In a galaxy at rest in the cosmic frame, X_NL = 4 g^2/c^4 - psi_bar_dot^2/c^2. It changes sign at

    g_* = c |psi_bar_dot| / 2 = (3/2) Omega_m (H0 t0) c H0

Below g_* the stated x is 0. There nu(0) is **infinite**, and Neon's cutoff exp(-(x/x_*)^p) equals 1 at x = 0, so it
does not help. The law is not switched off; rho_NL is undefined. Above g_*, x = (g/a0) sqrt(1 - (g_*/g)^2) is below
the law's value.

| | canonical | alt |
|---|---|---|
| Omega_m (QX15 main) | 0.31537 | 0.31540 |
| H0 t0 (closed form = ODE) | 0.95029 | 0.95026 |
| psi_bar_dot(t0) / H0 | -0.89908 (ODE rel 2.6e-13) | -0.89914 |
| **g_* / a0** | **3.1453** | **2.6025** |
| lead's rough c H0 / (2 a0) | 3.4983 | 2.8944 |
| x / (g/a0) at g = 10 / 3 / 1 / 0.1 a0 | 0.949 / 0 / 0 / 0 | 0.966 / 0.497 / 0 / 0 |

g_* = 2.944e-10 m/s^2 on both footings; it does not depend on a0.

The lead's number is confirmed to within the factor 3 Omega_m H0 t0 = 0.899. The lead's "the law switches off" is
corrected to "nu is infinite".

**Sign-change radius** (point masses; beyond it X_NL < 0):

| log M_b | r_M can. | r (law) can. | r (Newton) can. | r_M alt | r (law) alt | r (Newton) alt |
|---|---|---|---|---|---|---|
| 9.4 | 1.93 kpc | **1.25** | 1.09 | 1.76 | **1.28** | 1.09 |
| 10.45 | 6.48 | **4.19** | 3.65 | 5.89 | **4.30** | 3.65 |
| 10.8 | 9.69 | **6.27** | 5.47 | 8.82 | **6.43** | 5.47 |
| 11.5 | 21.70 | **14.05** | 12.24 | 19.74 | **14.40** | 12.24 |

Every flat outer rotation curve lies beyond these radii. The Milky Way's field at the Sun, (233 km/s)^2 / 8.2 kpc, is
2.29 / 1.90 a0, below g_*: the Sun itself sits where the stated x is 0.

**Reported background B** (baryons + Lambda only, the candidate's own content if rho_NL supplies no cold component on
FRW): g_*/a0 = 0.770 / 0.637, and the sign-change radii are 3.3-37.5 kpc (canonical) and 3.5-39.7 kpc (alt). x/(g/a0)
is 0.638 / 0.771 at g = a0. This is still a kill under the same line.

**Escape checks (as frozen).**
1. X_NL is built with g^{mn}, so no choice of u or tau_H enters it.
2. The homogeneous solutions of Box psi = 0 on FRW are A + B int dt/a^3. The retarded condition sets B = 0. The B that
   zeroes psi_dot today zeroes it only at t0 and diverges as a^-3 early on. That is a final-time condition, not a
   retarded one.
3. A galaxy's own static source adds only a static psi at the order kept.

Nothing in the stated equation removes psi_bar_dot. The reading R_h (X built with h^{mn} from tau_H's normal) removes it
by construction. That is a change to the equation, reported below and not graded.

## T1: Neon's static-limit claims are FALSE as stated

- **KA1 PASSES.** (1 + nu(y_N)) y_N satisfies y^2/(1+y) = y_N exactly (sympy residual 0; Lean law_identity).
- sympy gives the linearised R = (2/c^2)(2 lap Psi - lap Phi) exactly, and G_xy = d_x d_y (Psi - Phi)/c^2.
- The trace of the stated field equation includes [T^NL]^T, whose trace is -rho_NL c^2 at linear order (see T2). So
  R_m = 8 pi G (rho_b + rho_NL)/c^2, lap psi = (2/c^2) lap Phi_total, and **psi = 2 Phi_total/c^2, not 2 Phi_N/c^2**.
  The two agree only where rho_NL << rho_b, which is outside the law's regime.
- So claims (b) and (c) read the total field g, not g_N, and claim (d) fails. The spherical stated law is
  y (1 - nu(y)) = y_N. It has no solution below y = 1/2 (Lean stated_law_negative), so g -> a0/2 as g_N -> 0 and
  v^2 = a0 r/2 keeps rising.

| y_N | stated y | law y | dex |
|---|---|---|---|
| 0.001 | 0.5015 | 0.0321 | +1.193 |
| 0.01 | 0.5149 | 0.1051 | +0.690 |
| 0.1 | 0.6422 | 0.3702 | +0.239 |
| 1 | 1.7071 | 1.6180 | +0.023 |
| 10 | 10.922 | 10.916 | +0.0002 |

- The nu that would restore the law, given that psi measures the total field, is nu_A(y) = 1/(1+y): the AQUAL side
  rather than the QUMOND side. It is exact (sympy residual 0; Lean restore_nu). This is reported, not adopted. It does
  not touch T0.
- On alt, x = g/a0_alt needs Lambda in x replaced by 32 pi a0_alt^2/c^4 = 3 H0^2/c^2. That is a normalisation choice,
  disclosed in the criteria.

## T2: Phi = Psi holds to order v^2/c^2 (PASSES)

- **Linear order.** A static rho_NL u u is already conserved (d_0 T^00 = 0, T^0i = T^ij = 0). The transverse projector is
  then the identity: no spatial stress, and Phi = Psi.
- **Next order.** Static observers accelerate, so nabla_m T^mn = rho_NL grad^n Phi. The projector adds S = grad chi with
  lap chi = -P/2, where P(r) = int_r^inf rho_NL g dr is the hydrostatic pressure. Then T^T_ij = -2 d_i d_j chi, with an
  isotropic part P/3 and an anisotropic part that gives Psi - Phi = -16 pi G chi / c^2.
- **KA2 PASSES.** The isothermal P = v^4/(8 pi G r^2) is reproduced to 4.8e-9. The closed form of the slip is
  M_lens/M_dyn - 1 = v^2/(2 c^2) (Lean isothermal_slip).

M_lens/M_dyn - 1 on the law's halo of a point mass:

| log M_b | r | canonical | alt |
|---|---|---|---|
| 10.45 | 30 / 100 / 310 kpc | +1.15e-7 / +1.11e-7 / **+1.07e-7** | +1.27e-7 / +1.21e-7 / **+1.17e-7** |
| 11.5 | 30 / 100 / 310 kpc | +3.66e-7 / +3.86e-7 / **+3.71e-7** | +4.08e-7 / +4.24e-7 / **+4.07e-7** |

The line is 6.5e-5 at 310 kpc (v3s, V3W W3), so the slip passes it by a factor of about 170. The KiDS isolated
A = 1.129 +- 0.206 / 1.035 +- 0.187 cannot see it.

Neon's W3 is real but harmless. This holds conditionally on the static field, that is, with psi_bar_dot set to 0 as Neon
does.

## T3: no still wells at z = 1100 (FAILS)

1. **On FRW, D_a psi_bar = 0, so rho_NL = 0.** The background carries no cold component at all. The expansion is that
   of baryons + radiation + Lambda, not the QX15 background with omega_d. This holds for any reading.
2. **Stated equation.** At z = 1100, g_*/a0 = 1.11e5 / 9.21e4, against perturbation fields dg/a0 = 11-206 / 9-171 for
   k = 0.01-0.2 per Mpc. These dg values are upper values: the super-horizon potential (2/3) sqrt(A_s), with QX15's A_s.
   So X_NL < 0 for every mode, x = 0 and rho_NL is undefined.
3. **Reading R_h.** nu = 0.085-0.0048 (canonical) and 0.101-0.0058 (alt). rho_NL = (1/4 pi G) div(nu grad Phi) is an
   instantaneous functional of the potential, so it oscillates with the baryon-photon fluid at a fraction of order nu of
   the fluid's own perturbation. It does not supply 5.41 x baryons held still.

## T4: Solar System and wide binaries

- **Planets / Cassini, static limit.** The anomalous acceleration is nu_cut(x) g_N, which is about a0 without a cutoff
  (MT4 below fails every line). The x_* window has its lower end from galaxies (0.01 dex on y in [0.01, 1e3]) and its
  upper end from the tightest planet line (Saturn), with Cassini's a_anom/r bound beside it:

  | p | canonical | alt |
  |---|---|---|
  | 1 | [31.6, 7.27e4] | [31.6, 5.89e4] |
  | 2 | [26.3, 2.24e5] | [26.3, 1.84e5] |
  | 4 | [30.5, 3.93e5] | [30.5, 3.24e5] |

  Under the stated equation, g_* changes x at the planets negligibly.
- **New constants:** x_* and p (Neon's), with no prediction for either.
- **Wide binaries, stated equation.** Around a solar mass in the Galaxy's field, x = 0 (nu infinite) beyond 8.62 kau in
  every direction, and beyond 3.41 kau where the Sun's field opposes the Galaxy's. The same holds on both footings,
  since g_* does not depend on a0. The stated candidate makes no finite prediction for Gaia DR4 wide binaries
  past a few kau.
- **Wide binaries, static limit / R_h.** It is QUMOND with the external-field effect built in (x reads the total field).
  The 1-D aligned / anti-aligned boost g/g_N is:

  | s | canonical | alt |
  |---|---|---|
  | 3 kau | 1.030 / 1.222 | 1.040 / 1.257 |
  | 10 kau | 1.083 / 1.134 | 1.110 / 1.179 |
  | 30 kau | 1.099 / 1.104 | 1.132 / 1.139 |

  That is a 3-26 % non-Newtonian boost. The record's v3s statement is that the stiffness screens wide binaries
  (Newtonian). The two differ in kind. No sealed DR4 file was read or touched, and this is not a registered prediction.

## T5: localising Box^-1 gives a ghost (FAILS)

- L = xi (Box psi - R_m) gives -d xi . d psi, with kinetic matrix [[0, -1/2], [-1/2, 0]] and eigenvalues -1/2, +1/2:
  one ghost (Lean ghost_indefinite, ghost_det). tau_H adds a second such pair.
- The stated equations follow from no action as written: the projector is put in by hand, as in Maggiore's RT model,
  and nu(max(X, 0)) is non-analytic.
- With retarded conditions the nonlocal form has no free data for the extra mode. The ghost belongs to the localised
  action, not to a classical runaway of the stated equations.

## Known answers

| | result | line |
|---|---|---|
| KA0 de Sitter | psi = 0 (R_m = 0) | exact |
| KA0 radiation only | psi_dot = 0 from the ODE | exact |
| KA0 EdS | psi_dot = -2H, max relative error 2.7e-13 | 1e-6 |
| KA0 ODE vs closed form psi_bar_dot(t0) | 2.6e-13 / 2.6e-13 | |
| KA1 law identity | residual 0 | exact |
| KA2 isothermal P | 4.8e-9 | 1e-8 |
| sympy R_lin | residual 0 | exact |

## Twins (all bite)

| twin | result |
|---|---|
| MT0 drop psi_bar_dot | T0 prints BACKGROUND HARMLESS, and the lane word moves to FAILS AT T1 |
| MT1 nu -> 1 + nu | KA1 FAIL (residual nonzero) |
| MT2 drop the rho_NL grad Phi force | slip exactly 0 (main 3.7e-7) |
| MT3 planted still rho_NL = 5.41 rho_b | T3 prints PASSES |
| MT4 no cutoff | every planet line FAILS (a_anom = a0 against 1e-15) and Cassini fails |
| Lean MUTATE | 7 of 7 wrong copies fail; exit 1 |

## Said plainly

The candidate's memory of curvature does not stay in cosmology.

In the matter era R - 4 Lambda is not zero, so psi_bar grows. Today its time derivative is about 0.9 H0, and it enters
X_NL with a minus sign. In every galaxy the stated X_NL is negative wherever the field is below about 3 a0 (2.6 a0 on
alt). That is 1-14 kpc for the cells, the whole regime the law is for. There nu(0) is infinite, so the law is not
switched off; it is undefined.

Even with that term removed by hand, the static limit is not what was claimed. psi tracks the total potential, so the
QUMOND nu gives a different law, with a floor g -> a0/2. The AQUAL-side nu = 1/(1+y) would give the law exactly.

Phi = Psi survives to order v^2/c^2, and a Solar System window for x_* exists. On FRW the candidate supplies no cold
component (rho_NL = 0), and its localisation carries a ghost.

## Limits

- Everything is in the static weak field around point masses plus the homogeneous background and a linear-perturbation
  argument. There is no Boltzmann run and no disc geometry.
- X_NL is a scalar, so the frame does not matter. A peculiar velocity v only adds a cross term between the galaxy's
  static psi and psi_bar, of order 2 (v/c)(2 g/c^2)(psi_bar_dot/c), a fraction of order v/c of the terms kept.
- T2 uses Neon's claimed static field (law halo) for rho_NL and g. Under the stated self-consistent law the halo is
  different (T1), but the slip still scales as v^2/c^2.
- The T3 perturbation amplitudes are upper values. The FAIL does not rest on them: it rests on rho_NL = 0 on FRW and on
  rho_NL being instantaneous in the potential.
- The wide-binary boosts are a 1-D aligned / anti-aligned estimate with round values for the Galaxy's field (stated in
  the criteria). They are not a direction-averaged QUMOND solve.

## Files

CRITERIA.md, CRITERIA_SHA256.txt, nlx1.py, nlx1.json, nlx1.out, nlx1_MT0..MT4.json/.out, run_main_time.txt,
NLX1.lean, NLX1_MUTATE.lean, compile.txt, compile_MUTATE.txt, run_commands.txt, AMENDMENTS.md.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing.
