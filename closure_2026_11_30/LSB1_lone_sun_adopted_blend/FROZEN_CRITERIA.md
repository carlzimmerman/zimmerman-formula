# LSB1 FROZEN CRITERIA: the lone Sun under the ADOPTED Pi^6 blend (2026-11-30)

Frozen before any script or number of this lane. Adopts nothing. kappa = 1/2 and 5.41 FITTED. Footings never pooled.
Cold dark energy is a gravitating field component, never a particle. Not theory closed.

## Question

QX17C (closure_2026_11_06) recorded an isolated point Sun at 0.7072 (canonical) / 0.6690 (alt) of the a0 law at
10^3 L*. SSG1 (closure_2026_11_30, recorded item D3) showed that number belongs to the RAW stiffness
F = (1/2) max(Pi, 0)^2 (QX17C predates the owner's 2026-11-07 adoption of the Pi^6 blend, 71e4014cd5), that in the raw
solution Pi falls below b = rho_DE at 3.0 kpc (canonical) / 2.1 kpc (alt), and that its spherical Newton solver found
no grid-converged lone-Sun solution under the blend. LSB1 asks: what is the lone Sun's field under the ADOPTED blend
F(Pi) = b^2 f(Pi/b), b = rho_DE, f from AC21 iter_6 form.json (C^4 convex, f = A6 q^6 for q <= 1/2, q^2/2 for q >= 1)?
Is the solution unique, and does the switch-off radius make a sharp feature? Do the Solar System lines hold?

## Equations (frozen)

The static weak-field spherical system of QX17C / SSG1 (mu_K = 0, B = 1, eps -> 0), scaled as there: s = r/L*,
Y = K P_r / a0, Z = s^-2 d(s^2 Y)/ds (= K Pi L*/a0), G = gN + Y, gN = G M_enc / (r^2 a0), Z_b = K b L*/a0
(SSG1's `Zb_of`). Node equation and grid exactly as QX17C (uniform ball, tanh edge 2e-3 R, grid from
min(1e-3 R/L*, 1e-3) to s_out, edge cluster):

    (F'(Z_{i+1/2}) - F'(Z_{i-1/2})) / H_i = 2 ( Wp(Y_i) - G_i ),   F'(Z) = Z_b f'(Z / Z_b).

**The W term is the action's isotropic one.** PAPER70 Eq. (A) has W(K|P|), so the radial term is
Wp(Y) = sign(Y) |Y|/(1 - |Y|) = Y/(1 - |Y|). QX17C and SSG1 code it as Y/(1 - Y), which is the same for Y >= 0 and is
not the action's term for Y < 0. LSB1 uses Y/(1 - |Y|). Every solution that keeps Y >= 0 is the same under both.

**Variational form (to be certified, not assumed).** The node equation is the gradient of the discrete energy
E = sum_m h_m sm2_m F(Z_m)/2 + sum_i H_i s_i^2 V(Y_i), V(Y) = U(|Y|) - Y^2/2 - gN Y, U(p) = -p - ln(1 - p).
V'' = 1/(1 - |Y|)^2 - 1 >= 0 (strict for Y != 0) and F is convex, so E is convex. LSB1 checks the gradient identity
numerically (finite differences of E against the residual) and certifies the algebra in Lean.

Cancellation: V(Y) is evaluated by its series sum_{k>=3} |Y|^k/k (|Y| < 0.1; Y is ~1e-5 here) and
Wp(Y) - Y = Y|Y|/(1 - |Y|) is used directly, never Wp(Y) minus Y (SSG1 D1's lesson: no difference of nearly equal
numbers). The converged double-precision residual is re-evaluated in mpmath at 50 digits.

## Methods (frozen)

- **M1 relaxation, continuation in b.** Damped Newton on the node equations (tridiagonal Jacobian = Hessian of E),
  step accepted by an Armijo test on E (or on the scaled residual when E's change is below round-off). Continuation:
  b_theta = theta b with theta = 0 (raw) then 1e-6, 1e-5, ..., 0.1, 0.3, 1 (adopted), each started from the last.
- **M1' direct start.** The adopted problem from the hedgehog-law guess (no continuation).
- **M2 shooting, independent.** mpmath, first-order system in (Y, Phi = F'(Z)): Y' = Z(Phi) - 2Y/s, Phi' = 2(Wp(Y) - G),
  Z(Phi) = F'^-1(Phi) (F' is strictly increasing for Z > 0), RK4 in ln s from a regular centre series, bisection on
  the central value by the sign of the blow-up (Y overshooting or undershooting the law). Working precision 60 digits,
  raised to 120 if bisection stalls. It is graded only out to the radius it reaches before blow-up (reported).
- Outer boundary for M1: QX17C's decaying Bessel mode (raw) or, where F''(Z_S) < 0.5 at the edge, Y = Y_S (Dirichlet,
  SSG1's choice). C3 tests it.

## Readouts (each footing separately, never pooled)

- **T1** g / g_lawS = (gN + Y) / (gN + Y_S(gN)) at s = 10, 100, 1000, 10^4 L* and at r = 1, 3, 10 kpc.
- **T2** the switch-off radius: where Z first falls below Z_b, and below Z_b/2 (the pure-power branch); also where the
  law's own phantom Z_S falls below Z_b.
- **T3** sharpness: max over s of |d ln(g/g_lawS)/d ln s| and of |d^2 ln(g/g_lawS)/d ln s^2|, and the ln-width over which
  g/g_lawS goes from 10 % to 90 % of its rise to 1.
- **T4** min Y and min Z/Z_b over the solution (is Y >= 0 everywhere?).
- **Solar System lines (reused from the record, not re-chosen):**
  - Planets (AC15 / MS3 G1, C6P bounds): |a_anom| = a0 |Y| at Earth 1 AU, Mars 1.524 AU, Saturn 9.58 AU against
    8.7e-15 / 1.4e-15 / 7.0e-15 m/s^2. For the lone spherical Sun a_anom(Sun) = 0 by symmetry.
  - Cassini (AC15 / MS3 G3): Q_eff = |l = 2 part of a_anom| / r at 9.58 AU against KT16 5.2e-27 s^-2 (Hees 9.0e-27
    beside it). For the lone spherical Sun the l = 2 part is 0 by symmetry; LSB1 also reports the radial tidal gradient
    |d a_anom / dr| at 9.58 AU beside the line (information only, not the record's gate).
  - Oort comets (VNT1): S3 = a0 Y r / (G M / r) at 1e4, 3e4, 1e5 AU, PASS line 1e-3, FAIL >= 0.1. S1 and S2 need a
    non-central field, which is 0 for the lone spherical Sun.
  - **SOLAR SYSTEM LINES PASS** iff every line above holds on both footings; else **FAIL (which)**.

## Convergence rules (a ratio without them gets no number)

- **C1** Newton: max scaled residual (SSG1's scaling) <= 1e-10; the 50-digit mpmath re-evaluation of the residual on
  the converged solution agrees (scaled residual <= 1e-10).
- **C2** grid: npd 500, 1000, 2000, 4000; each T1 ratio changes by <= 1e-4 between the two finest grids.
- **C3** outer edge: s_out 1e5 pc and 1e6 pc; each T1 ratio inside s_out/10 changes by <= 1e-4.
- **C4** uniqueness evidence: M1 (continuation) and M1' (direct start) agree to <= 1e-6 on T1.
- **C5** independent method: M2 agrees with M1 to <= 1e-4 at every T1 radius M2 reaches.

## Words (each footing)

- **CONVERGED: RATIO r at 10^3 L*** (with the T1 table) iff C1-C4 hold and C5 holds wherever M2 reaches 10^3 L*
  (if M2 does not reach 10^3 L*, C5 at the radii it reaches, and that is said).
- **NO CONVERGED SOLUTION** iff C1-C4 fail at every refinement; the failure is stated with evidence (non-existence,
  ill-posedness, loss of convexity, cancellation floor).
- **NOT EVALUABLE** iff the problem cannot be set up from the record (for example the blend cannot be read).
- Uniqueness word: **UNIQUE (convex)** if the variational identity checks and the Lean certificate compiles;
  sharpness reported from T3 with no grade.

## Known answers (must pass for the words to stand)

- **KA1** raw limit: theta = 0 reproduces QX17C's 0.7072 / 0.6690 at 10^3 L* to 1e-3 (and the six-point table to 2 %).
- **KA2** far-field law limit: beyond the point where Z_S < Z_b/10 the adopted solution is within 1e-3 of the law.
- **KA3** near-field (screened hedgehog): at 10 AU, a0 Y / (G M / L*^2) is within 1 % of 1 (QX17C G2's line), raw and
  adopted.
- **KA4** variational identity: (E(Y + e d) - E(Y - e d))/(2e) equals residual . d (weighted) to 1e-6 relative for
  random d.

## Wrong twins (must bite)

- **MT1** b = 0 in the blend (raw): its 10^3 L* ratio must differ from the adopted one by > 0.05 (bites if the adopted
  ratio is near 1; if the adopted ratio is near the raw one, MT1 cannot bite and that is reported).
- **MT2** wrong sign of F'' (F' = Z_b f'(Z/Z_b) replaced by its reflection, a concave stiffness): E loses convexity;
  the solver must fail to converge or give a ratio off the adopted one by > 0.05, or a Hessian eigenvalue < 0 appears.
- **MT3 (diagnostic, not gated)** SSG1's non-odd Wp = Y/(1 - Y) for Y < 0: does it reproduce SSG1's non-convergence?
- **Lean MUTATE** twin: every theorem falsified; must fail to compile (exit 1).

## Priors and what had been seen

Seen before freezing: QX17C's criteria and recorded table; SSG1's RESULT, AMENDMENTS and ssg1_sph_blend_probe.out
(grids that converged read 1.000 at 10^3 L*; other grids gave negative Y and Z down to -2e5 Z_b; Newton residuals up
to 0.9); SSG1's code; PAPER70 lines 50-62; AC15 / MS3 / VNT1 lines. Prior: the law's own phantom of the Sun falls
below b near s ~ 225 L* (about 5 kpc); beyond it the blend stiffness F'' -> 0 shortens the screening length to 0, so
the adopted ratio at 10^3 and 10^4 L* is expected near 1.000, while 10 and 100 L* stay raw-like (screened, Z >> Z_b).
Expected cause of SSG1's failure: the non-odd Wp letting Newton iterates into Y < 0, where E is not convex, plus the
degenerate F'' ~ q^4. Planets and Cassini lines are expected unchanged from the hedgehog (Z >> Z_b at AU scales).

## Discipline

One thread, nice 10, at most 2 processes, preemptible (SIGTERM checkpoint). Scripts in this folder. Lean in
fable_independent_2026/lean_2026 as SSG1. POST HOC kept apart in AMENDMENTS.md. No push.
