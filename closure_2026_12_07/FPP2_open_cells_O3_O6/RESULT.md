# FPP2 RESULT: FPP1's open cells O3-O6, one word per representative

kappa = 1/2 FITTED (and 5.41). Footings never pooled: canonical a0 = 9.3603e-11, alt a0 = 1.1312e-10 m/s^2. Form B, rule 6
and P9 stay ADOPTED. Not theory closed. **Adopts nothing.** A word covers only the representative named. Neon's predicted
outcomes were tested, not assumed.

- Criteria: `FROZEN_CRITERIA.md`, committed and pushed alone before any script (local 96fec9533b, origin 25633a2a80).
- Departure: `DEPARTURE_D1.md` (POST RESULT for O6a, committed alone before its script ran, local 69504f2619).
- Scripts and outputs: `fpp2.py` -> `fpp2.out` / `fpp2.json`; `fpp2.py --mutate` -> `fpp2_MUTATE.out` / `fpp2_MUTATE.json`
  (exit 0 = every MUTATE bites); `fpp2_d1.py` -> `fpp2_d1.out` / `fpp2_d1.json`. One thread, nice 15.
- Lean: `FPP2.lean` exit 0; `FPP2_MUTATE.lean` exit 1 (planted "O6b has no self-force", 0.6598 <= 0.01, refused).
- Process note: the first two runs stopped inside O5b (sympy could not simplify functions of sqrt(x^2+y^2+z^2); one run
  hit the 50-minute timeout). O5b was rewritten to use local Taylor polynomials at the evaluation point, which are exact
  for values and first and second derivatives there. No frozen line changed.

## Words

| cell | representative | word | the number that decides it |
|---|---|---|---|
| O3 | R-channel nonlocal: any W[g] entering through the Ricci scalar (f(box^-1 R) R; l^-2 K(l^2 (d box^-1 R)^2)) | **CLOSED** | Phi + Psi - 2 Phi_N = 0 exactly for any U (sympy). Lensing sees baryons only, M_lens/M_dyn = 1/nu, which is MGMI1's eta = 1 row (KiDS Delta chi2 +694.2 / +719.1 vs 4, carried) |
| O4a | Finsler, null cone shared with a (F^2 = A(x, xdot) a(xdot, xdot); Bogoslovsky type) | **CLOSED** | EL identity exact (sympy): light follows a's null geodesics. Same KiDS rows (a = GR of baryons), or MGMI1's eta >= 0.01 rows (+8.84 / +7.44) if a carries a share |
| O4b | Randers, F = sqrt(-a) + b_0 dt | **CLOSED** | deflection from b / the law's boost <= 1.04e-6 (light on F's cone) or 0 (light on a's cone), so lensing is a's |
| O5a | Palatini f(R), matter on g | **CLOSED** | the vacuum trace equation is algebraic, so outside matter the theory is GR + Lambda. The law's excess at 50 kpc outside 1e11 Msun is 3978 / 4421 x the Lambda term |
| O5b | f(Q), coincident gauge, Cartesian, static | **SURVIVES TO THE NEXT GATE** | Phi = Psi solves every off-diagonal and nn equation identically; E00 = -div(f'(Q) grad Phi)/(8 pi G) exactly. So the static sector is AQUAL with gamma = 1 |
| O6a | GRT, the field phantom rho_ph = div[(nu - 1) g_N]/(-4 pi G) | **CLOSED (frozen grader); D1 UNDECIDED; grader not converged** | frozen grid R6 = 0.0208 / 0.0220 > 0.01. D1, over all space: 0.0047 / 0.0049 < 0.01; the box term drops 15x from 128^3 to 192^3 |
| O6b | GRT, per-body phantom halos | **CLOSED** | R6 = 0.660 / 0.662; matches the point-mass form G M_A M_B / d^2 [nu(y_B) - nu(y_A)] (0.660 / 0.662) |
| (carried) | Finsler as modified inertia | OBSTRUCTED (record, route C, June 2026, July relation) | not recomputed |

## O3. Ricci-type nonlocal

- Any functional that enters through R contributes (eta box - d d) U at linear order. With general U the static equations
  give Phi = Phi_N - U/2 and Psi = Phi_N + U/2, so **Phi + Psi = 2 Phi_N identically**: the two potentials shift
  oppositely and lensing is unboosted, as Neon predicted.
- Controls pass. U = 0 gives GR. f(R) = R + alpha R^2 reproduces the textbook Yukawa pair Phi_N (1 +- e^{-mr}/3), with
  m^2 = 1/(6 alpha).
- **O3a**, f(X) R. gamma = (1 - 4a)/(1 - 8a) and Phi/Phi_N = (1 - 8a)/(1 - 6a), with no k-dependence: no length or
  acceleration scale enters, as Neon predicted. Cassini allows |a| <= 5.75e-6, and the r-independent boost there is
  1.15e-5.
- **O3b**, the single box^-1 gradient term with l = c^2/a0 put in by hand. It does carry |g_N|, so Neon's claim that
  such terms "collapse to |g_N| by Bianchi" is not what happens. Lensing is still unboosted, because the term reaches the
  metric through R. The explicit-metric terms are 6.7e-7 to 1.1e-6 of the U term at 8 and 50 kpc (a scaling estimate,
  max(2 g r/c^2, |X|)).
- MUTATE: a pure 00 source of the same size gives Phi + Psi - 2 Phi_N = U_h. The check can read SURVIVES.
- **Not covered:** Ricci-tensor and Einstein-tensor nonlocal terms (Maggiore RT, box^-1 G_{mu nu}), and preferred-frame
  constructions built from box^-1 1. Deffayet-Esposito-Farese-Woodard (arXiv:1106.4984, abstract level, PROVISIONAL)
  claim enough lensing with that kind of construction, and no search found it ruled out. That cell stays OPEN and is the
  live candidate in family C.

## O4. Finsler

- For any A(x, xdot) (no homogeneity assumed): EL(A S) = A EL(S) + 2 Adot a_{mu nu} xdot^nu + [..] S + A_xdot Sdot,
  exactly (sympy, general static 2+1 metric). On a's null cone (S = 0 = Sdot), light obeys a's null geodesic equation,
  up to reparametrisation. A Finsler factor that carries the law for slow bodies does nothing to light. This is the
  conformal-coupling problem that led TeVeS to add a disformal term.
- M_lens/M_dyn when a is GR of baryons. Spherical (1/nu): 0.095 / 0.270 / 0.618 at y = 0.01 / 0.1 / 1. Kuzmin disc
  (5e10 Msun, 3 kpc), face-on / edge-on:

| R (kpc) | canonical face / edge | alt face / edge |
|---|---|---|
| 6 | 0.528 / 0.674 | 0.504 / 0.643 |
| 15 | 0.362 / 0.393 | 0.337 / 0.366 |
| 30 | 0.226 / 0.235 | 0.209 / 0.217 |
| 60 | 0.127 / 0.130 | 0.117 / 0.119 |

  Orientation moves the ratio by at most 27 % (at 6 kpc) and by about 2 % at 60 kpc. In every case lensing mass is far
  below dynamical mass.
- GW. O4a: |c_GW/c_gamma - 1| = 0, since both follow a's cone, so Neon's GW leg does not fire here. O4b with light on F's
  cone: b_0^2/2 = 2.6e-13 / 3.4e-13 at 50 kpc and 1.7e-12 / 2.1e-12 at 1 Mpc (relative to 1 kpc). That is above
  GW170817's 1e-15, but **ill-defined**: b_0 -> b_0 + const leaves slow-body motion unchanged and moves F's null cone.
  It is not used as a fail.
- MUTATE: adding B (u.xdot)^2 makes the residual nonzero.
- **Not covered:** Berwald-Finsler field-equation MOND (Chang-Li; the record's route C calls its lensing factor "just a
  HYPOTHESIS"), and Finsler spacetimes whose null cone departs from a's at O(Phi/c^2) other than Randers.

## O5. Metric-affine

- **O5a.** The Palatini trace f'(R) R - 2 f(R) = kappa T has no derivatives. In vacuum R is a constant root (example
  f = R + alpha R^2 + beta/R: R0 = +-sqrt(3) sqrt(-beta)), f' is constant, the connection is Levi-Civita and the metric
  is an Einstein space. No extra force acts outside matter, so the law's flat outer curves and lensing at hundreds of kpc
  cannot arise. The MUTATE twin, metric f(R), has the non-constant vacuum R = e^{-mr}/r. Neon's thin-disc sign test is
  moot here because the extra force is zero outside matter. **Not covered:** Ricci-based gravities beyond f(R), and
  torsionful or projectively non-invariant matter couplings.
- **O5b.**
  - Controls. The GR control (f = Q) passes with the sign fixed by it (+1); dropping the Q.Qtilde term fails it (MUTATE
    bites).
  - Isotropic Phi = Psi solves the nn and delta parts of E_ij for any f.
  - E00 is exactly the AQUAL operator: div(f'(Q) grad Phi) = 4 pi G rho with Q = -2 |grad Phi|^2/c^4. So f(Q) carries a
    non-analytic AQUAL kinetic term with **gamma = 1, so lensing is boosted like dynamics**. My by-hand guess (NOT
    EVALUABLE) was wrong.
  - It survives only this gate. It inherits AQUAL's record rows: K8 (thin-disc tilt +0.170 canonical FAILS G10b, +0.090
    alt passes) and K15 (unscreened Solar System), as form B's static limit does. Neon's expectation that thin-disc
    vertical suppression gets worse does not hold: the static sector is AQUAL exactly, so the tilt is AQUAL's.
  - Next gate, information, not graded: the linear spectrum around Minkowski is f'(0) x STEGR, with no new linear mode.
    But the law in AQUAL form needs f'(Q) = mu = x/(1+x), so **f'(0) = 0**, and the quadratic action around Minkowski
    vanishes: the vacuum is strongly coupled, tensor modes included. This is the likely kill at the next gate, and it is
    not graded here. Also untested: non-coincident connection branches, cosmology, and screening.

## O6. GRT vacuum tensor

- **O6a, field phantom.** Controls: KN0 Newton floor 9.0e-14; KN1 F_A/direct 0.984 (inside 2 %). The phantom in the box
  is 14.3 / 15.7 x M_A, and the hydrostatic stress is post-Newtonian (|Phi|/c^2 <~ 1.7e-5). The frozen grid gives
  R6 = 0.0208 / 0.0220, so the frozen word is **CLOSED**.
- D1 (post result) integrates -int rho_ph g_N over nested cubes to 12.8 Mpc: 0.00166 (200 kpc box at 192^3), 0.00457,
  0.00474, 0.00475, then flat at **0.00475 canonical / 0.00486 alt**. That is below 0.01 and stable but not still
  falling, so by D1's frozen rule: **UNDECIDED**. Two facts weaken the frozen word:
  - The box term moves from 0.0248 (128^3) to 0.0017 (192^3), so the frozen number is resolution-dominated.
  - At Newtonian order O6a is QUMOND, which conserves momentum analytically.
  Read the CLOSED as a grader that is not converged, not as a self-force. Neon's predicted kill is **not demonstrated**
  for O6a. If it survives, O6a is QUMOND at Newtonian order, distinct only post-Newtonian (not graded), with K8 and K15.
- **O6b, per-body halos.** R6 = 0.660 / 0.662, equal to the point-mass formula. With equal masses (MUTATE) R6 = 2.6e-16,
  so the effect is real. Momentum is not conserved, so **CLOSED**, as Neon predicted.

## Hand expectation vs result

Expected O3, O4, O5a CLOSED: they are. Expected O5b NOT EVALUABLE: wrong, it SURVIVES to the next gate. Expected O6a
SURVIVES: the frozen grader says CLOSED, D1 says UNDECIDED. Expected O6b CLOSED: it is.

## What this does not do

It closes no cell whole. It grades no relativistic completion beyond the weak static field (no cosmology, no PPN beyond
gamma, no strong coupling or non-linear ghosts), no screening, and no data except the carried MGMI1 KiDS rows. Open after
FPP2:
- Ricci-tensor and preferred-frame nonlocal (DEW 2011 class);
- Berwald-Finsler MOND;
- f(Q) at its strong-coupling gate;
- O6a's momentum test at a converged resolution.
