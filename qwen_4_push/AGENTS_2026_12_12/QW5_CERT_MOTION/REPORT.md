# QW5_CERT_MOTION · REPORT

Lane QW5_CERT_MOTION, qwen_4_push wave 2026-12-12. Frozen criteria: `FROZEN_CRITERIA.md`, commit
`ce8ee48cb2` (committed ALONE, before any script, number, Lean file or build output existed in this
folder). Branch main; pathspec commits only. Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* FITTED. Footings never pooled: canonical a0 = 9.3603e-11 m/s^2,
alt a0 = 1.1312e-10 m/s^2. P14 and P16 are postulates pending screen selection.

## 0 · Verdict, and the nonvacuity sentence verbatim

**Lane word: MOTION PREMISES DERIVED (scope).** Scope: the six QW5_CARRIER_NONHELD `static` cells
(log10 M_b = 10.75, z = 0.3; variants c/m/p; canonical and alt reported separately), the member =
the unique stationary point of F[C,Q] on the record's own annulus [0.12 x_ta, 3.5 x_ta] with
C = 0 at both faces and the record's fitted charge as source, mu = 198/Mpc (MKV1); the certificate
interval I = [0.96 x_ta, x_ta] at the instant tau = 0, with zero initial velocity; the reduced
moving system of astra_63_push/THEORY.md (the P-elimination provenance inherited from
QW5_MOVING_BRIDGE f19121a4d0, unchanged).

**The nonvacuity sentence, verbatim:**

> the member satisfies all premises statically; the motion premises are derived at the instant
> tau = 0 (V = 0, j = 0, Q_tau = 0, dQ/dtau = 4 pi U^2 N Udot identically for every Udot with
> J0 = 0, and J = 0 exactly), with the tau > 0 continuation (CHAIN step 5, exact signature printed
> in section 5) and the inner matching below 0.12 x_ta the named obligations that remain.

Read "all premises" as the certificate's actual hypothesis set (`Bridge.fromRadial`/`.spherical`,
the theorem that carries the conclusion): every one of its rows holds. The LITERAL frozen H1 text
additionally demands Q and p be C^2; that unused clause fails at the single point s = 0 because the
record's own charge has a slope break there (section 4.6). The failure is reported, not hidden; it
is a finding about the frozen text and the charge data, not about the certificate.

**What this does to the sentence under attack.** The record sentence
(astra_63_push/WAVE4_CLOSE.md line 9; CODEX_HINTS_2026_12_12.md):

> It does not establish that any observed object satisfies the physical premises.

is **REFUTED (scope)** in its premise-satisfaction content for this member at tau = 0: the member
is built from the record's own fitted enclosed charge at the six stored cells, and it satisfies
every premise the certificate consumes (section 2, section 4). It survives only in two named
senses, neither of which is a statement about the premises themselves: (i) "observed" — the member
is a constructed profile on the record's lensing annulus, not a surveyed galaxy, and its inner
matching below 0.12 x_ta is OPEN; (ii) persistence in time — the tau > 0 continuation is OPEN and
is printed as an exact obligation. No gate word moves; nothing is adopted.

## 1 · The sentence, the member, and what the certificate is

`astra_63_push/Bridge.lean` (a1c1173e52; independently audited by QW5_MOVING_BRIDGE f19121a4d0)
proves the implication H1-H6 -> `Astra63.Unheld.snapshot` -> f >= 99/100 at the outer edge with
muR >= 200 and the stated bounds, and WAVE4_CLOSE states that it does not establish that any
observed object satisfies the physical premises. QW5_CARRIER_NONHELD (68a731632c) then produced, on
the record's own lensing annulus, a positive, matched, non-held member at all six stored cells. This
lane joins the two: for that member it enumerates the certificate's premises, separates the
static-verifiable from the motion-dependent, derives the latter from THEORY.md's moving equations,
and states the sharpest nonvacuity result the record can carry.

The member (QW5_CARRIER_NONHELD REPORT sections 4-6; reproduced here from the same read-only
inputs): M3 from the committed RGK1 adopted layout, plus the record's compensated shell table for
the 10.75 bin (w = 0.2, 0.2, 0.2, 0.0, 0.4 of X, uniform in volume between the shell edges
0.12/0.20/0.30/0.42/0.60/0.80 x_ta), minus the record's matched debit uniform in volume between
1.00 and 3.50 x_ta; eta = mu r_M; solved as the unique stationary split of

    F[C,Q] = int [ (C_u)^2/(2 eta^2 u^2) + u^2 W((Q-C)/u^2) ] du,   W'(p) = p/(1-|p|),

on [0.12 x_ta, 3.5 x_ta] with C = 0 at both faces. Its Euler equation is
C_uu - 2C_u/u = -eta^2 (Q-C)/(1-|p|) with p = (Q-C)/u^2, i.e. the radial equation (H3) with NO
constant term.

**The certificate's actual hypothesis set.** The theorem that carries the conclusion is
`Astra63.Bridge.fromRadial` / `.spherical`; `.frozen` is the literal H1-H6 wrapper. Its hypotheses
are, verbatim from Bridge.lean:

- `smooth : forall s in I, ContDiffAt R 2 C s` — C only (Bridge.lean: "Extra smoothness is
  unnecessary"; `.frozen` passes only `(h1 s hs).2.1`, the C clause, to `fromRadial`).
- `edge : p 0 x^2 = Q 0 - C 0` (the signed law at the outer edge only).
- `cap : forall s in I, |p s| < 1`.
- `radial : forall s in I, deriv (deriv C) s + 2 deriv C s/(1-s) = -b^2 (Q s - C s)/(1-|p s|)`.
- `order : forall s in I, q <= Q s`.
- `mono : AntitoneOn C I`, `inner : 0 <= C (1/25)`.
- `outer : Q 0 = T - 1`.
- `hb : 200 <= b`, `hx : 112 <= x`, `ht : 119 <= T`, `hq : q <= 120`, `gap : T - 1 - q <= 104/100`.
- `force : (1-f) T (1-|p 0|) = p 0 x^2`.

Everything else (z, v, a and their derivative relations) is BUILT INSIDE `fromRadial` from C, so
only C^2 is required. This distinction matters for row H1 below.

## 2 · The premise inventory: every premise the certificate consumes, classified

| # | premise (frozen content) | class | for THIS member (measured / verdict) | consumed where |
|---|---|---|---|---|
| H1-literal | Q, C, p are C^2 at every point of I (QW4 frozen text; `Bridge.frozen`) | static-verifiable | **FAIL at s = 0** in the Q and p clauses: the record's own charge has a slope break at u = x_ta (section 4.6). C itself is C^2. On the open interval (0, 1/25] all three are C^2 (H3 residual 1.2e-10 .. 1.3e-10). | `Bridge.frozen` only |
| H1-actual | C is C^2 at every point of I (`fromRadial`/`spherical`) | static-verifiable | **PASS** (C_uu is fixed algebraically by H3 as 2C_u/u - eta^2(Q-C)/(1-\|p\|), a continuous right side; measured one-sided C_uu jump at s = 0 is 1.9e-5 .. 2.3e-5, spline error) | `fromRadial`, `spherical` |
| H2a | p x^2 u^2 = Q - C on I; at s = 0 the frozen p x^2 = Q - C | static-verifiable (definition of p for the member) | **PASS**: p := (Q-C)/u^2, residual max 6.9e-18 in all six cells; at s = 0 identical to the frozen form | `fromRadial` at s = 0; H3 everywhere |
| H2b | \|p\| < 1 on I | static-verifiable | **PASS**: max\|p\| on I = 4.70e-6 .. 5.84e-6 (the annulus-wide max is 0.0819, at the inner edge 0.12 x_ta) | `fromRadial`, `snapshot` |
| H3 | C'' + 2C'/u = -b^2(Q-C)/(1-\|p\|) on I | static-verifiable | **PASS**: max residual on the open I = 1.24e-10 .. 1.29e-10; endpoint s = 0 residual 0.0e+00 (one-sided), s = 1/25 residual 1.3e-11 .. 1.7e-11 | `fromRadial` |
| H4a | q <= Q on I | static-verifiable | **PASS**: min(Q - q) = 0 at the inner edge (equality), Q increasing on I (Q_u = 0.099 .. 0.234 > 0) | `fromRadial`, `snapshot` |
| H4b | C nonincreasing in s (C_r >= 0, rho >= 0) | static-verifiable | **PASS**: min rho = +4.32e-7 .. +6.01e-7 > 0 on I (C_u > 0, C antitone in s) | `fromRadial` |
| H4c | C(1/25) >= 0 | static-verifiable | **PASS**: C(0.96 x_ta) = +117.942 .. +118.010 | `fromRadial`, `snapshot` |
| H5a | Q(0) = T - 1 | static-verifiable (definition of T) | **PASS**: T = 1 + Q(x_ta) = 119.9722473 (canonical) / 120.0057004 (alt) | `fromRadial` |
| H5b | 200 <= b, 112 <= x, 119 <= T, q <= 120, T-1-q <= 1.04 | static-verifiable (grid data) | **PASS**: b = 203.1804 / 203.1994; x = 112.1247 / 123.2727; T = 119.9722 / 120.0057; q = 117.9444 .. 118.0117; gap = 0.9940 .. 1.0278 | `fromRadial` |
| H6 | (1-f) T (1-\|p(0)\|) = Q(0) - (q - z(0)), z(0) = q - C(0) | static-verifiable (definition of f) | **PASS**: identity residual 1.4e-15 .. 6.6e-15; f = 0.999388 .. 0.999405 >= 99/100 in all six cells | `fromRadial` |
| J | the H3 conclusion carries NO constant; if a constant J is retained the comparison needs J <= 0 | **motion-dependent** (a condition on the flux retained in the equation) | **J = 0 exactly**: the member's Euler equation is the J-free H3 form; the +J twin T3 of QW5_MOVING_BRIDGE fails on content. What motion does to it: the reduced radial equation is J-free at every tau (T3 has no flux term), and the only motion-generated flux is the centre current J0 of the surface law, zero at V = 0 | `Unheld.radial` comparison; QW5_MOVING_BRIDGE section 3.6 |
| V | a velocity field consistent with the conserved charge evolution Q_tau + V Q_u = 0 | **motion-dependent** | **DERIVED**: V = -Q_tau/Q_u wherever Q_u != 0; at the member's slice (Q_tau = 0) V = 0 | this lane, R9(b) |
| j | a charge current j = N V with N = Q_u/(4 pi u^2) | **motion-dependent** | **DERIVED**: j = N V = -Q_tau/(4 pi u^2) = 0 at the slice | this lane, R9(a,c) |
| dQ/dtau | dQ/dtau = 4 pi U^2 N(U)(Udot - V(U)) + J0 (B8) | **motion-dependent** | **DERIVED as an identity**, not a constraint: at V = 0 it reduces to Q_u Udot = 4 pi U^2 N Udot for every Udot; J0 = 0 | this lane, R9(d) |
| continuation | a solution of the moving system for tau > 0 with the member's slice as initial data | **motion-dependent** | **NOT DERIVED — NAMED OBLIGATION (exact)**: `LocalMovingContinuation` (section 5). It is CHAIN step 5 and is NOT consumed by the fixed-time certificate | this lane, section 5 |

Counts: 11 rows static-verifiable (H1-literal, H1-actual, H2a, H2b, H3, H4a, H4b, H4c, H5a, H5b,
H6), 5 motion-dependent (J, V, j, dQ/dtau, continuation). The certificate `fromRadial` consumes 10
of the 11 static rows (all except H1-literal) and none of the motion rows; its only literal-frozen-
text casualty is H1's Q/p clauses at s = 0, which `fromRadial` does not consume.

## 3 · R0: the member re-solved, six cells, footings separate

`scripts/qw5cm_member.py` re-solves the same BVP from the same read-only inputs (same equation, same
mesh features, solve_bvp tol 1e-10) and reproduces the QW5_CARRIER_NONHELD pairs to 0.0e+00 in all
six cells (a reproduction, not an independent discretization; see DEPARTURES D6).

| cell | b = eta x_ta | x_ta | T = 1+Q(x) | q = Q(0.96x) | T-1-q | C(x)-q | p(x) | f_cert | a_c/a0 at x |
|---|---|---|---|---|---|---|---|---|---|
| c\|canonical | 203.180352 | 112.124742 | 119.972247 | 117.954969 | +1.017278 | +0.944477 | +5.791e-6 | 0.999393182 | -9.537e-3 |
| m\|canonical | 203.180352 | 112.124742 | 119.972247 | 117.965002 | +1.007245 | +0.935059 | +5.742e-6 | 0.999398305 | -9.537e-3 |
| p\|canonical | 203.180352 | 112.124742 | 119.972247 | 117.944402 | +1.027846 | +0.954398 | +5.842e-6 | 0.999387787 | -9.537e-3 |
| c\|alt | 203.199394 | 123.272717 | 120.005700 | 118.004394 | +1.001306 | +0.929488 | +4.726e-6 | 0.999401537 | -7.892e-3 |
| m\|alt | 203.199394 | 123.272717 | 120.005700 | 118.011656 | +0.994044 | +0.922670 | +4.697e-6 | 0.999405243 | -7.892e-3 |
| p\|alt | 203.199394 | 123.272717 | 120.005700 | 117.997258 | +1.008442 | +0.936187 | +4.755e-6 | 0.999397895 | -7.892e-3 |

f is the H6 definition f = 1 - (Q(x)-C(x))/(T (1-\|p(x)\|)), evaluated at the exact edge node; the
lane's f_x (0.999395 .. 0.999407) differs only by the grid node nearest x used there. The
acceleration on I spans -1.027e-2 .. -9.537e-3 (canonical) and -8.498e-3 .. -7.892e-3 (alt), median
-9.89e-3 / -8.19e-3: the member is non-held everywhere, inward-accelerating at about 1% of a0 at the
certificate's edge.

**R8, the branch audit.** C(x_ta) - q = +0.9227 .. +0.9544 > 0 in ALL six cells. The shortfall
branch of `Unheld.retention` is therefore NOT taken: z(0) = q - C(x_ta) < 0, and the certificate
reduces to `Unheld.inward` on the edge values (T, x, q, C(x), p(x), f). This settles
QW5_CARRIER_NONHELD open item 4 for these six cells: the member is on the trivial branch, not the
z branch; the z'(0) >= z(0) > 0 premise is not consumed.

## 4 · The motion premises, derived for this member

### 4.1 The moving system and its slice images

astra_63_push/THEORY.md ("The calculation"): tau = t sqrt(a0/r_M); X(tau, lambda) is the radius (in
r_M) of the charge label lambda = Q; V = X_tau; for a regular centre and no central current

    (M1)  Q_tau + V Q_x = 0                          conserved enclosed clock charge
    (M2)  X_tautau = -(1+lambda)/X^2 + W'(p(X))      radial acceleration law
    (M3)  p = (Q-C)/x^2, |p| < 1                     signed law
    (M4)  C_r = 4 pi r^2 rho/M,  C_rr - 2C_r/r = -mu^2 (Q-C)/(1-|p|)

with the last following from the first three (QW4 B6, re-verified symbolically here). The
certificate's H3 is the s-form of (M4), and it is J-free because (M4)'s charge definition has no
flux term.

### 4.2 Velocity field and charge current (`QW5CM_SYMBOLIC.out` S1-S4; Lean L1-L2, L6)

With Q = int 4 pi u^2 N du, the enclosed charge density is exactly N = Q_u/(4 pi u^2). The
Eulerian continuity identity is exact:

    N_tau + (1/u^2)(u^2 N V)_u = (Q_tau + V Q_u)_u/(4 pi u^2),

so on shell (M1) is equivalent to N_tau + div(N V) = 0. Solving (M1) for the velocity field:
V = -Q_tau/Q_u wherever Q_u != 0, and the charge current is j = N V = -Q_tau/(4 pi u^2).

**At the member's slice**, Q is the record's fitted charge at one instant, so Q_tau = 0; hence
V = 0 and j = 0. This is the unique zero-current initialization; the snapshot itself does not
determine Q_tau (it is free initial data), and the lane prints that in the scope (DEPARTURES D5).
Q_u > 0 on I (measured 0.099 .. 0.234), so the label map is invertible and the derivation is
regular there. Measured N on I: 5.18e-7 .. 1.60e-6 (M_b/r_M^3); the algebraic split
N = rho + div P closes to 1.3e-16 .. 1.8e-16 (finite-difference diagnostic 1.4e-6).

### 4.3 The dQ/dtau moving-surface law (`S5`; Lean L3 and the B8 algebra)

Differentiating Q(tau, U(tau)) and using the fixed-sphere identity Q_tau = -4 pi u^2 N V:

    dQ/dtau = Q_tau(U) + Udot Q_u(U) = 4 pi U^2 N(U) (Udot - V(U)) + J0,
    J0 = 4 pi eps^2 (N V)(eps).

At V = 0 this is Q_u Udot = 4 pi U^2 N Udot for EVERY Udot — an identity, not a constraint on the
surface motion. With V = 0 the centre current J0 = 4 pi eps^2 (NV)(eps) = 0. Measured at
    U = 0.98 x_ta: Q_u - 4 pi U^2 N = -8.3e-17 .. 0.0; at U = x_ta from the left: 0.0. The law is
therefore DERIVED for the member, not assumed.

### 4.4 The J condition (`S6`; Lean L4)

H3 with a retained constant J and D = q - C = u z gives, exactly,

    u z'' - 2 z/u = b^2 (Q-C)/(1-|p|) - J,
    z'' = (b^2 + 2/u^2) z + b^2[(Q-C)/(1-|p|) - u z]/u - J/u.

Since Q - C = u z >= 0 and |p| < 1, the bracket is (Q-C)|p|/(1-|p|) >= 0, so
z'' >= (b^2 + 2/u^2) z - J/u, and **J <= 0 is exactly what the comparison needs**; J > 0 breaks it
by J/u (the frozen twin T3). **The member has J = 0 exactly**: its defining equation is the J-free
H3 form with residual 1.2e-10 .. 1.3e-10 on the open interval. What motion does to it: the reduced
radial equation (M4) is J-free at every tau — the charge definition has no flux term — so J = 0 is
preserved by the reduction; the only flux motion can generate is the central current J0 in the
surface law, which is zero at V = 0 and is the zero-centre-current hypothesis for tau > 0.

### 4.5 The acceleration: the member is a genuine moving instant (`R10`; Lean L5)

At the slice, lambda = Q and X = u, so (M2) reads X_tautau = -(1+Q)/u^2 + W'(p) = W'(p) - T/u^2.
That is IDENTICALLY the member's acceleration field a_c/a0 = p/(1-|p|) - T/u^2 (residual 0.0e+00 in
all six cells). The member is non-held: a_c/a0 = -9.54e-3 at the edge and -1.03e-2 .. -8.50e-3 on
I, so it cannot be a static solution (a static solution would need a_c = 0 identically); it is a
zero-velocity, inward-accelerating instant — exactly the case THEORY.md allows ("Zero radial
velocity at that instant is allowed"). The velocity field's first time derivative is a_c/a0, so
the member's motion is determined at the instant even though its velocity is zero.

### 4.6 H1 at s = 0: a structural finding about the record's charge, not about the member

The record's fitted charge is piecewise: M3 carries min(x, x_ta) (the NFW profile is cut at
turnaround) and the donor debit starts exactly at u = 1.00 x_ta. Both give Q a slope break at
u = x_ta:

    Delta Q_u = Q_u(0+) - Q_u(0-) = -2.32e-1 .. -2.63e-1  (six cells)
    Delta p_u = Delta Q_u / x_ta^2 = -1.53e-5 .. -2.09e-5
    Delta C_uuu = -eta^2 Delta Q_u/(1-|p|) = +6.32e-1 .. +8.63e-1

C_uu itself is CONTINUOUS: H3 fixes it algebraically as 2C_u/u - eta^2(Q-C)/(1-|p|), whose right
side is continuous because Q, C, C_u and p are continuous. So C is C^2 at s = 0 while Q and p are
only C^0 with a kink. The literal frozen H1 text ("Q_hat, C_hat, p are C^2 at every point of I")
therefore fails at s = 0 for EVERY member built on the record's charge — this is a property of the
record's charge construction, independent of the carrier. The certificate's actual theorem
(`fromRadial`/`spherical`) consumes only C^2 and applies. `Bridge.frozen`'s own comment already
says "Extra smoothness is unnecessary"; this lane supplies the measured instance of why the extra
clauses are not merely unnecessary but false for the record's own data at the outer edge.

## 5 · Lean layer (`QW5CertMotion.lean`, `qw5cm_lean.out`, `qw5cm_axioms.out`, `qw5cm_twins.out`)

13 theorems, 0 errors, 0 sorry, axioms exactly `[propext, Classical.choice, Quot.sound]`,
non-standard **0** (`AUDIT QW5CertMotion: theorems 13, non-standard 0`): `velocity_of_continuity`
(L1), `current_zero`, `density_rate_zero` (L2/L6), `surface_law_static` (L3),
`surface_law_boundary_algebra`, `surface_law_zero_center_current` (B8), `z_inequality_flux` (L4,
the J condition), `force_law_slice` (L5), `j_zero_member` (L6), and four witness theorems
(`velocity_of_continuity_witness`, `surface_law_static_witness`, `z_inequality_flux_witness`,
`force_law_slice_witness` — exact rational instances). One `def : Prop`, never an axiom, nothing
depends on it:

    def LocalMovingContinuation (Qm : R -> R) (eta u1 u2 : R) : Prop :=
      exists eps : R, 0 < eps and exists Q V C : R -> R -> R,
        (forall u in Icc u1 u2, Q 0 u = Qm u) and
        (forall u in Icc u1 u2, V 0 u = 0) and
        (forall tau in Ico 0 eps, forall u in Icc u1 u2,
          HasDerivAt (fun t => Q t u) (-(V tau u * deriv (Q tau) u)) tau) and
        (forall tau in Ico 0 eps, forall u in Icc u1 u2,
          HasDerivAt (fun t => V t u)
            ((Q tau u - C tau u)/u^2/(1 - |(Q tau u - C tau u)/u^2|)
              - (1 + Q tau u)/u^2 - V tau u * deriv (V tau) u) tau) and
        (forall tau in Ico 0 eps, forall u in Icc u1 u2,
          deriv (deriv (C tau)) u + 2 * deriv (C tau) u / u
            = -eta^2 * (Q tau u - C tau u)/(1 - |(Q tau u - C tau u)/u^2|)) and
        (forall tau in Ico 0 eps, forall u in Icc u1 u2, |(Q tau u - C tau u)/u^2| < 1)

This is the ONE named motion obligation: CHAIN step 5 (existence over a time interval with the
member's slice as initial data). It is NOT a premise of the fixed-time certificate.

Twins 4/4 FAIL on content (`T1` velocity sign: linarith failed; `T2` surface-law sign: unsolved
goals; `T3` J <= 0 hypothesis removed: unknown identifier hJ; `T4` force-law sign: unsolved goals);
controls 4/4 COMPILE. Build: `python3 scripts/build_qw5cm.py <empty folder outside the repository>`,
from source, LEAN_PATH without the record lake build folder, Lean 4.34.0-rc2
(6a10ac8c22beadecabdbb0919c2b50214762f91d), Mathlib 85e3a25e006c; `QW5_CERT_MOTION BUILD OK`;
module 5.7 s on the final (warm-cache) run, 16.8 s cold; driver peak RSS 15.12 MB, max single Lean
child (Mathlib import) RSS 5763.61 MB.

## 6 · The nonvacuity verdict

Putting sections 2-5 together, in the frozen form:

> the member satisfies all premises statically; the motion premises are derived at the instant
> tau = 0 (V = 0, j = 0, Q_tau = 0, dQ/dtau = 4 pi U^2 N Udot identically for every Udot with
> J0 = 0, and J = 0 exactly), with the tau > 0 continuation (CHAIN step 5, exact signature printed
> in section 5) and the inner matching below 0.12 x_ta the named obligations that remain.

Read against the sentence under attack, this is the sharpest statement the record can carry:

- **Premise satisfaction: REFUTED (scope) for this member at tau = 0.** No premise the certificate
  consumes is left unsatisfied; the only frozen-text casualty is H1's unused Q/p smoothness clauses
  at s = 0, and that failure belongs to the record's charge construction, not to the carrier.
- **"Observed object": OPEN (inner matching below 0.12 x_ta).** The member is the record's own
  fitted object on the lensing annulus; the region below the first lensing edge is not modelled
  (QW5_CARRIER_NONHELD open item 1), so no surveyed galaxy is yet shown to carry the member.
- **Persistence: OPEN (continuation).** The member is an instant of a moving solution, not a
  proven history; the local-in-tau continuation is `LocalMovingContinuation`, CHAIN step 5.

No fitting, no pooling, no fabricated numbers; the six fitted scores stay controls (the member
reproduces them because T = 1+Q is the record's own charge, a consistency check, not evidence).

## 7 · Compute, files, hypotheses

Runs: `scripts/qw5cm_member.py` 5.67 s wall, 451.19 MB peak RSS (six BVP solves + audits);
`scripts/qw5cm_symbolic.py` 0.29 s, 12/12 literal zeros; `scripts/qw5cm_make_twins.py`;
`scripts/build_qw5cm.py` Lean build (module 5.7 s warm / 16.8 s cold; axiom walk; 4 twins + 4 controls). numpy
1.26.4, scipy 1.14.1, sympy 1.13.1, Python 3.13.9. No network. Scratch (`_scratch/`, the outside-
repo Lean build folders) NOT committed.

Files: `FROZEN_CRITERIA.md`, `REPORT.md`, `DEPARTURES.md`, `SOURCES.md`, `QW5CertMotion.lean`,
`scripts/qw5cm_member.py`, `scripts/qw5cm_symbolic.py`, `scripts/qw5cm_make_twins.py`,
`scripts/build_qw5cm.py`, `QW5CM_MEMBER.out`, `QW5CM_SYMBOLIC.out`, `qw5cm_lean.out`,
`qw5cm_axioms.out`, `qw5cm_twins.out`, `QW5_CERT_MOTION_results.json`, `twins/*.lean`,
`twins/controls/*.lean`.

Hypotheses actually used: THEORY.md's local non-held system, the F[C,Q] split and its Euler
equation, and the moving equations M1-M4 (read-only, fbb4b0d5be); the QW5_CARRIER_NONHELD annulus
member and its six cells (68a731632c); the record's fitted charge and matched-donor convention
(`compensated.json`, `compensated_results.json`, 74fbabafbb); the committed RGK1 node machinery
(2b49fa87e9); the MKV1 conditional benchmark mu = 198/Mpc; QW5_MOVING_BRIDGE's premise typology and
the J convention (f19121a4d0); QW4_MOVING_ACTION's B6/B8 algebra (f584195264, ecb6820c07). Both
footings reported separately everywhere; nothing pooled.

## 8 · Open steps (named for the next wave)

1. **The tau > 0 continuation** (CHAIN step 5; also QW4_MOVING_ACTION section 7 item 4):
   `LocalMovingContinuation` — a classical solution of M1-M4 on [0, eps) x [u1, u2] with the
   member's slice as initial data. This is the one motion premise that is not derived.
2. **The inner matching below 0.12 x_ta** (QW5_CARRIER_NONHELD open item 1): the member is an
   annulus, not a complete object; the centre (regular or otherwise) is not modelled. This is what
   keeps "observed object" OPEN.
3. **The moving P-elimination** (QW5_MOVING_BRIDGE section 3.4, inherited unchanged): the signed
   law and force law are THEORY.md's assumed local equations; their derivation from the covariant
   action is not proved. The member satisfies them by construction; the reduction's provenance is
   not claimed here.
4. **The literal frozen H1 text.** `Bridge.frozen`'s Q/p C^2 clauses fail at s = 0 for any member
   built on the record's charge (M3's min(x, x_ta) cut and the donor-debit onset at R). The
   certificate does not consume them (`fromRadial` needs only C^2), but any literal H1-H6
   instantiation needs either a smooth donor edge in the charge data or an amended H1 clause.
   The record's own `Bridge.lean` comment already records that the extra smoothness is unnecessary.
5. **The mu ladder / non-benchmark stiffness** (QW5_CARRIER_NONHELD open item 2): the member is
   solved only at mu = 198/Mpc; the motion derivation is stiffness-independent in form but is not
   measured elsewhere.
6. **The six fitted scores stay controls.** Nothing here regrades them; PRX1's new-data rule still
   applies.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
