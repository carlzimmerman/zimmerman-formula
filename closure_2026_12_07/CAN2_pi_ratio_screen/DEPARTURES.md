# CAN2 departures

## D1 (PRE-RESULT, an arithmetic slip in a definition; committed alone before any script or number)

Section 4b of the frozen criteria defines theta_eff(k) = 2 < sin^2 s(L* k |tan(k x)|) > and says it tends to 2 at
L* k >> 1. Those two statements disagree: with s -> 1 the average < sin^2 > is 1/2, so the written formula tends to 1.

The intent stated in the same paragraph is "theta = 2 s, plane-wave averaged", measured against disp's theta = 1
(form B's F = Pi^2/2). For dP = eps cos(k x), the averaged energy is gamma_L eps^2 k^2 < sin^2 s > for the candidate
and gamma_L eps^2 k^2 < sin^2 > / 2 = gamma_L eps^2 k^2 / 4 at theta = 1. So the consistent definition is

    theta_eff(k) = 4 < sin^2(phi) s(L* k |tan(phi)|) >,   phi uniform on a period,

which tends to 2 at L* k >> 1 (the criteria's limit, and theta = 2 s at s = 1).

The 4b word is a sign test (omega^2 < 0 where form B has omega^2 >= 0) and a bounded / unbounded test. A positive
factor of 2 in theta changes neither, only the printed rate. No line, threshold or word definition moves.

## D2 (POST-RESULT, the symbolic MUTATE twin only; no word of the lane changes)

**What happened.** After the primary symbolic and numeric runs had printed every word, the first symbolic MUTATE run
crashed in item 7 (`NotImplementedError` inside sympy's `series`). Its output is kept, with paths shortened, as
`can2_symbolic_MUTATE_run1_defect.out`. The crash came from the mutated tidal-norm term: `christ` inverted the metric
with `gm.inv()`, which sympy could not expand in eps.

**The fix (code only):**
- `christ` now takes the exact inverse already built for the wave (`gmi`);
- `second_order` falls back to Taylor coefficients by differentiation where sympy's `series` refuses.

Neither path is reached by the primary (unmutated) run. That run was re-executed with the final code, and its `.out`
is identical to the first run's apart from the timing line.

**Result of the fixed twin:** the mutated principal coefficient is nonzero for both polarizations (7a FAILS), 7b also
fails, item 7 flips to FAILS LOCALLY, exit 1, as the criteria require. A crash is not a word flip, so the twin had to be
fixed and re-run.

## D3 (POST-RESULT additions requested by the lead session; committed alone before any D3 number; no frozen word moves)

The lead session relayed two requests after the result had been pushed (origin 2bb803f895):
- the owner's final-mile plan: check C5_health's v4 defect;
- the outside model Neon: two defects it now claims for its own screen.

All four rows below are added as **D3 rows**. They are printed beside the frozen words and never change them. Item 4's
FAILS stands as frozen.

**D3a: the C5 v4 check, scalar propagation speed (word for this row only).**
- The defect in C5_health (`covariant_push_2026_10_22/C5_health/README.md`): in AeST + gamma_L the scalar gets
  omega^2 ⊃ L*^2 k^4 with no k-dependent kinetic term, so the group speed is unbounded (no cone).
- Here: CAN1's copy of X14's disp (as 4b), large-k limit of omega^2 / k^2:
  - (i) Minkowski: rho0 = 0, mu_K = 0 and P9;
  - (ii) homogeneous P0 = 0 with rho0 > 0: Theta = theta_eff(k), mu_K = 0 and P9;
  - (iii) static radial background in the WKB reading: P0 != 0, local Theta = G_PiPi / gamma_L = f''(u) with
    f(u) = u^6/(1+u^4), u = L*|Pi|/|P|, M_L, M_T >= 1 from the background, rho0 > 0.
- Words: **NO UNBOUNDED SCALAR SPEED** iff lim_{k->inf} omega^2/k^2 is finite on (i)-(iii), with sup_u f''(u) finite;
  otherwise **UNBOUNDED SCALAR SPEED (C5 v4 DEFECT)**.
- Printed: c_s^2 on each, the numbers for a cosmic rho0 (Omega_c rho_crit, mu_K 0 and P9) and for a galactic
  rho0 = 0.01 Msun/pc^3.

**D3b (information, Neon's defect 1): the void UV Hadamard rate.** sympy limit of 4b's omega^2 at M = 1,
Theta -> 2, k -> inf, compared with Neon's -K|rho0| k^2/(mu_K^2 + L*^-2). **MATCHES** or **DIFFERS**, printed. It is
the 4b failure already graded; this row only compares formulas.

**D3c (information, Neon's defect 2): convexity in P of the static integrand.**
- e(D, p) = K W(p) + U(D, p), U = (p^2/2) f(L* D/p), p = K|P|, in units a0 = 1.
- The 2x2 Hessian in (D, p) is evaluated on a grid: u = L*D/p from 1e-3 to 1e3, p/a0 from 1e-4 to 0.999, and L* in
  units where a0 L* is canonical / alt (U is homogeneous, so only u and p/a0 matter).
- Printed:
  - **CONVEX** iff the minimum eigenvalue is >= 0 everywhere, otherwise **NON-CONVEX**, with where it fails;
  - U_p / p at u^4 = 3 (Neon: -0.65), next to K W'(p)/p = a0/(a0 - p) >= 1;
  - whether h(p) + U_p stays > 0 (the p equation keeps its sign).

**Scope statement (added on request):** CAN2 addresses form B's rules 1-4 (the action) only. It claims nothing about
rule 6 (nor rule 5): CAN1 items 5 and 6 are carried as NOT PRODUCED.

Neon's |P|-free alternative, G(Pi) = Pi^6/(b^4 + Pi^4), is graded in a separate lane (SBC1), not here.
