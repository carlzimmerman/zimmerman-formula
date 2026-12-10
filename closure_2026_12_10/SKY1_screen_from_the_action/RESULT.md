# SKY1 RESULT — does form B's action produce its own screen?

Lane SKY1, 2026-12-10. Criteria `FROZEN_CRITERIA.md` (origin 77900c49de, committed alone first). Departures
`DEPARTURES.md` (D1-D6). Carl's decision (2026-12-10). Information only: adopts nothing, changes no gate word.
kappa = 1/2, 5.41 and L* stay POSTULATE-FITTED. Footings never pooled. Cold dark energy is a gravitating field
component.

## Words

| question | canonical | alt |
|---|---|---|
| A. Is the screen the clock sitting at Q = 1 (PNX1's lead)? | **NO MECHANISM** | **NO MECHANISM** |
| B. Does action (A) contain the screen the gates were graded with? | **KEY IN THE ACTION / SCALE NOT FORCED** | **KEY IN THE ACTION / SCALE NOT FORCED** |
| Lane word (task vocabulary) | **KEY DERIVED / SCALE NOT FORCED**: the key comes from the stiffness term gamma_L F(Pi), not from Q = 1 | same |

In plain words:
- Q = 1 is the fallen clock: the vacuum of K(Q), with A = 0, so the law is off. It is available at every radius
  around every mass, and nothing in the action drives the clock to it or away from it.
- The screen that G1, G2 and G6 were graded with is the action's own stiffness term gamma_L F(Pi),
  gamma_L = K L*^2/2. It is solved natively by C6, D10 and CQ2. P14's radius step is a stand-in, and SKY1's K2 shows
  it reproduces the same row.
- What stays postulated is L*'s value. It is an independent coupling of the action, and no equation of (A) fixes it.

## Question A: the five mechanisms (`sky1_derive.py` -> `sky1_derive.out`, `sky1.json`)

| id | mechanism | finding | counts? |
|---|---|---|---|
| M1 | attractor | Linear (tau, P) dynamics in 1+1 D, Fourier matrix from the Hessian of (A)'s quadratic Lagrangian. (i) Fallen clock (Q = 1, P = 0): det M = -omega^2 (K^2 W2 mu_K^2 + K k^2 + f2 gamma_L k^2 mu_K^2)/K, so omega = 0 (double). delta Q is frozen: it neither returns to 1 nor leaves (Lean `fallen_dispersion_zero`, `dust_frozen`). (ii) Held clock in a uniform field (Q0 = 1/N, A = g, K W'(K P0) = g): M is Hermitian and det M has real coefficients, so the roots come in conjugate pairs (Lean `roots_conjugate`). Every decaying mode has a growing partner, so there is no damping. The action has no dissipation channel, and with c_i = lambda = 0 the khronon cannot radiate. | **no** |
| M2 | energy phase boundary | Held minus fallen non-GR energy density (QX17 K5), static point mass. Every term is positive: (mu^2/2K)(Q^2 - 1) for Q = 1/N > 1; W at the Legendre point, a0^2 [ln(1+x) - x/(1+x)] >= 0; K Pi > 0 because r^2 K P grows (Lean `held_energy_pos`, `W_legendre_nonneg`, `flux_increasing`). For the Sun, from 1 AU to 1 Mpc, K Delta E is in [1.3e-57, 1.5e-38] / [1.4e-57, 1.8e-38] m^-2 at both ends of the mu_K bracket, with **0 sign changes**. The fallen clock is lower everywhere. If energy decided, it would switch the law off everywhere, not inside a region. | **no** |
| M3 | kinetic-term condition | K''(Q) = 2 mu_K^2 is constant. W'' = a0^2/(K (a0 - p)^2) > 0. The only on/off coefficient in (A) is F''(Pi), the stiffness switch at Pi = 0. That is a function of D.P, not of Q (question B). | **no** |
| M4 | symmetry restoration | Q -> 2 - Q is not a symmetry: d ln(2-Q)/d ln Q = Q/(Q - 2), which is -1 only at Q = 1 (Lean `reflection_only_at_one`). A reparametrisation tau -> f(tau) acts multiplicatively on Q, and K(Q) breaks it. There is no order parameter. | **no** |
| M5 | local trigger in the khronon charge | On the held branch, Q = 1/N is set by the lapse: Q = 1 only where Phi = 0, never inside a well, whatever the density, depth or acceleration. On a zero-charge free clock, Q - 1 = -K J_P/mu_K^2, and K Pi > 0 at 1 AU, 1e3 AU, 1 pc and 25 pc. Which branch a region is on is the clock's data and its holding (rule 6 / P16; PNX1: the holding force is not in E1-E4). | **no** |

**Why there is no mechanism, in one line.** Q = 1 means A = 0: it is the law's off state, not a screen of it. The
action selects neither branch locally. Its khronon is dust-like (zero speed), conservative, and on neither branch
does it carry a term whose sign depends on position. PNX1's "Einstein's equations at Q = 1" is the falling clock, and
the record already reads that as GR everywhere (PNX1 regime U).

## Question B: the screen inside the action

**What is graded** (record graders, cited; K2 re-run):

| gate | native solver of (A)'s stiffened equation | step stand-in (MUT1 grader; SKY1 K2, both footings) |
|---|---|---|
| G1 Cassini / planets | C6: Q2 / Park 3.6e-8 at 24 pc; hedgehog G M/L*^2 gives Mars 0.173 of its bound (L* >= 9.98 pc) | PASSES |
| G2 wide binaries | C6 / CQ2: gamma_v - 1 = 8.1e-6 at 24 pc (Newtonian) | FAILS (form B's row; the data want the boost the screen removes) |
| G6 outer globulars | D10: L* >= 21.68 / 22.85 pc (Pal 4, Pal 14) | PASSES (S <= 0.02 inside D10's floor; max S 0.0) |
| G15 DR4 label | — | NOT DECIDED |

K2: MUT1's `evaluate(FORM_B)` gives tally 10 / 5 / 2 / 0 = FRZ1's seventeen words on both footings. On G1, G2 and G6
the step and the native solves give the same words, and the step's G6 line is D10's native floor.

**The key, re-derived (B1; Lean `kernel_q0`, `pole_iff`, `lam_par`, `lam_perp`).** Linearised about a host field
x0 = g_e/a0, the stiffened equation's response is chi/rho = m/(1 - m + q^2 m/2), with q = k L*:
- at q = 0 it is exactly the law;
- its pole gives a screening length lambda = L* sqrt(m/(2(1 - m))): L*/sqrt(2 x0 (x0 + 2)) along the field and
  L*/sqrt(2 x0) across it (K1 = SSG1);
- at large q it tends to 2/q^2, the isotropic hedgehog G M/L*^2 with no quadrupole (C6).

The trigger is the leafwise divergence Pi = D.P (on where Pi > 0) measured against L*. That is a scalar of the
foliation, not a body radius. So for form B, "the covariant key is not defined in the action" is not right. MUT2's
erratum E2 says that about MUT2's body-keyed 12.6 kAU member, not about form B's L*.

**The predicted dependence L*(M, environment).** The action does not predict L*. It predicts the cloud size
lambda = f(x0) L*, which depends on the environment through the host field and not on mass at linear order. Values
at L* = 25 pc (host fields from MUT1's GE constants):

| body | x0 canonical / alt | lambda along | lambda across |
|---|---|---|---|
| Sun (in the Galaxy) | 2.48 / 2.05 | 0.212 / 0.245 L* = 5.3 / 6.1 pc | 0.449 / 0.494 L* = 11.2 / 12.3 pc |
| wide binary | 2.03 / 1.68 | 6.2 / 7.1 pc | 12.4 / 13.6 pc |
| Pal 4, high host field | 0.74 / 0.65 | 12.4 / 13.5 pc | 20.6 / 22.0 pc |
| Pal 4, low host field | 0.014 / 0.012 | 107 / 112 pc | 151 / 159 pc |

At Pal 4's low host field the cluster's own field (about 1e-11 m/s^2 at 20 pc) exceeds the host's, so the linear
reading fails there. D10's nonlinear solve governs, and it gives the floor.

**Against the fitted values.**
- Form B's L* of about 25 pc is the coupling, inside its window [21.8, 270.5] / [22.9, 270.5] pc (HFX1).
- The physical cloud at the Sun is 5-6 pc along the field.
- MUT1's 0.06 pc is a different member's body-keyed edge, not a form B length. To place the action's own cloud there
  at the Sun would need L* of about 0.28 pc. That breaks G6 by about 80x, consistent with ARA6's factor of about 244
  for DR4's L*.

**Is L* forced (B3)?**
- No. gamma_L is an independent coupling: QX17's E1-E4 and their Bianchi identity hold for every gamma_L >= 0, and
  no equation of (A) relates it to a0, c, G, rho_DE or mu_K.
- The action's other lengths: 1/mu_K in [0.112, 5051] pc (the bracket contains the L* window); r_M(Sun) 0.039 /
  0.035 pc; r_M(Pal 4) 6.7 / 6.1 pc; c^2/a0 of about 3e10 pc.
- mu_K L* = 1 is allowed but would be a new postulate. HFX1 graded such ties NUMEROLOGY-LEVEL.

## Controls and MUTATE

- K0 (PNX1's Q = 1 facts): PASS. K1 (SSG1's lambda): PASS. K2 (MUT1 form B row): PASS on both footings.
- MUTATE (`sky1_derive_MUTATE.out`), both bite:
  - (a) friction -eta chi_t gives a decaying root and breaks conjugation symmetry in both M1 cases;
  - (b) with K(Q) flipped, Delta E changes sign, first at 0.33 / 0.36 pc for mu_K = 8.9e6/Mpc (none at 198/Mpc).
- Lean (`fable_independent_2026/lean_2026/SKY1.lean`, 11 theorems):
  - `lake env lean SKY1.lean` exit 0 (5.9 s, peak RSS 5.8 GB, Mathlib import);
  - 11/11 `#print axioms` = [propext, Classical.choice, Quot.sound];
  - 0 sorry;
  - twin `SKY1_MUTATE.lean` exit 1, all four mutants fail (positive cold-dust energy at Q = 1/2; reflection at
    Q = 1/2; x(x + 1) in lambda_par; W < 0 at u = 1).

## Against the by-hand guess

- Right on every M (all NO), on question B's word, and on lambda at the Sun of about L*/3.5. The computed value is
  L*/4.7 canonical and L*/4.1 alt along the field; the guess used x0 of about 2.
- Not anticipated: the test-field conjugate pair in M1 case ii. Read alone (metric fixed, frozen coefficients), it is
  a gradient instability of the held clock. SKY1 makes no health claim (D1): the record's coupled H2 analysis gives
  omega^2 > 0 with the screen on. Whether a held clock about a galaxy background (P0 != 0) is stable with gravity
  coupled remains open on record (DOF1 section 4). A follow-up could compute that coupled spectrum.

## Proven / assumed / not claimed

- **Proven** (sympy, Lean for the algebra):
  - Q = 1 is not an attractor, not an energy minimum restricted to a region, not a symmetric phase, and not set by a
    local trigger;
  - the stiffened equation's linear kernel and lambda(x0) are as stated;
  - MUT1's grader reproduces form B's row.
- **Assumed**:
  - M1 is 1+1 D, test field, WKB at a point;
  - M2 uses the weak field and the Newtonian Phi in Q;
  - the native gate numbers are the record's (C6, D10, CQ2), not re-run;
  - D10 used the C4-literal two-sided grad-div stiffness. The adopted F is one-sided with the Pi^6 blend, which
    equals it for Pi >= b (QX17D: every graded static row sits there).
- **Not claimed**:
  - that L* is derived (it is not);
  - that the held clock is healthy or unhealthy about galaxy backgrounds;
  - any change to a gate word or spine count. The spine proposal (`SKY1_SPINE_PATCH.md`) needs Carl's decision.

## Files

- Lane files: `FROZEN_CRITERIA.md`, `DEPARTURES.md`, `RESULT.md`, `SKY1_SPINE_PATCH.md`.
- Script and outputs: `sky1_derive.py` -> `sky1_derive.out`, `sky1.json`; run 1 `sky1_derive_run1.out`; MUTATE
  `sky1_derive_MUTATE.out`, `sky1_MUTATE.json`.
- Lean logs: `sky1_build.out`, `sky1_axioms.out`, `sky1_mutate_lean.out`.
- Lean sources: `fable_independent_2026/lean_2026/SKY1.lean`, `SKY1_MUTATE.lean`.
