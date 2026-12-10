# SKY1 FROZEN CRITERIA — does form B's action produce its own screen (key and length)?

Lane SKY1, 2026-12-10. Carl's decision (2026-12-10): keep pushing on the honest gaps. Committed alone, before any
script or number of this lane. Information only: adopts nothing, changes no gate word. kappa = 1/2, 5.41 and L* stay
POSTULATE-FITTED unless Carl decides otherwise. Footings never pooled. Cold dark energy is a gravitating field
component. DRV1's files are not edited; a patch file `SKY1_SPINE_PATCH.md` is left for the session that owns DRV1.

## 1. The gap and the lead

- DRV1 row S12b = P14 (the screen: Newton inside L*, the law outside) is labelled POSTULATE, "physics not derived by
  the action; MUT2 erratum E2", stated as the Lean structure `P14Screen` (radius form, key r < L*). Row S17 = L* is
  POSTULATE-FITTED (about 25 pc; window 21.8-270.5 / 22.9-270.5 pc in HFX1; HFX1: numerology-level).
- Lead (PNX1, origin e2e2d76101): in the screened regime with the clock free, K(Q) = mu_K^2 (Q - 1)^2 has zero stress
  at Q = 1 and the PN equations are Einstein's. Question: is the screen the clock sitting at Q = 1?

## 2. The action (unchanged; QX17 RESULT.md:21, form (A))

    S = Int sqrt(-g) { [R - 2 Lambda + 2 mu_K^2 (Q-1)^2]/(4K) + P.A - W(K|P|) - gamma_L F(Pi) + lambda n.P } + S_m
    Q = sqrt(-g^mn d_m tau d_n tau), n_m = -d_m tau / Q, A_m = -h_m^n d_n ln Q, Pi = D_m P^m,
    gamma_L = K L*^2 / 2, F = Pi_+^2 / 2 (adopted: Pi^6 blend near 0, equal to Pi^2/2 for Pi >= b), K = 4 pi G (c = 1).

Field equations used: QX17 (E1)-(E4) as printed. No new term is added.

## 3. Read before freezing (not blind)

Record already read: PNX1 RESULT; QX17 (E1)-(E4), K5; QX17C (isolated Sun: extra field = hedgehog G M / L*^2 inside
L*); C6_literal_cassini (Cassini Q2 and planets from the stiffened equation in the Galaxy's field); D10_native_Lstar
(G6 floor 21.68 / 22.85 pc from the stiffened equation); SSG1 (screening cloud lambda = L*/sqrt(2 x0 (x0 + 2)) along
the host field, L*/sqrt(2 x0) across); LSB1 (lone Sun under the adopted blend); HFX1 (L* numerology-level); MUT1's
grader (form B = step at 25 pc; G6 checks S <= 0.02 inside D10's L95); KMS1 (motion screen); MUT2 ERRATUM E2 ("the
action still lacks a covariant definition of the radius the screen uses" — written about MUT2's body-keyed member);
DRV1 SPINE S12b / S17 / G1 / G2 / G6 / G15 rows. No lane on record tested Q = 1 as the screen (grep of KMS1, KSD1,
MUT1, MUT2, HFX1, KFR1, AC15 for Q = 1 / symmetric point: only KFR1's mention of AZ37's exact branch P = 0, Q = 1 with
a geodesic clock).

## 4. Question A (the lead): does the action drive Q -> 1 in a region around a mass?

Five candidate mechanisms (look-elsewhere count 5; a mechanism counts only if it is in action (A) as written):

| id | mechanism | test (sympy, `sky1_derive.py`) | it counts as a mechanism iff |
|---|---|---|---|
| M1 | attractor | linearise the khronon + P equations about Q = 1 on flat space, (i) P0 = 0, (ii) constant background P0 != 0 (1+1 D, plane waves; W, F kept as Taylor coefficients); dispersion relation | some mode of delta Q decays in time (Im omega < 0 for every real k, a damping) toward Q = 1 |
| M2 | phase boundary by energy | static weak-field point mass; held branch (tau = t, Q = 1/N, law on, P at its Legendre value) vs fallen branch (Q = 1, P = 0); the non-GR energy density n n T (QX17 K5) of each | Delta E(r) = E_held - E_fall changes sign at some r > 0 |
| M3 | kinetic-term condition | the coefficients of the quadratic action of M1 as functions of the background (Q, P0, W'', F'') ; K''(Q) | a coefficient changes sign at a background value reached near a mass and not far away |
| M4 | symmetry restoration | is Q -> 2 - Q (K's reflection) a symmetry of (A)? order parameter? | the action is invariant and Q - 1 is an order parameter whose value changes with the environment |
| M5 | a local trigger in the khronon charge | E3's charge rho_Q = J_P/Q + mu_K^2 (Q - 1)/K; on the held branch Q - 1 = -Phi (weak field); on zero charge Q - 1 = -K J_P / mu_K^2 | Q = 1 is forced by a local quantity (density, potential depth, acceleration, clock gradient) inside a region and not outside |

Words for question A (per footing; the derivations here do not depend on the footing unless a0 enters):
- **SCREEN DERIVED (Q = 1)**: some M counts, its region's key is forced, and its boundary scale lands in the gate band
  (section 6).
- **KEY DERIVED / SCALE NOT FORCED (Q = 1)**: some M counts with a forced key, but the scale needs a free constant.
- **NO MECHANISM (Q = 1)**: no M counts; say for each exactly why.
- **NOT EVALUABLE**: a test above cannot be completed.

## 5. Question B: does action (A) itself contain the screen the gates were graded with?

- B1 (sympy): from (E2)-leaves, (1 + gamma_L Pi_+) A + gamma_L D Pi_+ = K W'(K|P|) Phat, linearised about a host field
  x0 = g/a0 (the record's C6 / CQ2 kernel chi/rho = m/(1 - m + q^2 m/2), q = k L*, m = (1 - c^2)/(1 + x0) +
  c^2/(1 + x0)^2): re-derive the pole, i.e. the screening length lambda(x0, direction) in units of L*, and the q -> 0
  limit (the law).
- B2 (record graders, cited, not re-run unless cheap): G1 (C6 Q2 / MUT1 sun_grade), G2 (CQ2 / C6 native; MUT1 g2_grade
  for the step), G6 (D10 native floor; MUT1 pal4 with L95 = D10's floor), G15 (NOT DECIDED). A control may re-run
  MUT1's `evaluate(FORM_B)` for both footings: it must give FRZ1's seventeen words (K0).
- B3: is L* forced by the action? It is forced iff an equation of (A) (E1-E4, Bianchi, FRW, PN) fixes gamma_L in terms
  of a0, c, G, rho_DE, mu_K. Test: (E1)-(E4) and the Bianchi identity hold for every gamma_L >= 0 (QX17's derivation
  is symbolic in gamma_L); any relation would have to come from outside the action (numerology: HFX1 already graded it).
  Printed beside: the action's own lengths for each gate body (1/mu_K over the bracket [198, 8.9e6] / Mpc; r_M =
  sqrt(G M / a0); c^2 / a0; lambda(x0) L*) against the L* window.

Words for question B:
- **KEY IN THE ACTION**: the screen's trigger (Pi_+ switch, grad-div stiffness) and its length come from the term
  gamma_L F(Pi) of (A), and the record's native solvers (not the step) produced the G1 / G2 / G6 grades.
- **KEY NOT IN THE ACTION**: some graded screen property is not produced by (A).
- **SCALE FORCED / SCALE NOT FORCED** for L*.

Lane word (the task's vocabulary): the strongest of A and B, stated with both parts. SCREEN DERIVED would change the
spine row and goes to Carl before anything is adopted.

## 6. Gate rows (cited, graders named)

| gate | grader | what the screen must do |
|---|---|---|
| G1 Cassini / planets | C6 (native), MUT1 sun_grade (step) | Sun Newtonian to the Park / Hees lines; planets: L* >= 9.98 pc (hedgehog) |
| G2 wide binaries | CQ2 / C6 native; MUT1 g2_grade | graded FAILS / FAILS for form B (data want a boost the screen removes) |
| G6 outer globulars | D10 native; MUT1 pal4 (S <= 0.02 inside L95) | L* >= 21.68 / 22.85 pc |
| G15 DR4 label | — | NOT DECIDED |
| G12 / G16 lengths | MUT1 r99 vs LMAX | L* <= 270.5 pc (HFX1 window top) |

Fitted values to compare with: L* about 25 pc (form B); 0.06 pc (MUT1's body-keyed member; not a form B length).

## 7. Controls and MUTATE

- K0: PNX1's T^Q at Q = 1 and charge L_K'(1) = 0 reproduced.
- K1: SSG1's lambda formulas reproduced by B1 (along: L*/sqrt(2 x0 (x0+2)); across: L*/sqrt(2 x0)).
- K2 (if run): MUT1 `evaluate(FORM_B)` = FRZ1's row on both footings.
- MUTATE (sympy): (a) add a friction term -eta chi_t to the khronon equation: M1 must then report damping (the test
  can see an attractor); (b) flip the sign of K(Q) (-mu_K^2): M2's Delta E must change sign somewhere (the test can see
  a boundary).
- Lean (library `SKY1`): the algebraic facts used (held-branch energy terms positive, W at the Legendre point >= 0,
  the point-mass flux r^2 K P increasing, Q -> 2 - Q preserves |d ln Q| only at Q = 1, dust with zero restoring force
  keeps delta Q constant, lambda(x0) algebra). 0 sorry, standard axioms only; a MUTATE twin whose false statements
  must fail. No Lean build while another lane's build runs (check ps).

## 8. By-hand guess (written before any script)

- M1: NO — the khronon here is dust (no c_i term, lambda = 0); delta Q is frozen along the flow (omega = 0), no damping.
  A Lagrangian with no dissipation has no attractor.
- M2: NO — every term of the held branch's n n T is >= 0, so the fallen branch is lower everywhere; no sign change.
- M3: NO — K'' = 2 mu_K^2 is constant; the P sector is convex.
- M4: NO — Q -> 2 - Q is not a symmetry (A_m depends on ln Q).
- M5: NO — on the held branch Q is fixed by the lapse (Q - 1 = -Phi); which branch holds is the clock's initial data
  and holding (rule 6 / P16), not a local trigger.
- Question A: **NO MECHANISM (Q = 1)**. Q = 1 is the fallen clock, the opposite of the law; it is not the screen.
- Question B: **KEY IN THE ACTION / SCALE NOT FORCED**: the screen is the stiffness gamma_L F(Pi) already in (A);
  the native solvers graded G1 / G2 / G6; DRV1's "MUT2 erratum E2" citation belongs to MUT2's member, not form B.
  lambda at the Sun (x0 about 2) about L*/3.5 along the field.
- Lane word guess: **KEY DERIVED / SCALE NOT FORCED** (key from (A)'s stiffness term, not from Q = 1).

## 9. Files

`FROZEN_CRITERIA.md` (this, alone first), `sky1_derive.py` (+ `.out`, `.json`; MUTATE `sky1_derive_MUTATE.out`),
optional `sky1_k2.out`, Lean `SKY1.lean`, `SKY1_MUTATE.lean`, build / axioms / mutate logs, `DEPARTURES.md`,
`RESULT.md`, `SKY1_SPINE_PATCH.md`.
