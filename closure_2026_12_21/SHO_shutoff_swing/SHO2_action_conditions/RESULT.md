**NO-SELECTION.** The action's own conditions do not fix where the law ends.

**A stronger result for the action as adopted: it does not allow an end at all.** In the adopted (P, W) form every law
has Delta = infinity, so P1 cannot be satisfied inside it (section A3). The offset reading needs a different action.

Information only. Adopts nothing, moves no gate word. kappa = 1/2 is FITTED, 5.41 is FITTED. Footings (canonical, alt)
are never pooled. Not blind: the scratch numbers in section 2 of the frozen criteria were known. No departures.

## Conditions and verdicts

| condition | premise | what comes out | verdict |
|---|---|---|---|
| A1 static health | single potential; mu > 0, d(x mu)/dx > 0, convex energy | every X and every return width survives; the reachable Delta are exactly the open half-line above 2[x1 - ln(1+x1)] for a law kept up to x1 | NO-SELECTION |
| A2 clock health | acceleration stiffness between 0 and 2 (derived below) | a law that ends has negative stiffness on the way back; Delta must be infinite | MISS (kappa = 0) |
| A3 adopted (P, W) form | P enters as P.A - W(K\|P\|), W at rest at P = 0 | no finite Delta for any W; with any number of such auxiliary fields, P1 leaves no boost | MISS (kappa = 0) |
| B causality, one field | c_T^2 = 1, c_L^2 = 1 + x mu'/mu | above 1 at every field already for the adopted law; as a cap at 2 it moves the lowest Delta by less than 1 | NO-SELECTION |
| B causality, clock field | front speeds as in CONE1 | independent of x and of mu | NO-SELECTION |
| C phase balance | dark energy in the law phase; lower energy wins | law off BELOW the wall: g_N = 53.79 a0 at kappa = 1/2. W4-24 confirmed, mixtures included | WRONG-SIGN |
| C balance plus a second condition | flux balance and P1 together | only solution x = 0 with zero vacuum energy; no other second condition found in the action | NO-SELECTION |
| D budget J(X) = 0 | sector Lagrangian vanishes at the end | the same statement as P1; as a positivity bound it is one inequality in (kappa, X) | NO-SELECTION |
| D energy conditions | stress tensor of the sector | local energy density never drops below the vacuum value, for the uncut law too | NO-SELECTION |
| E second scales | c^2/L*, c^2 mu_K, vacuum scale | 1.4e9 / 1.1e9 a0 and 3.1e13 / 2.6e13 a0 (canonical / alt); vacuum scale has no solution | MISS |
| F auxiliary-field form | A3, generalised | see A3 | MISS |

MISS is used for A2, A3 and F because they give one fixed value, kappa = 0, outside the window.

Words refer to the listed conditions only. This is not a theorem about all possible physics.

## Premises

1. Static weak field, x = g/a0, flux y = x mu(x). Energies are in units a0^2/(8 pi G).
2. Adopted law mu = x/(1+x).
3. P1 (new postulate, not in the adopted action): the sector carries zero energy where gravity is Newtonian.
4. P2: its zero-field energy is the dark energy. With P1: 8 pi/kappa^2 = Delta = 2 Int_0^inf x(1-mu) dx.
5. A2, A3, B, C and D each add the premise named in their section.

Lean certifies that conclusions follow from premises. It does not certify the premises.

## A1. Static health

The static energy density is F(x) with F' = 2 x mu. In a field direction the two second derivatives are F'/x = 2 mu
(across) and F'' = 2 d(x mu)/dx (along). Health is mu > 0 and d(x mu)/dx > 0.

**Sharp end.** At X the flux jumps up from X^2/(1+X) to X. The energy gets an upward kink, so it stays convex. Every
X > 0 is allowed. Delta = 2[X - ln(1+X)] =: gap(X) (`integral_simple`).

**Smooth end.** Let T be a C-infinity step (0 for t <= 0, 1 for t >= 1) and

    mu(x) = 1 - [1 - T((x - x1)/w)] / (1 + x).

1. mu = x/(1+x) up to x1 and mu = 1 beyond x1 + w (`fam_agree`, `fam_end`). It is C-infinity (`fam_smooth`).
2. mu' = (1-T)/(1+x)^2 + T'/(w(1+x)) >= 0, 0 < mu <= 1, and d(x mu)/dx = mu + x mu' > 0 (`fam_hasDeriv`, `fam_healthy`).
3. Delta = gap(x1) + 2w Int_0^1 h(x1 + w t)(1 - T(t)) dt with h = x/(1+x) (`fam_isDelta`).
4. The second term is continuous in w, zero at w = 0, and grows at least linearly (`extra_continuous`, `extra_lower`). By
   the intermediate value theorem it takes every positive value.

**Theorem `no_selection`.** For every x1 > 0 and every D > gap(x1) there is such a law with Delta = D exactly.

**Converse `delta_lower_bound`.** A continuous law with mu <= 1 that follows x/(1+x) up to x1 has Delta > gap(x1): the part
up to x1 gives gap(x1), the rest is not negative, and continuity makes it positive. **`attainable_iff`** joins the two.

**kappa window (`kappa_window_no_selection`).** For every kappa in (0, 0.713], which contains [0.47, 0.71], a healthy
C-infinity law equal to x/(1+x) up to 28 a0 has Delta = 8 pi/kappa^2.

**The matching point cannot be 30.** gap(30) = 53.1 caps kappa at 0.688, so 30 a0 cannot cover the window. The largest
matching point that reaches 0.71 is just under 28.31 a0.

**Tail exponents.** For 1 - mu ~ x^-n, health allows every n > 0. Delta is finite only for n > 2. Checked numerically; the
exponent statement is not certified in Lean.

**A bound that data can use (`kappa_half_needs_end_before`).** Under P1 and P2, if the law holds unchanged to 54.3 a0 with
no negative boost, then kappa < 1/2. In general kappa < sqrt(8 pi / gap(x1)):

| law verified up to (a0) | 10 | 20 | 28 | 40 | 54.28 | 62 | 100 |
|---|---|---|---|---|---|---|---|
| kappa below | 1.286 | 0.861 | 0.714 | 0.589 | 0.500 | 0.466 | 0.363 |

No data on record test this range (K090).

## A2. Health of the clock field

Premise: the law sits in a function of the clock's acceleration, and the clock has the usual extrinsic-curvature kinetic
term with a positive coefficient. In khronometric form the Lagrangian is (1/16 pi G)[K_ij K^ij - lambda K^2 + R + a_i a^i
stiffness], with the stiffness read from the law's second derivatives.

1. Along the field the stiffness is a_L = 2 d/dx[x(1-mu)]. Across it, a_T = 2(1-mu).
2. For a short wave with lapse f, curvature mode z and shift B the quadratic action is
   3z'^2 + 2z'k^2B + k^4B^2 - lambda(3z' + k^2B)^2 + k^2(4 f z + a f^2 + 2 z^2).
3. Eliminating B gives 2(3 lambda - 1)/(lambda - 1) z'^2 (sympy check A2a, not in Lean). Eliminating f gives
   -2 k^2 z^2 (2-a)/a (`lapse_elimination`).
4. With a positive kinetic term the squared speed is positive only for 0 < a < 2.
5. a_L < 2 is ellipticity again (`stiffness_split`). a_L > 0 is new: the boost x(1-mu) must keep rising.
6. A law that ends must bring the boost back to zero, so a_L < 0 somewhere. If a_L >= 0 everywhere and there is a boost at
   some x0, the boost stays at least its value at x0, and the integral diverges (`clock_health_no_finite_delta`).

The adopted law gives a_L = 2/(1+x)^2, healthy at every field.

**Limits.** This is the short-wave form without mixing into the background field. In the adopted action the L* term adds
stiffness, so the instability needs wavelengths above about 2 pi L* sqrt(|d'|/2), where d' is the slope of the boost. For
the kappa = 1/2 family member above that is about 19 pc (canonical) or 20 pc (alt), against kiloparsec-size regions
around a 1e11 solar-mass galaxy. Near a single star the region is too small for it.

## A3 and F. The adopted action does not allow an end

QX17 records the action every lane solved, equation (A): the law enters as P.A - W(K|P|) with P an independent field. For a
uniform static field the charge Pi is zero, so the L* term drops out.

**Theorem `PW_action_no_finite_delta`.**

1. The P equation is w(p) = x, where p = K|P|/a0 = x(1-mu) is the boost and w is the slope of W in units of a0.
2. At rest w(0) = 0, and w is continuous there. So some delta > 0 has w(p) < 1 for all p < delta.
3. For x >= 1 the equation needs w(p) = x >= 1, so p >= delta.
4. The boost never falls below delta, and Int x(1-mu) dx diverges.

W is arbitrary: convexity is not used, and the solution branch may jump. In words: one value of P would have to answer to
two accelerations. For the ending law at kappa = 1/2, K|P| = 0.491 a0 at both x = 0.96 and x = 54.27. The adopted law meets
the premise (`adopted_law_solves_PW`) and has no finite Delta (`adopted_law_no_finite_delta`).

**Theorem `auxiliary_max_no_boost`.** Let the law's Lagrangian be a maximum over any number of auxiliary fields that couple
linearly to the acceleration (QX17 K0 is the one-field case).

1. A maximum of straight lines is convex in x.
2. P1 needs the Lagrangian to stay bounded above.
3. A convex function bounded above on [0, infinity) never rises, so mu >= 1: no boost anywhere.

**Ways out, all changes of the adopted action:**
- put the law in a function J of the acceleration alone, with no P (then A2 applies);
- let W be singular or many-valued at P = 0;
- add a field with a different coupling.

**Prior art in the repo.** K260 and K265 found the same kind of obstruction (a boost that returns to zero loses clock
convexity) in two other actions. No register row was found that states it for the adopted action.

**On the printed action.** FINAL_THEORY section 1 prints both J(Y) and P.A - W. QX17 already recorded that as an erratum:
form (A) is the theory. This matters here because the J form alone permits an end and form (A) does not.

## B. Causality

**One Lorentz-invariant field.** Take L = -F(s) with F' = mu(sqrt s). Expanding to second order around a field x gives a
time and cross-field coefficient mu, and a coefficient mu + x mu' along the field. So c_T^2 = 1 and c_L^2 = 1 + x mu'/mu
(`speed_ratio`; expansion checked in sympy).

- Hyperbolic exactly when A1 holds.
- For the adopted law c_L^2 = (2+x)/(1+x): 2 at low field, 1 at high field, above 1 throughout (`speed_ratio_adopted`). A
  strict speed-of-light rule is broken by the law itself, not by its end (CNG1).
- As a weaker rule, ask that the end is never faster than the law's own low-field value, c_L^2 <= 2. Then mu/x cannot rise,
  and the steepest return is mu = x/(1+x1). The lowest Delta is gap(x1) + 1 - 2/(3(1+x1)) (integral checked numerically,
  not in Lean). X shifts by about 0.5 a0.
- `kappa_window_no_selection_capped`: every kappa in (0, 0.711] is reached under this cap by a law equal to x/(1+x) up to
  18 a0. The 18 comes from a loose slope bound in the proof (8, true value 2.00).

**Clock field.** CONE1 found front speeds that depend on eta and gamma_L, not on x or mu. They cannot see X. Cited, not
recomputed.

## C. Phase balance

Newtonian phase: E_N = x^2. Law phase carrying the dark energy: E_L = x^2 - gap(x) + V, V = 8 pi/kappa^2.

**Field along the wall (same x on both sides).** E_L - E_N = V - gap(x). gap rises strictly, so the law has the lower energy
exactly for x > X with gap(X) = V (`law_on_above_fixed_field`). At kappa = 1/2, X = 54.28.

**Field through the wall (same flux y).**

1. Compare E - 2yx, each phase at its own minimum. The Newtonian phase sits at x = y.
2. The law phase sits at u with y = u^2/(1+u) (`law_branch_minimises`).
3. The difference is V - 2 Wall(u), Wall(u) = u - ln(1+u) - u^2/(2(1+u)^2) (`flux_balance_identity`). This is W4-24's
   condition, reached independently.
4. Wall' = u^2(2+u)/(1+u)^3 > 0, so the law wins exactly above the wall (`law_on_above_fixed_flux`).
5. At kappa = 1/2: u = 54.77 and g_N = 53.79 a0. Lean certifies that the law is off for every g_N up to 53.0 a0
   (`law_off_below_53`).

**Mixtures.** The convexified energy, built numerically with no closed form, is Newtonian below 53.79, mixed between 53.79
and 54.77, and the law above. Mixing widens the wall and does not turn it round. Numerical, not in Lean.

**Why the sign is wrong.** The boost lowers the static energy more the stronger the field, while the vacuum energy is a fixed
cost. Only strong fields can pay it. Taking the HIGHER energy instead gives the law below X and Newton above. That is the
P1 sharp-end law, and it is convex, but as a phase choice it sits at an energy maximum.

**Two conditions for kappa and X.** Balance alone is a curve: every V > 0 has its balance point (`balance_is_a_curve`).

| second condition tried | outcome |
|---|---|
| P1, equal to same-field balance | with flux balance forces u = 0 and V = 0 (`balance_and_P1_incompatible`) |
| equal second derivatives | law 2 - 2/(1+x)^2, Newton 2: never equal |
| end of a branch (spinodal) | none, both branches are convex |
| filling fraction, dust pressure | set by the environment, not by the action |

## D. Stress and energy budget

Varying the lapse in L(a), with a the acceleration, gives the energy density -L + a L_a + div(L_a) (checked for two test
functions in sympy). In units a0^2/(8 pi G) this is

    V - gap(x) + 2 x^2 (1 - mu) + (phantom-mass density).

- For the adopted law the first three terms equal V + 2 ln(1+x) - 2x/(1+x) >= V (`energy_density_never_used_up`). **The
  vacuum energy is never used up.** V - gap(x) is a Lagrangian density (a sideways pressure), not the energy density.
- The phantom part is positive around a point mass whenever mu rises with x.
- J(X) = 0 is V = gap(X), which is P1 for a sharp end. It is not independent.
- As a positivity demand (J >= 0 wherever the law acts) it reads V >= gap(X), one inequality for two unknowns.
- The dominant energy condition in a uniform field, without the phantom part, fails above x = 108.9 at kappa = 1/2. This is
  another inequality, already met by any law that ends as P1 asks. Around a mass the phantom part, larger by about
  c^2/(g r), removes it.

## E. Second scales

| quantity | canonical | alt |
|---|---|---|
| c^2/L* (L* = 21.7 / 22.9 pc) | 1.43e9 a0 | 1.12e9 a0 |
| c^2 mu_K (1e9 per Mpc) | 3.1e13 a0 | 2.6e13 a0 |
| products of the two with powers 0, 1/2, 1, 2, both signs | 0 of 48 in 28.3 to 61.0 | 0 of 48 |
| (c^2/L*)^(1/6) in units of a0 | 33.6, kappa 0.647 | 32.2, kappa 0.662 |

- The sixth root lands in the window. Nothing in the action asks for that power, L* is a lower bound rather than a value,
  and 1/5 and 1/7 were tried as well. It is a menu hit at chance level.
- c^2 sqrt(Lambda), c H and c sqrt(G rho_DE) are q sqrt(Delta) a0 with q <= 1. X = q sqrt(gap(X)) has no solution, because
  gap(X) < X^2 (`vacuum_scale_not_the_end`). Numerical values of these scales in a0 contain kappa and cannot be used.
- X = Delta gives X = 2.51, kappa = 3.16: MISS.

**Count.** 96 products, 6 roots and 4 vacuum-scale readings: 106 trials. With that many, a window hit somewhere is close to
certain by chance: 1 - (6/7)^106 is above 0.9999.

## Files and checks

- `SHO2.lean`, `compile.txt`: exit 0. No sorry, no native_decide, no axiom. Every theorem and lemma prints only propext,
  Classical.choice, Quot.sound.
- `SHO2_MUTATE.lean`, `compile_MUTATE.txt`: exit 1. Each of the 24 theorems has at least one error of its own. Some proofs
  also call a mutated earlier theorem, so not every error is independent.
- `sho2.py`, `sho2.out`: 34 of 34 pass, exit 0.
- `sho2_MUTATE.out` (Einstein coupling halved): 5 checks fail, exit 1.

## Limits

- A1 to A3 and C are static and weak-field; walls are sharp.
- A2's premise is a short-wave analysis; the full mode problem around an ending law was not solved.
- `no_selection` covers laws that meet the adopted law up to x1 and stay at mu <= 1. A law with mu > 1 somewhere could have
  a smaller Delta.
- P1 is still a postulate. Nothing here supports or refutes it for an action other than the adopted one.
