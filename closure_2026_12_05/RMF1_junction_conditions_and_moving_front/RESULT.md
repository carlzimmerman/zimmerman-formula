# RMF1 result: the junction conditions of form B's action, and the moving front

kappa = 1/2 and 5.41 FITTED. Footings never pooled (canonical a0 = 9.3603e-11, alt 1.1312e-10 m/s^2). Rule 6 and P9
stay ADOPTED. Cold dark energy is a gravitating field component, never a particle. **This lane adopts nothing, changes
no gate word, and neither derives rule 6 nor the theory.** Every word below carries the assumptions S1-S6 of
`FROZEN_CRITERIA.md` section 0 (piecewise-smooth fields, a corner class with tau continuous, metric C^0 with Israel
matching, PN stiffness-only harness for item 2, a steady locally planar front at R_k for item 3).

- Order on record: INVENTORY.md (943ac6ddd1); FROZEN_CRITERIA.md alone (6871f42891); DEPARTURES D1 alone (ca29dc84b6);
  scripts and Lean (9ef2c468bf); outputs (f6ee90a8b8); this file.
- Not blind (disclosed in the criteria): the expected words for items 2 and 3a were sketched by hand before freezing.
- Run: `rmf1.py` exit 0, 33 s, under 0.7 GB; twins `--mutate T1|T2|T3`; Lean main exit 0, twin exit 1
  (`run_commands.txt`).

## The words

| item | canonical | alt |
|---|---|---|
| 1 junction set | DERIVED, machine checks C1a-C1e all residual 0 | same (footing-free) |
| 2 SHK1's closures | **THE ACTION FIXES NEITHER** | same (the harness has no a0) |
| 3a front, CKC1's held state | **A FRONT EXISTS BUT THE PRICE STANDS** (cost / budget 5.653-128.6; relativistic change of relative size <= 3.3e-6; payable 0 of 8) | **A FRONT EXISTS BUT THE PRICE STANDS** (10.62-241.5; <= 3.3e-6; 0 of 8) |
| 3b front, the action's own standing state at P9 | **NO FRONT SATISFIES THE JUNCTION CONDITIONS (charge)** | same |

Over both footings: 0 of 16 cells payable, as CKC1 found.

## 1. The junction conditions the action implies (timelike Sigma, unit normal N)

Derived from the field equations integrated across Sigma, stationarity under displacements of Sigma, the metric
equation with the contracted Bianchi identity, and finiteness of the action.

**The list.**
- **J-tau1, the clock is continuous: [tau] = 0.** If tau jumped across a timelike Sigma, d tau would carry
  [tau] N delta_Sigma with N spacelike, so Q^2 = -g^{mn} d_m tau d_n tau would contain -[tau]^2 delta^2. The gradient
  would be spacelike on Sigma: no clock there, and the action would be undefined. So a phase jump is outside the
  action's configuration space.
- **J-tau2, charge: [J^m N_m] = 0**, J^m = n^m rho_Q - lambda P^m / Q (from E3). With a surface layer of charge
  sigma_Q, the layer's own continuity equation replaces it (d_a(sigma_Q u^a) = -[J.N]).
- **J-tau3, phase (implied by J-tau1):** the tangential derivatives of tau are continuous. Across a front moving at
  speed s this is the Bernoulli condition (C1c): [h + w^2/2] = 0 with w = v - s. That is exactly SHK1's closure-B jump
  s[v] = [v^2/2 + h].
- **J-P (from E2 in conservative form): [N (1 + gamma_L F'(Pi))] = 0** across Sigma's trace on each slice. In unitary
  gauge the P sector is -N sqrt(h)(Pi + W + gamma_L F) up to a total divergence. Its P-variation is
  D_i[N(1 + gamma_L F')] = N K W' P-hat_i (C1e). Finiteness of gamma_L F(Pi) forbids a positive delta in
  Pi = D.P. A negative delta (a jump down of P's normal component) costs nothing, because F = 0 for Pi <= 0. So a
  polarization surface layer of one sign is allowed: the "skin" of OUT1. In the PN harness this condition is the
  identification h = F'(Pi) = Q - 1 up to one constant per slice. It is met identically and adds no condition of its
  own.
- **J-lambda:** n.P = 0 on both sides. lambda has no derivatives, so it gives no condition and may jump.
- **J-g (Israel):** [h_ab] = 0 and [K_ab] - h_ab [K] = -2K S_ab. The only surface stress the action can supply is the
  polarization layer of J-P. That layer is dust-like: surface energy density equal to the jump of P_N, with zero
  surface stress, because F, F' and the gamma terms vanish on it. On it, [Q] = 0 is assumed, so that products stay
  defined.
- **J-T, energy and momentum:** with S_ab = 0, [T_mn N^m] = 0. Its normal-normal part is the momentum jump
  [Pi w^2 + p] = 0. Its tangential timelike part is the front-frame energy. That part equals J^N d_T tau (C1b), so it
  is automatic once J-tau1 and J-tau2 hold. For a barotropic medium it is the same Bernoulli condition (C1d). With a
  layer, the thin-shell equations hold: D_a S^a_b = -[T_mb N^m] and S^ab K-bar_ab = [T_NN].

**In SHK1's PN variables** (Pi, v, h = F'(Pi), p = Pi h - F, w = v - s), with no layer, three conditions:
[Pi w] = 0, [Pi w^2 + p] = 0 and [h + w^2/2] = 0. All three Noether laws (charge, momentum, energy) hold together.
A weak extremal keeps every Noether current, and that is what this set says.

**Null Sigma.** A jump of d tau along a null normal l keeps Q finite. The conditions are [J.l] = 0 plus the
Barrabes-Israel null-shell conditions. DOF1 found that only the tensor modes have null characteristics (c_T = c), the
khronon has omega = 0, and P and the lapse are constraints. So a null corner is GR's impulsive wave with the clock
continuous. It cannot be the clock's front, which moves at v ~ 1e-3 c.

**Spacelike Sigma** (an instantaneous change). The canonical data must be continuous: charge density, energy and
momentum densities, and the metric's (h, pi). This is STP1's statement that "every field's canonical data are
continuous" at a count step. The switch then costs CKC1's U1 state-function difference with nowhere to put it. The
constraints on the new slice (P, lapse) have unique solutions where W and F are strictly convex.

## 2. Which closure the action selects: THE ACTION FIXES NEITHER

**What the jump set excludes in each closure.**
- **Closure A (charge + momentum)** drops J-tau1. The clock's phase jumps, which SHK1 measured ([theta] up to 0.017).
  The gradient is then spacelike on the shock. Closure A is not a corner of the action.
- **Closure B (charge + Bernoulli)** keeps the clock continuous but drops J-T's momentum. With the metric dynamical
  and no surface stress, E4's contracted Bianchi identity forces [T_mn N^m] = 0. B's momentum source therefore
  violates the metric equation's junction. The only layer the action allows is a dust-like polarization layer. In a
  steady planar front, with no gravity resolved across it, that layer cannot absorb the source.
- Each closure is a weak solution of a reduced system with an admissibility rule brought in from outside: A by
  viscosity, B by single-valuedness.

**The deciding equation** (identity, residual 0, `rmf1.out` item 2). On any charge + momentum jump of a barotropic
medium:

    [h + w^2/2] = Integral_{V1}^{V2} (chord(V) - p(V)) dV,      V = 1/Pi.

The chord is the Rayleigh line through the two states. The action's corner needs this to vanish: an **equal-area**
(Maxwell) jump.

**Count.** Three equations; unknowns are the downstream Pi, the downstream v and s for a given upstream state. The
trivial root always exists. A nontrivial root exists if and only if the isentrope p(V) is not convex between the two
states. For strictly convex p(V) the chord lies above p everywhere between the endpoints, the area is positive, and
there is no corner (Lean F4 certifies the pointwise sign step).

**Convexity tests** (computed):

| function | result |
|---|---|
| C2a W(p) on [0, a0) | W'' = a0^2 / (K (a0 - p)^2) > 0: strictly convex. W enters algebraically, so the Legendre map P(A) is unique and P has no corner from W |
| C2b the law's static Lagrangian in y = \|grad Phi\| | L'' = y (y + 2 a0)/(a0 + y)^2 > 0 for y > 0: no corners in the potential |
| C2c blend f | f = (122363904/44610575) q^6 on [0, 1/2] (RTS1's constant), f'(1) = 1. f'' >= 0 on every piece: minimum 0 only at q = 0; 0.0142, 0.0074, 0.0044 on the three band pieces; 1 for q >= 1. f = 0 for q <= 0, which is convex but not strictly |
| C2d harness isentrope p(V) | p''(V) is proportional to 3 f'' + q f''', which is negative on q in **[0.54006, 0.90824]**. That reproduces BL2D3's non-genuinely-nonlinear band [0.540, 0.908] (KA3). Convex elsewhere |
| C2e K(Q) dust sector, m6 row | p''(V) = 3K/(mu^2 V^4) > 0; 35/V^8 > 0: strictly convex, no corner |
| C2f equal-area jumps of the blend | **exist**: 5144 pairs on the 0.001 grid. Low side q in [0.333, 0.996], high side in [0.542, 1.156]; each pair straddles or lies in the band. Widest pair q 0.432 <-> 1.136, mass flux squared 0.388 b-units, w^2/c^2 = 1.68 on the low side and 0.26 on the high side (supersonic into subsonic) |

**What an extremal does instead.**
- Where p(V) is strictly convex (the m6 row; the blend with q <= 0.540 or q >= 0.908 on both sides; the K(Q) dust; the
  law sector), the action has no corner. A smooth solution that reaches a gradient catastrophe has no single-valued
  extremal continuation. The extremal's continuation is the multi-valued (folded) one.
- Inside the blend's band, the action does admit non-dissipative jumps that conserve charge, momentum and energy
  together and keep the clock continuous. These are equal-area jumps, which the record has not run. SHK1's form rows
  break inside that band (BL2D3).
- The admissibility of these jumps (a kinetic relation) is not fixed by the action either. That is not computed here.

## 3. The moving front

**3a, CKC1's held state** (charge held at mu_in = 1.00 / 0.765 per Mpc on the law's layout, at rest). Unknowns: front
speed V, required infall speed u, upstream density n1.

- **Newtonian exact solution** (sympy, through the same jump-set builder):
  - V = u/2, n1 = n2/3 and u^2/2 = e2 = c_in;
  - the infall energy per unit charge must equal CKC1's price exactly;
  - the lab energy residual is 0, and Lean F1 and F2 certify the algebra.
- **Relativistic exact solution** (c = 1; the K(Q) sector's e = (Q - 1)/2 per unit charge holds exactly, C1a):
  - e2 = gamma - 1;
  - V = (gamma - 1)/(gamma beta);
  - n1/n2 = (gamma - 1)/(gamma(beta^2 gamma + gamma - 1)) = 1/3 - beta^2/9 + ...;
  - phase continuity gamma(1 + beta V) = Q2 holds identically;
  - Lean F3 certifies 1 + e2 = gamma from charge and energy.
- **So the price per unit charge is identical relativistically** (c_in). Relativity changes only the speed that
  delivers it, and the budget: (gamma - 1) c^2 = KE (1 + (3/4) beta^2 + ...). The change is **second order in v/c,
  with coefficient 3/4**. A potential-depth term of the same order is bounded by KE_max/c^2.

| cell (footing, log M_b, k) | R_k kpc | cost/KE Newtonian (= CKC1) | cost/B_R relativistic | u_req km/s | V km/s | beta_av | relative change | potential bound | rho2/rho_law (literal) |
|---|---|---|---|---|---|---|---|---|---|
| canonical 9.4 2 | 42.4 | 100.8 | 100.8 | 1764 | 882 | 5.86e-4 | -2.6e-7 | 1.7e-7 | 0.0099 |
| canonical 9.4 3 | 33.2 | 128.6 | 128.6 | 2249 | 1124 | 6.62e-4 | -3.3e-7 | 2.2e-7 | 0.0078 |
| canonical 10.45 2 | 95.0 | 13.42 | 13.42 | 1439 | 720 | 1.31e-3 | -1.3e-6 | 8.6e-7 | 0.0745 |
| canonical 10.45 3 | 74.6 | 17.10 | 17.10 | 1834 | 917 | 1.48e-3 | -1.6e-6 | 1.1e-6 | 0.0585 |
| canonical 10.7 2 | 115.2 | 8.301 | 8.301 | 1371 | 686 | 1.59e-3 | -1.9e-6 | 1.3e-6 | 0.1205 |
| canonical 10.7 3 | 90.4 | 10.58 | 10.58 | 1747 | 874 | 1.79e-3 | -2.4e-6 | 1.6e-6 | 0.0946 |
| canonical 10.9 2 | 134.3 | 5.653 | 5.653 | 1319 | 659 | 1.85e-3 | -2.6e-6 | 1.7e-6 | 0.1769 |
| canonical 10.9 3 | 105.4 | 7.199 | 7.199 | 1680 | 840 | 2.09e-3 | -3.3e-6 | 2.2e-6 | 0.1389 |
| alt 9.4 2 | 42.4 | 189.5 | 189.5 | 2418 | 1209 | 5.86e-4 | -2.6e-7 | 1.7e-7 | 0.0053 |
| alt 9.4 3 | 33.2 | 241.5 | 241.5 | 3083 | 1541 | 6.62e-4 | -3.3e-7 | 2.2e-7 | 0.0041 |
| alt 10.45 2 | 95.0 | 25.22 | 25.22 | 1973 | 987 | 1.31e-3 | -1.3e-6 | 8.6e-7 | 0.0397 |
| alt 10.45 3 | 74.5 | 32.13 | 32.13 | 2514 | 1257 | 1.48e-3 | -1.6e-6 | 1.1e-6 | 0.0311 |
| alt 10.7 2 | 115.1 | 15.60 | 15.60 | 1880 | 940 | 1.59e-3 | -1.9e-6 | 1.3e-6 | 0.0641 |
| alt 10.7 3 | 90.3 | 19.88 | 19.88 | 2396 | 1198 | 1.79e-3 | -2.4e-6 | 1.6e-6 | 0.0503 |
| alt 10.9 2 | 134.3 | 10.62 | 10.62 | 1809 | 904 | 1.85e-3 | -2.6e-6 | 1.7e-6 | 0.0941 |
| alt 10.9 3 | 105.4 | 13.53 | 13.53 | 2304 | 1152 | 2.09e-3 | -3.3e-6 | 2.2e-6 | 0.0739 |

- **The upstream stiffness at P9.** It enters as h1 / c_in = 6.7e-19 (canonical) / 3.9e-19 (alt): negligible.
- **The brief's literal framing** gives the same numbers. Take the upstream speed as the budget's u_av and leave the
  downstream free on the mu_in equation of state at rest. The front then makes a density of only KE_max / c_in of the
  law's, 0.004-0.18, and lands off the layout by exactly CKC1's factor.
- **Reading.** The front satisfies every junction condition and dissipates nothing: the infall's kinetic energy
  becomes stiffness energy. The infall would have to arrive at 1320-3080 km/s (V 660-1540 km/s). The budget gives
  176-627 km/s. The relativistic terms move the ratio by at most 3.3e-6, against a gap of 5.65 to 241.

**3b, the action's own standing state at P9** (the law on: polarization P, charge Pi = rho_law, P = 0 upstream).

**The deciding equation is charge.**
- The polarization part of the conserved charge is N times (D.X + X.D ln N), with X = (1 + gamma_L F')P. That equals
  D.(N X), a slice divergence (C1e, residual 0).
- So the polarization charge inside any surface equals the flux of N(1 + gamma_L F')P through it.
- Just outside the front P = 0, so the enclosed polarization charge is **exactly 0**: bulk Pi plus the negative skin
  layer that J-P allows. This holds at any front speed and at every order in v/c.
- The dust charge crossing the front therefore cannot become the law's charge. It stays as dust on top of the law,
  which counts it twice, or the front carries no flux. The law needs C_law = 9.2-21.4 M_b (canonical) /
  10.2-23.6 M_b (alt) inside R_k; the polarization can hold 0 net.
- This is CPF1's A2 layer and JCL1's section 5.1 seen as a junction condition. It is not new physics.

**Secondary, information.** Suppose the skin layer is ignored and the bulk equations are used alone.
- The energy condition would be payable. The standing state's internal energy per unit charge is
  e_P = (W + gamma_L F)/Pi = 0.48-0.49 v_f^2, which is 0.077-0.196 of KE_max. gamma_L F / W is 2e-8 to 3e-7.
- The momentum condition fails. The polarization's normal stress is a tension, -W(1 - 2e-7 to 3e-7), where the jump
  needs a pressure. Solving forces n1/n2 = -0.99999...
- So within the action at P9 the energy wall is not the obstacle; charge and momentum are.

## 4. What this means for the record's open choices

- **SHK1's closures and limit L5.**
  - Neither closure is a junction of the action. A is the viscous limit and breaks the clock's continuity. B keeps
    the clock but breaks the metric equation's momentum junction.
  - Post-breaking numbers therefore need a rule beyond the action, whichever closure is used. The action does admit
    non-dissipative equal-area jumps inside the blend's band. They are not computed in any run on the record.
  - Possible L5 wording (information, not applied): "Past breaking the action has no corner where the isentrope is
    convex; closure A breaks [tau] = 0 and closure B breaks the momentum junction of E4, so either is a choice beyond
    the action; equal-area jumps across the blend's band are the action's only corners and are not run."
- **JCL1 [E22]** ("Not computed. A relativistic moving-front solution").
  - It now reads **COMPUTED IN THE STATED CLASS**: steady, locally planar, at R_k, metric continuous across the
    front, special-relativistic jumps, CKC1's 16 cells.
  - With CKC1's held state the front exists and the price stands; relativity changes the ratio at relative order
    (v/c)^2, at most 3.3e-6.
  - With the action's own P9 standing state there is no front (charge).
  - Not computed: a front whose surface gravity is resolved (a thin shell in a curved background), non-planar
    curvature terms, and an unsteady front. JCL1's word NOT CONSTRUCTIBLE IN THE MEMBER SENSE is unchanged by this
    lane.
- **Rule 6.** Nothing here adopts or derives it.
  - The result does not license reading rule 6 as a solution of the action in the class computed. A front that lands
    on rule 6's layout either costs 5.65-241 times the infall (3a) or cannot convert the charge at all (3b).
  - It does not license dropping rule 6 either. Rule 6 is adopted as a rule, and the computation says only that the
    action's junctions do not supply it.
  - What would change 3a: a term outside the family that supplies energy. What would change 3b: a term that lets the
    polarization hold net charge with P = 0 outside, i.e. that makes the law's charge not a total divergence.

## 5. What cuts for a derivation of the fold from the action, and what cuts against it, at equal strength

**For:**
1. The action has a complete, covariant junction set. Nothing has to be added to state what a corner is.
2. Inside the blend's band it admits non-dissipative jumps that keep every Noether current and the clock continuous.
   These are fronts from the action's own non-convexity, with no outside rule.
3. In 3a a front satisfying every junction condition exists and dissipates nothing. It fails only on the energy
   supply, not on consistency.
4. In 3b the energy condition is within the infall budget (e_P 0.08-0.20 of KE_max).

**Against:**
1. Neither dissipative closure is an extremal. Every SHK1 number past breaking rests on a rule outside the action.
2. Where the isentrope is convex (the m6 row, the K(Q) dust, the law sector, the blend outside its band) the action
   has no corner. Its only continuation past the fold is multi-valued.
3. 3a's price is unchanged relativistically (identical per unit charge; the budget moves by <= 3.3e-6), 0 of 16 cells.
4. 3b fails on an exact identity: the polarization charge is a total divergence, at every order in v/c.

## 6. Known answers and twins

| check | result |
|---|---|
| KA1 canonical scalar | only the trivial corner: PASS |
| KA2 dust | charge + momentum give only the trivial jump; the sticky shell's loss equals m1 m2 (v1 - v2)^2/(2(m1 + m2)), X14 C9's adhesion loss, residual 0: PASS |
| KA3 SHK1's printed pairs | contained in the jump set: charge and Bernoulli term by term, momentum on the charge equation (D1). BL2D3's band reproduced to 6e-4: PASS |
| KA4 CKC1's price, 16 cells | max relative difference 4.4e-16: PASS |
| KA5 relativistic -> Newtonian | e2 -> beta^2/2, V -> beta/2, n1/n2 -> 1/3, phase identity: PASS |

The twins:
- **T1** (side-1 charge flux flipped) fails KA2, KA3, KA4 and KA5.
- **T2** (downstream pressure flipped) fails KA3, KA4 and KA5.
- **T3** (h's sign in Bernoulli) fails the item-1 checks, KA3 and KA4.

Every graded word in a twin run reads NOT DECIDED.

**Lean** (`RMF1.lean`, Mathlib; exit 0):
- Certified: F1 (e2 = u^2/2 from charge and energy), F2 (V = u/2, n2 = 3 n1), F3 (1 + e2 = gamma) and F4 (the
  pointwise chord-minus-p sign).
- The twin `RMF1_MUTATE.lean` fails all four (exit 1).
- Not certified in Lean: the junction derivation itself, the equal-area identity (an integral identity, checked in
  sympy only), the convexity tables and the per-cell numbers.

## 7. Departures

D1 (ca29dc84b6, committed alone before the script's first commit) is an implementation fix found during development:
- KA3 now compares SHK1's lab-frame momentum jump with the lane's front-frame form on the charge equation; they differ
  by s times the charge jump.
- KA4's cell numbers are taken from the symbolic solution, with a nan guard.

No word, line, cell or input changed.

## 8. Not covered

- Surface gravity across the front: a thin shell in a curved background, with the polarization layer's
  self-gravity.
- Unsteady or curved fronts, and non-spherical collapse.
- The admissibility (kinetic relation) of the equal-area jumps; no run with them.
- Strong field: G9H1's fold inside neutron stars is the same corner problem in a different background, not computed.
- 3b's momentum statement ignores the layer and is information only.

## 9. Compute

- Each run: one process, nice 17, under 0.7 GB, 33 s.
- Memory free was 94 % at start and disk 163 GB.
- `work/` (logs) is git-ignored and under 1 MB.
