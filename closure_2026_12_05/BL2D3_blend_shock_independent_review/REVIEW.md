# BL2D3 review: BL2D2's three information claims, checked by independent routes

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing. Cold dark energy is
a gravitating field component, never a particle. **This lane changes no gate word and adopts nothing**: G8b and its
limit L5 stay as the owner recorded them, and no frozen table is edited. **Footing-independent**: the harness has no
a0. Criteria: FROZEN_CRITERIA.md (d07b2cf521, committed alone). Departures D1 (43b9439cb8) and D2 (27870c1e8c), each
committed alone before use.

## The words

| claim | frozen word | reading under the departures | information reading |
|---|---|---|---|
| C1 grid mode | NOT GRADED (S2) | **STANDS WITH LIMITS** (D2) | the mode is real and the stabiliser removes it; its rate is set by dr, not d(alpha) |
| C2 bounded symbol | **STANDS WITH LIMITS** | same | bounded in K on the stiff side; the soft side is weakly hyperbolic in Eulerian density |
| C3 shock before T_half | NOT GRADED (KNOWN ANSWER) as written; NOT GRADED (b0.8 CONVERGENCE, b0.4 EDGE) under D1 | m6 row: BREAKS BEFORE T_half | every row breaks before T_half; no classical J <= 1/2 exists before T_half in any row |

The two C3 "NOT GRADED" words come from my own estimator. My crossing-time estimate jitters by 0.3 to 0.7 % of t_b
from rung to rung. My frozen convergence line (differences must shrink by 1.8x) and edge line (0.5 % of t_b) were
tighter than that jitter. The margin to T_half is 4 to 5 times t_b in the form rows, so the jitter does not touch
the ordering. I keep the frozen words. The information reading is post hoc.

## C3: does BL3's spherical solution break before T_half? (`moc.py`, `grade_c3.out`, `moc_allx.jsonl`)

**Route.** I wrote my own Massau characteristic lattice for the spherical Eulerian system. It uses Riemann variables
w = v +- phi(Pi), with phi = int c / Pi, and the d = 3 sources -+ 2 c v / r. The blend's phi is inverted exactly
(error <= 2.5e-15; it matches quadrature to 5e-15). The lattice also carries the charge, which gives the material
label and the classical J = Pi_0(a) / Pi. Breaking is the first crossing of two same-family characteristics. Feet are
spaced uniformly in initial acoustic time. The ladder is dtau = 2e-3 ... 2.5e-4, with an x_min edge test. No BL2D2 or
BL3 code was used.

**Known answers** (`moc_ka.out`, `moc_tc.out`):
- KA-a, Burgers through the system (h = Pi^2): t_b error 1.9e-6 (known 0.530516).
- KA-b, Lax's simple-wave breaking time for a gamma = 2 gas: error 1.3e-5 (known 0.848826).
- KA-c, d = 3 homologous expansion, which never breaks: no crossing at any rung for m6 or the blend. Max relative
  error 2.0e-5 (m6, second order) and 1.5e-6 (blend, three rungs; the blend run crosses three of its four f'' pieces).
- Twin TC: a planted Burgers break at 0.1354 reads "no breaking before T_half" and is then found at 0.135409. The
  partner plant at 0.03385 reads 0.033967. The check therefore separates early breaking from late.
- As written, KA-b (its error does not fall monotonically below a 1e-5 floor) and KA-c m6 (2.0e-5 against a 1e-5
  bar) failed. D1 replaced those two lines with 1e-4 bars.

**Results** (finest rung; ladder in `grade_c3.out`):

| row | t_b | family, label, c there | 1 + dln c / dln Pi | T_half (BL3, min over N) | BL2D2 quoted |
|---|---|---|---|---|---|
| form b0.8 | 0.01559 (ladder 0.01559-0.01584) | C+, a 1.194, c 0.61 | -28 (not genuinely nonlinear) | 0.06771 | 0.016 |
| form b0.4 | 0.00951 (0.00948-0.00956) | C+, a 1.092, c 0.41 | -30 (not genuinely nonlinear) | 0.04488 | 0.009 |
| m6 | 0.225545 +- 5e-6 | C-, a 1.1465, c 0.61 | +3.5 | 0.22821 | 0.225 |

Notes on the table:
- BL2D2's dates hold to 2-6 %; its resolution-based proxy fires slightly early, as expected.
- The m6 margin is thin: t_b is 2.7e-3 before T_half, about 500 times the ladder spread.
- The m6 breaking sits at the T_half label (1.144).
- Classical J stays >= 0.54 (m6) and >= 0.69 / 0.71 (form rows) in every region the classical solution still
  covers up to T_half.

**Information, all crossings to T_half** (dtau 5e-4, one rung):
- The form rows' first breaking is not at the T_half point. The T_half labels (1.078 for b0.8, 1.038 for b0.4) lie
  just outside the first shock's characteristic cone at T_half (0.116 against a reach of 0.093; 0.054 against
  0.046).
- A second, C- family breaking reaches those labels before T_half: label 1.08 at t = 0.063 (b0.8), labels 1.04-1.05
  at t = 0.037 (b0.4).
- So in all three rows BL3's J <= 1/2 event happens only where the classical solution has already broken. T0 comes
  later still.
- The substance of C3 holds. One refinement: the form rows break first well inside the stiff side (labels
  1.19 / 1.09). Their T_half point is reached by a second shock.

**What kind of event (not merged):**
- **Loss of hyperbolicity: none.** f'' >= 0 on every piece by exact polynomial minima, and it vanishes only at q = 0
  (`eos_check.out`). So c^2 >= 0 wherever Pi >= 0.
- **Degenerate (sonic) front: the switch itself.** There c ~ Pi^(5/2) -> 0 at a material surface in all three rows.
  No breaking occurs there: every breaking is at label >= 1.04, and t_b does not move with x_min beyond its 0.7 %
  jitter.
- **m6: an ordinary compressive shock.** It is C-, with c = 0.61 and the family genuinely nonlinear.
- **Form rows: a crossing inside a band where the blend loses genuine nonlinearity.** This is new here, and BL2D2
  does not say it. For the blend, 1 + dln c / dln Pi < 0 on Pi / b in [0.540, 0.908]. f'' rises to 6.0 at
  q = 0.52, then falls to a valley of 0.006-0.06 before returning to 1 at q = 1, so c^2 = Pi f'' has a deep dip
  inside the stiff side. Both form rows break in that band (Pi / b = 0.59). The discontinuity that forms belongs
  to a family with a non-convex flux there. Lax's entropy condition does not select its continuation: it can be a
  composite wave, and with dispersion a non-classical shock. Both are open, and are a statement about the blend's
  F, not about the scheme.
- The soft side (h = 0) is pressureless. Its data expand (d_a v_0 > 0 on [0.25, 1)), so it never crosses before
  T0.

## C1: is BL2D1's angular growth a grid mode? (`c1_checks.out`, `c1_measured.out`, `c1_toy_info.out`)

**Route as frozen.** An own planar von Neumann symbol of BL2D1's stencil.
- S1 (my algebra) passed at 1.9e-8.
- S2 (does it match BL2D1's own acc?) failed. BL2D1's spherical operator has a restoring term at theta_y = pi that
  is constant under co-refinement (about -46 xi for m6 at a = 1.25). The planar toy lacks it. Frozen word: NOT
  GRADED (S2).

**D2 route.** The measured theta_y = pi symbol of BL2D1's own `Sim.acc`, on its real mesh, with N_theta set
independently of N. Results:
- (a) The alpha-checkerboard of radial displacement grows. Its restoring force is <= 0.32 % of c^2 / dr^2: no
  acoustic restoring, as BL2D2 said.
- (c) BL2D2's angular hourglass stabiliser (C_s 16) takes it from up to 870 down to at most 0.02 on every rung.
- (d) The stabiliser's symbol is exactly zero at theta_y = 0.
- (b) fails. At fixed dr the rate does not depend on d(alpha): log slope 0.05 for smooth G and 0.0003 for a
  two-cell step, over N_theta 32-256. It rises with 1 / dr, whether or not d(alpha) moves with it:
  - smooth G: slopes 0.45-0.53, i.e. sqrt(G / dr);
  - grid-limited G: slopes 0.87-0.93, i.e. about 1 / dr.

  BL2D2's "rate rising like 1 / d(alpha)" (slope 0.71-1.39) is an artefact of BL2D1's ladder, which refines
  d(alpha) and dr together. The planar toy (information) gives the same laws exactly: 0.5 and 1.0 in 1 / dr, zero in
  d(alpha).

**Word: C1 STANDS WITH LIMITS.**
- What stands: "a checkerboard grid mode of BL2D1's scheme, with no acoustic restoring force, removed by a
  stabiliser that is zero on spherical data".
- What does not: "rate like 1 / d(alpha)". The rate is set by the radial spacing and by G, which is itself
  grid-limited at the shock.

Information on "does the stabiliser change a spherical number":
- In exact arithmetic it cannot, because its symbol vanishes at theta_y = 0.
- In the toy with a grid-limited G, modes smooth in alpha (theta_y small but nonzero) grow almost as fast as the
  radial shock mode (115 against 113 with the stabiliser), and the stabiliser barely touches them. That is BL2D2's
  own surviving "smooth in alpha" mode.
- A round-off seed can therefore carry a 2-D sphere run off spherical symmetry after breaking. This is one reading of
  BL2D2's one changed sphere T0 (b0.8, N 3200, 0.14022 against 0.14116). It is a post-shock quantity in any case.

## C2: is the continuum symbol bounded in K? (`c2_symbol.out`)

**Route.** I derived the axisymmetric Eulerian first-order linearisation by sympy from the two equations. The
check against the coded 3 x 3 symbol is exact (difference 0).
- Sign checks: K1 (a gas at rest gives +-i c k; a moving gas gives -i (V +- c) k) passed. K2 (a planted c^2 < 0)
  reads Re sigma = |k|, so the check bites.
- On the stiff side, for all three rows at t = 0, 200 points include the switch layer (c down to 5e-10). Max
  Re sigma over the k direction rises by at most 1.2e-5 (relative) from |k| 1e5 to 1e8. It never exceeds the
  K-independent symmetriser bound beta(r).
- beta(r) goes to 0 at the switch (8e-6 at x = 5e-5) and peaks at 6 (m6), 76 (b0.8) and 124 (b0.4) inside the
  blend's f'' spike-and-valley.

The soft side (h = 0) has bounded eigenvalues, but ||exp(0.01 M)|| grows like |k| (1.2 to 299 over |k| 1e2-1e5).
This is a Jordan block: the Eulerian density is weakly hyperbolic. It is absent in Lagrangian displacement
variables (BL2D2's form, where U'' = V'' = 0 there).

**Word: C2 STANDS WITH LIMITS.** The symbol is bounded in K, but it is a frozen-coefficient statement. The soft
side is weakly, not strictly, hyperbolic in Eulerian variables. The bound beta(r) is uniform in r on the data
checked. It is not a well-posedness proof.

## Information

**1. What BL3's recorded word rests on.**
- BL3's word (`closure_2026_11_06/BL3_blend_3d/README.md`, "Label"): "PASS 3D (curved 3D, spherical switch r = 1,
  C1 C2 C3 on all five form rows)".
- Its lines:
  - jump statistics D, D2, D3 at the switch node at t_meas = 0.01 (`bl3.py:92-101`), with C1-C3 margins;
  - crossing lines sigma_half >= -0.15 and sigma_0 > -0.35, the slopes of T_half and T0 over N (`bl3.py:141, 146-151`).

What survives:
- **The jump statistics survive.** The first breaking happens before t_meas = 0.01 in b0.4 (0.0095) and in b0.2
  (0.0065, information run), and after it in b0.8 and m6. In every row computed, though, it is outside the switch's
  reach at 0.01: label 1.092 (b0.4) and 1.045 (b0.2) against a reach of 0.004 or less. The AC2q rows were not
  computed.
- **The crossing lines do not survive as statements about a classical solution.** T_half and T0 lie after breaking
  in every row, and no classical J <= 1/2 exists before T_half. They stand only as properties of BL3's undissipated
  discrete scheme past breaking.
- BL3's own caveat already put T0 in the "stiff-side gas shocks" window. This review places T_half there too.

**2. What the action fixes after breaking.**
- The action's Noether currents give three conservation laws: charge (Pi, Pi v), momentum (Pi v, Pi v v + p, with
  p = Pi h - F) and energy (Pi v^2 / 2 + F, flux (E + p) v). Being irrotational (v = grad theta, the khronon phase),
  the flow also carries the Bernoulli law d_t v + grad(v^2 / 2 + h) = 0.
- A 2 x 2 barotropic system fixes a shock by any two jump conditions, and different pairs give different Hugoniot
  loci beyond weak shocks.
- Charge plus momentum is the usual pair; energy then decreases across an admissible shock (energy is the convex
  entropy). Charge plus Bernoulli (theta continuous across the front) loses momentum. No pair keeps all three.
- **The action alone does not say which pair holds.** That is set by the short-scale completion:
  - viscosity in the momentum equation gives charge + momentum;
  - a phase that cannot jump gives charge + Bernoulli;
  - dispersion gives a dispersive shock train with no sharp jump.
- In the blend's non-genuinely-nonlinear band, even a fixed pair leaves the admissibility rule open: Lax is not
  enough there; Liu's E-condition or a kinetic relation is needed.

**3. Is there a shock-capturing solver in the record?** Yes, for a different EOS:
- `closure_2026_11_06/MS3_moving_sun_light/hydro_ms3.py` (origin AC15 S2, docstring line 2; copied without change of
  method into `closure_2026_12_04/MSC1_moving_sun_inner_core_at_p9/msc1_hydro.py`, read only).
- Method:
  - axisymmetric finite volume on (ln r, theta);
  - MUSCL-minmod reconstruction and an HLL flux (`hydro_ms3.py:111-122`);
  - conserved (q, q u, q v), i.e. charge + momentum jump conditions, with energy dissipated.
- Its EOS is h = q / M^2 (gamma = 2, `:113-115`). Using it here needs:
  - p(Pi) = Pi h - F and c = sqrt(Pi f'') from the blend;
  - a floor for the soft side (pressureless: c = 0, delta-shock risk);
  - the switch handled as a vacuum-like front.
- HLL's built-in viscosity would select the vanishing-viscosity (Liu) solution in the non-convex band. That is one
  choice in the sense of item 2, not a consequence of the action.

**4. A proposed wording for L5 (at most 6 lines; proposed only, not applied):**

> L5. Linear test only. The nonlinear crossing of a non-spherical switch surface is untested, and the spherical
> crossing is not a classical event: BL3's data break (same-family characteristics cross) before the J <= 1/2 event
> in every row checked (b0.8 0.0156, b0.4 0.0095, m6 0.2255; BL2D3). The blend breaks inside a band where it is not
> genuinely nonlinear. Past breaking the action fixes the solution only after a choice of jump conditions (which two
> of charge, momentum, energy or the phase's Bernoulli law) and of an admissibility rule; neither is made.

The single calculation that would settle the post-breaking regime is a 1-D spherical, then 2-D axisymmetric,
conservative finite-volume run on BL3's data:
- scheme: charge + momentum, HLL or Rusanov with MUSCL, the blend EOS, identical on the sphere and off it;
- known answers first: exact Riemann solutions of the blend EOS by the convex-hull (Liu) construction, including a
  composite wave in the [0.54, 0.91] band, plus a gamma-law Sod problem;
- what it would grade: whether the post-breaking shock positions and the weak-solution compression events converge
  with N on the sphere, and then whether the l = 1, 2 switch-crossing growth is bounded with the shock captured.

## Compute and order

About 50 min of process time in all, at most two processes, nice 17, memory free 93-94 %:
- MOC known answers: about 33 min (a first run stopped at 10 min, then 23 min), most of it the blend KA-c rungs;
- graded MOC rows: about 1.5 min;
- information runs: about 1 min;
- C1: about 8 min;
- C2: about 1 min.

Order:
- The C2 script and its graded lines ran before D1 was written; D1 says so.
- The graded MOC rows ran before the third blend KA-c rung (5e-4) had finished. Its first two rungs (2.4e-5 and
  5.9e-6, no crossing) and every other known answer were committed first (e14904ff20). The third rung finished afterwards
  (1.5e-6, no crossing, Pi / b down to 0.163; KA-c PASS under D1) and is in `moc_ka.out`.
- BL2D2's scripts were not opened; its quoted times and tables were read from RESULT.md only.

## Not covered

- C3 is spherical only, and the classical solution is computed only up to its crossings.
- The second-breaking times are single-rung information.
- The x_min sliver at the switch is bounded only by the edge test.
- C1 is checked at alpha = pi / 2, not at the axes where BL2D2 locates its mode.
- C2 is frozen-coefficient at t = 0 data only.
- The AC2q rows were not computed.
