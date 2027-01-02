# SQR1 frozen criteria: can the stiffness length l = eps_M r_M, r_M = sqrt(G M_b / a0), be derived?

2027-01-02. Written in the folder closure_2027_01_01/ (the folder of the lane it follows, STF1B; the common rules name
it). Committed alone, before any program of this lane is written and before any number of it is computed.
Lane id SQR1 checked free (`ls closure_2027_01_01`, `git log --oneline | grep SQR1`: nothing).
**INFORMATION ONLY.** This lane adopts nothing and moves no gate word. kappa = 1/2, cold share 5.41 and L* are FITTED.
Footings canonical (a0 = 9.3603e-11 m/s^2) and alt (a0 = 1.1312e-10 m/s^2), every number printed on each, never pooled.
Cold dark energy, never a particle. An algebraic identity is never a derivation.

## 0. Seen before this page (declared)

- STF1B (RESULT, FROZEN_CRITERIA, ADDENDA A1 to A3, DEPARTURES, stf1b.py, stf1b_a3.py and their outputs): the stiffness
  term rho_c - div(l^2 grad rho_c) = rho_ph[Phi] with l = eps_M r_M (eps_M = 0.1005 canonical, 0.1105 alt; l_MW = 1.0 kpc)
  WORKS on four of RSV1's 27 layouts per footing; the sqrt(M_b) growth is put in by hand; the local form
  L: l = eps_M |g|^2/(4 pi G a0 rho_c) gives eps_M r_M round isolated bodies in the deep-law region (K6, 1.007 at 200 r_M)
  but fails near the Sun (7 of 25) because inside the disc it follows the local calm density. Satellites: own l leaves
  them as on record; the host's 1 kpc breaks them (Draco 3.7 times too slow).
- THK1B RESULT (nothing in the action on record thickens the calm layer); the decision file of 26 December (the action on
  record: STA1's push with the even clock and its helper Lam^m, zero at rest; "clock, helper and push follow from the
  whole slice at once; that needs a rule far away, and one global time"); the decision of 1 January (the largest-volume
  slice line, STANDING item 24); the memory note on OWH13/OWH14.
- The STF1B A3 layouts that pass every window: canonical (Rd1, s, b) = (2.15, 1.15, 1.0), (2.15, 1.15, 1.5),
  (2.15, 1.15, 2.0), (2.5, 1.0, 2.0); alt (2.15, 1.15, 1.0), (2.15, 1.15, 1.5), (2.5, 1.0, 2.0), (2.5, 1.0, 1.5).
  They are read from stf1b_a3_<foot>.json (flag "all") by the program, not typed.
- No number of this lane has been computed. I expect, from analysis only, that local routes fail inside a disc (Gauss:
  a local field knows only enclosed mass in the round case), that the potential route varies like a logarithm, and that
  routes constant through the body by their definition pass by construction. That expectation is written here so that a
  reader can weigh the page; it sets no line.

## 1. The question and the words

The brief: find a length l(x) equal to a fixed multiple of the body's MOND radius r_M = sqrt(G M_b/a0) everywhere inside
the body, the disc plane included, from the action on record, or from the smallest addition to it.

**Success line (one route, one footing).** For route X define at every test point x of body B

    q_X(x) = l_X(x) / (eps_M r_M(B)),        eps_M = 0.1005 (canonical), 0.1105 (alt), as in STF1B,

with r_M(B) from the body's total ordinary mass (the yardstick only; routes may not use it unless their definition says
so, and then the route is tagged as using M_b). ONE constant per route and footing: C_X = median of q_X over the whole
test set T (section 3; every body, every region, pooled over bodies, never over footings). **Route X PASSES** iff
max over T of |q_X/C_X - 1| <= 0.20. Otherwise it FAILS. Per-body and per-region medians, the 5th and 95th percentiles
and the worst point are printed.

**Words of the lane (one per footing), fixed now:**

- **DERIVED FROM THE ACTION**: some route PASSES whose length is built only from fields and lines already in the action on
  record (STA1's push, the even clock and its helper, the largest-volume slice line), with no new functional, reference
  or body label, and whose constancy through the body is not true by its definition.
- **DERIVED WITH ONE ADDITION (name it)**: some route PASSES that needs exactly one named new element (a functional or a
  reference) written in the action's own fields, with no body label. If that route's constancy through the body holds by
  its definition, the word carries the rider **"(by construction)"**: then the addition only restates M_b through the
  field and gains at most the satellite reading. The satellite reading must then follow from the route without a choice.
- **ONLY BY HAND**: no route passes; or the only routes that pass need the body's baryons by label (which stars belong to
  which body), which is candidate M itself.

If routes of two kinds pass, the strongest word is given and every passing route is listed.

## 2. Routes, each with what would count as success

All lengths are evaluated on the rest field. In the Milky Way that is STF1B's self-consistent field with l = 1.0 kpc on
each A3 layout (recomputed here with STF1B's own code, read only); for the spherical bodies it is the law's field at rest
(the record, l = 0), because the stiffness moves the far field by under 1 per cent there (STF1B section 5) and a route
is a rule for l, to be judged on the field it would act in. Gravitational field g = -grad Phi.

**(a1) Far-field speed (nonlocal).** l = C v_Q^2 / a0, with v_Q^2 = r |g| averaged over the sphere (MW: over latitude
on the grid; spherical bodies: exact) at the first radius r_Q, going out from the body's centre, where the mean |g| falls
to a0/10. In the deep-law region round an isolated body this is v_f^2/a0 = r_M (identity v_f^4 = G M a0). Constant
through the body by definition. Satellite reading: the field round a satellite at its distance is the host's, so r_Q
and v_Q are read from the total field at the satellite's place (host + satellite, section 3c).

**(a2) Basin charge (nonlocal).** l = C sqrt(Q_B/a0), Q_B = (1/(4 pi)) times the flux of mu(|g|/a0) g through the
boundary of the body's basin B, the set of points whose path of steepest descent of Phi ends at the body's potential
minimum. By the action's own Gauss law, div[mu g] = -4 pi G rho_b, Q_B = G times the ordinary mass inside B. Isolated
body: B is everything, l = C r_M exactly, by construction. Satellite: B exists only where the total potential has a
minimum at the satellite. Frozen test, host's static frame (the frame of the calm charge at rest and of the clock): a
basin exists if the satellite's own pull exceeds the host's field g_ext somewhere. Two bounds: g_up(r) = the isolated
law's pull of the satellite (upper), g_lo(r) = nu(g_Next/a0) G M(<r)/r^2 (the host-dominated external-field pull,
lower; nu = g_ext/g_Next). "Basin" if max g_lo > g_ext; "no basin" if max g_up < g_ext; "border" otherwise. With a
basin, Q_B = G M_sat (own reading); without, the satellite's place lies in the host's basin and l is the host's (host
reading). Also printed: the freely falling frame, where the uniform part of the host's field is removed and a basin
(the tidal sphere) always exists (own reading for every body). The satellite reading FOLLOWS from (a2) only if the
two frames agree body by body; otherwise it hangs on the choice of frame, and the page says so.

**(b1) Potential referenced to the far end (local in Phi, with a reference).** l = C |Phi(x) - Phi_far| / a0, where
Phi_far is the potential at R_far = v_Q/H_a, the distance where the body's pull v_Q^2/r meets the cosmic rate's pull
H_a^2 r, with H_a = 2 pi a0 / c on each footing (the footing's own rate; fixed now). On the Milky Way grid (Phi = 0 on
r = 4000 kpc) Phi_far is the grid potential continued by the law's logarithm v_Q^2 ln(r/4000) if R_far < 4000 kpc, the
same formula either way. Spherical bodies: Phi(r) = -Int_r^R_far |g| dr'. Success would mean the logarithm of R_far/r
is flat enough across each body and across bodies (it cannot be exactly flat; the line decides).

**(b2) Local, field only: L recomputed.** l = C |g|^2/(4 pi G a0 rho_c), rho_c the calm density of the field
(MW: STF1B's smoothed rho_c of the A3 solution; spherical: the law's phantom density). Cap 10 kpc where rho_c <= 0, as STF1B.

**(b3) Local, curvature of the equipotentials.** l = C |g| / (a0 kappa_min), kappa_min = the smaller in magnitude of the
two principal curvatures of the equipotential surface through x (eigenvalues of P H P / |g|, H the Hessian of Phi,
P the projector off g). Round bodies: kappa = 1/r, l = C v_c^2/a0. In the disc plane kappa_min = the azimuthal curvature
|dPhi/dR| / (R |g|) when it is the smaller, so l = C v_c^2/a0 there. Also printed, not graded separately: the mean
curvature form l = 2 C |g|/(a0 |kappa_1 + kappa_2|) (it is close to b2 in a disc).

**(c) The even clock and the largest-volume slice.** Analysis, written in RESULT.md: at rest the helper is zero (OWH14);
the even clock fixes which slice is "now" and the largest-volume line fixes it once the far end is given. Whether it
carries a spatial length at rest is argued on the page; the one thing it can give at rest is a zero of the potential (the
clock's rate against the far end), which is route (b1)'s reference. No separate line: (c) passes only through (b1).

**(d) Dimensions and symmetry.** Lean 4 (section 5): a length that is a function of (G, a0, M) alone, with the three unit
scalings (length, time, mass), is C sqrt(G M/a0); without the time scaling it is not fixed. The page states what
principle makes l a function of the body's (G, a0, M) alone (a body-wide law, i.e. nonlocality or a label), and what is
dropped (locality). No numerical line; (d) says which of the computed routes it would license.

## 3. Test set T

**(3a) Milky Way.** On each footing, each of its four A3 layouts (from the json), STF1B's self-consistent solve with
l = 1.0 kpc (sc_2d). Cells of ODF1's grid in three regions: "disc" 0.25 Rd1 <= R <= 2 Rd1, |z| <= 1 kpc; "Sun"
R0 - 1 <= R <= R0 + 1, |z| <= 1 kpc; "outer" 15 <= r <= 50 kpc, all latitudes. r_M(MW) from the layout's total mass.

**(3b) Spherical isolated bodies** (law field at rest, grid 2000 log points from 1e-3 to 1e4 R): five SPARC-like bodies
with an exponential disc's enclosed mass M(<r) = M [1 - (1 + r/R_d) e^(-r/R_d)]: (M, R_d) = (2e11, 4.0), (5e10, 3.0),
(1e10, 5.0), (1e9, 2.0), (3e8, 1.5) Msun, kpc; and THK1B's seven small galaxies (Plummer, R = R_e): Draco 3e5 / 0.22,
Sculptor 2e6 / 0.28, Fornax 2e7 / 0.71, Crater 2 3e5 / 1.07, Antlia 2 1e6 / 2.9, DF44-like 3e8 / 4.7, gas-rich UDG
1e9 / 3.0. Regions: "inside" 0.25 R <= r <= 2 R; "around" 2 R < r <= max(5 r_M, 4 R). 60 log-spaced points per region.

**(3c) Satellites (not in T; their reading is graded apart).** FLS1's 31 bodies (its table through its own code, read
only: stellar mass, half-light radius, distance), host: FLS1's point host 6.6e10 Msun with the rule on record's pull.
Per route: l at the satellite's centre compared with the own value eps_M r_M(M_sat) and the host's 1.0 kpc. Reading
"own" if within 20 per cent of own, "host" if within 20 per cent of the host's, else "neither". For (b2), (b3): the
total field at the centre is host + satellite (the host's uniform field added to the satellite's isolated-law pull at
the satellite's half-light radius, the host's curvature kappa = 1/d); for (b1): |Phi_host(d) + Phi_sat(0) - Phi_far,host|.

## 4. Known answers and sabotages (each must pass / bite, or the affected route is NOT EVALUABLE)

- **K1** STF1B A3 reproduced: Phi400 on (2.15, 1.15, 1.0) within 0.2 per cent of 298.8 (canonical) / 304.5 (alt).
- **K2** (a1) on an analytic deep-law point mass (g = sqrt(G M a0)/r): l/r_M = C within 1e-3.
- **K3** (b3) on the same field at r = 100 r_M: |g|/(a0 kappa_min) = r_M within 1e-3; (b2) there: within 1e-3.
- **K4** (b1) on a pure logarithmic potential: l(r)/l(2r) = ln(R_far/r)/ln(R_far/2r) within 1e-6.
- **K5** (b3) on the grid for a round Plummer field of 1e10 Msun, b = 0.3 kpc, law at rest: kappa_min r within 2 per cent
  of 1 at r = 5 to 50 kpc, |latitude| < 60 degrees (checks the grid curvature).
- **S1** yardstick sabotage: r_M computed with 2 M_b: every body's median q must move by sqrt 2 within 1 per cent (bites
  if printed so; it cannot change PASS or FAIL because C_X absorbs a constant, so it is checked on per-body medians).
- **S2** basin sabotage: host field set to 0: every satellite must show a basin.
- **S3** (b2) with rho_b + rho_c in place of rho_c in the Milky Way: the disc median of q must change by more than 10 per
  cent (shows the region test sees the disc's matter).

## 5. Lean 4 (conventions of LCC24: every theorem's axioms listed, only Lean's three; sabotage file of altered
statements each proved FALSE; check.py compiles from source)

- **T1** (d): f : R -> R -> R -> R, positive arguments, with f(l^3 m^-1 t^-2 G, l t^-2 a, m M) = l f(G, a, M) for all
  l, m, t > 0 gives f(G, a, M) = f(1, 1, 1) sqrt(G M/a).
- **T2**: with only the length and mass scalings (t = 1) the conclusion fails: a function exists with those scalings that
  is not f(1,1,1) sqrt(G M/a) (exhibited).
- **T3** (identity, tagged as such): v > 0, a > 0, v^4 = G M a imply v^2/a = sqrt(G M/a).
- **T4** (b1's obstruction): for 0 < 2r < R_far, ln(R_far/r) / ln(R_far/(2r)) > 1 (strict; a log reference is never flat
  over a factor 2 in radius).
- Sabotage (each proved false): T1 with the power G M/a in place of its root; T1 without the time scaling (= T2's
  statement as a claim); T3 with v^2/a = G M/a; T4 with ">= 2" in place of "> 1" for all r (false near r -> 0).

## 6. Compute

Small: two processes at most, one thread each, nice 10; the 2D solves reuse STF1B's sc_2d (about a minute each). Outputs
sqr1_<foot>.out / .json and check.out / check_sabotage.out. Pure Python and Lean; no download.
